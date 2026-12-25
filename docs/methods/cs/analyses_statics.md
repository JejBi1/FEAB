# Analýzy: statika, teplo, topologie

Pro všechny typy analýz platí: každé heslo uvádí výchozí hodnoty svých nastavení (příkaz `set_settings`). Nastavení
označené „povinné“ výchozí hodnotu nemá; bez něj se výpočet zastaví a nastavení pojmenuje.

| Typy analýz | Síť | Kde běží |
|---|---|---|
| všechny kromě `frame_*` | potřebují ji | ve výpočetním procesu, odděleném od programu |
| `frame_*` | žádná | v hlavním procesu |

- Nedostatek paměti nebo zrušení ukončí jen výpočetní proces (`feab/analyses/worker.py`). Další výpočet spustí nový.
- Jeden výpočetní proces slouží všem výpočtům relace. Analýzy na stejném modelu sdílejí tuhost, hmotnost a symbolickou
  analýzu ([řešiče: rslab](solvers.md#rslab)).
- Typ `fatigue` je v modulu [feab-fatigue](../../../modules/feab-fatigue/docs/cs.md).

## static

### Účel
Lineární statická analýza těles: posuvy, napětí a reakce každého zatěžovacího stavu.

### Metoda
```
K u = F + f_th        pro každý zatěžovací stav
```

K je tuhost volných stupňů volnosti ([jádro: constraint_elimination](kernel.md#constraint_elimination)), f_th jsou
[teplotní síly](kernel.md#thermal_strain).

Předpoklady: lineárně pružný materiál, malé posuvy. Materiál je izotropní nebo
[ortotropní](kernel.md#orthotropic_material).

Teplotně závislé materiály: E, nu a sečnové alpha každého prvku při jeho střední teplotě T_ref + dT, jedna tuhost pro
každé teplotní pole ([jádro: temperature_dependent_material](kernel.md#temperature_dependent_material)).

Nastavení: `equilibrium_tol` 1e-6, mez kontroly rovnováhy (také u `shell_static` a `twod_static`).

### Proč tato volba
Všechny zatěžovací stavy jsou sloupci jedné pravé strany a používají jeden rozklad. Řešení jednoho stavu stojí mnohem
méně než rozklad. CalculiX rozkládá v každém kroku znovu.

### Vnitřní postup
1. K bez podepřených stupňů volnosti; předepsané posuvy přejdou na pravou stranu.
2. Jeden rozklad rslab s plánem paměti, jedno řešení všech sloupců se zpřesněním.
3. Napětí, vnitřní síly, reakce a kontrola rovnováhy.

- Šrouby MKP přidají zatěžovací stav svého předpětí. Kombinace zatížení se připojí jako stavy.
- Síť [hex20](kernel.md#hex20) se řeší v programu CalculiX.

### Kontroly
- Nerovnováha nad `equilibrium_tol`: `EquilibriumError`, bez výsledku. Zpráva uvádí 3 uzly s největším reziduem
  (souřadnice, díl, podíl na celku). Když většinu nese pár uzlů, je příčinou místní vada, ne příliš přísná mez: obvykle
  ploché prvky (`mesh_degenerate` v kontrole nastavení).
- Tuhost není pozitivně definitní (volné těleso, mechanismus): `SolverError`.
- Odmítnuto: žádná podpora; více teplotních polí spolu se šrouby, pružinami nebo kombinacemi zatížení.

### Ověření

| Případ | Odchylka nebo mez |
|---|---|
| rovnoměrný tah | 1e-9, reakce 1e-10 |
| předepsaný posuv, dva stavy v jednom řešení | 1e-9 |
| tíha: reakce = tíha | 1e-12, nerovnováha pod 1e-10 |
| konec konzoly proti teorii nosníku se smykem | 2 % |
| totéž s programem Gmsh a výpočetním procesem (slow) | 2 %, nerovnováha pod 1e-8 |

Poslední řádek: `tests/test_session.py`, ostatní: `tests/test_static.py`.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014. (neověřeno)
2. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## heat

### Účel
Ustálené vedení tepla: teploty, tepelný tok a tepelný tok každé okrajové podmínky.

### Metoda

| Okrajová podmínka | Význam |
|---|---|
| `temperature` | předepsaná teplota |
| `convection` | součinitel přestupu h a teplota okolí |
| `radiation` | emisivita 0 až 1, do velkého okolí, které plocha vidí celé (činitel osálání 1); nelineární |
| `cavity_radiation` | sálání mezi plochami s činiteli osálání a stíněním, volitelně otevřené do vesmíru; nelineární ([jádro](kernel.md#cavity_radiation)) |
| `contact_conductance` | teplo mezi dvěma díly, které nejsou spojené ([jádro](kernel.md#contact_conductance)) |

| Zatížení stavu | Význam |
|---|---|
| `heat_flux` | W/m^2 na plochách |
| `heat_flow` | W, rozdělený podle plochy |
| `heat_generation` | W v dílech, rovnoměrně v objemu |
| `solar_load` | slunce ([jádro](kernel.md#solar_load)) |
| `orbit_load` | oběžná dráha, modul [feab-space](../../../modules/feab-space/docs/cs.md) |

Skořepiny: [skořepiny: shell_heat](shells.md#shell_heat).

```
(K + H) T = Q + h T_a integrál N dA + f_r(T)
f_r,i = integrál N_i eps sigma (T_a^4 - T^4) dA        T v K
```

K je vodivost, H matice přestupu, Q tepelná zatížení, f_r sálání do okolí [1, 2]
([jádro: radiation_film](kernel.md#radiation_film)).

Bez sálání používají všechny zatěžovací stavy jeden rozklad. Se sáláním se zatěžovací stavy nesčítají a každý má svou
Newtonovu iteraci [3]:

```
(K + H + H_r(T)) dT = r(T)        H_r = integrál 4 eps sigma T^3 N N dA
```

S teplotně závislým k(T) používá stejná smyčka sečnovou (Picardovu) matici K(T) každé iterace
([jádro](kernel.md#temperature_dependent_material)).

Výsledky: T [°C], q [W/m^2] a tepelné toky [W] podmínek, kladné do tělesa. Nastavení nejsou žádná.

### Proč tato volba
- Bez sálání je úloha lineární, symetrická a pozitivně definitní: vyřeší ji jeden rozklad rslab.
- Newtonova metoda s přesnou tečnou maticí konverguje blízko řešení kvadraticky. Pro T > 0 K je tečná matice symetrická
  pozitivně definitní a má strukturu K: jedna symbolická analýza slouží všem iteracím.
- Tečná matice `cavity_radiation` je plná. Oprava je proto z GMRES s rozloženou řídkou tečnou maticí jako předpodmíněním.

### Vnitřní postup
- Začátek: nejvyšší známá teplota (předepsané, okolí, vesmír otevřené dutiny) ve všech volných uzlech.
- Hledání na přímce půlí krok, dokud neklesne reziduum i |r|_1 a dokud je některý bod plochy na 0 K nebo pod ní.
- Nejvýše 50 iterací. Konvergence: poslední oprava nejvýše 1e-6 K a

```
|r|_1 / (součet |b| + součet |K T| + součet |f_r| + hrubé teplo sálání ploch) <= 1e-10
```

- Newtonova metoda bez k(T) skončí také po 4 iteracích za sebou pod mezí rezidua (zaokrouhlení opravy).
- `info["nonlinear"]`: iterace, reziduum, rozklady. `info["cavity_radiation"]`: statistiky dutin.

### Kontroly
- Tepelná bilance nad 1e-6: `HeatBalanceError` ([jádro: equilibrium_checks](kernel.md#equilibrium_checks)). Bilance i
  tepelné toky obsahují sálání.
- Newton bez konvergence nebo neúspěšné hledání na přímce: `NonlinearError` se zatěžovacím stavem.
- Odmítnuto: žádná podmínka neurčuje úroveň teploty. Určí ji `temperature`, `convection`, `radiation` nebo otevřená
  dutina; samotné sálání stačí, `contact_conductance` ne.
- Odmítnuto: materiál bez k; teplotní tabulka k nebo cp na skořepinovém dílu.

### Ověření

| Případ | Odchylka | Mez |
|---|---|---|
| lineární vedení | | T a tok 1e-9, bilance 1e-10 |
| vývin tepla (parabola) | | T a celkové teplo 1e-9 |
| přestup v sérii | | 1e-9 |
| deska sálající z jedné plochy, proti k (T1 - Ts)/L = eps sigma (Ts^4 - Ta^4) | T 4e-12 K, 3 Newtonovy iterace | T 1e-6 rozdílu, tepelné toky 1e-6 |
| sálání a přestup na jedné ploše: teplota povrchu | | 1e-6 |
| samotné sálání: vysálané teplo = vývin | | 1e-9, bilance 1e-9 |

První tři řádky: `tests/test_heat.py`, ostatní: `tests/test_radiation.py`.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
2. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (sálání malé plochy do velkého okolí). (neověřeno)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nelineární přenos tepla, Newtonova-Raphsonova iterace). (neověřeno)
4. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), přesně).

## transient_heat

### Účel
Nestacionární vedení tepla s konstantním krokem: teploty ve výstupních časech. Okrajové podmínky a zatížení jsou stejné
jako u [heat](#heat); zde se mohou měnit v čase.

| `theta` | Schéma | Použití |
|---|---|---|
| 1 (výchozí) | implicitní Euler, první řád | pomalé děje, jemné sítě; tlumí skok na začátku |
| 0.5 | implicitní Crank-Nicolson [2], druhý řád | přesnější; po náhlém skoku osciluje |
| 0 | explicitní Euler | bez rozkladu; kritický krok klesá s druhou mocninou velikosti prvku |

Krok implicitního schématu závisí jen na přesnosti, kterou potřebujete.

| Nastavení | Výchozí | Význam |
|---|---|---|
| `end_time` | povinné | celistvý násobek kroku (relativní tolerance 1e-9) |
| `dt` | povinné | krok |
| `theta` | 1.0 | schéma: 0, nebo 0.5 až 1 |
| `frames` | 10 | výstupní časy ve stejných rozestupech, navíc t = 0 |
| `initial_temperature` | 20 °C | začátek každého zatěžovacího stavu |
| `max_substeps` | 1e6 | explicitní: nejvíc dílčích kroků v jednom kroku dt |

### Metoda
Implicitní, 0.5 <= theta <= 1, stabilní pro každý krok [1], s konzistentní kapacitou M:

```
(M/dt + theta K) T_n+1 = (M/dt - (1 - theta) K) T_n + theta F(t_n+1) + (1 - theta) F(t_n)
```

Bez sálání a bez k(T) slouží jeden rozklad všem krokům a stavům.

Explicitní, se soustředěnou (HRZ) kapacitou C_L:

```
T <- T + h C_L^-1 (F - K T)        stabilní pro h < 2 / lambda_max(C_L^-1 K)
```

Program rozdělí dt na stejné dílčí kroky h pod 0.9násobkem kritického kroku ([jádro: mass](kernel.md#mass)).

Časové průběhy: bez průběhu působí hodnota od t = 0 a je konstantní. Pole `curve` má tvary jako
[transient](analyses_dynamics.md#transient).

| Prvek modelu | a(t) násobí |
|---|---|
| `heat_flux`, `heat_flow`, `heat_generation`, `solar_load` | zatížení |
| `temperature` | předepsanou teplotu |
| `convection`, `radiation` | teplotu okolí |
| `cavity_radiation` | teplotu vesmíru |

- `orbit_load` si vytvoří vlastní periodické průběhy.
- `table` s hodnotou 1 dává teploty přímo v °C. Střední hodnota s kmitáním je také `table`.
- Ustálená analýza `heat` průběhy nepoužije (součinitel 1).
- Když stejný uzel drží dvě podpory, určí jeho teplotu a průběh ta poslední.
- Explicitní schéma bere všechny hodnoty na začátku každého dílčího kroku.
- Předepsaná teplota g(t) dává v implicitním schématu na volných uzlech toto zatížení (f = volné, c = předepsané):

```
- K_fc (theta g_n+1 + (1 - theta) g_n) - M_fc (g_n+1 - g_n) / dt
```

Sálání f_r(T) ([jádro: radiation_film](kernel.md#radiation_film)), implicitní: metoda theta také na f_r, s okolím ve
stejném čase, a Newtonova iterace v každém kroku a pro každý zatěžovací stav [4]:

```
M (T_n+1 - T_n)/dt + theta (K T_n+1 - f_r(T_n+1)) + (1 - theta) (K T_n - f_r(T_n)) = F
tečná matice: M/dt + theta (K + H_r(T_n+1))
```

Sálání, explicitní: f_r na začátku každého dílčího kroku. Kritický krok zahrnuje tečnou matici sálání
(Weyl a Gerškorin [5]):

```
lambda_max(C_L^-1 (K + H_r)) <= lambda(K) + 4 T_max^3 max_i (G_i / C_i)
G_i = součet eps sigma integrál |N_i| součet_j |N_j| dA
```

T_max je 1.05násobek nejteplejšího bodu plochy nebo nejteplejší okolí [K].

Teplotně závislé k(T) a cp(T) ([jádro](kernel.md#temperature_dependent_material)):
- implicitní: Picardova iterace v každém kroku na M(T)/dt + theta K(T); cp je entalpická sečna, takže každý krok uloží
  přesně změnu entalpie;
- explicitní: hodnoty při střední teplotě každého prvku na začátku každého kroku dt. Kritický krok bere největší k
  a nejmenší cp z tabulek.

### Proč tato volba
- 0 < theta < 0.5 se odmítne: je jen podmíněně stabilní a také potřebuje rozklad, takže nemá výhodu.
- Sálání, implicitní: Newton zachová stabilitu metody theta. Každá iterace každého kroku a stavu je numerický rozklad;
  obvykle 2 až 3 iterace na krok.
- Sálání, explicitní: bez rozkladu, ale při vysokých teplotách je kritický krok kratší.
- Proměnná předepsaná teplota mění jen pravou stranu: žádný nový rozklad.
- Kapacitní člen M_fc dg/dt je nutný. Bez něj má Crank-Nicolson na rampě povrchové teploty 20krát větší chybu (změřeno
  9.2e-5 proti 4.7e-6 hodnoty rampy).

### Vnitřní postup
- Tepelné toky posledního kroku zahrnují rychlost změny kapacity M dT/dt, se zatížením a teplotami koncového času.
- Výstupní snímky obsahují předepsané teploty g(t) ve svém čase.
- Sálání, implicitní: Newton začíná z T_n s mezemi z [heat](#heat). `cavity_radiation` používá stejnou opravu z GMRES a
  jeho činitele osálání se spočtou jednou.
- Sálání, explicitní: dílčí krok se plánuje znovu v každém kroku dt. Když je bod plochy teplejší než plán, krok se
  zopakuje od začátku s novým plánem (`info["replans"]`).
- `info["time_curves"]`: počet průběhů každého druhu. `info["nonlinear"]`: celkový počet iterací, největší počet v kroku,
  počet rozkladů.

### Kontroly
Chyby:
- materiál bez rho nebo c_p;
- více dílčích kroků než `max_substeps` (zpráva uvede kritický krok), nebo NaN v explicitním řešení;
- teplota okolí nebo vesmíru pod absolutní nulou v některém kroku;
- k(T) nebo cp(T) s průběhem předepsané teploty, nebo se sáláním v explicitním schématu.

Pole průběhu mají kontroly jako [transient](analyses_dynamics.md#transient).

### Ověření
Deska, explicitní schéma se soustředěnou kapacitou:

| Případ | theta 1 | theta 0.5 | explicitní | Mez |
|---|---|---|---|---|
| náhlý skok, proti Fourierově řadě, dt 0.01 s | | | | implicitní 0.4 % skoku; explicitní 1 K ze 100 K |
| rampa toku q0 t / t1, izolovaná deska, proti Duhamelovu integrálu [3], chyba maximální teploty povrchu | 0.08 % | 0.0012 % | 0.85 % | |
| teplota povrchu b t, proti řadě [3], chyba vůči hodnotě rampy | 0.032 % | 0.00047 % | 0.43 % | |
| tenká deska ochlazovaná jen sáláním, proti uzavřenému tvaru níže | 0.22 % (dt 0.1 s) | 0.012 % (dt 0.25 s) | | 1 % poklesu |

Chyba 0.85 % pochází ze soustředěné kapacity pod povrchovým tokem: konstantní tok dává 0.7 %, i na dvakrát jemnější síti.

```
t(T) = rho c V / (eps sigma A) integrál dT / (T^4 - T_a^4)
```

| Případ | Odchylka | Mez |
|---|---|---|
| ochlazování sáláním, explicitní proti implicitnímu | střední teplota 0.03 K z 66 K | střední 0.1 % poklesu, uzly 1 % |
| povrch A sin(omega t), perioda 10 s, deska tloušťky 6 hloubek vniku, 5 period, theta 0.5: amplituda v hloubce x proti A exp(-x sqrt(omega / (2 a))) [3] | 0.4 % do 2 hloubek vniku, 1.1 % ve 3 | 3 % z A, 5 % místní hodnoty |
| totéž, implicitní proti explicitnímu | 1.2 % z A | 2 % |
| totéž jako okolí přestupu s h 1e8 W/(m^2 K) | 1 % z A | |
| průběh okolí, který dosáhne své hodnoty po jednom kroku, proti konstantnímu okolí (přestup, sálání, theta 1) | | 1e-9 |
| konstantní průběh proti zatížení bez průběhu, theta 1, 0.5 a 0 | shodné bit po bitu | |

Testy: `tests/test_heat.py`, `tests/test_dynamics.py` (explicitní schéma, `max_substeps`), `tests/test_radiation.py`,
`tests/test_thermal_curves.py`.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000 (zobecněná lichoběžníková metoda).
2. J. Crank, P. Nicolson: A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type. Proceedings of the Cambridge Philosophical Society 43 (1), 50-67, 1947.
3. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2. vydání. Oxford University Press, 1959 (referenční řada; Duhamelova věta; periodická teplota povrchu poloprostoru, oddíl 2.6). (neověřeno)
4. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nelineární přenos tepla, Newtonova-Raphsonova iterace). (neověřeno)
5. G. H. Golub, C. F. Van Loan: Matrix Computations, 4. vydání. Johns Hopkins University Press, 2013 (Gershgorin, Weyl). (neověřeno)
6. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (sálání malé plochy do velkého okolí). (neověřeno)

## topology

### Účel
Nejtužší uspořádání objemových dílů pro daný objemový podíl pod podporami a zatěžovacími stavy analýzy: návrh konzoly,
žebrování nebo odlehčení dílu, zobrazený jako pole hustoty.

### Metoda

| Nastavení | Výchozí | Význam |
|---|---|---|
| `volume_fraction` | 0.4 | ponechaný objem f, v (0, 1] |
| `penalty` | 3 | exponent p |
| `filter_radius` | 0 | poloměr filtru r; 0 = 1.5 x hrana pravidelného čtyřstěnu o středním objemu prvku |
| `iterations` | 60 | nejvíc iterací |
| `move` | 0.2 | největší změna hustoty v jedné iteraci |
| `tolerance` | 0.01 | konec, když je největší změna pod ní |
| `x_min` | 1e-3 | nejmenší hustota |
| `keep_boundary` | 1 | prvky v zatížených nebo podepřených uzlech zůstanou plné |

SIMP s upravenou interpolací [1, 2], poddajnost c a její citlivost (K0_e je matice plného prvku):

```
E(x) = (x_min + (1 - x_min) x^p) E        x = x_min ... 1
c = součet přes stavy F^T u
dc/dx_e = -p x_e^(p-1) (1 - x_min) u_e^T K0_e u_e
```

1. Začátek: rovnoměrná hustota na cílovém objemu.
2. Filtr citlivostí přes těžiště prvků s vahou H_ef = max(0, r - vzdálenost) [2].
3. Aktualizace kritériem optimality; Lagrangeův multiplikátor objemu součet x_e V_e = f součet V_e dá půlení intervalu.

Výsledky: výsledky `static` konečného návrhu, hustota (pole „density [-]“ v uzlech, průměr jeho prvků; také po prvcích)
a historie poddajnosti. Uspořádání dá práh hustoty, například 0.5.

### Proč tato volba
- SIMP s kritériem optimality a filtrem citlivostí je standardní metoda literatury. Potřebuje jen statický řešič a energie
  prvků, obojí z vlastního jádra.
- Zatížení hmotou (zrychlení, otáčení) se odmítne: tíha by působila na plné těleso, ne na navržené uspořádání.
- Iterace potřebují jen citlivosti. Od plánu float64 0.5 GB rozkládají ve float32 se zpřesněním.

### Vnitřní postup
- `feab/analyses/topology.py`: struktura K a symbolický rozklad vzniknou jednou, každá iterace doplní nové hodnoty.
- Konečný návrh se vyřeší ještě jednou podle základního pravidla přesnosti (float64, když se vejde).

### Kontroly
- Odmítnuto: `volume_fraction` mimo (0, 1], žádná síla, změna teploty, zatížení hmotou, vazbové rovnice (šrouby MKP,
  svázání), ponechané prvky, které samy přesáhnou cílový objem.
- Kontrola rovnováhy `static` na konečném návrhu.

### Ověření
`tests/test_topology.py`:

| Případ | Výsledek |
|---|---|
| konzola 60 x 10 x 20, síla na konci, objemový podíl 0.4 | objem na 1e-6, poddajnost klesne o více než 20 %, pásnice hustší než stojina |
| objemový podíl 1 | posuvy `static` na 1e-9 |
| iterace float32 proti float64 | hustoty 1e-6, historie poddajnosti 1e-8; konečný návrh ve float64 |

Objemový podíl 1.5 se odmítne.

### Zdroje
1. M. P. Bendsoe, O. Sigmund: Topology Optimization - Theory, Methods and Applications. Springer, 2003.
2. O. Sigmund: A 99 line topology optimization code written in Matlab. Struct. Multidisc. Optim. 21 (2001) 120-127.
