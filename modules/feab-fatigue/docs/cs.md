# Únava (feab-fatigue)

Volitelný modul FEABu: životnost dílu při zatížení, které se mění v čase.

- Typ analýzy `fatigue`: vyhodnocení propojené analýzy (role `source`), neřeší se žádné rovnice. Hesla níže.
- Zatížení `load_history` této analýzy: součinitel jednoho zatěžovacího stavu statiky v čase zatěžovacího bloku.
- Kalkulátor `fatigue_life`: jmenovitá napětí bez sítě ([fatigue_life](fatigue_life_cs.md)).

Metodu vyberte podle zatížení a materiálu:

| Zatížení a materiál | Metoda | Co nastavit | Heslo |
|---|---|---|---|
| Průběh zatížení, pružná napětí, mnoho cyklů, stálé hlavní směry | Wöhlerova křivka | nic | [fatigue](#fatigue) |
| Náhodné kmitání (`source` = `random_vibration`) | spektrální, Dirlik | `exposure_s` | [fatigue](#fatigue) |
| Smyk, tah s krutem, stavy s fázovým posunem; pružná napětí | kritická rovina: Findley (houževnatý kov) nebo normálové napětí (křehký materiál) | `equivalent` critical_plane, `cp_criterion` findley nebo normal | [fatigue_critical_plane](#fatigue_critical_plane) |
| Vrub s napětím nad mezí kluzu, málo cyklů | lokální deformace | `life_model` strain_life | [fatigue_strain_life](#fatigue_strain_life) |
| Týž vrub při smyku nebo stavech s fázovým posunem | deformační kritická rovina | `equivalent` critical_plane, `life_model` strain_life, `cp_criterion` fatemi_socie nebo brown_miller | [fatigue_strain_critical_plane](#fatigue_strain_critical_plane) |

Nastavení analýzy (SL Wöhlerova křivka, SP spektrální, CP kritická rovina, EN lokální deformace, EC deformační kritická rovina):

| Nastavení | Výchozí | Význam | Používá |
|---|---|---|---|
| `blocks` | 1e6 | návrhový počet opakování každého bloku zatížení | SL, CP, EN, EC |
| `closed_blocks` | 1 | 1 = blok se opakuje, každý cyklus se uzavře; 0 = otevřený zbytek se počítá jako půlcykly | SL, CP, EN, EC |
| `refine` | 1 | > 1 rozdělí každý časový interval průběhu | SL, CP, EN, EC |
| `worst` | 10 | počet nejhorších uzlů v souhrnu | všechny |
| `equivalent` | signed_von_mises | nebo max_principal, critical_plane | SL, EN; critical_plane přepne na CP nebo EC |
| `life_model` | stress_life | nebo strain_life | strain_life přepne na EN nebo EC |
| `mean_stress` | goodman | nebo gerber, none | SL, CP s `normal` |
| `marin` | 1 | součin Marinových součinitelů, násobí S_D; nad 0, nejvýše 1.5 | SL, SP, CP |
| `exposure_s` | 0 | doba působení v s, nutno zadat | SP |
| `spectral_method` | dirlik | nebo narrow_band | SP |
| `cp_criterion` | findley | nebo normal (CP); fatemi_socie, brown_miller (EC) | CP, EC |
| `cp_ratio` | 1.7320508 | poměr mezí únavy tah / krut; sqrt(3) = houževnatý kov | CP s `findley` |
| `cp_planes` | 100 | výchozí roviny hledání, nejméně 10 | CP, EC |
| `cp_directions` | 18 | směry smyku v rovině, nejméně 4 | CP, EC |
| `cp_candidates` | 3 | roviny, které se dále zpřesní, nejméně 1 | CP, EC |
| `notch` | neuber | nebo glinka, none | EN, EC |
| `en_mean_stress` | swt | nebo morrow, none | EN; EC s `brown_miller` |
| `en_estimate` | none | nebo uniform_material_law | EN, EC |
| `sequence_memory` | 1 | 1 = na pořadí zatížení záleží; 0 = každý cyklus samostatně | EN |

Materiálová data křivek (`fatigue_*`, `en_*`) a výsledková pole patří FEABu, projekt je tedy drží i bez modulu. Hesla mají
stejnou podobu jako [metody FEABu](../../../docs/methods/README.md).

## fatigue

### Účel
Vysokocyklová únava modelu MKP: poškození, životnost a součinitel bezpečnosti k napětí v každém uzlu. Zdroj `static` dá únavu
podle Wöhlerovy křivky z průběhu zatížení, zdroj `random_vibration` spektrální únavu za dobu působení.

### Metoda
Průběh zatížení (zdroj `static`): každý stav únavové analýzy je jeden blok zatížení. Kanál `load_history` dává součinitel f_i(t)
statického stavu i (`load_case`):
- `shape` table: body `points` (čas, součinitel), mezi nimi lineárně, mimo ně platí krajní hodnoty;
- `shape` sine: `mean` + `amplitude` sin(2 pi `cycles` t / `duration` + `phase_deg`);
- `scale` (výchozí 1) násobí celý kanál. Několik kanálů na jednom stavu se sčítá.

Napětí v uzlu je superpozice lineárních statických napětí S_i:

```
sigma(t) = sum_i f_i(t) S_i
```

1. Ekvivalentní napětí se znaménkem: `signed_von_mises` = von Mises se znaménkem hlavního napětí s největší absolutní hodnotou;
   `max_principal` = toto hlavní napětí. Hlavní napětí dává uzavřený vzorec Smithe [12].
2. Počítání cyklů rainflow: tříbodová metoda ASTM E1049-85 [1] na bodech obratu. Zbytek se počítá jako půlcykly, takže průběh ze
   2 bodů dá jeden půlcyklus. Opakovaný blok (`closed_blocks` 1) se nejprve pootočí tak, aby začínal a končil v největší
   absolutní hodnotě; potom se každý cyklus uzavře.
3. Střední napětí s_m [4, 5], jen tahové (tlakové střední napětí nedává výhodu); s_a = amplituda cyklu.
4. Wöhlerova křivka v amplitudách (Basquin se zlomem [3]) a součet poškození podle Minera [2].

```
Goodman:  s = s_a / (1 - s_m / Rm)          Gerber:  s = s_a / (1 - (s_m / Rm)^2)
N = N_D (S_D / s)^k     pro s >= S_D
N = N_D (S_D / s)^k2    pod S_D;  k2 = 0: mez únavy, bez poškození
D = sum n_i / N_i  na blok              životnost = 1 / D  bloků
```

Bezpečnost = násobek napětí (amplitud i středních hodnot zároveň), při kterém `blocks` opakování dá D = 1.

Náhodné kmitání (zdroj `random_vibration`): zdroj uchová spektrální momenty procesu ekvivalentního napětí podle von Misese dle
Preumonta a Piéforta [8]. Je to stejná kvadratická forma jako Segalmanovo RMS, takže m_0 = rozptyl napětí podle von Misese.

```
m_p = integrál f^p G_vm(f) df,  p = 0, 1, 2, 4      G_vm = stopa(Q G_sigma)
nu_0 = sqrt(m2 / m0)  průchody nulou                nu_p = sqrt(m4 / m2)  vrcholy
gamma = m2 / sqrt(m0 m4)  nepravidelnost
```

- Úzké pásmo (Bendat [7]): Rayleighovy amplitudy s četností nu_0. Bez zlomu, se sigma = sqrt(m0) a dobou působení T:

```
E[D] = nu_0 T / C (sqrt(2) sigma)^k Gamma(1 + k / 2),   C = N_D S_D^k
```

- Dirlik [6]: amplitudy Z = s / sqrt(m0) s četností nu_p, s koeficienty D1, D2, D3, Q, R podle [6, 10] a hustotou

```
p(Z) = D1 / Q e^(-Z / Q) + D2 Z / R^2 e^(-Z^2 / (2 R^2)) + D3 Z e^(-Z^2 / 2)
```

- Integrály přes obě větve Wöhlerovy křivky jsou přesné (regularizované neúplné funkce gama).
- Bezpečnost = násobek napětí, při kterém je poškození za dobu působení rovno 1.

### Proč tato volba
- Superpozice statických stavů je pro lineární model přesná a rychlá: jedno statické řešení na stav, libovolný průběh.
- Se znaménkem převládajícího hlavního napětí se cyklus tah-tlak počítá s plným rozkmitem. Čistý smyk nemá určené znaménko: pro
  smyk a neproporcionální zatížení použijte [fatigue_critical_plane](#fatigue_critical_plane).
- Rainflow je standardní metoda [1].
- Dirlik [6] je obecná metoda pro širokopásmové procesy [9, 10]. Vzorec pro úzké pásmo slouží k porovnání: pro úzkopásmový proces
  je přesný, pro širokopásmový na straně bezpečnosti.
- Čtyři momenty na uzel místo PSD napětí šetří paměť.

### Vnitřní postup
Modul `feab_fatigue/analysis.py`; nastavení: [tabulka výše](#únava-feab-fatigue).

Wöhlerova křivka materiálu:
- Zadaná: `fatigue_SD`, `fatigue_ND` (1e6), `fatigue_k`, `fatigue_k2` (0).
- `fatigue_SD` 0: ODHAD z Rm, jen pro oceli (E >= 150 000 MPa) [4]. Výsledek má varování.
  - S_e' = 0.5 Rm při 1e6 cyklech (700 MPa pro Rm > 1400 MPa), pod ní mez únavy;
  - 0.9 Rm při 1e3 cyklech, mezi oběma body přímka v log-log.
- `marin` násobí S_D [4]. U odhadu zůstane bod 0.9 Rm při 1e3 a sklon se přizpůsobí.
- [Materiály závislé na teplotě](../../../docs/methods/cs/kernel.md#temperature_dependent_material): korekce na střední napětí a
  odhad berou Rm při teplotě uzlu v nejteplejším statickém stavu. Zadaná křivka se nemění (varování).

Průběh zatížení:
- Časové body: body tabulky a u sinu 24 bodů na cyklus plus přesné vrcholy. Sinus delší než 83 333 cyklů se odmítne: zadejte
  méně cyklů a více opakování (`blocks`).
- `refine` > 1 přidá body do každého intervalu: ekvivalent neproporcionální dráhy může mít bod obratu mezi dvěma body.
- Kanály jednoho statického stavu (proporcionální zatížení): eq(f S) = f eq(S), takže se f(t) spočítá jednou a v uzlu se jen
  přenásobí. Kanály více stavů: průběh ekvivalentu se počítá v každém uzlu.
- Bezpečnost: půlení intervalu na relativních 1e-12; nad 1e6: nekonečno.

Náhodné kmitání:
- Bezpečnost: hledání v logaritmu násobku na [1e-6, 1e6]; nad ním: nekonečno.
- Souhrn uvádí v uzlu s největším RMS napětí podle von Misese 3 sigma, Re a podíl poškození pro úzké pásmo od amplitud nad 3
  sigma, Q(1 + k / 2, 4.5).

Styk materiálů: v uzlu se posoudí každý materiál a zůstane horší výsledek (největší poškození, potom nejmenší bezpečnost). Se
zdrojem `static` má každý materiál své vlastní napětí, ne průměr obou dílů.

| `source` | Výsledková pole |
|---|---|
| `static` | `damage` (na blok), `total_damage` (blocks x damage), `life_blocks`, `safety`, `amplitude_MPa` |
| `random_vibration` | `damage` (metodou `spectral_method`), `damage_dirlik`, `damage_narrow_band`, `life_s`, `safety`, `vm_rms_MPa`, `zero_crossing_Hz`, `peak_rate_Hz`, `irregularity` |

Souhrn uvádí nejhorší uzly se souřadnicemi a použité Wöhlerovy křivky.

Návrhové součinitele kosmických norem [11] (například součinitel životnosti) se nepoužijí: zahrňte je do `blocks` nebo
`exposure_s`.

### Kontroly
FEAB odmítne:
- zdroj, který není `static` ani `random_vibration`, nebo má jinou síť či jiné materiály;
- únavový stav bez kanálu, kanál neznámého statického stavu, `load_history` v jiném typu analýzy;
- korekci na střední napětí bez Rm každého materiálu;
- `fatigue_SD` bez `fatigue_k` > 0; odhad bez Rm nebo pro materiál, který není ocel;
- spektrální: `exposure_s`, které není nad 0, `equivalent` jiný než signed_von_mises, kanály `load_history`.

Varování:
- **Ztracený obrat smyku: poškození je příliš malé, použijte `critical_plane`.** S kanály více stavů může ekvivalent se znaménkem
  obrat smyku ztratit. FEAB porovná jeho amplitudu s polovinou ekvivalentu největšího rozdílu napětí mezi dvěma časy. Varování
  přijde pod 90 % v uzlu, kde je tato hodnota nad 20 % své největší hodnoty v modelu.
- Odhadnutá Wöhlerova křivka.
- Spektrální: napětí podle von Misese 3 sigma nad Re (lineární odhad tam neplatí); více než 5 % poškození pro úzké pásmo od
  amplitud nad 3 sigma (zkušební buzení oříznuté na 3 sigma dá menší poškození).

### Ověření
`modules/feab-fatigue/tests/test_fatigue.py`:

| Úloha | Výsledek | Mez |
|---|---|---|
| Příklad průběhu z ASTM E1049 [1] | rozkmity 3 (0.5), 4 (1.5), 6 (0.5), 8 (1.0), 9 (0.5); uzavřený blok +-1 = jeden celý cyklus | přesně |
| 200 náhodných průběhů | stejné cykly jako balík `rainflow` | |
| Rovnoměrných 100 MPa, +-1, 1000 bloků | D = 1 / N(100), neuzavřený blok polovina; bezpečnost 0.8 x 1000^0.2 | 1e-12; 1e-9 |
| 0 -> 100 MPa, Rm 400: Goodman, Gerber, bez korekce | ruční výpočet | 1e-12 |
| Dva stavy, neproporcionálně | reference v numpy (eigvalsh, spočtené cykly, Miner) | 1e-9 |
| Dva poloviční kanály na jednom stavu | jeden kanál | 1e-12 |
| Sinus s 5 cykly | D = 5 / N; jednoosý stav: max principal = von Mises se znaménkem | 1e-9 |
| Odhad z Rm | N(0.9 Rm) = 1e3, i s Marinovým součinitelem | |
| Dvouvrcholová PSD, úzké pásmo a Dirlik | životnosti FLife 2.2.2 [10], nezávislá implementace | 1e-9 |
| Odezva oscilátoru, gamma 0.994 | úzké pásmo = uzavřený vzorec; Dirlik / úzké pásmo 0.994; bezpečnost D^(-1/k) | 1e-12; 1 %; 1e-9 |
| Konzola na vibračním stole, každý uzel | m_0 = (RMS podle von Misese)^2; poškození pro úzké pásmo = uzavřený vzorec | 1e-12; 1e-10 |
| Totéž, širokopásmový uzel, gamma 0.31 | Dirlik / úzké pásmo 0.79 | |

`test_fatigue_in_the_program.py`: vlastní napětí každého materiálu na styku, odhad z Rm(T), ztracený obrat smyku.

### Zdroje
1. ASTM E1049-85 (potvrzeno 2017): Standard Practices for Cycle Counting in Fatigue Analysis. ASTM International. (text normy neověřen; hodnoty příkladu jsou hodnoty z dokumentace balíku `rainflow`)
2. M. A. Miner: Cumulative damage in fatigue. Journal of Applied Mechanics 12, A159-A164, 1945.
3. O. H. Basquin: The exponential law of endurance tests. Proceedings ASTM 10, 625-630, 1910. (neověřeno)
4. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 10. vydání. McGraw-Hill, 2015, kapitola 6 (odhad meze únavy, bod při 10^3 cyklech f Sut s f = 0.9 jako jednoduchá hodnota, Marinovy součinitele, přímky Goodman a Gerber). (neověřeno proti stránkám knihy)
5. J. Goodman: Mechanics Applied to Engineering. Longmans, Green, 1899; W. Gerber: Bestimmung der zulässigen Spannungen in Eisen-Constructionen. Zeitschrift des Bayerischen Architekten- und Ingenieur-Vereins 6, 1874. (neověřeno)
6. T. Dirlik: Application of computers in fatigue analysis. Disertační práce, University of Warwick, 1985. (neověřeno; vzorce jsou porovnány s FLife [10])
7. J. S. Bendat: Probability functions for random responses: prediction of peaks, fatigue damage, and catastrophic failures. NASA CR-33, 1964. (neověřeno)
8. A. Preumont, V. Piéfort: Predicting random high-cycle fatigue life with finite elements. Journal of Vibration and Acoustics 116 (2), 245-248, 1994. (neověřeno)
9. A. Halfpenny: A frequency domain approach for fatigue life estimation from finite element analysis. Key Engineering Materials 167-168, 401-410, 1999. (neověřeno)
10. J. Slavič, M. Mršnik, M. Česnik, J. Javh, M. Boltežar: Vibration Fatigue by Spectral Methods. Elsevier, 2021; program FLife 2.2.2 (https://github.com/ladisk/FLife), použitý při ověření.
11. NASA-STD-5001B: Structural Design and Test Factors of Safety for Spaceflight Hardware; ECSS-E-ST-32-01C: Fracture control. Jen pro informaci, nepoužito. (neověřeno)
12. O. K. Smith: Eigenvalues of a symmetric 3 x 3 matrix. Communications of the ACM 4 (4), 168, 1961.

## fatigue_critical_plane

### Účel
Víceosá vysokocyklová únava, volba analýzy [fatigue](#fatigue) s průběhem zatížení. Použijte ji pro smyk, pro kombinaci tahu a
krutu a pro neproporcionální zatížení: ekvivalentní napětí se znaménkem tam nemá jasné znaménko. K výsledkům přidá normálu
kritické roviny.

### Metoda
Průběh napětí sigma(t) je stejný jako ve [fatigue](#fatigue). V rovině s jednotkovou normálou n a osami e1, e2:

```
sigma_n(t) = n . sigma(t) n                      normálové napětí
tau(t) = sigma(t) n - sigma_n(t) n               vektor smyku v rovině
tau_d(t) = tau(t) . d                            průmět do směru v rovině
d = cos(theta) e1 + sin(theta) e2,  theta v [0, pi)
```

Amplituda smyku tau_a: rainflow spočítá každý z `cp_directions` průmětů, rozhoduje směr s největším poškozením. Pro eliptickou
dráhu smyku to dá hlavní poloosu [3].

Findley [1] (`cp_criterion` findley), pro každý cyklus smyku:

```
f = tau_a + k sigma_n,max                        sigma_n,max = největší normálové napětí v rovině za blok
k = (2 - s) / (2 sqrt(s - 1))                    s = f_-1 / t_-1 = cp_ratio, 1 < s <= 2 [2]
lambda = (k + sqrt(1 + k^2)) / 2                 f / lambda vstupuje do jednoosé Wöhlerovy křivky
```

- s je poměr mezí únavy v tahu a v krutu.
- Souměrně střídavý jednoosý tah sigma_a dá f / lambda = sigma_a; čistý krut tau_a dá s tau_a.

Normálové napětí (`cp_criterion` normal): rainflow sigma_n(t) s korekcí `mean_stress`. Při jednoosém zatížení je to metoda
největšího hlavního napětí.

Kritická rovina je rovina s největším poškozením podle Minera na blok. Bezpečnost = násobek napětí, při kterém `blocks` opakování
dá v této rovině D = 1.

### Proč tato volba
- Únavové trhliny vznikají v rovinách s velkým smykovým nebo normálovým napětím. Metoda posuzuje tyto roviny, takže nemá problém
  se znaménkem ve smyku a sleduje otáčející se hlavní směry [2].
- Findley je běžné kritérium pro houževnaté kovy ve vysokocyklové únavě [2]. Kritérium normálového napětí se hodí pro křehké
  materiály a kontroluje jednoosou mez.
- Průmět do směrů je spolehlivý pro libovolnou dráhu zatížení. Chyba amplitudy smyku je před zpřesněním nejvýše
  1 - cos(pi / (2 cp_directions)), 0.4 % pro 18 směrů.
- Hledání se zpřesněním najde maximum asi na 1e-5 rad. Prostá síť by k tomu potřebovala asi 10^10 rovin.

### Vnitřní postup
Jádro `feab_fatigue/critical_plane.py`; nastavení: [tabulka výše](#únava-feab-fatigue).
1. Výchozí normály: `cp_planes` normál Fibonacciho mřížky na polokouli (pro 100 asi 14 stupňů od sebe) a tři hlavní směry v
   okamžiku největší normy napětí.
2. Hodnocení roviny: poškození na blok. Kde žádný cyklus nepoškozuje (pod mezí únavy), je hodnocení -1 / amplituda, takže hledání
   i tak jde k největší amplitudě.
3. Nejlepších `cp_candidates` normál, které jsou od sebe víc než dvojnásobek rozteče mřížky, se zpřesní hledáním podle vzoru: 8
   sousedů pod úhlem h, vezme se nejlepší. Bez zlepšení se h zmenší na polovinu, od rozteče mřížky až na 1e-3 rad.
4. Nejlepší rovina se zpřesní až na 1e-5 rad. V ní metoda zlatého řezu (40 kroků) zpřesní směr smyku v rozmezí +-pi /
   cp_directions kolem nejlepšího směru.

- Pole: jako se zdrojem `static` a normála roviny `plane_nx`, `plane_ny`, `plane_nz` (znaménko: n_z >= 0). Souhrn uvádí k, lambda,
  s a počet rovin a směrů.
- Čas pro 8 281 uzlů, dva neproporcionální kanály, 103 časových bodů, 8 vláken: Findley asi 6 s, kritérium normálového napětí asi
  0.9 s, von Mises se znaménkem 0.1 s.

### Kontroly
- `cp_ratio` v (1, 2]; `cp_planes` >= 10, `cp_directions` >= 4, `cp_candidates` >= 1.
- Findley a kritérium normálového napětí potřebují zdroj `static` a `life_model` stress_life. Kritéria fatemi_socie a brown_miller
  potřebují strain_life: [fatigue_strain_critical_plane](#fatigue_strain_critical_plane).
- Kritérium normálového napětí s korekcí na střední napětí potřebuje Rm každého materiálu.

### Ověření
`modules/feab-fatigue/tests/test_fatigue_critical_plane.py`:

| Úloha | Výsledek | Mez |
|---|---|---|
| s = 2; s = sqrt(3) | k = 0; krut / tah sqrt(1 + k^2) / lambda = s | 1e-14 |
| +-100 MPa v ose x a z, Findley | amplituda 100 MPa; poškození 1 / N(100) | 1e-8; 1e-7 |
| Totéž, kritérium normálového napětí | max principal; normála roviny = hlavní směr | 1e-12 |
| Krut tau = +-60 MPa, s = sqrt(3) a 1.5 | Findley s tau_a; sklon roviny atan(k) / 2; normálové napětí tau_a | 1e-8 |
| sigma sin(wt) s tau cos(wt), tři dvojice amplitud | analytická reference testu: odchylka 3e-11 | 1e-3 |
| Bezpečnost | (1 / (blocks D))^(1 / k) | 1e-9 |
| Kvádr MKP v rovnoměrném tahu | normálové napětí = max principal v každém uzlu, amplituda podle Findleyho 100 MPa, normála roviny z | 1e-9 |

Analytická reference úlohy s fázovým posunem: harmonické normálové napětí, hlavní poloosa elipsy smyku, hustá síť rovin a místní
optimalizace.

### Zdroje
1. W. N. Findley: A theory for the effect of mean stress on fatigue of metals under combined torsion and axial load or
   bending. Journal of Engineering for Industry 81, 301-306, 1959. (neověřeno)
2. D. F. Socie, G. B. Marquis: Multiaxial Fatigue. SAE International, 2000 (kritéria kritické roviny, vztah k a poměru
   mezí únavy). (neověřeno proti stránkám knihy)
3. I. V. Papadopoulos, P. Davoli, C. Gorla, M. Filippini, A. Bernasconi: A comparative study of multiaxial high-cycle
   fatigue criteria for metals. International Journal of Fatigue 19 (3), 219-235, 1997 (amplituda smyku
   neproporcionální dráhy). (neověřeno)
4. ASTM E1049-85 (potvrzeno 2017): Standard Practices for Cycle Counting in Fatigue Analysis (viz heslo `fatigue`).

## fatigue_strain_life

### Účel
Nízkocyklová a středněcyklová únava ve vrubech, kde místní napětí překročí mez kluzu. Volba analýzy [fatigue](#fatigue) s průběhem
zatížení. Převede lineárně pružné napětí MKP na místní pružně-plastickou deformaci a životnost určí z křivky deformace-životnost
materiálu.

### Metoda
Průběh ekvivalentního napětí e(t) se sestaví a spočítá metodou rainflow jako ve [fatigue](#fatigue). e je fiktivní pružné napětí.

Cyklická křivka napětí-deformace (Ramberg-Osgood). Větev hysterezní smyčky je zdvojená křivka (Masing), takže amplitudy cyklu leží
přímo na cyklické křivce:

```
eps = sigma / E + (sigma / K')^(1 / n')
```

Pravidlo pro vrub (`notch`) z pružné amplitudy e_a = rozkmit / 2, zde e:

```
neuber [3]:         sigma eps = e^2 / E
glinka (ESED) [4]:  sigma^2 / (2 E) + sigma / (n' + 1) (sigma / K')^(1 / n') = e^2 / (2 E)
none:               sigma = e  (napětí MKP je místní napětí), eps z křivky
```

Paměť posloupnosti (`sequence_memory` 1) [2, 9, 10, 11]: místní dráha napětí-deformace sleduje body obratu e(t).
- První zatížení jde po cyklické křivce od nuly.
- Každý obrat začne zdvojenou větev v posledním bodě obratu e_r. Pravidlo pro vrub se použije na přírůstek větve:

```
d_e = e - e_r      d_sigma = 2 sigma(d_e / 2)      d_eps = 2 eps(d_sigma / 2)
```

- Když větev dojde do bodu, kde začala dřívější smyčka, smyčka se uzavře. Dráha pokračuje po větvi, ze které přišla, jako by
  smyčka nebyla. Za největším dosavadním |e| je dráha opět na cyklické křivce.
- Uzavřené smyčky jsou cykly rainflow průběhu e (stejná podmínka uzavření). Každý cyklus má tedy svou smyčku s amplitudou
  deformace eps_a (polovina rozkmitu deformace), sigma_max a sigma_m = (sigma_max + sigma_min) / 2.
- Malé cykly po tahovém přetížení leží níž než na cyklické křivce od nuly (tlakové zbytkové napětí ve vrubu), po tlakovém
  přetížení výš.

Bez paměti (`sequence_memory` 0) se každý cyklus posoudí samostatně. Krajní bod s větším |e| leží na cyklické křivce od nuly,
druhý je od něj vzdálen o místní rozkmit napětí. Při stálé amplitudě dají oba postupy stejný výsledek.

Životnost v půlcyklech 2N (Coffin-Manson-Basquin) [1, 2] s korekcí `en_mean_stress`:

```
none:        eps_a = sigma'_f / E (2N)^b + eps'_f (2N)^c
morrow [5]:  eps_a = (sigma'_f - sigma_m) / E (2N)^b + eps'_f (2N)^c
swt [6]:     sigma_max eps_a = sigma'_f^2 / E (2N)^(2b) + sigma'_f eps'_f (2N)^(b+c),  bez poškození pro sigma_max <= 0
```

SWT = Smith-Watson-Topper. Poškození, životnost a bezpečnost: jako ve [fatigue](#fatigue), bezpečnost k pružnému napětí.

### Proč tato volba
- Když napětí ve vrubu kovového dílu překročí mez kluzu, rozhoduje o životnosti místní deformace. Metoda lokálních deformací je
  pro tento případ standardní metoda [2, 7].
- Pravidla pro vrub dají místní deformaci z jednoho lineárního výpočtu MKP; nelineární není nutný. Neuber je na straně bezpečnosti
  (větší deformace), Glinka dá menší deformaci [4, 7].
- SWT je obvyklá korekce na střední napětí pro většinu kovů. Morrow se hodí pro oceli při převážně tlakovém zatížení [7].
- Parametry materiálu jsou vstupy. Jednotný materiálový zákon [8] je jen odhad pro první kontrolu.
- Paměť posloupnosti je standardní postup pro proměnnou amplitudu [2, 9, 10, 11]: korekce na střední napětí potřebují místní
  střední napětí smyčky, a to závisí na jejím místě v průběhu.

### Vnitřní postup
Jádro `feab_fatigue/strain_life.py`; nastavení: [tabulka výše](#únava-feab-fatigue).

| Pole materiálu | Značka |
|---|---|
| `en_sigma_f`, `en_b` | sigma'_f [MPa], b |
| `en_eps_f`, `en_c` | eps'_f, c |
| `en_K`, `en_n` | K' [MPa], n'; 0 = ze slučitelnosti křivek: n' = b / c, K' = sigma'_f / eps'_f^n' |

`en_estimate` uniform_material_law s `en_sigma_f` 0: jednotný materiálový zákon Bäumela a Seegera [8] z Rm a E. Výsledek má
varování (ODHAD). Materiál závislý na teplotě bere Rm a E při teplotě uzlu.

| Materiál | sigma'_f | b | eps'_f | c | K' | n' |
|---|---|---|---|---|---|---|
| ocel (E >= 150 000 MPa) | 1.5 Rm | -0.087 | 0.59 psi | -0.58 | 1.65 Rm | 0.15 |
| slitiny hliníku a titanu | 1.67 Rm | -0.095 | 0.35 | -0.69 | 1.61 Rm | 0.11 |

psi = 1 pro Rm / E <= 0.003, jinak 1.375 - 125 Rm / E.

- Místní napětí: Newtonova metoda s ohraničením na [0, e] na relativních 1e-15. Životnost: stejná metoda na log10(2N) v [0, 30] na
  1e-14. Nad 1e30 půlcyklů: bez poškození; pod jedním půlcyklem: 2N = 1.
- Dráha není úměrná napětí, proto ji hledání bezpečnosti přepočte pro každý násobek.
- Pole: jako `fatigue` se zdrojem `static`, místo `amplitude_MPa` je `strain_amplitude` (největší amplituda místní deformace).
  Souhrn uvádí parametry každého materiálu (`en_parameters`).
- Čas pro 8 281 uzlů, dva neproporcionální kanály, 103 časových bodů: asi 0.5 s.

Předpoklady:
- ustálená cyklická křivka od prvního cyklu: bez cyklického zpevnění a změkčení;
- bez ratchetingu a relaxace středního napětí nad rámec Masingových větví;
- pravidlo pro vrub platí na každou větev s jednoosým ekvivalentním napětím e; víceosý stav ve vrubu se nesleduje.

### Kontroly
- Zadané `en_sigma_f`: `en_b` < 0, `en_eps_f` > 0, `en_c` < 0. E > 0 vždy. Bez parametrů a bez odhadu: chyba.
- Odhad potřebuje Rm.
- Metoda lokálních deformací potřebuje zdroj `static`. S `equivalent` critical_plane bere jen fatemi_socie a brown_miller.
- Varování o ztraceném obratu smyku ([fatigue](#fatigue)) přijde i zde. Pomůže
  [fatigue_strain_critical_plane](#fatigue_strain_critical_plane), ne Findley.

### Ověření
`modules/feab-fatigue/tests/test_fatigue_strain_life.py`:

| Úloha | Výsledek | Mez |
|---|---|---|
| 2N od 10 do 1e9; bez korekce, Morrow, SWT | deformace z rovnice dá zpět 2N | 1e-10 |
| Neuber a Glinka, n' = 1; n' = 0.15 | uzavřený vzorec e / sqrt(1 + E / K'); kořen scipy brentq, deformace podle Glinky < podle Neubera | 1e-13; 1e-12 |
| Souměrně střídavý cyklus; míjivý cyklus | střední napětí 0; e / 2 | |
| Jednotný materiálový zákon | parametry oceli (i psi nad Rm / E = 0.003) a slitiny hliníku; K', n' slučitelné | |
| Kvádr MKP, zvoleno 2N = 1e5, amplituda z křivky | životnost 5e4 cyklů v každém uzlu; bezpečnost | 1e-8 |
| +-600 MPa pružně, slučitelné křivky, Neuber a Glinka | SWT = Morrow | 1e-9 |
| 0 -> 500 MPa | poškození podle Morrowa a SWT = rovnice řešené metodou brentq | 1e-9 |
| Stálá amplituda, libovolné střední napětí, pravidlo pro vrub a korekce | s pamětí = bez paměti | 1e-10 |
| 0 -> 800 -> 200 -> 500 -> 200 -> -800 -> 800, Neuber, K' 1200, n' 0.15 | místní napětí a deformace v každém bodě obratu = ruční výpočet | 1e-11 |
| Smyčky příkladu ASTM E1049 po indexech | spočtené cykly | přesně |
| 20 malých cyklů 200 <-> 500 po špičce 800 a před -800 | s pamětí menší poškození (SWT i Morrow), zrcadlový průběh větší; obě = ruční výpočet | 1e-9 |
| Nastavení `sequence_memory` 1 a 0 ve FEABu | po přetížení menší poškození, při stálé amplitudě stejné | |

### Zdroje
1. O. H. Basquin: The exponential law of endurance tests. Proceedings ASTM 10, 625-630, 1910; L. F. Coffin: A study of
   the effects of cyclic thermal stresses on a ductile metal. Transactions ASME 76, 931-950, 1954; S. S. Manson:
   Behavior of materials under conditions of thermal stress. NACA TN 2933, 1953. (neověřeno)
2. N. E. Dowling: Mechanical Behavior of Materials, 4. vydání. Pearson, 2013, kapitola 14 (deformační přístup,
   Neuberovo pravidlo, korekce na střední napětí). (neověřeno proti stránkám knihy)
3. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. Journal of Applied Mechanics 28, 544-550, 1961. (neověřeno)
4. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Materials Science and
   Engineering 50, 93-100, 1981. (neověřeno)
5. J. Morrow: Fatigue properties of metals. Oddíl 3.2 knihy Fatigue Design Handbook, SAE, 1968. (neověřeno)
6. K. N. Smith, P. Watson, T. H. Topper: A stress-strain function for the fatigue of metals. Journal of Materials,
   JMLSA 5 (4), 767-778, 1970. (neověřeno)
7. R. I. Stephens, A. Fatemi, R. R. Stephens, H. O. Fuchs: Metal Fatigue in Engineering, 2. vydání. Wiley, 2001.
   (neověřeno)
8. A. Bäumel, T. Seeger: Materials Data for Cyclic Loading, Supplement 1. Elsevier, 1990 (jednotný materiálový zákon).
   (neověřeno proti originálu; hodnoty podle sekundární literatury)
9. R. M. Wetzel (editor): Fatigue Under Complex Loading: Analyses and Experiments. SAE AE-6, 1977 (metoda lokálních
   deformací, paměť hysterezních smyček). (neověřeno)
10. D. F. Socie, G. B. Marquis: Multiaxial Fatigue. SAE International, 2000 (proměnná amplituda, počítání cyklů a
    paměť materiálu). (neověřeno)
11. R. W. Landgraf, F. D. Richards, N. R. LaPointe: Fatigue life predictions for a notched member under complex load
    histories. In [9], 95-106, 1977; S. D. Downing, D. F. Socie: Simple rainflow counting algorithms. International
    Journal of Fatigue 4 (1), 31-40, 1982. (neověřeno)

## fatigue_strain_critical_plane

### Účel
Víceosá nízkocyklová a středněcyklová únava, volba analýzy [fatigue](#fatigue) s průběhem zatížení. Použijte ji pro smyk a pro
neproporcionální zatížení ve vrubech, kde místní deformace překročí pružnou oblast. K výsledkům přidá největší amplitudu smykové
deformace a normálu kritické roviny.

### Metoda
Průběh napětí sigma(t) je stejný jako ve [fatigue](#fatigue) (lineárně pružná napětí MKP).

1. Ekvivalentní pružná amplituda e = polovina největšího rozkmitu von Mises přes všechny dvojice časových bodů bloku.
2. Pravidlo pro vrub z [fatigue_strain_life](#fatigue_strain_life) na e dá místní ekvivalentní amplitudu s a amplitudu plastické
   deformace ep = (s / K')^(1 / n').
3. Tenzor místní deformace. PŘEDPOKLAD: proporcionální zatížení, zjednodušení v duchu Hoffmanna a Seegera [6].

   ```
   místní napětí     L(t) = (s / e) sigma(t)
   místní deformace  = Hooke z L(t) (E, nu) + 3/2 p dev(L(t)),   p = ep / s   (tečení J2, plastické Poissonovo číslo 1/2 [5])
   ```

   Jednoosé zatížení dá amplitudy z `fatigue_strain_life`. Čistý smyk dá tau = s / sqrt(3) a plastickou smykovou deformaci
   sqrt(3) ep.
4. V rovině s normálou n: normálová deformace eps_n(t), místní normálové napětí sigma_n(t) a inženýrská smyková deformace
   gamma_d(t) ve směru d.
5. Kritická rovina = rovina a směr největší amplitudy smykové deformace gamma_a = (max - min) / 2 průběhu gamma_d(t) [1, 2, 4].

Shody: stejnou největší amplitudu může mít několik rovin. Rozhoduje ta s největším poškozením. Roviny shody plynou z rozhodujícího
rozkmitu deformace (eps v čase maxima minus eps v čase minima):
- dvě roviny jeho největšího smyku;
- kužel rovin, když se dvě jeho hlavní hodnoty rovnají (rozkmit podobný jednoosému).

Životnost každého cyklu rainflow průběhu gamma_d(t):

```
fatemi_socie [1]:     gamma_a (1 + k sigma_n,max / sigma_y) = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0
                      G = E / (2 (1 + nu))
brown_miller [2, 3]:  gamma_a + S d_eps_n = A (sigma'_f - 2 sigma_n,m) / E (2N)^b + B eps'_f (2N)^c
                      A = (1 + nu) + (1 - nu) S,   B = 1.5 + 0.5 S
```

- Brown-Miller je případ A se členem sigma_n,m podle Morrowa [4]. Pro nu = 0.3 je A = 1.3 + 0.7 S [4]. S = 0.5 dá obvyklý tvar

```
d_gamma / 2 + d_eps_n / 2 = 1.65 sigma'_f / E (2N)^b + 1.75 eps'_f (2N)^c
```

- Hodnoty bloku v rovině: sigma_n,max = největší místní normálové napětí, sigma_n,m = střed jeho krajních hodnot, d_eps_n =
  rozkmit normálové deformace.
- Poškození, životnost a bezpečnost: jako ve [fatigue](#fatigue), bezpečnost k pružnému napětí.

### Proč tato volba
- Při smyku a neproporcionálním zatížení vznikají trhliny v rovinách velké smykové deformace. Normálové napětí nebo deformace v
  této rovině trhlinu otevírá a urychluje její růst. Obě kritéria používají tyto veličiny [1, 2, 4].
- Fatemi-Socie se hodí pro materiály, které se porušují smykovými trhlinami. Jeho člen normálového napětí zahrne střední napětí
  i přídavné zpevnění při neproporcionálním zatížení [1, 4].
- Brown-Miller používá normálovou deformaci a hodí se pro houževnaté kovy [2, 4]. S konstantami výše dá jednoosé zatížení přesně
  jednoosou křivku deformace-životnost: pružné a plastické členy si odpovídají jeden po druhém (nu_e = nu, nu_p = 0.5). Stačí mu
  proto osové parametry deformace-životnost.
- Pravidlo pro vrub dá místní deformaci z jednoho lineárního výpočtu MKP, bez nelineárního výpočtu a bez modelu cyklické
  plasticity. Cenou je předpoklad proporcionality (viz Kontroly).

### Vnitřní postup
Jádro `feab_fatigue/strain_critical_plane.py`; nastavení: [tabulka výše](#únava-feab-fatigue).

`en_mean_stress` u Brown-Millera: morrow = se členem podle Morrowa, none = bez něj; swt (výchozí) se nahradí morrow s varováním.
Fatemi-Socie ho nepoužívá.

Materiál: osová pole (nebo `en_estimate`) z [fatigue_strain_life](#fatigue_strain_life) a

| Pole | Značka | 0 nebo nezadáno |
|---|---|---|
| `en_tau_f`, `en_b0` | tau'_f, b0 | ODHAD podle von Misese: sigma'_f / sqrt(3), b (varování) |
| `en_gamma_f`, `en_c0` | gamma'_f, c0 | ODHAD podle von Misese: sqrt(3) eps'_f, c (varování) |
| `en_k_fs` | k ve Fatemi-Socie | 1.0, předpoklad (varování) |
| `en_sigma_y` | sigma_y | Re; bez Re cyklická smluvní mez kluzu 0.2 % K' 0.002^n' |
| `en_bm_s` | S v Brown-Millerovi | výchozí 0.5 |

U materiálu závislého na teplotě platí odhady i sigma_y = Re pro teplotu uzlu, stejně jako osové parametry; zadané hodnoty se
nemění.

- Hledání roviny: stejné jako ve [fatigue_critical_plane](#fatigue_critical_plane), na deformaci. Výchozí roviny navíc: šest rovin
  největšího smyku v čase největší normy deformace. Hodnocení roviny: největší amplituda smykové deformace přes směry.
- Roviny shody: pod 45 stupni mezi krajními hlavními směry rozhodujícího rozkmitu. Kužel (dvě hlavní hodnoty shodné do 1e-6
  rozpětí) se vzorkuje v 72 úhlech (5 stupňů) a zpřesní metodou zlatého řezu (40 kroků). Rovina shody má alespoň (1 - 1e-7)
  násobek amplitudy nalezené roviny.
- Bezpečnost: kritická rovina a směr návrhového zatížení se ponechají; pravidlo pro vrub a plasticita se pro každý násobek
  vyhodnotí znovu.
- Pole: jako `fatigue_critical_plane`, místo `amplitude_MPa` je `strain_amplitude` (největší amplituda inženýrské smykové
  deformace v kritické rovině). Souhrn uvádí `en_parameters`, `cp_strain_parameters` (s původem každého odhadu) a rovnici.
- Čas pro 8 281 uzlů, dva stavy, 97 časových bodů: asi 2.6 s. Roste s počtem dvojic T (T - 1) / 2 časových bodů T.

### Kontroly
- Kritéria potřebují zdroj `static` a `life_model` strain_life; se stress_life: chyba.
- Parametry: jako `fatigue_strain_life`; `en_b0`, `en_c0` <= 0, `en_bm_s` >= 0.
- Varování: odhadnuté smykové parametry a předpokládané k (Fatemi-Socie), SWT nahrazené Morrowem (Brown-Miller).

Omezení:
- Předpoklad proporcionality násobí celý tenzor napětí, i střední hodnotu, poměrem ekvivalentní amplitudy. **Při silně
  neproporcionálním zatížení může být skutečná místní deformace větší**: přídavné zpevnění se nemodeluje.
- Hodnoty bloku sigma_n,max, sigma_n,m a d_eps_n jsou přesné pro stálou amplitudu a na straně bezpečnosti pro proměnnou amplitudu.
- Postup si nepamatuje pořadí zatížení.

### Ověření
`modules/feab-fatigue/tests/test_fatigue_strain_cp.py` (referenční kořeny metodou scipy brentq):

| Úloha | Reference | Odchylka (mez) |
|---|---|---|
| +-e v z, tři amplitudy, všechna pravidla pro vrub, slučitelné křivky, Brown-Miller | jednoosá křivka deformace-životnost; gamma_a = (1 + nu) s / E + 1.5 ep pod 45 stupni | 1.9e-14 (1e-8) |
| Jednoosé zatížení, libovolná křivka, nu a S, Brown-Miller | A s / E + B ep = A sigma'_f / E (2N)^b + B eps'_f (2N)^c | (1e-8) |
| Jednoosé zatížení, Fatemi-Socie | rovina 45 stupňů, sigma_n,max = s / 2 | (1e-8) |
| Krut +-150, 350, 700 MPa, Neuber, Fatemi-Socie | gamma_a = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0; rovina x nebo z | 2.2e-14 (1e-8) |
| Totéž, Brown-Miller, eps_n = 0 | gamma_a = 1.65 sigma'_f / E (2N)^b + 1.75 eps'_f (2N)^c | 1.8e-14 (1e-8) |
| Tah sin(wt), smyk cos(wt) + střední hodnota, obě kritéria: amplituda | hledání hrubou silou v numpy | 2.2e-16 (1e-8) |
| Totéž: poškození | hledání hrubou silou v numpy | 1.9e-14 (1e-6) |
| Průběh násobený bezpečností | blocks D = 1 | (1e-8) |
| Kvádr MKP, +-600 MPa pružně, Neuber, Brown-Miller | `fatigue_strain_life` v každém uzlu, rovina pod 45 stupni k z | (1e-8) |

- Úlohy s fázovým posunem (90 stupňů, bez pravidla pro vrub, s plasticitou): převládá smyk, převládá tah s kuželem rovin shody,
  dvouosý tah. Hrubá síla na stejných vzorcích: hustá síť rovin s Nelder-Mead pro amplitudu, všechny dvojice vzorků pro roviny
  shody, hustá síť kužele pro poškození.
- Dále se testuje: člen podle Morrowa zvětší poškození míjivého cyklu; odhady, zadané parametry a varování.
- Neověřeno proti zkušebním datům materiálu: předpoklad proporcionální místní deformace při neproporcionálním zatížení
  (neověřeno).

### Zdroje
1. A. Fatemi, D. F. Socie: A critical plane approach to multiaxial fatigue damage including out-of-phase loading.
   Fatigue and Fracture of Engineering Materials and Structures 11 (3), 149-165, 1988. (neověřeno)
2. M. W. Brown, K. J. Miller: A theory for fatigue failure under multiaxial stress-strain conditions. Proceedings of
   the Institution of Mechanical Engineers 187, 745-755, 1973. (neověřeno)
3. F. A. Kandil, M. W. Brown, K. J. Miller: Biaxial low-cycle fatigue fracture of 316 stainless steel at elevated
   temperatures. Book 280, The Metals Society, London, 203-210, 1982 (konstanty A a B). (neověřeno)
4. D. F. Socie, G. B. Marquis: Multiaxial Fatigue. SAE International, 2000 (rovnice Fatemi-Socie a Brown-Miller,
   A = 1.3 + 0.7 S, B = 1.5 + 0.5 S, odhady smykových parametrů). (neověřeno proti stránkám knihy)
5. N. E. Dowling: Mechanical Behavior of Materials, 4. vydání. Pearson, 2013 (plasticita J2, plastické Poissonovo
   číslo 0.5). (neověřeno proti stránkám knihy)
6. M. Hoffmann, T. Seeger: A generalized method for estimating multiaxial elastic-plastic notch stresses and strains,
   Part 1: Theory. Journal of Engineering Materials and Technology 107, 250-254, 1985 (myšlenka ekvivalentního
   pravidla pro vrub; FEAB používá zjednodušený proporcionální tvar, ne publikovanou metodu). (neověřeno)
7. ASTM E1049-85 (potvrzeno 2017): Standard Practices for Cycle Counting in Fatigue Analysis (viz heslo `fatigue`).
