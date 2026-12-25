# Typy analýz

Jedno heslo pro každý klíč `feab.analyses.TYPES`. Nastavení a jejich výchozí hodnoty jsou `SETTINGS` každého modulu;
výchozí hodnota „povinné“ znamená, že se analýza bez hodnoty zastaví.

Typy se sítí běží ve výpočetním procesu (`feab.analyses.worker`): matice tento proces nikdy neopustí a neúspěšná
alokace rslab nebo zrušení ukončí jen výpočetní proces. Relace má jeden výpočetní proces pro všechna řešení; analýzy na
stejném modelu sdílejí tuhost, hmotnost a symbolickou analýzu ([řešiče: rslab](solvers.md#rslab)). Rámové typy (`frame_*`) síť nepotřebují a běží v hlavním procesu.

Typ `fatigue` je v modulu [feab-fatigue](../../../modules/feab-fatigue/docs/cs.md).

## static

### Účel
Lineární statická analýza těles: posuvy, napětí a reakce každého zatěžovacího stavu.

### Metoda
K u = F + f_th pro každý zatěžovací stav, s K volných stupňů volnosti ([jádro: constraint_elimination](kernel.md#constraint_elimination)).
Všechny zatěžovací stavy jsou sloupci jedné pravé strany a používají jeden rozklad.

Teplotně závislé materiály (`Material.temperature_table`): E, nu a sečnové alpha každého prvku při jeho střední teplotě T_ref + dT, jedna tuhost pro každé teplotní pole ([jádro: temperature_dependent_material](kernel.md#temperature_dependent_material)).

### Proč tato volba
Jeden rozklad pro všechny stavy je nejlevnější podoba lineárního výpočtu s více stavy: řešení jednoho stavu stojí mnohem méně než rozklad.
CalculiX rozkládá v každém kroku znovu; FEAB ne.

### Vnitřní postup
1. Sestavení K s vyloučenými podporami; předepsané hodnoty přejdou na pravou stranu.
2. Teplotní síly stavů se změnou teploty ([jádro: thermal_strain](kernel.md#thermal_strain)).
3. Jeden rozklad rslab s plánem paměti; jedno řešení všech sloupců se zpřesněním.
4. Dopočet napětí a vnitřních sil; reakce; kontrola rovnováhy.
Nastavení: `equilibrium_tol` 1e-6 (také u shell_static a twod_static). Předpoklady: lineárně pružný izotropní materiál, malé
posuvy.

### Kontroly
- Nerovnováha nad `equilibrium_tol` (výchozí 1e-6): `EquilibriumError`, bez výsledku; zpráva uvádí 3 uzly s největším
  reziduem (souřadnice, díl, podíl na celku). Když většinu nese pár uzlů, jde o místní vadu, obvykle ploché prvky
  (`mesh_degenerate` v kontrole nastavení), ne o příliš přísnou mez.
- Matice není pozitivně definitní (volné těleso, mechanismus): `SolverError`.
- Strukturální analýza bez podpory se odmítne před sestavením.

### Ověření
- `tests/test_static.py::test_uniform_tension_is_exact`: rtol 1e-9, reakce 1e-10.
- `tests/test_static.py::test_prescribed_displacement_and_two_cases`: dva stavy v jednom řešení, rtol 1e-9.
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: rel 1e-12, nerovnováha pod 1e-10.
- `tests/test_static.py::test_cantilever_tip_deflection`: teorie nosníku se smykem na 2 %.
- `tests/test_session.py::test_cantilever_in_worker` (slow, Gmsh): 2 %, nerovnováha pod 1e-8.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014. (neověřeno)
2. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## heat

### Účel
Ustálené vedení tepla: teploty, tepelný tok a tepelné toky okrajových podmínek.

### Metoda
(K + H) T = Q + h T_a integrál N dA + f_r(T), kde K je vodivost, H filmová matice a Q tepelná zatížení.
Bez sálání (f_r = 0) používají všechny zatěžovací stavy jeden rozklad.

Sálání do okolí [1, 2]: f_r,i = integrál N_i eps sigma (T_a^4 - T^4) dA, T v K
([jádro: radiation_film](kernel.md#radiation_film)). Je nelineární, a proto se každý zatěžovací stav řeší naší vlastní
Newtonovou iterací [3] kolem řešiče rslab: (K + H + H_r(T)) dT = r(T), H_r = integrál 4 eps sigma T^3 N N dA (tečná matice).
Zatěžovací stavy se nesčítají.

Teplotně závislá vodivost k(T) (`Material.temperature_table`): stejná smyčka se sečnovou (Picardovou) maticí K(T) sestavenou v každé iteraci ([jádro: temperature_dependent_material](kernel.md#temperature_dependent_material)).

### Proč tato volba
Úloha bez sálání je lineární a symetrická pozitivně definitní (s alespoň jednou předepsanou teplotou nebo jedním filmem),
takže ji vyřeší jeden rozklad rslab.
Se sáláním konverguje Newtonova metoda s přesnou tečnou maticí blízko řešení kvadraticky. Tečná matice je pro T > 0 K
symetrická pozitivně definitní, takže každou iteraci vyřeší rslab. Tečná matice má strukturu K: symbolická analýza se udělá
jednou a znovu se rozkládají jen hodnoty (`Factorization.refactor`, s pravidlem přesnosti a kontrolou inerce). Pravidlo vlastníka dovoluje vlastní iteraci kolem hotového
řešiče, ne vlastní řešič soustav rovnic.

### Vnitřní postup
- Okrajové podmínky (doména „support“): `temperature` (předepsaná, vyloučená), `convection` (film v matici),
  `radiation` (emisivita 0..1, teplota okolí (jímky) v °C; nelineární), `cavity_radiation` (sálání mezi plochami s činiteli
  osálání a stíněním, volitelně otevřené do vesmíru; nelineární, viz [jádro: cavity_radiation](kernel.md#cavity_radiation)).
- Zatížení stavu: `heat_flux` [W/m^2], `heat_flow` [W, rozdělený podle plochy], `heat_generation` [W v dílech, rovnoměrně v objemu],
  `solar_load` (slunce, [jádro: solar_load](kernel.md#solar_load)), `orbit_load` (oběžná dráha, modul [feab-space](../../../modules/feab-space/docs/cs.md)). Skořepiny: [skořepiny: shell_heat](shells.md#shell_heat).
- Nastavení: žádná. Výsledky: T [°C], q [W/m^2] (z mW/mm^2), tepelné toky [W] podle podmínek, kladné do tělesa.
- Newton: začíná na nejvyšší známé teplotě (předepsané, okolí filmů a sálání) ve všech volných uzlech.
  Zpětné hledání na přímce půlí krok, dokud reziduum neklesne a žádný bod plochy není na 0 K nebo pod ní.
  Bere jen kroky, při kterých klesne i |r|_1.
  Konvergence: |r|_1 / (součet |b| + součet |K T| + součet |f_r| + hrubé teplo sálání ploch) <= 1e-10 a poslední oprava <= 1e-6 K; nejvýše 50 iterací.
  `info["nonlinear"]`: iterace a reziduum podle stavů, počet rozkladů.
- `radiation` je do velkého okolí, které plocha vidí celé (činitel osálání 1). Sálání mezi plochami modelu je
  `cavity_radiation`: jeho tečná matice je plná, takže Newtonova oprava je z GMRES s faktorizovanou řídkou tečnou maticí jako
  předpodmíněním ([jádro: cavity_radiation](kernel.md#cavity_radiation)); `info["cavity_radiation"]` má jeho statistiky.
- Samotné sálání (bez předepsané teploty a bez přestupu) dává určenou úroveň teploty.

### Kontroly
- Tepelná bilance nad 1e-6: `HeatBalanceError` ([jádro: equilibrium_checks](kernel.md#equilibrium_checks)); teplo sálání
  je v bilanci a v tepelných tocích svého výběru [W].
- Newton bez konvergence nebo neúspěšné hledání na přímce: `NonlinearError` se zatěžovacím stavem.

### Ověření
- `tests/test_heat.py::test_linear_conduction_is_exact`: T s 1e-9, tok s rtol 1e-9, bilance pod 1e-10.
- `tests/test_heat.py::test_heat_generation_gives_the_parabola`: T s 1e-9, celkové teplo s 1e-9.
- `tests/test_heat.py::test_convection_in_series`: rel 1e-9.
- `tests/test_radiation.py::test_plate_radiating_from_one_face_matches_the_1d_balance`: k (T1 - Ts)/L = eps sigma (Ts^4 - Ta^4)
  vyřešená skalárním hledáním kořene; T s 1e-6 rozdílu (změřeno 4e-12 K), tepelné toky rel 1e-6, 3 Newtonovy iterace.
- `tests/test_radiation.py::test_radiation_and_convection_on_one_face`: teplota povrchu rel 1e-6.
- `tests/test_radiation.py::test_energy_balance_with_radiation_only_level`: tepla sálání = -vývin s 1e-9, bilance pod 1e-9.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
2. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (sálání malé plochy do velkého okolí). (neověřeno)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nelineární přenos tepla, Newtonova-Raphsonova iterace). (neověřeno)
4. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), přesně).

## transient_heat

### Účel
Nestacionární vedení tepla s konstantním krokem: teploty ve výstupních časech.

### Metoda
Implicitní metoda theta, 0,5 <= theta <= 1:
(M/dt + theta K) T_{n+1} = (M/dt - (1 - theta) K) T_n + F
s konzistentní kapacitou M; jeden rozklad pro všechny kroky a všechny stavy.
theta = 1 je implicitní Euler (první řád, tlumí skok na začátku); theta = 0,5 je Crank-Nicolson [2] (druhý řád,
po náhlém skoku osciluje). Obě jsou pro theta >= 0,5 bezpodmínečně stabilní [1].

Explicitní, theta = 0 (explicitní Euler): C_L dT/dt = F - K T se soustředěnou (HRZ) kapacitou C_L,
T <- T + h C_L^-1 (F - K T). Bez rozkladu. Stabilní jen pro h < 2 / lambda_max(C_L^-1 K).

Sálání do okolí f_r(T) ([jádro: radiation_film](kernel.md#radiation_film)):
- Implicitní: metoda theta také na f_r: M (T_{n+1} - T_n)/dt + theta (K T_{n+1} - f_r(T_{n+1})) + (1 - theta) (K T_n - f_r(T_n)) = F.
  Naše vlastní Newtonova iterace v každém kroku a pro každý stav [4] s tečnou maticí M/dt + theta (K + H_r(T_{n+1})).
- Explicitní: f_r na začátku každého dílčího kroku. Kritický krok zahrnuje tečnou matici sálání:
  lambda_max(C_L^-1 (K + H_r)) <= lambda(K) + 4 T_max^3 max_i (G_i / C_i), G_i = součet eps sigma integrál |N_i| součet_j |N_j| dA
  (Weyl a Gerškorin [5]); T_max = 1,05 krát nejteplejší bod plochy nebo nejteplejší okolí [K].

Časové průběhy (pole `curve`, stejné tvary jako časové průběhy zatížení u [transient](#transient)):
- `heat_flux`, `heat_flow`, `heat_generation`: zatížení je a(t) krát jeho hodnota.
- `temperature` (předepsaná), `ambient` u `convection` a u `radiation`: teplota je hodnota * a(t).
  `table` s hodnotou 1 dává teploty přímo v °C.
- Implicitní: zatížení se váží theta stejně jako členy vedení, theta F(t_{n+1}) + (1 - theta) F(t_n).
  Předepsaná teplota g(t) dává na volných uzlech zatížení -K_fc (theta g_{n+1} + (1 - theta) g_n) - M_fc (g_{n+1} - g_n) / dt
  (f = volné, c = předepsané). Sálání bere okolí v čase t_{n+1} v f_r(T_{n+1}) a okolí v čase t_n v f_r(T_n).
- Explicitní: všechny hodnoty v počátečním čase každého dílčího kroku (explicitní Euler). Soustředěná kapacita nemá člen M_fc.

Teplotně závislé k(T) a cp(T) (jen implicitně): Picard v každém kroku na M(T)/dt + theta K(T), cp jako entalpická sečna, takže každý krok uloží přesně změnu entalpie ([jádro: temperature_dependent_material](kernel.md#temperature_dependent_material)).

### Proč tato volba
- Implicitní: libovolný krok; krok se volí podle přesnosti. Nejlepší pro pomalé děje na jemných sítích.
- Explicitní: žádná paměť pro rozklad a levné kroky, ale kritický krok klesá s druhou mocninou velikosti prvku.
- 0 < theta < 0,5 se odmítne: je podmíněně stabilní a také potřebuje rozklad, takže nemá žádnou výhodu.
- Sálání, implicitní: Newton zachová bezpodmínečnou stabilitu metody theta. Cena: kroky krát stavy krát iterace
  numerických rozkladů (jedna symbolická analýza); obvykle 2 až 3 iterace na krok.
- Sálání, explicitní: bez rozkladu; tečná matice sálání zkracuje kritický krok při vysokých teplotách.
- Časové průběhy: průběh teploty násobí hodnotu (hodnota * a(t)), stejné pravidlo jako u zatížení. Tak jedna
  implementace průběhů slouží všem prvkům modelu. Střední hodnota s kmitáním je `table`.
- Předepsaná teplota proměnná v čase mění jen pravou stranu. Matice se nemění, takže implicitní schéma nepotřebuje
  nový rozklad.
- Kapacitní člen M_fc dg/dt je nutný pro konzistentní metodu theta: bez něj má Crank-Nicolson na rampě povrchové
  teploty 20krát větší chybu (změřeno 9,2e-5 proti 4,7e-6 hodnoty rampy).

### Vnitřní postup
- Nastavení: `end_time` (povinné), `dt` (povinné), `theta` 1,0, `frames` 10, `initial_temperature` 20 °C, `max_substeps` 1e6.
- end_time musí být celistvým násobkem kroku (relativní tolerance 1e-9).
- Výstupní snímky: `frames` + 1 časů ve stejných rozestupech včetně t = 0.
- Explicitní: zadané dt se rozdělí na stejné dílčí kroky pod 0,9 krát kritický krok ([jádro: mass](kernel.md#mass)).
- Bez průběhu působí předepsané teploty a zatížení od t = 0 a jsou konstantní. Každý stav začíná z `initial_temperature`.
- Bez jakéhokoli průběhu program použije dosavadní cestu, bit po bitu.
- Průběhy v diskrétním modelu: tepelná zatížení s průběhem a teplo okolí h T_a u konvekce s průběhem (jeden sloupec na
  stav) jsou `curve_F`, `curve_case`, `info["curves"]` vedle `F_step`; předepsané teploty s průběhem jsou `g_curve`
  (index pro každý stupeň volnosti, -1 = konstantní; poslední podpora zapsaná do stupně volnosti určí jeho hodnotu
  a průběh) a `info["g_curves"]`; `info["film_curves"]`, `info["rad_curves"]` pro každý štítek konvekce / sálání.
  `F`, `g`, `film_T` a `rad_T` drží součinitel 1: používá je ustálená analýza `heat`.
- Předepsaná teplota s průběhem: kc_i = -K_fc G_i pochází z jedné další sestavy pro každý průběh (s maticemi konvekce);
  mc_i = -M_fc G_i jen z prvků, které se dotýkají předepsaných uzlů (64 bodů, jako kapacita).
- Teploty předepsaných uzlů ve výstupních snímcích jsou g(t) v čase snímku.
- Tepelné toky posledního kroku zahrnují rychlost změny kapacity M dT/dt. Používají zatížení, okolí a předepsané
  teploty koncového času.
- `info["time_curves"]`: počet průběhů zatížení, průběhů předepsaných teplot, průběhů okolí konvekce a sálání.
- Sálání, implicitní: Newton začíná z T_n; meze jsou stejné jako u ustálené analýzy ([heat](#heat)).
  `info["nonlinear"]`: celkový počet iterací, největší počet v kroku, počet rozkladů.
- Sálání, explicitní: dílčí krok se plánuje znovu v každém kroku dt. Když je bod plochy teplejší než plán,
  krok se zopakuje od začátku s novým plánem (`info["replans"]`).
- Sálání v dutině (`cavity_radiation`, mezi plochami modelu): stejný Newton s GMRES v každém kroku; činitele osálání se
  spočtou jednou. Nemá časovou křivku (teplota vesmíru je stálá).

### Kontroly
- Více dílčích kroků než `max_substeps`: chyba s uvedením kritického kroku.
- NaN v explicitním řešení: chyba.
- Materiál bez rho nebo c_p se odmítne.
- Okolí sálání s průběhem pod absolutní nulou v některém kroku: chyba. Pole průběhu: kontroly jako u [transient](#transient).

### Ověření
- `tests/test_heat.py::test_transient_slab_against_the_fourier_series`: theta 1 a 0,5, dt 0,01 s, chyba pod 0,4 % teplotního skoku.
- `tests/test_dynamics.py::test_explicit_heat_against_the_fourier_series`: explicitní, chyba pod 1 K při skoku 100 K (soustředěná kapacita).
- `tests/test_dynamics.py::test_explicit_refuses_too_many_substeps`.
- `tests/test_radiation.py::test_lumped_radiative_cooling_against_the_closed_form`: tenká vodivá deska, jen sálání,
  proti t(T) = rho c V / (eps sigma A) integrál dT / (T^4 - T_a^4) (uzavřený tvar); pokles teploty do 1 %
  (změřeno: theta 1, dt 0,1 s: 0,22 %; theta 0,5, dt 0,25 s: 0,012 %).
- `tests/test_radiation.py::test_explicit_radiative_cooling_agrees_with_implicit`: střední teplota do 0,1 % poklesu
  (změřeno 0,03 K z 66 K), uzly do 1 % (soustředěná kapacita).
- `tests/test_thermal_curves.py::test_heat_flux_ramp_into_a_slab_against_the_duhamel_series`: tok q0 t / t1 do
  izolované desky, proti Duhamelovu integrálu Fourierovy řady pro konstantní tok [3]. Největší chyba vůči maximální
  teplotě povrchu: theta 1 0,08 %, theta 0,5 0,0012 %, explicitní 0,85 % (soustředěná kapacita pod povrchovým tokem;
  stejných 0,7 % při konstantním toku i na dvakrát jemnější síti).
- `tests/test_thermal_curves.py::test_ramped_surface_temperature_against_the_series`: předepsaná teplota b t, proti
  řešení řadou [3]. Největší chyba vůči hodnotě rampy: theta 1 0,032 %, theta 0,5 0,00047 %, explicitní 0,43 %.
- `tests/test_thermal_curves.py::test_sine_surface_temperature_decays_like_the_semi_infinite_solid`: předepsaná teplota
  A sin(omega t), perioda 10 s, deska tloušťky 6 hloubek vniku, 5 period. Amplituda v hloubce x proti
  A exp(-x sqrt(omega / (2 a))) [3]: theta 0,5 do 0,4 % do 2 hloubek vniku (1,1 % ve 3 hloubkách); mez testu 3 % z A
  a 5 % místní hodnoty.
- `tests/test_thermal_curves.py::test_implicit_and_explicit_agree_on_the_sine_wall`: do 1,2 % z A (mez 2 %).
- `tests/test_thermal_curves.py::test_stiff_convection_with_an_ambient_curve_is_the_prescribed_temperature`: h 1e8 W/(m^2 K), do 1 % z A.
- `tests/test_thermal_curves.py::test_an_ambient_curve_that_reaches_its_value_after_one_step_equals_the_constant_ambient`:
  konvekce a sálání, implicitní Euler, stejný výsledek na 1e-9.
- `tests/test_thermal_curves.py::test_a_constant_curve_reproduces_the_load_bit_for_bit`: theta 1, 0,5 a 0.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000 (zobecněná lichoběžníková metoda).
2. J. Crank, P. Nicolson: A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type. Proceedings of the Cambridge Philosophical Society 43 (1), 50-67, 1947.
3. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2. vydání. Oxford University Press, 1959 (referenční řada; Duhamelova věta; periodická teplota povrchu poloprostoru, oddíl 2.6). (neověřeno)
4. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nelineární přenos tepla, Newtonova-Raphsonova iterace). (neověřeno)
5. G. H. Golub, C. F. Van Loan: Matrix Computations, 4. vydání. Johns Hopkins University Press, 2013 (Gershgorin, Weyl). (neověřeno)
6. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (sálání malé plochy do velkého okolí). (neověřeno)

## transient

### Účel
Implicitní dynamika konstrukcí: časový průběh posuvů při zatížení, které se mění v čase (časové průběhy zatížení),
nebo při průběhu zrychlení základny. Zatížení bez průběhu je skok v t = 0.

### Metoda
HHT-alpha [2] (Newmark [1] pro alpha = 0):
M a_{n+1} + (1 + alpha)(C v_{n+1} + K u_{n+1}) - alpha (C v_n + K u_n) = (1 + alpha) F_{n+1} - alpha F_n,
beta = (1 - alpha)^2 / 4, gamma = (1 - 2 alpha) / 2, -1/3 <= alpha <= 0.
Zatížení má stejné vážení alpha jako vnitřní síly [2].
Konzistentní hmota, Rayleighovo tlumení C = a M + b K. Jeden rozklad c0 M + c1 C + (1 + alpha) K,
c0 = 1/(beta dt^2), c1 = (1 + alpha) gamma / (beta dt), slouží všem krokům a všem stavům.
Zatížení stavu: F(t) = F_0 + součet_i a_i(t) F_i. F_0 = zatížení bez průběhu, F_i = zatížení s vlastním průběhem a_i(t).
Průběh zrychlení základny: všechny podepřené stupně volnosti se pohybují společně se zrychlením a_b(t) d (tuhý stůl).
Odezva je relativní vůči základně. Zatížení je -M r d a_b(t), r = tuhé posunutí volných stupňů volnosti.
Změna teploty v čase: dT(t) = dT_0 + součet_j a_j(t) dT_j + dT_h(t). Teplotní síla je v dT lineární, takže je
f_th(dT_0) + součet_j a_j(t) f_th(dT_j) + f_th(dT_h(t)). dT_h(t) = průběh nestacionární tepelné analýzy
(`follow_source_time`), lineárně mezi jejími výstupními snímky. Napětí každého výstupního snímku používají teplotní
přetvoření alpha dT(t) v čase snímku.
Šrouby MKP ([spoje: bolt](connections.md#bolt)): neznámé jsou redukované neznámé w z u = T w + c. K = T^T K T,
M = T^T M T + hmoty nosníků šroubů. S předpětím je počáteční stav statický stav předpětí u_0 = K^-1 k g B
(N = F_V v každém předepjatém šroubu), v klidu. Zatížení předpětím k g B zůstává v každém stavu po celou dobu.

### Proč tato volba
- alpha = 0 (průměrné zrychlení) je bezpodmínečně stabilní, nemá numerické tlumení a zachovává celkovou energii
  lineární netlumené soustavy s konstantním zatížením.
- alpha < 0 tlumí nejvyšší frekvence (frekvence sítě).
- Každý krok je stabilní; volí se podle přesnosti: asi T/20 nejvyššího sledovaného tvaru a krátký proti nejrychlejší
  změně průběhu.
- Každé zatížení má vlastní průběh, takže jeden stav může spojit konstantní zatížení a puls.
- Zatížení od základny -M r d a_b má stejnou konvenci jako analýzy odezvy (`harmonic`, `random_vibration`,
  `response_spectrum`): hmota vázaná na podepřené stupně volnosti zatížení nedostane.
- Předpětí šroubu jako počáteční stav: start z nuly s předpětím jako skokem rozkmitá šroub i desky. Takové kmitání
  není fyzikální (spoj je sestavený před dějem). Statický stav předpětí je rovnováha: F(0) - K u_0 je jen ostatní
  zatížení, takže průběh začne bez nepravého kmitání.

### Vnitřní postup
- Nastavení: `end_time` (povinné), `dt` (povinné), `frames` 10, `rayleigh_a` 0, `rayleigh_b` 0, `alpha` 0.
- Průběh: pole `curve` u `force`, `pressure` a `acceleration`. Tvary:
  `table` = lineárně mezi body (čas, součinitel), mimo tabulku platí krajní hodnoty; `period` > 0 tabulku opakuje
  (časy bodů leží mezi 0 a periodou);
  `ramp` = 0 do `start`, lineárně na 1 v `start` + `duration`, potom 1;
  `half_sine` = sin(pi (t - start) / duration) během pulsu, mimo něj 0;
  `sine` = sin(2 pi `frequency` (t - start)) od `start` po dobu `duration` (0 = bez konce), mimo ni 0.
  Ostatní analýzy (například `static`) používají zatížení se součinitelem 1.
- `base_acceleration_history`: `direction` a `table` bodů (čas s, zrychlení g), nebo `curve` krát úroveň `g`.
  Směr se normalizuje.
- Diskrétní model drží každé zatížení s průběhem jako samostatný vektor (`curve_F`, `curve_case`) vedle F_0
  (`F_step`). Úplné F (součinitel 1) zůstává pro ostatní analýzy.
- Bez průběhů a bez buzení základny program použije dosavadní cestu: skokové zatížení, bit po bitu.
- Předepsané posuvy jsou v čase konstantní a působí jako skok.
- Změny teploty: bez průběhu skok v t = 0. `uniform_temperature` a `temperature_field` mají `curve` (změna je
  a(t) (T - T_ref)). `temperature_field` s `follow_source_time` = true bere teplotu nestacionárního tepelného zdroje
  v každém čase: lineárně mezi jeho výstupními snímky, po jeho konci poslední snímek. Průběh nebo `time` spolu
  s `follow_source_time` se odmítne. Ostatní analýzy používají součinitel 1, nebo konec zdroje.
- Uložení: `dT_step` (změny bez průběhu), `dT_curve` (n x průběhy) s `dT_curve_case`, `dT_follow<i>` (n x snímky zdroje)
  s `dT_follow<i>_t`. Teplotní síla každého snímku zdroje se spočítá jednou (volné stupně volnosti x snímky).
  Paměť: 2 x uzly x snímky pro teploty plus 3 x uzly x snímky pro síly, ve float64; například 100 000 uzlů a 100
  snímků = 0,4 GB. Méně snímků tepelné analýzy stojí méně paměti, ale interpolace mezi nimi je hrubší. Cena je jedna
  sestava teplotních sil na snímek.
- Napětí se změnou teploty v čase: dopočet napětí výstupních snímků bere dT v čase každého snímku
  (`Recorder.results`, jeden dopočet). Sondy berou dT v každém kroku. Snímek a sonda ve stejném čase tedy používají
  stejnou teplotu. Bez změny v čase je dopočet stejný jako dříve, bit po bitu.
- Počáteční zrychlení a0 = M^-1 (F(0) - K u_0) pochází z metody sdružených gradientů na konzistentní matici hmotnosti
  s její diagonálou jako předpodmíněním (`transient.initial_acceleration`, relativní reziduum 1e-12, po sloupcích);
  konzistentní matice hmotnosti škálovaná diagonálou je dobře podmíněná, takže desítky iterací nahradí rozklad M (45
  625 uzlů, 2 sloupce: 7,4 s / špička 1,5 GB -> 1,1 s / 4 MB, shoda na 2,4e-13). Jen když metoda nekonverguje za 1000
  iterací, M se rozloží. Bez předpětí šroubů u_0 = 0.
- Šrouby MKP (`feab/analyses/_space.py`, `_dynamics.bolt_start`): prostor neznámých sestaví T^T K T a T^T M T + hmoty
  nosníků (dřík, hlava, matice, podložky). Zatížení jsou T^T F. Zatížení od základny používá redukované tuhé posunutí,
  takže hmoty šroubů dostanou také -m a_b. Zatížení zrychlením zatíží i hmoty šroubů (s jeho průběhem).
  Předpětí: jeden další rozklad K, jednotkové stavy "šroub j prodloužený o 1 mm", C g = F_V
  (`constraints.preload_gaps`), u_0 = suma_j g_j x_j. Recorder ukládá vnitřní síly každého šroubu v každém kroku:
  N, Vy, Vz, T a My, Mz u hlavy a u matice, CELKOVÉ síly (s předpětím). Uložení: klíč výsledku `bolts`
  (ns x 8 x nc pro šroub). Souhrn pro šroub a stav: `F_axial_max`, `F_axial_min` s jejich časy, `F_axial_final`,
  `F_shear_max`, `M_bending_max`, `M_torsion_max`, `preload_N`. Příkaz `bolt_curves(analysis, bolt, case)`.
- Energie ve výstupních snímcích: 0,5 v^T M v + 0,5 u^T K u - W. W = u^T F pro skokové zatížení, jinak práce
  zatížení lichoběžníkovým pravidlem v každém kroku. Max |u| v každém kroku.
- Výstupní snímky: relativní posuvy, napětí podle von Misese a absolutní zrychlení v g
  (relativní zrychlení + zrychlení základny; `accel_g`).
- Napětí se dopočítají jen ve výstupních snímcích.
- Sondy ([probes](#probes)): průběh v každém časovém kroku (ne jen ve výstupních snímcích).

### Kontroly
alpha mimo [-1/3, 0], záporné tlumení, materiál bez hustoty: chyba.
Průběh bez bodů, časy, které nerostou, rampa nebo půlsinus bez kladné doby, sinus bez kladné frekvence: chyba.
Buzení základny sinem, PSD nebo SRS v časové integraci: chyba. Kontrola rovnováhy není.
Šrouby MKP: změna teploty ve stejné analýze je chyba (teplotní prodloužení šroubu a roztahující se dosedací plochy
jsou jen ve `static`). Osová síla šroubu pod nulou v některém kroku je varování: spoj se otevře a lineární model se
spojenými díly tam neplatí. C předpětí není záporně definitní: chyba (jako `static`).

### Ověření
- `tests/test_dynamics.py::test_newmark_keeps_the_energy_and_doubles_the_static_tip`: rozsah energie pod 1e-9 práce; maximum = dvojnásobek statického (dynamický součinitel) na 3 %.
- `tests/test_dynamics.py::test_damped_response_settles_on_the_static_solution`: do 1e-3 od statického řešení.
- `tests/test_dynamics.py::test_hht_damps_and_stays_stable`: alpha = -0,1, energie klesá.
- `tests/test_load_curves.py::test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same`: konstantní průběh dává stejné posuvy jako skok, bit po bitu.
- `tests/test_load_curves.py::test_slow_ramp_gives_the_static_solution_without_overshoot`: doba náběhu 20 T1, maximum 1,006 krát statické, konečný stav do 0,5 %.
- `tests/test_load_curves.py::test_half_sine_pulse_against_the_closed_form_modal_series`: půlsinus délky T1 na prutu, maximum do 0,06 % od uzavřené modální řady [4] (200 tvarů; první tvar nese 89 % maxima).
- `tests/test_load_curves.py::test_ramped_constant_base_acceleration_gives_the_static_inertia_solution`: 100 g pomalou rampou, posuv konce do 0,6 % od rho a L^2 / (2 E), absolutní zrychlení do 0,8 % od 100 g.
- `tests/test_thermal_curves.py::test_a_slow_temperature_ramp_gives_the_static_thermal_solution`: dT 100 K rampou
  20 T1, konečný stav do 1 % od statického teplotního řešení (změřeno 0,46 %; explicitní 0,013 %), maximum
  1,007 alpha dT L (mez 1,01).
- `tests/test_thermal_curves.py::test_stresses_take_the_thermal_strain_of_each_frame`: prut držený na obou koncích,
  napětí podle von Misese 0 v t = 0 a E alpha dT na konci (změřeno 6e-5, mez 1 %).
- `tests/test_thermal_curves.py::test_follow_source_time_tracks_the_heat_history`: prut ohřívaný na jednom konci; posuv
  konce v každém snímku (také mezi dvěma tepelnými snímky) proti alpha integrál (T(z, t) - T_ref) dz: největší rozdíl
  0,3 % konečné hodnoty (mez 1 %); statická analýza bere konec zdroje.
- `tests/test_thermal_curves.py::test_without_a_temperature_curve_the_result_is_unchanged`: konstantní průběh, bit po bitu.
- `tests/test_thermal_curves.py::test_frame_and_probe_stresses_take_the_temperature_of_the_same_time`: rampa dT; sonda
  v uzlu se rovná napětí podle von Misese snímku v časech snímků a snímky se rovnají dopočtu s dT(t) v čase každého
  snímku, na 1e-9 E alpha dT (také `explicit_dynamics`).
- `tests/test_fe_bolt_dynamics.py::test_transient_with_the_preload_only_stays_at_rest`: dvě spojené desky, M10,
  F_V = 10 kN, žádné jiné zatížení: N = F_V v každém kroku (změřeno 2e-16 poměrně, mez 1e-6), posuv = statický stav
  předpětí na 1e-8.
- `tests/test_fe_bolt_dynamics.py::test_transient_step_load_settles_to_the_static_bolt_force`: skoková zatížení
  s Rayleighovým tlumením (zeta asi 0,5 pro první tvar), 20 T1: síla šroubu minus předpětí = statická síla šroubu
  ve stavu (změřeno N 1,2e-7, smyk 5e-9, ohyb 5e-8 poměrně; mez 1e-4).
- `tests/test_fe_bolt_dynamics.py::test_a_temperature_change_with_bolts_is_refused_in_the_time_integrations`.

### Zdroje
1. N. M. Newmark: A method of computation for structural dynamics. Journal of the Engineering Mechanics Division, ASCE 85 (EM3), 67-94, 1959.
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977 (vážení zatížení s alpha). (neověřeno)
3. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
4. A. K. Chopra: Dynamics of Structures, 4. vydání. Prentice Hall, 2012 (odezva na půlvlnu sinusového pulsu; superpozice tvarů). (neověřeno)

## explicit_dynamics

### Účel
Explicitní dynamika konstrukcí pro krátké děje: ráz, otřes, šíření vln. Zatížení se může měnit v čase (časové průběhy
zatížení) a průběh zrychlení základny může pohybovat podporami.

### Metoda
Centrální diference se soustředěnou (HRZ) hmotou M_L:
u_{n+1} = u_n + h v_{n+1/2},
a_{n+1} = M_L^-1 (F(t_{n+1}) - K u_{n+1} - C v_{n+1/2}),
v_{n+3/2} = v_{n+1/2} + h a_{n+1}.
Druhý řád, podmíněně stabilní: h < (2 / omega_max)(sqrt(1 + xi^2) - xi), xi = poměrné tlumení nejvyššího tvaru [1].
Zatížení dílčího kroku se bere v čase jeho posuvu. Časové průběhy a zrychlení základny: jako `transient`, se
soustředěnou hmotou v zatížení od základny -M_L r d a_b(t).
Šrouby MKP: hmota HRZ se redukuje stejnou maticí T. M_L je potom blokově diagonální: volné stupně volnosti sítě mají
své diagonální hmoty a každý šroub má jeden blok 12 x 12 na svých čtyřech přídavných uzlech (hmoty jeho dvou tuhých
ploch a hmota nosníku šroubu). M_L^-1 je přesná, blok po bloku.

### Proč tato volba
- Žádný rozklad a žádná paměť pro rozklad: jen součiny K u a diagonála (se šrouby: diagonála a malé bloky).
- Blok hmoty šroubu: uzly tuhé plochy se pohybují jako jedno tuhé těleso. T^T diag(m) těchto uzlů T je přesná hmota
  tuhé plochy (hmota, statický moment a setrvačnost k p). Jeho diagonála ztratí rotační setrvačnost plochy. Blok hmoty
  nosníku (konzistentní, s hlavou, maticí a podložkami) zůstane ve stejném bloku. Blok je malý (12 x 12), takže jeho
  přesná inverze nic nestojí.
- Kritický krok je asi čas, za který vlna napětí projde nejmenším prvkem, takže metoda se hodí pro krátké děje.
  Implicitní `transient` se hodí pro pomalé.
- Dílčí kroky jsou krátké, takže metoda sleduje rychlé pulsy bez zvláštního nastavení kroku.

### Vnitřní postup
- Nastavení: jako `transient` bez alpha, navíc `max_substeps` 1e6.
- Průběhy, `base_acceleration_history` a změny teploty v čase (`curve`, `follow_source_time`): stejná pole, tvary,
  uložení, paměť a dopočet napětí jako `transient`. Teplotní síla dílčího kroku se bere v čase jeho posuvu, stejně
  jako ostatní zatížení.
- omega_max z lambda = min(Geršgorin, 1,1 krát mocninný odhad), xi = 0,5 (b omega_max + a / omega_max);
  použitý krok je 0,9 krát tlumená mez. Zadané dt (výstupní krok) se rozdělí na stejné dílčí kroky.
- Tlumení úměrné hmotě používá rychlost v půlkroku (první řád v tlumení).
- Start: a_0 = M_L^-1 (F(0) - K u_0), v_{1/2} = 0,5 h a_0 (v klidu; u_0 = stav předpětí šroubů, jinak 0).
- Šrouby MKP (`Space.lumped_mass`): M_L = T^T diag(m_HRZ) T + bloky hmot nosníků šroubů. Vazby se najdou jako souvislé
  složky mimodiagonálních členů; každá složka (jeden šroub, 12 neznámých) se invertuje rozkladem na vlastní čísla
  (kladně definitní, jinak chyba). Stabilita: největší vlastní číslo M_L^-1/2 K M_L^-1/2 (stejná mocninná metoda
  a Geršgorinova mez jako bez šroubů, na transformované matici), takže bloky šroubů jsou v mezi zahrnuté. Předpětí:
  JEDEN rozklad K pro počáteční stav (jen když má některý šroub předpětí); samotné kroky žádný rozklad nemají. Síly
  šroubů v každém kroku a souhrn: jako `transient`.
- Bez průběhů a bez buzení základny program použije dosavadní cestu: skokové zatížení, bit po bitu.
- Energie: jako `transient`; práce proměnného zatížení lichoběžníkovým pravidlem v každém dílčím kroku.
- Výstupní snímky: relativní posuvy, napětí podle von Misese a absolutní zrychlení v g.
- Rezerva 1,1 u mocninného odhadu není záruka ([jádro: mass](kernel.md#mass)).
- Sondy ([probes](#probes)): průběh v každém kroku dt (ne jen ve výstupních snímcích; podkroky se neukládají).

### Kontroly
Více dílčích kroků než `max_substeps`, NaN v řešení: chyba. Kontroly průběhů a buzení základny: jako `transient`.
Šrouby MKP: jako `transient`; blok soustředěné hmoty, který není kladně definitní nebo který váže více než 60 neznámých:
chyba.

### Ověření
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: průběh max |u| do 3 % maxima implicitního výsledku;
  rozsah energie pod 1e-4 práce; použitý krok je pod kritickým krokem.
- `tests/test_load_curves.py::test_implicit_and_explicit_agree_on_a_pulse`: půlsinusový puls, průběh max |u| do 0,08 % maxima implicitního výsledku.
- `tests/test_load_curves.py::test_ramped_constant_base_acceleration_gives_the_static_inertia_solution`: posuv konce do 0,02 %, absolutní zrychlení do 0,07 % od 100 g.
- `tests/test_load_curves.py::test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same`.
- `tests/test_thermal_curves.py::test_a_slow_temperature_ramp_gives_the_static_thermal_solution`: také s
  `explicit_dynamics`. Test sledování tepelného průběhu (sekundy) je pro explicitní kritický krok (na tom prutu asi
  0,1 us) příliš dlouhý, proto běží jen s `transient`.
- Absolutní zrychlení jednotlivých uzlů se s `transient` neporovnává: při síle na konci dávají všechny tvary stejný
  podíl zrychlení konce a soustředěná a konzistentní hmota se tam liší asi o 20 %.
- `tests/test_fe_bolt_dynamics.py::test_explicit_agrees_with_implicit_for_the_bolt_force`: dvě spojené desky
  s předepjatým M10, rampa síly za 2 T1: průběh síly šroubu minus F_V do 5 % maxima implicitního výsledku (změřeno
  1,4 % při dt = T1/40, 2,8 % při T1/160: soustředěná proti konzistentní hmotě), max |u| do 1 %.
- `tests/test_fe_bolt_dynamics.py::test_the_explicit_lumped_mass_keeps_the_mass_of_the_bolts`: r^T M_L r = hmota HRZ
  volných stupňů volnosti + hmota šroubu na 1e-12; M_L^-1 M_L x = x a M_L^-1/2 M_L^-1/2 M_L x = x na 1e-9.
- `tests/test_fe_bolt_dynamics.py::test_transient_with_the_preload_only_stays_at_rest`: také explicitně, N = F_V
  v každém kroku (změřeno 0).

### Zdroje
1. T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary: Nonlinear Finite Elements for Continua and Structures, 2. vydání. Wiley, 2014 (kritický krok s tlumením). (neověřeno)
2. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
3. A. K. Chopra: Dynamics of Structures, 4. vydání. Prentice Hall, 2012 (odezva na půlvlnu sinusového pulsu). (neověřeno)

## modal

### Účel
Vlastní frekvence a tvary, participační součinitele, efektivní hmoty a tuhé tvary volného tělesa.
Výsledek je bází odezvových analýz ([vazby: basis](links.md#basis)).

### Metoda
K phi = lambda M phi s konzistentní hmotou; nejnižších `modes` tvarů.
Hustý LAPACK do 600 volných stupňů volnosti, jinak Lanczos s posunutou inverzí (ARPACK) nad jedním rozkladem K + s M v rslab,
úplnost dokázaná Sturmovým počtem ([řešiče: arpack](solvers.md#arpack)).
Tvary jsou normované hmotou (phi^T M phi = 1). Participace Gamma = phi^T M r pro šest tuhých pohybů r kolem počátku
(x, y, z, rx, ry, rz) volných stupňů volnosti; efektivní hmota Gamma^2; celková hmota r^T M r volných stupňů volnosti.
S předpětím (nepovinná vazba [base_state](links.md#base_state)): (K + K_G) phi = lambda M phi s geometrickou tuhostí statického
stavu ([buckling](#buckling)): zpevnění napětím. Bez změkčení rotací, bez sledujících členů.

### Proč tato volba
Viz [řešiče: arpack](solvers.md#arpack). Efektivní hmoty jsou standardní míra kvality báze pro buzení základnou.

### Vnitřní postup
- Nastavení: `modes` 10. Analýza přijímá volné těleso (`REQUIRES_SUPPORT` False).
- Posun s = 1e-9 min(K_ii / M_ii); volné těleso používá 1e-6 min(K_ii / M_ii) a žádá o 6 tvarů více.
- Tuhý tvar volného tělesa: více než polovina jeho kinetické energie je v šesti tuhých pohybech, nebo lambda < 1e-13
  max(K_ii / M_ii) (nula v mezích zaokrouhlení: oddělená tělesa, mechanismy); jeho frekvence se uvede jako 0, největší
  vypočtená je v `info["rigid_max_Hz"]`. Samotná velikost lambda nestačí: K_ii / M_ii roste s 1/h^2, takže první ohybové
  tvary štíhlého dílu s jemnou sítí leží pod jeho 1e-8.
- Celková hmota počítá jen volné stupně volnosti: hmota ve vázaných stupních volnosti se nemůže pohybovat.
- Participace rotací je ke globálnímu počátku, ne k těžišti.
- Předpětí: nastavení `base_case` "" a nepovinná vazba `base_state` -> analýza `static`; podpory se od ní převezmou, když modální
  analýza vlastní nemá. Nulové předpětí (K_G = 0) dá bit po bitu prostou analýzu. S předpětím je posun
  1e-6 min(K_ii / M_ii): blízko kritického zatížení je K + K_G téměř singulární a posun 1e-9 ztratil Sturmův počet (změřeno při 98 %).
- Tlakové předpětí nad kritickým zatížením udělá K + K_G indefinitní: chyba „above the critical load“.
- Šrouby ([spoje: bolt](connections.md#bolt)): analýza eliminuje stejné rovnice vazeb jako `static`
  (`feab/analyses/_space.py`). K = T^T K T s nosníky šroubů. M = T^T M T hmotnosti tet10 a k tomu konzistentní
  hmotnost nosníku každého dříku a tuhé hmoty jeho hlavy, matice a podložek na jeho extra uzlech. Tuhé dosedací plochy
  nepřidávají vlastní hmotnost. Volné těleso, jehož tvary neprojdou kontrolou rezidua, se řeší znovu s posunem x 100
  (nejvýše dvakrát, `info["shift_retries"]`; potřebují to velké hmoty na tuhých plochách). Tuhé pohyby r
  jsou redukované pohyby s T r = tuhý pohyb sítě, takže Gamma, efektivní hmoty a celková hmota obsahují hmotnost šroubu.
  Předpětí K nemění. S předpětím analýzy je K_G stavu spoje (nastavení `include_preload` 1: případ předpětí +
  zatěžovací případ; 0: samotný zatěžovací případ).

### Kontroly
Reziduum každé pružné dvojice (1e-8, nebo zpětná chyba 1e-12), úplnost podle Sturma, hustota každého materiálu.
Se šrouby a s předpětím: výchozí stav a modální analýza musí mít stejné šrouby.

### Ověření
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: rtol 1e-8 (změřeno 6e-10), efektivní hmoty 1e-7.
- `tests/test_modal.py::test_cantilever_against_beam_theory_and_the_repeated_pair`: f1 na 2 % od Eulerova-Bernoulliho nosníku; násobná dvojice s 2e-3; efektivní hmota dvojice 0,613 +- 0,03.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: efektivní hmota tuhých tvarů = hmota s 1e-6.
- `tests/test_modal.py::test_the_slow_bending_modes_of_a_slender_free_strip_are_not_rigid`: 1 x 10 x 300 mm, 59 / 163 / 319 Hz na
  0,5 % od Eulera-Bernoulliho; `test_two_separate_free_bodies_have_twelve_zero_modes`.
- `tests/test_modal.py::test_all_modes_sum_to_the_total_mass`: rtol 1e-9.
- `tests/test_modal.py::test_axial_mode_of_a_fixed_free_bar`: frekvence 1 %, podíl hmoty 8/pi^2 na 2 %.
- `tests/test_prestress.py::test_stress_stiffening_follows_the_axial_force`: kloubový sloup, f^2 = f0^2 (1 - N / N_cr) pro N / N_cr = -0,5, 0,5, 0,9
  s N_cr z `buckling` na stejné síti, rtol 5e-4 (změřeno 1e-4); `test_frequency_goes_to_zero_at_the_critical_load` (98 %: 1 %);
  `test_zero_prestress_is_the_plain_analysis_exactly`; `test_plain_frequency_against_beam_theory` (změřeno -0,1 %).
- `tests/test_fe_bolt_eigen.py::test_modal_with_a_bolt_equals_the_dense_reduced_pencil`, `test_free_bolted_assembly_total_mass_and_rigid_modes`,
  `test_prestress_with_and_without_the_preload`: viz [spoje: bolt](connections.md#bolt).

### Zdroje
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.
2. T. Ericsson, A. Ruhe: Mathematics of Computation 35 (152), 1251-1268, 1980.
3. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026 (tuhé tvary, efektivní hmota). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
4. S. P. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4. vydání. Wiley, 1974 (nosník s osovou silou: f^2 = f0^2 (1 + N / N_cr) pro prostě uložený nosník). (neověřeno)

## harmonic

### Účel
Ustálená harmonická odezva na síly nebo na harmonické buzení základnou ve frekvenčním rozsahu: obálky amplitudy posuvu,
napětí podle von Misese a absolutního zrychlení.

### Metoda
Dvě nezávislé metody, které se navzájem kontrolují:
- `modal` (výchozí): u(omega) = suma_j phi_j q_j + r, q_j = p_j / d_j(omega),
  d_j = lambda_j (1 + i eta) - omega^2 + i omega (2 zeta omega_j + a + b lambda_j).
  r = K^-1 F - suma_j phi_j p_j / lambda_j je statická korekce (metoda modálního zrychlení) za vynechané tvary [1].
- `direct`: (K (1 + i eta) + i omega (a M + b K) - omega^2 M) u = F v každé frekvenci; jedna symbolická analýza a jeden
  komplexní rozklad LDL^T pro každou frekvenci (rslab `SymmetricSweep`).
Buzení základnou: všechny vázané stupně volnosti se pohybují společně (tuhý stůl); u je relativní k základně; zatížení je -M r a_b.
Statická korekce nese tlumení úměrné tuhosti K: r / (1 + i (eta + omega b)). Je kvazistatická, takže je to tlumení,
které jí dá přímá metoda.
Šrouby MKP ([spoje: bolt](connections.md#bolt)): K, M a zatížení redukovaných neznámých z u = T w + c, stejně jako
báze. Odezva je lineární porucha okolo statického stavu šroubu. Vnitřní síly šroubu (N, Vy, Vz, T, My a Mz na obou
koncích) jsou ve w lineární: jejich komplexní amplitudy jsou veličina odezvy jako napětí. Celková osová síla =
N_static +/- amplituda.
Největší napětí podle von Misese za periodu komplexního napětí s = a + i b je
sqrt((A + B)/2 + sqrt(((A - B)/2)^2 + C^2)) s A = vm^2(a), B = vm^2(b), C = bilineární forma a a b.

### Proč tato volba
- Modální superpozice je levná: jeden rozklad K, vše ostatní je malé.
- Statická korekce zachová kvazistatickou část vynechaných tvarů, takže odezva je správná i pod prvním tvarem.
- Přímá metoda nemá useknutí báze a kontroluje modální metodu; modální poměrné tlumení v ní neexistuje.
- Statická korekce s tlumením K: bez něj je korekce reálná a fáze veličiny, kterou nesou vyšší tvary (síla šroubu ve
  spojeném spoji), je špatná. Změřeno na sešroubovaných deskách s eta = 0,02: imaginární část N byla 10krát menší.
- Síly šroubu jako porucha: model je lineární, takže předpětí K nemění. Celková síla ukáže, zda spoj zůstane sevřený.

### Vnitřní postup
- Nastavení: `f_min`, `f_max` (povinné), `points` 200, `spacing` log, `method` modal, `damping` 0,01, `eta` 0, `rayleigh_a` 0, `rayleigh_b` 0, `base_case` "".
- Frekvenční síť: základní síť plus 7 bodů kolem každého tvaru, f_j (1 + z x), x = -3, -1, -0,5, 0, 0,5, 1, 3,
  z = max(zeta, eta/2, 1e-4).
- Buzení `sine_base`: konstantní úroveň g nebo tabulka (Hz, g) interpolovaná v log-log; mimo tabulku nulová.
- Podpory pocházejí z analýzy báze ([vazby: supports_inheritance](links.md#supports_inheritance)).
- Konvence pohybu základny je stejná jako u CalculiX a FEA Studia: hmota spojená s vázanými stupni volnosti se nezatěžuje.
- Absolutní zrychlení = -omega^2 u + zrychlení základny, v g (9810 mm/s^2).
- Sondy ([probes](#probes)): komplexní odezva na každé frekvenci, přenos v g na g.
- Šrouby MKP (`feab/analyses/_space.py`, `_response.System`): analýza bez vlastních spojů převezme spoje své báze
  ([vazby: supports_inheritance](links.md#supports_inheritance)). Vlastní tvary báze drží jen stupně volnosti sítě.
  Přídavné neznámé (posunutí a pootočení každé tuhé plochy) se získají metodou nejmenších čtverců ze závislých řádků
  (přesně: uzly plochy sledují u_ref + theta x (x - p)). Síly šroubu z tvarů a ze statické korekce: lokální koncové
  síly T_b K_b u_e nosníku. `modal`: B(omega) = suma_j B_j q_j + B_r W / (1 + i (eta + omega b)); `direct`: B řešení.
  Uloženo pro šroub: `forces` (frekvence x 8 x stavy, komplexní).
- Statický stav šroubů: vazba `base_state` (volitelná) -> statická analýza; N_static = její stav předpětí + stav
  `base_case` ("" = jen stav předpětí). Bez vazby: F_V šroubu (bez smyku, bez ohybu). `info["bolt_preload"]` uvádí zdroj.
- Souhrn pro šroub a stav (`summary()["bolts"]`): `F_axial_amplitude` (největší přes frekvence) a jeho frekvence,
  `F_shear_amplitude`, `M_bending_amplitude` (největší přes fázi a oba konce), `M_torsion_amplitude`, statický stav,
  `F_axial_max`, `F_axial_min`. Příkaz `bolt_curves(analysis, bolt, case)`: velikost a fáze pro každou frekvenci.

### Kontroly
- Předepsané posuvy se odmítnou (použijte `sine_base`).
- `direct` s damping > 0 se odmítne (použijte eta nebo Rayleigha).
- Varování, když báze nese v buzeném směru méně než 90 % hmoty (cíl NASA-STD-5002B [3]).
- Báze musí patřit k tomuto modelu: s K a M analýzy odezvy platí K phi = lambda M phi (poměrné reziduum 1e-4 nebo zpětná
  chyba 1e-10) a phi^T M phi = 1 (1e-4) pro každý tvar, jinak chyba (například vlastní podpory bez bodové hmoty z modální
  analýzy).
- Předepjatá báze (K + K_G): stav pro K_G se ukládá s tvary a analýza odezvy (statická korekce, přímé řešení) používá
  stejnou K + K_G.
- Šrouby MKP: báze s jinými šrouby než analýza, nebo vlastní tvary, které nesledují tuhé plochy (poměrné residuum
  proložení nad 1e-6): chyba. Základní stav s jinými šrouby nebo bez stavu `base_case`: chyba.
  N_static - amplituda < 0: varování (spoj se může otevřít; lineární model se spojenými díly tam neplatí).

### Ověření
- `tests/test_response.py::test_modal_superposition_equals_the_direct_solution`: všechny křivky rtol 1e-7, von Mises rtol 1e-7.
- `tests/test_response.py::test_truncated_basis_with_static_correction_matches_direct`: posuv rtol 2e-3, zrychlení 1e-2.
- `tests/test_response.py::test_low_frequency_sine_is_the_static_inertia_load`: odezva při 0,1 Hz = statické zatížení 1 g s 1e-5.
- `tests/test_response.py::test_a_basis_of_another_model_is_refused`: ztracená bodová hmota je chyba, znovu zadané stejné
  prvky dají zděděný výsledek na 1e-9.
- `tests/test_response.py::test_the_response_on_a_prestressed_basis_has_its_stiffness`: pásek v tahu, 6 tvarů: kvazistatický
  průhyb konce = součet předepjatých tvarů na 2e-3.
- `tests/test_fe_bolt_dynamics.py::test_harmonic_bolt_force_modal_equals_direct`: dvě spojené desky s M10, 30 tvarů,
  100 ... 6000 Hz (f1 = 20,7 kHz), eta 0,02: N modálně = přímo na 1e-3 (změřeno 6e-4; 10 tvarů 3,6e-3: sílu šroubu
  nesou vyšší tvary), smyk a ohyb na 1e-4, při 100 Hz 1e-5.
- `tests/test_fe_bolt_dynamics.py::test_harmonic_low_frequency_bolt_force_is_the_static_one`: 0,5 Hz, osová a příčná
  síla: N, smyk a ohyb = statické síly šroubu při stejném zatížení (změřeno 4e-10, mez 1e-6).
- `tests/test_fe_bolt_dynamics.py::test_base_state_gives_the_static_state_and_a_separation_warning`: N_static = stav
  předpětí + `base_case` připojené statické analýzy na 1e-12; zatížení s amplitudou nad N_static dá varování.
- `tests/test_fe_bolt_dynamics.py::test_the_mode_shapes_are_recovered_in_the_reduced_unknowns`: K phi = lambda M phi
  získaných redukovaných tvarů na 1e-7, phi^T M phi = 1 na 1e-9.

### Zdroje
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.
2. R. W. Clough, J. Penzien: Dynamics of Structures, 2. vydání. McGraw-Hill, 1993 (modální superpozice, Rayleighovo tlumení). (neověřeno)
3. NASA-STD-5002B, oddíl 4.9.1.2: součty efektivní hmoty „often above 80 percent, with a goal of being greater than 90 percent“. NASA, 10. 3. 2026.

## random_vibration

### Účel
Efektivní hodnota (RMS, 1 sigma) odezvy na stacionární náhodné zrychlení základny zadané spektrální hustotou (PSD).

### Metoda
Pro každý výstup se z modální superpozice se statickou korekcí určí komplexní přenos H(f) na jednotkové zrychlení základny.
Rozptyl je integrál |H(f)|^2 S(f) df lichoběžníkovým pravidlem. Několik buzení `random_base` v jednom stavu je
nekorelovaných (jejich rozptyly se sčítají). RMS napětí podle von Misese je Segalmanův ekvivalent sqrt(E[sigma^T P sigma]) [2]:
integrál vm^2(Re H) + vm^2(Im H) krát S(f).
Šrouby MKP: přenos každé vnitřní síly šroubu H_B(f) = suma_j B_j H_j + B_r / (1 + i (eta + omega b)), jako u
`harmonic`. Její PSD je |H_B|^2 S(f), její RMS odmocnina z integrálu. RMS smyku je sqrt(var Vy + var Vz), RMS ohybu
sqrt(var My + var Mz) horšího konce (stejná kvadratická forma jako RMS podle von Misese).

### Proč tato volba
- Metoda ve frekvenční oblasti je přesná pro lineární soustavu a stacionární gaussovský vstup.
- RMS podle von Misese dle Segalmana je přesné; von Mises z RMS složek není.
- Jednotvarový odhad podle Milese [1] je jen kontrola; metoda bere všechny tvary a statickou korekci.

### Vnitřní postup
- Nastavení: `f_min` 0, `f_max` 0 (0 = rozsah tabulek PSD), `points` 200, `spacing` log, tlumení jako u `harmonic`, `base_case` "".
- Síť: základní síť plus 41 bodů kolem každého tvaru, f_j (1 + z x) s x = 2 tan(t), t od -1,45 do 1,45:
  vrcholy jsou široké jen asi 2 z f_j, z = zeta + eta / 2 + a / (2 w_j) + b w_j / 2 každého tvaru (všechna nastavení tlumení).
- Výsledky jsou 1 sigma; souhrn uvádí i 3 sigma (`max_3sigma`). `input_grms` = sqrt(integrál S df) pro každý stav.
- Pole: `u_rms_mm`, `von_mises_rms_MPa`, `acc_rms_g`; křivky `input_psd_g2Hz`, `max_acc_psd_g2Hz`.
- Momenty `vm_eq` (n, 4, nc): m0, m1, m2, m4 [MPa^2 Hz^p] procesu ekvivalentního napětí podle von Misese, pro spektrální únavu ([fatigue](../../../modules/feab-fatigue/docs/cs.md#fatigue)).
- Přenos absolutního zrychlení -omega^2 H + d je bezrozměrný (g na g základny), a proto násobí vstupní PSD v g^2/Hz přímo.
- Sondy ([probes](#probes)): PSD odezvy na každé frekvenci, RMS, 3-sigma a Milesovy kontroly v souhrnu.
- Šrouby MKP: redukovaná soustava, statický stav a vazby jako u `harmonic`. Uloženo pro šroub: `psd` (frekvence x 8 x
  stavy) [N^2/Hz, (N mm)^2/Hz]. Souhrn: `F_axial_rms`, `F_axial_3sigma`, `F_shear_rms`, `M_bending_rms`,
  `M_torsion_rms`, statický stav, `F_axial_max` / `F_axial_min` = N_static +/- 3 sigma.

### Kontroly
- Síly ve stavu se odmítnou (jen náhodné buzení základnou).
- Varování při méně než 90 % efektivní hmoty jako u `harmonic`.
- Šrouby MKP: jako u `harmonic`; varování o otevření spoje používá N_static - 3 sigma.

### Ověření
- `tests/test_response.py::test_random_tip_rms_against_the_single_mode_formula`: RMS konce na 3 % od jednotvarového vzorce; `input_grms` s 1e-3.
- `tests/test_response.py::test_random_acceleration_below_the_first_mode_equals_the_input`: pod prvním tvarem se konstrukce pohybuje
  se základnou: RMS zrychlení konce = vstupní grms na 1 %, největší PSD zrychlení = vstupní PSD na 2 %.
- `tests/test_response.py::test_the_random_response_does_not_depend_on_the_grid`: 150 a 3000 bodů, Rayleigh a, b nebo eta: 0,5 %.
- `tests/test_fe_bolt_dynamics.py::test_random_bolt_psd_is_the_harmonic_transfer_and_its_rms_the_integral`: PSD síly
  šroubu = |N na g harmonické analýzy|^2 x S na společných frekvencích na 1e-9; RMS = odmocnina lichoběžníkového
  integrálu PSD na 1e-12.

### Zdroje
1. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
2. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
3. NASA-STD-5002B, oddíl 4.9.1.2 (cíl efektivní hmoty 90 %). NASA, 10. 3. 2026.

## response_spectrum

### Účel
Špičková odezva na ráz základny zadaný spektrem rázové odezvy (SRS).

### Metoda
Tvar j odpovídá špičkovým modálním posuvem |Gamma_j . d| SRS(f_j) / omega_j^2 (SRS čtené jako pseudozrychlení).
Modální špičky se kombinují metodou SRSS nebo CQC s korelací podle Der Kiureghiana [1, 2]:
rho_ij = 8 zeta^2 (1 + r) r^1,5 / ((1 - r^2)^2 + 4 zeta^2 r (1 + r)^2), r = omega_j / omega_i.
Chybějící hmota (to, co spočtené tvary nenesou) je statická korekce krát zrychlení nulové periody (SRS při
nejvyšší frekvenci); přičítá se metodou SRSS.
Šrouby MKP: každá vnitřní síla šroubu se kombinuje jako složka napětí (modální špičky B_j krát modální špička se
znaménkem, SRSS nebo CQC, plus B_r ZPA metodou SRSS). Špička smyku = sqrt(Vy^2 + Vz^2) zkombinovaných složek, špička
ohybu stejně pro horší konec.

### Proč tato volba
- Metoda spektra odezvy je standardní rychlý odhad pro ráz; CQC je správná i pro blízké tvary.
- Člen chybějící hmoty zachová kvazistatickou část vynechaných tvarů.

### Vnitřní postup
- Nastavení: `combination` srss, `damping` 0,05 (jen pro CQC; Q spektra SRS by mu mělo odpovídat), `base_case` "".
- Posuvy a složky napětí se kombinují po složkách; von Mises se počítá ze zkombinovaných složek
  (běžná praxe; znaménka složek se ztratí).
- Několik směrů `shock_base` v jednom stavu se kombinuje metodou SRSS.
- Tabulka SRS se interpoluje v log-log. Nad tabulkou má tvar hodnotu nejvyšší frekvence (ZPA: sleduje základnu). Pod tabulkou
  pokračuje její první sklon (tabulka, která tam klesá: její první hodnota) s varováním, když tam leží buzený tvar: zadejte
  SRS od nižší frekvence.
- Sondy ([probes](#probes)): špičkové hodnoty stejnou kombinací, špičkové absolutní zrychlení v g.
- Šrouby MKP: redukovaná soustava, statický stav a vazby jako u `harmonic`. Uloženo pro šroub: `peak` (1 x 8 x stavy).
  Souhrn: `F_axial_peak`, `F_shear_peak`, `M_bending_peak`, `M_torsion_peak`, statický stav, N_static +/- špička.

### Kontroly
Síly ve stavu se odmítnou. Varování při méně než 90 % efektivní hmoty jako u `harmonic`. Šrouby MKP: jako u
`harmonic`; varování o otevření spoje používá N_static - špička.

### Ověření
- `tests/test_response.py::test_shock_tip_against_the_dominant_mode`: posuv konce SRSS na 3 % od dominantního tvaru; CQC = SRSS na 1 % pro oddělené tvary.
- `tests/test_response.py::test_a_shock_spectrum_above_the_first_mode_still_loads_it`: ploché SRS od 10 Hz a od 500 Hz (nad prvním
  tvarem) dají stejný posuv; druhé s varováním.
- `tests/test_fe_bolt_dynamics.py::test_srs_bolt_peak_is_the_hand_mode_combination`: 4 tvary, SRSS: špička osové síly
  šroubu = ruční kombinace modálních sil šroubu a chybějící hmoty ze samostatného řídkého řešení K^-1 (-M r) na 1e-6;
  modální zatížení = -Gamma_z báze na 1e-9.

### Zdroje
1. A. Der Kiureghian: A response spectrum method for random vibration analysis of MDF systems. Earthquake Engineering and Structural Dynamics 9 (5), 419-435, 1981.
2. E. L. Wilson, A. Der Kiureghian, E. P. Bayo: A replacement for the SRSS method in seismic analysis. Earthquake Engineering and Structural Dynamics 9 (2), 187-192, 1981. (neověřeno)

## frame_static

### Účel
Statika rámů a příhradových konstrukcí bez sítě: posuvy uzlů, reakce, průběhy N, V, T, M a krajní normálové napětí.

### Metoda
Přesný prostorový Timošenkův prutový prvek [1] (lokální x = osa prutu, y a z = hlavní osy průřezu):
osově EA/L, krut GJ/L (J = Saint-Venantova konstanta), ohyb v rovinách xy a xz nezávisle s
phi = 12 EI / (G A_s L^2). Jeden prvek na přímý prut je přesný pro uzlová zatížení, lineární spojitá zatížení a teplotu.
Ekvivalentní zatížení lineárního q: integrál N^T q dx s Timošenkovými tvarovými funkcemi (3 Gaussovy body, přesné do stupně 5).
Klouby (uvolněné koncové síly): statická kondenzace K* = K_rr - K_rc K_cc^-1 K_cr.
Průběhy plynou analyticky z koncových sil (N, V kvadratické, M kubický, posuvy do stupně 5), vzorkované rovnoměrně a navíc v každém V = 0.

### Proč tato volba
- Přesný prvek nepotřebuje dělení, takže soustava je malá a průběhy jsou přesné.
- Smyková deformace je ve výchozím stavu zahrnuta (`Frame.shear`); A_s = nekonečno dává Eulerův-Bernoulliho prut.

### Vnitřní postup
- Nastavení: `samples` 21 na prut (méně pro rámy nad 150 nebo 600 prutů: 11 nebo 7).
- Smykové plochy: [analytika: shear_areas](analytic.md#shear_areas). Střed smyku = těžiště, bez deplanace.
- Oblouky: tětivy nejvýše `arc_angle` (výchozí 2 stupně), nejméně 8 úseků (chyba O(h^2)).
- Osa z průřezu bez zadaného `up` je globální Z; prut do 18 stupňů od svislice (|x_z| >= 0,95) bere globální X, průřez se
  tedy při překročení této meze otočí. U skloněných sloupů proto zadejte `up`.
- Uvolněný krut na konci oblouku se kondenzuje v krajním prvku jako kloub (krut se podél oblouku mění s ohybem). Krajní prvek je
  tětiva, chyba proto klesá s délkou úseku: čtvrtkruh po 2 stupních má největší krut o 8 % jiný, po 0,5 stupně o 2 %.
- Přímé pruty bez krutu (příhradové, uvolněný krut) mají J = 0; jejich vnitřní uzly dostanou pružinu ve směru osy prutu
  s největší rotační tuhostí, takže otáčení kolem osy má tuhost (`_spin_penalty`). Řešení se nezmění.
- Teplota: osově alpha dT a křivost alpha dT_g / h (h = výška obrysu průřezu).
- Jeden rozklad rslab ve float64 pro všechny stavy, zpřesnění do 1e-14 (nejvýše 5 kroků).
- Mechanismus se hlásí se svým uzlem: tři kroky inverzní iterace s K + 1e-8 diag(K) najdou největší volný pohyb.

### Kontroly
- Globální rovnováha sil a momentů s přesně integrovaným zatížením: nerovnováha nad 1e-6 je chyba. Měřítko má dolní mez
  1e-9 max(EA) (síla poměrné deformace 1e-9).
- Uzlové reziduum volných posuvů se hlásí (`node_residual`).
- Uzel, který nic nedrží, zatížení uzlu, který nenese žádný prut, uvolněné síly, které se vylučují: chyba s názvem.

### Ověření
`tests/test_frame_cases.py`: F1 konzola se smykem a krutem s 1e-9; F2 prostý nosník s 1e-9; F3 portálový rám (metoda deformační) s 1e-5;
F4 čtvrtkruhový oblouk proti Castiglianovi 2e-4 (tětivy 0,5 stupně) a 2e-3 (2 stupně); F5 příhrada s 1e-10; F6 Gerberův nosník 1e-10;
F10 natočený průřez a rotační pružina 1e-10; F11 rovnováha uzlů prostorového rámu 1e-10; F14 teplota 1e-12.
`tests/test_frame.py`: tuhost = energie deformace (rtol 1e-11), jádro tuhých pohybů, kondenzace kloubu (3qL/8 s 1e-12), hlášení mechanismu.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, New York, 1968 (dotisk Dover 1985).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012.

## frame_modal

### Účel
Vlastní frekvence rámu.

### Metoda
K phi = lambda M phi s konzistentní Timošenkovou hmotou: posuv rho A, rotační setrvačnost rho I, krut rho (I_y + I_z),
integrováno 4 Gaussovými body (přesné do stupně 7). Hmota na jednom prvku není přesná (chyba O(h^2)), proto se přímé pruty
dělí na `segments` prvků. Řešič vlastních čísel je stejný jako u `modal` ([řešiče: arpack](solvers.md#arpack)).

### Proč tato volba
Stejný ovladač jako u `modal` dává úplnost dokázanou Sturmovým počtem i pro rámy (starší kód FEA Studia používal prosté `eigsh`).

### Vnitřní postup
- Nastavení: `modes` 10, `segments` 8. Hustý LAPACK do 900 volných stupňů volnosti.
- Podepřený rám se nejprve rozloží: mechanismus se hlásí se svým uzlem.
- Rám bez podpor a pružin je volné těleso: o 6 tvarů více, posun 1e-6 min(K_ii / M_ii), tuhý tvar při
  lambda < 1e-8 max(K_ii / M_ii) matice bez pružin proti otáčení.
- Participace, efektivní hmoty a celková hmota jako u `modal` (volné stupně volnosti, rotace kolem počátku).

### Kontroly
Reziduum každé pružné dvojice, úplnost podle Sturma, hustota každého materiálu průřezu.

### Ověření
- `tests/test_frame_cases.py::test_f7_natural_frequencies_of_a_simple_beam`: 1e-4, 1e-3, 5e-3 pro první tři ohybové tvary; krut 3e-3.
- `tests/test_frame_cases.py::test_f12_torsional_frequency_converges_with_order_two`: poměr chyb 4,0 +- 5 % mezi 8 a 16 prvky.
- `tests/test_frame.py::test_modal_simply_supported_timoshenko_and_buckling_euler`: Timošenkova frekvence s 2e-4.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968.
2. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.

## frame_buckling

### Účel
Lineární vzpěr rámu: součinitele kritického zatížení jednoho referenčního zatěžovacího stavu a tvary vybočení.

### Metoda
(K + lambda K_G) phi = 0. K_G = integrál N(x) N_v'^T N_v' dx s Timošenkovými funkcemi (3 Gaussovy body), N kladné v tahu.
Tlačený prut má záporné K_G, takže ovladač řeší K phi = lambda B phi s B = -K_G jako
B phi = nu K phi, lambda = 1/nu, největší nu první. Sturmův počet čte inerci K + sigma K_G: počet jejích záporných
pivotů je počet součinitelů zatížení v (0, sigma). Timošenkovy funkce automaticky dávají Engesserovu korekci na smyk [2].

### Proč tato volba
- Vlastní geometrická tuhost nad společným ovladačem vlastních čísel dává dokázanou sadu nejnižších součinitelů.
- Starší kontrola FEA Studia programem MYSTRAN u prostorových rámů s ohybově-zkrutnými tvary nekonvergovala.

### Vnitřní postup
- Nastavení: `modes` 4, `segments` 8, `torsion` 0 (1 přidá člen N (I_y + I_z) / (A L) Saint-Venantova krutu).
- Právě jeden zatěžovací stav (referenční zatížení); nejprve proběhne jeho statika.
- Hlásí se jen lambda > 0; lambda < 0 by obrátilo zatížení.
- Tvary se normují na max |posuv| = 1.
- Meze: lineární (bez imperfekcí, bez plasticity), bez deplanace, bez klopení. Pruty posuďte také podle EN 1993-1-1, 6.3.

### Kontroly
Žádný tlačený prut (N < -1e-12 max |N|): chyba. Žádný kladný součinitel: chyba. Reziduum každé dvojice.

### Ověření
- `tests/test_frame_cases.py::test_f13_column_buckling`: Euler beta = 1, 2, 0,699 (20,19 EI/L^2) a Engesser, 1e-3 až 1e-4 podle dělení.
- `tests/test_frame_cases.py::test_f9_buckling_euler_with_engesser`: 2e-4.
- `tests/test_frame.py::test_buckling_without_compression_is_an_error`.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (geometrická tuhost).
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (oddíl 2.17, vliv posouvající síly na kritické zatížení).
3. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1: Obecná pravidla a pravidla pro pozemní stavby, článek 6.3.

## model_check

### Účel
Kontroly kvality objemového modelu před výpočtem zatížení: hmotové vlastnosti, tvary volného tělesa, deformační energie
tuhých pohybů (NASA-STD-5002B 4.9.3.1 [LAR 69] a, b, c, d), reakce při jednotkovém 1 g a kvalita připojené modální báze.
Jeden výpočet dá tabulku: každá kontrola má hodnotu, mez, stav (vyhovuje, nevyhovuje, varování, nelze použít), odkaz a vysvětlení.

### Metoda
- Hmotové vlastnosti: tuhá matice hmotnosti R^T M R konzistentní hmoty všech stupňů volnosti (podpory se nepoužijí),
  R = šest tuhých pohybů kolem počátku. Dá hmotu, těžiště, tenzor setrvačnosti k počátku a k těžišti a hlavní momenty.
- Tvary volného tělesa: nejnižších 6 + `free_modes` tvarů modelu bez podpor (vlastní řešič analýzy `modal`).
  Frekvence tuhých tvarů jsou Ritzovy hodnoty K na 6 nejnižších vypočtených vektorech.
- Deformační energie: 0,5 r^T K r a |K r| šesti jednotkových tuhých pohybů (1 mm, 1 rad kolem těžiště), K bez podpor.
- Jednotkové 1 g: statika s podporami pod 9810 mm/s^2 v X, Y a Z; součet reakcí proti tíze.
- Modální báze (vazba `basis`, nepovinná): kumulativní efektivní hmota v každém směru; nejvyšší tvar proti 1,5 x `cutoff_Hz`.
- Singularity uzlů: stupně volnosti K bez podpor, které nemají tuhost.
- Jednotková teplota (termoelastická kontrola ECSS-E-ST-32-03): model na staticky určité podpoře 3-2-1 (uzel a: x, y, z;
  uzel b daleko od a: dvě složky napříč a-b; uzel c daleko od přímky a-b: složka ve směru normály roviny a-b-c; uzly
  vázané rovnicemi se nepoužijí; podpory a pružiny se pominou) pod rovnoměrným +1 K s alfa každého materiálu (teplotní
  síly tet10 analýzy `static`). Model s jednou alfa se volně roztáhne, největší napětí von Mises musí být pod 1e-6 x
  E alfa dT.

### Proč tato volba
Kontroly NASA-STD-5002B najdou chyby modelu, které výpočet zatížení neukáže: chybnou hmotu, uzemnění (tuhý pohyb, který
ukládá energii), mechanismy (více než 6 nulových tvarů) a neúplnou modální bázi. Jeden typ analýzy je drží pohromadě s odkazy,
takže je protokol může citovat. Kontrola 1 g ve standardu není; je to běžná průmyslová praxe a najde cesty zatížení do země,
které podpory nevidí.

### Vnitřní postup
- Nastavení: `free_modes` 4, `target_mass` 0 t (0 = bez kontroly), `mass_tol` 0,01, `target_cg_x/y/z` 0 mm, `cg_tol` 0 mm
  (0 = bez kontroly), `cutoff_Hz` 0 (0 = bez kontroly). Analýza přijímá volné těleso (`REQUIRES_SUPPORT` False).
- Mez tuhých tvarů 1e-4 Hz (LAR 69 a). Ve float64 nemohou frekvence tuhých tvarů klesnout pod mez zaokrouhlení uložené K,
  f_floor = sqrt(eps max |r|^T |K| |r| / r^T M r) / (2 pi). Jemná tuhá síť má f_floor nad 1e-4 Hz (ocel, tet10 10 mm:
  asi 1e-2 Hz). Pak je mezí f_floor a stav je varování, ne selhání; důkazem, že model není uzemněný, je kontrola deformační energie.
- Nevyhovuje: počet tvarů pod mezí není 6, nebo první pružný tvar je pod 1e3 x mez (konvence FEAB).
- Mez deformační energie: 1e-10 x max K_ii x max |r|^2 (energie) a 1e-10 x max K_ii x max |r| (síla). To je výchozí
  hodnota MSC Nastran GROUNDCHECK, ne hodnota NASA.
- 1 g: tíha W = m g, m z hmotových vlastností; vyhovuje, když |součet reakcí + součet zatížení| / W <= 1e-6 v každém směru.
  Model bez podpor dá "nelze použít"; mechanismus dá selhání.
- Efektivní hmota: 90 % a obvyklých 80 % je cíl standardu, ne požadavek: nižší hodnota je varování.
  Báze má být s vetknutým základem (LAR 26); báze volného tělesa dá varování.
- Další bloky tuhosti diskrétního modelu (`arrays` `stiffness_conn`, `stiffness_blocks`) se přidají ke K, takže pružina do
  země se ukáže v kontrolách volného tělesa, deformační energie a 1 g.
- Jednotková teplota: `MATERIAL_DATA` = relace zkopíruje pole materiálů (alfa); nevyhovuje = jedna alfa a napětí nad
  mezí, s uzlem největšího napětí; varování = díly s různou alfa (napětí je dané návrhem); nelze použít = žádný materiál
  s alfa. Kontrola najde prvky, které se neroztahují s konstrukcí: tuhé plochy bodových hmot (RBE2), tuhé spoje, šrouby
  a vazbové rovnice uvnitř modelu. Opěrné plochy FE šroubů se roztahují s dílem a nosníky šroubů se prodlouží o alfa L
  jako ve `static` (posuny na 1 K: `con_th1_dof`, `con_th1_off`, `con_beam_gth1`); tuhá plocha bodové hmoty nebo tuhého
  vzdáleného zatížení se neroztahuje, a proto ji kontrola najde.
- Šrouby ([spoje: bolt](connections.md#bolt)): každá kontrola používá redukované neznámé eliminace vazeb:
  K = T^T K T s nosníky šroubů, M = T^T M T a k tomu hmotnost šroubu (dřík, hlava, matice, podložky), tuhé pohyby převedené přes T.
  Hmotové vlastnosti zahrnují hmotnost šroubů (`bolt_mass_t`). Kontrola 1 g zatíží i hmotnost šroubů.
  Singulární stupeň volnosti bodu tuhého tělesa je pojmenovaný jako takový.

### Kontroly
Shoda matice hmotnosti a integrace po prvcích (hmota a těžiště s 1e-9; se šrouby integrace přidá hmotnost
každého šroubu v jeho těžišti `cg_mm`); každá kontrola, kterou nelze provést, nevyhoví s důvodem.

### Ověření
- `tests/test_model_check.py::test_mass_properties_of_a_box_against_the_closed_form`: hmota rho V, těžiště a tenzory setrvačnosti (těžiště, počátek) s 1e-9.
- `tests/test_model_check.py::test_free_free_six_rigid_modes_below_the_nasa_limit`: 6 tuhých tvarů pod 1e-4 Hz (hrubý kvádr 2 m).
- `tests/test_model_check.py::test_fine_stiff_mesh_is_at_the_rounding_floor_warning_not_failure`: tuhé tvary pod f_floor.
- `tests/test_model_check.py::test_rigid_motion_strain_energy_is_zero`: energie pod 1e-14 max K_ii max |r|^2.
- `tests/test_model_check.py::test_unit_gravity_reactions_equal_the_weight`: reakce = tíha s 1e-9.
- `tests/test_model_check.py::test_grounded_model_fails_strain_energy_and_free_free`: pružina 1 N/mm do země nevyhoví ve 3 kontrolách.
- `tests/test_model_check.py::test_session_without_and_with_a_modal_basis`: nepovinná vazba, efektivní hmota, mezní frekvence.
- `tests/test_fe_bolt_eigen.py::test_model_check_passes_on_the_bolted_assembly`: dvě sešroubované desky, hmota = síť + šroub
  s 1e-12, 6 tuhých tvarů, poměr sil tuhých pohybů pod 1e-12, reakce 1 g = tíha i se šroubem.
- `tests/test_model_check.py::test_unit_temperature_of_one_material_is_stress_free`: poměrné napětí pod 1e-9.
- `test_unit_temperature_finds_a_rigid_face_and_two_alphas`: tuhá bodová hmota na horní ploše nevyhoví a největší
  napětí je na té ploše; spojené díly z oceli a hliníku dají varování.
- `tests/test_fe_bolt_eigen.py::test_unit_temperature_of_the_bolted_assembly_is_stress_free`: desky a M10 s jednou alfa
  vyhoví.

### Zdroje
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026, 4.9.3.1 [LAR 69] (kontroly modelu), 4.9.1.2 [LAR 51] (cíl efektivní hmoty), 4.4.2.2 [LAR 26] (1,5 x mezní frekvence). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. ATA Engineering: FEA model checking procedures (jednotková tíže, tvary volného tělesa); webinář o uzemnění (práh GROUNDCHECK 1e-10 x největší diagonální tuhost). https://ata-e.com/resources/fea-model-checking-procedures (neověřeno proti příručce MSC)
3. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2. vydání. SIAM, 2002 (mez zaokrouhlení kvadratické formy).
4. ECSS-E-ST-32-03C: Space engineering - Structural finite element models. ESA-ESTEC, 2008 (kontroly modelu). (neověřeno)

## buckling

### Účel
Lineární vzpěr těles (tet10): součinitele kritického zatížení jednoho statického zatěžovacího stavu (referenční zatížení) a tvary vybočení.

### Metoda
(K + lambda K_G) phi = 0. K_G je geometrická (počáteční napjatostí daná) tuhost statického stavu
([vazby: base_state](links.md#base_state)):
K_G[3i + a, 3j + b] = delta_ab integrál G_i^T S G_j dV, kde G_i = grad N_i a S je napětí 3 x 3, ve 4 Gaussových bodech K [2].
S se v bodech znovu spočte z posuvů stavu: S = C (B u - alpha dT (1, 1, 1, 0, 0, 0)),
vzorec výpočtu napětí. K_G je kladná v tahu. Tlačené těleso má zápornou K_G, takže ovladač řeší
K phi = lambda B phi s B = -K_G jako B phi = nu K phi, lambda = 1/nu, největší nu první.
Sturmův počet čte inerci K + sigma K_G: počet jejích záporných pivotů je počet součinitelů zatížení v (0, sigma).

### Proč tato volba
- Společný ovladač vlastních čísel ([řešiče: arpack](solvers.md#arpack)) dokáže, že sada nejnižších součinitelů je úplná.
  Násobné dvojice (čtvercový nebo kruhový sloup) se najdou společně.
- Napětí v Gaussových bodech (ne zprůměrované napětí v uzlech) dělá K_G konzistentní s K a s teplotním přetvořením.
- Stejný postup jako `frame_buckling`, takže oba typy používají jednu znaménkovou konvenci.

### Vnitřní postup
- Nastavení: `modes` 4, `base_case` "" (název statického zatěžovacího stavu; prázdné = jediný stav).
- Role vazby `base_state` -> analýza `static` (povinná). Podpory: vlastní, nebo podpory statické analýzy, když vlastní nemá.
- Hustý LAPACK do 600 volných stupňů volnosti, jinak Lanczos nad jedním rozkladem K v rslab (posun 0, K pozitivně definitní).
- Hlásí se jen lambda > 0: násobí referenční zatížení. lambda < 0 by obrátilo zatížení.
- Tvary se normují na největší posuv uzlu 1.
- Meze: lineární (bez imperfekcí, bez plasticity), mrtvá zatížení (tlak nesleduje deformaci), předpětí je lineární statické napětí.
  Výsledek posuďte také podle normy.
- Šrouby ([spoje: bolt](connections.md#bolt)): K = T^T K T s nosníky šroubů. K_G = T^T K_G,solid T + sum N_b K_G,b,
  kde N_b je osová síla šroubu b v případu a K_G,b geometrická tuhost nosníku šroubu pro 1 N
  (`feab.analytic.frame.beam_kg`). Nastavení `include_preload` 1 (výchozí): předpětí je konstantní část stavu,
  (K + K_G,preload + lambda K_G,load) phi = 0, takže lambda násobí zatížení a předpětí zůstane F_V.
  0: samotný zatěžovací případ. `base_case` = případ předpětí: lambda násobí předpětí.
- Tuhé dosedací plochy přenášejí síly bez geometrické tuhosti (jako prvek RBE2). Když plocha nese část
  hlavního tlaku, lambda je trochu vyšší (změřeno +1,6 % s plochou dlouhou 5 mm na sloupu 200 mm).

### Kontroly
- Se šrouby: výchozí stav a analýza vzpěru musí mít stejné šrouby. K + K_G,preload není pozitivně definitní: chyba.
- Žádné hlavní napětí pod -1e-9 měřítka napětí (většího z největšího hlavního napětí a členů C eps a C alpha dT): chyba „no compression“.
- Žádný kladný součinitel: chyba. Reziduum každé dvojice (1e-8, nebo zpětná chyba 1e-12), úplnost podle Sturma.
- Základní stav musí patřit ke stejné síti a ke stejným materiálům.

### Ověření
- `tests/test_buckling.py::test_geometric_stiffness_energy_of_a_uniform_stress`: u^T K_G u lineárního pole při jednoosém napětí, rtol 1e-12.
- `tests/test_buckling.py::test_pinned_column_against_euler_and_the_repeated_pair`: kloubový sloup 10 x 10 x 400 (polovina modelu), lambda na 2 % od
  Eulera s Engesserovou korekcí na smyk (změřeno -0,8 %), dvojice x / y s 1e-3 (změřeno 1,4e-4), třetí půlvlna na 2 % (změřeno -1,0 %).
- `tests/test_buckling.py::test_fixed_free_column_against_euler`: 2 % (změřeno +0,5 %).
- `tests/test_buckling.py::test_thermal_prestress_of_a_fixed_fixed_column`: ohřátý oboustranně vetknutý sloup, 4 pi^2 EI / L^2 na 3 % (změřeno -0,7 %).
- `tests/test_buckling.py::test_sparse_path_equals_the_dense_solution`: rtol 1e-8.
- `tests/test_buckling.py::test_free_thermal_expansion_and_tension_have_no_critical_load`, `test_base_case_is_chosen_by_name`,
  `test_session_links_static_to_buckling_and_prestressed_modal`.
- `tests/test_fe_bolt_eigen.py::test_bolted_column_buckles_like_the_bonded_one_and_the_dense_reference`: viz [spoje: bolt](connections.md#bolt).

### Zdroje
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (kapitola 2, Eulerovy pruty; oddíl 2.17, vliv posouvající síly).
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4. vydání. Wiley, 2002 (kapitola o zpevnění napětím a vzpěru: geometrická tuhost těles). (neověřeno)
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (linearizovaný výpočet vzpěru). (neověřeno)
4. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23, klíčové slovo *BUCKLE (stejný lineární výpočet vzpěru těles).

## probes

### Účel
Odezva ve zvolených bodech modelu, například v místě, kde na panelu sedí přístroj. Sonda je bod nebo výběr ploch.
Ukládá jen křivky, ne celá pole. Sondy zaznamenávají analýzy `harmonic`, `random_vibration`, `response_spectrum`,
`transient` a `explicit_dynamics`.

### Metoda
- Bod, `location` interpolate: program najde prvek tet10, ve kterém bod leží. Newtonovy iterace na zakřiveném
  zobrazení prvku dají místní souřadnice (r, s, t). Váhy jsou 10 tvarových funkcí N_i(r, s, t). Hodnota sondy je
  sum_i N_i v_i pro každou uzlovou veličinu v.
- Bod, `location` node: nejbližší uzel, váha 1.
- Výběr: prostý průměr přes uzly jeho ploch. Rohové a středové uzly mají stejnou váhu.
- Napětí sondy je interpolovaný uzlový (průměrovaný) tenzor napětí. Von Mises je von Mises tohoto tenzoru.
- Absolutní zrychlení v g = relativní zrychlení + zrychlení základny.

Podle typu analýzy:
- `harmonic`: komplexní hodnota na každé frekvenci (amplituda a fáze): posuv, absolutní zrychlení, složky napětí.
  Von Mises: největší hodnota přes fázi. Přenos (transmissibility) = absolutní zrychlení / amplituda buzení základny
  (g na g) a amplituda buzení.
- `random_vibration`: jednostranné PSD na každé frekvenci sítě: složky posuvu, složky absolutního zrychlení, složky
  napětí a ekvivalentní PSD von Mises G_vm = (vm^2(Re H) + vm^2(Im H)) S(f), kvadratická forma podle Segalmana [1],
  a PSD buzení. RMS = odmocnina lichoběžníkového integrálu přes tutéž síť.
- `response_spectrum`: špičkové hodnoty v sondě kombinací analýzy (SRSS nebo CQC) a chybějící hmota. Špičkové
  absolutní zrychlení: tvar j přidá své pseudozrychlení -phi_j p_j SRS(f_j); chybějící hmota přidá
  (d + sum_j phi_j p_j) ZPA (p_j = -Gamma_j . d).
- `transient`, `explicit_dynamics`: průběh v každém časovém kroku dt, ne jen ve výstupních snímcích: posuv, absolutní
  zrychlení, složky napětí a von Mises. Explicitní podkroky se neukládají.

### Proč tato volba
- Interpolace tvarovými funkcemi dá hodnotu přímo v bodě, mezi uzly. Program hlásí náhradu uzlem, takže uživatel ví,
  ke kterému bodu hodnoty patří.
- Průměr přes výběr je pohyb tuhého přístroje upevněného na plochu.
- Jen křivky: sonda stojí několik čísel na časový krok nebo frekvenci. Paměť analýzy neroste s počtem sond úměrně síti.
- PSD von Mises podle kvadratické formy dá po integraci RMS podle Segalmana. PSD samotné hodnoty von Mises neexistuje.
- Milesův vzorec [2] je jednotvarová kontrola RMS. Není to výsledek.

### Vnitřní postup
- Příkaz `add_probe(analysis, name, point | selection, quantities, location, tolerance)`. Přidá prvek `probe`
  (doména tool) do seznamu `probes` analýzy. `quantities`: libovolné z displacement, acceleration, von_mises, stress;
  výchozí první tři.
- Diskretizace: jeden řádek vah přes uzly na sondu (pole CSR `probe_ptr`, `probe_node`, `probe_w`) a popis každé
  sondy v `info["probes"]` (metoda, prvek, místní souřadnice, vzdálenost).
- Bod těsně mimo síť (zakřivená plocha za tětivou, zaokrouhlovací chyba) se přesune na nejbližší prvek, když je v
  toleranci. Tolerance `tolerance` [mm]; 0 = 5 % velikosti prvku u bodu. Když to selže, program vezme nejbližší uzel v
  toleranci a popis to uvede (metoda "node").
- Časové integrace: posuv a zrychlení sondy se ukládají v každém kroku. Ukládají se také posuvy záplaty prvků kolem
  uzlů sondy. Na konci dá jedno dopočítání napětí na této záplatě napětí všech kroků. Záplata má všechny prvky kolem
  uzlů sondy, takže uzlové průměry jsou stejné jako na celé síti. Změna teploty v čase použije změnu každého kroku.
- Výsledky: `probes[name][key]`. Klíče u_mm, acc_g, transmissibility, input_g, S_MPa, von_mises_MPa (`harmonic`,
  `response_spectrum`, `transient`, `explicit_dynamics`); u_psd_mm2Hz, acc_psd_g2Hz, S_psd_MPa2Hz,
  von_mises_psd_MPa2Hz, input_psd_g2Hz (`random_vibration`). Osa 0 = frekvence, časový krok nebo jeden řádek
  (špičkové hodnoty). Zůstanou jen klíče požadovaných veličin.
- Souhrn (`summary`): pro každou sondu a zatěžovací stav špičky s jejich frekvencí nebo časem. Náhodné kmitání: RMS,
  RMS složek, 3-sigma, špička PSD a dvě Milesovy kontroly s Q = 1 / (2 zeta) ve špičce PSD sondy f_n:
  `grms` = sqrt(pi/2 f_n G_out(f_n) / Q) ze špičky sondy, `grms_sdof` = sqrt(pi/2 f_n Q G_in(f_n)).
  Rozhodnutí vlastníka (29. 11. 2026): hlavní kontrolní hodnota je `grms`, klasický Miles zůstává vedle jako `grms_sdof`.
- Příkaz `probe_curves(analysis, probe, quantity, case)`: křivky jako JSON se 6 platnými číslicemi; komplexní hodnoty
  jako velikost a fáze ve stupních; hodnota, která neexistuje (bez buzení základny), je null.

### Kontroly
- Sonda v typu analýzy, který sondy nezaznamenává: chyba (`add_probe` i diskretizace).
- Není zadán právě jeden z bodu a výběru, neznámá veličina, jméno použité dvakrát: chyba.
- Bod mimo síť dál, než je tolerance: chyba.

### Ověření
- `tests/test_probes.py::test_locate_interpolates_inside_and_refuses_outside`: tvarové funkce reprodukují bod na
  1e-10 mm; v uzlu je váha tohoto uzlu 1; bod 1e-4 mm mimo se přesune na síť; 10 mm mimo: chyba.
- `tests/test_probes.py::test_harmonic_transmissibility_at_the_tip`: na 1 Hz |T| = 1 na 1e-4; v první ohybové rezonanci
  |T| = Q Gamma phi jednoho tvaru na 3 %; sonda v uzlu = obálka zrychlení v tomto uzlu na 1e-9.
- `tests/test_probes.py::test_random_psd_of_a_probe_integrates_to_the_field_rms`: RMS z PSD sondy (posuv, zrychlení,
  von Mises) = RMS pole v tomto uzlu na 1e-9; rozptyl von Mises = m0; Milesův `grms` = RMS pásma prvního tvaru na 5 %.
- `tests/test_probes.py::test_response_spectrum_probe_at_a_node_equals_the_field`: posuv a von Mises = pole na 1e-9;
  zrychlení při plochém SRS = 100 g sqrt(sum (Gamma phi)^2 + (1 - sum Gamma phi)^2) na 1e-9 (SRSS), 2 % (CQC).
- `tests/test_probes.py::test_transient_probe_history_at_every_step_equals_the_frames` (`transient`, `explicit_dynamics`):
  ve výstupních snímcích posuv a absolutní zrychlení = pole na 1e-12, von Mises na 1e-9; průměr výběru = průměr uzlů
  jeho ploch.
- `tests/test_probes.py::test_probe_refusals`, `tests/test_probes.py::test_probes_are_saved_with_the_project`.

### Zdroje
1. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
2. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.

## nonlinear_static

### Účel
Nelineární statika těles (tet10): pružně-plastické materiály s izotropním, lineárním kinematickým nebo lineárním
kombinovaným zpevněním, volitelně velké deformace (NLGEOM), posloupnost kroků řízených zatížením (například zatížení, odlehčení, nové zatížení) a penaltový kontakt
mezi dvěma výběry ploch nebo na styku dvou dílů síťovaných spolu (bez tření nebo s Coulombovým třením). Řeší ji
CalculiX
([řešiče: calculix](solvers.md#calculix)). Použijte ji, když je lineární výsledek `static` nad mezí kluzu
a je potřeba plastické přetvoření, zbytkové přetvoření nebo mezní plastické zatížení.
Patří sem i hyperelastické materiály (pryž, elastomery) a Nortonovo tečení pod drženým zatížením.

### Metoda
- Materiálový zákon: podmínka plasticity von Mises, asociované tečení, izotropní, kinematické nebo kombinované zpevnění
  (níže), malé přetvoření (bez NLGEOM) nebo
  formulace velkých přetvoření v programu CalculiX (NLGEOM) [1, 2]. Křivka zpevnění je tabulka (mez kluzu, ekvivalentní
  plastické přetvoření). První plastické přetvoření je 0. Za posledním bodem napětí zůstává stálé (CalculiX `*PLASTIC` [1]).
- Bilineární křivka z polí materiálu: mez kluzu `Re`, tečný modul `plastic_Et` celkového přetvoření
  (0 = ideálně plastický). Plastický modul zpevnění je H = E Et / (E - Et) [3], tabulka je (Re, 0), (Re + H, 1).
- Tabulka z pole materiálu `plastic_curve` = [(napětí, plastické přetvoření), ...]: nahrazuje Re a plastic_Et.
- Pravidlo zpevnění (pole materiálu `plastic_hardening`) [1, 2, 3]:
  - `isotropic` (výchozí): plocha plasticity roste, její střed zůstává. Po zatížení na sigma_1 > Re začne zpětné
    plastické tečení při -sigma_1.
  - `kinematic`: lineární kinematické zpevnění. Plocha plasticity má stálý poloměr Re a její střed (zpětné napětí) se
    posouvá s plastickým přetvořením. Zpětné plastické tečení začne při sigma_1 - 2 Re (Bauschingerův jev).
  - `combined`: lineární zpevnění H rozdělené na kinematickou část b H a izotropní část (1 - b) H,
    b = `plastic_kinematic_share` (výchozí 0.5). Zpětné plastické tečení začne při sigma_1 - 2 (Re + (1 - b) H eps_p).
  - Kinematické a kombinované zpevnění potřebují lineární zpevnění: Re s plastic_Et, nebo `plastic_curve` s nejvýše dvěma body.
- Rovnovážná dráha: Newtonova-Raphsonova iterace programu CalculiX v každém přírůstku, automatické řízení přírůstku
  (počáteční, nejmenší, největší přírůstek, největší počet přírůstků) [1, 4].
- Kroky: nastavení `sequence` = "Stav*součinitel, Stav*součinitel, ..." (položka bez "*" má součinitel 1; prázdné = každý
  zatěžovací stav jednou, součinitel 1). Krok použije součinitel x (zatížení stavu, předepsané posuvy, změnu teploty stavu).
  Zatížení kroku nahradí zatížení předchozího kroku a roste lineárně s časem kroku (řízení zatížením).
  Stav (napětí, plastické přetvoření) přechází do dalšího kroku. Všechny kroky jsou v JEDNÉ úloze CalculiX.
- Předepsané hodnoty po krocích: podpory drží ve všech krocích tytéž stupně volnosti, hodnota se může měnit podle
  zatěžovacího stavu. Zatížení `remote_displacement` (výběr a bod podpory `remote_support`) nastaví hodnotu držených složek
  jejího referenčního bodu, `case_displacement` hodnotu držených složek podpory `displacement`, a to v krocích svého stavu;
  krok jde lineárně od hodnoty na konci předchozího kroku. Příklad (zdvih s momentem pružiny): remote_support hlavy drží jen
  uz; stav Hold = remote_displacement uz 0 + remote_force M0, stav Lift = remote_displacement uz 5,5 + remote_force M1,
  `sequence` "Hold*1, Lift*1". remote_force na stejném výběru a bodě působí na tentýž referenční uzel (moment nesou volná
  natočení). Tato zatížení bere jen nonlinear_static; ostatní typy je odmítnou (jedna hodnota drženého stupně volnosti pro
  všechny stavy).
- Kontakt (spojení `contact`: výběry ploch `slave`, `master`, `mu`, `stiffness`): penaltový kontakt plocha-plocha
  programu CalculiX [1, 5]. Normálový směr: lineární závislost tlak-přesah p = K g, K = `stiffness` nebo 10 x nejmenší E
  modelu na mm. Tečný směr: Coulombovo tření |tau| <= mu p se strmostí ulpění lambda = K / 100 (`*FRICTION`); mu = 0 =
  bez tření (bez karty `*FRICTION`). K a lambda jsou hodnoty z FEA Studia: tužší K dá menší přesah, ale více
  Newtonových iterací.
- Kontakt na konformní síti (spojení `contact` s `parts` = (A, B) místo `slave` a `master`): síťovač spojí dotýkající se
  díly, takže A a B sdílejí uzly svého styku. Před ostatními prvky modelu dá `feab.discrete.build` prvkům dílu B kopii
  každého uzlu styku (`feab/mesh/split.py`, stejná kopie uzlů jako u otevřeného kořene svaru). Podřízená plocha (slave) =
  plochy dílu B (kopie), řídicí plocha (master) = plochy dílu A (původní uzly). Obě strany mají na styku stejnou síť, takže
  volba podřízené strany nemění hustotu sítě.
- Třetí díl C na okraji styku (C používá také uzel styku): kopie se dělá po stranách, ne po uzlech. Kolem každého uzlu
  styku tvoří prvky strany: dva prvky jsou na jedné straně, když sdílejí plochu přes tento uzel; plochy A-B jsou
  přerušené. Strana dílu B dostane jednu kopii uzlu. Používají ji všechny díly na této straně, takže díl spojený s B
  plochou se pohybuje s B. Ostatní strany si ponechají původní uzel, takže díl spojený s A, nebo díl, který se A a B
  dotýká jen podél čáry, zůstane spojený s A. Všechny kontakty dílů se otevřou najednou; když jsou všechny strany uzlu
  stranami B, ponechá si původní uzel první strana.
- Otevřený kořen svaru (spojení `weld`, `root_contact`, výchozí true): pár stejného druhu na otevřeném kořeni každé
  dvojice dílů se svary MKP; slave = stěny připojeného dílu A na kopiích uzlů kořene, master = stěny základního dílu B
  ([spojení: weld](connections.md#weld)). Informace výsledku `weld_root_contact` tyto páry jmenuje.
- Šrouby a vazbové rovnice (FE šrouby, tuhé plochy vzdálených zatížení a podpor, držené referenční body, podpory
  v lokálních osách; `feab/backends/calculix/constraints.py`): uzly mimo síť FEAB jsou uzly ccx za sítí (rozšířené
  číslování stupňů volnosti FEAB); každý závislý stupeň volnosti u_d = součet a_k u_k + c_d je jedna `*EQUATION`
  (posun c_d = člen uzlu Z drženého na součiniteli kroku). Matice K 12 x 12 nosníku šroubu se rozloží na osový tvar
  k B B^T (k = EA/L, B = (-e, 0, e, 0)) a vlastní tvary lambda phi phi^T zbytku (5: ohyb, smyk, krut); každý tvar má
  pomocný uzel q = phi . u (`*EQUATION`) s uzemněnou pružinou lambda (SPRING1), deck tedy drží přesně 1/2 u^T K u.
  Osový tvar: SPRING2 k mezi q_a = B . u a kotevním uzlem, N = k (e . (u_b - u_a) - g), g = posuv kotvy.
- Předpětí šroubů: první krok je stav předpětí (kotvy zatížené -F_V, žádné jiné zatížení: N = F_V); každý další krok
  kotvy zamkne v dosažené poloze (`*BOUNDARY, FIXED`), síla ve šroubu pak sleduje spoj a kontaktní dvojice mezi
  sevřenými díly se může rozevřít. Úloha bez nelinearity (bez kontaktu, plasticity a NLGEOM) běží v ccx jako nezávislé
  lineární kroky od nedeformovaného stavu, proto FEAB nejprve spočte samotný krok předpětí, přečte g a kotvy drží v 0
  s ekvivalentním zatížením k g na osovém uzlu (1/2 k (q - g)^2).
- Nalisování (pole kontaktu `interference` > 0; < 0 = vůle): karta CalculiX `*CLEARANCE, MASTER, SLAVE,
  VALUE = - interference` nahradí geometrickou mezeru dvojice, plochy tedy mohou v síti ležet na sobě (jmenovité
  rozměry); přesah se vymezí v prvním kroku (náběh s časem kroku).
- Mezní zatížení (nastavení `limit_load` = 1): výstup po každém přírůstku (`FREQUENCY=1`) dá dráhu zatížení
  (info["load_path"]: celkový čas, součinitel zatížení, největší |u|); když ccx skončí, protože přírůstky už
  nekonvergují (konstrukce víc neunese), výsledkem je poslední zkonvergovaný přírůstek a info["limit_load_factor"] jeho
  součinitel zatížení (zatížení kroku nabíhá z kroku předchozího). Geometrická imperfekce (vazba `imperfection` na
  analýzu `buckling` nebo `modal` na stejné síti): uzly decku se posunou o `imperfection_amplitude` x tvar
  `imperfection_mode` normovaný na největší |phi| = 1; s NLGEOM je to nelineární vzpěr (typu GMNIA). CalculiX 2.23 nemá
  řízení délkou oblouku (Riks; klíčové slovo ve zdrojích není): dráha končí v limitním bodě.
- Zastavení bez `limit_load`: když ccx přestane konvergovat po aspoň jednom zkonvergovaném přírůstku, výsledek obsahuje
  snímky zapsané před zastavením (hotové kroky nebo časy výstupu), varování a info["stopped"]: chybu ccx, poslední
  zkonvergovaný přírůstek (krok, přírůstek, celkový čas ze souboru .sta), poslední stav každého referenčního bodu a jeho
  tečnou tuhost dRF/du v posledních přírůstcích (z historie referenčních uzlů) a výklad: tuhost, která klesne k nule nebo
  pod ni na dráze řízené posuvem, znamená limitní bod (proskok) nebo bifurkaci. Zastavení před prvním snímkem je chyba
  CcxError se stejnou diagnózou. Vlastní analýza `arc_length` sleduje dráhu přes limitní bod (jen podpory a uzlová
  zatížení, bez tuhých ploch).
- Hyperelastický materiál (pole materiálu `hyperelastic`) [1, 6]: CalculiX `*HYPERELASTIC` místo `*ELASTIC`,
  hustota energie deformace z deviatorických invariantů a objemový člen (J - 1)^2 / D1:
  `neo_hooke` W = C10 (I1 - 3); `mooney_rivlin` W = C10 (I1 - 3) + C01 (I2 - 3); `yeoh` W = C10 (I1 - 3) + C20 (I1 - 3)^2
  + C30 (I1 - 3)^3; `ogden` (N = 1) W = 2 mu / alpha^2 (l1^alpha + l2^alpha + l3^alpha - 3). Konstanty `hyper_C10`,
  `hyper_C01`, `hyper_C20`, `hyper_C30`, `hyper_mu`, `hyper_alpha`, `hyper_D1` [MPa, 1/MPa]. Moduly pro malá přetvoření:
  mu0 = 2 (C10 + C01) (Yeoh 2 C10, Ogden mu), K0 = 2 / D1, E0 = 9 K0 mu0 / (3 K0 + mu0), nu0 = (3 K0 - 2 mu0) / (2 (3 K0 + mu0))
  (`feab.model.project.hyper_initial`). Velká přetvoření: vždy NLGEOM.
- Tečení (pole materiálu `creep_A`, `creep_n`, `creep_m`; nastavení `creep_time` [s]) [1, 7]: Nortonův zákon s časovým
  zpevněním, eps_cr' = A sigma^n t^m (sigma = napětí podle von Misese v MPa, t v s), `*CREEP, LAW=NORTON`. Po každém kroku
  zatížení (*STATIC, čas kroku 1 s, bez tečení) následuje krok držení `*VISCO` o délce `creep_time` s se stejným zatížením.
  t je celkový čas úlohy (změřeno: držení po jednom kroku zatížení běží od t = 1 s do 1 + creep_time). Při stálém napětí
  eps_cr = A sigma^n (t1^(m+1) - t0^(m+1)) / (m + 1). Bez karty `*PLASTIC` bere CalculiX nulovou plochu plasticity (čisté
  tečení); s izotropní `*PLASTIC` je materiál viskoplastický.

### Proč tato volba
- Vlastník rozhodl, že CalculiX je řešič pro nelineární úlohy. FEAB nemá vlastní nelineární řešič.
- Do vstupního souboru jde diskrétní model FEAB: stejná síť, podpory a konzistentní uzlové síly jako u `static`.
  Pod mezí kluzu je výsledek roven lineárnímu statickému řešení FEAB (viz Ověření).
- Kroky řízené zatížením v jedné úloze nepotřebují soubor pro restart a zachovají plastickou historii mezi kroky.
- Třetí díl na okraji styku: kopie se řídí plochami, ne uzlem. Spojená plocha B-C musí zůstat spojená, proto C vezme
  kopii dílu B; spojená plocha A-C musí zůstat spojená, proto si C ponechá uzel dílu A. Kopie po uzlech jen pro B by
  podél okraje otevřela spojenou plochu B-C. Když je C spojený plochami s A i s B, žádné přiřazení nezachová obě spojení
  a zároveň neotevře A-B, proto FEAB model odmítne a nevybírá spojení za uživatele.
- Kinematické zpevnění dá Bauschingerův jev při obráceném nebo cyklickém zatížení (zatížení, odlehčení, opačné
  zatížení); izotropní zpevnění ho nedá. Je nabídnut jen lineární tvar: jeho výsledek z programu CalculiX byl porovnán
  s řešením v uzavřeném tvaru (viz Ověření); význam vícebodové kinematické tabulky v programu CalculiX ověřen nebyl.
- Kinematické a kombinované zpevnění běží vždy s NLGEOM. Změřeno s programem CalculiX 2.23: bez NLGEOM je výsledek
  chybný (rovnoměrně tažená tyč na 309 MPa dala 181 MPa místo bilineárních 309 MPa; dráha tah, odlehčení, tlak
  nezkonvergovala). S NLGEOM výsledek odpovídá řešení v uzavřeném tvaru. FEAB zapne NLGEOM a přidá varování; výsledek
  malých přetvoření pro tato pravidla nedá.
- Nelineární výpočet je pomalejší než `static` a jeho výsledek není superpozice stavů: když model zůstane pružný,
  použijte `static`.
- Hyperelasticita: čtyři modely, které CalculiX 2.23 má s krátkým seznamem konstant a které se fitují z jednoosé zkoušky
  (Ogden s jedním členem). D1 = 0 (nestlačitelný) je odmítnuto: CalculiX nemá hybridní (smíšený u-p) C3D10, proto se
  použije malá stlačitelnost (D1 asi 1e-3 / mu0, nu0 asi 0.4995); jednoosá zkouška níže ukazuje, že tato tyč z tet10
  nezamyká. Lineární analýzy si ponechají E a nu materiálu (rozhoduje uživatel); varování uvede E0, nu0 z konstant,
  když se E nebo nu liší o víc než 1 % nebo 0.002.
- Tečení: samostatný krok držení zachová postupně nabíhající krok zatížení pro plastické a kontaktní modely (CalculiX
  dává zatížení kroku *VISCO naráz v jeho prvním přírůstku). 1 s kroku zatížení je krátká proti obvyklým časům tečení a
  je v celkovém čase zákona; dokumentace to uvádí, aby uživatel četl t jako celkový čas.

### Vnitřní postup
- Nastavení: `sequence` "" (text), `plasticity` 1 (0 = všechny materiály pružné: jen NLGEOM), `nlgeom` 0,
  `initial_increment` 0.1, `min_increment` 1e-5, `max_increment` 1 (podíly času kroku 1),
  `max_increments` 100 na krok, `residual_tol` 1e-5 (kritérium reziduí R_n programu CalculiX; kritérium oprav je
  C_n = 100 R_n; výchozí R_n programu CalculiX je 0.005), `equilibrium_tol` 1e-4, `threads` 0 (= polovina jader CPU).
- `output_times` "" (celkové časy dalších snímků výsledků, např. "0.25, 0.5, 1.5"; krok j běží přes (j - 1, j]): zapíše se
  `*TIME POINTS, NAME=TOUT, TIME=TOTAL TIME` doplněné o konce kroků, `*NODE PRINT` a `*EL FILE` v těchto bodech. Každý snímek
  je „stav“ výsledku ('Step j: Case xf @ t = 1.5'; konce kroků mají jméno kroku); jeho zatížení pro kontrolu rovnováhy jde
  lineárně od konce předchozího kroku (tak je CalculiX rampuje, změřeno i při změně zatěžovacího stavu).
- Historie referenčních bodů: uzly REF / ROT každé tuhé plochy (vzdálené podpory a zatížení, bodové hmoty) se tisknou po
  každém přírůstku (`*NODE PRINT, NSET=NREF, FREQUENCY=1`); `info["reference_history"]` = pro každý referenční bod
  [{time, U, UR (natočení), RF, RM}].
- `rigid_faces` "auto" | "rigid_body" | "equations": tuhá plocha jako `*RIGID BODY, NSET, REF NODE, ROT NODE` (přesná při
  velkých natočeních; každý uzel plochy závisí na své dvojici ve všech třech složkách, žádný konec šroubu) nebo jako lineární
  `*EQUATION` u = u_ref + theta x r (malá natočení: chyba r (1 - cos theta)); auto = rigid_body s NLGEOM. Kontrola
  rovnováhy vynechá stupně volnosti *RIGID BODY a jejích referenčních uzlů.
- Materiál je pružně-plastický, když je `plasticity` 1 a má `plastic_curve` nebo Re > 0. Ostatní materiály zůstanou pružné.
- Pole materiálu pro pravidlo zpevnění: `plastic_hardening` "isotropic" | "kinematic" | "combined" (výchozí
  "isotropic"), `plastic_kinematic_share` 0.5 (0 až 1, jen pro "combined").
- Modul `feab/backends/calculix/nonlinear.py` zapíše vstupní soubor: uzly, prvky C3D10 a materiály lineárního vstupu,
  `*PLASTIC, HARDENING=ISOTROPIC` s tabulkou zpevnění, `*PLASTIC, HARDENING=KINEMATIC` se stejnou tabulkou, nebo
  `*PLASTIC, HARDENING=COMBINED` s kinematickou částí (Re, 0), (Re + b H e1, e1) a za ní `*CYCLIC HARDENING`
  s izotropní částí (Re, 0), (Re + (1 - b) H e1, e1) (e1 = poslední plastické přetvoření tabulky; tento význam obou
  tabulek v programu CalculiX byl změřen proti řešení v uzavřeném tvaru). Funkce `hardening_cards` vytvoří tyto tabulky,
  funkce `needs_nlgeom` řekne, kdy je NLGEOM vynucen (`info["nlgeom_forced"]` a varování). Pak pro každý krok `*STEP, INC=n[, NLGEOM]`, `*STATIC` (počáteční přírůstek, 1, nejmenší,
  největší), `*CONTROLS, PARAMETERS=FIELD`, `*BOUNDARY` (předepsané hodnoty x součinitel), `*CLOAD` (uzlové síly FEAB
  x součinitel), `*TEMPERATURE` (x součinitel), od druhého kroku OP=NEW. Výstup jen na konci každého kroku (FREQUENCY=99999):
  `*NODE PRINT` U, RF a `*EL FILE` S, PEEQ.
- CalculiX běží v dočasné pracovní složce (proměnná prostředí FEAB_CCX_WORKDIR, jinak dočasná složka systému).
  Složka se po výpočtu smaže.
- Výsledky (`NonlinearResults` = `StaticResults` + `peeq`): jeden výsledný "stav" na krok, název "Step j: Case xf".
  U a RF ze souboru .dat (7 platných číslic), uzlová S a PEEQ ze souboru .frd (6 platných číslic, extrapolace z Gaussových
  bodů a průměr přes prvky programu CalculiX). Reakce = RF - F na stupních volnosti podpory.
  `info`: kroky (stav, součinitel), přírůstky, Newtonovy iterace a zkrácení přírůstku v každém kroku (ze souboru .sta),
  tabulky zpevnění (`plastic_materials`) a pravidla zpevnění s tabulkami karet (`hardening`), verze a čas programu
  CalculiX, varování programu CalculiX.
- Rozdíly proti `static`: napětí jsou uzlové hodnoty programu CalculiX (ne výpočet napětí FEAB), výsledek kroku je stav
  na konci kroku, není zde výpočet teplotního přetvoření vlastním řešičem.
- Výstup kontaktu (`NonlinearResults.contact`, uzlová pole podřízených uzlů v každém kroku, jinde 0): `contact_pressure`
  (CPRESS), `contact_opening` (COPEN programu CalculiX: záporné = přesah), `contact_slip` (|CSLIP|), `contact_shear`
  (|CSHEAR|), `contact_status` (0 otevřeno, 1 klouže nebo uzavřeno bez tření, 2 ulpívá; klouže = |tau| >= (1 - 1e-3) mu p, mu dvojice, ke které uzel patří).
  Síla každé dvojice na konci každého kroku je `info["contacts"][i]["forces"]` z `*CONTACT PRINT` CF (síla na
  podřízené ploše, její normálová a tečná část vůči střední normále podřízené plochy). Síla CF je přesná; integrál
  uzlového tlaku se nepoužívá.
- Kontakt výběry: dvě plochy nesmí sdílet uzly sítě (společný uzel je spojený styk). Kontakt dílů (`parts`): rozdělení
  styku (níže). Plochy styku konformní sítě nejdou vybrat (výběr bere jen vnější plochy), proto tuto dvojici výběry dát
  nelze. V jiném typu analýzy je kontakt odmítnut.
- Rozdělená síť: kopie jsou uzly n + i (n = uzly sítě; původní uzel dají `info["open_root"]["original_of_extra"]` a
  `node_alias`). Výsledky jsou na rozdělené síti: původní uzel styku ukazuje stranu A, jeho kopie stranu B. Uzlové hodnoty
  analýzy bez rozdělení (například teploty) jdou na kopie přes `on_mesh` (kopie dostane hodnotu svého původního uzlu).
  `info["open_root"]["pairs"]` má jeden záznam na kontakt (díly, kopírovaná strana, plochy, plocha styku, kopírované uzly).
- Kořeny svarů a kontakty se skládají: jedno volání `split.duplicate` vezme kopie uzlů všech otevřených kořenů a všech
  kontaktů dílů. Svar a kontakt na stejné dvojici dílů jsou odmítnuty (otevřely by stejný styk). Otevřený kořen svaru
  nikdy nekopíruje uzel třetího dílu, proto jsou kopie různých dvojic dílů disjunktní.
- Třetí díly (`feab_plugins/contact.py`, funkce `node_sides`): strany jsou souvislé komponenty grafu, jehož vrcholy jsou
  dvojice (prvek, uzel styku) a jehož hrany spojují dva prvky každé nepřerušené plochy v každém uzlu styku této plochy.
  Kopie, kterou používá více dílů, je jeden řádek `split_alias` / `split_part` a jeden řádek (kopie, díl) na každý další
  díl v `split_share`. Plocha mezi dvěma díly, které na ní používají stejné uzly (spojená plocha B-C), dostane kopie.
  `info["open_root"]["pairs"][i]["copy_shared_with"]` uvádí díly, které používají kopie dílu B.
- Zatím ne: teplotní roztažnost a setrvačnost šroubů a tuhých ploch (odmítnuto), plošné pružiny a bodové hmoty (odmítnuto),
  kinematické nebo kombinované zpevnění s vícebodovou křivkou (odmítnuto), kinematické nebo kombinované zpevnění bez
  NLGEOM (NLGEOM se zapne), nelineární kinematické zpevnění (Armstrong-Frederick), sledující zatížení,
  řízení délkou oblouku (CalculiX 2.23 nemá metodu Riks). Zatížení nad mezním zatížením se zastaví chybou programu
  CalculiX "increment size smaller than minimum": výsledkem jsou snímky před ní a diagnóza info["stopped"].
- Nastavení tečení: `creep_time` 0 (s; 0 = bez kroků držení), `creep_tol` 1e-5 (CETOL karty `*VISCO`: dovolená chyba
  přetvoření tečením v přírůstku), `creep_max_increment` 0.01 (největší přírůstek jako podíl creep_time; počáteční přírůstek
  je min(initial_increment, creep_max_increment) x creep_time, INC = max(max_increments, 2 / creep_max_increment)).
- Karty hyperelasticity a tečení: `nonlinear.material_cards` (pořadí datového řádku podle manuálu: NEO HOOKE C10, D1;
  MOONEY-RIVLIN C10, C01, D1; YEOH C10, C20, C30, D1, D2, D3 s D2 = D3 = 0; OGDEN, N=1 mu1, alpha1, D1; NORTON A, n, m).
  `deck.material_card` pro hyperelastický materiál nepíše `*ELASTIC`. Hyperelastický materiál není nikdy plastický (Re
  se v této analýze nepoužije).
- Výsledky tečení: `NonlinearResults.ceeq` (n, kroky) = blok `PE` souboru .frd na konci kroku držení, pole "CEEQ [-]" v
  prohlížeči (`results_api.describe`). CalculiX má jedno ekvivalentní nepružné přetvoření (jeho výstup CEEQ je PEEQ):
  model s tečením bez plasticity má `peeq` None; s obojím jsou PEEQ a CEEQ totéž pole (info["inelastic_note"]).
  info["steps"][j]["time_s"] = celkový čas na konci kroku j; info["hyperelastic"], info["creep"] uvádějí modely;
  seznam přírůstků má dva záznamy na krok (zatížení, držení).

### Kontroly
- Výpočet CalculiX skončí chybou s koncem svého protokolu, když návratový kód není 0, když výstup obsahuje `*ERROR`
  nebo když chybí "Job finished". Výpočet
  bez jediného zkonvergovaného přírůstku dá chybu. Po aspoň jednom obsahuje výsledek zkonvergované stavy a varování (viz Metoda).
- Každý krok musí mít blok U, RF a S v čase konce kroku.
- Rovnováha: reziduum RF - F na volných stupních volnosti, vztažené k součtu |F| + součtu |reakcí|, musí být <= `equilibrium_tol`.
  Každý krok se posuzuje nejméně na měřítku zatížení největšího kroku (odlehčený krok má jen reziduum Newtonovy iterace
  a zaokrouhlení). Mez není zaokrouhlení: Newtonova iterace končí podle svého kritéria reziduí.
- Tabulka zpevnění: první plastické přetvoření 0, plastická přetvoření rostou, napětí kladná a neklesají; `plastic_Et` < E.
- `plastic_hardening` je jedno ze tří pravidel (schéma a zápis vstupu); kinematické a kombinované zpevnění s tabulkou
  o více než dvou bodech: chyba před výpočtem; `plastic_kinematic_share` mezi 0 a 1. Zápis vstupu odmítne
  kinematické nebo kombinované zpevnění bez NLGEOM.
- Přírůstky: 0 < min_increment <= initial_increment <= max_increment <= 1, max_increments >= 1, 0 < residual_tol < 0.1.
- Materiál se zpevněním bez bloku PEEQ ve výstupu dá varování. Kontakt bez bloku CONTACT dá varování.
- Kontaktní plochy se společnými uzly nebo kontakt v jiném typu analýzy: chyba před výpočtem.
- Kontakt dílů: díly musí sdílet plochy sítě; jeden kontakt na dvojici dílů; žádný svar na stejné dvojici; třetí díl
  spojený plochami s A i s B podél okraje styku je odmítnut (A a B jsou pak v těchto uzlech jedna strana, takže žádná
  kopie styk neotevře; zpráva uvádí třetí díly); díl se dvěma oddělenými stranami v jednom uzlu (díl, který se dotýká
  sám sebe) je odmítnut; `parts` a výběry nejsou zadány spolu. Chyba před výpočtem.
- Hyperelasticita (schéma): konstanty modelu jsou zadané (ne 0), D1 > 0, izotropní model, bez tečení, mu0 > 0 a mu alpha > 0
  (Ogden). Zápis decku odmítne hyperelastický materiál bez NLGEOM (analýza ho zapne).
- Tečení: m > -1 (schéma); tečení s kinematickým nebo kombinovaným zpevněním a tečení s režimem mezního zatížení jsou
  odmítnuty; creep_time >= 0, 0 < creep_tol < 1, 0 < creep_max_increment <= 1. Materiál s tečením při creep_time 0 nebo
  creep_time > 0 bez materiálu s tečením dá varování.

### Ověření
`tests/test_nonlinear_static.py` s programem `ccx_spooles.exe` z FEA Studia (CalculiX 2.23), strukturované sítě tet10:
- tyč 10 x 10 x 100 mm v jednoosém tahu, E 210 000 MPa, Re 250 MPa, Et 2100 MPa, sigma 300 MPa a pak odlehčení:
  přetvoření 0.025 = Re/E + (sigma - Re)/Et (změřeno 0.025, rel. chyba < 1e-6), zbytkové přetvoření (sigma - Re)/H = 0.0235714
  (změřeno 0.02357143, < 1e-6), napětí 300 MPa (změřeno 299.997: 6 číslic souboru .frd), PEEQ 0.0235712 (rel. 1e-5),
  žádné zbytkové napětí, reakce 30 000 N, rovnováha 2e-13; 0.65 s;
- ideálně plastická tyč zatížená na 260 MPa > Re: CalculiX nezkonverguje (mezní zatížení je mez kluzu);
- konzola 10 x 10 x 100 mm pod mezí kluzu: U rovné lineárnímu statickému řešení FEAB do 1e-6 (vztaženo k největšímu
  posuvu), von Mises do 1e-4, reakce do 1e-3 N (7 číslic RF v souboru .dat);
- cesta přes relaci (materiál `plastic_curve`, výpočet `nonlinear_static`, posloupnost "Pull*1, Pull*0"): zbytkové plastické
  přetvoření 0.025 do 2e-5;
- stejná tyč s NLGEOM: Cauchyho napětí (308.614 MPa) krát deformovaný průřez je síla 30 000 N do 1e-4
  (změřeno 29 999.7: 6 číslic souboru .frd), PEEQ = (sigma - Re) / H při skutečném napětí do 1e-4;
- cesta přes relaci se dvěma kvádry, `add_connection(kind='contact')` a výpočetním procesem: kontaktní tlak do 1e-3;
- (pomalý) tříbodový ohyb, poloviční model úzkého nosníku 4 x 12 mm, rozpětí 2 x 120 mm, ideálně plastický: poslední
  zkonvergovaný součinitel zatížení je 1.59 x zatížení na mezi kluzu (1.56 se sítí 2 x 8 x 40). Nosníková teorie M_p = 1.5 M_e [3]
  je limita úzkého nosníku; 3D model má u zatížení příčná napětí. Nosník 10 x 10 mm s rovinou symetrie dal 1.6 až 1.8
  (široký průřez se blíží hodnotě rovinné deformace 1.5 x 2/sqrt(3) = 1.73); 5.4 s.
- dvě krychle 10 mm síťované odděleně (2 x 2 x 2 a 3 x 3 x 2), bez tření, posuvné podpory, sevření 0.01 mm:
  p = D / (2 h / E + 1 / K) = 104.4776 MPa; síla dvojice / plocha do 1e-5 (změřeno 104.4777), reakce podpory do 1e-5,
  uzlový CPRESS do 1e-3 (změřeno 104.452), COPEN = -p / K do 1e-3, rovnováha < 1e-6; 1.1 s;
- stejné krychle, horní plocha posunutá o 0.2 mm do strany a o 0.01 mm dolů, mu 0.3: síla dvojice má |F_t| / F_n = 0.3
  do 1e-4 (změřeno 0.30000: plató tření mu N), všechny uzavřené podřízené uzly kloužou, poměr reakcí v globálních osách
  je 0.2991 (podřízená plocha se natočí o 8e-4 rad: CalculiX počítá kontakt v deformované poloze); 1.7 s;
- tytéž krychle jako JEDNA konformní síť 3 x 3 x 4 (společné uzly v z = 10), kontakt dílů (Lower, Upper): 49
  kopírovaných uzlů, 18 podřízených a 18 řídicích ploch v z = 10. Stlačení jako výše: síla dvojice 10 447.77 N proti
  p A = 10 447.76 N (rel. 1e-6), shodné s týmiž krychlemi síťovanými odděleně (každá 3 x 3 x 2) na zaokrouhlení (síla
  dvojice, reakce a posuvy všech uzlů přiřazených podle polohy a dílu, rel. rozdíl < 1e-6, změřeno 0), tlak je na kopiích
  (strana B), rovnováha 1e-11; 3.2 s. Klouzání jako výše: |F_t| / F_n = 0.3000004, shodné s odděleně síťovanými
  krychlemi; 4.0 s. Spojený model (static, bez kontaktu) téže sítě se nerozdělí (stejné pole uzlů);
- `tests/test_contact_third_part.py`: krychle 10 mm na jedné konformní síti tet10 (prvky 5 mm), posuvné podpory bez
  tření, kontakt dílů (A, B). Na sobě A / B / C (C spojený s B), 5000 N na C: síla dvojice = F do 1e-6 (změřeno 0),
  reakce = F (3e-12), uzlový tlak 49.9938 MPa proti p = F / A = 50 MPa (1.2e-4), rovnováha 5e-8.
  C vedle B (spojený s B, A se dotýká jen podél okraje styku), 4000 N na B a 1000 N na C: C a B používají stejných 5 kopií
  na čáře okraje, A si ponechá původní uzly; síla dvojice a reakce = 5000 N (2e-8), rovnováha 4e-8.
  Styk tvaru T, C vedle A (spojený s A, B se dotýká podél okraje): C a A sdílejí původní uzly, B má kopie; síla dvojice
  a reakce = 4000 N (3e-8), rovnováha 6e-8. Sdílení uzlů je ověřeno prvek po prvku (`node_alias` vrátí každý prvek
  rozdělené sítě na nerozdělenou síť). Odmítnuto: C spojený s A i B (zpráva uvádí 'C'), blok 2 x 2 A, B, C, D s jedním
  kontaktem A-B (uvádí 'C', 'D'); dva kontakty A-B a C-D na tomto bloku otevřou roh.
- Zápis vstupu (i karty kontaktu a čísla ploch C3D10), tabulky zpevnění, posloupnost kroků, čtení souboru .sta
  a soubor výsledků bez programu ccx.

`tests/test_nonlinear_kinematic.py` (kinematické a kombinované zpevnění), stejná tyč 10 x 10 x 100 mm (síť 1 x 1 x 4),
E 210 000 MPa, Et 21 000 MPa (H = 23 333 MPa), dráha řízená silou sigma_1, 0, -0.5 sigma_1, -0.75 sigma_1, -sigma_1.
Reference: řešení lineárního zpevnění pro malá přetvoření v uzavřeném tvaru [3] (střed plochy plasticity a, poloměr R:
úsek zatížení, který opustí plochu, dá dp = (|sigma - a| - R) / H, a se posune o Hk dp, R vzroste o Hi dp):
- zmenšený materiál Re 0.025 MPa, sigma_1 0.0309 MPa (přetvoření 4e-7, proto jsou členy velkých přetvoření
  vynuceného NLGEOM asi 1e-6): kinematické přetvoření na konci každého kroku do 1.3e-6 největšího přetvoření, PEEQ do
  1e-5, napětí do 1e-5 (6 číslic souboru .frd), rovnováha 1e-8; izotropní (bez NLGEOM) přetvoření do 1e-7, PEEQ do
  8e-6; kombinované b = 0.5 přetvoření do 1.4e-6, PEEQ do 8e-6; každý asi 4 až 7 s;
- Bauschingerův jev, kinematické: krok na -0.5 sigma_1 je pružný, začátek zpětného plastického tečení z naměřeného
  plastického přetvoření kroku na -0.75 sigma_1 je -0.01909999 MPa proti sigma_1 - 2 Re = -0.0191 MPa (rel. 5e-7).
  Izotropní: žádné nové plastické přetvoření až do -sigma_1;
- inženýrské měřítko Re 250 MPa, sigma_1 309 MPa, kinematické: řešení malých přetvoření v uzavřeném tvaru platí do
  1.3e-2 největšího přetvoření (přetvoření 4e-3: členy velkých přetvoření NLGEOM), Cauchyho napětí krát deformovaný
  průřez je síla na konci každého kroku do 3e-5 (změřeno 30 899.7 N proti 30 900 N);
- stejný vstup bez NLGEOM (test `test_small_strain_kinematic_hardening_of_calculix_is_wrong`): přetvoření není
  bilineární hodnota (nebo výpočet nezkonverguje): to je důvod vynuceného NLGEOM;
- cesta přes relaci (`add_material(plastic_hardening='kinematic')`, posloupnost "Pull*1, Pull*-1"): PEEQ do 2e-5;
- karty zpevnění tří pravidel, odmítnutí a karty vstupu bez programu ccx.
- `tests/test_nonlinear_static.py::test_interference_fit_of_two_blocks_carries_the_same_pressure_as_the_closure`:
  přesah D dá tlak sevření D, p = D / (2 h / E + 1 / K), na 1e-4; vůle ponechá plochy otevřené.
- `test_rigid_remote_force_and_remote_support_in_calculix_equal_the_own_static`: tuhá vzdálená síla s momentem nahoře,
  tuhá vzdálená podpora s předepsaným pootočením dole: U shodné s vlastní statikou FEAB na 2e-6.
- `test_preloaded_bolt_in_calculix_equals_the_own_static_of_a_bonded_joint`: dvě spojené desky 40 x 40 x 10, M10,
  F_V = 10 kN, F_A = 4 kN (lineární cesta: úloha předpětí, zatížení k g): N = F_V na 1e-6, N pod F_A = F_V + Phi F_A
  ze `static` na 1e-6, U = superpozice stavů statiky na 2e-6, prodloužení g na 1e-5.
- `test_preloaded_bolted_joint_with_contact_separates`: desky sítěné zvlášť s kontaktem: předpětí N = kontaktní síla =
  F_V (1e-5); pod F_A F_šroub - F_kontakt = F_A (1e-5) a F_V < F_šroub < F_V + 0,1 F_A; pod 3 F_A je spoj rozevřený,
  kontaktní síla 0 a F_šroub = 3 F_A (1e-5); rovnováha 1e-5.
- `test_limit_load_mode_returns_the_collapse_load_factor_and_the_load_path`: kolaps nosníku ve tříbodovém ohybu při
  1,50 ... 1,62 x mez pružnosti (teorie nosníků 1,5), dráha zatížení k němu stoupá.
- `test_imperfection_from_the_buckling_mode_is_amplified_by_one_over_one_minus_p_over_pcr`: konzolový sloup při
  P = Pcr / 2 s imperfekcí e0 x první tvar vzpěru se prohne o e0 navíc (na 8 %).
`tests/test_hyperelastic_creep.py` (tyč 10 x 10 x 100 mm, 1 x 1 x 4 tet10, posuvné podpory na třech plochách, síla na
koncové ploše; reference: nestlačitelný jednoosý tah, P = dW/dlambda):
- nominální napětí P = 1 MPa, D1 = 0.002 (K0 = 1000 mu0): neo-Hooke C10 0.5: lambda 1.46591, P(lambda) = 1.00055;
  Mooney-Rivlin C10 0.3, C01 0.2 (P = 2 (lambda - lambda^-2)(C10 + C01 / lambda)): lambda 1.57476, P 1.00048; Yeoh C10 0.5,
  C20 -0.02, C30 0.005: lambda 1.48852, P 1.00052; Ogden mu 1, alpha 3: lambda 1.39221, P 1.00067 (tolerance 1 %; zbytek
  je stlačitelnost); Cauchyho napětí / (lambda P) 0.9995; rovnoměrné protažení koncové plochy; 0.4 až 0.5 s každý;
- Nortonovo tečení, A 1e-12, n 3, m 0, sigma 100 MPa, dva kroky "Pull*1, Pull*0.5" s creep_time 1000 s: CEEQ = A sigma^n T
  = 1e-3 a 1e-3 + A (sigma / 2)^n T, změřeno rel. -1e-5 a -9e-6 (6 číslic .frd), přetvoření sigma / E + CEEQ, časy konců
  1001 s a 2002 s, rovnováha 8e-8; 1.1 s;
- časové zpevnění m = -0.2, T = 1000 s: A sigma^n ((1 + T)^0.8 - 1) / 0.8 = 3.1299e-4, změřeno 3.1016e-4 (-0.9 %, časová
  integrace programu CalculiX s výchozími přírůstky; m = -0.5 dalo -2 % při největším přírůstku 0.01 T a -0.4 % při 0.001 T);
  2.2 s;
- karty a kroky decku, časy konců kroků, odmítnutí schématem, odmítnutí analýzou, CEEQ přes uložení / načtení a
  `describe`, moduly pro malá přetvoření.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (klíčová slova *PLASTIC (HARDENING=ISOTROPIC, KINEMATIC, COMBINED), *CYCLIC HARDENING, *STATIC, *STEP (INC, NLGEOM), *CONTROLS, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. J. C. Simo, T. J. R. Hughes: Computational Inelasticity. Springer, New York, 1998 (kapitola 3, návrat na plochu plasticity pro J2). (neověřeno)
3. J. Chakrabarty: Theory of Plasticity, 3rd edition. Elsevier, 2006 (pružně-plastický ohyb nosníků: M_p = 1.5 M_e pro obdélník; lineární zpevnění; izotropní a kinematické zpevnění, Bauschingerův jev). (neověřeno)
4. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004 (kapitola o nelineárním postupu řešení). (neověřeno)
5. P. Wriggers: Computational Contact Mechanics, 2nd edition. Springer, Berlin, 2006 (penaltová metoda, Coulombovo tření se strmostí ulpění). (neověřeno)
6. R. W. Ogden: Non-Linear Elastic Deformations. Dover, 1997 (funkce hustoty energie deformace, jednoosý tah nestlačitelných materiálů). (neověřeno)
7. F. K. G. Odqvist, J. Hult: Kriechfestigkeit metallischer Werkstoffe. Springer, 1962; Nortonův zákon tečení, viz také manuál CalculiX 2.23 (*CREEP, *VISCO, *HYPERELASTIC). (neověřeno)

## nonlinear_dynamic

### Účel
Nelineární dynamika těles (tet10 nebo hex20 / wedge15): pád, ráz, krátký přetěžovací impuls nebo průběh zatížení, při
kterém díl zplastizuje, otevře nebo zavře kontakt nebo se velmi natočí. Řeší ji CalculiX implicitní přímou integrací
v čase ([řešiče: calculix](solvers.md#calculix)) se vším, co umí `nonlinear_static`: pružně-plastické materiály (i
s teplotními tabulkami), hyperelastické materiály, velké deformace (NLGEOM), penaltové kontaktní dvojice s třením,
podpory jen v tlaku, MKP šrouby. Když model zůstává lineární, použijte vlastní analýzu `transient`: je rychlejší a
uchovává každý časový krok.

### Metoda
- Integrace v čase: alfa metoda Hilbera, Hughese a Taylora (HHT) v CalculiX `*DYNAMIC` [1, 2]: Newmark s
  beta = (1 - alfa)^2 / 4, gama = 1/2 - alfa, alfa v [-1/3, 0] (nastavení `alpha`, výchozí -0,05 = výchozí hodnota
  CalculiX). alfa = 0 je lichoběžníkové pravidlo (bez numerického tlumení, energie lineárního netlumeného modelu se
  zachová); alfa < 0 tlumí nejvyšší frekvence (šum sítě při kontaktu). Implicitní: stabilní pro libovolný krok, krok
  se volí podle přesnosti.
- Přírůstky: automatické (výchozí; CalculiX přírůstek zkrátí, když Newtonovy iterace nekonvergují, mezi
  `min_increment` a `max_increment`, výchozí time_step / 1000 a time_step) nebo pevné (`fixed_increments` = 1,
  `*DYNAMIC, DIRECT`: každý přírůstek = `time_step`, bez zkracování; pro hladkou úlohu bez kontaktu).
- V každém přírůstku Newtonova iterace CalculiX na nelineárních pohybových rovnicích; reziduální kritérium
  `residual_tol` (`*CONTROLS`) jako v `nonlinear_static`.
- Materiály, kontakt, šrouby: modelová část vstupního souboru `nonlinear_static` (tentýž zapisovač,
  `nonlinear.model_part`): viz [nonlinear_static](#nonlinear_static). Tečení se vynechá (poznámka).
- Hmota: konzistentní matice hmotnosti CalculiX z hustot materiálů (každý materiál ji potřebuje).
- Tlumení: Rayleighovo C = `rayleigh_a` M + `rayleigh_b` K (`*DAMPING, ALPHA, BETA` v každém materiálu) [3]; pro tvar
  s kruhovou frekvencí w je poměrný útlum zeta = a / (2 w) + b w / 2. Při plasticitě tlumí i plastická disipace.
- Zatížení v čase: zatížení bez křivky působí plnou hodnotou od t = 0 (skok). Zatížení s `curve` (časové křivky
  zatížení analýzy `transient`: table, ramp, sine, half_sine) působí jako a(t) krát svoje hodnota: křivka jde do
  vstupního souboru jako tabulka `*AMPLITUDE` v čase kroku, lineárně mezi body (přesně pro tabulku a rampu; sinus a
  půlsinus se vzorkují 64 body na periodu nebo impuls, největší chyba 1 - cos(pi / 64) = 0,12 %). CalculiX drží v kroku
  JEDEN `*CLOAD` na uzel a směr, takže stupeň volnosti zatížený několika vektory s různými křivkami dostane vlastní
  amplitudu: součet jejich tabulek na sjednocení jejich časů (přesně, tabulky jsou mezi body lineární). Tíže = zatížení
  `acceleration` (s křivkou nebo bez ní).
- Počáteční rychlost: zatížení `initial_velocity` zatěžovacího stavu (rychlost v uzlů dílů nebo výběru; přijímá ji jen
  tento typ analýzy) -> `*INITIAL CONDITIONS, TYPE=VELOCITY`. Jinak těleso začíná nedeformované v klidu. Předepsané
  posuvy a změna teploty stavu působí od t = 0.
- Předepjaté MKP šrouby: nejdřív krok `*STATIC` jen s předpětím; jeho konec je stav v t = 0; v dynamickém kroku zůstává
  prodloužení šroubu zamčené (jako v `nonlinear_static`). Nosníky šroubů jsou pružiny bez hmoty. Síly ve šroubech
  v každém snímku (info["bolts"]) se počítají z posuvů koncových uzlů nosníků. Ty ccx zapisuje jen do .dat
  (`*NODE PRINT` přidaných uzlů), protože .frd vynechává uzly, které nepatří žádnému prvku.

### Proč tato volba
- CalculiX už obsahuje materiálové modely a kontakt `nonlinear_static`, změřené a ověřené tam; dynamický krok přidává
  jen setrvačnost a integraci v čase. Jeden zapisovač pro obě analýzy je drží stejné.
- Implicitní, ne explicitní: časový krok se řídí přesností odezvy (zlomek periody, o kterou jde, doba kontaktu), ne
  mezí stability nejmenšího prvku; ráz trvající několik mikrosekund i pomalý průběh zatížení v sekundách řeší tatáž
  analýza.
- HHT s malým záporným alfa: přesnost druhého řádu, bezpodmínečná stabilita pro lineární úlohy a útlum
  vysokofrekvenčního šumu zavírajícího se kontaktu, který lichoběžníkové pravidlo ponechá.
- Reakce podpory = RF - zatížení, které působí přímo na držené uzly.
- Energie a reakce pocházejí z CalculiX (`ELSE`, `ELKE`, `RF`), práce zatížení a hybnost z FEAB: jejich bilance je
  nezávislá kontrola každého výpočtu.

### Vnitřní postup
1. `feab.discrete.build` vytvoří tentýž DiscreteModel jako pro `transient`: konzistentní uzlová zatížení, jejich časové
   křivky (`F_step`, `curve_F`), podpory, kontaktní dvojice, šrouby; `initial_velocity` jde do info["excitation"].
2. `feab/analyses/nonlinear_dynamic.py`: kontrola nastavení (celý počet kroků při pevných přírůstcích, výstupní
   interval jako celý počet kroků), materiálové modely z `nonlinear_static.material_models`, křivky převedené na
   tabulky amplitud (`amplitude_table`).
3. `feab/backends/calculix/dynamic.py` zapíše JEDNU úlohu ccx na zatěžovací stav: modelovou část z `nonlinear.model_part`
   (s `*DAMPING`), `*ELSET EALL` (všechny objemové prvky), `*NSET NSUP` (podepřené uzly), `*INITIAL CONDITIONS,
   TYPE=VELOCITY`, tabulky `*AMPLITUDE`, krok předpětí, když jsou šrouby předepjaté, a dynamický krok: `*STEP,
   INC=max_increments[, NLGEOM]`, `*DYNAMIC, ALPHA=alpha[, DIRECT]`, `*CONTROLS`, `*BOUNDARY`, `*CLOAD` (jeden řádek na
   stupeň volnosti, viz Metoda), `*TEMPERATURE`, karty šroubů.
4. Výstup: ve výstupních časech (`output_interval`; automatické přírůstky: `*TIME POINTS`, CalculiX pak ukončí přírůstek
   v každém bodě; pevné přírůstky: `FREQUENCY` = interval / time_step, CalculiX odmítá TIME POINTS s DIRECT; 0 = každý
   přírůstek). Frekvence nebo časové body CalculiX platí pro všechny výstupní požadavky kroku: `*NODE FILE` U, V,
   `*EL FILE` S [, PEEQ], `*CONTACT FILE` CDIS, CSTR (.frd), `*NODE PRINT` RF uzlů NSUP, `*EL PRINT, TOTALS=ONLY` ELSE,
   ELKE množiny EALL, `*CONTACT PRINT` CF (.dat).
5. Čtení: snímky = t = 0 (klid s počáteční rychlostí, nebo konec kroku předpětí) + každý výstupní čas; U, V, S, PEEQ,
   kontaktní pole v každém snímku, energie, reakce každé podpory a síly dvojic v každém snímku. Výpočet, který se
   zastaví (nekonverguje), ponechá snímky do zastavení s varováním; stavy se zkrátí na společné snímky.
6. Výsledky `NonlinearDynamicResults` = výsledky `transient` (U, von Mises, největší |u| ve snímku) + S, V, PEEQ a
   kontaktní pole; okno je ukazuje jako časový výsledek (animace přes snímky, sondy, průběh v bodě). Křivky sond
   pocházejí ze snímků (zrychlení = centrální diference rychlosti sondy).
7. info: `energy` pro každý stav (kinetická, vnitřní, práce zatížení lichoběžníkovým pravidlem přes snímky, bilance),
   `momentum_Ns` (řádkové součty konzistentní matice hmotnosti x V: pro hybnost přesné), `reactions_N`, `contacts` (síla,
   normálová síla a impuls každé dvojice), `increments` (přírůstky, Newtonovy iterace, zkrácení).

### Kontroly
- Nastavení: end_time, time_step > 0, time_step <= end_time; pevné přírůstky potřebují celý počet kroků a výstupní
  interval jako celý počet kroků; alfa v [-1/3, 0]; Rayleighovy koeficienty >= 0; hustota každého materiálu; podpora,
  podpora jen v tlaku nebo počáteční rychlost.
- Odmítnuto: průběh zrychlení základny, změny teploty v čase (křivka nebo průběh přechodové tepelné analýzy),
  počáteční rychlost s předepjatými šrouby, setrvačnost hmot šroubů při zrychlení.
- Energetická bilance každého stavu: balance_error = max |kinetická + vnitřní - kinetická(0) - práce| / max(práce,
  kinetická(0), vnitřní). Vnitřní energie CalculiX (ELSE) obsahuje pružnou energii i plastickou disipaci, takže bilance
  platí i pro plasticitu; neobsahuje penaltovou energii kontaktu, pružiny šroubů, Rayleighovo tlumení a numerické
  tlumení alfa < 0 (tlumený výpočet nebo výpočet s kontaktem je ukáže jako chybu bilance). Práce je přesná jen při
  jemném výstupním intervalu.
- Změna hybnosti dílu se rovná impulsu sil, které na něj působí (impuls kontaktu v info["contacts"]).
- Varování CalculiX a zastavení před koncovým časem jsou ve varováních výsledku.

### Ověření
`tests/test_nonlinear_dynamic.py`:
- Pružná tyč 10 x 10 x 100 mm (posuvné podpory) se skokovou silou na volném konci proti vlastní analýze `transient`
  (obě alfa 0, týž krok 5e-7 s): vrchol posuvu konce do 1 % od `transient` a do 3 % od dvojnásobku statické hodnoty,
  perioda 4 L / c do 2 % (změřeno 0,3 % a 1,3 %), celý průběh do 5 % vrcholu (změřeno 3,3 %: čelo vlny skokového
  zatížení), energetická bilance pod 1e-3 (změřeno 2e-4).
- Hmota na pružině: těžký tuhý blok 10 x 10 x 20 na lehkém ocelovém sloupku (nu = 0, k = E A / L); skoková síla: vrchol
  2 F / k v T / 2 do 1 % / 1,5 % (změřeno 0,2 % / 0 %), průběh F / k (1 - cos w t) do 2 % F / k (změřeno 0,5 %); s
  Rayleighovým C = a M, zeta = 5 %: první vrchol F / k (1 + exp(-pi zeta / sqrt(1 - zeta^2))) do 1 % (změřeno 0,2 %).
- Pružně-plastická tyč (Re 250 MPa, Et = E / 100) s půlsinusovým impulsem 1,6 x síla na mezi kluzu: PEEQ po impulsu
  zůstává, kinetická + vnitřní energie = práce síly do 1 % (změřeno 1e-6), plastická disipace odhadnutá z konečného
  PEEQ je 50 až 120 % vnitřní energie.
- Krychle dopadající rychlostí 1 m/s na vetknutou krychli přes kontaktní dvojici bez tření: impuls kontaktní síly na
  horní krychli = změna její hybnosti do 5 % (změřeno 0,1 %), odrazí se (součinitel restituce 0,91), vrchol kontaktní
  síly je řádu rho c v A.
- Přes relaci: časový výsledek (ResultView "transient", animace "time"), pole snímků (S, V, hlavní napětí), křivka
  sondy přes výstupní časy, průběh v bodě, uložení a načtení.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (klíčová slova *DYNAMIC (ALPHA, DIRECT), *AMPLITUDE, *INITIAL CONDITIONS (TYPE=VELOCITY), *DAMPING, *TIME POINTS, *EL PRINT (TOTALS), *CONTACT PRINT). https://www.dhondt.de/ccx_2.23.pdf
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977. (neověřeno)
3. A. K. Chopra: Dynamics of Structures, 4th edition. Prentice Hall, 2012 (Rayleighovo tlumení, odezva soustavy s jedním stupněm volnosti na skokovou sílu, tlumené volné kmitání). (neověřeno)
4. W. Goldsmith: Impact: The Theory and Physical Behaviour of Colliding Solids. Edward Arnold, London, 1960 (ráz pružných tyčí, kontaktní síla rho c v A). (neověřeno)

## topology

### Účel
Topologická optimalizace objemových dílů: nejtužší uspořádání daného objemového podílu pod podporami a zatěžovacími
stavy analýzy (návrh konzoly, žebrování, odlehčení dílu), zobrazené jako pole hustoty.

### Metoda
- SIMP s upravenou interpolací E(x) = (x_min + (1 - x_min) x^p) E, hustoty prvků x v x_min ... 1, penalizace p
  (nastavení `penalty`, 3) [1, 2].
- Cíl: poddajnost c = součet přes stavy F^T u; citlivost dc/dx_e = -p x_e^(p-1) (1 - x_min) u_e^T K0_e u_e (K0_e = plný
  prvek, `feab.kernel.assembly.element_energies`).
- Filtr citlivostí (Sigmund) přes těžiště prvků s H_ef = max(0, r - vzdálenost), r = `filter_radius` (0 = 1,5 x hrana
  pravidelného čtyřstěnu o středním objemu prvku) [2].
- Aktualizace kritériem optimality s omezením kroku `move`, Lagrangeův multiplikátor objemu součet x_e V_e = f součet V_e
  půlením intervalu; konec, když největší změna x klesne pod `tolerance`, nebo po `iterations`.
- Prvky v zatížených nebo podepřených uzlech zůstanou plné (`keep_boundary` 1); začíná se rovnoměrně na cílovém objemu.

### Proč tato volba
- SIMP s OC a filtrem citlivostí je standardní metoda literatury (99řádkový kód Sigmunda) a potřebuje jen statický
  řešič a energie prvků, obojí z vlastního jádra.
- Vzor K a symbolický rozklad se udělají jednou; každá iterace jen doplní hodnoty (`Factorization.refactor`).
- Iterace potřebují jen citlivosti poddajnosti: od plánu float64 0,5 GB rozkládají ve float32 se zpřesněním
  (`ITERATION_MIXED_GB`, stejné pravidlo konvergence jako každé řešení float32); konečný návrh se vyřeší znovu podle
  základního pravidla (float64, když se vejde).

### Vnitřní postup
- `feab/analyses/topology.py`: K sestavená paralelně funkcí `assemble_values` na jednou vytvořeném vzoru se zmenšenou
  pružností každého prvku (jeden řádek tabulky na prvek; žádné uložené matice prvků), stejné podpory a uzlová zatížení jako `static`; jen mechanická zatížení (žádná změna teploty, žádné vazbové
  rovnice: typ analýzy nemá schopnost vazeb).
- Zatížení hmotou (zrychlení, otáčení) se odmítne: tíha by působila na plné těleso, ne na navržené uspořádání.
- Výsledky `TopologyResults` = `StaticResults` konečného návrhu (po poslední aktualizaci znovu spočteného) + `density`
  v uzlech (průměr jeho prvků, pole prohlížeče 'density [-]'), `element_density`, historie `compliance`.

### Kontroly
- volume_fraction mimo (0, 1], žádná síla, změna teploty, ponechané prvky samy nad objemem: chyba.
- Kontrola rovnováhy `static` na konečném návrhu.

### Ověření
- `tests/test_topology.py::test_cantilever_layout`: konzolový kvádr 60 x 10 x 20 se silou na konci: objemový podíl 0,4
  dodržen na 1e-6, poddajnost klesne o více než 20 %, hustoty v x_min ... 1, pásnice (nahoře a dole) hustší než oblast
  stojiny; s objemovým podílem 1 jsou posuvy shodné se statikou (1e-9).
- `test_session_and_refusals`: relace ji spustí a prohlížeč má pole hustoty; objemový podíl 1,5 se odmítne.
- `test_float32_iterations_give_the_float64_design`: iterace ve float32 dají hustoty iterací ve float64 (1e-6)
  a historii poddajnosti (1e-8); konečný návrh se řeší ve float64.

### Zdroje
1. M. P. Bendsoe, O. Sigmund: Topology Optimization - Theory, Methods and Applications. Springer, 2003.
2. O. Sigmund: A 99 line topology optimization code written in Matlab. Struct. Multidisc. Optim. 21 (2001) 120-127.


## arc_length

### Účel
Geometricky nelineární statika za mezními body: rovnovážná dráha konstrukce pod úměrným zatížením lambda F (přeskok
mělkých skořepin a oblouků, změkčení, únosnost štíhlého dílu) na vlastním jádře tam, kde řízení zatížením (CalculiX
`nonlinear_static`) v mezním bodě skončí.

### Metoda
- Prvek: tet10, totální Lagrangeova formulace, lineárně pružný vztah mezi 2. Piolovým-Kirchhoffovým napětím S a
  Greenovou-Lagrangeovou deformací E (St. Venant-Kirchhoff, zákon CalculiX *ELASTIC s NLGEOM): f_int = int B^T S dV,
  K_T = int B^T C B dV + K_sigma s nelineární B z F = I + grad u (`feab/kernel/nonlinear.py`, 4 Gaussovy body tuhosti)
  [1].
- Zatížení: jediný zatěžovací stav analýzy je referenční zatížení F (mrtvé zatížení na referenční konfiguraci: síla na
  ploše je nominální trakce); podpory drží nulu.
- Délka oblouku (Crisfield, válcová podmínka ||du||^2 = dl^2) [2]: prediktor K du_t = F, dlambda = +- dl / ||du_t|| se
  znaménkem předchozího přírůstku (du_prev . du_t > 0); úplný Newtonův korektor se dvěma pravými stranami [R, F],
  dlambda z kvadratické rovnice podmínky (kořen, jehož přírůstek je nejblíž předchozímu); konvergence ||R|| <=
  `tolerance` ||F||. První oblouk = `initial_increment` x ||K^-1 F||; oblouk se přizpůsobuje počtu iterací
  (sqrt(`desired_iterations` / použité), 0,25 ... 2, nejvýše 10x první); nezdařený krok se opakuje s polovičním obloukem.
- Konec: `load_factor_max` (poslední krok se dorovná Newtonem při pevném součiniteli zatížení: konečný stav je přesně
  na něm), `max_steps` nebo `max_displacement`.

### Proč tato volba
- Metoda délky oblouku je standardní způsob, jak sledovat dráhu přes mezní body (Riks, Crisfield); válcová podoba
  nepotřebuje měřítko mezi silami a posuvy.
- St. Venant-Kirchhoff je zákon CalculiX s NLGEOM a pružným materiálem, oba programy lze tedy porovnat na stejném
  modelu před mezním bodem.
- Za mezním bodem je tečná matice indefinitní: rozklad přijme záporné pivoty (`Factorization(indefinite=True)`, float64)
  a jejich počet se zaznamená v každém kroku: změna značí mezní bod nebo bod bifurkace.

### Vnitřní postup
- `feab/analyses/arc_length.py`: vzor volných stupňů volnosti se vytvoří jednou, každá iterace doplní hodnoty tečné
  matice (`Factorization.refactor`); stavy konvergovaných kroků se uchovají (nejvýše `saved_states`, vždy první,
  poslední a mezní body) a jsou 'stavy' výsledků.
- Výsledky `ArcLengthResults`: pro každý uchovaný stav U, uzlový průměr středního napětí PK2 prvků (S, von Mises z S;
  referenční osy), reakce a rovnováha; `path` = součinitel zatížení, posuv sledovaného uzlu (největší posuv prvního
  tečného řešení), počet záporných pivotů a největší posuv každého kroku; `info["arc_length"]["limit_points"]` = místní
  maxima a minima součinitele zatížení.

### Kontroly
- Více nebo méně než jeden zatěžovací stav, změna teploty, předepsaný posuv, šrouby, tuhé plochy, pružiny nebo bodové
  hmoty: `ArcLengthError`. Oblouk pod 1e-6 prvního (bez konvergence): `ArcLengthError` s dosaženým součinitelem.

### Ověření
- `tests/test_arc_length.py::test_tangent_is_the_derivative_of_the_internal_forces`: při U = 0 je tečná matice bitově
  rovna lineární tuhosti; při náhodném velkém posuvu je rovna centrální diferenci f_int na 1e-8.
- `test_bar_in_compression_passes_its_limit_point`: tyč s nu = 0 v tlaku, rovnoměrné protažení l: dráha
  lambda = -E A l (l^2 - 1) / (2 P) na 1e-10 v každém kroku; mezní bod (l = 1 / sqrt 3, P = E A / (3 sqrt 3)) do 1 %,
  klesající větev za ním se zápornými pivoty.
- `test_cantilever_large_deflection_against_calculix`: konzola 200 x 10 x 4 se silou na konci (průhyb 14 mm, konec se
  posune zpět o 0,6 mm): posuvy konce se shodují s CalculiX `nonlinear_static` NLGEOM na 1e-5 (změřeno 3e-7).

### Zdroje
1. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (total Lagrangian formulation).
2. M. A. Crisfield: A fast incremental/iterative solution procedure that handles snap-through. Computers & Structures 13
   (1981) 55-62.
