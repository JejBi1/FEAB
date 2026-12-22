# Únava (feab-fatigue)

Volitelný modul FEABu: životnost dílu při zatížení, které se mění v čase.

- typ analýzy `fatigue`: vyhodnocení propojené analýzy `static` (historie zatížení: Wöhlerova křivka, deformační křivka,
  kritická rovina) nebo `random_vibration` (spektrální únava); hesla níže;
- zatížení `load_history`: součinitel jednoho zatěžovacího stavu statiky v čase zatěžovacího bloku;
- kalkulátor `fatigue_life`: jmenovitá napětí bez sítě ([fatigue_life](fatigue_life_cs.md)).

Materiálová data křivek (`fatigue_*`, `en_*`) a výsledková pole patří FEABu, projekt je tedy drží i bez modulu. Hesla mají
stejnou podobu jako [metody FEABu](../../../docs/methods/README.md).

## fatigue

### Účel
Vysokocyklová únava modelu MKP v každém uzlu. Dva režimy podle typu propojené analýzy (role propojení `source`):
únava podle Wöhlerovy křivky z průběhu zatížení nad stavy analýzy `static` a spektrální únava z analýzy
`random_vibration`. Výsledkem je poškození, životnost a součinitel bezpečnosti k napětí v každém uzlu.
Je to vyhodnocení výsledků: neřeší se žádné rovnice.

### Metoda
Průběh zatížení (zdroj `static`):
- Každý stav únavové analýzy je jeden blok zatížení. Kanál `load_history` dává násobek f_i(t) jednoho statického
  stavu i: tabulku bodů (čas, násobek) (mezi nimi lineárně) nebo sinus (střed + amplituda sin(2 pi cycles t / duration + fáze)).
- Napětí v uzlu: sigma(t) = sum_i f_i(t) S_i (superpozice lineárních statických napětí). Několik kanálů na jednom stavu se sčítá.
- Ekvivalentní napětí se znaménkem (nastavení `equivalent`): `signed_von_mises` = von Mises se znaménkem hlavního
  napětí s největší absolutní hodnotou, nebo `max_principal` = toto hlavní napětí. Hlavní napětí: uzavřený vzorec Smithe [12].
- Styk materiálů: každý materiál se posoudí svým vlastním napětím v uzlu (`part_stress`), ne průměrem obou dílů.
- Neproporcionální průběh: ekvivalent se znaménkem může ztratit obrat smyku. Porovná se poloviční rozkmit ekvivalentu
  s ekvivalentem největšího rozdílu napětí mezi dvěma časy (`feab_fatigue.rainflow.range_loss`); když je menší, přijde varování
  a doporučí `critical_plane`.
- Počítání cyklů rainflow: tříbodová metoda ASTM E1049-85 [1] na bodech obratu. Zbytek se počítá jako půlcykly,
  takže průběh ze 2 bodů dá jeden půlcyklus. Opakovaný blok (`closed_blocks` 1) se nejprve pootočí tak, aby začínal
  a končil v největší absolutní hodnotě; potom je každý cyklus opakování uzavřený.
- Střední napětí (nastavení `mean_stress`): Goodman s_a / (1 - s_m / Rm) nebo Gerber s_a / (1 - (s_m / Rm)^2) [4, 5], jen
  pro tahové střední napětí (tlakové střední napětí nedává výhodu); `none` = bez korekce.
- Wöhlerova křivka v amplitudách (Basquin se zlomem [3]): N = N_D (S_D / s)^k pro s >= S_D, N_D (S_D / s)^k2 pod ním,
  k2 = 0 = mez únavy. Miner [2]: D = sum n_i / N_i na blok. Životnost = 1 / D bloků.
- Bezpečnost = násobek napětí (amplitud i středních hodnot zároveň), při kterém `blocks` opakování dá D = 1.

Náhodné kmitání (zdroj `random_vibration`):
- Analýza náhodného kmitání uchová spektrální momenty m_p = integrál f^p G_vm(f) df (p = 0, 1, 2, 4) procesu
  ekvivalentního napětí podle von Misese dle Preumonta a Piéforta [8]: G_vm = stopa(Q G_sigma), stejná kvadratická forma jako
  Segalmanovo RMS, takže m_0 = rozptyl napětí podle von Misese.
- Četnosti: nu_0 = sqrt(m2 / m0) (průchody nulou), nu_p = sqrt(m4 / m2) (vrcholy), nepravidelnost gamma = m2 / sqrt(m0 m4).
- Úzké pásmo (Bendat [7]): Rayleighovy amplitudy s četností nu_0; bez zlomu
  E[D] = nu_0 T / C (sqrt(2) sigma)^k Gamma(1 + k / 2), C = N_D S_D^k.
- Dirlik [6]: amplitudy se Z = s / sqrt(m0) s četností nu_p, hustota
  D1 / Q e^(-Z / Q) + D2 Z / R^2 e^(-Z^2 / (2 R^2)) + D3 Z e^(-Z^2 / 2), s koeficienty podle [6, 10].
- Integrály přes obě větve Wöhlerovy křivky jsou přesné (regularizované neúplné funkce gama).
- Bezpečnost = násobek napětí, při kterém je poškození za dobu působení rovno 1.

### Proč tato volba
- Superpozice statických stavů je pro lineární model přesná a rychlá: jedno statické řešení na stav, libovolný průběh.
- Ekvivalent se znaménkem zachová znaménko převládajícího hlavního napětí, takže cyklus tah-tlak se počítá s plným rozkmitem.
  Pro čistý smyk znaménko není určené; pro smyk a neproporcionální zatížení použijte metodu kritické roviny
  (`equivalent` critical_plane, heslo `fatigue_critical_plane`).
- Rainflow je standardní metoda [1]. Jádro dává stejné cykly jako balík `rainflow`.
- Dirlik [6] je obecná metoda pro širokopásmové procesy [9, 10]. Vzorec pro úzké pásmo je uveden pro porovnání:
  pro úzkopásmový proces je přesný a pro širokopásmový je na straně bezpečnosti.
- Uchovávají se jen čtyři momenty na uzel, ne PSD napětí: paměť zůstane malá.

### Vnitřní postup
- Nastavení: `blocks` 1e6 (návrhový počet opakování každého bloku), `closed_blocks` 1, `equivalent` signed_von_mises,
  `mean_stress` goodman, `refine` 1, `marin` 1, `exposure_s` 0, `spectral_method` dirlik, `worst` 10. Nastavení
  `cp_*` patří metodě kritické roviny (heslo `fatigue_critical_plane`), `life_model`, `notch`, `en_mean_stress`
  a `en_estimate` metodě lokálních deformací (heslo `fatigue_strain_life`); obojí spolu s `cp_criterion` fatemi_socie
  nebo brown_miller dá deformační kritickou rovinu (heslo `fatigue_strain_critical_plane`).
- Wöhlerova křivka: pole materiálu `fatigue_SD`, `fatigue_ND` (1e6), `fatigue_k`, `fatigue_k2`. `fatigue_SD` 0 = ODHAD z Rm
  jen pro oceli (E >= 150 000 MPa) [4]: S_e' = 0,5 Rm (Rm <= 1400 MPa, jinak 700 MPa) při 1e6 cyklech, 0,9 Rm při 1e3 cyklech,
  přímka v log-log mezi nimi, pod ní mez únavy. Při odhadu má výsledek varování.
- `marin` = součin Marinových součinitelů [4]; násobí S_D. U odhadu zůstane bod 0,9 Rm při 1e3 a sklon se přizpůsobí.
- Časové body bloku: body tabulky a u sinu 24 bodů na cyklus plus přesné vrcholy. `refine` > 1 přidá body
  do každého intervalu: ekvivalentní napětí neproporcionální dráhy může mít bod obratu mezi dvěma body.
- Jeden kanál (proporcionální zatížení): ekvivalent je homogenní (eq(f S) = f eq(S)), takže rainflow f(t) se
  spočítá jednou a v každém uzlu se jen přenásobí. Více kanálů: průběh ekvivalentu se sestaví a spočítá v každém uzlu (numba, paralelně).
- Bezpečnost: půlení intervalu násobku napětí na relativních 1e-12 (průběh zatížení) nebo v logaritmu na [1e-6, 1e6] (spektrální). Nad 1e6: nekonečno.
- Uzel dvou materiálů se posoudí s každým materiálem; zůstane horší výsledek (největší poškození, potom nejmenší bezpečnost).
- Pole (průběh zatížení): `damage` (na blok), `total_damage` (blocks x damage), `life_blocks`, `safety`, `amplitude_MPa`.
  Pole (spektrální): `damage` (metodou `spectral_method`), `damage_dirlik`, `damage_narrow_band`, `life_s`, `safety`,
  `vm_rms_MPa`, `zero_crossing_Hz`, `peak_rate_Hz`, `irregularity`. Souhrn uvádí nejhorší uzly se souřadnicemi a použité Wöhlerovy křivky.
- Informace 3 sigma (spektrální): napětí podle von Misese 3 sigma v uzlu s největším RMS, Re a podíl poškození pro úzké pásmo
  od amplitud nad 3 sigma, Q(1 + k / 2, 4,5).
- Návrhové součinitele kosmických norem [11] (například součinitel životnosti) se nepoužijí: zahrňte je do `blocks` nebo `exposure_s`.

### Kontroly
- Zdroj musí být statická analýza nebo analýza náhodného kmitání se stejnou sítí a stejnými materiály.
- Průběh zatížení: každý únavový stav potřebuje kanál; každý kanál musí jmenovat stav statické analýzy. Průběh
  zatížení v jiném typu analýzy se odmítne.
- Korekce na střední napětí potřebuje Rm každého materiálu. Wöhlerova křivka potřebuje `fatigue_k` > 0 spolu s `fatigue_SD`; odhad potřebuje Rm a ocel.
- Spektrální: `exposure_s` > 0; ekvivalent musí být von Mises; kanály průběhu zatížení se odmítnou.
- Varování: odhadnutá Wöhlerova křivka; napětí podle von Misese 3 sigma nad Re (lineární odhad tam neplatí); více než 5 %
  poškození pro úzké pásmo od amplitud nad 3 sigma (zkušební buzení oříznuté na 3 sigma dá menší poškození).

### Ověření
- `modules/feab-fatigue/tests/test_fatigue.py::test_rainflow_astm_e1049_example`: příklad průběhu z ASTM E1049 [1] dá rozkmity 3 (0,5), 4 (1,5),
  6 (0,5), 8 (1,0), 9 (0,5); průběh ze 2 bodů = jeden půlcyklus; uzavřený blok +-1 = jeden celý cyklus.
- `modules/feab-fatigue/tests/test_fatigue.py::test_rainflow_equals_the_rainflow_package`: 200 náhodných průběhů, stejné cykly jako balík `rainflow`.
- `modules/feab-fatigue/tests/test_fatigue.py::test_constant_amplitude_damage_is_one_over_n`: rovnoměrných 100 MPa, +-1: D = 1 / N(100) s 1e-12,
  bezpečnost 0,8 x 1000^0,2 pro 1000 bloků s 1e-9, neuzavřený blok = polovina poškození.
- `modules/feab-fatigue/tests/test_fatigue.py::test_mean_stress_correction_by_hand`: 0 -> 100 MPa, Rm 400: Goodman, Gerber a bez korekce podle ručního výpočtu s 1e-12.
- `modules/feab-fatigue/tests/test_fatigue.py::test_superposition_of_two_cases_against_a_reference`: dva stavy, neproporcionálně, proti referenci
  v numpy (eigvalsh, spočtené cykly, Miner) s 1e-9; dva poloviční kanály na jednom stavu = jeden kanál s 1e-12.
- `modules/feab-fatigue/tests/test_fatigue.py::test_sine_channel_and_max_principal`: sinus s 5 cykly = 5 / N s 1e-9; jednoosý stav: největší hlavní napětí = von Mises se znaménkem.
- `modules/feab-fatigue/tests/test_fatigue.py::test_sn_estimate_from_rm_and_errors`: odhad dá N(0,9 Rm) = 1e3, i s Marinovým součinitelem.
- `modules/feab-fatigue/tests/test_fatigue.py::test_spectral_against_flife`: dvouvrcholová PSD; životnosti pro úzké pásmo a podle Dirlika se rovnají hodnotám FLife 2.2.2 [10]
  (nezávislá implementace) s 1e-9.
- `modules/feab-fatigue/tests/test_fatigue.py::test_narrow_band_closed_form_and_dirlik_limit`: odezva oscilátoru (gamma 0,994): úzké pásmo = uzavřený
  vzorec s 1e-12, Dirlik / úzké pásmo = 0,994 (do 1 %), bezpečnost = D^(-1/k).
- `modules/feab-fatigue/tests/test_fatigue.py::test_spectral_fatigue_of_a_random_vibration`: konzola na vibračním stole: m_0 = (RMS podle von Misese)^2 s 1e-12,
  poškození pro úzké pásmo = uzavřený vzorec v každém uzlu s 1e-10; širokopásmový uzel (gamma 0,31): Dirlik / úzké pásmo 0,79.

### Zdroje
1. ASTM E1049-85 (potvrzeno 2017): Standard Practices for Cycle Counting in Fatigue Analysis. ASTM International. (text normy neověřen; hodnoty příkladu jsou hodnoty z dokumentace balíku `rainflow`)
2. M. A. Miner: Cumulative damage in fatigue. Journal of Applied Mechanics 12, A159-A164, 1945.
3. O. H. Basquin: The exponential law of endurance tests. Proceedings ASTM 10, 625-630, 1910. (neověřeno)
4. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 10. vydání. McGraw-Hill, 2015, kapitola 6 (odhad meze únavy, bod při 10^3 cyklech f Sut s f = 0,9 jako jednoduchá hodnota, Marinovy součinitele, přímky Goodman a Gerber). (neověřeno proti stránkám knihy)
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
Víceosá vysokocyklová únava modelu MKP metodou kritické roviny. Je to volba analýzy `fatigue` v režimu průběhu
zatížení (nastavení `equivalent` critical_plane). Použijte ji pro smyk, pro kombinaci tahu a krutu a pro
neproporcionální zatížení, kde ekvivalentní napětí se znaménkem nemá jasné znaménko. Výsledkem v každém uzlu je
poškození, životnost, součinitel bezpečnosti k napětí a normála kritické roviny.

### Metoda
- Průběh napětí v uzlu: sigma(t) = sum_i f_i(t) S_i, jako v hesle `fatigue`.
- V rovině s jednotkovou normálou n: normálové napětí sigma_n(t) = n . sigma(t) n, vektor smyku
  tau(t) = sigma(t) n - sigma_n(t) n v rovině.
- Amplituda smyku při neproporcionálním zatížení: tau(t) se promítne do `cp_directions` směrů
  d = cos(theta) e1 + sin(theta) e2 roviny (theta v [0, pi)). Každý průmět tau_d(t) se spočítá metodou rainflow.
  Rozhoduje směr s největším poškozením. Pro eliptickou dráhu smyku to dá hlavní poloosu [3].
- Findley [1] (`cp_criterion` findley): f = tau_a + k sigma_n,max pro každý cyklus smyku. sigma_n,max je největší
  normálové napětí v rovině za blok. Ekvivalentní amplituda f / lambda vstupuje do jednoosé Wöhlerovy křivky, s
  lambda = (k + sqrt(1 + k^2)) / 2. Potom souměrně střídavý jednoosý tah sigma_a dá f / lambda = sigma_a.
- k plyne z poměru s = f_-1 / t_-1 mezí únavy v tahu a v krutu (nastavení `cp_ratio`, 1 < s <= 2) [2]:
  k = (2 - s) / (2 sqrt(s - 1)). Potom čistý krut tau_a dá f / lambda = s tau_a.
- Kritérium normálového napětí (`cp_criterion` normal): rainflow sigma_n(t) s korekcí na střední napětí podle
  nastavení `mean_stress` (Goodman, Gerber nebo žádná). Při jednoosém zatížení je to metoda největšího hlavního napětí.
- Poškození podle Minera na blok v kritické rovině = rovině s největším poškozením. Bezpečnost = násobek napětí, při
  kterém `blocks` opakování dá v této rovině D = 1.

### Proč tato volba
- Únavové trhliny vznikají v rovinách s velkým smykovým nebo normálovým napětím. Metoda kritické roviny posuzuje
  přímo tyto roviny, takže nemá problém se znaménkem ve smyku a sleduje otáčející se hlavní směry [2].
- Findley je běžné napěťové kritérium pro houževnaté kovy ve vysokocyklové únavě [2]. Kritérium normálového napětí
  se hodí pro křehké materiály a kontroluje jednoosou mez.
- Průmět do směrů je jednoduchý a spolehlivý pro libovolnou dráhu zatížení. Chyba amplitudy smyku je před
  zpřesněním nejvýše 1 - cos(pi / (2 cp_directions)) (0,4 % pro 18 směrů).
- Hledání roviny se zpřesněním najde maximum asi na 1e-5 rad. Prostá síť by pro stejnou přesnost potřebovala asi
  10^10 rovin.

### Vnitřní postup
- Nastavení: `cp_criterion` findley, `cp_ratio` 1,7320508 (sqrt(3), houževnatý kov), `cp_planes` 100,
  `cp_directions` 18, `cp_candidates` 3. Platí ostatní nastavení `fatigue` (`blocks`, `closed_blocks`, `refine`,
  `marin`, `worst`; `mean_stress` jen pro kritérium normálového napětí).
- Výchozí normály: `cp_planes` normál Fibonacciho mřížky na polokouli (pro 100 asi 14 stupňů od sebe) a tři hlavní
  směry v okamžiku největší normy napětí.
- Hodnocení roviny: poškození na blok. Kde žádný cyklus nepoškozuje (pod mezí únavy), je hodnocení -1 / amplituda,
  takže hledání i tak jde k největší amplitudě.
- Nejlepších `cp_candidates` normál, které jsou od sebe víc než dvojnásobek rozteče mřížky, se zpřesní hledáním podle
  vzoru: 8 sousedních normál pod úhlem h; vezme se nejlepší soused; bez zlepšení se h zmenší na polovinu, od rozteče
  mřížky až na 1e-3 rad. Nejlepší rovina se potom zpřesní až na 1e-5 rad.
- V konečné rovině se směr smyku zpřesní metodou zlatého řezu (40 kroků) v rozmezí +-pi / (2 cp_directions) kolem
  nejlepšího směru.
- Rainflow každého promítnutého průběhu: stejná tříbodová metoda ASTM E1049 jako ve `fatigue`; opakovaný blok se
  nejprve uzavře (`closed_blocks`). Jádro numba `feab_fatigue/critical_plane.py`, paralelně přes uzly, po dávkách
  20 000 dvojic (uzel, materiál).
- Pole: jako `fatigue` (průběh zatížení) a normála kritické roviny `plane_nx`, `plane_ny`, `plane_nz`
  (znaménko: n_z >= 0). Souhrn uvádí údaje metody (k, lambda, s, počet rovin a směrů).
- Čas na kvádru s 8 281 uzly, dvěma neproporcionálními kanály a 103 časovými body (8 vláken): Findley asi 6 s,
  kritérium normálového napětí asi 0,9 s, von Mises se znaménkem 0,1 s.

### Kontroly
- `cp_ratio` musí být v (1, 2]; `cp_planes` >= 10, `cp_directions` >= 4, `cp_candidates` >= 1.
- Metoda potřebuje režim průběhu zatížení (statický zdroj) a `life_model` stress_life. Deformační kritéria
  `cp_criterion` fatemi_socie a brown_miller potřebují `life_model` strain_life (heslo `fatigue_strain_critical_plane`).
- Kritérium normálového napětí s korekcí na střední napětí potřebuje Rm každého materiálu.

### Ověření
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_findley_k_and_lambda`: s = 2 dá k = 0; pro s = sqrt(3) platí vztah krutu
  a tahu sqrt(1 + k^2) / lambda = s s 1e-14.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_uniaxial_findley_gives_sigma_a_and_normal_gives_max_principal`: +-100 MPa
  v ose x a z: amplituda podle Findleyho = 100 MPa s 1e-8, poškození = 1 / N(100) s 1e-7; kritérium normálového
  napětí = největší hlavní napětí s 1e-12, normála roviny = hlavní směr.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_pure_torsion_findley_is_s_tau_a`: tau = +-60 MPa: Findley = s tau_a pro
  s = sqrt(3) a 1,5 s 1e-8; sklon roviny = atan(k) / 2; kritérium normálového napětí = tau_a.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_out_of_phase_tension_torsion_against_the_ellipse`: sigma sin(wt) s
  tau cos(wt) (tři dvojice amplitud) proti analytické referenci spočtené v testu (harmonické normálové napětí, hlavní
  poloosa elipsy smyku, hustá síť rovin a místní optimalizace): shoda 3e-11 (mez 1e-3).
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_safety_on_the_critical_plane`: bezpečnost = (1 / (blocks D))^(1 / k) s 1e-9.
- `modules/feab-fatigue/tests/test_fatigue_critical_plane.py::test_fe_critical_plane_uniaxial_equals_max_principal`: kvádr MKP v rovnoměrném
  tahu: kritérium normálového napětí = největší hlavní napětí v každém uzlu s 1e-9, amplituda podle Findleyho =
  100 MPa, normála roviny = z.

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
Nízkocyklová a středněcyklová únava ve vrubech, kde místní napětí překročí mez kluzu. Je to volba analýzy `fatigue`
v režimu průběhu zatížení (nastavení `life_model` strain_life). Převede lineárně pružné napětí MKP na místní
pružně-plastickou deformaci a životnost určí z křivky deformace-životnost materiálu.

### Metoda
- Průběh ekvivalentního napětí e(t) (von Mises se znaménkem nebo největší hlavní napětí, nastavení `equivalent`) se
  sestaví z lineárně pružných napětí MKP a spočítá metodou rainflow jako ve `fatigue`. e je fiktivní pružné napětí.
- Cyklická křivka napětí-deformace (Ramberg-Osgood): eps = sigma / E + (sigma / K')^(1 / n'). Větve hysterezní
  smyčky podle Masinga: zdvojená křivka, takže amplitudy cyklu leží přímo na cyklické křivce.
- Pravidlo pro vrub (nastavení `notch`) z pružné amplitudy e_a = rozkmit / 2:
  Neuber [3]: sigma eps = e^2 / E; Glinka (ESED) [4]: sigma^2 / (2 E) + sigma / (n' + 1) (sigma / K')^(1 / n') = e^2 / (2 E);
  `none`: sigma = e (napětí MKP se bere jako místní napětí), eps z křivky.
- Paměť posloupnosti (nastavení `sequence_memory` 1, výchozí) [2, 9, 10, 11]: místní dráha napětí-deformace ve
  vrubu se sleduje po bodech obratu e(t). První zatížení jde po cyklické křivce od nuly; každý obrat začne zdvojenou
  (Masingovu) větev v posledním bodě obratu a pravidlo pro vrub se použije na přírůstek větve: d_e = e - e_r, pravidlo
  výše s d_e / 2, d_sigma = 2 sigma(d_e / 2), d_eps = 2 eps(d_sigma / 2). Pravidlo paměti: když větev dojde do bodu,
  kde začala dřívější smyčka, smyčka se uzavře a dráha pokračuje po větvi, ze které přišla, jako by smyčka nebyla;
  za největším dosavadním |e| je dráha opět na cyklické křivce. Uzavřené smyčky jsou cykly rainflow průběhu e
  (podmínka uzavření pravidla paměti je podmínka rainflow), takže každý cyklus rainflow dostane svou smyčku: amplituda
  místní deformace = polovina rozkmitu deformace smyčky, sigma_max a sigma_m = (sigma_max + sigma_min) / 2 této smyčky.
  Malé cykly po tahovém přetížení tak leží níž (tlakové zbytkové napětí ve vrubu) a po tlakovém přetížení výš než na
  cyklické křivce od nuly.
- Bez paměti (`sequence_memory` 0): každý cyklus se posoudí samostatně: krajní bod s větším |e| se určí na cyklické
  křivce od nuly, druhý krajní bod = tento bod -/+ místní rozkmit napětí. Při stálé amplitudě dají oba postupy stejný
  výsledek.
- Životnost v půlcyklech 2N (Coffin-Manson-Basquin) [1, 2] s korekcí na střední napětí (nastavení `en_mean_stress`):
  none: eps_a = sigma'_f / E (2N)^b + eps'_f (2N)^c;
  Morrow [5]: eps_a = (sigma'_f - sigma_m) / E (2N)^b + eps'_f (2N)^c;
  Smith-Watson-Topper [6]: sigma_max eps_a = sigma'_f^2 / E (2N)^(2b) + sigma'_f eps'_f (2N)^(b+c), bez poškození pro sigma_max <= 0.
- Poškození podle Minera na blok, životnost v blocích = 1 / D, bezpečnost = násobek pružného napětí, při kterém
  `blocks` opakování dá D = 1.

### Proč tato volba
- Ve vrubech kovových dílů rozhoduje o životnosti místní deformace, když napětí překročí mez kluzu. Metoda lokálních
  deformací je pro tento případ standardní metoda [2, 7].
- Pravidla pro vrub dají místní deformaci z jednoho lineárního výpočtu MKP. Nelineární výpočet MKP není nutný.
  Neuber je na straně bezpečnosti (větší deformace); Glinka dá menší deformaci [4, 7].
- SWT je obvyklá korekce na střední napětí pro většinu kovů; Morrow se hodí pro oceli při převážně tlakovém
  zatížení [7].
- Parametry materiálu jsou vstupy. Jednotný materiálový zákon [8] je jen odhad pro první kontrolu.
- Paměť posloupnosti je standardní postup metody lokálních deformací pro proměnnou amplitudu [2, 9, 10, 11]: místní
  střední napětí smyčky závisí na tom, kde v průběhu leží, a právě to potřebují korekce na střední napětí. Stojí jedno
  řešení pravidla pro vrub na bod obratu místo dvou na cyklus.

### Vnitřní postup
- Pole materiálu: `en_sigma_f` (sigma'_f, MPa), `en_b`, `en_eps_f` (eps'_f), `en_c`, `en_K` (K', MPa), `en_n` (n').
  `en_K` nebo `en_n` 0 = ze slučitelnosti křivek: n' = b / c, K' = sigma'_f / eps'_f^n'.
- Nastavení: `life_model` stress_life (nastavte strain_life), `notch` neuber, `en_mean_stress` swt, `en_estimate` none,
  `sequence_memory` 1 (0 = každý cyklus samostatně, výsledky dřívějších verzí).
  Platí ostatní nastavení `fatigue` (`blocks`, `closed_blocks`, `equivalent` kromě critical_plane, `refine`,
  `worst`); `mean_stress` a `marin` se nepoužijí.
- `en_estimate` uniform_material_law s `en_sigma_f` 0: jednotný materiálový zákon Bäumela a Seegera [8] z Rm a E.
  Oceli (E >= 150 000 MPa): sigma'_f = 1,5 Rm, b = -0,087, eps'_f = 0,59 psi, c = -0,58, K' = 1,65 Rm, n' = 0,15,
  psi = 1 pro Rm / E <= 0,003, jinak 1,375 - 125 Rm / E. Slitiny hliníku a titanu: sigma'_f = 1,67 Rm,
  b = -0,095, eps'_f = 0,35, c = -0,69, K' = 1,61 Rm, n' = 0,11. Výsledek má varování (ODHAD).
- Místní napětí: Newtonova metoda s ohraničením na [0, e] na relativních 1e-15. Životnost: Newtonova metoda s
  ohraničením na log10(2N) v [0, 30] na 1e-14; nad 1e30 půlcyklů bez poškození; pod jedním půlcyklem 2N = 1.
- Dráha s pamětí: zásobník otevřených bodů obratu; nový bod obratu nejprve uzavře smyčky, které překročí (odebere dva
  body na smyčku, při k = 1 zrcadlový bod -e_r cyklické křivky), pak jde po větvi z vrcholu zásobníku, nebo po
  cyklické křivce od nuly, když je zásobník prázdný. Cykly: tříbodová metoda rainflow ASTM E1049 na indexech bodů
  obratu (opakovaný blok se nejprve uzavře, `closed_blocks`, takže začíná v největším |e|). Půlení intervalu pro
  bezpečnost přepočte dráhu pro každý násobek pružného napětí (dráha není úměrná).
- Předpoklady: ustálená cyklická křivka od prvního cyklu (bez cyklického zpevnění či změkčení, bez ratchetingu a
  relaxace středního napětí nad rámec Masingových větví), Masingovo chování, pravidlo pro vrub na každou větev
  s jednoosým ekvivalentním napětím e (víceosý stav ve vrubu se nesleduje). Bez paměti: každý cyklus se posoudí
  samostatně.
- Jádro numba `feab_fatigue/strain_life.py`, paralelně přes uzly, po dávkách 20 000 dvojic (uzel, materiál).
- Pole: jako `fatigue` (průběh zatížení), místo `amplitude_MPa` je `strain_amplitude` (největší amplituda místní
  deformace). Souhrn uvádí použité parametry každého materiálu (`en_parameters`).
- Čas na kvádru s 8 281 uzly, dvěma neproporcionálními kanály a 103 časovými body: asi 0,5 s.

### Kontroly
- Zadané parametry: `en_b` < 0, `en_eps_f` > 0, `en_c` < 0; E > 0. Bez parametrů a bez odhadu: chyba.
- Odhad potřebuje Rm. Varování říká, že parametry jsou odhad.
- Metoda lokálních deformací potřebuje režim průběhu zatížení (statický zdroj). Metoda kritické roviny s ní používá
  jen deformační kritéria fatemi_socie a brown_miller (heslo `fatigue_strain_critical_plane`).

### Ověření
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_life_equation_inverted_exactly`: pro 2N od 10 do 1e9 dá deformace z rovnice
  zpět 2N s 1e-10, bez korekce, s korekcí Morrow i SWT.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_neuber_and_glinka`: n' = 1: obě pravidla = uzavřený vzorec
  e / sqrt(1 + E / K') s 1e-13; n' = 0,15: shoda s nezávislým kořenem (scipy brentq) s 1e-12; deformace podle Glinky
  < deformace podle Neubera.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_cycle_local_values`: souměrně střídavý cyklus: nulové střední napětí;
  míjivý cyklus: střední napětí e / 2.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_uniform_material_law_estimate`: parametry zákona pro ocel (i psi nad
  Rm / E = 0,003) a slitinu hliníku; slučitelnost K', n'.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_life_from_the_inverted_equation`: kvádr MKP, zvoleno 2N = 1e5, amplituda
  napětí z křivky: životnost 5e4 cyklů v každém uzlu s 1e-8, bezpečnost s 1e-8.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_swt_at_r_minus_one_equals_morrow_at_zero_mean`: +-600 MPa pružně,
  slučitelné křivky: SWT = Morrow s 1e-9 s Neuberem i s Glinkou.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_morrow_pulsating_by_hand`: 0 -> 500 MPa: poškození podle Morrowa a SWT
  rovno řešení rovnic metodou brentq s 1e-9.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_strain_life_estimate_and_errors`: bez parametrů = chyba; odhad dá
  výsledek a varování.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_constant_amplitude_unchanged`: souměrně střídavý, míjivý, s tahovým
  i tlakovým středním napětím, každé pravidlo pro vrub a každá korekce: s pamětí = bez paměti s 1e-10.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_local_path_by_hand`: 0 -> 800 -> 200 -> 500 -> 200 -> -800 -> 800
  (Neuber, K' 1200, n' 0,15): místní napětí a deformace v každém bodě obratu rovny ručnímu výpočtu s nezávislými
  kořeny brentq (cyklická křivka, zdvojené větve, uzavřená smyčka pokračuje po větvi z 800, -800 na cyklické křivce)
  s 1e-11.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_loops_counted_by_rainflow`: příklad ASTM E1049 po indexech.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_memory_small_cycles_take_the_mean_of_their_position`: 20 malých cyklů
  200 <-> 500 po špičce 800 a před -800: s pamětí menší poškození (SWT i Morrow), zrcadlový průběh větší poškození;
  obě poškození rovna ručnímu výpočtu s 1e-9.
- `modules/feab-fatigue/tests/test_fatigue_strain_life.py::test_fe_sequence_memory_setting`: relace s nastavením 1 a 0: s pamětí menší
  poškození po přetížení, stejné poškození při stálé amplitudě.
- Bez paměti dá jádro výsledky dřívějšího jádra (náhodné průběhy, 3 000 uzlů, každé pravidlo pro vrub a korekce,
  otevřené i uzavřené bloky: shoda bit po bitu).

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
Víceosá nízkocyklová a středněcyklová únava podle deformačních kritérií kritické roviny. Je to volba analýzy
`fatigue` v režimu průběhu zatížení: nastavení `equivalent` critical_plane spolu s `life_model` strain_life a
`cp_criterion` fatemi_socie nebo brown_miller. Použijte ji pro smyk a pro neproporcionální zatížení ve vrubech, kde
místní deformace překročí pružnou oblast. Výsledkem v každém uzlu je poškození, životnost, bezpečnost vůči napětí,
největší amplituda smykové deformace a normála kritické roviny.

### Metoda
- Průběh napětí v uzlu: sigma(t) = sum_i f_i(t) S_i (lineárně pružná napětí MKP, jako ve `fatigue`).
- Ekvivalentní pružná amplituda e = polovina největšího rozkmitu von Mises přes všechny dvojice časových bodů bloku.
- Pravidlo pro vrub (nastavení `notch`, jako ve `fatigue_strain_life`) na e s cyklickou křivkou Ramberg-Osgood:
  místní ekvivalentní amplituda s a amplituda plastické deformace ep = (s / K')^(1 / n').
- Tenzor místní deformace (PŘEDPOKLAD: proporcionální zatížení, zjednodušení v duchu Hoffmanna a Seegera [6]):
  místní napětí L(t) = (s / e) sigma(t); místní deformace = Hooke z L(t) (E, nu) + plastická část 3/2 p dev(L(t)),
  p = ep / s (zákon tečení J2, plastické Poissonovo číslo 1/2 [5]). Jednoosý tah: amplitudy jako ve
  `fatigue_strain_life`; čistý smyk: tau = s / sqrt(3), plastická smyková deformace sqrt(3) ep.
- Na rovině s normálou n: normálová deformace eps_n(t), normálové napětí sigma_n(t) (místní) a inženýrská smyková
  deformace gamma_d(t) ve směru d v rovině.
- Kritická rovina = rovina a směr největší amplitudy smykové deformace gamma_a = (max - min) / 2 průběhu gamma_d(t)
  [1, 2, 4]. Shody: největší amplitudu mají dvě roviny největšího smyku rozhodujícího rozkmitu deformace (eps v čase
  maxima minus eps v čase minima), nebo kužel rovin, když se dvě jeho hlavní hodnoty rovnají (rozkmit podobný
  jednoosému). Rozhoduje rovina shody s největším poškozením.
- Fatemi-Socie [1] (`cp_criterion` fatemi_socie), pro každý cyklus rainflow průběhu gamma_d(t):
  gamma_a (1 + k sigma_n,max / sigma_y) = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0, G = E / (2 (1 + nu)).
- Brown-Miller [2, 3] (`cp_criterion` brown_miller), případ A, se členem podle Morrowa [4]:
  gamma_a + S d_eps_n = A (sigma'_f - 2 sigma_n,m) / E (2N)^b + B eps'_f (2N)^c, A = (1 + nu) + (1 - nu) S,
  B = 1,5 + 0,5 S. Pro nu = 0,3 je A = 1,3 + 0,7 S [4]. S = 0,5 dá obvyklý tvar
  d_gamma / 2 + d_eps_n / 2 = 1,65 sigma'_f / E (2N)^b + 1,75 eps'_f (2N)^c.
- sigma_n,max (největší místní normálové napětí), sigma_n,m (střed jeho krajních hodnot) a d_eps_n (rozkmit
  normálové deformace) jsou hodnoty bloku na rovině.
- Poškození podle Minera na blok; životnost v blocích = 1 / D; bezpečnost = násobek pružného napětí, při kterém
  `blocks` opakování dá D = 1.

### Proč tato volba
- Při smyku a neproporcionálním zatížení vznikají trhliny na rovinách velké smykové deformace. Normálové napětí nebo
  normálová deformace na této rovině trhlinu otevírá a urychluje její růst. Obě kritéria používají tyto dvě veličiny
  [1, 2, 4].
- Fatemi-Socie se hodí pro materiály, které se porušují smykovými trhlinami; člen normálového napětí zahrne i střední
  napětí a přídavné zpevnění při neproporcionálním zatížení [1, 4]. Brown-Miller používá normálovou deformaci a hodí
  se pro houževnaté kovy [2, 4].
- S danými konstantami Brown-Millera dá jednoosé zatížení přesně jednoosou křivku deformace-životnost: pružné a
  plastické členy obou rovnic si odpovídají jeden po druhém (pro nu_e = nu, nu_p = 0,5). Kritérium proto potřebuje
  jen osové parametry deformace-životnost.
- Pravidlo pro vrub na ekvivalentní amplitudě dá místní deformaci z jednoho lineárního výpočtu MKP. Nelineární výpočet
  MKP ani model cyklické plasticity není nutný. Cenou je předpoklad proporcionality (viz Kontroly).

### Vnitřní postup
- Nastavení: `equivalent` critical_plane, `life_model` strain_life, `cp_criterion` fatemi_socie | brown_miller,
  `notch` neuber | glinka | none, `en_mean_stress` (Brown-Miller: morrow = se členem podle Morrowa, none = bez něj;
  swt se nahradí morrow s varováním; Fatemi-Socie: nepoužije se). Platí nastavení hledání roviny `cp_planes`,
  `cp_directions`, `cp_candidates` a ostatní nastavení `fatigue` (`blocks`, `closed_blocks`, `refine`, `worst`).
- Pole materiálu: pole deformace-životnost z `fatigue_strain_life` (`en_sigma_f`, `en_b`, `en_eps_f`, `en_c`,
  `en_K`, `en_n` nebo odhad `en_estimate`) a dále:
  `en_tau_f`, `en_b0`, `en_gamma_f`, `en_c0` (smyková křivka deformace-životnost; 0 = ODHAD z osových parametrů podle
  von Mises: tau'_f = sigma'_f / sqrt(3), b0 = b, gamma'_f = sqrt(3) eps'_f, c0 = c; výsledek pak má varování);
  `en_k_fs` (k; 0 = 1,0, předpoklad, s varováním); `en_sigma_y` (0 = Re, jinak cyklická smluvní mez kluzu 0,2 %
  K' 0,002^n'); `en_bm_s` (S, výchozí 0,5).
- Ekvivalentní amplituda: všechny dvojice časových bodů (T (T - 1) / 2 na uzel).
- Hledání roviny: stejná počáteční množina a vzorové hledání jako ve `fatigue_critical_plane` (Fibonacciho polokoule,
  hlavní směry a šest rovin největšího smyku deformace v čase největší normy deformace, zpřesnění na 1e-5 rad).
  Hodnota roviny = největší amplituda smykové deformace přes `cp_directions` směrů; konečný směr hledáním zlatým
  řezem (40 kroků).
- Shody: vlastní vektory v0, v2 rozhodujícího rozkmitu deformace dají roviny (v0 +- v2) / sqrt(2). Když se dvě hlavní
  hodnoty shodují do 1e-6 rozpětí, kužel rovin shody se vzorkuje v 72 úhlech (5 stupňů) a zpřesní hledáním zlatým
  řezem (40 kroků). Rovina shody musí mít alespoň (1 - 1e-7) násobek amplitudy nalezené roviny.
- Na kritické rovině: rainflow (ASTM E1049, stejné počítání jako ve `fatigue`) průběhu gamma_d(t); každý cyklus podle
  rovnice životnosti, řešené pro log10(2N) v [0, 30] Newtonovou metodou s ohraničením z `fatigue_strain_life`.
- Bezpečnost: půlení intervalu násobku napětí; kritická rovina a směr návrhového zatížení se ponechají, pravidlo pro
  vrub a plasticita se pro každý násobek vyhodnotí znovu.
- Jádro numba `feab_fatigue/strain_critical_plane.py`, paralelně přes uzly, po dávkách 20 000 dvojic (uzel, materiál).
- Pole: jako `fatigue` (průběh zatížení), `strain_amplitude` = největší amplituda inženýrské smykové deformace na
  kritické rovině, normála roviny `plane_nx`, `plane_ny`, `plane_nz`. Souhrn uvádí `en_parameters`,
  `cp_strain_parameters` (s původem každého odhadu) a rovnici.
- Čas: 8 281 uzlů, dva zatěžovací stavy, 97 časových bodů: asi 2,6 s.

### Kontroly
- Kritéria potřebují `life_model` strain_life a režim průběhu zatížení (statický zdroj); se stress_life se analýza
  zastaví s chybou. Findley a normálové kritérium zůstávají volbami metody napětí-životnost.
- Parametry: jako `fatigue_strain_life`; `en_b0`, `en_c0` <= 0 (0 = odhad), `en_bm_s` >= 0.
- Varování: odhadnuté smykové parametry (Fatemi-Socie), předpokládané k, SWT nahrazené Morrowem (Brown-Miller).
- Omezení: předpoklad proporcionality násobí celý tenzor napětí (i střední hodnotu) poměrem ekvivalentní amplitudy;
  při silně neproporcionálním zatížení může být skutečná místní deformace větší (přídavné zpevnění se nemodeluje).
  Hodnoty bloku sigma_n,max, sigma_n,m a d_eps_n jsou přesné pro stálou amplitudu a na straně bezpečnosti pro
  proměnnou amplitudu. Postup si nepamatuje pořadí zatížení.

### Ověření
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_uniaxial_brown_miller_equals_strain_life_with_compatible_curves`: +-e v z
  (tři amplitudy, Neuber, Glinka, none), slučitelné křivky: životnost podle Brown-Millera = inverze jednoosé křivky
  deformace-životnost, největší odchylka 1,9e-14 (mez 1e-8); gamma_a = (1 + nu) s / E + 1,5 ep na rovině 45 stupňů.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_uniaxial_brown_miller_closed_form`: libovolná křivka, nu a S: životnost =
  uzavřený tvar A s / E + B ep = A sigma'_f / E (2N)^b + B eps'_f (2N)^c (scipy brentq) s 1e-8.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_uniaxial_fatemi_socie_closed_form`: rovina 45 stupňů, sigma_n,max = s / 2,
  proti brentq s 1e-8.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_pure_torsion_fatemi_socie_is_the_shear_strain_life_equation`: tau = +-150,
  350, 700 MPa (Neuber): Fatemi-Socie = smyková rovnice gamma_a = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0 řešená metodou
  brentq, největší odchylka 2,2e-14 (mez 1e-8); rovina x nebo z.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_pure_torsion_brown_miller_by_hand`: eps_n = 0 na smykových rovinách:
  gamma_a = 1,65 sigma'_f / E (2N)^b + 1,75 eps'_f (2N)^c, největší odchylka 1,8e-14 (mez 1e-8).
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_out_of_phase_tension_torsion_against_brute_force`: tah sin(wt) se smykem
  cos(wt) + střední hodnota (fázový posun 90 stupňů; převládá smyk, převládá tah s kuželem rovin shody, dvouosý tah),
  obě kritéria, bez pravidla pro vrub s plasticitou: proti hledání hrubou silou v numpy na stejných vzorcích (hustá
  síť rovin a Nelder-Mead pro největší amplitudu, všechny dvojice vzorků pro roviny shody, hustá síť kužele pro
  největší poškození): amplituda s 2,2e-16, poškození s 1,9e-14 (meze 1e-8 a 1e-6).
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_safety_and_morrow_term`: jádro na průběhu násobeném bezpečností dá
  blocks D = 1 s 1e-8; člen podle Morrowa zvětší poškození míjivého cyklu.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_multiaxial_parameters_and_estimates`: odhady a zadané hodnoty.
- `modules/feab-fatigue/tests/test_fatigue_strain_cp.py::test_fe_brown_miller_uniaxial_equals_strain_life`: kvádr MKP, +-600 MPa pružně,
  Neuber: Brown-Miller = `fatigue_strain_life` v každém uzlu s 1e-8, rovina pod 45 stupni k z; Fatemi-Socie dá
  varování o odhadu.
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
   A = 1,3 + 0,7 S, B = 1,5 + 0,5 S, odhady smykových parametrů). (neověřeno proti stránkám knihy)
5. N. E. Dowling: Mechanical Behavior of Materials, 4. vydání. Pearson, 2013 (plasticita J2, plastické Poissonovo
   číslo 0,5). (neověřeno proti stránkám knihy)
6. M. Hoffmann, T. Seeger: A generalized method for estimating multiaxial elastic-plastic notch stresses and strains,
   Part 1: Theory. Journal of Engineering Materials and Technology 107, 250-254, 1985 (myšlenka ekvivalentního
   pravidla pro vrub; FEAB používá zjednodušený proporcionální tvar, ne publikovanou metodu). (neověřeno)
7. ASTM E1049-85 (potvrzeno 2017): Standard Practices for Cycle Counting in Fatigue Analysis (viz heslo `fatigue`).
