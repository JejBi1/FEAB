# Analýzy: statika, teplo, topologie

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

Časové průběhy (pole `curve`, stejné tvary jako časové průběhy zatížení u [transient](analyses_dynamics.md#transient)):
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
- Okolí sálání s průběhem pod absolutní nulou v některém kroku: chyba. Pole průběhu: kontroly jako u [transient](analyses_dynamics.md#transient).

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
