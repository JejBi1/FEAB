# Spoje

Prvek spoje spojuje díly sítě vlastním modelem. Mění model celé analýzy. Je v seznamu `connections` analýzy
(příkaz `add_connection`), ne v podporách. Analýza diskretizuje spoje po svých podporách. Spoje jsou `bolt` (nosník
mezi tuhými dosedacími plochami) a `weld` (čára s účinnou výškou a na spojeném styku; nemění tuhost).

Starší soubory projektu měly šroub mezi podporami. `Project.from_json` přesune při čtení takového souboru každý prvek
spoje z podpor do spojů (`feab.model.project.migrate`). Příkaz `open` dá ke každému přesunutému prvku poznámku (`notes`).
Další `save` zapíše nové uspořádání. Spoj, který kód vloží mezi podpory, je chyba při diskretizaci.

## bolt

### Účel
Šroub v MKP dává síly šroubu v objemovém modelu: osovou sílu s předpětím i bez něj, posouvající sílu
a ohybový moment dříku. Sevřené díly dostanou předpětí jako zatížení svých dosedacích ploch.

### Metoda
- Dosedací plocha hlavy a dosedací plocha matice jsou tuhá tělesa (heslo `rigid_body_elimination` v `kernel.md`).
  Referenční bod p každé plochy je těžiště plochy. Oba body leží na ose šroubu.
- Jeden přesný Timošenkův nosníkový prvek (`feab.analytic.frame.beam_k`) spojuje oba referenční body.
  Osa je přímka mezi nimi. Délka L je svěrná délka.
- Tuhost: poddajnost delta_S podle VDI 2230 část 1, 5.1.1 [1] (hlava, části dříku, volný závit, závit v záběru, matice;
  `bolt_vdi2230.bolt_compliance` s l_K = L). Nosník dostane náhradní průřez A_eq = L / (E delta_S).
  Kvadratický moment je I = pi d_eq^4 / 64 = A_eq^2 / (4 pi) téhož náhradního průměru, J = 2 I,
  smyková plocha je 0,9 A_eq (kruhový průřez), nu = 0,3.
- Předpětí: nosník dostane počáteční prodloužení g. Jeho osová síla je N = k (e . (u_b - u_a) - g), k = E A_eq / L.
  Prodloužení g vstupuje jako zatížení k g B, B = (-e, 0, e, 0).
- Jednotkové stavy: „šroub j prodloužený o 1 mm“ je homogenní pravá strana nad stejným rozkladem. Osové síly
  jsou N_i = sum_j C_ij g_j. Podmínka N = F_V dává C g = F_V.
- Analýzy vlastních čísel (`modal`, `buckling`, `model_check`): stejná eliminace u = T w. Nosník šroubu dostane
  konzistentní Timošenkovu hmotnost skutečného dříku ve svěrné délce a svou geometrickou tuhost N K_G,b
  (`feab.analytic.frame.beam_kg`).
- Hlava, matice a podložky: tuhé hmoty na obou tuhých dosedacích plochách (pole `fittings`, výchozí zapnuto). Hmotnost
  každého tělesa je m A^T A + diag(0, J_cg), A = [I, -[r]x], r = posunutí jeho těžiště od referenčního bodu p.
- Změna teploty zatěžovacího případu: nosník dostane volné tepelné prodloužení g_th = alpha_bolt L dT_mean jako
  počáteční prodloužení (dT_mean = střední změna teploty uzlů obou dosedacích ploch, jako FEA Studio [2]).
  Každá tuhá dosedací plocha se roztahuje s dílem pod sebou: u = u_ref + theta x (x - p) + alpha_part dT_face (x - p).
- Analýzy odezvy (`harmonic`, `random_vibration`, `response_spectrum`): stejná eliminace u = T w + c jako modální báze.
  Odezva je lineární porucha okolo statického stavu šroubu (z připojené statické analýzy, nebo F_V). Vnitřní síly
  šroubu jsou veličiny odezvy: amplituda (harmonic), RMS (random), špička (spektrum). Celková osová síla =
  N_static +/- dynamická amplituda (3 sigma pro random).
- Časové integrace (`transient`, `explicit_dynamics`): stejná eliminace. Počáteční stav je statický stav předpětí,
  v klidu. Síly šroubu v každém kroku jsou celkové.

### Proč tato volba
- Jeden přesný Timošenkův prvek je přesný pro síly na svých koncích. Řetěz nosníkových prvků není potřeba.
- Tuhé dosedací plochy jsou předpoklad VDI 2230 [1]. Rozvádějí sílu šroubu jako hlava a matice.
- Počáteční prodloužení zachová matici spojitého šroubu (symetrická pozitivně definitní). Stupeň volnosti mezery,
  který je volný v případu předpětí a vázaný v zatěžovacích případech, potřebuje dva rozklady.
- Poddajnost VDI dává osovou tuhost skutečného šroubu s hlavou a maticí. Samotný průřez jádra A_s dává
  tužší šroub.
- Hmotnost: A_eq je veličina tuhosti. Obsahuje poddajnost hlavy a matice, takže to není plocha kovu dříku.
  Hmotnost používá plochu kovu: pi d^2 / 4 pro každou část dříku bez závitu a průřez jádra A_s pro zbytek se závitem
  (A_s je plocha průměru mezi středním a malým průměrem závitu, dobrá hodnota pro kov závitu).
  FEA Studio dávalo svým nosníkům šroubů hustotu oceli stejně.
- Hmotnost hlavy a matice: hlava a matice M10 váží 2,3krát víc než dřík ve svěrné délce 20 mm. Bez nich jsou vlastní
  frekvence šroubované sestavy příliš vysoké a její tíha příliš malá. Tuhá hmota na tuhé ploše je přesná pro tuhou
  hlavu: těžiště leží mimo plochu na ose, takže hmota přidá i rotační setrvačnost m r^2.
- Dynamika jako porucha: model je lineární a sevřené díly zůstanou spojené, takže předpětí K nemění (kromě modální
  báze s předpětím). Nejmenší celková síla pod nulou ukazuje, že se spoj otevře: varování, protože spojený model
  potom neplatí.
- Roztahující se tuhé plochy: tuhá plocha, která se neroztahuje, drží povrch ohřátého dílu v jeho rovině. Pro šroub a desky
  se stejnou alpha to dalo sílu šroubu 7,6 % z k g_th (změřeno). S roztahováním je volná tepelná roztažnost bez napětí
  a změna síly je změna podle VDI 2230 5.4.2.3 [1] s poddajnostmi modelu.

### Vnitřní postup
1. `Bolt.discretize` (`feab_plugins/bolt.py`) najde těžiště ploch, osu a L a spočte delta_S ze
   závitu (`fasteners.thread`), třídy (`fasteners.strength_class`) a hlavy (`fasteners.head`, l_SK).
   U spoje se závitem v dílu je E_M modul dílu s plochou závitu.
2. Prvek přidá dvě tuhá tělesa (s alpha dílu pod každou plochou, `face_alpha`) a jeden nosník (tuhost, hmotnost
   s hlavou, maticí a podložkami, K_G na 1 N, alpha_bolt L a uzly obou ploch) do sestavovače vazeb
   (`Context.constraint_builder`).
3. `discrete.build` zkontroluje typ analýzy (jen typy s `CONSTRAINTS = True`: `static`, `modal`, `buckling`,
   `model_check`, `harmonic`, `random_vibration`, `response_spectrum`, `transient`, `explicit_dynamics`) a konflikty a vloží pole (předpona `con_`) do diskrétního modelu. Se změnou teploty:
   `con_beam_gth` (b, nc) = alpha_bolt L dT_mean pro každý šroub a případ, `con_th_dof` / `con_th_off` = posuny
   alpha_part dT_face (x - p) závislých stupňů volnosti tuhých ploch pro každý případ. Se zatížením zrychlením:
   `con_accel` (3, nc) = pole zrychlení případů (`Context.add_acceleration`, volá ho prvek `acceleration`);
   pole s časovým průběhem také v `con_accel_curve` s `con_accel_curve_case` (časové integrace).
4. `feab/analyses/static.py` (s prostorem neznámých `_space.Space`) sestaví T^T K T, vyřeší zatěžovací případy a jeden jednotkový stav na každý
   předepnutý šroub jedním řešením a spočte g = C^-1 F_V (`constraints.preload_gaps`). Pravá strana zatěžovacího
   případu má také T^T F_th tepelného přetvoření tet10, k g_th B prodloužení šroubu, -T^T K c_case posunů ploch (K c
   z dopočtu, stejné 4bodové pravidlo jako K) a M_b (a, 0, a, 0) hmot šroubu při zrychlení a. Řešení je
   u = T w + c + c_case. Napětí jsou C (eps - alpha dT). Síly nosníku používají mezeru g_th případu.
5. Případ předpětí (`preload_case`, výchozí „Bolt preload“) je poslední případ. Je to samotný stav předpětí: bez
   vnějšího zatížení a bez předepsaného posuvu.
6. Konvence (jako FEA Studio): zatěžovací případy nenesou předpětí. Stav spoje pod zatížením je součet
   případ předpětí + zatěžovací případ. Model je lineární: sevřené díly zůstávají spojené, nevzniká rozevření ani tření.
7. Výsledky v `info["bolts"]`: `preload_case`, `gaps_mm` pro každý šroub a `forces` pro každý šroub a případ:
   `F_axial` (tah > 0), `F_shear` (|V| dříku), `M_bending` (větší |M| obou konců), `M_torsion`,
   v N a N mm, samotného případu. Analytický kalkulátor `bolt_joint` může převzít `F_axial` zatěžovacího případu jako Phi F_A,
   `F_shear` jako F_Q a `M_bending` jako M_b.
8. Hmotnost a geometrická tuhost (`Bolt.discretize`, `beam_mass_and_kg`): plocha kovu A_m = (součet pi d_i^2 / 4 l_i +
   A_s l_free) / L, rotační setrvačnost I_m = A_m^2 / (4 pi), hustota `density` (výchozí ocel 7,85e-9 t/mm^3).
   Tvarové funkce jsou funkce tuhosti (smykový parametr z A_eq). K_G,b je K_G nosníku pro tah 1 N
   (bez členu krutu). Obě matice jsou uložené v globálních osách (`con_beam_m`, `con_beam_kg`). Diskrétní model starší
   verze bez nich dostane nulové bloky.
9. `feab/analyses/_space.py` (`Space`): K = T^T K T sestavení s vazbami. Hmotnost a K_G prvků tet10 se sestaví na
   vzoru všech stupňů volnosti sítě a redukují se stejnou T (řídké T^T A T). Bloky nosníků jdou na extra stupně volnosti.
   Tuhé dosedací plochy nemají vlastní hmotnost: jejich hmotnost je hmotnost sítě u ploch.
   Hlava, matice a podložky jsou tuhé hmoty v bloku hmotnosti nosníku (`fitting_pieces`, `rigid_mass`): blok 6 x 6
   strany hlavy jde na stupně volnosti (u_a, theta_a), strana matice na (u_b, theta_b). Tvary z rozměrů ISO
   v `feab.analytic.fasteners`: šestihranná hlava ISO 4014 / 4017 = šestiboký hranol s x k [4]; válcová hlava
   s vnitřním šestihranem ISO 4762 = válec dk x k minus šestihran s x 0,5 k [5]; matice ISO 4032 = šestiboký hranol
   s x m minus otvor průměru d [6]; podložka ISO 7089 = mezikruží d1 / d2 x h mezi plochou a hlavou nebo maticí [7].
   Sražení hran, dosedací osazení hlavy a zuby závitu se nemodelují (několik procent hmotnosti). Část dříku mimo
   svěrnou délku (konec za maticí, závit v otvoru) v modelu není. Podložka přidá jen hmotnost: její poddajnost není
   v delta_S (podložku, která má být ve svěrné délce, modelujte jako díl). `info["constraints"]["beams"]` dává
   `mass_t` (celkem), `shank_mass_t`, `head_mass_t`, `nut_mass_t`, `washer_mass_t` a těžiště `cg_mm`.
10. `modal`: T^T M T, pohyby tuhého tělesa v redukovaných neznámých (T r = pohyb tuhého tělesa sítě). Předpětí nemění K.
    `buckling` a `modal` s předpětím: výchozí statický případ může mít šrouby; N_b případu je z `info["bolts"]`
    statické analýzy. Nastavení `include_preload` (výchozí 1): stav spoje = případ předpětí + zatěžovací případ.
    V `buckling` je předpětí konstantní část: (K + K_G,preload + lambda K_G,load) phi = 0.
    `model_check`: všechny kontroly v redukovaných neznámých; hmotové vlastnosti a zatížení 1 g zahrnují hmotnost šroubu.
11. Analýzy odezvy (`harmonic`, `random_vibration`, `response_spectrum`): `feab/analyses/_space.py` sestaví redukované
    K, M (jako `Space` pro vlastní analýzy) a převede vlastní tvary báze zpět do redukovaných neznámých (nejmenší čtverce tuhých
    ploch). Analýza bez vlastních podpor převezme podpory své báze a její spoje, když nemá vlastní. Statická korekce
    a modální napětí používají stejnou redukovanou soustavu. Síly šroubu z tvarů a z korekce jsou B = T_b K_b u_e
    (8 složek: N, Vy, Vz, T, My a Mz u hlavy a u matice). Statický stav: vazba `base_state` -> statická analýza
    (stav předpětí + nastavení `base_case`), jinak F_V. Viz hesla v `analyses.md`.
    `transient`, `explicit_dynamics`: stejný prostor; počáteční stav u_0 = statický stav předpětí
    (`_dynamics.bolt_start`), zatížení předpětím zůstává v každém stavu. `explicit_dynamics`: soustředěná hmota je
    blokově diagonální, jeden blok 12 x 12 na šroub (jeho dvě tuhé plochy a hmota nosníku), invertovaný přesně;
    mez stability používá M_L^-1/2 K M_L^-1/2. Časové integrace odmítnou změnu teploty se šrouby.
    Příkaz `bolt_curves(analysis, bolt, case)`: uložená pole jako JSON.
12. Tepelné prodloužení: alpha_bolt = pole `alpha`, nebo alpha třídy (`fasteners.strength_class`: ocelové třídy
    11,5e-6 1/K, nerezové A2 / A4 16e-6 1/K; typické hodnoty [8, 9]). `info["bolts"]["thermal_elongation_mm"]`
    = g_th pro každý šroub a případ. Síla šroubu zatěžovacího případu se změnou teploty obsahuje tepelnou změnu.
    Případ předpětí nemá změnu teploty.
13. Zatížení zrychlením (tíhou) ve `static`: hmoty šroubu (dřík, hlava, matice, podložky) dostanou setrvačné zatížení.
    Reakce pak nesou celkovou tíhu. Reziduum rovnováhy odečte tato zatížení na přídavných neznámých.
14. Volné těleso v `modal`, jehož tvary neprojdou kontrolou rezidua, se řeší znovu s posunem x 100 (nejvýše dvakrát,
    `info["shift_retries"]`): velké hmoty na tuhých plochách dělají rozklad K + s M téměř singulární na pohybech tuhého
    tělesa a přesnost pružných tvarů klesá s posunem s (změřeno na volných šroubovaných deskách: relativní reziduum
    1,6e-5 při s = 1e-6 min K_ii / M_ii, 7e-10 při 1e-4).

### Kontroly
- Plocha hlavy a matice jsou stejný výběr nebo mají stejné těžiště: chyba.
- Uzel ve dvou tuhých tělesech nebo uzel tuhé plochy držený zároveň podporou: chyba.
- Typ analýzy bez eliminace vazeb (`fatigue`, prutové a tepelné typy): chyba.
- Dynamika: modální báze s jinými šrouby než analýza odezvy, změna teploty v časové integraci se šrouby, základní
  stav s jinými šrouby: chyba. Celková osová síla pod nulou: varování.
- Spoj mezi podporami analýzy: chyba. `add_support` nepřijme druh `bolt` a `add_connection` přijme jen druhy spojů.
- Spoj se závitem v dílu s podložkou pod maticí: chyba. Velikost hlavy, matice nebo podložky, která není v tabulkách:
  chyba (nastavte `fittings` na false).
- Předpětí (`buckling`, `modal` s předpětím), jehož výchozí stav má jiné šrouby než analýza: chyba.
- Redukovaná hmotnost nebo K_G má člen mimo vzor T^T K T: chyba (`ConstraintError`).
- Dva předepnuté šrouby s různými případy předpětí nebo případ předpětí se jménem zatěžovacího případu: chyba.
- C není symetrická nebo není negativně definitní (šroub je jediné spojení dílu): chyba.
- Kontrola rovnováhy zahrnuje síly šroubů. Případ předpětí se posuzuje na měřítku sum F_V.

### Ověření
- `tests/test_fe_bolt.py::test_the_bolt_element_is_the_exact_timoshenko_beam`: EA/L, GJ/L, průhyb konzoly s 1e-12, pohyby tuhého tělesa.
- `tests/test_fe_bolt.py::test_the_preload_by_unit_states_equals_the_dense_gap_formulation`: shoda s formulací
  se stupněm volnosti mezery z CalculiXu s 1e-10; N = F_V s 1e-10.
- `tests/test_fe_bolt.py::test_two_plates_preload_and_external_tension`: dvě spojené desky, M10 8.8, F_V = 10 kN:
  N = F_V a svěrná síla = F_V s 1e-9; při F_A = 4 kN 0 < Phi < 1 a svěrná síla F_V - (1 - Phi) F_A s 1e-9.
- `tests/test_fe_bolt.py::test_transverse_load_gives_bolt_shear_and_bending`, `test_the_worker_files_keep_the_constraints`.
- `tests/test_fe_bolt_eigen.py::test_the_bolt_beam_mass_is_the_real_shank`: posuv tuhého tělesa rho A_m L, natočení kolem
  osy rho J_m L, energie K_G natočení tuhého tělesa N L theta^2, s 1e-12.
- `tests/test_fe_bolt_eigen.py::test_modal_with_a_bolt_equals_the_dense_reduced_pencil`: dvě desky, M10: redukované K a M
  se rovnají explicitní plné T^T K T, T^T M T s 1e-12; 8 frekvencí se rovná scipy `eigh` téže úlohy s 1e-8;
  Gamma a celková hmotnost se rovnají phi^T M r, r^T M r plné redukce s 1e-8.
- `tests/test_fe_bolt_eigen.py::test_free_bolted_assembly_total_mass_and_rigid_modes`: celková hmotnost = hmotnost sítě
  + rho A_s L + hlava + matice s 1e-12, 6 tvarů tuhého tělesa.
- `tests/test_fe_bolt_connections.py::test_the_fitting_masses_are_the_iso_dimensions`: hmotnost a těžiště hlavy, matice,
  podložky a válcové hlavy proti ploše šestiúhelníku podle souřadnic vrcholů a rozměrům ISO, s 1e-12.
- `tests/test_fe_bolt_connections.py::test_the_rigid_mass_block_is_a_rigid_body`: posuv m, natočení J + m r^2.
- `tests/test_fe_bolt_connections.py::test_free_body_mass_is_mesh_shank_head_nut_and_washers`: M10 se dvěma podložkami:
  hmotnost šroubu = ruční součet, celková hmotnost modální analýzy = síť + šroub s 1e-12.
- `tests/test_fe_bolt_connections.py::test_static_gravity_carries_the_weight_of_the_bolt`: součet reakcí při 1 g a při
  bočním zrychlení = celková hmotnost se šroubem s 1e-9; rovnováha pod 1e-9.
- `tests/test_fe_bolt_connections.py::test_a_bolt_that_expands_with_its_plates_keeps_its_force`: ocelové desky a M10 8.8
  (alpha 11,5e-6), +100 K, podpory dovolují volnou roztažnost: g_th = alpha L dT s 1e-12, změna síly šroubu 1e-10 N
  (k g_th = 8,1 kN), von Mises 2e-11 MPa, rovnováha 1e-13.
- `tests/test_fe_bolt_connections.py::test_aluminium_plates_and_a_steel_bolt_change_the_preload_like_vdi_2230`: desky
  AlMg3 (alpha 23e-6), +80 K: změna síly šroubu = -(alpha_S - alpha_P) L dT / (delta_S + delta_P) podle VDI 2230
  5.4.2.3 [1] s delta_S + delta_P = -g / F_V téhož modelu, s 1e-14 (5678 N; zde delta_P / delta_S = 0,15).
  Hodnota delta_P z kužele VDI se neporovnává: desky 40 x 40 x 20 s plochou 20 x 20 nejsou geometrie VDI.
- `tests/test_fe_bolt_connections.py::test_an_old_file_with_the_bolt_among_the_supports_is_moved_to_the_connections`,
  `test_add_connection_graph_cache_key_and_the_refusals`, `test_a_bolt_put_among_the_supports_by_code_is_refused`.
- `tests/test_fe_bolt_eigen.py::test_prestress_with_and_without_the_preload`: include_preload 0 s nulovým zatěžovacím
  případem dává prostou modální analýzu bit po bitu; s předpětím se frekvence změní málo (pod 1 %), N = F_V.
- `tests/test_fe_bolt_eigen.py::test_bolted_column_buckles_like_the_bonded_one_and_the_dense_reference`: sloup
  20 x 10 x 200 ze dvou spojených dílů s příčným M8: lambda do 3 % stejného sloupu bez šroubu
  (změřeno +1,6 %, tuhé plochy), předpětí změní lambda o -0,16 %; redukované K_G zatížení a předpětí
  se rovnají plné redukci s 1e-12, lambda se rovná plné úloze s 1e-8.
- `tests/test_fe_bolt_eigen.py::test_model_check_passes_on_the_bolted_assembly`: viz `model_check`.
- `tests/test_fe_bolt_dynamics.py`: analýzy odezvy a časové integrace se šroubem (modálně = přímo, kvazistatická mez =
  statická síla šroubu, PSD náhodného kmitání = harmonický přenos, SRS = ruční kombinace, jen předpětí = klid,
  skokové zatížení se ustálí na statické síle, explicitně = implicitně); čísla v `analyses.md` (hesla `harmonic`,
  `random_vibration`, `response_spectrum`, `transient`, `explicit_dynamics`).
- `tests/test_fe_bolt_eigen.py::test_the_response_analyses_and_the_time_integrations_take_the_bolts`: pět typů sestaví
  pole vazeb; `fatigue` odmítne.
- Měření FEA Studia na stejném modelu proti CalculiXu (nosník U1, stejná síť): osová síla do 0,0011 %,
  posouvající síla a ohyb do 0,12 %. Jsou to místní poznámky, ne publikace.

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 krok 1b část 2: šrouby a svary na lineární cestě; `fea_core/joints/own.py`); ne publikace.
3. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky.
4. ISO 4014:2022 / ISO 4017:2022 Spojovací součásti - Šrouby se šestihrannou hlavou - Třídy výrobků A a B (rozměry s, k).
5. ISO 4762:2004 Šrouby s válcovou hlavou s vnitřním šestihranem (rozměry dk, k, s; hloubka šestihranu t_min = 0,5 d).
6. ISO 4032:2012 Šestihranné matice normální (typ 1) - Třídy výrobků A a B (rozměr m).
7. ISO 7089:2000 Ploché podložky - Normální řada - Třída výrobku A (rozměry d1, d2, h).
8. EN 1993-1-1:2005 Eurokód 3 - Navrhování ocelových konstrukcí - Část 1-1, 3.2.6: alpha = 12e-6 1/K pro konstrukční
   ocel (tabulka tříd FEAB používá typickou hodnotu 11,5e-6 1/K zušlechtěné oceli šroubů). (neověřeno)
9. EN 1993-1-4:2006 Eurokód 3 - Část 1-4: Korozivzdorné oceli, tabulka 2.3: alpha = 16e-6 1/K pro austenitické oceli
   1.4301 / 1.4401 (20 ... 100 °C). (neověřeno)

## bolt_assessment

### Účel
Příkaz relace `assess_bolts(analysis, cases, per_bolt, preload_meaning, pairs, **overrides)` posoudí každý šroub MKP vyřešené statické
analýzy kalkulátorem `bolt_joint` (VDI 2230 část 1, volitelně EN 1993-1-8). Prvek šroubu dává údaje šroubu.
Síť dává geometrii spoje. Výsledky MKP dávají zatížení každého stavu.

### Metoda
- Rovina spoje je rozhraní dvou po sobě jdoucích sevřených dílů podél osy šroubu. Osa e jde od bodu hlavy
  k bodu matice.
- Síla rovinou na díl na straně hlavy: F_t = F_bolt + F_int.
  F_bolt = sum (F_int,all - F_ext) přes uzly dosedací plochy hlavy (síla šroubu na plochu).
  F_int = součet uzlových sil prvků dílu na straně hlavy v uzlech rozhraní v buňce šroubu.
- Zatížení kalkulátoru: F_A = F_t . e, F_SA = F_bolt . e (rovno `F_axial` šroubu MKP),
  F_PA = F_A - F_SA, F_Q = |F_t - (F_t . e) e| (největší přes roviny), M_b = `M_bending` nosníku MKP.
- Součinitel zatížení: Phi_FE = F_SA / F_A. Kalkulátor dostane n_FE = Phi_FE / Phi_K, Phi_K podle VDI 2230 [1].
  Jeho F_SA = n_FE Phi_K F_A a F_PA jsou tedy hodnoty MKP. F_S,max = F_M,max + F_SA [1].
- Předpětí (`preload_meaning`): šroub MKP nese ve stavu předpětí F_V. Výchozí "after_settlement": F_V je nejmenší
  předpětí po ztrátě sednutím F_Z. Tedy F_M,min = F_V + F_Z a F_M,max = alpha_A F_M,min (řetězec R1 / R2 VDI 2230
  [1]). "assembly_max": F_M,max = F_V, F_M,min = F_V / alpha_A. "assembly_mean": F_V je průměr (F_M,max + F_M,min) / 2,
  tedy F_M,max = 2 alpha_A F_V / (1 + alpha_A). Přepsání `preload` / `preload_value` pravidlo nahradí. Bez předpětí
  v MKP kalkulátor použije F_M,zul.
- Informační řádek každého stavu: Phi_FE, Phi_K (n = 1), n_FE a se zadaným n také Phi_n = n Phi_K.
- Únava: bez `pairs` řádek únavy každého stavu použije rozkmit stav - nula (řádek `fatigue` kalkulátoru nebo
  `fe_fatigue`). S `pairs` = [[case_a, case_b, cycles]] (case_b "" = nula): sigma_a = |F_SA(a) - F_SA(b)| / (2 A_s)
  pro každou dvojici a Minerův součet D = sum n / N(S_D sigma_a) na Wöhlerově křivce šroubu: sigma_ASV =
  0,85 (150 / d + 45) při N_D = 2e6, sklon k = 3 nad sigma_ASV a k2 = 5 pod ní (VDI 2230 R9 [1], Haibach). Řádek
  `fatigue_pairs`: D <= 1.

### Proč tato volba
- Kalkulátor VDI potřebuje vnější osové zatížení spoje F_A. Šroub MKP dává jen podíl šroubu F_SA.
  Síla rovinou spoje dává F_A ze stejných výsledků, bez druhé analýzy.
- FEA Studio [2] používá stejné převedení (`fea_core/joints/evaluate.step_forces`, `assess.bolt_case_forces`). FEAB ho přebírá.
- S n_FE řádky kalkulátoru používají rozdělení F_A podle MKP. MKP obsahuje skutečné zavedení zatížení, tuhost dílů
  a polohu zatížení. Tabulka n ve VDI dává jen jejich odhad.
- Druhou možností je rozdělení podle VDI se zadaným n. Příkaz ho použije, když je zadáno `n`,
  `load_introduction_table` nebo `load_introduction` 'classic'. Hodnoty MKP se pak jen vypíší.
- Předpětí po sednutí (rozhodnutí vlastníka): model MKP nese předpětí, které zůstane v provozu. Ve VDI 2230 je to
  F_V = F_M - F_Z a jeho nejmenší hodnota vychází z F_M,min. Řádky kalkulátoru potřebují F_M,min (svěrná síla)
  a F_M,max (provozní napětí), proto FEAB přičte F_Z a použije alpha_A. Ostatní významy jsou pro model, jehož F_V je
  montážní síla.
- Dvojice stavů: šroub, který se střídá mezi dvěma stavy zatížení (například "provoz" a "klid"), má rozkmit mezi
  těmito dvěma stavy, ne rozkmit každého stavu proti nule. Výsledky MKP jsou lineární, proto rozdíl dvou stavů je změna
  síly šroubu mezi nimi.

### Vnitřní postup
1. Příkaz analýzu vyřeší, když je to potřeba. Znovu sestaví diskrétní model (zatížení F_ext stavů).
2. Údaje šroubu z prvku: d, stoupání, třída, typ hlavy, spojení, dřík, předpětí F_V.
3. Sevřené vrstvy: 4 přímky rovnoběžné s osou ve středním poloměru uzlů plochy hlavy (střed mezikruží
   u plochy s otvorem). 200 vzorků na přímku, díl každého vzorku podle polohy bodu v rohových čtyřstěnech,
   hranice půlením na 1e-9 L. Všechny přímky musí protnout stejné díly. Tloušťka = průměr přímek. E a alpha jsou
   z materiálu dílu. Spoj se závitem v dílu: poslední díl je díl se závitem (E_M), ne vrstva.
4. d_W a d_h: když žádný uzel dosedací plochy není blíž ose než 0,4 d, plocha je mezikruží:
   d_h = 2 r_min, d_W = sqrt(4 A / pi + d_h^2). Jinak tabulky ISO kalkulátoru (původ hodnoty to uvádí).
5. Buňka šroubu: uzly rozhraní dvojice dílů patří nejbližší ose šroubu, která tuto dvojici protíná. Uzel ve
   stejné vzdálenosti od k os se počítá 1/k do každé buňky (stejné buňky jako `bolt_clamp`).
6. Každý stav se posuzuje sám. Zatěžovací stavy jsou změna pod zatížením. Stav spoje je stav předpětí
   + zatěžovací stav. Ve stavu předpětí F_A = 0 a F_SA = F_axial - F_V = 0.
7. |F_A| <= 1e-6 x měřítko (měřítko = max(F_V, |F_axial|, sum |F_bolt|, 1 N)) je F_A = 0. Když potom
   |F_SA| > 1e-4 x měřítko (teplota, ohyb, páčení), řádky `fe_working_stress`, `fe_fatigue` (cykly zapnuto / vypnuto,
   F_SA / (2 A_s)) a `fe_clamp_force` (F_Kerf + F_PA + F_Z <= F_M,min) použijí hodnoty MKP a počítají se.
8. Bez roviny spoje (jen s přepsáním `layers`): F_A není známa. Kalkulátor dostane F_A = 0. Řádky `clamp_force`
   a `slip` jsou informativní. Řádky `fe_working_stress` a `fe_fatigue` se počítají.
9. n_FE mimo 0 ... 1 se použije tak, jak je, s varováním.
10. Předpětí: vstup kalkulátoru se načte jednou pro F_Z (nezávisí na předpětí). Potom `preload_value` = F_M,max
    podle pravidla a vstup se načte znovu. Výsledek má pro každý šroub `preload` (význam, F_V, F_Z, alpha_A, F_M,max,
    F_M,min, pravidlo) a nahoře `preload_meaning`, `preload_rule`.
11. Dvojice: po stavech, pro každý šroub. F_SA stavu = hodnota MKP (se zadaným n: hodnota kalkulátoru n Phi_K F_A).
    Výstup `fatigue_pairs`: pro každou dvojici dF_SA, sigma_a, S_D sigma_a, N a n / N; D a řádek. Využití šroubu je
    největší ze stavů a z řádku `fatigue_pairs`. Tabulka šroub x stav dostane řádek "fatigue pairs".
12. Výstup: pro každý šroub vstup, původ každé hodnoty, geometrie (úseky, roviny, plochy); pro každý stav hodnoty MKP,
    výsledek kalkulátoru (řádky, využití, varování, vlastní kontroly) a F_S,max = F_M,max + F_SA; tabulka šroub x stav
    s rozhodujícím řádkem.
13. Přepsání: libovolné pole `bolt_joint` kromě F_A, F_Q a M_b. `per_bolt` = {název šroubu: pole}.

### Kontroly
- Analýza, která není statická, bez výsledků šroubů MKP, neznámý stav, neznámý šroub v `per_bolt`, neznámé pole
  nebo F_A, F_Q, M_b v přepsáních: chyba.
- Přímky podél osy, které protnou různé díly, nebo žádný díl podél osy: chyba, která žádá přepsání `layers`.
- Vlastní kontroly navíc ke kontrolám kalkulátoru: F_bolt . e = F_axial MKP (1e-6 x měřítko); F_A stavu předpětí
  rovinou = 0 (1e-6 x měřítko); provozní napětí kalkulátoru = cesta MKP (1e-9); F_M,min kalkulátoru = pravidlo
  předpětí (1e-9 x F_M,max).
- Neznámý `preload_meaning`; dvojice, která není [case_a, case_b, cycles], se stavem, který je neznámý nebo se
  neposuzuje, bez case_a nebo s počtem cyklů <= 0: chyba.
- Varování: součet vrstev se liší od svěrné délky MKP o více než 1 %; mezera podél osy; šroub MKP bez předpětí;
  `preload` / `preload_value` zadané jako přepsání (předpětí MKP se pak pro F_M nepoužije).
- Řádek únavy dvojic se počítá jen pro ocelové šrouby ISO 898-1 (sigma_ASV). Používá mez sigma_ASV závitu válcovaného
  před tepelným zpracováním také pro `rolled` "after" a jen osovou sílu (bez ohybu, jako řádek únavy VDI).

### Ověření
- `tests/test_bolt_assessment.py`: dvě slepené ocelové desky 40 x 40 x 10, M10 8.8, F_V = 10 kN, F_A = 4 kN,
  F_Q = 500 N na horní ploše. F_A rovinou = 4 kN a F_Q = 500 N na 1e-9; F_SA, F_PA kalkulátoru = hodnoty MKP na 1e-9;
  F_S,max = F_M,max + F_SA(MKP) na 1e-12; provozní napětí se rovná ručnímu výpočtu VDI 2230 R8 na 1e-12.
  Změřeno: Phi_FE = 0,0102, Phi_K = 0,176, n_FE = 0,058 (zatížení působí na celou horní plochu, daleko od šroubu).
- Předpětí po sednutí: F_Z = 3213 N, F_M,min = F_V + F_Z = 13 213 N, F_M,max = 1,6 F_M,min = 21 142 N (na 1e-12).
  "assembly_max" dá F_M,max = F_V; "assembly_mean" dá (F_M,max + F_M,min) / 2 = F_V; `alpha_A` = 1,4 změní jen
  F_M,max; zadané `preload_value` zůstane.
- Stav předpětí: F_axial = F_V, F_A = 0, F_S,max = F_M,max. Zadané n dává rozdělení VDI F_SA = n Phi_K F_A.
- Dvojice (Tension - nula, 1e5 cyklů; Tension - stav předpětí, 3e6 cyklů; S_D = 40, aby rozkmit dosáhl křivky):
  D = ruční součet n / (N_D (sigma_ASV / S_D sigma_a)^5) na 1e-12 (změřeno D = 0,0025); neznámé stavy a počet cyklů
  <= 0 se odmítnou.
- Teplotní stav (alpha šroubu 2,4e-5 1/K, ocelové desky, +50 K): F_A = 0, síla šroubu klesne, F_PA = -F_SA na 1e-9,
  řádek `fe_clamp_force` se počítá.
- Chybová hlášení pro chybné vstupy; příkaz je v `Session.commands()` (nástroj MCP).

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Součinitel zatížení Phi_n = n Phi_K, F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A, F_S,max; R1 / R2 (F_M,min = F_Kerf + F_PA + F_Z + dF_Vth, F_M,max = alpha_A F_M,min), R9 (sigma_ASV, Wöhlerova křivka šroubu).
2. FEA Studio (místní referenční implementace): `fea_core/joints/evaluate.py` (`step_forces`), `fea_core/joints/assess.py` (`bolt_case_forces`, `case_forces`); ne publikace.

## bolt_clamp

### Účel
Svěrná síla F_K šroubového spoje v MKP: tlaková normálová síla, kterou sevřené díly přenášejí rovinou spoje u šroubu.
FEAB ji dává ve statické analýze a jako dynamickou odezvu (harmonická, náhodné kmitání, spektrum odezvy, přechodový
děj, explicitní dynamika). Kontroluje oddělení (F_K pod nulou) a potřebnou svěrnou sílu (těsnost, prokluz). Dává také
ukazatel rozevření spojeného styku.

### Metoda
- Rovina spoje: styk dvou po sobě jdoucích sevřených dílů podél osy šroubu. FEAB najde díly stejnými přímkami
  rovnoběžnými s osou jako `bolt_assessment`.
- Buňka šroubu: uzly styku této dvojice dílů, které jsou nejblíže ose tohoto šroubu (soutěží jen šrouby, které
  procházejí stejnou dvojicí dílů). Uzel ve stejné vzdálenosti od k os se počítá 1/k do každé buňky. Jeden šroub
  dostane celý styk dvojice.
- Svěrná síla: F_K = -e . sum s_i (K_u u)_i přes uzly buňky i. K_u u jsou uzlové síly prvků dílu na straně hlavy
  („horní“): síla dílu na straně matice na něj. e je osa od hlavy k matici, s_i podíl uzlu. F_K > 0 je tlak. Část
  kolmá na e je smyk ve styku F_Q,int.
- Rovnováha dílu na straně hlavy: N = F_A + F_K (N = osová síla šroubu). Proto F_A = dN - dF_K je osové provozní
  zatížení případu rovinou spoje a Phi_FE = dN / F_A.
- Odhad zbytkové svěrné síly podle VDI 2230: F_K,VDI = F_V - (1 - Phi) F_A [1] s Phi = Phi_FE a také se zadaným Phi
  (pole šroubu `clamp_phi`, například Phi_n z `bolt_joint`). Výsledek dává obě hodnoty a rozdíl proti hodnotě z MKP.
- Potřebná svěrná síla: F_K,req = max(`clamp_min`, `slip_F_Q` / (`mu_T` `q_F`)) [1] (F_KQ = F_Q / (q_F mu_T)).
- Ukazatel rozevření (statika): sigma_nn = n . S n uzlových napětí na stykových plochách buňky (n = vnější normála
  dílu na straně hlavy), integrace 6bodovým pravidlem plochy tri6: plocha se sigma_nn > 0 a tahová síla
  int max(sigma_nn, 0) dA.
- Dynamika: F_K = w . u je lineární v posuvech, w = K_u z a z = -e s_i v uzlech buňky. Je to 9. složka `F_clamp`
  vnitřních sil šroubu a skládá se jako ony: komplexní amplituda harmonické, PSD a RMS náhodného kmitání, kombinovaná
  špička SRS, celková historie přechodového děje.
- Kontrola oddělení: F_K,static - k x amplituda >= F_K,req. k = `k_peak` (výchozí 1) pro harmonickou (největší
  amplituda) a spektrum odezvy (špička), k = `k_random` (výchozí 3) pro náhodné kmitání (RMS = 1 sigma). Přechodový
  děj kontroluje minimum celkové historie. F_K,static je z připojené statické analýzy (`base_state`: případ předpětí +
  `base_case`), nebo je to F_V.

### Proč tato volba
- Šroubový spoj konstrukce družice musí při zatížení startem zůstat sevřený. VDI 2230 dává zbytkovou svěrnou sílu z F_V,
  F_A a Phi [1]. Model MKP dává F_A a jeho rozdělení bez druhého modelu.
- Uzlové síly prvků na straně hlavy dávají přenášenou sílu přesně (je to rovnováha modelu MKP). Integrál uzlových
  napětí ne: napětí jsou průměry přes prvky v uzlu (změřeno 1,5 ... 2,4 % od přesné síly). Integrál napětí slouží jen
  pro ukazatel rozevření.
- Buňka podle nejbližší osy je buňka `bolt_assessment` (postup FEA Studio [2]); oba příkazy dávají stejnou sílu
  rovinou. Rovnoměrné rozdělení hraničních uzlů dává dvěma stejným šroubům stejné buňky.
- Lineární funkcionál u zachovává dynamický aparát: stejné modální skládání, statickou korekci a kombinaci tvarů jako
  ostatní vnitřní síly šroubu. Nové řešení soustavy není třeba.
- k je nastavení šroubu: kontrola 3 sigma u náhodného kmitání je obvyklá volba v analýzách pro start, projekt může
  žádat jinou úroveň.

### Vnitřní postup
1. Diskretizace (`feab/discrete`, typ static a typy odezvy a časové integrace): pro každý šroub roviny spoje podél osy
   (`bolt_assessment.clamped_parts`), uzly buňky a jejich podíly, horní prvky, které se dotýkají uzlů buňky, a stykové
   plochy (plochy horních prvků se třemi rohy na styku a se stejnými rohy v dolním prvku, orientované ven z horního
   dílu, těžiště v buňce). Pole `clamp_*` diskrétního modelu; `info.constraints.clamp.interfaces` = pro každou rovinu:
   díly, poloha s, uzly, plochy, plocha, `dynamic` (rovina nejblíže hlavě).
2. Statika (`static`): výslednice každé roviny z vnitřních sil horních prvků pro každý případ (včetně
   teplotního přetvoření). `forces[bolt][case].F_clamp` = F_K samotného případu (dynamická rovina).
   `info.bolts.clamp[bolt]` = F_K,req a pro každou rovinu a stav (případ předpětí + zatěžovací případ): F_K, F_K_case,
   F_Q_interface, F_axial_state, F_A, Phi_FE, F_K_VDI, F_K_FE_minus_VDI, odhad se zadaným Phi, ukazatel rozevření
   a rezerva F_K - F_K,req; pro každou rovinu `preload_F_K` a `preload_F_A`.
3. Dynamika (`_space.Space.clamp_weights`): w = K_u z horních prvků pro každý šroub (řídce, stupně volnosti sítě),
   potom W_red = w T na redukovaných neznámých. `bolt_components` přidá W_red X (a w c pro celkové hodnoty časových
   integrací).
4. Špičky (`bolt_dynamics.peaks`): harmonická `F_clamp_amplitude`, `F_clamp_at_Hz`; náhodné kmitání `F_clamp_rms`,
   `F_clamp_3sigma`, `F_clamp_k_sigma`; spektrum `F_clamp_peak`; vše s `static_F_clamp`, `k`, `F_clamp_min`,
   `F_clamp_max`, `F_K_req`, `clamp_margin`. Přechodový děj: `F_clamp_min`, jeho čas, `F_clamp_max`, `F_clamp_start`,
   `F_clamp_final`.
5. Výstup: shrnutí statiky (`info.bolts.clamp`), shrnutí analýz odezvy a časové integrace (`bolts`), příkaz
   `bolt_curves` (složka `F_clamp`).

### Kontroly
- F_K < 0 ve statickém stavu, nebo F_K,static - k x amplituda < 0: varování „spoj se oddělí“. Spojený styk drží díly
  u sebe, proto tam lineární výsledky neplatí.
- 0 <= F_K < F_K,req: varování s potřebnou hodnotou („prokluz“, když rozhoduje požadavek na prokluz).
- Rozevření: tahová síla v buňce nad 1 % tlakové síly: varování s podílem plochy. Spojený styk se nemůže rozevřít;
  skutečný spoj se tam rozevře. Ve stavu předpětí je to obvykle mimo tlakový kužel a spojené díly jsou pak tužší
  než skutečný spoj (Phi_FE je příliš malé).
- Žádná rovina spoje (přímky podél osy protínají různé díly, nebo jen jeden díl): šroub nemá svěrnou sílu, varování
  v `info.constraints.clamp.warnings`; `F_clamp` = 0 a ve špičkách nejsou položky svěrné síly.
- `slip_F_Q` bez `mu_T` > 0: chyba prvku šroubu.

### Ověření
`tests/test_fe_bolt_clamp.py`, dvě spojené ocelové desky 40 x 40 x 10 z `test_fe_bolt.py`, M10 8.8, F_V = 10 kN:
- Statika, F_A = 4 kN na horní ploše: F_K případu = vnitřní síla prvků P1 na styku (nezávislá reference) na 1e-16;
  samotné předpětí F_K = F_V na 1e-14; N = F_A + F_K na 1e-12; F_A rovinou = 4000 N na 1e-9; Phi_FE = 0,0102;
  F_K = 6040,9 N = F_V - (1 - Phi_FE) F_A (rozdíl 1e-10 N). Integrál sigma_nn: 2,4 % od F_K (předpětí 1,5 %). Tah na
  41 % plochy styku (samotné předpětí 18 %).
- Požadavky: `clamp_min` = 7 kN dá zápornou rezervu a varování; prokluz 1 kN / 0,1 dá F_K,req = 10 kN; F_A = 2 MN dá
  F_K < 0 a varování o oddělení.
- Dva šrouby na jednom styku: součet svěrných sil předpětí = 2 F_V na 1e-9, každá F_V na 1,6e-4 (síť kvádru není
  zrcadlově souměrná), buňky pokryjí plochu styku.
- Linearita: `Space.bolt_components` přímého statického řešení = statická F_clamp na 1e-8.
- Harmonická při 0,5 Hz (f1 = 20,7 kHz): |F_clamp| = |statická F_clamp| případu „Pull“ 1 kN (989,6 N) na 1e-10, „Side“
  500 N (0,14 N) na 1e-8.
- Náhodné kmitání: F_clamp_rms = sqrt(int PSD df) pole PSD (147,0 N) na 1e-12; F_clamp_k_sigma = 3 RMS.
- Spektrum odezvy: F_clamp_peak = kombinovaná hodnota pole; k_peak = 2 a clamp_min = F_V dají varování o potřebné
  svěrné síle.
- Přechodový děj: jen předpětí, F_clamp = F_V v každém kroku na 8e-15; tlumený skokový zatěžovací případ se ustálí na
  F_V + statická F_clamp na 1,4e-7.

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Zbytková svěrná síla F_KR = F_V - F_PA s F_PA = (1 - Phi_n) F_A; nejmenší svěrná síla proti prokluzu F_KQ = F_Q,max / (q_F mu_T,min). Čísla rovnic a kroků nejsou ověřena. (neověřeno)
2. FEA Studio (místní referenční implementace): `fea_core/joints/evaluate.py` (`step_forces`: síla rovinou spoje, buňka šroubu podle nejbližší osy); není to publikace.
3. NASA-STD-5020B (2021) Requirements for Threaded Fastening Systems in Spaceflight Hardware: oddělení (rozevření) předepjatých spojů při mezních zatíženích jako návrhová kontrola. (neověřeno)

## bolt_ecss

### Účel
Rezervy bezpečnosti šroubových spojů kosmického prostředku ve tvaru ECSS-E-HB-32-23: rozevření sevřených dílů,
mez kluzu a pevnosti šroubu a prokluz, pro každý FE šroub a zatěžovací stav (příkaz relace `bolt_margins`).

### Metoda
- Síly v každém stavu z rozdělení MKP podle [bolt_assessment](#bolt_assessment): F_SA (přírůstek síly ve šroubu),
  F_PA = F_A - F_SA (odlehčení sevřených dílů), F_Q (příčná síla přes rovinu spoje), M_b (ohyb šroubu).
- Předpětí: předpětí MKP F_V je jmenovité; F_V,max = (1 + Gamma) F_V, F_V,min = (1 - Gamma) F_V - F_Z - dF_th (Gamma
  rozptyl metody utahování, F_Z ztráta sednutím podle VDI 2230, pokud není zadaná, dF_th teplotní ztráta).
- Kd = KM KP KQ. MoS_sep = F_V,min / (FOS_sep Kd F_PA) - 1 (F_PA > 0); MoS_y = 1 / sqrt((sigma / Rp0,2)^2 + 3 (tau / Rp0,2)^2) - 1,
  sigma = (F_V,max + FOSY Kd F_SA+) / A_s + FOSY Kd |M_b| / W_s, tau = FOSY Kd F_Q / A_s; MoS_u stejně s Rm a FOSU;
  W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi); MoS_slip = mu q_F (F_V,min - Kd F_PA+) / (FOS_slip Kd F_Q) - 1 (mu > 0).
  Předpětí se součiniteli nenásobí (není to vnější zatížení).
- tau = 0 jen tehdy, když F_Q přenese tření (zadané mu a MoS_slip >= 0). Bez součinitele tření, nebo když spoj proklouzne,
  nese celou F_Q šroub (`F_Q_carried_by`), závit ve střižné rovině.

### Proč tato volba
- Lineární MKP dá rozdělení sil ve spoji (součinitel zatížení Phi z tuhosti skutečných dílů); rezervy příručky pak
  potřebují jen rozsah předpětí a součinitele, což jsou data projektu (vstupy).
- Samotné rozevření (nelineární otevření) modeluje `nonlinear_static` s kontaktem a předepnutými šrouby
  ([analýzy: nonlinear_static](analyses.md#nonlinear_static)); tato rezerva je návrhová kontrola lineárního výpočtu.

### Vnitřní postup
- `feab/post/bolt_ecss.py` (numerika), příkaz relace `bolt_margins` spustí `bolt_assessment.assess` pro síly a vezme d,
  třídu a A_s každého šroubu z jeho nosníku (`info["constraints"]["beams"]`), Rp0,2 a Rm podle ISO 898-1 / 3506-1.
- Síly pod 1e-6 F_V se počítají jako nula (zaokrouhlení stavu předpětí).
- Výchozí hodnoty (nahradit hodnotami projektu): rozptyl 0,25, FOSY 1,1, FOSU 1,25, FOS_sep 1,2, FOS_slip 1,1.

### Kontroly
- Šroub bez předpětí, F_V,min <= 0, součinitel menší než 1, rozptyl mimo 0 ... 1: `CommandError`.

### Ověření
- `tests/test_bolt_assessment.py::test_ecss_bolt_margins_by_hand`: dvě desky s M10 8.8, F_V 10 kN, F_A 4 kN, F_Q 500 N:
  čtyři rezervy ručně ze sil MKP na 1e-12; stav předpětí nemá rezervu rozevření ani prokluzu.
- `test_a_bolt_without_friction_carries_the_transverse_force`: M8 8.8 s 20 kN příčně: bez tření záporná rezerva.

### Zdroje
1. ECSS-E-HB-32-23A: Space engineering - Threaded fasteners handbook. ESA-ESTEC, 2010. (neověřeno)
2. VDI 2230 Part 1: Systematic calculation of highly stressed bolted joints. VDI, 2015 (ztráta sednutím F_Z).
3. NASA-STD-5020B: Requirements for threaded fastening systems in spaceflight hardware. NASA, 2021. (neověřeno)

## tied

### Účel
Slepení dvou dílů sítěných zvlášť, jejichž sítě na rozhraní nesouhlasí (spoj `tied`): jednotka na panelu, vložka
v sendviči, konzola na rámu, díly sítěné jednotlivě. Obdoba lepení v Nastranu (BSURF / BGSET) a *TIE v Abaqusu.

### Metoda
Každý uzel podřízených ploch se promítne na hlavní plochy tri6 (`feab/kernel/surface.py`: nejbližší bod Gaussovou-Newtonovou
metodou na zakřivené ploše); do vyhledávací vzdálenosti `tolerance` (0 = polovina střední délky hrany hlavní plochy)
jeho posuv sleduje hlavní plochu v tom místě: u_s = součet N_i(r, s) u_i, jedna vazbová rovnice na složku, eliminovaná
jako tuhé plochy (u = T w + c, `feab/kernel/constraints.py`). Mezera do tolerance se přemostí tuze (bez počátečního
napětí); uzly obou ploch se přeskočí (už jsou spojené), stejně jako stupně volnosti podřízené strany držené podporou nebo
svázané jiným prvkem (poznámka ve varováních).

### Proč tato volba
- Rovnice uzel-plocha nepotřebují nové neznámé a K zůstává symetrická pozitivně definitní (stejná eliminace jako u
  tuhých ploch a FE šroubů); bere je každá pevnostní analýza s vazbovými rovnicemi a deck CalculiX analýzy
  nonlinear_static je zapíše jako *EQUATION.
- Vazba drží lineární pole posuvů přesně, ale přenos sil není variačně konzistentní (není to metoda mortar), takže na
  nesouhlasných sítích projde test patch jen v limitě: chyba tuhosti tyče v tahu klesá jako 1 / n se sítí, porucha
  napětí zůstává v uzlech rozhraní (změřeno níže). Vazba mortar s plochami tri6 by potřebovala duální tvarové funkce
  (integrály rohových funkcí tri6 jsou nulové); není provedeno.
- Jemnější síť patří na podřízenou stranu: hrubá hlavní plocha pak nese jemnou (chyba je asi 4x menší než opačně).

### Vnitřní postup
- `feab_plugins/tied.py`; varování o přeskočených uzlech přes `Context.note`.
- Hlavní uzel, který je sám svázaný (řetěz vazeb), eliminace odmítne (závislý hlavní uzel).

### Kontroly
- Dvakrát stejný výběr: `SchemaError`; žádný podřízený uzel do tolerance nebo všechny podřízené uzly sdílené s hlavní
  plochou: `DiscretizationError`.

### Ověření
- `tests/test_tied.py::test_matching_meshes_tied_are_exact`: souhlasné sítě svázané, rovnoměrné napětí na 1e-9.
- `test_non_matching_interface_converges_and_stays_local`: rozhraní 2 x 2 proti 3 x 3 prvkům, zjemňované spolu: chyba
  tuhosti tyče 0,24 %, 0,12 %, 0,08 %; s hrubou podřízenou stranou asi 4x větší; napětí 2,5 mm od rozhraní rovnoměrné na
  1,5 % (přímo na rozhraní +-10 %).
- `test_glued_cantilever_bends_like_one_piece`: průhyb konce a první vlastní frekvence do 2 % od konzoly z jednoho kusu.
- `test_far_nodes_are_not_tied_and_refusals`: mezera 4 mm za vyhledávací vzdáleností odmítnuta, s větší přemostěna.
- `test_tied_interface_in_calculix_equals_the_own_static`: stejný model v decku CalculiX (*EQUATION) na 2e-6.

### Zdroje
1. MSC Nastran Quick Reference Guide: BSURF, BGSET, BCTABLE (lepený kontakt). (neověřeno)
2. T. A. Laursen: Computational Contact and Impact Mechanics. Springer, 2002 (vazba uzel-segment a mortar, test patch).
3. B. I. Wohlmuth: A mortar finite element method using dual spaces for the Lagrange multiplier. SIAM J. Numer. Anal. 38
   (2000) 989-1012.

## weld

### Účel
Svar MKP dá napětí v účinném průřezu svaru v objemovém modelu. Svar je čára s účinnou výškou a. Není to těleso svaru
a nemá vlastní síť. Příkaz relace `assess_welds(analysis, cases, pairs)` posoudí každý svar vyřešené statické analýzy po
úsecích: liniové síly, napětí v účinném průřezu, kontroly EN 1993-1-8 a volitelně únavu.

### Metoda
- Svařené díly jsou A (připojený díl, například stojina) a B (základní díl, například pásnice). Mají konformní síť:
  sdílejí uzly své styčné plochy.
- Otevřený kořen svaru (`open_root`, výchozí true): styk zůstane spojený jen v pásu podél každé čáry svaru. Šířka
  pásu je `width`, jinak rameno z = sqrt 2 a koutového svaru. Tupý svar bez `width` spojí celý styk. Ostatní uzly
  styku dostanou kopie pro prvky dílu A, takže je A a B nesdílejí. Zatížení tedy jde z A do B jen přes pásy svarů.
- Pravidlo pásu (`weld_assessment.ROOT_RULE`): stěna styku je spojená, když je její těžiště do šířky pásu od čáry
  svaru dvojice dílů (zaoblené konce), nebo když strana stěny leží na čáře. Uzly spojených stěn zůstanou sdílené, také
  uzly na okraji pásu (čára kořene). Všechny ostatní uzly styku dostanou kopii: také uzly na obvodu styku a za konci
  pásů. Uzel, který používá také třetí díl, si spojení ponechá (bez kopie).
- Spojený kořen (`open_root` false): styk zůstane spojený po celé ploše (model před otevřeným kořenem).
- Kontakt v kořeni (`root_contact`, výchozí true; jen v analýze CalculiX `nonlinear_static`): otevřený kořen dostane
  penaltový kontaktní pár plocha-plocha, stejný jako spojení `contact` (tlak p = K x přesah, K = `root_stiffness`,
  0 = 10 x nejmenší E na mm; Coulombovo tření `root_mu`, 0 = bez tření). Podřízená plocha (slave) = stěny prvků A na
  otevřeném kořeni (kopie), řídicí (master) = stěny B pod nimi. Jeden pár na dvojici dílů (jméno `Root A - B`). Stěny
  otevřeného kořene tak v tlaku nemohou projít jedna druhou a v tahu se volně otevřou. Lineární analýzy (static,
  modal, fatigue, ...) kontakt nemají: tam stěny otevřeného kořene mohou projít jedna druhou a celý tlak nesou pásy.
  `root_contact` false ponechá toto chování i v `nonlinear_static`.
- Spojení `contact` s `parts` (A, B) otevře plochu styku stejnou kopií uzlů, pro prvky dílu B
  ([analýzy: nonlinear_static](analyses.md#nonlinear_static)). Svar a kontakt na stejné dvojici dílů jsou odmítnuty.
- Čára svaru leží na okraji styčné plochy. Zadá se jako lomená čára (`lines`), nebo jako společná hrana dvou výběrů
  ploch (`edges`, například boční plocha stojiny a horní plocha pásnice).
- Buňka svaru: každý uzel styku patří k nejbližší čáře svaru ze všech svarů téže dvojice dílů. Když jsou dvě čáry
  stejně daleko, sdílejí uzel rovným dílem. S otevřeným kořenem je styk jen pásy. Se spojeným kořenem volba `width`
  ponechá jen uzly do této vzdálenosti od čáry.
- Síla svaru: vnitřní uzlové síly prvků dílu A v uzlech buňky (síla B na A), sečtené po úsecích čáry (`segments`,
  výchozí 10 na čáru). Je to metoda posouzení šroubů (položka `bolt_assessment`) a FEA Studia [3].
- Osy svaru v úseku: e podél čáry, n = normála styku z A do B, o = směr v rovině styku, kolmo k čáře, od vnitřku styku
  k čáře (strana koutového svaru). Liniové síly: f_n = F . n / L_s, f_o = F . o / L_s, f_l = F . e / L_s [N/mm].
- Koutový svar (stejná ramena, účinný průřez pod 45 st.): sigma_perp = (f_n + f_o) / (sqrt 2 a), tau_perp =
  (f_n - f_o) / (sqrt 2 a), tau_par = f_l / a. Je to `feab.analytic.welds.throat` s x = n a svarem na straně o.
  Oboustranný koutový svar jsou dvě čáry (na každé straně jedna).
- Tupý svar (plný průvar, a = tloušťka spoje): sigma_perp = f_n / a, tau_perp = f_o / a, tau_par = f_l / a.
- Kontroly v úseku: koutový svar: sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) a
  sigma_perp <= 0,9 f_u / gamma_M2 (EN 1993-1-8 4.5.3.2 [1], beta_w z tabulky 4.1). Tupý svar: totéž srovnávací napětí
  <= f_y / gamma_M0 (4.7.1: únosnost slabšího dílu). f_u a f_y: pole `fu` a `fy`, jinak nižší Rm a Re obou dílů.
  Slabší přídavný materiál (`filler`) sníží f_u (4.2).
- Únava (pole `fatigue`): napětí každého posuzovaného stavu jsou rozkmit. Delta sigma_w = sqrt(sigma_perp^2 +
  tau_perp^2), Delta tau_w = |tau_par|, násobené podíly spektra. Minerův součet D_sigma + D_tau na křivkách FAT
  EN 1993-1-9 nebo IIW [2], nebo kontrola IIW pro konstantní amplitudu podle rov. (4.2). Jsou to funkce kalkulátoru
  `weld` (`feab.analytic.welds`).
- Únava z dvojic stavů (`fatigue.pairs`, nebo argument `pairs` příkazu `assess_welds`, který je nahradí):
  [[case_a, case_b, cycles]], case_b "" = nula. V každém úseku a dvojici je rozkmit rozdíl napětí v účinném průřezu
  (d sigma_perp, d tau_perp, d tau_par) obou stavů. Potom stejný Minerův součet přes dvojice (konstantní amplituda IIW:
  jedna dvojice, rov. (4.2)). Bez dvojic je každý stav rozkmit stav - nula (spektrum).
- Strukturní napětí v horkém místě na patě svaru (`fatigue.hot_spot`, jen koutové svary), IIW typ "a" [4, 5]:
  - pata: bod čáry svaru v úseku posunutý o rameno z (výchozí sqrt 2 a, stejná ramena) po povrchu plechu, kolmo
    k čáře. Na dílu B: ve směru o (povrch B pokračuje rovinou styku). Na dílu A: ve směru -n (volná plocha A u svaru
    je předpokládaná kolmá ke styku: T-spoje a křížové spoje);
  - tloušťka plechu t: paprsek z paty do dílu (na B ve směru n, na A ve směru -o) na druhou stranu dílu, nebo zadaná
    hodnota (`t_base`, `t_attached`);
  - referenční body na povrchu ve směru u od svaru: 0,4 t a 1,0 t (jemné), nebo 0,5 t a 1,5 t (hrubé). `points`
    "auto" použije jemné body, když střední hrana prvku h v bodech je <= 0,6 t;
  - povrchové napětí s = u . sigma . u. sigma = uzlová napětí jen tohoto dílu (průměr přes jeho vlastní prvky, ne přes
    styk), interpolovaná tvarovými funkcemi tet10 v bodě (poloha bodu s Newtonovým krokem na kvadratickém zobrazení);
  - sigma_hs = 1,67 s(0,4 t) - 0,67 s(1,0 t), nebo 1,5 s(0,5 t) - 0,5 s(1,5 t) (`feab.analytic.welds.hot_spot`);
  - FAT 90 (nosný koutový svar) nebo FAT 100 (nenosný), nebo zadané `fat`, násobené opravou na tloušťku (25 / t)^n pro
    t > 25 mm, n = 0,3 (IIW) nebo 0,2 (EN 1993-1-9), nebo zadané `thickness_exponent`;
  - poškození v každém úseku a plechu na křivce normálového napětí (m = 3) zvolené normy, řádek `hot_spot_fatigue`
    (spektrum) nebo část paty v součtu dvojic.

### Proč tato volba
- Rozhodnutí vlastníka: svar je hrana s účinnou výškou a, ne těleso svaru. Těleso svaru potřebuje objem svaru v modelu
  CAD a jeho jemnou síť.
- Rozhodnutí vlastníka (29. 11. 2026): výchozí šířka pásu koutového svaru je rameno z = sqrt 2 a. Užší pás
  se zadá v `width`.
- Síla přes všechny svary dvojice dílů je přesná (statika dílu A). Spojené pásy dají tuto sílu bez kontaktní analýzy
  a bez nové sítě: kopie uzlů vzniknou v diskrétním modelu, takže síť Gmsh a její mezipaměť zůstanou platné.
- Otevřený kořen: FEA Studio [3] zjistilo, že čára sdílených uzlů mimo svar (čára kořene) nese zatížení kolem svaru
  (11,9 kN místo 20 kN přes svar). Proto pravidlo pásu zkopíruje každý uzel styku, který neleží na spojené stěně. Uzly
  na okraji pásu patří spojeným stěnám: jsou částí buňky svaru, ne cestou kolem něj.
- Vnitřní uzlové síly jsou přesné pro prvky jednoho dílu (`kernel.recovery`, stejné pravidlo jako K). Nepotřebují
  napětí v uzlech.
- Omezení: pás je model svaru, ne těleso svaru. Tuhost profilu svaru není v modelu a pás leží uvnitř styku (skutečný
  koutový svar je vedle něj). Když se pásy dvou čar úzkého dílu překrývají (tloušťka stojiny <= 2 z), celý styk zůstane
  spojený. Výsledek má klíč `limitation`.
- Omezení: v lineární analýze otevřený styk nepřenáší tlak (žádná kontaktní analýza), stěny kořene mohou projít jedna
  druhou. Při tlaku je to pro svar na bezpečné straně. Kontakt v kořeni v `nonlinear_static` používá kontaktní pár
  spojení `contact` (žádný nový mechanismus): zápis vstupu, zákon penalty a tření a kontaktní pole výsledků jsou stejné.
- Kontakt v kořeni: čára kořene (okraj pásu) je řada uzlů obou ploch, slave a master ji sdílejí. Kontaktní síla tam
  působí na tentýž uzel z obou stran a vyruší se, CalculiX ji ale započítá do síly páru CF. CF je proto o něco větší
  než síla přes otevřený kořen (1,7 % na hrubé síti ověření).
- Liniová síla f_o v rovině styku při tahu T-spoje není účinek spojeného středu styku. Zůstane s otevřeným kořenem
  i s nu = 0 (viz Ověření): je to vzájemné působení pásu a pásnice v rovině styku.
- Napětí v horkém místě: strukturní metoda IIW je standardní metoda pro patu koutového svaru ve skořepinovém nebo
  objemovém modelu [4, 5]. Potřebuje jen povrchová napětí plechu, proto funguje bez tělesa svaru. FEA Studio [3]
  používá stejné body a váhy. Omezení: bez tělesa svaru není v modelu vyztužení profilem svaru. Napětí v horkém místě
  má tedy jen vliv připojeného dílu přes spojený styk.
- Použijí se uzlová napětí jednoho dílu (ne celé sítě), protože průměr přes styk míchá napětí obou plechů na čáře paty.

### Vnitřní postup
1. Otevřený kořen, před všemi ostatními prvky modelu: `feab.discrete.build` sebere prvky se `SPLITS_MESH` (svar)
   analýzy a analýz, ze kterých bere výsledky (vazby a zdroje prvků, rekurzivně). Propojené analýzy musí mít stejné
   uzly. `Weld.split_pieces` volá `weld_assessment.open_root_pieces`: pro každou dvojici dílů stěny styku, šířky pásů,
   spojené stěny a uzly ke zkopírování. `feab.mesh.split.duplicate` připojí kopie za uzly sítě (stejné souřadnice) a
   přečísluje čtyřstěny A a vnější stěny A. Stěny rozhraní ponechají původní uzly (výběr bere jen vnější stěny).
   Diskrétní model dostane pole `split_alias` (původní uzel každé kopie) a `split_part` a `info["open_root"]` (pro
   každou dvojici: plocha styku a spojená plocha, šířky pásů, počet kopií; `original_of_extra` = původní uzel uzlu
   mesh_nodes + i). `split.model_mesh(mesh, dm)` vytvoří stejnou rozdělenou síť znovu pro zpracování výsledků
   (`assess_welds`, `assess_bolts`) a `split.node_alias` převede každý uzel zpět na síť pro zobrazení a sondy.
   `Context.on_mesh` dá uzlové hodnoty nerozdělené sítě (například teploty tepelné analýzy bez svarů) na rozdělenou síť.
2. `Weld.discretize` (`feab_plugins/weld.py`) zkontroluje svar při každém řešení: oba díly existují a mají v síti
   společnou plochu, každá čára má dva různé body a každá čára leží na okraji styku. Kontrola vzorkuje každý úsek čáry
   v 10 bodech. Každý bod musí být v toleranci (pole `tolerance`, výchozí polovina střední hrany prvku styku) od uzlu
   okraje styku.
3. Styčná plocha (`Mesh.interface_faces`): stěny tri6 čtyřstěnů A, které jsou také stěnami čtyřstěnu B,
   orientované ven z A. Okraj styku: rohové a středové uzly stran, které patří jen jedné stěně. Na rozdělené síti jsou
   stěnami styku jen spojené pásy.
4. `edges`: uzly společné oběma výběrům ploch, spojené do lomené čáry přes strany stěn prvního výběru (otevřené nebo
   uzavřené). Rozvětvená hrana nebo hrana z více kusů je chyba.
5. `assess_welds` analýzu podle potřeby vyřeší a znovu sestaví její diskrétní model (vnější zatížení a podpory stavů)
   na rozdělené síti. Pro každou dvojici dílů: buňky všech čar a vnitřní síly prvků A. Potom pro každý svar a úsek: váhy uzlů, osy (n =
   plochou vážená normála uzlů úseku, o od váženého těžiště těchto uzlů k bodu čáry), liniové síly, napětí a řádky.
6. Výstup pro každý svar: díly, a, f_u, f_y, beta_w, únosnosti, `root` (open | bonded), `strip_width_mm`, čáry
   (délka, body, uzly buňky) a pro každý stav
   tabulka úseků (s0, s1, síla, f_n, f_o, f_l, sigma_perp, tau_perp, tau_par, sigma_eq, řádky, využití, rozhodující
   řádek), rozhodující úsek, síla svaru, síla přes celý styk, podíl a vlastní kontroly. Také tabulka svar x stav
   s rozhodujícím úsekem a `open_root` modelu.
7. Kontakt v kořeni (`nonlinear_static`, otevřený kořen, `root_contact`): `Weld.discretize` (rozdělená síť, po
   `split_pieces`) vezme stěny prvků A s kopírovaným rohovým uzlem, jejichž původní uzly tvoří stěnu prvku B: slave =
   stěna A, master = stěna B. Jdou do `Context.contacts` s `weld_root` (díly) a `welds`; další svar téže dvojice jen
   přidá své jméno. `discrete._add_contacts` zapíše pole `ct{i}_s`, `ct{i}_m`, `ct{i}_n` jako pro každý pár a vstup
   CalculiX zapíše pár ([analýzy: nonlinear_static](analyses.md#nonlinear_static)). Výsledek: kontaktní pole (tlak,
   otevření, prokluz, stav) v kopiích uzlů kořene, síla páru v `info["contacts"]` a `info["weld_root_contact"]` (jméno
   páru: díly a svary). `assess_welds` posuzuje jen statické analýzy; jeho `limitation` uvádí, že lineární analýza
   kontakt v kořeni nemá.
8. Horké místo: jednou pro svar (ne pro každý stav) paty každého úseku a plechu (pata, u, t a jeho původ, body,
   schéma, h, prvky, FAT po opravě na tloušťku); potom pro každý stav sigma_hs každé paty. Výstup pro každý svar
   `hot_spot` (detail, FAT, exponent, mez, rameno, zdroje, paty) a pro každý úsek a stav `hot_spot` (sigma_hs, napětí
   ve dvou bodech, schéma, t, h, FAT, D).
9. Dvojice: po stavech, z uložených napětí v účinném průřezu každého úseku a stavu a ze sigma_hs pat. Výstup pro každý
   svar `fatigue_pairs`: pro každý úsek část kořene (rozdíly, rozkmity, D nebo CV) a části pat (rozkmity, FAT, D),
   využití a rozhodující úsek. Využití svaru je největší ze stavů a z dvojic; tabulka svar x stav dostane řádek
   "fatigue pairs".

### Kontroly
- Tentýž díl dvakrát, žádná čára a žádná hrana, a <= 0, čára s méně než dvěma body: chyba schématu.
- Neznámý díl, díly bez společné plochy, čára, která neleží na okraji styku (například čára na boku stojiny nad stykem,
  nebo čára přes vnitřek styku): chyba při diskretizaci.
- Čára koutového svaru s buňkou na obou stranách čáry (strana svaru není známa), čára bez uzlu buňky: chyba.
- Svary téže dvojice dílů s díly v opačném pořadí nebo s různým `open_root`: chyba. Pásy bez stěny styku: chyba.
- Žádná pevnost (žádné fu / fy a žádné Rm / Re), neznámý přídavný materiál: chyba. a < 3 mm u koutového svaru, nebo
  základní materiál, který není ocel (`base_material` "other": řádky jsou informativní): varování.
- Vlastní kontroly pro každý svar a stav: součet sil úseků = síla buněk svaru (1e-9 x měřítko). S jedním svarem
  dvojice a bez `width` (nebo s otevřeným kořenem): síla svaru = síla přes celý styk (1e-9). Rovnováha dílu A: síla přes styk + vnější zatížení a
  reakce v ostatních uzlech A = 0 (1e-6 x měřítko; nekontroluje se, když se A dotýká také jiných dílů).
- Spojený kořen: pás (`width`), který nese méně než 99 % síly přes styk: varování (napětí svaru jsou příliš nízká).
- Nastavení únavy bez spektra a bez dvojic; dvojice s neznámým stavem, bez case_a nebo s počtem cyklů <= 0; konstantní
  amplituda IIW s více než jednou dvojicí: chyba. Dvojice svaru se stavem, který se neposuzuje (argument `cases`), nebo
  dvojice příkazu pro svar bez nastavení únavy: varování, neposoudí se.
- Kontakt v kořeni: jen v `nonlinear_static`, jen s otevřeným kořenem a jen když má kořen kopie uzlů (tupý svar bez
  `width` nebo překryté pásy: žádný pár). Pár se kontroluje jako každý kontaktní pár (stěny prvků).
- Horké místo: tupý svar (varování, neposoudí se); žádná tloušťka plechu (paprsek neopustí díl) nebo referenční bod
  mimo díl (krátký plech): varování, pata se neposoudí.

### Ověření
- `tests/test_fe_weld.py`: strukturovaný T-spoj tet10, pásnice 40 x 100 x 10, stojina 10 x 100 x 30, S235, dva
  koutové svary a = 5, L = 100 (případ W1 FEA Studia [3]), spodek pásnice vetknutý. Pásy (rameno 7,07 mm) obou čar
  pokryjí stojinu 10 mm, takže otevřený kořen nezkopíruje žádný uzel a čísla níže jsou pro oba kořeny stejná.
- Síla podél svaru F = 10 kN na vrcholu stojiny: oba svary nesou F na 1e-9. Střední tau_par obou svarů =
  F / (2 a L) = 10 MPa na 1e-9. Každý svar nese přibližně polovinu (změřeno 4992 / 5008 N: Kuhnovo dělení krychlí není
  zrcadlově souměrné).
- Síla napříč svarem F = 20 kN: vzorec účinného průřezu se rovná `welds.throat` na 1e-14 a ručnímu vzorci EN 1993-1-8
  sigma_perp = tau_perp = f / (sqrt 2 a) pro sílu kolmou ke styku. Každý úsek = vzorec jeho liniových sil. Střední
  normálová část (sigma_perp + tau_perp) / 2 = f_n / (sqrt 2 a) na 1e-9. Změřeno: f_n = 100,4 / 99,6 N/mm, f_o =
  15,4 N/mm v rovině spojeného styku (viz omezení), rozhodující využití směrovou metodou 0,097.
- Rovnováha: součet obou svarů = síla přes styk na 1e-9 a = -F na 1e-7. Vlastní kontroly dílu A jsou pod 2e-10 N.
- Hrana dvou výběrů ploch dá stejné síly úseků jako zadaná čára (1e-9).
- Spojený kořen: pás 3 mm nese 44 % síly styku a dá varování. Řádky únavy = `welds.damage` z napětí úseku na 1e-12.
- Odmítnutí: čára nad stykem, čára přes vnitřek styku, čára vedle stojiny; neznámé díly; chyby schématu; příkaz
  `assess_welds` (také neznámý stav).
- `tests/test_fe_weld_root.py`, otevřený kořen na širokém T-spoji: pásnice 60 x 100 x 10, stojina 20 x 100 x 30,
  prvek 2,5 x 10 x 5 mm, koutové svary a = 3 (rameno 4,24 mm) v x = 20 a x = 40, zatížení na vrcholu stojiny: smyk
  10 kN podél svarů, tah 20 kN, příčná síla 5 kN. Změřeno a zkontrolováno:
  - spojená plocha 1000 z 2000 mm^2 (dva pásy 5 mm), 147 zkopírovaných uzlů, všechny v otevřeném středu
    (25 < x < 35); kopie mají souřadnice svých původních uzlů;
  - síly prvků stojiny v kopiích jsou 0 (< 1e-9 F): zatížení jde jen přes pásy. Se spojeným kořenem jde 41 % tahu
    přes střední polovinu styku;
  - oba kořeny: svary nesou smyk na 1e-9, střední tau_par = F / (2 a L) na 1e-9, vlastní kontroly projdou, součet
    svarů při tahu = -F na 1e-6;
  - liniové síly, otevřený / spojený kořen: při smyku f_l podél čáry do 3 N/mm ze špičky 62 N/mm (konce 21,5 /
    18,9 N/mm); při tahu f_n = 100,0 / 100,1 N/mm a f_o = 16,0 / 11,2 N/mm (s nu = 0: 13,6 / 8,9 N/mm, takže f_o není
    příčné zúžení stojiny a není účinek spojeného středu); při příčné síle f_n = 94,1 / 101,7 N/mm (moment jde přes
    pásy na větším rameni);
  - `open_root` false: posuvy jsou stejné (bit po bitu) jako u modelu bez svarů;
  - žádný mechanismus: vlastní frekvence jsou kladné, žádný tvar tuhého tělesa, o 0,9 ... 7 % nižší než se spojeným
    kořenem; celková hmotnost je stejná na 1e-12 (kopie nepřidají hmotnost);
  - únavová analýza propojená se statickou analýzou dostane stejnou rozdělenou síť;
  - tupý svar bez `width` nezkopíruje žádný uzel; svary jedné dvojice s různým `open_root`: chyba;
  - `assess_welds` přes relaci; rozdělený model v CalculiXu (křížová kontrola): posuvy 2,3e-7, von Mises 1,0e-5,
    reakce 1,1e-8 (shoda). Export do Nastranu zapíše kopie jako vlastní GRID (srovnání páruje podle čísla GRID;
    párování podle souřadnic se shodnými uzly možné není).
- `tests/test_fe_weld_root_contact.py`, kontakt v kořeni v `nonlinear_static` (CalculiX): T-spoj, pásnice 60 x 20 x 10,
  stojina 20 x 20 x 30, prvek 5 x 10 x 5 mm, jeden koutový svar a = 3 v x = 20 (spojený sloupec x 20 ... 25, otevřený
  kořen x 25 ... 40), spodek pásnice vetknutý, vršek stojiny tlačený a pak tažený 20 kN. Změřeno a ověřeno:
  - pár má 12 stěn slave a 12 master, každý kopírovaný uzel kořene je uzel slave; bez `root_contact` a v jiném typu
    analýzy pár není;
  - tlak bez kontaktu v kořeni: kopie uzlů zajedou 0,210 mm do pásnice; s ním je průnik 5,6e-5 mm (= p / K, p max
    85 MPa, K = 2,1e6 MPa/mm), největší |u| klesne z 0,346 na 0,009 mm;
  - tlak, statika stojiny: síla v kopiích (13 847 N) + síla přes spojený pás (6153 N) = 20 kN na 1e-5; síla páru
    CF = 14 082 N = síla v kopiích + 1,7 % na sdílené čáře kořene (viz Proč tato volba); tečná síla 0,09 N;
  - tah: kořen se otevře, kontaktní tlak i síla páru jsou 0 a posuvy jsou stejné jako bez kontaktu v kořeni (rozdíl 0).
- `tests/test_weld_hot_spot.py`, dvojice na T-spoji: poškození dvojic každého úseku = `welds.damage` z ručních rozdílů
  napětí úseku na 1e-12; dvojice "Tension - nula, 1e6 cyklů" = řádek spektra stavu na 1e-12; dvojice příkazu nahradí
  dvojice svaru.
- Extrapolace na umělém lineárním poli sigma_xx = 30 + 2 x (kvádr 60 x 20 x 10, pata na horní ploše): t = 10
  z paprsku, napětí v bodech a sigma_hs = vzorec na 1e-12 pro jemné i hrubé body; sigma_zz se neuplatní. Oprava na
  tloušťku (25 / t)^n na 1e-15.
- Deska 200 x 40 x 10, S355, osová síla 20 kN (jmenovité napětí 50 MPa), vetknutý konec, příčný nástavec 10 x 40 x 30
  se dvěma koutovými svary a = 5: pata na základním dílu v x = 95 - 5 sqrt 2, t = 10 z paprsku, tloušťka nástavce 10
  z paprsku, poškození = `welds.damage` (IIW, FAT 100) na 1e-12. Změřený strukturní součinitel koncentrace
  sigma_hs / sigma_nom = 0,995 ... 1,003 (také se sítí poloviční velikosti a s nástavcem délky 40 mm: 0,994 ... 1,006).
  To je ve věrohodném rozsahu 0,98 ... 1,3: zatížení je osové a profil svaru není v modelu (viz "Proč tato volba").
  Zadané t = 40 mm dá FAT 90 (25 / 40)^0,3 a body v 0,4 t / 1,0 t.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3 - Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, 4.5 (koutové svary:
   4.5.3.2 směrová metoda, tabulka 4.1 beta_w), 4.7.1 (tupé svary s plným průvarem), 4.2 (přídavný materiál).
2. Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07 (ex doc.
   XIII-2151r4-07 / XV-1254r4-07), prosinec 2008, oddíly 3.2 a 4.3; EN 1993-1-9:2005, 7.1 a tabulka 8.5.
3. FEA Studio (místní referenční implementace): `fea_core/joints/evaluate.py` (úseky svaru podél kořene, sigma_perp,
   tau_perp, tau_par), `fea_core/joints/fem.py` (`open_weld_roots`), `fea_core/joints/assess.py` (`assess_weld`),
   ověřovací případ W1 (`verification/joint_cases.py`); ne publikace. Horké místo: `_toe_points`, `toe_hotspot`,
   `fat_toe` s opravou na tloušťku.
4. Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07, prosinec 2008,
   oddíl 3.3.3 (strukturní napětí v horkém místě, povrchová extrapolace typu "a": 0,4 t / 1,0 t s 1,67 / -0,67, hrubá
   síť 0,5 t / 1,5 t s 1,5 / -0,5), tabulka {3.3}-1 (FAT 90 nosné, FAT 100 nenosné koutové svary), oddíl 3.5 (oprava
   na tloušťku, n = 0,3 pro patu příčných koutových svarů). Přesná čísla oddílů a tabulek nejsou ověřena podle textu.
5. Niemi E., Fricke W., Maddox S. J.: Fatigue Analysis of Welded Components - Designer's Guide to the Structural
   Hot-Spot Stress Approach. IIW / Woodhead 2006; 2. vydání: Structural Hot-Spot Stress Approach to Fatigue Analysis
   of Welded Components, Springer 2018. (neověřeno)
6. EN 1993-1-9:2005, příloha B (kategorie horkého místa 100 a 90) a tabulka 8.5 (redukce na tloušťku (25 / t)^0,2).
   (neověřeno)
