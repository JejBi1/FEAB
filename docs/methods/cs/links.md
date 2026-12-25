# Vazby mezi analýzami

Analýza může převzít výsledky jiných analýz. Vazby jsou dvojího druhu:
- prvek modelu čte jinou analýzu: jeho `sources()` vrátí její název (`temperature_field`);
- typ analýzy deklaruje vstupní roli v `INPUTS`, kterou nastaví příkaz `link_analysis` (`basis`).

Relace řeší zdroje jako první (`Session.solve_order`, závislosti napřed) a kruh vazeb ihned odmítne.
Klíč mezipaměti analýzy zahrnuje klíče jejích zdrojů, takže změna zdroje udělá navázanou analýzu neaktuální.

## temperature_field

### Účel
Zatěžovací stav statické (nebo nestacionární strukturální) analýzy převezme uzlové teploty tepelné analýzy a dostane teplotní deformaci alpha (T - T_ref).

### Metoda
dT = T_zdroj(stav, čas) - T_ref v každém uzlu; teplotní síly a napětí následují [jádro: thermal_strain](kernel.md#thermal_strain).
U nestacionárního tepelného zdroje je T v daném čase lineární mezi dvěma sousedními výstupními snímky.

### Proč tato volba
- Stejná síť pro teplo i napětí nepotřebuje přenos mezi sítěmi: uzlové hodnoty přecházejí přímo.
- Vazba (ne zkopírované pole) udrží obě analýzy v souladu: klíč mezipaměti zachytí každou změnu tepelné analýzy.

### Vnitřní postup
- Pole prvku: `source` (tepelná analýza), `case` (prázdné = jediný stav), `time` (prázdné = konec), `T_ref` 20 °C.
- Relace nejprve vyřeší tepelnou analýzu; `Context.input` předá prvku její výsledky.
- Diskrétní model nese uzlové dT, takže výpočetní proces nepotřebuje přístup k tepelným výsledkům.
- Čas mimo spočtený rozsah je chyba; čas u ustálené analýzy se nepoužije (jeden snímek).
- Časové integrace (`transient`, `explicit_dynamics`): `curve` = změna a(t) dT, nebo `follow_source_time` = teplota
  nestacionárního tepelného zdroje v každém čase konstrukce (všechny jeho snímky v diskrétním modelu; paměť a cena:
  [transient](analyses_dynamics.md#transient)). Ustálený zdroj s `follow_source_time` je chyba.

### Kontroly
- Výsledky zdroje musí patřit ke stejné síti, nebo k jiné pojmenované síti: potom se interpolují
  ([mesh_transfer](#mesh_transfer)) a info výsledku to zaznamená.
- Neznámý stav, chybějící výsledky, kruh vazeb: chyba.
- Každý materiál potřebuje alpha.

### Ověření
- `tests/test_heat.py::test_heat_to_static_link_through_the_session`: navázané dT se rovná T - 20 bit po bitu; nerovnováha pod 1e-9;
  rovnoměrných 120 °C dává u = alpha 100 x s 1e-12 a napětí pod 1e-6 MPa; změna tepelné analýzy udělá statickou neaktuální.
- `tests/test_heat.py::test_transient_link_takes_the_temperature_at_a_time`.
- `tests/test_heat.py::test_circular_links_are_refused`.
- `tests/test_thermal_curves.py::test_a_heat_result_maps_onto_the_nodes_of_an_opened_weld_root`: tepelný výsledek nerozdělené
  sítě na T-spoji s otevřenými kořeny svarů; přidaný uzel dostane teplotu svého původního uzlu (`Context.on_mesh`);
  rovnoměrných 120 °C přes vazbu = `uniform_temperature` na 1e-9.
- `tests/test_thermal_curves.py::test_follow_source_time_maps_every_frame_onto_an_opened_weld_root`.
- `tests/test_session.py::test_heat_to_static_in_worker` (slow, Gmsh a výpočetní proces).

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004 (postupná termomechanická analýza).

## basis

### Účel
Odezvová analýza (`harmonic`, `random_vibration`, `response_spectrum`) převezme tvary analýzy `modal` jako svou bázi.

### Metoda
Odezvová analýza zkopíruje pružné tvary (phi, lambda, Gamma) báze do svého diskrétního modelu (`_response.attach`).
Tuhé tvary volného tělesa se vynechají. Statická korekce používá jeden rozklad K s podporami báze.

### Proč tato volba
Jedna modální analýza slouží více odezvovým analýzám. Změna modální analýzy (tvary, síť, materiál) udělá odezvy přes klíč mezipaměti neaktuálními.

### Vnitřní postup
- Role `basis`, typ `modal` nebo `shell_modal` (`INPUTS = {"basis": "modal | shell_modal"}`; [skořepiny: shell_response](shells.md#shell_response)); příkaz `link_analysis(analysis, "basis", source)`.
- Info výsledku zaznamená počet tvarů, f_max a efektivní hmoty báze.
- Báze musí patřit ke stejné síti; jiná pojmenovaná síť se odmítne ([mesh_transfer](#mesh_transfer)).

### Kontroly
- Vazba musí mířit na analýzu `modal` nebo `shell_modal`. Každá vazba se kontroluje proti typu, který její vstup
  uvádí (`INPUTS`), při `link_analysis` a znovu před výpočtem (soubor projektu může obsahovat jakoukoli vazbu).
- Báze nesmí mít posuv ve stupních volnosti, které odezvová analýza drží (stejné podpory).
- Varování pod 90 % hmoty v buzeném směru.

### Ověření
`tests/test_response.py::test_links_are_checked` (chybějící vazba „needs a link basis“, neznámá role „no input“);
`test_project_graph_for_the_window` (vazba Modal -> H s rolí basis v grafu projektu);
`tests/test_session.py::test_a_link_needs_a_source_of_the_named_type` (zdroj static a twod_modal je odmítnut).

### Zdroje
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.

## supports_inheritance

### Účel
Odezvová analýza bez vlastních podpor použije podpory své báze.

### Metoda
Když typ deklaruje `INHERIT_SUPPORTS = "basis"` a analýza nemá žádnou podporu, relace diskretizuje analýzu
s podporami navázané modální analýzy (`Session._solve_discrete`).

### Proč tato volba
Tvary platí jen s podporami, se kterými byly spočteny. Kopie, kterou udělá relace, odstraní jeden zdroj chyb ve vstupu.

### Vnitřní postup
- Převzaté podpory slouží jen pro diskretizaci; do projektu se nezapisují.
- Má-li odezvová analýza vlastní podpory, použijí se; `attach` pak kontroluje, že jsou stejné jako u báze.
- Buzení základnou pohybuje všemi vázanými stupni volnosti společně (tuhý stůl).

### Kontroly
Jiné podpory než u báze: chyba „the modal basis has other supports than this analysis“.

### Ověření
Všechny testy v `tests/test_response.py` používají převzaté podpory: odezvové analýzy tam vlastní podporu nemají.

### Zdroje
1. R. W. Clough, J. Penzien: Dynamics of Structures, 2. vydání. McGraw-Hill, 1993 (buzení podporami, relativní pohyb). (neověřeno)

## base_state

### Účel
Analýza `buckling`, nebo analýza `modal` se zpevněním napětím, převezme napjatost jednoho zatěžovacího stavu analýzy `static`.

### Metoda
`attach` zkopíruje posuvy U zvoleného stavu (a jeho změnu teploty v uzlech dT se součiniteli roztažnosti, když ji stav má)
do diskrétního modelu. Analýza z nich spočte K_G ([analýzy: buckling](analyses_nonlinear.md#buckling)).

### Proč tato volba
- Jedna statická analýza slouží více analýzám stability a frekvencí. Změna statické analýzy je přes klíč mezipaměti udělá neaktuálními.
- Předávají se posuvy (ne zprůměrovaná napětí v uzlech): napětí v Gaussových bodech se spočte znovu přesně.

### Vnitřní postup
- Role `base_state`, typ `static` (`INPUTS = {"base_state": "static"}`); povinná pro `buckling`, nepovinná pro `modal` (`OPTIONAL_INPUTS`).
- Nastavení `base_case`: název zatěžovacího stavu; prázdné = jediný stav. Textové nastavení (`TEXT_SETTINGS`).
- Podpory: `INHERIT_SUPPORTS = "base_state"`: analýza bez podpor použije podpory statické analýzy.
- Statická analýza se změnou teploty uchová dT ve výsledcích a alpha v info.

### Kontroly
- Vazba musí mířit na statickou analýzu stejných materiálů, na stejné síti nebo na jiné pojmenované síti (posuvy se
  interpolují, [mesh_transfer](#mesh_transfer); odmítnuto se šrouby, svary nebo zkopírovanými uzly kontaktu).
- Více stavů bez `base_case`, nebo neznámý stav: chyba se seznamem stavů.

### Ověření
`tests/test_buckling.py::test_base_case_is_chosen_by_name` (lambda lineární v referenčním zatížení, 1e-9);
`test_session_links_static_to_buckling_and_prestressed_modal` (převzaté podpory, chybějící vazba, změněný zdroj udělá modální analýzu neaktuální);
`tests/test_prestress.py::test_prestress_of_the_chosen_case`.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23, klíčová slova *STEP (parametr PERTURBATION), *BUCKLE a *FREQUENCY (lineární perturbační krok kolem statického základního stavu).

## named_meshes

### Účel
Projekt má více sítí stejné geometrie. Každá analýza uvádí síť, kterou používá.

### Metoda
- `Project.mesh` je síť `default`. `Project.meshes` obsahuje ostatní pojmenované sítě (název -> nastavení sítě).
- `Analysis.mesh` uvádí síť analýzy. Výchozí je `default`.
- Relace drží jednu vytvořenou síť pro každý název. Klíč sítě je SHA-256 geometrie, nastavení té sítě a pravidel výběrů
  jejích zjemnění ploch.
- Klíč mezipaměti analýzy zahrnuje jen klíč její vlastní sítě.

### Proč tato volba
- Tepelná analýza může použít hrubou síť a pevnostní analýza jemnou síť téhož dílu.
- Studie konvergence sítě změní jednu síť a výsledky analýz na ostatních sítích zůstanou.
- Jeden seznam pojmenovaných nastavení je jednodušší než kopie projektu pro každou síť.

### Vnitřní postup
- Příkazy: `add_mesh(name, copy_from, **settings)`, `set_mesh(mesh, **settings)`, `remove_mesh(name)`, `list_meshes`,
  `set_analysis_mesh(analysis, mesh)`; `add_analysis` bere nastavení `mesh`.
- Změna jedné sítě udělá neaktuálními jen analýzy na té síti a analýzy, které berou jejich výsledky.
- Uložený soubor zapíše `meshes`, `Analysis.mesh` a klíče zjemnění jen tehdy, když se používají. Projekt bez nich se zapíše
  jako dříve a starší soubor se načte beze změny.
- `Session._mesh` zůstává jako výchozí síť pro volající, kteří znají jen jednu síť.

### Kontroly
- Název `default` nesmí být v `meshes`. Analýza s neznámým názvem sítě: chyba při načtení souboru.
- `remove_mesh` odmítne výchozí síť a síť, kterou používá některá analýza.
- `add_mesh` odmítne použitý název.

### Ověření
- `tests/test_meshes.py::test_a_project_without_named_meshes_is_saved_as_before_and_old_files_load`.
- `tests/test_meshes.py::test_mesh_commands` (stavy, odmítnutí, graf projektu).
- `tests/test_meshes.py::test_heat_to_static_on_two_meshes_equals_the_chain_on_one_mesh`: změna výchozí sítě udělá obě analýzy
  na ní neaktuálními; obě analýzy na druhé síti zůstanou aktuální.

### Zdroje
1. Gmsh reference manual. https://gmsh.info/doc/texinfo/gmsh.html

## mesh_transfer

### Účel
Vazba mezi dvěma analýzami na různých sítích přenese uzlové pole zdrojové sítě do uzlů cílové sítě.

### Metoda
- Každý uzel cílové sítě se najde v prvku zdrojové sítě. Jeho místní souřadnice (r, s, t) dají Newtonovy iterace na
  izoparametrickém zobrazení x(r, s, t) = sum N_j x_j se začátkem v lineárním řešení rohového čtyřstěnu [1].
- Hodnota v uzlu je sum N_j(r, s, t) v_j s 10 tvarovými funkcemi tet10 zdrojového prvku.
- Tvarové funkce tet10 reprodukují každý kvadratický polynom v (r, s, t). U prvku s přímými hranami je zobrazení lineární,
  takže lineární nebo kvadratické pole v x se přenese přesně.

### Proč tato volba
- Interpolace tvarovými funkcemi zdroje je právě pole, které zdrojová analýza spočetla. Kopie z nejbližšího uzlu nebo
  vážený průměr podle vzdálenosti jsou méně přesné a nejsou přesné ani pro lineární pole.
- Rozhodnutí podle druhu vazby:
  - `temperature_field` (teplo -> konstrukce): interpolace. Teplota je spojité uzlové pole.
  - `base_state` analýz `modal` a `buckling`: interpolují se POSUVY U (a změna teploty dT). Cílová analýza spočte
    deformace, napětí a K_G znovu ve svých Gaussových bodech. Interpolovaná uzlová napětí se nepoužijí: jsou zprůměrovaná a
    nejsou konzistentní s cílovými prvky. Tato volba je ověřená: statický stav s přesným lineárním polem posuvů dá stejné
    frekvence jako stejný stav na cílové síti.
  - `basis` (harmonic, random_vibration, response_spectrum, model_check): odmítnuto. Interpolované vlastní tvary nejsou
    vlastními vektory cílového modelu; ortogonalita k hmotě a tuhosti se ztratí.
  - `source` analýzy `fatigue`: odmítnuto. Únava vyhodnocuje uzlová napětí svého zdroje; analýza únavy musí použít síť svého zdroje.
  - `base_state` odezvových analýz (stav šroubů): odmítnuto. Patří k diskrétnímu modelu báze.
  - `base_state` se šrouby MKP, svary nebo zkopírovanými uzly otevřeného kontaktu: odmítnuto. Stav patří k jednomu diskrétnímu modelu.

### Vnitřní postup
- `feab.mesh.transfer.locate`: strom KD na těžištích prvků dá 8 kandidátů, potom 32, 128 a 512 pro nenalezené uzly.
- Uzel je uvnitř, když jeho nejmenší barycentrická souřadnice je alespoň -1e-9 (`INSIDE_TOL`).
- Uzel, který neobsahuje žádný kandidát, leží mimo zdrojovou síť. Dostane hodnotu v nejbližším bodě nejbližšího
  kandidátního prvku (nejbližší bod jeho rohového čtyřstěnu: vrcholy, hrany, stěny). Zpráva tyto uzly počítá
  (`outside_nodes`, `max_outside_distance_mm`), když je vzdálenost nad 1e-9 velikosti sítě, a výsledek dostane varování.
- Relace drží jednu tabulku polohy pro každou dvojici klíčů sítí (`Session._transfers`).
- `feab.post.mesh_transfer.transfer_results` udělá kopii tepelného výsledku (T všech snímků, q) nebo statického výsledku
  (U, dT; S a vm pro informaci) v uzlech cílové sítě.
- Výsledek cílové analýzy má `info.mesh_transfer` pro každý zdroj: zdrojová a cílová síť, počty uzlů, uzly mimo síť.
- Zdroj na stejné síti projde beze změny (bit po bitu jako dříve).

### Kontroly
- Uzel dál než 0,5násobek velikosti nejbližšího prvku: chyba (sítě nepopisují stejnou geometrii).
- Odmítnutý druh vazby: chyba, která vazbu uvede a řekne uživateli, ať použije stejnou síť (`set_analysis_mesh`).
- Tepelný nebo statický výsledek s více řádky, než má jeho síť uzlů: odmítnuto.

### Ověření
- `tests/test_meshes.py::test_linear_and_quadratic_fields_are_transferred_exactly`: dvě různé strukturované sítě tet10, oba
  směry, největší chyba pod 1e-12 pole (naměřeno 2,4e-16).
- `tests/test_meshes.py::test_newton_inverse_map_on_a_curved_element`: 200 bodů zakřiveného tet10; tvarové funkce na 1e-12.
- `tests/test_meshes.py::test_points_outside_are_projected_with_a_count_and_far_points_refused`: vzdálenost mimo síť je přesná (2e-3 mm).
- `tests/test_meshes.py::test_heat_to_static_on_two_meshes_equals_the_chain_on_one_mesh`: teplo na hrubé síti, statika na jemné
  síti proti stejnému řetězci na jemné síti (lineární teplota tyče ohřívané na dvou plochách): U se liší o 1,1e-14, S o 1,9e-14.
- `tests/test_meshes.py::test_prestress_from_another_mesh_equals_the_same_mesh`: tyč v tahu (přesné lineární U) jako základní
  stav předepjaté modální analýzy na jiné síti: frekvence shodné na 6,5e-16; předpětí je mění o 2,1e-4.
- `tests/test_meshes.py::test_links_that_need_one_discrete_model_are_refused_across_meshes` (basis, zdroj únavy).

### Zdroje
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání. Butterworth-Heinemann, 2013 (izoparametrické prvky). (kapitola neověřena)
2. C. Ericson: Real-Time Collision Detection. Morgan Kaufmann, 2005 (nejbližší bod trojúhelníku a čtyřstěnu). (neověřeno)
