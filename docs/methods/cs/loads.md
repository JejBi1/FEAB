# Podpory a zatížení

Podpory a zatížení nad rámec vetknuté plochy, předepsaného posuvu v globálních osách, síly a tlaku: vzdálená zatížení a
podpory, podpory v lokálních osách, plošné pružiny, bodové a plošné hmoty, zatížení polem, síly a podpory na křivkách a v bodech. Kód: `feab_plugins/remote.py`, `feab/discrete/__init__.py` (`Context.fix_local`,
`Context.rigid_face`), `feab/kernel/constraints.py`, `feab/kernel/integrate.py`, `feab/kernel/blocks.py`, `feab_plugins/masses.py`, `feab_plugins/loads.py`, `feab_plugins/structural.py`.

Vazební rovnice těchto prvků se eliminují stejně jako rovnice FE šroubu (`kernel.md#rigid_body_elimination`). Fungují tedy
ve všech strukturních analýzách se schopností „constraints“: static, modal, buckling, model_check, analýzy odezvy a obě
časové integrace. Export do Nastranu je zatím odmítne (karty RBE2 / RBE3 ještě nepíše).

## remote_force

### Účel
Síla F a moment M v referenčním bodě mimo díl (páka, konec hřídele, namontovaná jednotka), přenesené na vybrané plochy.
Dvě chování: `deformable` (plochy si ponechají vlastní tuhost, jako RBE3 v Nastranu nebo distributing coupling v Abaqusu)
a `rigid` (plochy se pohybují s bodem jako tuhé těleso, jako RBE2 nebo kinematic coupling).

### Metoda
Plocha A, těžiště c a polární tenzor J = int (|r|^2 I - r r^T) dA, r = x - c, vybraných ploch (`integrate.area_properties`).
Moment k těžišti je M_c = M + (p - c) x F. Plošné zatížení

t(x) = F / A + a x (x - c),   a = J^-1 M_c

má výslednici F (lineární část dává k těžišti nulovou výslednici) a moment M k bodu p. Konzistentní uzlové síly dává
kvadratura ploch tri6 (`integrate.remote_load`), stejně jako u tlaku.

Tuhé: každý uzel ploch sleduje u = u_ref + theta x (x - p) dvojice přídavných uzlů v bodě p (`Context.rigid_face`,
`Builder.rigid_body`). Zatížení je stejný vektor uzlových sil, tuhé plochy ho přenesou do referenčního bodu.

Složky v globálních osách, nebo v osách souřadného systému `csys` (u válcového jeho radiální, tečný a osový směr
v referenčním bodě). V časových integracích zatížení sleduje zatěžovací křivku.

### Proč tato volba
- Plošně vážené rozložení je jediný uzavřený tvar, jehož výslednice a moment jsou přesné pro libovolné plochy a síť.
  Váhy podle uzlových podílů (RBE3 s jednotkovými vahami) by závisely na síti.
- Tuhé vzdálené zatížení plochy vyztuží. Pro tuhý namontovaný díl je to správný model, pro poddajnou přírubu ne. Volbu
  proto dělá uživatel.
- Bodová síla (`node_load`) na objemovém prvku by byla singularita. Vzdálené zatížení ji obejde.

### Vnitřní postup
- Referenční bod je zadaný, nebo je to plošné těžiště vybraných ploch.
- Tuhá plocha je jedna dvojice přídavných uzlů pro každou dvojici (výběr, bod). Stejná dvojice slouží všem zatěžovacím
  stavům analýzy, tuhé plochy tedy vyztuží všechny stavy.
- Složka uzlu plochy, kterou už drží podpora, zůstane držená (tuhá plocha se dotýká podpory). Varování kontroly
  nastavení uzly vyjmenuje.

### Kontroly
- Ani síla, ani moment: `SchemaError`.
- Moment na plochách, které leží na přímce (J singulární, podmíněnost > 1e12): `DiscretizationError`.
- Dva tuhé prvky na stejných uzlech: `ConstraintError` uvede uzel a prvního vlastníka.

### Ověření
- `tests/test_remote.py::test_distributing_load_has_the_force_and_moment_of_the_point`: výslednice 1e-12, moment 1e-10.
- `test_remote_force_at_the_centroid_equals_a_force`: shodné se zatížením `force`.
- `test_remote_moment_bends_a_cantilever_like_a_beam`: průhyb konce M L^2 / (2 E I) na 3 %.
- `test_rigid_remote_force_keeps_the_face_rigid`: uzly plochy sledují jeden tuhý pohyb.

### Zdroje
1. MSC Nastran Quick Reference Guide, RBE2 a RBE3. (neověřeno)
2. Abaqus Analysis User's Guide, 35.3.2 Coupling constraints (kinematic a distributing). (neověřeno)

## remote_support

### Účel
Podpora v referenčním bodě, která drží vybrané plochy jako jedno tuhé těleso: tuhé vetknutí (všech šest složek 0),
kulový kloub (natočení volná), vzdálený posuv nebo natočení (zadaná hodnota) nebo jejich kombinace.

### Metoda
Plochy se udělají tuhé kolem bodu p (jako tuhé `remote_force`). Zadané složky dvojice přídavných uzlů (ux uy uz v mm,
rx ry rz v rad, globální osy) se drží na zadaných hodnotách (`Builder.hold`). Držený stupeň volnosti přídavného uzlu
není neznámá: každý závislý stupeň volnosti, který ho má jako řídicí, převezme součin koeficientu a hodnoty do svého
posunu (`extra_fixed`, `extra_g` ve třídě `Constraints`).

### Proč tato volba
- Držené stupně volnosti přídavných uzlů ponechají soustavu symetrickou a pozitivně definitní. Lagrangeovy
  multiplikátory by to nesplnily.
- Reakce podpory = součet vnitřních sil vázaných stupňů volnosti ploch, kontrola rovnováhy ji tedy zahrne.

### Vnitřní postup
- Množina reakcí podpory jsou stupně volnosti ploch, které její tuhé těleso udělalo závislými (`Context.reaction_dofs`).
- Model držený jen vzdálenými podporami se bere jako podepřený. Vlastní čísla a perturbace používají homogenní vazby:
  držené složky na 0 a bez posunů (`Constraints.homogeneous`).

### Kontroly
- Žádná zadaná složka: `SchemaError`.

### Ověření
- `tests/test_remote.py::test_remote_support_clamping_everything_equals_a_fixed_face`.
- `test_remote_displacement_moves_the_face_and_the_reaction_balances`.
- `test_a_free_body_on_a_remote_support_only_is_accepted_and_modal_sees_the_holds`.

### Zdroje
1. MSC Nastran Quick Reference Guide, RBE2, SPC v nezávislém uzlu. (neověřeno)

## cylindrical_support

### Účel
Čep, díra nebo sedlo ložiska držené v radiálním, tečném nebo osovém směru své osy: jen radiálně = plochy se mohou
otáčet kolem osy a posouvat se podél ní; + tečně = bez otáčení; + osově = držené ve všech směrech.

### Metoda
Osa je válcový souřadný systém `csys`, nebo se proloží plochami (`csys.fit_cylinder`): osa = vlastní vektor matice
sum n n^T normál uzlů s nejmenším vlastním číslem (směr kolmý ke všem normálám), střed = kružnice nejmenších čtverců (Kasa)
uzlů promítnutých do roviny kolmé k ose. V každém uzlu dávají držené lokální směry Q (řádky) podmínku Q u = 0
(`Context.fix_local`).

### Proč tato volba
- Směr podél globální osy je obyčejná podpora (bez rovnice).
- Jinak dostane každý uzel rovnice mezi svými třemi stupni volnosti: u_S = Q_S^-1 (v - Q_h g_h - Q_I u_I), S = závislé
  složky vybrané jako nejlepší pivoty (největší |det Q_S|) mezi volnými, h = složky držené jinou podporou, I = zbytek.
  Soustava zůstane pozitivně definitní a nepotřebuje penaltu.

### Vnitřní postup
- Všechny tři směry držené: obyčejná podpora s u = Q^T v v globálních osách.
- Uzel vázaný jiným prvkem nebo uzel, jehož volné složky podmínku neunesou (|det| < 1e-6), se vynechá. Varování
  kontroly nastavení uvede počet.
- Stejný mechanismus dává `displacement` se souřadným systémem `csys` (pravoúhlý: jeho osy; válcový: ux = radiálně,
  uy = tečně, uz = osově v každém uzlu) a šikmé posuvné podpory.

### Kontroly
- Žádný držený směr: `SchemaError`.
- Plochy, které nejsou válec (RMS |vzdálenost - R| / R nad 2 %), nebo jejichž normály se neotáčejí kolem osy:
  `DiscretizationError` (místo toho zadejte válcový souřadný systém).
- Uzel na ose (nemá radiální směr): `DiscretizationError`.

### Ověření
- `tests/test_remote.py::test_fitted_cylinder`: osa, střed a poloměr trubky ze sítě.
- `test_thick_tube_held_outside_under_inner_pressure_is_lame`: radiální podpora vnější plochy, vnitřní tlak, Lamého
  řešení, pro proloženou i zadanou osu.
- `test_two_rotated_in_plane_components_equal_a_plain_support`, `test_an_inclined_roller_lets_the_face_slide_along_it`.
- `test_cylindrical_support_on_a_flat_face_is_refused`.

### Zdroje
1. I. Kasa: A circle fitting procedure and its error analysis. IEEE Trans. Instrumentation and Measurement 25 (1976) 8-14.
   (neověřeno)
2. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014, kapitola 4.2.2 (šikmé okrajové podmínky). (neověřeno)

## elastic_support

### Účel
Pružiny mezi plochami a zemí: základ, pryžová podložka, tuhost sousední konstrukce, která není v modelu. Normálová tuhost
kn a tečná tuhost kt na plochu [N/mm^3]; tuhost podložky s modulem E a tloušťkou t je E / t.

### Metoda
Pro každou plochu tri6 K_e = int N^T S N dA, S = kn n n^T + kt (I - n n^T), n = jednotková vnější normála v každém ze
6 bodů plošné kvadratury (`integrate.face_spring`). Matice ploch jsou bloky tuhosti mimo síť
(`kernel.md#element_blocks`). Reakce podpory = - součet sil jejích pružin K_e u.

### Proč tato volba
- Konzistentní matice plochy dává přesnou celkovou tuhost kn A a správné rozložení i na zakřivených plochách. Soustředěné
  pružiny v uzlech by závisely na síti.
- Winklerovy pružiny nemají smykovou vazbu mezi sousedními body. Spojitý podklad by potřeboval vlastní síť.

### Vnitřní postup
- Pružné uložení se počítá jako podpora: analýza držená jen pružinami se vyřeší (`DiscreteModel.supported`).
- `model_check` vynechá pružiny z testu volného tělesa (model by uzemnily) a přičte jejich reakce do testu 1 g.
- Exporty do CalculiX a Nastranu pružiny zatím odmítnou.

### Kontroly
- Obě tuhosti nulové nebo jedna záporná: `SchemaError`.
- Typ analýzy bez eliminace vazeb (nonlinear_static, skořepiny, 2D): `DiscretizationError`.

### Ověření
- `tests/test_masses.py::test_face_spring_and_face_mass_integrate_the_area`: r^T K r = k A v každém směru.
- `test_block_on_springs_under_pressure_settles_by_p_over_k`: sednutí p / kn přesně, reakce p A, rovnováha 1e-10.
- `test_an_elastic_support_alone_is_a_support_and_bounces_at_sqrt_kA_over_m`: svislá frekvence a frekvence stáčení
  sqrt(k A / m) tuhého bloku na pružinách.

### Zdroje
1. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Praha, 1867. (neověřeno)
2. ANSYS Mechanical User's Guide, Elastic Support (tuhost základu na plochu). (neověřeno)

## compression_only_support

### Účel
Podpora, která tlačí, ale netáhne: díl stojící na podlaze nebo desce, příruba přitlačená k tuhé základně, podklad, od
kterého se okraj může odlepit. Volitelně modul podkladu K [MPa/mm = N/mm^3] (Winklerův podklad jen v tlaku), Coulombovo
tření mu a počáteční mezera.

### Metoda
Kontaktní dvojice (`connection contact`), jejíž hlavní strana je tuhá podložka zapsaná do decku CalculiX
(`feab/backends/calculix/nonlinear.py`, `ground_elements`): na každé podepřené ploše tri6 jeden prvek C3D10, jehož plocha
S1 je kopie plochy (zkopírované uzly sdílí sousední plochy) a jehož vrchol leží jednu střední délku hrany vně dílu; všechny
uzly podložky jsou drženy v každém kroku. Normálové chování: lineární penalta p = K x přesah (K = `stiffness`, 0 = 10 x
nejmenší E na mm, prakticky tuhá), tření jako u kontaktní dvojice, mezera jako `*CLEARANCE VALUE = gap`. Reakce podpory =
síla dvojice (*CONTACT PRINT CF, info["contacts"]); dvojice bez vypsané síly je otevřená (síla 0).

### Proč tato volba
- Penaltový kontakt CalculiX je ve FEAB už ověřený (tlak, tření, přesah). Vyzkoušena byla nelineární pružina (SPRINGA
  s jednostrannou křivkou, GAPUNI): SPRINGA nemá v nule tečnou tuhost, GAPUNI dal v CalculiX 2.23 dvojnásobný posuv a
  nevyrovnanou reakci, proto se nepoužívá.
- Prvky podložky nemusí tvořit síť: jejich uzly jsou pevné, takže nemají žádné přetvoření; počítá se jen hlavní plocha.
- Penalta K je přesně modul Winklerova podkladu, který působí jen v tlaku.

### Vnitřní postup
- `discretize` přidá dvojici s `ground` = True bez hlavních ploch; `_add_contacts` zapíše jen podřízené plochy.
- Uzly podložky jsou v množině NG{i} (ne v NALL, takže se nevypisují); jejich `*BOUNDARY` následuje po `*BOUNDARY,
  OP=NEW` každého kroku, který by je jinak zrušil.
- Analýza se spustí i s podporou jen v tlaku jako jedinou podporou (žádný jiný pevný stupeň volnosti není potřeba); díl
  musí být držen v ostatních směrech (posuvné podpory, tření).

### Kontroly
- Jen typ analýzy `nonlinear_static` (CalculiX): ostatní typy kontaktní dvojice odmítnou (`DiscretizationError`).
- Výběr bez ploch sítě: `DiscretizationError`.

### Ověření
- `tests/test_nonlinear_static.py::test_compression_only_support_writes_a_fixed_ground_under_the_faces`: základna
  podložky leží na ploše, vrchol vně, kladný objem C3D10, středové uzly ve středech hran, držení v každém kroku.
- `test_compression_only_support_carries_pressure`: kostka pod tlakem p přenese p A, horní plocha klesne o p h / E + p / K
  (rel. 1e-4) s výchozí penaltou i s K = 100 MPa/mm.
- `test_compression_only_support_closes_its_gap_first`: mezera 0,05 mm, stlačení o 0,1 mm: p = (0,1 - mezera) /
  (h / E + 1 / K) na 1e-5.
- `test_compression_only_support_lets_the_part_lift_off`: kostka visí na zvednuté horní ploše pod vlastní tíhou: spodek
  se zvedne o 0,1 mm, síla podpory je 0, horní plocha nese tíhu.

### Zdroje
1. CalculiX 2.23 User's Manual: *CONTACT PAIR, *SURFACE BEHAVIOR, *CLEARANCE. (neověřeno)
2. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Praha, 1867. (neověřeno)

## point_mass

### Účel
Jednotka zadaná svou hmotou (skříň elektroniky, baterie, setrvačník, kamera): hmotnost m a tenzor setrvačnosti J
k těžišti v bodě, nesená montážními plochami. V Nastranu odpovídá CONM2 na RBE2 nebo RBE3.

### Metoda
- Tuhá (RBE2): plochy jsou tuhé kolem bodu (jako tuhé `remote_force`). Matice hmotnosti 6 x 6 [m I, 0; 0, J] leží na
  dvojici přídavných uzlů v bodě (`constraints.rigid_mass`).
- Poddajná (RBE3): bod se pohybuje jako u_p = D^T u, D (3 k x 6) = uzlové síly rozdělené vazby jednotkové síly a momentu
  v bodě (`integrate.remote_operator`). Kinetická energie 1/2 u_p^T M_p u_p dává blok D M_p D^T na stupních volnosti
  ploch. Pro tuhý pohyb ploch je D^T u přesně (t, theta), hmotové vlastnosti jsou tedy přesné.
- Setrvačná zatížení: rovnoměrné zrychlení a dává M_p (a, 0) (tuhá: na dvojici, `Space.inertia`; poddajná: blok krát a,
  uzlové zatížení); rotace dává F = m a(p) a M = - omega x (J omega) - J alpha e, přenesené rozdělenou vazbou.

### Proč tato volba
- Tuhá vyztuží montážní plochy (tuhá jednotka přišroubovaná v mnoha bodech), poddajná jim ponechá tuhost (jednotka na
  poddajném panelu). Obojí se v modelech kosmických konstrukcí používá, volbu dělá uživatel.
- Hmota RBE3 je plný blok přes uzly ploch; velikost je omezena na 6000 stupňů volnosti (asi 2000 uzlů).

### Vnitřní postup
- Bod = zadané těžiště, nebo plošné těžiště ploch.
- `model_check` uvádí hmotové vlastnosti s bodovými hmotami (R^T M R) a porovná je se součtem integrace prvků
  a R^T M_b R bloků.
- Soustředěná hmota (explicitní dynamika): tuhý blok přesně, blok RBE3 pravidlem HRZ po složkách (jeho rotační
  setrvačnost se tam ztratí).

### Kontroly
- Hmotnost <= 0, tenzor setrvačnosti, který není pozitivně semidefinitní: `SchemaError`.
- Dva tuhé prvky na stejných uzlech: `ConstraintError`.

### Ověření
- `tests/test_masses.py::test_point_mass_adds_to_the_bounce_and_its_inertia_to_the_yaw` (tuhá i poddajná): svislá
  frekvence sqrt(k A / (m_těleso + m)) a frekvence stáčení sqrt(k I_p / (J_těleso + J_z)) na 1e-4.
- `test_gravity_on_a_point_mass_reaches_the_support` (obě): reakce = tíha na 1e-10.
- `test_model_check_with_a_rigid_point_mass_and_springs`: hmotnost a těžiště kontroly modelu.
- `test_lumped_mass_keeps_the_point_and_surface_masses`.

### Zdroje
1. MSC Nastran Quick Reference Guide, CONM2, RBE2, RBE3. (neověřeno)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook, 2013 (jednotky jako hmoty). (neověřeno)

## surface_mass

### Účel
Hmota bez tuhosti rozložená po plochách: nátěr, tepelné přikrývky, kabeláž, součástky rozetřené po panelu
(nekonstrukční hmota, NSM v Nastranu).

### Metoda
Pro každou plochu tri6 M_e = mu int N^T N dA (x I3) (`integrate.face_mass`), mu = hmota na plochu, nebo celková hmota /
plocha ploch. Konzistentní bloky hmotnosti na stupních volnosti ploch; rovnoměrné zrychlení nebo rotace je zatíží
M_e a(x).

### Proč tato volba
- Konzistentní hmota plochy zachová přesné rozložení hmoty pro tuhé pohyby a statické momenty (těžiště).
- Zvýšení hustoty dílu by přidalo hmotu do celého objemu a posunulo těžiště.

### Vnitřní postup
- Soustředěná hmota: HRZ po složkách (diagonála bloku přeškálovaná na jeho translační hmotnost).

### Kontroly
- Ani jedna, nebo obě hodnoty (hmota na plochu a celková hmota); hmotnost <= 0: `SchemaError`.

### Ověření
- `tests/test_masses.py::test_surface_mass_in_gravity_and_in_the_model_check`: reakce při 1 g a hmotnost a těžiště
  kontroly modelu na 1e-10.

### Zdroje
1. MSC Nastran Quick Reference Guide, PSHELL NSM, NSM1. (neověřeno)

## rotation

### Účel
Zatížení dílu, který se otáčí kolem osy: odstředivá síla a setrvačnost úhlového zrychlení (rotory, kotouče, ventilátory,
kola).

### Metoda
Zrychlení d'Alembertova zatížení v bodě x: a(x) = omega^2 r_perp - alpha e x r, r = x - c, r_perp = r - (r . e) e,
e = jednotková osa, c = bod osy, omega = 2 pi n / 60. Uzlové síly int N rho a(x) dV 64bodovým pravidlem konzistentní
hmoty (`integrate.body_force_field`; přesně, pole je lineární v x). Plošné hmoty: M_b a(x_uzlů); bodové hmoty: viz
`point_mass`.

### Proč tato volba
- Lineární statika s tuhostí dílu v klidu: bez vyztužení napětím a bez změkčení rotací. U tenkých rychlých rotorů
  (lopatky) tyto jevy mění frekvence a potřebují nelineární (předpjatou) analýzu.
- Čtyřbodové pravidlo tuhosti integruje lineární pole nepřesně, pravidlo hmoty přesně.

### Vnitřní postup
- `parts` omezí otáčející se díly; hmoty mimo síť se zatíží, jen když se otáčejí všechny díly.
- Hmoty nosníků šroubů nedostanou zatížení od rotace.

### Kontroly
- Nulové otáčky a nulové úhlové zrychlení nebo nulová osa: `SchemaError`.

### Ověření
- `tests/test_loads.py::test_rotation_resultant_is_m_omega2_r_cg_and_the_moment_is_minus_J_alpha`: výslednice a moment na
  1e-12.
- `test_rotating_bar_reaction_and_tip_displacement`: reakce na 1e-12, posuv konce rho omega^2 L^3 / (3 E) na 1 %.
- `test_rotation_loads_a_point_and_a_surface_mass`.

### Zdroje
1. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání, 1970, rotující kotouče. (neověřeno)

## hydrostatic_pressure

### Účel
Tlak kapaliny v klidu na smáčené plochy (nádrže, hráze, ponořené díly).

### Metoda
p(x) = p_s + rho_f |g| max(0, (x - x_s) . g / |g|), x_s = bod volné hladiny, p_s = tlak nad ní; uzlové síly tlakového pole
šestibodovým pravidlem plochy (`integrate.pressure_field`), kladný = do tělesa.

### Proč tato volba
- Tlak je lineární v hloubce, pravidlo plochy je tedy přesné na rovinných plochách, které hladinu neprotínají. Plocha,
  která ji protíná, nese oříznuté pole přibližně (chyba je jen v plochách u hladiny).

### Vnitřní postup
- Směr tíhy určuje „dolů“; výchozí je -z.

### Kontroly
- Hustota kapaliny <= 0 nebo nulová tíha: `SchemaError`.

### Ověření
- `tests/test_loads.py::test_linear_and_hydrostatic_pressure_resultants`: výslednice na napůl zaplavené stěně na 1e-12
  (hladina na hraně prvků).

### Zdroje
1. Libovolná učebnice hydrostatiky: F = rho g h_c A.

## pressure

### Účel
Tlak na plochy, rovnoměrný nebo lineárně proměnný v prostoru (gradient), kladný = do tělesa.

### Metoda
p(x) = value + gradient . (x - origin); uzlové síly int N (-p n) dA šestibodovým pravidlem plochy.

### Proč tato volba
- Lineární pole pokryje klínové rozložení tlaku (ohyb stěny kapalinou bez volné hladiny, linearizované zatížení
  prouděním).

### Vnitřní postup
- Nulový gradient použije vzorec pro rovnoměrný tlak.

### Kontroly
- Jen kontroly schématu.

### Ověření
- `tests/test_loads.py::test_linear_and_hydrostatic_pressure_resultants`; `tests/test_remote.py` (Lamého trubka).

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014, konzistentní vektory zatížení. (neověřeno)

## bearing_load

### Účel
Radiální síla na válcovou plochu: díra zatížená čepem nebo šroubem, hřídel v sedle ložiska.

### Metoda
Tlak p0 max(0, s cos theta) na plochách, theta = úhel mezi radiálním směrem a silou (kolmou k ose), s = +1 nebo -1 =
polovina, jejíž tlak má výslednici ve směru F (díra: strana, kam síla míří; hřídel: druhá strana). p0 = |F| / složka
síly jednotkového tvaru ve směru F. Osa se proloží plochami, nebo ji určí válcový souřadný systém.

### Proč tato volba
- Kosinové rozložení je klasický model čepu v díře s malou vůlí; skutečný styk potřebuje kontaktní analýzu.
- Výslednice je přesně F, moment k ose je nulový.

### Vnitřní postup
- Plochy, které protínají okraj zatížené poloviny, nesou část zatížení i v uzlech za ním (konzistentní síly).

### Kontroly
- Osová složka síly (nad 1e-6 |F|): `DiscretizationError`.
- Plochy, které nenesou tlak ve směru F, plochy, které nejsou válec: `DiscretizationError`.

### Ověření
- `tests/test_loads.py::test_bearing_load_has_the_force_and_loads_one_half` (díra i hřídel): výslednice F na 1e-12.

### Zdroje
1. W. D. Pilkey, D. F. Pilkey: Peterson's Stress Concentration Factors, 3. vydání, 2008, oka zatížená čepem. (neověřeno)

## force

### Účel
Celková síla na plochy, na geometrické křivky (hrany) nebo na geometrické body; podpory (`fixed`, `displacement`) berou
stejné výběry. Křivky a body pocházejí ze sítě: prvky line3 každé křivky a uzel každého bodu (`Mesh.edges`, `edge_id`,
`vertex_node`, `vertex_id`; výběr je jmenuje v `edges` a `points`).

### Metoda
- Plochy: plošné zatížení F / A, uzlové síly int N t dA (šestibodové pravidlo plochy).
- Křivky: síla na délku F / l, uzlové síly int N t dl tříbodovým Gaussovým pravidlem na line3 (`integrate.line_traction`;
  přesně pro přímé a parabolické hrany).
- Body: F / (počet bodů) v uzlu každého bodu.

### Proč tato volba
- Rozdělení podle plochy nebo délky je to, co uživatel míní celkovou silou na množinu; konzistentní uzlové zatížení zachová
  přesnou výslednici i na zakřivené geometrii.
- Gmsh ponechá křivky a body geometrie jako 1D a 0D prvky sítě druhého řádu; síť je jen uloží.

### Vnitřní postup
- Výběr s `edges` nebo `points` bere plochy, jen když jsou zadané i `faces`; `plane` a `box` filtrují i křivky (všechny
  3 uzly) a body.
- Prvek, který potřebuje plochy (tlak, vzdálená zatížení, pružiny), výběr křivek nebo bodů odmítne.
- Klíč mezipaměti sítí obsahuje `MESH_FORMAT` = 2: sítě vytvořené před ukládáním křivek se vytvoří znovu.
- Síla v bodě nebo na čáře objemového tělesa je singularita: posuv tam roste se zjemněním sítě a napětí není výsledek;
  výsledkem jsou reakce a vzdálené pole.

### Kontroly
- Výběr, jehož křivky nebo body nejsou v síti: `DiscretizationError` a kontrola nastavení `selection_empty`.
- Síla na výběru s křivkami i body: `DiscretizationError`.

### Ověření
- `tests/test_edge_point.py::test_box_curves_and_points_and_the_rules`: délky křivek na 1e-12, pravidlo kvádru, body.
- `test_force_on_a_curve_and_on_points_has_the_resultant`, `test_a_beam_held_on_an_edge_and_two_points` (rovnováha 1e-10).
- `test_gmsh_mesh_has_the_curves_and_points_of_a_box` (pomalý): 12 křivek správných délek a 8 rohů z Gmsh.

### Zdroje
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual, typy prvků 8 (tříuzlová úsečka) a 15 (bod). https://gmsh.info/doc/texinfo/gmsh.html

## cyclic_symmetry

### Účel
Sektor tělesa, který se N-krát opakuje kolem osy (kotouč, příruba s N šrouby, ventilátor): zatížení a tvary kmitů,
které se opakují v každém sektoru (nodální průměr 0), na 1/N modelu.

### Metoda
Uzly horní řezné plochy pootočené zpět o úhel sektoru 2 pi / N kolem osy se promítnou na dolní řeznou plochu: nejbližší
bod jejích ploch tri6 Gaussovou-Newtonovou iterací v lokálních souřadnicích (`kernel/surface.py`, 8 nejbližších ploch
a každá další, která může být blíž, každý krok do minima přes trojúhelník). Každá složka horního uzlu sleduje pootočený posuv dolní plochy v tom místě:
u_h = R sum N_i u_i, R = otočení o úhel sektoru (Rodrigues). Rovnice se eliminují stejně jako tuhé plochy. Uzel na ose
leží na obou plochách: u = R u ponechá jen osový pohyb, jeho dvě složky kolmé k ose se proto drží (`Context.fix_local`).

### Proč tato volba
- Promítnutí tvarovými funkcemi dolní plochy nepotřebuje shodné sítě na obou řezech (Gmsh je bez periodického síťování
  nevytvoří).
- Eliminace ponechá soustavu symetrickou a pozitivně definitní.

### Vnitřní postup
- Sektor se stále volně otáčí kolem osy: statická analýza potřebuje podporu proti tomuto otočení.
- Modální analýzy dají jen tvary nodálního průměru 0; ostatní nodální průměry potřebují komplexní vazby.
- Složka horního uzlu, kterou drží podpora, zůstane držená (varování je spočítá).

### Kontroly
- Pootočený horní uzel dál než 1e-3 x velikost modelu od dolní plochy (chybná osa nebo počet sektorů):
  `DiscretizationError`.
- Dolní a horní plocha se společnými uzly mimo osu: `DiscretizationError`.

### Ověření
- `tests/test_cyclic.py::test_projection_onto_curved_faces_reproduces_the_points`.
- `test_a_rotating_ring_sector_with_cyclic_symmetry_equals_the_symmetric_one`: čtvrtina rotujícího prstence (rovinná
  deformace) se rovná rovinnému kotouči na 1 % a modelu s posuvnými podporami na řezech; horní plocha je R x dolní
  plocha na 1e-12.
- `test_a_wrong_sector_count_is_refused`.

### Zdroje
1. O. C. Zienkiewicz, F. C. Scott: On the principle of repeatability and its application in analysis of turbine and pump
   impellers. Int. J. Numer. Methods Eng. 4 (1972) 445-448. (neověřeno)
