# Metody jádra

Jádro (`feab/kernel/`) je vlastní kód FEAB: referenční prvky, sestavení, integrace zatížení, dopočet napětí,
vedení tepla, hmota a rozhraní k řešiči. Neobsahuje řešič soustav rovnic ani řešič vlastních čísel.
Funkce jádra se překládají pomocí numba (`cache=True`) a běží v jednom vlákně v pevném pořadí.

## tet10

### Účel
Prvek tet10 je jediný objemový prvek vlastního jádra (sítě hex20 / wedge15 počítá CalculiX, viz `hex20`). Nese strukturální analýzy (3 stupně volnosti v uzlu)
a tepelné analýzy (1 stupeň volnosti v uzlu).

### Metoda
Deset uzlů v pořadí CalculiX C3D10: rohy 0-3, středové uzly 01, 12, 20, 03, 13, 23.
S u = 1 - r - s - t jsou tvarové funkce kvadratické Lagrangeovy funkce:
roh N = u (2u - 1), r (2r - 1), s (2s - 1), t (2t - 1); střed hrany N = 4ur, 4rs, 4su, 4ut, 4rt, 4st.

Integrační pravidla (`feab/kernel/elements.py`):
- Tuhost, vodivost, objemová síla, teplotní síla, napětí: 4 Gaussovy body s barycentrickými souřadnicemi
  (a, b, b, b) a jejich permutacemi, a = 0.5854101966249685, b = 0.1381966011250105, váha každého 1/24.
  Pravidlo je přesné do stupně 2 [1]. B je na přímém tet10 lineární, takže B^T C B (stupeň 2) se integruje přesně.
- Hmota a tepelná kapacita: 64 bodů z Gaussova-Legendreova pravidla 4 x 4 x 4 na krychli, převedeného na čtyřstěn
  kolapsovým (Duffyho) zobrazením (a, b, c) -> (a, b (1 - a), c (1 - a)(1 - b)) s jakobiánem (1 - a)^2 (1 - b) ve vahách [4, 5].
  Pravidlo je přesné do stupně 2n - 3 = 5. N_i N_j přímého tet10 má stupeň 4, takže hmota je přesná.
- Povrch (tri6): šestibodové pravidlo stupně 4 (Dunavant) [6].

Pružnost (`iso_C`): izotropní C v pořadí Voigt xx yy zz xy xz yz s inženýrskými smykovými deformacemi,
lambda = E nu / ((1 + nu)(1 - 2 nu)), mu = E / (2 (1 + nu)).

### Proč tato volba
- Čtyřbodové pravidlo je pravidlo CalculiX C3D10 [2]. Výsledky FEAB a CalculiX na stejné síti lze přímo porovnat.
- Kvadratický čtyřstěn automaticky vysíťuje každé těleso z CAD a v ohybu se nezamyká.
- Vyšší pravidlo pro tuhost by na přímých prvcích nic nezlepšilo a změnilo by srovnání s CalculiX.
- Kolapsované Gaussovo pravidlo se snadno vytvoří pro libovolný řád. Symetrická pravidla s méně body existují, ale nejsou potřeba.

### Vnitřní postup
- Matice prvku se tvoří bod po bodu v numba (`element_K`, `element_B`); inverze jakobiánu 3 x 3 je explicitní.
- U zakřivených prvků (středové uzly na zakřivených plochách) se det J mění. Pravidla pak nejsou přesná; chyba klesá s velikostí prvku.
- det J se kontroluje jen ve 4 Gaussových bodech. Hlásí se nejmenší hodnota ze všech prvků.

### Kontroly
Nejmenší det J <= 0 v Gaussově bodě: `ElementError` „inverted or degenerate element“.

### Ověření
- `tests/test_static.py::test_uniform_tension_is_exact`: patch test, posuvy s rtol 1e-9, napětí s 1e-9, smyková napětí pod 1e-8.
- `tests/test_static.py::test_cantilever_tip_deflection`: Timošenkův průhyb nosníku na 2 % se dvěma prvky po výšce.
- `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact`: celková hmota s 1e-12.

### Zdroje
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání. Butterworth-Heinemann, 2013. (neověřeno)
2. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, oddíl „Ten-node tetrahedral element (C3D10)“. https://www.dhondt.de/ccx_2.22.pdf
3. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
4. M. G. Duffy: Quadrature over a pyramid or cube of integrands with a singularity at a vertex. SIAM Journal on Numerical Analysis 19 (6), 1260-1262, 1982.
5. A. H. Stroud: Approximate Calculation of Multiple Integrals. Prentice-Hall, Englewood Cliffs NJ, 1971 (kónická součinová pravidla).
6. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21, 1129-1148, 1985.

## hex20

### Účel
Kvadratické šestistěny (CalculiX C3D20R nebo C3D20) a klíny (C3D15) pro díly, které lze síťovat strukturovaně (bloky,
vysunutí, rotace bloku). Berou je jen analýzy, které počítá CalculiX: `static` a `modal` (řešené v CalculiXu místo
vlastního jádra) a `nonlinear_static`. Vlastní jádro zůstává jen tet10.

### Metoda
Nastavení sítě `element` = "hex20" (výchozí "tet10"; `hex_full_integration` true = C3D20). Podproces Gmsh
(`feab/mesh/worker.py`, `structure`) udělá každý objem transfinitní: 6 čtyřstranných stěn dá šestistěny, 2 trojstranné
a 3 čtyřstranné stěny dají klíny (trojúhelník má zdegenerovaný roh, jeho dvě křivky v tom rohu a v odpovídajícím rohu
druhého trojúhelníku dostanou stejný počet uzlů). Počet uzlů křivky plyne z velikosti prvku (`size`, `part_sizes`);
protilehlé křivky čtyřstranné stěny mají jeden počet (union-find, vyhrává největší). Druhý řád neúplný (serendipity):
20uzlové šestistěny a 15uzlové klíny, na stěnách 8uzlové čtyřúhelníky.

Pořadí uzlů: středové uzly 8..19 hex20 v Gmsh leží na hranách 01 03 04 12 15 23 26 37 45 47 56 67, v CalculiX C3D20 na
01 12 23 30 45 56 67 74 04 15 26 37; prism15 v Gmsh má 01 02 03 12 14 25 34 35 45, C3D15 01 12 20 34 45 53 03 14 25.
Síť ukládá pořadí CalculiX (`GMSH_TO_CCX_HEX`, `GMSH_TO_CCX_WEDGE`); rohy jsou stejné. Pořadí CalculiX je i pořadí VTK
(typy 25, 26), které používá `export_results`.

Zatížení zůstávají konzistentní uzlové síly FEAB (*CLOAD): stěny quad8 Gaussovým pravidlem 3 x 3, trojúhelníkové konce
klínů pravidlem 6 bodů, objemové síly Gaussem 3 x 3 x 3 (hex20) a 6 x 3 body (wedge15) (`feab/kernel/integrate.py`,
tvarové funkce v `feab/kernel/elements.py`, derivace komplexním krokem).

### Proč tato volba
- Strukturovaná síť hex20 nese ohyb s menším počtem uzlů než tet10 a dává hladká napětí v tenkých stěnách.
- Prvky má CalculiX, takže FEAB nepíše vlastní tuhost šestistěnu; vstupní soubor, zatížení, reakce a kontrola rovnováhy
  jsou stejné jako u tet10.
- Žádná smíšená síť tet / hex: stěna quad8 nenaváže na stěnu tet10 bez pyramid a ty CalculiX nemá.
- Vlastní transfinitní nastavení (místo `setTransfiniteAutomatic` z Gmsh, které 5stěnné objemy přeskočí) dá i klíny
  a pojmenuje objem, který strukturovat nejde.

### Vnitřní postup
- `Mesh.cells` (c, 20): řádky hex20, řádky wedge15 doplněné -1; `Mesh.quads` (k, 8): stěny quad8 orientované ven, konce tri6
  doplněné -1; tets a tris jsou prázdné. `Mesh.surface` dává stěny obou druhů výběrům, zatížením i zobrazení (quad8 se kreslí
  jako 6 lineárních trojúhelníků).
- `static.solve` / `modal.solve` sítě hex jdou do `feab/analyses/_hex.py`: lineární vstup
  `feab/backends/calculix/deck.py`, U a RF z .dat, uzlová napětí z .frd, vlastní kontrola rovnováhy. Participační faktory
  a efektivní hmoty modální analýzy používají soustředěné uzlové hmoty (odhad; frekvence a tvary jsou z ccx).
- Odmítnutí vždy na jednom místě: typy analýz bez `HEX20` (`feab.discrete.build`, schopnost "hex20") a příkazy
  registrované s `@command(tet10=True)` (odhad chyby, adaptivní a lokální zjemnění, konvergence, cesty, síly v řezu,
  posouzení trhliny, šroubů a svarů, křížová kontrola) hlásí chybu, která říká, ať se použije síť tet10. Spoje (šrouby,
  svary, kontakty, slepené plochy), zjemňovací koule, velikosti na plochách a otisky se na síti hex odmítnou.

### Kontroly
- Objem, který není 6stěnný ani 5stěnný blok: síťování skončí chybou "hex20 cannot structure volume N (part P)".
- Jiný typ prvku v objemu po síťování: stejný druh chyby.
- `Mesh.check`: doplnění jen ve doplňovaných sloupcích, čísla uzlů v rozsahu.

### Ověření
- `tests/test_hex20.py::test_node_orders_faces_and_measures_of_a_mixed_hex_wedge_mesh`: každý středový uzel v půli mezi
  rohy, se kterými ho páruje CalculiX, kladné objemy, objem a plocha povrchu na 1e-12, uzavřený povrch orientovaný ven,
  výslednice síly a tíhy přesně.
- `test_patch_test_of_a_distorted_hex20_block` (2 x 2 x 2 hex20, posunutý prostřední uzel) a `test_patch_test_of_wedge15_prism`:
  lineární posuv jednoosého tlaku na 1e-6, rovnoměrné napětí na 1e-4 (napětí ccx z .frd).
- `test_cantilever_box_hex20_vs_tet10_vs_beam_theory`: průhyb konce C3D20R a C3D20 proti tet10 do 2e-3 (naměřeno 1e-4),
  proti Timošenkovi do 2 % (naměřeno 0,8 %, vetknutý konec).
- `test_prism_of_wedges_vs_tet10`: trojboký hranol pod silou, tlakem a tíhou, do 5e-3 od tet10 (naměřeno 1,7e-4).
- `test_first_frequency_of_the_box_hex20_vs_tet10`: první čtyři frekvence do 2e-3 od tet10 (naměřeno 1e-4).

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, oddíly "Twenty-node brick element (C3D20)" a
   "Fifteen-node wedge element (C3D15)". https://www.dhondt.de/ccx_2.22.pdf
2. C. Geuzaine, J.-F. Remacle: Gmsh Reference Manual, oddíly "Node ordering" a "Transfinite meshes". https://gmsh.info/doc/texinfo/gmsh.html
3. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání. Butterworth-Heinemann, 2013 (prvky serendipity). (neověřeno)
4. J. R. R. A. Martins, P. Sturdza, J. J. Alonso: The complex-step derivative approximation. ACM Transactions on Mathematical Software 29 (3), 245-262, 2003.

## orthotropic_material

### Účel
Pružnost vláknových kompozitů, dřeva, válcovaných a tištěných materiálů: různé moduly ve třech navzájem kolmých osách
materiálu a souřadné systémy, které je natáčejí (používají je i podpory a zatížení v místních osách).

### Metoda
Souřadný systém (`Project.coordinate_systems`, `feab/kernel/csys.py`): počátek, osa z, osa x kolmá na z, y = z x x.
Pravoúhlý: stejné osy všude. Válcový: v bodě e_r od osy k bodu, e_theta = e_z x e_r, e_z; bod na ose bere za e_r osu x.

Ortotropní materiál (`Material.model = "orthotropic"`): E1 = `E`, E2, E3, nu12 = `nu`, nu13, nu23, G12, G13, G23 v osách
1 2 3 = x y z pravoúhlého souřadného systému `orientation` ('' = globální). Poddajnost v osách materiálu je
S11 = 1/E1, S22 = 1/E2, S33 = 1/E3, S12 = -nu12/E1, S13 = -nu13/E1, S23 = -nu23/E2, S44 = 1/G12, S55 = 1/G13, S66 = 1/G23
(Voigt 11 22 33 12 13 23, inženýrské smykové přetvoření), C = S^-1 [1]. S řádky R = osy materiálu v globálních souřadnicích
a T = transformací přetvoření eps_místní = T eps_globální je C_globální = T^T C T, takže energie eps^T C eps je v obou
osách stejná [2]. Vodivost: K_globální = R^T diag(k, k2, k3) R (0 = k).

### Proč tato volba
- Kód prvku už bere plnou matici 6 x 6 na materiál (`Ctab`): natočený ortotropní materiál je jen další položka tabulky
  a každá konstrukční analýza (statika, vlastní čísla, dynamika, vzpěr, únava) ho převezme beze změny.
- Jedna orientace na materiál drží data malá. Materiál podle válcového systému (navíjené trubky) by potřeboval C pro každý
  prvek; zatím se odmítne.
- Teplotní roztažnost zůstává izotropní (alpha): jádro teplotních sil bere jedno alpha na materiál.

### Vnitřní postup
- `feab.discrete.elasticity(project, material)` sestaví C_globální, `conductivity` matici 3 x 3 pro tepelné analýzy.
- Vstup CalculiXu zapíše anizotropní C jako `*ELASTIC, TYPE=ANISO` (21 konstant D1111 ... D2323 v pořadí Voigtova vektoru
  FEAB), soubor Nastranu jako MAT9 (G11 ... G66 v pořadí Nastranu x y z xy yz zx). Křížová kontrola tak porovnává stejnou matici.
- Skořepinové a 2D analýzy berou jen izotropní materiály (chyba jmenuje materiál).

### Kontroly
- S není pozitivně definitní (např. nu12^2 >= E1 / E2): `DiscretizationError` s podmínkami.
- Ortotropní materiál bez E, E2, E3, G12, G13, G23 > 0; orientace, která není pravoúhlý souřadný systém nebo neexistuje;
  x rovnoběžné se z: `SchemaError`.

### Ověření
- `tests/test_orthotropic.py`: stejné konstanty dají `iso_C` na 1e-12; členy poddajnosti; energie přetvoření se při
  náhodném natočení nemění; osa 1 podél globální y dá E1 podél y; rovnoměrný tah kvádru podél x a y s natočením i bez je
  přesný (patch test, rtol 1e-9); vodivost v osách materiálu; karty CalculiXu a Nastranu.
- `tests/test_orthotropic.py::test_orthotropic_static_and_modal_agree_with_calculix`: šikmo natočený materiál, statika
  a první dvě vlastní frekvence shodné s CalculiXem `*ELASTIC, TYPE=ANISO` na stejné síti.

### Zdroje
1. R. M. Jones: Mechanics of Composite Materials, 2. vydání. Taylor & Francis, 1999, kapitola 2. (neověřeno)
2. T. C. T. Ting: Anisotropic Elasticity. Oxford University Press, 1996, kapitola 2 (transformace matice pružnosti). (neověřeno)
3. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, *ELASTIC (TYPE=ANISO). https://www.dhondt.de/ccx_2.22.pdf

## temperature_dependent_material

### Účel
Vlastnosti materiálu, které se mění s teplotou (oceli nad 300 °C, hliník, plasty): E, nu, teplotní roztažnost, vodivost,
měrná tepelná kapacita a pevnosti Re, Rm jako tabulky v T, použité všude, kde analýza teplotu zná.

### Metoda
`Material.temperature_table` = řádky {T, E, nu, alpha, k, cp, Re, Rm}; prázdná buňka = vlastnost při té teplotě není zadaná.
Každá vlastnost má své vlastní body (řádky, které ji zadávají): mezi nimi lineárně, pod prvním a nad posledním konstantně
(konvence CalculiX a Abaqus [1]); vlastnost, kterou nezadává žádný řádek, je konstanta materiálu. Prázdná tabulka =
všude konstanty, stejný soubor projektu, klíč cache i postup řešení jako dřív (nic se neinterpoluje).

Teplotní roztažnost je sečnový součinitel od teploty bez napětí T_ref teplotního zatížení: eps_th = alpha(T) (T - T_ref)
(CalculiX `*EXPANSION, ZERO = T_ref` s počáteční teplotou T_ref [1]); hodnoty tabulky musí být sečnové od tohoto T_ref
(příručky je uvádějí od 20 °C).

Na prvku se vlastnosti vyhodnotí jednou pro každé teplotní pole při jeho objemové střední teplotě
T_e = -1/20 sum T_roh + 1/5 sum T_střed (přesně pro přímý tet10: int N_roh dV = -V/20, int N_střed dV = V/5).
- Statika (`static` na tet10): T = T_ref + dT zatěžovacího stavu; E(T_e), nu(T_e) dají C každého prvku, alpha(T_e) teplotní
  síly a napětí C (eps - alpha dT). Stavy jednoho teplotního pole sdílejí jednu tuhost; stav bez teplotního zatížení je při
  T_ref; další pole se řeší jedno po druhém.
- Ustálené vedení tepla: k(T_e) dělá vedení nelineárním. Picardova iterace se sečnovou maticí K(T) + H (filmy): T_n+1 =
  K(T_n)^-1 F, zapsaná jako Newtonova smyčka radiace (reziduum F - K(T) T, oprava K(T)^-1 r, zkracování kroku, stejné
  tolerance); s radiací si radiační část ponechá Newtonovu tečnou matici.
- Nestacionární vedení (implicitní): K(T) a rho cp každého prvku v každém kroku, cp jako entalpická sečna
  (H(T_n+1) - H(T_n)) / (T_n+1 - T_n), H = int cp dT přesně pro po částech lineární cp: každý krok uloží přesně změnu
  entalpie každého prvku (energetická bilance); Picard v každém kroku a stavu na M(T)/dt + theta K(T).
- Nestacionární vedení (explicitní, theta = 0): K(T), soustředěné rho cp(T) a -K_fc(T) g při teplotách prvků na začátku
  každého kroku, platné po všechny jeho dílčí kroky; stabilní krok z největšího k a nejmenšího cp každého materiálu v jeho
  tabulce (mez pro jakoukoli teplotu, které řešení dosáhne).
- CalculiX (lineární statika hex20 sítě, křížová kontrola, nonlinear_static): `*ELASTIC` (E, nu, T) a `*EXPANSION, ZERO=T_ref`
  (alpha, T) v bodech tabulky, `*INITIAL CONDITIONS` T_ref, `*TEMPERATURE` T_ref + dT; nonlinear_static: `*PLASTIC`
  (izotropní, kinematické i kombinované zpevnění, s `*CYCLIC HARDENING`) pro každý bod sloupce Re, tabulky přeškálované na
  Re(T) (CalculiX interpoluje data zpevnění v T [1]).
- Modální analýza, vzpěr (`_temperature.at_nodes`): připojený statický základní stav řešený s teplotně závislými materiály
  dá E(T), nu(T), alpha(T) každého prvku při teplotě jeho zatěžovacího stavu: K, M, K_G i napětí předpětí jako ve statice.
  Tvary kmitů nesou teplotu uzlů (`ModalResults.T`) do harmonic, random_vibration a response_spectrum, které sestaví K
  (statickou opravu) i napětí se stejným E(T). Modální analýza bez základního stavu: nastavení `material_temperature`
  (všechny díly při jedné teplotě, `_temperature.uniform`: Ctab po materiálech, i pro hex20 v CalculiX).
- Skořepiny (`shell_static`, `shell_modal`, vlastní řešič i CalculiX) a `twod_modal`: nastavení `material_temperature` [°C]
  (Ctab po materiálech při této teplotě, bez teplotního přetvoření: skořepiny teplotní zatížení nemají). Vrstvy laminátů a
  pruty rámu si ponechají konstanty (varování).
- `twod_static` s `twod_temperature`: ohřáté díly při T_ref + dT, ostatní při T_ref (nastavení `T_ref`, výchozí 20 °C); pro
  každé různé dT jedno řešení se zdvojenými materiály (neohřáté / ohřáté), E, nu a sečnové alpha z tabulek; oba řešiče
  (`_twod.by_temperature`).
- transient, explicit_dynamics s teplotním zatížením: E, nu, alpha každého materiálu při T_ref (pole se mění v čase a
  nevyhodnocuje se), s varováním.
- Posudky při teplotách uzlů výsledku (`results_api.node_temperatures`: T_ref + dT, nebo jednotná teplota materiálu):
  `safety_rows` (panel výsledků, zpráva, MCP), `plasticity_assessment` (E(T) pro křivku Neuber / Glinka), `margins` (Re(T),
  Rm(T) každého uzlu, řádek v uzlu nejmenší rezervy; skládané jednotkové stavy a kombinace: nejteplejší z jejich stavů),
  `assess_welds` (f_u, f_y = nejmenší Rm(T), Re(T) na liniích svaru přes posuzované stavy; zadané f_u, f_y a třída
  přídavného materiálu zůstávají), únava ze statického zdroje (Rm(T) nejteplejšího posuzovaného stavu v uzlu: korekce
  středního napětí, odhad S-N S_D = 0,5 Rm(T), odhad deformační životnosti z Rm(T), E(T)).
- Uzlové síly a napětí, které z U znovu sestaví posudky šroubů a svarů, vnitřní síly řezu a odhad ZZ, používají C a alpha
  řešení (`temperature.result_elasticity`).

Pokrytí (kde je teplota známa, tabulky se vyhodnotí; jinak varuje výsledek i `check_setup`):

| Analýza / posudek | Teplota | Vlastnosti |
|---|---|---|
| static, nonlinear_static (tet10, hex20) | teplotní zatížení T_ref + dT | E, nu, alpha po prvcích / CalculiX po T; zpevnění Re(T) |
| heat, transient_heat (implicitní, explicitní) | řešení | k(T), cp(T) |
| modal, buckling | připojený statický základní stav; modal: nastavení material_temperature | E, nu, alpha po prvcích |
| harmonic, random_vibration, response_spectrum | modální báze (`ModalResults.T`) | E, nu po prvcích |
| shell_static, shell_modal, twod_modal | nastavení material_temperature | E, nu po materiálech |
| twod_static | twod_temperature + nastavení T_ref | E, nu, alpha po stavech a dílech |
| transient, explicit_dynamics | T_ref teplotního zatížení | E, nu, alpha při T_ref (varování) |
| řádky bezpečnosti, plasticita, margins, svary, únava (statický zdroj) | teploty uzlů výsledku | Re(T), Rm(T), E(T) |
| bez teplotního stavu, topology, arc_length, rámy, třídy pevnosti šroubů, vrstvy, pruty | žádná | konstanty (varování) |

### Proč tato volba
- Střední hodnota prvku místo Gaussových bodů: jedno C na prvek zapadá do stávajících jader (`Ctab` indexované po prvcích,
  teplotní síly a dopočet napětí beze změny), chyba je chybou po prvcích konstantní vlastnosti a klesá s velikostí prvku
  (Kirchhoffova deska: 0,6 % se 4, 0,16 % s 10 prvky).
- Picard místo Newtona pro k(T): přesná tečná matice k(T_e) přidá nesymetrické členy, řešič rozkládá symetrické matice.
  Picard zachová strukturu i symbolickou analýzu; konverguje lineárně (asi 10 iterací pro k, které se v rozsahu zdvojnásobí).
- Entalpická sečna pro cp(T): kapacita jen při T_n+1 by energii kroku nezachovala.

### Vnitřní postup
- `feab/kernel/temperature.py`: `property_at`, `enthalpy`, `secant_cp`, `element_mean`, `element_elasticity`,
  `element_conductivity` (čistý NumPy).
- `feab.discrete.build` vloží tabulky a konstanty do `dm.info` (`temperature_tables`, `material_constants`), když má materiál
  tabulku: strukturní analýza vždy (s teplotním zatížením i `arrays["T_ref"]`, jedno T_ref všech teplotních zatížení
  analýzy; typ bez schopnosti "temperature_field" dostane Ctab při T_ref; bez teplotního zatížení varování o konstantách,
  které `feab/analyses/_temperature.py` odstraní, když stav přijde), vedení tepla se sloupcem k, nestacionární vedení s k
  nebo cp. Bez tabulky se nepřidá nic (stejný model, soubor i klíč cache).
- `feab/analyses/static.py` (`_by_temperature`), `heat.py` (`Conduction`, `_solve_radiation` s `cond`),
  `transient_heat.py` (`_implicit_radiation` s `cond`), `feab/backends/calculix/deck.py` (`temperature_cards`,
  `reference_temperature`), `nonlinear.py` (`plastic_temperatures`), `feab/app/results_api.py` (`node_temperatures`,
  `safety_rows`), `feab/post/plasticity.py` (`at_temperature`), `feab/analyses/_temperature.py` (`at_nodes`, `uniform`,
  `settle`, `coverage`), `buckling.attach`, `modal.attach`, `_response.attach`, `_twod.by_temperature`, `heat.Conduction`
  (`bounds`, `explicit`), `fatigue._at_temperature`, `feab/post/margins.py` (`part_margins` s `at_nodes`),
  `weld_assessment.strengths`, `bolt_assessment.CaseState`, `feab/app/checks.py` (kód `temperature_table`).
- Nepokryto (s varováním): předepsané teploty s časovou křivkou a explicitní schéma s radiací k(T) / cp(T) odmítnou (chyba);
  více teplotních polí se šrouby, pružinami nebo kombinacemi zatížení (chyba); pole v nestacionární / explicitní dynamice
  (hodnoty při T_ref); pevnosti tříd šroubů, vrstev laminátu a prutů rámu; smykové parametry kritické roviny deformační
  životnosti (sigma_y = Re); deck CalculiX pro vedení tepla neexistuje (*CONDUCTIVITY / *SPECIFIC HEAT se nepíší);
  knihovna materiálů má jen konstanty.

### Kontroly
- `SchemaError`: teploty nerostou, E, k nebo cp nejsou kladné, nu mimo -0,99 .. 0,4999, řádek bez vlastnosti, E nebo nu
  ortotropního materiálu, sloupec k / cp bez kladné konstanty k / cp.
- `DiscretizationError`: teplotní zatížení s různými T_ref v jedné analýze; více teplotních polí zároveň se šrouby,
  pružinami nebo kombinacemi zatížení; nastavení material_temperature, které není číslo. Modální analýza: nastavení spolu se
  základním stavem s teplotně závislými materiály. Posudky šroubů a svarů odmítnou posuzované stavy různých teplotních polí.
- Varování (info výsledku a `check_setup` s kódem `temperature_table`): materiál s tabulkou tam, kde analýza bere konstanty
  nebo hodnoty při T_ref, i s důvodem.
- Kontroly rovnováhy a tepelné bilance analýz platí pro vyhodnocené vlastnosti (relativně 1e-6 / 1e-10).

### Ověření
- `tests/test_temperature_dependent.py`: interpolace po sloupcích a za konci, přesná entalpie a střední hodnota prvku;
  prázdná tabulka = stejný soubor, klíč cache i postup; tabulka rovná konstantám dá výsledky konstant; ustálená deska
  s k = k0 (1 + beta T) proti Kirchhoffovu řešení (0,16 % s 10 prvky, tok 1 %); nestacionární úloha s cp(T) proti
  entalpické bilanci zpětného Eulera (1e-4); volná tyč alpha_sec(T) (T - T_ref) L přesně, sevřená tyč -E(T) alpha(T) dT
  přesně pro každé pole; tyč s lineární teplotou proti 1D integrálu (1 %); týž model v CalculiX (U 1e-7, von Mises 1e-5);
  Re(T), Rm(T) v řádcích bezpečnosti a v posudku plasticity.
- `tests/test_temperature_coverage.py`: ohřátá tyč na rovinách symetrie - modální frekvence ze základního stavu = frekvence
  konstantního E(320) (1e-6), poměr sqrt(E(T) / E) (1e-6), nastavení material_temperature totéž (1e-9); ohřátý sloup se
  sevřenou patou - součinitel vzpěru = součinitel E(320) (1e-6); harmonická analýza nad ohřátou bází = nad bází konstantního
  E(320) (von Mises 1e-5); explicitní dynamika při T_ref; konzolový skořepinový pás (vlastní řešič i CalculiX) při 320 °C =
  E(320) (1e-6), Re(T) v řádcích bezpečnosti; sevřený 2D pás (oba řešiče) sigma = -E(T) alpha(T) dT / (1 - nu) pro každý
  stav (1e-4), twod_modal poměr sqrt(E(T) / E) (1e-6); margins s Re(T), Rm(T) přesně, ZZ eta < 1e-6 pro rovnoměrné
  teplotní napětí (C řešení); pevnosti svaru při teplotách svaru; odhad S-N únavy z Rm(T); explicitní proti Crank-Nicolsonovu
  nestacionárnímu vedení s k(T), cp(T) (1 % ohřátí); kombinované zpevnění po teplotách v decku; varování a prázdná tabulka =
  tytéž výsledky bit po bitu.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, *ELASTIC, *EXPANSION (ZERO), *PLASTIC, *INITIAL CONDITIONS. https://www.dhondt.de/ccx_2.22.pdf
2. M. N. Ozisik: Heat Conduction, 2. vydání. Wiley, 1993, kapitola 11 (Kirchhoffova transformace). (neověřeno)
3. EN 1993-1-2: Navrhování ocelových konstrukcí, navrhování konstrukcí na účinky požáru, 3.2 (teplotně závislé E, fy, alpha, k, cp oceli). (neověřeno)

## constraint_elimination

### Účel
Sestavení vytvoří matici tuhosti (nebo vodivosti) jen pro volné stupně volnosti. Podpory nejsou samostatné rovnice.

### Metoda
Stupně volnosti se dělí na volné (f) a vázané (c). S předepsanými hodnotami g ve vázaných stupních volnosti je soustava
K_ff u_f = F_f - K_fc g.
Člen K_fc g přechází na pravou stranu prvek po prvku. Matice se ukládá jako horní trojúhelník K_ff v CSR
(řádek <= sloupec, seřazené sloupce, indexy int32).

### Proč tato volba
- Matice zůstává symetrická pozitivně definitní a menší než celá matice.
- Lagrangeovy multiplikátory by soustavu udělaly indefinitní; ve FEA Studiu potřeboval rslab pro takové soustavy zvláštní nastavení.
- Penalta by změnila podmíněnost a přesnost reakcí.
- Horní CSR je dolní CSC, který rslab čte bez kopie.

### Vnitřní postup
1. `free_numbering`: -1 pro vázaný stupeň volnosti, jinak index mezi volnými ve vzestupném pořadí.
2. `node_pattern`: horní graf uzlů ze všech dvojic uzlů prvků.
3. `dof_pattern`: horní CSR volných stupňů volnosti (`ncomp` = 3 strukturální, 1 teplo).
4. `assemble_K`: prvky ve vzestupném pořadí v jednom vlákně; každá položka se najde binárním hledáním ve svém řádku.
   Stejná síť dá stejnou matici bit po bitu.
5. Celá matice K se nikdy nesestaví. Reakce pocházejí z vnitřních sil dopočtu.

Stupeň volnosti držený dvěma podporami patří první z nich (`Context.fix`); druhá podpora v něm nemá reakci.
Existují jen nulové nebo konstantní předepsané hodnoty. Vazbové rovnice mezi uzly (tuhá tělesa šroubů) se
eliminují stejným pravidlem prvek po prvku: viz `rigid_body_elimination`.

### Kontroly
- Strukturální analýza bez podpory se odmítne, kromě typů, které přijímají volné těleso (`modal`).
- Tepelná analýza bez předepsané teploty a bez přestupu se odmítne (úroveň teploty není určena).
- Singulární K_ff se zastaví v rozkladu (kontrola inerce).

### Ověření
- `tests/test_static.py::test_assembly_is_deterministic`: dvě sestavení jsou shodná bit po bitu.
- `tests/test_static.py::test_prescribed_displacement_and_two_cases`: napětí z předepsaného posuvu s rtol 1e-9.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014. (neověřeno)
2. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 krok 1b: eliminace místo Lagrangeových multiplikátorů); ne publikace.

## rigid_body_elimination

### Účel
Vazbové rovnice mezi uzly: závislý stupeň volnosti sleduje jiné stupně volnosti. Prvním použitím je tuhá dosedací
plocha šroubu. Rovnice se eliminují (master-slave), takže soustava zůstává symetrická pozitivně definitní.

### Metoda
- Závislý stupeň volnosti: u_d = sum_k a_dk u_k + c_d. Řídicí stupně volnosti jsou volné stupně volnosti sítě, vázané
  stupně volnosti sítě (jejich hodnota g přechází do posunu c) nebo stupně volnosti přídavných uzlů.
- Přídavné uzly jsou body mimo síť. Číslují se za uzly sítě a jsou vždy volné.
- S u = T w + c je redukovaná soustava T^T K T w = T^T (F - K c) [1, 2].
- Tuhé těleso: každý uzel plochy sleduje u = u_ref + theta x (x - p) dvojice přídavných uzlů v bodě p
  (posuv u_ref, natočení theta): tři řádky na uzel, tři řídicí stupně volnosti na řádek.
- Nosníkové prvky na přídavných uzlech (bloky 12 x 12, stupně volnosti u_a, theta_a, u_b, theta_b) se přičtou do redukované matice.
- Tuhá hmota na dvojici přídavných uzlů (`constraints.rigid_mass`): těleso o hmotnosti m s těžištěm v p + r a
  setrvačností J_cg má hmotnost 6 x 6 m A^T A + diag(0, J_cg), A = [I, -[r]x] (u_cg = u_ref + theta x r; přesné pro tuhé
  těleso). Šroub tak vloží svou hlavu, matici a podložky do bloku hmotnosti svého nosníku.
- Roztahující se tuhé těleso (`Builder.rigid_body(alpha=)`): v zatěžovacím případu se změnou teploty uzly sledují
  u = u_ref + theta x (x - p) + alpha dT_mean (x - p). Člen je posun případu c_case závislých stupňů volnosti
  (`Builder.thermal_offsets`): u = T w + c + c_case, pravá strana T^T (F - K c - K c_case).

### Proč tato volba
- Lagrangeovy multiplikátory dělají soustavu indefinitní. Ve FEA Studiu rslab takovou soustavu rozložil jen se zvláštním nastavením.
- Penalta mění podmíněnost a přesnost a její hodnota je odhad.
- Eliminace soustavu zmenší a drží jedno pravidlo pro podpory i vazbové rovnice.

### Vnitřní postup
1. `constraints.Builder` sbírá řádky tuhých těles a nosníky při diskretizaci prvků modelu.
2. `constraints.assemble` vytvoří zobrazení M (redukované neznámé -> stupně volnosti sítě) a posuny: volný stupeň
   volnosti je řádek (jeho index, 1), vázaný prázdný řádek s posunem g, závislý řádek jeho volných řídicích stupňů volnosti.
3. Vzor matice: prvek, který se dotýká závislého uzlu, váže všechny své uzly s řídicími uzly; nosník váže své
   čtyři přídavné uzly. `node_pattern` bere tyto dvojice jako `extra`; `dof_pattern` vytvoří horní CSR.
4. `_assemble_mapped` přičte T_e^T K_e T_e každého prvku ve vzestupném pořadí v jednom vlákně (deterministicky) a
   odečte T^T K c od pravé strany. Síť bez vazbových rovnic dál používá `assemble_K`.
5. Po řešení dá `System.extended` u = M w + c a stupně volnosti přídavných uzlů. Dopočet běží na síti jako dříve.
6. Rovnováha: reziduum redukovaných rovnic T^T (F_int - F) + koncové síly nosníků nahradí reziduum
   volných stupňů volnosti (`reactions_and_balance(residual=)`).
7. Analýzy vlastních čísel: `System.project` redukuje matici všech stupňů volnosti sítě (hmotnost tet10, K_G) na
   T^T A T na stejném redukovaném vzoru (řídký součin, členy se umístí podle klíčů; člen mimo vzor je chyba).
   `System.add_beams` přidá hmotnost nosníku nebo N K_G,b na přídavné stupně volnosti. `System.rigid_motions` dá
   redukované tuhé pohyby (přídavný uzel posuvu se pohybuje jako bod v p, přídavný uzel natočení nese natočení).

### Kontroly
- Stupeň volnosti závislý dvakrát (uzel ve dvou tuhých tělesech): chyba.
- Řídicí stupeň volnosti, který je sám závislý: chyba.
- Závislý stupeň volnosti, který je zároveň vázaný (tuhá plocha se dotýká podpory): chyba.
- Typy analýz bez `CONSTRAINTS = True` vazbové rovnice odmítnou (nyní je přijímají `static`, `modal`, `buckling`
  a `model_check`).

### Ověření
- `tests/test_fe_bolt.py::test_the_reduced_matrix_and_solution_equal_the_explicit_dense_elimination`: T^T K T a
  pravá strana s předepsanými hodnotami proti explicitní plné T s 1e-12, řešení s 1e-13, nulové reziduum.
- `tests/test_fe_bolt.py::test_conflicts_of_the_constraint_equations_are_refused`.

### Zdroje
1. C. A. Felippa: Introduction to Finite Element Methods, skripta, University of Colorado Boulder, kapitola 8
   „MultiFreedom Constraints I“ (eliminace master-slave). (neověřeno)
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4. vydání. Wiley, 2002, kapitola o vazbách. (neověřeno)
3. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 krok 1b část 1: vazby eliminované, ne přidané jako rovnice;
   `fea_core/assembly/reduction.py`); ne publikace.

## load_integration

### Účel
Zatížení se mění na konzistentní uzlové síly (nebo uzlová tepla) přesnou Gaussovou integrací po zakřivených plochách tri6 a objemech tet10.

### Metoda
- Povrchové zatížení t na plochách: f_i = integrál N_i t dA. Vektor plochy v každém ze 6 bodů je (x_r x x_s) w, směrem ven.
- Tlak p (kladný do tělesa): povrchové zatížení -p n, tedy f_i = -p integrál N_i n dA.
- Síla F na výběru: rovnoměrné povrchové zatížení F / A, kde A je integrovaná plocha. Výslednice je přesně F.
- Objemová síla (zrychlení a): f_i = integrál N_i rho a dV čtyřbodovým pravidlem.
- Tepelný tok q: Q_i = q integrál N_i dA. Tepelný výkon P: tok P / A. Generování tepla P v dílech: q = P / V na objem.

### Proč tato volba
Konzistentní síly dávají přesnou výslednici a správnou práci pro kvadratický prvek.
Soustředěné (uzlové) rozdělení na tri6 dává v rozích špatná znaménka a nekonverguje správně.

### Vnitřní postup
- Integrace po ploše sleduje zakřivení ploch tri6. Součet síly je přesný, protože stejné pravidlo dává plochu.
- Výběry používají jen vnější plochy (`tri_parts[:, 1] < 0`): rozhraní mezi díly se nezatěžují.
- Objemová síla používá hustotu po prvcích; čtyřbodové pravidlo je pro N_i na přímém prvku přesné.
- Jednotky tepla: W -> mW (1e3), W/m^2 -> mW/mm^2 (1e-3) (`feab.discrete`).

### Kontroly
Prázdný výběr je chyba. Zatížení mimo zatěžovací stav je chyba.

### Ověření
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: reakce = tíha s rel 1e-12.
- `tests/test_heat.py::test_linear_conduction_is_exact`: tepelné toky ploch s rel 1e-9.
- `tests/test_heat.py::test_heat_generation_gives_the_parabola`: teplota s 1e-9, celkové teplo s 1e-9.

### Zdroje
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání, 2013. (neověřeno)
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. IJNME 21, 1129-1148, 1985.

## recovery

### Účel
Dopočet určí z posuvů uzlová napětí a vnitřní uzlové síly.
Reakce a kontrola rovnováhy používají vnitřní síly.

### Metoda
Je to metoda prvku CalculiX C3D10 [1]:
1. Napětí ve 4 Gaussových bodech: sigma_q = C (B_q u_e - alpha dT_q (1, 1, 1, 0, 0, 0)).
2. Lineární extrapolace do rohů: Gaussův bod q leží u rohu q; extrapolační matice je inverze
   matice barycentrických souřadnic bodů (`TET_EXTRAP`).
3. Středový uzel dostane průměr svých dvou rohů.
4. Uzel dostane prostý průměr přes své prvky.
5. Vnitřní síly ve stejných bodech: f = suma_q w det J B_q^T sigma_q. To je K u (minus teplotní síla), takže
   reakce nepotřebují matici.

Napětí podle von Misese je sqrt(0.5 ((sx - sy)^2 + (sy - sz)^2 + (sz - sx)^2) + 3 (txy^2 + txz^2 + tyz^2)).

### Proč tato volba
- Stejné body jako u tuhosti dávají vnitřní síly přesně rovné K u. Kontrola rovnováhy je pak přesná až na zaokrouhlení.
- Metoda CalculiX dovoluje přímo porovnat uzlová napětí.
- Projekce metodou nejmenších čtverců (jako v NGSolve) dávala ve FEA Studiu ve středových uzlech odchylky až 28 %.

### Vnitřní postup
- Všechny zatěžovací stavy (sloupce) se dopočítají společně.
- Prostý průměr neváží objemem. V uzlu sdíleném dvěma díly je průměrem obou dílů; statická analýza proto v takových
  uzlech uloží i hodnotu každého dílu zvlášť (`part_sides` / `recover_sides`: stejné dopočtení jen přes prvky daného
  dílu, `StaticResults.side_node`, `side_part`, `side_S`). `probe_point`, tabulky polí, extrémy přehledu a řádky
  bezpečnosti berou hodnotu dílu, takže skok napětí na rozhraní se nerozmaže. Pohled barví prostý průměr. Výsledky
  CalculiXu strany nemají (CalculiX průměruje přes všechny prvky).
- U tepla se stejnou extrapolací dopočte tok q = -k grad T (`feab.kernel.heat.recover`).

### Kontroly
Reakce z těchto vnitřních sil vstupují do kontroly rovnováhy (viz `equilibrium_checks`).

### Ověření
- `tests/test_static.py::test_uniform_tension_is_exact`: napětí s rtol 1e-9; reakce s 1e-10.
- `tests/test_heat.py::test_uniform_temperature_free_and_restrained`: volná roztažnost má napětí pod 1e-6 MPa; bráněná roztažnost dává -E alpha dT s 1e-9.

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
2. Poznámky projektu FEA Studio (`CLAUDE.md`, `recovery.py`: shoda s CalculiX 8e-6); ne publikace.

## heat_conduction

### Účel
Tepelné jádro sestaví vodivost a tepelnou kapacitu prvku tet10 a dopočte tepelný tok.

### Metoda
- Vodivost K_ij = integrál grad N_i^T k grad N_j dV ve 4 Gaussových bodech (přesná na přímých prvcích).
- Kapacita M_ij = rho c_p integrál N_i N_j dV v 64 bodech (přesná na přímých prvcích).
- Obě mají jednu strukturu volných uzlů; předepsané teploty přejdou na pravou stranu (rhs -= K_fc g).
  Předepsané teploty jsou v čase konstantní, takže kapacita nepřidává na pravou stranu žádný člen.
- Tok q = -k grad T v Gaussových bodech, extrapolovaný jako napětí; teplo vedením K T = -integrál grad N^T q dV.

### Proč tato volba
Stejný prvek a stejná pravidla jako u strukturální analýzy zachovají jednu síť pro teplo i napětí.
Nestacionární analýza potřebuje konzistentní kapacitu pro implicitní metodu a soustředěnou kapacitu pro explicitní.

### Vnitřní postup
- Jednotky jádra: mm, s, mW (N mm / s), K. Vodivost W/(m K) = mW/(mm K) (součinitel 1).
  rho [t/mm^3] krát c_p [J/(kg K)] krát 1e6 dává mW s/(mm^3 K).
- Vodivost je izotropní (k krát jednotková matice), po materiálech.
- Výsledky se vracejí ve W/m^2 (tok) a ve W (tepelné toky).

### Kontroly
Nejmenší det J <= 0: `ElementError`. Materiál bez k se odmítne; nestacionární analýza potřebuje také rho a c_p.

### Ověření
- `tests/test_heat.py::test_linear_conduction_is_exact`: lineární průběh s 1e-9, tok s rtol 1e-9.
- `tests/test_heat.py::test_transient_slab_against_the_fourier_series`: nestacionární deska na 0,4 % skoku.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, Mineola NY, 2000.
2. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2. vydání. Oxford University Press, 1959. (neověřeno)

## convection_film

### Účel
Okrajová podmínka přestupu tepla (film) dává na plochách tepelný tok h (T_okolí - T).

### Metoda
Filmová matice H_ij = h integrál N_i N_j dA se přičte k vodivosti a h T_a integrál N_i dA k zatížení.
Integrál používá šestibodové pravidlo tri6, které je přesné pro rovinné plochy.

### Proč tato volba
Film závisí na neznámé teplotě, a proto patří do matice. Ustálená úloha pouze s přestupem je pak dobře položená.

### Vnitřní postup
- h ve W/(m^2 K) se převede na mW/(mm^2 K) (součinitel 1e-3).
- Film mění matici, a proto je okrajovou podmínkou analýzy. Film uvnitř zatěžovacího stavu se odmítne.
- Teplo každého filmu se hlásí podle štítku: integrál h (T_a - T) dA (kladné do tělesa).

### Kontroly
Teplo filmů vstupuje do tepelné bilance (viz `equilibrium_checks`).

### Ověření
`tests/test_heat.py::test_convection_in_series`: teplota povrchu 20 + q/h a oba tepelné toky s rel 1e-9.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.

## contact_conductance

### Účel
Tok tepla přes rozhraní dvou dílů, které nejsou spojené: šroubový nebo nalisovaný spoj, teplovodivá podložka, jednotka
satelitu na panelu. Tepelná vodivost kontaktu h [W/(m^2 K)] je převrácená hodnota kontaktního odporu na plochu; tok tepla
na plochu je h (T_slave - T_master).

### Metoda
Pro každý bod x pravidla podřízené plochy je bod hlavní strany jeho průmět na hlavní plochy (nejbližší bod,
`feab/kernel/surface.py`); s v = [N_s(x), -N_m(y)] na 12 uzlech podřízené plochy a zasažené hlavní plochy je matice
vodivosti C = součet h dA v v^T (`feab.kernel.heat.gap_conductance`). C je symetrická pozitivně semidefinitní, při stejné
teplotě obou stran nepřenáší teplo (součet N = 1) a přidá do vzoru matice dvojice podřízených a hlavních uzlů. Teplo
z hlavních do podřízených ploch = - součet h dA v . T.

### Proč tato volba
- Sítě obou dílů nemusí souhlasit: jednostranná (podřízená) integrace s průmětem je klasická vazba uzel-plocha pro teplo;
  metoda mortar by potřebovala oříznuté překryvy ploch.
- Hlavní plochy protínají podřízenou plochu, takže hlavní tvarové funkce jsou na ní jen po částech hladké: pravidlo
  podřízené plochy je šestibodové pravidlo na 4 x 4 dílčích trojúhelnících (`GAP_DIVISIONS`), chyba kvadratury s nimi
  rychle klesá.
- Lineární h odpovídá údajům o spojích (VDI 2230, vodivosti kontaktů ECSS-E-HB-31-01); h závislé na tlaku by
  potřebovalo kontaktní tlak z pevnostní úlohy.

### Vnitřní postup
- Bod vede teplo, jen když nad ním leží hlavní plocha: jeho průmět smí být vedle normály podřízené plochy o 1 % velikosti
  plochy + polovinu mezery. Panel větší než jednotka na něm tedy vede jen pod jednotkou, ať je podřízená kterákoli strana.
  `info["conductance_area_mm2"]` = spojená a celá podřízená plocha.
- `Context.add_conductance` odmítne plochy se společnými uzly sítě (spojené díly už mají stejnou teplotu).
- Body se uloží jako `tc_conn` (p, 12), `tc_v` (p, 12), `tc_w` (p,) v diskrétním modelu; `heat.assemble` přičte w v v^T
  k K v ustálené i nestacionární tepelné analýze (i na pravou stranu předepsaných teplot).
- Teplo vodivosti kontaktu je vnitřní: vstupuje do tepelné bilance volných uzlů, ne do tepla okrajové podmínky; teplo
  přes každou dvojici je v info["contact_conductance_W"].

### Kontroly
- Stejný podřízený a hlavní výběr nebo h <= 0: `SchemaError`.
- Pevnostní analýza: odmítnuto (tepelná okrajová podmínka).
- Nad podřízenými plochami neleží žádná hlavní: chyba. Spojeno méně než 99 % podřízené plochy: varování s podílem.

### Ověření
- `tests/test_heat.py::test_contact_conductance_in_series_on_non_matching_meshes`: dvě kostky s plochami 2 x 2 a 3 x 3 na
  rozhraní: teplota obou bloků a skok q / h přesně na 1e-8 degC, teplo přes rozhraní rel. 1e-9.
- `test_contact_conductance_in_a_transient_reaches_the_steady_state`: nestacionární úloha skončí ve stejném ustáleném stavu.
- `test_contact_conductance_only_where_the_faces_lie_over_each_other`: patka 10 x 10 na panelu 20 x 20: h x 100 mm^2, ať je
  podřízená kterákoli strana; `test_contact_conductance_of_faces_apart_is_an_error_and_a_partial_one_a_warning`.
- `test_contact_conductance_refusals`.

### Zdroje
1. F. P. Incropera, D. P. DeWitt: Fundamentals of Heat and Mass Transfer. Wiley (tepelný kontaktní odpor).
2. ECSS-E-HB-31-01 Part 3A: Thermal design handbook, thermal contact conductance. (neověřeno)

## radiation_film

### Účel
Okrajová podmínka sálání dává tepelný tok eps sigma (T_a^4 - T^4) mezi plochami a velkým okolím (jímkou).

### Metoda
- Uzlové teplo f_i = integrál N_i eps sigma (T_a^4 - T^4) dA s T = součet N_j T_j + 273,15 (K) v 6 bodech pravidla tri6.
- Tečný film H_r,ij = -d f_i / d T_j = integrál 4 eps sigma T^3 N_i N_j dA ve stejných bodech („součinitel přestupu sáláním“
  h_r = 4 eps sigma T^3 [1]).
- sigma = 5,670374419e-8 W/(m^2 K^4) (CODATA 2018, přesně [2]) = 5,670374419e-11 mW/(mm^2 K^4) v jednotkách jádra.

### Proč tato volba
Přesná tečná matice dává kvadratickou konvergenci Newtonovy metody [3]. 6 bodů plochy jsou body filmu přestupu, takže
jedna sada dat ploch slouží oběma. Běžný je také sečnový film eps sigma (T^2 + T_a^2)(T + T_a), ale ten konverguje jen lineárně.

### Vnitřní postup
- `feab.kernel.heat.RadiationFaces`: plochy v bodech se spočtou jednou; `evaluate(T, tangent)` dává f, teplo každé plochy
  a H_r; `add_tangent` přičte H_r k hodnotám matice na struktuře K (struktura se nemění).
- Emisivita je šedá a difúzní, jedna hodnota na podmínku; eps = 0 podmínku odstraní.
- Okolí je velká jímka, kterou plocha vidí celou (činitel osálání 1). Sálání mezi plochami modelu
  (činitele osálání) je podmínka `cavity_radiation` (viz níže).
- Analýzy iterují: [analýzy: heat](analyses.md#heat), [analýzy: transient_heat](analyses.md#transient_heat).

### Kontroly
- Emisivita mimo 0..1 nebo okolí pod absolutní nulou: odmítne se. Bod plochy na 0 K nebo pod ní zastaví Newtonův krok.
- Teplo sálání vstupuje do tepelné bilance (viz `equilibrium_checks`).
- Integrand není polynom nízkého stupně: na ploše s nerovnoměrnou teplotou má šestibodové pravidlo chybu integrace,
  která klesá s velikostí prvku.

### Ověření
- `tests/test_radiation.py::test_plate_radiating_from_one_face_matches_the_1d_balance`: rovnoměrná teplota plochy, T s 4e-12 K.
- `tests/test_radiation.py::test_energy_balance_with_radiation_only_level`: teplo sálání = vývin s 1e-9.

### Zdroje
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (sálání malé plochy do velkého okolí). (neověřeno)
2. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), přesně).
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nelineární přenos tepla, Newtonova-Raphsonova iterace). (neověřeno)

## cavity_radiation

### Účel
Okrajová podmínka `cavity_radiation` dává šedé difúzní sálání mezi vybranými plochami jedné dutiny (uzavřeného prostoru),
například mezi panely a skříňkami uvnitř družice. Plochy se mohou navzájem zastínit. Otevřená dutina sálá také do vesmíru
o dané teplotě jímky (výchozí -270,15 °C = 3 K).

### Metoda
- Fazety: každá plocha tri6 se rozdělí na své 4 rovinné dílčí trojúhelníky (rohové a středové uzly; na zakřivené ploše leží
  na ploše). Plošky (patche): plochy jednoho výběru, jejichž těžiště padnou do jedné krychle o straně `patch_size` a jejichž
  normály mají stejnou převládající osu a znaménko (`patch_size` 0 = jedna ploška na plochu sítě). Jedna ploška má jednu
  teplotu a jednu radiozitu.
- Činitel osálání [1, 2]: F_PQ = 1/A_P součet přes fazety a plošky P z integrálu_a F_dA->Q dA. Vnitřní část F_dA->Q je přesná
  pro nezastíněný rovinný mnohoúhelník (obrysový vzorec elementární plochy k mnohoúhelníku [1, 3]: F = 1/(2 pi) součet_k
  gamma_k n . (R_k x R_k+1)/|R_k x R_k+1|), po oříznutí fazety plošky Q tečnou rovinou bodu. Vnější integrál je tříbodové
  pravidlo na každé fazetě, zjemněné na 4^k dílčích trojúhelníků, když je fazeta velká proti své vzdálenosti d k druhé plošce:
  k = 1 + ceil(log2(h / d)), nejvýše `MAX_LEVEL` = 4.
- Stínění: nezastíněná hodnota krát viditelný podíl `rays` (výchozí 16) pevných vzorkových paprsků mezi oběma ploškami (body
  s nízkou diskrepancí na jejich fazetách; ploška s více než 4 fazetami: po stejných dílech její plochy, tedy po celé plošce). Paprsek je úsečka testovaná proti všem fazetám dutiny (Möllerův-Trumboreův test
  [4] na hierarchii obalových těles); fazety obou plošek nestíní. Dvojice, jejichž oba činitele jsou pod 1e-5, se paprsky
  netestují.
- Dvojice, které nelze zastínit, se paprsky netestují (přesně, výsledek se nemění). Každý výběr (skupina) má vlastní
  hierarchii obalových těles a test tvaru: (a) každý vrchol dutiny leží na přední straně každé roviny fazety skupiny (skupina
  ohraničuje konvexní oblast, která obsahuje dutinu, například vnější koule): skupina nestíní žádný paprsek; (b) každý vrchol
  skupiny leží na zadní straně každé roviny fazety skupiny (konvexní těleso): paprsek, který na této skupině začíná nebo
  končí, ji znovu neprotne. Dvojice bez skupiny, která může stínit, je viditelná (podíl 1).
- Reciprocita a uzavřenost [1]: G = A F se symetrizuje (průměr G a G^T). Uzavřená dutina: symetrické škálování
  G_PQ -> s_P s_Q G_PQ, dokud každý řádkový součet F není 1 (na 1e-13). Otevřená: řádky nad 1 se stejně zmenší;
  F_space = 1 - řádkový součet jde do vesmíru.
- Radiozita (metoda čistého sálání [1, 2]): J = eps E_b + (1 - eps) H, H = F J + F_space E_s, čisté odcházející teplo
  q = A eps (E_b - H). Je lineární v E_b = sigma T^4: q = Q E_b - c E_s s konstantní plnou maticí Q (z jednoho řešení LU
  matice I - diag(1 - eps) F). E_b plošky = plošný průměr sigma T^4 v 6 bodech jejích ploch tri6.
- Uzlové teplo: f_i = -součet_P (integrál_P N_i dA / A_P) q_P (konzistentní váhy plochy; váhy plošky mají součet 1, takže teplo
  uzlů je rovno teplu plošek).

### Proč tato volba
- Obrysový vzorec je pro vnitřní integrál přesný, i pro dotýkající se a kolmé plošky, kde je dvojitý Gaussův integrál
  (1/r^2) špatný. Hemicube potřebuje rasterizaci a má aliasing; činitele z metody Monte Carlo mají šum, který klesá jen
  s 1/sqrt(N). Paprsky slouží jen pro viditelný podíl.
- Matice radiozity Q se spočte jednou; každá Newtonova iterace pak stojí jen součiny s Q.
- Reciprocita a uzavřenost jsou fyzikální zákony: po opravě uzavřená dutina zachovává energii přesně
  (součet q = 0 pro jakékoli teploty).

### Vnitřní postup
- Dvojice paprsků: vzorek i plošky P jde na vzorek (s i + 1) mod n_r plošky Q, s = nejmenší krok >= 5 nesoudělný s n_r
  (permutace pro každé n_r; s = 5 pro 16 paprsků). Plocha ve dvou výběrech jedné dutiny, ve dvou dutinách nebo také
  pod `radiation` se odmítne (sálala by dvakrát).
- `feab.kernel.cavity`: `view_factors`, `radiosity_operator`, `Cavity` (jedna dutina na síti) a `RadiationSet` (sálání do
  okolí a dutiny, rozhraní třídy `RadiationFaces`).
- Nastavení prvku: `selections`, `emissivity` (jedna hodnota nebo jedna na výběr), `closed` (výchozí false),
  `space_temperature` (°C), `patch_size` (mm, výchozí 0), `max_patches` (výchozí 4000), `rays` (výchozí 16, 0 = bez stínění),
  `curve` (volitelná časová křivka: v `transient_heat` je teplota vesmíru space_temperature * a(t), jako okolí u `radiation`;
  ustálená analýza použije činitel 1). Změna teploty vesmíru mění jen vektor c sigma T_s^4, ne činitele osálání ani Q.
- Paralelní výpočet (numba): smyčka činitelů osálání běží přes všechny dvojice plošek; smyčka paprsků běží přes dvojice řádků
  plošek (řádek k a řádek np-1-k spolu), takže všechna vlákna mají stejnou práci. Příspěvek fazety a k činiteli je 0 bez
  výpočtu, když obalová koule druhé plošky leží celá za rovinou fazety a.
- Normály ploch sítě míří ven z materiálu, tj. do dutiny.
- Činitele osálání se spočtou jednou na model (také pro všechny kroky přechodové analýzy).
- Tečná matice: d q / d T = Q D (D = váhy 4 sigma T^3) spojuje všechny uzly dutiny, takže je plná. Faktorizovaná matice
  dostane jen místní část (diagonálu Q na každé ploše, uvnitř řídké struktury). Newtonova oprava je z GMRES (SciPy [5],
  relativní tolerance 1e-12, restart 40, nejvýše 5 restartů) na celé tečné matici, s faktorizovanou řídkou maticí jako
  předpodmíněním. Newtonova metoda a její test konvergence jsou ty z [analýzy: heat](analyses.md#heat).
- Explicitní přechodová analýza: kritický krok používá Gershgorinův odhad tečné matice dutiny (|W|^T |Q| d).
- Paměť: plné kroky se dělají na místě. Tepelné analýzy drží jen Q (8 np^2 bajtů; 4000 plošek: 0,13 GB); F se uvolní, když
  je Q hotová (`keep_factors=False`). Špička sestavení je při řešení LU soustavy radiozity: F, matice soustavy, pravá strana,
  dvě pracovní kopie řešiče a řešení, asi 6 x 8 np^2 bajtů (4000 plošek: asi 0,8 GB; odhad z počtu polí, neměřeno). Více než
  `max_patches` plošek: jasná chyba před výpočtem.
- `info["cavity_radiation"]` výsledků: plošky, fazety, paprsky, zastíněné dvojice, chyba reciprocity a chyba uzavřenosti
  PŘED opravou, iterace škálování, časy a paměť.

### Kontroly
- Emisivita mimo 0..1, počet emisivit, který nesedí, výběr dvakrát: odmítne schéma.
- Teplota vesmíru pod absolutní nulou (také s časovou křivkou v daném čase): chyba.
- Více plošek než `max_patches`: chyba. Ploška uzavřené dutiny, která nevidí žádnou jinou plošku (normály ven z dutiny): chyba.
- Chyba uzavřenosti před opravou se hlásí: velká hodnota (více než několik procent) znamená hrubou síť, málo paprsků nebo
  „uzavřenou“ dutinu, která netěsní.
- Teplo dutiny vstupuje do tepelné bilance jako sálání do okolí (viz `equilibrium_checks`).

### Ověření
Syntetické plochy tri6 (`tests/test_cavity_radiation.py`, bez Gmsh):
- Dva rovnoběžné čtverce 10 x 10 ve vzdálenosti 5 [3]: F = 0,415253 proti vzorci z katalogu, relativní chyba 1e-6.
- Kolmé obdélníky se společnou hranou (10 x 6 a 10 x 4) [3]: relativní chyba pod 5e-3.
- Souosé rovnoběžné kruhy r 5 a 8 ve vzdálenosti 6 [3] (48úhelníky, porovnané s kruhy stejné plochy): relativní chyba pod 1e-2.
- Uzavřená krychle: chyba uzavřenosti před opravou pod 5e-3, po opravě 1e-12; protilehlé a sousední stěny proti katalogu
  pod 5e-3.
- Koule v kouli (r 4 a 10, se stíněním vnitřní koulí): F_12 = 1, F_21 = A_1/A_2; chyba uzavřenosti před opravou pod 0,05.
- Velké rovnoběžné desky (1000 x 1000 ve vzdálenosti 2): čistý tok proti sigma (T1^4 - T2^4)/(1/eps1 + 1/eps2 - 1) o 1,6 % vyšší
  (otevřené okraje vidí černý vesmír),
  proti síti tří ploch s činitelem z katalogu 8e-4 (fazety 125krát větší než mezera).
- Čtverce 10 x 10 ve vzdálenosti 5 otevřené do vesmíru o 3 K: proti ručnímu výpočtu sítě radiozit (jedna ploška na čtverec)
  1e-4; černé plochy 1e-5.
- Soustředné koule: q = sigma A1 (T1^4 - T2^4)/(1/eps1 + A1/A2 (1/eps2 - 1)) [2] pod 2e-3; bilance uzavřené dutiny 1e-12.
- Dlouhé soustředné válce (L/r2 = 40, otevřené konce): týž vzorec pod 1e-2.
- Tepelné analýzy (dvě desky tet10, vedení + dutina + vesmír): ustálená proti síti s vedením 1e-5, tepelná bilance pod 1e-8;
  přechodová dosáhne ustáleného stavu s 1e-3; se sáláním do okolí na jiné ploše bilance platí, explicitní a implicitní
  přechodová analýza (zpětný Euler) se shodují do 1e-2 nárůstu (4e-3).
- Časová křivka teploty vesmíru (`test_space_temperature_time_curve_in_transient_heat`): vesmír 100 °C s a(t) = 2 dá výsledek
  vesmíru 200 °C na 1e-12; rampa a = 1 -> 2 dá teplotu mezi oběma; ustálená analýza použije činitel 1; křivka, která sníží
  teplotu vesmíru pod absolutní nulu, se odmítne.
- Čtverce 10 x 10 ve vzdálenosti 5 se stínítkem přes polovinu v půli výšky (`test_half_a_screen_between_patches_of_many_facets`):
  F = 0,2071 (Monte Carlo): velikost plošky 0: 0,3 %, 2,5 mm: 2 %, 5 mm: 4 %; jedna ploška na celý čtverec se 16 paprsky: 12 %.
  Plošky mají být malé proti stínům.
- Rychlost (koule v kouli, úroveň 3: 2560 plošek, 10240 fazet, 16 paprsků, stejné zatížení počítače): sestavení 42,6 s ->
  11,5 s (stínění 33,2 s -> 2,2 s, činitele osálání 6,8 s -> 6,5 s). Matice činitelů F je bitově stejná (největší změna 0).

### Zdroje
1. J. R. Howell, M. P. Mengüç, R. Siegel: Thermal Radiation Heat Transfer, 6. vydání. CRC Press, 2015 (činitele osálání, obrysová integrace, reciprocita, výpočet dutin). (neověřeno)
2. M. F. Modest: Radiative Heat Transfer, 3. vydání. Academic Press, 2013 (metoda čistého sálání, algebra činitelů osálání). (neověřeno)
3. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors, online, http://www.thermalradiation.net/indexCat.html (konfigurace: rovnoběžné obdélníky, kolmé obdélníky se společnou hranou, souosé kruhy, soustředné koule). (neověřeno)
4. T. Möller, B. Trumbore: Fast, minimum storage ray-triangle intersection. Journal of Graphics Tools 2(1), 1997, 21-28. (neověřeno)
5. Y. Saad, M. H. Schultz: GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems. SIAM Journal on Scientific and Statistical Computing 7(3), 1986, 856-869 (používá se implementace SciPy). (neověřeno)

## solar_load

### Účel
Sluneční světlo pohlcené plochami: sluneční pásmo dvoupásmového modelu sálání. Infračervené pásmo je `radiation` nebo
`cavity_radiation`. Bílý nátěr má alfa 0,2 a eps 0,9: jedna šedá hodnota nedá obojí.

### Metoda
- Přímé světlo: q = alfa S cos(theta) v bodech každé plochy tri6; bod ve stínu má 0. S = 1361 W/m^2 je střední hodnota
  u Země.
- Stíny: paprsek z bodu ke Slunci proti všem vnějším fasetám modelu (Moller-Trumbore na hierarchii obálek, jako
  u `cavity_radiation`).
- Odrazy (volba): difúzní, J = (1 - alfa)(E + F J) na plošku s činiteli osálání F z `cavity_radiation`; pohlceno =
  alfa (E + F J); zbytek odejde do vesmíru.

### Proč tato volba
Při teplotách konstrukce se ve slunečním pásmu nic nevyzařuje, takže pohlcené světlo nezávisí na teplotách. Je to zatížení,
ne součást Newtonovy iterace. Zrcadlový odraz zahrnut není.

### Vnitřní postup
- `feab.kernel.solar`: `direct` (uzlová zatížení a osvětlené průměty), `Reflections` (jedno řešení LU, společné všem stavům).
- `divisions` n dá 6 n^2 bodů testu na plochu; okraj stínu je tak ostrý jako tyto body.
- Nezahrnuje albedo a infračervené záření planety ani dráhu: to je `orbit_load`. V `transient_heat` pole `curve` zatížení
  v čase násobí, ale neotáčí směr.

### Kontroly
- `info["solar"]` pro každý stav: dopadající, přímo pohlcený, po odrazech pohlcený a odražený výkon [W].
- Poznámka, když světlo na žádnou vybranou plochu nedopadne; plocha ve dvou výběrech se odmítne.

### Ověření
`tests/test_shell_heat.py`: panel na slunci s alfa S = 2 eps sigma T^4; osvětlený průmět koule pi r^2 a stín disku; odrazy
v polokouli proti alfa S pi r^2 / (1 - (1 - alfa) / 2).

### Zdroje
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer. CRC Press (pološedé dutiny, metoda čistého sálání). (neověřeno)
2. G. Kopp, J. L. Lean: A new, lower value of total solar irradiance. Geophysical Research Letters 38, L01706, 2011 (1360,8 W/m^2). (neověřeno)

## orbit_load

### Účel
Teplo pohlcené plochami družice na oběžné dráze: slunce se zatměním, sluneční světlo odražené planetou (albedo)
a infračervené záření planety. Tabulka dráhy je v osách modelu; zadá se ručně, nebo ji z reportu GMATu vytvoří volitelný
modul `feab-gmat`. Vlastní sálání ploch je samostatná podpora (`radiation` nebo `cavity_radiation` do vesmíru).

### Metoda
- Slunce: jako `solar_load` (rovnoběžný svazek, stíny modelu), krát viditelná část Slunce.
- Planeta je koule s difúzním povrchem. Plocha ji vidí jako vrchlík oblohy s polovičním úhlem asin(R / d). Vrchlík se rozdělí
  na paprsky: Gaussovy body v sin^2 úhlu od středu (`rings`) krát 12 směrů. Každý paprsek je svazek se stíny modelu.
- Zář paprsku: sluneční pásmo a S mu / pi, infračervené (q + q_den mu) / pi. mu = max(cos zeta, 0), zeta je zenitový úhel
  Slunce v místě, kde paprsek protne povrch. Pohlceno: alfa krát sluneční pásmo, eps krát infračervené.
- Čas: každý bod tabulky je jeden vektor zatížení s trojúhelníkovou časovou křivkou, takže zatížení je mezi body lineární.
  `period` tabulku opakuje. Váhy křivek jsou zvolené tak, že součet při činiteli 1 je časový průměr: ten bere ustálená
  analýza `heat`.

### Proč tato volba
Pohlcené teplo nezávisí na teplotě, je to tedy zatížení. Jádro nezná formát žádného programu pro dráhy. Projekt proto
jde otevřít a spočítat i bez modulu `feab-gmat`. Pro plochu, která vidí celou planetu, je integrace přes vrchlík přesná.

### Vnitřní postup
- `feab.kernel.orbit`: `cap_rays`, `PlanetView` (směr planety, který se nezmění o víc než 0,25 stupně, sdílí testy stínů), `hat_tables`.
- Paměť: jeden vektor zatížení na bod tabulky v `transient_heat`. Velký model má mít desítky bodů, ne stovky.
- Nezahrnuje odrazy mezi plochami, rozdílné albedo oceánu a pevniny ani zrcadlový odraz. Časový krok `dt` má být krátký
  proti zatmění; okraje kratší než krok se vystihnou jen přibližně.

### Kontroly
- `info["orbit"]`: časy a pohlcený výkon ze Slunce, albeda a planety [W] v každém bodě a jejich průměr.
- Odmítnou se časy, které nerostou, nulový směr, vzdálenost pod povrchem planety a plocha ve dvou výběrech.

### Ověření
`tests/test_orbit_load.py`: činitel osálání koule (R/d)^2 cos(lambda) a deska rovnoběžná se směrem k planetě; albedo
a denní strana Lambertovy koule (2/3); časový průměr v ustálené analýze; tenká deska přes dva oběhy proti obyčejné
diferenciální rovnici.

### Zdroje
1. D. G. Gilmore (ed.): Spacecraft Thermal Control Handbook, Vol. I. The Aerospace Press, 2002 (tepelné prostředí dráhy). (neověřeno)
2. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors (koule a rovinný prvek). (neověřeno)

## thermal_strain

### Účel
Změna teploty dT = T - T_ref v zatěžovacím stavu vytvoří ve strukturální analýze teplotní deformaci alpha dT.

### Metoda
- Teplotní síla f_th = suma_q w det J B_q^T C alpha dT_q (1, 1, 1, 0, 0, 0), dT_q = suma_i N_i(q) dT_i ve 4 Gaussových bodech.
- Napětí sigma = C (epsilon - alpha dT) ve stejných bodech.
- Vnitřní síly jsou pak K u - f_th, takže reakce zůstávají „vnitřní minus vnější mechanické síly“.

### Proč tato volba
Stejné body jako u tuhosti a dopočtu udrží kontrolu rovnováhy přesnou.
Je to také pravidlo CalculiX, takže výsledky lze porovnat uzel po uzlu.

### Vnitřní postup
- Uzlové dT pochází z `uniform_temperature`, z `temperature_expression` (T(x, y, z, r) - T_ref, r = sqrt(x^2 + y^2),
  vyčíslí bezpečný vyhodnocovač `feab.kernel.expression`: čísla, proměnné, + - * / ** %, porovnání a pevný seznam
  funkcí, žádný `eval`) nebo z `temperature_field` (tepelná analýza, viz [vazby](links.md#temperature_field)).
- dT uzlu je součet všech teplotních zatížení stavu.
- alpha je izotropní, po materiálech. Materiál bez alpha se odmítne, má-li stav změnu teploty.
- Integrand B^T C N dT má na přímém prvku stupeň 3; čtyřbodové pravidlo (stupeň 2) pro něj není přesné, je ale
  shodné s dopočtem, takže volná roztažnost je bez napětí a bilance je přesná.

### Kontroly
Měřítko rovnováhy zahrnuje velikost teplotních sil (`extra_scale`), takže volná roztažnost se posuzuje vůči nim.

### Ověření
`tests/test_heat.py::test_uniform_temperature_free_and_restrained`: volná roztažnost u = alpha dT x s 1e-12;
napětí bráněné roztažnosti -E alpha dT s rtol 1e-9, reakce s 1e-9, nerovnováha pod 1e-10.

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## mass

### Účel
Hmota (i tepelná kapacita) má dvě podoby: konzistentní matici pro implicitní metody a úlohu vlastních čísel
a soustředěnou diagonálu pro explicitní metody.

### Metoda
- Konzistentní: M_ij = rho integrál N_i N_j dV v 64 bodech, na struktuře tuhosti volných stupňů volnosti, stejná hodnota pro každou složku.
- Soustředěná (HRZ): diagonála konzistentní matice prvku přepočtená na hmotu prvku,
  m_i = m_e M_ii / suma_j M_jj [1]. Každý uzel dostane kladný podíl a celková hmota je přesná.

Stabilní krok explicitních metod potřebuje lambda_max úlohy A x = lambda diag(m) x:
- odhad 100 kroky mocninné metody na diag(m)^-1/2 A diag(m)^-1/2 z náhodného startu (semínko 0),
- Geršgorinovu mez max_i suma_j |A_ij| / m_i, která je zaručenou horní mezí [2].
FEAB bere lambda = min(Geršgorin, 1,1 krát odhad).
Teplo (explicitní Euler): dt < 2 / lambda. Dynamika (centrální diference): dt < 2 / omega_max, omega_max = sqrt(lambda).
Použitá mez je 0,9 krát kritický krok.

### Proč tato volba
- Soustředění řádkovými součty dává pro tet10 záporné hmoty v rozích; HRZ udrží všechny hmoty kladné.
- Explicitní metody potřebují jen diagonálu: žádný rozklad a žádnou paměť pro rozklad.
- Samotná Geršgorinova mez je často příliš pesimistická (menší krok, než je třeba); samotný mocninný odhad může být příliš nízký.

### Vnitřní postup
- Součinitel 1,1 u mocninného odhadu je rezerva, ne záruka. Když 100 kroků konverguje pomalu (blízká nejvyšší
  vlastní čísla), může být odhad nízký o více než 10 %. Explicitní metoda se pak stane nestabilní a zastaví se na prvním NaN.
- Info výsledku zaznamená `lambda_estimate`, `lambda_gershgorin` a `critical_step_s`.

### Kontroly
- Materiál bez hustoty se v dynamických analýzách a v modální analýze odmítne.
- NaN v explicitním řešení ho zastaví zprávou „the explicit solution became unstable“.

### Ověření
- `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact`: všechny hmoty kladné, součet s 1e-12.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: efektivní hmota tuhých tvarů = celková hmota s 1e-6.
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: použitý krok je pod kritickým krokem.

### Zdroje
1. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
2. G. H. Golub, C. F. Van Loan: Matrix Computations, 4. vydání. Johns Hopkins University Press, 2013 (Geršgorinova věta, mocninná metoda). (neověřeno)

## element_blocks

### Účel
Tuhost a hmota mimo prvky tet10: plošné pružiny, bodové hmoty v referenčních bodech nebo na plochách, plošné hmoty.
Jeden mechanismus pro každou strukturní analýzu, která eliminuje vazební rovnice.

### Metoda
Blok je symetrická plná matice K_b nebo M_b na seznamu stupňů volnosti d_b (rozšířené číslování: stupně volnosti sítě,
potom přídavných uzlů). A = řídký součet bloků. S u = T w + c (bez vazebních rovnic: T vybere volné stupně volnosti,
c = předepsané hodnoty) dostane redukovaná soustava T^T A_K T do K, - T^T A_K c do pravé strany a T^T A_M T do
konzistentní hmoty (`Space.block_map`, `blocks.insert_upper`). Vzor řídké matice dostane před sestavením každou dvojici
uzlů bloku a řídicí uzly jeho závislých uzlů (`assembly.assemble(..., groups)`, `constraints.assemble`).

### Proč tato volba
- Sestavení bloků do vzoru zachová jednu faktorizaci a symetrickou pozitivně definitní soustavu.
- Řídké součiny T^T A T používají zobrazení eliminace vazeb, pružina na tuhé ploše nebo hmota na dvojici tedy nepotřebuje
  zvláštní případ.

### Vnitřní postup
- Statika: síly bloků tuhosti A_K u se přičtou k vnitřním silám v kontrole rovnováhy; reakce pružného uložení =
  - síly jeho pružin.
- Soustředěná hmota: bloky na přídavných uzlech přesně, bloky na stupních volnosti sítě pravidlem HRZ po složkách.
- Rovnoměrné zrychlení: část M_b a na síti je uzlové zatížení stavu (`Context.add_acceleration`), část na přídavných
  uzlech jde přes `Space.inertia`.
- Typy analýz bez schopnosti „constraints“ bloky odmítnou.

### Kontroly
- Blok větší než 6000 stupňů volnosti, stupeň volnosti v bloku dvakrát, nesymetrický blok: `DiscretizationError`.
- Prvek T^T A T mimo vzor: `BlockError` (vnitřní chyba).

### Ověření
- `tests/test_masses.py` (všechny testy) a `tests/test_loads.py::test_rotation_loads_a_point_and_a_surface_mass`.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014, sestavení matic prvků. (neověřeno)

## memory_plan_precision

### Účel
Plán paměti rozhodne před rozkladem, zda se výpočet vejde do paměti a v jaké přesnosti.

### Metoda
Pravidlo přesnosti (`Factorization`, přesnost „auto“):
1. float64, když se jeho špička paměti vejde do rozpočtu (nebo když rozpočet není),
2. float32 s iteračním zpřesněním ve float64, když se vejde jen float32,
3. jinak `MemoryPlanError` s čísly. Výpočet, který by stránkoval, se nikdy nespustí.

Volající, který velký model řeší jen několikrát, si float32 vyžádá už tehdy, když plán float64 potřebuje aspoň
`mixed_above_gb` (vejde se, ale float32 je levnější): statická analýza od `MIXED_GB` = 2 GB, iterace topologické
optimalizace od 0,5 GB (`topology.ITERATION_MIXED_GB`; konečný návrh se řeší podle základního pravidla).
Analýzy s mnoha řešeními na jeden rozklad (časové kroky, Newtonovy iterace) a řešiče vlastních čísel ponechávají
základní pravidlo. Změřeno (kvádr 100 x 100 x 300 mm, 313 632 stupňů volnosti, 2 zatěžovací stavy): float64 špička 4,3 GB,
rozklad 21,6 s, řešení 1,1 s; float32 špička 2,3 GB, rozklad 12,3 s, řešení s 5 zpřesněními 2,9 s, řešení shodné na 2,5e-12.
Při 79 380 stupních volnosti (plán 0,8 GB) ušetří float32 jen 0,4 s z 2,1 s, proto tam statika zůstává ve float64.

Iterační zpřesnění [1]: X <- X + A^-1 (B - A X) pomocí rozkladu, dokud normová zpětná chyba
max_k ||r_k||_inf / (||A||_1 ||x_k||_inf + ||b_k||_inf) <= 1e-12, nejvýše 50 kroků.
Pro symetrickou matici je 1-norma rovna normě nekonečno.

Rozklad float32 potřebuje víc: samotná zpětná chyba neomezuje chybu X. Chyba X je zhruba cond(A) krát zpětná chyba
a s rozkladem float32 se zpřesňování může zastavit, i když je zpětná chyba už malá (tenká deska 300 x 300 x 0,5 mm:
zpětná chyba 4e-10 po 50 krocích, posuv o 10 % jinak; dva materiály s poměrem E 1e6: zpětná chyba 4e-14 hned, X jinak
o 2,5e-5). Řešení s rozkladem float32 se proto přijme, jen když zpřesňování konverguje: opravy se zmenšují
(poměr q = |dX_k| / |dX_k-1| < 1) a chyba zbylá po poslední opravě, odhadnutá jako max|dX| / max|X| (po sloupcích)
krát max(1, q / (1 - q)), je nejvýše `FORWARD_TOL` = 1e-8.
Proč 1e-8: když zpřesňování float32 vůbec konverguje, je cond(A) u32 < 1 (u32 = 6e-8), takže mez float64 cond(A) u64
je pod u64 / u32 = 2e-9 a 1e-8 je vždy dosažitelné; zároveň je hluboko pod jakoukoli inženýrskou přesností.
Když předpověděný počet kroků překročí limit, opravy se přestanou zmenšovat nebo se dosáhne limitu, rozklad se zopakuje
ve float64 (když se plán vejde do rozpočtu, jinak `SolverError`) a řešení začne znovu.

### Proč tato volba
- float32 sníží paměť rozkladu na polovinu. Ve FEA Studiu trvalo float32 se zpřesněním 0,42-0,50 času float64 u kompaktních těles.
- Zpětná chyba je správné kritérium přijetí: relativní reziduum tenkých dílů je velké u každého řešiče.
- Plán před rozkladem brání stránkování i pádu rslab při neúspěšné alokaci.

### Vnitřní postup
- Rozpočet: 80 % volné RAM na začátku výpočtu (psutil), nebo hodnota relace `set_memory_budget`.
- Plán používá `memory_plan(precision, nrhs)` symbolické analýzy pro daný počet pravých stran.
- Řešení se zpětnou chybou mezi 1e-12 a 1e-8 se přijme, když 50 kroků nedosáhne 1e-12; info zaznamená zpětnou chybu
  a `warning`. Tepelné analýzy kopírují varování řešiče do `info["warnings"]` (kontroly výsledků v relaci).
- Rozklad float32, který řešič odmítne nebo jehož zpřesňování nekonverguje, se zopakuje ve float64, když se plán
  float64 vejde do rozpočtu ([řešiče: rslab](solvers.md#rslab)); plán pak zůstane float64 (i pro `refactor`).
- Zpětná chyba NaN (rozběhnuté zpřesňování) je chyba, ne přijaté řešení.
- Řešič vlastních čísel a rámové analýzy používají vždy float64.
- Norma matice se spočte jednou a ponechá pro všechna další řešení (časové kroky).

### Kontroly
- Zpětná chyba nad 1e-8 po zpřesnění: `SolverError` „the system is nearly singular“.
- float32: zpřesňování, které nekonverguje na 1e-8, a plán float64 nad rozpočtem: `SolverError`
  „the refinement of the float32 factor did not converge ... does not fit the budget“.
- `MemoryPlanError`, když se zvolená přesnost nevejde.

### Ověření
Každý test s řešením kontroluje výsledky, které vyžadují zpětnou chybu blízko zaokrouhlení, například `tests/test_static.py::test_uniform_tension_is_exact` (rtol 1e-9).
`tests/test_solver.py` vynucuje cestu float32 (argument přesnosti a rozpočet mezi oběma plány) a varování.
`tests/test_solver.py::test_a_float32_solve_is_accepted_only_when_the_refinement_has_converged`: 1D Laplaceovy matice
s 10 000 a 30 000 neznámými, kde samotná zpětná chyba přijala řešení float32 jinak o 6,6e-6 a 8,6e-5: nyní do 1e-8
od float64 (druhé zopakované ve float64); s float64 nad rozpočtem je to `SolverError`.

### Zdroje
1. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2. vydání. SIAM, Philadelphia, 2002 (kapitola 12, iterační zpřesnění).
2. Dokumentace rslab (`memory_plan`, `inertia`). https://pypi.org/project/rslab/

## equilibrium_checks

### Účel
Každý výsledek statiky a ustáleného tepla se kontroluje proti svému zatížení. Výsledek, který kontrolou neprojde, uživatel nedostane.

### Metoda
- Strukturální (`feab.post.reactions_and_balance`): R = F_int - F. Reakce podpory je součet R v jejích stupních volnosti.
  Nerovnováha stavu je suma |R_volné| / (suma |F| + suma |R_vázané| + suma |F_th|). Mez `EQUILIBRIUM_TOL` = 1e-6.
- Teplo (`heat.heat_flows`): R = K T + H T - F - f_r(T) v uzlech (f_r = sálání); nerovnováha volných uzlů je
  suma |R_volné| / (suma |zatížení| + suma |R_vázané| + suma |tepla filmů| + suma |tepla sálání| + floor). Mez `BALANCE_TOL` = 1e-6.
  floor = 2e-6 suma|K| max|T| posoudí těleso bez tepelného toku podle zaokrouhlení.
- Rámy: globální rovnováha sil a momentů s přesně integrovaným zatížením (viz [analýzy: frame_static](analyses.md#frame_static)).

### Proč tato volba
Kontrola najde chybné vstupy i selhání řešiče, které dá věrohodné, ale chybné pole.
Ve FEA Studiu jednou řešič bez jakéhokoli hlášení vrátil reakci -136,8 N místo 100 N; našla to kontrola rovnováhy.

### Vnitřní postup
- Vnitřní síly dopočtu jsou ve stejných bodech rovny K u, takže správné řešení dá nerovnováhu kolem 1e-12.
- Nestacionární strukturální analýzy a odezvové analýzy kontrolu rovnováhy nemají (setrvačné síly nejsou v bilanci).
- Nestacionární tepelná analýza hlásí tepelné toky s rychlostí změny kapacity posledního kroku; její hodnota bilance je None.

### Kontroly
- Statika: nerovnováha nad 1e-6 vyvolá `EquilibriumError`.
- Ustálené teplo: nerovnováha nad 1e-6 vyvolá `HeatBalanceError`.

### Ověření
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: nerovnováha pod 1e-10.
- `tests/test_heat.py::test_linear_conduction_is_exact`: bilance pod 1e-10.
- `tests/test_session.py::test_cantilever_in_worker` (slow): nerovnováha pod 1e-8.

### Zdroje
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026 (kontroly modelu). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. Poznámky projektu FEA Studio (`CLAUDE.md`, konvence: chybná reakce řešiče nalezená kontrolou rovnováhy); ne publikace.

## mesh_convergence

### Účel
Příkaz `convergence` zkontroluje, zda veličina výsledku konverguje se sítí. Odhadne chybu diskretizace.

### Metoda
Postup Celika a kol. [3] podle Roache [1, 2] s Richardsonovou extrapolací [4]:
- reprezentativní velikost prvku h = (V / N)^(1/3), V = objem, N = prvky; h1 < h2 < h3, 1 = nejjemnější; r21 = h2 / h1, r32 = h3 / h2;
- eps21 = phi2 - phi1, eps32 = phi3 - phi2, poměr konvergence R = eps21 / eps32 [5]: 0 < R < 1 monotónní konvergence,
  -1 < R < 0 oscilační konvergence, R >= 1 nebo R <= -1 divergence;
- zjištěný řád p = |ln|eps32 / eps21| + q(p)| / ln r21, q(p) = ln((r21^p - s) / (r32^p - s)), s = sign(eps32 / eps21), iterací pevného bodu;
- phi_ext = (r21^p phi1 - phi2) / (r21^p - 1), e_a = |(phi1 - phi2) / phi1|, GCI_fine = Fs e_a / (r21^p - 1);
- Fs = 1,25 pro tři a více sítí; pro dvě sítě Fs = 3,0 a p = teoretický řád (předpoklad).

### Proč tato volba
- GCI je publikovaný a rozšířený způsob, jak uvést studii zjemňování sítě. Dává pásmo chyby, ne jen trend.
- Teoretické řády tet10 na hladkém řešení [6]: posuv 3, napětí 2, frekvence 4.
- Roachova kontrola GCI32 = r21^p GCI21 je z konstrukce blízko 1, když p pochází ze stejných tří sítí. Proto FEAB přijme
  asymptotickou oblast jen tehdy, když je konvergence monotónní A zjištěné p je do 25 % od teoretického řádu.

### Vnitřní postup
- Úrovně: síť analýzy, potom `levels - 1` sítí, každá `ratio` (výchozí 1,5) krát jemnější. `refine` global mění size,
  min_size, velikosti dílů, koulí a ploch; `local` mění jen velikosti koulí a ploch.
- Analýza a každý zdroj na stejné síti se v každé úrovni řeší znovu. Zdroje na jiných sítích zůstanou (jejich pole se
  přenášejí, viz [vazby: mesh_transfer](links.md#mesh_transfer)).
- Veličiny: `max_von_mises` (model, díl nebo výběr; s polohou), `von_mises_at` a `displacement_at` v bodě (interpolace tet10;
  složka x, y, z nebo velikost), `frequency` pružného tvaru `mode`.
- p se počítá ze tří nejjemnějších sítí; při více úrovních dává `p_triplets` řád každé trojice.
- Po běhu se obnoví nastavení sítě a výsledky v mezipaměti. První úroveň je současná síť, takže její výsledky zůstanou.
- Všechny hodnoty jsou JSON (MCP).
- Adaptivní zjemnění (`adapt_mesh`): řešení, odhad Zienkiewicz-Zhu pro každý stav; dokud největší relativní chyba eta
  překračuje cíl, dostane `spheres` prvků s největším ukazatelem eta_e zjemňovací kouli (nejméně dvě mediánové velikosti
  prvku od sebe; poloměr 2 h, velikost `factor` h daného prvku) a analýza se řeší znovu. Na rozdíl od `convergence`
  zjemněná síť zůstane. Singulární bod si chybu ponechá: cykly pak skončí nad cílem.

### Kontroly
- Varování: r21 pod 1,3.
- Singularita: divergence, nebo p pod 0,5. Výsledek má `singular` a varování (hrana podpory, bodová síla, ostrá vnitřní hrana).
- Varování: maximum se mezi dvěma úrovněmi posune o více než 2 prvky (2 h jemnější sítě).
- Varování: maximum na nejjemnější síti leží do 1,5 prvku od uzlů výběru podpory.
- Dvě úrovně se stejným h (velikost omezuje geometrie): chyba.
- FEAB nemá jinou klasifikaci singularit: bodovou sílu nebo vnitřní hranu najde jen nekonvergence.

### Ověření
- `tests/test_meshes.py::test_gci_of_an_exact_power_law`: phi = 2 + 0,3 h^2 dá p = 2 na 1e-10 a phi_ext = 2 na 1e-12; dvě
  sítě používají Fs 3,0; phi = 10 h^-0,3 je označeno jako singulární.
- `tests/test_meshes.py::test_convergence_of_an_exact_frequency`: kvádr 40 x 10 x 10 mm na posuvných podporách, první frekvence =
  polovina podélné vlny sqrt((lambda + 2 mu) / rho) / (2 L) = 75012,248 Hz (přesně [7]). Velikosti 4; 2,67; 1,78 mm (Gmsh):
  p = 3,49 (teorie 4), monotónní, asymptotická; phi_ext = 75012,2474 (relativní chyba 6e-9, nejjemnější síť 2,2e-7); pásmo GCI
  [75012,243; 75012,286] obsahuje přesnou hodnotu. 3 úrovně za 7-8 s.
- `tests/test_meshes.py::test_convergence_flags_the_clamped_edge_and_hot_spot_refinement`: konzola s vetknutou plochou, max. von
  Mises 234,5; 237,0; 268,2 MPa: monotónní divergence, p = -6,0, varování singularita, posun maxima, maximum u podpory.

### Zdroje
1. P. J. Roache: Perspective: A method for uniform reporting of grid refinement studies. Journal of Fluids Engineering 116 (3), 405-413, 1994.
2. P. J. Roache: Quantification of uncertainty in computational fluid dynamics. Annual Review of Fluid Mechanics 29, 123-160, 1997.
3. I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, P. E. Raad: Procedure for estimation and reporting of uncertainty due to discretization in CFD applications. Journal of Fluids Engineering 130 (7), 078001, 2008.
4. L. F. Richardson: The approximate arithmetical solution by finite differences of physical problems involving differential equations, with an application to the stresses in a masonry dam. Philosophical Transactions of the Royal Society A 210, 307-357, 1911.
5. F. Stern, R. V. Wilson, H. W. Coleman, E. G. Paterson: Comprehensive approach to verification and validation of CFD simulations - Part 1. Journal of Fluids Engineering 123 (4), 793-802, 2001. (strany neověřeny)
6. G. Strang, G. J. Fix: An Analysis of the Finite Element Method. Prentice-Hall, 1973 (řády chyb posuvů, napětí a vlastních čísel). (kapitola neověřena)
7. K. F. Graff: Wave Motion in Elastic Solids. Ohio State University Press, 1975 (podélné vlny). (neověřeno)

## mesh_quality

### Účel
Zdeformovaná síť se vyřeší bez chyby a dá špatná napětí. Kontrola kvality sítě najde převrácené, přeložené a špatně tvarované
prvky tet10 vygenerované sítě před výpočtem: v kontrole nastavení, v příkazu `mesh_quality` a v obarvení okna Kvalita sítě.

### Metoda
Tři míry každého prvku tet10 (`feab/mesh/quality.py`):
- Poměr Jacobiánů = min det J / max |det J| izoparametrického zobrazení x(r, s, t) = sum N_j x_j ve 4 Gaussových bodech
  pravidla tuhosti a ve 4 rozích. Se středovými uzly uprostřed přímých hran je det J konstantní (poměr 1). Zakřivené nebo
  posunuté středové uzly ho mění. Poměr <= 0: det J mění znaménko, prvek je převrácený nebo přeložený. Je to minJ / maxJ
  Gmsh pro prvky vyššího řádu [1] a převrácená hodnota Jacobian ratio ANSYS MAPDL (max / min) [2]. Středový uzel jedné
  hrany posunutý na alfa násobek hrany dá přesně (4 alfa - 1) / (3 - 4 alfa); čtvrtinový bod (alfa = 1/4) dá 0.
- Poměr poloměrů = 3 r_in / R_circ rohového čtyřstěnu: 1 pro pravidelný čtyřstěn, k 0 pro plochý (sliver), jehlu, klín nebo
  čepičku. Je to míra gamma Gmsh [1].
- Nejmenší a největší úhel mezi stěnami (dihedrální úhel) rohového čtyřstěnu (70,53° pro pravidelný). Úhel blízko 180° kazí
  gradient interpolace (přetvoření, napětí); úhel blízko 0° kazí podmíněnost matice tuhosti [3].

Meze (konstanty `feab/mesh/quality.py`):

| Míra | Špatná | Neplatná | Zdroj |
|---|---|---|---|
| Poměr Jacobiánů | < 0,1 | <= 0 | Gmsh optimalizuje prvky vyššího řádu pod `Mesh.HighOrderThresholdMin` = 0,1 [1]; ANSYS varuje při max / min > 30 [2]; každý řešič se zastaví při det J <= 0 (CalculiX, Abaqus „negative Jacobian“) |
| Poměr poloměrů | < 0,1 | - | Gmsh optimalizuje čtyřstěny pod gamma = 0,3 (`Mesh.OptimizeThreshold`) [1]; 0,1 značí degenerovaný čtyřstěn |
| Úhel mezi stěnami | < 5° nebo > 170° | - | meze úhlů stěn Abaqus/CAE Verify Mesh (5 / 170°) [4], použité na úhly mezi stěnami [3] |

### Proč tato volba
- Poměr Jacobiánů je jediná míra, která vidí středové uzly: plochý čtyřstěn s přímými hranami má poměr 1, dokonale tvarovaný
  rohový čtyřstěn s přeloženou zakřivenou hranou má poměr < 0. Míry tvaru rohového čtyřstěnu vidí, co Jacobián nevidí. Potřeba
  jsou obě.
- Vzorkovací body jsou body, kde se integruje tuhost (záporné det J tam = špatná tuhost), a rohy (kam se extrapolují napětí a kde
  se zakřivená hrana přeloží nejdřív).
- Meze podle používaného síťovače a řešičů: nahlásí se síť, kterou by Gmsh ještě optimalizoval.

### Vnitřní postup
- `tet10_quality(nodes, tets)` je vektorizovaný NumPy po dávkách 200000 prvků (jeden maticový součin pro 8 Jacobiánů,
  vektorové součiny rozepsané). Síť bez čtyřstěnů (hex20, plošné díly) dá prázdný výsledek.
- `mesh_quality_of(mesh)` drží výsledek na objektu sítě: jeden výpočet na vygenerovanou síť (sezení drží jeden objekt sítě na
  klíč sítě), jakkoli často kontrola nastavení běží.
- `check_setup`: převrácený prvek = chyba `mesh_inverted`; plochý prvek (poměr poloměrů pod 1e-6 nebo úhel mezi stěnami nad
  179°, typicky hrana jednoho tělesa ležící ve stěně dotýkajícího se tělesa) = chyba `mesh_degenerate` s díly, nejhorším prvkem
  a kvádrem, ve kterém všechny leží (hlásí je i příkaz `mesh`); poměr Jacobiánů pod 0,1 = varování `mesh_distorted`; špatný tvar
  v 1 % prvků nebo více = varování `mesh_poor_shape`, méně = poznámka. Každá zpráva uvádí počet, nejhorší prvek s polohou
  a nápravu: jemnější síť nebo místní zjemnění, `curvature_elements`, `high_order_optimize` nebo `second_order_linear`,
  odstranění drobných prvků geometrie.
- `mesh_quality(mesh, per_element, worst)`: meze, počty (celkem a po dílech), min / průměr / max každé míry, nejhorší prvky
  (index od 0, díl, hodnota, těžiště); pole všech prvků jen s `per_element`.
- Okno: obarvení Kvalita sítě ukazuje v každém uzlu povrchu nejmenší poměr Jacobiánů prvků v tom uzlu, s legendou výsledků.
- Čas: 0,45 s pro 100 000 prvků, 4,5 s pro 1 000 000 (jednou na síť).

### Kontroly
- Kontrola nastavení zablokuje výpočet při převrácených prvcích (chyba) a zeptá se při zdeformovaných (varování).
- Jádro se zastaví s `ElementError` při det J <= 0 v Gaussově bodě (viz [tet10](#tet10)); kontrola to najde dřív, i v rozích
  a pro analýzy v CalculiX.

### Ověření
- `tests/test_mesh_quality.py::test_regular_tet10_is_perfect`: poměr 1, poměr poloměrů 1, úhel 70,53°; měřítko, otočení
  a posun je nemění.
- `tests/test_mesh_quality.py::test_shifted_mid_side_node_gives_the_exact_jacobian_ratio`: (4 alfa - 1) / (3 - 4 alfa) pro
  alfa = 0,4; 0,3; 0,28 na 1e-6.
- `tests/test_mesh_quality.py::test_inverted_and_folded_elements_are_invalid`: prohozené rohy -1, čtvrtinový bod 0, za ním < 0.
- `tests/test_mesh_quality.py::test_sliver_has_a_poor_shape_but_a_perfect_jacobian`.
- `tests/test_mesh_quality.py::test_check_setup_errors_on_inverted_and_warns_on_distorted_elements`,
  `test_check_setup_warns_on_many_slivers`, `test_quality_is_computed_once_per_mesh`,
  `test_window_colours_the_surface_by_mesh_quality`.

### Zdroje
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual (volby Mesh.HighOrderThresholdMin, Mesh.OptimizeThreshold; plugin AnalyseMeshQuality). https://gmsh.info/doc/texinfo/gmsh.html
2. Ansys Mechanical APDL Theory Reference, oddíl „Element shape testing“ (Jacobian ratio; meze SHPP). (číslo oddílu neověřeno)
3. J. R. Shewchuk: What is a good linear finite element? Interpolation, conditioning, anisotropy, and quality measures. University of California at Berkeley, 2002.
4. Abaqus/CAE User's Guide, „Verifying your mesh“ (výchozí kritéria tvaru). (neověřeno)
