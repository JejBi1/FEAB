# Metody jádra

Jádro (`feab/kernel/`) je vlastní konečněprvkový kód FEAB: prvky, sestavení matic, zatížení, napětí, teplo, hmotnost a rozhraní
k řešiči. Vlastní řešič rovnic ani vlastních čísel nemá ([řešiče](solvers.md)).

| Téma | Hesla |
|---|---|
| Prvky a materiály | [tet10](#tet10), [hex20](#hex20), [orthotropic_material](#orthotropic_material), [temperature_dependent_material](#temperature_dependent_material) |
| Podpory a rovnice mezi uzly | [constraint_elimination](#constraint_elimination), [rigid_body_elimination](#rigid_body_elimination), [element_blocks](#element_blocks) |
| Zatížení a napětí | [load_integration](#load_integration), [recovery](#recovery), [thermal_strain](#thermal_strain), [mass](#mass) |
| Teplo | [heat_conduction](#heat_conduction), [convection_film](#convection_film), [contact_conductance](#contact_conductance), [radiation_film](#radiation_film), [cavity_radiation](#cavity_radiation), [solar_load](#solar_load) |
| Důvěra ve výsledek | [memory_plan_precision](#memory_plan_precision), [equilibrium_checks](#equilibrium_checks), [mesh_convergence](#mesh_convergence), [mesh_quality](#mesh_quality) |

- Numba přeloží funkce jádra do strojového kódu při jejich prvním použití a uloží je do mezipaměti na disku. Po instalaci nebo
  aktualizaci je okno přeloží při vaší práci, asi za minutu. Čeká na to jen výpočet spuštěný dřív nebo bez okna.
- Mnoho funkcí běží ve více vláknech. Každý řádek matice tvoří jedno vlákno, vždy v pořadí prvků. Výsledek proto nezávisí na
  počtu vláken, bit po bitu.

## tet10

### Účel
Desetiuzlový čtyřstěn, jediný objemový prvek vlastního jádra. Nese strukturální analýzy (3 stupně volnosti v uzlu) i tepelné
analýzy (1 stupeň volnosti v uzlu). Sítě ze šestistěnů a klínů počítá CalculiX, viz [hex20](#hex20).

### Metoda
Uzly v pořadí CalculiX C3D10: rohy 0-3, potom středové uzly hran 01, 12, 20, 03, 13, 23.
Kvadratické Lagrangeovy tvarové funkce, u = 1 - r - s - t:

```
rohy:           u (2u - 1)   r (2r - 1)   s (2s - 1)   t (2t - 1)
středové uzly:  4ur   4rs   4su   4ut   4rt   4st
```

| Integrál | Pravidlo | Přesné pro |
|---|---|---|
| Tuhost, vodivost, objemová síla, teplotní síla, napětí | 4 Gaussovy body, váha každého 1/24, barycentrické (a, b, b, b) a permutace, a = 0.5854101966249685, b = 0.1381966011250105 | stupeň 2 [1]: B^T C B přímého prvku |
| Hmotnost, tepelná kapacita | 64 bodů: 4 x 4 x 4 Gaussových-Legendreových bodů převedených z krychle [4, 5] | stupeň 5: N_i N_j (stupeň 4) přímého prvku |
| Plochy (tri6) | 6 bodů (Dunavant) [6] | stupeň 4 |

Kolapsové (Duffyho) zobrazení 64 bodů, jeho jakobián je ve vahách; n bodů ve směru je přesných do stupně 2n - 3:

```
(a, b, c) -> (a, b (1 - a), c (1 - a)(1 - b))      jakobián (1 - a)^2 (1 - b)
```

Izotropní pružnost, Voigtovo pořadí xx yy zz xy xz yz s inženýrskými smykovými přetvořeními:

```
lambda = E nu / ((1 + nu)(1 - 2 nu))      mu = E / (2 (1 + nu))
```

### Proč tato volba
- Kvadratický čtyřstěn vysíťuje automaticky každé těleso z CAD a v ohybu se nezamyká.
- Čtyřbodové pravidlo je pravidlo CalculiX C3D10 [2, 3]. Výsledky na stejné síti lze přímo porovnat.
- Vyšší pravidlo pro tuhost by přímým prvkům nic nepřineslo a toto srovnání by pokazilo.
- Kolapsované Gaussovo pravidlo se snadno vytvoří pro každý řád. Symetrická pravidla s méně body existují, ale nejsou potřeba.

### Vnitřní postup
- Zakřivené prvky (středové uzly na zakřivených plochách) mají proměnný det J. Pravidla pak nejsou přesná; chyba klesá
  s velikostí prvku.
- Prvek s přímými hranami dostane hmotnost jako det J krát jedna referenční matice. Výsledek je stejný jako se 64 body.
- det J tuhosti se kontroluje jen ve 4 Gaussových bodech. Kontrola sítě se dívá i do rohů, viz [mesh_quality](#mesh_quality).

### Kontroly
det J <= 0 v Gaussově bodě: `ElementError` „inverted or degenerate element“ s nejmenší hodnotou ze všech prvků.

### Ověření

| Test | Případ | Mez |
|---|---|---|
| `tests/test_static.py::test_uniform_tension_is_exact` | patch test | posuvy a napětí 1e-9, smyková napětí 1e-8 |
| `tests/test_static.py::test_cantilever_tip_deflection` | Timošenkův nosník, dva prvky po výšce | 2 % |
| `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact` | celková hmotnost | 1e-12 |

### Zdroje
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání. Butterworth-Heinemann, 2013. (neověřeno)
2. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, oddíl „Ten-node tetrahedral element (C3D10)“. https://www.dhondt.de/ccx_2.22.pdf
3. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
4. M. G. Duffy: Quadrature over a pyramid or cube of integrands with a singularity at a vertex. SIAM Journal on Numerical Analysis 19 (6), 1260-1262, 1982.
5. A. H. Stroud: Approximate Calculation of Multiple Integrals. Prentice-Hall, Englewood Cliffs NJ, 1971 (kónická součinová pravidla).
6. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21, 1129-1148, 1985.

## hex20

### Účel
Kvadratické šestistěny a klíny pro díly, které vyplní strukturovaná síť: bloky, vysunutí, rotace bloku. Počítá je CalculiX;
vlastní jádro zůstává jen pro tet10. Berou je tyto analýzy:

- `static` a `modal`, řešené v CalculiX místo ve vlastním jádře;
- `nonlinear_static` a `nonlinear_dynamic`.

### Metoda

| Nastavení sítě | Význam |
|---|---|
| `element` | `tet10` (výchozí) nebo `hex20` |
| `hex_full_integration` | false (výchozí): C3D20R; true: C3D20 |

Gmsh udělá každý objem transfinitní (`feab/mesh/worker.py`), s neúplným druhým řádem (serendipity):

| Objem | Prvek | CalculiX |
|---|---|---|
| 6 čtyřstranných ploch | 20uzlový šestistěn, 8uzlové plochy | C3D20R nebo C3D20 |
| 2 trojstranné a 3 čtyřstranné plochy | 15uzlový klín, 6uzlové konce | C3D15 |

- Velikost prvku (`size`, `part_sizes`) určí počet uzlů křivky. Protilehlé křivky čtyřstranné plochy mají společný počet: platí
  největší.
- Trojúhelník klínu má zdegenerovaný roh. Jeho dvě křivky v tomto rohu a odpovídající roh druhého trojúhelníku dostanou stejný
  počet uzlů.
- Síť ukládá pořadí uzlů CalculiX. Je to i pořadí VTK (typy buněk 25 a 26), které zapisuje `export_results`.

Hrany středových uzlů (rohy jsou stejné):

| Prvek | Gmsh | CalculiX |
|---|---|---|
| šestistěn, uzly 8-19 | 01 03 04 12 15 23 26 37 45 47 56 67 | 01 12 23 30 45 56 67 74 04 15 26 37 |
| klín, uzly 6-14 | 01 02 03 12 14 25 34 35 45 | 01 12 20 34 45 53 03 14 25 |

Zatížení zůstávají konzistentní uzlové síly FEAB (`*CLOAD`):

| Zatížení na | Gaussovo pravidlo |
|---|---|
| 8uzlové ploše | 3 x 3 |
| 6uzlovém konci klínu | 6 bodů |
| objemu šestistěnu | 3 x 3 x 3 |
| objemu klínu | 6 x 3 |

Derivace tvarových funkcí se počítají komplexním krokem [4].

### Proč tato volba
- Strukturovaná síť hex20 přenese ohyb s menším počtem uzlů než tet10 a v tenkých stěnách dává hladká napětí.
- Prvky má CalculiX, takže FEAB nepotřebuje vlastní tuhost šestistěnu. Zatížení, reakce a kontrola rovnováhy jsou stejné jako
  u tet10.
- Smíšená síť tet / hex není možná: plocha quad8 se na plochu tet10 nenapojí bez jehlanů a ty CalculiX nemá.
- FEAB nastavuje transfinitní síť sám. `setTransfiniteAutomatic` z Gmsh přeskočí pětistěnné objemy; vlastní postup dělá i klíny
  a pojmenuje objem, který strukturovat nejde.

### Vnitřní postup
- FEAB zapíše lineární vstupní soubor a z CalculiX přečte posuvy, reakce a uzlová napětí (`feab/analyses/_hex.py`). Pak
  následuje vlastní kontrola rovnováhy.
- `modal`: frekvence a tvary jsou z CalculiX. Participační faktory a efektivní hmotnosti používají soustředěné uzlové hmotnosti,
  jsou tedy odhad.
- Pohled kreslí 8uzlovou plochu jako 6 lineárních trojúhelníků.

Na síti hex se odmítne, s chybou, která žádá síť tet10:
- každý jiný typ analýzy a předepjatý základní stav v `static` nebo `modal`;
- šrouby, svary, kontakty, podpory jen v tlaku a svázané plochy;
- zjemňovací koule, velikosti na plochách a otisky;
- příkazy pro odhad chyby, adaptivní a místní zjemnění, konvergenci, cesty, síly v řezu, trhliny, šrouby, svary a křížovou
  kontrolu.

### Kontroly
- Objem, který není šestistěnný ani pětistěnný blok: „hex20 cannot structure volume N (part P)“.
- Jiný typ prvku v objemu po síťování: stejný druh chyby.

### Ověření
`tests/test_hex20.py`:

| Případ | Odchylka | Mez |
|---|---|---|
| Smíšené šestistěny a klíny: objem a plocha povrchu; výslednice síly a tíhy přesně | | 1e-12 |
| Patch test, 2 x 2 x 2 hex20 s posunutým prostředním uzlem; patch test klínů | | posuv 1e-6, napětí 1e-4 |
| Konzola, C3D20R a C3D20 proti tet10 | 1e-4 | 2e-3 |
| Tatáž konzola proti Timošenkovi | 0.8 % (vetknutý konec) | 2 % |
| Trojboký hranol pod silou, tlakem a tíhou proti tet10 | 1.7e-4 | 5e-3 |
| První čtyři frekvence kvádru proti tet10 | 1e-4 | 2e-3 |

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, oddíly "Twenty-node brick element (C3D20)" a
   "Fifteen-node wedge element (C3D15)". https://www.dhondt.de/ccx_2.22.pdf
2. C. Geuzaine, J.-F. Remacle: Gmsh Reference Manual, oddíly "Node ordering" a "Transfinite meshes". https://gmsh.info/doc/texinfo/gmsh.html
3. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání. Butterworth-Heinemann, 2013 (prvky serendipity). (neověřeno)
4. J. R. R. A. Martins, P. Sturdza, J. J. Alonso: The complex-step derivative approximation. ACM Transactions on Mathematical Software 29 (3), 245-262, 2003.

## orthotropic_material

### Účel
Pružnost s různými moduly ve třech kolmých osách: vláknové kompozity, dřevo, válcované a tištěné materiály. Souřadné systémy,
které materiál natáčejí, slouží i podporám a zatížením v místních osách.

### Metoda
Souřadný systém: počátek, osa z a osa x, která se udělá kolmá k z; y = z x x.
- Pravoúhlý: všude stejné osy.
- Válcový: v bodě e_r od osy k bodu, e_theta = e_z x e_r, e_z. Bod na ose bere jako e_r osu x.

| Pole materiálu | Význam |
|---|---|
| `model` | `orthotropic` |
| `E`, `E2`, `E3` | E1, E2, E3 |
| `nu`, `nu13`, `nu23` | nu12, nu13, nu23 |
| `G12`, `G13`, `G23` | smykové moduly |
| `k`, `k2`, `k3` | vodivost podél os; `k2`, `k3` 0 = `k` |
| `orientation` | pravoúhlý souřadný systém os 1 2 3 = x y z; prázdné = globální |

Poddajnost v osách materiálu, Voigtovo pořadí 11 22 33 12 13 23 s inženýrským smykem, C = S^-1 [1]:

```
S11 = 1/E1        S22 = 1/E2        S33 = 1/E3
S12 = -nu12/E1    S13 = -nu13/E1    S23 = -nu23/E2
S44 = 1/G12       S55 = 1/G13       S66 = 1/G23
```

Řádky R jsou osy materiálu v globálních souřadnicích a T transformuje přetvoření, eps_local = T eps_global:

```
C_global = T^T C T                    (energie přetvoření eps^T C eps je v obou osách stejná [2])
K_global = R^T diag(k, k2, k3) R
```

### Proč tato volba
- Prvky berou plnou matici 6 x 6 na materiál. Každá strukturální analýza těles proto vezme ortotropní materiál beze změny.
- Jedna orientace na materiál drží data malá. Materiál podél válcového systému (vinuté trubky) potřebuje matici na prvek; odmítne
  se.
- Teplotní roztažnost zůstává izotropní (jedna alpha), protože teplotní síla bere jednu alpha na materiál.

### Vnitřní postup
- CalculiX dostane matici jako `*ELASTIC, TYPE=ANISO` s 21 konstantami [3], Nastran jako MAT9 ve svém pořadí x y z xy yz zx.
  Srovnání s těmito programy tak používá přesně matici FEAB.
- Objemové díly berou materiál ve strukturálních i tepelných analýzách. Ortotropní mohou být i vrstvy vrstvené skořepiny, viz
  [skořepiny: shell_layup](shells.md#shell_layup).
- Ostatní skořepinové díly a 2D řezy berou ve strukturálních analýzách jen izotropní materiály; chyba materiál jmenuje.

### Kontroly
- `SchemaError`: hodnota E, E2, E3, G12, G13, G23, která není > 0; orientace, která neexistuje nebo není pravoúhlá; osa x
  souřadného systému rovnoběžná s z.
- `DiscretizationError`: poddajnost, která není pozitivně definitní. Podmínky:

```
nu12^2 < E1/E2      nu13^2 < E1/E3      nu23^2 < E2/E3
1 - nu12 nu21 - nu23 nu32 - nu13 nu31 - 2 nu21 nu32 nu13 > 0
```

### Ověření
`tests/test_orthotropic.py`:
- stejné konstanty dají izotropní matici s 1e-12; členy poddajnosti; vodivost v osách materiálu;
- energie přetvoření se náhodným otočením nemění; osa 1 podél globální y dá E1 podél y;
- rovnoměrný tah kvádru podél x a y, s otočením i bez něj, je přesný (patch test, 1e-9);
- karty CalculiX a Nastranu;
- šikmo natočený materiál: statika a první dvě vlastní frekvence se rovnají CalculiX na stejné síti.

### Zdroje
1. R. M. Jones: Mechanics of Composite Materials, 2. vydání. Taylor & Francis, 1999, kapitola 2. (neověřeno)
2. T. C. T. Ting: Anisotropic Elasticity. Oxford University Press, 1996, kapitola 2 (transformace matice pružnosti). (neověřeno)
3. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, *ELASTIC (TYPE=ANISO). https://www.dhondt.de/ccx_2.22.pdf

## temperature_dependent_material

### Účel
Vlastnosti, které se mění s teplotou (oceli nad 300 °C, hliník, plasty), zadané tabulkou. FEAB tabulku vyčíslí všude, kde analýza
zná teplotu. Kde ji nezná, použije konstanty a varuje.

### Metoda
`temperature_table` materiálu má řádky s `T` a libovolnými z `E`, `nu`, `alpha`, `k`, `cp`, `Re`, `Rm`.
- Prázdná buňka: vlastnost při této teplotě není zadaná.
- Každá vlastnost je lineární mezi svými řádky a konstantní pod prvním a nad posledním, jako v CalculiX a Abaqus [1].
- Vlastnost, kterou žádný řádek neuvádí, je konstanta materiálu. Prázdná tabulka nic nemění.
- Tabulku má 12 materiálů knihovny; tabulky S235, S275 a S355 jsou z EN 1993-1-2 [3].

**`alpha` musí být sečná hodnota od T_ref teplotního zatížení.** Příručky ji uvádějí od 20 °C. Teplotní přetvoření [1]:

```
eps_th = alpha(T) (T - T_ref)
```

Každý prvek bere vlastnosti při své objemové střední teplotě, přesné pro přímý tet10:

```
T_e = -1/20 sum T_corner + 1/5 sum T_mid
```

Co která analýza vyčísluje:

| Analýza nebo posouzení | Teplota | Vlastnosti |
|---|---|---|
| `static`, `nonlinear_static`, `nonlinear_dynamic` | T_ref + dT teplotního zatížení; stav bez něj: T_ref | E, nu, alpha; nelineární typy i zpevnění při Re(T) |
| `heat`, `transient_heat` | řešení | k(T), cp(T) |
| `modal`, `buckling` | teplotní stav připojené statické analýzy (základní stav) | E, nu, alpha na prvek |
| `modal` bez základního stavu, `shell_static`, `shell_modal`, `twod_modal` | nastavení `material_temperature` [°C], všechny díly | E, nu, alpha na materiál; samo nastavení teplotní přetvoření nedává |
| `harmonic`, `random_vibration`, `response_spectrum` | teplota modální báze | E, nu na prvek |
| `twod_static` s `twod_temperature` | ohřáté díly T_ref + dT, ostatní T_ref (nastavení `T_ref`, výchozí 20 °C) | E, nu, alpha na stav a díl |
| `transient`, `explicit_dynamics` s teplotním zatížením | T_ref | E, nu, alpha při T_ref, s varováním |
| Součinitele bezpečnosti, posouzení plasticity, rezervy, svary, únava ze statického zdroje | teploty uzlů výsledku | Re(T), Rm(T), E(T) |
| `topology`, `arc_length`, rámy, rámové pruty, vrstvy skladeb, pevnostní třídy šroubů | žádná | konstanty, s varováním |

Teplo s k(T) a cp(T):
- Ustálené: Picardova iterace, T_n+1 = K(T_n)^-1 F, ve smyčce a s tolerancemi sálání
  ([analýzy: heat](analyses_statics.md#heat)). Sálání si ponechá svou Newtonovu tečnu.
- Nestacionární, implicitní: Picardova iterace v každém kroku. cp je sečna entalpie níže, takže každý krok uloží přesně změnu
  entalpie každého prvku.
- Nestacionární, explicitní: k a cp při teplotách na začátku každého kroku, stejné pro jeho podkroky. Stabilní krok bere největší k
  a nejmenší cp z celé tabulky.

```
cp_secant = (H(T_n+1) - H(T_n)) / (T_n+1 - T_n)      H = int cp dT
```

Posouzení s tabulkou:
- únava: Rm(T) nejteplejšího posuzovaného stavu v každém uzlu, v korekci na střední napětí, v odhadu Wöhlerovy křivky
  S_D = 0.5 Rm(T) a v odhadu deformační křivky životnosti, který bere i E(T);
- svary: f_u a f_y jsou nejmenší Rm(T) a Re(T) na čarách svarů; hodnoty zadané uživatelem a třída přídavného materiálu zůstanou;
- plasticita: E(T) pro křivku Neubera a Glinky;
- rezervy (modul feab-space): Re(T), Rm(T) v každém uzlu; kombinace bere nejteplejší ze svých stavů.

### Proč tato volba
- Jedna teplota na prvek znamená jednu matici pružnosti na prvek. Chyba je chybou vlastnosti po částech konstantní a klesá
  s velikostí prvku (deska s k(T): 0.6 % se 4 prvky, 0.16 % s 10).
- Picard místo Newtona pro k(T): přesná tečna není symetrická a řešič rozkládá symetrické matice. Picard konverguje lineárně, asi
  10 iterací, když se k v rozsahu zdvojnásobí.
- Samotné cp při T_n+1 by nezachovalo energii kroku.

### Vnitřní postup
- Zatěžovací stavy se stejným teplotním polem mají společnou tuhost. Ostatní pole se řeší jedno po druhém.
- CalculiX dostane `*ELASTIC` a `*EXPANSION, ZERO=T_ref` v bodech tabulky a teploty T_ref a T_ref + dT.
- Nelineární typy dostanou i `*PLASTIC` v každém bodě sloupce Re, křivku zpevnění přepočtenou na Re(T), pro izotropní,
  kinematické i kombinované zpevnění [1].
- Síly a napětí, které posouzení znovu počítá z posuvů, používají E, nu a alpha řešení.
- `info["temperature_dependent"]` výsledku říká, co se vyčíslilo.

Není pokryto:

| Případ | Co udělá FEAB |
|---|---|
| k(T), cp(T) s časovou křivkou předepsané teploty nebo v explicitním schématu se sáláním | chyba |
| k(T), cp(T) na skořepinovém dílu tepelné analýzy | chyba; použijte konstanty nebo objemový díl |
| Několik teplotních polí spolu se šrouby, pružinami nebo kombinacemi zatížení | chyba |
| Pole v `transient` a `explicit_dynamics` | hodnoty při T_ref, varování |
| Pevnost pevnostních tříd šroubů, vrstev a rámových prutů | konstanty, varování |
| Smykové parametry deformační kritické roviny | sigma_y = Re |
| Tepelný vstupní soubor CalculiX (`*CONDUCTIVITY`, `*SPECIFIC HEAT`) | nezapisuje se |

### Kontroly
`SchemaError`:
- teploty nerostou od řádku k řádku; žádný řádek neuvádí vlastnost;
- E, k nebo cp není kladné; nu mimo -0.99 až 0.4999;
- E nebo nu v tabulce ortotropního materiálu;
- sloupec k nebo cp bez kladné konstanty k nebo cp.

`DiscretizationError`:
- teplotní zatížení s různými T_ref v jedné analýze;
- několik teplotních polí se šrouby, pružinami nebo kombinacemi;
- `material_temperature`, která není číslo.

Další chyby: `material_temperature` spolu se základním stavem závislým na teplotě v `modal`; posuzované stavy šroubů nebo svarů
s různými teplotními poli.

`check_setup` dá varování `temperature_table` s důvodem, když analýza použije konstanty nebo hodnoty při T_ref. Výsledek ho opakuje.

### Ověření
`tests/test_temperature_dependent.py`:

| Případ | Mez |
|---|---|
| Interpolace, entalpie a střední hodnota prvku; prázdná tabulka dá stejný soubor i výsledky | přesně |
| Ustálená deska, k = k0 (1 + beta T), 10 prvků, proti Kirchhoffovu řešení [2] | teplota 0.16 % (naměřeno), tok 1 % |
| Nestacionární s cp(T) proti entalpické bilanci zpětného Eulera | 1e-4 |
| Volná tyč alpha(T) (T - T_ref) L; držená tyč -E(T) alpha(T) dT | přesně |
| Tyč s lineární teplotou proti 1D integrálu | 1 % |
| Stejný model v CalculiX | posuvy 1e-7, von Mises 1e-5 |
| Re(T), Rm(T) v součinitelích bezpečnosti a v posouzení plasticity | |

`tests/test_temperature_coverage.py`:

| Případ | Mez |
|---|---|
| Ohřátá tyč, frekvence ze základního stavu proti konstantnímu E(320 °C); poměr sqrt(E(T) / E) | 1e-6 |
| Totéž s `material_temperature` | 1e-9 |
| Ohřátý sloup s drženou patou, součinitel vzpěru proti E(320) | 1e-6 |
| Harmonická odezva na ohřáté bázi, von Mises | 1e-5 |
| Skořepinový pás při 320 °C proti E(320), vlastní řešič i CalculiX | 1e-6 |
| Držený 2D pás, sigma = -E(T) alpha(T) dT / (1 - nu), oba řešiče | 1e-4 |
| `twod_modal`, poměr sqrt(E(T) / E) | 1e-6 |
| Rezervy s Re(T), Rm(T) | přesně |
| Odhad chyby eta rovnoměrného napětí za tepla | 1e-6 |
| Explicitní teplo proti Crank-Nicolsonovi s k(T), cp(T) | 1 % nárůstu |

Stejný soubor testuje explicitní dynamiku při T_ref, pevnosti svarů, odhad Wöhlerovy křivky z Rm(T), kombinované zpevnění po
teplotách ve vstupním souboru a varování.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.22, *ELASTIC, *EXPANSION (ZERO), *PLASTIC, *INITIAL CONDITIONS. https://www.dhondt.de/ccx_2.22.pdf
2. M. N. Ozisik: Heat Conduction, 2. vydání. Wiley, 1993, kapitola 11 (Kirchhoffova transformace). (neověřeno)
3. EN 1993-1-2: Navrhování ocelových konstrukcí, navrhování konstrukcí na účinky požáru, 3.2 (teplotně závislé E, fy, alpha, k, cp oceli). (neověřeno)

## constraint_elimination

### Účel
Podpory a předepsané hodnoty se z rovnic vyloučí. Řešič dostane jen volné stupně volnosti, ve strukturálních i tepelných analýzách.

### Metoda
Volné stupně volnosti f, držené c s předepsanými hodnotami g:

```
K_ff u_f = F_f - K_fc g
```

- FEAB přičítá člen K_fc g na pravou stranu prvek po prvku. Plnou matici nikdy nesestaví.
- Matice se ukládá jako horní trojúhelník v CSR (řádek <= sloupec, indexy int32).
- Reakce se počítají z vnitřních sil, viz [recovery](#recovery).

Předepsané hodnoty:

| Kde | Hodnota |
|---|---|
| Všechny analýzy | nula nebo zadaná hodnota, v čase konstantní |
| `transient_heat` | také časová křivka předepsané teploty |
| `nonlinear_static` | také hodnota pro každý zatěžovací stav: `case_displacement`, `remote_displacement` |

### Proč tato volba
- Matice zůstane symetrická a pozitivně definitní a je menší než plná [1].
- Lagrangeovy multiplikátory dělají soustavu indefinitní; ve FEA Studiu pro ni rslab potřeboval zvláštní nastavení [2].
- Penalta mění podmíněnost a přesnost reakcí.
- rslab čte uložený horní trojúhelník bez kopie.

### Vnitřní postup
- Stupeň volnosti držený dvěma podporami patří první z nich; druhá z něj reakci nedostane. Když se obě hodnoty liší, platí první
  a varování to řekne.
- Stupeň volnosti, který už váže rovnice, zůstane svázaný, s varováním.
- Rovnice mezi uzly se vylučují stejně, viz [rigid_body_elimination](#rigid_body_elimination).

### Kontroly
- Strukturální analýza bez podpory se odmítne. Za podporu platí i držená vzdálená podpora a pružiny. Volné těleso dovolují `modal`,
  `model_check`, `shell_modal`, `twod_modal` a `frame_modal`.
- Tepelná analýza se odmítne, když nic neurčuje úroveň teploty: předepsaná teplota, přestup tepla, sálání ani otevřená dutina.
- Singulární matice zastaví rozklad ([řešiče: rslab](solvers.md#rslab)).

### Ověření
`tests/test_static.py`:
- `test_assembly_is_deterministic`: dvě sestavení jsou stejná bit po bitu;
- `test_prescribed_displacement_and_two_cases`: napětí z předepsaného posuvu s 1e-9.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014. (neověřeno)
2. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 krok 1b: eliminace místo Lagrangeových multiplikátorů); ne publikace.

## rigid_body_elimination

### Účel
Rovnice mezi uzly: závislý stupeň volnosti sleduje jiné. FEAB je používá pro:

| Vlastnost modelu | Rovnice |
|---|---|
| Dosedací plochy šroubu MKP (`bolt`) | plocha je tuhé těleso |
| `remote_force`, `remote_support`, `remote_displacement`, `point_mass` na tuhé ploše | plocha je tuhé těleso s referenčním bodem |
| `tied`, `cyclic_symmetry` | uzel sleduje tvarové funkce druhé plochy |
| Podpory v místních osách: `cylindrical_support`, `displacement` v souřadném systému | držený směr je kombinací stupňů volnosti jednoho uzlu |

### Metoda
Hlavní stupně volnosti patří síti nebo přídavným uzlům mimo ni. Drží-li hlavní stupeň volnosti podpora, jeho hodnota přejde do
posunu c. Všechny rovnice dají u = T w + c s nezávislými neznámými w:

```
u_d = sum_k a_dk u_k + c_d
T^T K T w = T^T (F - K c)                                 [1, 2]
```

- Tuhé těleso: každý uzel plochy sleduje posuv u_ref a natočení theta referenčního bodu p:
  u = u_ref + theta x (x - p).
- Referenční bod je volný, nebo některé jeho složky drží vzdálená podpora.
- Při změně teploty se dosedací plocha šroubu roztáhne podle střední dT svých uzlů. V každém zatěžovacím stavu se přičte posun
  alpha dT_mean (x - p).
- Nosník šroubu je matice 12 x 12 mezi dvěma referenčními body.
- Tuhá hmota m s těžištěm v p + r a se setrvačností J_cg dá v referenčním bodě přesnou matici hmotnosti 6 x 6:

```
m A^T A + diag(0, J_cg)        A = [I, -[r]x]        (u_cg = u_ref + theta x r)
```

### Proč tato volba
- Lagrangeovy multiplikátory dělají soustavu indefinitní. Ve FEA Studiu ji rslab rozložil jen se zvláštním nastavením [3].
- Penalta mění podmíněnost a přesnost a její hodnota je odhad.
- Vyloučení soustavu zmenší a zachová jedno pravidlo pro podpory i rovnice.

### Vnitřní postup
- Do matice se přičítají přímo součiny každého prvku, v pořadí prvků, výsledek je proto deterministický. Model bez rovnic si
  ponechá prosté sestavení.
- Matice hmotnosti a geometrická tuhost se redukují stejným T.
- Kontrola rovnováhy bere reziduum redukovaných rovnic T^T (F_int - F) s koncovými silami nosníků.

### Kontroly

| Střet | FEAB |
|---|---|
| Uzel ve dvou tuhých tělesech (plochy se dotýkají) nebo už svázaný jinou vlastností modelu | chyba |
| Hlavní uzel, který je sám závislý | chyba |
| Dosedací plocha šroubu se dotýká podpory | chyba |
| Tuhá plocha vzdáleného zatížení, vzdálené podpory nebo bodové hmoty se dotýká podpory | držené složky zůstanou držené, ostatní sledují těleso |
| Stupeň volnosti z `tied` nebo `cyclic_symmetry`, který je už držený nebo svázaný | ponechá si svou podmínku; poznámka uvede počet |

Rovnice fungují ve `static`, `modal`, `buckling`, `model_check`, `harmonic`, `random_vibration`, `response_spectrum`, `transient`,
`explicit_dynamics`, `nonlinear_static` a `nonlinear_dynamic`. CalculiX je dostane jako `*EQUATION`. `topology` a `arc_length` je
odmítnou.

### Ověření
`tests/test_fe_bolt.py`:
- `test_the_reduced_matrix_and_solution_equal_the_explicit_dense_elimination`: redukovaná matice a pravá strana s předepsanými
  hodnotami s 1e-12, řešení s 1e-13, nulové reziduum;
- `test_conflicts_of_the_constraint_equations_are_refused`.

### Zdroje
1. C. A. Felippa: Introduction to Finite Element Methods, skripta, University of Colorado Boulder, kapitola 8
   „MultiFreedom Constraints I“ (eliminace master-slave). (neověřeno)
2. R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt: Concepts and Applications of Finite Element Analysis, 4. vydání. Wiley, 2002, kapitola o vazbách. (neověřeno)
3. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 krok 1b část 1: vazby eliminované, ne přidané jako rovnice;
   `fea_core/assembly/reduction.py`); ne publikace.

## load_integration

### Účel
Ze zatížení se stanou konzistentní uzlové síly (nebo uzlová tepla) Gaussovou integrací po zakřivených plochách a objemech.

### Metoda

| Zatížení | Hodnota v uzlu |
|---|---|
| Plošné napětí t | integral N_i t dA |
| Tlak p, kladný do tělesa | -p integral N_i n dA, n míří ven |
| Síla F na výběr | rovnoměrné plošné napětí F / A, A = integrovaná plocha |
| Zrychlení a | integral N_i rho a dV |
| Hustota tepelného toku q | q integral N_i dA |
| Tepelný tok P | hustota toku P / A |
| Vývin tepla P v dílech o objemu V | P / V na objem |

Plochy používají šestibodové pravidlo [2], objemy čtyřbodové, viz [tet10](#tet10).

### Proč tato volba
Konzistentní síly konají v kvadratickém prvku správnou práci [1]. Stejné podíly v uzlech plochy tri6 mají v rozích špatná znaménka
a nekonvergují správně.

### Vnitřní postup
- Integrace sleduje zakřivení ploch. Výslednice je přesně F, protože plochu dává stejné pravidlo.
- Výběr zatíží jen své vnější plochy. Rozhraní mezi díly zatížení nedostanou.
- Teplo se zadává ve W a W/m^2; jádro počítá v mW a mW/mm^2.

### Kontroly
Prázdný výběr a zatížení mimo zatěžovací stav jsou chyby.

### Ověření
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: reakce = tíha s 1e-12.
- `tests/test_heat.py`: `test_linear_conduction_is_exact`, tepelné toky ploch s 1e-9;
  `test_heat_generation_gives_the_parabola`, teplota a celkové teplo s 1e-9.

### Zdroje
1. O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu: The Finite Element Method: Its Basis and Fundamentals, 7. vydání, 2013. (neověřeno)
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. IJNME 21, 1129-1148, 1985.

## recovery

### Účel
Uzlová napětí a vnitřní uzlové síly z posuvů. Reakce a kontrola rovnováhy používají tyto síly.

### Metoda
Metoda CalculiX C3D10 [1]:
1. Napětí ve 4 Gaussových bodech: sigma = C (B u - alpha dT (1, 1, 1, 0, 0, 0)).
2. Lineární extrapolace z Gaussových bodů do rohů.
3. Středový uzel dostane průměr svých dvou rohů.
4. Uzel dostane prostý průměr přes své prvky, neváží se objemem.

```
vnitřní síly:  f = sum_q w det J B^T sigma            (= K u minus teplotní síla)
von Mises:     sqrt(0.5 ((sx - sy)^2 + (sy - sz)^2 + (sz - sx)^2) + 3 (txy^2 + txz^2 + tyz^2))
```

### Proč tato volba
- V bodech tuhosti se vnitřní síly rovnají K u. Kontrola rovnováhy je tak přesná až na zaokrouhlení.
- Metoda CalculiX dovoluje přímo porovnat uzlová napětí (ve FEA Studiu se shodovala na 8e-6 [2]).
- Projekce metodou nejmenších čtverců (jako v NGSolve) se ve FEA Studiu ve středových uzlech lišila až o 28 %.

### Vnitřní postup
V uzlu sdíleném dvěma díly průměr smíchá oba materiály. Vlastní řešič `static` a `twod_static` tam proto uchová i hodnotu každého
dílu:

| Výstup | Napětí ve sdíleném uzlu |
|---|---|
| `probe_point`, tabulky polí, extrémy přehledu, součinitele bezpečnosti | hodnota dílu, skok napětí na rozhraní se nerozmaže |
| Barvy pohledu | prostý průměr |
| Každý výsledek CalculiX | prostý průměr (CalculiX průměruje přes všechny prvky) |

Hustota tepelného toku q = -k grad T používá stejnou extrapolaci.

### Kontroly
Vnitřní síly vstupují do [kontroly rovnováhy](#equilibrium_checks).

### Ověření
- `tests/test_static.py::test_uniform_tension_is_exact`: napětí s 1e-9, reakce s 1e-10.
- `tests/test_heat.py::test_uniform_temperature_free_and_restrained`: volná roztažnost pod 1e-6 MPa; bráněná roztažnost
  -E alpha dT s 1e-9.

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.
2. Poznámky projektu FEA Studio (`CLAUDE.md`, `recovery.py`: shoda s CalculiX 8e-6); ne publikace.

## heat_conduction

### Účel
Vodivost a tepelná kapacita prvků a hustota tepelného toku pro analýzy [heat](analyses_statics.md#heat) a
[transient_heat](analyses_statics.md#transient_heat).

### Metoda

```
vodivost       K_ij = integral grad N_i^T k grad N_j dV       4 Gaussovy body
kapacita       M_ij = rho cp integral N_i N_j dV              64 bodů
hustota toku   q = -k grad T                                  Gaussovy body, extrapolace jako u napětí
```

- Obě matice jsou na přímých prvcích přesné [1].
- k je izotropní, nebo tenzor z vodivostí [ortotropního materiálu](#orthotropic_material).
- Předepsané teploty g přejdou na pravou stranu. Časová křivka g v `transient_heat` přidá i kapacitní člen
  -M_fc (g_n+1 - g_n) / dt.
- Tenké díly vedou teplo ve své ploše s jednou teplotou po tloušťce, viz [skořepiny: shell_heat](shells.md#shell_heat).

### Proč tato volba
- Stejné prvky a pravidla jako ve strukturální analýze zachovají jednu síť pro teplo i napětí.
- Implicitní časové schéma potřebuje konzistentní kapacitu, explicitní soustředěnou ([mass](#mass)).

### Vnitřní postup

| Veličina | Vstup nebo výsledek | Jádro (mm, s, mW, K) |
|---|---|---|
| Vodivost | W/(m K) | stejné číslo v mW/(mm K) |
| Kapacita rho cp | t/mm^3 krát J/(kg K) | krát 1e6 = mW s/(mm^3 K) |
| Tepelný tok | W | 1 mW = 1 N mm/s |
| Hustota tepelného toku | W/m^2 | mW/mm^2 |

### Kontroly
- det J <= 0: `ElementError`.
- Materiál bez k se odmítne; `transient_heat` potřebuje i rho a cp.

### Ověření
`tests/test_heat.py`:
- `test_linear_conduction_is_exact`: lineární průběh a tok s 1e-9;
- `test_transient_slab_against_the_fourier_series`: nestacionární deska [2] na 0.4 % skoku.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, Mineola NY, 2000.
2. H. S. Carslaw, J. C. Jaeger: Conduction of Heat in Solids, 2. vydání. Oxford University Press, 1959. (neověřeno)

## convection_film

### Účel
Podmínka `convection` dává na plochách tepelný tok h (T_ambient - T).

### Metoda

```
matice  H_ij = h integral N_i N_j dA        zatížení  h T_ambient integral N_i dA        [1]
```

Šestibodové pravidlo je na rovinných plochách přesné.

### Proč tato volba
Přestup závisí na neznámé teplotě, proto patří do matice. Ustálený model jen s přestupem tepla má pak jediné řešení.

### Vnitřní postup
- h se zadává ve W/(m^2 K); jádro používá mW/(mm^2 K) (součinitel 1e-3).
- Přestup mění matici, proto patří k analýze, ne k zatěžovacímu stavu.
- V `transient_heat` může mít teplota okolí časovou křivku `curve`.
- `side` vybírá stranu tenkého dílu: `top`, `bottom` nebo `both`.
- Výsledek uvádí teplo každého přestupu, integral h (T_ambient - T) dA, kladné do tělesa.

### Kontroly
Přestup v zatěžovacím stavu se odmítne. Jeho teplo vstupuje do [tepelné bilance](#equilibrium_checks).

### Ověření
`tests/test_heat.py::test_convection_in_series`: teplota povrchu 20 + q/h a oba tepelné toky s 1e-9.

### Zdroje
1. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.

## contact_conductance

### Účel
Tepelný tok mezi dvěma díly, které nejsou spojené: šroubový nebo nalisovaný spoj, teplovodivá podložka, jednotka družice na
panelu. Tepelný tok na plochu je h (T_slave - T_master). Vodivost kontaktu h [W/(m^2 K)] je převrácená hodnota kontaktního odporu
na plochu [1].

### Metoda
- Každý integrační bod podřízené plochy se promítne na nejbližší bod hlavních ploch.
- Bod vede teplo, jen když nad ním leží hlavní plocha. Počítá se tedy jen překryv, ať je podřízená kterákoli strana.
- N_s a N_m jsou tvarové funkce obou ploch v obou bodech:

```
v = [N_s, -N_m]        C = sum h dA v v^T        teplo do podřízené strany = -sum h dA v . T
```

C je symetrická a pozitivně semidefinitní. Při stejné teplotě obou stran nepřenáší žádné teplo.

### Proč tato volba
- Sítě obou dílů nemusí souhlasit. Metoda mortar by potřebovala oříznuté překryvy ploch.
- Hrany hlavních ploch protínají podřízenou plochu, integrand tam má zlomy. FEAB používá šestibodové pravidlo na 4 x 4 dílčích
  trojúhelnících každé podřízené plochy; chyba s tímto dělením rychle klesá.
- Údaje o spojích dávají konstantní h (VDI 2230, ECSS-E-HB-31-01 [2]). h závislé na tlaku by potřebovalo kontaktní tlak ze
  strukturální analýzy.

### Vnitřní postup
- „Nad ním“ znamená: průmět leží vedle normály podřízené plochy nejvýše o 1 % velikosti plochy + polovinu mezery. Když leží na
  volném okraji hlavní strany, dovolí se jen 1 % mezery.
- Vodivost kontaktu funguje v `heat` a `transient_heat`. Její teplo je vnitřní: do bilance vstupuje v uzlech, ne jako teplo
  okrajové podmínky.

| Výsledek | Význam |
|---|---|
| `info["conductance_area_mm2"]` | spojená plocha a celá plocha podřízené strany |
| `info["contact_conductance_W"]` | teplo přes každou dvojici |

### Kontroly

| Případ | FEAB |
|---|---|
| Podřízená a hlavní strana jsou stejný výběr nebo h <= 0 | `SchemaError` |
| Plochy mají společné uzly sítě (spojené díly už mají jednu teplotu) | chyba |
| Nad podřízenými plochami neleží žádná hlavní | chyba |
| Spojeno méně než 99 % podřízené plochy | varování s podílem |
| Strukturální analýza | odmítne se |

### Ověření
`tests/test_heat.py`:

| Test | Mez |
|---|---|
| `test_contact_conductance_in_series_on_non_matching_meshes`: dvě krychle, na rozhraní 2 x 2 a 3 x 3 plochy | teploty a skok q / h 1e-8 °C, teplo 1e-9 |
| `test_contact_conductance_in_a_transient_reaches_the_steady_state` | stejný ustálený stav |
| `test_contact_conductance_only_where_the_faces_lie_over_each_other`: patka 10 x 10 na panelu 20 x 20 | h x 100 mm^2, ať je podřízená kterákoli strana |
| `test_contact_conductance_of_faces_apart_is_an_error_and_a_partial_one_a_warning`, `test_contact_conductance_refusals` | |

### Zdroje
1. F. P. Incropera, D. P. DeWitt: Fundamentals of Heat and Mass Transfer. Wiley (tepelný kontaktní odpor).
2. ECSS-E-HB-31-01 Part 3A: Thermal design handbook, thermal contact conductance. (neověřeno)

## radiation_film

### Účel
Podmínka `radiation` dává tepelný tok eps sigma (T_a^4 - T^4) mezi plochami a velkým okolím, které plochy vidí celé (činitel
osálání 1). Pro sálání mezi plochami modelu použijte [cavity_radiation](#cavity_radiation).

### Metoda
T = sum N_j T_j + 273.15 (K) v 6 bodech pravidla plochy:

```
uzlové teplo  f_i = integral N_i eps sigma (T_a^4 - T^4) dA
tečna         H_ij = -d f_i / d T_j = integral 4 eps sigma T^3 N_i N_j dA        (součinitel přestupu sáláním 4 eps sigma T^3 [1])
```

sigma = 5.670374419e-8 W/(m^2 K^4) (CODATA 2018, přesně [2]), v jádře 5.670374419e-11 mW/(mm^2 K^4).

### Proč tato volba
- Přesná tečna dává kvadratickou konvergenci Newtonovy metody [3]. Sečna eps sigma (T^2 + T_a^2)(T + T_a) konverguje jen lineárně.
- Body jsou stejné jako u přestupu tepla, takže jedna sada dat ploch slouží oběma.

### Vnitřní postup
- Emisivita je šedá a difuzní, jedna hodnota na podmínku; 0 podmínku odstraní.
- Okolí může mít v `transient_heat` časovou křivku `curve`; `side` vybírá stranu tenkého dílu.
- Iterace: [analýzy: heat](analyses_statics.md#heat), [analýzy: transient_heat](analyses_statics.md#transient_heat).
- Integrand není polynom. Na ploše s nerovnoměrnou teplotou má šestibodové pravidlo chybu, která klesá s velikostí prvku.

### Kontroly
- Odmítne se: emisivita mimo 0 až 1, okolí na absolutní nule nebo pod ní, plocha, která je i v `cavity_radiation`.
- Bod plochy na 0 K nebo pod ní zastaví Newtonův krok.
- Teplo sálání vstupuje do [tepelné bilance](#equilibrium_checks).

### Ověření
`tests/test_radiation.py`:
- `test_plate_radiating_from_one_face_matches_the_1d_balance`: rovnoměrná teplota plochy, T s 4e-12 K;
- `test_energy_balance_with_radiation_only_level`: teplo sálání = vývin s 1e-9.

### Zdroje
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (sálání malé plochy do velkého okolí). (neověřeno)
2. E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor: CODATA recommended values of the fundamental physical constants: 2018. Reviews of Modern Physics 93, 025010, 2021 (sigma = 5.670374419e-8 W/(m^2 K^4), přesně).
3. K.-J. Bathe: Finite Element Procedures. Prentice Hall, 1996 (nelineární přenos tepla, Newtonova-Raphsonova iterace). (neověřeno)

## cavity_radiation

### Účel
Šedé difuzní sálání mezi vybranými plochami jednoho prostoru (dutiny), se stíny, například mezi panely a skříňkami uvnitř družice.
Otevřená dutina sálá také do vesmíru.

**Vyberte každou plochu, která může stínit.** Stíny vrhají jen plochy dutiny.

### Metoda

| Nastavení | Výchozí | Význam |
|---|---|---|
| `selections` | | plochy dutiny |
| `emissivity` | | jedna hodnota, nebo jedna na výběr |
| `sides` | | strany tenkých dílů |
| `closed` | false | true: do vesmíru nejde žádné teplo |
| `space_temperature` | -270.15 °C (3 K) | teplota vesmíru pro otevřenou dutinu |
| `patch_size` | 0 | velikost plošek [mm]; 0 = jedna ploška na plochu sítě |
| `max_patches` | 4000 | největší počet plošek |
| `rays` | 16 | vzorkové paprsky na dvojici; 0 = bez stínů |
| `curve` | | časová křivka, která v `transient_heat` násobí `space_temperature`; `heat` bere činitel 1 |

1. Fazety a plošky: každá plocha sítě se rozdělí na 4 rovinné trojúhelníky. Ploška spojí plochy jednoho výběru, které leží v jedné
   krychli o straně `patch_size` a míří stejným směrem. Ploška má jednu teplotu a jednu radiozitu.
2. Činitel osálání dvojice plošek [1, 2]. Vnitřní integrál je pro rovinný mnohoúhelník přesný (obrysový vzorec [1, 3]), po oříznutí
   tečnou rovinou bodu. Vnější integrál má 3 body na fazetu:

```
F_PQ = 1/A_P sum_a integral_a F_dA->Q dA
F_dA->Q = 1/(2 pi) sum_k gamma_k n . (R_k x R_k+1) / |R_k x R_k+1|
```

3. Stíny: činitel osálání krát viditelný podíl `rays` pevných vzorkových paprsků mezi ploškami (Möller-Trumbore [4]).
4. Reciprocita a uzavřenost [1]: A F se udělá symetrické. Uzavřená dutina se škáluje, dokud každý řádkový součet F není 1 (na 1e-13).
   V otevřené se škálují jen součty nad 1; zbytek, F_space = 1 - součet, jde do vesmíru.
5. Metoda čistého sálání [1, 2] s ozářením H, vyzařováním E_b = sigma T^4 plošky (průměr přes její plochu) a E_s vesmíru:

```
J = eps E_b + (1 - eps) H        H = F J + F_space E_s
čisté teplo ven  q = A eps (E_b - H) = Q E_b - c E_s
```

Q je konstantní plná matice. Teplo plošky jde do jejích uzlů s vahami, jejichž součet je 1, žádné teplo se tedy neztratí.

### Proč tato volba
- Obrysový vzorec je přesný i pro dotýkající se a kolmé plošky, kde je dvojité Gaussovo pravidlo (1/r^2) špatné.
- Metoda hemicube má aliasing. Šum činitelů z metody Monte Carlo klesá jen s 1/sqrt(N).
- Q se spočte jednou na model; každá Newtonova iterace i časový krok pak stojí jen součiny s ní.
- Po opravě uzavřená dutina zachovává energii přesně, pro jakékoli teploty.

### Vnitřní postup
- Fazeta velikosti h ve vzdálenosti d < 2h se zjemní na 4^k dílčích trojúhelníků, k = 1 + ceil(log2(h / d)), nejvýše k = 4.
- Ploška s více než 4 fazetami dostane čtyřnásobek paprsků, rozložených po celé její ploše. Ploška přes celou stěnu má v částečném
  stínu i tak chybu činitele asi 0.05.
- Dvojice s oběma činiteli pod 1e-5 se paprsky netestuje. Netestuje se ani dvojice, kterou nic nemůže zastínit, protože výběry jsou
  konvexní tělesa nebo vnější plášť kolem všeho. Druhé pravidlo výsledek nemění.
- Teplo dutiny spojuje všechny její uzly, přesná tečna je proto plná. Rozkládaná matice dostane jen její místní část. Opravu dává
  GMRES [5] na celé tečně (relativní tolerance 1e-12, restart 40, nejvýše 5 restartů), rozklad je předpodmínění.
- Explicitní nestacionární analýza bere pro stabilní krok Geršgorinovu mez dutiny.
- Paměť: Q zabere 8 np^2 bajtů pro np plošek (4000: 0.13 GB). Špička při výpočtu je asi 6krát větší (4000: asi 0.8 GB, odhad,
  neměřeno).

`info["cavity_radiation"]` uvádí plošky, fazety, paprsky a zastíněné dvojice, chyby reciprocity a uzavřenosti před opravou, iterace
škálování, časy a paměť.

### Kontroly
- Čtěte chybu uzavřenosti: více než několik procent znamená hrubou síť, málo paprsků nebo „uzavřenou“ dutinu, která netěsní.
- Odmítne se: emisivita mimo 0 až 1, špatný počet emisivit, všechny emisivity 0.
- Odmítne se: plocha ve dvou výběrech, ve dvou dutinách nebo i v `radiation` (sálala by dvakrát).
- Chyba: teplota vesmíru pod absolutní nulou, i v bodě křivky; více než `max_patches` plošek; ploška uzavřené dutiny, která nevidí
  žádnou jinou (její normály míří ven z dutiny).
- Teplo vstupuje do [tepelné bilance](#equilibrium_checks).

### Ověření
`tests/test_cavity_radiation.py`, činitele osálání proti katalogu [3]:

| Případ | Mez |
|---|---|
| Rovnoběžné čtverce 10 x 10 ve vzdálenosti 5, F = 0.415253 | 1e-6 |
| Kolmé obdélníky 10 x 6 a 10 x 4 se společnou hranou | 5e-3 |
| Souosé kruhy r 5 a 8 ve vzdálenosti 6 (48úhelníky stejné plochy) | 1e-2 |
| Uzavřená krychle, protilehlé a sousední stěny | 5e-3; uzavřenost před opravou 5e-3, po ní 1e-12 |
| Koule v kouli, r 4 a 10: F_12 = 1, F_21 = A_1 / A_2 | uzavřenost před opravou 0.05 |

Tepelné toky:

| Případ | Odchylka nebo mez |
|---|---|
| Desky 1000 x 1000 ve vzdálenosti 2 proti sigma (T1^4 - T2^4) / (1/eps1 + 1/eps2 - 1) | +1.6 % (otevřené okraje vidí černý vesmír); 8e-4 proti síti s činitelem z katalogu; fazety 125krát větší než mezera |
| Čtverce 10 x 10 ve vzdálenosti 5, otevřené do vesmíru o 3 K, proti ručně počítané síti | 1e-4; černé plochy 1e-5 |
| Soustředné koule, q = sigma A1 (T1^4 - T2^4) / (1/eps1 + A1/A2 (1/eps2 - 1)) [2] | 2e-3; energetická bilance 1e-12 |
| Soustředné válce, L/r2 = 40, otevřené konce, stejný vzorec | 1e-2 |
| Dvě desky: vedení + dutina + vesmír, ustáleně | síť 1e-5, tepelná bilance 1e-8 |
| Totéž, nestacionárně do ustáleného stavu | 1e-3 |
| Explicitní proti zpětnému Eulerovi | 1e-2 nárůstu (naměřeno 4e-3) |
| Časová křivka: vesmír 100 °C krát 2 proti vesmíru 200 °C | 1e-12 |

- `test_space_temperature_time_curve_in_transient_heat` testuje i rampu, činitel 1 v ustálené analýze a odmítnutí pod absolutní
  nulou.
- Částečný stín (`test_half_a_screen_between_patches_of_many_facets`): čtverce 10 x 10 ve vzdálenosti 5, stínítko přes polovinu
  v půli výšky, F = 0.2071 (Monte Carlo). **Plošky volte malé proti stínům:**

| `patch_size` | 0 | 2.5 mm | 5 mm | jedna ploška na čtverec, 16 paprsků |
|---|---|---|---|---|
| Chyba | 0.3 % | 2 % | 4 % | 12 % |

- Rychlost: koule v kouli s 2560 ploškami, 10240 fazetami a 16 paprsky trvá 11.5 s (činitele osálání 6.5 s, stíny 2.2 s). Bez testu
  tvaru výběrů trvala 42.6 s, se stejnými činiteli bit po bitu.

### Zdroje
1. J. R. Howell, M. P. Mengüç, R. Siegel: Thermal Radiation Heat Transfer, 6. vydání. CRC Press, 2015 (činitele osálání, obrysová integrace, reciprocita, výpočet dutin). (neověřeno)
2. M. F. Modest: Radiative Heat Transfer, 3. vydání. Academic Press, 2013 (metoda čistého sálání, algebra činitelů osálání). (neověřeno)
3. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors, online, http://www.thermalradiation.net/indexCat.html (konfigurace: rovnoběžné obdélníky, kolmé obdélníky se společnou hranou, souosé kruhy, soustředné koule). (neověřeno)
4. T. Möller, B. Trumbore: Fast, minimum storage ray-triangle intersection. Journal of Graphics Tools 2(1), 1997, 21-28. (neověřeno)
5. Y. Saad, M. H. Schultz: GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems. SIAM Journal on Scientific and Statistical Computing 7(3), 1986, 856-869 (používá se implementace SciPy). (neověřeno)

## solar_load

### Účel
Sluneční světlo pohlcené plochami: sluneční pásmo dvoupásmového modelu [1]. Infračervené pásmo je [radiation](#radiation_film) nebo
[cavity_radiation](#cavity_radiation). Bílý nátěr pohltí 0.2 slunečního světla a vyzařuje s 0.9: jedna šedá hodnota nedá obojí.

### Metoda

| Nastavení | Výchozí | Význam |
|---|---|---|
| `selections`, `absorptivity` | | plochy a jejich sluneční pohltivost alpha |
| `direction` | | směr světla, od Slunce k modelu |
| `flux` | 1361 W/m^2 | ozáření S; výchozí je střední hodnota u Země [2] |
| `sides` | | strany tenkých dílů |
| `shadows` | true | stíny od všech vnějších ploch modelu |
| `reflections` | false | difuzní odrazy mezi vybranými plochami |
| `divisions` | 2 | 1 až 16; 6 n^2 testovacích bodů na plochu |
| `patch_size`, `max_patches`, `rays` | 0, 4000, 16 | činitele osálání pro odrazy, jako v [cavity_radiation](#cavity_radiation) |
| `curve` | | v `transient_heat` násobí zatížení v čase; směr se neotáčí |

```
přímé světlo   q = alpha S cos(theta)          0 ve stínu
odrazy         J = (1 - alpha)(E + F J)        pohlceno = alpha (E + F J), zbytek jde do vesmíru
```

E je přímé světlo na plošku a F její činitele osálání. Bod je ve stínu, když jeho paprsek ke Slunci narazí na plochu.

### Proč tato volba
Konstrukce ve slunečním pásmu nic nevyzařuje, pohlcené světlo tedy nezávisí na její teplotě. Je to zatížení, ne část Newtonovy
iterace.

### Vnitřní postup
- Okraj stínu je tak ostrý jako testovací body: pro úzký stín zvětšete `divisions`.
- Činitele osálání a matice odrazů se spočtou jednou pro všechny zatěžovací stavy.

Nezahrnuje: zrcadlový odraz; albedo a infračervené záření planety a oběžnou dráhu. Poslední tři dává `orbit_load` modulu feab-space.

### Kontroly
- `info["solar"]` dává pro každý stav výkon dopadající, přímo pohlcený, odražený a pohlcený a odražený do vesmíru [W].
- Odmítne se: pohltivost mimo 0 až 1, nulový směr, plocha ve dvou výběrech.
- Poznámka řekne, když světlo na žádnou vybranou plochu nedopadne.

### Ověření
`tests/test_shell_heat.py`:
- panel na slunci: alpha S = 2 eps sigma T^4;
- osvětlená plocha pi r^2 koule a stín kruhové desky;
- odrazy v polokouli proti alpha S pi r^2 / (1 - (1 - alpha) / 2).

### Zdroje
1. J. R. Howell, M. P. Menguc, R. Siegel: Thermal Radiation Heat Transfer. CRC Press (pološedé dutiny, metoda čistého sálání). (neověřeno)
2. G. Kopp, J. L. Lean: A new, lower value of total solar irradiance. Geophysical Research Letters 38, L01706, 2011 (1360,8 W/m^2). (neověřeno)

## thermal_strain

### Účel
Změna teploty dT = T - T_ref v zatěžovacím stavu dává ve strukturální analýze teplotní přetvoření alpha dT.

### Metoda

| Zatížení | Teplota |
|---|---|
| `uniform_temperature` | jedna `T` všech dílů nebo dílů `parts` |
| `temperature_expression` | T(x, y, z, r), r = sqrt(x^2 + y^2); také pi a e, + - * / ** %, porovnání a pevný seznam funkcí |
| `temperature_field` | výsledek tepelné analýzy, viz [vazby: temperature_field](links.md#temperature_field) |

T_ref je ve výchozím stavu 20 °C. dT uzlu je součet přes všechna teplotní zatížení stavu. Ve 4 Gaussových bodech:

```
f_th = sum_q w det J B^T C alpha dT_q (1, 1, 1, 0, 0, 0)        dT_q = sum_i N_i dT_i
sigma = C (epsilon - alpha dT)
```

Reakce zůstávají vnitřní minus vnější mechanické síly.

### Proč tato volba
- Body jsou stejné jako u tuhosti a dopočtu napětí, kontrola rovnováhy tak zůstává přesná.
- CalculiX má stejné pravidlo [1], výsledky lze porovnat uzel po uzlu.

### Vnitřní postup
- alpha je izotropní, jedna na materiál, nebo tabulka, viz
  [temperature_dependent_material](#temperature_dependent_material).
- Lineární dT dělá integrand stupně 3, nad stupněm pravidla (2). Pravidlo se shoduje s dopočtem napětí, volná roztažnost je proto
  i tak bez napětí a bilance přesná.
- `transient` a `explicit_dynamics` berou i časovou křivku `curve`; `temperature_field` může sledovat čas svého zdroje.
- Výrazy počítá vlastní bezpečný vyhodnocovač, bez `eval`.

### Kontroly
- Materiál bez alpha se odmítne, když má stav změnu teploty.
- Měřítko [kontroly rovnováhy](#equilibrium_checks) zahrnuje teplotní síly, volná roztažnost bez napětí se tedy posuzuje podle nich.

### Ověření
`tests/test_heat.py::test_uniform_temperature_free_and_restrained`: volná roztažnost u = alpha dT x s 1e-12; bráněné napětí
-E alpha dT a reakce s 1e-9; nerovnováha pod 1e-10.

### Zdroje
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, 2004.

## mass

### Účel
Hmotnost a tepelná kapacita ve dvou podobách: konzistentní matice pro implicitní metody a vlastní čísla, soustředěná diagonála pro
explicitní metody.

### Metoda

```
konzistentní       M_ij = rho integral N_i N_j dV              stejně pro každou složku
soustředěná (HRZ)  m_i = m_e M_ii / sum_j M_jj                 m_e = hmotnost prvku [1]
```

S HRZ dostane každý uzel kladný podíl a celková hmotnost je přesná.

Stabilní krok explicitních metod potřebuje největší vlastní číslo úlohy A x = lambda diag(m) x. FEAB bere menší z hodnot:
- Geršgorinova mez max_i sum_j |A_ij| / m_i, zaručená horní mez [2];
- 1.1násobek odhadu ze 100 kroků mocninné metody z náhodného startu s pevným semínkem.

| Metoda | Kritický krok |
|---|---|
| Teplo, dopředný Euler | 2 / lambda |
| Dynamika, centrální diference | 2 / sqrt(lambda) |

Použitý krok je nejvýše 0.9 kritického.

### Proč tato volba
- Soustředění řádkovými součty dává u tet10 záporné hmotnosti v rozích; HRZ je drží všechny kladné.
- Diagonála nepotřebuje rozklad ani paměť pro něj.
- Samotná Geršgorinova mez je často příliš pesimistická. Samotný mocninný odhad může být příliš nízký.

### Vnitřní postup
- Součinitel 1.1 je rezerva, ne záruka. S blízkými nejvyššími vlastními čísly může být odhad nízký o více než 10 %. Explicitní
  řešení je pak nestabilní a zastaví se na prvním NaN.
- Výsledek uvádí `lambda_estimate`, `lambda_gershgorin` a `critical_step_s`.

### Kontroly
- Materiál bez hustoty se v dynamických analýzách a v `modal` odmítne.
- NaN zastaví explicitní metody: „the explicit solution became unstable“.

### Ověření
- `tests/test_dynamics.py::test_lumped_mass_is_positive_and_exact`: všechny hmotnosti kladné, součet s 1e-12.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: efektivní hmotnost tuhých pohybů = celková hmotnost s 1e-6.
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: krok zůstává pod kritickým.

### Zdroje
1. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
2. G. H. Golub, C. F. Van Loan: Matrix Computations, 4. vydání. Johns Hopkins University Press, 2013 (Geršgorinova věta, mocninná metoda). (neověřeno)

## element_blocks

### Účel
Tuhost a hmotnost mimo prvky tet10. Používají je:
- `elastic_support`: pružiny na ploše;
- `point_mass`: hmota v referenčním bodě nebo rozložená po plochách;
- `surface_mass`: hmotnost na plochu.

### Metoda
Blok je malá symetrická matice na seznamu stupňů volnosti sítě a referenčních bodů. A_K a A_M jsou součty bloků. Se zobrazením
u = T w + c z hesla [rigid_body_elimination](#rigid_body_elimination) (bez rovnic T vybírá volné stupně volnosti):

```
tuhost  + T^T A_K T        pravá strana  - T^T A_K c        konzistentní hmotnost  + T^T A_M T
```

### Proč tato volba
- Bloky jsou součástí matice, stačí tedy jeden rozklad a soustava zůstává symetrická a pozitivně definitní [1].
- Zobrazení je stejné jako u rovnic. Pružina na tuhé ploše ani hmota v referenčním bodě nepotřebuje zvláštní případ.

### Vnitřní postup
- Statika: síly pružin se v kontrole rovnováhy přidají k vnitřním silám. Reakce pružného uložení jsou záporně vzaté síly jeho
  pružin.
- Soustředěná hmotnost: v referenčních bodech přesně, na síti pravidlem HRZ po složkách.
- Rovnoměrné zrychlení zatíží i hmoty bloků.

### Kontroly
- Blok větší než 6000 stupňů volnosti, stupeň volnosti v bloku dvakrát, nesymetrická matice: `DiscretizationError`.
- `topology` a `arc_length` bloky odmítnou, stejně jako rovnice mezi uzly.

### Ověření
`tests/test_masses.py` (všechny testy) a `tests/test_loads.py::test_rotation_loads_a_point_and_a_surface_mass`.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014, sestavení matic prvků. (neověřeno)

## memory_plan_precision

### Účel
FEAB před rozkladem rozhodne, zda se výpočet vejde do paměti a v jaké přesnosti. Výpočet, který by stránkoval na disk, se nikdy
nespustí.

### Metoda
Rozpočet je 80 % volné RAM na začátku výpočtu, nebo hodnota příkazu `set_memory_budget`. Symbolická analýza rslab dá paměť každé
přesnosti [2]:

| Co se vejde | FEAB |
|---|---|
| float64 | float64 |
| jen float32 | float32 s iteračním zpřesněním ve float64 |
| nic | `MemoryPlanError` s čísly |

float32 se vyplatí i u velkého modelu, který se řeší jen několikrát. Meze podle velikosti plánu float64:

| Výpočet | float32 od |
|---|---|
| `static` | 2 GB |
| Iterace `topology` (konečný návrh se řídí první tabulkou) | 0.5 GB |
| Časové kroky, Newtonovy iterace | jen když se float64 nevejde |
| Vlastní čísla, `model_check`, rámy | nikdy: vždy float64 |

Iterační zpřesnění [1] opakuje X <- X + A^-1 (B - A X), nejvýše 50 kroků, dokud zpětná chyba není nejvýše 1e-12:

```
max_k ||r_k||_inf / (||A||_1 ||x_k||_inf + ||b_k||_inf)
```

Kdy se řešení přijme:

| Rozklad | Zpětná chyba | Další podmínka |
|---|---|---|
| float64 | <= 1e-12; až do 1e-8 s varováním | žádná |
| float32 | <= 1e-12 | chyba zbylá v X <= 1e-8 |

Chyba zbylá v X se určí z poslední opravy dX, po sloupcích, s poměrem q = |dX_k| / |dX_k-1| < 1:

```
max|dX| / max|X| krát max(1, q / (1 - q))
```

Rozklad float32, který toho nedosáhne, se zopakuje ve float64, když se jeho plán vejde do rozpočtu.

### Proč tato volba
- float32 zmenší paměť rozkladu na polovinu. Ve FEA Studiu trval u kompaktních těles 0.42-0.50 času float64.
- Zpětná chyba je správná míra: relativní reziduum tenkých dílů je velké u každého řešiče.
- Pro float32 nestačí, protože chyba X je asi cond(A)krát větší:

| Případ, float32 | Zpětná chyba | Chyba posuvu |
|---|---|---|
| Tenká deska 300 x 300 x 0.5 mm | 4e-10 po 50 krocích | 10 % |
| Dva materiály s poměrem E 1e6 | 4e-14 hned | 2.5e-5 |

- Meze 1e-8 lze vždy dosáhnout: zpřesnění, které konverguje, má cond(A) u32 < 1 (u32 = 6e-8), mez float64 je tedy pod
  u64 / u32 = 2e-9.
- Plán brání stránkování i pádu rslab při neúspěšné alokaci.

Změřeno na kvádru 100 x 100 x 300 mm s 313 632 stupni volnosti a 2 zatěžovacími stavy:

| Přesnost | Špička paměti | Rozklad | Řešení |
|---|---|---|---|
| float64 | 4.3 GB | 21.6 s | 1.1 s |
| float32 | 2.3 GB | 12.3 s | 2.9 s s 5 zpřesněními, řešení shodné na 2.5e-12 |

Při 79 380 stupních volnosti (0.8 GB) ušetří float32 jen 0.4 s z 2.1 s, `static` tam proto zůstává ve float64.

### Vnitřní postup
- Plán počítá s počtem pravých stran.
- Když je výchozí rozpočet malý, FEAB nejdřív uvolní matice uložené z dřívějších výpočtů a určí rozpočet znovu.
- Model, který se vrátil k float64, v něm zůstane, i pro další rozklady.
- Výsledek uvádí zpětnou chybu; varování řešiče jsou v `info["warnings"]`.
- Tento plán patří rslab. SciPy SuperLU, který se použije, když rslab chybí, žádný nemá, viz [řešiče: superlu](solvers.md#superlu).

### Kontroly
- Nevejde se žádná přesnost: `MemoryPlanError`.
- float32 nekonverguje a float64 se nevejde: `MemoryPlanError` „the refinement of the float32 factor did not converge ... does not
  fit the budget“.
- Zpětná chyba nad 1e-8 nebo NaN: `SolverError` „the system is nearly singular“.

### Ověření
- `tests/test_solver.py` vynutí cestu float32 (argumentem i rozpočtem mezi oběma plány) a varování.
- `test_a_float32_solve_is_accepted_only_when_the_refinement_has_converged` v témže souboru: 1D Laplaceovy matice s 10 000 a 30 000
  neznámými. Samotná zpětná chyba by přijala chyby 6.6e-6 a 8.6e-5. Obě řešení jsou do 1e-8 od float64, druhé po zopakování ve
  float64.
- Každý test s řešením potřebuje zpětnou chybu blízko zaokrouhlení, například
  `tests/test_static.py::test_uniform_tension_is_exact` (1e-9).

### Zdroje
1. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2. vydání. SIAM, Philadelphia, 2002 (kapitola 12, iterační zpřesnění).
2. Dokumentace rslab (`memory_plan`, `inertia`). https://pypi.org/project/rslab/

## equilibrium_checks

### Účel
Každý výsledek statiky a ustáleného tepla se zkontroluje proti svému zatížení. **Výsledek, který kontrolou neprojde, uživatel
nedostane.**

### Metoda
R = vnitřní minus vnější uzlové síly. U tepla R = K T + H T - F - f_r s přestupem tepla H a sáláním f_r. Reakce podpory je součet
R na jejích stupních volnosti. Nerovnováha zatěžovacího stavu je:

```
struktura:  sum |R_free| / (sum |F| + sum |R_fixed| + sum |F_th|)
teplo:      sum |R_free| / (sum |zatížení| + sum |R_fixed| + sum |tepla přestupu| + sum |tepla sálání| + floor)
            floor = 2e-6 sum|K| max|T|
```

F_th je teplotní síla. Člen floor posoudí těleso bez tepelného toku podle zaokrouhlení. Vodivosti kontaktů jsou součástí K.

| Analýza | Mez | Nad ní |
|---|---|---|
| `static`, `shell_static`, `twod_static` | nastavení `equilibrium_tol`, výchozí 1e-6 | `EquilibriumError` |
| [nonlinear_static](analyses_nonlinear.md#nonlinear_static) | nastavení `equilibrium_tol`, výchozí 1e-4 | `EquilibriumError` |
| [frame_static](analyses_frames.md#frame_static): globální rovnováha sil a momentů | 1e-6 | chyba |
| `heat` | 1e-6 | `HeatBalanceError` |

### Proč tato volba
Kontrola najde chybné vstupy i selhání řešiče, které dá věrohodné, ale chybné pole [1]. Ve FEA Studiu jednou řešič bez jakéhokoli
hlášení vrátil reakci -136.8 N místo 100 N; našla to tato kontrola [2].

### Vnitřní postup
- Vnitřní síly se ve stejných bodech rovnají K u, správné řešení má tedy nerovnováhu kolem 1e-12.
- Nestacionární strukturální analýzy a odezvy tuto kontrolu nemají: setrvačné síly nejsou v bilanci.
- `transient_heat` hlásí tepelné toky s teplem uloženým v posledním kroku, ale ne hodnotu bilance.

### Kontroly
Chyba uvádí nerovnováhu a mez. Ve `static` bez rovnic mezi uzly jmenuje i uzly s největším reziduem.

### Ověření
- `tests/test_static.py::test_gravity_reaction_is_the_weight`: nerovnováha pod 1e-10.
- `tests/test_heat.py::test_linear_conduction_is_exact`: bilance pod 1e-10.
- `tests/test_session.py::test_cantilever_in_worker` (slow): nerovnováha pod 1e-8.

### Zdroje
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026 (kontroly modelu). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. Poznámky projektu FEA Studio (`CLAUDE.md`, konvence: chybná reakce řešiče nalezená kontrolou rovnováhy); ne publikace.

## mesh_convergence

### Účel
Mění se výsledek ještě, když se síť zjemní, a jak velká je jeho chyba? Příkaz `convergence` řeší analýzu na jemnějších sítích,
odhadne chybu a hlásí singulární body.

### Metoda

| Parametr | Výchozí | Význam |
|---|---|---|
| `quantity` | `max_von_mises` | také `von_mises_at`, `displacement_at` v bodě, `frequency` |
| `levels` | 3 | počet sítí, první je současná |
| `ratio` | 1.5 | každá síť je tolikrát jemnější |
| `refine` | `global` | `global`: všechny velikosti; `local`: jen zjemňovací koule a velikosti na plochách |
| `component` | magnitude | x, y, z nebo velikost posuvu (magnitude) |
| `mode` | 1 | pružný vlastní tvar pro `frequency` |
| `order` | 0 | teoretický řád; 0 = posuv 3, napětí 2, frekvence 4 [6] |

Maximum může být z modelu, dílu nebo výběru. Postup je od Celika a kol. [3] podle Roache [1, 2] s Richardsonovou extrapolací [4].
Síť 1 je nejjemnější, phi její výsledek, V objem a N počet prvků:

```
h = (V / N)^(1/3)      r21 = h2 / h1      r32 = h3 / h2
eps21 = phi2 - phi1    eps32 = phi3 - phi2    R = eps21 / eps32
p = |ln|eps32 / eps21| + q(p)| / ln r21       q(p) = ln((r21^p - s) / (r32^p - s))      s = sign(eps32 / eps21)
phi_ext = (r21^p phi1 - phi2) / (r21^p - 1)
e_a = |(phi1 - phi2) / phi1|                  GCI = Fs e_a / (r21^p - 1)
```

| R [5] | Chování |
|---|---|
| 0 < R < 1 | monotónní konvergence |
| -1 < R < 0 | oscilační konvergence |
| R >= 1 | monotónní divergence |
| R <= -1 | oscilační divergence |

- Zjištěný řád p je z iterace pevného bodu. Při divergenci p = -|ln|eps32 / eps21|| / ln r21, záporné číslo.
- Fs = 1.25 pro tři sítě a více. Dvě sítě: Fs = 3.0 a p = teoretický řád (předpoklad).
- Pásmo chyby nejjemnějšího výsledku je phi1 (1 - GCI) až phi1 (1 + GCI); phi_ext odhaduje výsledek bez chyby sítě.

### Proč tato volba
- GCI je publikovaný a rozšířený způsob, jak podat studii sítě. Dává pásmo chyby, ne jen trend.
- Roachova kontrola GCI32 = r21^p GCI21 je z konstrukce blízko 1, když p pochází ze stejných tří sítí. FEAB proto potvrdí
  asymptotickou oblast jen při monotónní konvergenci a p do 25 % od teoretického řádu.

### Vnitřní postup
- Každá úroveň řeší znovu analýzu i její zdroje na stejné síti. Zdroje na jiných sítích zůstanou, jejich pole se přenášejí
  ([vazby: mesh_transfer](links.md#mesh_transfer)).
- p je ze tří nejjemnějších sítí. Při více úrovních dává `p_triplets` řád každých tří po sobě jdoucích sítí.
- Po běhu má projekt zpět svá nastavení sítě i výsledky.

`adapt_mesh` je jiná cesta: zjemňuje jen tam, kde je chyba, a zjemněná síť zůstane.
1. Vyřeší analýzu a odhadne chybu každého stavu ([výsledky: error_estimate](results.md#error_estimate)).
2. Dokud je největší relativní chyba nad `target` (0.05), dá zjemňovací koule na `spheres` (20) nejhorších prvků, nejméně dvě
   mediánové velikosti prvku od sebe. Poloměr je 2 h a nová velikost `factor` (0.5) krát h prvku.
3. Vyřeší analýzu znovu, nejvýše `cycles` (4)krát. Singulární bod si chybu ponechá, cykly pak skončí nad cílem.

### Kontroly

| Zjištění | FEAB |
|---|---|
| Divergence nebo p < 0.5 | `singular` a varování: hrana podpory, bodová síla, ostrá vnitřní hrana |
| r21 < 1.3 | varování |
| Maximum se mezi dvěma úrovněmi posune o více než 2 prvky | varování |
| Maximum na nejjemnější síti leží do 1.5 prvku od podpory | varování |
| Dvě úrovně se stejným h (velikost omezuje geometrie) | chyba |

Jiný test singulárních bodů není: bodová síla nebo vnitřní hrana se projeví jen divergencí.

### Ověření
`tests/test_meshes.py`:
- `test_gci_of_an_exact_power_law`: phi = 2 + 0.3 h^2 dá p = 2 s 1e-10 a phi_ext = 2 s 1e-12. Dvě sítě používají Fs = 3.0.
  phi = 10 h^-0.3 se hlásí jako singulární.
- `test_convergence_of_an_exact_frequency`: kvádr 40 x 10 x 10 mm na posuvných podporách. První frekvence je polovina podélné
  vlny [7], sqrt((lambda + 2 mu) / rho) / (2 L) = 75012.248 Hz:

| Výsledek | Hodnota |
|---|---|
| Velikosti prvků | 4, 2.67 a 1.78 mm |
| Řád p | 3.49 (teorie 4), monotónní, v asymptotické oblasti |
| Frekvence nejjemnější sítě | relativní chyba 2.2e-7 |
| Extrapolovaná frekvence | 75012.2474 Hz, relativní chyba 6e-9 |
| Pásmo GCI | 75012.243 až 75012.286 Hz, obsahuje přesnou hodnotu |
| Čas všech tří úrovní | 7-8 s |

- `test_convergence_flags_the_clamped_edge_and_hot_spot_refinement`: konzola s vetknutou plochou. Největší napětí von Mises
  234.5, 237.0, 268.2 MPa diverguje, p = -6.0. Varování: singularita, posun maxima, maximum u podpory.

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
Zdeformovaná síť se vyřeší bez chyby a dá špatná napětí. FEAB najde převrácené, přeložené a špatně tvarované prvky tet10 před
výpočtem. Kontrola běží v `check_setup`, v příkazu `mesh_quality` a v obarvení okna Kvalita sítě.

### Metoda
Tři míry každého prvku (`feab/mesh/quality.py`):
- Poměr jakobiánů = min det J / max |det J| ve 4 Gaussových bodech tuhosti a ve 4 rozích. Je 1 s přímými hranami a středovými uzly
  uprostřed. Při 0 a méně je prvek převrácený nebo přeložený.
- Poměr poloměrů = 3 r_in / R_circ rohového čtyřstěnu: 1 pro pravidelný, k 0 pro plochý (sliver), jehlu, klín nebo čepičku. Je to
  gamma z Gmsh [1].
- Nejmenší a největší úhel mezi stěnami rohového čtyřstěnu (pravidelný: 70.53°). Úhel blízko 180° kazí přetvoření a napětí, úhel
  blízko 0° podmíněnost matice tuhosti [3].

| Míra | Špatná | Neplatná | Důvod |
|---|---|---|---|
| Poměr jakobiánů | < 0.1 | <= 0 | Gmsh optimalizuje pod `Mesh.HighOrderThresholdMin` = 0.1 [1]; ANSYS varuje při max / min > 30, tedy pod 0.033 [2]; každý řešič se při det J <= 0 zastaví |
| Poměr poloměrů | < 0.1 | - | Gmsh optimalizuje pod gamma = 0.3 (`Mesh.OptimizeThreshold`) [1]; 0.1 značí degenerovaný čtyřstěn |
| Úhel mezi stěnami | < 5° nebo > 170° | - | meze úhlů stěn Abaqus/CAE Verify Mesh [4], použité na úhly mezi stěnami [3] |

Poměr jakobiánů je minJ / maxJ z Gmsh [1] a převrácená hodnota poměru z ANSYS MAPDL [2]. Středový uzel v alpha násobku své hrany dá
přesně (4 alpha - 1) / (3 - 4 alpha); čtvrtinový bod (alpha = 1/4) dá 0.

### Proč tato volba
- Středové uzly vidí jen poměr jakobiánů: plochý čtyřstěn s přímými hranami má poměr 1, dobrý rohový čtyřstěn s přeloženou
  zakřivenou hranou má poměr < 0. Míry tvaru vidí, co jakobián nevidí.
- Záporný det J v Gaussově bodě je špatná tuhost. Do rohů se extrapolují napětí a zakřivená hrana se tam přeloží nejdřív.
- Síť, kterou by Gmsh ještě optimalizoval, se nahlásí.

### Vnitřní postup
Co hlásí `check_setup`, vždy s počtem, nejhorším prvkem, jeho místem a způsoby nápravy:

| Kód | Podmínka | Druh |
|---|---|---|
| `mesh_inverted` | poměr jakobiánů <= 0 | chyba |
| `mesh_degenerate` | plochý prvek: poměr poloměrů < 1e-6 nebo úhel mezi stěnami > 179°; hlásí ho i příkaz `mesh` | chyba |
| `mesh_distorted` | poměr jakobiánů < 0.1 | varování |
| `mesh_poor_shape` | špatný tvar v 1 % prvků nebo více | varování, pod 1 % poznámka |

- Prvky s poměrem jakobiánů < 0.1 opraví už síťovač (`feab.mesh.quality.straighten`): jejich středové uzly posune doprostřed
  přímých hran. Středové uzly na malém zaoblení leží na ploše z CADu a u prvků větších než zaoblení hrana prochází prvkem.
  Ostatní prvky zůstanou zakřivené. Souhrn sítě uvádí počet narovnaných prvků.
- Plochý prvek obvykle vznikne z hrany jednoho tělesa, která leží v ploše dotýkajícího se tělesa.
- Náprava: jemnější síť nebo místní zjemnění, `curvature_elements`, `high_order_optimize` nebo `second_order_linear`, odstranění
  drobných prvků geometrie.
- Síť s `cracks`: prvky se čtvrtinovým bodem mají na čele trhliny det J = 0 záměrně. Tento roh se vynechá a poměr se bere
  z Gaussových bodů (0.11 až 0.15 s přímými hranami).
- `mesh_quality(mesh, per_element, worst)` vrátí meze, počty (celkem a po dílech), minimum, průměr a maximum každé míry a nejhorší
  prvky s jejich místem.
- Okno obarví každý uzel povrchu nejmenším poměrem jakobiánů jeho prvků.
- Síť ze šestistěnů nebo z plošných dílů dá prázdný výsledek.
- Kvalita se počítá jednou na síť: 0.45 s pro 100 000 prvků, 4.5 s pro 1 000 000.

### Kontroly
- Kontrola nastavení zastaví výpočet při převrácených a plochých prvcích a zeptá se při zdeformovaných.
- Při det J <= 0 v Gaussově bodě se zastaví i jádro ([tet10](#tet10)). Kontrola nastavení to najde dřív, i v rozích a pro analýzy
  v CalculiX.

### Ověření
`tests/test_mesh_quality.py`:

| Test | Výsledek |
|---|---|
| `test_regular_tet10_is_perfect` | poměry 1, úhel mezi stěnami 70.53°; měřítko, otočení ani posun je nemění |
| `test_shifted_mid_side_node_gives_the_exact_jacobian_ratio` | (4 alpha - 1) / (3 - 4 alpha) pro alpha 0.4, 0.3, 0.28 s 1e-6 |
| `test_inverted_and_folded_elements_are_invalid` | prohozené rohy -1, čtvrtinový bod 0, za ním < 0 |
| `test_sliver_has_a_poor_shape_but_a_perfect_jacobian` | |

Další testy pokrývají zprávy kontroly nastavení, jeden výpočet na síť a barvy okna.

### Zdroje
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual (volby Mesh.HighOrderThresholdMin, Mesh.OptimizeThreshold; plugin AnalyseMeshQuality). https://gmsh.info/doc/texinfo/gmsh.html
2. Ansys Mechanical APDL Theory Reference, oddíl „Element shape testing“ (Jacobian ratio; meze SHPP). (číslo oddílu neověřeno)
3. J. R. Shewchuk: What is a good linear finite element? Interpolation, conditioning, anisotropy, and quality measures. University of California at Berkeley, 2002.
4. Abaqus/CAE User's Guide, „Verifying your mesh“ (výchozí kritéria tvaru). (neověřeno)
