# Podpory a zatížení

Podpory, zatížení a přidané hmoty objemových modelů nad rámec vetknuté plochy a posuvu v globálních osách. Skořepiny, rámy,
2D řezy a vedení tepla mají vlastní zatížení a podpory a tyto odmítnou.

| Položka | Použití | Druh | Analýzy |
|---|---|---|---|
| [remote_force](#remote_force) | síla a moment v bodě mimo díl | zatížení | všechny; `rigid`: skupina C |
| [remote_support](#remote_support) | tuhé vetknutí, kulový kloub, zadaný pohyb bodu | podpora | C |
| [cylindrical_support](#cylindrical_support) | čep, díra, sedlo ložiska | podpora | C |
| [elastic_support](#elastic_support) | pružiny k zemi: základ, podložka | podpora | B |
| [compression_only_support](#compression_only_support) | základ, který tlačí a netáhne | podpora | N |
| [point_mass](#point_mass) | jednotka nahrazená hmotností a setrvačností | spojení | B |
| [surface_mass](#surface_mass) | nátěr, přikrývky, kabeláž: hmota bez tuhosti | spojení | B |
| [rotation](#rotation) | odstředivá síla, úhlové zrychlení | zatížení | všechny kromě `topology` |
| [hydrostatic_pressure](#hydrostatic_pressure) | tlak kapaliny v klidu | zatížení | všechny |
| [pressure](#pressure) | rovnoměrný nebo lineárně proměnný tlak | zatížení | všechny |
| [bearing_load](#bearing_load) | radiální síla čepu nebo hřídele | zatížení | všechny |
| [force](#force) | celková síla na plochách, křivkách nebo v bodech | zatížení | všechny |
| [cyclic_symmetry](#cyclic_symmetry) | jeden sektor tělesa, které se opakuje kolem osy | podpora | C |

Skupiny analýz:
- všechny: každá strukturní analýza objemového modelu, která má zatěžovací stavy;
- C (vazební rovnice mezi uzly): `static`, `modal`, `buckling`, `model_check`, `harmonic`, `random_vibration`,
  `response_spectrum`, `transient`, `explicit_dynamics`, `nonlinear_static`, `nonlinear_dynamic`. `topology` a `arc_length`
  je odmítnou;
- B (tuhost a hmota mimo síť): skupina C bez `nonlinear_static` a `nonlinear_dynamic`, protože deck CalculiX je neobsahuje;
- N (kontakt): `nonlinear_static` a `nonlinear_dynamic`.

Na síti [hex20](kernel.md#hex20) řeší CalculiX i `static` a `modal`: vazební rovnice ani pružné podpory tam nejdou použít.
Podporu jen v tlaku ani hmoty na této síti nepřijme žádná analýza.

Exporty a porovnání:
- `export_calculix` zapíše vazební rovnice, pružiny a hmoty odmítne. `cross_check` odmítne obojí.
- Export do Nastranu zapíše rovnice jako `MPC`, pružiny a hmoty pomocí jejich vlastních tvarů jako `CELAS2` / `CONM2` s `MPC`.
  Odmítne kontakty, zadanou nenulovou hodnotu tuhé plochy nebo podpory v lokálních osách a změnu teploty v modelu
  s vazebními rovnicemi.

Zatěžovací křivku (`curve`, pro časové integrace) mají `force`, `pressure`, `remote_force` a `acceleration`.

Jak program rovnice eliminuje: [rigid_body_elimination](kernel.md#rigid_body_elimination). Integrace uzlových sil:
[load_integration](kernel.md#load_integration). Kód: `feab_plugins/` (`remote.py`, `masses.py`, `loads.py`, `structural.py`,
`contact.py`, `cyclic.py`).

## remote_force

### Účel
Síla `F` a moment `M` v referenčním bodě `point` mimo díl (páka, konec hřídele, namontovaná jednotka), přenesené na vybrané
plochy. Prázdný `point` je plošné těžiště ploch.

| `behavior` | Plochy | Použití | Známé jako |
|---|---|---|---|
| `deformable` (výchozí) | si ponechají tuhost | poddajná příruba | RBE3 [1], distributing coupling [2] |
| `rigid` | se pohybují s bodem jako tuhé těleso | tuhý namontovaný díl | RBE2 [1], kinematic coupling [2] |

Složky jsou globální, nebo v osách `csys`. Válcový systém dává radiální, tečný a osový směr v referenčním bodě.

### Metoda
Poddajné chování: plošné zatížení s výslednicí F a momentem M k bodu p.

```
t(x) = F / A + a x (x - c)      a = J^-1 M_c      M_c = M + (p - c) x F
J = int (|r|^2 I - r r^T) dA    r = x - c
A, c = plocha a těžiště vybraných ploch
```

Lineární část má nulovou výslednici. Uzlové síly se integrují stejně jako u tlaku.

Tuhé chování: přídavné uzly v bodě p mají pohyb u_ref, theta. Každý uzel ploch sleduje u = u_ref + theta x (x - p).
Uzlové síly jsou stejné, do bodu je přenesou tuhé plochy.

### Proč tato volba
- Zatížení vážené plochou je přesné pro libovolné plochy a libovolnou síť. Váhy podle uzlů (RBE3 s jednotkovými vahami) by
  závisely na síti.
- Bodová síla v uzlu objemového tělesa je singularita.

### Vnitřní postup
- **Tuhé vzdálené zatížení vyztuží plochy ve všech zatěžovacích stavech analýzy**, nejen ve svém.
- Výběr, který už tuhý je (`remote_support`, tuhý `point_mass`), zůstane jedním tuhým tělesem a zatížení převezme.
- Složka uzlu plochy, kterou drží podpora, zůstane držená: tuhá plocha se dotýká podpory. Kontrola nastavení tyto uzly
  vyjmenuje.

### Kontroly
- Ani síla, ani moment: `SchemaError`.
- Moment na plochách, které leží na přímce (J singulární, podmíněnost > 1e12): `DiscretizationError`.
- Dva tuhé výběry se společnými uzly: chyba uvede uzel a prvek modelu, který ho už drží.

### Ověření
`tests/test_remote.py`:

| Případ | Mez |
|---|---|
| Výslednice; moment k bodu | 1e-12; 1e-10 |
| Síla v těžišti proti zatížení `force` | shoda |
| Moment na konzole: průhyb konce M L^2 / (2 E I) | 3 % |

U tuhého zatížení sledují uzly plochy jeden tuhý pohyb.

### Zdroje
1. MSC Nastran Quick Reference Guide, RBE2 a RBE3. (neověřeno)
2. Abaqus Analysis User's Guide, 35.3.2 Coupling constraints (kinematic a distributing). (neověřeno)

## remote_support

### Účel
Drží vybrané plochy jako jedno tuhé těleso v referenčním bodě (`point`, prázdný = plošné těžiště ploch).

| Podpora | Složky |
|---|---|
| Kulový kloub (výchozí) | `ux` `uy` `uz` = 0, natočení prázdná |
| Tuhé vetknutí | všech šest = 0 |
| Vzdálený posuv nebo natočení | zadaná hodnota |

`ux` `uy` `uz` v mm, `rx` `ry` `rz` v rad, globální osy. Prázdná složka je volná. Zatížení `remote_displacement` mění hodnotu
mezi zatěžovacími stavy ([nonlinear_static](analyses_nonlinear.md#nonlinear_static)).

### Metoda
Plochy jsou tuhé kolem bodu jako u [remote_force](#remote_force). Držené složky nejsou neznámé: každý stupeň volnosti uzlu,
který na některé závisí, převezme součin koeficientu a hodnoty jako konstantu.

### Proč tato volba
- Držené stupně volnosti ponechají soustavu symetrickou a pozitivně definitní. Lagrangeovy multiplikátory by to nesplnily.
- Reakce = součet vnitřních sil vázaných stupňů volnosti ploch, kontrola rovnováhy ji tedy zahrne.

### Vnitřní postup
- Model držený jen vzdálenými podporami se bere jako podepřený.
- Úlohy na vlastní čísla a perturbace drží zadané složky na 0.

### Kontroly
- Žádná zadaná složka: `SchemaError`.
- Jiné tuhé těleso na uzlech ploch: chyba jako u [remote_force](#remote_force).

### Ověření
`tests/test_remote.py`: všech šest držených složek dá totéž co vetknutá plocha; zadaný posuv pohne plochou a reakce je
v rovnováze; těleso držené jen vzdálenou podporou se vyřeší ve `static` i `modal`.

### Zdroje
1. MSC Nastran Quick Reference Guide, RBE2, SPC v nezávislém uzlu. (neověřeno)

## cylindrical_support

### Účel
Drží čep, díru nebo sedlo ložiska ve směrech jejich osy:
- `radial` (výchozí zapnuto): plochy se mohou otáčet kolem osy a posouvat podél ní;
- `tangential` (vypnuto): bez otáčení;
- `axial` (vypnuto): bez posuvu podél osy.

### Metoda
Osa je válcový souřadný systém `csys`, nebo se proloží plochami:
- směr = vlastní vektor matice sum n n^T normál uzlů n s nejmenším vlastním číslem (kolmý ke všem normálám);
- střed = kružnice nejmenších čtverců (Kasa [1]) uzlů promítnutých do roviny kolmé k ose.

V každém uzlu dávají držené lokální směry, řádky matice Q, podmínku Q u = v (zde v = 0). Vyřeší se pro složky S a eliminuje:

```
u_S = Q_S^-1 (v - Q_h g_h - Q_I u_I)
S = závislé složky: volné složky s největším |det Q_S|
h = složky, které jiná podpora drží na g_h      I = zbytek
```

### Proč tato volba
- Eliminace ponechá soustavu pozitivně definitní a nepotřebuje penaltu.

### Vnitřní postup
- Držený směr podél globální osy nebo všechny tři držené směry (u = Q^T v) jsou obyčejná podpora bez rovnic.
- Uzel vázaný jiným prvkem modelu nebo uzel, jehož volné složky podmínku neunesou (|det| < 1e-6), se vynechá. Kontrola
  nastavení uvede počet těchto uzlů.
- `displacement` se systémem `csys` funguje stejně, i pro šikmé posuvné podpory. Pravoúhlý systém dává své osy, válcový v každém
  uzlu ux = radiálně, uy = tečně, uz = osově.

### Kontroly
- Žádný držený směr: `SchemaError`.
- Plochy, které nejsou válec (RMS |vzdálenost - R| / R nad 2 %), nebo jejichž normály se neotáčejí kolem osy:
  `DiscretizationError`. Zadejte pak válcový souřadný systém.
- Uzel na ose (nemá radiální směr): `DiscretizationError`.

### Ověření
`tests/test_remote.py`:
- proložená osa, střed a poloměr trubky ze sítě;
- tlustostěnná trubka držená radiálně zvenku pod vnitřním tlakem proti Lamého řešení, s proloženou i zadanou osou;
- dvě pootočené složky v rovině dají totéž co obyčejná podpora; po šikmé posuvné podpoře plocha klouže;
- rovinná plocha se odmítne.

### Zdroje
1. I. Kasa: A circle fitting procedure and its error analysis. IEEE Trans. Instrumentation and Measurement 25 (1976) 8-14.
   (neověřeno)
2. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014, kapitola 4.2.2 (šikmé okrajové podmínky). (neověřeno)

## elastic_support

### Účel
Pružiny mezi plochami a zemí: základ, pryžová podložka, tuhost sousední konstrukce, která není v modelu. Tuhost na plochu
[N/mm^3]: `k_normal` = kn, `k_tangential` = kt (výchozí 0 = plochy volně kloužou). Podložka s modulem E a tloušťkou t má tuhost
E / t.

### Metoda
Pro každou plochu, s jednotkovou vnější normálou n v každém ze 6 bodů plošné kvadratury:

```
K_e = int N^T S N dA      S = kn n n^T + kt (I - n n^T)
```

Matice ploch jsou bloky tuhosti mimo síť ([element_blocks](kernel.md#element_blocks)). Reakce = - součet sil pružin K_e u.

### Proč tato volba
- Konzistentní matice plochy dává přesnou tuhost kn A i na zakřivených plochách. Pružiny v uzlech by závisely na síti.
- Winklerovy pružiny [1] nemají smykovou vazbu mezi sousedními body; spojitý podklad by potřeboval vlastní síť.

### Vnitřní postup
- Analýza držená jen pružinami se vyřeší.
- `model_check` vynechá pružiny z testu volného tělesa a přičte jejich reakce do testu 1 g.

### Kontroly
- Obě tuhosti nulové nebo jedna záporná: `SchemaError`.
- Analýza mimo [skupinu B](#podpory-a-zatížení): chyba.

### Ověření
`tests/test_masses.py`:

| Případ | Mez |
|---|---|
| r^T K r = k A v každém směru | 1e-12 |
| Blok pod tlakem: sednutí p / kn, reakce p A | 1e-9, rovnováha 1e-10 |
| Tuhý blok jen na pružinách: svislá frekvence a frekvence stáčení sqrt(k A / m) | 1e-4 |

### Zdroje
1. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Praha, 1867. (neověřeno)
2. ANSYS Mechanical User's Guide, Elastic Support (tuhost základu na plochu). (neověřeno)

## compression_only_support

### Účel
Podpora, která tlačí a netáhne: díl na podlaze, příruba na tuhé základně, podklad, od kterého se okraj odlepí. Analýza se spustí
i s ní jako jedinou podporou. **V ostatních směrech díl držte** posuvnými podporami nebo třením.

| Pole | Výchozí | Význam |
|---|---|---|
| `stiffness` | 0 = 10 x nejmenší E na mm (téměř tuhá) | modul podkladu K [MPa/mm = N/mm^3] |
| `mu` | 0 | Coulombovo tření |
| `gap` | 0 mm | počáteční mezera |

### Metoda
Kontaktní dvojice z [nonlinear_static](analyses_nonlinear.md#nonlinear_static) mezi plochami a tuhou podložkou, řeší ji CalculiX:
- tlak p = K x přesah (lineární penalta), tření jako u kontaktní dvojice, mezera jako `*CLEARANCE`;
- reakce = síla dvojice (`*CONTACT PRINT`, CF). Dvojice bez vypsané síly je otevřená: síla 0.

Podložku tvoří jeden prvek C3D10 na každé podepřené ploše. Jeho základna je kopie plochy, vrchol leží jednu střední délku hrany
vně dílu. Všechny jeho uzly jsou drženy v každém kroku.

### Proč tato volba
- K je přesně modul Winklerova podkladu [2], který působí jen v tlaku.
- Penaltový kontakt CalculiX je ve FEAB ověřený (tlak, tření, přesah).
- Jednostranné pružiny CalculiX 2.23 se nepoužívají: SPRINGA nemá v nule tečnou tuhost, GAPUNI dal dvojnásobný posuv a
  nevyrovnanou reakci.
- Podložka nemusí tvořit síť: pevné uzly nedávají přetvoření, počítá se jen její kontaktní plocha.

### Vnitřní postup
- Výsledky uzly podložky neobsahují.

### Kontroly
- Typ analýzy bez kontaktů: `DiscretizationError`.
- Výběr bez ploch sítě nebo síť hex20: `DiscretizationError`.

### Ověření
`tests/test_nonlinear_static.py`:

| Případ | Mez |
|---|---|
| Kostka pod tlakem p, K výchozí a 100 MPa/mm: síla p A, horní plocha klesne o p h / E + p / K | 1e-4 |
| Mezera 0.05 mm, stlačení o 0.1 mm: p = (0.1 - gap) / (h / E + 1 / K) | 1e-5 |
| Kostka zvednutá za horní plochu: spodek ji následuje o 0.1 mm, síla podpory 0, tíhu nese horní plocha | 1e-4 mm, tíha 1e-5 |

Testuje se i geometrie podložky v decku.

### Zdroje
1. CalculiX 2.23 User's Manual: *CONTACT PAIR, *SURFACE BEHAVIOR, *CLEARANCE. (neověřeno)
2. E. Winkler: Die Lehre von der Elasticitaet und Festigkeit. Praha, 1867. (neověřeno)

## point_mass

### Účel
Jednotka nahrazená svou hmotou (skříň elektroniky, baterie, setrvačník, kamera), kterou nesou její montážní plochy.

| Pole | Význam |
|---|---|
| `mass` | m [t]; 1 kg = 0.001 t |
| `point` | těžiště jednotky; prázdné = plošné těžiště ploch |
| `inertia` | Ixx, Iyy, Izz, Ixy, Iyz, Ixz k těžišti jednotky [t mm^2], globální osy, výchozí 0 |
| `behavior` | `rigid` (výchozí): tuhá jednotka přišroubovaná v mnoha bodech, plochy vyztuží (CONM2 na RBE2) |
| | `deformable`: jednotka na poddajném panelu, plochy si ponechají tuhost (CONM2 na RBE3) |

### Metoda
- Tuhá: plochy jsou tuhé kolem bodu jako u [remote_force](#remote_force). Matice hmotnosti 6 x 6 M_p = [m I, 0; 0, J] leží na
  přídavných uzlech v bodě.
- Poddajná: bod se pohybuje jako u_p = D^T u. Sloupce D jsou uzlové síly poddajného vzdáleného zatížení od jednotkové síly a
  momentu. Kinetická energie 1/2 u_p^T M_p u_p dává blok hmotnosti D M_p D^T na stupních volnosti ploch. Pro tuhý pohyb ploch je
  D^T u přesné, hmotové vlastnosti jsou tedy přesné.

Setrvačná zatížení:
- rovnoměrné zrychlení a: M_p (a, 0);
- [rotace](#rotation) omega, alpha kolem osy e: F = m a(p) a M = - omega x (J omega) - J alpha e, přenesené jako poddajné vzdálené
  zatížení.

### Proč tato volba
- V modelech kosmických konstrukcí se používá obojí, volbu dělá uživatel.
- Poddajná hmota je plný blok přes uzly ploch, proto je omezena na 6000 stupňů volnosti (asi 2000 uzlů).

### Vnitřní postup
- Tuhá bodová hmota na výběru, který už tuhý je (`remote_support`, tuhý `remote_force`), se připojí k tomuto tělesu. Působí ve
  svém vlastním bodě, mimo referenční bod podpory.
- `model_check` zahrne bodové hmoty do hmotových vlastností i do jejich kontroly.
- Soustředěná hmota (`explicit_dynamics`): tuhá hmota je přesná. Poddajná se soustředí pravidlem HRZ po složkách a ztratí
  rotační setrvačnost.

### Kontroly
- Hmotnost <= 0 nebo tenzor setrvačnosti, který není pozitivně semidefinitní: `SchemaError`.
- Dva tuhé výběry se společnými uzly: chyba.

### Ověření
`tests/test_masses.py`, tuhá i poddajná:

| Případ | Mez |
|---|---|
| Svislá frekvence sqrt(k A / (m_těleso + m)) a stáčení sqrt(k I_p / (J_těleso + J_z)) tělesa na pružinách | 1e-4 |
| Gravitace: reakce = tíha | 1e-10 |
| Hmotnost a těžiště v `model_check`; soustředěná hmota; hmota připojená ke vzdálené podpoře v jiném bodě | |

### Zdroje
1. MSC Nastran Quick Reference Guide, CONM2, RBE2, RBE3. (neověřeno)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook, 2013 (jednotky jako hmoty). (neověřeno)

## surface_mass

### Účel
Hmota bez tuhosti rozložená po plochách: nátěr, tepelné přikrývky, kabeláž, součástky rozetřené po panelu (nekonstrukční hmota,
NSM v Nastranu). Zadejte buď `per_area` [t/mm^2] (1 kg/m^2 = 1e-9 t/mm^2), nebo celkovou hmotnost `mass` [t].

### Metoda
Pro každou plochu M_e = mu int N^T N dA v každém směru, mu = hmotnost na plochu, nebo celková hmotnost / obsah ploch.
Rovnoměrné zrychlení nebo rotace zatíží plochu silami M_e a(x).

### Proč tato volba
- Konzistentní hmota plochy je přesná pro tuhé pohyby a těžiště. Vyšší hustota dílu by těžiště posunula.

### Vnitřní postup
- Soustředěná hmota (`explicit_dynamics`): HRZ po složkách, diagonála přeškálovaná na translační hmotnost.

### Kontroly
- Ani jedna, nebo obě hodnoty `per_area` a `mass`, nebo hmotnost <= 0: `SchemaError`.

### Ověření
- `tests/test_masses.py`: reakce při 1 g, hmotnost a těžiště v `model_check` na 1e-10.

### Zdroje
1. MSC Nastran Quick Reference Guide, PSHELL NSM, NSM1. (neověřeno)

## rotation

### Účel
Zatížení dílu, který se otáčí kolem osy (rotor, kotouč, ventilátor, kolo): odstředivá síla a setrvačnost úhlového zrychlení.

| Pole | Výchozí | Význam |
|---|---|---|
| `speed` | | n [ot/min] |
| `axis_point`, `axis` | (0, 0, 0), z | c = bod osy, směr |
| `angular_acceleration` | 0 | alpha [rad/s^2] |
| `parts` | všechny | díly, které se otáčejí |

### Metoda
Zatížení je rho a(x) se zrychlením (d'Alembert)

```
a(x) = omega^2 r_perp - alpha e x r
r = x - c      r_perp = r - (r . e) e      omega = 2 pi n / 60      e = jednotková osa
```

Integruje ho 64bodové pravidlo konzistentní hmoty, a to přesně, protože a(x) je lineární v x. Plošné hmoty dávají M_b a(x) ve
svých uzlech, bodové hmoty viz [point_mass](#point_mass).

### Proč tato volba
- Tuhost je tuhost dílu v klidu: bez vyztužení napětím a bez změkčení rotací. **U tenkých rychlých rotorů (lopatek) tyto jevy mění
  frekvence** a potřebují nelineární (předpjatou) analýzu.
- Čtyřbodové pravidlo tuhosti integruje lineární pole nepřesně.

### Vnitřní postup
- Při zadaných `parts` nedostanou bodové a plošné hmoty zatížení od rotace.
- Hmoty nosníků šroubů ho nedostanou nikdy.

### Kontroly
- Nulové otáčky a nulové úhlové zrychlení nebo nulová osa: `SchemaError`.
- `topology` zatížení odmítne, protože návrh mění hmotnost.

### Ověření
`tests/test_loads.py`:

| Případ | Mez |
|---|---|
| Výslednice m omega^2 r_cg, moment -J alpha | 1e-12 |
| Rotující tyč: reakce; posuv konce rho omega^2 L^3 / (3 E) | 1e-12; 1 % |
| Zatížení bodové a plošné hmoty | |

### Zdroje
1. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání, 1970, rotující kotouče. (neověřeno)

## hydrostatic_pressure

### Účel
Tlak kapaliny v klidu na smáčené plochy: nádrže, hráze, ponořené díly.

### Metoda
```
p(x) = p_s + rho_f |g| max(0, (x - x_s) . g / |g|)
```

- rho_f = `fluid_density` (voda 1e-9 t/mm^3), x_s = `surface_point`, bod volné hladiny;
- p_s = `surface_pressure` (výchozí 0), tlak nad kapalinou; působí i na suchou část ploch;
- g = `gravity`, výchozí (0, 0, -9810) mm/s^2; jeho směr určuje „dolů“.

Kladné p působí do tělesa. Integruje ho šestibodové pravidlo plochy.

### Proč tato volba
- Pravidlo je přesné pro lineární tlak na rovinných plochách, které hladinu neprotínají. Plocha, která ji protíná, nese oříznuté
  pole přibližně; chyba zůstane v těchto plochách.

### Vnitřní postup
- Zatížení je v čase stálé: nemá `curve`.

### Kontroly
- Hustota kapaliny <= 0 nebo nulová tíha: `SchemaError`.

### Ověření
- `tests/test_loads.py`: výslednice na napůl zaplavené stěně na 1e-12, s hladinou na hraně prvků.

### Zdroje
1. Libovolná učebnice hydrostatiky: F = rho g h_c A.

## pressure

### Účel
Tlak na plochy, rovnoměrný nebo lineární v prostoru. Kladný působí do tělesa.

### Metoda
p(x) = `value` + `gradient` . (x - `origin`), výchozí gradient i počátek 0. Uzlové síly int N (-p n) dA šestibodovým pravidlem
plochy.

### Proč tato volba
- Lineární pole pokryje klínové rozložení tlaku: ohyb stěny kapalinou bez volné hladiny, linearizované zatížení prouděním.

### Vnitřní postup
- Nulový gradient použije vzorec pro rovnoměrný tlak.

### Kontroly
- Jen kontroly schématu.

### Ověření
- `tests/test_loads.py`: výslednice rovnoměrného a lineárního tlaku; `tests/test_remote.py`: Lamého trubka.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014, konzistentní vektory zatížení. (neověřeno)

## bearing_load

### Účel
Radiální síla `F` na válcovou plochu: díra zatížená čepem nebo šroubem, hřídel v sedle ložiska.

### Metoda
Tlak p0 max(0, s cos theta), theta = úhel mezi radiálním směrem a silou:
- s = +1 nebo -1 vybere polovinu, jejíž tlak působí ve směru F. V díře je to strana, kam síla míří, na hřídeli druhá strana;
- p0 = |F| / (síla jednotkového tvaru ve směru F).

Osa se proloží plochami jako u [cylindrical_support](#cylindrical_support), nebo ji určí válcový `csys`.

### Proč tato volba
- Kosinus je klasický model čepu v díře s malou vůlí. Skutečný styk potřebuje kontaktní analýzu.
- Výslednice je přesně F, moment k ose je nulový.

### Vnitřní postup
- Plochy přes okraj zatížené poloviny nesou část zatížení i v uzlech za ním (konzistentní síly).

### Kontroly
`DiscretizationError`:
- osová složka síly nad 1e-6 |F|;
- plochy, které nenesou tlak ve směru F nebo nejsou válec.

### Ověření
- `tests/test_loads.py`: díra i hřídel, výslednice F na 1e-12, zatížená jedna polovina.

### Zdroje
1. W. D. Pilkey, D. F. Pilkey: Peterson's Stress Concentration Factors, 3. vydání, 2008, oka zatížená čepem. (neověřeno)

## force

### Účel
Celková síla na plochách, na geometrických křivkách (hranách) nebo v geometrických bodech. Stejné výběry berou podpory `fixed` a
`displacement`. Křivky uvádí výběr v `edges`, body v `points`.

**Síla nebo podpora v bodě nebo na čáře objemového tělesa je singularita.** Posuv tam roste se zjemněním sítě a napětí není
výsledek. Výsledkem jsou reakce a vzdálené pole.

### Metoda

| Výběr | Zatížení | Uzlové síly |
|---|---|---|
| Plochy | F / plocha | int N t dA, šestibodové pravidlo plochy |
| Křivky | F / délka | int N t dl, tříbodové Gaussovo pravidlo; přesné pro přímé a parabolické hrany |
| Body | F / počet bodů | v uzlu každého bodu |

### Proč tato volba
- Celková síla na množině znamená rozdělení podle plochy nebo délky. Konzistentní uzlové síly zachovají přesnou výslednici i na
  zakřivené geometrii.
- Gmsh dává křivky a body jako 1D a 0D prvky sítě, FEAB je tedy jen uloží.

### Vnitřní postup
- Výběr s `edges` nebo `points` bere plochy, jen když jsou zadané i `faces`. `plane` a `box` filtrují i křivky (všechny 3 uzly
  prvku) a body.
- Prvek modelu, který potřebuje plochy (tlak, vzdálená zatížení, pružiny), výběr křivek nebo bodů odmítne.
- Uložená síť bez křivek (starší než formát sítě 2) se vytvoří znovu.

### Kontroly
- Výběr, jehož křivky nebo body nejsou v síti: `DiscretizationError` a kontrola nastavení `selection_empty`.
- Síla na výběru s křivkami i body: `DiscretizationError`.

### Ověření
`tests/test_edge_point.py`:

| Případ | Mez |
|---|---|
| Délky křivek kvádru | 1e-12 |
| Nosník držený na hraně a ve dvou bodech, rovnováha | 1e-10 |
| Výslednice na křivce a v bodech; pravidlo `box`; síť kvádru z Gmsh: 12 křivek, 8 rohů | |

### Zdroje
1. C. Geuzaine, J.-F. Remacle: Gmsh reference manual, typy prvků 8 (tříuzlová úsečka) a 15 (bod). https://gmsh.info/doc/texinfo/gmsh.html

## cyclic_symmetry

### Účel
Jeden z N stejných sektorů tělesa, které se opakuje kolem osy (kotouč, příruba s N šrouby, ventilátor). Platí pro zatížení a
vlastní tvary, které jsou v každém sektoru stejné (nodální průměr 0).

Pole: `low` a `high` = dvě řezné plochy, `sectors` = N (nejméně 2), `axis_point`, `axis`. Horní plocha je dolní plocha pootočená
kolem osy o 2 pi / N.

**Sektor se stále volně otáčí kolem osy: statická analýza potřebuje podporu proti tomuto otočení.**

### Metoda
Každý uzel horní plochy se pootočí zpět o úhel sektoru a promítne na nejbližší bod dolní plochy. Sleduje pootočený posuv tohoto
bodu:

```
u_h = R sum N_i u_i      R = otočení o 2 pi / N (Rodrigues)
```

- Promítnutí je Gaussova-Newtonova iterace na zakřivených plochách: 8 nejbližších ploch a každá další, která může být blíž.
- Uzel na ose leží na obou plochách. u = R u ponechá jen osový pohyb, jeho dvě složky kolmé k ose se proto drží.

### Proč tato volba
- Promítnutí nepotřebuje stejnou síť na obou řezech. Gmsh ji bez periodického síťování nevytvoří.
- Eliminace ponechá soustavu symetrickou a pozitivně definitní.

### Vnitřní postup
- `modal` dá jen vlastní tvary nodálního průměru 0. Ostatní nodální průměry potřebují komplexní vazby a v této verzi nejsou.
- Složka horního uzlu, kterou drží podpora, zůstane držená. Kontrola nastavení je spočítá.

### Kontroly
`DiscretizationError`:
- pootočený horní uzel dál než 1e-3 x velikost modelu od dolní plochy (chybná osa nebo počet sektorů);
- dolní a horní plocha se společnými uzly mimo osu.

### Ověření
`tests/test_cyclic.py`:

| Případ | Mez |
|---|---|
| Čtvrtina rotujícího prstence v rovinné deformaci proti kotouči v rovinné deformaci | 1 % |
| Totéž proti modelu s posuvnými podporami na řezech | 2 % |
| Horní plocha = R x dolní plocha | 1e-12 |
| Promítnutí na zakřivené plochy; chybný počet sektorů se odmítne | |

### Zdroje
1. O. C. Zienkiewicz, F. C. Scott: On the principle of repeatability and its application in analysis of turbine and pump
   impellers. Int. J. Numer. Methods Eng. 4 (1972) 445-448. (neověřeno)
