# Spoje

Spoj spojuje díly sítě vlastním modelem. Mění model celé analýzy.

| Spoj | K čemu slouží | Model |
|---|---|---|
| [bolt](#bolt) | šroub s předpětím | nosník mezi dvěma tuhými dosedacími plochami |
| [weld](#weld) | koutový nebo tupý svar | čára s účinnou tloušťkou a; díly drží jen v pruhu podél čáry |
| [tied](#tied) | slepené díly, sítěné zvlášť | vazbové rovnice mezi dvěma plochami |
| `contact` | díly, které se mohou rozevřít a klouzat | kontaktní pár, viz [nonlinear_static](analyses_nonlinear.md#nonlinear_static) |
| `point_mass`, `surface_mass` | hmotnost bez geometrie | viz [point_mass](loads.md#point_mass) a [surface_mass](loads.md#surface_mass) |

- Spoje analýzy jsou v jejím seznamu `connections` (příkaz `add_connection`), ne mezi podporami. Spoj, který kód vloží mezi
  podpory, je chyba.
- Analýza se spojem potřebuje síť tet10. Síť hex20 FEAB odmítne.
- Starší soubory projektu mohou mít spoje mezi podporami. Příkaz `open` je přesune a ke každé analýze dá poznámku. Další `save`
  zapíše nové uspořádání.

Po výpočtu kontrolují šrouby [bolt_assessment](#bolt_assessment) a [bolt_clamp](#bolt_clamp), svary příkaz `assess_welds`.

## bolt

### Účel
Šroub v MKP dává síly šroubu v objemovém modelu: osovou sílu, posouvající sílu a ohybový moment dříku, s předpětím i bez něj.
Sevřené díly dostanou předpětí jako zatížení svých dosedacích ploch.

| Typ analýzy | Výsledek šroubu |
|---|---|
| `static` | síly stavu předpětí a každého zatěžovacího stavu |
| `modal`, `buckling`, `model_check` | tuhost a hmotnost šroubu a vliv předpětí |
| `harmonic`, `random_vibration`, `response_spectrum` | amplituda, RMS nebo špička sil šroubu |
| `transient`, `explicit_dynamics` | celkové síly šroubu v každém kroku |
| `nonlinear_static`, `nonlinear_dynamic` | celkové síly šroubu; s kontaktem se spoj může rozevřít |

### Metoda
Model:
- Dosedací plochy hlavy a matice jsou tuhá tělesa ([rigid_body_elimination](kernel.md#rigid_body_elimination)). Referenční bod p
  plochy je její těžiště.
- Oba referenční body spojuje jeden přesný Timošenkův nosníkový prvek. Jeho osa e jde od hlavy k matici. Jeho délka L je svěrná
  délka.

| Pole | Výchozí | Význam |
|---|---|---|
| `head`, `nut` | povinné | dosedací plocha hlavy; dosedací plocha matice, nebo plocha závitu v záběru |
| `d`, `pitch` | povinné; hrubý závit ISO 261 | rozměr závitu v mm |
| `bolt_class` | 8.8 | pevnostní třída podle ISO 898-1 [3] nebo ISO 3506-1 |
| `head_type` | `hex` | `hex` nebo `socket` |
| `connection` | `nut` | `nut` nebo `tapped`; u `tapped` je E_M modul E dílu se závitem |
| `shank` | prázdné | části dříku bez závitu [(délka, průměr)] |
| `preload` | žádné | F_V v N; bez něj není stav předpětí |
| `preload_case` | Bolt preload | název stavu předpětí |
| `density` | 7.85e-9 t/mm^3 | hustota dříku, hlavy, matice a podložek |
| `alpha` | podle třídy | tepelná roztažnost, 1/K |
| `fittings` | zapnuto | hmotnost hlavy, matice a podložek |
| `washer_head`, `washer_nut` | vypnuto | podložka pod hlavou nebo maticí (jen hmotnost) |
| `clamp_min`, `slip_F_Q`, `mu_T`, `q_F`, `k_peak`, `k_random`, `clamp_phi` | | kontrola svěrné síly, viz [bolt_clamp](#bolt_clamp) |
| `name` | Bolt n | název ve výsledcích |

Tuhost nosníku:

```
A_eq = L / (E delta_S)
I = A_eq^2 / (4 pi) = pi d_eq^4 / 64       J = 2 I       smyková plocha = 0.9 A_eq       nu = 0.3
```

- delta_S = poddajnost podle VDI 2230 část 1, 5.1.1 [1] s l_K = L. Skládá se z hlavy, částí dříku, volného závitu, závitu v záběru
  a matice.
- d_eq = průměr kruhového průřezu s plochou A_eq.

Předpětí, počáteční prodloužení g nosníku:

```
N = k (e . (u_b - u_a) - g)          k = E A_eq / L
zatížení od prodloužení = k g B      B = (-e, 0, e, 0)
N_i = sum_j C_ij g_j                 N = F_V  dává  C g = F_V
```

- u_a a u_b jsou posuvy referenčních bodů u hlavy a u matice.
- C_ij je osová síla šroubu i, když šroub j dostane prodloužení 1 mm (jednotkový stav).

Stav předpětí je poslední stav. Je v něm samotné předpětí: žádné vnější zatížení a žádný předepsaný posuv. **Zatěžovací stavy
předpětí neobsahují. Stav spoje pod zatížením je součet stav předpětí + zatěžovací stav.** Lineární model drží sevřené díly
spojené: nevzniká rozevření ani tření.

Výsledky `static` v `info["bolts"]`:

| Pole | Obsah |
|---|---|
| `preload_case` | název stavu předpětí |
| `gaps_mm` | g každého šroubu |
| `thermal_elongation_mm` | g_th pro každý šroub a stav |
| `forces` | pro každý šroub a stav, jen samotný stav, v N a N mm |
| `clamp` | viz [bolt_clamp](#bolt_clamp) |

- `forces` obsahuje `F_axial` (tah > 0), `F_shear`, `M_bending` (větší z obou konců), `M_torsion`, `M_ends` (vektory momentů na
  koncích) a `F_clamp`.
- Pro ruční kontrolu může [bolt_joint](analytic_joints.md#bolt_joint) převzít `F_axial` zatěžovacího stavu jako Phi F_A, `F_shear`
  jako F_Q a `M_bending` jako M_b.

Změna teploty zatěžovacího stavu:

```
g_th = alpha_bolt L dT_mean
u = u_ref + theta x (x - p) + alpha_part dT_face (x - p)
```

- g_th je počáteční prodloužení, takže `F_axial` stavu obsahuje i tepelnou změnu.
- dT_mean = střední změna teploty uzlů obou dosedacích ploch, jako ve FEA Studiu [2].
- Druhý řádek dovolí každé tuhé ploše roztahovat se s dílem pod ní.
- alpha_bolt je pole `alpha`, nebo typická hodnota třídy [8, 9]: ocel 11.5e-6 1/K, nerez A2 / A4 16e-6 1/K.
- Stav předpětí nemá změnu teploty.

Hmotnost:

```
dřík:             A_m = (sum pi d_i^2 / 4 l_i + A_s l_free) / L        I_m = A_m^2 / (4 pi)
hlava, matice:    m A^T A + diag(0, J_cg)                              A = [I, -[r]x]
```

- Dřík ve svěrné délce má konzistentní Timošenkovu hmotnost podle plochy kovu A_m. Části bez závitu mají d_i a l_i, zbytek se
  závitem l_free má výpočtový průřez A_s. Tvarové funkce jsou stejné jako u tuhosti.
- Hlava, matice a podložky jsou tuhé hmoty na obou tuhých plochách, r = posunutí těžiště od bodu p.

| Součást | Tvar |
|---|---|
| šestihranná hlava, ISO 4014 / 4017 [4] | šestiboký hranol s x k |
| válcová hlava, ISO 4762 [5] | válec dk x k minus vnitřní šestihran s x 0.5 k |
| matice, ISO 4032 [6] | šestiboký hranol s x m minus otvor průměru d |
| podložka, ISO 7089 [7] | mezikruží d1 / d2 x h mezi plochou a hlavou nebo maticí |

- Nemodeluje se sražení hran, dosedací osazení hlavy a zuby závitu (několik procent hmotnosti). V modelu není ani dřík mimo
  svěrnou délku (konec za maticí, závit v otvoru).
- Podložka přidá jen hmotnost: její poddajnost není v delta_S. Podložku, která má být ve svěrné délce, modelujte jako díl.
- `info["constraints"]["beams"]` dává `mass_t` (celkem), `shank_mass_t`, `head_mass_t`, `nut_mass_t`, `washer_mass_t` a těžiště
  `cg_mm`.

Analýzy vlastních čísel:
- Předpětí matici K nemění. Používá ho jen `buckling` a `modal` s předpětím: osová síla N_b výchozího statického stavu dává
  geometrickou tuhost N_b K_G,b.
- S nastavením `include_preload` 1 (výchozí) je stav spoje stav předpětí + zatěžovací stav. V `buckling` je předpětí stálá část:
  `(K + K_G,preload + lambda K_G,load) phi = 0`.
- `model_check`: hmotnostní vlastnosti a zatížení 1 g zahrnují hmotnost šroubů.

Analýzy odezvy:
- Odezva je lineární porucha okolo statického stavu šroubu. Tím stavem je připojená statická analýza
  ([base_state](links.md#base_state): stav předpětí + nastavení `base_case`), nebo F_V.
- Celková osová síla = statická síla +/- dynamická amplituda (u náhodného kmitání 3 sigma).
- Analýza bez vlastních podpor převezme podpory své modální báze, a když nemá spoje, i její spoje.

Časové integrace (`transient`, `explicit_dynamics`): počátek je statický stav předpětí v klidu. Předpětí zůstává v každém stavu a
síly šroubu v každém kroku jsou celkové.

Nelineární typy:
- Nejdřív je krok předpětí (N = F_V, žádné jiné zatížení). Potom se prodloužení g uzamkne, takže síly jsou celkové.
- S velkými posuvy (NLGEOM) zůstávají tuhé plochy a šrouby lineární: jen malá natočení, s varováním.
- V `nonlinear_dynamic` jsou šrouby pružiny bez hmotnosti.

### Proč tato volba
- Jeden přesný nosníkový prvek je přesný pro síly na svých koncích. Řetěz nosníkových prvků není potřeba.
- Tuhé dosedací plochy jsou předpoklad VDI 2230 [1]. Rozvádějí sílu šroubu jako hlava a matice.
- Počáteční prodloužení zachová matici spojitého šroubu (symetrická pozitivně definitní). Stupeň volnosti mezery, který je volný
  ve stavu předpětí a vázaný v zatěžovacích stavech, potřebuje dva rozklady.
- Poddajnost VDI dává osovou tuhost skutečného šroubu s hlavou a maticí. Samotný výpočtový průřez A_s dává tužší šroub.
- Hmotnost nepoužívá A_eq, protože A_eq obsahuje i poddajnost hlavy a matice. A_s je plocha kruhu, jehož průměr je průměrem
  středního a malého průměru závitu. To je dobrá hodnota pro kov závitu.
- Hlava a matice M10 váží 2.3 x tolik co dřík ve svěrné délce 20 mm. Bez nich jsou vlastní frekvence příliš vysoké a tíha příliš
  malá. Jejich těžiště leží mimo plochu, takže přidají i rotační setrvačnost m r^2.
- Dynamika je porucha, protože model je lineární a spojený: předpětí K nemění, kromě modální báze s předpětím.
- Tuhá plocha, která se neroztahuje, drží povrch ohřátého dílu v jeho rovině. U šroubu a desek se stejnou alpha to dalo falešnou
  sílu šroubu 7.6 % z k g_th (změřeno).
- S roztahováním ploch je volná tepelná roztažnost bez napětí. Změna síly je pak změna podle VDI 2230 5.4.2.3 [1] s poddajnostmi
  modelu.

### Vnitřní postup
Modul `feab_plugins/bolt.py`; řešení statické analýzy je ve `feab/analyses/static.py`.

1. Každý šroub dá do eliminace vazeb u = T w + c dvě tuhá tělesa a jeden nosník. Nosník má tuhost, hmotnost a K_G pro tah 1 N (bez
   členu krutu).
2. `static` rozloží T^T K T jednou. Vyřeší zatěžovací stavy a jeden jednotkový stav na každý předepnutý šroub a spočte g = C^-1
   F_V.
3. Pravá strana zatěžovacího stavu má také tyto členy:

   | Člen | Zdroj |
   |---|---|
   | T^T F_th | tepelné přetvoření prvků tet10 |
   | k g_th B | tepelné prodloužení šroubu |
   | -T^T K c_case | roztažení tuhých ploch, c_case = alpha_part dT_face (x - p); stejné 4bodové pravidlo jako K |
   | M_b (a, 0, a, 0) | hmotnost šroubu při zrychlení a |

4. Posuvy jsou u = T w + c + c_case, napětí D (eps - alpha dT) s maticí tuhosti materiálu D. Síly nosníku používají g_th stavu.
5. Při vlastní tíze nesou reakce celkovou tíhu včetně šroubů. Reziduum rovnováhy zahrnuje zatížení šroubů.
6. Analýzy vlastních čísel: stejná T redukuje hmotnost a K_G sítě. Bloky šroubu jdou na stupně volnosti jeho dvou ploch. Tuhé
   plochy nemají vlastní hmotnost, jen hmotnost sítě ve svých uzlech.
7. Analýzy odezvy: vlastní tvary báze se převedou zpět na redukované neznámé (nejmenší čtverce tuhých ploch). Statická korekce a
   modální napětí používají stejnou redukovanou soustavu.
8. Vnitřní síly šroubu jsou N, V_y, V_z, T, M_y a M_z na obou koncích a svěrná síla. Příkaz `bolt_curves(analysis, bolt, case)`
   vrátí uložené hodnoty jako JSON.
9. `explicit_dynamics`: soustředěná hmotnost má jeden blok 12 x 12 na šroub (jeho dvě tuhé plochy a hmotnost nosníku), který se
   invertuje přesně. Mez stability používá M_L^-1/2 K M_L^-1/2.
10. Volné těleso v `modal`, jehož tvary nesplní kontrolu rezidua, se řeší znovu s posunem s x 100, nejvýš dvakrát
    (`info["shift_retries"]`). Těžké hmoty na tuhých plochách dělají K + s M téměř singulární na pohybech tuhého tělesa. Změřeno
    na volných sešroubovaných deskách: reziduum 1.6e-5 při s = 1e-6 min K_ii / M_ii a 7e-10 při 1e-4.

### Kontroly
FEAB odmítne:
- stejný výběr pro hlavu a matici, nebo dvě plochy se stejným těžištěm;
- uzel ve dvou tuhých tělesech, nebo uzel tuhé plochy, který drží i podpora;
- typ analýzy bez eliminace vazeb (teplo, pruty, skořepiny, 2D, `fatigue`, `topology`, `arc_length`);
- podložku pod maticí u závitu v dílu a rozměr součásti, který není v tabulkách (nastavte `fittings` false);
- dva předepnuté šrouby s různými stavy předpětí, nebo stav předpětí s názvem zatěžovacího stavu;
- C, která není symetrická nebo negativně definitní: šroub je jediný spoj některého dílu;
- výchozí stav (`buckling`, `modal` s předpětím, odezva) nebo modální bázi s jinými šrouby, než má analýza;
- změnu teploty se šrouby v časových integracích a v nelineárních typech;
- zatěžovací stavy s různými teplotními poli, když materiál závisí na teplotě;
- zatížení zrychlením se šrouby v nelineárních typech a počáteční rychlost s předepnutými šrouby v `nonlinear_dynamic`;
- člen redukované hmotnosti nebo K_G mimo vzor T^T K T.

Celková osová síla pod nulou dá varování: spoj se rozevře a spojený model neplatí. Kontrola rovnováhy zahrnuje síly šroubů;
měřítko pro stav předpětí je součet F_V.

### Ověření
`tests/test_fe_bolt.py`, případ M10 8.8 má dvě spojené desky a F_V = 10 kN:

| Případ | Odchylka |
|---|---|
| Nosníkový prvek: EA/L, GJ/L, průhyb konzoly, pohyby tuhého tělesa | 1e-12 |
| Předpětí z jednotkových stavů proti formulaci CalculiXu se stupněm volnosti mezery (plné matice); N = F_V | 1e-10 |
| M10 8.8, předpětí: N = F_V, svěrná síla = F_V | 1e-9 |
| M10 8.8, F_A = 4 kN: 0 < Phi < 1, svěrná síla = F_V - (1 - Phi) F_A | 1e-9 |

`tests/test_fe_bolt_eigen.py`:

| Případ | Odchylka |
|---|---|
| Hmotnost šroubu: posuv rho A_m L, natočení okolo osy rho J_m L; energie K_G při tuhém natočení N L theta^2 | 1e-12 |
| Dvě desky, M10: redukované K a M proti plným T^T K T, T^T M T | 1e-12 |
| Totéž: 8 frekvencí proti scipy `eigh`; Gamma a celková hmotnost proti plné redukci | 1e-8 |
| Volná sestava: celková hmotnost = síť + rho A_s L + hlava + matice; 6 tvarů tuhého tělesa | 1e-12 |
| `modal` s předpětím, `include_preload` 0 a nulový zatěžovací stav = prostý `modal` | bit po bitu |
| Totéž s předpětím: malá změna frekvencí, N = F_V | pod 1 % |
| Sloup 20 x 10 x 200 ze dvou spojených dílů s příčným M8: lambda proti sloupu bez šroubu | +1.6 % (tuhé plochy), mez 3 % |
| Totéž: vliv předpětí na lambda | -0.16 % |
| Totéž: redukované K_G zatížení a předpětí; lambda, proti plné referenci | 1e-12; 1e-8 |

Viz také [model_check](analyses_dynamics.md#model_check) sešroubované sestavy.

`tests/test_fe_bolt_connections.py`:

| Případ | Odchylka |
|---|---|
| Hmotnost a těžiště hlavy, matice, podložky a válcové hlavy proti rozměrům ISO | 1e-12 |
| Celková hmotnost v `modal`, M10 se dvěma podložkami = síť + ruční součet šroubu | 1e-12 |
| Reakce při 1 g a při bočním zrychlení = celková hmotnost se šroubem; rovnováha | 1e-9 |
| Ocelové desky a M10 8.8, obojí alpha 11.5e-6, +100 K, volná roztažnost: g_th = alpha L dT | 1e-12 |
| Totéž: změna síly šroubu (k g_th = 8.1 kN); von Mises; rovnováha | 1e-10 N; 2e-11 MPa; 1e-13 |
| Desky AlMg3 (alpha 23e-6) a ocelový šroub, +80 K: změna síly proti VDI 2230 5.4.2.3 [1], 5678 N | 1e-14 |

- Poslední případ používá -(alpha_S - alpha_P) L dT / (delta_S + delta_P). Zde je delta_S + delta_P = -g / F_V téhož modelu a
  delta_P / delta_S = 0.15.
- Hodnota delta_P z kužele VDI se neporovnává. Desky 40 x 40 x 20 s plochou 20 x 20 nejsou geometrie VDI.
- Blok tuhé hmoty má posuv m a natočení J + m r^2.

`tests/test_fe_bolt_dynamics.py` testuje analýzy odezvy a časové integrace se šroubem; čísla jsou v [analýzy:
kmitání](analyses_dynamics.md):
- modálně = přímo, kvazistatická mez = statická síla šroubu, PSD náhodného kmitání = harmonický přenos, SRS = ruční kombinace;
- jen předpětí = klid, skokové zatížení se ustálí na statické síle, explicitně = implicitně.

FEA Studio změřilo stejný model proti CalculiXu (nosník U1, stejná síť): osová síla do 0.0011 %, posouvající síla a ohyb do 0.12
%. Jsou to místní poznámky, ne publikace.

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. Poznámky projektu FEA Studio (`CLAUDE.md`, F13 krok 1b část 2: šrouby a svary na lineární cestě; `fea_core/joints/own.py`); ne publikace.
3. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky.
4. ISO 4014:2022 / ISO 4017:2022 Spojovací součásti - Šrouby se šestihrannou hlavou - Třídy výrobků A a B (rozměry s, k).
5. ISO 4762:2004 Šrouby s válcovou hlavou s vnitřním šestihranem (rozměry dk, k, s; hloubka šestihranu t_min = 0.5 d).
6. ISO 4032:2012 Šestihranné matice normální (typ 1) - Třídy výrobků A a B (rozměr m).
7. ISO 7089:2000 Ploché podložky - Normální řada - Třída výrobku A (rozměry d1, d2, h).
8. EN 1993-1-1:2005 Eurokód 3 - Navrhování ocelových konstrukcí - Část 1-1, 3.2.6: alpha = 12e-6 1/K pro konstrukční
   ocel (tabulka tříd FEAB používá typickou hodnotu 11.5e-6 1/K zušlechtěné oceli šroubů). (neověřeno)
9. EN 1993-1-4:2006 Eurokód 3 - Část 1-4: Korozivzdorné oceli, tabulka 2.3: alpha = 16e-6 1/K pro austenitické oceli
   1.4301 / 1.4401 (20 ... 100 °C). (neověřeno)

## bolt_assessment

### Účel
Příkaz `assess_bolts` zkontroluje každý šroub statické analýzy kalkulátorem [bolt_joint](analytic_joints.md#bolt_joint) (VDI 2230
část 1, volitelně EN 1993-1-8). Údaje spoje znovu nezadáváte:

| Údaje | Zdroj |
|---|---|
| d, stoupání, třída, typ hlavy, spojení, dřík, předpětí F_V | prvek šroubu |
| sevřené vrstvy, průměr dosedací plochy d_W, průměr otvoru d_h | síť |
| F_A, F_SA, F_Q a M_b každého stavu | výsledky MKP |

Příkaz je `assess_bolts(analysis, cases, per_bolt, preload_meaning, pairs, **overrides)`. Když je to potřeba, analýzu vyřeší.

| Argument | Význam |
|---|---|
| `cases` | názvy oddělené čárkami; prázdné = všechny stavy včetně stavu předpětí |
| `per_bolt` | {název šroubu: pole `bolt_joint`} |
| `preload_meaning` | co znamená F_V modelu, viz níže; výchozí `after_settlement` |
| `pairs` | zatěžovací cykly [[case_a, case_b, cycles]]; case_b "" = nula |
| ostatní pole | libovolné pole `bolt_joint` pro všechny šrouby, kromě F_A, F_Q a M_b |

### Metoda
Síly rovinou spoje. Rovina spoje je styk dvou po sobě jdoucích sevřených dílů podél osy šroubu e (od hlavy k matici). Síly působí
na díl na straně hlavy:

```
F_t    = F_bolt + F_int
F_bolt = sum (F_all - F_ext)     přes uzly dosedací plochy hlavy
F_int  = součet uzlových sil prvků na straně hlavy v uzlech styku v buňce šroubu

F_A = F_t . e      F_SA = F_bolt . e      F_PA = F_A - F_SA      F_Q = |F_t - (F_t . e) e|
```

- F_all = vnitřní uzlové síly všech prvků, F_ext = vnější zatížení. F_bolt je síla šroubu na plochu, takže F_SA se rovná `F_axial`
  šroubu MKP.
- U několika rovin je F_A z roviny s největším F_A a F_Q je největší ze všech rovin.
- M_b je `M_bending` šroubu MKP.
- Každý stav se posuzuje sám: jeho zatížení jsou změna pod zatížením. Ve stavu předpětí je F_A = 0 a F_SA = F_axial - F_V = 0.

Součinitel zatížení:

```
Phi_FE = F_SA / F_A        n_FE = Phi_FE / Phi_K        F_S,max = F_M,max + F_SA
```

- Phi_K je podle VDI 2230 [1]. Kalkulátor dostane n_FE, takže jeho F_SA = n_FE Phi_K F_A a F_PA jsou hodnoty MKP.
- Každý stav má informační řádek s Phi_FE, Phi_K (n = 1) a n_FE. Se zadaným n má také Phi_n = n Phi_K.
- Pro rozdělení podle VDI zadejte `n`, `load_introduction_table`, nebo `load_introduction` "classic". Hodnoty MKP se pak jen
  vypíší.

Předpětí:

| `preload_meaning` | F_V modelu je | F_M,min | F_M,max |
|---|---|---|---|
| `after_settlement` (výchozí) | nejmenší předpětí po ztrátě sednutím F_Z | F_V + F_Z | alpha_A F_M,min |
| `assembly_max` | největší montážní předpětí | F_V / alpha_A | F_V |
| `assembly_mean` | průměr obou montážních předpětí | F_M,max / alpha_A | 2 alpha_A F_V / (1 + alpha_A) |

- První řádek je řetězec R1 / R2 z VDI 2230 [1]. F_Z nezávisí na předpětí.
- Přepsání `preload` a `preload_value` pravidlo nahradí. Bez předpětí v MKP kalkulátor použije F_M,zul.

Únava. Bez `pairs` je rozkmit každého stavu stav - nula (řádek `fatigue` kalkulátoru, nebo `fe_fatigue`). S `pairs` kontroluje
řádek `fatigue_pairs`, že D <= 1:

```
sigma_a = |F_SA(a) - F_SA(b)| / (2 A_s) + |M_b(a) - M_b(b)| / (2 W_s)
D = sum n / N(S_D sigma_a)
sigma_ASV = 0.85 (150 / d + 45)   při N_D = 2e6
```

- A_s a W_s jsou výpočtový průřez šroubu a jeho průřezový modul. S_D je pole `S_D_min` (výchozí 1.2).
- Rozkmit momentu je rozdíl vektorů `M_ends` na konci, kde je větší. Stav předpětí moment nemá.
- Wöhlerova křivka má sklon k = 3 nad sigma_ASV a k2 = 5 pod ní (VDI 2230 R9 [1], Haibach).
- Závit válcovaný po tepelném zpracování (`rolled` "after") má mez podle střední síly každé dvojice.

### Proč tato volba
- Kalkulátor potřebuje vnější osové zatížení spoje F_A, šroub MKP dává jen svůj podíl F_SA. Síla rovinou spoje dává F_A ze
  stejných výsledků. FEA Studio [2] používá stejné převedení.
- Rozdělení F_A podle MKP obsahuje skutečné zavedení zatížení, tuhost dílů a polohu zatížení. Tabulka n ve VDI je jen odhad.
- Po sednutí je výchozí, protože model MKP nese předpětí, které zůstane v provozu, F_V = F_M - F_Z. Kalkulátor potřebuje F_M,min
  pro svěrnou sílu a F_M,max pro provozní napětí. Ostatní významy jsou pro model, jehož F_V je montážní síla.
- Šroub, který se střídá mezi dvěma stavy zatížení (provoz a klid), má rozkmit mezi nimi, ne rozkmit každého z nich proti nule.
  Výsledky jsou lineární, takže rozdíl dvou stavů je tento rozkmit.

### Vnitřní postup
Modul `feab/post/bolt_assessment.py`. Diskrétní model sestaví znovu, protože potřebuje zatížení F_ext.

1. Sevřené vrstvy: 4 přímky rovnoběžné s osou ve středním poloměru uzlů plochy hlavy, 200 vzorků na přímku. Hranice se najdou
   půlením na 1e-9 L. Tloušťka je průměr přímek; E a alpha jsou z materiálu dílu. U závitu v dílu je poslední díl ten se závitem
   (E_M), ne vrstva.
2. d_h a d_W: když žádný uzel dosedací plochy není blíž ose než 0.4 d, plocha je mezikruží. Pak d_h = 2 r_min a d_W = sqrt(4 A /
   pi + d_h^2). Jinak jsou z tabulek ISO; původ každé hodnoty je ve výstupu.
3. Buňka šroubu: každý uzel styku patří nejbližší ose šroubu, která prochází touto dvojicí dílů. Uzel ve stejné vzdálenosti od k
   os se počítá 1/k do každé buňky.
4. Zvláštní situace, měřítko = max(F_V, |F_axial|, sum |F_bolt|, 1 N):

   | Situace | Co příkaz udělá |
   |---|---|
   | F_A nejvýš 1e-6 x měřítko | F_A = 0 |
   | F_A = 0 a F_SA nad 1e-4 x měřítko (teplota, ohyb, páčení) | `fe_working_stress`, `fe_fatigue` a `fe_clamp_force` použijí hodnoty MKP a počítají se |
   | bez roviny spoje (jen s přepsáním `layers`) | F_A není známa a je 0, F_Q = `F_shear`; `clamp_force` a `slip` jsou informativní, `fe_working_stress` a `fe_fatigue` se počítají |
   | n_FE mimo 0 ... 1 | použije se tak, jak je, s varováním |
   | F_Q v některém stavu nad 1 % největší síly šroubu | hodnoty sednutí s příčným zatížením pro všechny stavy |

   ```
   fe_fatigue:      S_D (|F_SA| / (2 A_s) + M_b / (2 W_s)) <= mez únavy
   fe_clamp_force:  F_Kerf + F_PA + F_Z <= F_M,min
   ```

5. Dvojice: F_SA je hodnota MKP, nebo se zadaným n hodnota n Phi_K F_A. Výstup dává dF_SA, sigma_a, S_D sigma_a, N a n / N každé
   dvojice a D.
6. Využití šroubu je největší z jeho stavů a z `fatigue_pairs`. Tabulka šroub x stav dává rozhodující řádky.
7. Výstup pro každý šroub: vstup s původem hodnot, geometrie a `preload` (F_V, F_Z, alpha_A, F_M,max, F_M,min, pravidlo). Pro
   každý stav: hodnoty MKP, výsledek kalkulátoru a F_S,max.

### Kontroly
FEAB odmítne:
- analýzu, která není statická nebo nemá šrouby MKP;
- neznámý stav, šroub, pole nebo `preload_meaning` a F_A, F_Q nebo M_b v přepsáních;
- přímky podél osy, které protnou různé díly nebo žádný díl: zadejte přepsání `layers`;
- dvojici, která není [case_a, case_b, cycles], nemá case_a, má neznámý nebo neposuzovaný stav, nebo má počet cyklů <= 0;
- posuzované stavy s různými teplotními poli, když materiál závisí na teplotě.

Vlastní kontroly, navíc ke kontrolám kalkulátoru:

| Kontrola | Tolerance |
|---|---|
| F_bolt . e = F_axial šroubu MKP | 1e-6 x měřítko |
| F_A stavu předpětí rovinou = 0 | 1e-6 x měřítko |
| Provozní napětí kalkulátoru = cesta MKP | 1e-9 |
| F_M,min kalkulátoru = pravidlo předpětí | 1e-9 x F_M,max |

Varování:
- součet vrstev se liší od svěrné délky MKP o více než 1 %, nebo je podél osy mezera;
- žádné předpětí v MKP, nebo `preload` / `preload_value` v přepsáních (F_M pak předpětí MKP nepoužije).

Řádek `fatigue_pairs` se počítá jen pro ocelové šrouby podle ISO 898-1.

### Ověření
`tests/test_bolt_assessment.py`: dvě spojené ocelové desky 40 x 40 x 10, M10 8.8, F_V = 10 kN. Na horní ploše je F_A = 4 kN a F_Q
= 500 N.

| Případ | Odchylka |
|---|---|
| F_A = 4 kN a F_Q = 500 N rovinou spoje | 1e-9 |
| F_SA a F_PA kalkulátoru = hodnoty MKP | 1e-9 |
| F_S,max = F_M,max + F_SA; provozní napětí proti ručnímu výpočtu VDI 2230 R8 | 1e-12 |
| `after_settlement`: F_Z = 3213 N, F_M,min = 13 213 N, F_M,max = 1.6 F_M,min = 21 142 N | 1e-12 |
| Dvojice: Tension - nula, 1e5 cyklů, a Tension - stav předpětí, 3e6 cyklů; S_D = 40, aby rozkmit dosáhl křivky: D proti ručnímu součtu | 1e-12 |
| Teplotní stav, alpha šroubu 2.4e-5 1/K, ocelové desky, +50 K: F_A = 0, síla šroubu klesne, F_PA = -F_SA, `fe_clamp_force` se počítá | 1e-9 |

- Změřeno Phi_FE = 0.0102, Phi_K = 0.176, n_FE = 0.058: zatížení působí na celou horní plochu, daleko od šroubu.
- V případu dvojic dává samotná osová část D = 0.0025.
- `assembly_max` dá F_M,max = F_V, `assembly_mean` dá (F_M,max + F_M,min) / 2 = F_V. `alpha_A` = 1.4 změní jen F_M,max a zadané
  `preload_value` zůstane.
- Ve stavu předpětí je F_axial = F_V, F_A = 0 a F_S,max = F_M,max. Zadané n dává F_SA = n Phi_K F_A.

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Součinitel zatížení Phi_n = n Phi_K, F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A, F_S,max; R1 / R2 (F_M,min = F_Kerf + F_PA + F_Z + dF_Vth, F_M,max = alpha_A F_M,min), R9 (sigma_ASV, Wöhlerova křivka šroubu).
2. FEA Studio (místní referenční implementace): `fea_core/joints/evaluate.py` (`step_forces`), `fea_core/joints/assess.py` (`bolt_case_forces`, `case_forces`); ne publikace.

## bolt_clamp

### Účel
Svěrná síla F_K je tlaková síla, kterou sevřené díly přenášejí rovinou spoje u šroubu. FEAB ji počítá ve `static`, `harmonic`,
`random_vibration`, `response_spectrum`, `transient` a `explicit_dynamics`. Žádný příkaz není potřeba: hodnoty a varování jsou ve
výsledcích. FEAB kontroluje:
- oddělení: F_K pod nulou;
- potřebnou svěrnou sílu, pro těsnost nebo proti prokluzu;
- rozevření spojeného styku (jen static).

Pole šroubu pro tyto kontroly:

| Pole | Výchozí | Význam |
|---|---|---|
| `clamp_min` | 0 | potřebná svěrná síla v N, například pro těsnost |
| `slip_F_Q`, `mu_T` | žádné | příčná síla, kterou má přenést tření, a součinitel tření |
| `q_F` | 1 | počet třecích ploch |
| `k_peak` | 1 | násobek amplitudy v `harmonic` a špičky v `response_spectrum`; 0 = jen statická svěrná síla |
| `k_random` | 3 | násobek RMS (1 sigma) v `random_vibration`; 0 stejně |
| `clamp_phi` | žádné | zadaný součinitel zatížení, například Phi_n z [bolt_joint](analytic_joints.md#bolt_joint) |

### Metoda
Rovina spoje a buňka šroubu jsou stejné jako v [bolt_assessment](#bolt_assessment). Jeden šroub dostane celý styk dvojice.

```
F_K = -e . sum s_i (K_u u)_i          přes uzly buňky i
F_A = dN - dF_K                       Phi_FE = dN / F_A
F_K,VDI = F_V - (1 - Phi) F_A
F_K,req = max(clamp_min, slip_F_Q / (mu_T q_F))
```

- K_u u = uzlové síly prvků dílu na straně hlavy, tedy síla dílu na straně matice na něj.
- e = osa od hlavy k matici, s_i = podíl uzlu v buňce. F_K > 0 je tlak.
- Část této síly kolmá na e je smyk ve styku, F_Q,int.
- Druhý řádek je rovnováha N = F_A + F_K dílu na straně hlavy; N je osová síla šroubu. dN a dF_K jsou hodnoty samotného
  zatěžovacího stavu.
- F_K,VDI je odhad podle VDI 2230 [1] s Phi = Phi_FE a také s `clamp_phi`. Výsledky dávají obě hodnoty a rozdíl proti hodnotě MKP.
- F_K,req je také podle VDI 2230 [1]: F_KQ = F_Q / (q_F mu_T).

Ukazatel rozevření (static): sigma_nn = n . S n z uzlových napětí na stykových plochách buňky. n je vnější normála dílu na straně
hlavy. Ukazatel dává plochu se sigma_nn > 0 a tahovou sílu, integrál z max(sigma_nn, 0).

Dynamika:

```
F_K = w . u          w = K_u z          z = -e s_i v uzlech buňky
F_K,static - k x amplituda >= F_K,req
```

- F_K je lineární v posuvech. Skládá se tedy jako ostatní vnitřní síly šroubu: komplexní amplituda, PSD a RMS, kombinovaná špička,
  nebo celková historie.
- k je `k_peak` nebo `k_random`. Časové integrace kontrolují minimum celkové historie.
- F_K,static je z připojené statické analýzy (`base_state`: stav předpětí + `base_case`), nebo je to F_V.

### Proč tato volba
- Šroubový spoj konstrukce družice musí při zatíženích startu zůstat sevřený. VDI 2230 dává zbytkovou svěrnou sílu z F_V, F_A a
  Phi [1]. Model MKP dává F_A a jeho rozdělení bez druhého modelu.
- Uzlové síly dávají přenášenou sílu přesně, protože jsou rovnováhou modelu MKP. Integrál uzlových napětí se od ní liší o 1.5 ...
  2.4 % (změřeno), protože tato napětí jsou průměry prvků. Slouží jen pro ukazatel rozevření.
- Stejná buňka jako v `bolt_assessment` [2] dává v obou stejnou sílu. Rovnoměrné rozdělení hraničních uzlů dává dvěma stejným
  šroubům stejné buňky.
- Lineární funkce u nepotřebuje v dynamice nové řešení.
- k je nastavení, protože projekt může žádat jinou úroveň. Obvyklá volba pro zatížení startu je 3 sigma náhodného kmitání.

### Vnitřní postup
Modul `feab/post/bolt_clamp.py`; špičky dynamiky ve `feab/post/bolt_dynamics.py`.

1. Model má pro každý šroub roviny spoje, uzly buňky s jejich podíly a stykové plochy. Styková plocha patří do buňky, kde leží
   její těžiště. `info["constraints"]["clamp"]` vypíše roviny.
2. `static` dává každou rovinu; tepelné přetvoření je zahrnuté. Dynamika a `F_clamp` ve `forces` používají rovinu nejblíž hlavě.
3. Výsledky:

   | Analýza | Hodnoty |
   |---|---|
   | `static`, `info["bolts"]["clamp"]` | F_K,req; pro každou rovinu `preload_F_K`, `preload_F_A` |
   | totéž pro každý stav (stav předpětí + zatěžovací stav) | `F_K`, `F_K_case`, `F_Q_interface`, `F_axial_state`, `F_A`, `Phi_FE`, `F_K_VDI`, `F_K_FE_minus_VDI`, odhad s `clamp_phi`, ukazatel rozevření, rezerva F_K - F_K,req |
   | `harmonic` | `F_clamp_amplitude`, `F_clamp_at_Hz` |
   | `random_vibration` | `F_clamp_rms`, `F_clamp_3sigma`, `F_clamp_k_sigma` |
   | `response_spectrum` | `F_clamp_peak` |
   | tyto tři | `static_F_clamp`, `k`, `F_clamp_min`, `F_clamp_max`, `F_K_req`, `clamp_margin` |
   | `transient`, `explicit_dynamics` | `F_clamp_min` a jeho čas, `F_clamp_max`, `F_clamp_start`, `F_clamp_final` |

4. Příkaz `bolt_curves` dává průběh složky `F_clamp`.

### Kontroly
Varování:
- F_K < 0, nebo F_K,static - k x amplituda < 0: spoj se oddělí. **Lineární výsledky tam neplatí, protože spojený styk díly stále
  drží u sebe.**
- 0 <= F_K < F_K,req: pod potřebnou hodnotou; text uvádí prokluz ("slip"), když rozhoduje požadavek na prokluz.
- Tahová síla v buňce je nad 1 % tlakové síly. Skutečný spoj se tam rozevře, spojený nemůže; varování uvádí podíl plochy.
- Žádná rovina spoje (přímky podél osy protínají různé díly, nebo jen jeden díl): tento šroub se nekontroluje. `F_clamp` je pak 0
  a špičky nemají hodnoty svěrné síly.

Ve stavu předpětí je rozevřená plocha obvykle mimo tlakový kužel. Spojené díly jsou pak tužší než skutečný spoj a Phi_FE je příliš
malé.

FEAB odmítne `slip_F_Q` bez `mu_T` > 0.

### Ověření
`tests/test_fe_bolt_clamp.py`: desky a šroub z [bolt_assessment](#bolt_assessment), statické F_A = 4 kN na horní ploše.

| Případ | Hodnota | Odchylka |
|---|---|---|
| Statika, F_K stavu proti vnitřní síle prvků P1 na styku | | 1e-16 |
| Samotné předpětí: F_K = F_V | 10 kN | 1e-14 |
| N = F_A + F_K | | 1e-12 |
| F_A rovinou spoje | 4000 N | 1e-9 |
| F_K = F_V - (1 - Phi_FE) F_A, Phi_FE = 0.0102 | 6040.9 N | 1e-10 N |
| Integrál sigma_nn proti F_K; totéž pro předpětí | | 2.4 %; 1.5 % |
| Dva šrouby na jednom styku: součet svěrných sil = 2 F_V | | 1e-9 |
| Totéž: každý šroub F_V (síť kvádru není zrcadlově souměrná) | | 1.6e-4 |
| Lineární funkce proti statické F_clamp | | 1e-8 |
| Harmonická 0.5 Hz (f1 = 20.7 kHz) proti statické F_clamp, osové zatížení 1 kN | 989.6 N | 1e-10 |
| Totéž, boční zatížení 500 N | 0.14 N | 1e-8 |
| Náhodné kmitání: F_clamp_rms proti integrálu PSD | 147.0 N | 1e-12 |
| Přechodový děj, jen předpětí: F_clamp = F_V v každém kroku | 10 kN | 8e-15 |
| Přechodový děj, tlumené skokové zatížení se ustálí na F_V + statická F_clamp | | 1.4e-7 |

- Tah působí na 41 % plochy styku při F_A a na 18 % při samotném předpětí.
- `clamp_min` = 7 kN dá zápornou rezervu a varování. Prokluz 1 kN s mu_T = 0.1 dá F_K,req = 10 kN. F_A = 2 MN dá F_K < 0 a
  varování o oddělení.
- F_clamp_k_sigma = 3 RMS. Ve spektru odezvy je F_clamp_peak kombinovaná hodnota pole a `k_peak` = 2 s `clamp_min` = F_V dá
  varování.

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Zbytková svěrná síla F_KR = F_V - F_PA s F_PA = (1 - Phi_n) F_A; nejmenší svěrná síla proti prokluzu F_KQ = F_Q,max / (q_F mu_T,min). Čísla rovnic a kroků nejsou ověřena. (neověřeno)
2. FEA Studio (místní referenční implementace): `fea_core/joints/evaluate.py` (`step_forces`: síla rovinou spoje, buňka šroubu podle nejbližší osy); není to publikace.
3. NASA-STD-5020B (2021) Requirements for Threaded Fastening Systems in Spaceflight Hardware: oddělení (rozevření) předepjatých spojů při mezních zatíženích jako návrhová kontrola. (neověřeno)

## tied

### Účel
`tied` slepí dva díly sítěné zvlášť, jejichž sítě na styku nesouhlasí. Příklady: jednotka na panelu, vložka v sendviči, konzola na
rámu, díly sítěné jednotlivě. Je to obdoba lepení v Nastranu (BSURF / BGSET) a *TIE v Abaqusu.

### Metoda

| Pole | Výchozí | Význam |
|---|---|---|
| `slave` | povinné | výběr ploch s jemnější sítí |
| `master` | povinné | výběr ploch druhého dílu |
| `tolerance` | 0 = polovina střední délky hrany master | vyhledávací vzdálenost v mm |
| `name` | slave - master | název v hlášeních |

Každý uzel slave se promítne na plochy tri6 master: nejbližší bod zakřivené plochy, Gaussovou-Newtonovou metodou. Do vyhledávací
vzdálenosti jeho posuv sleduje plochu master v tomto bodě:

```
u_s = sum N_i(r, s) u_i
```

To je jedna rovnice na složku, eliminovaná jako tuhé plochy (u = T w + c,
[constraint_elimination](kernel.md#constraint_elimination)). Mezera do vyhledávací vzdálenosti se přemostí tuze, bez počátečního
napětí.

Nesváže se, s poznámkou ve varováních:
- uzel dál od master, než je vyhledávací vzdálenost;
- uzel, který mají obě plochy společný (už je spojený);
- stupeň volnosti slave, který drží podpora nebo váže jiný prvek.

### Proč tato volba
- Rovnice nepotřebují nové neznámé a K zůstává symetrická pozitivně definitní. Bere je každá pevnostní analýza s vazbovými
  rovnicemi. `nonlinear_static` je zapíše do vstupu CalculiXu jako *EQUATION.
- Svázání drží lineární pole posuvů přesně. Přenos sil není variačně konzistentní, protože to není metoda mortar. Na nesouhlasných
  sítích proto projde patch test jen v limitě.
- Chyba tuhosti tyče v tahu klesá se sítí jako 1 / n a porucha napětí zůstává v uzlech styku.
- Svázání mortar s plochami tri6 potřebuje duální tvarové funkce, protože integrály rohových funkcí tri6 jsou nulové. Ve FEAB
  není.
- Jemnější síť patří na stranu slave: hrubá plocha master pak nese jemnou. Opačně nejsou uzly master mezi uzly slave držené a
  chyba je asi 4 x větší.

### Vnitřní postup
Modul `feab_plugins/tied.py`; promítání je ve `feab/kernel/surface.py`.

### Kontroly
FEAB odmítne:
- dvakrát stejný výběr;
- žádný uzel slave do vyhledávací vzdálenosti, nebo všechny uzly slave společné s master;
- uzel master, který je sám svázaný (řetěz svázání).

### Ověření
`tests/test_tied.py`:

| Případ | Odchylka | Mez |
|---|---|---|
| Svázané souhlasné sítě: rovnoměrné napětí | | 1e-9 |
| Styk 2 x 2 proti 3 x 3 prvkům, zjemňované spolu: tuhost tyče | 0.24 %, 0.12 %, 0.08 % | |
| Totéž s hrubou sítí jako slave | asi 4 x větší | |
| Totéž: napětí 2.5 mm od styku; na styku | rovnoměrné na 1.5 %; +-10 % | |
| Slepená konzola proti konzole z jednoho kusu: průhyb konce a první vlastní frekvence | | 2 % |
| Stejný model ve vstupu CalculiXu (*EQUATION) proti vlastní statice | | 2e-6 |

Mezera 4 mm za vyhledávací vzdáleností se odmítne, s větší `tolerance` se přemostí.

### Zdroje
1. MSC Nastran Quick Reference Guide: BSURF, BGSET, BCTABLE (lepený kontakt). (neověřeno)
2. T. A. Laursen: Computational Contact and Impact Mechanics. Springer, 2002 (vazba uzel-segment a mortar, patch test).
3. B. I. Wohlmuth: A mortar finite element method using dual spaces for the Lagrange multiplier. SIAM J. Numer. Anal. 38
   (2000) 989-1012.

## weld

### Účel
Svar v MKP dává napětí v účinném průřezu svaru v objemovém modelu. Svar je čára s účinnou tloušťkou a: nemá těleso svaru ani
vlastní síť. Příkaz `assess_welds(analysis, cases, pairs)` zkontroluje každý svar statické analýzy po úsecích:
- statickou pevnost podle EN 1993-1-8;
- volitelně únavu účinného průřezu (kořen svaru) a plechu u paty svaru (strukturní napětí v horkém místě, hot-spot).

Když je to potřeba, analýzu vyřeší. `cases` = názvy oddělené čárkami, prázdné = všechny. Pro ruční výpočet svaru použijte
kalkulátor [weld](analytic_joints.md#weld).

### Metoda
Oba díly musí mít navazující síť: sdílejí uzly své styčné plochy.

| Pole | Výchozí | Význam |
|---|---|---|
| `parts` | povinné | (A, B): A = připojený díl, například stojina; B = základní díl, například pásnice |
| `a` | povinné | účinná tloušťka v mm; u tupého svaru tloušťka spoje |
| `lines`, `edges` | jedno je povinné | lomené čáry [[x, y, z], ...], nebo společná hrana dvou výběrů ploch (bok stojiny, horní plocha pásnice) |
| `type` | `fillet` | `fillet`: stejná ramena, účinný průřez pod 45 st.; `butt`: plný průvar |
| `segments` | 10 | počet úseků každé čáry |
| `width` | žádné | šířka spojeného pruhu; žádné = rameno z = sqrt 2 a koutového svaru, celý styk u tupého svaru |
| `open_root` | true | styk je spojený jen v pruzích |
| `root_contact` | true | kontaktní pár na otevřeném kořeni v nelineárních typech |
| `root_mu`, `root_stiffness` | 0, 0 | tření tohoto kontaktu (0 = žádné) a jeho tuhost (0 = 10 x nejmenší E na mm) |
| `tolerance` | polovina střední hrany prvku styku | vzdálenost čáry od okraje styku |
| `fu`, `fy` | nižší Rm, Re dílů | pevnost v MPa |
| `filler`, `beta_w` | odpovídající; tabulka 4.1 podle meze kluzu | přídavný materiál; korelační součinitel |
| `gamma_M2`, `gamma_M0` | 1.25; 1.0 | dílčí součinitele |
| `base_material` | `steel` | `other`: řádky jsou informativní |
| `fatigue` | žádné | nastavení kontroly únavy, viz níže |
| `name` | Weld n | název ve výsledcích |

Čára svaru leží na okraji styčné plochy. Oboustranný koutový svar jsou dvě čáry, na každé straně jedna.

Otevřený kořen (`open_root` true):
- Styk zůstane spojený jen v pruhu podél každé čáry svaru. Ostatní uzly styku dostanou kopie pro prvky A. Zatížení tedy jde z A do
  B jen přes pruhy.
- Stěna styku je spojená, když je její těžiště do šířky pruhu od čáry svaru dvojice (zaoblené konce). Spojená je i stěna, jejíž
  strana leží na čáře.
- Všechny uzly spojených stěn zůstanou sdílené, také uzly na čáře kořene (vnitřní okraj pruhu). Všechny ostatní uzly styku
  dostanou kopii, také na obvodu styku a za konci pruhů. Uzel, který používá třetí díl, kopii nedostane.
- Tupý svar bez `width` spojí celý styk, takže otevřený kořen nemá.
- Když se pruhy dvou čar úzkého dílu překrývají (tloušťka stojiny <= 2 z), celý styk zůstane spojený.

S `open_root` false zůstane styk spojený po celé ploše.

Kontakt otevřeného kořene (`root_contact`):

| Analýza | Stěny otevřeného kořene |
|---|---|
| `nonlinear_static`, `nonlinear_dynamic` | penaltový kontaktní pár: v tlaku o sebe tlačí, v tahu se volně rozevřou |
| všechny lineární typy, nebo `root_contact` false | bez kontaktu: mohou projít jedna druhou a celý tlak nesou pruhy |

- Pár je stejný jako u spoje `contact`: tlak p = K x přesah, Coulombovo tření.
- Stěny slave patří A, stěny master B. Na dvojici dílů je jeden pár, `Root A - B`. U několika svarů na této dvojici dává `root_mu`
  a `root_stiffness` první svar.
- Spoj `contact` s `parts` (A, B) otevře celou styčnou plochu stejnou kopií uzlů, pro prvky B.

Síla svaru. Každý uzel styku patří k nejbližší čáře ze všech svarů dvojice dílů (buňka svaru). Dvě stejně vzdálené čáry ho sdílejí
rovným dílem. Vnitřní uzlové síly prvků A v těchto uzlech jsou síla B na A. FEAB je sečte po úsecích, jako v
[bolt_assessment](#bolt_assessment) a ve FEA Studiu [3]. Osy úseku jsou:
- e: podél čáry;
- n: normála styku, z A do B;
- o: v rovině styku kolmo k čáře, od vnitřku styku k čáře (strana koutového svaru).

```
f_n = F . n / L_s        f_o = F . o / L_s        f_l = F . e / L_s        [N/mm]
```

L_s je délka úseku. Síla uzlu se rozdělí mezi úseky podle délky, kterou jeho stěny styku zabírají na čáře. Se spojeným kořenem
ponechá `width` jen uzly do této vzdálenosti od čáry.

Napětí v účinném průřezu:

| | Koutový svar | Tupý svar |
|---|---|---|
| sigma_perp | (f_n + f_o) / (sqrt 2 a) | f_n / a |
| tau_perp | (f_n - f_o) / (sqrt 2 a) | f_o / a |
| tau_par | f_l / a | f_l / a |

Ohyb účinného průřezu, z momentu m uzlových sil okolo osy buňky (r = poloha od této osy):

```
m = sum (r x F) . e / L_s          sigma_bend = 6 |m| / a^2
```

- Počítá se u tupého svaru a u spoje s jednou otevřenou čarou koutového svaru, protože tam moment nic jiného nepřenese. Kontroly
  pak berou |sigma_perp| + sigma_bend a rozkmit je |d sigma_perp| + |d sigma_bend|. EN 1993-1-8 4.12 takový spoj nedoporučuje.
- Několik čar nese moment dvojicí svých sil f_n. Zbytek v pruhu je jen ve výpisu (`m_N_mm_mm`).

Statické kontroly každého úseku, EN 1993-1-8 [1]:

| Svar | Kontrola | Článek |
|---|---|---|
| koutový | sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) | 4.5.3.2, tabulka 4.1 |
| koutový | sigma_perp <= 0.9 f_u / gamma_M2 | 4.5.3.2 |
| tupý | totéž srovnávací napětí <= f_y / gamma_M0 | 4.7.1, únosnost slabšího dílu |

- Slabší přídavný materiál (`filler`) sníží f_u (4.2).
- Když materiál závisí na teplotě, f_u a f_y jsou nejmenší Rm(T) a Re(T) na čarách svaru v posuzovaných stavech.
- Součinitel beta_w patří ke třídě oceli, takže se řídí mezí kluzu při 20 °C.

Únava účinného průřezu (pole `fatigue`). Zadejte jedno z obou:
- `spectrum` [(podíl, cykly)]: rozkmit každého stavu je stav - nula, násobený podíly;
- `pairs` [(case_a, case_b, cycles)], case_b "" = nula: rozkmit je rozdíl napětí v účinném průřezu obou stavů. Argument `pairs`
  příkazu tyto dvojice nahradí.

```
Delta sigma_w = sqrt(sigma_perp^2 + tau_perp^2)          Delta tau_w = |tau_par|          D = D_sigma + D_tau
```

Křivky jsou stejné jako v kalkulátoru [weld](analytic_joints.md#weld): křivky FAT podle EN 1993-1-9 nebo IIW [2]. Kontrola IIW pro
konstantní amplitudu, rov. (4.2), bere jednu dvojici.

Napětí v horkém místě u paty svaru (`fatigue.hot_spot`, jen koutové svary), IIW typ "a" [4, 5]:

```
sigma_hs = 1.67 s(0.4 t) - 0.67 s(1.0 t)      jemné body
sigma_hs = 1.5 s(0.5 t) - 0.5 s(1.5 t)        hrubé body
FAT x (25 / t)^n                              pro t > 25 mm
```

| Veličina | Jak ji FEAB získá |
|---|---|
| pata na B | bod čáry svaru posunutý o rameno z ve směru o (pole `leg`, výchozí sqrt 2 a) |
| pata na A | týž bod posunutý o z ve směru -n; volná plocha A se předpokládá kolmá ke styku (T-spoje a křížové spoje) |
| t | tloušťka plechu u paty: paprsek dílem (na B ve směru n, na A ve směru -o), nebo `t_base`, `t_attached` |
| s | normálové napětí ve směru u od svaru, s = u . sigma . u, v dané vzdálenosti od paty |
| sigma | uzlová napětí jen tohoto dílu, interpolovaná tvarovými funkcemi tet10, 1e-3 t pod povrchem |

| Pole `hot_spot` | Výchozí | Význam |
|---|---|---|
| `detail` | `load_carrying` | FAT 90 (nosný svar); `non_load_carrying`: FAT 100 (nenosný) |
| `fat` | podle `detail` | zadaná hodnota FAT |
| `plates` | `both` | `both` (oba), `base` (B) nebo `attached` (A) |
| `points` | `auto` | `fine`, `coarse`; `auto` = jemné body, když je střední hrana prvku h v bodech <= 0.6 t |
| `thickness_exponent` | 0.3 IIW, 0.2 EN 1993-1-9 | n opravy na tloušťku |

Poškození používá křivku normálového napětí (m = 3) zvolené normy. Se spektrem je to řádek `hot_spot_fatigue`, jinak část paty v
součtu dvojic.

### Proč tato volba
- Těleso svaru potřebuje objem svaru v modelu CAD a jeho jemnou síť. Čára s účinnou tloušťkou nepotřebuje ani jedno.
- Síla přes všechny svary dvojice dílů je přesná (statika dílu A). Pruhy ji dají bez kontaktní analýzy a bez nové sítě: kopie má
  jen diskrétní model.
- Výchozí pruh je rameno z, šířka skutečného koutového svaru na plechu. Užší pruh se zadá ve `width`.
- FEA Studio [3] zjistilo, že sdílené uzly mimo svar nesou zatížení kolem něj: přes svar šlo 11.9 kN místo 20 kN. Proto každý uzel
  styku, který není na spojené stěně, dostane kopii.
- Vnitřní uzlové síly jednoho dílu jsou přesné ([recovery](kernel.md#recovery), stejné pravidlo jako K). Nepotřebují napětí v
  uzlech.
- Síla f_o v rovině styku při tahu T-spoje je vzájemné působení pruhu a pásnice. Zůstane s otevřeným kořenem i s nu = 0 (viz
  Ověření).
- Strukturní napětí podle IIW je standardní metoda pro patu koutového svaru ve skořepinovém nebo objemovém modelu [4, 5].
  Potřebuje jen povrchová napětí plechu. FEA Studio [3] používá stejné body a váhy.
- Napětí v horkém místě bere uzlová napětí jednoho dílu. Průměr přes styk by míchal napětí obou plechů.

Omezení (klíč `limitation` výsledku):
- Pruh není těleso svaru. Tuhost profilu svaru není v modelu a pruh leží uvnitř styku; skutečný koutový svar je vedle něj.
- V lineární analýze otevřený kořen nepřenáší tlak. Při tlaku je to pro svar na bezpečné straně.
- **Napětí v horkém místě má jen vliv připojeného dílu, ne vyztužení profilem svaru. Může být nižší než s modelovaným svarem
  (nebezpečná strana).** Kritickou patu ověřte modelem s tělesem svaru.

### Vnitřní postup
Moduly `feab_plugins/weld.py` (prvek) a `feab/post/weld_assessment.py` (pravidlo pruhu a posouzení).

1. Kopie uzlů vzniknou před všemi ostatními prvky modelu, pro svary analýzy a všech analýz, ze kterých bere výsledky. Propojené
   analýzy tak mají stejné uzly.
2. `info["open_root"]` dává pro každou dvojici dílů plochu styku, spojenou plochu, šířky pruhů a počet kopií. Zobrazení a sondy
   převedou každou kopii zpět na původní uzel. Uzlové hodnoty nerozdělené sítě (teploty tepelné analýzy bez svarů) se přenesou na
   rozdělenou síť.
3. Kontrola čáry při každém řešení: 10 bodů na každém rozpětí čáry musí být do `tolerance` od uzlu okraje styku.
4. `edges`: společné uzly obou výběrů se spojí do otevřené nebo uzavřené lomené čáry.
5. Posouzení: n je plochou vážená normála uzlů úseku. o jde od jejich váženého těžiště k čáře.
6. Výstup pro každý svar: `root` (open nebo bonded), `strip_width_mm`, pevnosti a únosnosti. Pro každý stav má tabulku úseků,
   rozhodující úsek, sílu svaru a její podíl na síle styku. `fatigue_pairs` a `hot_spot` dávají rozkmity, FAT a D. Využití svaru
   je největší ze stavů a z dvojic.
7. Kontakt kořene: výsledky mají kontaktní pole (tlak, rozevření, prokluz, stav) v kopiích uzlů. `info["contacts"]` má sílu páru,
   `info["weld_root_contact"]` jeho díly a svary.
8. Čára kořene patří oběma stěnám páru. Kontaktní síla se tam v modelu vyruší, CalculiX ji ale započítá do síly páru CF. CF je
   proto o něco větší než síla přes otevřený kořen (1.7 % na hrubé síti ověření).

### Kontroly
FEAB odmítne:
- tentýž díl dvakrát, žádnou čáru a žádnou hranu, a <= 0, čáru s méně než dvěma body;
- neznámý díl, díly bez společné plochy, `edges`, které dají rozvětvenou hranu nebo více než jeden kus;
- čáru, která neleží na okraji styku (například nad ním na stojině, nebo přes jeho vnitřek);
- čáru koutového svaru s buňkou na obou stranách čáry, čáru bez uzlu buňky, pruhy bez stěny styku;
- svary jedné dvojice dílů s díly v opačném pořadí nebo s různým `open_root`;
- svar a `contact` na stejné dvojici dílů;
- žádnou pevnost (žádné `fu` / `fy` a žádné Rm / Re), neznámý přídavný materiál;
- nastavení únavy bez spektra a bez dvojic; konstantní amplitudu IIW s více než jednou dvojicí;
- dvojici s neznámým stavem, bez case_a nebo s počtem cyklů <= 0;
- v `assess_welds`: analýzu, která není statická, neznámý stav, stavy s různými teplotními poli, když materiál závisí na teplotě.

Vlastní kontroly pro každý svar a stav:

| Kontrola | Tolerance |
|---|---|
| Součet sil úseků = síla buněk svaru | 1e-9 x měřítko |
| Síla svaru = síla přes celý styk (jeden svar na dvojici a bez `width` nebo s otevřeným kořenem) | 1e-9 |
| Rovnováha dílu A: síla styku + vnější zatížení a reakce v jeho ostatních uzlech = 0 (ne, když se A dotýká jiných dílů) | 1e-6 x měřítko |

Varování:
- koutový svar s a < 3 mm (4.5.2); spoj s jedinou čarou koutového svaru (4.12);
- základní materiál, který není ocel: řádky jsou informativní;
- tupý svar, jehož a x délka je více než 1.1 x jeho plocha styku: a je příliš velké a napětí příliš nízká;
- spojený kořen: pruh (`width`) s méně než 99 % síly styku, takže napětí svaru jsou příliš nízká;
- neposoudí se: dvojice se stavem mimo `cases` a dvojice příkazu pro svar bez nastavení únavy;
- horké místo se neposoudí: tupý svar, žádná tloušťka (paprsek neopustí díl), referenční bod mimo díl.

### Ověření
`tests/test_fe_weld.py` (případ W1 FEA Studia [3]): T-spoj, pásnice 40 x 100 x 10, stojina 10 x 100 x 30, S235, spodek vetknutý.
Oba koutové svary mají a = 5 a L = 100. Pruhy (rameno 7.07 mm) pokryjí stojinu 10 mm, takže oba kořeny dávají stejná čísla.

| Případ | Odchylka |
|---|---|
| F = 10 kN podél svaru: oba svary nesou F; střední tau_par = F / (2 a L) = 10 MPa | 1e-9 |
| F = 20 kN napříč: napětí v účinném průřezu proti `welds.throat` a ručnímu vzorci sigma_perp = tau_perp = f / (sqrt 2 a) | 1e-14 |
| Totéž: (sigma_perp + tau_perp) / 2 = f_n / (sqrt 2 a) | 1e-9 |
| Součet obou svarů = síla styku; = -F | 1e-9; 1e-7 |
| Rovnováha dílu A | pod 2e-10 N |
| `edges` proti stejné čáře v `lines` | 1e-9 |
| Řádky únavy proti `welds.damage` | 1e-12 |

- Každý svar nese asi polovinu z 10 kN: 4992 a 5008 N, protože síť není zrcadlově souměrná.
- Při 20 kN: f_n = 100.4 a 99.6 N/mm, f_o = 15.4 N/mm, rozhodující využití 0.097 (směrová metoda).
- Spojený kořen: pruh 3 mm nese 44 % síly styku a dá varování.

`tests/test_revision_model.py`, tupý svar v konzole 40 x 10 ze dvou dílů: M = 125 N m ve svaru dá 187.5 MPa. Tah 60 kN dá 150 MPa
(obojí s mezí 5 %).

`tests/test_fe_weld_root.py`, otevřený kořen: pásnice 60 x 100 x 10, stojina 20 x 100 x 30, prvek 2.5 x 10 x 5 mm. Koutové svary a
= 3 (rameno 4.24 mm) jsou v x = 20 a x = 40.

| Liniové síly, N/mm | Otevřený kořen | Spojený kořen |
|---|---|---|
| Smyk 10 kN podél svarů: f_l na koncích | 21.5 | 18.9 |
| Tah 20 kN: f_n | 100.0 | 100.1 |
| Tah 20 kN: f_o; s nu = 0 | 16.0; 13.6 | 11.2; 8.9 |
| Příčná síla 5 kN: f_n (pruhy mají větší rameno) | 94.1 | 101.7 |

- Při smyku se oba průběhy f_l liší nejvýš o 3.3 N/mm (mez 3.5) při špičce 62 N/mm.
- Spojená plocha 1000 z 2000 mm^2 (dva pruhy 5 mm). Zkopíruje se 147 uzlů, všechny v otevřeném středu (25 < x < 35).
- Síly prvků stojiny v kopiích jsou pod 1e-9 F: zatížení jde jen přes pruhy. Se spojeným kořenem jde 41 % tahu přes střední
  polovinu styku.
- Oba kořeny: svary nesou smyk a střední tau_par = F / (2 a L) na 1e-9 a tah na 1e-6. Vlastní kontroly projdou.
- `open_root` false dá posuvy modelu bez svarů, bit po bitu.
- Žádný mechanismus: není žádný tvar tuhého tělesa a vlastní frekvence jsou o 0.9 ... 7 % nižší než se spojeným kořenem. Celková
  hmotnost je stejná na 1e-12.
- Rozdělený model v CalculiXu: posuvy 2.3e-7, von Mises 1.0e-5, reakce 1.1e-8.
- Export do Nastranu zapíše každou kopii jako vlastní GRID. Srovnání musí párovat podle čísla GRID, protože souřadnice jsou
  shodné.
- Připojená analýza `fatigue` dostane stejnou rozdělenou síť. Tupý svar bez `width` nezkopíruje žádný uzel.

`tests/test_fe_weld_root_contact.py`, kontakt kořene v `nonlinear_static`: pásnice 60 x 20 x 10, stojina 20 x 20 x 30, prvek 5 x
10 x 5 mm. Jeden koutový svar a = 3 je v x = 20 (spojeno x 20 ... 25, otevřeno x 25 ... 40). Vršek stojiny je tlačený a tažený
silou 20 kN.

| Případ | Bez kontaktu kořene | S kontaktem kořene |
|---|---|---|
| Tlak: průnik kopií uzlů | 0.210 mm | 5.6e-5 mm = p / K (p max 85 MPa, K = 2.1e6 MPa/mm) |
| Tlak: největší posuv | 0.346 mm | 0.009 mm |
| Tah: posuvy | reference | stejné (rozdíl 0); kontaktní tlak a síla páru 0 |

- Tlak: 13 847 N v kopiích + 6153 N přes pruh = 20 kN na 1e-5. Síla páru CF = 14 082 N je o 1.7 % větší než síla v kopiích
  (společná čára kořene). Tečná síla je 0.09 N.
- Pár má 12 stěn slave a 12 stěn master. Analýza `static` žádný pár nedostane.
- `nonlinear_dynamic` zapisuje stejný pár. Tlak jako náběh za 0.4 ms s výdrží 0.1 ms skončí na statické síle páru (2 %),
  zůstane jen penaltový přesah.

`tests/test_weld_hot_spot.py`:

| Případ | Odchylka |
|---|---|
| T-spoj, poškození dvojice proti `welds.damage` z ručních rozdílů | 1e-12 |
| Dvojice Tension - nula, 1e6 cyklů = řádek spektra stavu | 1e-12 |
| Lineární pole sigma_xx = 30 + 2 x (kvádr 60 x 20 x 10): sigma_hs pro jemné i hrubé body; sigma_zz se neuplatní | 1e-12 |
| Oprava na tloušťku (25 / t)^n | 1e-15 |
| Deska s nástavcem (níže): poškození proti `welds.damage`, IIW, FAT 100 | 1e-12 |

- Deska 200 x 40 x 10, S355, osová síla 20 kN (jmenovité napětí 50 MPa), vetknutý konec. Příčný nástavec 10 x 40 x 30 má dva
  koutové svary a = 5. Pata je v x = 95 - 5 sqrt 2; paprsek dá t = 10 pro desku i pro nástavec.
- Změřeno sigma_hs / sigma_nom = 0.995 ... 1.003; s poloviční velikostí prvku a s nástavcem délky 40 mm 0.994 ... 1.006. Věrohodný
  rozsah je 0.98 ... 1.3. Hodnota je nízká, protože zatížení je osové a profil svaru není v modelu.
- Zadané t = 40 mm dá FAT 90 (25 / 40)^0.3 a body v 0.4 t a 1.0 t. Dvojice příkazu nahradí dvojice svaru.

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
   oddíl 3.3.3 (strukturní napětí v horkém místě, povrchová extrapolace typu "a": 0.4 t / 1.0 t s 1.67 / -0.67, hrubá
   síť 0.5 t / 1.5 t s 1.5 / -0.5), tabulka {3.3}-1 (FAT 90 nosné, FAT 100 nenosné koutové svary), oddíl 3.5 (oprava
   na tloušťku, n = 0.3 pro patu příčných koutových svarů). Přesná čísla oddílů a tabulek nejsou ověřena podle textu.
5. Niemi E., Fricke W., Maddox S. J.: Fatigue Analysis of Welded Components - Designer's Guide to the Structural
   Hot-Spot Stress Approach. IIW / Woodhead 2006; 2. vydání: Structural Hot-Spot Stress Approach to Fatigue Analysis
   of Welded Components, Springer 2018. (neověřeno)
6. EN 1993-1-9:2005, příloha B (kategorie horkého místa 100 a 90) a tabulka 8.5 (redukce na tloušťku (25 / t)^0.2).
   (neověřeno)
