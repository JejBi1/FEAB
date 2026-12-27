# 3. Typické úlohy

[Obsah průvodce](../README.md) · Předchozí: [2. První výpočet](02_first_analysis.md) · Další: [4. Kalkulačky a materiály](04_calculators_materials.md)

Každá úloha začíná jako [první výpočet](02_first_analysis.md): geometrie, materiál, výběry. Tady je jen to, co je jiné.
Slova psaná `takto` jsou názvy v příkazech a v souboru projektu. Okno ukazuje běžné názvy a tyto uvádí v bublině
([Formuláře](09_window.md#formuláře)).

## Kterou analýzu zvolit

Vyberete ji v poli **Typ** ve formuláři **Analýza**. Nastavení změníte po kliknutí na analýzu ve stromu.

| Chci zjistit | Typ v okně | Kód | Oddíl |
|---|---|---|---|
| napětí a průhyb při stálém zatížení | Statika | `static` | [kapitola 2](02_first_analysis.md) |
| teploty, ustálené nebo v čase | Vedení tepla, Přechodné vedení tepla | `heat`, `transient_heat` | [Teplotní napětí](#teplotní-napětí-teplo--statika) |
| vlastní frekvence a tvary | Vlastní kmitání | `modal` | [Modální analýza](#modální-analýza) |
| zda je model v pořádku: hmotnost, volné pohyby, energie, 1 g | Kontrola modelu | `model_check` | [teorie](../../methods/cs/analyses_dynamics.md#model_check) |
| odezvu na sinus | Harmonická odezva | `harmonic` | [Odezvy](#odezvy-harmonická-náhodné-kmitání-ráz) |
| odezvu na náhodné kmitání | Náhodné kmitání | `random_vibration` | [Odezvy](#odezvy-harmonická-náhodné-kmitání-ráz) |
| odezvu na rázové spektrum | Spektrum odezvy | `response_spectrum` | [Odezvy](#odezvy-harmonická-náhodné-kmitání-ráz) |
| pohyb v čase: impuls, náraz, pád | Přechodová, Explicitní nebo Nelineární dynamika | `transient`, `explicit_dynamics`, `nonlinear_dynamic` | [Dynamika v čase](#dynamika-v-čase) |
| zatížení, při kterém díl vybočí | Vzpěr | `buckling` | [Vzpěr](#vzpěr-ztráta-stability) |
| plasticitu, kontakt, šrouby s předpětím | Nelineární statika | `nonlinear_static` | [Nelineární statika](#nelineární-statika-plasticita-kontakt-šrouby-s-předpětím-calculix) |
| pružný mezní bod, prolomení | Délka oblouku (velké deformace) | `arc_length` | [Nelineární statika](#nelineární-statika-plasticita-kontakt-šrouby-s-předpětím-calculix) |
| životnost při opakovaném zatížení | Únava | `fatigue` | [Únava](#únava) |
| tenké plechové konstrukce | Statika skořepin, Vlastní kmitání skořepin | `shell_static`, `shell_modal` | [Skořepiny](#skořepiny) |
| rámy a příhradové konstrukce bez sítě | Statika, Vlastní kmitání a Vzpěr rámu | `frame_static`, `frame_modal`, `frame_buckling` | [Pruty a rámy](#pruty-a-rámy) |
| řez nebo rotační díl | 2D statika, 2D vlastní kmitání | `twod_static`, `twod_modal` | [2D řezy](#2d-řezy-a-osová-symetrie) |
| kde nechat materiál | Topologická optimalizace | `topology` | [Topologická optimalizace](#topologická-optimalizace) |

Posudky pracují s vyřešenou analýzou: [svary a šrouby](#svary-a-šrouby-posudky), [trhliny](#trhliny-crack_assessment).
Teorie každého typu je v [docs/methods](../../methods/README.md).

## Model a analýzy ve schématu

![Karty modelu a analýz ve schématu](../images/cs/window_schematic.png)

Ve fázi **Schéma analýzy** má karta **Model** vlevo geometrii, materiály a jeden řádek pro každou síť.

1. Připravte model. Klik na **Geometrie**, **Materiály** nebo na síť otevře její nastavení. Když geometrie nebo materiál
   chybí, klik nabídne import STEP nebo nový materiál.
2. Pravé tlačítko na řádku sítě > **Přidat analýzu na síť ...**. Čárkovaná čára spojuje každou analýzu s její sítí.
3. Síť analýzy změníte přetažením řádku sítě na kartu analýzy (nebo pravým tlačítkem na kartě > **Použít síť**).

V nabídce karty jsou i **Přidat síť...** a **Síťovat vše**.

## Propojení analýz

Některé analýzy berou výsledek jiné analýzy. Propojení uděláte ve fázi **Schéma analýzy**:

1. Přetáhněte kartu zdrojové analýzy na kartu cílové analýzy, nebo
2. pravé tlačítko na cílové kartě > **Propojit z** > zdroj (role).

| Role | Zdroj | Cíl |
|---|---|---|
| `base_state` (předpětí) | `static` | `modal`, `buckling`, odezvy |
| `basis` (modální báze) | `modal` nebo `shell_modal` | `harmonic`, `random_vibration`, `response_spectrum`; nepovinně `model_check` |
| `source` (zdroj) | `static` nebo `random_vibration` | `fatigue` |
| `imperfection` (imperfekce) | `buckling` nebo `modal` | `nonlinear_static` |

Řešení cílové analýzy vyřeší nejdřív zdroje, které nejsou aktuální. Teplota z analýzy `heat` se ve schématu
nepropojuje: je to zatížení `temperature_field` (viz níže).

## Teplotní napětí (teplo → statika)

![Propojení tepelné a statické analýzy](../images/cs/sketch_thermal_coupling.png)

1. Analýza `heat` (ustálené) nebo `transient_heat` (v čase; povinné `end_time` a `dt`, dále `theta`, `frames`,
   `initial_temperature`).
2. Okrajové podmínky tepla (ve skupině Podpory): `temperature`, `convection` (`h` ve W/(m² K), `ambient`), `radiation`.
   Zatížení: `heat_flux`, `heat_flow`, `heat_generation`.
3. Materiál potřebuje `k` (a pro `transient_heat` `rho` a `cp`).
4. Analýza `static` se stejnými díly. Zatížení `temperature_field`: `source` = tepelná analýza, `time` (u přechodové;
   prázdné = konec), `T_ref` = teplota bez teplotní deformace (20 °C).
5. Podpory statiky. Materiál potřebuje `alpha`.
6. Řešte statiku. Tepelná analýza se vyřeší sama.

Rovnoměrný ohřev bez tepelné analýzy: zatížení `uniform_temperature` (`T`, `T_ref`, `parts`).

**Slunce a infračervené sálání (dvě pásma)**

- Sluneční světlo: zatížení `solar_load` (`selections`, `absorptivity`, `direction` = směr letu světla, `flux`), se stíny
  a volitelnými odrazy `reflections`.
- Infračervené pásmo: podpory `radiation` nebo `cavity_radiation` s vlastní `emissivity`.
- Horký a studený případ: dva zatěžovací stavy nebo dvě analýzy.

**Družice na oběžné dráze** (volitelný modul `feab-space`)

- Zatížení `orbit_load` dá slunce se zatměním, albedo a infračervené záření planety na vnější plochy (`selections`,
  `absorptivity`, `emissivity`, tabulka `points` v osách modelu, `period`).
- `transient_heat` dráhu sleduje, `heat` bere průměr za oběh.
- Přidejte podporu `radiation` s okolím -270 °C.
- Tabulku lze načíst z reportu GMATu: **Nástroje > Nastavení modelu > Importovat dráhu z GMATu**.

**Teplotně závislý materiál**

- V dialogu materiálu vyplňte **Teplotní závislost** > **Teplotní tabulka**: řádky T a libovolné z E, nu, alpha, k, cp, Re,
  Rm. Mezi řádky jsou hodnoty lineární, za koncem konstantní.
- Kde typ analýzy tabulku nepoužívá, kontrola nastavení a výsledek varují (`temperature_table`). Pokrytí po typech:
  [kernel.md](../../methods/cs/kernel.md#temperature_dependent_material).

Ukázka: **Ohřívaná deska** na úvodní stránce.

Typické chyby:

- V materiálu chybí `alpha` → chyba `material_property`.
- Teplo nemá kudy odejít → chyba `no_support`. Tepelná úloha potřebuje teplotu, konvekci nebo sálání.
- Statika je podepřená víc, než je potřeba: vazba vyvolá napětí, která tam nejsou. Podepřete díl staticky určitě.

## Modální analýza

1. Analýza `modal`, nastavení `modes` (výchozí 10). Materiál musí mít hustotu.
2. Podpory podle skutečného uchycení. Bez podpor = volné těleso: prvních 6 tvarů je tuhých (0 Hz), kontrola to hlásí jako
   poznámku `free_free`.
3. Výsledky: tabulka **Tvary** (frekvence, efektivní hmotnost po osách, kumulativní součet), animace tvaru.
4. Předpjatá konstrukce: propojte `static` jako `base_state`, nastavení `base_case` = zatěžovací stav.

Kontrola: kumulativní efektivní hmotnost v buzeném směru by měla dosáhnout aspoň 90 %. Jinak zvyšte `modes`.

## Odezvy: harmonická, náhodné kmitání, ráz

Všechny tři potřebují modální bázi: propojte `modal` jako `basis`. Podpory berou z modální analýzy.

| Typ | Buzení (zatížení) | Hlavní nastavení |
|---|---|---|
| `harmonic` | `sine_base` (`direction`, `g` nebo `table` [Hz, g]) nebo síly | `f_min`, `f_max` (povinné), `points`, `damping` (0,01), `method` `modal` / `direct` |
| `random_vibration` | `random_base` (`direction`, `psd` [Hz, g²/Hz]) | `damping`, `f_min`, `f_max`, `points` |
| `response_spectrum` | `shock_base` (`direction`, `srs` [Hz, g]) | `combination` `srss` / `cqc`, `damping` (0,05) |

Tabulky se interpolují log-log. **Sonda** (fáze Nastavení > **Sonda**) dá odezvu v bodě nebo průměr přes výběr:
přenos (harmonická), PSD odezvy s RMS a 3-sigma (náhodné), špičky (ráz). Křivky jsou v **Grafy**.
Sondu mají jen analýzy, které ji zapisují (harmonická odezva, náhodné kmitání, rázové spektrum a děje v čase); ve statice čtěte hodnoty tlačítkem **Sonda** nad pohledem.
Vyhodnocení sinusu (rezonance, Q, rezerva k limitu): fáze Výsledky > **Sinus**.

Typická chyba: báze s málo tvary. Analýza varuje, když báze nese méně než 90 % hmoty v buzeném směru.

## Vzpěr (ztráta stability)

1. `static` s tlakovým zatížením.
2. Analýza `buckling`, propojte `static` jako `base_state`, nastavení `base_case` (který stav), `modes` (4).
3. Výsledek: součinitele zatížení (kritické násobky zatížení) v tabulce **Tvary** a tvary vybočení.

Součinitel 3 znamená ztrátu stability při trojnásobku zatížení. Lineární vzpěr nezná imperfekce ani plasticitu: pro
štíhlé tenkostěnné díly použijte `nonlinear_static` s imperfekcí (propojení `imperfection`, nastavení
`imperfection_mode`, `imperfection_amplitude`). Bez tlaku analýza skončí chybou „no compression“.

## Nelineární statika: plasticita, kontakt, šrouby s předpětím (CalculiX)

Analýza `nonlinear_static` (potřebuje CalculiX).

- **Plasticita**: materiál s `Re` a `plastic_Et` (bilineární) nebo tabulkou `plastic_curve`; nastavení `plasticity` = 1.
  Výsledky U, S, PEEQ (plastická deformace).
- **Velké deformace**: `nlgeom` = 1.
- **Posloupnost kroků**: `sequence` = `Stav*součinitel, ...` (například zatížení, odlehčení, znovu zatížení).
- **Kontakt**: fáze **Sestava** > **Spoj** > `contact`: `slave` a `master` (výběry ploch; slave = jemnější síť) nebo
  `parts`, tření `mu`, přesah `interference` (> 0 nalisování, < 0 vůle). Výsledky: kontaktní tlak, otevření, skluz.
- **Podpora jen v tlaku**: `compression_only_support` (podložka, která netáhne).
- **Šroub s předpětím**: **Spoj** > `bolt`: `head` a `nut` (výběry dosedacích ploch), `d`, `bolt_class` (8.8 ...),
  `preload` = F_V v N. Analýza přidá stav předpětí (`preload_case`, výchozí `Bolt preload`).
- Řízení přírůstků: `initial_increment`, `min_increment`, `max_increment`, `max_increments`.

Výsledky: tabulka **Zatěžovací dráha** (součinitel zatížení, největší |u|, konvergence), přehrání stavů, rovnováha RF
proti zatížení.

Typické chyby:

- Materiál bez `Re` zůstane pružný (varování `material_property`).
- Příliš velký první přírůstek nekonverguje. Zmenšete `initial_increment`.
- Kontakt bez podpory v tečném směru je mechanismus, dokud nedosedne. Přidejte malé tření nebo podporu
  v tomto směru (ne `elastic_support`: nelineární analýzy ji odmítnou).

CalculiX nemá metodu délky oblouku. Pružný mezní bod počítá typ `arc_length` (ukázka **Mezní bod** na úvodní stránce).

## Svary a šrouby (posudky)

![Náčrt šroubového spoje s předpětím a koutového svaru](../images/cs/sketch_bolt_weld.png)

**Šrouby** (statika `static` se spojem `bolt`):

1. Fáze **Sestava** > **Spoj** > `bolt` (viz výše), řešte `static`.
2. Fáze **Výsledky** > **Šrouby** = posouzení podle VDI 2230 (závit, třída, předpětí z modelu, síly ze sítě).
3. Rezervy podle ECSS-E-HB-32-23 (modul `feab-space`): **Nástroje > Posudky > Rezervy šroubů (ECSS)** (rozevření, kluz, mez
   kluzu, pevnost).

**Svary** (statika se spojem `weld`):

1. Dva díly, které se dotýkají společnou plochou.
2. **Spoj** > `weld`: `parts` = (připojený díl A, základní díl B), `a` = účinná výška (u tupého svaru tloušťka),
   `lines` (lomená čára [[x, y, z], ...]) nebo `edges` (společná hrana dvou výběrů ploch), `type` `fillet` / tupý.
3. Řešte `static`, pak **Výsledky** > **Svary** (EN 1993-1-8 směrová metoda, volitelně únava EN 1993-1-9 / IIW a strukturní
   napětí hot-spot IIW).

Kořen svaru je ve výchozím stavu otevřený (`open_root`): díly jsou spojené jen v pásu podél svaru.
Analytická kontrola bez MKP: kalkulačky **Šroubový spoj**, **Skupina šroubů**, **Svary** ([kapitola 4](04_calculators_materials.md)).

## Únava

Typ analýzy `fatigue` a zatížení `load_history` přináší volitelný modul `feab-fatigue`.

1. `static` se zatěžovacími stavy (například jednotkové síly).
2. Analýza `fatigue`, propojte `static` jako `source`.
3. Zatížení `load_history` = kanál na každý stav statiky: `load_case`, `shape` `table` (body (čas, součinitel)) nebo `sine`
   (`amplitude`, `mean`, `cycles`). Kanály se sčítají.
4. Materiál: Wöhlerova křivka `fatigue_SD`, `fatigue_ND`, `fatigue_k` (skupina **Únava – Wöhlerova křivka**); u ocelí bez ní
   FEAB použije ODHAD z Rm.
5. Nastavení: `blocks` (požadovaný počet bloků), `equivalent` (`signed_von_mises`, `max_principal`, `critical_plane`),
   `mean_stress` (`goodman`, `gerber`, `none`), `life_model` (`stress_life`, `strain_life`).
6. Výsledky v uzlech: poškození, život v blocích, bezpečnost na napětí.

Spektrální únava: zdroj `random_vibration`, nastavení `exposure_s` (doba působení), metoda `dirlik`.
Ukázka: **Únava konzoly**.

Typická chyba: únava ze singulární špičky (vetknutí, ostrý roh). Posuzujte místa mimo singularity
([kapitola 5](05_checking_results.md#singularity)).

## Trhliny (`crack_assessment`)

Posouzení trhliny ve stylu BS 7910 Option 1 FAD a růst podle Parise (volitelný modul `feab-fracture`). Na vyřešené `static`, síť tet10.

1. Fáze **Výsledky** > **Trhlina** (dialog **Posouzení trhliny (BS 7910 FAD, Paris)**).
2. `start` = bod na povrchu, kde trhlina začíná, `end` = bod na protějším povrchu (čára klasifikace napětí přes stěnu).
3. `K_mat` = lomová houževnatost v MPa√m, `a` = hloubka, `c` = poloviční délka (mm).
4. `geometry` (`plate`, `cylinder`, `bar`, `hole`) a `crack` (`surface`, `embedded`, `corner`, `through`, `edge`,
   `circumferential`). U válce `Ri`, `location`, `orientation`.
5. Růst: `C`, `m`, `dK_th`, `cycles_per_block`, `design_blocks`, rozkmit z `case` a `case_min` nebo `range_factor`.
6. **Spustit**. Výsledek: K_r, L_r, součinitel zatížení k čáře FAD, kritická velikost, růst v a a c.

Re a Rm se berou z materiálu dílu, když je nezadáte. Řešení mají meze platnosti; výsledek je uvádí.

## Skořepiny

1. STEP s plošnými díly (plochy bez tělesa).
2. Strom **Díly** > díl > `shell_thickness` (tloušťka v mm; 0 = není skořepina), `shell_offset` (0 střed, 0,5 horní, -0,5 dolní). **Použít**.
3. Analýza `shell_static` nebo `shell_modal`. Nastavení `solver`: `feab` (výchozí, vlastní prvek) nebo `calculix` (S6).
4. Podpory `shell_support` (`type` `fixed`, `pinned`, `symmetry`, `roller`), zatížení `shell_pressure` (kladný proti normále
   plochy), `shell_force`, `shell_moment`, `shell_acceleration`.
5. Vrstvené (kompozitní) desky: **Nástroje > Nastavení modelu > Skladba skořepiny (PCOMP)...**; kritérium porušení
   `failure_criterion` (`tsai_wu`, `tsai_hill`, `max_stress`).

**Teploty a kmitání skořepin**

6. Teplo: `heat` a `transient_heat` berou stejné plošné díly (materiál `k`). `convection` a `radiation` mají `side`:
   `top` (strana normály), `bottom`, nebo `both` (obě). Panel ve vesmíru obvykle potřebuje `both`.
7. Teplotní napětí: v `shell_static` přidejte zatížení `temperature_field` (`source` = tepelná analýza).
8. Kmitání: vyřešte `shell_modal`, přidejte `harmonic`, `random_vibration` nebo `response_spectrum` a propojte je s `shell_modal`
   (role `basis`). Napětí von Mises je větší z obou povrchů. Sonda ukazuje napětí horního povrchu.

Skořepiny s tělesy v jednom modelu: plošné díly vedle těles, spojení sdílenými uzly. Pruty se připojí nastavením `beams` = 1.

Typické chyby: tloušťka 0 (díl není skořepina, `shell_thickness` v kontrole); tlak s opačným znaménkem kvůli směru normály.

## Pruty a rámy

Prutový model nepotřebuje geometrii ani síť.

1. **Nástroje > Nastavení modelu > Editor prutů (uzly a pruty)...**: **Uzly**, **Průřezy** (**EN profil** nebo **Tvar**
   s rozměry; **Vybrat...** nebo dvojklik otevře výběr průřezu s náčrtky), **Pruty** (**Začátek**, **Konec**).
   Zakřivený prut: **Přidat oblouk...** (začátek, konec, vzepětí středu, poloměr nebo půlkruh a směr vyklenutí), nebo
   ve sloupci **Oblouk přes x, y, z** bod oblouku mezi konci.
2. Analýza `frame_static` (`frame_modal`, `frame_buckling`).
3. Podpory `frame_support` (`node`, `fixed` = držené složky ux uy uz rx ry rz, `springs`), zatížení `node_load`,
   `member_load` (`q`, `axes` `global` / `local`), `member_temperature`, `frame_acceleration`.
4. Výsledky: průběhy N, V, T, M a posuvy.
5. Posudek prutů EN 1993-1-1: fáze **Výsledky** > **Ocel** (= **Nástroje > Posudky > Posouzení prutů (EN 1993-1-1)**).

Ukázka: **Rámová konstrukce**. Typická chyba: rám bez podepření v rotaci = mechanismus; FEAB nahlásí uzel.

## 2D řezy a osová symetrie

1. STEP s rovinnými plochami v rovině x-y. Osová symetrie: x = r ≥ 0, osa y = osa rotace.
2. Analýza `twod_static` nebo `twod_modal`, nastavení `kind` (povinné): `axisymmetric`, `plane_stress`, `plane_strain`;
   `thickness` pro rovinné druhy.
3. Podpory `twod_support` (`type` `fixed`, `symmetry`, `roller`), zatížení `twod_pressure`, `twod_force` (na hrany),
   `twod_acceleration`, `twod_rotation`, `twod_temperature`.
4. Výsledky: posuvy, napětí (osově souměrný: sigma_r, sigma_z, sigma_theta, tau_rz), reakce jako celek přes obvod nebo tloušťku.

Typické chyby: geometrie mimo rovinu x-y; osově souměrný model se zápornou souřadnicí x. Tělesa, skořepiny a 2D se nemíchají.

## Šestistěnná síť hex20

**Kdy**: díly, které jdou síťovat strukturovaně (bloky, vysunutí), tenké stěny v ohybu: méně uzlů a hladší napětí než tet10.

1. Strom **Sítě** > síť > `element` = `hex20`. Každý objem musí být blok se 6 stěnami (šestistěny) nebo 5 stěnami (klíny).
   Jinak síťování objem pojmenuje a skončí chybou.
2. Analýza `static`, `modal`, `nonlinear_static` nebo `nonlinear_dynamic`. Všechny řeší CalculiX.

**Omezení**

- Bez spojů (šrouby, svary, kontakty, pevná spojení), zjemňovacích koulí, velikostí na plochách a otisků. Nikdy smíšeně
  s tet10.
- Síť tet10 potřebují, a samy to hlásí: teplo, odezvy, vzpěr, topologie a ostatní typy vlastního jádra; odhad chyby,
  zjemnění, konvergence, dráhy, řezové síly; posudky trhlin, šroubů a svarů; křížová kontrola.
- Kontrola kvality sítě (poměr Jacobiánů) je jen pro tet10.

## Topologická optimalizace

1. Těleso, podpory a zatížení jako u statiky.
2. Analýza `topology`. Nastavení: `volume_fraction` (podíl ponechaného objemu, 0,4), `penalty` (3), `filter_radius`
   (0 = automaticky), `iterations` (60), `keep_boundary` (1 = prvky u podpor a zatížení zůstanou plné).
3. Výsledek: pole `density [-]`. Tvar uvidíte filtrem: **Filtr hodnot** > **Zobrazit jen od** 0,5.

Výsledek je návrh rozložení materiálu, ne hotový díl. Nový tvar namodelujte v CAD a ověřte statikou.
Typická chyba: hrubá síť dá šachovnici; jemnější síť nebo větší `filter_radius`.

## Dynamika v čase

| Typ | Kód | K čemu | Řešič |
|---|---|---|---|
| Přechodová dynamika | `transient` | pomalé děje, zatížení proměnné v čase | vlastní, implicitní, lineární |
| Explicitní dynamika | `explicit_dynamics` | krátké děje: impuls, ráz, šíření vlny | vlastní, explicitní, lineární |
| Nelineární dynamika | `nonlinear_dynamic` | pád nebo náraz s plasticitou, velkou deformací nebo kontaktem | CalculiX |

1. Materiál musí mít hustotu.
2. Nastavte konec času `end_time` a krok: `dt`, v `nonlinear_dynamic` `time_step`. Explicitní dynamika si `dt` sama
   rozdělí pod svou mez stability.
3. Přidejte zatížení. Bez časové křivky působí zatížení plnou hodnotou od t = 0. S polem **Časová křivka** (`curve`: tabulka,
   náběh, sinus, půlsinus) sleduje křivku.
4. Základnu rozkmitá `base_acceleration_history` (`transient`, `explicit_dynamics`). Rychlost dílu v čase t = 0 zadá
   `initial_velocity` (`nonlinear_dynamic`).
5. Výsledek přehrajete lištou pod pohledem. **Sonda** nakreslí průběh v bodě do **Grafy**.

Zatížení `load_history` sem nepatří: je to kanál analýzy [únavy](#únava).

## Další podpory, zatížení a spoje

| Položka v okně | Kód | Kdy použít |
|---|---|---|
| Předepsaný posuv | `displacement` | Zadaný posuv `ux`, `uy`, `uz` (volitelně v lokálním `csys`). |
| Válcová podpora | `cylindrical_support` | Válcové plochy: drží `radial`, `tangential` nebo `axial` směr podle `csys`. |
| Vzdálená podpora (tuhá) | `remote_support` | Tuhé spojení výběru ploch se vzdáleným bodem `point` a drženými složkami `ux..rz`. |
| Vzdálený posuv ve stavu | `remote_displacement` | Hodnota držených složek `remote_support` (stejný výběr a bod) v krocích jednoho stavu `nonlinear_static`: zdvih 0 → 5,5 mm. |
| Předepsaný posuv ve stavu | `case_displacement` | Hodnota složek držených podporou `displacement` v krocích jednoho stavu `nonlinear_static`. |
| Předepsaný posuv skořepiny | `shell_displacement` | Předepsané posuvy a natočení `ux..rz` na skořepinách. |
| Pružná podpora (plošné pružiny) | `elastic_support` | Pružiny pod plochou (`k_normal`, `k_tangential` v N/mm³): základ, pryžová podložka, sousední konstrukce. |
| Vzdálená síla a moment | `remote_force` | Síla `F` a moment `M` ve vzdáleném bodě `point`, přenesené na výběr ploch. |
| Rotace (odstředivá síla) | `rotation` | Odstředivé zatížení dílů, které se otáčejí kolem osy (`speed` v ot/min, `axis`, `axis_point`). |
| Hydrostatický tlak | `hydrostatic_pressure` | Tlak kapaliny rostoucí s hloubkou (`fluid_density`, `surface_point`, `gravity`). |
| Zatížení ložiska | `bearing_load` | Radiální síla `F` rozložená kosinově po polovině válcové plochy díry. |
| Plošná (nekonstrukční) hmota | `surface_mass` | Přídavná hmotnost na ploše (`per_area` nebo `mass`) pro modální a dynamické úlohy. |
| Bodová hmota | `point_mass` | Soustředěná hmotnost `m` a moment setrvačnosti v bodě spojeném s výběrem ploch. |
| Časový průběh zrychlení základny | `base_acceleration_history` | Buzení základny v čase (`direction`, `table` [s, g]) pro `transient` a `explicit_dynamics`. |
| Počáteční rychlost | `initial_velocity` | Rychlost `v` dílů nebo výběru v čase t = 0, jen pro `nonlinear_dynamic`. |
| Teplota jako funkce polohy | `temperature_expression` | Prostorově proměnná teplota zadaná vzorcem `expression` (např. `20 + 0.5*z`). |
| Tepelná vodivost kontaktu | `contact_conductance` | Přenos tepla přes styčnou plochu `slave`–`master` se součinitelem `h`. |
| Sálání mezi plochami (dutina) | `cavity_radiation` | Vzájemné sálání ploch v uzavřené nebo otevřené dutině (`selections`, `emissivity`). |
| Sluneční záření (sluneční pásmo) | `solar_load` | Pohlcené sluneční světlo se stíny a odrazy (`selections`, `absorptivity`, `direction`, `flux`). |
| Ohřev na oběžné dráze | `orbit_load` | Slunce se zatměním, albedo a infračervené záření planety (`selections`, `absorptivity`, `emissivity`, `points`, `period`). |
| Pevné spojení nenavazujících sítí | `tied` | Pevné svázání ploch dvou dílů s rozdílnou sítí (`slave`, `master`, `tolerance`). |
| Cyklická symetrie | `cyclic_symmetry` | Výpočet jen jedné výseče rotačně periodického modelu (`low`, `high`, `sectors`). |
| Okraj submodelu | `submodel_boundary` | Přenos posuvů z globální analýzy (`source`, `case`) na řezné plochy detailního submodelu. |
