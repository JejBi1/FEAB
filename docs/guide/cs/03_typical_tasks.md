# 3. Typické úlohy

[Obsah průvodce](../README.md) · Předchozí: [2. První výpočet](02_first_analysis.md) · Další: [4. Kalkulačky a materiály](04_calculators_materials.md)

Každá úloha začíná jako [první výpočet](02_first_analysis.md): geometrie, materiál, výběry. Tady je jen to, co je jiné.
Typ analýzy volíte polem `type` ve formuláři **Analýza**. Nastavení analýzy změníte kliknutím na analýzu ve stromu
(panel **Vlastnosti**, **Použít**). Teorie každého typu je v [docs/methods](../../methods/README.md).

## Model a analýzy ve schématu

![Karty modelu a analýz ve schématu](../images/cs/window_schematic.png)

Ve fázi **Schéma analýzy** je vlevo karta **Model**: geometrie, materiály a jeden řádek pro každou síť. Připravte nejdřív
model: klik na **Geometrie** ukáže model bez výsledků a otevře nastavení geometrie, na **Materiály** otevře první materiál
(ostatní jsou vedle ve stromu), na síť její nastavení. Když geometrie nebo materiál chybí, klik nabídne import STEP nebo
přidání materiálu. Akce jsou i v kontextové nabídce karty (**Přidat síť...**, **Síťovat vše**). Analýzu pak připojíte
k síti: pravé tlačítko na řádku sítě > **Přidat analýzu na síť ...**. Čárkovaná čára vede od sítě ke každé analýze, která
ji používá; přetažením řádku sítě na kartu analýzy (nebo kontextovou nabídkou karty > **Použít síť**) analýze síť změníte.

## Propojení analýz

Některé analýzy berou výsledek jiné analýzy. Propojení uděláte ve fázi **Schéma analýzy**:

1. Přetáhněte kartu zdrojové analýzy na kartu cílové analýzy, nebo
2. pravé tlačítko na cílové kartě > **Propojit z** > zdroj (role).

Role: `base_state` (předpětí z `static` pro `modal`, `buckling`, odezvy), `basis` (modální báze pro `harmonic`,
`random_vibration`, `response_spectrum`, `model_check`), `source` (zdroj únavy), `imperfection` (`nonlinear_static`).
Teplota ze `heat` do `static` se nepropojuje ve schématu: je to zatížení `temperature_field` (viz níže).
Řešení cílové analýzy vyřeší nejdřív zdroje, které nejsou aktuální.

## Teplotní napětí (teplo → statika)

![Propojení tepelné a statické analýzy](../images/cs/sketch_thermal_coupling.png)

1. Analýza `heat` (ustálené) nebo `transient_heat` (v čase; povinné `end_time` a `dt`, dále `theta`, `frames`,
   `initial_temperature`).
2. Okrajové podmínky tepla (ve skupině Podpory): `temperature`, `convection` (`h` ve W/m², `ambient`), `radiation`.
   Zatížení: `heat_flux`, `heat_flow`, `heat_generation`.
3. Materiál potřebuje `k` (a pro `transient_heat` `rho` a `cp`).
4. Analýza `static` se stejnými díly. Zatížení `temperature_field`: `source` = tepelná analýza, `time` (u přechodové;
   prázdné = konec), `T_ref` = teplota bez teplotní deformace (20 °C).
5. Podpory statiky. Materiál potřebuje `alpha`.
6. Řešte statiku. Tepelná analýza se vyřeší sama.

Rovnoměrný ohřev bez tepelné analýzy: zatížení `uniform_temperature` (`T`, `T_ref`, `parts`).

**Slunce a infračervené sálání (dvě pásma)**: zatížení `solar_load` dá pohlcené sluneční světlo (`selections`, `absorptivity`,
`direction` = směr letu světla, `flux`), se stíny a volitelnými odrazy `reflections`. Infračervené pásmo dají podpory
`radiation` nebo `cavity_radiation` s vlastní `emissivity`. Horký a studený případ: dva zatěžovací stavy nebo dvě analýzy.

**Družice na oběžné dráze**: zatížení `orbit_load` dá slunce se zatměním, albedo a infračervené záření planety na vnější plochy
(`selections`, `absorptivity`, `emissivity`, tabulka `points` v osách modelu, `period`). `transient_heat` dráhu sleduje, `heat`
bere průměr za oběh. Přidejte podporu `radiation` s okolím -270 °C. Zatížení i import tabulky z reportu GMATu
(nabídka Tools > Model Setup > Importovat dráhu z GMATu) přináší volitelný modul `feab-space`.

**Teplotně závislý materiál**: v dialogu materiálu skupina **Teplotní závislost** > **Teplotní tabulka**: řádky T a libovolné
z E, nu, alpha, k, cp, Re, Rm. Mezi řádky lineárně, za koncem konstantně. Tam, kde typ analýzy tabulku nevyhodnocuje,
kontrola nastavení a výsledek varují (`temperature_table`). Pokrytí po typech: [kernel.md#temperature_dependent_material](../../methods/cs/kernel.md#temperature_dependent_material).

Ukázka: **Ohřívaná deska** na úvodní stránce.

Typické chyby: chybí `alpha` (chyba `material_property`), chybí odvod tepla (chyba `no_support`: bez teploty, konvekce
nebo sálání je tepelná úloha singulární), statika bez podpor pro volnou roztažnost (podepřete staticky určitě, jinak
dostanete napětí od zbytečného vetknutí).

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
- **Pořadí kroků**: `sequence` = `Stav*součinitel, ...` (například zatížení, odlehčení, znovu zatížení).
- **Kontakt**: fáze **Sestava** > **Spoj** > `contact`: `slave` a `master` (výběry ploch; slave = jemnější síť) nebo
  `parts`, tření `mu`, přesah `interference` (> 0 nalisování, < 0 vůle). Výsledky: kontaktní tlak, otevření, skluz.
- **Podpora jen v tlaku**: `compression_only_support` (podložka, která netáhne).
- **Šroub s předpětím**: **Spoj** > `bolt`: `head` a `nut` (výběry dosedacích ploch), `d`, `bolt_class` (8.8 ...),
  `preload` = F_V v N. Analýza přidá stav předpětí (`preload_case`, výchozí `Bolt preload`).
- Řízení přírůstků: `initial_increment`, `min_increment`, `max_increment`, `max_increments`.

Výsledky: tabulka **Zatěžovací dráha** (součinitel zatížení, největší |u|, konvergence), přehrání stavů, rovnováha RF
proti zatížení.

Typické chyby: materiál bez `Re` zůstane pružný (varování `material_property`); příliš velký první přírůstek nekonverguje
(zmenšete `initial_increment`); kontakt bez podpory v tečném směru = mechanismus, dokud kontakt nesedne (přidejte malé
tření nebo pružnou podporu `elastic_support`). Metoda délky oblouku v CalculiXu není; pružný mezní bod počítá `arc_length`
(ukázka **Mezní bod**).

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
2. Analýza `static`, `modal` (obě se pak řeší v CalculiXu) nebo `nonlinear_static`.

**Omezení**: bez spojů (šrouby, svary, kontakty), bez zjemňovacích koulí, velikostí na plochách a otisků, nikdy smíšeně
s tet10. Na síti hex20 nefungují: vlastní jádro (teplo, odezvy, vzpěr, topologie ...), odhad chyby, zjemnění, konvergence,
cesty, síly v řezu, posudky trhlin, šroubů a svarů a křížová kontrola. Tyto nástroje hlásí, ať použijete síť tet10.
Kontrola kvality sítě (poměr Jacobiánů) je jen pro tet10.

## Topologická optimalizace

1. Těleso, podpory a zatížení jako u statiky.
2. Analýza `topology`. Nastavení: `volume_fraction` (podíl ponechaného objemu, 0,4), `penalty` (3), `filter_radius`
   (0 = automaticky), `iterations` (60), `keep_boundary` (1 = prvky u podpor a zatížení zůstanou plné).
3. Výsledek: pole `density [-]`. Tvar uvidíte filtrem: **Filtr hodnot** > **Zobrazit jen od** 0,5.

Výsledek je návrh rozložení materiálu, ne hotový díl. Nový tvar namodelujte v CAD a ověřte statikou.
Typická chyba: hrubá síť dá šachovnici; jemnější síť nebo větší `filter_radius`.

## Přechodová a nelineární dynamika (`explicit_dynamics`, `nonlinear_dynamic`)

- **`explicit_dynamics`**: explicitní časová integrace pro rychlé děje (ráz, pád, krátký impuls). Vyžaduje hustotu `rho`,
  nastavení `end_time` a časový krok `dt` (nebo automatický kritický krok). Zatížení: `load_history`,
  `base_acceleration_history` nebo `initial_velocity`.
- **`nonlinear_dynamic`**: nelineární dynamická analýza v čase v CalculiXu (velké deformace `nlgeom`, plasticita, kontakt).
  Podporuje počáteční rychlost `initial_velocity` (`v` na `parts` nebo `selection`) a časové průběhy zatížení.

## Další podpory, zatížení a spoje

Přehled pokročilých okrajových podmínek ze skupin **Podpory**, **Zatížení** a **Spoje**:

| Položka v okně | Kód | Kdy použít |
|---|---|---|
| Předepsaný posun | `displacement` | Zadaný nenulový nebo směrový posuv `ux`, `uy`, `uz` (volitelně v lokálním `csys`). |
| Válcová podpora | `cylindrical_support` | Válcové plochy: drží `radial`, `tangential` nebo `axial` směr podle `csys`. |
| Vzdálená podpora (tuhá) | `remote_support` | Tuhé spojení výběru ploch se vzdáleným bodem `point` a drženými složkami `ux..rz`. |
| Vzdálený posuv ve stavu | `remote_displacement` | Hodnota držených složek `remote_support` (stejný výběr a bod) v krocích jednoho stavu `nonlinear_static`: zdvih 0 → 5,5 mm. |
| Předepsaný posun ve stavu | `case_displacement` | Hodnota složek držených podporou `displacement` v krocích jednoho stavu `nonlinear_static`. |
| Předepsaný posun skořepiny | `shell_displacement` | Předepsané posuvy a natočení `ux..rz` na skořepinách. |
| Hydrostatický tlak | `hydrostatic_pressure` | Tlak kapaliny rostoucí s hloubkou (`fluid_density`, `surface_point`, `gravity`). |
| Zatížení ložiska | `bearing_load` | Radiální síla `F` rozložená kosinově po polovině válcové plochy díry. |
| Plošná (nekonstrukční) hmota | `surface_mass` | Přídavná hmotnost na ploše (`per_area` nebo `mass`) pro modální a dynamické úlohy. |
| Bodová hmota | `point_mass` | Soustředěná hmotnost `m` a moment setrvačnosti v bodě spojeném s výběrem ploch. |
| Časový průběh zrychlení základny | `base_acceleration_history` | Buzení základny v čase (`direction`, `table` [s, g]) pro dynamiku. |
| Počáteční rychlost | `initial_velocity` | Počáteční rychlost `v` těles nebo výběru pro `nonlinear_dynamic` a `explicit_dynamics`. |
| Teplota jako funkce polohy | `temperature_expression` | Prostorově proměnná teplota zadaná vzorcem `expression` (např. `20 + 0.5*z`). |
| Tepelná vodivost kontaktu | `contact_conductance` | Přenos tepla přes styčnou plochu `slave`–`master` se součinitelem `h`. |
| Sálání mezi plochami (dutina) | `cavity_radiation` | Vzájemné sálání ploch v uzavřené nebo otevřené dutině (`selections`, `emissivity`). |
| Sluneční záření (sluneční pásmo) | `solar_load` | Pohlcené sluneční světlo se stíny a odrazy (`selections`, `absorptivity`, `direction`, `flux`). |
| Ohřev na oběžné dráze | `orbit_load` | Slunce se zatměním, albedo a infračervené záření planety (`selections`, `absorptivity`, `emissivity`, `points`, `period`). |
| Pevné spojení nenavazujících sítí | `tied` | Pevné svázání ploch dvou dílů s rozdílnou sítí (`slave`, `master`, `tolerance`). |
| Cyklická symetrie | `cyclic_symmetry` | Výpočet jen jedné výseče rotačně periodického modelu (`low`, `high`, `sectors`). |
| Okraj submodelu | `submodel_boundary` | Přenos posunů z globální analýzy (`source`, `case`) na řezné plochy detailního submodelu. |
