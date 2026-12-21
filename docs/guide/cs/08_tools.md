# 8. Nástroje: nápověda ke každému oknu

[Obsah průvodce](../README.md) · Předchozí: [7. Výpočet na jiném počítači](07_remote.md) · Další: [9. Okno programu](09_window.md)

![Okno nápovědy k nástrojům](../images/cs/window_help_tools.png)

Tato kapitola je vytvořena z nápovědy programu (`feab/ui/tool_help.py`, `python -m feab.ui.tool_help`). Stejný text ukazuje tlačítko **Nápověda** v okně každého nástroje a nabídka **Nápověda > Nástroje**.

## Nástroje: přehled

Nástroje pracují s vyřešeným výsledkem nebo připravují model. Otevřete je z nabídky **Nástroje** nebo z pásu
fáze **Výsledky**. Každé okno nástroje má nahoře krátký popis a tlačítko **Nápověda**, které vpravo ukáže celý návod.
Popis každého pole je v bublině nad jeho názvem.

Společné ovládání:

1. Vyberte **Analýzu**. Většina nástrojů potřebuje vyřešenou aktuální analýzu.
2. Vyplňte pole (pole s * jsou povinná). Jednotky: mm, N, MPa.
3. **Spustit**. Výsledek je v kartě **Tabulka**, průběhy v kartě **Graf**, úplná data v kartě **JSON**.
   Chybová zpráva se ukáže v kartě **JSON**.

Stejné nástroje jsou příkazy MCP a příkazové řádky (název příkazu je v bublině pole a v nadpisu každé části).

**Nastavení modelu**: Kategorie zatěžovacího stavu, Přidat kombinaci, Odebrat kombinaci, Paměťový limit řešiče

**Zpracování výsledků**: Horká místa, Dráha a linearizace napětí, Řezová síla, Odhad chyby (Zienkiewicz-Zhu), Plasticita (Neuber / Glinka), Kombinace zatížení (EN 1990), Obálka

**Posudky**: Rezervy bezpečnosti ECSS, Posouzení šroubů (VDI 2230), Rezervy šroubů (ECSS), Posouzení svarů (EN 1993), Posouzení prutů (EN 1993-1-1), Posouzení trhliny (BS 7910 FAD, Paris), Sinusové vyhodnocení

**Ověření a studie**: Křížová kontrola (CalculiX), Ověřovací brána (NAFEMS), Reprodukovatelnost a verze, Konvergence sítě, Zjemnit horká místa, Adaptivní zjemnění (ZZ), Parametrická studie

## Nastavení modelu

### Kategorie zatěžovacího stavu

Příkaz: `set_case_category`

*Nastaví zatěžovacímu stavu druh zatížení podle EN 1990 (stálé, proměnné, mimořádné) a třídu součinitelů psi.*

#### K čemu
Příprava pro **Kombinace zatížení (EN 1990)**: z kategorií se vytvoří kombinace.

#### Pole
- **Zatížení (EN 1990)**: stálé G (vlastní tíha, pevné části), proměnné Q (užitné, sníh, vítr, teplota), mimořádné A;
  prázdné = stav se do vytvořených kombinací nebere.
- **Třída (součinitele psi)**: kategorie užitného zatížení podle tab. A1.1 (A obytné, B kanceláře ...), sníh, vítr,
  teplota. Určí psi0, psi1, psi2.
- **Výlučná skupina**: proměnné stavy se stejným názvem skupiny nepůsobí současně (např. vítr ze čtyř směrů).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stav * (`case`) | Zatěžovací stav, který se vyhodnotí. |  |
| Zatížení (EN 1990) * (`category`) | stálé = G (vlastní tíha, pevné části); proměnné = Q (užitné, sníh, vítr, teplota); mimořádné = A; prázdné = stav se do vytvořených kombinací nebere. (`permanent` = Stálé (G), `variable` = Proměnné (Q), `accidental` = Mimořádné (A)) | `permanent` |
| Třída (součinitele psi) (`psi_class`) | Proměnné zatížení: třída podle tabulky A1.1 EN 1990, která určí psi0, psi1, psi2. (`A` = A – obytné plochy, `B` = B – kancelářské plochy, `C` = C – shromažďovací plochy, `D` = D – obchodní plochy, `E` = E – skladovací plochy, `F` = F – dopravní plochy, vozidla <= 30 kN, `G` = G – dopravní plochy, 30 až 160 kN, `H` = H – střechy, `snow` = Sníh (nadmořská výška <= 1000 m), `snow_high` = Sníh (nadmořská výška > 1000 m), `wind` = Vítr, `temperature` = Teplota (mimo požár)) | `A` |
| Výlučná skupina (`exclusive`) | Proměnné stavy se stejným názvem skupiny nikdy nepůsobí současně (např. směry větru). Prázdné = bez skupiny. |  |

### Přidat kombinaci

Příkaz: `add_combination`

*Přidá vlastní kombinaci zatěžovacích stavů: součet součinitel × stav (lineární superpozice).*

#### K čemu
Vlastní kombinace mimo EN 1990 (např. 1,0 × tíha + 1,5 × provozní síla) bez dalšího řešení: výsledky se sečtou.

#### Pole
- **Název**: nesmí být názvem stavu; stejný název kombinaci nahradí.
- **Součinitele (JSON)**: `{"stav": součinitel, ...}`, např. `{"Dead": 1.35, "Snow": 1.5}`. Názvy stavů musí
  existovat v analýze (předvyplněné jsou první dva).
- **Druh**: MSÚ / MSP ... (pro filtr **Obálky**), prázdné = vlastní.

#### Pozor
Jen pro lineární statiku (superpozice neplatí pro nelineární úlohy).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Název * (`name`) | Název nové kombinace (nesmí být názvem zatěžovacího stavu). Stejný název kombinaci nahradí. | `ULS_1` |
| Součinitele (JSON) * (`factors_json`) | Zatěžovací stav a jeho součinitel, např. {"Dead": 1.35, "Snow": 1.5}. Názvy musí být zatěžovací stavy analýzy. | `{"Load": 1.35}` |
| Druh (`kind`) | Co kombinace posuzuje (MSÚ, MSP ...). Obálka umí ukázat jen jeden druh. (`ULS`, `ULS accidental`, `SLS characteristic`, `SLS frequent`, `SLS quasi-permanent`) |  |

### Odebrat kombinaci

Příkaz: `remove_combination`

*Odebere kombinaci zatížení z analýzy (nebo všechny).*

#### Pole
**Kombinace**: název kombinace, prázdné = všechny kombinace analýzy.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Kombinace (`name`) | Kombinace, která se odebere (prázdné = všechny kombinace analýzy). |  |

### Paměťový limit řešiče

Příkaz: `set_memory_budget`

*Nastaví, kolik operační paměti smí řešič použít. 0 = automaticky (80 % volné paměti).*

#### K čemu
Velký model může zaplnit paměť počítače. Limit zabrání zpomalení nebo pádu systému; při nedostatku paměti řešič zvolí
úspornější přesnost (float32) nebo ohlásí chybu dřív, než paměť dojde.

#### Pole
**Limit paměti** v GB; 0 = 80 % volné paměti. Platí pro tuto relaci (do zavření programu).

#### Výsledek
Nastavený limit (`memory_budget_gb`).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Limit paměti (`gb`) | Nejvíce paměti, kterou smí řešič použít. 0 = automaticky (80 % volné paměti). | 4.0 GB |

## Zpracování výsledků

### Horká místa

Příkaz: `hotspots`

*Najde místa s největšími (nebo nejmenšími) hodnotami výsledku – lokální extrémy, ne jen jedno globální maximum.*

#### K čemu
Rychlý přehled, kde je model nejvíc namáhaný. Vypíše několik lokálních extrémů pole (von Mises, posuv ...) i s polohou,
dílem a podílem z globálního extrému.

#### Co potřebuje
Vyřešenou aktuální analýzu s uzlovými výsledky.

#### Postup
1. Vyberte **Analýzu**. **Zatěžovací stav** nechte prázdný: vezme se stav s globálním extrémem.
2. **Počet míst** = kolik extrémů chcete. **Nejmenší vzdálenost** brání tomu, aby všechna místa ležela v jednom vrubu
   (0 = 5 % velikosti modelu).
3. **Největší hodnoty** vypnuté = hledají se minima (např. nejzápornější hlavní napětí).
4. Volitelně **Jen díly** (názvy oddělené čárkou) a **Vynechat u** (výběry, např. rozhraní s tuhým dílem nebo podporu)
   s **Šířkou pásu**: místa na těchto plochách a v pásu kolem nich se nehledají.
5. **Spustit**.

#### Výsledek
Tabulka: pořadí, souřadnice x, y, z [mm], hodnota, podíl z extrému a díl.

#### Pozor
Maxima napětí u podpor, ostrých rohů a bodových sil jsou **singularity**: se zjemněním sítě rostou nade všechny meze.
Ověřte je nástrojem **Konvergence sítě** (bod v místě extrému), nebo je vynechte polem **Vynechat u**. Membránové
a ohybové napětí přes tloušťku dá **Dráha a linearizace napětí**.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stav (`case`) | Zatěžovací stav, který se vyhodnotí (prázdné = stav s extrémní hodnotou). |  |
| Počet míst (`n`) | Kolik lokálních extrémů se vypíše. | 5 |
| Nejmenší vzdálenost (`radius`) | Dvě místa jsou od sebe aspoň takto daleko. 0 = 5 % velikosti modelu. | 0.0 mm |
| Největší hodnoty (`largest`) | Zapnuto: největší hodnoty (maxima). Vypnuto: nejmenší hodnoty (minima). | True |
| Jen díly (`parts`) | Názvy dílů oddělené čárkou: hledá se jen v jejich uzlech (prázdné = všechny díly). |  |
| Vynechat u (`exclude`) | Výběry oddělené čárkou: jejich plochy a pás kolem nich se vynechají (rozhraní nebo podpora se singulárními špičkami). |  |
| Šířka pásu (`exclude_distance`) | Šířka pásu vynechaného kolem výběrů. 0 = nejmenší vzdálenost. | 0.0 mm |

### Dráha a linearizace napětí

Příkaz: `path_results`

*Výsledky podél přímé dráhy mezi dvěma body a linearizace napětí (membránové, ohybové a špičkové napětí podle ASME VIII-2).*

#### K čemu
- průběh napětí nebo posuvu přes stěnu, podél hrany, napříč vrubem (graf),
- **linearizace napětí** pro posouzení tlakových nádob a svarů: napětí na dráze rozloží na membránové (střední),
  ohybové (lineární) a špičkové (zbytek).

#### Co potřebuje
Vyřešenou analýzu se sítí z objemových prvků (tet10).

#### Postup
1. **Počáteční bod** a **Koncový bod** v mm. Souřadnice odečtete nástrojem **Sonda** nebo **Měřit** v pohledu.
   Pro linearizaci volte body na obou površích stěny, dráhu kolmo na stěnu.
2. **Body** = počet bodů na dráze (lichý počet: Simpsonovo pravidlo, 21 až 41 stačí).
3. **Spustit**. Karta **Graf** ukáže průběh polí po délce s [mm].

#### Výsledek
Hodnoty polí v bodech dráhy, u statiky i membránové, ohybové a špičkové napětí s ekvivalenty von Mises a Tresca na
obou koncích.

#### Pozor
Bod mimo síť (dál než 5 % velikosti prvku) je chyba. Dráhu nevolte přes singularitu (ostrý roh).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Počáteční bod * (`start`) | Začátek dráhy (x, y, z). Linearizace: bod na povrchu stěny. | [0.0, 0.0, 0.0] mm |
| Koncový bod * (`end`) | Konec dráhy (x, y, z). Linearizace: bod na protějším povrchu stěny. | [100.0, 0.0, 0.0] mm |
| Body (`points`) | Počet rovnoměrně rozložených bodů na dráze (lichý: Simpsonovo pravidlo). | 21 |
| Zatěžovací stav (`case`) | Zatěžovací stav, který se vyhodnotí (prázdné = stav s extrémní hodnotou). |  |

### Řezová síla

Příkaz: `section_force`

*Síla a moment přenášené řezem modelu (rovina bodem a normálou) – vnitřní síly jako u prutu.*

#### K čemu
Kontrola rovnováhy, návrh spoje, převzetí vnitřních sil do ručního výpočtu (normálová síla, posouvající síla, ohybový a
krouticí moment v řezu).

#### Co potřebuje
Vyřešenou statickou analýzu.

#### Postup
1. **Bod řezu** = bod roviny řezu, momenty se počítají k němu.
2. **Normála řezu** = směr kolmý na rovinu. Kladná strana je na straně normály.
3. **Zatěžovací stavy**: prázdné = všechny.
4. **Spustit**.

#### Výsledek
Pro každý stav síla a moment, kterými působí záporná strana na kladnou, normálová síla N (> 0 tah), posouvající síla,
krut a ohybový moment.

#### Pozor
Pružiny, tuhé plochy a šrouby přes řez se nezapočítají (jejich síly nejsou síly prvků).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Bod řezu * (`point`) | Bod roviny řezu. Momenty se počítají k němu. | [0.0, 0.0, 0.0] mm |
| Normála řezu * (`normal`) | Normála roviny řezu. Výsledek je síla, kterou působí záporná strana na kladnou (stranu normály). | [1.0, 0.0, 0.0] |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |

### Odhad chyby (Zienkiewicz-Zhu)

Příkaz: `error_estimate`

*Odhad chyby diskretizace (Zienkiewicz-Zhu): jak moc výsledek závisí na hustotě sítě a kde síť zjemnit.*

#### K čemu
Jedním výpočtem zjistíte, zda je síť dost jemná, a kde je chyba největší.

#### Co potřebuje
Vyřešenou statickou analýzu.

#### Výsledek
- **eta** = globální relativní chyba v energetické normě (do 5 % dobré, nad 10 % zjemnit),
- seznam prvků s největším indikátorem **eta_e** (1 = průměrný podíl chyby; zjemněte, kde eta_e >> 1), těžiště a díl.

#### Pozor
Lokální špička v singularitě (vnitřní ostrý roh, bodová síla, okraj podpory) zjemněním nezmizí. Pro automatické zjemnění
použijte **Adaptivní zjemnění (ZZ)**.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |
| Prvků v seznamu (`top`) | Počet prvků s největší chybou, které tabulka ukáže. | 10 |

### Plasticita (Neuber / Glinka)

Příkaz: `plasticity_assessment`

*Lokální pružně-plastické napětí a přetvoření ve špičkách lineárního výpočtu (Neuber a Glinka).*

#### K čemu
Lineární výpočet ukáže ve vrubu napětí nad mezí kluzu. Tento nástroj odhadne skutečné (plastické) napětí a přetvoření
bez nelineárního výpočtu.

#### Co potřebuje
Vyřešenou lineární statiku. Materiál dílu musí mít **Re** (a případně **plastic_Et** nebo **plastic_curve**).

#### Postup
1. **Zatěžovací stav**: prázdné = všechny.
2. **Počet špiček** na stav.
3. **Dovolené přetvoření**: např. 0,05 = 5 %; 0 = bez posudku.

#### Výsledek
Pro každou špičku elastické napětí, napětí a přetvoření podle Neubera (horní odhad) a Glinky (dolní odhad).

#### Pozor
Pravidla platí jen pro **malou plastickou zónu**. Díl s velkou oblastí nad mezí kluzu je ve výsledku označen: tam
spočítejte nelineární statiku.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stav (`case`) | Zatěžovací stav, který se vyhodnotí (prázdné = všechny stavy). |  |
| Počet špiček (`n`) | Kolik špiček napětí se vyhodnotí v každém stavu. | 5 |
| Dovolené přetvoření (`strain_limit`) | Dovolené celkové přetvoření (např. 0,05 = 5 %). 0 = bez posudku. | 0.0 |

### Kombinace zatížení (EN 1990)

Příkaz: `en1990_combinations`

*Vytvoří kombinace zatížení podle EN 1990 (MSÚ 6.10, MSP charakteristická, častá, kvazistálá) z kategorií zatěžovacích stavů.*

#### K čemu
Automatické kombinace pro stavební konstrukce místo ručního zadávání.

#### Co potřebuje
Statickou analýzu, jejíž zatěžovací stavy mají kategorii: **Nástroje > Nastavení modelu > Kategorie zatěžovacího stavu...**
(stálé G, proměnné Q s třídou součinitelů psi, mimořádné A).

#### Postup
1. Nastavte kategorii každého stavu.
2. Zvolte **Výraz MSÚ**: 6.10, nebo 6.10ab (méně příznivý z 6.10a a 6.10b).
3. Součinitele **gamma** podle národní přílohy (ČR: gamma_G = 1,35, gamma_Q = 1,5).
4. **Spustit**. Vytvořené kombinace nahradí dřívější vytvořené (vlastní kombinace zůstanou).

#### Výsledek
Seznam kombinací s jejich součiniteli. Výsledky kombinací uvidíte po vyřešení jako další stavy; přehled dá **Obálka**.

#### Pozor
Každé proměnné zatížení se bere jako nepříznivé. Stálá zatížení jsou všechna s gamma_G,sup, nebo všechna s gamma_G,inf.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Výraz MSÚ (`expression`) | 6.10 = jeden výraz; 6.10ab = méně příznivý z výrazů 6.10a a 6.10b. (`6.10`, `6.10ab`) | `6.10` |
| gamma_G,sup (`gamma_G_sup`) | Dílčí součinitel stálých zatížení, nepříznivé působení. | 1.35 |
| gamma_G,inf (`gamma_G_inf`) | Dílčí součinitel stálých zatížení, příznivé působení. | 1.0 |
| gamma_Q (`gamma_Q`) | Dílčí součinitel proměnných zatížení. | 1.5 |

### Obálka

Příkaz: `envelope`

*Obálka výsledku přes kombinace nebo stavy: v každém uzlu největší (nejmenší) hodnota a rozhodující stav.*

#### K čemu
Po vytvoření kombinací zjistíte rozhodující kombinaci a největší hodnotu napříč všemi.

#### Co potřebuje
Vyřešenou statiku s kombinacemi nebo více stavy.

#### Postup
1. **Přes**: kombinace, zatěžovací stavy, nebo obojí.
2. **Druh**: jen MSÚ, jen MSP ... (prázdné = vše).
3. **Největší hodnoty** vypnuté = minima.
4. **Spustit**.

#### Výsledek
Extrém, jeho uzel a rozhodující stav, seznam rozhodujících stavů s počtem uzlů, kterým vládnou, a rozsah hodnot.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Přes (`over`) | Které stavy obálka zahrne. (`combinations` = Kombinace, `cases` = Zatěžovací stavy, `all` = Stavy i kombinace) | `combinations` |
| Druh (`kind`) | Jen kombinace tohoto druhu (prázdné = všechny). (`ULS`, `ULS accidental`, `SLS characteristic`, `SLS frequent`, `SLS quasi-permanent`) |  |
| Největší hodnoty (`largest`) | Zapnuto: největší hodnota v každém uzlu. Vypnuto: nejmenší hodnota. | True |
| Rozhodující stavy (`top`) | Kolik rozhodujících stavů se vypíše. | 5 |

## Posudky

### Rezervy bezpečnosti ECSS

Příkaz: `margins` (jen s volitelným modulem `feab-space`)

*Rezervy bezpečnosti podle ECSS-E-ST-32-10 (kosmický průmysl): MoS vůči mezi kluzu a pevnosti pro každý díl.*

#### K čemu
Posudek dílů podle evropské kosmické normy. Pro každý díl a zatěžovací stav:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

Kladná rezerva = vyhovuje, záporná = nevyhovuje.

#### Co potřebuje
Vyřešenou statiku. Materiál každého dílu musí mít **Re** a **Rm** (materiál z knihovny je má).

#### Pole
- **FOSY**, **FOSU** = součinitele bezpečnosti k mezi kluzu a pevnosti (ECSS letový hardware 1,1 a 1,25; zkušební
  kusy a jiné obory podle zadání).
- **KM** model, **KP** projekt, **KQ** kvalifikace: další součinitele nejistoty, 1 = žádný.
- **Zatěžovací stavy**: prázdné = všechny stavy a kombinace.

#### Výsledek
Tabulka dílů: rozhodující stav, největší von Mises, MoS k mezi kluzu a pevnosti a nejmenší rezerva.

#### Pozor
Rezerva se počítá z největšího napětí dílu, tedy i ze singularity u podpory. Zkontrolujte místo maxima (**Horká místa**).
Teplotně závislé materiály berou Re(T), Rm(T) v každém uzlu.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |
| FOSY (`FOSY`) | Součinitel bezpečnosti k mezi kluzu (ECSS-E-ST-32-10: 1,1 pro letový hardware). | 1.1 |
| FOSU (`FOSU`) | Součinitel bezpečnosti k mezi pevnosti (ECSS-E-ST-32-10: 1,25 pro letový hardware). | 1.25 |
| KM (`KM`) | Součinitel modelu (nejistota výpočtového modelu; 1 = žádná). | 1.0 |
| KP (`KP`) | Součinitel projektu (rezerva požadovaná projektem; 1 = žádná). | 1.0 |
| KQ (`KQ`) | Kvalifikační součinitel (1 = žádný). | 1.0 |

### Posouzení šroubů (VDI 2230)

Příkaz: `assess_bolts`

*Posouzení každého šroubu modelu podle VDI 2230 se silami z MKP (provozní síla, příčná síla, ohyb).*

#### K čemu
Úplný posudek šroubového spoje (napětí ve šroubu, otlačení, prokluz, rozevření, únava) s rozdělením sil z MKP.

#### Co potřebuje
Statiku se spojem typu **šroub** (Přidat > Spoj > bolt) s předpětím a vyřešený výsledek.

#### Výsledek
Pro každý šroub a stav tabulka posudků VDI 2230 s využitím, rozhodující posudek a nejhorší stav.

#### Pozor
Předpětí z MKP je chápáno jako předpětí po sedání. Pro jiný význam a další volby použijte příkaz `assess_bolts`
v MCP / příkazové řádce.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |

### Rezervy šroubů (ECSS)

Příkaz: `bolt_margins` (jen s volitelným modulem `feab-space`)

*Rezervy šroubů podle ECSS-E-HB-32-23: rozevření spoje, mez kluzu a pevnost šroubu, prokluz.*

#### K čemu
Posudek šroubů v kosmickém stylu s rozptylem předpětí a součiniteli bezpečnosti.

#### Co potřebuje
Statiku se šrouby (jako **Posouzení šroubů**).

#### Pole
- **Rozptyl předpětí**: přesnost utahování (0,25 = ±25 % momentový klíč; 0,1 úhlové utažení).
- **FOSY**, **FOSU**, **FOS rozevření**, **FOS prokluz**: součinitele bezpečnosti.
- **Součinitel tření**: > 0 zapne posudek prokluzu.

#### Výsledek
Pro každý šroub a stav rezervy (MoS) a rozhodující, nejmenší rezerva šroubu a vyhověl / nevyhověl.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |
| Rozptyl předpětí (`scatter`) | Rozptyl předpětí podle způsobu utahování (0,25 = ±25 %, momentový klíč). | 0.25 |
| FOSY (`FOSY`) | Součinitel bezpečnosti k mezi kluzu (ECSS-E-ST-32-10: 1,1 pro letový hardware). | 1.1 |
| FOSU (`FOSU`) | Součinitel bezpečnosti k mezi pevnosti (ECSS-E-ST-32-10: 1,25 pro letový hardware). | 1.25 |
| FOS rozevření (`FOS_sep`) | Součinitel bezpečnosti proti rozevření spoje. | 1.2 |
| FOS prokluz (`FOS_slip`) | Součinitel bezpečnosti proti prokluzu. | 1.1 |
| Součinitel tření (`mu`) | Tření v rovině spoje pro rezervu proti prokluzu. 0 = bez posudku prokluzu. | 0.0 |

### Posouzení svarů (EN 1993)

Příkaz: `assess_welds`

*Posouzení svarů modelu podle EN 1993-1-8 (směrová metoda) z liniových sil v kontaktu svaru, volitelně únava.*

#### K čemu
Posudek koutových a tupých svarů s napětími z MKP: σ⊥, τ⊥, τ∥ v účinném průřezu, využití po úsecích svaru.

#### Co potřebuje
Statiku se spojem typu **svar** (Přidat > Spoj > weld) a vyřešený výsledek.

#### Výsledek
Pro každý svar a stav tabulka úseků (liniové síly f_n, f_o, f_l [N/mm], napětí v účinném průřezu, využití) a
rozhodující úsek; s únavou i napětí v patě svaru (hot spot IIW).

#### Pozor
Kořen svaru je ve výchozím stavu otevřený (spojení jen v pásech svaru); viz `limitation` ve výsledku.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |

### Posouzení prutů (EN 1993-1-1)

Příkaz: `steel_check`

*Posudek ocelových prutů rámu podle EN 1993-1-1: třída průřezu, únosnost průřezu, vzpěr, klopení a interakce.*

#### K čemu
Posudek prutových konstrukcí (rámy, příhradovky) jako ve stavebních programech.

#### Co potřebuje
Vyřešenou analýzu **Statika rámu** (frame_static). Mez kluzu fy = Re materiálu průřezu.

#### Pole
- **gamma_M0**, **gamma_M1**: dílčí součinitele (doporučené 1,0; ČR NP 1,0).
- **Zatěžovací stavy**: prázdné = všechny.

#### Výsledek
Pro každý prut rozhodující posudek (6.2 průřez, 6.3.1 vzpěr, 6.3.2 klopení, 6.3.3 interakce) a největší využití.

#### Pozor
Vzpěrné délky jsou rovny délce prutu (součinitel 1). Jiné součinitele a spojitě držené pruty zadáte přes příkaz
`steel_check` (MCP, příkazová řádka).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Zatěžovací stavy (`cases`) | Názvy zatěžovacích stavů nebo kombinací oddělené čárkou (prázdné = všechny). |  |
| gamma_M0 (`gamma_M0`) | Dílčí součinitel únosnosti průřezu (EN 1993-1-1, 6.1; národní příloha). | 1.0 |
| gamma_M1 (`gamma_M1`) | Dílčí součinitel únosnosti prutu při ztrátě stability (EN 1993-1-1, 6.1; národní příloha). | 1.0 |

### Posouzení trhliny (BS 7910 FAD, Paris)

Příkaz: `crack_assessment`

*Posouzení trhliny podle BS 7910 (diagram FAD, úroveň 1) a růst trhliny podle Parise – kritická velikost a životnost.*

#### K čemu
Zjistíte, zda daná trhlina vyhoví, jaká je kritická velikost a kolik cyklů zbývá do porušení.

#### Co potřebuje
Vyřešenou statiku se sítí tet10. Napětí se vezme na dráze přes stěnu (jako **Dráha a linearizace napětí**).

#### Postup
1. **Počáteční bod** = bod na povrchu, kde trhlina začíná; **Koncový bod** = bod na protějším povrchu stěny.
2. **Těleso s trhlinou** a **Tvar trhliny** (deska: povrchová, vnitřní, rohová, průchozí, okrajová; válec; tyč; díra).
3. Rozměry trhliny **a** (hloubka) a **c** (polovina délky).
4. Materiál: **Lomová houževnatost K_mat** [MPa√m], Re a Rm (0 = z materiálu), Parisův zákon **C**, **m**, práh **dK_th**.
5. Cyklus: **Zatěžovací stav** a **Stav minima** (nebo **Součinitel rozkmitu**).
6. **Požadovaná životnost** v blocích (0 = bez kontroly).

#### Výsledek
K_r, L_r a bod v diagramu FAD, součinitel zatížení k čáře FAD, kritická velikost, životnost v cyklech a blocích a
průběh růstu a, c.

#### Pozor
Všechna napětí se berou jako primární. Výchozí C a m (1,65e-8, 3) jsou z BS 7910 pro ocel na vzduchu; pro jiné
prostředí volte podle normy.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Počáteční bod * (`start`) | Bod na povrchu, kde trhlina začíná. | [0.0, 0.0, 0.0] mm |
| Koncový bod * (`end`) | Bod na protějším povrchu stěny. | [0.0, 0.0, 10.0] mm |
| Těleso s trhlinou (`geometry`) | deska, válec (trubka, nádoba), plná kruhová tyč nebo deska s dírou. (`plate` = Deska, `cylinder` = Válec (trubka, nádoba), `bar` = Kruhová tyč, `hole` = Deska s dírou) | `plate` |
| Tvar trhliny (`crack`) | Deska: povrchová, vnitřní, rohová, průchozí, okrajová; válec: povrchová, průchozí; tyč: povrchová, obvodová; díra: průchozí. (`surface` = Povrchová (poloeliptická), `embedded` = Vnitřní, `corner` = Rohová, `through` = Průchozí stěnou, `edge` = Okrajová, `circumferential` = Obvodová (po celém obvodu)) | `surface` |
| Hloubka trhliny a (`a`) | Hloubka trhliny a (vnitřní trhlina: poloviční výška). | 2.0 mm |
| Poloviční délka c (`c`) | Poloviční délka c trhliny podél povrchu. | 10.0 mm |
| Šířka desky (`width`) | Šířka desky (0 = široká deska). | 0.0 mm |
| Povrch s trhlinou (`location`) | Válec: povrch v počátečním bodě. (`inside` = Uvnitř, `outside` = Vně) | `inside` |
| Orientace (`orientation`) | Válec: trhlina podél osy (obvodové napětí), nebo kolem osy (osové napětí). (`axial` = Podélná, `circumferential` = Obvodová) | `axial` |
| Vnitřní poloměr Ri (`Ri`) | Válec: vnitřní poloměr. | 0.0 mm |
| Průměr tyče D (`D`) | Průměr tyče (0 = délka dráhy). | 0.0 mm |
| Poloměr díry (`hole_radius`) | Deska s dírou: poloměr díry. | 0.0 mm |
| Trhliny u díry (`cracks`) | Díra: trhlina na jedné, nebo na obou stranách. (`1`, `2`) | 1 |
| Hloubka středu d (`d`) | Vnitřní trhlina: hloubka jejího středu pod počátečním povrchem (0 = střed stěny). | 0.0 mm |
| Bráněný ohyb (`bending_restrained`) | Okrajová trhlina: ohyb průřezu je bráněn (výchozí: volný ohyb). | False |
| U paty svaru (`weld_toe`) | Povrchová trhlina u paty svaru: součinitel M_k podle Bownesse a Leeho. | False |
| Délka přípoje L (`weld_L`) | Pata svaru: délka přípoje L od paty k patě. | 0.0 mm |
| Zatěžovací stav (`case`) | Zatěžovací stav, který se vyhodnotí. |  |
| Stav minima (`case_min`) | Stav s nejmenším napětím cyklu (prázdné = součinitel rozkmitu × stav). |  |
| Součinitel rozkmitu (`range_factor`) | Rozkmit napětí / napětí stavu. | 1.0 |
| Houževnatost K_mat * (`K_mat`) | Lomová houževnatost materiálu. | 100.0 MPa sqrt(m) |
| Re (`Re`) | Mez kluzu (0 = z materiálu). | 0.0 MPa |
| Rm (`Rm`) | Mez pevnosti (0 = z materiálu). | 0.0 MPa |
| Paris C (`C`) | Součinitel C Parisova zákona (da/dN v mm/cyklus, dK v MPa sqrt(m)). | 1.65e-08 |
| Paris m (`m`) | Exponent m Parisova zákona. | 3.0 |
| Práh dK_th (`dK_th`) | Prahový rozkmit součinitele intenzity napětí: pod ním trhlina neroste. | 2.0 MPa sqrt(m) |
| Cyklů v bloku (`cycles_per_block`) | Počet cyklů zatížení v jednom bloku (např. jeden let, jeden den). | 1.0 |
| Požadovaná životnost (`design_blocks`) | Požadovaná životnost v blocích (0 = bez kontroly). | 0.0 |

### Sinusové vyhodnocení

Příkaz: `sine_assessment`

*Vyhodnocení sinusových vibrací v sondě: rezonance, zesílení Q a rezerva vůči limitu v dB včetně notchingu vstupu.*

#### K čemu
Při vibrační zkoušce (sinus) zjistíte rezonance zařízení a kde je třeba snížit vstup (notching), aby nebyl překročen
limit v místě jednotky.

#### Co potřebuje
Vyřešenou **harmonickou odezvu** s buzením základnou a **sondu** v místě jednotky (Přidat > Sonda).

#### Postup
1. Vyberte **Sondu** a **Veličinu** (zrychlení v g, posuv, napětí).
2. **Limit** = dovolená odezva (např. kvalifikační úroveň jednotky v g).
3. **Spustit**.

#### Výsledek
Rezonance (frekvence, zesílení, Q z bodů polovičního výkonu), rezerva 20·log10(limit / odezva) dB a upravený (notchovaný)
vstupní profil s pásmy notchingu.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Sonda * (`probe`) | Sonda (bod modelu), jejíž odezva se vyhodnotí. |  |
| Veličina (`key`) | Odezva v sondě, která se vyhodnotí. (`acc_g` = Zrychlení [g], `u_mm` = Posuv [mm], `von_mises_MPa` = Napětí von Mises [MPa]) | `acc_g` |
| Mez (`limit`) | Dovolená odezva v sondě v jednotce veličiny (např. kvalifikační úroveň jednotky). Určí rezervu v dB a notching. | 20.0 |

## Ověření a studie

### Křížová kontrola (CalculiX)

Příkaz: `cross_check`

*Vyřeší stejný model v programu CalculiX a porovná posuvy, napětí, reakce nebo frekvence s výsledkem FEAB.*

#### K čemu
Nezávislé ověření výsledku druhým řešičem (pro zprávu a kontrolu kvality).

#### Co potřebuje
Statiku nebo vlastní kmitání a nainstalovaný CalculiX (instalátor ho umí stáhnout).

#### Výsledek
Největší relativní rozdíly posuvů, napětí von Mises, reakcí nebo frekvencí a MAC tvarů. Rozdíl do 1 až 2 % je běžný
(jiné vyhlazení napětí).

#### Pozor
Výpočet běží jako samostatný proces a trvá jako druhé řešení. **Ponechat soubory CalculiX** uloží vstup a výsledky
ke kontrole.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Ponechat soubory CalculiX (`keep_files`) | Ponechat vstupní a výsledkové soubory CalculiX ke kontrole. | False |

### Ověřovací brána (NAFEMS)

Příkaz: `verification`

*Spustí ověřovací úlohy (NAFEMS a analytická řešení) a porovná výsledky FEAB s referencí – kontrola instalace.*

#### K čemu
Doklad, že program na tomto počítači počítá správně (pro QA a zprávu).

#### Co potřebuje
Nic: každá úloha je samostatný model v dočasné složce, otevřený projekt se nezmění.

#### Výsledek
Pro každou veličinu reference, hodnota FEAB, odchylka, tolerance a vyhověl.

#### Pozor
Běh trvá několik minut.

#### Pole formuláře

Bez parametrů.

### Reprodukovatelnost a verze

Příkaz: `reproducibility`

*Vypíše verze programu, knihoven a řešiče, operační systém a otisk (SHA-256) projektu – pro zprávu a opakovatelnost.*

#### K čemu
Aby šel výpočet za rok zopakovat se stejným výsledkem: do zprávy patří verze, ze kterých výsledek vznikl.

#### Výsledek
Verze FEAB (a git commit), Pythonu, knihoven (numpy, scipy, gmsh ...) a CalculiX, OS, SHA-256 projektu a nastavení sítí.

#### Pole formuláře

Bez parametrů.

### Konvergence sítě

Příkaz: `convergence`

*Konvergence sítě: vyřeší úlohu na několika stále jemnějších sítích a určí extrapolovanou hodnotu a chybu (GCI).*

#### K čemu
Průkaz, že výsledek nezávisí na síti (požadavek většiny norem a zákazníků na zprávu).

#### Postup
1. **Veličina**: největší von Mises v **Zatěžovacím stavu** (analýza s více stavy ho potřebuje), nebo frekvence
   tvaru (**Tvar**).
2. **Počet sítí**: 3 a více dá GCI. **Poměr zjemnění** 1,3 až 2.
3. **Zjemnění**: globální (celá síť), nebo lokální (jen koule zjemnění a velikosti ploch – rychlejší).
4. **Spustit**. Projekt a výsledky se potom vrátí do původního stavu.

#### Výsledek
Hodnota na každé síti, Richardsonova extrapolace, pozorovaný řád p, GCI a varování.

#### Pozor
Když hodnota roste bez ustálení, je v místě maxima **singularita** (roh, podpora, bodová síla): tam napětí neposuzujte.
Běh trvá několik řešení.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Veličina (`quantity`) | Výsledek, který se sleduje na jemnějších sítích. (`max_von_mises` = Největší napětí von Mises, `frequency` = Frekvence tvaru) | `max_von_mises` |
| Počet sítí (`levels`) | Kolik sítí se vyřeší (první je současná síť). 3 a více dá GCI. | 3 |
| Poměr zjemnění (`ratio`) | Každá síť je tolikrát jemnější než předchozí (1,3 až 2). | 1.5 |
| Zjemnění (`refine`) | global = všechny velikosti prvků sítě; local = jen koule zjemnění a velikosti na plochách. (`global` = Globální (celá síť), `local` = Lokální (koule, velikosti ploch)) | `global` |
| Zatěžovací stav (`case`) | Veličina von Mises: zatěžovací stav, jehož největší napětí se sleduje (analýza s více stavy ho potřebuje). |  |
| Tvar (`mode`) | Veličina frekvence: číslo pružného vlastního tvaru. | 1 |

### Zjemnit horká místa

Příkaz: `refine_hot_spots`

*Přidá do sítě koule zjemnění na místa největšího napětí. Potom síť znovu vytvořte a úlohu vyřešte.*

#### K čemu
Rychlé zjemnění sítě tam, kde na tom záleží, bez ručního zadávání koulí.

#### Pole
- **Počet koulí**: kolik špiček dostane kouli.
- **Poloměr koule**: 0 = 2× globální velikost prvku. **Velikost prvku v kouli**: 0 = globální / 4.
- **Nahradit staré koule**: smaže dřívější koule sítě.

#### Pozor
Špičky v singularitách (okraj podpory, bodová síla, ostrý vnitřní roh) se **nevyřazují**. Ověřte je **Konvergencí sítě**.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Počet koulí (`count`) | Kolik špiček napětí dostane kouli zjemnění. | 3 |
| Poloměr koule (`radius`) | Poloměr koulí (0 = 2× globální velikost prvku). | 0.0 mm |
| Velikost prvku v kouli (`size`) | Velikost prvku v koulích (0 = globální velikost / 4). | 0.0 mm |
| Nahradit staré koule (`replace`) | Nejdřív smazat dřívější koule zjemnění sítě. | False |

### Adaptivní zjemnění (ZZ)

Příkaz: `adapt_mesh`

*Adaptivní zjemňování: řeší, odhadne chybu (ZZ) a zjemňuje síť, dokud chyba neklesne pod cíl.*

#### K čemu
Automaticky dostatečně jemná síť bez ručního ladění.

#### Pole
- **Cílová chyba**: 0,05 = 5 % v energetické normě.
- **Cykly**: nejvýše kolikrát se zjemní a řeší.
- **Koulí v cyklu** a **Součinitel velikosti** (nová / stará velikost prvku v kouli).

#### Výsledek
Řádek na cyklus: uzly, prvky, chyba eta, největší von Mises, a zda byl cíl dosažen. Zjemněná síť v projektu zůstane.

#### Pozor
Singularita si chybu ponechá: cykly skončí bez dosažení cíle. Pak cíl zvyšte, nebo singularitu odstraňte (zaoblení,
rozložená podpora).

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Analýza * (`analysis`) | Analýza, která se vyhodnotí. Musí být vyřešená a její výsledek aktuální. |  |
| Cílová chyba (`target`) | Relativní chyba (energetická norma), které se má dosáhnout, např. 0,05 = 5 %. | 0.05 |
| Cykly (`cycles`) | Největší počet cyklů zjemnění a řešení. | 4 |
| Koulí v cyklu (`spheres`) | Koule zjemnění v jednom cyklu na místech největší chyby prvků. | 20 |
| Součinitel velikosti (`factor`) | Nová velikost prvku / stará velikost prvku v kouli. | 0.5 |

### Parametrická studie

Příkaz: `parametric_study`

*Parametrická studie: vyřeší projekt pro více hodnot parametrů (síť, materiál, rozměr ...) a vypíše sledované výsledky do tabulky.*

#### K čemu
Citlivostní studie a varianty návrhu bez ručního přepisování projektu.

#### Pole
- **Parametry (JSON)**: cesta v projektu a seznam hodnot, např.
  `{"mesh.size": [8, 5, 3]}` nebo `{"materials[Steel].E": [200000, 210000]}`. Více cest = mřížka všech kombinací.
- **Sledované výsledky (JSON)**: seznam `"analýza:cesta v jejím souhrnu"`, např.
  `["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"]`.
  Názvy stavů a cesty najdete po vyřešení v kartě **JSON** výsledků.

#### Výsledek
Řádek na bod: hodnoty parametrů, sledované hodnoty a chyba, když bod selhal. Projekt zůstane beze změny.

#### Pozor
Každý bod je jedno síťování a řešení: počet bodů = součin počtů hodnot.

#### Pole formuláře

| Pole | Význam | Výchozí |
|---|---|---|
| Parametry (JSON) * (`parameters_json`) | Cesta v projektu a její hodnoty, např. {"mesh.size": [8, 5]} nebo {"materials[Steel].E": [200000, 210000]}. Více cest dá mřížku všech kombinací. | `{"mesh.size": [8.0, 5.0]}` |
| Sledované výsledky (JSON) * (`watch_json`) | Seznam "analýza:cesta v jejím souhrnu", např. ["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"]. | `["Static:cases.Load.max_von_mises_MPa"]` |
