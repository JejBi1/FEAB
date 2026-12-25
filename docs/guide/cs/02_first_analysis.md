# 2. První výpočet krok za krokem

[Obsah průvodce](../README.md) · Předchozí: [1. Instalace](01_install.md) · Další: [3. Typické úlohy](03_typical_tasks.md)

Příklad: ocelový díl ze STEP, vetknutý na jedné ploše, zatížený silou na druhé ploše. Lineární statika.

Jednotky programu: **mm, N, MPa, t (tuna), s**. Hustota je v t/mm³ (ocel 7,85e-9), gravitace 9810 mm/s².
Tepelné veličiny: °C, W, W/m², W/(m K), J/(kg K).

## Krok 1: Import geometrie

1. **Soubor > Importovat STEP...** (nebo tlačítko **Importovat STEP...** na úvodní stránce, nebo **STEP** v pásu
   fáze **Model**).
2. Vyberte soubor. Formáty CAD: STEP, IGES, BREP. Formáty sítě: STL, MSH, BDF, UNV, VTK, INP (z hranice sítě se udělá těleso).
   Soubor MSH musí být síť Gmsh (první řádek `$MeshFormat`, nebo `$NOD` formátu MSH 1): skripty Gmsh FEAB nespouští. Síťovou cestu
   (`\\server\sdílení`) FEAB nečte: použijte připojenou jednotku (písmeno disku).
3. FEAB zobrazí plochy dílu hned po importu, ještě bez sítě. Plochy můžete vybírat.

Kontrola: ve stromu **Model > Geometrie** a **Díly** jsou všechny díly sestavy.
Díl, který nechcete počítat, vynecháte pravým tlačítkem na dílu: **Vynechat (nesíťovat ani neřešit)**. **Skrýt** díl jen
nekreslí, počítá se dál.

## Krok 2: Materiál z knihovny

1. **Materiály > Knihovna materiálů...**
2. Do pole **Hledat** napište název nebo číslo: `S355`, `1.0577`, `11 523`, `A36`, `6061` ...
3. Vyberte řádek. Na kartě **Podrobnosti** zkontrolujte E, ν, hustotu, Re, Rm.
4. **Přidat do projektu**.

Jeden materiál v projektu platí pro všechny díly. Pro víc materiálů přiřaďte materiál každému dílu:
strom **Díly** > klik na díl > v panelu **Vlastnosti** pole `material` > **Použít**.

Vlastní materiál: **Materiály > Nový materiál...** (formulář ve skupinách Pružnost, Hustota, Tepelné vlastnosti, Pevnost,
Únava ...; rozbalovací **Knihovna:** a **Použít hodnoty** vyplní hodnoty z knihovny).

## Krok 3: Výběry ploch

Podpory a zatížení se odkazují na pojmenované výběry.

1. V hlavičce pohledu nastavte režim výběru **Plochy** (jiné: **Hrany**, **Body**).
2. Klikněte na plochu. **Shift + klik** přidá další plochu.
3. Klikněte na **Výběr z vybraných** (nebo **Přidat > Výběr (z vybraných ploch)**, nebo **Výběr** v pásu fáze Model).
4. V panelu **Vlastnosti** vyplňte **Název** (například `Vetknuti`). Pole `faces` je už vyplněné.
5. **Použít**.
6. Opakujte pro plochu zatížení (například `Sila`).

Výběr může místo ploch používat pravidla `parts`, `plane` (rovina s tolerancí) a `box`. Platit musí každé zadané pravidlo.

## Krok 4: Uložení

**Soubor > Uložit** (Ctrl+S). Projekt je soubor `*.feab.json`. Hvězdička `*` v titulku okna = neuložené změny.
Soubor STEP nechte u projektu: relativní cesta ke STEP se čte ze složky projektu.

**Úpravy > Zpět** (Ctrl+Z) a **Znovu** (Ctrl+Y) vracejí změny modelu.

## Krok 5: Analýza, podpora, zatížení

![Schéma okrajových podmínek konzoly](../images/cs/sketch_cantilever_bc.png)

![Fáze Nastavení se symboly podpor a zatížení](../images/cs/window_setup.png)

1. Přepněte do fáze **Nastavení**.
2. V pásu klikněte na **Analýza**. Ve formuláři: **Název**, `type` = `static`, `mesh` = `default`. **Použít**.
3. **Podpora**: v rozbalovacím seznamu druhu zvolte `fixed - Vetknutí`, v poli `selection` výběr `Vetknuti`. **Použít**.
4. **Zatížení**:
   - `case`: zatěžovací stav (existující nebo nový název, například `LC1`),
   - druh `force - Síla`: `selection` = `Sila`, `F` = celková síla (Fx, Fy, Fz) v N,
   - nebo druh `pressure - Tlak`: `value` v MPa, kladný tlak působí do tělesa.
   - **Použít**.
5. Vlastní tíha: zatížení `acceleration - Zrychlení (tíha)`. Materiál musí mít hustotu.

Popis každého pole je v bublině nad jeho názvem. Pole s `*` jsou povinná. Chybné pole se označí a chyba je pod ním.

Kontrola: zaškrtnuté **Nastavení** v hlavičce pohledu kreslí podpory a zatížení na model. Šipky musí mířit tam, kam čekáte.

## Krok 6: Síť

1. Ve stromu **Sítě** klikněte na `default`.
2. V panelu **Vlastnosti** nastavte `size` = největší velikost prvku v mm (výchozí 5). Pro první výpočet stačí
   1/3 až 1/2 nejtenčí stěny.
3. Volitelně: `min_size`, `part_sizes` (velikost po dílech), `curvature_elements` (zjemnění podle zakřivení),
   `spheres` a `face_sizes` (místní zjemnění). **Použít**.
4. Fáze **Model** > **Síť**. Síť `default` je síť prvků tet10 (kvadratické čtyřstěny).
5. Kontrola kvality: v hlavičce pohledu přepněte obarvení na **Kvalita sítě**. Barva ukazuje nejmenší poměr Jacobiánů prvků
   u každého uzlu povrchu (1 = ideální, pod 0,1 = zdeformovaný prvek, 0 a méně = převrácený prvek).

Síť nemusíte vytvářet ručně: **Řešit** síťuje samo, když síť chybí.

## Krok 7: Kontrola nastavení

1. Fáze **Nastavení** > **Kontrola**.
2. Okno **Kontrola nastavení** vypíše řádky s **Úroveň** (error / warning / info), **Položka**, **Zpráva**.
3. Opravte všechny chyby (error). Varování (warning) si přečtěte. Poznámky (info) jsou informace.

Stejná kontrola běží před každým řešením. Chyba řešení zastaví. Varování se zeptá: **Přesto řešit**.
Význam častých hlášení je v [kapitole 5](05_checking_results.md#varování-kontroly-nastavení).

## Krok 8: Výpočet

1. Ve stromu vyberte analýzu (řeší se vybraná analýza).
2. Fáze **Nastavení** > **Řešit**.
3. Průběh je ve stavovém řádku. Výpočet můžete zrušit.
4. Po dokončení okno ukáže výsledek. Stav analýzy ve stromu: `vyřešeno`, `neaktuální`, `chyba`.

Po změně modelu zůstane starý výsledek na obrazovce se štítkem **NEAKTUÁLNÍ**. Sonda a export jsou vypnuté,
dokud analýzu znovu nevyřešíte.

## Krok 9: Výsledky

![Zobrazení výsledků napětí von Mises](../images/cs/window_results.png)

Fáze **Výsledky**. Panel **Zobrazení výsledku**:

- **Výsledek**: **Pole** (`von Mises [MPa]`, `|U| [mm]`, `Ux`..., `Sxx`..., `S1 S2 S3`, `Tresca`), **Stav** (zatěžovací stav,
  tvar, kombinace), **Osy** (globální nebo souřadný systém projektu).
- **Deformace**: měřítko `deformace x` (násobek automatického, 0 = nedeformovaný), **Nedeformovaný** obrys.
- **Barevná škála**:
  - **Automatický rozsah** nebo pevné meze `min` / `max`,
  - posuvníky **Max** a **Min** v rozsahu dat (stažením **Max** dolů uvidíte rozložení pod špičkou),
  - **Špičky**: **Oříznout 0,1 % ... 5 % špiček** = rozsah bez nejvyšších hodnot; singulární špičky zešednou
    (**Mimo rozsah šedě**),
  - `±0` = škála souměrná kolem nuly (složky napětí, vlastní tvary), **Jen povrch** = rozsah jen z viditelných uzlů,
  - počet `pásma` (0 = plynule), barevná mapa, **Obrátit**,
  - **Legenda**: **Vpravo / Vlevo / Skrytá**, **Min/Max** = značky extrémů.
- **Filtr hodnot**: **Zobrazit jen od** ... **do** kreslí jen povrch v rozsahu.
- **Obnovit výchozí** vrátí výchozí zobrazení.

Panel **Výsledky** dole:

- **Extrémy**: min / max každého pole a uzel maxima.
- **Reakce**: součty reakcí a **Nerovnováha**. Viz [kontrola rovnováhy](05_checking_results.md#rovnováha).
- **Bezpečnost**: max von Mises a bezpečnost k Re a Rm po dílech a stavech.
- **Varování** řešiče.

Další nástroje:

- **Sonda** (hlavička pohledu nebo pás): klikněte na bod modelu, hodnota se ukáže v pohledu. Časový průběh bodu je v **Grafy**.
- **Měřit**: dva body = vzdálenost a dx, dy, dz ve stavovém řádku.
- **Řez**: rovina řezu **X / Y / Z**, posuvník, **Otočit**.
- **Porovnat**: druhý pohled vedle hlavního s jinou analýzou nebo stavem, stejná kamera a stejné barvy.
- **Animace**: tvary, časové a zatěžovací kroky se přehrávají (**Přehrát**, krok vpřed / vzad, **Opakovat**, rychlost).
- Pás **NÁSTROJE**: **Horká místa** (největší lokální extrémy), **Dráha** (průběh po úsečce, linearizace napětí),
  **Řezová síla**.

## Krok 10: Zpráva a export

1. Fáze **Výsledky** > **Zpráva**.
2. V okně **Výpočtová zpráva** zaškrtněte analýzy, pole pro obrázky, **Obrázky nastavení a výsledků**, **Zapsat také PDF**,
   **Otevřít zprávu po zapsání**, jazyk a název.
3. **Zapsat zprávu**. Zpráva je HTML (a PDF), na konci má blok reprodukovatelnosti (verze, SHA-256 projektu, síť).

Export: skupina **VÝSTUP** v pásu nebo **Soubor**: **PNG** (snímek pohledu), **Animace** (GIF nebo snímky PNG),
**CSV**, **VTU** (ParaView).

## Typické chyby

- **Podpora jen v jednom směru nebo jen symetrie** → model je mechanismus. Kontrola hlásí `no_support` nebo `mechanism`.
- **Síla na celou plochu místo do bodu**: `force` je celková síla rozdělená na výběr. Síla do jednoho bodu nebo hrany dá
  singularitu (napětí roste se zjemněním sítě).
- **Tlak se špatným znaménkem**: kladný `value` tlačí do tělesa.
- **Hustota v kg/m³**: v FEAB je hustota v t/mm³ (7850 kg/m³ = 7,85e-9).
- **Výběr po změně STEP ukazuje jinam**: použijte **Soubor > Nahradit geometrii (STEP)...**, ne nový import. Nahrazení
  přenese čísla ploch výběrů podle těžiště, normály a plochy.
- **Analýza ve stromu není vybraná** → **Řešit** hlásí „Nejdřív přidejte nebo vyberte analýzu“.
