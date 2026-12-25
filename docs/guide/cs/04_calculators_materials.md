# 4. Kalkulačky a knihovna materiálů

[Obsah průvodce](../README.md) · Předchozí: [3. Typické úlohy](03_typical_tasks.md) · Další: [5. Jak poznat špatný výsledek](05_checking_results.md)

## Kalkulačky

![Okno analytické kalkulačky s živým schématem](../images/cs/window_calculator.png)

Analytické výpočty bez sítě: rychlý odhad před MKP a kontrola MKP výsledku.

### Otevření

**Nástroje > Kalkulačky...** nebo tlačítko **Kalkulačky** vpravo na liště fází. Okno **Analytická kalkulačka**.

### Kdy kterou kalkulačku použít

Tabulka má skupiny a názvy z pásu.

| Skupina | Kalkulačka | Kód | Kdy použít |
|---|---|---|---|
| **Průřezy a nosníky** | Průřez | `section` | Plocha A, momenty setrvačnosti I_y, I_z, průřezový modul W a jádro průřezu. |
|  | Nosník | `beam` | Nosník o jednom poli (konzola, prostý, vetknutý): reakce, posouvající síly, ohybový moment a průhyb. |
|  | Spojitý nosník | `continuous_beam` | Nosník přes více polí (rovnice tří momentů): reakce, momenty nad podporami a průhyby. |
|  | Zakřivený prut | `curved_beam` | Ohyb silně zakřiveného prutu (háky, oka, rámy) podle Winkler-Bacha. |
|  | Prstenec | `ring` | Tenkostěnný prstenec stlačený dvěma protilehlými silami (Castigliano). |
|  | Krut | `torsion_section` | Tuhost v krutu I_t a smykové napětí (Saint-Venant, Bredt-Batho). |
|  | Ohyb + krut | `beam_torsion` | Kombinované namáhání hřídele ohybem, krutem a osovou silou. |
| **Stabilita** | Vzpěr | `column` | Kritická síla a štíhlost tlačeného prutu (Euler, Tetmajer, EN 1993-1-1). |
| **Spoje** | Šroubový spoj | `bolt_joint` | Předpětí, montážní utahovací moment, provozní síly a bezpečnost šroubu (VDI 2230, EN 1993-1-8). |
|  | Skupina šroubů | `bolt_group` | Rozdělení sil a momentu na skupinu šroubů v jedné rovině (pružnostní metoda). |
|  | Svary | `weld` | Svarová čára nebo skupina svarů namáhaná silami a momenty (EN 1993-1-8, únava). |
|  | Lepený spoj ¹ | `bonded_lap` | Rozdělení smykového a odlupovacího napětí v lepeném spoji (Volkersen, Goland-Reissner). |
|  | Lisovaný spoj ¹ | `press_fit` | Styčný tlak, přenesený moment a dovolená napětí válcového spoje s přesahem (Lamé, DIN 7190-1). |
|  | Zaklapávací spoj ¹ | `snap_fit` | Montážní síla, přetvoření a napětí plastové západky (konzola, Bayer). |
|  | Pero, drážkování ¹ | `key_spline` | Otlačení a smyk těsného pera a drážkovaného spoje (DIN 6892, DIN 5480, ISO 14). |
|  | Čep, kolík ¹ | `pin` | Ohyb, smyk a otlačení čepového a vidlicového spoje (Roloff/Matek). |
|  | Nýty ¹ | `rivet` | Smyk, otlačení a tah nýtového spoje (EN 1993-1-8, dovolená napětí). |
|  | Příruba ¹ | `flange` | Návrh a kontrola přírubového spoje s těsněním (ASME VIII-1, příloha 2). |
| **Desky** | Deska | `plate` | Průhyb a napětí kruhové, mezikruhové a obdélníkové desky pod tlakem nebo silou. |
| **Dynamika** | Frekvence | `natural_frequency` | První vlastní frekvence nosníku, prutu, desky a soustavy pružina-hmota (Dunkerley). |
|  | Tlumení | `damping` | Převod mezi poměrným útlumem, ztrátovým součinitelem, činitelem jakosti Q, šířkou pásma a Rayleighovým tlumením. |
|  | Kritické otáčky ¹ | `critical_speed` | První kritické otáčky rotujícího hřídele s disky (Dunkerley, Rayleigh). |
| **Strojní součásti** | Tření ¹ | `friction` | Nakloněná rovina, pohybový šroub se samosvorností a třecí řemenový převod. |
|  | Pružiny ¹ | `helical_spring` | Válcové tlačné/tažné šroubovité pružiny a talířové pružiny. |
|  | Hřídel ¹ | `shaft` | Statický a únavový posudek osazeného hřídele s vruby (DIN 743). |
|  | Ložiska ¹ | `rolling_bearing` | Základní a modifikovaná trvanlivost v hodinách a otáčkách (ISO 281). |
|  | Únava ² | `fatigue_life` | Poškození podle Minera, Wöhlerova křivka a rainflow z historie nebo spektra. |
| **Materiály** | Tvrdost ¹ | `hardness` | Převod mezi HV, HB, HRC, HRB a odhadem meze pevnosti Rm (ISO 18265). |

- ¹ Volitelný modul `feab-machine`; metody v [jeho dokumentu](../../../modules/feab-machine/docs/cs.md).
- ² Volitelný modul `feab-fatigue`; metody v [jeho dokumentu](../../../modules/feab-fatigue/docs/cs.md).
- Metody a normy ostatních: [průřezy, nosníky, pruty](../../methods/cs/analytic_members.md) a [šrouby, svary, desky](../../methods/cs/analytic_joints.md).

### Postup

1. V pásu klikněte na kalkulačku. Nahoře je název, popis a schéma.
2. **Příklad** vyplní formulář řešeným příkladem. Začněte jím: uvidíte, co pole znamenají a jaký výsledek čekat.
3. Změňte hodnoty. Průřez vyberete kliknutím na náčrtek druhu (I, U, L, T, obdélník, kruh, trubka, uzavřený profil,
   ohýbaný C). Pak zvolte profil EN (IPE, HEA, HEB, HEM, UPE, UPN, L, CHS, SHS, RHS) a velikost, nebo **Vlastní rozměry**.
   Pod výběrem jsou A, I_y, I_z a I_t.
4. **Spočítat**.
5. Vpravo je výsledek:
   - stav: **Spočítáno**, **Spočítáno, ale samokontrola selhala** nebo **Nespočítáno**,
   - tabulka **Veličina / Hodnota / Jednotka**,
   - **Posudky** s pruhy **Využití** (**Účinek** proti **Mez**), nahoře nejvyšší využití,
   - **Průběhy** (například M(x), průhyb), **Poznámky** (meze platnosti, předpoklady).

### Živé schéma

Schéma ukazuje zadané hodnoty a poměry rozměrů a sleduje formulář. Po **Spočítat** ukáže rozhodující hodnotu, obarvenou
podle nejhoršího využití. Změna formuláře výsledek ze schématu smaže.

### Typické chyby

- Výsledek se samokontrolou, která selhala, nepoužívejte. Přečtěte **Poznámky**.
- Kalkulačka platí v mezích svého modelu (štíhlost, tenká stěna, rozsah tabulek). Meze jsou v **Poznámkách**.

## Knihovna materiálů

![Knihovna materiálů s výběrem oceli ČSN](../images/cs/window_material_csn.png)

Knihovna má 314 položek. Z toho 234 jsou české oceli ČSN (157 jakostí), jedna pro každý
[stav tepelného zpracování](#oceli-čsn-a-jejich-stavy).

- **Skupiny:** konstrukční, strojní, nerezové a nástrojové oceli, litiny a lité oceli, hliník, slitiny mědi,
  titan / nikl / hořčík, plasty, ostatní.
- **Ekvivalenty:** EN, W.Nr., ČSN, staré DIN, ASTM / AISI, UNS, JIS a GB.

### Hledání a přidání

1. **Materiály > Knihovna materiálů...**
2. Pole **Hledat: název, W.Nr., ASTM, ČSN, JIS ...**: napište libovolné označení (`1.4301`, `17 240`, `304`, `SUS304`).
   Mezery a háčky se při hledání nepočítají: `12050`, `12 050.6` i `csn 12050` najdou ČSN 12 050.6.
   Rozbalovací seznamy omezí skupinu (**Všechny skupiny**) a normu (**Všechny normy**, **EN a ostatní**,
   **ČSN (oceli se stavy)**).
3. Klik na sloupec seřadí tabulku.
4. Karta **Podrobnosti**: **Označení podle norem**, **Vlastnosti**, **Re / Rm podle normy dané jakosti**, **Zdroj**.
5. **Přidat do projektu**. Materiál dostane jméno podle id knihovny.

### Oceli ČSN a jejich stavy

Každá ocel ČSN 41 xxxxx (odlitky ČSN 42 xxxx) je v knihovně jednou pro každý stav, ke kterému jsou dohledané pevnosti.
Stav je doplňkové číslo za tečkou (Strojnické tabulky):

| Číslo | Stav |
|---|---|
| `.0` | tepelně nezpracováno (stav po tváření za tepla) |
| `.1` | normalizačně žíháno (EN +N) |
| `.2` | žíháno (na odstranění pnutí nebo na rozmezí tvrdosti) |
| `.3` | žíháno naměkko (EN +A) |
| `.4` | kaleno, nebo kaleno a popuštěno při nízké teplotě; austenitické oceli: rozpouštěcí žíhání (EN +AT) |
| `.5` | normalizačně žíháno a popuštěno (EN +NT) |
| `.6` | zušlechtěno na dolní pevnost (EN +QT) |
| `.7` | zušlechtěno na střední pevnost (EN +QT) |
| `.8` | zušlechtěno na horní pevnost (EN +QT) |
| `.9` | jiný stav (např. zušlechtěno na jiné hodnoty, než předepisuje ČSN) |

Příklad: **ČSN 12 050.1** = C45 normalizačně žíhaná, **ČSN 12 050.6** = C45 zušlechtěná na dolní pevnost.

- Karta **Podrobnosti** u oceli ČSN ukáže stav, použití, svařitelnost a tabulku **Stavy oceli (doplňkové číslo ČSN)**
  se všemi stavy dané oceli a jejich R<sub>e</sub>, R<sub>m</sub> a rozměrem. Klik na stav ho vybere. Odkaz
  **Nejbližší jakost EN v knihovně** otevře odpovídající ocel EN.
- Stav v hranatých závorkách, např. **ČSN 12 050 [+QT (EN)]**, nemá hodnoty z materiálového listu ČSN: jsou to
  minimální hodnoty ekvivalentní jakosti podle EN (EN 10025, EN 10083, EN 10088 ...) pro uvedený rozměr.
- Mnoho hodnot ČSN je pro výkovky velkých průřezů (d ≤ 150 až 800 mm), proto jsou nižší než u malých tyčí. Rozměr je
  v tabulce stavů a ve zdroji.
- E, ν, ρ, α, λ, c<sub>p</sub> jsou hodnoty stejného druhu oceli z knihovny; manganová (Hadfieldova), feritická
  chromová litá a dvoufázová ocel mají vlastní hodnoty (zdroj to uvádí).
- Hodnoty pocházejí z veřejných zdrojů (náhledy materiálových listů ČSN 42, výňatky ze Strojnických tabulek, listy
  výrobců a dodavatelů, skripta VUT, ČVUT, ŽU). Pro posudek je ověřte v materiálovém listu nebo v atestu dodavatele.
- Jakosti, pro které se nepodařilo dohledat zaručené minimum (jen typické hodnoty, nebo jen maximum po žíhání naměkko,
  např. většina nástrojových ocelí 19 xxx), v knihovně nejsou. Zadejte je ručně: **Materiály > Nový materiál...**.
- Příkaz MCP / příkazové řádky: `list_materials` s `family="ČSN"`, `add_library_material` s `key="12 050.6"`.

### Materiály s teplotní závislostí

Položky s příponou **-T** (např. `S355J2-T`, `1.4301-T`, `6082-T6-T`, a nádobové oceli `P265GH`, `P355GH`) mají tabulku
vlastností podle teploty (EN 1993-1-2, EN 10088-2, EN 1999-1-2, EN 10028-2). Použijte je u teplotně namáhaných dílů.
Analýza bez teplotního stavu u nich ukáže varování a počítá s hodnotami při referenční teplotě; pro běžné výpočty za
pokojové teploty volte položku bez přípony.

### Srovnání norem

1. **Materiály > Srovnání norem...** (knihovna se otevře na kartě **Porovnat**).
2. **Ctrl** nebo **Shift + klik** vybere víc materiálů.
3. Karta **Porovnat** ukáže materiály vedle sebe: označení podle norem, vlastnosti, Re / Rm podle normy každé ekvivalentní jakosti.

### Na co pozor

- Hodnoty jsou typické pro první návrh. Ekvivalentní jakosti jsou přibližné: ověřte je v normě
  (poznámka dole v okně; celá poznámka v bublině).
- Re a Rm závisí na tloušťce polotovaru. Pro posudek použijte hodnotu pro vaši tloušťku.
- Únavové a teplotní vlastnosti nemá každá jakost. Chybějící doplňte v dialogu materiálu: pravé tlačítko na materiálu ve stromu > **Upravit...**.
