# 9. Okno programu

[Obsah průvodce](../README.md) · Předchozí: [8. Nástroje: nápověda ke každému oknu](08_tools.md)

Přehled všech částí hlavního okna, nabídek, ovládání 3D pohledu, řezu, porovnání výsledků a nápovědy.

## Rozložení okna

![Hlavní okno ve fázi Model](../images/cs/window_model.png)

Okno má šest částí:

1. **Lišta nabídek** nahoře: **Soubor**, **Úpravy**, **Přidat**, **Materiály**, **Zobrazení**, **Nástroje**, **Nápověda**.
2. **Lišta fází**: přepíná pracovní kroky (**Schéma analýzy**, **Model**, **Sestava**, **Nastavení**, **Výsledky**). Vpravo jsou
   tlačítka **Kalkulačky** a **Řešit**.
3. **Pás nástrojů** pod lištou fází: mění se podle zvolené fáze a nabízí příslušné příkazy.
4. **Hlavní plocha**: buď 3D pohled, schéma analýz, nebo úvodní stránka.
5. **Postranní a spodní panely**: vpravo **Model** (strom projektu), **Vlastnosti** (formulář vybrané položky) a **Zobrazení
   výsledku**; dole **Výsledky** (tabulky extrémů, reakcí, bezpečnosti, **Grafy**, **JSON**). Každý panel lze tlačítkem v záhlaví
   odepnout do samostatného okna nebo zavřít a znovu zapnout v nabídce **Zobrazení**.
6. **Stavový řádek** dole: hlášení, stav úlohy a při delším výpočtu nebo síťování tlačítko **Zrušit**.

**Zadávání čísel:** desetinná čárka platí stejně jako tečka (`2,5` = `2.5`). V seznamu čísel oddělujte hodnoty s čárkou
středníkem (`0,5; 1,5`); zápis se dvěma významy okno odmítne. Hodnotu mimo povolený rozsah okno nezmění, označí ji červeně.

**Úpravy bez Použít:** když změníte formulář v panelu **Vlastnosti** a vyberete jinou položku, změny nepropadnou. Čekají
u své položky a stavový řádek to řekne. Výpočet s nimi nepočítá, před spuštěním na ně upozorní.

**Během výpočtu** jsou strom, schéma, nabídky měnící projekt a otevřená okna nástrojů zamčené. Dlouhé nástroje (konvergence,
adaptivní zjemnění, parametrická studie, ověření, křížová kontrola) běží na pozadí; průběh a **Zrušit** jsou ve stavovém řádku.

**Výchozí materiál** všech dílů se nastaví po kliknutí na skupinu **Díly** ve stromu. Prázdný materiál u dílu jeho vlastní
přiřazení odebere. **Vazbu** mezi analýzami smažete ve stromu klávesou `Delete` nebo z kontextové nabídky.

## Schéma analýzy

![Schéma analýzy](../images/cs/window_schematic.png)

Ve fázi **Schéma analýzy** vidíte přehled projektu jako karty:

- Vlevo karta **Model** (geometrie, materiály, sítě). Kliknutím otevřete příslušnou akci nebo nastavení.
- Napravo karty jednotlivých analýz se stavem (zeleně vyřešeno, oranžově k přepočtu, červeně chyba).
- **Propojení analýz**: přetáhněte zdrojovou kartu na cílovou (nebo pravé tlačítko na cílové kartě > **Propojit z**).
- **Přiřazení sítě**: přetáhněte řádek sítě na kartu analýzy nebo použijte kontextovou nabídku karty.

## 3D pohled, výběry a kamera

Nad 3D pohledem je lišta nástrojů pohledu:

- **Výběr** (**Plochy**, **Hrany**, **Body**): určuje, co vybere kliknutí v modelu (`Shift + klik` přidá další). Tlačítko
  **Výběr z vybraných** uloží označené plochy/hrany/body jako pojmenovaný výběr do stromu.
- **Obarvení** (**Díl**, **Plocha**, **Výsledek**, **Kvalita sítě**): přepíná zbarvení 3D scény.
- **Hrany**: zapne nebo vypne hrany sítě/geometrie.
- **Nastavení**: zobrazí nebo skryje ikony podpor, zatížení a spojů přímo na modelu.
- **Celý model** (`F`): přiblíží model na celé okno.
- **Sonda**: kliknutím na model odečte hodnotu výsledku v daném místě.
- **Měřit**: kliknutím na dva body změří vzdálenost v mm.
- **Řez**: zapne rovinu řezu 3D modelem.
- **Porovnat**: otevře vedle sebe druhý synchronizovaný pohled.

### Kamera

Nabídka **Zobrazení > Kamera** (a klávesové zkratky):

- **Celý model** (`F`)
- **Izometrie** (`Ctrl+0`)
- **Pohled ve směru X** (`Ctrl+1`), **Pohled ve směru Y** (`Ctrl+2`), **Pohled ve směru Z** (`Ctrl+3`)

## Zobrazení výsledku, legenda a filtr hodnot

![Okno ve fázi Výsledky](../images/cs/window_results.png)

Ve fázi **Výsledky** se otevře panel **Zobrazení výsledku** a spodní panel **Výsledky**:

- **Výsledek**: volba pole (**Pole**, např. `von Mises [MPa]`, `|U| [mm]`), zatěžovacího stavu (**Stav**) a souřadného systému (**Osy**).
- **Deformace**: měřítko deformace a přepínač **Nedeformovaný** (přidá obrys původního tvaru).
- **Barevná škála**: **Automatický rozsah**, **±0** (symetrický rozsah kolem nuly), **Jen povrch**, oříznutí **Špičky**, ruční meze **min / max** a posuvníky, počet pásem, barevná paleta (**Duha** ...), **Obrátit**, **Mimo rozsah šedě**, umístění **Legenda** a značky **Min/Max**.
- **Filtr hodnot**: zaškrtnutím **Zobrazit jen od** ... **do** zobrazíte jen prvky v zadaném intervalu hodnot (vhodné zejména pro topologickou optimalizaci s hustotou od 0,5).
- **Obnovit výchozí**: vrátí nastavení škály a filtru do výchozího stavu.
- **Animace**: lišta pod 3D pohledem (**Přehrát**, opakování, rychlost) přehrává kroky času, vlastní tvary nebo nelineární dráhu.

## Rovina řezu a porovnání dvou výsledků

![Rovina řezu a porovnání výsledků](../images/cs/window_section_compare.png)

- **Řez**: pod lištou pohledu se zobrazí lišta **Rovina řezu** s volbou osy (**X**, **Y**, **Z**), přepínačem **Otočit** a posuvníkem polohy řezu.
- **Porovnat**: rozdělí 3D plochu na dva pohledy vedle sebe. V druhém pohledu zvolíte jinou analýzu nebo jiný zatěžovací stav (**Porovnat s**); oba pohledy sdílejí kameru a barevnou škálu. U časových výsledků ukazuje druhý pohled nejbližší výstupní čas.
- **Sonda** čte hodnoty v čase, který je na obrázku. Na styku dvou materiálů dává sonda napětí jednoho dílu, kdežto obrázek
  průměr obou; popisek sondy to v takovém místě uvede.

## Nabídky Soubor, Úpravy, Zobrazení a Nápověda

- **Soubor**: **Nový** (`Ctrl+N`), **Otevřít...** (`Ctrl+O`), **Otevřít nedávný**, **Uložit** (`Ctrl+S`), **Uložit jako...** (`Ctrl+Shift+S`), **Importovat STEP...**, **Nahradit geometrii (STEP)...**, **Zabalit pro jiný počítač...**, **Uložit výsledky...**, **Načíst výsledky...**, **Úvodní stránka** a exporty (soubor projektu výsledky neobsahuje; na neuložené výsledky, které se počítaly déle než 30 s, se okno před zavřením zeptá):
  - **Snímek obrazovky (PNG)...** – uloží 3D pohled včetně legendy a popisků,
  - **Animace (GIF)...** – uloží animaci do GIF nebo sady PNG snímků,
  - **Výsledky (CSV)...** – export tabulek výsledků do CSV,
  - **Výsledky (VTU, ParaView)...** – export objemové sítě s poli pro ParaView.
- **Úpravy**: **Zpět** (`Ctrl+Z`) a **Znovu** (`Ctrl+Y`).
- **Zobrazení**: zapínání a vypínání panelů (**Model**, **Vlastnosti**, **Výsledky**), **Kamera**, **Motiv** (Světlý / Tmavý), **Velikost ikon** (Malé / Střední / Velké) a **Jazyk** (platí od příštího spuštění).
- **Nápověda**:
  - **Nástroje...** – okno s popisem, postupem a parametry všech nástrojů,
  - **Uživatelská příručka** – otevře tuto příručku,
  - **Knihovna materiálů (ČSN, EN ...)** – otevře kapitolu o materiálech a ocelích ČSN,
  - **Metody a teorie** – otevře technickou dokumentaci řešičů a norem.

![Okno nápovědy k nástrojům](../images/cs/window_help_tools.png)

![Knihovna materiálů s ocelí ČSN](../images/cs/window_material_csn.png)
