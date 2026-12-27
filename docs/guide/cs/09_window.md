# 9. Okno programu

[Obsah průvodce](../README.md) · Předchozí: [8. Nástroje: nápověda ke každému oknu](08_tools.md)

Co dělá která část hlavního okna.

## Rozložení

![Hlavní okno ve fázi Model](../images/cs/window_model.png)

| Část | Kde | K čemu |
|---|---|---|
| Nabídka | nahoře | **Soubor**, **Úpravy**, **Přidat**, **Materiály**, **Zobrazení**, **Nástroje**, **Nápověda** |
| Lišta fází | pod nabídkou | pět fází; vpravo **Kalkulačky** a **Řešit** |
| Pás nástrojů | pod lištou fází | tlačítka fáze ve skupinách, například ANALÝZA nebo POSUDKY |
| Lišta pohledu | nad 3D pohledem | výběr, barvy, sonda, řez, porovnání |
| Panel **Model** | vpravo | strom projektu; pravé tlačítko na položce otevře její nabídku |
| Panel **Vlastnosti** | vpravo | formulář vybrané položky |
| Panel **Zobrazení výsledku** | vpravo, ve fázi Výsledky | pole, zatěžovací stav, deformace, barvy |
| Panel **Výsledky** | dole | tabulky, **Grafy** a **JSON** |
| Stavový řádek | dole | zprávy, průběh úlohy a **Zrušit** |

Každý panel odepnete nebo zavřete tlačítky v jeho záhlaví. Zpět ho vrátí nabídka **Zobrazení**.

## Formuláře

- **Názvy:** formulář ukazuje běžné názvy. Bublina nad názvem pole vysvětlí a uvede jeho název v příkazech a v souboru
  projektu, například `size` pro **Velikost prvku**. Příručka píše tyto názvy `tímto písmem`.
- **Povinná pole** mají `*`. Chybná hodnota zčervená a chyba je pod polem.
- **Rozšířené nastavení:** formulář nejdřív ukazuje jen základní pole. Ostatní jsou v sekci **Rozšířené nastavení**, mají
  výchozí hodnoty a pro běžnou úlohu je nemusíte měnit. Nadpis sekce říká, kolik hodnot v ní se liší od výchozích. Sekci,
  kterou otevřete, okno u stejného druhu formuláře otevře i příště, až do zavření programu.
- **Souřadný systém** (**Přidat > Souřadný systém**) přichytíte k dílu. Klikněte v modelu na plochu, hranu nebo bod, `Shift` +
  klik přidá další, a pak na **Přichytit k označenému**.
  - Osu z určí první plocha: u rovné plochy směr ven z dílu, u díry a hřídele jejich osa. Osu x určí další plocha nebo hrana.
  - Počátek určí bod. Bez bodu je to u rovné plochy a díry střed díry na té ploše, u tří ploch jejich roh, u kružnice její
    střed a u jedné rovné plochy její těžiště.
  - Osy hned vidíte v modelu: x červená, y zelená, z modrá. Válcový systém má r, t (po obvodu) a z.
  - Uloží se čísla. Když geometrii změníte, přichyťte systém znovu.
- **Čísla:** desetinná čárka platí stejně jako tečka. V seznamu oddělujte hodnoty s čárkou středníkem: `0,5; 1,5`.
- **Použít:** změna platí až po kliknutí na **Použít**. Když dřív vyberete jinou položku, změna čeká u té své a stavový
  řádek to řekne. Výpočet s ní nepočítá a upozorní vás.
- **Během úlohy** jsou strom, formuláře a příkazy, které mění projekt, zamčené. Úloha běží na pozadí.

## Schéma analýzy

![Schéma analýzy](../images/cs/window_schematic.png)

Vlevo je karta **Model** s geometrií, materiály a sítěmi. Vpravo má každá analýza svou kartu: zelená = vyřešená,
oranžová = neaktuální, červená = chyba.

- **Propojení dvou analýz:** přetáhněte zdrojovou kartu na cílovou, nebo pravé tlačítko na cílové > **Propojit z**.
- **Jiná síť analýzy:** přetáhněte řádek sítě na její kartu.
- **Nastavení:** klikněte na řádek nebo na kartu.
- **Smazání vazby:** vyberte ji ve stromu a stiskněte `Delete`.

## Lišta pohledu

| Prvek | K čemu |
|---|---|
| **Plochy**, **Hrany**, **Body** | co vybere kliknutí; `Shift` + klik přidá další |
| **Prvky** (ve stejném seznamu) | kliknutí ukáže jeden prvek sítě |
| **Výběr z vybraných** | uloží vybrané jako pojmenovaný výběr |
| **Díl**, **Plocha**, **Výsledek**, **Kvalita sítě** | co ukazují barvy |
| **Hrany**, **Nastavení** | kreslí hrany sítě; kreslí podpory, zatížení a spoje |
| **Celý model** | ukáže celý model |
| **Sonda** | kliknutím na bod přečtete výsledek |
| **Prvky** | ukáže jednotlivé prvky sítě, viz [Jednotlivé prvky](#jednotlivé-prvky) |
| **Měřit** | kliknutím na dva body změříte vzdálenost |
| **Řez** | rozřízne model rovinou: osa **X**, **Y** nebo **Z**, **Otočit**, posuvník |
| **Porovnat** | ukáže vedle prvního výsledku druhý |

Když je okno úzké, zůstanou z tlačítek vpravo jen ikony; název řekne bublina.

**Osy v levém dolním rohu pohledu** natočí model. Část pod myší se rozsvítí a bublina řekne, co kliknutí udělá:

- písmeno nebo šipka osy: pohled ve směru té osy;
- barevná ploška mezi osami: pohled kolmo na rovinu XY, XZ nebo YZ;
- další kliknutí na totéž: pohled z druhé strany;
- kulička uprostřed: izometrický pohled.

Pohledy ve směru os a jejich klávesy jsou i v nabídce **Zobrazení > Kamera**.

## Jednotlivé prvky

Lišta **Prvky** ukáže uzel nebo prvek sítě přímo v modelu, i když leží uvnitř tělesa. Ukázané prvky mají černé hrany a barvy
výsledku, uzel má růžovou tečku. Zobrazíte je takto:

- **Z tabulky výsledků:** klikněte na řádek v nástrojích **Horká místa**, **Chyba** a dalších, nebo na podtržené číslo uzlu
  v záložce **Extrémy**. Dvojklik místo rovnou přiblíží. Zobrazí se i zatěžovací stav, pole a čas, ke kterým řádek patří.
- **Kliknutím v modelu:** zapněte tlačítko **Prvky** nad modelem a klikněte na prvek. `Shift` + klik vybere nejbližší uzel.
- **Číslem:** zvolte **Uzel** nebo **Prvek** a napište číslo. Lištu otevře i **Zobrazení > Najít uzel nebo prvek...**
- **Nejhorší prvek:** ukáže prvek s nejhorším tvarem, další kliknutí další v pořadí. Stejný prvek nabídne i **Kontrola**
  tlačítkem **Ukázat nejhorší prvek v modelu**.

U uzlu vidíte všechny prvky kolem něj, v seznamu vedle čísla vyberete jen jeden. Text pod čísly říká polohu, díl, velikost a tvar
prvku a hodnoty zobrazeného pole. **Průhledný model** zesvětlí zbytek tělesa, **Přiblížit** natočí a přiblíží model k ukázaným
prvkům. Tlačítko **Prvky** lištu zase zavře.

Čísla patří k jedné síti: po novém síťování spusťte nástroj znovu.

## Výsledky: zobrazení

![Okno ve fázi Výsledky](../images/cs/window_results.png)

- **Výsledek:** **Pole** (napětí, posuv, teplota ...), **Stav** (zatěžovací stav, tvar, kombinace) a **Osy** (globální
  nebo souřadný systém projektu).
- **Deformace:** `deformace x` násobí automatické měřítko; 0 = nedeformovaný. **Nedeformovaný** přidá původní obrys.
- **Barevná škála:**
  - **Automatický rozsah**, nebo vlastní `min` a `max`. Totéž dělají posuvníky **Max** a **Min**: stažením **Max** dolů
    uvidíte napětí pod špičkou.
  - **Špičky** vynechají z rozsahu nejvyšší hodnoty, například **Oříznout 0,5 % špiček**. Ty pak zešednou
    (**Mimo rozsah šedě**).
  - **±0** udělá rozsah souměrný kolem nuly. **Jen povrch** bere rozsah z viditelných uzlů.
  - Počet `pásma` (0 = plynule), barevná mapa, **Obrátit**, umístění **Legendy**, značky **Min/Max**.
- **Filtr hodnot:** **Zobrazit jen od** ... **do** kreslí jen prvky v rozsahu. Hodí se pro hustotu z topologické optimalizace.
- **Obnovit výchozí** vrátí výchozí zobrazení.

Lišta pod pohledem přehrává tvary, časové a zatěžovací kroky: **Přehrát**, opakování, rychlost.

## Výsledky: tabulky

- **Extrémy:** min a max každého pole a uzel maxima.
- **Reakce:** součty pro každou podporu a nerovnováha. Viz [kontrola rovnováhy](05_checking_results.md#rovnováha).
- **Bezpečnost:** největší napětí von Mises a bezpečnost k Re a Rm pro každý díl a stav.
- **Tvary:** frekvence a efektivní hmotnosti, nebo násobky zatížení při vzpěru.
- **Varování** řešiče.

## Porovnání a sonda

![Rovina řezu a porovnání výsledků](../images/cs/window_section_compare.png)

- **Porovnat:** druhou analýzu nebo stav zvolíte v **Porovnat s**. Oba pohledy sdílejí kameru a barvy. U časových výsledků
  ukazuje druhý pohled nejbližší výstupní čas.
- **Sonda:** čte hodnoty v čase, který je na obrázku. Na styku dvou materiálů dává napětí jednoho dílu, kdežto obrázek
  průměr obou. Popisek to pak uvede.

## Opakované otevření

FEAB načte soubor CAD a vytvoří jeho síť jen jednou. Když později otevřete stejný projekt nebo importujete stejný soubor, model
i síť jsou v okně hned, i po novém spuštění programu.

- Obrazy modelů a sítě si FEAB ukládá do `%LOCALAPPDATA%\FEAB\models` (Linux: `~/.cache/FEAB/models`). Složka nezabere víc než 2 GB
  ani víc než čtvrtinu volného místa na disku; nejdřív se maže to, co jste nejdéle nepoužili.
- Změněný soubor CAD, jiné nastavení sítě nebo nová verze síťovače znamená nový model a síť. Starý se nikdy nepoužije.
- Složku můžete kdykoli smazat. Obsahuje tvary vašich modelů: smažte ji, když je nesmí vidět nikdo jiný. Instalátor pro
  Windows ji při odinstalaci FEAB odstraní.
- Proměnná `FEAB_MODEL_CACHE` určí jinou složku; `off` ukládání vypne.
- Výsledky tam nejsou: použijte **Uložit výsledky...**.

## Nabídky

- **Soubor:** nový projekt, otevření a uložení; **Importovat STEP...** a **Nahradit geometrii (STEP)...**;
  **Zabalit pro jiný počítač...**; **Uložit výsledky...** a **Načíst výsledky...**. Exporty: **Snímek obrazovky (PNG)...**,
  **Animace (GIF)...**, **Výsledky (CSV)...** a **Výsledky (VTU, ParaView)...**.
- **Zobrazení:** panely, **Kamera**, **Motiv** (světlý, tmavý), **Velikost ikon** a **Jazyk** (od příštího spuštění).
- **Zobrazení > Velikost ikon > Vlastní rozměry...** mění velikost ikon, výšku a šířku tlačítek v pixelech a zapíná nízký pás nástrojů.
  Změnu vidíte v okně hned. **Zrušit** vrátí původní rozměry.
- **Nápověda:** nápověda k nástrojům, tato příručka, kapitola o materiálech a popis metod.

Šířku a výšku panelů změníte tažením linky mezi nimi. Okno si velikost panelů i svou velikost pamatuje do příštího spuštění.

Soubor projektu výsledky neobsahuje. Když zavíráte neuložené výsledky, které se počítaly déle než 30 s, okno se nejdřív zeptá.

Materiál všech dílů je ve stromu ve skupině **Díly**. Použije ho každý díl, který nemá vlastní.

![Okno nápovědy k nástrojům](../images/cs/window_help_tools.png)
