# 0. Návod na použití FEAB

[Obsah průvodce](../README.md) · Další: [1. Instalace a spuštění](01_install.md)

Praktický přehled, jak v programu FEAB pracovat od prvního otevření až po ověřený výsledek a protokol.

## Základní princip a jednotky

FEAB spojuje pevnostní a tepelné výpočty metodou konečných prvků (MKP) s 28 analytickými kalkulačkami a databází materiálů (EN i ČSN).

- **Jednotky v celém programu:** délky `mm`, síly `N`, napětí `MPa`, hmotnost `t` (tuna), čas `s`, hustota `t/mm³` (ocel `7,85e-9`), gravitace `9810 mm/s²`.
- **Teplo:** teplota `°C`, výkon `W`, tepelný tok `W/m²`, tepelná vodivost `W/(m·K)`, měrná tepelná kapacita `J/(kg·K)`.

## Pět fází práce v horní liště

![Pět fází práce v programu FEAB](../images/cs/sketch_workflow.png)

Postupujte zleva doprava po záložkách pod hlavní nabídkou:

| Fáze | Co v ní děláte |
|---|---|
| **1. Schéma analýzy** | Přehled projektu v kartách (Model, sítě, analýzy). Přetažením karet propojujete analýzy (např. statika → modální analýza nebo vzpěr). |
| **2. Model** | Import CAD geometrie (`STEP`, `IGES`, `BREP`), přiřazení materiálu (knihovna EN/ČSN), tvorba výběrů ploch/hran/bodů, souřadných systémů a generování sítě. |
| **3. Sestava** | Definice spojů mezi díly: kontakty (s třením nebo přesahem), předepjaté šrouby, svary a pevné spojení nenavazujících sítí. |
| **4. Nastavení** | Výběr typu analýzy, přidání podpor, zatížení, tepelných podmínek, sond a spuštění **Kontroly** nastavení před výpočtem. |
| **5. Výsledky** | Prohlížení polí (`von Mises`, posuvy `|U|`, reakce), změna měřítka deformace, rovina řezu, porovnání dvou výsledků vedle sebe, posudky (šrouby, svary, ocel, únava, trhliny) a tvorba protokolu. |

Vpravo na liště fází jsou vždy dostupná dvě tlačítka: **Kalkulačky** (analytické výpočty bez sítě) a **Řešit** (spustí aktivní analýzu).

## Ovládání 3D pohledu a zkratky

| Ovládání / zkratka | Akce |
|---|---|
| Tažení myší (otáčení / posun / kolečko) | Otáčení modelu, posun pohledu, přiblížení a oddálení |
| Klik na plochu / hranu / bod | Výběr prvku podle zvoleného režimu v liště pohledu (**Plochy / Hrany / Body**) |
| `Shift + klik` | Přidání nebo odebrání další plochy/hrany/bodu do výběru |
| `F` | Přiblížení na celý model (**Celý model**) |
| `Ctrl+0` | Izometrický pohled (**Izometrie**) |
| `Ctrl+1` / `Ctrl+2` / `Ctrl+3` | Pohled ve směru osy X / Y / Z |
| `Ctrl+Z` / `Ctrl+Y` | **Zpět** / **Znovu** |
| `Ctrl+N` / `Ctrl+O` / `Ctrl+S` | Nový projekt / Otevřít / Uložit |

## Pracovní postup krok za krokem

![Úvodní stránka programu FEAB](../images/cs/window_start.png)

1. **Otevřete projekt nebo ukázku.** Na úvodní stránce klikněte na **Importovat STEP...** nebo otevřete ukázku.
2. **Přiřaďte materiál.** Otevřete **Materiály > Knihovna materiálů...**, vyhledejte jakost EN nebo ČSN (např. `S355J2`, `12 050.6`) a klikněte na **Přidat do projektu**.
3. **Vytvořte výběry.** V režimu **Plochy** vyberte plochy (`Shift + klik` přidá další). Klikněte na **Výběr z vybraných**, zadejte název a klikněte na **Použít**.
4. **Zasíťujte model.** Ve fázi **Model** klikněte na **Síť** (výchozí je `tet10`).
5. **Nastavte analýzu.** Ve fázi **Nastavení** přidejte analýzu (např. `static`), podpory (`fixed`) a zatížení (`force`, `pressure`).
6. **Zkontrolujte a řešte.** Klikněte na **Kontrola** a pak na **Řešit**.
7. **Ověřte výsledek.** Zkontrolujte tabulku **Reakce**, deformovaný tvar a rozložení napětí.
8. **Vyhodnoťte a exportujte.** Použijte **Sondu**, **Měřit**, **Řez**, **Porovnat** nebo posudky a uložte zprávu (PDF, DOCX, HTML) či data (CSV, VTU, PNG, GIF).

## Kdy použít kalkulačky a kde hledat nápovědu

- **Rychlý návrh a křížová kontrola:** před stavbou 3D modelu nebo pro ověření MKP výsledku otevřete **Kalkulačky** (28 inženýrských výpočtů pro nosníky, spoje, hřídele, pružiny, ložiska, únavu a desky). Každá kalkulačka má tlačítko **Příklad** se vzorovým zadáním.
- **Nápověda přímo v oknech:** každý dialog nástroje má nahoře stručný popis a tlačítko **Nápověda**, které rozbalí podrobný návod a popis všech polí.
- **Nabídka Nápověda:** nabízí přehled nástrojů (**Nástroje...**), tuto příručku (**Uživatelská příručka**), návod k materiálům ČSN/EN (**Knihovna materiálů**) a technickou teorii řešičů (**Metody a teorie**).
