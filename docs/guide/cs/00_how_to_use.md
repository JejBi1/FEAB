# 0. Návod na použití FEAB

[Obsah průvodce](../README.md) · Další: [1. Instalace a spuštění](01_install.md)

FEAB počítá napětí, kmitání, stabilitu a teplotu dílů a sestav metodou konečných prvků. Rychlou odpověď bez sítě dá
28 kalkulaček.

## Pět fází práce

![Pět fází práce v programu FEAB](../images/cs/sketch_workflow.png)

Postupujte zleva doprava po záložkách v horní části okna:

| Fáze | Co v ní děláte |
|---|---|
| **1. Schéma analýzy** | Vidíte projekt jako karty. Propojujete analýzy, například statiku se vzpěrem. |
| **2. Model** | Načtete geometrii z CAD, přiřadíte materiály, vyberete plochy a vytvoříte síť. |
| **3. Sestava** | Spojíte díly: kontakt, šrouby, svary, pevně spojené plochy. |
| **4. Nastavení** | Přidáte analýzu, podpory a zatížení. Potom **Kontrola** a **Řešit**. |
| **5. Výsledky** | Prohlédnete výsledky, posoudíte je a zapíšete zprávu. |

**Kalkulačky** a **Řešit** jsou vždy vpravo od záložek.

## Kde začít

| Chcete | Čtěte |
|---|---|
| nainstalovat FEAB a otevřít ukázku | [1. Instalace a spuštění](01_install.md) |
| spočítat první díl krok za krokem | [2. První výpočet](02_first_analysis.md) |
| spočítat teplo, kmitání, vzpěr, kontakt, rám ... | [3. Typické úlohy](03_typical_tasks.md) |
| odhadnout nosník, šroub nebo hřídel bez modelu | [4. Kalkulačky a materiály](04_calculators_materials.md) |
| poznat, zda výsledku věřit | [5. Jak poznat špatný výsledek](05_checking_results.md) |
| zjistit, co dělá tlačítko nebo panel | [9. Okno programu](09_window.md) |

## Jednotky

FEAB používá všude stejné jednotky:

- délka mm, síla N, napětí MPa, hmotnost t (tuna), čas s,
- hustota t/mm³ (ocel 7,85e-9), tíhové zrychlení 9810 mm/s²,
- teplota °C, výkon W, tepelný tok W/m², tepelná vodivost W/(m K), měrná tepelná kapacita J/(kg K).

## Zkratky

| Klávesa nebo myš | Akce |
|---|---|
| Tažení, kolečko | Otáčení nebo posun modelu, přiblížení |
| Klik, `Shift` + klik | Výběr plochy, hrany nebo bodu; přidání nebo odebrání dalšího |
| `F` | **Celý model**: ukáže celý model |
| `Ctrl+0` | **Izometrie** |
| `Ctrl+1`, `Ctrl+2`, `Ctrl+3` | Pohled ve směru X, Y, Z |
| `Ctrl+Z`, `Ctrl+Y` | **Zpět**, **Znovu** |
| `Ctrl+N`, `Ctrl+O`, `Ctrl+S` | Nový projekt, otevřít, uložit |

## Nápověda v programu

- Najeďte na název pole: vysvětlí ho bublina.
- Klikněte v nástroji na **Nápověda**: ukáže postup a všechna pole.
- Nabídka **Nápověda** otevře popis všech nástrojů, tuto příručku, kapitolu o materiálech a popis metod.
