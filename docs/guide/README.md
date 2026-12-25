# FEAB user guide / Uživatelská příručka FEAB

A practical step-by-step guide for engineers: how to install FEAB, set up and solve an analysis, check the result and
write the report. The theory of every method is in [docs/methods](../methods/README.md).

Praktický návod krok za krokem pro inženýry: instalace, sestavení a řešení analýzy, kontrola výsledku a zpráva.
Teorie každé metody je v [docs/methods](../methods/README.md).

| Chapter / Kapitola | Česky | English |
|---|---|---|
| 0. How to use FEAB / Návod na použití FEAB | [cs/00_how_to_use.md](cs/00_how_to_use.md) | [en/00_how_to_use.md](en/00_how_to_use.md) |
| 1. Install and start / Instalace a spuštění | [cs/01_install.md](cs/01_install.md) | [en/01_install.md](en/01_install.md) |
| 2. First analysis step by step / První výpočet krok za krokem | [cs/02_first_analysis.md](cs/02_first_analysis.md) | [en/02_first_analysis.md](en/02_first_analysis.md) |
| 3. Typical tasks / Typické úlohy | [cs/03_typical_tasks.md](cs/03_typical_tasks.md) | [en/03_typical_tasks.md](en/03_typical_tasks.md) |
| 4. Calculators and the material library / Kalkulačky a knihovna materiálů | [cs/04_calculators_materials.md](cs/04_calculators_materials.md) | [en/04_calculators_materials.md](en/04_calculators_materials.md) |
| 5. How to spot a wrong result / Jak poznat špatný výsledek | [cs/05_checking_results.md](cs/05_checking_results.md) | [en/05_checking_results.md](en/05_checking_results.md) |
| 6. Automation: MCP and CLI / Automatizace: MCP a příkazová řádka | [cs/06_automation.md](cs/06_automation.md) | [en/06_automation.md](en/06_automation.md) |
| 7. Solving on another computer / Výpočet na jiném počítači | [cs/07_remote.md](cs/07_remote.md) | [en/07_remote.md](en/07_remote.md) |
| 8. Tools: help for each window / Nástroje: nápověda ke každému oknu | [cs/08_tools.md](cs/08_tools.md) | [en/08_tools.md](en/08_tools.md) |
| 9. Program window / Okno programu | [cs/09_window.md](cs/09_window.md) | [en/09_window.md](en/09_window.md) |

Chapter 3 covers / Kapitola 3 obsahuje: thermal stress (heat → statics, temperature-dependent materials), modal analysis and
the responses (harmonic, random vibration, shock), buckling, nonlinear statics (plasticity, contact, preloaded bolts),
welds and bolts, fatigue, cracks, shells, frames, 2D / axisymmetry, hex20 meshes, topology optimization, dynamics over time.

## Rules of this guide / Pravidla příručky

- The names of menus, buttons and fields in **bold** are those the window shows (Czech in `feab/ui/i18n.py` and
  `feab/ui/field_labels.py`). The names in `code` are those of the commands and of the project file; the tooltip of a field
  shows them.
- Both languages have the same files, the same sections and the same facts. A change in one language goes into the other.
- Writing style: ASD-STE100 principles (short sentences, active voice, imperative mood for procedures, one instruction per
  step, consistent terminology).
- Units: mm, N, MPa, t, s; heat in °C, W, W/m², W/(m K), J/(kg K).

- Názvy nabídek, tlačítek a polí psané **tučně** jsou ty, které okno ukazuje (česky `feab/ui/i18n.py`
  a `feab/ui/field_labels.py`). Názvy v `kódu` jsou z příkazů a ze souboru projektu; bublina pole je ukazuje.
- Obě jazykové verze mají stejné soubory, stejné oddíly a stejná fakta. Změnu v jednom jazyce udělejte i ve druhém.
- Styl psaní: zásady ASD-STE100 (krátké jednoznačné věty, činný rod, rozkazovací způsob v postupech, jeden pokyn na krok,
  jednotná terminologie).
- Jednotky: mm, N, MPa, t, s; teplo ve °C, W, W/m², W/(m K), J/(kg K).
