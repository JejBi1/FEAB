# 5. Jak poznat špatný výsledek

[Obsah průvodce](../README.md) · Předchozí: [4. Kalkulačky a materiály](04_calculators_materials.md) · Další: [6. Automatizace](06_automation.md)

Výpočet bez chybového hlášení ještě neznamená správný výsledek. Projděte tento seznam před každou zprávou.

## Kontrolní seznam

1. Kontrola nastavení bez chyb a s přečtenými varováními.
2. Deformace vypadá fyzikálně (zapněte **Nedeformovaný** obrys, směr posuvu odpovídá zatížení).
3. Rovnováha: součet reakcí = zatížení, **Nerovnováha** malá.
4. Maximum napětí není v singularitě, nebo ho tak neposuzujete.
5. Síť je dost jemná: konvergence nebo odhad chyby.
6. Kvalita sítě bez převrácených a zdeformovaných prvků.
7. Řádová kontrola kalkulačkou ([kapitola 4](04_calculators_materials.md)).

## Singularity

![Ostrý roh (singularita) oproti zaoblení](../images/cs/sketch_singularity.png)

Napětí u ostrého vnitřního rohu, u vetknuté hrany, pod bodovou silou a na hraně podpory roste se zjemněním sítě bez meze.
Taková špička není skutečné napětí.

Jak je poznat a co s nimi:

- **Horká místa** (fáze Výsledky): seznam největších lokálních extrémů. Špička v rohu podpory nebo v bodě síly = singularita.
- **Špičky** > **Oříznout 0,5 % špiček** v panelu **Zobrazení výsledku**: singulární místa zešednou, zbytek dostane celou škálu.
- Posuvník **Max** stáhněte dolů: uvidíte rozložení pod špičkou.
- **Dráha** (dráha a linearizace napětí): membránové a ohybové napětí přes stěnu podle ASME VIII-2 5-A místo špičky.
- **Plasticita** (Neuber / Glinka): lokální pružně plastický odhad špičky nad mezí kluzu.
- V geometrii dejte vnitřním rohům skutečný rádius. Bodovou sílu rozložte na plochu (otisk v síti nebo
  `remote_force`).

Panel **Výsledky** to připomíná: „Špičková napětí u podpor, ostrých vnitřních rohů a osamělých sil jsou singularity ...“.

## Rovnováha

Záložka **Reakce**:

- součty reakcí `Součet Fx / Q`, `Součet Fy`, `Součet Fz` po podporách a stavech,
- **Nerovnováha** = nerovnováha volných stupňů volnosti. Nad 1e-4 panel ukáže červené `CHECK` (jinak `ok`) a souhrn hlásí
  **KONTROLA ROVNOVÁHY SELHALA**.

Porovnejte součet reakcí se zadaným zatížením (síla, tlak × plocha, hmotnost × g). Rozdíl znamená zatížení na jiných
plochách, než chcete, nebo zatížení, které jde přímo do podpory (varování `load_on_support`).
U tepla platí totéž pro tepelné toky.

## Konvergence sítě

Jedna síť neřekne, jestli je dost jemná.

- **Konvergence** (fáze Výsledky, skupina ZJEMNIT; příkaz `convergence`): vyřeší analýzu na `levels` sítích, každá
  `ratio`krát jemnější. Výsledek: Richardsonova extrapolace, pozorovaný řád, GCI. Sledovaná veličina `quantity` v dílu,
  výběru nebo bodě. Varuje, když hodnota se zjemněním roste bez mezí (singularita).
- **Chyba** (odhad chyby Zienkiewicz-Zhu): relativní chyba v energetické normě po stavech a nejhorší prvky.
- **Zjemnit** (zjemnit horká místa): přidá zjemňovací koule na vrcholy von Mises. Pak síťujte a řešte znovu.
- **Adaptivně** (adaptivní zjemnění ZZ): opakuje řešení, odhad a zjemnění do cílové chyby `target`.

Pravidlo: když se posuzovaná hodnota mezi dvěma sítěmi změní o víc než několik procent, síť nestačí.

Tyto nástroje fungují jen na síti tet10.

## Kvalita sítě

- Obarvení **Kvalita sítě** v hlavičce pohledu: nejmenší poměr Jacobiánů prvků u uzlu povrchu.
- Kontrola nastavení: `mesh_inverted` (převrácený prvek, chyba, řešení se nespustí), `mesh_distorted` (poměr Jacobiánů
  pod 0,1, varování), `mesh_poor_shape` (špatný tvar v 1 % prvků nebo víc, varování). Zpráva uvádí nejhorší prvek a jeho
  polohu.
- Náprava: jemnější síť nebo místní zjemnění, `curvature_elements`, `high_order_optimize`, `second_order_linear` = true
  (přímé hrany prvků), odstranění drobných ploch a hran v CAD.

Meze a zdroje: [kernel.md#mesh_quality](../../methods/cs/kernel.md#mesh_quality).

## Varování kontroly nastavení

Hlášení jsou anglicky (zprávy jádra se nepřekládají). Kód je ve výstupu příkazu `check_setup`; okno ukazuje položku a zprávu.

| Kód | Úroveň | Význam | Co udělat |
|---|---|---|---|
| `no_material`, `part_no_material`, `no_default_material` | chyba | díl bez materiálu; víc materiálů bez přiřazení | přiřaďte materiál dílu |
| `material_property` | chyba / varování | chybí E, hustota, k, cp, alpha nebo Re pro tento typ analýzy | doplňte vlastnost materiálu |
| `material_strength` | poznámka | bez Re a Rm není tabulka bezpečnosti | doplňte Re, Rm |
| `no_support` | chyba | bez podpor (teplo: bez odvodu tepla) = singulární úloha | přidejte podporu |
| `mechanism` | varování | podpory drží jen některé směry: tuhý pohyb | doplňte podporu ve volném směru |
| `free_free` | poznámka | modální analýza bez podpor: 6 tuhých tvarů 0 Hz | v pořádku, když to chcete |
| `no_load`, `empty_case` | varování | bez zatížení / prázdný stav: výsledek je nula | přidejte zatížení |
| `no_excitation` | chyba | odezva bez buzení (`sine_base`, `random_base`, `shock_base`; u `harmonic` stačí i síly) | přidejte buzení |
| `selection_empty` | chyba / varování | výběr nemá plochu na síti nebo geometrii | opravte výběr; po změně STEP síťujte znovu |
| `selection_faces` | varování | výběr obsahuje čísla ploch, která geometrie nemá | vyberte plochy znovu |
| `geometry_changed` | varování | soubor geometrie se po výběru ploch přepsal; čísla mohou patřit jiným plochám | nahraďte geometrii tímtéž souborem (`replace_geometry`) |
| `selection_unused` | poznámka | výběr nic nepoužívá | smažte nebo použijte |
| `load_on_support` | varování | zatížení na plochách, které drží podpora: jde rovnou do reakce | přesuňte zatížení |
| `support_overlap` | varování | dvě podpory drží stejné plochy: přeurčení | nechte jednu |
| `duplicate_load` | varování | dvě stejná zatížení na stejném výběru se sčítají | smažte jedno |
| `temperature_table` | varování | teplotní tabulka materiálu se v tomto typu nevyhodnotí | počítejte s konstantami |
| `source_unsolved` | poznámka | zdrojová analýza se vyřeší nejdřív | nic |
| `mesh_inverted`, `mesh_distorted`, `mesh_poor_shape` | viz výše | kvalita sítě | viz výše |

## Ověřovací příkazy

**Nástroje > Ověření a studie**:

- **Ověřovací brána (NAFEMS)** (`verification`): uzavřená řešení a NAFEMS LE1, LE10, T1, FV32 vyřešené celým řetězcem;
  reference, hodnota FEAB, odchylka. Spusťte po instalaci nebo po aktualizaci. Výsledek můžete přidat do zprávy.
- **Křížová kontrola (CalculiX)** (`cross_check`): stejný diskrétní model `static` nebo `modal` vyřešený v CalculiXu a porovnaný
  s vlastním řešičem. Velký rozdíl = chyba nastavení nebo modelu, ne sítě.
- **Konvergence sítě** (`convergence`), **Zjemnit horká místa**, **Adaptivní zjemnění (ZZ)**: viz výše.
- **Reprodukovatelnost a verze** (`reproducibility`): verze FEAB, knihoven a řešičů.
- **Parametrická studie** (`parametric_study`): tabulka sledovaných výsledků přes návrhové body.
- S modulem Nastran: **Exportovat Nastran BDF...** a **Porovnat Nastran OP2...**.

## Typické chyby

- Posouzení podle maxima von Mises ve vetknutí (singularita).
- Hmotnost v kg místo t (bodová hmota, hustota v kg/mm³): hmota je 1000× větší, frekvence vyjdou ~31× nižší (√1000).
- Modální analýza bez hustoty: chyba `material_property`.
- Výsledek se štítkem **NEAKTUÁLNÍ** ve zprávě: model se změnil po výpočtu, řešte znovu.
- Lineární statika daleko nad Re: výsledek je jen pružný odhad (záložka **Bezpečnost**, souhrn „napětí nad Re“).
  Použijte **Plasticita** nebo `nonlinear_static`.
