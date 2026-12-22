"""Help of the tools of the menu Tools and of the ribbon of the results (the dialogs of `feab.ui.tools_dialog`).

One text per tool and language (Markdown): what the tool does, what it needs, the steps, how to read the result and what
to look out for. The table of the fields is made from the schema of the dialog (titles and descriptions; Czech from
`feab/ui/data/cs.json`), so it cannot get out of step with the form. The same texts make the chapter 8 of the user guide:
`python -m feab.ui.tool_help` writes docs/guide/<lang>/08_tools.md (a test checks that the files are up to date).
"""
from __future__ import annotations

import re
from pathlib import Path

LANGS = ("cs", "en")

# the groups of the menu Tools (and of the help window)
GROUPS: list[tuple[str, list[str]]] = [
    ("Model Setup", ["set_case_category", "add_combination", "remove_combination", "set_memory_budget"]),
    ("Post-processing", ["hotspots", "path_results", "section_force", "error_estimate", "plasticity_assessment",
                         "en1990_combinations", "envelope"]),
    ("Assessments", ["margins", "assess_bolts", "bolt_margins", "assess_welds", "steel_check", "crack_assessment",
                     "sine_assessment"]),
    ("Verification & Study", ["cross_check", "verification", "reproducibility", "convergence", "refine_hot_spots",
                              "adapt_mesh", "parametric_study"]),
]

# cmd -> {lang: (summary, body)}; the body is Markdown with the sections of the template below
HELP: dict[str, dict[str, tuple[str, str]]] = {
    "hotspots": {
        "cs": ("Najde místa s největšími (nebo nejmenšími) hodnotami výsledku – lokální extrémy, ne jen jedno globální maximum.",
               """### K čemu
Rychlý přehled, kde je model nejvíc namáhaný. Vypíše několik lokálních extrémů pole (von Mises, posuv ...) i s polohou,
dílem a podílem z globálního extrému.

### Co potřebuje
Vyřešenou aktuální analýzu s uzlovými výsledky.

### Postup
1. Vyberte **Analýzu**. **Zatěžovací stav** nechte prázdný: vezme se stav s globálním extrémem.
2. **Počet míst** = kolik extrémů chcete. **Nejmenší vzdálenost** brání tomu, aby všechna místa ležela v jednom vrubu
   (0 = 5 % velikosti modelu).
3. **Největší hodnoty** vypnuté = hledají se minima (např. nejzápornější hlavní napětí).
4. Volitelně **Jen díly** (názvy oddělené čárkou) a **Vynechat u** (výběry, např. rozhraní s tuhým dílem nebo podporu)
   s **Šířkou pásu**: místa na těchto plochách a v pásu kolem nich se nehledají.
5. **Spustit**.

### Výsledek
Tabulka: pořadí, souřadnice x, y, z [mm], hodnota, podíl z extrému a díl.

### Pozor
Maxima napětí u podpor, ostrých rohů a bodových sil jsou **singularity**: se zjemněním sítě rostou nade všechny meze.
Ověřte je nástrojem **Konvergence sítě** (bod v místě extrému), nebo je vynechte polem **Vynechat u**. Membránové
a ohybové napětí přes tloušťku dá **Dráha a linearizace napětí**."""),
        "en": ("Finds the places with the largest (or smallest) values of a result: local extremes, not only the global one.",
               """### Purpose
A quick view of where the model has the highest load. It lists local extremes of a field (von Mises, displacement ...)
with position, part and the share of the global extreme.

### Needs
A solved analysis that is up to date, with nodal results.

### Steps
1. Select the **Analysis**. Keep **Load case** empty: the case with the global extreme is used.
2. **Number of spots** = how many extremes. **Smallest distance** prevents that all spots are in one notch
   (0 = 5 % of the model size).
3. **Largest values** off = minima (for example the most negative principal stress).
4. Optionally **Only parts** (names separated by commas) and **Leave out near** (selections, for example the interface
   with a rigid part or a support) with a **Band width**: no spots on these faces and in the band around them.
5. **Run**.

### Result
Table: rank, coordinates x, y, z [mm], value, share of the extreme and part.

### Caution
Stress maxima at supports, sharp corners and point loads are **singularities**: they increase with each mesh refinement.
Check them with **Mesh Convergence** (a point at the extreme), or leave them out with **Leave out near**. The
membrane and bending stress through the thickness come from **Path & Stress Linearization**."""),
    },
    "path_results": {
        "cs": ("Výsledky podél přímé dráhy mezi dvěma body a linearizace napětí (membránové, ohybové a špičkové napětí podle ASME VIII-2).",
               """### K čemu
- průběh napětí nebo posuvu přes stěnu, podél hrany, napříč vrubem (graf),
- **linearizace napětí** pro posouzení tlakových nádob a svarů: napětí na dráze rozloží na membránové (střední),
  ohybové (lineární) a špičkové (zbytek).

### Co potřebuje
Vyřešenou analýzu se sítí z objemových prvků (tet10).

### Postup
1. **Počáteční bod** a **Koncový bod** v mm. Souřadnice odečtete nástrojem **Sonda** nebo **Měřit** v pohledu.
   Pro linearizaci volte body na obou površích stěny, dráhu kolmo na stěnu.
2. **Body** = počet bodů na dráze (lichý počet: Simpsonovo pravidlo, 21 až 41 stačí).
3. **Spustit**. Karta **Graf** ukáže průběh polí po délce s [mm].

### Výsledek
Hodnoty polí v bodech dráhy, u statiky i membránové, ohybové a špičkové napětí s ekvivalenty von Mises a Tresca na
obou koncích.

### Pozor
Bod mimo síť (dál než 5 % velikosti prvku) je chyba. Dráhu nevolte přes singularitu (ostrý roh)."""),
        "en": ("Results along a straight path between two points, and stress linearization (membrane, bending, peak by ASME VIII-2).",
               """### Purpose
- the stress or displacement through a wall, along an edge, across a notch (plot),
- **stress linearization** for pressure vessels and welds: the stress on the path is split into membrane (mean),
  bending (linear) and peak (the rest).

### Needs
A solved analysis with a solid (tet10) mesh.

### Steps
1. **Start point** and **End point** in mm. Read the coordinates with **Probe** or **Measure** in the view.
   For linearization, put the points on the two surfaces of the wall, the path normal to the wall.
2. **Points** = number of points on the path (odd: Simpson rule; 21 to 41 is sufficient).
3. **Run**. The tab **Plot** shows the fields along the length s [mm].

### Result
The field values at the path points; for statics also membrane, bending and peak stress with the von Mises and Tresca
equivalents at the two ends.

### Caution
A point outside the mesh (more than 5 % of the element size) is an error. Do not put the path through a singularity."""),
    },
    "section_force": {
        "cs": ("Síla a moment přenášené řezem modelu (rovina bodem a normálou) – vnitřní síly jako u prutu.",
               """### K čemu
Kontrola rovnováhy, návrh spoje, převzetí vnitřních sil do ručního výpočtu (normálová síla, posouvající síla, ohybový a
krouticí moment v řezu).

### Co potřebuje
Vyřešenou statickou analýzu.

### Postup
1. **Bod řezu** = bod roviny řezu, momenty se počítají k němu.
2. **Normála řezu** = směr kolmý na rovinu. Kladná strana je na straně normály.
3. **Zatěžovací stavy**: prázdné = všechny.
4. **Spustit**.

### Výsledek
Pro každý stav síla a moment, kterými působí záporná strana na kladnou, normálová síla N (> 0 tah), posouvající síla,
krut a ohybový moment.

### Pozor
Pružiny, tuhé plochy a šrouby přes řez se nezapočítají (jejich síly nejsou síly prvků)."""),
        "en": ("Force and moment through a cut of the model (a plane by a point and a normal): internal forces as for a beam.",
               """### Purpose
A check of the equilibrium, the design of a joint, internal forces for a hand calculation (normal force, shear,
bending and torsion moment in the cut).

### Needs
A solved static analysis.

### Steps
1. **Point of the cut** = a point of the cut plane; the moments are about it.
2. **Normal of the cut** = the direction normal to the plane. The positive side is on the side of the normal.
3. **Load cases**: empty = all.
4. **Run**.

### Result
Per case the force and moment of the negative side on the positive side, normal force N (> 0 tension), shear, torsion
and bending moment.

### Caution
Springs, rigid faces and bolts across the cut are not counted (their forces are not element forces)."""),
    },
    "error_estimate": {
        "cs": ("Odhad chyby diskretizace (Zienkiewicz-Zhu): jak moc výsledek závisí na hustotě sítě a kde síť zjemnit.",
               """### K čemu
Jedním výpočtem zjistíte, zda je síť dost jemná, a kde je chyba největší.

### Co potřebuje
Vyřešenou statickou analýzu.

### Výsledek
- **eta** = globální relativní chyba v energetické normě (do 5 % dobré, nad 10 % zjemnit),
- seznam prvků s největším indikátorem **eta_e** (1 = průměrný podíl chyby; zjemněte, kde eta_e >> 1), těžiště a díl.

### Pozor
Lokální špička v singularitě (vnitřní ostrý roh, bodová síla, okraj podpory) zjemněním nezmizí. Pro automatické zjemnění
použijte **Adaptivní zjemnění (ZZ)**."""),
        "en": ("Estimate of the discretization error (Zienkiewicz-Zhu): how much the result depends on the mesh, and where to refine.",
               """### Purpose
One solve tells you if the mesh is fine enough, and where the error is largest.

### Needs
A solved static analysis.

### Result
- **eta** = global relative error in the energy norm (below 5 % good, above 10 % refine),
- the elements with the largest indicator **eta_e** (1 = an average share of the error; refine where eta_e >> 1),
  their centroid and part.

### Caution
A local peak at a singularity (re-entrant corner, point load, support edge) does not go away with refinement. For an
automatic refinement use **Adaptive Refinement (ZZ)**."""),
    },
    "plasticity_assessment": {
        "cs": ("Lokální pružně-plastické napětí a přetvoření ve špičkách lineárního výpočtu (Neuber a Glinka).",
               """### K čemu
Lineární výpočet ukáže ve vrubu napětí nad mezí kluzu. Tento nástroj odhadne skutečné (plastické) napětí a přetvoření
bez nelineárního výpočtu.

### Co potřebuje
Vyřešenou lineární statiku. Materiál dílu musí mít **Re** (a případně **plastic_Et** nebo **plastic_curve**).

### Postup
1. **Zatěžovací stav**: prázdné = všechny.
2. **Počet špiček** na stav.
3. **Dovolené přetvoření**: např. 0,05 = 5 %; 0 = bez posudku.

### Výsledek
Pro každou špičku elastické napětí, napětí a přetvoření podle Neubera (horní odhad) a Glinky (dolní odhad).

### Pozor
Pravidla platí jen pro **malou plastickou zónu**. Díl s velkou oblastí nad mezí kluzu je ve výsledku označen: tam
spočítejte nelineární statiku."""),
        "en": ("Local elastic-plastic stress and strain at the peaks of a linear result (Neuber and Glinka).",
               """### Purpose
A linear result shows a stress above the yield in a notch. This tool estimates the real (plastic) stress and strain
without a nonlinear solve.

### Needs
A solved linear static analysis. The material of the part must have **Re** (and optionally **plastic_Et** or
**plastic_curve**).

### Steps
1. **Load case**: empty = all.
2. **Number of peaks** per case.
3. **Allowed strain**: for example 0.05 = 5 %; 0 = no check.

### Result
Per peak the elastic stress, the stress and strain by Neuber (upper estimate) and by Glinka (lower estimate).

### Caution
The rules apply to a **small plastic zone** only. A part with a large zone above the yield is marked in the result:
solve a nonlinear static analysis there."""),
    },
    "en1990_combinations": {
        "cs": ("Vytvoří kombinace zatížení podle EN 1990 (MSÚ 6.10, MSP charakteristická, častá, kvazistálá) z kategorií zatěžovacích stavů.",
               """### K čemu
Automatické kombinace pro stavební konstrukce místo ručního zadávání.

### Co potřebuje
Statickou analýzu, jejíž zatěžovací stavy mají kategorii: **Nástroje > Nastavení modelu > Kategorie zatěžovacího stavu...**
(stálé G, proměnné Q s třídou součinitelů psi, mimořádné A).

### Postup
1. Nastavte kategorii každého stavu.
2. Zvolte **Výraz MSÚ**: 6.10, nebo 6.10ab (méně příznivý z 6.10a a 6.10b).
3. Součinitele **gamma** podle národní přílohy (ČR: gamma_G = 1,35, gamma_Q = 1,5).
4. **Spustit**. Vytvořené kombinace nahradí dřívější vytvořené (vlastní kombinace zůstanou).

### Výsledek
Seznam kombinací s jejich součiniteli. Výsledky kombinací uvidíte po vyřešení jako další stavy; přehled dá **Obálka**.

### Pozor
Každé proměnné zatížení se bere jako nepříznivé. Stálá zatížení jsou všechna s gamma_G,sup, nebo všechna s gamma_G,inf."""),
        "en": ("Makes the load combinations of EN 1990 (ULS 6.10, SLS characteristic, frequent, quasi-permanent) from the categories of the load cases.",
               """### Purpose
Automatic combinations for structures, in place of entering them by hand.

### Needs
A static analysis whose load cases have a category: **Tools > Model Setup > Set Case Category...** (permanent G,
variable Q with a psi class, accidental A).

### Steps
1. Set the category of each case.
2. Select the **ULS expression**: 6.10, or 6.10ab (the less favourable of 6.10a and 6.10b).
3. The **gamma** factors of your national annex (recommended: gamma_G = 1.35, gamma_Q = 1.5).
4. **Run**. The new combinations replace the combinations made before (your own combinations stay).

### Result
The list of combinations with their factors. After the solve the combinations are more cases of the result;
**Envelope** gives the overview.

### Caution
Each variable action is taken as unfavourable. The permanent actions are all with gamma_G,sup or all with gamma_G,inf."""),
    },
    "envelope": {
        "cs": ("Obálka výsledku přes kombinace nebo stavy: v každém uzlu největší (nejmenší) hodnota a rozhodující stav.",
               """### K čemu
Po vytvoření kombinací zjistíte rozhodující kombinaci a největší hodnotu napříč všemi.

### Co potřebuje
Vyřešenou statiku s kombinacemi nebo více stavy.

### Postup
1. **Přes**: kombinace, zatěžovací stavy, nebo obojí.
2. **Druh**: jen MSÚ, jen MSP ... (prázdné = vše).
3. **Největší hodnoty** vypnuté = minima.
4. **Spustit**.

### Výsledek
Extrém, jeho uzel a rozhodující stav, seznam rozhodujících stavů s počtem uzlů, kterým vládnou, a rozsah hodnot."""),
        "en": ("Envelope of a result over the combinations or cases: in each node the largest (smallest) value and the governing case.",
               """### Purpose
After you make combinations, find the governing combination and the largest value over all of them.

### Needs
A solved static analysis with combinations or more load cases.

### Steps
1. **Over**: combinations, load cases or both.
2. **Kind**: only ULS, only SLS ... (empty = all).
3. **Largest values** off = minima.
4. **Run**.

### Result
The extreme, its node and governing case, the governing cases with the number of nodes they govern, and the range."""),
    },
    "margins": {
        "cs": ("Rezervy bezpečnosti podle ECSS-E-ST-32-10 (kosmický průmysl): MoS vůči mezi kluzu a pevnosti pro každý díl.",
               """### K čemu
Posudek dílů podle evropské kosmické normy. Pro každý díl a zatěžovací stav:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

Kladná rezerva = vyhovuje, záporná = nevyhovuje.

### Co potřebuje
Vyřešenou statiku. Materiál každého dílu musí mít **Re** a **Rm** (materiál z knihovny je má).

### Pole
- **FOSY**, **FOSU** = součinitele bezpečnosti k mezi kluzu a pevnosti (ECSS letový hardware 1,1 a 1,25; zkušební
  kusy a jiné obory podle zadání).
- **KM** model, **KP** projekt, **KQ** kvalifikace: další součinitele nejistoty, 1 = žádný.
- **Zatěžovací stavy**: prázdné = všechny stavy a kombinace.

### Výsledek
Tabulka dílů: rozhodující stav, největší von Mises, MoS k mezi kluzu a pevnosti a nejmenší rezerva.

### Pozor
Rezerva se počítá z největšího napětí dílu, tedy i ze singularity u podpory. Zkontrolujte místo maxima (**Horká místa**).
Teplotně závislé materiály berou Re(T), Rm(T) v každém uzlu."""),
        "en": ("Margins of safety by ECSS-E-ST-32-10 (space): MoS on yield and ultimate for each part.",
               """### Purpose
The assessment of parts by the European space standard. For each part and load case:

- MoS_yield = Re / (FOSY · KM · KP · KQ · σ_vM) − 1
- MoS_ultimate = Rm / (FOSU · KM · KP · KQ · σ_vM) − 1

A positive margin = pass, a negative margin = fail.

### Needs
A solved static analysis. The material of each part must have **Re** and **Rm** (a library material has them).

### Fields
- **FOSY**, **FOSU** = factors of safety on yield and ultimate (ECSS flight hardware 1.1 and 1.25; test articles and
  other fields as specified).
- **KM** model, **KP** project, **KQ** qualification: more uncertainty factors, 1 = none.
- **Load cases**: empty = all cases and combinations.

### Result
Table of the parts: governing case, largest von Mises, MoS on yield and ultimate and the smallest margin.

### Caution
The margin uses the largest stress of the part, also a singularity at a support. Check the place of the maximum
(**Hot Spots**). Temperature-dependent materials use Re(T), Rm(T) in each node."""),
    },
    "assess_bolts": {
        "cs": ("Posouzení každého šroubu modelu podle VDI 2230 se silami z MKP (provozní síla, příčná síla, ohyb).",
               """### K čemu
Úplný posudek šroubového spoje (napětí ve šroubu, otlačení, prokluz, rozevření, únava) s rozdělením sil z MKP.

### Co potřebuje
Statiku se spojem typu **šroub** (Přidat > Spoj > bolt) s předpětím a vyřešený výsledek.

### Výsledek
Pro každý šroub a stav tabulka posudků VDI 2230 s využitím, rozhodující posudek a nejhorší stav.

### Pozor
Předpětí z MKP je chápáno jako předpětí po sedání. Pro jiný význam a další volby použijte příkaz `assess_bolts`
v MCP / příkazové řádce."""),
        "en": ("Assessment of each bolt of the model by VDI 2230 with the forces from the FE result (axial, shear, bending).",
               """### Purpose
A full assessment of a bolted joint (bolt stress, surface pressure, slip, separation, fatigue) with the force split
from the FE model.

### Needs
A static analysis with a **bolt** connection (Add > Connection > bolt) with preload, solved.

### Result
Per bolt and case the table of the VDI 2230 checks with utilization, the governing check and the worst case.

### Caution
The FE preload is the preload after embedding. For another meaning and more options use the command `assess_bolts`
of MCP / the command line."""),
    },
    "bolt_margins": {
        "cs": ("Rezervy šroubů podle ECSS-E-HB-32-23: rozevření spoje, mez kluzu a pevnost šroubu, prokluz.",
               """### K čemu
Posudek šroubů v kosmickém stylu s rozptylem předpětí a součiniteli bezpečnosti.

### Co potřebuje
Statiku se šrouby (jako **Posouzení šroubů**).

### Pole
- **Rozptyl předpětí**: přesnost utahování (0,25 = ±25 % momentový klíč; 0,1 úhlové utažení).
- **FOSY**, **FOSU**, **FOS rozevření**, **FOS prokluz**: součinitele bezpečnosti.
- **Součinitel tření**: > 0 zapne posudek prokluzu.

### Výsledek
Pro každý šroub a stav rezervy (MoS) a rozhodující, nejmenší rezerva šroubu a vyhověl / nevyhověl."""),
        "en": ("Bolt margins by ECSS-E-HB-32-23: joint separation, bolt yield and ultimate, slip.",
               """### Purpose
A space-style assessment of the bolts with preload scatter and factors of safety.

### Needs
A static analysis with bolts (as **Bolt Assessment**).

### Fields
- **Preload scatter**: accuracy of the tightening (0.25 = ±25 % torque wrench; 0.1 angle-controlled).
- **FOSY**, **FOSU**, **FOS separation**, **FOS slip**: factors of safety.
- **Friction coefficient**: > 0 adds the slip check.

### Result
Per bolt and case the margins (MoS) and the governing one, the smallest margin of each bolt and pass / fail."""),
    },
    "assess_welds": {
        "cs": ("Posouzení svarů modelu podle EN 1993-1-8 (směrová metoda) z liniových sil v kontaktu svaru, volitelně únava.",
               """### K čemu
Posudek koutových a tupých svarů s napětími z MKP: σ⊥, τ⊥, τ∥ v účinném průřezu, využití po úsecích svaru.

### Co potřebuje
Statiku se spojem typu **svar** (Přidat > Spoj > weld) a vyřešený výsledek.

### Výsledek
Pro každý svar a stav tabulka úseků (liniové síly f_n, f_o, f_l [N/mm], napětí v účinném průřezu, využití) a
rozhodující úsek; s únavou i napětí v patě svaru (hot spot IIW).

### Pozor
Kořen svaru je ve výchozím stavu otevřený (spojení jen v pásech svaru); viz `limitation` ve výsledku."""),
        "en": ("Assessment of the welds of the model by EN 1993-1-8 (directional method) from the line forces of the weld contact, optional fatigue.",
               """### Purpose
The check of fillet and butt welds with FE stresses: σ⊥, τ⊥, τ∥ in the throat, utilization per weld segment.

### Needs
A static analysis with a **weld** connection (Add > Connection > weld), solved.

### Result
Per weld and case the segment table (line forces f_n, f_o, f_l [N/mm], throat stresses, utilization) and the
governing segment; with fatigue also the hot-spot stress at the toe (IIW).

### Caution
By default the weld root is open (bonded only in the weld strips); see `limitation` in the result."""),
    },
    "steel_check": {
        "cs": ("Posudek ocelových prutů rámu podle EN 1993-1-1: třída průřezu, únosnost průřezu, vzpěr, klopení a interakce.",
               """### K čemu
Posudek prutových konstrukcí (rámy, příhradovky) jako ve stavebních programech.

### Co potřebuje
Vyřešenou analýzu **Statika rámu** (frame_static). Mez kluzu fy = Re materiálu průřezu.

### Pole
- **gamma_M0**, **gamma_M1**: dílčí součinitele (doporučené 1,0; ČR NP 1,0).
- **Zatěžovací stavy**: prázdné = všechny.

### Výsledek
Pro každý prut rozhodující posudek (6.2 průřez, 6.3.1 vzpěr, 6.3.2 klopení, 6.3.3 interakce) a největší využití.

### Pozor
Vzpěrné délky jsou rovny délce prutu (součinitel 1). Jiné součinitele a spojitě držené pruty zadáte přes příkaz
`steel_check` (MCP, příkazová řádka)."""),
        "en": ("Check of the steel members of a frame by EN 1993-1-1: section class, section resistance, buckling, lateral-torsional buckling, interaction.",
               """### Purpose
The member check of frames and trusses as in structural programs.

### Needs
A solved **frame_static** analysis. The yield strength fy = Re of the section material.

### Fields
- **gamma_M0**, **gamma_M1**: partial factors (recommended 1.0).
- **Load cases**: empty = all.

### Result
Per member the governing check (6.2 section, 6.3.1 buckling, 6.3.2 LTB, 6.3.3 interaction) and the largest utilization.

### Caution
The buckling lengths are the member lengths (factor 1). Other factors and restrained members: the command
`steel_check` (MCP, command line)."""),
    },
    "crack_assessment": {
        "cs": ("Posouzení trhliny podle BS 7910 (diagram FAD, úroveň 1) a růst trhliny podle Parise – kritická velikost a životnost.",
               """### K čemu
Zjistíte, zda daná trhlina vyhoví, jaká je kritická velikost a kolik cyklů zbývá do porušení.

### Co potřebuje
Vyřešenou statiku se sítí tet10. Napětí se vezme na dráze přes stěnu (jako **Dráha a linearizace napětí**).

### Postup
1. **Počáteční bod** = bod na povrchu, kde trhlina začíná; **Koncový bod** = bod na protějším povrchu stěny.
2. **Těleso s trhlinou** a **Tvar trhliny** (deska: povrchová, vnitřní, rohová, průchozí, okrajová; válec; tyč; díra).
3. Rozměry trhliny **a** (hloubka) a **c** (polovina délky).
4. Materiál: **Lomová houževnatost K_mat** [MPa√m], Re a Rm (0 = z materiálu), Parisův zákon **C**, **m**, práh **dK_th**.
5. Cyklus: **Zatěžovací stav** a **Stav minima** (nebo **Součinitel rozkmitu**).
6. **Požadovaná životnost** v blocích (0 = bez kontroly).

### Výsledek
K_r, L_r a bod v diagramu FAD, součinitel zatížení k čáře FAD, kritická velikost, životnost v cyklech a blocích a
průběh růstu a, c.

### Pozor
Všechna napětí se berou jako primární. Výchozí C a m (1,65e-8, 3) jsou z BS 7910 pro ocel na vzduchu; pro jiné
prostředí volte podle normy."""),
        "en": ("Crack assessment by BS 7910 (FAD, option 1) and Paris crack growth: the critical size and the life.",
               """### Purpose
Find if a given crack is acceptable, its critical size and the number of cycles to failure.

### Needs
A solved static analysis with a tet10 mesh. The stress is taken on a path through the wall (as **Path & Stress
Linearization**).

### Steps
1. **Start point** = point on the surface where the crack starts; **End point** = point on the opposite surface.
2. **Cracked body** and **Crack shape** (plate: surface, embedded, corner, through, edge; cylinder; bar; hole).
3. The crack size **a** (depth) and **c** (half length).
4. Material: **Toughness K_mat** [MPa√m], Re and Rm (0 = from the material), Paris law **C**, **m**, threshold **dK_th**.
5. The cycle: **Load case** and **Case of the minimum** (or **Range factor**).
6. **Required life** in blocks (0 = no check).

### Result
K_r, L_r and the point in the FAD, the load factor to the FAD line, the critical size, the life in cycles and blocks
and the growth history of a, c.

### Caution
All stresses are primary. The default C and m (1.65e-8, 3) are those of BS 7910 for steel in air; for another
environment use the values of the standard."""),
    },
    "sine_assessment": {
        "cs": ("Vyhodnocení sinusových vibrací v sondě: rezonance, zesílení Q a rezerva vůči limitu v dB včetně notchingu vstupu.",
               """### K čemu
Při vibrační zkoušce (sinus) zjistíte rezonance zařízení a kde je třeba snížit vstup (notching), aby nebyl překročen
limit v místě jednotky.

### Co potřebuje
Vyřešenou **harmonickou odezvu** s buzením základnou a **sondu** v místě jednotky (Přidat > Sonda).

### Postup
1. Vyberte **Sondu** a **Veličinu** (zrychlení v g, posuv, napětí).
2. **Limit** = dovolená odezva (např. kvalifikační úroveň jednotky v g).
3. **Spustit**.

### Výsledek
Rezonance (frekvence, zesílení, Q z bodů polovičního výkonu), rezerva 20·log10(limit / odezva) dB a upravený (notchovaný)
vstupní profil s pásmy notchingu."""),
        "en": ("Sine vibration at a probe: resonances, amplification Q and the margin to a limit in dB, with notching of the input.",
               """### Purpose
For a sine vibration test, find the resonances of the equipment and where the input must be reduced (notching) so that
the limit at the unit is not exceeded.

### Needs
A solved **harmonic** analysis with base excitation and a **probe** at the unit (Add > Probe).

### Steps
1. Select the **Probe** and the **Quantity** (acceleration in g, displacement, stress).
2. **Limit** = the allowed response (for example the qualification level of the unit in g).
3. **Run**.

### Result
The resonances (frequency, amplification, Q from the half-power points), the margin 20·log10(limit / response) dB and
the notched input profile with the notch bands."""),
    },
    "cross_check": {
        "cs": ("Vyřeší stejný model v programu CalculiX a porovná posuvy, napětí, reakce nebo frekvence s výsledkem FEAB.",
               """### K čemu
Nezávislé ověření výsledku druhým řešičem (pro zprávu a kontrolu kvality).

### Co potřebuje
Statiku nebo vlastní kmitání a nainstalovaný CalculiX (instalátor ho umí stáhnout).

### Výsledek
Největší relativní rozdíly posuvů, napětí von Mises, reakcí nebo frekvencí a MAC tvarů. Rozdíl do 1 až 2 % je běžný
(jiné vyhlazení napětí).

### Pozor
Výpočet běží jako samostatný proces a trvá jako druhé řešení. **Ponechat soubory CalculiX** uloží vstup a výsledky
ke kontrole."""),
        "en": ("Solves the same model in CalculiX and compares the displacements, stresses, reactions or frequencies with the FEAB result.",
               """### Purpose
An independent check of the result with a second solver (for the report and quality control).

### Needs
A static or modal analysis and CalculiX installed (the installer can download it).

### Result
The largest relative differences of displacement, von Mises stress, reactions or frequencies and the MAC of the mode
shapes. A difference of 1 to 2 % is usual (another stress smoothing).

### Caution
The solve runs as a separate process and takes as long as a second solve. **Keep the CalculiX files** keeps the input
and the result files for a check."""),
    },
    "verification": {
        "cs": ("Spustí ověřovací úlohy (NAFEMS a analytická řešení) a porovná výsledky FEAB s referencí – kontrola instalace.",
               """### K čemu
Doklad, že program na tomto počítači počítá správně (pro QA a zprávu).

### Co potřebuje
Nic: každá úloha je samostatný model v dočasné složce, otevřený projekt se nezmění.

### Výsledek
Pro každou veličinu reference, hodnota FEAB, odchylka, tolerance a vyhověl.

### Pozor
Běh trvá několik minut."""),
        "en": ("Runs the verification benchmarks (NAFEMS and closed-form solutions) and compares FEAB with the reference: a check of the installation.",
               """### Purpose
Evidence that the program calculates correctly on this computer (for QA and the report).

### Needs
Nothing: each benchmark is a separate model in a temporary folder; the open project does not change.

### Result
Per quantity the reference, the FEAB value, the deviation, the tolerance and passed.

### Caution
The run takes some minutes."""),
    },
    "reproducibility": {
        "cs": ("Vypíše verze programu, knihoven a řešiče, operační systém a otisk (SHA-256) projektu – pro zprávu a opakovatelnost.",
               """### K čemu
Aby šel výpočet za rok zopakovat se stejným výsledkem: do zprávy patří verze, ze kterých výsledek vznikl.

### Výsledek
Verze FEAB (a git commit), Pythonu, knihoven (numpy, scipy, gmsh ...) a CalculiX, OS, SHA-256 projektu a nastavení sítí."""),
        "en": ("Lists the versions of the program, the libraries and the solver, the operating system and the SHA-256 of the project: for the report and reproducibility.",
               """### Purpose
So that the calculation can be repeated with the same result: the report must give the versions that made the result.

### Result
Versions of FEAB (and the git commit), Python, the libraries (numpy, scipy, gmsh ...) and CalculiX, the OS, the SHA-256
of the project and the mesh settings."""),
    },
    "convergence": {
        "cs": ("Konvergence sítě: vyřeší úlohu na několika stále jemnějších sítích a určí extrapolovanou hodnotu a chybu (GCI).",
               """### K čemu
Průkaz, že výsledek nezávisí na síti (požadavek většiny norem a zákazníků na zprávu).

### Postup
1. **Veličina**: největší von Mises v **Zatěžovacím stavu** (analýza s více stavy ho potřebuje), nebo frekvence
   tvaru (**Tvar**).
2. **Počet sítí**: 3 a více dá GCI. **Poměr zjemnění** 1,3 až 2.
3. **Zjemnění**: globální (celá síť), nebo lokální (jen koule zjemnění a velikosti ploch – rychlejší).
4. **Spustit**. Projekt a výsledky se potom vrátí do původního stavu.

### Výsledek
Hodnota na každé síti, Richardsonova extrapolace, pozorovaný řád p, GCI a varování.

### Pozor
Když hodnota roste bez ustálení, je v místě maxima **singularita** (roh, podpora, bodová síla): tam napětí neposuzujte.
Běh trvá několik řešení."""),
        "en": ("Mesh convergence: solves the task on more and more refined meshes and gives the extrapolated value and the error (GCI).",
               """### Purpose
Evidence that the result does not depend on the mesh (most standards and customers ask for it in the report).

### Steps
1. **Quantity**: largest von Mises in the **Load case** (an analysis with more than one case needs it), or frequency
   of a mode (**Mode**).
2. **Number of meshes**: 3 or more gives the GCI. **Refinement ratio** 1.3 to 2.
3. **Refinement**: global (whole mesh) or local (only refinement spheres and face sizes: faster).
4. **Run**. The project and its results are restored afterwards.

### Result
The value on each mesh, the Richardson extrapolation, the observed order p, the GCI and warnings.

### Caution
If the value increases and does not settle, the maximum is at a **singularity** (corner, support, point load): do not
assess the stress there. The run takes some solves."""),
    },
    "refine_hot_spots": {
        "cs": ("Přidá do sítě koule zjemnění na místa největšího napětí. Potom síť znovu vytvořte a úlohu vyřešte.",
               """### K čemu
Rychlé zjemnění sítě tam, kde na tom záleží, bez ručního zadávání koulí.

### Pole
- **Počet koulí**: kolik špiček dostane kouli.
- **Poloměr koule**: 0 = 2× globální velikost prvku. **Velikost prvku v kouli**: 0 = globální / 4.
- **Nahradit staré koule**: smaže dřívější koule sítě.

### Pozor
Špičky v singularitách (okraj podpory, bodová síla, ostrý vnitřní roh) se **nevyřazují**. Ověřte je **Konvergencí sítě**."""),
        "en": ("Adds refinement spheres to the mesh at the places of the largest stress. Then mesh and solve again.",
               """### Purpose
A quick local refinement where it is necessary, without entering the spheres by hand.

### Fields
- **Number of spheres**: how many peaks get a sphere.
- **Sphere radius**: 0 = 2 × the global element size. **Element size in the sphere**: 0 = global / 4.
- **Replace old spheres**: removes the spheres of the mesh before.

### Caution
Peaks at singularities (support edge, point load, sharp re-entrant corner) are **not** excluded. Check them with
**Mesh Convergence**."""),
    },
    "adapt_mesh": {
        "cs": ("Adaptivní zjemňování: řeší, odhadne chybu (ZZ) a zjemňuje síť, dokud chyba neklesne pod cíl.",
               """### K čemu
Automaticky dostatečně jemná síť bez ručního ladění.

### Pole
- **Cílová chyba**: 0,05 = 5 % v energetické normě.
- **Cykly**: nejvýše kolikrát se zjemní a řeší.
- **Koulí v cyklu** a **Součinitel velikosti** (nová / stará velikost prvku v kouli).

### Výsledek
Řádek na cyklus: uzly, prvky, chyba eta, největší von Mises, a zda byl cíl dosažen. Zjemněná síť v projektu zůstane.

### Pozor
Singularita si chybu ponechá: cykly skončí bez dosažení cíle. Pak cíl zvyšte, nebo singularitu odstraňte (zaoblení,
rozložená podpora)."""),
        "en": ("Adaptive refinement: solves, estimates the error (ZZ) and refines the mesh until the error is below the target.",
               """### Purpose
An automatically sufficient mesh without tuning by hand.

### Fields
- **Target error**: 0.05 = 5 % in the energy norm.
- **Cycles**: the largest number of refine and solve cycles.
- **Spheres per cycle** and **Size factor** (new / old element size in a sphere).

### Result
A row per cycle: nodes, elements, error eta, largest von Mises, and if the target was reached. The refined mesh stays
in the project.

### Caution
A singularity keeps its error: the cycles end and the target is not reached. Then increase the target, or remove the
singularity (a fillet, a distributed support)."""),
    },
    "parametric_study": {
        "cs": ("Parametrická studie: vyřeší projekt pro více hodnot parametrů (síť, materiál, rozměr ...) a vypíše sledované výsledky do tabulky.",
               """### K čemu
Citlivostní studie a varianty návrhu bez ručního přepisování projektu.

### Pole
- **Parametry (JSON)**: cesta v projektu a seznam hodnot, např.
  `{"mesh.size": [8, 5, 3]}` nebo `{"materials[Steel].E": [200000, 210000]}`. Více cest = mřížka všech kombinací.
- **Sledované výsledky (JSON)**: seznam `"analýza:cesta v jejím souhrnu"`, např.
  `["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"]`.
  Názvy stavů a cesty najdete po vyřešení v kartě **JSON** výsledků.

### Výsledek
Řádek na bod: hodnoty parametrů, sledované hodnoty a chyba, když bod selhal. Projekt zůstane beze změny.

### Pozor
Každý bod je jedno síťování a řešení: počet bodů = součin počtů hodnot."""),
        "en": ("Parametric study: solves the project for more values of parameters (mesh, material, size ...) and lists the watched results in a table.",
               """### Purpose
Sensitivity studies and design variants without changing the project by hand.

### Fields
- **Parameters (JSON)**: a path in the project and its values, for example
  `{"mesh.size": [8, 5, 3]}` or `{"materials[Steel].E": [200000, 210000]}`. More paths = a grid of all combinations.
- **Watched results (JSON)**: list of `"analysis:path in its summary"`, for example
  `["Static:cases.Load.max_von_mises_MPa", "Static:cases.Load.max_displacement_mm"]`.
  The case names and paths are in the tab **Raw JSON** of the results after the solve.

### Result
A row per point: parameter values, watched values and an error if the point failed. The project does not change.

### Caution
Each point is one meshing and one solve: the number of points = the product of the numbers of values."""),
    },
    "set_case_category": {
        "cs": ("Nastaví zatěžovacímu stavu druh zatížení podle EN 1990 (stálé, proměnné, mimořádné) a třídu součinitelů psi.",
               """### K čemu
Příprava pro **Kombinace zatížení (EN 1990)**: z kategorií se vytvoří kombinace.

### Pole
- **Zatížení (EN 1990)**: stálé G (vlastní tíha, pevné části), proměnné Q (užitné, sníh, vítr, teplota), mimořádné A;
  prázdné = stav se do vytvořených kombinací nebere.
- **Třída (součinitele psi)**: kategorie užitného zatížení podle tab. A1.1 (A obytné, B kanceláře ...), sníh, vítr,
  teplota. Určí psi0, psi1, psi2.
- **Výlučná skupina**: proměnné stavy se stejným názvem skupiny nepůsobí současně (např. vítr ze čtyř směrů)."""),
        "en": ("Sets the EN 1990 action of a load case (permanent, variable, accidental) and the class of the psi factors.",
               """### Purpose
Preparation for **Load Combinations (EN 1990)**: the combinations are made from the categories.

### Fields
- **Action (EN 1990)**: permanent G (self weight, fixed parts), variable Q (imposed, snow, wind, temperature),
  accidental A; empty = the case is not in the generated combinations.
- **Class (psi factors)**: the category of imposed load of Table A1.1 (A residential, B office ...), snow, wind,
  temperature. It gives psi0, psi1, psi2.
- **Exclusive group**: variable cases with the same group name do not act together (for example wind from four
  directions)."""),
    },
    "add_combination": {
        "cs": ("Přidá vlastní kombinaci zatěžovacích stavů: součet součinitel × stav (lineární superpozice).",
               """### K čemu
Vlastní kombinace mimo EN 1990 (např. 1,0 × tíha + 1,5 × provozní síla) bez dalšího řešení: výsledky se sečtou.

### Pole
- **Název**: nesmí být názvem stavu; stejný název kombinaci nahradí.
- **Součinitele (JSON)**: `{"stav": součinitel, ...}`, např. `{"Dead": 1.35, "Snow": 1.5}`. Názvy stavů musí
  existovat v analýze (předvyplněné jsou první dva).
- **Druh**: MSÚ / MSP ... (pro filtr **Obálky**), prázdné = vlastní.

### Pozor
Jen pro lineární statiku (superpozice neplatí pro nelineární úlohy)."""),
        "en": ("Adds your own combination of load cases: the sum of factor × case (linear superposition).",
               """### Purpose
Your own combinations out of EN 1990 (for example 1.0 × weight + 1.5 × service force) without a new solve: the
results are added.

### Fields
- **Name**: not the name of a load case; the same name replaces a combination.
- **Factors (JSON)**: `{"case": factor, ...}`, for example `{"Dead": 1.35, "Snow": 1.5}`. The cases must be in the
  analysis (the first two are filled in).
- **Kind**: ULS / SLS ... (for the filter of **Envelope**), empty = user.

### Caution
Linear statics only (superposition does not apply to nonlinear tasks)."""),
    },
    "remove_combination": {
        "cs": ("Odebere kombinaci zatížení z analýzy (nebo všechny).",
               """### Pole
**Kombinace**: název kombinace, prázdné = všechny kombinace analýzy."""),
        "en": ("Removes a load combination from the analysis (or all of them).",
               """### Fields
**Combination**: the name of the combination, empty = all combinations of the analysis."""),
    },
    "set_memory_budget": {
        "cs": ("Nastaví, kolik operační paměti smí řešič použít. 0 = automaticky (80 % volné paměti).",
               """### K čemu
Velký model může zaplnit paměť počítače. Limit zabrání zpomalení nebo pádu systému; při nedostatku paměti řešič zvolí
úspornější přesnost (float32) nebo ohlásí chybu dřív, než paměť dojde.

### Pole
**Limit paměti** v GB; 0 = 80 % volné paměti. Platí pro tuto relaci (do zavření programu).

### Výsledek
Nastavený limit (`memory_budget_gb`)."""),
        "en": ("Sets how much memory the solver can use. 0 = automatic (80 % of the free memory).",
               """### Purpose
A large model can fill the memory of the computer. The budget prevents a slow or stopped system; when the memory is not
sufficient, the solver uses a smaller precision (float32) or gives an error before the memory is full.

### Fields
**Memory budget** in GB; 0 = 80 % of the free memory. It applies to this session (until the program closes).

### Result
The budget that is set (`memory_budget_gb`)."""),
    },
}

INTRO = {
    "cs": """Nástroje pracují s vyřešeným výsledkem nebo připravují model. Otevřete je z nabídky **Nástroje** nebo z pásu
fáze **Výsledky**. Každé okno nástroje má nahoře krátký popis a tlačítko **Nápověda**, které vpravo ukáže celý návod.
Popis každého pole je v bublině nad jeho názvem.

Společné ovládání:

1. Vyberte **Analýzu**. Většina nástrojů potřebuje vyřešenou aktuální analýzu.
2. Vyplňte pole (pole s * jsou povinná). Jednotky: mm, N, MPa.
3. **Spustit**. Výsledek je v kartě **Tabulka**, průběhy v kartě **Graf**, úplná data v kartě **JSON**.
   Chybová zpráva se ukáže v kartě **JSON**.

Stejné nástroje jsou příkazy MCP a příkazové řádky (název příkazu je v bublině pole a v nadpisu každé části).""",
    "en": """The tools work on a solved result or prepare the model. Open them from the menu **Tools** or from the ribbon of
the phase **Results**. Each tool window has a short summary at the top and the button **Help** that shows the full
instructions on the right. The description of each field is in the tool tip of its name.

Common use:

1. Select the **Analysis**. Most tools need a solved analysis that is up to date.
2. Fill in the fields (the fields with * are required). Units: mm, N, MPa.
3. **Run**. The result is in the tab **Table**, curves in the tab **Plot**, all data in the tab **Raw JSON**.
   An error message shows in the tab **Raw JSON**.

The same tools are commands of MCP and of the command line (the command name is in the tool tip of a field and in the
heading of each part).""",
}

_HEAD = {"cs": {"fields": "Pole formuláře", "name": "Pole", "desc": "Význam", "default": "Výchozí", "command": "Příkaz",
                "none": "Bez parametrů."},
         "en": {"fields": "Fields of the form", "name": "Field", "desc": "Meaning", "default": "Default", "command": "Command",
                "none": "No parameters."}}


def _tr(text: str, lang: str) -> str:
    """A text of the forms in `lang` (the catalogs of feab.ui.i18n), the text itself in English."""
    if lang == "en":
        return text
    from feab.ui import i18n
    return i18n.CATALOGS.get(lang, {}).get(text) or i18n.help_catalog(lang).get(text, text)


def _title(cmd: str, lang: str) -> str:
    from feab.ui.tools_dialog import TOOL_TITLES
    return _tr(TOOL_TITLES.get(cmd, cmd), lang).rstrip(".")


def summary(cmd: str, lang: str = "en") -> str:
    """The one-sentence summary of a tool ('' for an unknown tool)."""
    h = HELP.get(cmd, {})
    return (h.get(lang) or h.get("en") or ("", ""))[0]


def fields_markdown(cmd: str, lang: str = "en") -> str:
    """The table of the fields of the tool form: title, meaning (with the range), default."""
    from feab.ui.tools_dialog import _analysis_schema
    sc = _analysis_schema(cmd, ["Static"], "Static", ["Load"], ["P1"], ["Part1"], None, [])
    props = sc.get("properties") or {}
    h = _HEAD[lang]
    if not props:
        return h["none"]
    rows = [f"| {h['name']} | {h['desc']} | {h['default']} |", "|---|---|---|"]
    for name, spec in props.items():
        title = _tr(spec.get("title", name), lang) + (" *" if name in sc.get("required", []) else "")
        desc = _tr(spec.get("description", ""), lang)
        if name in ("analysis", "case", "case_min", "probe", "part", "name"):
            pass                                             # the names of the project: no fixed list
        elif spec.get("enum") and spec.get("x-labels"):
            labels = spec["x-labels"]
            desc += " (" + ", ".join(f"`{v}`" + (f" = {_tr(labels[v], lang)}" if v in labels else "")
                                     for v in spec["enum"] if v != "") + ")"
        elif spec.get("enum"):
            desc += " (" + ", ".join(f"`{v}`" for v in spec["enum"] if v != "") + ")"
        unit = spec.get("unit", "")
        dv = spec.get("default", "")
        if name in ("analysis", "case", "probe", "part") or (isinstance(dv, str) and len(dv) > 40):
            dv = ""
        dflt = (f"`{dv}`" if isinstance(dv, str) and dv else f"{dv}" if dv != "" else "") + (f" {unit}" if unit and dv != "" else "")
        rows.append(f"| {title} (`{name}`) | {desc.replace('|', '/')} | {dflt} |")
    return "\n".join(rows)


# commands of the optional modules -> the package that brings them
MODULES = {"margins": "feab-space", "bolt_margins": "feab-space"}


def _module_note(cmd: str, lang: str) -> str:
    pkg = MODULES.get(cmd)
    if not pkg:
        return ""
    return f" (jen s volitelným modulem `{pkg}`)" if lang == "cs" else f" (only with the optional module `{pkg}`)"


def help_markdown(cmd: str, lang: str = "en", level: int = 2) -> str:
    """The whole help of a tool: title, summary, body and the table of the fields."""
    lang = lang if lang in LANGS else "en"
    h = HELP.get(cmd, {}).get(lang) or HELP.get(cmd, {}).get("en")
    head = "#" * level
    out = [f"{head} {_title(cmd, lang)}", "", f"{_HEAD[lang]['command']}: `{cmd}`{_module_note(cmd, lang)}", ""]
    if h:
        body = h[1]
        if level != 2:                                       # the sections of the body are ### (level 2 + 1)
            body = re.sub(r"(?m)^### ", "#" * (level + 1) + " ", body)
        out += [f"*{h[0]}*", "", body, ""]
    out += [f"{'#' * (level + 1)} {_HEAD[lang]['fields']}", "", fields_markdown(cmd, lang), ""]
    return "\n".join(out)


def intro_markdown(lang: str = "en") -> str:
    lang = lang if lang in LANGS else "en"
    title = "Nástroje: přehled" if lang == "cs" else "Tools: overview"
    lines = [f"## {title}", "", INTRO[lang], ""]
    for group, cmds in GROUPS:
        lines.append(f"**{_tr(group, lang)}**: " + ", ".join(_title(c, lang) for c in cmds))
        lines.append("")
    return "\n".join(lines)


GUIDE_HEAD = {
    "cs": ("# 8. Nástroje: nápověda ke každému oknu",
           "[Obsah průvodce](../README.md) · Předchozí: [7. Výpočet na jiném počítači](07_remote.md) · Další: [9. Okno programu](09_window.md)",
           "![Okno nápovědy k nástrojům](../images/cs/window_help_tools.png)\n\n"
           "Tato kapitola je vytvořena z nápovědy programu (`feab/ui/tool_help.py`, `python -m feab.ui.tool_help`). "
           "Stejný text ukazuje tlačítko **Nápověda** v okně každého nástroje a nabídka **Nápověda > Nástroje**."),
    "en": ("# 8. Tools: help for each window",
           "[Guide contents](../README.md) · Previous: [7. Solving on another computer](07_remote.md) · Next: [9. Program window](09_window.md)",
           "![Tools help dialog](../images/en/window_help_tools.png)\n\n"
           "This chapter is made from the help of the program (`feab/ui/tool_help.py`, `python -m feab.ui.tool_help`). "
           "The button **Help** of each tool window and the menu **Help > Tools** show the same text."),
}


def guide_markdown(lang: str) -> str:
    """Chapter 8 of the user guide in `lang`."""
    title, nav, note = GUIDE_HEAD[lang]
    out = [title, "", nav, "", note, "", intro_markdown(lang)]
    for group, cmds in GROUPS:
        out += [f"## {_tr(group, lang)}", ""]
        for c in cmds:
            out.append(help_markdown(c, lang, level=3))
    return "\n".join(out).rstrip() + "\n"


def guide_path(lang: str) -> Path:
    return Path(__file__).resolve().parents[2] / "docs" / "guide" / lang / "08_tools.md"


def main() -> None:
    for lang in LANGS:
        p = guide_path(lang)
        p.write_text(guide_markdown(lang), encoding="utf-8", newline="\n")
        print(p)


if __name__ == "__main__":
    main()
