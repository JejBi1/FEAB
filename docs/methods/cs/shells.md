# Skořepiny

Tenkostěnné díly (panely družic, plechové konzoly) jako plošné díly s tloušťkou, samotné, s tělesy nebo s nosníky.

| Úloha | Použijte | Heslo |
|---|---|---|
| posuvy, napětí, reakce | analýza `shell_static` | [shell_static](#shell_static) |
| vlastní frekvence, efektivní hmotnosti | analýza `shell_modal` | [shell_modal](#shell_modal) |
| lamináty, napětí ve vrstvách, porušení první vrstvy | příkaz `set_shell_layup` | [shell_layup](#shell_layup) |
| tělesa a skořepiny v jednom modelu | tytéž dvě analýzy na smíšené síti | [mixed_model](#mixed_model) |
| výztuhy, lišty, rám vedle skořepin | nastavení `beams` 1 | [mixed_model_beams](#mixed_model_beams) |
| teploty a teplotní napětí | `heat`, `transient_heat`, potom `shell_static` | [shell_heat](#shell_heat) |
| harmonické, náhodné a rázové kmitání | `harmonic`, `random_vibration`, `response_spectrum` | [shell_response](#shell_response) |

Dva řešiče berou stejnou síť, podpory a zatížení (`feab/analyses/_shell.py`, `feab_plugins/shell.py`):

| | `solver` feab (výchozí) | `solver` calculix |
|---|---|---|
| Řešič | vlastní, `feab/analyses/_mixed.py`: [mixed_model_own](#mixed_model_own) | CalculiX, `feab/backends/calculix/shell.py` |
| Prvky | vlastní skořepina tri6, tet10, Timošenkův nosník | S6, C3D10, B32R |
| Použití | všechny tenké stěny | nezávislé porovnání, tlusté stěny |
| Příčný smyk stěny | ne | ano |
| Podpory v šikmých osách | přesně | membránová odezva u nich příliš měkká |
| Teploty, kombinace zatížení | ano | odmítne |
| Spoj hrany skořepiny s tělesem | kloub, nebo tuhý (nastavení `joint`) | kloub |
| Průřezy nosníků; uvolnění konců | libovolné; libovolné | rect, circle, tube, rhs; T, My a Mz najednou |
| Modální báze analýz odezvy | ano | ne |

Pro porovnání zkopírujte analýzu (`duplicate_analysis`) a změňte `solver`: příkaz `cross_check` bere jen `static` a `modal`.

## shell_static

### Účel
Lineární statika plošných dílů s tloušťkou. Použijte ji, když je stěna tenká: t je mnohem menší než ostatní rozměry a síť
tet10 by potřebovala velmi mnoho prvků po tloušťce. Dává posuvy, natočení, napětí na horní, střední a dolní ploše a reakce
podpor s jejich momenty.

### Metoda
Geometrie: plochy souboru STEP, které nejsou plochami tělesa. Příkaz `set_shell_thickness(part, thickness, offset)` dává dílu
tloušťku t a posunutí o. Střednicová plocha leží v x - o t n, n = normála plochy:

| `offset` | Síť je |
|---|---|
| 0 (výchozí) | střednicová plocha |
| 0.5 | horní plocha (strana n) |
| -0.5 | dolní plocha |

Síť: Gmsh tvoří prvky tri6. Plochy nejdřív fragmentuje spolu, takže plochy, které se dotýkají hranou, sdílejí uzly této hrany.
Uzel má 6 stupňů volnosti: ux uy uz a natočení rx ry rz.

| Podpora | Drží |
|---|---|
| `shell_support` `fixed` | všech 6 stupňů volnosti |
| `shell_support` `pinned` | ux uy uz |
| `shell_support` `symmetry` | posuv kolmo k rovině výběru a natočení kolem dvou os v této rovině |
| `shell_support` `roller` | posuv ve směru `direction` |
| `shell_displacement` | zadané složky ux uy uz rx ry rz (globální osy) na jejich hodnotách, ve všech zatěžovacích stavech; prázdná je volná |

- Normála roviny nebo směr, který neleží v globální ose, se drží v místních osách uzlu.
- Natočení kolem normály skořepiny (vrtací) se drží, jen když jsou držena všechna tři natočení uzlu.
- Dvě držená natočení, jejichž rovina obsahuje normálu n (do 0.1), se změní v jedno: natočení kolem n x w, w = osa volného
  natočení. Příklad: `symmetry` z = konst. napříč hranou střechy drží jen natočení kolem tečny hrany.

| Zatížení | Význam |
|---|---|
| `shell_force` | Celková síla rozložená rovnoměrně po plochách výběru (podle plochy). Když výběru nevyhovuje žádná plocha: po jeho hranách prvků (podle délky). |
| `shell_moment` | Celkový moment rozložený po hranách prvků výběru podle délky. |
| `shell_pressure` | Rovnoměrný tlak, kladný proti normále plochy. |
| `shell_acceleration` | rho t a po ploše, výchozí tíže (0, 0, -9810) mm/s^2. |
| `uniform_temperature`, `temperature_expression`, `temperature_field` | Viz [shell_heat](#shell_heat). |

Zatížení jsou konzistentní uzlové síly a momenty (hrany: Gauss ve 3 bodech na kvadratické hraně). Uzlová síla působí na
střednicové ploše. Kombinace zatížení (`add_combination`) se superponují jako další stavy
([kombinace](results.md#combinations)).

Výsledky:

| | `solver` feab | `solver` calculix |
|---|---|---|
| U | uzlu sítě | bodu střednicové plochy uzlu |
| Natočení (bez složky kolem normály) | natočení uzlu | n x (u_horní - u_dolní) / t |
| Napětí v globálních osách | průměr rohů faset v uzlu | průměr prvků v uzlu |
| Reakce [Fx Fy Fz Mx My Mz], momenty k počátku | K u - F | z uzlových sil CalculiX |

- Horní = +t/2 od střednicové plochy na straně normály prvku (x1 - x0) x (x2 - x0), dolní = -t/2, střední = střednicová
  plocha: u prosté stěny (horní + dolní) / 2. Napětí von Mises je větší z hodnot na horní a dolní ploše.
- `ShellStaticResults.surface_stress(direction)` dává sigma_11, sigma_22, sigma_12 na třech plochách v rámu plochy.
  e1 = směr promítnutý do tečné roviny uzlu, e2 = n x e1.

### Proč tato volba
- Vlastní řešič je výchozí: nepotřebuje jiný program a bere spoje, průřezy, uvolnění a teploty, které CalculiX vzít nemůže.
  CalculiX dává nezávislou kontrolu a příčný smyk tlustých stěn.
- Kvadratické trojúhelníky používají stejné síťování druhého řádu jako tělesa. S6 se ohýbá bez smykového zamykání
  lineárního prvku S3.
- Skořepiny jsou samostatné typy, ne volba typů `static` a `modal`: ty mají v uzlu 3 stupně volnosti, skořepina 6.
- Podpory a zatížení po čáře berou uzly: hrana skořepiny není plocha, takže ji výběr ploch nezachytí.
- S posunutím zůstává síť plochou modelu CAD (plochou, na které je přilepena výztuha). Žádná geometrická operace ji neposouvá.
- Rám plochy promítá jeden směr, takže totéž pravidlo platí na rovné i zakřivené ploše. Na desce v rovině xy dává směr x
  sigma_11 = sigma_xx.

### Vnitřní postup
- Díly: jeden díl na název plochy ze souboru STEP (název produktu STEP); plocha t bez názvu dostane `Part<t>`.
- Výběry: `faces` a `parts` omezí kandidátní plochy. Podpory a zatížení po čáře testují každý jejich uzel proti pravidlům
  (`plane`: vzdálenost <= tol, `box`), takže rovina procházející hranou vybere tuto hranu. `edges` a body vyberou uzly křivek
  geometrie. Tlak a síla po ploše berou plochy, jejichž všech šest uzlů vyhovuje pravidlům.
- Místní osy uzlu: x' = normála roviny nebo směr podpory m, y' = normála uzlu upravená kolmo k m, z' = x' x y'. `symmetry`
  drží x', natočení kolem z' a natočení kolem y' (volné, když je y' normála skořepiny).
- Uzel má jednu soustavu os. Druhá podpora v jiných osách se přijme, když její stupně volnosti na osách nezávisí (z posuvů
  a z natočení žádný nebo všechny tři, hodnota 0). Přijme se také, když každý z nich leží v ose současné soustavy.

| Nastavení | Výchozí | Význam |
|---|---|---|
| `solver` | `feab` | `feab` nebo `calculix` |
| `joint` | `hinge` | spoj s tělesy: `hinge` nebo `rigid` (jen vlastní řešič), viz [mixed_model](#mixed_model) |
| `beams` | 0 | 1 = připojí se pruty rámu, viz [mixed_model_beams](#mixed_model_beams) |
| `failure_criterion` | `tsai_wu` | pro skladby vrstev: `tsai_wu`, `tsai_hill`, `max_stress` |
| `material_temperature` | prázdné | E, nu všech dílů při této teplotě [°C], bez teplotního přetvoření ([temperature_dependent_material](kernel.md#temperature_dependent_material)); vrstvy a pruty rámu si nechají své konstanty (varování) |
| `equilibrium_tol` | 1e-6 | největší nerovnováha |
| `threads`, `keep_files` | 0, 0 | jen CalculiX: vlákna procesoru (0 = polovina jader); 1 ponechá pracovní složku |

Co vědět o `solver` calculix (změřeno s CalculiX 2.23):
- CalculiX rozvine každý S6 do klínu C3D15 tloušťky t kolem střednicové plochy a řeší 3D model [1]. Posunutí je OFFSET karty
  `*SHELL SECTION`. Uzlová síla se rozdělí na rozvinuté uzly po tloušťce.
- Zatížení jsou `*CLOAD`, ne `*DLOAD`: FEAB i CalculiX vidí stejný vektor zatížení. Každý zatěžovací stav je jeden krok `*STATIC`.
- Místní osy uzlu jsou `*TRANSFORM`: CalculiX v nich čte každý `*BOUNDARY` a `*CLOAD` uzlu [1], proto do nich FEAB zatížení
  otočí. `*EQUATION` je nenahradí: rovina symetrie drží i natočení a rovnice na natočeních uzlu skořepiny nemá účinek
  (zjištěno zkouškou).
- **Posuv držený v rovině skořepiny v šikmých osách dělá membránovou odezvu u podpory příliš měkkou.** Podpora drží dva uzly
  ploch rozvinutého prvku, ale jeho uzel ve střednicové ploše zůstane volný (5.8e-5 mm v něm, 0 v uzlech ploch).
  V globálních osách se drží všechny tři. Pás pod silou na konci v jeho rovině se prohnul o +0.9 %, +2.4 %, +4.2 % víc při
  prvcích 5, 2.5, 1.25 mm: nekonverguje. Ohyb to neovlivní (4e-7). Výsledek má varování (`info["warnings"]`).
- Samotné vrtací natočení CalculiX držet neumí [1]. Držená dvojice natočení s normálou ve své rovině dělala střechu
  Scordelis-Lo 8-11krát tužší: 11.1 mm místo 91.6 mm. S pravidlem z metody dává 91.9 mm, vlastní řešič 91.6 mm.
- U a RF jsou ze souboru .dat (7 platných číslic), napětí a síly rozvinutých uzlů ze souboru .frd (6 číslic).
- Moment reakce drženého uzlu, se součtem přes jeho rozvinuté uzly v a = (s t / 2 - o t) n, s = -1, 0, +1 (dolní, střední,
  horní):

```
M = x x (RF - F) + součet a x RF_rozvinutý - (-o t n) x F - M_zadaný      n = střední jednotková normála prvků v uzlu
```

- Rovnováhu momentů nelze kontrolovat pod 1e-4: `*NODE PRINT` nemůže jmenovat rozvinuté uzly, protože při čtení vstupu ještě
  neexistují, a RM nedává.

V této verzi není: šrouby, svary, kontakt, hmotné body a vzdálená zatížení, ortotropní materiály mimo skladbu vrstev,
předepsané posuvy v místních osách; se `solver` calculix ani teploty, kombinace zatížení a membránově přesné šikmé podpory.

### Kontroly
Nad mezí: chyba, žádný výsledek. Hodnoty jsou v `info["balance"]`.

| | `solver` feab | `solver` calculix |
|---|---|---|
| Volné stupně volnosti a globální síly, mez `equilibrium_tol` | větší ze zbytku a nerovnováhy sil, dělená součty zatížení a reakcí | větší ze zbytku RF - F volných posuvů (v osách uzlu) a nerovnováhy sil, dělená součtem \|F\| + součet \|R\| + (součet \|M\| + součet \|M_R\|) / t_střední |
| Globální momenty | jen se uvedou | k těžišti uzlů, dělené součtem velikostí momentů; mez 1e-4 (.frd má 6 číslic) |

FEAB odmítne:
- díl bez tloušťky > 0 nebo materiál bez E > 0, posunutí, které není konečné číslo;
- žádnou podporu; žádné zatížení, teplotu ani předepsaný posuv;
- `roller` bez směru, směr bez `roller`;
- `shell_moment` se složkou kolem normály skořepiny;
- uzel držený ve dvou soustavách os, které nejde spojit;
- prvek modelu pro tělesa ve skořepinové analýze, analýzu těles na skořepinové síti a obojí naopak.

### Ověření
Uzavřená řešení, `tests/test_shell.py` (bez ccx se přeskočí), vlastním řešičem. Odchylky níže byly změřeny s CalculiX 2.23.
Pás: L 200 x b 10 x t 2 mm, nu 0, E 210 000 MPa.

| Úloha | Odchylka | Mez |
|---|---|---|
| Pás jako konzola, síla na konci 10 N, prvek 2.5 mm (1833 uzlů) [2] | konec -1.1e-5; natočení konce -1e-6; ohybové napětí v L/2 (150 MPa, nahoře tah) -0.46 %; žádné membránové napětí; Fz 10 N, My -2000 N mm; rovnováha 2.4e-7; momenty 2.2e-7 | 1 % |
| Prostě podepřená čtvercová deska a 100, t 1 mm, nu 0.3, q 0.01 MPa, prvek 5 mm [3, tabulka 8] | w +0.54 %; sigma +0.37 %; rovnováha pod 2e-8 | 2 % |
| Její polovina se `symmetry` v x = a / 2 | w +0.64 %; sigma +0.62 % | 2 % |
| Tíha na desce | reakce = rho t A g; hmotnost = rho t A | 1e-6; 1e-9 |
| Posunutí: pásy t1 2, t2 4 mm za sebou, osová síla na konci 100 N, prvek 2 mm (2627 uzlů) [2] | w +4e-7; nahoře 19.9999, dole -10.0 MPa; My -199.9995 N mm; momenty 6.9e-7 | 1e-4; My 1e-5 |
| Pás s momentem na konci M 1000 N mm kolem y, prvek 2.5 mm [2] | konec (14.2857 mm) -3e-7; natočení konce (0.142857 rad) -1e-6, vlastní řešič 9e-4; My -999.9998 N mm; momenty 1e-7 | 1e-4; natočení 2e-3; My 1e-5 |
| Pás s natočením konce theta 0.01 rad [2] | w = theta L / 2 = 1 mm přesně; momenty +-E I theta / L = +-70 N mm na 3e-7 | 1e-4; 1e-5 |

```
konzola        w = F L^3 / (3 E I) + F L / (kappa G A) = 19.0488 mm
deska          w = 0.00406 q a^4 / D       sigma = 0.2874 q a^2 / t^2  (6 beta, beta 0.0479)
posunutí       w = k L1^2 / 2 + k L1 L2 = 1.07143 mm      k = F e / (E I1)      e = (t2 - t1) / 2 = 1 mm
               napětí v L1 / 2 = F / A +- F e / W = 20, -10 MPa      My = -F t2 / 2 = -200 N mm
moment konce   w = M L^2 / (2 E I)         natočení = M L / (E I)
```

V úloze s posunutím mají oba pásy (L1 = L2 = 100, b 10 mm, nu 0) síť na společné dolní ploše (o = -0.5). Síla působí na
střednicové ploše tlustého pásu, o e výš než střednicová plocha tenkého.

Šikmé podpory: pás (prvek 5 mm, 417 uzlů) drží u vetknutí rovina symetrie, `roller` ve směru normály skořepiny a rohový
`roller`. Nese sílu na konci 10 N a tlak 0.005 MPa, jednou v globálních osách a jednou otočený o 30 stupňů kolem z (5 uzlů
v místních osách). V osách pásu:

| Veličina | Rozdíl | Mez |
|---|---|---|
| U | 3.8e-7 největšího posuvu | 1e-6 |
| Síly reakcí; momenty | 3e-6 N; 3.8e-4 N mm z 3000 | 1e-6; 1e-5 |
| Napětí v rámu plochy dva prvky od podpor; u podpor | 3e-6; 4.7e-5 největšího | 1e-5; 1e-4 |
| Průhyb konce proti teorii nosníku se smykem [2] | -2e-5 | 1 % |

- Kombinace zatížení = stav se složeným zatížením na 1e-8 (`tests/test_shell_own.py`): obě plochy, vrstvy, pruty, reakce.
- Vlastní řešič proti CalculiX a uzavřeným řešením: [mixed_model_own](#mixed_model_own). Střecha Scordelis-Lo:
  [ověření](../../verification/cs.md#střecha-scordelis-lo).

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (skořepinový prvek S6, rozvinutí skořepinových prvků do C3D15, *SHELL SECTION s parametrem OFFSET, *TRANSFORM, *BOUNDARY natočení uzlů skořepiny, *CLOAD, *NODE PRINT s parametrem GLOBAL, *NODE FILE, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, 1972 (průhyb konzoly; průhyb od smyku; výstředná osová síla). (neověřeno)
3. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2nd edition. McGraw-Hill, New York, 1959 (kapitola 5, prostě podepřená obdélníková deska pod rovnoměrným zatížením, tabulka 8).

## shell_modal

### Účel
Vlastní frekvence a vlastní tvary plošných dílů s tloušťkou (panely, konzoly) s faktory účasti a efektivními hmotnostmi.

### Metoda
- Geometrie, síť, posunutí a podpory jsou jako u [shell_static](#shell_static). Zatížení se nepoužívá.
- Vlastní řešič: K phi = lambda M phi s maticemi [mixed_model_own](#mixed_model_own) (soustředěná hmotnost skořepin). Postup
  výpočtu vlastních čísel je jako u [modal](analyses_dynamics.md#modal).
- CalculiX: `*FREQUENCY` na rozvinutém modelu C3D15 [1].
- Bez podpory je model volné těleso: před `modes` pružnými tvary je 6 tvarů tuhého tělesa na 0 Hz (`rigid` True).
- Výsledky (`ModalResults`): frekvence [Hz], vlastní čísla [(rad/s)^2], tvary normované hmotností, faktory účasti a efektivní
  hmotnosti v x y z rx ry rz (natočení k počátku) a jejich celek. Celek je hmotnost volných stupňů volnosti. Vlastní řešič
  dává i natočení tvarů, která potřebují [analýzy odezvy](#shell_response).

### Proč tato volba
- Samostatný typ ze stejných důvodů jako [shell_static](#shell_static).
- CalculiX řeší volné těleso bez posunu spektra. Jeho tabulka vlastních čísel uvádí šest tvarů tuhého tělesa (kolem 1e-3
  proti 2.8e6 prvního pružného tvaru zkušebního pásu). Tvary a řádky faktorů účasti mají stejné pořadí, takže není potřeba
  jiné párování.

### Vnitřní postup
- Nastavení: `modes` 10. `solver` feab, `joint` hinge, `beams` 0, `material_temperature` prázdné, `threads` 0 a `keep_files` 0
  jsou jako u [shell_static](#shell_static).
- Vlastní řešič: tvar tuhého tělesa se pozná podle průběhu posuvů, viz [modal](analyses_dynamics.md#modal).
- CalculiX: tvar je tuhý, když je |lambda| pod 1e-6 krát největší |lambda| výpočtu. Frekvence, faktory, hmotnosti a tvary jsou
  ze souboru .dat (7 platných číslic).
- V této verzi není: předpětí.

### Kontroly
- Každý materiál potřebuje hustotu. Méně pružných tvarů z CalculiX, než kolik bylo požadováno: chyba.
- Vlastní řešič: když má tvar tuhého tělesa volné zakřivené skořepiny víc než 1 % první pružné frekvence, varování řekne, že
  je síť příliš hrubá.
- Kontroly tloušťky a prvků modelu jako u [shell_static](#shell_static).

### Ověření
`tests/test_shell.py` (bez ccx se přeskočí) vlastním řešičem; odchylky byly změřeny s CalculiX 2.23:

| Úloha | Reference | Odchylka | Mez |
|---|---|---|---|
| Pás L 200 x b 10 x t 2 mm, nu 0, vetknutý v x = 0 | f_1 = 41.7758 Hz [2] | 41.7734 Hz, -5.7e-5 | 1 % |
| Prostě podepřená čtvercová deska a 100, t 1 mm, nu 0.3 | f_11 = 491.71 Hz [3] | -0.30 % | 2 % |
| Její tvary (1, 2) a (2, 1) | 2.5 f_11 | -0.18 % | 3 % |
| Její efektivní hmotnost tvaru (1, 1) v z | 64 / pi^4 hmotnosti desky | +0.04 % | 3 % |
| Pás bez podpory, prvek 2.5 mm | 6 tvarů na 0 Hz; f = 265.830 Hz [2] | 265.749 Hz, -3.1e-4 | 1 % |
| Jeho celková efektivní hmotnost | rho L b t | zaokrouhlení | 1e-5 |

```
nosník   f = beta^2 / (2 pi L^2) sqrt(E I / (rho A))      beta = 1.875104 vetknutý, 4.730041 volný
deska    f_11 = (pi / 2) (2 / a^2) sqrt(D / (rho t))      tvar sin(pi x / a) sin(pi y / a)
```

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, skořepinový prvek S6, faktory účasti a efektivní modální hmotnost v souboru .dat). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (dotisk Krieger 2001) (konzolový nosník, lambda_1 = 1.87510; volný nosník, lambda_1 = 4.73004).
3. A. W. Leissa: Vibration of Plates, NASA SP-160. NASA, Washington, 1969 (kapitola 4, prostě podepřená obdélníková deska).

## shell_layup

### Účel
Vrstvené skořepiny (PCOMP v Nastranu): potahy z uhlíkového kompozitu (CFRP), lamináty, potah panelu po vrstvách. Výsledek má
napětí ve vrstvách a porušení první vrstvy.

### Metoda
Příkaz `set_shell_layup(part, plies, reference)`:
- `plies`: {material, thickness, angle} od spodu (proti normále plochy) nahoru;
- `angle`: od směru `reference`, promítnutého do dílu, k vláknu, kolem normály;
- materiál vrstvy je izotropní, nebo ortotropní s E = E1 ve směru vlákna, E2, E3, nu = nu12, nu13, nu23, G12, G13, G23;
- pevnosti vrstvy: `ply_Xt`, `ply_Xc`, `ply_Yt`, `ply_Yc`, `ply_S`.

Tuhost vlastního řešiče podle klasické teorie laminátu (CLT) [1], z od středu laminátu:

```
A = součet Qbar_k (z_k+1 - z_k)      B = 1/2 součet Qbar_k (z_k+1^2 - z_k^2)      D = 1/3 součet Qbar_k (z_k+1^3 - z_k^3)
Qbar = T_eps^T Q T_eps               napětí ve vrstvě = Q T_eps eps(z)
```

Výsledky vrstev: přetvoření mezi dolní a horní plochou prvku jsou lineární po tloušťce. Dávají napětí na obou plochách každé
vrstvy. Součinitel rezervy R je násobek zatížení do porušení první vrstvy podle `failure_criterion` (`tsai_wu`, `tsai_hill`,
`max_stress`); FI = 1 / R.

`info["laminate"]` má pro každý stav a díl nejmenší R s jeho prvkem, vrstvou, plochou a napětím ve vrstvě. Pro každou vrstvu má
nejmenší R a největší |sigma1|, |sigma2|, |tau12|. V okně je to karta Vrstvy panelu Výsledky; napětí na horní a spodní ploše
skořepiny jsou samostatná pole (`Sxx top [MPa]`, `Sxx bottom [MPa]`), `Sxx [MPa]` je napětí ve střední ploše.

### Proč tato volba
- CLT je standard výpočtu porušení první vrstvy. Příčná smyková napětí se neuvádějí (tenké lamináty).
- Napětí ve vrstvách se berou z přetvoření, ne z uzlových napětí CalculiX, který je extrapoluje a průměruje přes vrstvy.

### Vnitřní postup
- Díl musí být rovinný s jednou normálou prvků. Tloušťka je součet vrstev a nahrazuje tloušťku z `set_shell_thickness`;
  hmotnost na plochu je součet rho_k t_k.
- Vlastní řešič: přetvoření jsou průměr přes rohy faset prvku.
- Numerika je v `feab/kernel/laminate.py` pro oba řešiče.

Co vědět o `solver` calculix:
- Průřez je `*SHELL SECTION, COMPOSITE` s jednou `*ORIENTATION` na vrstvu a `*ELASTIC, TYPE=ENGINEERING CONSTANTS` [3].
  CalculiX rozvine každý S6 do jednoho C3D15 na vrstvu a vrstvy integruje sám, bez rozmazaného průřezu.
- Přetvoření jsou v těžišti prvku, z rozvinutých uzlů první a poslední vrstvy.
- CalculiX 2.23 nezapisuje síly rozvinutých uzlů kompozitního prvku (změřeno: nula). Moment reakce jediné podpory se proto
  bere z globální rovnováhy a u více podpor se neuvádí (NaN). Rovnováha momentů se nekontroluje (`moment_imbalance` None).
  Rovnováha sil se kontroluje.

### Kontroly
FEAB odmítne: žádnou vrstvu, vrstvu bez tloušťky, neznámý materiál, materiál vrstvy bez E, zakřivený díl, otočené normály, směr
`reference` kolmý k dílu, neznámé kritérium.

### Ověření
`tests/test_laminate.py`:

| Úloha | Výsledek |
|---|---|
| Izotropní vrstvy pod libovolným úhlem | A = Q t, B = 0, D = Q t^3 / 12 |
| Qbar(90); symetrická skladba; [0/90] | prohozené osy; B = 0; B11 ručně |
| Maximální napětí, Tsai-Hill, Tsai-Wu [2] ručně | 1e-12 |
| Přetvoření tri6 lineárního pole posuvů | přesně |
| Pás CFRP [0/90/90/0], síla na konci, CalculiX | w = F L^3 d11 / (3 b) do 3 %; sigma1 vnější vrstvy u vetknutí do 10 % |
| [0/90] staticky určitě podepřený pod N, CalculiX | přetvoření obou ploch = eps0 -+ t/2 kappa z ABD^-1 (eps_x 1e-4, eps_y 2e-3); průhyb kappa L^2 / 8 na 1e-3 |
| Dvě ocelové vrstvy proti prosté ocelové skořepině, změřeno s CalculiX | průhyb 3e-6, frekvence 1e-5 |

Znaménko průhybu [0/90] určuje pořadí vrstev. Vlastní řešič proti CalculiX, [0/90/0]: [mixed_model_own](#mixed_model_own).

### Zdroje
1. R. M. Jones: Mechanics of Composite Materials, 2. vydání. Taylor & Francis, 1999 (CLT, Tsai-Hill, Tsai-Wu).
2. S. W. Tsai, E. M. Wu: A general theory of strength for anisotropic materials. J. Compos. Mater. 5 (1971) 58-80.
3. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*SHELL SECTION, COMPOSITE; *ORIENTATION).

## mixed_model

### Účel
Tělesa a skořepiny v jednom modelu (družice: panely a konzoly). `shell_static` a `shell_modal` přijmou síť dílů těles (tet10)
a skořepinových dílů (plochy bez tělesa).

### Metoda
- Síť: tělesa a volné plochy se fragmentují společně. Hrana skořepiny, která leží na ploše tělesa, se do plochy otiskne a obě
  sdílejí její uzly. Skořepinové díly následují za díly těles; plocha t bez názvu dostane název `Shell<t>`.
- Plochy těles nesou jen zatížení a podpory. Tělesa si ponechají své materiály (i ortotropní) a hustoty. `shell_acceleration`
  zatíží tělesa i skořepiny.
- Uzel samotných těles nemá natočení: jeho natočení se nikdy nedrží.
- V uzlech samotných těles platí horní = střední = dolní = napětí tělesa.

**Spoj je čára.** Uzly tělesa nemají natočení, takže hrana skořepiny na ploše tělesa je kloub kolem této čáry. Zvolte spoj:

| `joint` | Sdílený uzel | Použití |
|---|---|---|
| `hinge` (výchozí) | sdílí jen posuvy | skořepina je proti otočení držena jinde, nebo nese jen membránové síly |
| `rigid` (vlastní řešič) | i jeho natočení sledují těleso | spoj přenáší ohyb (přivařená nebo přilepená deska) |

Model, který od kloubu potřebuje ohyb, je mechanismus: `shell_static` skončí s důvodem, `shell_modal` ukáže nulovou frekvenci.

### Proč tato volba
- Sdílené uzly jsou nejjednodušší konformní spoj a nepotřebují vstup uživatele. Síťovač dotýkající se tělesa fragmentuje
  stejně.
- Jeden typ analýzy slouží skořepinám s tělesy i bez nich. `static` a `modal` zůstávají jádrem tet10 a smíšenou síť odmítnou.

### Vnitřní postup
Síť: `feab/mesh/worker.py`. Tuhý spoj: [mixed_model_own](#mixed_model_own).

Co vědět o `solver` calculix (změřeno s CalculiX 2.23):
- CalculiX připojí rozvinutou skořepinu k tělesu jen v uzlu střednicové plochy. Spoj tak má místní poddajnost závislou na síti
  (slabou, logaritmickou). Konec desky níže se posune o 5.5 % (velikost 2.5) a o 9.7 % (velikost 1.25) víc než F L / (E b t).
  Přetvoření a napětí dál od spoje jsou přesné.
- Tuhý spoj není možný: CalculiX neuplatní `*EQUATION` na natočeních uzlu skořepiny (vyzkoušeno s natočením okolních uzlů
  tělesa metodou nejmenších čtverců: model zůstane mechanismem). `*BOUNDARY` na nich funguje: deska se pak ohýbá jako
  vetknutá, 0.2 % od teorie nosníku. Skořepinu tam proto držte v natočení, nebo ji spojte po ploše.
- Ve sdíleném uzlu je RF síla rozvinuté skořepiny. Kontrola zbytku tyto uzly vynechá; globální rovnováhy zůstávají.

### Kontroly
FEAB odmítne: `static` nebo `modal` na smíšené síti, síť hex20 se skořepinovými díly, skořepinový díl bez tloušťky, moment na
uzlech těles, `joint` rigid se `solver` calculix. Mechanismus je chyba, která jmenuje kloub.

### Ověření
`tests/test_shell_mixed.py`, `solver` calculix: deska 20 x 30 x 2 stojí na kvádru 20 x 20 x 10 (1000krát tužším). Spoj sdílí
17 uzlů (velikost 2.5).

| Úloha | Výsledek |
|---|---|
| Osová síla na konci | membránové napětí F / (b t) na 5e-3; přetvoření dál od spoje F / (E b t) na 1e-3; posuv konce do 8 % od F L / (E b t); reakce = F |
| Tíha | reakce = tíha kvádru a desky na 1e-6 |
| Modální analýza | kloubový tvar s nulovou frekvencí |
| Příčná síla na konci | chyba vysvětlí kloub |
| `static` na smíšené síti | odmítne se |

Táž deska s tuhým spojem vlastního řešiče: [mixed_model_own](#mixed_model_own).

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (shell elements, expansion, connection to volume elements).

## mixed_model_beams

### Účel
Nosníky vedle skořepin a těles: rám družice, lišty, výztuhy panelů. S nastavením `beams` 1 vstoupí pruty rámu projektu
(`set_frame`) do `shell_static` a `shell_modal`. Bez něj zůstane rám mimo, takže může sloužit jen rámovým analýzám. Kód:
`feab/analyses/_beams.py`.

### Metoda
Uzel rámu, který leží na uzlu sítě (do 1e-6 x velikost modelu), je tímto uzlem. Ostatní uzly rámu jsou nové uzly.

| Uzel rámu na | `solver` feab | `solver` calculix |
|---|---|---|
| uzlu skořepiny | tuhý ve všech natočeních | tuhý kolem dvou os v rovině skořepiny, **kloub kolem normály skořepiny** |
| uzlu tělesa | kulový kloub; s `joint` rigid sledují natočení těleso | kulový kloub |

Pruty:
- Prut po uzlech skořepiny (výztuha na zasíťované čáře, přímé nebo po jejím oblouku) vezme tyto uzly po řadě jako uzly svých
  prvků. Od konce ke konci jich musí být lichý počet (roh, střed hrany, roh hran tri6).
- Jiný prut dostane `segments` kvadratických prvků na nových uzlech. 0 = ceil(L / max(velikost sítě, 2 x výška průřezu)),
  nejméně 2; na oblouku také nejvýš 2 x `arc_angle` na prvek.
- Zakřivené pruty (`through`): všechny uzly prvků leží na kružnici začátek - through - konec. Osa prvku x je tětiva; z je
  normála oblouku (`arc_up` normal), směr ke středu (`arc_up` radial) nebo `up`.
- Příhradové pruty (`kind` truss): jen osová síla N, libovolný průřez, ve statice polovina hmotnosti v každém konci. Uzel
  samotných příhradových prutů nemá natočení.
- Průřezy (jejich osa z podle `up` a `roll`) a uvolnění (`release_start`, `release_end`): s vlastním řešičem libovolné. CalculiX
  bere rect, circle, tube, rhs a uvolnění T, My, Mz najednou.

Zatížení a podpory: `frame_support` (držené složky, bez pružin), `node_load` (síla a moment v uzlu rámu)
a `shell_acceleration` (zatíží i pruty). Podpora na výběru drží i připojený uzel rámu. Ostatní prvky modelu pro rámy se
odmítnou.

Výsledky:
- Uzly nosníků následují v U a v reakcích za uzly sítě (pohledy ořežou pole na uzly sítě).
- `info["beams"]`: pro každý prut průřez, osy, čísla uzlů od začátku do konce, spoje a hmotnost.
- `ShellStaticResults.beam_forces[case][member]` (`shell_static`): s = vzdálenost od počátečního uzlu (na oblouku po něm) a N Vy
  Vz T My Mz na začátku a na konci každého prvku. Znaménka jako [frame_static](analyses_frames.md#frame_static): N tah,
  M_y = int z sigma dA, M_z = -int y sigma dA.
- `info["beam_forces"]`: pro každý stav a prut největší |hodnota| každé z nich a síly na koncích.

### Proč tato volba
- Sdílené uzly jsou praxe Nastranu (CBAR / CBEAM na uzlech desek), se kterým se FEAB porovnává.
- Vlastní nosník je přesný pro uzlová zatížení a bere každý průřez. CalculiX spojí skořepiny a nosníky v natočení jen přes
  své rozvinuté prvky.

### Vnitřní postup
Vlastní řešič: dva Timošenkovy prvky na kvadratický prvek, viz [mixed_model_own](#mixed_model_own).

Co vědět o `solver` calculix (vše změřeno s CalculiX 2.23). Nosník je B32R, který CalculiX rozvine do C3D20R. V uzlu sdíleném
se skořepinou tvoří rozvinutý nosník a skořepina tuhý celek („knot“).

Průřezy, volná konzola:

| Průřez | B32R | Ohyb, 400 mm, vlastní tíha | Zkroucení / (T L / (G J)) | Osová síla na konci, 50 mm, 2 až 10 prvků | Moment (1000, 0, 0) na prutu podél (1, 1, 0) působí jako |
|---|---|---|---|---|---|
| rect | RECT, h podél osy průřezu z (směr 1), b podél y | do 0.4 % | 0.85 (6 x 4, 8 x 4, 6 x 6) | +5 % až +30 % (6 x 6) | (1000, 153, 0) |
| tube | PIPE | -0.5 % (tenká stěna) až -1 % (12 x 1.5) | 1.000 | +18 % až +470 % (12 x 1.5) | (1000, 333, 0) |
| circle | PIPE se stěnou = poloměr | -0.7 % (CIRC: -2.3 %) | 1.000 | | |
| rhs | BOX s ostrými rohy | do 0.4 % | 0.79 - 0.81 | | (1000, 111, 0) |

- Zkroucení BOX se porovnává s J zaobleného rhs z FEAB. Ten má o 8 - 15 % menší A a I než BOX.
- Osamělé síly: CalculiX rozloží sílu na rozvinutý průřez, který se místně deformuje, víc s kratšími prvky (u PIPE kmitá osové
  přetvoření po celé délce prutu). Průhyb v ohybu to neovlivní. Proto je automatická délka prvku nejméně dvojnásobek výšky
  průřezu.
- Zrychlení: `*DLOAD GRAV` na prutech (osová vlastní tíha přesně na 1e-7; jako uzlové síly +25 % u PIPE). Pro reakce a kontroly
  si FEAB nechává uzlové síly rho A L (1/6, 2/3, 1/6).
- Momenty: moment v uzlu bez knotu zavede CalculiX přes střední natočení průřezu (gen3dforc [3]). Správně je to jen kolem os
  průřezu. FEAB dá takovému uzlu osy prutu (`*TRANSFORM`), potom je to přesné (1.5e-5).
- Kloub kolem normály skořepiny: tři rozvinuté uzly skořepiny leží na normále, takže knot kolem ní nemá tuhost. Moment kolem
  normály na nosníku z jednoho uzlu skořepiny je mechanismus a kontrola rovnováhy ho zastaví s tímto důvodem. Výztuhy ani
  nosníku na dvou a více uzlech skořepiny se to netýká.
- Poisson: knot drží průřez tuze. Při nu 0.3 byla výztuha sdílející každý uzel v ohybu 1.35krát tužší,
  = (1 - nu) / ((1 + nu) (1 - 2 nu)). Materiál nosníku má proto E ve všech směrech, nu = 0 a G = E / (2 (1 + nu)) se skutečným
  nu, v osách prutu. Táž výztuha je pak 0.05 % od teorie nosníku; volný nosník se nezmění. Izotropní nu = 0 by dalo G = E / 2:
  o 30 % tužší v krutu a ve smyku.
- Vlastní nosník FEAB nejde ke skořepině CalculiX připojit tuze: `*SPRING` ani `*EQUATION` na natočení uzlu skořepiny na
  skořepinu nepůsobí.
- Uvolnění: uvolněný konec je nový uzel svázaný s uzlem rámu ve třech posuvech (`*EQUATION`), kulový kloub. Rovnice na natočení
  rozvinutého nosníku nepřenese krut, takže částečné uvolnění (jen My) není možné.

Otevřené průřezy (I, U, L, T) v CalculiX nejsou možné:
- Obecný průřez nosníku U1 je přesný, ale U1 se v modelu s rozvinutými prvky zastaví („first thickness ... is zero“).
- Pásy RECT s posunutím na stejných uzlech se ohýbají správně (T 60 x 4 + 56 x 4, konzola: +1.7 %, se smykem +0.8 %). V krutu
  jsou asi 100krát tužší: pásy zůstanou svázané v každém uzlu.

Příhradové pruty jsou SPRINGA (k = E A / L, jen posuvy) s hmotnostmi rho A L / 2 v koncích; N = k (u_konec - u_začátek) . e:
- Ne T3D2: CalculiX ho rozvine jako nosník a sdílený uzel by byl knot, takže by prut přenášel momenty. Změřeno na uzlu
  skořepiny: protažení F / k na 1e-7.
- Síla SPRINGA se počítá na deformované přímce i v lineárním kroku a přejde do dalšího kroku jako předpětí. Po stavu se 100 N
  v prutu byl průhyb od vlastní tíhy o 5.5 % menší. Model s příhradovými pruty proto běží jako jedna úloha CalculiX na
  zatěžovací stav.
- Volné směry uzlů příhradových prutů se vynechají z reakcí a z kontroly zbytku, stejně tak uzly spojů nosníků.

Vnitřní síly: CalculiX je zapíše jen s OUTPUT=2D, což vylučuje 3D výstup skořepin („SECTION FORCES and OUTPUT=3D are mutually
exclusive“). FEAB je počítá z napětí v integračních bodech (`*EL PRINT`) a z 20 uzlů každého C3D20R (.frd):

```
f = součet B^T sigma w det J - součet N rho a w det J        (druhý člen: objemové zatížení *DLOAD GRAV)
```

Síly na 8 uzlech koncové stěny, sečtené a vztažené k uzlu nosníku, jsou síly na konci: (-) na začátku, (+) na konci. Na oblouku
jsou v osách tečny. 7 číslic souboru .dat dává rovnováhu prvku asi na 1e-6. Schéma je z CalculiX [3]:

| Průřez | Body | Polohy a váhy |
|---|---|---|
| RECT (gauss3d13) | 2 x 5 x 5, nejdřív 8 Gaussových bodů | 1D pravidlo 0, +-1/sqrt 3, +-sqrt(6/7); váhy 28/45, 27/55, 98/495 |
| PIPE | 2 x 8 na kružnici | poloměr sqrt((1 + (r_i/r_o)^2) / 2) v jednotkách r_o; váha pi/4 (1 - (r_i/r_o)^2) / 2 |
| BOX (beamintscheme) | 2 x 16 podél stěn | |

Export do Nastranu: dvojice CBAR na prvek prutu s PBAR z hodnot průřezu FEAB, CROD pro příhradové pruty, MPC pro uvolněné konce
([feab-nastran](../../../modules/feab-nastran/docs/cs.md)).

V této verzi není: spojitá zatížení prutů a teploty prutů.

### Kontroly
FEAB odmítne s oběma řešiči:
- prut po sudém počtu uzlů skořepiny (končí v uzlu uprostřed hrany), uvolnění příhradového prutu;
- prvek modelu pro rámy bez `beams` 1 nebo bez prutů, neznámý uzel rámu, pružinu ve `frame_support`;
- moment na uzlu samotných příhradových prutů nebo těles, teplotní zatížení (nastavte `beams` 0).

Se `solver` calculix také:
- průřez jiný než rect, circle, tube, rhs, přepsání hodnot průřezu;
- uvolnění jiné než T, My a Mz najednou, T uvolněné na obou koncích (prut by se protáčel);
- moment na volném uzlu nosníku, který je držen jen v některých globálních směrech.

### Ověření
`tests/test_shell_beams.py` (E 210 000 MPa, nu 0.3), změřeno s CalculiX 2.23. Rameno = trubka 12 x 1.5, délka 50 mm, 10 prvků,
ze středu volné hrany vetknutého pásu 50 x 10 x 2.

| Úloha | Odchylka |
|---|---|
| Výztuha: vetknutý pás 100 x 10 x 1 s tyčí 4 x 8 na čáře y = 5 (40 prvků), síla na konci 10 N, Timošenko s I = tyč + pás desky | průhyb -0.06 %; reakce 1e-6, moment 1e-5; tíha 1e-6; rovnováha 6e-11 |
| Totéž, modální analýza, Euler-Bernoulli | v rovině (tyč h b^3 / 12 + deska t w^3 / 12) -0.39 %; z roviny -0.42 % |
| Rameno, síla na konci | EI z kubického členu průhybu na s <= 30 mm -1.0 %; Vz = F, My = F (L - s) 3e-7 |
| Rameno, vlastní tíha podél osy | protažení rho a L^2 / (2 E) 4e-6; N = rho A a (L - s) 1e-6; tíha 6e-7; rovnováha 4e-8 |
| Rameno, krouticí moment a moment kolem y na konci | T a My 1e-6; konec prvku = začátek dalšího 1e-6 |
| RECT 4 x 8 a BOX 12 x 8 x 1, síla na konci | N, Vz, My 1e-6 |
| Moment (1000, 0, 0) na trubce podél (1, 1, 0) v rovině pásu | T a My 1.5e-5; moment reakce 5e-5 |
| Příhradový prut (test používá vlastní řešič), vzdálený konec držený napříč | protažení F L / (E A) 1e-7; N 1e-6; reakce = tíha 7e-6 (síla druhého řádu SPRINGA), na vzdáleném konci polovina prutu; prut v modální hmotnosti |
| Rameno J - M - T, začátek uvolněný, T kloubově, síla v M | My = 0 v kloubu, -F L / 4 v M na 1e-4; reakce F / 2 |
| Čtvrtkruh R 40, trubka 8 x 1, síla na konci | vnitřní síly = statika 2e-6; konec = vlastní rám s tětivami po 0.5 stupně na 1.0 % |

- Moment kolem normály skořepiny na nosníku z jednoho uzlu skořepiny dá chybu rovnováhy s jejím důvodem.
- Vlastní řešič: [mixed_model_own](#mixed_model_own).

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (B32R, *BEAM SECTION RECT / PIPE / BOX, *ORIENTATION,
   *ELASTIC TYPE=ENGINEERING CONSTANTS, knots of expanded elements, *DLOAD GRAV, *USER ELEMENT U1). https://www.dhondt.de/ccx_2.23.pdf
2. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, 1972 (cantilever deflection with shear;
   natural frequencies of a cantilever).
3. Zdrojový kód CalculiX 2.23, G. Dhondt (GPL): src/gauss.f (gauss3d13, weight3d13), src/beamintscheme.f (PIPE, BOX),
   src/e_c3d.f (integrace rozvinutého nosníku), src/gen3dforc.f (momenty v uzlech nosníku: knot nebo střední pootočení).
   https://github.com/Dhondtguido/CalculiX

## shell_heat

### Účel
Vedení tepla v tenkých dílech (`heat`, `transient_heat`) na síti tri6 plošných dílů, samotných nebo s tělesy, a teplotní
napětí z něj.

### Metoda
Jedna teplota přes tloušťku:

```
K_ij = integrál k t grad N_i . grad N_j dA        C_ij = integrál rho cp t N_i N_j dA
```

- Skladba dává součet přes vrstvy: k podél vlákna, k2 napříč, otočené o úhel vrstvy.
- Skořepina a těleso, které sdílejí uzly, sdílejí i jejich teploty: teplo prochází spojem bez odporu.
- Skořepina má dvě strany: horní (strana normály prvku) a dolní. `convection` a `radiation` mají pole `side` (`top`, `bottom`,
  `both`; výchozí `top`), `cavity_radiation` a `solar_load` seznam `sides` (jedna na výběr, prázdný = top). **Panel ve vesmíru
  obvykle potřebuje `both`.**
- Teplotní napětí: `shell_static` s `temperature_field`, `uniform_temperature` nebo `temperature_expression`. Volné přetvoření
  alpha dT každé vrstvy, rovnoměrné přes její tloušťku, dá teplotní N a M (M u posunutí nebo nesymetrické skladby).

### Proč tato volba
Kovový panel tloušťky 2 mm má Bi = h t / k pod 0.001: rozdíl přes tloušťku je zanedbatelný. Pro sendvič nebo izolaci, kde se
strany liší, použijte tělesa nebo dvě skořepiny s [contact_conductance](kernel.md#contact_conductance).

### Vnitřní postup
Bloky skořepin (`feab/kernel/heat.py`) se přičtou k blokům tet10. Každá strana je samostatná plocha se stejnými uzly. Napětí
`shell_static` volné přetvoření odečtou.

### Kontroly
- Odmítne se: skořepinový díl bez tloušťky, teplotní tabulka k nebo cp na skořepinovém dílu.
- Teplota v `shell_static` potřebuje vlastní řešič (`solver` feab), nenulové alpha (ortotropní vrstva může mít 0) a `beams` 0.
- Tepelná bilance jako u těles ([equilibrium_checks](kernel.md#equilibrium_checks)).

### Ověření
`tests/test_shell_heat.py` (teplo) a `tests/test_shell_thermal_stress.py` (napětí):

| Úloha | Mez |
|---|---|
| Žebro s přestupem na obou stranách proti cosh [1] | T 0.01 K; tepelný tok v patě 5e-3 |
| Plášť na kvádru; skladba podél a napříč vlákna | 1e-9 |
| Přechodový děj pásu proti stejnému tenkému tělesu, ohřev 100 K | 0.25 K |
| Stínicí plech mezi dvěma deskami [1] | T 0.05 K; teplo 3 % |
| Bráněná roztažnost -E alpha dT / (1 - nu) | 1e-9 |
| Volná roztažnost: žádné napětí; plášť na tělese: žádné napětí | 1e-5 MPa; 1e-4 MPa |
| Timošenkův bimetalový pás [2]: průhyb, napětí ve vrstvě | 5e-3 |

### Zdroje
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (žebra, stínicí plechy). (neověřeno)
2. S. P. Timoshenko: Analysis of bi-metal thermostats. J. Opt. Soc. Am. 11 (1925) 233-255. (neověřeno)

## shell_response

### Účel
`harmonic`, `random_vibration` a `response_spectrum` skořepinového nebo smíšeného modelu. Vazba `basis` míří na analýzu
`shell_modal` vlastního řešiče.

### Metoda
- Rovnice jsou jako u [harmonic](analyses_dynamics.md#harmonic), [random_vibration](analyses_dynamics.md#random_vibration)
  a [response_spectrum](analyses_dynamics.md#response_spectrum), se 6 stupni volnosti v uzlu.
- K a M jsou z [mixed_model_own](#mixed_model_own) (soustředěná hmotnost skořepin). Vlastní tvary mají svá natočení a vynechané
  tvary statickou korekci.
- Napětí se počítají na horní a dolní ploše. Výsledek si v každém uzlu nechá větší napětí von Mises z obou. Náhodné kmitání si
  nechá plochu s větší RMS, se všemi jejími spektrálními momenty.
- Zatížení: `sine_base`, `random_base`, `shock_base`; v `harmonic` také zatížení skořepin.
- **Sonda ukazuje jen napětí horní plochy.** Bere nejbližší bod skořepiny.

### Proč tato volba
Stejná superpozice slouží tělesům i skořepinám; liší se jen neznámé a výpočet napětí. Tvary z CalculiX nemají natočení uzlů,
proto nemohou být bází.

### Vnitřní postup
Nastavení `solver`, `joint`, `beams` a `material_temperature` se berou z báze, podpory také. Kód: `feab/analyses/_response.py`,
`_shell_space.py`.

### Kontroly
- Odmítne se: báze z CalculiX, jiné podpory než v bázi, zatížení pro tělesa, sonda mimo skořepinu, vazba `base_state`
  (skořepinový model nemá šrouby).
- `transient`, `buckling` a nelineární typy skořepiny neberou.

### Ověření
`tests/test_shell_response.py`:
- modální = přímá metoda; 0.01 Hz = `shell_static`;
- konzolový pás v rezonanci, pod bílým šumem (Miles) a pod rázovým spektrem: posuv do 1.2 % od prvního tvaru nosníku.

`tests/test_shell_e2e.py`:
- slunce, infračervené záření, teplotní napětí a náhodné kmitání jednoho modelu STEP;
- deska na kvádru s tuhým spojem a šikmou podporou: modální = přímá metoda do 1 %.

### Zdroje
Viz [analýzy: harmonic](analyses_dynamics.md#harmonic).

## mixed_model_own

### Účel
Vlastní řešič analýz `shell_static` a `shell_modal` (`solver` feab, výchozí) pro skořepiny, tělesa a pruty rámu v jedné
soustavě. Bere, co CalculiX neumí:
- ohybově tuhý spoj skořepin a nosníků s tělesy (`joint` rigid);
- jakýkoli průřez rámu (I, U, L, T, přepsané hodnoty) a jakékoli uvolnění konců;
- nosník na jednom uzlu skořepiny bez kloubu kolem normály.

Kód: `feab/analyses/_mixed.py`, prvek `feab/kernel/shell.py`.

### Metoda
Jedna soustava má 6 stupňů volnosti v uzlu. Skořepinový prvek na síti tri6:
- Membrána: šestiuzlový trojúhelník v rovinné napjatosti v rovině rohů prvku.
- Ohyb: DKT [1] na každé ze čtyř rovinných faset tri6. Bez příčného smyku.
- Vrtací natočení: penalizace váže natočení kolem normály na natočení membrány (gamma = G [2]). Podíl 1e-4 v každém rohu fasety
  odstraní dva tvary bez energie na pravidelných sítích.
- Soustředěná hmotnost.

Průřez k ploše sítě, C = tuhost v rovinné napjatosti, z_m = -o t = střednicová plocha:

```
[N; M] = [A B; B D] [eps0; kappa]       prostá stěna: A = t C, B = 0, D = t^3 / 12 C       skladba: CLT
posunutí: B' = B + z_m A,  D' = D + 2 z_m B + z_m^2 A
napětí v z = z_m + t/2, z_m, z_m - t/2:  eps(z) = eps0 + z kappa, s C nebo s Qbar horní / dolní vrstvy
```

Tělesa a pruty:
- Tělesa: tet10 z FEAB (tuhost a konzistentní hmotnost) na posuvech jejich uzlů.
- Pruty: každý kvadratický prvek jsou dva přesné Timošenkovy prvky z [frame_static](analyses_frames.md#frame_static) s hodnotami
  průřezu a hlavními osami z FEAB a s konzistentní hmotností.
- Uvolnění: statická kondenzace, libovolná sada. Příhradové pruty: oba konce kloubové, bez kroucení.
- Zrychlení prutů působí jako zatížení prvků (ekvivalentní síly a momenty), takže uzlové řešení rámu je přesné.

Spoj s tělesem (`joint`), v uzlu skořepiny nebo nosníku, který je i uzlem tělesa:
- `hinge` (výchozí): sdílí jen posuvy, jako v CalculiX.
- `rigid`: jeho tři natočení sledují těleso, theta = 1/2 rot u, průměr přes prvky tet10 v uzlu. Tuhý pohyb tělesa dá theta
  přesně, takže vazba nepřidá zatížení. Uzel s drženým natočením si nechá svou podporu.

Výsledky jsou jako u [shell_static](#shell_static) a [shell_modal](#shell_modal). Uzel nosníku mimo skořepiny má plné natočení.
Vnitřní síly prutů jsou na koncích jejich prvků.

### Proč tato volba
- CalculiX na natočení skořepiny nic neváže (žádnou rovnici ani pružinu: změřeno) a jeho obecný nosník U1 se skořepinami
  neběží. Vlastní soustava má všechny stupně volnosti explicitně.
- DKT: panely družic a plechové díly jsou tenké. Soustředěná hmotnost je kladná a jednoduchá a první ohybová frekvence je do
  0.1 % od CalculiX.
- Rotace pole posuvů tělesa je natočení materiálu ve spoji, obvyklá vazba skořepiny na těleso.
- Membrána je nejlepší ze tří variant (změřeno, 1 = reference):

| Membrána | Střecha Scordelis-Lo, 4 / 8 / 16 prvků | Pás ohýbaný ve své rovině |
|---|---|---|
| v rovině rohů (zvolená) | 1.031 / 1.001 / 0.995 | 0.981 / 0.994 / 0.997 |
| na zakřiveném tri6 | 0.25 / 0.51 / 0.79 (zamyká se) | |
| Allmanovy fasety | | o 2 - 4 % tužší |

### Vnitřní postup
Neznámé u_r jsou volné stupně volnosti v osách uzlů:

```
u = Q u'                    Q = osy uzlů (šikmé podpory)
u' = T u_r + u_p            T = volné stupně volnosti a natočení tuhých spojů, u_p = držené hodnoty
K_r = T^T Q^T K Q T         F_r = T^T Q^T (F - K u_p)          reakce = K u - F v držených stupních volnosti
```

- Natočení bez tuhosti (uzly samotných těles nebo příhradových prutů) se drží na nule.
- Uzlová síla skořepiny s posunutím dostane moment -o t n x F, takže působí na střednicové ploše jako v CalculiX.
- Přímý řešič a řešič vlastních čísel jsou z jádra.

### Kontroly
- Mechanismus je chyba s pravděpodobnou příčinou: čárový spoj s `joint` hinge pod momentem kolem něj, prut, který se může
  volně otáčet.
- Zbytek a globální rovnováha sil mají mez `equilibrium_tol` ([shell_static](#shell_static)).
- Odmítne se: `joint` rigid se `solver` calculix, volný stupeň volnosti bez hmotnosti v `shell_modal`.

### Ověření
`tests/test_shell_own.py`. Prvek:

| Úloha | Výsledek |
|---|---|
| Konstantní křivost (DKT), konstantní membránové přetvoření | přesně |
| Tuhé tvary prvku | 6 (osamělý prvek má 2 další, jen z vrtacích natočení) |
| Čtvercová deska pod rovnoměrným zatížením, 16 x 16, Kirchhoff | prostě podepřená 0.9994, vetknutá 1.002 |
| Pás ohýbaný ve své rovině, 20 x 2, Timošenko | 0.9965 |
| Střecha Scordelis-Lo, 8 x 8 [3] | 1.0008 z 0.3024 |

Modely proti uzavřeným řešením a `frame_static`:

| Úloha | Výsledek |
|---|---|
| Deska 20 x 30 x 2 na tuhém kvádru, `joint` rigid | příčně 1.0002 z F L^3 / (3 E I); osově 1.0001 z F L / (E A); první frekvence -0.16 % od konzoly |
| Totéž, `joint` hinge | chyba mechanismu; první tvar je tuhý |
| Pruty J - M - T, My uvolněný v M, I / L / UPE 80, uzlová síla a moment, tíha | = `frame_static` na 1e-14 |
| Příhradový prut | protažení a N přesně (1e-15); polovina tíhy v každém konci |
| Vyztužený pás, Timošenko | +0.01 % (CalculiX -0.06 %) |

Proti CalculiX na stejné síti:

| Úloha | Rozdíl |
|---|---|
| Konzolový pás t 1 | z roviny 0.17 % (S6 má příčný smyk); v rovině 1e-5; první frekvence 0.1 %; tvary 2 - 4 do 3 % |
| Válcový panel R 50, 60 stupňů, t 1, vetknutý podél hrany, tlak a tíha | největší \|U\| 0.3 %; síly reakcí 1e-5 |
| Volný panel, první čtyři pružné tvary | do 3 % |
| Pás CFRP [0 / 90 / 0], ohyb a tah | do 3 % |
| Pás se sítí na dolní ploše (o = -0.5), osová síla | 1 %; moment reakce od posunutí 1e-4 |

### Zdroje
1. J.-L. Batoz, K.-J. Bathe, L.-W. Ho: A study of three-node triangular plate bending elements. IJNME 15 (1980) 1771-1812.
2. T. J. R. Hughes, F. Brezzi: On drilling degrees of freedom. CMAME 72 (1989) 105-121.
3. A. C. Scordelis, K. S. Lo: Computer analysis of cylindrical shells. ACI Journal 61 (1964); R. H. MacNeal, R. L. Harder:
   A proposed standard set of problems to test finite element accuracy. FEAD 1 (1985) 3-20 (střecha, 0.3024).
