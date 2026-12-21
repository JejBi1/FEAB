# Skořepiny

Tenkostěnné díly (panely družic, plechové konzoly) jako plošné díly s tloušťkou, které řeší CalculiX skořepinovými
prvky S6 nebo vlastní řešič FEAB (`mixed_model_own`). Kód: `feab/analyses/_shell.py`, `shell_static.py`, `shell_modal.py`, vstup a čtení výsledků
`feab/backends/calculix/shell.py`, prvky modelu `feab_plugins/shell.py`, plošná síť `feab/mesh/worker.py`
(`shell_mesh`).

## shell_static

### Účel
Lineární statika plošných dílů s tloušťkou. Použijte ji, když je stěna tenká (t mnohem menší než ostatní rozměry)
a síť tet10 by potřebovala velmi mnoho prvků po tloušťce. Dává posuvy střednicové plochy, natočení, napětí na horní,
střední a dolní ploše a reakce podpor s jejich momenty.

### Metoda
- Geometrie: plochy souboru STEP, které nejsou plochami tělesa. Každá plocha je plocha sítě dílu. Příkaz
  `set_shell_thickness(part, thickness, offset)` dává tloušťku t (`Project.shell_thickness`) a posunutí o
  (`Project.shell_offset`, výchozí 0) dílu. Střednicová plocha leží v x - o t n: o = 0 síť je střednicová plocha,
  o = 0.5 síť je horní plocha (strana normály plochy n), o = -0.5 dolní plocha. Je to OFFSET karty `*SHELL SECTION` [1].
- Síť: Gmsh síťuje plochy ve 2D prvky tri6. Plochy se nejdřív fragmentují spolu, takže plochy, které se dotýkají
  hranou, sdílejí uzly této hrany (konformní síť).
- Prvek: CalculiX S6 (kvadratický trojúhelník). CalculiX rozvine každý S6 do klínu C3D15 tloušťky t kolem
  střednicové plochy a řeší 3D model [1]. Uzel skořepiny má 6 stupňů volnosti: ux uy uz a natočení rx ry rz.
- Podpory (`shell_support`): `fixed` = všech 6 stupňů volnosti, `pinned` = ux uy uz, `symmetry` = posuv kolmo k rovině
  výběru a natočení kolem dvou os v této rovině, `roller` = posuv ve směru `direction`. Normála roviny nebo směr, který
  neleží v globální ose, se drží v místních osách uzlu (`*TRANSFORM`) [1]. Držené natočení kolem normály skořepiny
  (vrtací) zůstává volné, pokud nejsou držena všechna tři natočení uzlu: CalculiX je samotné držet neumí [1]. Dvě
  držená natočení, jejichž rovina obsahuje normálu uzlu (do 0.1, normála se do té roviny promítne), by s sebou držela
  i vrtací natočení: po všech podporách dostane uzel osy (n x w, n, w), w = osa volného natočení, a drží jen natočení
  kolem n x w (`symmetry` z = konst. napříč hranou střechy: rx, ry -> natočení kolem tečny hrany). Držení obou dělalo
  střechu Scordelis-Lo v CalculiX 8-11x tužší (11.1 mm místo 91.6 mm); nyní 91.9 mm, vlastní řešič 91.6 mm v obou
  verzích.
- Předepsané posuvy (`shell_displacement`): zadané složky ux uy uz rx ry rz (globální osy) uzlů výběru; prázdná složka
  zůstává volná. Působí ve všech zatěžovacích stavech.
- Zatížení: `shell_force` = celková síla rozložená rovnoměrně po plochách výběru (podle plochy), nebo po hranách prvků
  výběru (podle délky, Gauss 3 body na kvadratických hranách), když výběru nevyhovuje žádná plocha;
  `shell_moment` = celkový moment rozložený po hranách prvků výběru podle délky jako uzlové momenty (DOF 4-6);
  `shell_pressure` = rovnoměrný tlak, kladný proti normále plochy; `shell_acceleration` = rho t a po ploše. Všechna
  zatížení jsou konzistentní uzlové síly a momenty (`*CLOAD`), ne `*DLOAD`. Uzlová síla působí na střednicové ploše
  (CalculiX ji rozdělí na rozvinuté uzly po tloušťce).
- Výsledky: U = posuv bodu střednicové plochy uzlu (s posunutím to není bod sítě). Napětí (globální osy) v +t/2 (horní
  = strana normály prvku (x1 - x0) x (x2 - x0)) a v -t/2 (dolní) od střednicové plochy, průměr přes prvky v uzlu;
  střední = (horní + dolní) / 2. `ShellStaticResults.surface_stress(direction)` dává sigma_11, sigma_22, sigma_12 na
  třech plochách v rámu plochy: e1 = směr promítnutý do tečné roviny uzlu, e2 = n x e1. Natočení = n x (u_horní -
  u_dolní) / t (složky natočení v rovině; bez vrtacího natočení). Reakce každé podpory = [Fx Fy Fz Mx My Mz], momenty
  k počátku.

### Proč tato volba
- Vlastní řešič (`mixed_model_own`) je od 2. 12. 2026 výchozí: vlastník chce CalculiX jen na to, co FEAB sám neumí.
  `solver` calculix zachovává zde popsanou cestu CalculiX (S6) pro srovnání a pro její příčný smyk (tlusté stěny).
- S6 (kvadratický) místo S3 (lineární): síť tri6 používá stejné síťování Gmsh druhého řádu jako tělesa
  a ohýbá se bez smykového zamykání lineárního trojúhelníku.
- Samostatné typy analýz (ne volba typů `static` a `modal`): `static` a `modal` jsou vlastní řešič tet10 programu
  FEAB se 3 stupni volnosti v uzlu. Skořepina má 6 stupňů volnosti v uzlu a řeší ji CalculiX. Samostatné typy drží
  odmítnutí na jednom místě: analýza těles na skořepinové síti a skořepinová analýza na síti těles skončí jasnou
  zprávou a skořepinový model se nikdy nedostane do jádra tet10.
- Výběry podle uzlů: hrana skořepiny není plocha, takže ji výběr ploch nezachytí. Podpora a síla po čáře berou uzly,
  které vyhovují pravidlům výběru jeden po druhém (rovina procházející hranou vybere hranu).
- Posunutí je OFFSET programu CalculiX: síť zůstává plochou modelu CAD (horní nebo dolní plocha panelu, plocha, na
  které je přilepena výztuha), a žádná vlastní geometrická operace ji neposouvá.
- Šikmé podpory používají `*TRANSFORM`, ne `*EQUATION`: rovina symetrie drží i natočení a vazbová rovnice na stupních
  volnosti natočení uzlu skořepiny nemá v programu CalculiX účinek (zjištěno zkouškou ve FEA Studiu).
- Rám plochy napětí je průmět jednoho směru: stejné pravidlo platí na rovné i zakřivené ploše a na desce v rovině xy se
  směrem x dává sigma_11 = sigma_xx.

### Vnitřní postup
- Síťovač odmítne geometrii, která má tělesa a volné plochy zároveň („the geometry mixes solids and surface parts“).
  Gmsh pro tuto kontrolu načte ze souboru STEP všechny dimenze (`highestDimOnly=False`). Jeden projekt síťuje buď
  tělesa, nebo skořepiny.
- Názvy dílů: jeden díl na název plochy ze souboru STEP (název produktu STEP); plocha t bez názvu dostane 'Part<t>'.
- Pravidla výběru: `faces` a `parts` omezí kandidátní plochy. Pro podpory a zatížení po čáře se pak každý uzel těchto
  ploch testuje proti `plane` (vzdálenost <= tol) a `box`. Tlak a síla po ploše berou plochy, jejichž všech šest uzlů
  vyhovuje všem pravidlům (`feab.discrete.resolve_selection`).
- Místní osy uzlu (`frame_of`): x' = normála roviny nebo směr podpory m, y' = normála uzlu kolmá k m, z' = x' x y'.
  Symetrie drží x', natočení kolem y' (volné, když je y' normála skořepiny: vrtací) a natočení kolem z'. Uzel má jeden
  rám. Stupně volnosti z jiného rámu se přijmou, když na rámu nezávisí (z posuvů a z natočení žádný nebo všechny tři,
  hodnota 0) nebo když každý nový stupeň volnosti leží v ose současného rámu (přejde na tuto osu); jinak se podpora
  odmítne. Uzel, jehož držené stupně volnosti rám nepotřebují, se zapíše v globálních osách. Jeden `*NSET` +
  `*TRANSFORM, TYPE=R` na každý různý rám. CalculiX čte každý `*BOUNDARY` a `*CLOAD` takového uzlu v jeho místních
  osách [1], proto vstup převede zatížení uzlu do těchto os. `*NODE PRINT, GLOBAL=YES` vypíše U a RF v globálních
  osách [1]; zbytek volných stupňů volnosti se posuzuje v osách uzlu.
- Vstup: `*NODE`, `*ELEMENT, TYPE=S6` a jeden `*MATERIAL` + `*SHELL SECTION` (s `OFFSET`, když o není 0) na skupinu
  (materiál, tloušťka, hustota, posunutí), rámy, jeden `*BOUNDARY` v datech modelu (předepsané hodnoty), jeden `*STEP` /
  `*STATIC, SOLVER=SPOOLES` na zatěžovací stav s `*CLOAD, OP=NEW` (DOF 1-6). Výstupy: `*NODE PRINT` U, RF uzlů
  skořepiny (.dat, 7 platných číslic); `*NODE FILE` U, RF a `*EL FILE` S rozvinutých uzlů (.frd, 6 platných číslic).
- Blok prvků souboru .frd dává 15 rozvinutých uzlů každého prvku v pořadí [0:3] rohy v -t/2, [3:6] rohy v +t/2,
  [6:9] středy hran v -t/2, [9:12] rohy ve střednicové ploše, [12:15] středy hran v +t/2 od střednicové plochy
  (ověřeno zkouškou; s o = 0.5 jsou horní uzly v síti a střednicová plocha 0.5 t pod ní).
- Moment reakce drženého uzlu = x x (RF - F) + součet přes jeho rozvinuté uzly a x RF_rozvinutý - (-o t n) x F -
  M_zadaný, kde a = (s t / 2 - o t) n, s = -1, 0, +1 pro dolní, střední a horní uzel a n je střední jednotková normála
  prvků v uzlu. Výsledná síla RF je ze souboru .dat, síly rozvinutých uzlů ze souboru .frd. V globální rovnováze působí
  uzlová síla v x - o t n (o t = průměr přes prvky v uzlu) a uzlové momenty se přičtou přímo.
- Pracovní složka programu CalculiX se po výpočtu smaže (nastavení `keep_files` 1 ji ponechá). Nastavení `threads` (0 = výchozí).
- Zjištění (CalculiX 2.23): v uzlu s posuvem drženým v rovině skořepiny v šikmých osách (`*TRANSFORM` nebo
  `*EQUATION`) drží CalculiX dva uzly ploch rozvinutého prvku a jeho uzel střednicové plochy nechá volný (vidět v souboru
  .frd: u.m = 5.8e-5 mm ve středním uzlu, 0 v uzlech ploch). Ohyb to neovlivní (pás se šikmými podporami níže: 4e-7).
  Membránová odezva u takové podpory je příliš měkká: průhyb konce otočeného pásu v jeho rovině od síly v jeho rovině
  byl +0.9 %, +2.4 %, +4.2 % při velikostech prvku 5, 2.5, 1.25 mm (nekonverguje). Analýza pak zapíše varování do
  `info["warnings"]`. V globálních osách podpora drží všechny tři rozvinuté uzly.
- V této verzi není: tělesa a skořepiny v jednom modelu, šrouby, svary, kontakt, teplota, ortotropní materiály,
  předepsané posuvy v místních osách, membránově přesné šikmé podpory (viz zjištění), rovnováha momentů pod `MOMENT_TOL`
  (žádný přesnější zdroj: množina `*NODE PRINT` nemůže jmenovat rozvinuté uzly, CalculiX je s varováním vypustí, protože
  při čtení vstupu ještě neexistují, a RM je pro `*NODE PRINT` „not applicable“).

### Kontroly
- Rovnováha (mez `EQUILIBRIUM_TOL` 1e-6): větší z (a) zbytku RF - F volných posuvů (v osách uzlu) a (b) globální
  rovnováhy sil, obojí děleno součtem |F| + |R| + (součet |M| + součet |M_R|) / t_střední (uzlové momenty a momenty
  reakcí jako dvojice sil na střední tloušťce). Nad mezí: chyba, žádný výsledek.
- Globální rovnováha momentů k těžišti uzlů, dělená součtem velikostí momentů (mez `MOMENT_TOL` 1e-4, daná 6 číslicemi
  sil v souboru .frd). Nad mezí: chyba, žádný výsledek. Hodnoty jsou v `info["balance"]`.
- Každý díl potřebuje tloušťku > 0 a materiál s E > 0; konečné posunutí. Skořepinová analýza potřebuje aspoň jednu
  podporu a zatížení nebo předepsaný posuv.
- Podpora `roller` potřebuje směr a směr má jen ona. `shell_moment` se složkou kolem normály skořepiny (vrtací) se
  odmítne. Uzel držený ve dvou různých soustavách os, které nejde spojit (viz vnitřní postup), se odmítne.
- Prvek modelu konstrukce (tet10) ve skořepinové analýze nebo skořepinový prvek v analýze těles se odmítne.

### Ověření
`tests/test_shell.py` (sestavení CalculiX 2.23 z FEA Studia, testy s ccx se bez ccx přeskočí):
- Konzolový pás L 200 x b 10 x t 2 mm, nu 0, E 210 000 MPa, síla 10 N na koncové hraně, velikost prvku 2.5 mm (1833 uzlů).
  Reference: teorie nosníku se smykem, w = F L^3 / (3 E I) + F L / (kappa G A) = 19.0488 mm [2]. Naměřeno: průhyb konce
  -1.1e-5, natočení konce -1e-6, ohybové napětí v L/2 (150 MPa, nahoře tah) -0.46 %, žádné membránové napětí, reakce
  Fz = 10 N, My = -F L (-2000 N mm), rovnováha 2.4e-7, rovnováha momentů 2.2e-7. Mez v testu: 1 %.
- Prostě podepřená čtvercová deska a 100 mm, t 1 mm, nu 0.3, q 0.01 MPa, velikost prvku 5 mm, kloubové okraje. Reference
  [3, tabulka 8]: w_max = 0.00406 q a^4 / D, sigma_max = 0.2874 q a^2 / t^2 (6 beta, beta 0.0479). Naměřeno: w +0.54 %,
  sigma +0.37 %. Poloviční model s podporou symetrie v x = a / 2: w +0.64 %, sigma +0.62 %. Rovnováha pod 2e-8. Mez 2 %.
- Tíha na desce: součet reakcí = tíha rho t A g do 1e-6; hmotnost rho t A do 1e-9.
- Posunutí: dva pásy L1 = L2 = 100 mm, b 10 mm, t1 2 mm a t2 4 mm za sebou, oba se sítí na společné dolní ploše
  (o = -0.5), nu 0, vetknuté v x = 0, osová síla na konci F 100 N, velikost prvku 2 mm (2627 uzlů). Síla působí na
  střednicové ploše tlustého pásu, e = (t2 - t1) / 2 = 1 mm nad střednicovou plochou tenkého pásu, takže tenký pás nese
  stálý moment F e (teorie nosníku [2]): w_konec = kappa L1^2 / 2 + kappa L1 L2, kappa = F e / (E I1) = 1.07143 mm.
  Naměřeno: w +4e-7, napětí v L1 / 2 nahoře 19.9999 MPa (F / A + F e / W = 20), dole -10.0 MPa (-10), moment ve vetknutí
  My = -199.9995 N mm proti -F t2 / 2 = -200 (nositelka síly je z = 2 mm), rovnováha momentů 6.9e-7. Meze 1e-4 a 1e-5.
- Šikmé podpory: konzolový pás (velikost prvku 5 mm, 417 uzlů) držený u vetknutí rovinou symetrie, podporou `roller`
  ve směru normály skořepiny a rohovou podporou `roller` podél hrany vetknutí, pod silou 10 N na konci a tlakem
  0.005 MPa, jednou v globálních osách a jednou se stejnou sítí otočenou o 30 stupňů kolem z (5 uzlů s `*TRANSFORM`).
  V osách pásu: U shodné na 3.8e-7 největšího posuvu, síly reakcí na 3e-6 N, momenty reakcí na 3.8e-4 N mm (z 3000
  N mm), napětí v rámu plochy na 3e-6 největšího napětí dva prvky od podpor a na 4.7e-5 u podpor. Průhyb konce proti
  teorii nosníku se smykem [2]: -2e-5. Na neotočené desce sigma_11 se směrem x = sigma_xx přesně. Meze 1e-6 pro U a
  síly (7 číslic souboru .dat), 1e-5 pro momenty a napětí (6 číslic souboru .frd), 1e-4 u podpor.
- Moment na konci a předepsané natočení: konzolový pás (velikost prvku 2.5 mm) s momentem na konci M = 1000 N mm kolem y:
  průhyb konce M L^2 / (2 E I) = 14.2857 mm a natočení konce M L / (E I) = 0.142857 rad [2], naměřeno -3e-7 a -1e-6,
  reakce ve vetknutí My = -999.9998 N mm, rovnováha momentů 1e-7. Předepsané natočení konce 0.01 rad (posuvy volné):
  w = theta L / 2 = 1 mm přesně na vypsané číslice, momenty reakcí +-E I theta / L = +-70 N mm na 3e-7. Moment kolem
  normály skořepiny se odmítne. Meze 1e-4 a 1e-5.
- Odmítnutí: tělesa s volnými plochami v jednom souboru STEP (síťovač), analýza `static` na skořepinové síti, prvek
  modelu konstrukce ve skořepinové analýze, díl bez tloušťky, posunutí, které není konečné číslo; prázdné `shell_thickness` nebo
  `shell_offset` se do souboru projektu neuloží.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (skořepinový prvek S6, rozvinutí skořepinových prvků do C3D15, *SHELL SECTION s parametrem OFFSET, *TRANSFORM, *BOUNDARY natočení uzlů skořepiny, *CLOAD, *NODE PRINT s parametrem GLOBAL, *NODE FILE, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, 1972 (průhyb konzoly; průhyb od smyku; výstředná osová síla). (neověřeno)
3. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2nd edition. McGraw-Hill, New York, 1959 (kapitola 5, prostě podepřená obdélníková deska pod rovnoměrným zatížením, tabulka 8).

## shell_modal

### Účel
Vlastní frekvence a vlastní tvary plošných dílů s tloušťkou (panely, konzoly) s faktory účasti a efektivními
hmotnostmi. Používá stejný skořepinový model jako `shell_static`.

### Metoda
- Stejná geometrie, síť, prvky S6, posunutí a podpory jako `shell_static` (viz tam). Zatížení se nepoužívá.
- CalculiX řeší K phi = lambda M phi na rozvinutém modelu C3D15 (`*FREQUENCY`, nejnižších `modes` tvarů) [1].
- Bez podpory je model volné těleso: FEAB žádá od programu CalculiX `modes` + 6 tvarů a tvary s |lambda| pod
  `RIGID_REL` (1e-6) krát největší |lambda| výpočtu jsou tvary tuhého tělesa (frekvence 0, `rigid` True).
- Výsledky (`ModalResults`): frekvence [Hz], vlastní čísla [(rad/s)^2], tvary normované hmotností (posuvy uzlů
  střednicové plochy), faktory účasti a efektivní hmotnosti v x y z rx ry rz (natočení k počátku) a celková efektivní
  hmotnost, vše tak, jak je CalculiX vypíše do souboru .dat.

### Proč tato volba
- Skořepiny řeší CalculiX (rozhodnutí vlastníka); vlastní řešič vlastních čísel FEAB pracuje jen s vlastními maticemi tet10.
- Samostatný typ ze stejných důvodů jako `shell_static`: skořepinový model není model tet10.
- Volné těleso řeší CalculiX bez posunu spektra: jeho tabulka vlastních čísel uvádí šest tvarů tuhého tělesa (hodnoty
  kolem 1e-3 proti 2.8e6 pro první pružný tvar zkušebního pásu) a tvary i řádky faktorů účasti čísluje ve stejném
  pořadí, takže není potřeba vlastní posun ani jiné párování.

### Vnitřní postup
- Vstup: data modelu `shell_static`, jeden `*STEP` / `*FREQUENCY, SOLVER=SPOOLES` s `modes` (+ 6 pro volné těleso),
  výstupy `*NODE PRINT` U (.dat, 7 platných číslic) a `*NODE FILE` U.
- Čtení: tabulka vlastních čísel, tabulka faktorů účasti, tabulka efektivních modálních hmotností a řádek celkové
  efektivní hmotnosti souboru .dat. Celková efektivní hmotnost je hmotnost volných stupňů volnosti (CalculiX).
- Nastavení: `modes` 10, `threads` 0, `keep_files` 0.
- V této verzi není: předpětí, analýzy odezvy na skořepinové bázi (odmítnuto: báze musí být analýza `modal`).

### Kontroly
- Každý materiál potřebuje hustotu. Méně pružných tvarů z programu CalculiX, než kolik bylo požadováno, je chyba.
- Kontroly tloušťky a prvků modelu jako u `shell_static`.

### Ověření
`tests/test_shell.py`:
- Konzolový pás L 200 x b 10 x t 2 mm, nu 0, vetknutý v x = 0: první frekvence 41.7734 Hz proti
  1.875104^2 / (2 pi L^2) sqrt(E I / (rho A)) = 41.7758 Hz [2] (-5.7e-5). Mez 1 %.
- Prostě podepřená čtvercová deska a 100 mm, t 1 mm, nu 0.3: f_11 = (pi / 2) (2 / a^2) sqrt(D / (rho t)) = 491.71 Hz [3];
  naměřeno -0.30 %; tvary (1, 2) a (2, 1) na 2.5 f_11: -0.18 %. Efektivní hmotnost tvaru (1, 1) v z proti 64 / pi^4
  hmotnosti desky (z tvaru sin(pi x / a) sin(pi y / a)): +0.04 %. Meze 2 % a 3 %.
- Volný pás (konzolový pás bez podpory, velikost prvku 2.5 mm): šest tvarů tuhého tělesa na 0 Hz, první pružná frekvence
  265.749 Hz proti volnému nosníku 4.730041^2 / (2 pi L^2) sqrt(E I / (rho A)) = 265.830 Hz [2] (-3.1e-4), celková
  efektivní hmotnost = rho L b t na zaokrouhlení. Meze 1 % a 1e-5.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, skořepinový prvek S6, faktory účasti a efektivní modální hmotnost v souboru .dat). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (dotisk Krieger 2001) (konzolový nosník, lambda_1 = 1.87510; volný nosník, lambda_1 = 4.73004).
3. A. W. Leissa: Vibration of Plates, NASA SP-160. NASA, Washington, 1969 (kapitola 4, prostě podepřená obdélníková deska).


## shell_layup

### Účel
Vrstvené skořepiny (PCOMP v Nastranu): potahy z uhlíkového kompozitu, lamináty, potah panelu satelitu po vrstvách;
napětí ve vrstvách a porušení první vrstvy. Příkaz `set_shell_layup(part, plies, reference)`: vrstvy {material,
thickness, angle} od spodu (proti normále plochy) nahoru, úhel vláken kolem normály od směru `reference` promítnutého
do dílu. Materiál vrstvy je izotropní nebo ortotropní (E = E1 ve směru vláken, E2, E3, nu = nu12, nu13, nu23, G12, G13,
G23) s pevnostmi vrstvy `ply_Xt`, `ply_Xc`, `ply_Yt`, `ply_Yc`, `ply_S`.

### Metoda
- Tuhost: CalculiX `*SHELL SECTION, COMPOSITE` (řádek na vrstvu: tloušťka, materiál, orientace); materiál
  `*ELASTIC, TYPE=ENGINEERING CONSTANTS`, jedna `*ORIENTATION` na vrstvu (osa 1 = e1 pootočená o úhel kolem normály,
  osa 2 v rovině). CalculiX rozvine každý S6 na jeden C3D15 pro každou vrstvu.
- Výsledky vrstev (`feab/kernel/laminate.py`, klasická teorie laminátu): přetvoření v rovině na spodní a horní ploše
  v těžišti každého prvku (gradient tri6 posuvů rozvinutých uzlů první a poslední vrstvy, v osách skladby), lineární
  po tloušťce, napětí ve vrstvách Q T_eps eps(z) na plochách každé vrstvy, součinitel rezervy R kritéria (nastavení
  `failure_criterion`: tsai_wu, tsai_hill, max_stress) do porušení první vrstvy; FI = 1 / R. CLT: ABD = součet Qbar_k
  (momenty z), Qbar = T_eps^T Q T_eps.

### Proč tato volba
- CalculiX integruje vrstvy po tloušťce sám (žádný rozmazaný průřez), tedy stejný model, jaký potřebuje porovnání.
  Napětí ve vrstvách se berou z přetvoření, ne z uzlových napětí rozvinutých prvků, která CalculiX extrapoluje a průměruje
  přes vrstvy.
- CLT je standard výpočtu porušení první vrstvy; smyková napětí příčná k ploše se neudávají (tenké lamináty).
- Jedno jádro (`feab.kernel.laminate`) drží numeriku laminátu pro skořepinovou analýzu i její testy.

### Vnitřní postup
- `_shell.layup_info`: díl musí být rovinný s jednou normálou prvků (zakřivený díl nebo otočené normály se odmítnou);
  tloušťka je součet vrstev (nahrazuje `shell_thickness`), plošná hmotnost součet rho_k t_k.
- `calculix.shell.layup_cards` zapíše průřez; `calculix.shell._frd_elements` čte rozvinuté prvky jako (m, L, 15)
  (číslované za skořepinovými prvky, po prvcích a po vrstvách), `faces` vezme spodek první a vršek poslední vrstvy.
- CalculiX 2.23 nezapisuje síly rozvinutých uzlů kompozitního prvku (změřeno: nula): reakční moment jediné podpory se
  dopočte z globální rovnováhy, u více podpor se neudává (NaN), momentová rovnováha se nekontroluje (`moment_imbalance`
  None); silová rovnováha se kontroluje jako u každé skořepiny.
- Výsledky: info["laminate"] pro každý stav a díl: nejmenší R s prvkem, vrstvou, plochou a napětím ve vrstvě, a pro
  každou vrstvu nejmenší R a největší |sigma1|, |sigma2|, |tau12|.

### Kontroly
- Žádná vrstva, vrstva bez tloušťky, neznámý materiál: `CommandError`; zakřivený díl, otočené normály, referenční směr
  kolmý k dílu, materiál vrstvy bez E: `DiscretizationError`; neznámé kritérium: `LaminateError`.

### Ověření
- `tests/test_laminate.py::test_clt_closed_forms`: izotropní vrstvy dají A = Q t, B = 0, D = Q t^3 / 12 při libovolném
  úhlu; Qbar(90) prohodí osy; symetrická skladba má B = 0, B11 skladby [0/90] ručně; natočení přetvoření.
- `test_failure_criteria_by_hand`: maximální napětí, Tsai-Hill a kvadratická rovnice Tsai-Wu ručně na 1e-12.
- `test_surface_strain_of_a_linear_field`: přetvoření tri6 lineárního pole posuvů přesně.
- `test_cross_ply_strip_bends_with_the_laminate_stiffness`: pásek CFRP [0/90/90/0], síla na konci: w = F L^3 d11 / (3 b)
  do 3 %, sigma1 vnější vrstvy u vetknutí do 10 %.
- `test_unsymmetric_strip_in_tension_follows_the_abd_inverse`: [0/90] staticky určitě podepřený pod N: přetvoření obou
  ploch uprostřed délky = eps0 -+ t/2 kappa z ABD^-1 (eps_x 1e-4, eps_y 2e-3), průhyb kappa L^2 / 8 na 1e-3 (znaménko
  určuje pořadí vrstev), jeden C3D15 na vrstvu.
- `test_layup_of_equal_isotropic_plies_equals_the_plain_shell`: dvě ocelové vrstvy = obyčejná skořepina (průhyb 3e-6,
  frekvence 1e-5).

### Zdroje
1. R. M. Jones: Mechanics of Composite Materials, 2. vydání. Taylor & Francis, 1999 (CLT, Tsai-Hill, Tsai-Wu).
2. S. W. Tsai, E. M. Wu: A general theory of strength for anisotropic materials. J. Compos. Mater. 5 (1971) 58-80.
3. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*SHELL SECTION, COMPOSITE; *ORIENTATION).


## mixed_model

### Účel
Objemová tělesa a skořepiny v jednom modelu (satelit: panely a konzoly): `shell_static` a `shell_modal` přijmou síť
objemových dílů (tet10) a skořepinových dílů (plochy bez tělesa) a vyřeší ji v CalculiX.

### Metoda
- Síť (`feab/mesh/worker.py`, `fragment_mixed`): objemy a volné plochy geometrie se fragmentují společně, takže hrana
  skořepiny ležící na ploše tělesa se do plochy otiskne a obě sdílejí její uzly. Tělesa dostanou tet10, volné plochy
  tri6; skořepinové díly následují v `Mesh.part_names` za objemovými a nemají tet10 (`tri_parts` = (díl skořepiny, -1)).
- Model (`_shell.build`): prvky skořepiny jsou plochy skořepinových dílů (`_shell.shell_parts`); plochy těles nesou jen
  zatížení a podpory (tlak, síla, podpora na ploše tělesa). Objemové prvky si ponechají materiály (`elasticity`, i
  ortotropní) a hustoty; `shell_acceleration` zatíží obojí (`ShellContext.nodal_mass`).
- Uzel jen objemových prvků nemá natočení (C3D10): jeho rotační stupně volnosti se nikdy nedrží a moment na něm se
  odmítne.
- Vstup (`calculix/shell.write_deck`): prvky S6 1 ... m, tělesa C3D10 m + 1 ... s *SOLID SECTION pro každou skupinu
  materiálu. Ve sdíleném uzlu CalculiX spojí rozvinutou skořepinu (C3D15) s objemovými prvky.
- Výsledky: uzly těles berou napětí z .frd (ponechávají si čísla); horní = dolní = napětí tělesa.

### Proč tato volba
- Sdílené uzly jsou nejjednodušší konformní spoj a nepotřebují vstup uživatele. Síťovač geometrii fragmentuje stejně
  jako u dotýkajících se těles.
- Jeden typ analýzy pro skořepiny s tělesy i bez nich: skořepinové analýzy už řeší CalculiX, objemová analýza
  (`static`, `modal`) zůstává vlastním jádrem tet10 a smíšenou síť odmítne se srozumitelnou zprávou.

### Vnitřní postup
- Spoj je čára: hrana skořepiny na ploše tělesa je KLOUB kolem této čáry (uzly tělesa nemají natočení). Model, který
  na spoji potřebuje ohyb, je mechanismus: kontrola rovnováhy selže a zpráva řekne proč; modální analýza ukáže nulovou
  frekvenci.
- CalculiX připojí rozvinutou skořepinu k tělesu jen v uzlu střednice: místní, na síti závislá (slabá, logaritmická)
  poddajnost spoje. Změřeno na osově tažené desce níže: konec desky se posune o 5,5 % (velikost 2,5) a o 9,7 %
  (velikost 1,25) více než F L / (E b t); poměrná deformace a napětí dál od spoje jsou přesné.
- Ohybově tuhý spoj přes *EQUATION (natočení uzlu spoje = natočení okolních uzlů tělesa metodou nejmenších čtverců)
  byl vyzkoušen: CalculiX 2.23 rovnice na natočeních uzlu skořepiny neuplatní (model zůstane mechanismem), zatímco
  *BOUNDARY na nich funguje (změřeno: deska se pak ohýbá jako vetknutá, 0,2 % od teorie nosníku). Ohybový spoj proto
  potřebuje skořepinu tam drženou v natočení nebo spojení po ploše.
- V uzlu sdíleném skořepinou a tělesem CalculiX hlásí jako RF sílu rozvinuté skořepiny (změřeno): kontrola reziduí
  volných stupňů volnosti tyto uzly vynechá; celková silová a momentová rovnováha zůstává kontrolou.

### Kontroly
- Objemová analýza static / modal na smíšené síti, skořepinový díl bez tloušťky, moment na uzlech těles:
  `DiscretizationError`. Mechanismus: `EquilibriumError` s vysvětlením kloubu.

### Ověření
- `tests/test_shell_mixed.py`: deska 20 x 30 x 2 stojící na kvádru 20 x 20 x 10 (1000krát tužším): spoj sdílí 17 uzlů
  (velikost 2,5); osová síla na konci: membránové napětí F / (b t) na 5e-3 a poměrná deformace dál od spoje
  F / (E b t) na 1e-3, reakce = F, posuv konce do 8 % nad F L / (E b t) (poddajnost spoje); tíha: reakce = tíha kvádru a
  desky na 1e-6; modální analýza: kloubový tvar s nulovou frekvencí; příčná síla na konci: chyba rovnováhy vysvětlí
  kloub; objemová statika na smíšené síti se odmítne.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (shell elements, expansion, connection to volume elements).


## mixed_model_beams

### Účel
Nosníky ve smíšeném modelu (rám satelitu, lišty a výztuhy panelů): pruty rámu projektu (`set_frame`: uzly, průřezy,
pruty) vstoupí s nastavením `beams` 1 do `shell_static` a `shell_modal` jako prvky B32R CalculiX vedle skořepin a těles
(bez něj rám zůstane mimo: může sloužit jen rámovým analýzám). Kód:
`feab/analyses/_beams.py`, `calculix/shell.beam_cards`.

### Metoda
- Uzel rámu, který leží na uzlu sítě (do 1e-6 x velikost modelu), JE tímto uzlem. Na uzlu skořepiny je spoj tuhý
  v natočení kolem obou os v rovině skořepiny (CalculiX v uzlu spojí rozvinutý nosník a rozvinutou skořepinu, knot)
  a kloubový kolem normály skořepiny: tři rozvinuté uzly skořepiny leží na normále, takže knot kolem ní nemá tuhost
  (změřeno: moment kolem normály na nosníku z jednoho uzlu skořepiny je mechanismus; kontrola rovnováhy ho zastaví
  s tímto důvodem). Nosník podél čáry skořepiny (výztuha) nebo na dvou a více uzlech skořepiny se to netýká. Na uzlu
  tělesa je to kulový kloub (uzly těles nemají natočení). Ostatní uzly rámu jsou nové uzly za uzly sítě.
- Prut, který vede po uzlech skořepiny (výztuha na zasíťované čáře skořepiny, přímé nebo po jejím oblouku), vezme tyto
  uzly po řadě jako uzly svých prvků (roh, střed, roh hran tri6; od konce ke konci lichý počet), takže výztuha
  a skořepina sdílejí každý uzel. Jinak dostane prut `segments` kvadratických prvků (0 = ceil(L / max(velikost sítě,
  2 x hloubka průřezu)), nejméně 2; na oblouku také nejvýš 2 x `arc_angle` na prvek) na nových uzlech.
- Zakřivené pruty (`through`): uzly prvků, i střední, leží na kružnici začátek - through - konec, takže prvky B32R jsou
  zakřivené. Osy prutu jsou pro každý prvek podél jeho tětivy (z = normála oblouku pro `arc_up` normal, směr ke středu
  pro radial, nebo `up`): jedna *ORIENTATION a *BEAM SECTION na prvek. Vnitřní síly jsou v osách tečny na každém konci
  prvku; s běží po oblouku.
- Příhradové pruty (`kind` truss): jeden SPRINGA CalculiX (osová pružina k = E A / L mezi koncovými uzly, jen posuvy,
  nerozvinutá) a prvky MASS rho A L / 2 v koncích; libovolný průřez (jeho plocha). Uzel jen příhradových prutů nemá
  natočení (jako uzel tělesa). N = k (u_konec - u_začátek) . e, z posuvů.
- Uvolnění konců: uvolněný konec je nový uzel v uzlu rámu, svázaný s ním ve třech posuvech (*EQUATION): kulový kloub,
  takže uvolnění je T, My a Mz najednou. Uvolnění T na obou koncích se odmítne (prut by se protáčel).
- Průřezy: rect -> RECT (h podél osy průřezu z = směr 1 CalculiX, b podél y), circle -> PIPE se stěnou = poloměr,
  tube -> PIPE, rhs -> BOX (bez rádiusů rohů: A a I ostrohranného profilu). Osa průřezu z FEAB (`up`, `roll`) je směr 1
  CalculiX. Profily I, U, L a T nejsou průřezy B32R (viz Proč tato volba): v CalculiX se odmítnou, bere je vlastní
  řešič smíšeného modelu.
- Materiál nosníku: E ve všech směrech, nu = 0, modul ve smyku G = E / (2 (1 + nu)) materiálu, v osách prutu
  (*ELASTIC, TYPE=ENGINEERING CONSTANTS s *ORIENTATION). Viz vnitřní postup.
- Zatížení a podpory: `frame_support` (držené složky uzlu rámu; bez pružin) a `node_load` (síla a moment v uzlu rámu)
  působí ve skořepinových analýzách; `shell_acceleration` zatíží i nosníky (zapsáno jako *DLOAD GRAV na jejich sady
  prvků, viz níže). Moment v uzlu nosníku, který nesdílí žádná skořepina, se zapíše v osách prutu (*TRANSFORM, viz
  vnitřní postup); takový uzel držený jen v některých globálních směrech (posuvná podpora) moment odmítne. Ostatní prvky skořepin působí na síť jako dosud (podpora na výběru drží i připojený uzel rámu).
- Výsledky: uzly nosníků následují v U a v reakcích za uzly sítě (pohledy pole ořežou na uzly sítě); `info["beams"]`:
  pro každý prut průřez, průřez CalculiX, osy, čísla uzlů od začátku do konce (řádky U), spoje a hmotnost. Vnitřní
  síly (`shell_static`): `ShellStaticResults.beam_forces[stav][prut]` = s (vzdálenost od počátečního uzlu) a N Vy Vz T
  My Mz v osách prutu na začátku a na konci každého prvku (znaménka FEAB: N tah, M_y = int z sigma dA, M_z = -int y
  sigma dA, jako `frame_static`); souhrn `info["beam_forces"]` dává pro každý stav a prut největší |hodnotu| každé
  z nich a koncové síly.

### Proč tato volba
- CalculiX spojí skořepiny a nosníky v natočení jen přes své rozvinuté prvky (B32R / S6 sdílejí uzel, knot). Změřeno:
  *SPRING na natočení uzlu skořepiny ani *EQUATION na něm skořepinu nezasáhne (uzel se nepohne), takže vlastní nosník
  FEAB (pružiny šroubů MKP) nelze ke skořepině připojit tuze.
- Nosník U1 CalculiX (skutečný dvouuzlový nosník s obecným průřezem A, I11, I12, I22, It: přesný Euler-Bernoulli,
  změřeno) se v modelu s rozvinutými prvky zastaví ("first thickness ... is zero" v gen3delem), i s prvky na začátku.
  Obecný průřez (profily I, U, L, T) proto v této verzi není.
- Pásy RECT s posunutím (I nebo T jako pásnice a stojina na stejných uzlech B32R): ohyb správně (T 60 x 4 + 56 x 4,
  konzola: +1,7 % / +0,8 % se smykem), kroucení asi 100 x tužší (změřeno: pásy zůstanou svázané v každém uzlu). Proto
  v CalculiX žádný otevřený profil.
- Příhradový prut = SPRINGA, ne T3D2: příhradové prvky CalculiX se rozvinou jako nosníky a sdílený uzel by se stal
  knotem (prut by přenášel momenty). Změřeno na uzlu skořepiny: protažení F / k na 1e-7.
- Uvolnění jako vazba posuvů: CalculiX nebere *EQUATION na natočení rozvinutého nosníku ani skořepiny (změřeno: vazba
  rx nepřenesla žádný krut), takže částečné uvolnění (jen My, nebo My a Mz se zachovaným T) nejde.
- Sdílené uzly jsou praxe Nastranu (CBAR / CBEAM na uzlech desek), se kterým diplomová práce srovnává.

### Vnitřní postup
- Knot a Poisson: v uzlu sdíleném se skořepinou CalculiX tuze spojí průřez rozvinutého nosníku. Nosník s nu > 0 je pak
  držen proti příčnému zúžení: výztuha sdílející každý uzel byla v ohybu 1,35krát tužší (= (1 - nu) / ((1 + nu)
  (1 - 2 nu)) pro nu 0,3, změřeno). Teorie nosníků nemá příčné přetvoření, proto má materiál nosníku nu = 0 a skutečné
  G v osách prutu: táž výztuha je pak 0,05 % od teorie nosníku, volný nosník beze změny (izotropní nu = 0 by dalo
  G = E / 2, o 30 % tužší v krutu a ve smyku).
- Osamělé síly: CalculiX rozloží sílu v uzlu nosníku na rozvinutý průřez, který se místně deformuje, víc s kratšími
  prvky (změřeno na volné konzole 50 mm, osová síla na konci: RECT 6 x 6 +5 % (2 prvky) až +30 % (10 prvků) posuvu
  konce, PIPE 12 x 1,5 +18 % až +470 % (osové přetvoření kmitá po celé délce trubky); průhyb v ohybu to neovlivní).
  Proto automatická délka prvku nejméně dvojnásobek hloubky průřezu a zrychlení nosníků jako *DLOAD GRAV (osová vlastní
  tíha přesně na 1e-7; jako uzlové síly +25 % u PIPE). FEAB ponechá konzistentní uzlové síly rho A L (1/6, 2/3, 1/6)
  ve svém vektoru zatížení pro reakce a kontroly; vstup je místo nich zapíše jako GRAV (pozdější krok bez zrychlení
  dostane `*DLOAD, OP=NEW`, zatížení kroku v CalculiX zůstává).
- Přesnost průřezů (volná konzola 400 mm, vlastní tíha, proti Euler-Bernoullimu): RECT a BOX do 0,4 %, PIPE -0,5 %
  (tenká stěna) až -1 % (D 12, t 1,5), CIRC -2,3 % (proto je kruh PIPE se stěnou = poloměr: -0,7 %).
- Reakční momenty držených uzlů nosníku: ze sil rozvinutých uzlů C3D20R (frd typ 4, přiřazené uzlu nosníku svého prvku
  nejbližšímu podél osy), stejně jako u skořepin. Uzel spoje (nosník na uzlu sítě) se z kontroly reziduí vynechá
  (CalculiX tam hlásí sílu jednoho rozvinutého prvku, jako u spoje skořepiny s tělesem).
- SPRINGA v CalculiX: jeho síla se počítá na deformované přímce i v lineárním kroku (síla druhého řádu podél prutu
  v jeho koncích: RF uzlu příhradového prutu není reziduum ani reakce v jeho volných směrech) a přechází do dalšího
  kroku jako předpětí (změřeno: vlastní tíha po stavu se 100 N v prutu dala průhyb o 5,5 % menší). Model
  s příhradovými pruty proto běží jednou úlohou ccx na každý zatěžovací stav a volné směry uzlů příhradových prutů se
  vynechají z reakcí a z kontroly rezidua.
- Kroucení průřezů B32R (volná konzola, zkroucení proti T L / (G J) s J FEAB): PIPE 1,000 (trubka i kruh), RECT 0,85
  (o 15 % tužší: 6 x 4, 8 x 4, 6 x 6), BOX 0,79 - 0,81 (i ostré rohy proti J zaobleného rhs FEAB, který má o 8 - 15 %
  menší A a I než BOX).
- Vnitřní síly nosníků: CalculiX je zapíše (*EL FILE, SECTION FORCES) jen s OUTPUT=2D, což je nastavení celé úlohy a
  nejde dohromady s 3D výstupem, ze kterého se čtou výsledky skořepin (změřeno: "SECTION FORCES and OUTPUT=3D are
  mutually exclusive", i ve druhém kroku). FEAB je spočítá tak, jak CalculiX rozvinutý prvek vyrovnává: vstupní soubor
  tiskne napětí prvků nosníků v integračních bodech (`*EL PRINT, ELSET=EBALL`, S: v osách prutu z *ORIENTATION,
  změřeno), .frd dává 20 uzlů každého rozvinutého C3D20R (pořadí uzlů frd = pořadí CalculiX s prohozenými uzly 13-16
  a 17-20). Vnitřní uzlové síly f = suma B^T sigma w det J používají integrační schéma CalculiX 2.23 [3]: RECT =
  gauss3d13 (2 x 5 x 5: 1D pravidlo 0, +-1/sqrt 3, +-sqrt(6/7) s váhami 28/45, 27/55, 98/495, nejdřív 8 Gaussových bodů),
  PIPE = 2 x 8 bodů na kružnici o poloměru sqrt((1 + (r_i/r_o)^2) / 2) (přirozené jednotky vnějšího poloměru) s váhou
  pi/4 (1 - (r_i/r_o)^2) / 2, BOX = 2 x 16 bodů beamintscheme (podél stěn). Odečte se konzistentní objemové zatížení
  *DLOAD GRAV (suma N rho a w det J). Síly na 8 uzlech koncové stěny, sečtené a vzaté k uzlu nosníku, jsou koncové
  síly prvku; v osách prutu se znaménkem (-) na počáteční stěně a (+) na koncové stěně jsou to vnitřní síly. 7 číslic
  .dat dává rovnováhu každého prvku asi na 1e-6.
- Momenty v uzlech nosníku: moment v uzlu nosníku, který není knot, CalculiX aplikuje vazbou středního pootočení
  rozvinutého průřezu kolem osy každé složky (gen3dforc [3]). Kolem globální osy, která není osou průřezu, vyjde moment
  špatně (změřeno na volné konzole podél (1, 1, 0), vnitřní síly proti statice: 1000 N mm kolem x působil jako
  (1000, 333, 0) na PIPE, (1000, 153, 0) na RECT, (1000, 111, 0) na BOX; podél globální osy přesně). FEAB proto dá uzlu
  s momentem osy prutu jako lokální osy (*TRANSFORM): každá složka je pak kolem osy průřezu (přesně, změřeno 1,5e-5).

### Kontroly
- Odmítne se (`DiscretizationError`): průřez nosníku jiný než rect / circle / tube / rhs, přepsání hodnot průřezu,
  uvolnění jiné než T My Mz, T uvolněné na obou koncích, uvolnění příhradového prutu, prut po sudém počtu uzlů
  skořepiny (končí ve středovém uzlu), prvek rámu
  bez nastavení `beams` 1 nebo bez prutů rámu, neznámý uzel rámu, pružina ve `frame_support`, moment ve volném uzlu
  nosníku drženém jen v některých globálních směrech.
- Export do Nastranu (modul feab-nastran): dvojice CBAR na prvek B32R s PBAR hodnot průřezu FEAB, CROD pro příhradové
  pruty, vazby MPC pro uvolněné konce (modules/feab-nastran/docs).
- Chyba rovnováhy s důvodem „turns freely about the shell normal“: nosník na jednom uzlu skořepiny zatížený kolem
  normály (viz metoda).

### Ověření
`tests/test_shell_beams.py` (E 210 000 MPa, nu 0,3, ocel):
- Výztuha: pás 100 x 10 x 1 ze dvou ploch a tyč 4 x 8 podél zasíťované čáry y = 5 (40 prvků na uzlech skořepiny),
  vetknutý, síla na konci 10 N: průhyb proti Timošenkovi s I = tyč + pás desky -0,06 %; reakce F a F L na 1e-6 / 1e-5;
  tíha tyče a desky na 1e-6; rovnováha 6e-11.
- Týž pás, modální: ohyb v rovině (tyč h b^3 / 12 + deska t w^3 / 12) -0,39 %, z roviny -0,42 % od Euler-Bernoulliho
  s hmotností tyče a desky.
- Nosník z uzlu skořepiny: pás 50 x 10 x 2 vetknutý, trubka 12 x 1,5 ze středu jeho volné hrany, 10 prvků: EI
  z kubického členu průhybu na s <= 30 mm (natočení spoje a smyk jsou v nižších členech) -1,0 %; protažení vlastní tíhou
  podél osy rho a L^2 / (2 E) 4e-6; tíha pásu a trubky 6e-7; rovnováha 4e-8.
- Vnitřní síly ramena (trubka jako konzola, 10 prvků): síla na konci: Vz = F a My = F (L - s) na 3e-7; vlastní tíha
  podél osy: N = rho A a (L - s) na 1e-6; kroutící moment a moment kolem y na konci: T a My na 1e-6; konec jednoho prvku
  = začátek dalšího na 1e-6; RECT 4 x 8 a BOX 12 x 8 x 1: N, Vz, My od síly na konci na 1e-6.
- Moment (1000, 0, 0) na volném konci trubky podél (1, 1, 0) v rovině pásu: T a My = moment v osách prutu na 1,5e-5,
  reakční moment na 5e-5 (bez os prutu z něj CalculiX udělal (1000, 333, 0)).
- Moment kolem normály skořepiny na nosníku z jednoho uzlu skořepiny: chyba rovnováhy s důvodem.
- Příhradový prut (trubka 12 x 1,5 z uzlu pásu, vzdálený konec držený napříč): protažení F L / (E A) za spojem na 1e-7,
  N = F na 1e-6; tíha: reakce vetknutí a vzdáleného konce = tíha (7e-6: síla druhého řádu SPRINGA), vzdálený konec
  nese polovinu prutu; modální: hmotnost s prutem.
- Uvolněný začátek (T My Mz) ramena J - M - T, T kloubově: My = 0 v kloubu, -F L / 4 v M na 1e-4 (prostý nosník),
  reakce F / 2.
- Čtvrtkruh R 40 (trubka 8 x 1) z uzlu pásu (vetknutý podporou rámu), síla na konci: vnitřní síly na každém konci prvku
  = statika síly na konci na 2e-6; posuv konce = vlastní rám FEAB (tětivy po 0,5 stupně) na 1,0 %.
- Odmítnutí: průřez I, uvolnění jen My, T uvolněné na obou koncích, uvolnění příhradového prutu, přepsání, výztuha
  končící ve středovém uzlu, prvek rámu bez rámu, neznámý uzel rámu.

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
Vedení tepla v tenkých dílech (`heat`, `transient_heat`) na síti tri6 plošných dílů, samotných nebo s tělesy.

### Metoda
- Jedna teplota přes tloušťku: K_ij = integrál k t grad N_i . grad N_j dA, kapacita rho cp t N_i N_j. Skladba dá součet
  přes vrstvy: podél vlákna k, napříč k2, otočené o úhel vrstvy.
- Skořepina a těleso se společnými uzly mají společné teploty (teplo prochází spojem bez odporu).
- Dvě strany: `convection` a `radiation` mají pole `side` (top = strana normály prvku, bottom, both), `cavity_radiation`
  a `solar_load` seznam `sides`. Každá strana je samostatná plocha se stejnými uzly.
- Teploty přejdou do `shell_static` zatížením `temperature_field`: volné přetvoření alfa dT každé vrstvy, rovnoměrné přes
  její tloušťku, dá teplotní N a M (M u posunuté sítě nebo nesouměrné skladby).

### Proč tato volba
Kovový panel tloušťky 2 mm má Bi = h t / k pod 0,001: rozdíl přes tloušťku je zanedbatelný. Pro sendvič nebo izolaci,
kde se strany liší, použijte tělesa nebo dvě skořepiny s `contact_conductance`.

### Vnitřní postup
Bloky dělá `feab.kernel.heat.ShellHeat`; sestavení je přičte k blokům tet10. Teplotní síly statiky:
`feab.kernel.shell.thermal_load`; napětí volné přetvoření odečtou (`_mixed._shell_stresses`).

### Kontroly
- Skořepinový díl bez tloušťky: odmítne se. Teplotní tabulka k nebo cp na skořepinovém dílu: odmítne se.
- V `shell_static` potřebuje teplota vlastní řešič (`solver` feab), nenulové alfa a model bez prutů.
- Tepelná bilance jako u těles ([jádro: equilibrium_checks](kernel.md#equilibrium_checks)).

### Ověření
`tests/test_shell_heat.py`: žebro s přestupem na obou stranách proti cosh; plášť na kvádru; přechodový děj pásu proti
stejnému tenkému tělesu; skladba podél a napříč vlákna; stínicí plech mezi dvěma deskami.
`tests/test_shell_thermal_stress.py`: bráněná roztažnost -E alfa dT / (1 - nu), volná roztažnost bez napětí, Timošenkův
bimetalový pás, plášť na tělese.

### Zdroje
1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (žebra, stínicí plechy). (neověřeno)
2. S. P. Timoshenko: Analysis of bi-metal thermostats. J. Opt. Soc. Am. 11 (1925) 233-255. (neověřeno)

## shell_response

### Účel
`harmonic`, `random_vibration` a `response_spectrum` skořepinového nebo smíšeného modelu: vazba `basis` míří na analýzu
`shell_modal` vlastního řešiče.

### Metoda
Rovnice jsou stejné jako v [analýzy: harmonic](analyses.md#harmonic), [random_vibration](analyses.md#random_vibration)
a [response_spectrum](analyses.md#response_spectrum), se 6 stupni volnosti v uzlu: K a M z `mixed_model_own` (soustředěná
hmotnost skořepin), tvary kmitu s natočeními a statická korekce oříznutých tvarů. Napětí se počítá na horním a dolním
povrchu; výsledek si v každém uzlu nechá větší von Mises z obou (náhodné kmitání: povrch s větší RMS, se všemi jeho
spektrálními momenty).

### Proč tato volba
Stejný kód superpozice slouží tělesům i skořepinám; liší se jen neznámé a výpočet napětí. Tvary z CalculiX nemají natočení
uzlů, proto nemohou být bází.

### Vnitřní postup
- `_response.build`: nastavení `solver`, `joint`, `beams` a `material_temperature` se berou z báze, podpory také.
- `_shell_space.ShellSpace`: K a M volných stupňů volnosti v osách uzlů, pole a napětí jejich vektorů.
- Zatížení: `sine_base`, `random_base`, `shock_base`; v `harmonic` i zatížení skořepin.
- Sonda bere nejbližší bod skořepiny; její napětí je napětí HORNÍHO povrchu.

### Kontroly
- Báze z CalculiX, jiné podpory než v bázi, zatížení pro tělesa: odmítne se.
- `transient`, `buckling` a nelineární typy skořepiny neberou.

### Ověření
`tests/test_shell_response.py`: modální = přímá metoda; 0,01 Hz = `shell_static`; konzolový pás v rezonanci, pod bílým šumem
(Miles) a pod rázovým spektrem: posuv do 1,2 % od prvního tvaru nosníku.
`tests/test_shell_e2e.py`: slunce, infračervené sálání, teplotní napětí a náhodné kmitání jednoho modelu STEP; deska na
kvádru s tuhým spojem a šikmou podporou, modální = přímá metoda do 1 %.

### Zdroje
Viz [analýzy: harmonic](analyses.md#harmonic).

## mixed_model_own

### Účel
Smíšený model (skořepiny, tělesa, pruty rámu) řešený přímo FEAB: nastavení `solver` feab u `shell_static` /
`shell_modal`. Bere, co CalculiX neumí: profily I, U, L, T a jakýkoli jiný průřez (i přepsané hodnoty), jakékoli
uvolnění konců, ohybově tuhý spoj skořepin a nosníků s tělesy (nastavení `joint` rigid) a nosník připojený k jednomu
uzlu skořepiny bez kloubu kolem normály. Kód: `feab/analyses/_mixed.py`, prvek `feab/kernel/shell.py`.

### Metoda
- Jedna soustava se 6 stupni volnosti v uzlu (uzly sítě a nové uzly prutů). DiscreteModel je stejný jako u cesty
  CalculiX (`_shell.build`: podpory, zatížení, lokální osy uzlů, skladby, posunutí); `_beams.build(own=True)` vytvoří
  pruty: stejné řetězy (spoje, výztuhy na uzlech skořepiny, oblouky), libovolný průřez, osy prutu v hlavních osách
  průřezu, uvolnění zůstanou v prutu (žádné vázané uzly).
- Skořepiny: vlastní prvek tri6 (`feab.kernel.shell`): membrána šestiuzlového trojúhelníku v rovině rohů prvku, ohyb DKT
  na jeho čtyřech rovinných fasetách, natočení kolem normály svázané s natočením membrány penalizací (gamma = G, Hughes
  a Brezzi; podíl 1e-4 v každém rohu fasety odstraní dva tvary bez energie na pravidelných sítích); průřez [A B; B D] k ploše sítě (prostá stěna: t C, t^3 / 12 C; skladba: CLT; posunutí posunem A B D);
  soustředěná hmotnost.
- Tělesa: tet10 jádra FEAB (tuhost a konzistentní hmotnost) na posuvech jejich uzlů.
- Pruty: každý kvadratický prvek řetězu = dva přesné Timošenkovy prvky (konec - střed, střed - konec) rámového jádra
  s hodnotami průřezu FEAB; uvolnění statickou kondenzací (libovolná sada); příhradové pruty: oba konce kloubové, bez
  kroucení; konzistentní hmotnost; zrychlení prutů jako zatížení prvků (ekvivalentní uzlové síly a momenty; uzlový podíl
  zapsaný prvky zatížení se odečte), takže uzlové řešení rámové části je přesné.
- Osy uzlů: stupně volnosti uzlu drženého v lokálních osách se do nich otočí (u = T u'); uzel bez tuhosti v natočení
  (jen těles nebo příhradových prutů) má natočení držená na nule.
- Spoj `hinge` (výchozí): uzel skořepiny nebo nosníku, který je i uzlem tělesa, sdílí jen posuvy (jako v CalculiX). Spoj
  `rigid`: jeho tři natočení sledují těleso v tom místě, theta = 1/2 rot u = průměr přes tet10 v uzlu z gradientů jejich
  tvarových funkcí v něm; jedna vazba na natočení, eliminovaná (podřízené stupně volnosti); tuhý pohyb tělesa dá theta
  přesně, takže vazba nepřidá zatížení. Uzel s drženým natočením si nechá svou podporu.
- Řešení: redukovaná K (osy uzlů, držené stupně volnosti na svých hodnotách, podřízené) rozkladem jádra; mechanismus je
  EquilibriumError s pojmenovaným kloubem. Reakce = K u - F v držených stupních volnosti (osy uzlu zpět do globálních),
  pro každou podporu [F, M k počátku]; kontroly: reziduum volných stupňů volnosti a silová a momentová rovnováha.
- Výsledky jako u cesty CalculiX: U; natočení kolem os v rovině v uzlech skořepin (plné natočení v uzlech nosníků);
  napětí na +t/2, uprostřed a na -t/2 skořepin (globální osy, průměr rohů faset v uzlu; skladba s horní a dolní vrstvou),
  napětí tet10 v uzlech jen těles; vnitřní síly prutů na koncích jejich prvků (bez zatížení prvků; znaménka FEAB);
  napětí ve vrstvách a porušení první vrstvy skladeb z přetvoření prvků. Modální: frekvence, tvary normované hmotností,
  participační faktory a efektivní hmotnosti volných stupňů volnosti (řešič vlastních čísel jádra, `_eigen.modal_modes`).

### Proč tato volba
- CalculiX na natočení skořepiny nic neváže (žádnou rovnici ani pružinu: změřeno), takže tam nejde ohybově tuhý spoj
  skořepiny s tělesem, částečné uvolnění ani otevřený průřez (U1 neběží se skořepinami). Vlastní soustava má všechny
  stupně volnosti explicitně.
- Membrána v rovině rohů + fasety DKT po třech změřených variantách na střeše Scordelis-Lo a na pásu ohýbaném v rovině:
  membrána na zakřiveném tri6 má locking (střecha 0,25 / 0,51 / 0,79), Allmanova membrána faset je v ohybu v rovině
  o 2 - 4 % tužší; zvolená: střecha 1,031 / 1,001 / 0,995, pás 0,981 / 0,994 / 0,997.
- DKT: tenké skořepiny (bez příčného smyku); panely satelitu a plechové díly jsou tenké. Soustředěná hmotnost: kladná,
  jednoduchá, frekvence ohybových tvarů do 0,1 % od CalculiX.
- Rotace tělesa: natočení materiálu ve spoji, obvyklá vazba skořepiny na těleso; přesná pro tuhé pohyby.

### Vnitřní postup
- Sestavení (`_mixed.system`): prvky skořepin (36 x 36 na tri6, `shell.element_K`) a pruty (12 x 12 na rámový prvek,
  `frame.beam_k`, kondenzace `frame.condensation`, do globálních os `frame.to_global`) jako COO do matice 6n; matice tet10
  z `assembly.assemble` (3 stupně volnosti v uzlu, horní CSR) doplněná na symetrickou a vložená na posuvy.
- Redukce (`_mixed.reduction`): Q = blokově diagonální osy uzlů; stupně volnosti bez tuhosti (natočení uzlů těles
  a příhradových prutů) se drží; se spojem rigid řádky theta = 1/2 rot u v globálních stupních volnosti, otočené do os
  uzlů, dají podřízená natočení; u' = T u_r + u_p (u_p: držené hodnoty a jejich podřízená část); K_r = T^T Q^T K Q T,
  F_r = T^T Q^T (F - K u_p).
- K_r a M_r sdílejí jeden horní vzor CSR pro řešič vlastních čísel (`_common_pattern`).
- Napětí v rohu fasety: eps(z) = eps0 + z kappa v z = z_m + t/2, z_m, z_m - t/2 s C (prostá stěna) nebo Qbar horní /
  dolní vrstvy (skladba), jako tenzor v osách prvku otočený do globálních.

### Kontroly
- Mechanismus (čárový spoj s `joint` hinge pod momentem kolem něj, volně otočný prut): EquilibriumError.
- `joint` rigid se `solver` calculix: odmítne se (CalculiX nebere rovnici na natočení skořepiny).
- Volný stupeň volnosti bez hmotnosti v `shell_modal`: odmítne se.

### Ověření
`tests/test_shell_own.py`:
- Prvek: konstantní křivost DKT přesně; 6 tuhých tvarů (osamělý prvek má 2 další jen natočení kolem normály); konstantní
  membránové přetvoření přesně; čtvercová deska pod rovnoměrným zatížením 16 x 16: prostě podepřená 0,9994, vetknutá
  1,002 od Kirchhoffa; pás v rovině 20 x 2: 0,9965 od Timošenka; Scordelis-Lo 8 x 8: 1,0008 z 0,3024.
- Válcový panel R 50, 60 stupňů, t 1, vetknutý podél hrany, tlak a tíha: největší |U| 0,3 % od CalculiX, síly reakcí
  1e-5, první čtyři pružné tvary volného panelu do 3 %; pás CFRP [0 / 90 / 0] (ohyb a tah) do 3 %; pás se sítí na
  spodní ploše (posunutí -0,5) pod osovou silou: 1 %, reakční moment posunutí 1e-4 (vlastní řešič působí uzlovou silou
  na střední ploše jako CalculiX: přičte se moment -offset t n x F).
- Deska 20 x 30 x 2 na tuhém kvádru (spoj rigid): příčná síla na konci 1,0002 z F L^3 / 3 E I, osově 1,0001 z
  F L / E A, první frekvence -0,16 % od konzoly; spoj hinge: chyba mechanismu, první tvar tuhý.
- Pruty J - M - T s uvolněným My v M, I / L (hlavní osy) / UPE 80, uzlová síla a moment a tíha: posuvy a koncové síly =
  frame_static na 1e-14.
- Příhradový prut: protažení a N přesně (1e-15), polovina tíhy v každém konci.
- Proti CalculiX na stejné síti: konzolový pás t 1 z roviny 0,17 % (S6 má příčný smyk), v rovině 1e-5, první frekvence
  0,1 %, tvary 2 - 4 do 3 %; vyztužený pás: Timošenko + 0,01 % (CalculiX -0,06 %).

### Zdroje
1. J.-L. Batoz, K.-J. Bathe, L.-W. Ho: A study of three-node triangular plate bending elements. IJNME 15 (1980) 1771-1812.
2. T. J. R. Hughes, F. Brezzi: On drilling degrees of freedom. CMAME 72 (1989) 105-121.
3. A. C. Scordelis, K. S. Lo: Computer analysis of cylindrical shells. ACI Journal 61 (1964); R. H. MacNeal, R. L. Harder:
   A proposed standard set of problems to test finite element accuracy. FEAD 1 (1985) 3-20 (střecha, 0,3024).
