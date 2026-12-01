# Skořepiny

Tenkostěnné díly (panely družic, plechové konzoly) jako plošné díly s tloušťkou, které řeší CalculiX skořepinovými
prvky S6. Kód: `feab/analyses/_shell.py`, `shell_static.py`, `shell_modal.py`, vstup a čtení výsledků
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
  (vrtací) zůstává volné, pokud nejsou držena všechna tři natočení uzlu: CalculiX je samotné držet neumí [1].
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
- Vlastník rozhodl, že skořepiny řeší CalculiX. FEAB nemá vlastní skořepinový prvek.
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
