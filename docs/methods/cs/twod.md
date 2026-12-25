# 2D řezy

Osově souměrné modely, rovinná napjatost a rovinná deformace řezu nakresleného v CAD, řešené kvadratickými trojúhelníky
vlastním řešičem FEAB (nastavení `solver` feab, výchozí: `feab/analyses/_twod_own.py`) nebo CalculiX (`solver`
calculix: CAX6, CPS6 a CPE6). Validace vlastního řešiče proti CalculiX: `tests/test_twod_own.py` (U do 2e-3, napětí
v uzlech do 3 % špičky mimo osu, reakce 1e-5, frekvence 1e-6). Kód: `feab/analyses/_twod.py`, `twod_static.py`, `twod_modal.py`,
vstup `feab/backends/calculix/twod.py`, prvky modelu `feab_plugins/twod.py`, plošná síť `feab/mesh/worker.py`
(`shell_mesh`, stejná síť jako u skořepin).

## twod_static

### Účel
Lineární statika 2D řezu. Použijte ji pro rotační těleso pod osově souměrným zatížením (nádoby, náboje, kotouče,
příruby), pro tenkou desku zatíženou ve své rovině (rovinná napjatost) a pro dlouhé těleso se stálým průřezem (rovinná
deformace). Model je mnohem menší než model tet10 téhož tělesa.

### Metoda
- Geometrie: rovinné plochy souboru STEP bez tělesa v globální rovině x-y (z = 0). Nakreslete řez v CAD v rovině XY
  a exportujte plochy (oblast skici nebo plochu, ne těleso). Každý název plochy je díl.
- Nastavení `kind`: `axisymmetric` (CAX6), `plane_stress` (CPS6) nebo `plane_strain` (CPE6). Výchozí hodnota není.
- Osová souměrnost: x = poloměr r (x >= 0), y = osa souměrnosti. Nakreslete poloviční řez r-z vpravo od osy y. Uzly na
  ose (x = 0) se drží radiálně (podpora s označením `axis (r = 0)`).
- Rovinná napjatost a rovinná deformace: nastavení `thickness` (výchozí 1 mm) je rozměr kolmo k rovině. Rovinná
  napjatost (CPS6) je deska této tloušťky volná po tloušťce (viz vnitřní postup): držte ji tenkou proti prvkům v rovině,
  na jejichž napětí záleží.
- Prvek: CalculiX rozvine každý 2D prvek do 3D klínu a řeší 3D model [1].
- Podpory (`twod_support`): `fixed` = ux a uy, `symmetry` = posuv kolmo k rovině výběru, `roller` = posuv ve směru
  `direction`. Držený směr musí být x nebo y.
- Zatížení (celkové hodnoty: po celém obvodu u osové souměrnosti, po celé tloušťce u rovinných úloh):
  - `twod_pressure`: rovnoměrný tlak na okrajové hrany výběru, kladný = tlačí na materiál;
  - `twod_force`: celková síla rozložená rovnoměrně po ploše hran (délka x tloušťka nebo délka x 2 pi r);
  - `twod_acceleration`: rho a (výchozí tíže (0, -9810, 0) mm/s^2); u osové souměrnosti jen ve směru y;
  - `twod_rotation`: rho omega^2 r ustálené rotace, u osové souměrnosti kolem osy y, u rovinných úloh kolem osy z
    počátkem;
  - `twod_temperature`: rovnoměrná změna teploty dT všech dílů, nebo jen dílů `parts` (teplotní přetvoření alpha dT
    v nich, v ostatních žádné: přetvoření skočí na jejich hranici, horká skvrna). Všechna teplotní zatížení jedné
    analýzy ohřívají tytéž díly.
- Všechny síly jsou konzistentní uzlové síly (`*CLOAD`): Gauss ve 3 bodech na kvadratických hranách, pravidlo 6 bodů
  stupně 4 [2] na ploše tri6, s váhou 2 pi r nebo tloušťkou.
- Výsledky (`StaticResults`): U (ux, uy; uz = 0), napětí xx yy zz xy xz yz v globálních osách. Osová souměrnost:
  xx = sigma_r, yy = sigma_z (osové), zz = sigma_theta (obvodové), xy = tau_rz. Rovinná deformace: zz = sigma_z kolmo
  k rovině. Reakce [Fx Fy 0] každé podpory.

### Proč tato volba
- Vlastník rozhodl, že 2D řezy řeší CalculiX. FEAB nemá vlastní 2D prvek.
- Kvadratické trojúhelníky: stejná plošná síť tri6 z Gmsh jako u skořepin, žádný nový síťovač.
- Samostatné typy (ne volba typu `static`): 2D model má jiné prvky, jiná zatížení a jiné stupně volnosti než vlastní
  řešič tet10.
- Řez v globální rovině x-y s osou y je konvence CalculiX [1]. Geometrie nepotřebuje transformaci a vstupem je
  obyčejná skica v rovině XY.
- Konzistentní uzlové síly místo `*DLOAD`: FEAB zná vektor zatížení přesně, takže kontrola rovnováhy používá stejné
  síly jako CalculiX.

### Vnitřní postup
- Síťovač síťuje plochy ve 2D prvky tri6 (`shell_mesh`, s fragmentací, takže dotýkající se plochy sdílejí uzly hrany).
- `_oriented` otočí každý prvek proti směru hodinových ručiček při pohledu z +z (pořadí uzlů 0 2 1 5 4 3 tam, kde je
  plocha rohů záporná). Jinak CalculiX skončí chybou „nonpositive jacobian“.
- Výběry: uzly výběru pravidlo po pravidle jako u skořepin. Rovina hranou řezu vybere tuto hranu. Zatížení hrany působí
  na okrajové hrany (hrany jednoho prvku), jejichž tři uzly jsou všechny ve výběru. Výběr křivek (`edges`) nebo bodů
  vezme uzly těchto křivek geometrie (`shell_mesh` je uloží); u výběru křivek (bez ploch) musí hrana navíc ležet na
  jedné z křivek, takže lze zatížit samotnou zakřivenou hranu, např. vnější elipsu LE1.
- Vstup: `*NODE` (z = 0), jeden `*ELEMENT` + `*MATERIAL` + `*SOLID SECTION` na materiál (tloušťka na řádku za
  `*SOLID SECTION` u CPS6 a CPE6), `*BOUNDARY` stupňů volnosti 1-2 v datech modelu, jeden `*STEP` /
  `*STATIC, SOLVER=SPOOLES` na zatěžovací stav s `*CLOAD, OP=NEW`, se změnou teploty `*EXPANSION, ZERO=0`,
  `*INITIAL CONDITIONS` 0 a `*TEMPERATURE, OP=NEW` NALL dT. S ohřátými `parts` dostanou prvky ostatních dílů vlastní sadu prvků a kopii materiálu
  s `*EXPANSION` 0: uzlová teplota ve sdílených uzlech skočit nemůže, roztažnost sady prvků ano. Výstupy: `*NODE PRINT` U, RF (.dat, 7 platných číslic),
  `*EL FILE` S (.frd, 6 platných číslic, uzlové hodnoty 2D uzlů).
- Konvence CalculiX zjištěné zkouškou (CalculiX 2.23, sestavení FEAB `ccx_spooles`):
  - `*CLOAD` prvku CAX6 je síla po celém obvodu; `*CLOAD` prvků CPS6 / CPE6 je po celé tloušťce;
  - RF prvků CPS6 / CPE6 v .dat je po celé tloušťce. RF prvku CAX6 v .dat je síla rozvinutého segmentu: osové RF krát
    `SEGMENT` (180) je síla po celém obvodu (1884.9556 N proti přesným 1884.956 N; .frd dává 1884.954 N);
  - radiální RF prvku CAX6 (v .dat i v .frd) není zbytek osově souměrných rovnic: volný vnitřní uzel Lamého prstence
    má -29 N. FEAB proto u osově souměrných modelů neuvádí radiální reakci (Fx = 0) a kontroluje jen osové stupně
    volnosti;
  - CPS6 nedává přesně szz = 0: u otvoru zkušební desky je |szz| 5 MPa proti špičce 327 MPa. Rozvinuté klíny tvoří
    desku volnou po tloušťce, takže tloušťka srovnatelná s rozměrem prvku v rovině není rovinná napjatost: ohřátá
    skvrna o poloměru 1 mm v desce tloušťky 1 mm posune svůj okraj o 7 % víc než rovinná napjatost a má uvnitř
    szz -6 MPa; při tloušťce 0.01 mm okraj na 2e-4, szz 0.01 MPa (změřeno);
  - rovnoměrná změna teploty drženého prstence dává u_r o 1.53e-4 větší než přesná hodnota, stejně jako 1 - cos(1 stupeň)
    (pravděpodobně segment 2 stupně; nepotvrzeno). Lamého posuvy souhlasí na 1e-5.
- Hmotnost (`info["mass_t"]`) a objem (`info["volume_mm3"]`) jsou integrály rho w a w po řezu.
- Pracovní složka CalculiX se po výpočtu smaže (nastavení `keep_files` 1 ji ponechá). Nastavení `threads` (0 = výchozí).
- V této verzi není: šikmé podpory, předepsané posuvy, teplotní pole (jen rovnoměrné dT), zatížení, která nejsou osově
  souměrná (jen CAX6), ortotropní materiály, kontakt, šrouby a svary, tělesa nebo skořepiny v témže modelu.

### Kontroly
- Rovnováha (mez `EQUILIBRIUM_TOL` 1e-6): větší ze zbytku RF - F volných stupňů volnosti a globální rovnováhy sil
  a momentů (momenty k těžišti uzlů, dělené velikostí modelu), dělený součtem |F| + součet |R| + součet E alpha |dT| V / L.
  Osová souměrnost: jen osové stupně volnosti a osová rovnováha sil (viz vnitřní postup). Nad mezí: chyba, žádný
  výsledek.
- Odmítne se: geometrie s tělesy, uzly se z různým od 0 (|z| > 1e-9 x velikost modelu: geometrie skořepiny), osově
  souměrný řez v x < 0, chybějící nebo neznámý `kind`, rovinná úloha bez tloušťky > 0, konstrukční prvek nebo prvek
  skořepiny ve 2D analýze (a 2D prvek ve skořepinové analýze), šikmá podpora, složka z zatížení, radiální objemová síla
  v osově souměrném modelu, změna teploty bez alpha (ohřátého dílu), teplotní zatížení jedné analýzy ohřívající různé
  díly, neznámý ohřátý díl, analýza bez podpory.

### Ověření
`tests/test_twod.py` (sestavení CalculiX 2.23 z FEA Studia; bez ccx se přeskočí). E 210 000 MPa, nu 0.3:
- Lamého tlustostěnný válec a 10, b 20 mm, p 10 MPa, osově souměrný řez 10 x 5 mm s oběma konci drženými osově
  (rovinná deformace), velikost prvku 0.5 mm [3]: u_r v r = 10, 15, 20 mm 1.4e-6, 5.1e-5, 9.9e-5; sigma_theta 6.9e-4,
  4.2e-4, 2.2e-4; sigma_r do 0.015 MPa; sigma_z = 2 nu A do 0.0023 MPa; osová reakce 1e-8; tíha 3e-8; hmotnost 1e-15;
  rovnováha 4e-8. Meze 2e-4 (u), 2e-3 (sigma), 1e-6 (tíha).
- Týž válec v rovinné deformaci, čtvrtina prstence se dvěma rovinami souměrnosti, velikost prvku 0.6 mm: u_r 2.8e-6
  a 2.6e-7, sigma_theta 2e-4 a 5e-5 v a a b; reakce roviny souměrnosti p a t na 1e-7; rovnováha 3e-8.
- Tlustostěnná koule a 10, b 20 mm, p 10 MPa, osově souměrná čtvrtina prstence, velikost prvku 0.4 mm [3]: u_r 1.1e-5
  a 5e-5, sigma_theta 1.1e-3 a 2.3e-4 v a a b; reakce v rovníku p pi a^2 na 1e-5.
- Deska se středovým otvorem v tahu, rovinná napjatost, čtvrtinový model s poloviční šířkou 40 mm, poloviční délkou
  80 mm, poloměr otvoru 10 mm, t 2 mm, 100 MPa, velikost prvku 2 mm a 0.25 mm do 14 mm od otvoru: špička sigma_y proti
  K_tn sigma_net s K_tn = 2.42 z náhrady pro konečnou šířku [4] (Kirsch: 3 pro nekonečnou desku [3]): +1.2 %. Mez 2 %.
- Rotující tenký mezikruhový kotouč a 20, b 100 mm, poloviční tloušťka 1 mm, omega 1000 rad/s, osově souměrný [3]:
  sigma_theta v r = 20, 60, 100 mm 2e-4, 6e-5, 1.4e-4 od řešení rovinné napjatosti; sigma_r do 0.013 MPa. Mez 5e-3.
- Prstenec držený osově při dT = 100 K, alpha 1.2e-5: sigma_z = -E alpha dT na 1.2e-5, sigma_r = sigma_theta = 0 na
  2e-11 MPa, u_r = (1 + nu) alpha dT r na 1.53e-4 (viz vnitřní postup), osová reakce na 7e-8. Týž pás v rovinné
  deformaci s rovinou souměrnosti: sigma_y = sigma_z = -E alpha dT / (1 - nu) na 1.1e-5.
- Ohřátá skvrna (`parts`): kotouč a 1 mm ohřátý o dT 100 K (alpha 1.2e-5) ve studeném prstenci do b 4 mm, rovinná
  napjatost tloušťky 0.01 mm, čtvrtina se dvěma rovinami souměrnosti, velikost prvku 0.15 mm. Uzavřené řešení nalisování
  volného teplotního přetvoření eps: p = E eps (b^2 - a^2) / (2 b^2), u(a) = eps a - (1 - nu) p a / E, u(b) = eps a^2 / b,
  skvrna se sigma = -p: u(a) 0.43 %, u(b) pod 0.6 %, napětí skvrny 0.9 % (průměr 0.07 %); uzlové dT jen ve skvrně;
  odmítne se druhé teplotní zatížení všech dílů a neznámý díl. NAFEMS T1 (membrána s horkou skvrnou) a FV32 (zužující
  se membrána) jsou v ověřovací sadě (`feab/app/verification.py`).
- Odmítnutí: kvádr (těleso), skloněná plocha, chybějící `kind`, neznámý `kind`, osově souměrný řez v x < 0, konstrukční
  prvek ve 2D analýze, 2D prvek ve skořepinové analýze.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (prvky CAX6, CPS6, CPE6 a jejich rozvinutí do 3D prvků, *SOLID SECTION, *CLOAD, *BOUNDARY, *EXPANSION, *INITIAL CONDITIONS, *TEMPERATURE, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21 (1985) 1129-1148.
3. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970 (tlustostěnný válec; rotující kotouč stálé tloušťky; deska s kruhovým otvorem v tahu (Kirsch); tlustostěnná koule). (čísla oddílů neověřena)
4. W. D. Pilkey: Peterson's Stress Concentration Factors, 2nd edition. Wiley, New York, 1997. Diagram 4.1 (deska konečné šířky se středovým kruhovým otvorem v tahu), náhrada `kt_plate_hole` v `tests/test_twod.py`.

## twod_modal

### Účel
Vlastní frekvence a vlastní tvary 2D řezu: osově souměrné tvary rotačního tělesa nebo tvary v rovině řezu rovinné
napjatosti nebo rovinné deformace, s faktory účasti a efektivními hmotnostmi.

### Metoda
- Stejná geometrie, síť, prvky, nastavení `kind` a `thickness` a podpory jako `twod_static`. Zatížení se nepoužívá.
- `solver` feab: K phi = lambda M phi s vlastními maticemi. `solver` calculix: rozvinutý model (`*FREQUENCY`,
  nejnižších `modes` tvarů) [1].
- Bez podpory je model volné těleso: FEAB žádá `modes` + 3 tvary (rovinné úlohy) nebo + 1 tvar (osová souměrnost,
  osové posunutí). Tvary s |lambda| pod `RIGID_REL` (1e-6) krát největší |lambda| jsou tvary tuhého tělesa
  (frekvence 0). Radiální držení uzlů na ose není podpora pro toto pravidlo.
- Výsledky (`ModalResults`): frekvence [Hz], vlastní čísla, vlastní tvary, faktory účasti, efektivní hmotnosti a celková
  efektivní hmotnost. Osová souměrnost: CalculiX normuje hmotností segmentu 2 stupně; FEAB přepočte na celé těleso
  (tvary / sqrt(180), faktory účasti x sqrt(180), hmotnosti x 180). Význam má tam jen směr y (osový).

### Proč tato volba
- Výchozí je vlastní řešič (nastavení `solver` feab); `solver` calculix řeší tentýž model v CalculiX.
- Samostatný typ ze stejných důvodů jako `twod_static`.
- Přepočet na celé těleso dává efektivní hmotnosti ve stejných jednotkách jako 3D analýzy (hmotnost tělesa).

### Vnitřní postup
- Vstup: data modelu `twod_static`, jeden `*STEP` / `*FREQUENCY, SOLVER=SPOOLES` s počtem tvarů, výstup `*NODE PRINT` U
  (.dat).
- Čtení: tabulka vlastních čísel, tabulky faktorů účasti, efektivní modální hmotnosti a celkové efektivní hmotnosti
  z .dat (čtecí funkce skořepin).
- Nastavení: `kind` (povinné), `thickness` 1, `modes` 10, `threads` 0, `keep_files` 0.
- V této verzi není: tvary, které nejsou osově souměrné (CAX6 nemá obvodové vlnové číslo), předpětí, odezvové analýzy
  na 2D bázi.

### Kontroly
- Každý materiál potřebuje hustotu. Méně pružných tvarů od CalculiX, než se požaduje, je chyba.
- Kontroly geometrie a prvků modelu z `twod_static`.

### Ověření
`tests/test_twod.py`:
- Plná tyč R 5, L 100 mm, nu 0, osově souměrná, držená osově v y = 0, velikost prvku 1 mm: osové tvary
  (2n - 1) c / (4 L), c = sqrt(E / rho) [2]: f_1 12 931 Hz na 3.6e-7, f_2 na 1e-7; efektivní osová hmotnost tvaru 1
  proti 8 / pi^2 hmotnosti tyče: 8.8e-7 (to kontroluje přepočet na celé těleso). Meze 1e-3 a 2e-3.
- Týž řez jako volná deska v rovinné napjatosti: 3 tvary tuhého tělesa na 0 Hz a požadované pružné tvary.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, prvky CAX6, CPS6, CPE6, faktory účasti a efektivní modální hmotnost v souboru .dat). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (dotisk Krieger 2001) (podélné kmitání prizmatické tyče, vetknuté a volné).
