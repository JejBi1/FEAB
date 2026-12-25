# 2D řezy

Řez nakreslený v CAD, řešený jako osově souměrný, v rovinné napjatosti nebo v rovinné deformaci šestiuzlovými trojúhelníky.

| Nastavení `solver` | Řešič | Prvky |
|---|---|---|
| `feab` (výchozí) | vlastní řešič, `feab/analyses/_twod_own.py` | vlastní tri6 |
| `calculix` | CalculiX, pro porovnání | CAX6, CPS6, CPE6 |

Oba používají stejnou síť, podpory a zatížení (`feab/analyses/_twod.py`, `feab_plugins/twod.py`).

## twod_static

### Účel
Lineární statika řezu; model je mnohem menší než model tet10 téhož tělesa:
- osová souměrnost: rotační těleso pod osově souměrným zatížením (nádoba, náboj, kotouč, příruba);
- rovinná napjatost: tenká deska zatížená ve své rovině;
- rovinná deformace: dlouhé těleso se stálým průřezem.

### Metoda
Geometrie: rovinné plochy bez tělesa v globální rovině x-y (z = 0). Každý název plochy je díl.

| `kind` (povinné) | Souřadnice | Kolmo k rovině | Zatížení a reakce jsou součty |
|---|---|---|---|
| `axisymmetric` | x = poloměr r >= 0, y = osa souměrnosti; kreslete poloviční řez vpravo | obvod | po celém obvodu |
| `plane_stress` | x, y | volně, `thickness` (výchozí 1 mm) | po tloušťce |
| `plane_strain` | x, y | eps_z = 0, `thickness` | po tloušťce |

Uzly na ose (x = 0) se drží radiálně (podpora s označením `axis (r = 0)`).

Podpory (`twod_support`), držený směr musí být x nebo y:
- `fixed`: ux a uy;
- `symmetry`: posuv kolmo k rovině výběru;
- `roller`: posuv ve směru `direction`.

| Zatížení | Význam |
|---|---|
| `twod_pressure` | Rovnoměrný tlak na okrajové hrany výběru; kladný tlačí na materiál. |
| `twod_force` | Celková síla rozložená rovnoměrně po ploše hran (délka x tloušťka nebo délka x 2 pi r). |
| `twod_acceleration` | rho a, výchozí tíže (0, -9810, 0) mm/s^2; u osové souměrnosti jen ve směru y. |
| `twod_rotation` | rho omega^2 r; u osové souměrnosti kolem osy y, u rovinných úloh kolem osy z počátkem. |
| `twod_temperature` | Rovnoměrné dT všech dílů, nebo jen dílů `parts` (horká skvrna: teplotní přetvoření skočí na jejich hranici). Všechna teplotní zatížení jedné analýzy ohřívají tytéž díly. |

Vlastní řešič:
- tuhost, konzistentní hmotnost a teplotní síly pravidlem 6 bodů stupně 4 [2], váha 2 pi r nebo tloušťka;
- osově souměrná přetvoření eps_r, eps_z, eps_theta = u_r / r, gamma_rz; na ose eps_theta = du_r / dr;
- zatížení hran Gaussem ve 3 bodech na kvadratické hraně;
- napětí v uzlech každého prvku, průměr přes prvky uzlu;
- reakce = K u - F.

Výsledky (`StaticResults`): U (uz = 0), reakce [Fx Fy 0] každé podpory a napětí v globálních osách:

| | xx | yy | zz | xy |
|---|---|---|---|---|
| osová souměrnost | sigma_r | sigma_z (osové) | sigma_theta (obvodové) | tau_rz |
| rovinná deformace | sigma_x | sigma_y | nu (sigma_x + sigma_y) - E alpha dT | tau_xy |
| rovinná napjatost | sigma_x | sigma_y | 0 | tau_xy |

### Proč tato volba
- Vlastní řešič nepotřebuje jiný program a v rovinné napjatosti dává přesně sigma_z = 0. CalculiX je nezávislá kontrola.
- Síť je plošná síť tri6 skořepin: žádný nový síťovač.
- 2D je samostatný typ, protože má jiné prvky, zatížení a stupně volnosti než řešič tet10.
- y jako osa souměrnosti je konvence CalculiX [1], takže oba řešiče berou stejnou geometrii.
- Zatížení jsou uzlové síly (`*CLOAD`), ne `*DLOAD`: FEAB zná vektor zatížení přesně a kontrola rovnováhy ho používá.

### Vnitřní postup
- Síť: tri6 s fragmentací, takže dotýkající se plochy sdílejí uzly hrany. Každý prvek se otočí proti směru hodinových ručiček.
- Výběry: rovina hranou vybere tuto hranu; `edges` a body vezmou uzly křivek geometrie.
- Zatížení hrany působí na okrajové hrany (hrany jednoho prvku), jejichž tři uzly jsou všechny ve výběru. U výběru jen
  z křivek musí hrana navíc ležet na jedné z nich. Lze tak zatížit samotnou zakřivenou hranu.
- Materiály závislé na teplotě: s `twod_temperature` mají ohřáté díly E, nu a alpha při T_ref + dT, ostatní při T_ref
  (nastavení `T_ref`, výchozí 20 °C). Viz [temperature_dependent_material](kernel.md#temperature_dependent_material).
- `info["mass_t"]` a `info["volume_mm3"]` jsou integrály rho w a w po řezu.
- Další nastavení: `equilibrium_tol` 1e-6; pro CalculiX `threads` 0 (výchozí hodnota programu) a `keep_files` 0 (1 ponechá pracovní složku).

Co vědět o `solver` calculix (změřeno s CalculiX 2.23):
- CalculiX rozvine 2D prvek do 3D klínu [1]. **Řez v rovinné napjatosti držte tenký** proti tvarům v rovině, na jejichž
  napětí záleží: klíny tvoří desku volnou po tloušťce. Ohřátá skvrna o poloměru 1 mm v desce tloušťky 1 mm posune svůj
  okraj o 7 % víc než rovinná napjatost a má uvnitř szz -6 MPa. Při 0.01 mm souhlasí okraj na 2e-4, szz je 0.01 MPa.
  U otvoru zkušební desky je |szz| 5 MPa proti špičce 327 MPa.
- CAX6: `*CLOAD` je síla po celém obvodu, ale RF je síla rozvinutého segmentu 2 stupně. FEAB násobí osové RF hodnotou
  `SEGMENT` (180): 1884.9556 N proti přesným 1884.956 N.
- Radiální RF prvku CAX6 není zbytek osově souměrných rovnic: volný uzel Lamého prstence má -29 N. FEAB proto z CalculiX
  kontroluje jen osové stupně volnosti. Radiální síla prstence je v rovnováze sama se sebou: neuvádí ji žádný z řešičů (Fx = 0).
- Držený prstenec při rovnoměrném dT má u_r o 1.53e-4 větší než přesná hodnota, stejně jako 1 - cos(1 stupeň).
  Příčinou je pravděpodobně segment (nepotvrzeno).
- Neohřáté díly dostanou kopii materiálu s `*EXPANSION` 0: uzlová teplota ve sdílených uzlech skočit nemůže.

V této verzi není: šikmé podpory, předepsané posuvy, teplotní pole, zatížení, která nejsou osově souměrná, ortotropní
materiály, kontakt, šrouby a svary, tělesa nebo skořepiny v témže modelu.

### Kontroly
Rovnováha, mez 1e-6 (`equilibrium_tol`); nad ní: chyba, žádný výsledek. Nerovnováha je větší z těchto hodnot, dělená
součtem |F| + součet |R| (CalculiX: + součet E alpha |dT| V / L):
- zbytek ve volných stupních volnosti;
- globální rovnováha sil a momentů, momenty k těžišti uzlů dělené velikostí modelu. Osová souměrnost: jen osová síla.

FEAB odmítne:
- geometrii: tělesa, uzly s |z| > 1e-9 x velikost modelu, osově souměrný řez v x < 0;
- nastavení: chybějící nebo neznámý `kind`, rovinnou úlohu bez tloušťky > 0;
- prvky modelu: konstrukční prvek nebo prvek skořepiny ve 2D analýze (a naopak), šikmou podporu, chybějící podporu;
- zatížení: složku z, radiální objemovou sílu v osově souměrném modelu;
- teplotu: dT bez alpha ohřátého dílu, neznámý díl, zatížení jedné analýzy ohřívající různé díly.

### Ověření
Uzavřená řešení, `tests/test_twod.py`, E 210 000 MPa, nu 0.3, vlastním řešičem. Odchylky níže byly změřeny
s CalculiX 2.23:

| Úloha | Odchylka | Mez |
|---|---|---|
| Lamého válec a 10, b 20 mm, p 10 MPa, osově souměrný, konce držené, prvek 0.5 mm [3] | u_r 1.4e-6 až 9.9e-5; sigma_theta 2.2e-4 až 6.9e-4; sigma_r 0.015 MPa; sigma_z 0.0023 MPa; osová reakce 1e-8; tíha 3e-8; hmotnost 1e-15 | u 2e-4, sigma 2e-3, tíha 1e-6 |
| Týž válec, rovinná deformace, čtvrtina prstence, prvek 0.6 mm | u_r 2.8e-6; sigma_theta 2e-4; reakce p a t 1e-7 | |
| Tlustostěnná koule a 10, b 20 mm, p 10 MPa, osově souměrná, prvek 0.4 mm [3] | u_r 5e-5; sigma_theta 1.1e-3; reakce p pi a^2 1e-5 | |
| Deska s otvorem v tahu, rovinná napjatost, poloviční šířka 40, poloviční délka 80, poloměr 10, t 2 mm, prvek u otvoru 0.25 mm | špička +1.2 % proti K_tn sigma_net, K_tn = 2.42 [4] (nekonečná deska: 3 [3]) | 2 % |
| Rotující tenký kotouč a 20, b 100 mm, 1000 rad/s, osově souměrný [3] | sigma_theta 2e-4; sigma_r 0.013 MPa | 5e-3 |
| Prstenec držený osově, dT 100 K | sigma_z = -E alpha dT 1.2e-5; u_r 1.53e-4; osová reakce 7e-8 | |
| Pás v rovinné deformaci, dT 100 K | -E alpha dT / (1 - nu) 1.1e-5 | |
| Ohřátá skvrna a 1 mm ve studeném prstenci b 4 mm, rovinná napjatost tloušťky 0.01 mm, dT 100 K | u(a) 0.43 %; u(b) 0.6 %; napětí skvrny 0.9 % (průměr 0.07 %) | |

Uzavřené řešení ohřáté skvrny (nalisování volného teplotního přetvoření eps = alpha dT):

```
p = E eps (b^2 - a^2) / (2 b^2)      napětí skvrny = -p
u(a) = eps a - (1 - nu) p a / E      u(b) = eps a^2 / b
```

- Vlastní řešič proti CalculiX na stejné síti (`tests/test_twod_own.py`; tlak, tíže a dT ve všech třech druzích): U na 2e-3
  (změřeno 5e-8 až 1.4e-3), napětí v uzlech na 3 % špičky mimo osu, reakce 1e-5.
- NAFEMS T1 (horká skvrna) a FV32 (zužující se membrána): ověřovací sada, `feab/app/verification.py`.
- Odmítnutí uvedená výše a zatížení jedné zakřivené hrany: `tests/test_twod.py`.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (prvky CAX6, CPS6, CPE6 a jejich rozvinutí do 3D prvků, *SOLID SECTION, *CLOAD, *BOUNDARY, *EXPANSION, *INITIAL CONDITIONS, *TEMPERATURE, *NODE PRINT, *EL FILE). https://www.dhondt.de/ccx_2.23.pdf
2. D. A. Dunavant: High degree efficient symmetrical Gaussian quadrature rules for the triangle. International Journal for Numerical Methods in Engineering 21 (1985) 1129-1148.
3. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3rd edition. McGraw-Hill, New York, 1970 (tlustostěnný válec; rotující kotouč stálé tloušťky; deska s kruhovým otvorem v tahu (Kirsch); tlustostěnná koule). (čísla oddílů neověřena)
4. W. D. Pilkey: Peterson's Stress Concentration Factors, 2nd edition. Wiley, New York, 1997. Diagram 4.1 (deska konečné šířky se středovým kruhovým otvorem v tahu), náhrada `kt_plate_hole` v `tests/test_twod.py`.

## twod_modal

### Účel
Vlastní frekvence a vlastní tvary řezu: osově souměrné tvary rotačního tělesa, nebo tvary rovinného řezu v jeho rovině.
S faktory účasti a efektivními hmotnostmi.

### Metoda
- Geometrie, síť, prvky, `kind`, `thickness` a podpory jsou stejné jako u [twod_static](#twod_static). Zatížení se nepoužívá.
- `solver` feab: K phi = lambda M phi s vlastními maticemi. `solver` calculix: `*FREQUENCY` [1].
- Bez podpory je model volné těleso: před `modes` pružnými tvary jsou 3 tuhé tvary (rovinné úlohy) nebo 1 (osová
  souměrnost, osové posunutí) na 0 Hz. Radiální držení uzlů na ose není podpora pro toto pravidlo.
- Výsledky (`ModalResults`): frekvence [Hz], vlastní čísla, tvary, faktory účasti, efektivní hmotnosti a jejich součet.
  U osově souměrného modelu má význam jen směr y (osový).

### Proč tato volba
Efektivní hmotnosti patří celému tělesu, takže se dají porovnat s 3D analýzou. Ostatní: viz [twod_static](#twod_static).

### Vnitřní postup
- Nastavení: `kind` (povinné), `thickness` 1, `modes` 10, `solver` feab, `material_temperature` (prázdné = konstanty
  materiálu; jinak všechny díly při této teplotě), `threads` 0, `keep_files` 0.
- CalculiX normuje osově souměrný tvar hmotností segmentu 2 stupně. FEAB ho přepočte na celé těleso: tvary / sqrt(180),
  faktory účasti x sqrt(180), hmotnosti x 180.
- CalculiX: tuhé tvary jsou ty s |lambda| pod 1e-6 krát největší |lambda|.
- V této verzi není: tvary, které nejsou osově souměrné, předpětí, odezvové analýzy na 2D bázi.

### Kontroly
- Každý materiál potřebuje hustotu. Méně pružných tvarů od CalculiX, než se požaduje: chyba.
- Kontroly geometrie a prvků modelu z `twod_static`.

### Ověření
- `tests/test_twod.py`, plná tyč R 5, L 100 mm, nu 0, osově souměrná, držená osově v y = 0, prvek 1 mm. Osové tvary
  (2n - 1) c / (4 L), c = sqrt(E / rho) [2]: f_1 12 931 Hz na 3.6e-7, f_2 na 1e-7. Efektivní hmotnost tvaru 1 proti
  8 / pi^2 hmotnosti tyče: 8.8e-7. Meze 1e-3 a 2e-3.
- Týž řez jako volná deska v rovinné napjatosti: 3 tuhé tvary na 0 Hz a požadované pružné tvary.
- `tests/test_twod_own.py`: proti CalculiX frekvence tyče a volné desky na 1e-6, efektivní hmotnosti na 1e-5.

### Zdroje
1. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (*FREQUENCY, prvky CAX6, CPS6, CPE6, faktory účasti a efektivní modální hmotnost v souboru .dat). https://www.dhondt.de/ccx_2.23.pdf
2. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (dotisk Krieger 2001) (podélné kmitání prizmatické tyče, vetknuté a volné).
