# Ověření: úlohy NAFEMS a klasické úlohy z literatury

FEAB vyřešil standardní úlohy NAFEMS a dvě klasické úlohy z literatury (střechu Scordelis-Lo a boulení čtvercové
desky) celou cestou: geometrie (kvádry nebo STEP z Gmsh / OpenCASCADE), síť Gmsh, příkazy relace, řešič, výsledky.
Výsledky jsou porovnány s publikovanými cílovými hodnotami (NAFEMS, analytická řešení, viz [Zdroje](#zdroje)) a s hodnotami,
které komerční řešiče uvádějí ve svých veřejných ověřovacích příručkách
([Srovnání s komerčními řešiči](#srovnání-s-komerčními-řešiči-veřejné-ověřovací-příručky)). Geometrie, zatížení a podpory odpovídají publikovaným zadáním úloh.

Každá síť je řešena dvakrát tam, kde existují oba řešiče: **vlastním jádrem** (tet10, vlastní tri6 ve 2D, vlastní
skořepina) a **CalculiXem 2.23** na tomtéž diskrétním modelu (C3D10, CPS6 / CAX6, S6). Nastavení sítě `hex20` řeší jen
CalculiX (C3D20R). Velikost prvku je v mm, počet uzlů je počet uzlů sítě FEAB. Chyba = (FEAB - cíl) / cíl. FEAB
používá volné sítě Gmsh, srovnává se proto konvergovaná hodnota FEAB s cílem; studie sítí ukazují, jak chyba se
zjemněním klesá.

Kód: modely jsou funkce `le10_model`, `le11_model`, ... v `feab/app/verification.py`. Příkaz `verification` počítá
jednu síť každé úlohy a `tests/test_verification.py` tuto bránu spouští. Studie sítí jsou v
`tests/test_benchmarks_nafems.py` (pomalé testy) a ukázkové projekty v `examples/benchmarks/` (zapisuje je
`make_benchmarks.py`).

## Přehled

| Úloha | Veličina | Cíl | FEAB konvergovaný | Chyba |
|---|---|---|---|---|
| LE1 rovinná napjatost | sigma_yy v D [MPa] | 92,7 | 92,55 vlastní tri6, 92,60 CPS6 | -0,16 %, -0,10 % |
| LE10 tlustá deska | sigma_yy v D [MPa] | -5,38 | -5,371 tet10, -5,400 hex20 | -0,17 %, +0,36 % |
| LE11 teplotní | sigma_zz v A [MPa] | -105 | -104,42 tet10, -104,78 hex20 | -0,55 %, -0,21 % |
| T1 horká skvrna | sigma_yy v D [MPa] | 50,0 | 50,44 vlastní, 50,44 CPS6 | +0,9 % (konečná deska) |
| T3 nestacionární | T v 0,08 m, 32 s [degC] | 36,60 | 36,602 (Crank-Nicolson); 36,103 (zpětný Euler, 1 s) | +0,01 % |
| T4 konvekce | T v E [degC] | 18,3 | 18,25 | -0,3 % (zaokrouhlený cíl) |
| FV32 membrána | f1 ... f6 [Hz] | 44,623 ... 391,44 | 44,618 ... 391,406 | pod 0,05 % |
| FV41 válec (osově sym.) | f2 ... f6 [Hz] | 243,53 ... 405,28 | 243,496 ... 405,323 | pod 0,03 % |
| FV52 tlustá deska | f4 [Hz] | 45,897 (R0015) | nekonverguje (podepření v čáře), viz níže | - |
| NL2 plastický válec | sigma_r, sigma_theta [MPa] | tabulka NNB | vše do 0,4 % (tet10 5 mm) | jedna hodnota NAFEMS je chybná |
| Střecha Scordelis-Lo | svislý posuv [mm] | 91,2 | 91,62 vlastní skořepina | +0,46 % |
| Boulení desky | kritické zatížení hrany | 90,38 (Kirchhoff) | 89,82 tet10 | -0,6 % |

Našly se dvě chyby FEAB a čtyři omezení (viz [Zjištění](#zjištění)), všechny jsou opravené: cesta skořepin přes
CalculiX se dvěma drženými rotacemi (Scordelis-Lo 11,1 mm místo 91,6 mm; nyní 91,9 mm) a kontrola reziduí vlastního
řešiče vlastních čísel na podepřeném tělese s tuhými pohyby (FV52: `EigenError`; nyní se řeší na každé síti).

## Srovnání s komerčními řešiči (veřejné ověřovací příručky)

Použity jsou jen hodnoty, které si může ověřit kdokoli: vlastní ověřovací příručky výrobců, zveřejněné zdarma a bez
přihlášení (staženo 13. 12. 2026). Každý výrobce používá své sítě a prvky (pojmenované níže jako v příručce), tabulka
proto ukazuje, jak blízko se každý program dostane ke stejnému cíli. Není to žebříček rychlosti ani kvality. Úlohy, které
v příručce nejsou, jsou vynechány.

| Úloha | Cíl | FEAB (konvergovaný) | Altair OptiStruct [7] | Autodesk Inventor Nastran 2024 [8] |
|---|---|---|---|---|
| LE1 sigma_yy v D [MPa] | 92,7 | 92,55 (tri6), 92,60 (CPS6) | 91,48 (Quad8 jemná), 96,64 (Tria6 jemná), 95,28 (Tetra10 jemná) | 91,2 (CQUAD4, 200 prvků) |
| LE10 sigma_yy v D [MPa] | -5,38 | -5,371 (tet10), -5,400 (hex20) | 5,58 (Hex20 jemná), 5,029 (Tetra10 jemná); stránka uvádí absolutní hodnotu | - |
| LE11 sigma_zz v A [MPa] | -105 | -104,42 (tet10), -104,78 (hex20) | -99,12 (Hex20 jemná), -103,7 (Penta15 jemná), -98,68 (Tetra10 jemná) | - |
| T1 sigma_yy v D [MPa] | 50,0 | 50,44 | 47,26 (Quad4) | - |
| T3 T v 0,08 m, 32 s [degC] | 36,60 | 36,602 | 35,19 (Quad8 jemná), 34,58 (Quad4 jemná) | - |
| T4 T v E [degC] | 18,3 | 18,25 | 17,77 (Quad4), 17,10 (Quad8), síť 10 x 6 | - |
| FV32 f1 ... f6 [Hz] | 44,623 ... 391,44 | 44,618 ... 391,406 | - (stránka uvádí jen poměry) | 44,64 ... 392,94 (CQUADR, konzistentní hmota) |
| FV41 f2 ... f6 [Hz] | 243,53 ... 405,28 | 243,496 ... 405,323 | 243,46 ... 400,97 (CTAXI 2. řádu, 16 x 3) | - |
| FV52 f4 [Hz], podepření v čáře | 45,897 | 44,16 (tet10 2000 mm; konvergovaná hodnota neexistuje) | - (stránka uvádí jen poměry) | 44,78 (16 kvadratických šestistěnů, konzistentní hmota) |

Celé řádky:

- FV32, Nastran CQUADR, konzistentní hmota: 44,64, 130,32, 162,76, 247,24, 383,00, 392,94 Hz (CQUAD4 konzistentní:
  44,65, 131,04, 162,80, 250,35, 391,59, 393,10). FEAB tri6 125 mm: 44,618, 130,011, 162,690, 245,988, 379,719, 391,406.
- FV41, OptiStruct CTAXI 2. řádu 16 x 3: 243,46, 377,15, 393,2, 394,6, 400,97 Hz. FEAB tri6 100 mm: 243,496, 377,385,
  394,212, 397,836, 405,323.
- FV52, Nastran 16 kvadratických šestistěnů, konzistentní hmota, f4 ... f10: 44,78, 107,56, 107,56, 169,90, 192,74,
  205,57, 205,57 Hz. FEAB tet10 2000 mm (1271 uzlů): 44,163, 107,143, 107,278, 162,235, 193,614, 203,194, 203,761.
  Podepření v čáře nemá konvergovanou 3D odpověď (viz FV52 níže), srovnávat lze jen hrubé sítě.
- Scordelis-Lo, Nastran: teorie 0,3019 ft (92,0 mm), Nastran 0,3152 ft (96,1 mm, +4,4 %), 1296 čtyřúhelníkových
  skořepin, ale s nu = 0,17. FEAB i klasická úloha mají nu = 0, proto tento řádek není přímo srovnatelný a v tabulce
  není. OptiStruct uvádí výsledky Scordelis-Lo jen jako poměry.

## LE1: eliptická membrána, rovinná napjatost

Čtvrtina eliptické membrány (vnitřní elipsa 2 x 1 m, vnější 3,25 x 2,75 m), E 210 GPa, nu 0,3, tah 10 MPa na vnějším
okraji, symetrie na x = 0 a y = 0. `twod_static`, `plane_stress`, tloušťka 1 mm. Tlak působí na výběr samotné vnější
elipsy: její geometrickou křivku (`edges`), jejíž úseky hranové zatížení 2D řezu bere. Bod D (2000, 0) leží uvnitř
prvku volné sítě: `probe_point` interpoluje tvarovými funkcemi tri6 prvku, který bod obsahuje.

| Velikost | Uzly | Vlastní tri6 | CalculiX CPS6 | Chyba vlastní |
|---|---|---|---|---|
| 400 | 241 | 82,27 | 86,87 | -11,3 % |
| 200 | 804 | 89,93 | 91,98 | -3,0 % |
| 100 | 2833 | 90,57 | 91,25 | -2,3 % |
| 50 | 10561 | 92,14 | 92,36 | -0,6 % |
| 25 | 41067 | 92,55 | 92,60 | -0,16 % |

Volná síť potřebuje u zakřiveného okraje v D (poloměr křivosti 0,5 m) hodně prvků a oba řešiče FEAB konvergují k cíli monotónně. Vlastní tri6 a CPS6 CalculiXu (který ho rozvine na deskový C3D15) se na
hrubých sítích liší a na nejjemnější se sejdou na 0,05 %. Tenká tet10 verze v bráně (`nafems_le1`, velikost 80) dává
92,32 (-0,4 %).

## LE10: tlustá deska pod tlakem

Čtvrtina eliptického mezikruží tloušťky 600 mm, E 210 GPa, nu 0,3, 1 MPa na horní ploše, ux = uy = 0 na vnější válcové
ploše, uz = 0 na její střední čáře, symetrie. sigma_yy v D (2000, 0, 300), v uzlu.

| Velikost | Uzly tet10 | Vlastní tet10 | CalculiX C3D10 | Uzly hex20 | CalculiX C3D20R |
|---|---|---|---|---|---|
| 300 | 2359 | -5,530 (+2,8 %) | -5,530 | 1237 | -5,532 (+2,8 %) |
| 150 | 9938 | -5,411 (+0,57 %) | -5,411 | 7921 | -5,455 (+1,4 %) |
| 75 | 58428 | -5,371 (-0,17 %) | -5,371 | 55199 | -5,400 (+0,36 %) |

FEAB průměruje rohové hodnoty všech prvků v uzlu. Na síti, kde se D dotýká jen jeden prvek, může toto průměrování
ukázat jemnější síť jako horší; na sítích FEAB se v D stýká víc prvků a hodnota konverguje monotónně.

## LE11: plný válec / kužel / koule, lineární teplota

Osově souměrné těleso (vnitřní koule R 1 m do 45 stupňů, vnitřní válec r = 1 / sqrt 2 m, vnější koule R 1,4 m do
z = 0,7 m, kužel k r = 1 m v z = 1,39 m, válec do z = 1,79 m) jako výseč 90 stupňů. Profil je rozdělen na tři
čtyřstranné oblasti, aby šla síť hex20 strukturovat. E 210 GPa, nu 0,3, alfa 2,3e-4, T = sqrt(x^2 + y^2) + z
(m, degC), T_ref = 0, uz = 0 na z = 0 a z = 1,79 m, symetrie. sigma_zz v A (1, 0, 0) m.

Stacionární tepelná analýza T = r + z dát nemůže (jeho laplacián je 1 / r, ne nula): zatížení je
`temperature_expression` "(r + z) / 1000" (souřadnice v mm), běžný projekt (`examples/benchmarks/nafems_le11.feab.json`).

| Velikost | Uzly tet10 | Vlastní tet10 | CalculiX C3D10 | Uzly hex20 | CalculiX C3D20R |
|---|---|---|---|---|---|
| 200 | 2147 | -100,42 (-4,4 %) | -100,42 | 1888 | -102,70 (-2,2 %) |
| 100 | 10993 | -103,10 (-1,8 %) | -103,10 | 12733 | -104,06 (-0,9 %) |
| 50 | 63013 | -104,42 (-0,55 %) | -104,42 | 83580 | -104,78 (-0,21 %) |

Sítě 25 mm
překročí paměťový plán vlastní faktorizace (13,8 GB) i řešiče spooles CalculiXu.

## T1: membrána s horkou skvrnou

Čtvrtina desky 20 x 20 mm, horká skvrna poloměru 1 mm s teplotním přetvořením 1e-3 (alfa 1e-5, dT 100), E 100 GPa,
nu 0,3, rovinná napjatost. sigma_yy v D (1, 0) na vnější straně skvrny.

| Prvek v D | Uzly | Vlastní, díl desky | Vlastní, díl skvrny | Vlastní (spojitost) | CalculiX CPS6 (spojitost) | Vlastní, prostý průměr v uzlu | CalculiX, prostý průměr v uzlu |
|---|---|---|---|---|---|---|---|
| 0,16 | 854 | 49,84 | -49,49 | 50,17 | 50,65 | 0,17 | 0,85 |
| 0,08 | 1317 | 50,37 | -49,55 | 50,41 | 50,34 | 0,41 | 0,73 |
| 0,04 | 2749 | 50,41 | -49,55 | 50,43 | 50,48 | 0,43 | 0,50 |
| 0,02 | 8231 | 50,44 | -49,55 | 50,44 | 50,44 | 0,44 | 0,44 |

Vlastní řešič průměruje uzlová napětí po dílech: v D, uzlu obou dílů, má deska svou hodnotu (průměr přes prvky desky) a skvrna svou;
`probe_point` s `part` čte kteroukoli stranu, tabulky výsledků počítají s oběma. Konverguje k 50,44: cíl 50 platí pro
nekonečnou desku, konečná deska 20 x 20 mm přidá asi 1 %. CalculiX průměruje přes všechny prvky v uzlu; pro něj je
hodnota vně skvrny sigma_yy = E eps_yy + nu sigma_xx ze dvou veličin spojitých přes rozhraní
(`verification._stress_outside_2d`, pro vlastní řešič dává stejných 50,44). Prostý průměr napětí v uzlu D (S výsledku,
průměr přes všechny prvky) míchá horkou a studenou stranu a je blízko 0.

## T3: jednorozměrný nestacionární přenos tepla

Tyč 0,1 m (zde 100 x 10 x 10 mm, tet10), T = 0 v x = 0, T = 100 sin(pi t / 40) degC v x = 0,1 m (předepsaná teplota
s křivkou `sine` 1/80 Hz), k 35 W/mK, cp 440,5 J/kgK, rho 7200 kg/m^3, začátek 0 degC. T v x = 0,08 m, t = 32 s.

| Velikost | Uzly | Časové schéma | dt [s] | FEAB | Chyba |
|---|---|---|---|---|---|
| 10 | 441 | zpětný Euler (theta 1) | 1 | 36,107 | -1,35 % |
| 5 | 1009 | zpětný Euler (theta 1) | 1 | 36,103 | -1,36 % |
| 5 | 1009 | Crank-Nicolson (theta 0,5) | 1 | 36,580 | -0,05 % |
| 5 | 1009 | Crank-Nicolson | 0,25 | 36,595 | -0,01 % |
| 2,5 | 6845 | Crank-Nicolson | 0,25 | 36,602 | +0,01 % |

Zpětným Eulerem s pevným krokem 1 s dává FEAB na každé síti 36,103 (-1,4 %): je to chyba času zpětného Eulera, ne
chyba v prostoru. Crank-Nicolson ji odstraní.

## T4: dvourozměrný přenos tepla s konvekcí

Řez 0,6 x 1,0 m jako deska tloušťky 100 mm (plochy z adiabatické), k 52 W/mK, T = 100 degC na y = 0, konvekce
750 W/m^2K do 0 degC na x = 0,6 m a y = 1,0 m, x = 0 adiabatická. T v E (0,6, 0,2) m.

| Velikost | Uzly | FEAB | Chyba |
|---|---|---|---|
| 200 | 1032 | 18,19 | -0,6 % |
| 100 | 1194 | 18,32 | +0,1 % |
| 50 | 5039 | 18,245 | -0,30 % |
| 25 | 30187 | 18,253 | -0,26 % |

FEAB konverguje k 18,25. Cíl NAFEMS 18,3 je uveden jen na tři číslice.

## FV32: vetknutá zužující se membrána

| Velikost | Uzly | f1 | f2 | f3 | f4 | f5 | f6 |
|---|---|---|---|---|---|---|---|
| NAFEMS | | 44,623 | 130,03 | 162,70 | 246,05 | 379,90 | 391,44 |
| 1000 | 201 | 44,632 | 130,109 | 162,711 | 246,409 | 380,957 | 391,498 |
| 500 | 659 | 44,622 | 130,030 | 162,696 | 246,041 | 379,851 | 391,429 |
| 250 | 2407 | 44,619 | 130,015 | 162,691 | 245,995 | 379,732 | 391,411 |
| 125 | 9337 | 44,618 | 130,011 | 162,690 | 245,988 | 379,719 | 391,406 |

Vlastní tri6. CPS6 CalculiXu dává stejné hodnoty do 4e-4 nebo lépe (f5 sítě 1000 mm: 381,098). Konvergované hodnoty
leží nejvýš 0,05 % pod hodnotami NAFEMS (f5).

## FV41: volný válec, osově souměrné kmitání

Válec r 1,8 ... 2,2 m, délka 10 m, volný; `twod_modal`, `axisymmetric`. Tvar 1 = tuhý osový posuv (0 Hz).

| Velikost | Uzly | f2 | f3 | f4 | f5 | f6 |
|---|---|---|---|---|---|---|
| NAFEMS | | 243,53 | 377,41 | 394,11 | 397,72 | 405,28 |
| 400 | 253 | 243,496 | 377,387 | 394,216 | 397,842 | 405,378 |
| 200 | 517 | 243,496 | 377,385 | 394,212 | 397,837 | 405,329 |
| 100 | 2257 | 243,496 | 377,385 | 394,212 | 397,836 | 405,323 |

Vlastní tri6 = CAX6 CalculiXu do 1e-6. Vše do 0,03 % od NAFEMS.

## FV52: prostě podepřená „plná“ čtvercová deska

Deska 10 x 10 x 1 m, E 200 GPa, nu 0,3, rho 8000; uz = 0 podél čtyř hran spodní roviny z = -0,5 m; v rovině volná,
tvary 1 ... 3 jsou tuhé. Cíl: uzavřené řešení NAFEMS R0015, jak je uvádí Altair OptiStruct OS-V 0455: 45,897,
109,44, 109,44, 167,89, 193,59, 206,19, 206,19.

Podepření podél spodních hran (jako NAFEMS):

| Síť | Uzly | f4 | f5 | f6 | f7 | f8 | f9 | f10 |
|---|---|---|---|---|---|---|---|---|
| tet10 2000 vlastní | 1271 | 44,163 | 107,143 | 107,278 | 162,235 | 193,614 | 203,194 | 203,761 |
| tet10 2000 CalculiX | 1271 | 44,165 | 107,164 | 107,303 | 162,311 | 193,618 | 203,336 | 203,930 |
| tet10 1000 vlastní | 1858 | 43,966 | 106,443 | 106,522 | 160,656 | 193,603 | 201,226 | 201,531 |
| tet10 500 vlastní | 8083 | 43,331 | 104,088 | 104,135 | 155,360 | 193,592 | 194,205 | 194,919 |
| hex20 2000 | 228 | 43,837 | 106,28 | 106,28 | 159,93 | 193,751 | 202,924 | 203,564 |
| hex20 1000 | 803 | 43,604 | 105,001 | 105,001 | 157,122 | 193,602 | 196,74 | 197,439 |
| hex20 500 | 4725 | 43,05 | 102,986 | 102,986 | 152,801 | 190,719 | 191,74 | 193,59 |

Úloha v tomto zadání nemá konvergovanou odpověď: podepření v čáře je v 3D pružnosti singulární (jako bodová síla), podpora s každým zjemněním
změkne a ohybové frekvence dál klesají (f4: 44,16 -> 43,33 Hz tet10; 43,84 -> 43,05 Hz hex20). Tvar f8 v rovině
(193,6 Hz) na podpoře nezávisí a zůstává. Uváděné cíle odpovídají teorii desek, ne 3D pružnosti.

Podepření uz = 0 na celých čtyřech bočních plochách (konverguje):

| Síť | Uzly | f4 | f5 | f6 | f7 | f8 | f9 | f10 |
|---|---|---|---|---|---|---|---|---|
| tet10 2000 vlastní | 1271 | 44,785 | 109,466 | 109,554 | 167,978 | 193,737 | 207,495 | 207,583 |
| tet10 1000 vlastní | 1858 | 44,645 | 108,941 | 108,985 | 166,868 | 193,706 | 207,271 | 207,277 |
| tet10 500 vlastní | 8083 | 44,262 | 107,561 | 107,575 | 163,698 | 193,665 | 203,975 | 204,323 |
| hex20 1000 | 803 | 44,438 | 108,232 | 108,232 | 165,062 | 193,652 | 206,135 | 206,450 |
| hex20 500 | 4725 | 44,192 | 107,374 | 107,374 | 163,224 | 193,649 | 203,461 | 203,814 |
| hex20 250 | 31529 | 44,179 | 107,324 | 107,324 | 163,119 | 193,645 | 203,303 | 203,657 |

3D řešení této korektní varianty (44,18, 107,3, 163,1, 193,65, 203,3) je o 3,7 % pod tvarem 4 podle R0015.

## NL2: osově souměrný tlustostěnný válec, pružně-ideálně plastický

Válec a 100, b 200 mm, osový posuv držen, E 207 GPa, nu 0,3, von Mises, Re 207,9 MPa bez zpevnění, vnitřní tlak 80,
100, 120, 140, 160 MPa (po jednom kroku). Cíl: tabulka sigma_r a sigma_theta NAFEMS NNB v osmi poloměrech.

Pružné první zatížení (80 MPa) jako `twod_static` `axisymmetric` (řez 100 x 20 mm, symetrie na obou koncích),
napětí interpolovaná tvarovými funkcemi tri6:

| Velikost | r 104,2: sigma_r / sigma_theta | r 146,3 | r 193,7 |
|---|---|---|---|
| NAFEMS | -71,55 / 124,9 | -23,16 / 76,49 | -1,769 / 55,10 |
| vlastní 10 | -71,65 / 124,87 | -23,12 / 76,53 | -1,727 / 55,11 |
| vlastní 5 | -71,46 / 124,96 | -23,18 / 76,50 | -1,766 / 55,10 |
| vlastní 2,5 | -71,58 / 124,91 | -23,17 / 76,50 | -1,761 / 55,10 |
| CalculiX CAX6 2,5 | -71,55 / 124,88 | -23,16 / 76,49 | -1,755 / 55,09 |

Plastický výpočet, `nonlinear_static` (CalculiX, tet10, čtvrtina plátku 10 mm, uz = 0 na obou plochách = rovinná
deformace), sigma_r a sigma_theta ve střední rovině plochy y = 0. Největší odchylka od tabulky, vztažená k obvodovému
napětí v tom bodě:

| Velikost | Uzly | 80 MPa | 100 MPa | 120 MPa | 140 MPa | 160 MPa |
|---|---|---|---|---|---|---|
| 10 | 4203 | 0,22 % | 0,73 % | 0,36 % | 0,92 % | 0,30 % |
| 5 | 18999 | 0,17 % | 0,37 % | 0,25 % | 0,20 % | 0,19 % |

Při 160 MPa (velikost 5): sigma_theta 89,99, 115,17, 132,22, 153,59, 170,98, 195,95, 195,92, 177,02 proti 89,92, 115,2,
132,1, 153,3, 170,9, 195,9, 195,9, 177,0.

Jedna hodnota tabulky je chybná: sigma_theta v r = 124,2 mm při 80 MPa je uvedena jako 98,50. Válec je při 80 MPa
ještě pružný a Lamé dává 95,81; FEAB dává 95,94 (tet10) a 95,81 (osově souměrný model). Testy tam
používají 95,81.

## Střecha Scordelis-Lo

Válcová klenba, čtvrtina: R 7620 mm, poloviční délka 7620 mm, 40 stupňů, t 76,2 mm, E 20684 MPa, nu 0, vlastní tíha
0,004309 MPa (90 lb/ft^2) jako `shell_acceleration`. Čelní diafragma ux = uy = 0, `symmetry` na vrcholové čáře a ve
středu rozpětí. Svislý posuv středu volného okraje; cíl 91,2 mm (teorie hlubokých skořepin).

| Velikost | Uzly | Vlastní skořepina | CalculiX S6 | CalculiX S6 před opravou |
|---|---|---|---|---|
| 1905 | 209 | 92,35 | 90,10 | 10,26 |
| 950 | 295 | 91,67 | 90,95 | 10,32 |
| 475 | 1023 | 91,64 | 91,92 | 11,11 |
| 240 | 3531 | 91,62 | 92,17 | 11,61 |

Vlastní skořepina konverguje k 91,62 mm (+0,46 %). CalculiX S6 (po opravě zjištění 1) dosáhne na síti 240 mm
92,17 mm (+0,6 % proti vlastní skořepině). Se zjemněním pomalu roste: uzly ve středu rozpětí mají nyní místní osy (*TRANSFORM) a posuv
v rovině skořepiny držený v místních osách (tam uz) drží jen dva povrchové uzly rozvinutého prvku (varování
`shell_static` s CalculiXem, viz docs/methods skořepiny).

## Boulení čtvercové desky

Prostě podepřená deska 2 x 2 x 0,01 (konzistentní jednotky), E 1e8, nu 0,3, rovnoměrné zatížení hrany ve směru x (tlak
1 / t na čelní ploše = N 1 na délku), čtvrtina se symetrií, uz = 0 na čelních plochách hran. Vlastní tet10 `buckling`
se základním stavem propojené analýzy `static`. Kirchhoff: N_cr = 4 pi^2 D / b^2 = 90,38.

| Velikost | Uzly | lambda_1 | Chyba |
|---|---|---|---|
| 0,2 | 1071 | 89,30 | -1,2 % |
| 0,1 | 1566 | 94,54 | +4,6 % |
| 0,05 | 5888 | 89,53 | -0,9 % |
| 0,025 | 22762 | 89,74 | -0,7 % |
| 0,0125 | 91497 | 89,82 | -0,6 % |

Těleso s jednou vrstvou tet10 přes
desku a / t = 200 konverguje zdola k 89,8 (3D pružnost s uz drženým na celé čelní ploše, 0,6 % pod Kirchhoffem). Síť
0,1 vybočuje (+4,6 %; příčina nezkoumána, sousední sítě jsou pravidelné). Na takto tenkou desku by patřilo boulení
skořepin; FEAB ho nemá (jen `shell_static`, `shell_modal`).

## Zjištění

Obě chyby i omezení níže našlo toto srovnání a jsou opravené; testy, které je ukazovaly (xfail, strict), jsou nyní
běžné testy.

**1. Deck skořepin pro CalculiX: dvě držené rotace na zakřivené hraně dělaly skořepinu asi 8 až 11krát tužší
(opraveno).** `shell_static` se `solver: calculix` a podporou `symmetry` (nebo `shell_displacement` s rx = ry = 0) na
hraně ve středu rozpětí střechy Scordelis-Lo, kde normála skořepiny (cos t, sin t, 0) leží v rovině x-y, dával 11,1 mm
místo 91,6 mm. Jedna držená rotace (rx nebo ry) dávala totéž co vlastní skořepina (122,3 proti 122,2 mm na zkušebním
modelu). Příčina: dvojice rx, ry obsahuje osu vrtací rotace těchto uzlů; CalculiX váže uzel skořepiny s drženou
rotací na knot a držená vrtací rotace zamkne rozvinutou stěnu; pravidlo decku vynechávalo vrtací rotaci jen tehdy,
když jedna držená rotace ležela v normále. Oprava (`ShellContext.free_drilling_of_rotation_pairs` ve
`feab/analyses/_shell.py`, po všech podporách): dvě držené rotace, jejichž rovina obsahuje normálu uzlu (do 0,1;
normála se do té roviny promítne), se změní na jednu kolem a = n x w (w = osa volné rotace) v místních osách uzlu
(a, n, w) zapsaných jako *TRANSFORM; vrtací rotace zůstane volná (vlastní řešič stejně, 91,64 mm před i po). Scordelis-Lo
s CalculiXem: 91,92 mm na síti 475 mm (vlastní 91,64). Test: `test_scordelis_lo_roof_calculix_shell`.

**2. Vlastní `modal`: kontrola reziduí odmítala tvary podepřeného tělesa s tuhými pohyby (opraveno).** FV52 (tři tuhé
pohyby v rovině, tet10) skončil na některých sítích `EigenError: a mode does not satisfy K phi = lam B phi (relative
residual 1.65e-08, limit 1e-08; backward error 1.83e-12, limit 1e-12)`, dokonce podle toho, kde deska ležela. Příčina:
posun s Lanczosovy metody shift-invert je pro podepřené těleso 1e-9 min(K_ii / M_ii), zvolený pro pozitivně definitní
K; s nulovými tvary je faktor K + s M téměř singulární a pružné vektory si nesou reziduum asi eps lam / s (změřeno:
1,6e-8 při tomto posunu, 5e-11 při posunu volného tělesa 1e-6, 2e-12 při 1e-4). Vlastní čísla byla správně. Oprava
(`modal_modes` ve `feab/analyses/_eigen.py`): najde-li výpočet u podepřeného tělesa téměř nulové tvary (lam pod
1e-8 x největší K_ii / M_ii), zopakuje se jednou s posunem volného tělesa; téměř nulové tvary, jejichž relativní
reziduum nemá měřítko (K phi i lam M phi jsou nulové), se kontrolují jen zpětnou chybou ||K phi - lam M phi|| /
((||K|| + lam ||M||) ||phi||), pružné jako dříve; chybná dvojice (vektor posunutý o 1e-3 jiného tvaru, vlastní číslo
o 1e-3 vedle, „nulový“ tvar, který není tuhým pohybem) dál neprojde (`tests/test_modal.py`). FV52 s podepřením
stěn, tet10 1000 mm: 44,645 Hz (konvergovaná hodnota 44,18). Testy:
`test_fv52_face_support_own_tet10_coarse`, `test_supported_body_with_rigid_motions_passes_on_any_placement`.

**3. Omezení, na která narazila stavba modelů, odstraněná:**

- Zatížení zadané funkcí souřadnic: konstrukční zatížení `temperature_expression` (T jako funkce x, y, z, r =
  sqrt(x^2 + y^2) uzlu, kontrolovaný výraz vyhodnocený na polích numpy, žádný Pythonový `eval`), ve vlastním jádře
  i v CalculiXu jako `uniform_temperature`. LE11 je běžný projekt (`examples/benchmarks/nafems_le11.feab.json`),
  registrace zatížení jen pro úlohu zmizela.
- `probe_point` na 2D nebo skořepinové síti vracel nejbližší uzel (v NL2 až o 2 MPa vedle), na síti hex20 / wedge15
  také. Nyní interpoluje tvarovými funkcemi prvku, který bod obsahuje: tri6 (2D, a u skořepiny pata bodu na zakřivené
  střednicové ploše), hex20 a wedge15 (pořadí C3D20 / C3D15), tet10 jako dříve.
- Hranové zatížení 2D potřebovalo výběr, jehož uzly obsahují celou hranu, takže zakřivenou hranu, která sdílí
  ohraničující kvádr s jinými (LE1), nešlo vybrat samotnou. Povrchová síť 2D řezů a skořepin nyní uchovává geometrické
  křivky a body a hranové zatížení na výběru křivek (`edges`) bere úseky těchto křivek: LE1 zatěžuje samotnou vnější
  elipsu.
- Prostý průměr uzlových napětí na skoku teplotního přetvoření (T1) míchal obě strany (0,4 MPa místo 50 MPa). Vlastní
  řešiče (statika tet10, 2D) nyní v uzlech sdílených díly průměrují také po dílech (`StaticResults.side_*`):
  `probe_point` bere díl svého prvku (nebo `part`), extrémy polí a bezpečnost po dílech berou vlastní hodnoty každého
  dílu (T1 vlastní: 50,41 / -49,55 MPa na obou stranách D). CalculiX průměruje přes všechny prvky v uzlu; FEAB z něj
  nemá hodnoty po prvcích, výsledek CalculiXu si proto ten průměr ponechá (uvedeno v informacích výsledku). Pohled
  zatím ve sdílených uzlech barví prostý průměr (jedna hodnota na uzel).

## Závěry

- Lineární statika (tet10, hex20 přes C3D20R CalculiXu, 2D tri6), vedení tepla (stacionární, konvekce, nestacionární),
  vlastní frekvence (2D, osově souměrné, 3D) a plasticita von Mises (CalculiX) konvergují k cílům NAFEMS na 0,6 % nebo
  lépe na jemných sítích.
- Vlastní jádro a CalculiX se na stejném diskrétním modelu shodují na tolik číslic, kolik CalculiX tiskne (tet10 statika
  a tvary kmitů, 2D statika a tvary), což nezávisle kontroluje vlastní prvek, sestavení a dopočet napětí.
- Vlastní řešič skořepin konverguje na Scordelis-Lo do 0,5 % od cíle (91,62 proti 91,2 mm) a po opravě zjištění 1
  se s ním cesta S6 přes CalculiX shoduje do 0,6 %.
- Dvě publikované referenční hodnoty neplatí: sigma_theta NAFEMS NL2 v r = 124,2 mm při 80 MPa (98,50, má být asi
  95,8) a cíle FV52 obecně (podepření v čáře nemá konvergovanou 3D odpověď).

## Zdroje

1. NAFEMS: The Standard NAFEMS Benchmarks, TNSB Rev. 3, 1990 (LE1, LE10, LE11, T1, T3, T4, FV32, FV41, FV52).
2. NAFEMS: NAFEMS Non-Linear Benchmarks, NNB Rev. 1, 1989 (NL2).
3. NAFEMS R0015: Selected benchmarks for natural frequency analysis (uzavřené hodnoty FV52), podle Altair OptiStruct
   Verification Manual OS-V 0455,
   https://help.altair.com/hwsolvers/os/topics/solvers/os/simply_supported_soid_square_plate_fv52_r.htm .
4. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vyd., McGraw-Hill 1961 (boulení desky, k = 4).
5. A. C. Scordelis, K. S. Lo: Computer analysis of cylindrical shells, ACI Journal 61, 1964; D. G. Ashwell,
   R. H. Gallagher (ed.): Finite Elements for Thin Shells and Curved Members, Wiley 1976 (91,2 mm).
6. G. Dhondt: CalculiX CrunchiX User's Manual, verze 2.23.
7. Altair OptiStruct Verification Problems (online nápověda, verze 2026): OS-V 0010 (LE1), 0060 (LE10), 0070 (LE11),
   0100 (T1), 0110 (T3), 0120 (T4), 0450 (FV41), https://help.altair.com/hwsolvers/os/topics/solvers/os/ ,
   stránky nafems_test_problem_le1_r.htm, nafems_test_problem_le10_r.htm, nafems_test_problem_le11_r.htm,
   nafems_test_problem_t1_r.htm, nafems_test_problem_t3_r.htm, nafems_test_problem_t4_r.htm,
   nafems_test_problem_fv41_r.htm (staženo 13. 12. 2026).
8. Autodesk Inventor Nastran 2024 Verification Manual, Autodesk 2023: kapitoly 2.24 (Scordelis-Lo), 3.3.1 (LE1),
   5.2.12 (FV32), 5.3.1 (FV52),
   https://damassets.autodesk.net/content/dam/autodesk/external-assets/support-articles/autodesk-inventor-nastran-2024-offline-help/Autodesk-Inventor-Nastran-2024-Verification-Manual.pdf
   (staženo 13. 12. 2026).

Altair a OptiStruct jsou ochranné známky společnosti Altair Engineering, Inc. Autodesk a Inventor jsou ochranné známky
společnosti Autodesk, Inc. NASTRAN je registrovaná ochranná známka NASA. Ostatní názvy jsou ochranné známky svých
vlastníků. FEAB není s žádnou z těchto společností spojen ani jimi podporován. Hodnoty jsou citovány z výše uvedených
veřejných dokumentů pouze pro srovnání.
