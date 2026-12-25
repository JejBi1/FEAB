# Kalkulátory: průřezy, nosníky, pruty

Jedno heslo pro každý druh kalkulátoru v `feab.analytic.registry` (příkazy relace `calculator_kinds` a `calculate`)
a navíc hesla `profile_data`, `shear_areas` a `fastener_data`. Každý kalkulátor běží v milisekundách.
Kalkulátor `fatigue_life` je v modulu [feab-fatigue](../../../modules/feab-fatigue/docs/fatigue_life_cs.md).
Kalkulátory strojních součástí (`press_fit`, `helical_spring`, `bonded_lap`, `snap_fit`, `friction`, `key_spline`, `pin`,
`rivet`, `flange`, `hardness`, `shaft`, `critical_speed`, `rolling_bearing`) jsou v modulu
[feab-machine](../../../modules/feab-machine/docs/cs.md).

Každý výsledek je objekt JSON s `results`, `units`, `method` (vzorce a předpoklady), `validity`, `warnings`,
`checks` (účinek proti mezi) a `self_check` (položky s `ok`). Výsledek `ok` je pravdivý, jen když projde každá
položka vlastní kontroly. Řádek posudku nese `key`, `title`, `demand`, `limit`, `utilization` a `counts`
(false = jen informativní); žádná logika programu nerozhoduje podle textu řádku.

Znaménková konvence přímých nosníků: x doprava, zatížení kladné dolů, průhyb w kladný dolů,
M kladný pro tah dole, reakce kladné nahoru. Jednotky mm, N, MPa, N mm.

## section

### Účel
Průřezové charakteristiky profilu EN nebo parametrického tvaru v hlavních osách (y silná, z slabá, počátek v těžišti) a hmotnost na délku.

### Metoda
- Dvojose symetrické tvary (I se zaoblením, obdélník, kruh, trubka, RHS / SHS) používají uzavřené vzorce.
- U, L, T a jednoose symetrický svařovaný I používají integraci obrysu Greenovou větou: pro mnohoúhelník jsou
  A, statické momenty a momenty setrvačnosti součty přes hrany z vektorových součinů vrcholů.
  Kruhový obrys je přesný. Otvory jsou obrysy s opačnou orientací.
- Hlavní osy: alpha = 0.5 atan2(-2 I_yz, I_y0 - I_z0); Iy, Iz = m +- R (Mohrova kružnice).
- Plastický modul W_pl: 2 integrál_{z >= c} z dA, kde c je osa půlící plochu nalezená půlením intervalu (nejvýše 60 kroků) a
  mnohoúhelník se ořízne metodou Sutherland-Hodgman [5].
- Moment tuhosti v krutu J (I_t): obdélník Saint-Venantovou řadou [4] (50 členů); válcovaný I jako
  2/3 (b - 0.63 t_f) t_f^3 + h_w t_w^3 / 3 plus 2 alpha D^4 za spoje [3]; L, U, T jako pásy (Roark) [1] plus člen spoje;
  RHS / SHS vzorcem z přílohy EN 10219-2: I_t = t^3 h_p / 3 + 2 K A_h [6].
- Výsečový moment I_w: průřez I t_f b^3 (h - t_f)^2 / 24; U, L, T tenkostěnně.

### Proč tato volba
- Uzavřené vzorce jsou přesné a rychlé; integrace obrysu je přesná pro mnohoúhelníky a vzorce kontroluje.
- Řešič průřezu metodou konečných prvků (sectionproperties) by potřeboval vlastní síťovač a ve FEA Studiu zásah do knihovny; FEAB ho pro standardní tvary nepotřebuje.

### Vnitřní postup
- Zaoblené rohy: 32 úseků na čtvrtkruh (chyba plochy pod 1e-5).
- W_pl kruhu používá mnohoúhelník s 1024 body.
- Člen spoje u L, U, T je kubická náhrada v rho = r / t pro tabulku tau = t_w / t_f, kalibrovaná podle MKP
  programu sectionproperties 3.10 (tri6, síť t^2/25; chyba náhrady pod 1e-3 t^4). Kalibrační skripty nejsou v repozitáři.
- I_w a střed smyku U, L, T jsou tenkostěnné hodnoty: proti MKP je I_w průřezu U do +-8 %, střed smyku do 3-7 %.
- W_t otevřených tvarů je nominální: I_t / t_max.
- Smykové plochy: viz `shear_areas`. Nesymetrické tvary v natočených hlavních osách berou pro obě osy menší z obou hodnot.
- Hmotnost na délku = A rho 1e6 [kg/m], výchozí rho = 7.85e-9 t/mm^3 (ocel).

### Kontroly
Vlastní kontrola: A, Iy, Iz, W_pl,y, W_pl,z ze vzorce proti integraci obrysu téhož tvaru (2e-4); Iz <= Iy;
Av <= A; všechny moduly kladné.

### Ověření
- `tests/test_analytic_sections.py::test_against_tables`: A, Iy, Iz na 1 %, I_t na 3 %, hmotnost na 1,2 % od katalogových tabulek (ArcelorMittal, EN 10219-2 / 10210-2).
- `test_against_tables_more`: I_w, W_pl,y, W_pl,z, W_el,y, A_v,z na 1 %.
- `test_closed_form_matches_outline`: 2e-4. `test_rect_saint_venant`: J s 2e-3, W_t s 4e-3 (Timoshenko a Goodier).
- `test_outline_circles_are_exact`: A, I s 1e-14, W_pl s 1e-4.
- `tests/test_analytic_calculators.py::test_calculate_section_and_beam`: A průřezu IPE 200 s 1e-4, hmotnost 22,36 kg/m s 1e-3.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, New York, 2012. ISBN 978-0-07-174247-4.
2. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1, článek 6.2.6 (smyková plocha).
3. I. A. El Darwish, B. G. Johnston: Torsion of structural shapes. Journal of the Structural Division, ASCE 91 (ST1), 203-227, 1965.
4. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, 1970. (kniha nepřečtena; součinitele
   obdélníku potvrzují [8] a [9])
5. I. E. Sutherland, G. W. Hodgman: Reentrant polygon clipping. Communications of the ACM 17 (1), 32-42, 1974.
6. EN 10219-2:2019 Svařované duté profily tvarované za studena - Část 2: Mezní úchylky, rozměry a průřezové charakteristiky.
7. sectionproperties (kalibrace členů spoje), verze 3.10. https://github.com/robbievanleeuwen/section-properties (neověřeno)
8. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 38: součinitele alpha (W_t = alpha h b^2) a gamma
   (I_t = gamma h b^3) obdélníku pro h/b = 1 až 10. FEAB dává stejné tři číslice (kontrola 29. 11. 2026).
9. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 450-451, tabulka 5.5: I_t a W_t kruhu, trubky, elipsy,
   čtverce (0,1406 a^4, 0,208 a^3), přibližný vzorec obdélníku a tenkostěnné otevřené průřezy. Shodují se s FEAB.

## profile_data

### Účel
Tabulky rozměrů válcovaných a dutých profilů EN v `feab/analytic/data/profiles_en.json`.

### Metoda
Soubor obsahuje jen rozměry; všechny charakteristiky počítá `section` z rozměrů.
Řady a normy (jak je uvádí soubor):

| Řada | Řádky | Norma |
|---|---|---|
| IPE | 18 | EN 10365:2017 |
| HEA, HEB, HEM | 24, 19, 19 | EN 10365:2017 (dříve Euronorm 53-62) |
| UPE | 14 | EN 10365:2017 (DIN 1026-2), rovnoběžné pásnice |
| UPN | 16 | EN 10365:2017 (DIN 1026-1), sklon vnitřní plochy pásnice 8 % (h <= 300) / 5 % (h > 300) |
| L rovnoramenné, L nerovnoramenné | 41, 27 | EN 10056-1:2017, r2 = r1 / 2 |
| CHS | 87 | EN 10219-2 / EN 10210-2 |
| SHS, RHS | 67, 41 | EN 10219-2:2019 tvarované za studena; varianty dokončené za tepla (přípona HF) podle EN 10210-2:2019 od velikosti 40 |

### Proč tato volba
Rozměry jsou údaje norem; spočtené charakteristiky souhlasí s katalogem asi na 1 % a pro všechny řady platí jedna metoda.

### Vnitřní postup
- Rozbor názvu: „IPE 200“, „HE 200 B“, „U 200“ (= UPN), „L 50x5“, „CHS 60.3x4“, „SHS 100x5 HF“; přijímá „×“, „*“, desetinnou čárku a chybějící mezery.
- Poloměry rohů dutých profilů: za studena r_o = 2t (t <= 6), 2,5t (t <= 10), 3t, r_i = r_o - t; za tepla r_o = 1,5t, r_i = t.
- Trubky a duté profily mimo řadu se počítají z rozměrů s poznámkou v `source`.
  Průřezy I, U a L musí být v tabulkách, protože jejich poloměry zaoblení jinak nejsou známy.
- Poloměry nerovnoramenných úhelníků jsou méně jisté (vliv na A pod 0,5 %).
- UPN: tloušťka pásnice t_f je v b/2 (h <= 300) nebo ve středu přesahu (h > 300), jako v DIN 1026-1.

### Kontroly
`tests/test_analytic_sections.py::test_every_family_names_its_standard` vyžaduje normu u každé řady.

### Ověření
Viz `section` (katalogové hodnoty na 1 %) a `test_series_areas` (plochy celých řad).

### Zdroje
1. EN 10365:2017 Za tepla válcované ocelové profily U, I a H - Rozměry a hmotnosti.
2. EN 10056-1:2017 Rovnoramenné a nerovnoramenné úhelníky z konstrukční oceli - Část 1: Rozměry.
3. EN 10219-2:2019 Svařované duté profily tvarované za studena - Část 2: Mezní úchylky, rozměry a průřezové charakteristiky.
4. EN 10210-2:2019 Duté profily z ocelí dokončené za tepla - Část 2: Mezní úchylky, rozměry a průřezové charakteristiky.
5. DIN 1026-1 a DIN 1026-2, za tepla válcované profily U (se sklonem a s rovnoběžnými pásnicemi). (vydání neověřena)
6. ArcelorMittal: Sections and Merchant Bars, katalog výrobků (referenční hodnoty testů). (neověřeno)
7. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 296-297 (ČSN 42 5553 IPE; ČSN 42 5570 U se sklonem
   pásnic 8 %): A, J_x, J_y, W_x a W_y profilů IPE 80, 200, 360 a U 80, 100, 200, 300 se shodují s hodnotami, které FEAB
   počítá ze svých rozměrů, do 0,6 % (kniha uvádí 3 platná místa; kontrola 29. 11. 2026).

## shear_areas

### Účel
Dvě různé smykové plochy: A_v pro smykovou únosnost a A_s pro smykovou tuhost (Timošenkova deformace).

### Metoda
- A_v (`Av_y`, `Av_z`): EN 1993-1-1:2005, 6.2.6(3) s eta = 1,0 (na bezpečné straně) [1]:
  válcovaný I A - 2 b t_f + (t_w + 2r) t_f, ale ne méně než eta h_w t_w; válcovaný U A - 2 b t_f + (t_w + r) t_f;
  válcovaný T 0,9 (A - b t_f); RHS A h / (b + h) ve směru výšky; trubka 2A / pi; plné průřezy A.
- A_s (`As_y`, `As_z`): pružná Timošenkova plocha, kde existuje uzavřený tvar: obdélník 5/6 A,
  kruh 0,9 A, trubka podle Cowpera [2]: k = 6 (1 + nu)(1 + m^2)^2 / ((7 + 6 nu)(1 + m^2)^2 + (20 + 12 nu) m^2), m = d / D.
- `SectionProps.shear_area(axis)` vrací A_s, pokud existuje, jinak A_v.

### Proč tato volba
- A_v je plastická plocha únosnosti, ne tuhost. Pro tenkou kruhovou trubku je A_v = 0,637 A, pružná hodnota je ale asi 0,5 A
  (chyba C9 starého řešiče FEA Studia). Trubka nyní používá Cowpera.
- Pro tenkostěnné I, U a RHS je plocha stojiny A_v obvyklou náhradou smykové tuhosti.

### Vnitřní postup
- Prutový prvek používá `shear_area` a 5/6 A, když je nulová; `Frame.shear` false dává A_s = nekonečno (Euler-Bernoulli).
- Kalkulátory nosníku a vzpěru používají zadanou A_s, jinak `shear_area`, jinak kappa A s kappa = 5/6.
- Cowperův součinitel trubky používá nu = 0,3, ne nu materiálu.
- Nesymetrické tvary v natočených hlavních osách berou pro obě osy min(A_v,y, A_v,z) (přiblížení).

### Kontroly
Vlastní kontrola `section`: A_v <= A.

### Ověření
`tests/test_analytic_sections.py::test_rhs_parametric_and_shear_area`, `test_circle_and_tube`;
`tests/test_frame_cases.py::test_f1_cantilever_one_element_is_exact` a `test_f2_simple_beam_uniform_load` používají smykové plochy v referencích (1e-9).

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1, článek 6.2.6(3).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. ArcelorMittal: Resistance to transverse force tables (Blue Book). https://orangebook.arcelormittal.com/node/168

## torsion_section

### Účel
Saint-Venantův krut průřezu: moment tuhosti v krutu I_t, průřezový modul v krutu W_t, největší smykové napětí a jeho místo,
poměrné a celkové zkroucení, smykové toky uzavřených tenkostěnných průřezů.

### Metoda
- Kruh: I_t = pi d^4 / 32, W_t = pi d^3 / 16. Trubka: I_t = pi (D^4 - d^4) / 32, W_t = I_t / (D/2) [1].
- Elipsa s poloosami a >= b: I_t = pi a^3 b^3 / (a^2 + b^2), tau_max = 2 T / (pi a b^2) na koncích vedlejší osy [1].
- Obdélník a >= b: I_t = a b^3 / 3 [1 - 192 b / (pi^5 a) součet tanh(n pi a / 2b) / n^5], n liché;
  tau_max = T b / I_t [1 - 8 / pi^2 součet 1 / (n^2 cosh(n pi a / 2b))] uprostřed delších stran [1].
- Tenkostěnný otevřený průřez: pásy L x t, I_t = součet L t^3 / 3 s volitelnou korekcí konců podle Roarka [2]; tau = T t / I_t.
- Tenkostěnný uzavřený průřez s jednou nebo více komorami (Bredt-Batho): pro každou komoru součet (q_i - q_j) s / t =
  2 A_i G theta, T = součet 2 A_i q_i, I_t = T / (G theta) [3]. Jedna komora: I_t = 4 A^2 / (int ds / t), q = T / (2 A).
- Poměrné zkroucení theta = T / (G I_t), úhel phi = theta L.

### Proč tato volba
Řada i uzavřené vzorce jsou v rámci Saint-Venantovy teorie přesné. Rovnice Bredta a Batha dávají smykový tok v každé stěně
vícekomorové skříně, což samotná číselná konstanta nedává.

### Vnitřní postup
- Řada obdélníku použije standardně 200 lichých členů; program porovná s 400 členy.
- Uzavřený průřez se popíše plochami komor (uzavřenými střednicí stěn) a stěnami (délka, tloušťka, komory po obou stranách;
  0 = vnějšek).
- Výsledky tenkých stěn jsou střední napětí po tloušťce. Špičky napětí ve vnitřních rozích a ve stycích a vliv bráněné
  deplanace nejsou zahrnuty; výsledek to uvádí.

### Kontroly
Vlastní kontrola: I_t kruhu se rovná polárnímu momentu Iy + Iz (1e-14); I_t <= polární moment u elipsy a obdélníku;
konvergence řady obdélníku (n proti 2 n členům: 1e-9 pro I_t, 1e-8 pro W_t); obdélník proti přiblížení podle Roarka (5e-3);
trubka: Bredtova hodnota / přesná hodnota = 1 / (1 + (t / 2 r_m)^2) (1e-12); otevřený průřez: korekce konců I_t jen zmenší;
uzavřený průřez: zbytek rovnic kompatibility komor (1e-12), T = součet 2 A q (1e-12), jedna komora I_t = 4 A^2 / int ds/t
(1e-12).

### Ověření
`tests/test_analytic_torsion.py`: alpha a beta obdélníku pro h/b = 1; 1,5; 2; 3; 5; 10 proti tabulce Timoshenka a Goodiera
a Strojnickým tabulkám s. 38, kde se součinitel I_t jmenuje gamma (6e-4; čtverec 0,208 / 0,1406); obdélník proti
`shapes.rect` (1,2e-7, `shapes` sčítá 50 členů); limita tenkého pásu 1 - 0,630 b/a; trubka proti `shapes.tube` (1e-12);
skříň 100 x 50 se stěnami 4 / 2 proti 4 A^2 / int ds/t; čtvercová skříň proti `shapes.rhs` (-0,48 %, `shapes.rhs` přičítá
otevřený člen t^3 h_p / 3); dvě stejné komory: střední stěnou neteče žádný tok.

### Zdroje
1. S. P. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, 1970, kapitola 10 (oddíly 104 až 109).
   (čísla oddílů neověřena)
2. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012,
   tabulka 10.7. (kniha nepřečtena; stejný přibližný vzorec je v [5], s. 451)
3. T. H. G. Megson: Aircraft Structures for Engineering Students, 4. vydání. Elsevier, 2007, kapitola 18 (krut uzavřených
   vícekomorových průřezů). (číslo kapitoly neověřeno)
4. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017, ISBN 978-80-7361-111-8, strana 38 (součinitele
   alpha, beta, gamma pro krut obdélníkových průřezů; jen pro kontrolu).
5. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 450-451, tabulka 5.5: kruh, trubka, elipsa, čtverec
   (0,1406 a^4, 0,208 a^3), obdélník a b^3 [1/3 - 0,21 b/a (1 - b^4 / (12 a^4))] (stejný vzorec jako kontrola podle Roarka
   ve FEAB), uzavřený skříňový průřez (Bredt) a tenkostěnné otevřené průřezy (I_t = 1/3 sum t^3 b, W_t = sum t^3 b /
   (3 t_max)). Vše se shoduje s FEAB (kontrola 29. 11. 2026).

## beam

### Účel
Nosník o jednom poli s konstantní EI: reakce, V, M, natočení a průhyb s extrémy.

### Metoda
Macaulayovy funkce (funkce singularit) [2]: každé zatížení je člen m <x - a>^k / k! momentu M(x). Neznámé počáteční hodnoty
V0, M0, phi0, w0 v x = 0 a reakce vnitřních podpor plynou z okrajových podmínek: malá lineární soustava
řešená přesně (Roark, tabulka 8.1 [1]).
Podpory: volný konec (V = M = 0), kloub (w = M = 0), vetknutí (w = phi = 0), posuvné vetknutí (phi = V = 0) na každém konci; vnitřní kloubové podpory; poklesy podpor.
Varianta Timošenko: EI phi' = -M, w' = phi + V / (kappa G A) [3].

### Proč tato volba
Uzavřené řešení je přesné pro libovolnou kombinaci osamělých sil, momentů a lineárních spojitých zatížení; nemá chybu diskretizace.

### Vnitřní postup
- Zatížení: `force`, `moment` (skok M o +C), `distributed` (lineární od q v x do q_end v end).
- I ze vstupu, nebo z průřezu (`axis` y = silná osa).
- Smyk: G = E / (2 (1 + nu)) jako výchozí (nu 0,3); A_s = zadaná hodnota, jinak smyková plocha průřezu, jinak 5/6 A.
- Průběhy na 201 bodech a v polohách zatížení; v každém skoku V nebo M dvojice bodů (levá a pravá limita).
- Extrémy: ze sítě, zpřesněné 4 koly po 33 bodech v okolí.
- Singulární soustava (mechanismus) se odmítne (tolerance hodnosti 1e-10 největší položky).

### Kontroly
Vlastní kontrola na 1e-9 měřítka zatížení: rovnováha sil, rovnováha momentů k x = 0, w v každé podpoře rovné jejímu poklesu,
phi = 0 ve vetknutí. Varování, když je smykový člen větší než 0,1 (malá štíhlost).

### Ověření
`tests/test_analytic_beams.py`: prostý nosník, konzola, oboustranné vetknutí, vetknutí s kloubem, trojúhelníkové a osamělé zatížení proti vzorcům z příruček s 1e-12;
superpozice s 1e-11; Timošenko s 1e-12 a proti řešení diferenciální rovnice s 1e-7; mechanismus se odmítne.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (tabulka 8.1).
2. W. H. Macaulay: A note on the deflection of beams. Messenger of Mathematics 48, 129-130, 1919. (strany po 129 neověřeny)
3. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
4. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 44-45: reakce, momenty, koncová natočení a průhyby
   konzol a prostých nosníků (osamělá síla, spojité zatížení, koncový moment). FEAB se shoduje na 1e-15 (kontrola
   29. 11. 2026). Hodnota y_max = 0,0642 M l^2 / EI v x = 0,422 l pro koncový moment je v knize zaokrouhlená (přesně
   1 / (9 sqrt 3) = 0,06415 v 0,4226 l).
5. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 438-443, tabulka 5.3: stejné případy a nosník vetknutý
   s kloubem a koncovým momentem (R = 1,5 M_0 / l, w_max = M_0 l^2 / (27 EJ), phi_A = M_0 l / (4 EJ)). FEAB se shoduje.

## continuous_beam

### Účel
Spojitý nosník o více polích: momenty nad podporami, reakce, průběhy.

### Metoda
Clapeyronova rovnice tří momentů [1] s EI po polích, poklesy podpor a vetknutými konci:
natočení je spojité nad každou vnitřní podporou a vetknutý konec má nulové natočení.
Koncová natočení prostých polí od jejich zatížení pocházejí z Macaulayova řešení.
Každé pole je pak prostý nosník se dvěma momenty nad podporami (Macaulay). Převislý konec je konzola vetknutá v podpoře,
posunutá poklesem a natočením této podpory.

### Proč tato volba
Rovnice tří momentů dává pro libovolný počet polí malou třídiagonální soustavu (n + 1 neznámých momentů nad podporami, řešenou hustě); pro Eulerovy-Bernoulliho nosníky je přesná.

### Vnitřní postup
- Polohy zatížení v globálním x (0 = levý konec včetně převislého konce).
- Osamělá síla přesně nad podporou přejde do této podpory.
- Krajní podpory: kloub nebo vetknutí; převislý konec jen s kloubovou krajní podporou.
- Jen Euler-Bernoulli (bez smykové deformace).
- 101 bodů na úsek.

### Kontroly
Stejná vlastní kontrola jako u `beam` (1e-9).

### Ověření
`tests/test_analytic_beams.py::test_continuous_two_three_spans` (-qL^2/8, -qL^2/10 s 1e-12), `test_continuous_vs_macaulay` (1e-9),
`test_continuous_variable_EI` (poklesy s 1e-9, natočení ve vetknutí 1e-12).
`tests/test_analytic_calculators.py::test_calculate_continuous_beam_with_overhang_and_clamp`.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012.
2. S. P. Timoshenko: Strength of Materials, Part I, 3. vydání. Van Nostrand, 1955 (rovnice tří momentů). (kniha
   nepřečtena; výsledky potvrzuje [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 442-443, tabulka 5.3: dvě stejná pole se spojitým
   zatížením obou polí nebo jednoho pole a se silou ve středu obou polí nebo jednoho pole. Reakce, moment nad podporou
   a M_max se shodují s FEAB na všechna vytištěná místa (například R_B = 1,25 q l, M_B = -0,125 q l^2, kontrola
   29. 11. 2026). Průhyby v knize jsou o 0 až 4 % menší než maxima FEAB: pro spojité zatížení obou polí kniha uvádí
   průhyb uprostřed pole 0,00520 q l^4 / EJ = q l^4 / (192 EJ); maximum je 0,005416 q l^4 / EI v 0,4215 l od krajní podpory.

## curved_beam

### Účel
Napětí v prutu zakřiveném ve své rovině od momentu M a osové síly N (Winkler-Bach).

### Metoda
sigma(r) = N / A + M (r - r_n) / (A e r), r_n = A / integrál dA / r, e = R - r_n [1, 2].
e se počítá stabilně: Q = integrál (r - R)^2 / r dA, integrál dA / r = A / R + Q / R^2, e = R Q / (A R + Q),
takže výsledek zůstane správný i pro R / h -> nekonečno.
Průřez je celý obrys (všechny obrysy, otvory se počítají): znaménková šířka b(s) podél radiální souřadnice je součet přes
hrany orientovaných obrysů.

### Proč tato volba
- Průřez s tenkými přírubami nebo stěnami (I, U, T, L, trubka) a R / h < 20: varování. Radiální síla ohýbá příruby napříč prutu
  (Bleich), což Winkler-Bach nemá; skutečné napětí může být několikrát větší.
- Winkler-Bach je standardní výsledek pro silně zakřivené pruty; vzorec přímého prutu podhodnocuje napětí na vnitřní straně.
- Šířka ze všech obrysů opravuje chybu C1 starého kódu FEA Studia (trubka brána jako plný kruh: vnitřní vlákno +7 %, vnější vlákno -6 %).

### Vnitřní postup
- Vstup: průřez, radiální směr (`+z`, `-z`, `+y`, `-y`: osa průřezu mířící od středu křivosti)
  a buď poloměr vnitřního vlákna r_i, nebo poloměr těžiště R.
- Integrály používají šestnáctibodové Gaussovo pravidlo na pásech širokých nejvýše r / 2 (1/r se integruje na zaokrouhlení).
- Znaménka: N > 0 tah; M > 0 zvětšuje křivost.
- Výsledky: sigma_i, sigma_o, hodnoty přímého prutu a součinitele K_i, K_o.

### Kontroly
Vlastní kontrola nezávislou kvadraturou středních bodů šířky b(s) s 20 000 body: plocha 1e-5, neutrální osa 1e-5 výšky h,
výslednice sigma (N a M) 1e-4 měřítka zatížení. Varování pro R / h > 10 (stačí vzorec přímého prutu).

### Ověření
`tests/test_analytic_curved.py`: obdélník K_i = 1,52, K_o = 0,73 (+-0,005, Roark); uzavřené tvary r_n s 1e-12;
velký poloměr e = I / (A R) s 1e-7. `tests/test_analytic_calculators.py::test_curved_tube_counts_the_hole`: trubka 60 x 3, R = 100:
K_i = 1,2046, K_o = 0,8575 (+-1e-4); plný kruh 1,2885 / 0,8092.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (kapitola 9, zakřivené pruty).
2. A. P. Boresi, R. J. Schmidt: Advanced Mechanics of Materials, 6. vydání. Wiley, 2003 (zakřivené pruty). (kniha
   nepřečtena; součinitele K_i souhlasí s diagramem [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 446-447: sigma_max = k M e / J, rovnice (47), k z diagramu
   na obrázku 5.24 (průřezy I, obdélníky, kruhy a trubky v závislosti na 2c/R). Odečteno z diagramu (29. 11. 2026):
   obdélník 2c/R = 1,0: k = 1,5, 2c/R = 1,5: k = 2,3; plný kruh 2c/R = 1,0: k = 1,6. FEAB K_i: 1,523, 2,273, 1,616.
   Shoda je v přesnosti odečtu z diagramu (asi 0,05).

## beam_torsion

### Účel
Nosník nebo hřídel namáhaný současně ohybem (síly, momenty, spojitá zatížení) a krutem (krouticí momenty po délce): průběhy
M a T, ohybové napětí, smykové napětí od krutu a redukované napětí po délce, rozhodující průřez, průhyb, úhel zkroucení
a volitelný posudek k mezi kluzu.

### Metoda
- Ohyb: nosník o jednom poli podle hesla `beam` (Macaulayovy singulární funkce, podpory na koncích volný konec / kloubová /
  vetknutí / posuvné vetknutí), sigma_b(x) = |M(x)| / W_el ke zvolené ose.
- Krut: vnitřní krouticí moment T(x) = -T_A - součet krouticích momentů T_i vlevo od x (T_i kladný kolem +x). Konec, který
  brání zkroucení, přenese reakci: vlevo T_A = -součet T_i, vpravo T_B = -součet T_i; oba konce (staticky neurčité,
  konstantní G I_t): z phi(L) = 0 plyne T_A = -součet T_i (L - x_i) / L [1].
- tau_t(x) = |T(x)| / W_t, úhel zkroucení phi(x) = int T / (G I_t) dx od konce, který zkroucení drží.
- Redukované napětí v krajním vlákně: von Mises sigma_red = sqrt(sigma_b^2 + 3 tau_t^2), Tresca sqrt(sigma_b^2 + 4 tau_t^2)
  [2]; u kruhového hřídele také redukovaný moment M_red = sqrt(M^2 + 0,75 T^2) (Tresca: + T^2).

### Proč tato volba
Hřídel mezi ložisky s ozubenými koly nebo řemenicemi je nejčastější případ kombinace ohybu a krutu. Teorie nosníku
a Saint-Venantův krut jsou pro štíhlý prizmatický prut přesné; redukované napětí na povrchu kruhového průřezu skládá dvě
napětí, která působí ve stejném bodě.

### Vnitřní postup
- Napětí se počítají v bodech kalkulačky nosníku (u skoků obě limity) a v obou limitách T u každého krouticího momentu; rozhodující průřez má největší sigma_red.
- U průřezu, který není kruhový, působí největší ohybové a smykové napětí v různých bodech průřezu: jejich složení je na
  bezpečné straně a výsledek to uvádí. Smyk od V se zanedbává (štíhlý prut).
- Bez vrubových součinitelů: pro únavu hřídele s osazením, drážkou nebo perem slouží heslo `shaft` (DIN 743).

### Kontroly
Vlastní kontrola: kontroly nosníku (rovnováha reakcí); rovnováha krouticích momentů T_A + T_B + součet T_i = 0 (1e-9); při
zkroucení drženém na obou koncích phi(L) = 0 (1e-6 největšího zkroucení).

### Ověření
`tests/test_beam_torsion.py`: kruhový hřídel se silou a krouticím momentem proti ručním hodnotám M = F a b / L,
tau = 16 T / (pi d^3), sigma_red podle von Misese a Trescy; oba konce držené proti T_A = -T (L - a) / L; úhel zkroucení proti
T a / (G I_t).

### Zdroje
1. S. P. Timoshenko: Strength of Materials, Part I, 3rd edition. Van Nostrand, 1955, kapitola IX (krut, staticky neurčité
   hřídele). (číslo kapitoly neověřeno)
2. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017 (kombinace ohybu a krutu, redukované napětí
   podle HMH a podle největšího smykového napětí). (strana neověřena)

## column

### Účel
Pružná kritická síla prutu a pro ocel vzpěrná únosnost podle EN 1993-1-1. Volitelně kritické napětí podle oblasti
(Euler, Tetmajer, krátký prut) jako v českých příručkách [3, 4].

### Metoda
- Euler: F_cr = pi^2 E I / (beta L)^2 s beta = 2 (vetknutí-volný konec), 1 (kloub-kloub), pi / 4,4934 = 0,699 (vetknutí-kloub),
  0,5 (vetknutí-vetknutí), nebo zadané beta [2].
- Engesserova korekce na smyk (volitelně): F_cr / (1 + F_cr / (G A_s)) [2].
- EN 1993-1-1, 6.3.1.2 [1]: lambda_rel = sqrt(A f_y / F_cr), Phi = 0.5 (1 + alpha (lambda_rel - 0.2) + lambda_rel^2),
  chi = 1 / (Phi + sqrt(Phi^2 - lambda_rel^2)) <= 1, N_b,Rd = chi A f_y / gamma_M1. Součinitele imperfekce (tabulka 6.1):
  a0 0,13, a 0,21, b 0,34, c 0,49, d 0,76.
- Oblasti (volba `tetmajer`) [3, 4]: lambda = L_cr / i. lambda >= lambda_p: Euler, sigma_k = F_cr / A, F_k = F_cr.
  lambda_0 <= lambda < lambda_p: Tetmajer sigma_k = a - b lambda + c lambda^2, nejvýše f_y. lambda < lambda_0: krátký prut,
  sigma_k = f_y. F_k = sigma_k A, bezpečnost = F_k / N_Ed. lambda_p = pi sqrt(E / sigma_p), když je zadané sigma_p.
- Materiály z knihy, Strojnické tabulky s. 37 [3] (a, b, c v MPa; lambda_p = horní mez rozsahu platnosti; lambda_0 = "kontrola
  na prostý tlak pro lambda menší než"; výchozí f_y = dolní mez rozsahu R_e v knize):

  | klíč | řádek knihy | a | b | c | lambda_0 | lambda_p | výchozí f_y |
  |---|---|---|---|---|---|---|---|
  | steel_11373 | Ocel 11 373 | 289 | 0,82 | 0 | 60 | 100 | 200 |
  | steel_11500 | Ocel 11 500 | 335 | 0,62 | 0 | 60 | 100 | 260 |
  | steel_class17 | Ocel tř. 17 | 589 | 3,82 | 0 | 22 | 86 | 380 |
  | grey_cast_iron | Litina | 776 | 12 | 0,053 | 0 | 80 | - |
  | softwood | Dřevo jehličnaté, rovnoběžně s vlákny | 29,3 | 0,194 | 0 | 0 | 100 | - |
  | hardwood | Dřevo bukové a dubové, rovnoběžně s vlákny | 37,5 | 0,275 | 0 | 0 | 100 | - |

- Jiné materiály: `tetmajer = "custom"` s tet_a, tet_b, tet_c, lambda_0 a lambda_p nebo sigma_p.

### Proč tato volba
Euler se vzpěrnými délkami je učebnicový výsledek; křivky chi jsou návrhové pravidlo pro ocelové pruty. Pod mezí úměrnosti
je Eulerova síla příliš velká; příručky [3, 4] tam používají Tetmajerovu přímku. Je to krátké empirické pravidlo pro strojní
součásti a pro jiné materiály než ocel, pro které křivka EN neplatí.

### Vnitřní postup
- S průřezem a bez zadané osy se bere slabší osa.
- Křivky chi platí jen pro ocelové pruty; výsledek to uvádí ve `validity`.
- 4.493409457909064 je první kořen rovnice tan x = x.
- Bez vzpěrné křivky je N_Ed <= F_cr jen informativní řádek (`counts` false): F_cr není návrhová únosnost.
- Volba oblastí jen přidá výsledky (regime, sigma_k, F_k, lambda_p, lambda_0, jump_lambda_p, jump_lambda_0, safety) a informativní
  řádek N_Ed <= F_k. Výsledky Euler a EN 1993-1-1 zůstanou stejné bit po bitu. V eulerovské oblasti je F_k = F_cr
  (s Engesserovou korekcí, když je zapnutá).
- Strojnické tabulky s. 50 tabulku opakují s "776 - 12 lambda - 0,053 lambda^2" pro litinu, ocelí "11 423" místo 11 373
  a "legovaná ocel 22 až 86". FEAB používá s. 37: znaménko + dává sigma_k(80) = 155,2 MPa = Euler s E = 100,6 GPa; znaménko -
  dává záporné napětí.

### Kontroly
Vlastní kontrola: F_cr,Euler L_cr^2 / (pi^2 E I) - 1 = 0 (1e-12); chi splňuje chi^2 lambda^2 - 2 Phi chi + 1 = 0 (1e-12).
Varování, když sigma_cr > f_y: prut zplastizuje dřív, než pružně vybočí.
Oblasti: jump_lambda_p = sigma_Tetmajer(lambda_p) / sigma_Euler(lambda_p) - 1 a jump_lambda_0 = sigma_Tetmajer(lambda_0) / f_y - 1;
nad 2 % varování. Odmítnutí: chybí plocha, chybí vlastní součinitele, zadáno obojí nebo nic z lambda_p a sigma_p, lambda_0 >= lambda_p,
přímka není kladná a klesající na [lambda_0, lambda_p], lambda_0 > 0 bez f_y, vlastní pole u materiálu z knihy.

### Ověření
`tests/test_analytic_beams.py::test_euler` (1e-14, beta pro vetknutí-kloub 0,6992 +- 1e-4).
`tests/test_analytic_calculators.py::test_calculate_curved_beam_and_column` (osa z u HEB 200, 0 < chi < 1, využití řádku).
`tests/test_analytic_calculators.py::test_column_tetmajer_regimes`: tyč d 40, ocel 11 373, lambda 80 / 50 / 120 dává
tetmajer 223,4 MPa / krátký prut 235 MPa / Euler 143,93 MPa (1e-12); výsledky Euler a EN jsou bit po bitu stejné jako bez volby;
litina při lambda 40 = 380,8 MPa; odmítnutí. Knihy k této tabulce řešený příklad nemají.
Spojitost v lambda_p (součinitele z knihy): 11 373 s E = 210 GPa -0,13 %; 11 500 +31,7 % (přímka odpovídá E = 277 GPa);
tř. 17 -7,1 %; litina s E = 100 GPa +0,64 %; měkké a tvrdé dřevo s E = 10 GPa +0,31 % a +1,3 %.
V lambda_0 proti výchozímu f_y: 11 373 +19,9 %, 11 500 +14,5 %, tř. 17 +32,9 % (přímka je tam nad rozsahem meze kluzu;
rozhoduje f_y).

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1: Obecná pravidla a pravidla pro pozemní stavby, článek 6.3.1 a tabulka 6.1.
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (oddíl 2.17).
3. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 36 (Eulerova tabulka: l_0 = 2 l, l, l / sqrt 2, l / 2;
   platnost sigma_kr < sigma_u), s. 37 (rovnice Tetmajera-Jasinského pro nepružný vzpěr: tabulka součinitelů výše) a s. 50
   (mezní štíhlost lambda_m, tatáž tabulka znovu).
4. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 455, rovnice (56) až (59) a obrázek 5.29 (l_red = 2 l, l,
   0,7 l, 0,5 l; Tetmajer sigma_kr = a - b lambda pro lambda < lambda_m).
   Kontrola s knihami (29. 11. 2026): beta = 2, 1 a 0,5 se shodují přesně. Pro vetknutí s kloubem knihy používají přibližnou
   hodnotu 0,7 [4] nebo 1 / sqrt 2 [3] (F_kr = 2 pi^2 E I / l^2). FEAB používá přesnou hodnotu 0,6992; jeho F_cr je o 2,3 %
   větší než 2 pi^2 E I / l^2. Knihy omezují Eulerův vzorec na sigma_cr pod mezí úměrnosti sigma_u a pod lambda_m používají
   Tetmajerův vzorec. FEAB má oblasti jako volbu (`tetmajer`). Tabulka 5.7 z [4] (tištěné s. 456 až 457) v dostupném skenu
   není; součinitele jsou z [3].

## ring

### Účel
Uzavřený tenký prstenec stlačený dvěma protilehlými silami F: změny průměru a ohybové momenty.

### Metoda
Castigliano na čtvrtině; moment v místě síly plyne z nulového natočení na ose symetrie (Roark, tabulka 9.2, případ 1 [1]).
Jen ohyb: M_load = -F R / pi, M_side = F R (1/2 - 1/pi), dD_load = -(pi/4 - 2/pi) F R^3 / EI, dD_perp = (2/pi - 1/2) F R^3 / EI.
Volby přidají energii osové síly a smyku.

### Proč tato volba
Staticky neurčitý prstenec má uzavřené řešení; energetická metoda přidá členy osové síly a smyku bez nových vzorců.

### Vnitřní postup
- F > 0 prstenec stlačuje; M > 0 zvětšuje křivost; dD < 0 znamená kratší průměr.
- Gaussovo-Legendreovo pravidlo s 64 body na čtvrtině; celý prstenec jsou čtyři čtvrtiny.
- N v úhlu 90 stupňů od sil je -F/2.

### Kontroly
Vlastní kontrola: bez členů osové síly a smyku dD_load a M_load proti uzavřeným tvarům (1e-10);
M_side - M_load - F R / 2 = 0 (1e-12).

### Ověření
`tests/test_analytic_curved.py::test_ring_pinch`: Roarkovy součinitele 0,1488 / 0,1366 s 2e-4, uzavřené tvary s 1e-12;
`test_ring_vs_arc`: prstenec = dva oblouky s 1e-12.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (tabulka 9.2).
2. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 448, tabulka 5.4: M_A = -0,3183 F r a M_B = +0,1817 F r
   (hodnoty FEAB -1/pi a 1/2 - 1/pi), radiální posuvy -0,0745 a +0,0685 F r^3 / EJ. FEAB dává -0,0744 a +0,0683 (polovina
   dD). Obecný vzorec téže tabulky pro n stejných sil dává s n = 2 přesně hodnoty FEAB, obě čísla tabulky jsou tedy
   zaokrouhlená (kontrola 29. 11. 2026).

## natural_frequency

### Účel
Rychlé vlastní frekvence jednoduchých prvků, například pro kontrolu požadavku na tuhost od nosné rakety dřív, než existuje
model MKP. Uživatel zadá požadovanou minimální frekvenci jako číslo; program žádná data nosičů nemá.

### Metoda
- Nosník v ohybu (Euler-Bernoulli): w = A cos(lambda xi) + B sin(lambda xi) + C e^(-lambda xi) + D e^(-lambda (1 - xi)),
  xi = x / L. Determinant okrajové matice 4 x 4 je ve vlastních číslech nulový; f_i = lambda_i^2 / (2 pi L^2) sqrt(E I / m) [1].
  Konce: volný, kloub, vetknutí, posuvné vetknutí. Na pravém konci může být hmota M (EI w''' = -M omega^2 w) a moment
  setrvačnosti J (EI w'' = J omega^2 w').
- Prut v podélném kmitání: u = A cos(beta xi) + B sin(beta xi), f_i = beta_i / (2 pi L) sqrt(E A / m); hmota na konci
  EA u'(L) = M omega^2 u(L) [1].
- Kruhová deska: J_n(l) I_n+1(l) + I_n(l) J_n+1(l) = 0 (vetknutí) a J_n+1/J_n + I_n+1/I_n = 2 l / (1 - nu) (prosté uložení);
  f = l^2 / (2 pi a^2) sqrt(D / (rho t)) [2].
- Obdélníková deska, prosté uložení: f_mn = pi / 2 ((m/a)^2 + (n/b)^2) sqrt(D / (rho t)) [1].
- Hmota na pružině: f = sqrt(k / m) / (2 pi). Dunkerley: 1 / f^2 = součet 1 / f_i^2 [1].
- Efektivní hmota pro posuv základny: (int m w dx + M w(L))^2 / zobecněná hmota. Desky: jen osově symetrické tvary;
  obdélníková deska 64 / (m^2 n^2 pi^4) celkové hmoty pro lichá m, n.
- Požadavek: řádek f_required <= f1, MS = f1 / f_required - 1.

### Proč tato volba
Přesné řešení rovnic nosníku a desky je levné. Jeden determinant pokryje všechna uložení i hmotu na konci. Efektivní hmoty
říkají, kolik hmoty tvar kmitu pohne; to požadavek nosiče používá.

### Vnitřní postup
- Kořeny nosníku: hledání kořenů determinantu začíná na lambda = 0,05, nebo pod polovinou Rayleighova odhadu
  lambda^4 = 3 / (r + 0,2357) pro těžkou koncovou hmotu r. Kruhová deska: rodiny n = 0, 1, 2 ... se přidávají, dokud
  nejnižší kořen další rodiny není nad posledním vypsaným tvarem, takže vypsané tvary jsou nejnižší.
- Hledání kořenů krokuje lambda po 0,01 a každou změnu znaménka zpřesní Brentovou metodou (relativní tolerance 1e-14).
- Báze s e^(-lambda xi) a e^(-lambda (1 - xi)) zůstává omezená, vyšší tvary tedy neztrácejí přesnost.
- Tvary tuhého tělesa (frekvence 0) se neuvádějí; výsledek dá varování.
- Tvary kruhové desky s n >= 1 uzlovými průměry jsou dvojnásobné; seznam uvádí každý jednou.
- Varování: L / i < 20 (smyk a rotační setrvačnost nejsou zahrnuty), t / rozpětí > 0,1 u desek (tlustá deska).

### Kontroly
Vlastní kontrola: poměr singulárních čísel okrajové matice v kořenech <= 1e-8; hmotová ortogonalita tvarů nosníku
(včetně hmoty a momentu setrvačnosti na konci) <= 1e-5; lambda_1 proti tabulce Blevinse (1e-8); s hmotou na konci konzoly
Dunkerley <= f1 <= Rayleigh; prut s hmotou na konci beta tan beta = m L / M; kruhová deska: vetknutí lambda^2 = 10,2158,
prosté uložení přímo moment na okraji M_r(a) = 0 (1e-9), efektivní hmoty nepřekročí celkovou hmotu; obdélníková deska:
efektivní hmoty všech tvarů dávají celkovou hmotu; Dunkerley f_D <= min f_i.

### Ověření
`tests/test_analytic_frequencies.py`: lambda_1..3 osmi uložení proti tabulce 8-1 Blevinse (1e-8); efektivní hmoty konzoly
0,6131 a 0,1883 z m L (2e-4); hmota na konci M = m L: lambda_1 = 1,24792 (2e-5); prut s hmotou na konci beta = 0,86033;
kruhová deska, vetknutí lambda^2 = 10,2158, 21,260, 34,877, 39,771, prosté uložení (nu = 0,3) 4,935, 13,898 (2e-3);
150 osově symetrických tvarů nese 0,995 hmoty; konzola IPE 200, L = 4 m proti FEAB `frame_modal`: 4,0439 Hz proti
4,0442 Hz (-7e-5, model MKP má rotační setrvačnost).

### Zdroje
1. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979 (dotisk Krieger 2001),
   tabulka 8-1 (nosníky), tabulky 8-8 a 8-16 (hmota na konci), tabulka 11-4 (obdélníkové desky). (čísla tabulek neověřena)
2. A. W. Leissa: Vibration of Plates, NASA SP-160. NASA, 1969, kapitola 2 (kruhové desky, rov. 2.8, 2.15, tabulka 2.1).
   (čísla rovnic a tabulek neověřena)
3. S. Dunkerley: On the whirling and vibration of shafts. Philosophical Transactions of the Royal Society A, sv. 185, 1894.
   (článek nepřečten; vzorec potvrzuje [4])
4. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 190, rovnice (135) (omega^2 = k / m) a s. 623 (Dunkerley
   1 / n_kr^2 = sum 1 / n_kr,i^2 pro hřídel s několika kotouči). Kontrola 29. 11. 2026.

## damping

### Účel
Převod hodnoty tlumení mezi poměrným útlumem zeta, ztrátovým součinitelem eta, zesílením Q, šířkou pásma
polovičního výkonu a logaritmickým dekrementem; Rayleighovy součinitele alfa, beta ze dvou bodů (frekvence, zeta) (pro
nastavení tlumení odezvových analýz).

### Metoda
zeta = eta / 2 = 1 / (2 Q) = (f2 - f1) / (2 f_n) (malé tlumení), delta = 2 pi zeta / sqrt(1 - zeta^2); Rayleigh
zeta(w) = alfa / (2 w) + beta w / 2, řešeno pro alfa, beta body (w1, zeta1), (w2, zeta2).

### Proč tato volba
Odezvové analýzy berou zeta, eta nebo Rayleigha; zkušební protokoly udávají Q nebo šířku pásma.

### Vnitřní postup
`feab/analytic/damping.py`, `DampingCalc`: právě jedna vstupní hodnota, nebo dvojice pro Rayleigha.

### Kontroly
Kontroly: logaritmický dekrement zpět na zeta, oba body Rayleigha na 1e-12; dvě vstupní hodnoty nebo zeta >= 1:
chyba.

### Ověření
`tests/test_analytic_damping.py::test_damping_conversions_and_rayleigh`: všech pět vstupů zeta = 0,02 dá Q = 25.

### Zdroje
1. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998.
