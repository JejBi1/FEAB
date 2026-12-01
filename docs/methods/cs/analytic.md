# Analytické kalkulátory

Jedno heslo pro každý druh kalkulátoru v `feab.analytic.registry` (příkazy relace `calculator_kinds` a `calculate`)
a navíc hesla `profile_data`, `shear_areas` a `fastener_data`. Kalkulátory neřeší žádnou maticovou soustavu; každý běží v milisekundách.

Každý výsledek je objekt JSON s `results`, `units`, `method` (vzorce a předpoklady), `validity`, `warnings`,
`checks` (účinek proti mezi) a `self_check` (položky s `ok`). Výsledek `ok` je pravdivý, jen když projde každá
položka vlastní kontroly. Řádek posudku nese `key`, `title`, `demand`, `limit`, `utilization` a `counts`
(false = jen informativní); žádná logika programu nerozhoduje podle textu řádku.

Znaménková konvence přímých nosníků: x doprava, zatížení kladné dolů, průhyb w kladný dolů,
M kladný pro tah dole, reakce kladné nahoru. Jednotky mm, N, MPa, N mm.

Rozhodnutí vlastníka: svar je jen čára s účinnou tloušťkou a (žádná tělesa svarů v síti).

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

## arc

### Účel
Posuvy konce a moment ve vetknutí kruhové obloukové konzoly od zatížení na konci.

### Metoda
Castigliano [1]: u_i = suma_j C_ij P_j s C_ij = integrál (m_i m_j / EI + n_i n_j / EA + v_i v_j / (G A_s)) ds,
P = (F_r, F_t, M); m, n, v jsou vnitřní síly od jednotkových zatížení konce.

### Proč tato volba
Energetická metoda dává celou poddajnost 3 x 3 oblouku s volitelnými členy osové síly a smyku v uzavřeném tvaru.

### Vnitřní postup
- Oblouk o poloměru R a úhlu theta je vetknutý v úhlu 0 (bod (R, 0)) a běží proti směru hodinových ručiček.
  F_r míří radiálně ven, F_t ve směru rostoucího úhlu, M proti směru hodinových ručiček.
- Integrály používají Gaussovo-Legendreovo pravidlo s 64 body; pro hladký goniometrický integrand je chyba na úrovni zaokrouhlení.
- Předpoklad tenkého prutu: R mnohem větší než výška průřezu.
- Smyková plocha je jako výchozí smyková plocha průřezu nebo 5/6 A.

### Kontroly
Vlastní kontrola: symetrie poddajnosti (Maxwell), max |C - C^T| / max |C| <= 1e-12.

### Ověření
`tests/test_analytic_curved.py::test_arc_quarter_and_half`: uzavřené tvary čtvrtkruhu a půlkruhu s 1e-12;
`test_arc_axial_shear_and_straight_limit`: limita přímého prutu F L^3 / (3 EI) s 1e-4.
`tests/test_frame_cases.py::test_f4_quarter_arc_against_castigliano`: prutový prvek souhlasí s 2e-4.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (kapitola 9).
2. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (energetické věty).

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

## bolt_joint

### Účel
Jeden centrický šroubový spoj podle VDI 2230 část 1: poddajnosti, součinitel zatížení, montážní předpětí a utahovací moment, sedání,
teplotní změna předpětí, zbytková svěrná síla, prokluz, provozní napětí, únava, tlak pod hlavou a stržení závitu.
Volitelně únosnosti šroubu podle EN 1993-1-8:2005.

### Metoda
VDI 2230 část 1:2015 [1], centrické sevření a zatížení:
- Poddajnost šroubu delta_S = součet částí: hlava l_SK / (E A_N) s l_SK = 0,5 d (šestihran) nebo 0,4 d (válcová hlava s vnitřním šestihranem),
  části dříku L / (E A), volný závit l / (E A_d3), zašroubovaný závit 0,5 d / (E A_d3), matice 0,4 d / (E_M A_N) nebo závit v díře 0,33 d / (E_M A_N).
- Sevřené díly: deformační kužel s tan(phi) podle směrnice:
  průchozí šroub (DSV) 0,362 + 0,032 ln(beta_L / 2) + 0,153 ln y, šroub zašroubovaný do závitu (ESV) 0,348 + 0,013 ln beta_L + 0,193 ln y,
  beta_L = l_K / d_W, y = D_A / d_W se skutečným vnějším průměrem D_A základního tělesa.
- Dva kužely vycházejí z obou dosedacích ploch (každý se svým dosedacím průměrem a stejným úhlem) a setkají se; kde kužel
  dosáhne D_A, pokračuje jako pouzdro. delta_P se integruje přesně vrstvu po vrstvě s E každé vrstvy.
- Součinitel zatížení Phi_K = delta_P / (delta_S + delta_P); spoj se závitem v díře Phi_K = (delta_P + delta_M) / (delta_S + delta_P).
  Phi_n = n Phi_K; F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A.
- Montážní předpětí F_M,zul = A_0 nu R_p0.2 / sqrt(1 + 3 [3/2 d_2/d_0 (P / (pi d_2) + 1,155 mu_G)]^2);
  moment M_A = F_M (0,16 P + 0,58 d_2 mu_G + mu_K D_Km / 2), D_Km = (d_W + d_h) / 2.
- Sedání F_Z = f_Z / (delta_S + delta_P). Teplotní změna předpětí pro každý teplotní stav:
  dF_Vth = (alpha_S dT_S l_K - suma alpha_i t_i dT_P) / (delta_S + delta_P), kladná = ztráta.
- Zbytková svěrná síla F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth (největší ztráta); F_S,max = F_M,max + F_SA + největší nárůst.
- Provozní napětí sigma_red = sqrt(sigma_z^2 + 3 (k_tau tau)^2), k_tau = 0,5.
- Mez únavy sigma_ASV = 0,85 (150 / d + 45) (závit válcovaný před tepelným zpracováním); válcovaný po tepelném zpracování
  (2 - F_Sm / F_0.2min) sigma_ASV.
- Stržení závitu podle Alexandera [2]: smykové plochy A_SGM, A_SGS, poměr pevností R_S, součinitele C1 (rozšíření matice), C2, C3 (ohyb závitu);
  m_ges,min = m_eff,min + m_zu s přirážkou m_zu = 2 P (VDI 2230-1:2015, 5.5.5, rovnice (213) [1]; vydání 2015 změnilo
  1,2 P na 2 P [10]), aby se šroub přetrhl dřív, než se strhne závit. Síla přetržení šroubu pro m_eff,min je
  F_mS = R_m,max A_s s R_m,max = 1,2 R_m,min pevnostní třídy [10]; smykové pevnosti a R_S používají R_m,min.
  Síly stržení F_mGM, F_mGS používají účinnou délku v záběru m_eff = m - 2 P ze zadané délky m.
- Výjimka pro normalizovanou matici: ISO 898-2 [13] navrhuje normální matici (typ 1, ISO 4032) nebo vysokou matici
  (typ 2, ISO 4033) pro šrouby do určité pevnostní třídy. Matice třídy 5, 6, 8, 10, 12 patří ke šroubům do tříd 5.8, 6.8,
  8.8, 10.9, 12.9 (5.2.1, článek 6, tabulka 2). Matice vyšší třídy může nahradit matici nižší třídy. ISO/TR 16224 [14] uvádí
  kritéria návrhu, aby se při statickém přetížení tahem závit nestrhl. Proto jsou řádky stržení závitu a délky zašroubování
  informativní (nepočítají se), když platí všechny tyto podmínky: ocelový šroub ISO 898-1, normální nebo vysoká matice,
  hrubý závit M5 ... M39, třída matice ne nižší než třída šroubu a není zadáno `m_engaged` ani `Rm_M`.
  Jinak se řádky počítají. Nízké matice (typ 0, třídy 04, 05) nejsou navrženy proti stržení závitu (5.2.2), proto se
  u nich řádky počítají také.
- Volba EN 1993-1-8 [3], tabulka 3.4: střih alpha_v f_ub A / gamma_M2 (alpha_v 0,6 pro 4.6, 5.6, 8.8 nebo dřík, jinak 0,5),
  tah k2 f_ub A_s / gamma_M2 (k2 0,9, zápustná hlava 0,63), kombinace F_v / F_v,Rd + F_t / (1,4 F_t,Rd) <= 1,
  protlačení 0,6 pi d_m t_p f_u / gamma_M2, otlačení k1 alpha_b f_u d t / gamma_M2; prokluz 3.9 s F_p,C = 0,7 f_ub A_s; gamma_M2 = gamma_M3 = 1,25.

#### Součinitel zavedení síly n
- Co je n. Provozní síla F_A nevstupuje do sevřených dílů u hlavy a u matice. Vstupuje v bodě uvnitř sevřených dílů.
  n udává, kde tento bod je, jako podíl délky sevření l_K. n = 1: síla vstupuje přímo pod hlavou a pod maticí.
  n = 0: síla vstupuje v dělicí rovině (ve spáře). Výška zavedení síly je n l_K.
- Co n dělá. n násobí součinitel zatížení: Phi_n = n Phi_K. Šroub dostane přídavnou sílu F_SA = Phi_n F_A.
  Sevřené díly ztratí sílu F_PA = (1 - Phi_n) F_A.
- Velké n dává větší F_SA a větší amplitudu napětí ve šroubu (únava, provozní napětí).
  Malé n dává větší F_PA, takže zbytková svěrná síla proti otevření spáry a prokluzu je menší.
  Proto žádná jedna hodnota n není konzervativní pro všechny kontroly. Nepoužívejte odhad n = 0,5. Zadejte n, nebo n vezměte z tabulky 2.
- Typy spojů podle obrázku 22 VDI 2230 (jen slovní popis podle mechCalc [7]; obrázek z normy nebyl k dispozici). Základní těleso je ta část sevřeného
  bloku, kterou stlačuje předpětí. Připojovací tělesa jsou díly, které zavádějí provozní sílu do základního tělesa.
  - SV1: horní připojovací těleso je na horní ploše, dolní připojovací těleso je na dolní ploše.
  - SV2: horní připojovací těleso je o kus pod horní plochou, dolní je na dolní ploše.
  - SV3: zrcadlový obraz SV2: horní je pod horní plochou, dolní je nad dolní plochou.
  - SV4: dolní hrana horního připojovacího tělesa je v polovině výšky desky, dolní je na dolní ploše.
  - SV5: horní poloha jako u SV4, dolní připojovací těleso o kus nad dolní plochou.
  - SV6: obě připojovací tělesa jsou u dělicí roviny, jedno těsně nad ní a jedno těsně pod ní.
- Veličiny tabulky (vše v mm):
  - h: výška mezi hlavou a maticí. Obvykle h = l_K. Šroub zašroubovaný do závitu (ESV): h je jen výška horní desky.
    U zapuštěného závitu začíná h na začátku závitu. Distanční pouzdro pod hlavou nebo maticí do h nepatří.
  - l_A: vzdálenost od základního tělesa k bodu zavedení síly v připojovacím tělese. Centrické zatížení: l_A = 0.
  - a_k: vzdálenost od okraje plochy předpětí k bodu zavedení síly na základním tělese.
  - Spoj se závitem v díře může být jen SV1, SV2 nebo SV4 (díl se závitem je dolní deska). Program pro něj SV3, SV5, SV6 odmítne.
- Tabulka 2 VDI 2230 část 1:2015, strana 62 [6]: n podle poměrů l_A/h a a_k/h. Skupina čtyř sloupců začíná **l_A/h = ...**; ve skupině jsou sloupce a_k/h = 0; 0,1; 0,3; >= 0,5.
  Hodnoty jsou z nápovědy FVA Workbench 9.2 [6], která tabulku cituje. S tištěnou normou nebyly porovnány.

| SV \ a_k/h | **l_A/h = 0**: 0 | 0,1 | 0,3 | >= 0,5 | **l_A/h = 0,1**: 0 | 0,1 | 0,3 | >= 0,5 | **l_A/h = 0,2**: 0 | 0,1 | 0,3 | >= 0,5 | **l_A/h = >= 0,3**: 0 | 0,1 | 0,3 | >= 0,5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SV1 | 0,70 | 0,55 | 0,30 | 0,13 | 0,52 | 0,41 | 0,22 | 0,10 | 0,34 | 0,28 | 0,16 | 0,07 | 0,16 | 0,14 | 0,12 | 0,04 |
| SV2 | 0,57 | 0,46 | 0,30 | 0,13 | 0,44 | 0,36 | 0,21 | 0,10 | 0,30 | 0,25 | 0,16 | 0,07 | 0,16 | 0,14 | 0,12 | 0,04 |
| SV3 | 0,44 | 0,37 | 0,26 | 0,12 | 0,35 | 0,30 | 0,20 | 0,09 | 0,26 | 0,23 | 0,15 | 0,07 | 0,16 | 0,14 | 0,12 | 0,04 |
| SV4 | 0,42 | 0,34 | 0,25 | 0,12 | 0,33 | 0,27 | 0,16 | 0,08 | 0,23 | 0,19 | 0,12 | 0,06 | 0,14 | 0,13 | 0,12 | 0,03 |
| SV5 | 0,30 | 0,25 | 0,22 | 0,10 | 0,24 | 0,21 | 0,15 | 0,07 | 0,19 | 0,17 | 0,12 | 0,06 | 0,14 | 0,13 | 0,10 | 0,03 |
| SV6 | 0,15 | 0,14 | 0,14 | 0,07 | 0,13 | 0,12 | 0,10 | 0,06 | 0,11 | 0,11 | 0,11 | 0,06 | 0,10 | 0,10 | 0,08 | 0,03 |

- Jak tabulku číst. Spočítejte poměry x = l_A/h a y = a_k/h. Najděte řádek typu spoje. Interpolujte lineárně v x a v y
  (bilineární interpolace v buňce mřížky). Poměr nad posledním sloupcem („>= 0,3“, „>= 0,5“) bere poslední sloupec;
  program neextrapoluje a dá varování. Záporné l_A nebo a_k nebo h <= 0 program odmítne.
- Vzorové čtení (příklad kadkraft [9], SV4, l_A = 0, a_k = 3,89 mm, h = l_K = 42 mm): x = 0, y = 3,89 / 42 = 0,0926.
  Mezi a_k/h = 0 (0,42) a 0,1 (0,34): n = 0,42 - 0,926 x 0,08 = 0,346. Výpis uvádí n = 0,35 a výšku zavedení síly
  14,53 mm = 0,3459 x 42 mm.
- Klasická metoda (`load_introduction = "classic"`): n = 1. Síla působí u hlavy a u matice, jako v českých příručkách
  [11, 12] (F0 = F (psi + c1 / (c1 + c2))). Šroub pak dostane největší přídavnou sílu; zbytková svěrná síla je největší.
  Použijte ji pro srovnání s těmito příručkami, ne jako konzervativní hodnotu pro svěrnou sílu.
- Varování: n <= 0,2 (spoj se může otevřít; zjednodušená metoda VDI 2230 může být mimo své meze, 5.2.2.2);
  vrstvy s různým E při použití tabulky (tabulka je pro homogenní blok); ohybový moment M_b (n a Phi_n platí jen pro
  centrické sevření a zatížení).

### Proč tato volba
- VDI 2230 je zavedená metoda pro vysoce namáhané šroubové spoje; dává řetězec předpětí (montáž, sedání,
  teplota, provozní zatížení), který samotná norma únosnosti nedává.
- EN 1993-1-8 dává návrhové únosnosti ocelových konstrukcí; oba pohledy jsou v jednom výsledku a řádky je drží odděleně.
- Přesná integrace kužele po vrstvách pokryje díly z více materiálů a různé dosedací průměry.
  Starý kód FEA Studia používal průměr 1/E a iteraci kužele zastavil po 3 krocích (revize portu C2, C3).

### Vnitřní postup
- Vstup je prostý popis spoje: sevřené vrstvy (tloušťka, E, alpha) od hlavy, d_W, d_h, D_A, části dříku. Žádné polohy z CAD.
- Výchozí hodnoty z tabulek (viz `fastener_data`): stoupání ISO 261, d_W hlavy / matice, d_h ISO 273 střední.
- D_A nezadáno: y = D_A,Gr / d_W se řeší jako samosouhlasný pevný bod (široká deska). To není pravidlo VDI; výsledek to uvádí ve `validity`.
- `d_W_nut` None u spoje se závitem v díře: kužel ESV jde do dílu se závitem (w = 2); zadaná hodnota udělá z čela dosedací plochu jako v příloze B1 VDI.
- Tabulka sedání (um): drsnost < 10, 10-40, 40-160 dává závit 3, 3, 3; dosedací plocha 2,5, 3, 4; spára 1,5, 2, 3.
- Součinitel zavedení síly n: zadejte právě jedno z `n` (0 ... 1), `load_introduction_table` (typ spoje SV1 ... SV6, h,
  l_A >= 0, a_k >= 0 v mm) nebo `load_introduction = "classic"` (n = 1). Bez nich program vstup odmítne (žádná výchozí hodnota).
  Výsledek uvádí `n`, `n_origin` (zadáno, tabulka s typem, h, l_A/h, a_k/h, oříznutím a čtyřmi rohovými hodnotami,
  nebo klasická metoda s citací), `load_introduction_height` = n l_K a `Phi_n`.
- Délka zašroubování: R_m,max = 1,2 R_m,min třídy šroubu, nebo zadané `Rm_max` (ne pod R_m,min).
  ISO 898-1 uvádí jen R_m,min; součinitel 1,2 je konvence VDI 2230, jak ji počítá HEXAGON [4, 10].
  Výsledek uvádí `Rm_max` a `Rm_max_source`. Vlastní materiál šroubu dostane varování (zadejte `Rm_max`).
- Přirážka délky m_zu = 2 P: výsledek uvádí `m_zu`, `m_zu_source`, `m_eff` (= m - 2 P), `m_eff_min` a `m_ges_min`.
  S touto přirážkou a s R_m,max může normalizovaná matice ISO 4032 nevyhovět v řádku délky zašroubování (M10 8.8, m = 8,4 mm:
  m_ges,min = 8,63 mm). S maticí odpovídající třídy je tento řádek informativní (výjimka pro normalizovanou matici, viz Metoda).
- Vstupy matice: `nut_class` (04, 05, 5, 6, 8, 10, 12; None = třída odpovídající třídě šroubu: 8 pro 8.8, 10 pro 10.9,
  12 pro 12.9) a `nut_style` (regular, high, thin). Třídy 04 a 05 musí mít `nut_style = "thin"` a nízká matice musí mít
  třídu 04 nebo 05. Nízká matice potřebuje `m_engaged` (výšky ISO 4035 nejsou v tabulce).
  Vysoká matice při posouzení použije výšku ISO 4032 (na straně bezpečnosti; varování).
- Výchozí Rm závitu matice: R_m,min šroubu pro třídu matice ne nižší než třída šroubu (jako dříve);
  100 x třída matice pro nižší třídu; 100 x druhá číslice pro nízkou matici (přibližné hodnoty).
  Třída matice nižší než třída šroubu dá varování.
- Výsledek `stripping` uvádí `exempt` a `nut` (`class`, `style`, `Rm_M`, `Rm_M_source`, `exempt`, `reason`, `source`).
  Informativní řádek má důvod a zdroj v `note`. `reason` posuzované matice uvádí nesplněné podmínky.
- p_G nezadáno: bez řádku tlaku pod hlavou, s varováním.
- Více teplotních stavů: největší ztráta snižuje zbytkovou svěrnou sílu, největší nárůst zvyšuje F_S,max. E nezávisí na teplotě.
- Řádky: montážní předpětí (počítá se jen pro zadané předpětí), svěrná síla, provozní napětí, prokluz (s F_Q), únava (s rozkmitem zatížení;
  počítá se jen pro ocelové třídy ISO 898-1), tlak pod hlavou, ohyb (informativní: excentrické zatížení není implementováno),
  stržení závitu a délka zašroubování.
- Stržení závitu u závitu v díře potřebuje `m_engaged` a `Rm_M`; jinak se neposuzuje (varování). tau_B / Rm šroubu je přibližná tabulková hodnota.
- Třídy šroubů mimo tabulku 3.1 EN 1993-1-8 (9.8, 12.9, vlastní materiál) udělají řádky EN informativními s f_ub = Rm.
- Jednotky: utahovací moment je v N mm (`M_A`) a také v N m (`M_A_Nm`).

### Kontroly
Vlastní kontrola: F_SA + F_PA = F_A (1e-9); D_A,Gr = d_W + w l_K tan(phi) (1e-9); pevný bod y d_W = D_A,Gr (1e-9, bez D_A);
pro jeden materiál a stejné dosedací průměry se delta_P po vrstvách rovná uzavřenému vzorci směrnice (1e-12);
pro zadaný moment se M_A(F_M,max) rovná zadanému momentu (1e-12).

### Ověření
- `tests/test_analytic_bolts.py::test_vdi_2230_annex_b1`: příloha B1 VDI 2230-1:2015 (píst na pístnici, ISO 4762 M12 x 60, 10.9, závit v díře)
  jak ji spočítal HEXAGON SR1+ V19.8 [4]: všechny části poddajnosti, delta_S, delta_P, Phi_K, F_Z, F_M,zul, M_A, F_SA, F_PA, F_KR,min,
  F_S,max, sigma_red, S_F, sigma_AS, S_D, p_B, D_A,Gr, phi souhlasí na tištěné číslice.
  n = 0,35 je zadáno přímo, jako na snímku HEXAGON. Tabulka 2 s daty B1 (SV4, l_A = 0, a_k = 3,89, h = 42) dává
  0,3459, což se zaokrouhlí na 0,35.
- `test_vdi_2230_annex_b1_engagement_length`: R_m,max = 1248 MPa (1,2 x 1040) a R_S = 0,988 souhlasí se snímkem HEXAGON [4].
  Snímek uvádí „m tr = h M - 2,0 P“ = 14,5 mm (m_geo = 18 mm), „m eff min Rmmax VDI 2230“ = 9,5 mm a poměr
  m tr / m min = 1,52. Hodnota 9,5 mm je tedy m_eff,min (bez přirážky) a 14,5 mm je dostupná účinná délka.
  Program dává m_eff = 18 - 2 x 1,75 = 14,5 mm, což souhlasí (test to kontroluje).
  Program dává m_eff,min = 7,71 mm s R_m,max (6,43 mm s R_m,min); HEXAGON uvádí 9,5 mm. Tedy m_ges,min = 7,71 + 3,5 = 11,21 mm;
  HEXAGON m_ges,min neuvádí (z jeho hodnot plyne 9,5 + 3,5 = 13,0 mm). Poměr je 1,88, ne 1,52.
  Rozdíl v m_eff,min zůstává. Možné příčiny: program používá jmenovité rozměry závitu bez tolerancí ISO 965
  (Ruoss [10]: s tolerancemi R_S > 1) a Alexanderovy polynomy C2 / C3 nejsou ověřeny proti textu směrnice.
  Test kontroluje 7,71 mm jako regresní hodnotu, ne 9,5 mm, a m_ges,min = m_eff,min + 2 P.
- `test_load_introduction_table_kadkraft_example`: SV4, a_k = 3,89, h = 42 dává n = 0,3459 (1e-4) a n l_K = 14,53 mm, jako výpis [9].
- `test_load_introduction_table_values`: rohové hodnoty (SV1 při a_k/h = 0: 0,70, 0,52, 0,34, 0,16; první sloupec 0,70, 0,57, 0,44,
  0,42, 0,30, 0,15, jako mechCalc [7]), střed buňky, oříznutí nad posledním sloupcem, odmítnutí záporných hodnot.
- `test_load_introduction_inputs_are_explicit`: bez n a bez tabulky odmítnuto; n a tabulka zároveň odmítnuto; SV3 u závitu v díře
  odmítnuto; klasická metoda dává n = 1 s citací. `test_load_introduction_warnings`: malé n, různé E, oříznutí, M_b.
- `test_cone_closed_forms_and_layers`: po vrstvách = uzavřené vzorce (DSV, ESV, kužel + pouzdro) s 1e-12; pevný bod široké desky konverguje (více než 3 kroky).
- `test_thermal_preload_change`: dF_Vth s 1e-12, jeho vliv na F_KR,min a F_S,max s 1e-12.
- `test_vdi_preload_and_torque`, `test_vdi_compliance_shank` (1e-12), `test_settlement_that_consumes_the_preload`, `test_vdi_assess_opening_and_slip`,
  `test_vdi_fatigue_limit`, `test_auto_preload_limited_by_pressure_is_a_row`.
- `test_thread_stripping_nut_hand` (F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4,694 mm, m_ges,min 7,694 mm), `test_thread_stripping_tapped_aluminium` (R_S 0,45636, m_ges,min 9,967 mm): ruční výpočty se stejnými vzorci.
- `test_vdi_assess_opening_and_slip`: matice ISO 4032 M10 dává m_ges,min = 8,633 mm proti m = 8,4 mm (přirážka 2 P).
  Řádek je informativní (matice třídy 8 na šroubu 8.8) a jeho poznámka cituje ISO 898-2.
- `test_standard_nut_of_the_bolt_class_is_exempt_from_stripping`: 8.8 / 8, 10.9 / 10, 12.9 / 12, vyšší třída matice a vysoká
  matice mají výjimku; řádky zůstávají jako informativní; m_ges,min se nemění.
- `test_stripping_still_checked_where_the_exemption_does_not_apply`: závit v díře, třída matice nižší než třída šroubu
  (varování, Rm = 800 MPa pro třídu 8), zadané `m_engaged` nebo `Rm_M`, nízká matice, jemný závit a nerezový šroub se
  posuzují; nekonzistentní vstupy matice program odmítne.
- `test_en1993_resistances_s2`, `test_en1993_bearing_s3_and_spacing_warning`: únosnosti EN 1993-1-8 ručně.
- `test_bolt_joint_calculator_with_en1993`: všechny řádky jsou přítomny; d_h = 11 (ISO 273 střední), d_W = 14,63 (ISO 4017).

### Zdroje
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. E. M. Alexander: Analysis and design of threaded assemblies. SAE Technical Paper 770420, 1977, doi:10.4271/770420. (obsah neověřen: přečten jen abstrakt)
3. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, tabulka 3.4 a článek 3.9. (neověřeno)
4. HEXAGON Industriesoftware: příklady VDI 2230, snímky obrazovky z HEXAGON SR1+ V19.8 (příklad B1). https://hexagon.de/rs/vdibspe.htm (snímek image878.gif přečten pro n, Rm,max, R_S a m_eff,min)
5. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky. (uvádí jen R_m,min)
6. Nápověda FVA Workbench 9.2, atribut „Krafteinleitungsfaktor“ (součinitel zavedení síly), PMID_19113. https://adoc.fva-service.de/help/9.2/de/attr/PMID_19113.htm
   Cituje VDI 2230 Blatt 1, VDI Verlag, Düsseldorf 2015, s. 62, tabulka 2 (zdroj všech 96 hodnot; s tištěnou normou neporovnáno).
7. mechCalc: VDI 2230-1 bolt calculation (oddíl 5.2.2.2, obrázek 22, tabulka 2, příklady B1 a B4). https://mechcalc.net/calc/machine_elements/vdi2230-bolt-calculation
8. Příručka eAssistant, kapitola 14 „Bolted Joints according to VDI 2230“. https://www.eassistant.eu/fileadmin/dokumente/eassistant/etc/HTMLHandbuch/en/eAssistantHandbch14.html
9. Bolted joint 01 Bolts (VDI 2230 Example 1), výpis výpočtu (kadkraft). https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
10. F. Ruoss (HEXAGON): errata k VDI 2230-1:2014 / 2015, příklad B3, R11: R_m,max = 1,2 R_m,min; rovnice (213) vydání 2015: m_zu = 2 P (dříve 1,2 P). https://hexagon.de/rs/vdi2230e.pdf, https://www.hexagon.de/rs/vdi2230f.pdf
11. Černoch S.: Strojně technická příručka, 12. vydání, SNTL, Praha 1968, díl 1, s. 518-519: F_0 = F_p (psi +
    c_1 / (c_1 + c_2)) s poddajnostmi c_1 (šroub) a c_2 (součásti) (kontrola 29. 11. 2026). Dřívější verze tohoto seznamu
    chybně uváděla 13. vydání (1977); strany patří 12. vydání.
12. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017, s. 403.
13. ISO 898-2:2022 Spojovací součásti - Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 2: Matice se stanovenými třídami pevnosti.
    5.2.1, 5.2.2, článek 6 a tabulka 2 přečteny v oficiální ukázce (https://standards.iteh.ai, ukázka ISO 898-2:2022).
    Vydání 2012 nepřečteno; že má stejné pravidlo, není ověřeno.
14. ISO/TR 16224:2012 Technical aspects of nut design (přečten abstrakt: https://knowledge.bsigroup.com/products/technical-aspects-of-nut-design;
    text nepřečten). VDI 2230-1:2015, 5.5.5 o normalizovaných maticích: veřejná citace nenalezena, neověřeno.

## bolt_group

### Účel
Síly stejných šroubů pod tuhou deskou: smyk v rovině a kroucení, osová síla a ohyb. Volitelně řádky EN 1993-1-8 pro nejvíce zatížený šroub.

### Metoda
Pružná metoda s tuhou deskou [1]. Zatížení působí v bodě (výchozí je těžiště šroubů) a přesune se do těžiště.
- Smyk: Q_i = V / n + M_x (e_x x r_i) / suma r^2, r_i od těžiště.
- Osově: F_i = a + b y_i + c z_i, kde a, b, c plynou z N = suma F, M_y = suma z F, M_z = -suma y F (nejmenší čtverce).

### Proč tato volba
Pružná metoda je standardní rozdělení pro skupinu stejných šroubů; je jednoduchá a pro smyk na bezpečné straně.
FEA Studio ukázalo, že slepený spoj v MKP soustředí smyk na koncích přeplátování; skupinová metoda je pravidlo posouzení.

### Vnitřní postup
- Polohy šroubů (y, z) v rovině spoje; x je normála roviny (N > 0 tah).
- Bez kontaktu desky a bez páčení: záporné osové síly znamenají, že tam deska tlačí na spoj (varování).
- Řádky EN používají max |Q| a max F, které mohou patřit dvěma různým šroubům (varování).
- Jeden šroub nebo šrouby ve stejném bodě nepřenesou kroutící moment: chyba.

### Kontroly
Vlastní kontrola: síly šroubů sečtené zpět se rovnají každé složce zatížení (1e-9 měřítka zatížení, u momentů krát rameno).

### Ověření
`tests/test_analytic_bolts.py::test_group_shear_s3_and_torsion`: dva šrouby si rozdělí 20 kN (každý 10 kN); kroucení čtyř šroubů ve čtverci;
N s M_y; zpětně sečtené zatížení s 1e-9. `test_bolt_group_calculator`: suma F = N, řádky EN existují.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků. (neověřeno)

## weld

### Účel
Koutové svary jako čáry s účinnou tloušťkou a v rovině spoje pod N, V a M: napětí v účinném průřezu, metoda složek
podle EN 1993-1-8, zjednodušená metoda pro informaci a únava podle křivek S-N (EN 1993-1-9 nebo IIW).

### Metoda
- Skupina svarů: přímé čáry v rovině spoje (y, z); x je normála roviny. Pružná metoda na účinných plochách sklopených do roviny:
  normálové napětí sigma_x = c0 + c1 y' + c2 z' nese N, M_y, M_z; smyk v rovině je V / A plus kroucení tuhé desky
  M_x r / I_p kolem těžiště. Integrály po každé čáře používají Simpsonovo pravidlo (přesné pro kvadratický integrand).
- Napětí se rozloží do účinného průřezu pod 45 stupni u rovnoramenného koutového svaru: sigma_perp = (sigma_x + s tau_t) / sqrt 2,
  tau_perp = (sigma_x - s tau_t) / sqrt 2, tau_par = tau_l; s = strana svaru (+1 / -1; 0 = obě strany, rozhoduje horší).
- EN 1993-1-8, 4.5.3.2 [1]: sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) a sigma_perp <= 0,9 f_u / gamma_M2.
  beta_w (tabulka 4.1) podle f_y: S235 0,8, S275 0,85, S355 0,9, S420 / S460 1,0. Zjednodušená metoda 4.5.3.3: f_vw,d = f_u / (sqrt 3 beta_w gamma_M2).
- Únava: Delta sigma_w = sqrt(Delta sigma_perp^2 + Delta tau_perp^2), Delta tau_w = Delta tau_par; Minerův součet D_sigma + D_tau s gamma_Ff gamma_Mf.
  - EN 1993-1-9 [2]: normálové napětí m = 3 do 5e6 cyklů (0,737 FAT), m = 5 do 1e8 (mez útlumu 0,405 FAT); smyk m = 5 do 1e8 (mez útlumu 0,457 FAT). Mez poškození 1,0.
  - IIW [3]: normálové m = 3 do zlomu křivky v 1e7, smyk m = 5 do zlomu v 1e8 (oddíl 3.2). Za zlomem platí m = 22 jen
    pro konstantní amplitudu při velmi vysokých počtech cyklů (oddíl 3.2, obrázek (3.2)-2).
    `amplitude = "variable"` (výchozí): Minerův součet s m2 = 2 m1 - 1 za zlomem (5 normálové, 9 smyk) a mezí poškození
    D = 0,5 (oddíl 4.3.1, tabulka {4.3}-2). Pro silně proměnné střední napětí dávají oddíl 4.3.1 a tabulka {4.3}-1 D = 0,2:
    nastavte `mean_stress = "varying"`.
  - IIW, `amplitude = "constant"`: jeden rozkmit napětí s n cykly (jedna položka spektra). Oddíl 4.3: rozkmity únosnosti
    Delta sigma_R,k(n) a Delta tau_R,k(n) při požadovaném počtu cyklů dává křivka S-N oddílu 3.2 (m = 22 za zlomem),
    Delta sigma_R,d = Delta sigma_R,k / gamma_Mf, Delta sigma_S,d = gamma_Ff Delta sigma_w. Kritérium rovnice (4.2):
    (Delta sigma_S,d / Delta sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1,0 (tabulka {4.3}-1, proporcionální napětí).
    Pro jeden rozkmit je to stejné jako poškození n / N <= 1. Žádný Minerův součet a žádné D = 0,5 ani 0,2.

### Proč tato volba
- Rozhodnutí vlastníka: svar je jen čára s účinnou tloušťkou a. Model svaru jako tělesa ve FEA Studiu potřeboval asi 450 řádků kódu sítě;
  čárový model pracuje se silami statického výsledku nebo se zadaným zatížením.
- Metoda složek je obecná metoda EN 1993-1-8; zjednodušená metoda se ukazuje jen pro informaci.
- Pružná metoda skupiny svarů je obvyklá ruční metoda; kontrola zpětnou integrací dokazuje, že napětí přenesou zatížení.

### Vnitřní postup
- Výchozí kategorie detailu: FAT 36 pro sigma_w (EN 1993-1-9 tabulka 8.5, detail 36*) a FAT 80 pro tau_w. Kód používá normální
  křivku FAT 36. Důvod: EN 1993-1-9:2005, 7.1(3) POZNÁMKA 3, řadí detaily s hvězdičkou o kategorii níž, než dávají zkoušky,
  takže normální křivka 36 je standardní posouzení. Alternativu z POZNÁMKY 3 (kategorie 40 se zlomem v 1e7, obrázek 7.3)
  kód nepoužívá; obrázek 7.3 nebyl přečten. EN 1993-1-9:2025 nahrazuje vydání 2005; nebyla přečtena.
- Mez poškození: `D_limit`, jinak 1,0 pro EN 1993-1-9 a pro IIW s proměnnou amplitudou 0,5 (`mean_stress = "steady"`) nebo 0,2 (`"varying"`).
  `mean_stress = "varying"` s křivkou EN dá varování a mez nezmění.
- IIW s konstantní amplitudou: řádky `fatigue_sigma`, `fatigue_tau` (rozkmit proti rozkmitu únosnosti) a `fatigue` (rovnice (4.2), CV = 1,0).
  Více položek spektra program odmítne. `D_limit` a `mean_stress = "varying"` se nepoužijí (varování).
  Rozkmit zatížení mění všechny složky napětí společně, napětí jsou tedy proporcionální (CV = 1,0).
  Výsledek uvádí návrhové rozkmity, rozkmity únosnosti, CV, počet cyklů a poškození n / N (pro informaci).
  `amplitude = "constant"` s křivkou EN dá varování a posouzení podle EN nezmění.
- Výchozí gamma_Mf 1,15, gamma_Ff 1,0, gamma_M2 1,25.
- Přídavný materiál slabší než základní sníží f_u na Rm přídavného materiálu (EN 1993-1-8, 4.2) s varováním; tabulka přídavných materiálů viz `fastener_data`.
- Základní materiál „other“ (například hliník): řádky jsou informativní; svary hliníku potřebují EN 1999-1-1 s tepelně ovlivněnou oblastí.
- a < 3 mm: varování (EN 1993-1-8, 4.5.2).
- Napětí se vyhodnocují na obou koncích každé čáry (extrémy lineárního pole).
- Ohybová tuhost samotného účinného průřezu se zanedbává; ramena jsou stejná.
- `welds.hot_spot` (IIW typ „a“, 1,67 s(0,4 t) - 0,67 s(1,0 t), hrubá síť 1,5 s(0,5 t) - 0,5 s(1,5 t)) existuje pro výsledky MKP; kalkulátor ho nepoužívá.

### Kontroly
Vlastní kontrola: napětí v účinném průřezu integrovaná zpět (2 Gaussovy body na čáru, složená z rozložených složek) se rovnají každému zatížení (1e-9);
s únavou dává 2e6 cyklů při FAT poškození D = 1 (1e-12); u IIW s konstantní amplitudou se rozkmit únosnosti při 2e6 cyklech rovná FAT (1e-12)
a N(Delta sigma_R(n)) = n (1e-9), pro normálové napětí i smyk.

### Ověření
`tests/test_analytic_welds.py`: dva podélné svary tau_par = F / (2 a L) = 10 MPa; příčný svar sigma_perp = tau_perp = 50 / sqrt 2;
ohyb sigma_x = M y / I; obvodový svar obdélníku: kroucení tau = M_x r / I_p a zpětná integrace s 1e-12; tabulka beta_w;
křivky S-N podle EN 1993-1-9 a IIW (sklony, zlomy, meze útlumu); váhy hot-spot; kalkulátor (mez f_u / (0,8 x 1,25), zjednodušený řádek informativní,
mez útlumu tau, řádky pro hliník informativní, varování a < 3 mm). `test_iiw_damage_limit_for_a_varying_mean_stress`: IIW D = 0,5 a 0,2,
EN 1,0 s varováním; text platnosti cituje oddíl 4.3.1. `test_sn_range_is_the_inverse_of_sn_cycles`: obě křivky a obě amplitudy,
m = 22 a m = 5 za zlomem IIW, mez útlumu EN. `test_iiw_constant_amplitude_compares_the_range_with_the_sn_curve`: příčný svar,
Delta sigma_w = 16 MPa, 1e8 cyklů: rozkmit únosnosti ručně, CV = (16 / Delta sigma_R,d)^2, poškození n / N = poměr^22; stejný
rozkmit jako proměnná amplituda dává Minerův součet s m2 = 5 a D = 0,5. `test_iiw_constant_amplitude_shear_and_input_rules`: rozkmity
normálového napětí a smyku s gamma_Ff = 1,1 ručně, dvě položky spektra odmítnuty, varování pro `D_limit`, `mean_stress` a křivku EN.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků, články 4.2, 4.5.2, 4.5.3 a tabulka 4.1. (neověřeno)
2. EN 1993-1-9:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-9: Únava, článek 7.1 (s POZNÁMKOU 3 k 7.1(3)) a tabulka 8.5 (detail 36* potvrzen druhotným zdrojem: New Steel Construction, červen 2019, https://newsteelconstruction.com/wp/wp-content/uploads/digi/NSC_June2019_Digi/page_27.html).
3. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components. Dokument IIW IIW-1823-07 (dříve XIII-2151r4-07 / XV-1254r4-07), prosinec 2008,
   oddíl 3.2 (zlomy 1e7 / 1e8, m = 22, obrázek (3.2)-2), oddíl 4.3 (konstantní amplituda, rovnice (4.2), tabulka {4.3}-1: CV = 1,0) a oddíl 4.3.1 (m2 = 2 m1 - 1, D = 0,5, D = 0,2). Volně dostupné: https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf
4. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components, 2. vydání. Springer (IIW Collection), Cham, 2016, doi:10.1007/978-3-319-23757-2.
5. EN 1999-1-1 Eurokód 9: Navrhování hliníkových konstrukcí - Část 1-1 (uvedena jen ve varování). (neověřeno)
6. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 711-712 (výběr z ČSN 05 0120): dva podélné koutové svary
   tau_par = N / (2 x 0,7 t l), ohyb dvou koutových svarů 3 M_o / (a l^2). Čárový model FEAB dává stejná jmenovitá napětí
   v účinném průřezu. ČSN 05 0120 porovnává celé napětí v účinném průřezu s dovoleným napětím; EN 1993-1-8 ho rozkládá na
   sigma_perp, tau_perp a tau_par, stejně jako FEAB (kontrola 29. 11. 2026).

## fastener_data

### Účel
Tabulky normalizovaných spojovacích součástí a přídavných materiálů svarů v `feab/analytic/data/fasteners.json`, které čte `feab/analytic/fasteners.py`.

### Metoda
- Metrický závit ISO [1]: d2 = d - 0,649519 P, d3 = d - 1,226869 P, d1 = d - 1,082532 P, výpočtový průřez A_s = pi/4 ((d2 + d3) / 2)^2.
- Tabulky, každá se svou normou, jak je uvádí soubor:

| Tabulka | Velikosti | Norma |
|---|---|---|
| pitch | M2 ... M42 | ISO 261 (hrubý závit) |
| hex_head (s, k, d_w) | M2 ... M42 | ISO 4014 / ISO 4017, třída výrobku A |
| socket_head (d_k, k, s, d_w) | M2 ... M36 | ISO 4762:1997 |
| nut (m) | M2 ... M42 | ISO 4032 (s a d_w jako u šestihranné hlavy) |
| washer (d1, d2, h) | M2 ... M36 | ISO 7089 |
| clearance (jemná, střední, hrubá) | M2 ... M42 | ISO 273 |
| classes (Rm, Rp0.2, f_ub, f_yb, E, alpha, tau_B / Rm) | 4.6 ... 12.9, A2 / A4 -50 / -70 / -80 | ISO 898-1, ISO 3506-1, f_ub a f_yb z tabulky 3.1 EN 1993-1-8 |
| fillers (Re, Rm) | 9 přídavných materiálů | ISO 14341-A, ISO 2560-A, ISO 14343-A, AWS A5.18 |

### Proč tato volba
Data v jednom souboru s normou u každé tabulky lze zkontrolovat a vyměnit bez změny kódu.
Velikost, kterou tabulka nemá, je chyba, nikdy tichý odhad (staré tabulky FEA Studia řádky M2 / M2.5 potichu odhadovaly).

### Vnitřní postup
- Řádky pocházejí z druhotných webových zdrojů (tabulky výrobců), ne přímo z norem.
- Kontrola proti tištěným tabulkám [9] našla shodu pro M2 až M24 v těchto tabulkách: díry ISO 273, hlavy ISO 4014/4017
  (s, k, d_w výrobní třídy A), výšky matic ISO 4032 a podložky ISO 7089.
- Tabulky [9] doplnily tři chybějící hodnoty: d_w šestihranné hlavy pro M2 (3,07 mm) a M2,5 (4,07 mm) a podložku ISO 7089
  pro M2,5 (d1 2,7, d2 6,0, h 0,5 mm).
- Tabulky uvádějí ISO 4762 až od M3. M3 a M4 souhlasí. Řádky M2 a M2,5 šroubů s vnitřním šestihranem zůstávají neověřené.
- Matice bere d_w a s z tabulky šestihranných hlav. Tabulky [9] uvádějí d_w matice zvlášť (M2: 3,1 mm); rozdíl je
  menší než 0,05 mm.
  Program pak odmítne výpočet zprávou „not sourced; give the value explicitly“ místo odhadu.
- Třída 8.8 má nad d = 16 mm vyšší minimum (Rm 830, Rp0.2 660).
- alpha je typická hodnota (ocel 11,5e-6, austenit 16e-6 1/K); tau_B / Rm pochází z literatury k VDI 2230 a je přibližné.
- Vlastní materiál šroubu (A286, titan, Inconel ...) přebírá hodnoty uživatele a není třídou EN 1993-1-8.
- Řádky válcové hlavy používají vydání ISO 4762 z roku 1997; platné vydání je ISO 4762:2004 (řádky neporovnány).

### Kontroly
`FastenerError` pro neznámou velikost, třídu nebo hodnotu null; vlastní materiál potřebuje 0 < Rp0.2 <= Rm, E > 0, 0 < tau_B / Rm <= 1.

### Ověření
`tests/test_analytic_bolts.py::test_thread_tables` (A_s pro M10 58,0, M8 36,6, M16 157, M20 245 mm^2 jako ISO 898-1),
`test_small_sizes_and_clear_errors` (hodnoty M2 / M2,5 z tabulek [9]), `test_a_value_that_is_not_sourced_is_refused`, `test_custom_bolt_material`, `test_weld_filler_table`.

### Zdroje
1. ISO 261:1998 Metrické závity ISO pro všeobecné použití - Přehled; ISO 724 (základní rozměry) a ISO 965-1 (tolerance). (ISO 724 a ISO 965-1 neověřeny)
2. ISO 898-1:2013 Mechanické vlastnosti spojovacích součástí z uhlíkové a legované oceli - Část 1: Šrouby a svorníky se stanovenými třídami pevnosti.
3. ISO 3506-1:2020 Spojovací součásti - Mechanické vlastnosti spojovacích součástí z korozivzdorných ocelí - Část 1.
4. ISO 4762:2004 Šrouby s válcovou hlavou s vnitřním šestihranem (tabulka je označena ISO 4762:1997).
5. ISO 4014 / ISO 4017 Šrouby se šestihrannou hlavou, třídy výrobku A a B. (vydání neověřeno)
6. ISO 4032:2012 Šestihranné matice (typ 1). ISO 7089:2000 Ploché podložky - Normální řada - Třída výrobku A. ISO 273:1979 Spojovací součásti - Průchozí díry pro šrouby.
7. EN 1993-1-8:2005, tabulka 3.1 (jmenovité f_yb, f_ub). (neověřeno)
8. ISO 14341, ISO 2560, ISO 14343 a AWS A5.18 (přídavné materiály; hodnoty jak je uvádí soubor). (neověřeno)
9. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017, ISBN 978-80-7361-111-8 (normy platné k 1. 1.
   2017): strany 401 (ČSN EN 20273), 412 (ČSN EN ISO 4014/4017), 420 (ČSN EN ISO 4762), 432 (ČSN EN ISO 4032),
   446 (ČSN EN ISO 7089).

## plate_buckling

### Účel
Pružné boulení rovinné obdélníkové desky při tlaku v rovině, smyku a jejich kombinaci. Slouží ke kontrole panelů, stěn
a potahů před lineárním vzpěrem MKP nebo vedle něj.

### Metoda
- Deska a (ve směru x) x b (ve směru y), tloušťka t. sigma_x působí na hranách délky b, sigma_y na hranách délky a.
  Tlak je kladný.
- Kritické napětí: sigma_cr = k pi^2 E / (12 (1 - nu^2)) (t / w)^2. w je zatížená šířka (b pro sigma_x). Pro smyk je w
  kratší strana [1].
- Všechny hrany prostě uložené, rovnoměrné sigma_x: k = min přes m z (m b / a + a / (m b))^2 (Bryan) [1]. Čtvercová deska
  dává k = 4.
- Prosté uložení, sigma_x a sigma_y současně: Navierova řada dává přesný součinitel zatížení
  lambda = min přes m, n z pi^2 D (m^2/a^2 + n^2/b^2)^2 / (t (sigma_x m^2/a^2 + sigma_y n^2/b^2)) [1].
- Prosté uložení, lineární sigma_x po šířce b s poměrem napětí psi: k podle EN 1993-1-5, tabulka 4.1 (4,0, 8,2 / (1,05 + psi),
  7,81, 7,81 - 6,29 psi + 9,78 psi^2, 23,9, 5,98 (1 - psi)^2) [2].
- Smyk: k_s = 5,34 + 4 (s/l)^2 pro prosté uložení [2] a 8,98 + 5,6 (s/l)^2 pro vetknuté hrany [3]; s a l je kratší a delší
  strana.
- Jiné okrajové podmínky pro sigma_x: všechny hrany vetknuté k = 6,97; zatížené hrany a jedna podélná hrana prostě
  uložené, druhá volná k = 0,425 + (b/a)^2; jedna podélná hrana vetknutá, druhá volná k = 1,277 [1, 3].
- Kombinace: R_n + R_s^2 = 1, R_n = 1 / lambda_n normálových napětí, R_s = tau / tau_cr [3]. Součinitel zatížení lambda
  řeší lambda R_n + lambda^2 R_s^2 = 1. Bezpečnostní rezerva MS = lambda / FoS - 1.
- Plasticita (volitelně): Rambergova-Osgoodova křivka eps = sigma/E + 0,002 (sigma / sigma_02)^n. Redukční součinitel je
  eta = Es/E (1/2 + 1/2 sqrt(1/4 + 3/4 Et/Es)) pro tlak [4, 5] a eta = Es/E pro čistý smyk (neověřeno). Program řeší
  sigma = eta(sigma) sigma_el.

### Proč tato volba
Bryanova a Navierova řada jsou pro prosté uložení přesné a nic nestojí. Pevné součinitele pokrývají jiné okrajové podmínky.
Parabolická interakce je obvyklé letecké pravidlo pro tlak a smyk.

### Vnitřní postup
- Pro vetknuté a volné hrany je k minimum dlouhé desky přes poměr stran. To je dolní mez, výsledek je tedy pro krátké desky
  na straně bezpečnosti. Výsledek dá varování.
- sigma_y je jen pro prosté uložení. Poměr napětí psi < 1 vyžaduje sigma_y = 0.
- Tah se v kombinaci se smykem nezapočítává (R_n >= 0). Výsledek dá varování.
- S plasticitou program použije eta na von Misesovo napětí kombinace. Je to přiblížení; výsledek to uvádí ve `validity`.
- Bez údajů o plasticitě `validity` uvádí, že výsledek platí jen pod mezí úměrnosti.

### Kontroly
Vlastní kontrola: sigma_cr_x / (k_x sigma_e) - 1 = 0 (1e-12); k_x >= 4 pro prosté uložení; dvojná Navierova řada se rovná
jednoduché Bryanově řadě pro samotné sigma_x (1e-12); interakční rovnice platí v lambda (1e-12); eta <= 1.
Řádek posouzení: FoS x interakční index <= 1.

### Ověření
`tests/test_analytic_plate_buckling.py`: čtvercová deska k = 4 (1e-14); k = 4,5 pro a/b = sqrt(2), 4,1667 pro sqrt(6), 6,25 pro
0,5; rovnoměrný dvouosý tlak čtvercové desky k = 2 (1e-12); smyk k_s = 9,34 (čtverec), 5,34 + 4 (s/l)^2, 8,98 + 5,6;
psi = 0, -1, 0,5, -2 proti tabulce 4.1; R_n = R_s = 0,5 dává lambda = sqrt(5) - 1 (1e-12); plastické řešení splňuje
sigma = eta sigma_el (1e-10).

### Zdroje
1. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961, kapitola 9 (oddíly 9.2, 9.3, 9.7).
   (čísla oddílů neověřena)
2. EN 1993-1-5:2006 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-5: Boulení stěn, tabulka 4.1 a příloha A.3.
   (neověřeno proti textu normy)
3. E. F. Bruhn: Analysis and Design of Flight Vehicle Structures. Jacobs Publishing, 1973, kapitola C5 (součinitele pro vetknuté
   a volné hrany, interakce R_c + R_s^2 = 1). (neověřeno)
4. E. Z. Stowell: A Unified Theory of Plastic Buckling of Columns and Plates. NACA, 1947 (odkaz [139] zdroje 5). (neověřeno)
5. M. W. Hilburger: Buckling of Thin-Walled Circular Cylinders, NASA/SP-8007-2020/REV 2, NASA Langley Research Center,
   listopad 2020, rovnice 30 (plastický součinitel desky převzatý ze zdroje 4).

## shell_buckling

### Účel
Vzpěr tenké izotropní kruhové válcové skořepiny při osové síle, ohybovém momentu a vnějším tlaku a vzpěr koule nebo kulového
vrchlíku při vnějším tlaku. Výsledek dává klasickou hodnotu, redukční součinitel gamma (knock-down), návrhovou hodnotu
a bezpečnostní rezervu.

### Metoda
Válec, NASA/SP-8007-2020/REV 2, oddíl 4.1.1 [1]:
- Parametr křivosti Z = L^2 / (r t) sqrt(1 - nu^2) (rov. 4). D = E t^3 / (12 (1 - nu^2)).
- Osový tlak: N_x = k_x pi^2 D / L^2 (rov. 1), k_x = minimum rovnice 2 přes m a beta s gamma Z. Minimum je
  k_x = 1 + 12 (gamma Z)^2 / pi^4 pro gamma Z < 2,85 a 4 sqrt(3) gamma Z / pi^2 nad touto hodnotou. Tam je napětí
  sigma = gamma E t / (r sqrt(3 (1 - nu^2))) = 0,605 gamma E t / r (rov. 7, 8).
- gamma = 1 - 0,901 (1 - e^-phi), phi = sqrt(r/t) / 16 (rov. 9, 10).
- Ohyb: stejné kritické napětí s gamma = 1 - 0,731 (1 - e^-phi) (rov. 13 až 15); M_cr = pi r^2 N_x.
- Vnější tlak: k_y z rov. 20 (boční tlak) nebo k_p z rov. 22 (hydrostatický), minimum přes beta; p = k pi^2 D / (r L^2)
  (rov. 19, 21). Dlouhý válec se zborcí do oválu: p = gamma E / (4 (1 - nu^2)) (t/r)^3 (rov. 27). Klasická hodnota je větší
  z obou. Návrhová hodnota použije gamma = 0,5625 uvnitř Z (rov. 28) nebo gamma = 0,90 pro oválný tvar (rov. 29).
- Interakce: R_c + R_b + R_p = 1 (rov. 41, 44). MS = 1 / (FoS x součet R) - 1.
- Plasticita (volitelně, osový tlak a ohyb): eta = sqrt(Es Et) / E (rov. 11) s moduly z Rambergovy-Osgoodovy křivky.

Koule, NASA SP-8032 [2]:
- p_cl = 2 E / sqrt(3 (1 - nu^2)) (t / R)^2 (rov. 2, Zoelly).
- lambda = [12 (1 - nu^2)]^(1/4) sqrt(R/t) 2 sin(phi/2), phi = poloviční úhel vrchlíku (rov. 3).
- p_cr / p_cl = 0,14 + 3,2 / lambda^2 pro lambda > 2 (rov. 4).

### Proč tato volba
Monografie NASA jsou referenční návrhová pravidla pro tenké skořepiny nosných raket a kosmických lodí. Jejich redukční
součinitele jsou dolní meze mnoha zkoušek. Úplné minimum rovnic 2 a 20 pokrývá i krátké válce.

### Vnitřní postup
- Konce válce jsou prostě uložené (teorie SP-8007).
- Uživatel může každý redukční součinitel zadat sám (`gamma_axial`, `gamma_bending`, `gamma_pressure`).
- Varování: r/t > 1500 (bez zkušebních dat), L/r > 5 (gamma neověřeno, zkontrolovat i vzpěr trubky jako prutu), r/t < 10
  (není tenká skořepina), vnitřní přetlak (nezapočítán), lambda <= 2 u vrchlíku.
- Plasticita se nepoužije pro tlak a pro kouli.

### Kontroly
Vlastní kontrola: klasické napětí se rovná E t / (r sqrt(3 (1 - nu^2))) pro Z > 2,85 a je vyšší pro kratší válce (1e-12);
každý redukční součinitel leží v (0, 1]; klasický tlak není menší než hodnota prstence 3 D / r^3; eta <= 1;
koule: p_cl / (2 E (t/R)^2 / sqrt(3 (1 - nu^2))) - 1 = 0 a membránové napětí při p_cl se rovná klasickému napětí válce
(1e-12). Řádek posouzení: FoS x součet poměrů zatížení <= 1.

### Ověření
`tests/test_analytic_shell_buckling.py`: klasické osové napětí 0,6052 E t/r; gamma = 0,58127 pro r/t = 100; minimum pro tlak
proti rov. 24 (2e-3 při gamma Z = 7,6e5); oválný tvar se rovná rov. 27 (1e-14) s gamma 0,90; hydrostatický tlak pod bočním
u krátkého válce; koule p_cl = 1,2104 E (t/R)^2 a gamma = 0,14 + 3,2 / lambda^2.

### Zdroje
1. M. W. Hilburger: Buckling of Thin-Walled Circular Cylinders, NASA/SP-8007-2020/REV 2. NASA Langley Research Center,
   listopad 2020 (1. vydání září 1965, 1. revize srpen 1968), oddíl 4.1.1, rovnice 1 až 29, 41 až 45.
2. NASA SP-8032: Buckling of Thin-Walled Doubly Curved Shells. NASA, srpen 1969, oddíl 4.2.1.1, rovnice 1 až 4.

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

## plate

### Účel
Ohyb tenkých rovinných desek stálé tloušťky: kruhové a mezikruhové desky s libovolnou dvojicí okrajových podmínek
a obdélníkové desky prostě uložené nebo vetknuté po všech čtyřech okrajích. Kalkulačka dává w_max, momenty, sigma_max a jeho
místo, reakce a při zadané hustotě první vlastní frekvenci.

### Metoda
- Kirchhoffova teorie desek: D = E t^3 / (12 (1 - nu^2)), sigma = 6 M / t^2 na povrchu [1].
- Kruhové a mezikruhové desky: přesné osově symetrické řešení w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D)
  s rho = r / a, jedna sada (A, B, C, K) pro každý radiální úsek [1, kapitola 3].
  - Úseky končí na vnitřním a vnějším okraji, na mezích pásma tlaku a u prstencových zatížení.
  - Na konci úseku jsou spojité w, sklon a M_r. Celková posouvající síla 2 pi r Q_r skočí o sílu prstence.
  - Okrajové podmínky: clamped (w = 0, sklon = 0), simply_supported (w = 0, M_r = 0), free (M_r = 0, posouvající síla = síla
    prstence na okraji), guided (sklon = 0, posouvající síla = síla prstence na okraji). Plná deska nemá člen ln rho; osamělá
    síla P ve středu dává K = P a^2 / (8 pi D).
  - M_r = -D (w'' + nu w' / r), M_t = -D (w' / r + nu w'').
- Síla ve středu plné desky s poloměrem zatížení r_o < 0,5 t: `sigma_centre_equivalent_radius` je napětí ve středu
  s náhradním poloměrem r'_o = sqrt(1,6 r_o^2 + t^2) - 0,675 t [2, kapitola 11]. Osamělá síla (r_o = 0) používá tuto
  hodnotu jako `sigma_max`. Pro 0 < r_o < 0,5 t je `sigma_max` větší z obou hodnot. Je to hodnota tenké desky na skutečné
  kružnici zatížení (na bezpečné straně; při r_o = 0,1 t asi o 25 % nad hodnotou s r'_o).
- Obdélníková deska, prosté uložení: Navierova dvojná sinová řada [1, kapitola 5]:
  w = sum W_mn sin(m pi x / a) sin(n pi y / b), W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2).
  Rovnoměrný tlak: q_mn = 16 q / (pi^2 m n) pro lichá m, n. Plocha u x v se silou P v bodě (x0, y0):
  q_mn = 4 P / (a b) sin(alpha x0) sinc(alpha u / 2) sin(beta y0) sinc(beta v / 2).
  Reakce okraje je Kirchhoffova posouvající síla V = Q + dM_xy/ds; síly v rozích jsou 2 M_xy.
- Obdélníková deska, vetknutí, rovnoměrný tlak: Ritzova metoda. Funkce jsou x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j
  (sudé Legendrovy polynomy, 7 x 7 funkcí). Energie je D/2 int (Laplace w)^2 dA - q int w dA. Člen Gaussovy křivosti je pro
  vetknuté okraje nulový [1].
- První vlastní frekvence: f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)).
  - Kruhová deska: lambda z Besselovy charakteristické rovnice [3, kapitola 2].
  - Prostě uložený obdélník: přesně, lambda^2 = pi^2 (1 + (a / b)^2).
  - Vetknutý obdélník: nejnižší vlastní číslo Ritzovy matice tuhosti a hmotnosti.

### Proč tato volba
- Řešení po úsecích je přesné pro každou kombinaci zatížení, kterou kalkulačka přijme. Jeden výpočet nahradí mnoho případů
  z tabulek příruček, takže tabulky slouží jako nezávislá kontrola.
- Navierova řada je standardní přesné řešení prostě uloženého obdélníku. Platí pro libovolnou polohu zatěžovací plochy.
- Vetknutý obdélník nemá jednoduchý uzavřený tvar. Ritzova metoda s vetknutými polynomy rychle konverguje a je krátká. Je to
  výpočet, ne opis tabulky; hodnoty tabulky ho kontrolují.

### Vnitřní postup
- Kruhová deska řeší plnou soustavu 4n x 4n (n = počet úseků). Program kontroluje číslo podmíněnosti; nad 1e12 vydá varování.
- Aspoň jeden okraj musí být clamped nebo simply_supported. Jinak se deska může pohybovat jako tuhé těleso; kalkulačka výpočet odmítne.
- Prstencové zatížení na drženém okraji jde přímo do reakce tohoto okraje.
- Průběh má `points` poloměrů a všechny konce úseků. Pod osamělou silou jsou momenty v r = 0 singulární; průběh začíná v r > 0
  a w_max se bere v r = 0.
- Navierova řada používá 200 x 200 členů. Malá zatěžovací plocha zvýší počet členů až na 1000. Reakce používají 2000 členů,
  protože Kirchhoffova posouvající síla konverguje pomalu.
- Osamělá síla na obdélníku (u = 0 nebo v = 0): jen w. Napětí jsou singulární; zadejte rozměr zatěžovací plochy.
- Varování: w_max > t / 2 (membránový účinek není malý, lineární výsledek je příliš velký), t > rozpětí / 10 (tlustá deska,
  bez smykové deformace).
- f1 je jen pro plnou kruhovou desku (vetknutou nebo prostě uloženou) a pro oba obdélníkové případy.

### Kontroly
Samokontrola:
- Součet reakcí okrajů se rovná celkovému zatížení (kruh 1e-9, obdélník s 2000 členy 1e-3).
- Rovnováha prvku d(r M_r)/dr - M_t = r Q_r centrálními diferencemi ve vnitřních bodech, nezávisle na řešení (1e-5).
- Plná kruhová deska s plným rovnoměrným tlakem nebo osamělou silou: w(0), M(0) a moment ve vetknutí proti uzavřeným vzorcům [1] (1e-9).
- Navier: změna rozhodujícího momentu mezi N a N/2 členy (5e-3).
- Obdélník s nu = 0,3 a b/a = 1; 1,5 nebo 2: w_max a M_max proti tabulce 8 v [1]. Čtverec: reakce uprostřed okraje (0,420 q a)
  a síla v rohu (0,065 q a^2).
- Vetknutý obdélník: moment na okraji se 7 x 7 a s 5 x 5 funkcemi (2e-3). Čtverec: hodnoty [4] (mez 5e-3, obvykle 1e-3);
  b/a = 1,5 a 2: tabulka 35 v [1] (tři platné číslice).
- Vlastní frekvence: vetknutý kruh lambda^2 = 10,2158 [3]; vetknutý čtverec lambda^2 = 35,99 [3].

### Ověření
`tests/test_analytic_plates.py`:
- Vetknutý kruh q = 0,1 MPa, a = 100, t = 5: w = q a^4 / (64 D) = 0,0650 mm, napětí na okraji 3 q a^2 / (4 t^2) = 30 MPa (na 1e-12).
  Prosté uložení: w = 0,265 mm, napětí ve středu 49,5 MPa (1e-12).
- Osamělá síla 1000 N, vetknutí: w = P a^2 / (16 pi D) (1e-6). Zatěžovací kruh c = 10 mm, prosté uložení: M(0) a w(0) podle
  uzavřených vzorců [1], oddíl 19 (1e-12).
- Volný otvor o poloměru 0,001 a: w se rovná plné desce (1e-4); obvodové napětí na otvoru je dvojnásobek napětí ve středu plné
  desky (1e-4).
- Mezikruhová deska, vně vetknutá, uvnitř vedená: Maxwellova-Bettiho vzájemnost dvou prstencových zatížení (1e-10).
- Prostě uložený obdélník, b/a = 1; 1,5; 2: tabulka 8 v [1] (alpha, beta) do 0,06 %. Čtverec: reakce okraje 0,09 %, síla v rohu 0,05 %.
- Vetknutý obdélník: čtverec w 8e-7, moment na okraji 1,6e-4, moment ve středu 4e-6 proti [4]; b/a = 1,5 a 2 do 0,3 % od tabulky 35.
- Frekvence: vetknutý kruh lambda^2 = 10,21583 (2,6e-6 proti 10,2158); prostě uložený kruh 4,9351 proti 4,935; vetknutý čtverec
  35,985 proti 35,99 [3].

### Zdroje
1. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2. vydání. McGraw-Hill, New York, 1959. Kapitola 3
   (kruhové desky, oddíly 15 až 19), kapitola 5 (Navierovo řešení), tabulka 8 (prostě uložený obdélník, nu = 0,3)
   a tabulka 35 (vetknutý obdélník). (čísla tabulek a hodnoty neověřeny proti knize)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Kapitola 11
   (rovinné desky), náhradní poloměr r'_o pro osamělé zatížení. (oddíl nepřečten; výsledek pro osamělou sílu potvrzuje
   [5])
3. A. W. Leissa: Vibration of Plates. NASA SP-160, Washington, 1969. Kapitola 2 (kruhové desky), kapitola 4 (obdélníkové desky).
   (hodnoty lambda neověřeny proti knize)
4. R. L. Taylor, S. Govindjee: Solution of clamped rectangular plate problems. Communications in Numerical Methods in
   Engineering 20 (2004), 757-765. (hodnoty neověřeny)
5. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 461-462, tabulka 5.9 (nu = 0,3; kontrola 29. 11. 2026).
   Kruhová deska, rovnoměrný tlak, prostě uložená / vetknutá: w_max = 0,7 / 0,17 p r^4 / (E t^3) (FEAB 0,6956 / 0,1706),
   sigma_max = 1,25 / 0,75 p (r/t)^2 (FEAB 1,2375 / 0,75; kniha zaokrouhluje 3 (3 + nu) / 8). Síla ve středu: w_max = 0,55 /
   0,215 F r^2 / (E t^3) (FEAB 0,5515 / 0,2172) a sigma_max = F / t^2 (0,63 lg (r/t) + 1,15), vetknutá + 0,675. Součinitel
   0,63 = 3 (1 + nu) / (2 pi) patří k přirozenému logaritmu, „lg“ v knize je tedy ln. S ln kniha dává hodnotu FEAB pro
   osamělou sílu (r'_o při r_o = 0) s rozdílem 0,2 % (r/t = 20: 3,037 / 3,035 a 2,562 / 2,557).
   Čtvercová deska: vetknutá w = 0,0138 p a^4 / (E t^3) a sigma = 0,308 p (a/t)^2 (FEAB 0,01382 / 0,3080); prostě uložená
   w = 0,0443 (FEAB 0,04436), ale sigma = 0,278 p (a/t)^2 je o 3,2 % menší než FEAB 0,2873 (= 6 x 0,0479, součinitel momentu
   z [1]); kniha svou hodnotu nevysvětluje.

## pressure_cylinder

### Účel
Napětí a posuvy tlustostěnného válce nebo koule pod vnitřním a vnějším tlakem (Lamé). Kalkulačka dává pro srovnání i hodnoty
pro tenkou stěnu.

### Metoda
- Válec [1, 2]: sigma_r = A - B / r^2, sigma_theta = A + B / r^2, kde A = (p_i r_i^2 - p_o r_o^2) / (r_o^2 - r_i^2)
  a B = (p_i - p_o) r_i^2 r_o^2 / (r_o^2 - r_i^2).
- Osové napětí podle konců:
  - open: sigma_z = F / A (F = `axial_force`, výchozí 0);
  - closed: sigma_z = (p_i pi r_i^2 - p_o pi r_o^2 + F) / A (víka přenášejí tlak);
  - plane_strain: eps_z = 0, sigma_z = 2 nu A - E alpha dT.
- Koule [1, 2]: sigma_r = C - D / r^3, sigma_t = C + D / (2 r^3), kde C = (p_i r_i^3 - p_o r_o^3) / (r_o^3 - r_i^3)
  a D = (p_i - p_o) r_i^3 r_o^3 / (r_o^3 - r_i^3).
- u_r = r eps_theta z Hookova zákona, plus r alpha dT pro rovnoměrnou změnu teploty.
- Von Mises a Tresca ze tří hlavních napětí (sigma_r, sigma_theta, sigma_z).
- Tenká stěna se středním poloměrem r_m: sigma_theta = dp r_m / t (válec), sigma_z = dp r_m / (2 t) (uzavřený válec),
  sigma = dp r_m / (2 t) (koule).

### Proč tato volba
Lamé je přesné lineárně pružné řešení mimo oblast vík. Vzorce pro tenkou stěnu jsou uvedeny vedle, takže uživatel vidí chybu
modelu tenké stěny.

### Vnitřní postup
- Průběh má `points` poloměrů od r_i do r_o. Největší napětí von Mises a jeho poloměr pocházejí z tohoto průběhu.
- `Re` přidá řádek „sigma_vM,max <= Re“.
- Varování pro t / r_i < 0,1 (tenká stěna).
- Rovnoměrné dT s otevřenými nebo uzavřenými konci nedává napětí; mění se jen u_r (varování).
- Okrajové oblasti u vík nejsou zahrnuty (Saint-Venant).

### Kontroly
Samokontrola (nezávislá na uzavřených vzorcích, Gaussovou-Legendrovou integrací a konečnými diferencemi):
- Rovnováha polovičního válce: int sigma_theta dr = p_i r_i - p_o r_o (1e-10). Koule: int sigma_theta 2 pi r dr = p_i pi r_i^2 - p_o pi r_o^2.
- Uzavřený válec: int sigma_z 2 pi r dr = síla na víko (1e-10).
- Okrajové podmínky sigma_r(r_i) = -p_i, sigma_r(r_o) = -p_o.
- Kompatibilita: du_r/dr = eps_r centrálními diferencemi (1e-6).

### Ověření
`tests/test_analytic_vessels.py`:
- r_i = 50, r_o = 100, p_i = 100 MPa: sigma_theta(r_i) = 166,67 MPa, sigma_theta(r_o) = 66,67 MPa, sigma_z uzavřených konců
  33,33 MPa, střední obvodové napětí p r_i / t (vše 1e-12).
- Vnější tlak, rovinná deformace: sigma_theta(r_i) = -2 p_o r_o^2 / (r_o^2 - r_i^2) (1e-12).
- Mez tenké stěny r / t = 1000: Lamé souhlasí s kotlovým vzorcem do 1e-3 (obvodové a osové napětí válce, koule).
- Koule: sigma_t(r_i) = p (r_o^3 + 2 r_i^3) / (2 (r_o^3 - r_i^3)) = 71,43 MPa (1e-12).
- FE ve FEAB (static, tet10, čtvrtina prstence zobrazená ze strukturované sítě kvádru, 4 x 6 x 1 buněk, otevřené konce):
  u_r(r_i) -0,025 %, u_r(r_o) +0,002 %, uzlové sigma_theta(r_i) -0,52 %, sigma_theta(r_o) +0,23 % proti Lamému.

### Zdroje
1. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, New York, 1970. Tlustostěnný válec a koule
   (kapitola 4 a kapitola 14). (čísla kapitol neověřena)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Kapitola 13
   (tlustostěnné válce a koule, tabulka 13.5). (číslo tabulky neověřeno)
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 458-459, rovnice (68) až (71): obvodové a radiální
   napětí na vnitřním a vnějším povrchu, osové napětí uzavřené nádoby (p_1 a^2 - p_2 b^2) / (b^2 - a^2), sigma_o = 0 pro
   otevřené konce a změny poloměrů. Jsou to vzorce válce ve FEAB (kontrola 29. 11. 2026). Koule na těchto stranách není
   (strany 456-457 ve skenu vlastníka chybí).

## press_fit

### Účel
Válcový nalisovaný spoj hřídele (plné nebo duté) v náboji stejné délky. Kalkulačka dává tlak ve spáře, jeho změnu s teplotou
a otáčkami, přenositelnou osovou sílu a krouticí moment, napětí v hřídeli a náboji, teplotu nasazení za tepla a otáčky, při
kterých rotace spoj uvolní. Metoda sleduje styl DIN 7190-1 [1].

### Metoda
- Tlak ve spáře z Lamého řešení, rovinná napjatost, otevřené konce [1, 2]:
  p = U_eff / (D_F [((1 + Q_a^2) / (1 - Q_a^2) + nu_a) / E_a + ((1 + Q_i^2) / (1 - Q_i^2) - nu_i) / E_i]), Q_a = D_F / D_a, Q_i = D_i / D_F.
- Účinný průměrový přesah U_eff = U - 0,8 (Rz_shaft + Rz_hub) + D_F (alpha_i dT_i - alpha_a dT_a) - 2 du_rot.
  - 0,8 (Rz_i + Rz_a) je vyhlazení drsnosti [1].
  - dT = provozní teplota - T_ref, pro každou část.
  - du_rot = volné radiální zvětšení díry rotujícího náboje minus zvětšení povrchu hřídele (viz `rotating_disc`).
- Přenositelná síla F = mu p_min pi D_F L, moment T = F D_F / 2. Řádek „slip“: sqrt(F_ax^2 + (2 T / D_F)^2) <= F.
- Síla nalisování F_press_in_max = mu_press p_max pi D_F L (mu_press, výchozí mu).
- Náboj v díře: sigma_t = p (1 + Q_a^2) / (1 - Q_a^2), sigma_r = -p. Dutá hřídel v díře: sigma_t = -2 p / (1 - Q_i^2).
  Plná hřídel: sigma_r = sigma_t = -p.
- Teplota nasazení náboje: T = T_ref + (U_max + s) / (alpha_a D_F), s = vůle pro nasazení (výchozí 0,001 D_F) [1].
- Otáčky uvolnění: otáčky, při kterých du_rot = U_eff / 2.

### Proč tato volba
Lamé s rovinnou napjatostí je základem DIN 7190-1 i obvyklé učebnicové metody. Nepotřebuje model FE a dává rozsah tlaků pro
rozsah tolerancí najednou.

### Vnitřní postup
- Čtyři stavy: montáž (T_ref, bez otáček) a provoz (provozní teploty a otáčky), každý s U_min a U_max.
- p_min = nejmenší tlak stavů s U_min; dává odolnost proti prokluzu. Největší tlak dává řádky napětí.
- `Re` hřídele nebo náboje přidá řádek von Mises.
- Varování: volný spoj v provozu; L / D_F > 1,5 (tlak není rovnoměrný); rotace (napětí od rotace nejsou přičtena).
- Špičky tlaku na koncích náboje nejsou zahrnuty.

### Kontroly
Samokontrola:
- Lamého radiální posuvy náboje a hřídele pod vypočteným p uzavřou radiální mezeru U_eff / 2 (1e-10). Používá jádro
  `pressure_cylinder`, ne vzorec pro tlak.
- Stejné materiály, plná hřídel: p = E U_eff (1 - Q_a^2) / (2 D_F) (1e-12).
- Stejné alpha a stejná teplota: tepelná změna je nulová.

### Ověření
`tests/test_analytic_vessels.py`:
- Ocelová hřídel i náboj, D_F = 50, D_a = 100, U = 0,05 mm: p = 78,75 MPa, sigma_t v díře náboje 131,25 MPa, moment ručně (1e-12).
- Hliníkový náboj na ocelové hřídeli, obojí při 80 °C: dU = D_F (alpha_s - alpha_h) dT = -0,033 mm (1e-12).
- Vyhlazení 0,8 (4 + 6) um a teplota nasazení ručně (1e-12).
- Při otáčkách uvolnění z `rotating_disc` je provozní tlak press_fit nulový (1e-9); napětí v díře duté hřídele ručně (1e-12).

### Zdroje
1. DIN 7190-1:2017 Pressverbände - Teil 1: Berechnungsgrundlagen und Gestaltungsregeln für zylindrische Pressverbände.
   (neověřeno: název, součinitel vyhlazení 0,8 a vůle pro nasazení 0,001 D_F)
2. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, New York, 1970. Tlustostěnný válec.
   (kapitola nepřečtena; Lamého vzorce potvrzuje [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968 (kontrola 29. 11. 2026): s. 459, příklad 12 (stejné
   materiály, plný čep: p = E delta / (2 a) (1 - a^2 / b^2), vzorec vlastní kontroly FEAB); s. 569 (F = pi d f l p,
   M_k = 0,5 pi d^2 l p f); s. 570 (přesah plného a dutého čepu s C_1 = (1 + Q_a^2) / (1 - Q_a^2) a
   C_2 = (1 + Q_i^2) / (1 - Q_i^2): vzorec tlaku ve FEAB); s. 573 (teplota pro nasazení t_n = t_o + (Delta d_max + v) /
   (alpha_n d), vzorec FEAB). Pro dva vstupy kniha používá jiné hodnoty:
   - ztráta přesahu drsností 1,2 (k_1 R_a1 + k_2 R_a2) se střední aritmetickou drsností R_a (FEAB: 0,8 (R_z,hřídel +
     R_z,náboj));
   - montážní vůle v >= (0,006 až 0,012) sqrt(d) s d a v v cm (FEAB výchozí 0,001 D_F; pro D_F = 50 mm kniha dává 0,13 až
     0,27 mm, FEAB 0,05 mm). Pro postup knihy zadejte `joining_clearance`.

## rotating_disc

### Účel
Napětí a radiální posuv tenkého rotujícího kotouče stálé tloušťky, plného nebo s otvorem, s volitelným tlakem v otvoru
a na obvodu. Volitelně: otáčky, při kterých se uvolní nalisování na hřídeli.

### Metoda
- Rovinná napjatost, objemová síla rho omega^2 r [1, 2]:
  sigma_r = A - B / r^2 - (3 + nu)/8 rho omega^2 r^2, sigma_theta = A + B / r^2 - (1 + 3 nu)/8 rho omega^2 r^2.
- A a B z podmínek sigma_r(r_i) = -p_i a sigma_r(r_o) = -p_o. Plný kotouč má B = 0.
- u_r = r (sigma_theta - nu sigma_r) / E.
- Otáčky uvolnění spoje: volné zvětšení otvoru minus volné zvětšení povrchu hřídele se rovná U / 2. Tlak ve spoji pak klesá
  jako p(omega) = p_0 (1 - omega^2 / omega_lo^2) (lineární superpozice).

### Proč tato volba
Uzavřené řešení je přesné pro tenký kotouč stálé tloušťky. Stejné konstanty A, B slouží Lamého válci, takže jedno jádro dává
válec, nalisování i kotouč.

### Vnitřní postup
- Zadejte právě jedno z `omega` [rad/s] nebo `rpm`.
- Průběh má `points` poloměrů. Maximum sigma_r kotouče s otvorem bez okrajového tlaku je v sqrt(r_i r_o); kalkulačka používá
  toto přesné místo.
- `interference` potřebuje otvor. Hřídel přebírá materiál kotouče, pokud jsou její pole prázdná.
- `Re` přidá řádek von Mises.
- Nezahrnuto: proměnná tloušťka, teplotní gradienty, lopatky (zadejte je jako tlak na obvodu p_o < 0).

### Kontroly
Samokontrola:
- Okrajové podmínky sigma_r(r_o) = -p_o a sigma_r(r_i) = -p_i (1e-12).
- Plný kotouč: sigma_r(0) = sigma_theta(0) = (3 + nu)/8 rho omega^2 r_o^2 (1e-12).
- Radiální rovnováha d(r sigma_r)/dr - sigma_theta + rho omega^2 r^2 = 0 centrálními diferencemi (1e-6).
- Při otáčkách uvolnění se rozdíl zvětšení rovná U / 2 (1e-10).

### Ověření
`tests/test_analytic_vessels.py`:
- Plný kotouč: napětí ve středu (3 + nu)/8 rho omega^2 r_o^2 (1e-12).
- Otvor o poloměru 0,01 mm: sigma_theta v otvoru = (3 + nu)/4 rho omega^2 r_o^2, dvojnásobek středu plného kotouče (1e-6).
- Otvor 50 / 200 mm: sigma_r,max = (3 + nu)/8 rho omega^2 (r_o - r_i)^2 v r = 100 mm (1e-12).
- Tenký prstenec 199,9 / 200 mm: sigma_theta = rho omega^2 r^2 (1e-3).

### Zdroje
1. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, New York, 1970. Rotující kotouč stálé
   tloušťky (kapitola 4). (kapitola nepřečtena; vzorce potvrzuje [3])
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Rotující
   kotouče (kapitola 13). (oddíl nepřečten; vzorce potvrzuje [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 463, rovnice (72) až (74): sigma_r = A - B / r^2 - (3 + mu) /
   8 omega^2 r^2 rho, sigma_t = A + B / r^2 - (1 + 3 mu) / 8 omega^2 r^2 rho, Delta r = r (sigma_t - mu sigma_r) / E a
   sigma = rho v^2 pro tenký věnec. Jsou to vzorce FEAB (kontrola 29. 11. 2026).

## thermal_mismatch

### Účel
Teplotní napětí bráněné roztažnosti ve čtyřech případech: tyč mezi stěnami, prvek držený v jednom, dvou nebo třech směrech,
vrstvený pás (bimetal) a deska s lineární změnou teploty po tloušťce.

### Metoda
- `restrained_bar`: úseky v sérii mezi dvěma stěnami, s volitelnou mezerou g a tuhostí stěn k.
  Volné prodloužení d = sum alpha_i dT_i L_i. Je-li d > g: N = -(d - g) / (sum L_i / (E_i A_i) + 1 / k), sigma_i = N / A_i.
  Ochlazení bez mezery: tyč táhne za stěny (musí k nim být připevněna; varování).
- `restrained_element`: sigma = -E alpha dT (jeden držený směr), -E alpha dT / (1 - nu) (dva), -E alpha dT / (1 - 2 nu) (tři) [1].
- `layered_strip`: prutová teorie volného pásu z dokonale spojených vrstev. eps(z) = eps0 + kappa z,
  sigma_i = E_i (eps - alpha_i dT_i), s podmínkami int sigma dz = 0 a int sigma z dz = 0. Pro dvě vrstvy je to výsledek
  Timošenka [2]: 1/rho = 6 (alpha_2 - alpha_1) dT (1 + m)^2 / (h (3 (1 + m)^2 + (1 + m n)(m^2 + 1 / (m n)))), m = t1 / t2,
  n = E1 / E2. `wide` používá E / (1 - nu) (stejná křivost v obou směrech). Průhyb na délce `length`: konzola kappa L^2 / 2,
  prosté pole kappa L^2 / 8.
- `plate_gradient`: T(z) lineární, dT_gradient = T_top - T_bottom [1].
  - free: kappa = alpha dT_gradient / t, bez napětí;
  - clamped (držené natočení, volný posuv v rovině): sigma = -/+ E alpha dT_gradient / (2 (1 - nu)) nahoře / dole;
  - held (držené natočení i posuv v rovině): navíc -E alpha dT / (1 - nu) od střední změny dT.

### Proč tato volba
Jsou to uzavřené výsledky lineární termoelasticity pro nejčastější případy bránění. Vrstvený pás používá obecný tvar dvou
rovnic; Timošenkův vzorec je nezávislá kontrola, ne metoda, takže funguje i více než dvě vrstvy.

### Vnitřní postup
- Pole `case` volí případ; každý případ čte jen svá pole.
- `layered_strip`: vrstvy zdola nahoru; každá vrstva může mít vlastní dT. Smykové a odlupovací napětí ve spáře na volných
  koncích se nepočítá (varování).
- `restrained_bar`: tlaková síla N může tyč vybočit; ověřte ji kalkulačkou `column`. Úsek bez vlastního dT použije
  společné dT.
- Tah > 0; dT > 0 = ohřev.

### Kontroly
Samokontrola:
- Tyč: celkové prodloužení úseků se rovná místu mezi stěnami (mezera plus posuv stěn) (1e-12). Jeden úsek, tuhé stěny:
  sigma = -E alpha dT (1e-12).
- Prvek: přetvoření v každém drženém směru je podle Hookova zákona nulové (1e-12).
- Pás: síla i moment napětí vrstev jsou nulové (přesné integrály lineárního napětí, 1e-12); dvě vrstvy: kappa proti
  Timošenkovi [2] (1e-10); stejné alpha dT dává nulové napětí.
- Deska: napětí integrované po tloušťce dává sílu a moment na okraji (Gauss, 1e-12); clamped a held: Hookův zákon nedává
  křivost a (held) ani přetvoření v rovině.

### Ověření
`tests/test_analytic_thermal_stress.py`:
- Ocelová tyč, dT = 50 K, tuhé stěny: sigma = -126 MPa (1e-12); mezera 0,2 mm a k = 1e5 N/mm: N ručně (1e-12); mezera 1 mm:
  bez síly; ocel a hliník v sérii ručně (1e-12).
- Držený prvek: tři součinitele (1e-12).
- Bimetal se stejnými vrstvami (m = n = 1): kappa = 3 da dT / (2 h), napětí vrstev -E da dT / 4 a E da dT / 2 ručně (1e-12);
  m = 0,667, n = 0,725 proti Timošenkovu vzorci (1e-12); stejné alpha: bez napětí.
- Deska: volná kappa = alpha dT / t, vetknutá sigma = E alpha dT / (2 (1 - nu)), držená navíc střední člen (1e-12).
- FE ve FEAB (static, kvádr tet10 10 x 10 x 100, u_z = 0 na obou koncích, do stran volný, uniform_temperature +50 K):
  sigma_zz = -126 MPa v každém uzlu (1e-9), ostatní složky pod 1e-8 MPa.

### Zdroje
1. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, New York, 1970. Kapitola 13 (teplotní napětí;
   tenká deska s lineárním gradientem teploty). (kapitola neověřena)
2. S. Timoshenko: Analysis of bi-metal thermostats. Journal of the Optical Society of America 11 (1925), 233-255.
3. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Kapitola 15
   (teplotní napětí). (kapitola neověřena)
4. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 429, rovnice (18) až (21): tyč a trubka ohřáté společně;
   prodloužení každé části je alpha Delta t l - F l / (E S). `restrained_bar` používá stejnou rovnici přetvoření. Případy
   se stěnami, držené prvky, vrstvené pásy a desky kniha nemá (kontrola 29. 11. 2026).

## stress_concentration

### Účel
Pružný součinitel koncentrace napětí (tvarový součinitel) K_t ve vrubu, vrubová citlivost q, vrubový součinitel K_f
a jmenovité, špičkové a únavově účinné napětí. Geometrie: deska konečné šířky se středním kruhovým otvorem v tahu nebo
v ohybu z roviny, kruhová tyč s osazením se zaoblením (tah, ohyb, krut), kruhová tyč s drážkou tvaru U (tah, ohyb, krut)
nebo známé K_t.

### Metoda
- Deska s otvorem, vztaženo k oslabenému průřezu, x = d / H [1, 2]: K_tn = 3,000 - 3,140 x + 3,667 x^2 - 1,527 x^3,
  sigma_nom = F / ((H - d) t).
- Deska s otvorem v prostém ohybu z roviny (moment M kolem osy napříč šířkou), vztaženo k oslabenému průřezu, y = d / t,
  x = d / H [1, 6, 7]: K_tn = (3 - 0,947 sqrt(y) + 0,192 y) (1 - 1,04 x + 1,22 x^2), sigma_nom = 6 M / ((H - d) t^2).
  První činitel je nekonečná deska (Reissnerova teorie desek, nu = 0,3, rozsah 0 <= y <= 7); druhý činitel je konečná
  šířka (rozsah x <= 0,3).
- Kruhová tyč, h = (D - d) / 2 [1, 2]: K_t = C1 + C2 (2h/D) + C3 (2h/D)^2 + C4 (2h/D)^3, kde
  C_i = c_i0 + c_i1 sqrt(h/r) + c_i2 h/r. Konstanty závisí na geometrii, zatížení a rozsahu h/r (osazení tah a ohyb:
  0,1-2 a 2-20; osazení krut: 0,25-4; drážka tah, ohyb a krut: 0,25-2 a 2-50). Konstanty drážky v ohybu a krutu jsou
  z [1] (krut podle Rushtona) tak, jak je uvádějí [6, 7]; konstanty drážky v tahu jsou z [2]. Jmenovité napětí na menším průměru d:
  4F / (pi d^2), 32M / (pi d^3), 16T / (pi d^3).
- Vrubová citlivost, oceli [3, 4]:
  - Peterson: q = 1 / (1 + a / r), a = 0,0254 (2070 / R_m)^1,8 mm. Krut: a_smyk = 0,6 a (Peterson / Pilkey; neověřeno).
  - Neuber (proložení Kuhn-Hardrath): q = 1 / (1 + sqrt(rho') / sqrt(r)),
    sqrt(rho') = 0,246 - 3,08e-3 S + 1,51e-5 S^2 - 2,67e-8 S^3 [sqrt(in)], S = R_m v kpsi (krut:
    0,190 - 2,51e-3 S + 1,35e-5 S^2 - 2,67e-8 S^3).
- K_f = 1 + q (K_t - 1); sigma_peak = K_t sigma_nom; sigma_fatigue = K_f sigma_nom.

### Proč tato volba
Proložení Petersonových diagramů dává K_t běžných vrubů krátkým vzorcem se známým rozsahem. Inženýři je používají pro ruční
kontrolu, takže špičkové napětí MKP ve vrubu lze s nimi přímo porovnat. Pravidla vrubové citlivosti jsou obvyklá cesta od K_t
ke K_f u ocelových součástí.
Pro desku v ohybu uvádí zdroj [6] také vzorec pro konečnou šířku s činitelem nekonečné desky
1,793 + 0,131/y + 2,052/y^2 - 1,019/y^3 (y = d/t, 1..7). FEAB tento činitel nepoužívá: při d/t = 1 dává 2,96, proložení
nekonečné desky z [6] dává 2,25 a MKP FEAB dává 2,06. FEAB používá proložení nekonečné desky krát činitel šířky.

### Vnitřní postup
- `geometry` volí případ; každý případ čte jen svá pole. `given` bere K_t z pole `Kt`.
- Rozsah proložení se kontroluje. Mimo rozsah se vzorec extrapoluje a vydá se varování.
- `sensitivity`: `peterson` nebo `neuber` potřebují `Rm` (ocel, 345-1725 MPa, jinak varování), `given` potřebuje
  Petersonovo `a`, `none` dává jen K_t. Poloměr vrubu `r` je poloměr zaoblení nebo drážky; u desky výchozí poloměr otvoru.
- `sigma_nom` nahradí jmenovité napětí z F, M nebo T.
- Deska v ohybu potřebuje `d`, `H`, `t` a `M`. d/H > 0,5 se odmítne. d/H > 0,3 dá varování (činitel šířky se
  extrapoluje). d/t > 7 dá varování a činitel nekonečné desky se vezme při d/t = 7 (proložení se neextrapoluje; mez tenké
  desky je 1,79).
- Nezahrnuto: deska s otvorem v ohybu v rovině, plastické chování vrubu (Neuberovo pravidlo), součinitele velikosti
  a povrchu.

### Kontroly
Samokontrola:
- Deska: proložení při d/H = 0 dává hodnotu nekonečné desky 3 (1e-12).
- Deska v ohybu: proložení nekonečné desky dává při d/t = 0 hodnotu 3 (Kirsch, povrch je v jednoosém tahu; 1e-12). Při
  d/t = 7 je do 3 % od hodnoty tenké desky (5 + 3 nu) / (3 + nu) = 1,788.
- Tyč: na každé hranici dvou rozsahů h/r dávají obě sady konstant téměř stejné K_t (největší relativní skok přes
  0 <= 2h/D <= 1 nejvýše 0,05; odhalí chybu opisu tabulky konstant). Publikované konstanty drážky v ohybu skáčou při
  h/r = 2 o 4,2 %, konstanty osazení v ohybu o 4,3 %.
Varování: drážka v tahu vždy dostane varování, že proložení může být až asi o 5 % pod hodnotou MKP (na nebezpečné
straně; viz Ověření). Rozhodnutí vlastníka 29. 11. 2026: jen varování, ke K_t se nic nepřičítá.
- S q: (K_f - 1) / (K_t - 1) = q (1e-12).

### Ověření
`tests/test_notch_kt_more.py`:
- Drážka, D = 240, h = 25, r = 75: K_t = 1,419 (ohyb) a 1,224 (krut), stejně jako řešené příklady publikované
  implementace týchž proložení [7] (3 číslice).
- Drážka proti MKP FEAB (tet10, 203 000 uzlů, prvek 0,6 mm u drážky, čistý moment nebo krouticí moment z dvojice sil na
  rozdělené koncové ploše), D = 30, d = 24, r = 3: ohyb MKP 1,914, proložení 1,921 (+0,4 %); krut MKP 1,452, proložení
  1,466 (+1,0 %). Pomalý test (`-m slow`) opakuje případ krutu na hrubší síti (48 000 uzlů, prvek 0,7 mm): MKP 1,453
  (-0,9 %; mez 3 %).
- Deska v ohybu proti MKP FEAB (tet10, prvek 0,3-0,4 mm u otvoru, čistý moment z dvojice sil na rozdělené koncové ploše,
  nu = 0,3): d/t = 3,57, d/H = 0,234: MKP 1,526, proložení 1,561 (+2,3 %); d/t = 4, d/H = 0,25: MKP 1,499, proložení
  1,530 (+2,0 %); d/t = 1, d/H = 0,125: MKP 1,848 (stejně se 76 000 i 191 000 uzly), proložení 1,996 (+8,0 %); d/t = 1,
  d/H = 0,05: MKP 1,963, proložení 2,135 (+8,8 %). Proložení je ve všech výpočtech na bezpečné straně. Rozdíl při
  d/t = 1 pochází z činitele nekonečné desky (teorie desek proti 3D tělesu); činitel šířky souhlasí s MKP na 0,6 %.
- Drážka v tahu proti MKP FEAB (tet10, prvek 0,1-0,3 mm u dna drážky, rovnoměrné zatížení koncové plochy; drážka hlubší
  než r má rovnoběžné boky), D = 30: d = 27, r = 3 (h/r = 0,5): MKP 2,090, proložení 2,052 (-1,8 %); d = 24, r = 3
  (h/r = 1): MKP 2,240 (2,244 na hrubší síti), proložení 2,183 (-2,5 %); d = 20, r = 2 (h/r = 2,5): MKP 2,595,
  proložení 2,538 (-2,2 %); d = 24, r = 1 (h/r = 3): MKP 3,425 s 911 000 uzly (3,537 s 80 000), proložení 3,251 (-5 %).
  Proložení je ve všech čtyřech výpočtech mírně nízko (na nebezpečné straně). Druhá publikovaná sada konstant pro tah ve
  stejném tvaru ([6]: C1 = 0,89 + 2,208 sqrt(h/r) - 0,094 h/r, ... s rozsahy 0,1-2 a 2-50) dává ve stejných bodech
  1,981, 2,061, 2,314 a 3,119 (o 5-12 % nízko), proto FEAB ponechává konstanty z [2].
- Proložení drážky klesají s větším poloměrem, krut < ohyb < tah, varování mimo rozsah h/r; pravidla rozsahu desky.

`tests/test_analytic_notch.py`:
- Nekonečná deska K_t = 3 (1e-12); d/H = 0,2 dává K_tn = 2,5065 (hodnota použitá v úloze submodelu SM1 ve FEA Studiu).
- Osazení v krutu, D/d = 1,5, r/d = 0,1: K_t = 1,41 proti odečtu z diagramu asi 1,4 (5 %; odečet z diagramu, na více
  číslic neověřeno).
- Všechna proložení tyče klesají s větším poloměrem a zůstávají nad 1.
- Neuberova konstanta při R_m = 100 kpsi: 0,0623 sqrt(in) jako v [3] (1e-4); K_f a sigma_fatigue ručně.

### Zdroje
1. W. D. Pilkey: Peterson's Stress Concentration Factors, 2. vydání. Wiley, New York, 1997. Diagram 4.1 (deska se středním
   otvorem, tah), diagramy 2.19 a 3.x (tyče s drážkou a s osazením), drážka v ohybu str. 122, drážka v krutu str. 128
   (podle K. R. Rushton, Aeronautical Quarterly 15, 1964), diagram 4.82 (nekonečná deska s otvorem v ohybu, podle Goodiera
   1936 a Reissnera 1945). (čísla diagramů a stran převzata z [7], v knize neověřena)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002. Tabulka 17.1
   (součinitele koncentrace napětí, stejná polynomiální proložení). (čísla případů neověřena)
3. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 9. vydání. McGraw-Hill, New York, 2011.
   Oddíl 6-10, rovnice 6-32 (K_f), 6-33 a 6-35a/b (Neuberova konstanta). (čísla rovnic neověřena)
4. R. E. Peterson: Stress Concentration Factors. Wiley, New York, 1974 (vrubová citlivost a = 0,0254 (2070 / R_m)^1,8 mm).
   (neověřeno)
5. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8. Strany 51-52
   (tvarový a vrubový součinitel, diagramy). Jen pro přehled. (přečteno 29. 11. 2026: diagramy neuvádějí D/d ani šířku
   desky, proložení FEAB jimi tedy nelze zkontrolovat)
6. Kalkulačky součinitele koncentrace napětí AmesWeb (cituje W. D. Pilkey: Formulas for Stress, Strain, and Structural
   Matrices, 2. vydání, Wiley, 2005): „U-shaped circumferential groove on a shaft“ (konstanty drážky; její sada pro tah se nepoužívá, viz Ověření), „Single circular
   hole in an infinite plate“ (3 - 0,947 sqrt(d/t) + 0,192 d/t), „Central circular hole in finite-width plate“ (činitel
   šířky 1 - 1,04 x + 1,22 x^2). https://amesweb.info/stress-concentration-factor-calculator/ (čteno 29. 11. 2026;
   sekundární zdroj, samotná kniha neověřena)
7. F-Chart Software: knihovna EES Mechanical Design, součinitele koncentrace napětí, funkce pro tyč s drážkou tvaru U
   v ohybu a krutu (řešené příklady 1,419 a 1,224). https://fchartsoftware.com/ees/mechanical_design/stress_concentration_factors/
   (čteno 29. 11. 2026; sekundární zdroj)
8. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 464-466, rovnice (78) a obrázky 5.35 až 5.44 (kontrola
   29. 11. 2026). Deska se středním otvorem v tahu: alpha = 2 + ((b - d) / b)^3 k oslabenému průřezu, rovnice (78a).
   S proložením FEAB se shoduje do 1,5 % pro d/H <= 0,5 (d/H = 0,2: 2,512 / 2,506; d/H = 0,5: 2,125 / 2,156). Diagramy
   kruhových tyčí, odečtené s přesností asi 0,05: drážka v tahu (obrázek 5.35), D/d = 1,1: r/d = 0,15 a 0,2 dávají 1,82
   a 1,67, FEAB 1,84 a 1,70; pro D/d >= 1,3 je diagram o 5 až 8 % pod FEAB (r/d = 0,2: diagram 1,80 až 1,85, FEAB 1,90
   až 2,01). Osazení v ohybu (obrázek 5.36), D/d = 1,1 a 2: do 3 % od FEAB; D/d = 1,03, r/d = 0,1: diagram asi 1,5, FEAB
   1,36. Kniha neuvádí zdroj svých diagramů. FEAB ponechává proložení podle Pilkeyho (kontroly MKP v Ověření).

## hertz_contact

### Účel
Hertzův styk dvou pružných těles: poloosy a a b stykové plochy, největší tlak p_max, střední tlak, přiblížení delta, tuhost
styku, největší smykové napětí pod povrchem a jeho hloubka. Případy: koule na kouli, koule na rovině, kulička v drážce,
zkřížené válce, obecná tělesa s hlavními poloměry, rovnoběžné válce (čárový styk).

### Metoda
- 1 / E* = (1 - nu1^2) / E1 + (1 - nu2^2) / E2. Poloměr > 0 vypuklý, < 0 vydutý, prázdný = rovina.
- Mezera h = A x^2 + B y^2, A <= B, z hlavních křivostí obou těles (hlavní roviny souhlasí) [1, 2].
- Eliptický styk, e^2 = 1 - (b/a)^2, úplné eliptické integrály K(e), E(e) [1, odd. 4.2]:
  - B / A = ((a/b)^2 E - K) / (K - E) dává b / a (hledání kořene);
  - a^3 = 3 F (K - E) / (2 pi E* A e^2), p0 = 3 F / (2 pi a b), delta = p0 b K / E*.
- Kruhový styk (A = B = 1 / 2R): a = (3 F R / (4 E*))^(1/3), delta = a^2 / R, p0 = 3 F / (2 pi a^2) [1, odd. 4.2].
- Napětí pod povrchem na ose: Boussinesqovo řešení bodové síly [1, rov. 3.20] integrované přes Hertzův tlak Gaussovou
  kvadraturou; tau_max = maximum (sigma_1 - sigma_3) / 2 přes hloubku.
- Rovnoběžné válce, F' = F / L, 1/R = 1/R1 + 1/R2: b = sqrt(4 F' R / (pi E*)), p0 = 2 F' / (pi b); napětí na ose
  v rovinné deformaci (McEwen) [1, odd. 4.2].

### Proč tato volba
Hertzovo řešení je standardní kontrola stykového napětí a tuhosti styku. Eliptický tvar s eliptickými integrály je přesný
v rámci Hertzových předpokladů; přibližné vzorce (např. Hamrock-Brewe) slouží jen jako kontrola. Numerická integrace napětí
pod povrchem platí jedním vzorcem pro každou eliptičnost.

### Vnitřní postup
- Rovnice eliptičnosti používá K - E a E / k^2 - K jako integrály bez odčítání blízkých čísel (Gauss-Legendre s 64 body
  pro m = 1 - k^2 < 0,1), takže téměř kruhový dotyk (B/A = 1,0001) je přesný.
- `case` volí geometrii. Drážka: x podél drážky (přímá), y napříč (poloměr drážky, vydutý). Zkřížené válce: osy pod 90°.
- Těleso 2 přebírá materiál tělesa 1, pokud jsou jeho pole prázdná. U různých materiálů používá napětí pod povrchem nu1.
- Hloubka tau_max se hledá na síti 40 hloubek a zpřesní se metodou zlatého řezu.
- Čárový styk: přiblížení závisí na velikosti těles a neuvádí se.
- Nezahrnuto: tření, nesouhlasné hlavní roviny, plasticita, okrajové jevy válců konečné délky.

### Kontroly
Samokontrola:
- Integrál tlaku přes elipsu se rovná F (Gaussova kvadratura, 1e-6).
- F ~ delta^1,5: delta(2F) / delta(F) = 2^(2/3) (1e-9).
- Boussinesqova kvadratura dává uzavřené tau_max na ose kruhového styku se stejnou silou [1, rov. 3.45] (2e-3).
- Čárový styk: pi b p0 / 2 = F' (1e-12); tau_max / p0 = 0,300 (5e-4).

### Ověření
`tests/test_analytic_contact.py`:
- Ocelová kulička R = 10 mm na rovině, F = 1 kN: a, delta, p0 podle uzavřeného vzorce (1e-12); tau_max = 0,31 p0
  v z = 0,48 a [1] (vypočteno 0,310 p0 v 0,481 a).
- Koule o poloměru 1e9 mm proti rovině: stejné a a delta (1e-8).
- Obecné těleso R_x = 40, R_y = 10 mm: a / b = 2,5006 proti Hamrock-Brewe 1,0339 (B/A)^0,636 = 2,496 (0,2 %, přibližný
  vzorec má 1 %); delta(8F) / delta(F) = 4 (1e-9); stejné zkřížené válce = koule na rovině.
- Kulička v těsné drážce: nižší p_max než na rovině, a > b.
- Rovnoběžné válce: b a p0 ručně (1e-12); tau_max = 0,300 p0 v z = 0,786 b [1].

### Zdroje
1. K. L. Johnson: Contact Mechanics. Cambridge University Press, Cambridge, 1985. Kapitola 3 (rov. 3.20 Boussinesq,
   rov. 3.45 napětí na ose), kapitola 4.2 (Hertzova teorie, eliptický styk). (čísla rovnic neověřena)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002.
   Kapitola 14 (stykové napětí, tabulka 14.1). (neověřeno)
3. B. J. Hamrock, D. E. Brewe: Simplified solution for stresses and deformations. Journal of Lubrication Technology 105
   (1983), 171-177 (přibližný vzorec eliptičnosti, jen v testu).

## helical_spring

### Účel
Válcové šroubovité pružiny z kruhového drátu (tlačné, tažné, zkrutné) a talířové pružiny. Šroubovité: tuhost, napětí
s korekčním součinitelem, délka na doraz, vzpěr tlačné pružiny, hmotnost a vlastní frekvence. Zkrutná pružina: úhlová tuhost
a ohybové napětí. Talířová pružina: síla, tuhost, síla v rovinné poloze a napětí v bodech OM a I-IV.

### Metoda
- Tlačná a tažná šroubovitá pružina, w = D / d [1, 2]:
  - tuhost R = G d^4 / (8 D^3 n), F = F0 + R s (tažná pružina s předpětím F0);
  - tau = 8 F D / (pi d^3), tau_k = k tau, k = (w + 0,5) / (w - 0,75) (Bergsträsser). Wahlův součinitel
    (4w - 1) / (4w - 4) + 0,615 / w se uvádí pro porovnání;
  - délka na doraz L_c = n_t d (výchozí n_t = n + 2);
  - vzpěrné stlačení [1]: s_K = L0 0,5 / (1 - G/E) [1 - sqrt(1 - (1 - G/E) / (0,5 + G/E) (pi D / (nu L0))^2)],
    nu = součinitel uložení (0,5 oba konce vetknuté, 0,7, 1 oba konce vedené a volně otočné, 2 jeden konec volný);
    záporný výraz pod odmocninou = bez vzpěru;
  - vlastní frekvence (oba konce vetknuté) f_e = d / (2 pi n D^2) sqrt(G / (2 rho)) = (1/2) sqrt(R / m).
- Zkrutná pružina [3]: R_M = E d^4 / (64 D n) na radián, sigma = 32 M / (pi d^3), sigma_q = q sigma,
  q = (w + 0,07) / (w - 0,75).
- Talířová pružina, Almen-László [4, 5], delta = De / Di:
  - K1 = (1/pi) ((delta - 1) / delta)^2 / ((delta + 1) / (delta - 1) - 2 / ln delta),
    K2 = (6/pi) ((delta - 1) / ln delta - 1) / ln delta, K3 = (3/pi) (delta - 1) / ln delta;
  - F = 4 E / (1 - mu^2) t^4 / (K1 De^2) (s/t) [(h0/t - s/t)(h0/t - s/(2t)) + 1];
  - napětí v bodech OM, I, II, III, IV (záporné = tlak) podle normových vzorců s K1, K2, K3.

### Proč tato volba
Jsou to standardní uzavřené vzorce návrhu pružin (EN 13906 a norma talířových pružin). Potřebují jen rozměry a pružné
konstanty a dávají stejná čísla jako tabulky výrobců pružin.

### Vnitřní postup
- `type` volí pružinu. Zadejte `s` nebo `F` (talíř: `s` nebo `F`; pro sílu se F(s) vzorkuje na 0..h0 (400 intervalů).
  Síla nad největší vzorkovanou silou se odmítne. První průsečík (zatěžování od s = 0) se najde půlením intervalu; další
  stlačení se stejnou silou jsou v `s_other_roots` a ve varování).
  Výchozí materiál: pružinová ocel G = 81,5 GPa, E = 206 GPa, rho = 7,85e-9 t/mm^3.
- Tlačná pružina s `L0`: stlačení na doraz s_c, síla, nekorigované napětí tau_c (statická kontrola EN 13906-1) a
  korigované napětí tau_kc = k tau_c na doraz, s_K a stav vzpěru. Stlačení nad s_K
  vydá varování.
- Varování: index w mimo 4-20, talíř s > 0,75 h0, h0/t > sqrt(2) (klesající charakteristika), De/Di mimo 1,5-3,5.
- Nezahrnuto: meze materiálu (dovolená napětí, únavové diagramy), oka tažných pružin, ramena zkrutných pružin, tření
  v sadách talířů, dosedací plošky (K4 = 1).

### Kontroly
Samokontrola:
- Šroubovitá: tuhost z energie krutu drátu 4 G Ip / (pi D^3 n) (1e-12); napětí ze stlačení G d s / (pi n D^2) se rovná
  8 F D / (pi d^3) (1e-12); f_e = (1/2) sqrt(R / m) (1e-12).
- Zkrutná pružina: tuhost z energie ohybu E I / (pi D n) (1e-12).
- Talíř: F(h0) = 4 E t^3 h0 / ((1 - mu^2) K1 De^2) (1e-12); analytická tuhost proti centrální diferenci (1e-6).

### Ověření
`tests/test_analytic_springs.py`:
- d = 4, D = 32, n = 8, G = 78,5 GPa: R ručně; f_e proti zkrácenému vzorci pro ocel 3,56e5 d / (n D^2) z [1] (vypočteno
  177,06 / odkaz 177,0 Hz, 0,03 %).
- Mez vzpěru L0 / D = 5,16 (ocel, oba konce vetknuté): o 1 % níže stabilní, o 1 % výše s_K > 0.
- Talířové pružiny De 40 / Di 20,4 mm proti tabulce ČSN 02 6060 v [5, s. 637] (E = 210 GPa):
  t = 2,0, h0 = 1,1: F(h0) 7399 N, F(0,75 h0) 5812 N, sigma_III 1678 MPa - vypočteno 7399 / 5812 / 1678 (pod 0,05 %);
  t = 2,2, h0 = 0,9: 8058 / 6201 / 1420 - vypočteno 8058 / 6201 / 1420; t = 1,0, h0 = 1,4: 1177 / 1153 / 1454 - vypočteno
  1177 / 1153 / 1454.
- Zkrutná a tažná pružina ručně.

### Zdroje
1. EN 13906-1:2013 Cylindrical helical springs made from round wire and bar - Calculation and design - Part 1: Compression
   springs. CEN, Brusel, 2013. (norma nepřečtena; její rovnice (4) až (9), (12), (15) a (20) potvrzuje výběr v [5],
   s. 623-624: R = G d^4 / (8 D^3 n), tau = 8 D F / (pi d^3) = G d s / (pi n D^2), tau_k = k tau, n_t = n + 2,
   L_c <= n_t d, f_e = 3560 d / (n D^2) sqrt(G / rho) s G v N/mm^2 a rho v kg/dm^3, což je vzorec FEAB v jiných jednotkách)
2. EN 13906-2:2013 Part 2: Extension springs. CEN, 2013. (neověřeno)
3. EN 13906-3:2014 Part 3: Torsion springs. CEN, 2014. (neověřeno)
4. EN 16983:2016 Disc springs - Calculation. CEN, 2016 (vzorce Almen-László, shodné s DIN 2092). (norma nepřečtena;
   výsledky FEAB souhlasí s tabulkou v [5], s. 637)
5. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8. Strany 620-639
   (šroubovité pružiny podle ČSN EN 13906-1, -2; talířové pružiny podle ČSN 02 6060, tabulka na s. 637).
6. J. O. Almen, A. László: The uniform-section disk spring. Transactions of the ASME 58 (1936), 305-314.
7. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 979-980: y = 8 D^3 n F / (d^4 G) a tau = 8 phi D F /
   (pi d^3) s Wahlovým součinitelem phi = (D/d - 0,25) / (D/d - 1) + 0,615 / (D/d); s. 190, rovnice (137): k = d^4 G /
   (8 i D^3). FEAB používá Bergsträsserův součinitel podle EN 13906-1 a Wahlův uvádí pro porovnání (kontrola 29. 11. 2026).

## impact

### Účel
Hmota padá z výšky (nebo naráží rychlostí) na pružný cíl: lineární pružinu, nosník (tuhost v místě nárazu) nebo rovinný
povrch přes Hertzovu kouli. Výsledky: statický a největší průhyb, největší síla, dynamický součinitel, doba styku a u nosníku
největší moment a napětí.

### Metoda
- Lineární cíl s tíhou, energetická rovnováha m g (h + delta) = k delta^2 / 2 [1, 2]:
  - delta_st = m g / k, delta_max = delta_st (1 + sqrt(1 + 2 h / delta_st)), F_max = k delta_max;
  - dynamický součinitel 1 + sqrt(1 + 2h / delta_st) (2 pro náhlé zatížení, h = 0);
  - doba styku t = (pi + 2 arcsin(delta_st / A)) / omega, omega = sqrt(k/m), A = sqrt(delta_st^2 + (v0 / omega)^2).
- Bez tíhy (vodorovný náraz): delta_max = v0 sqrt(m/k), t = pi sqrt(m/k).
- Tuhost nosníku v místě nárazu: 48 EI / L^3 (prostě uložený, střed), 3 EI / L^3 (konzola, konec), 192 EI / L^3 (oboustranně
  vetknutý, střed); M_max = F_max L / 4, F_max L, F_max L / 8.
- Hertzova koule na rovině [3, odd. 11.4]: delta_max = (15 m v^2 / (16 E* sqrt(R)))^(2/5),
  F_max = 4/3 E* sqrt(R) delta_max^1,5, t_c = 2 delta_max / v int_0^1 dx / sqrt(1 - x^(5/2)) = 2,94 delta_max / v.

### Proč tato volba
Energetická metoda je standardní první kontrola rázového zatížení. Je na straně bezpečnosti, protože zanedbává hmotnost cíle
a všechny ztráty. Kvazistatický Hertzův ráz dává největší sílu a dobu tvrdého styku.

### Vnitřní postup
- `target` volí model. Zadejte `h` nebo `v0` (h = v0^2 / 2g, g = 9810 mm/s^2).
- `gravity` = false pro vodorovný náraz. Hertzův model vždy zanedbává tíhu během styku.
- Napětí v nosníku používá průřezový modul `W`, pokud je zadán.
- Nezahrnuto: hmotnost cíle a jeho vyšší tvary, tlumení, místní plasticita, napěťové vlny.

### Kontroly
Samokontrola:
- h = 0 dává dynamický součinitel 2 (1e-12).
- Energetická rovnováha k delta_max^2 / 2 = m g (h + delta_max) (1e-12); bez tíhy k delta_max^2 / 2 = m v0^2 / 2.
- Hertz: 8/15 E* sqrt(R) delta_max^2,5 = m v^2 / 2 (1e-12); časová konstanta Gaussovou kvadraturou je 2,9432 (1e-4).

### Ověření
`tests/test_analytic_impact.py`:
- Náhlé zatížení: součinitel 2, doba styku 2 pi / omega.
- m = 10 kg, k = 1000 N/mm, h = 100 mm: delta_max = 4,5286 mm ručně (1e-12), dynamický součinitel 46,16.
- Vodorovný náraz ručně; tuhost a moment konzoly ručně.
- Ocelová kulička R = 10 mm, 1 g, 1 m/s na oceli: delta_max podle vzorce z [3] (1e-12); t_c = 2,94 delta_max / v (2e-3).

### Zdroje
1. S. P. Timoshenko, J. M. Gere: Mechanics of Materials. Van Nostrand Reinhold, New York, 1972. Rázové zatížení
   (kapitola 11). (kapitola neověřena)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7. vydání. McGraw-Hill, New York, 2002.
   Kapitola 16 (dynamická a teplotní napětí, ráz). (neověřeno)
3. K. L. Johnson: Contact Mechanics. Cambridge University Press, Cambridge, 1985. Oddíl 11.4 (ráz pružných těles).
   (oddíl neověřen)

## bonded_lap

### Účel
Smykové napětí v lepidle jednostřižného nebo dvojstřižného přeplátovaného spoje (špička proti střední hodnotě F / (b L))
a u jednostřižného spoje ohybový moment na konci přeplátování a odhad odlupovacího napětí.

### Metoda
- Volkersenův model smykového zpoždění, jedna spára, síla P na šířku [1, 3]: tau'' = lambda^2 tau,
  lambda^2 = (G_a / t_a) (1 / (E1 t1) + 1 / (E2 t2)), s tau'(0) = -(G_a / t_a) P / (E1 t1) a
  tau'(L) = (G_a / t_a) P / (E2 t2) (síla P vstupuje do adherendu 1 v x = 0 a vystupuje z adherendu 2 v x = L).
  Stejné adherendy: tau_max / tau_avg = (lambda L / 2) coth(lambda L / 2).
- Dvojstřižný spoj: každá ze dvou spár nese F / 2 mezi vnějším adherendem a polovinou vnitřního adherendu.
- Součinitel momentu podle Golanda a Reissnera (jednostřižný spoj, stejné adherendy) [2]:
  k = cosh(u c) / (cosh(u c) + 2 sqrt(2) sinh(u c)), u = (1/t) sqrt(3 (1 - nu^2) sigma / (2E)), sigma = P / t, c = L / 2;
  moment na konci M0 = k P t / 2.
- Odhad odlupovacího napětí (odvození FEAB): oba adherendy jsou desky na pružném lepidle (modul E_a / t_a) zatížené
  opačnými koncovými momenty M0, dlouhé přeplátování (hodnota není ověřena proti Goland-Reissnerovi; je to horní odhad,
  varování to říká; tau(x) má exponenciální tvar A exp(-lambda x) + B exp(-lambda (L - x)), který nepřeteče ani pro
  lambda L několik set): sigma_peel = 2 beta^2 M0, beta^4 = E_a / (2 D t_a),
  D = E t^3 / (12 (1 - nu^2)).

### Proč tato volba
Volkersenův model dává špičku smyku na koncích přeplátování v uzavřeném tvaru a ukazuje vliv délky přeplátování a tuhosti
adherendů. Součinitel podle Golanda a Reissnera dává moment od excentricity jednostřižného spoje. Odlupovací napětí úplného
řešení Golanda a Reissnera nebylo k dispozici v ověřeném tvaru; FEAB dává odhad stejného řádu jen z koncového momentu a výslovně
to uvádí.

### Vnitřní postup
- `joint` = single nebo double. Prázdný adherend 2 přebírá hodnoty adherendu 1. Dvojstřižný spoj: `t2` = celá tloušťka
  vnitřního adherendu.
- Prázdné `Ea` = 2 (1 + 0,4) G_a.
- Průběh tau(x) se uvádí v `points` místech.
- Nezahrnuto: ohyb adherendů ve smyku (smyk podle Golanda a Reissnera), člen koncové posouvající síly v odlupovacím napětí,
  plasticita lepidla, výronek lepidla, teplotní nesoulad.

### Kontroly
Samokontrola:
- Integrál tau přes přeplátování se rovná P (uzavřený tvar exponenciálního řešení, 1e-10).
- tau_avg <= tau_max.
- Stejné adherendy: tau_max / tau_avg = (lambda L/2) coth(lambda L/2) (1e-10).
- Součinitel k podle Golanda a Reissnera mezi 1 / (1 + 2 sqrt 2) a 1.

### Ověření
`tests/test_analytic_bonded.py`:
- Hliník 1,6 mm, G_a = 1000 MPa, t_a = 0,2 mm, L = 12,5 mm, 5 kN na 25 mm: tau_avg = 16 MPa, tau_max = 31,34 MPa
  = 1,959 tau_avg podle vzorce s coth (1e-12).
- Tuhé adherendy (E = 1e13 MPa): tau_max = F / (b L) (1e-4).
- Různé adherendy: špička je na konci poddajnějšího adherendu; dvojstřižný spoj s t_vnitřní = 2 t_vnější je vyvážený.
- Součinitel k: 1 pro malé zatížení, 0,261 pro velké zatížení (1e-9).

### Zdroje
1. O. Volkersen: Die Nietkraftverteilung in zugbeanspruchten Nietverbindungen mit konstanten Laschenquerschnitten.
   Luftfahrtforschung 15 (1938), 41-47.
2. M. Goland, E. Reissner: The stresses in cemented joints. Journal of Applied Mechanics 11 (1944), A17-A27.
3. L. F. M. da Silva, P. J. C. das Neves, R. D. Adams, J. K. Spelt: Analytical models of adhesively bonded joints - Part I:
   Literature survey. International Journal of Adhesion and Adhesives 29 (2009), 319-330. (neověřeno)
4. M. Hetényi: Beams on Elastic Foundation. University of Michigan Press, Ann Arbor, 1946 (koncový moment na polonekonečném
   nosníku, použito pro odhad odlupovacího napětí). (neověřeno)

## snap_fit

### Účel
Západkový háček (konzola) plastového dílu: přetvoření u kořene při průhybu o podříznutí proti dovolenému přetvoření,
síla průhybu a síly pro zacvaknutí a uvolnění.

### Metoda
- Dovolený průhyb ramene obdélníkového průřezu (Bayer): stálý průřez y = 2/3 eps L^2 / h; tloušťka klesající na h/2
  ke konci y = 1,09 eps L^2 / h. Kalkulačka vztah obrátí: eps = y h / (c L^2).
- Síla průhybu P = b h^2 E_s eps / (6 L), E_s = sečný modul při tomto přetvoření.
- Síla zacvaknutí W = P (mu + tan alfa) / (1 - mu tan alfa); síla uvolnění se zpětným úhlem (90 st. nebo
  mu tan alfa >= 1: samosvorné).

### Proč tato volba
Návrhové vztahy výrobců plastů; rychlé dimenzování před nelineární kontrolou háčku MKP.

### Vnitřní postup
`feab/analytic/machine.py`, `SnapFitCalc`; řádek dovoleného přetvoření při zadaném `eps_allow`.

### Kontroly
Kontrola (stálý průřez): P = 3 E I y / L^3 a eps = P L h / (2 E I) z teorie nosníku na 1e-12.

### Ověření
`tests/test_analytic_machine.py::test_snap_fit_bayer`: přetvoření, síla a síla zacvaknutí ručně; zúžený háček má
přetvoření menší o (2/3) / 1,09; zpětný úhel 90 st. je samosvorný; řádek využití.

### Zdroje
1. Bayer MaterialScience: Snap-Fit Joints for Plastics - A Design Guide. (neověřeno)

## friction

### Účel
Coulombovo tření tří strojních případů: tíha na nakloněné rovině, pohybový šroub, řemen na kladce.

### Metoda
- Nakloněná rovina: síla podél roviny F_nahoru = G (sin a + mu cos a), F_dolů = G (mu cos a - sin a); samosvornost
  při tan a <= mu.
- Pohybový šroub: T_zdvih = F d2 / 2 tan(phi + rho'), T_spouštění = F d2 / 2 tan(rho' - phi), phi = atan(stoupání /
  (pi d2)), rho' = atan(mu / cos(beta / 2)); účinnost tan phi / tan(phi + rho'); samosvornost při phi <= rho'.
- Řemen (Euler-Eytelwein): T1 / T2 = exp(mu' theta), mu' = mu / sin(gama / 2) pro klínový řemen, F = T1 - T2.

### Proč tato volba
Uzavřené vztahy učebnic; šroub bez tření pod hlavou (pro šroubový spoj ho má kalkulačka VDI 2230).

### Vnitřní postup
`feab/analytic/machine.py`, `FrictionCalc` (`case`).

### Kontroly
Kontroly: F_nahoru = G sin(a + rho) / cos rho; účinnost = F stoupání / (2 pi T_zdvih); ln(T1 / T2) = mu' theta.
Chybějící pole případu: chyba.

### Ověření
`tests/test_analytic_machine.py::test_friction_cases`: tři případy ručně (pohybový šroub M10, plochý a klínový řemen).

### Zdroje
1. J. E. Shigley, C. R. Mischke: Mechanical Engineering Design. McGraw-Hill (pohybové šrouby, řemeny).
2. H. Wittel et al.: Roloff/Matek Maschinenelemente. Springer Vieweg (třecí úhel závitu rho').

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
`feab/analytic/machine.py`, `DampingCalc`: právě jedna vstupní hodnota, nebo dvojice pro Rayleigha.

### Kontroly
Kontroly: logaritmický dekrement zpět na zeta, oba body Rayleigha na 1e-12; dvě vstupní hodnoty nebo zeta >= 1:
chyba.

### Ověření
`tests/test_analytic_machine.py::test_damping_conversions_and_rayleigh`: všech pět vstupů zeta = 0,02 dá Q = 25.

### Zdroje
1. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998.

## drop

### Účel
Zabalená nebo uchycená hmota puštěná z výšky: rychlost a energie dopadu, rázový pulz na lineárním tlumiči (půlsinus)
nebo na brzdné dráze, změna rychlosti a náhradní statické zatížení.

### Metoda
v = sqrt(2 g h); lineární tlumič k: netlumený dopad z `impact` bez tíže, a = v sqrt(k / m), T = pi sqrt(m / k),
delta_v = 2 v (pružný); brzdná dráha d: a = v^2 / (2 d), T = 2 d / v, delta_v = (1 + e) v; F_náhradní = m a.

### Proč tato volba
Návrhový ráz zařízení (půlsinusový pulz) a zatížení uchycení; vlastní odezva konstrukce potřebuje spektrum odezvy
(`response_spectrum`).

### Vnitřní postup
`feab/analytic/machine.py`, `DropCalc`; případ tlumiče volá `impact.linear_impact` (jeden model pružného dopadu).

### Kontroly
Kontroly: změna rychlosti půlsinu 2 a T / pi = 2 v; energie m a d = m v^2 / 2.

### Ověření
`tests/test_analytic_machine.py::test_drop_pulse_and_stopping_distance`: 2 kg z 1 m na 200 N/mm ručně; a / g = h / d.

### Zdroje
1. C. M. Harris, A. G. Piersol: Harris' Shock and Vibration Handbook. McGraw-Hill (půlsinusový pulz).

## convection

### Účel
Součinitel přestupu tepla h [W/(m^2 K)] standardních případů pro podmínku `convection` tepelných analýz: rovinná
deska nebo válec v proudu, vnitřek trubky, svislá deska nebo vodorovný válec v klidné tekutině.

### Metoda
Vlastnosti při teplotě filmu (vzduch za 1 atm z tabulky A.4 Incropery, lineárně mezi 250 a 500 K, nebo zadané k,
nu, Pr, beta); Re = u L / nu, Ra = g beta dT L^3 / (nu alfa); Nu: laminární deska 0,664 Re^1/2 Pr^1/3, smíšená deska
(0,037 Re^4/5 - 871) Pr^1/3, Churchill-Bernstein (válec), 3,66 / Dittus-Boelter 0,023 Re^4/5 Pr^n (trubka),
Churchill-Chu (svislá deska, vodorovný válec); h = Nu k / L.

### Proč tato volba
Korelace učebnic sdílení tepla s jejich rozsahy; hodnota jde přímo do okrajové podmínky přestupu.

### Vnitřní postup
`feab/analytic/convection.py`, `ConvectionCalc`; varování mimo rozsah korelace (přechod v trubce, Re >= 1e7,
Ra > 1e12).

### Kontroly
Kontrola h L / k = Nu; teplota filmu mimo tabulku vzduchu, nucený případ bez rychlosti: chyba.

### Ověření
`tests/test_analytic_machine.py::test_convection_correlations`: tabulka vzduchu při 300 K, laminární deska a
Dittus-Boelter ručně, svislá deska v klidném vzduchu v obvyklých 3 ... 6 W/(m^2 K).

### Zdroje
1. F. P. Incropera, D. P. DeWitt et al.: Fundamentals of Heat and Mass Transfer, 6. vydání. Wiley, 2007 (tabulka A.4,
rov. 7.30, 7.38, 7.54, 8.60, 9.26, 9.34).

## fdm_print

### Účel
Náhradní materiál dílu tištěného FDM: tuhost v rovině vrstvy a napříč vrstvami, pevnost a hustota z filamentu,
obvodových stěn, hustoty a vzoru výplně; výsledkem je ortotropní materiál pro model MKP (osa 3 = směr stavby).

### Metoda
phi = min(1, 2 stěny w / T); E_xy = E (phi + (1 - phi) C_xy rho^n_xy); E_z = k_z E (phi + (1 - phi) C_z rho^n_z);
X = Rm (phi + (1 - phi) rho^n_xy), Z = k_zs Rm (phi + (1 - phi) rho^n_z); rho_eff = rho (phi + (1 - phi) rho_výplň);
součinitele vzoru (C, n) ve tvaru Gibson-Ashby: přímočarý a mřížka (0,5, 1) v rovině, trojúhelníky (1/3, 1), gyroid
(1, 2), plástev (1,5, 3); ve směru z (1, 1), gyroid (1, 2).

### Proč tato volba
Rozmazaný odhad je to, co potřebuje návrh tištěných konzol: jeden ortotropní materiál na díl, slabý směr napříč
vrstvami výslovně; součinitele jsou vstupy ke kalibraci zkouškami.

### Vnitřní postup
`feab/analytic/printing.py`, `FdmPrintCalc`; `results.material` jde do `add_material(..., orientation=<souřadný systém
se z ve směru stavby>)`.

### Kontroly
Kontrola: plná přímočará výplň bez stěn a bez součinitele vrstev dá E_z = E (1e-12).

### Ověření
`tests/test_analytic_machine.py::test_fdm_print_equivalent_material`: pravidlo směsi ručně, stěny vyplňující tenkou
stěnu dají modul filamentu, materiál z add_material je ortotropní s E3 = E_z.

### Zdroje
1. L. J. Gibson, M. F. Ashby: Cellular Solids, 2. vydání. Cambridge University Press, 1997 (E* / E = C rho^n).
2. Součinitele vzorů a vrstev k_z, k_zs: typické hodnoty literatury o dílech FDM. (neověřeno)
