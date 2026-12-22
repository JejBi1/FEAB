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
- f_Z z tabulky podle drsnosti: závit + dosedací plochy + vnitřní styky; s příčným zatížením F_Q platí větší hodnoty
  tabulky (drsnost 10 až 40 um: 3 + 2 x 4,5 + 2,5 um místo 3 + 2 x 3 + 2). (hodnoty zpaměti, neověřeno proti normě)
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
  protlačení 0,6 pi d_m t_p f_u / gamma_M2, otlačení k1 alpha_b f_u d t / gamma_M2 (deska mezi dvěma střižnými rovinami nese
  sílu obou, 2 F_v,Ed); prokluz 3.9 s F_p,C = 0,7 f_ub A_s; gamma_M2 = gamma_M3 = 1,25.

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
- Ohybový moment šroubu M_b jde se silou F_A, jeho rozkmit je M_b (1 - F_A,min / F_A). Řádek únavy ho počítá:
  sigma_a = |F_SA rozkmit| / (2 A_s) + M_b rozkmit / (2 W_s), W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi). Statický řádek ohybu
  je informativní.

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
  - du_rot = volné radiální zvětšení díry rotujícího náboje minus zvětšení povrchu hřídele (Lamého řešení s objemovou silou rho omega^2 r).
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
- Lamého radiální posuvy náboje a hřídele pod vypočteným p uzavřou radiální mezeru U_eff / 2 (1e-10). Používá Lamého
  válec (`vessels.cylinder`), ne vzorec pro tlak.
- Stejné materiály, plná hřídel: p = E U_eff (1 - Q_a^2) / (2 D_F) (1e-12).
- Stejné alpha a stejná teplota: tepelná změna je nulová.

### Ověření
`tests/test_analytic_vessels.py`:
- Ocelová hřídel i náboj, D_F = 50, D_a = 100, U = 0,05 mm: p = 78,75 MPa, sigma_t v díře náboje 131,25 MPa, moment ručně (1e-12).
- Hliníkový náboj na ocelové hřídeli, obojí při 80 °C: dU = D_F (alpha_s - alpha_h) dT = -0,033 mm (1e-12).
- Vyhlazení 0,8 (4 + 6) um a teplota nasazení ručně (1e-12).
- Při vlastních otáčkách uvolnění je provozní tlak press_fit nulový (1e-9); napětí v díře duté hřídele ručně (1e-12).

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

## key_spline

### Účel
Spojení hřídele s nábojem, které přenáší krouticí moment tvarem: těsné pero, evolventní drážkování nebo rovnoboké
drážkování. Kalkulačka dává tlak na bocích na straně hřídele a na straně náboje, napětí pera ve střihu, dovolené
hodnoty a potřebnou délku.

### Metoda
- Špičkový moment T_max = K_A T.
- Těsné pero, DIN 6892 metoda C [2]: p = 2 T_max K_lambda / (d h' l_tr n phi).
  - h' = t1 na straně hřídele. Na straně náboje h' = min(h - t1, t2); u per DIN 6885-1 je t1 + t2 > h, takže je to h - t1.
  - l_tr = l - b (tvar A), l - b/2 (tvar C), l (tvar B), nejvýše délka náboje L_hub.
  - phi = 1 pro jedno pero, 0,75 pro dvě pera po 180°.
  - Střih pera tau = 2 T_max K_lambda / (d b l_tr n phi).
  - Rozměry pera b x h, t1, t2 se berou z DIN 6885-1 [1] podle d (26 řádků, d nad 6 do 500 mm), nejsou-li zadány.
- Evolventní drážkování, DIN 5480 [3], Roloff/Matek [5] rovnice (12.2): p = 2 T_max / (d_m h' L z phi), phi = 0,75
  (nese 75 % zubů; `phi` lze zadat, např. 0,5, které některé české texty uvádějí pro evolventní a jemné drážkování).
  - d_m = roztečný průměr m z; h' = 0,5 (d_a1 - (d_a2 + 0,16 m)) s průměry hlav DIN 5480 d_a1 = d_B - 0,2 m (hřídel)
    a d_a2 = d_B - 2 m (náboj), tedy h' = 0,82 m (0,16 m na sražení hlav).
  - Před 4. 12. 2026 FEAB počítal d_m = d_B - 1,1 m a h' = 0,9 m (bez sražení): tlaky asi o 10 % nižší.
- Rovnoboké drážkování, ISO 14 / DIN 5462 [4], Roloff/Matek [5] rovnice (12.2): týž vzorec s d_m = (D + d) / 2
  a h' = (D - d) / 2 - 2 g (kniha: ~ 0,4 (D - d)).
- U obou druhů drážkování lze d_m a h' zadat.
- Dovolený tlak p_D = f_S Re / S_F, nebo zadaný p_allow.
  - Pero: Re = min(Re_shaft, Re_key) na straně hřídele a min(Re_hub, Re_key) na straně náboje.
  - Drážkování: Re hřídele a Re náboje.
  - Dovolený střih pera: Re_key / (sqrt 3 S_F).
- Potřebná délka: nosná délka krát největší využití; u pera se přičtou zaoblené konce.

### Proč tato volba
Střední tlak na bocích je návrhová kontrola DIN 6892 i učebnic. Stačí mu rozměry. Nerovnoměrné zatížení po délce
dlouhého pera vstupuje přes K_lambda.

### Vnitřní postup
- Kód: `feab/analytic/mech_joints.py`, `KeySplineCalc`. Tabulka `KEYS` obsahuje DIN 6885-1.
- Řádky posudku: p_shaft, p_hub a u pera tau_key.
- Varování:
  - pero s l > 1,3 d (zatížení po délce pera je nerovnoměrné);
  - drážkování s L > 1,5 d_m.
- Sražení pera a drážky se zanedbávají.

### Kontroly
Vlastní kontrola:
- p h' l_tr d n phi / (2 T_max K_lambda) = 1 (1e-12).
- Při vypočtené potřebné délce je největší využití přesně 1 (1e-12).
- Drážkování: p d_m h' L z phi / (2 T_max) = 1.

### Ověření
`tests/test_analytic_mech_joints.py`. Hodnoty jsou přepočteny ručně vzorci pramenů; tištěný řešený příklad nebyl
k dispozici.
- Řádky DIN 6885-1 pro d = 30; 30,01 a 45; d = 600 se odmítne.
- d = 45, l = 56 tvar A, T = 500 N m:
  - l_tr = 42;
  - p_shaft = F_t / (5,5 x 42), p_hub = F_t / (3,5 x 42), tau = F_t / (14 x 42);
  - dovolené hodnoty 295, 250 a 295 / sqrt 3 MPa;
  - potřebná délka.
- Dvě pera tvaru B s K_A = 1,5.
- ISO 14 8 x 36 x 40 s g = 0,3 a DIN 5480 W 45 x 2 x 21 ručně (d_m = 42, h' = 1,64).
- Odmítnutí: chybí d nebo modul, l_tr <= 0, t1 >= h, tři pera.

`tests/test_analytic_verification.py`:
- Celá tabulka DIN 6885-1 proti publikované tabulce [6] (26 řádků, b, h, t1, t2).
- Řešený příklad [7]: d = 40 mm, T = 500 N m, pero 12 x 8 x 80 tvar A, l_tr = 68 mm: p_shaft = 73,5 MPa (h' = t1),
  p_hub = 122,5 MPa (h' = h - t1), p_zul,hub = 0,9 R_e = 238,5 MPa (f_S = 0,9).
- Tabulka DIN 5480 TB 12-4b z [5] (W 20 x 1,25 x 14, 45 x 2 x 21, 55 x 3 x 17, 90 x 5 x 16): d = m z, d_a1 = d_B - 0,2 m,
  d_a2 = d_B - 2 m a z nich d_m, h' kalkulátoru.
- Úloha 12.3 z [8] (drážkování DIN ISO 14 - 6 x 26 x 30, 12 kW při 1600 1/min, K_A = 2, d_m = 28, h' = 1,6 mm,
  p_zul ~ 65 MPa): vytištěno L ~ 22 mm; zde L_req = 21,9 mm a p = 64,6 MPa při L = 22 mm (phi = 0,75).
- Jemné drážkování z [9] (d = 42, h = 2 mm, z = 38, l = 75 mm, M_k = 2 992 000 N mm, podíl 0,5): p = 49,99 MPa.

### Zdroje
1. DIN 6885-1:1968 Mitnehmerverbindungen ohne Anzug; Paßfedern, Nuten, hohe Form. (tabulka ověřena proti [6])
2. DIN 6892:2012-08 Mitnehmerverbindungen ohne Anzug - Passfedern - Berechnung und Gestaltung. Nahrazena DIN 6892:2025-10.
   (norma nečtena: metoda C s h' = t1 v hřídeli a h - t1 v náboji podle [7] a de.wikipedia „Passfeder“; f_S normy
   (příručka eAssistant, tabulka B.1: pero 1,1-1,4, hřídel 1,3-1,7, náboj z oceli 1,5, z šedé litiny 2,0) se ve výchozím
   stavu nepoužije, f_S = 1 je na straně bezpečnosti.) Cvičný list kurzu („WNV Aufgaben 1“, Bildungsportal Sachsen)
   uvádí týž vzorec s K_lambda = 1 a phi = 0,75 pro dvě pera.
3. DIN 5480-1:2006 Passverzahnungen mit Evolventenflanken und Bezugsdurchmesser. (norma nečtena; průměry hlav
   z tabulky TB 12-4b v [5])
4. ISO 14:1982 Straight-sided splines for cylindrical shafts with internal centering. (norma nečtena; vzorec podle [5])
5. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21. vydání, Springer Vieweg 2013 (čteno 4. 12. 2026), 12.2.2 (rovnice 12.2, drážkování), tabulka TB 12-4b (výtah z DIN 5480).
6. fasten.it: DIN 6885-1 (1968), tabulka rozměrů per a drážek (čteno 4. 12. 2026); řádky 10 až 110 mm také na dswerk.de.
7. maschinenbaurechner.de: Passfeder DIN 6892, řešený příklad (čteno 4. 12. 2026).
8. Roloff/Matek Maschinenelemente Aufgabensammlung, 12. vyd. Vieweg 2003 (s. 222) a 15. vyd. Vieweg+Teubner 2010,
   úloha 12.3 (výsledky čteny 4. 12. 2026).
9. VUT Brno, bakalářská práce „Pásové vozidlo pro dopravu nákladu“ (2024), oddíl 5.2, s. 48-49 (vut.cz).
Vzorce drážkování a průměry hlav DIN 5480 jsou ověřeny proti textu a tabulce [5], tlak proti [8] (rovnoboké) a [9];
vytištěný příklad evolventního drážkování DIN 5480 (h' = 0,82 m) se nenašel (prohledány Roloff/Matek, Decker,
Haberhauer, Niemann, materiály KISSsoft a eAssistant; příručka eAssistant, kapitola 18, uvádí jen vstupy příkladu
DIN ISO 14 podle Niemanna, bez výsledků).

## pin

### Účel
Spoje s čepy a kolíky ve strojírenství:
- čep ve vidlici a oku;
- čep v jednostřižném spoji dvou plechů;
- příčný kolík hřídelem a nábojem pod krouticím momentem;
- podélný kolík ve spáře hřídele a náboje.

Kalkulačka dává napětí ve střihu, tlak v otlačení a napětí v ohybu proti dovoleným hodnotám.

### Metoda
Všechny vzorce jsou podle Roloff/Matek [1]. F_max = K_A F a T_max = K_A T.
- Vidlice (dvojstřižný čep):
  - největší smykové napětí v neutrální ose tau_max = 4/3 F / (2 A) (Roloff/Matek rovnice 9.3; před 4. 12. 2026
    střední hodnota F / (2 A));
  - otlačení p_S = F / (d t_S) v oku a p_G = F / (2 d t_G) ve vidlici;
  - ohyb sigma_b = M / (pi d^3 / 32), kde M = F (t_S + 2 t_G) / 8 pro volně uložený čep, F t_S / 8 pro čep
    s přesahem ve vidlici a F t_G / 4 pro čep s přesahem v oku.
- Jednostřižný spoj: tau_max = 4/3 F / A, p_i = F / (d t_i). Ohyb čepu se neposuzuje; plechy se naklopí.
- Příčný kolík:
  - dvě střižné roviny, každá nese T / D, takže tau = T / (D A);
  - v hřídeli tlak roste lineárně od osy: p_W = 6 T / (d D^2);
  - v náboji je tlak rovnoměrný: p_N = 4 T / (d (D_N^2 - D^2)).
- Podélný kolík: F = 2 T / D, tau = F / (d l), p = F / (l d / 2).
- Dovolená napětí jsou zadaná, nebo odhadnutá z Rm součiniteli FEAB:
  - tau_D a sigma_o,D z Rm čepu: 0,2 a 0,3 (statické), 0,15 a 0,2 (míjivé), 0,1 a 0,15 (střídavé) jako v [1]
    (k rovnicím 9.1 a 9.3);
  - p_D ze slabšího z čepu a součásti Rm_part: 0,35, 0,25 (jako v [1]) nebo 0,15 Rm (střídavé: FEAB);
  - součinitele 0,7 (p) a 0,8 (tau) z [1] pro rýhované kolíky se nepoužijí: zadejte dovolená napětí.
- sigma_o počítá s W = pi d^3 / 32 ([1] s 0,1 d^3, napětí o 1,8 % nižší).

### Proč tato volba
Jsou to kontroly jmenovitých napětí z knih o částech strojů. Slouží k dimenzování čepů před podrobným výpočtem.

### Vnitřní postup
- Kód: `feab/analytic/mech_joints.py`, `PinCalc`.
- Řádky posudku: tau, sigma_b (jen vidlice) a jeden řádek otlačení pro každou součást.
- Varování u příčného kolíku:
  - d / D mimo 0,2 ... 0,3;
  - příčná díra je vrub v hřídeli, který se zde neposuzuje.
- Bez Rm musí být zadána všechna tři dovolená napětí.

### Kontroly
Vlastní kontrola:
- Vidlice: moment uprostřed volného čepu, integrovaný ze spojitých zatížení (oko F / t_S, vidlice F / (2 t_G)), je roven
  F (t_S + 2 t_G) / 8 (1e-12).
- Příčný kolík: moment trojúhelníkového tlaku v hřídeli (obdélníkové pravidlo, 2000 pásků) je roven T (1e-6). Moment
  rovnoměrného tlaku v náboji je roven T (1e-12).
- Jednostřižný spoj a podélný kolík: tau A = F (1e-12).

### Ověření
`tests/test_analytic_mech_joints.py`. Hodnoty jsou přepočteny ručně vzorci [1].
- Vidlice d = 20, F = 20 kN, t_S = 25, t_G = 12:
  - M = 122,5 N m, sigma_b, tau, p_S = 40 MPa, p_G;
  - odhadnutá dovolená napětí 120, 180 a 210 MPa při Rm = 600;
  - momenty pro čep s přesahem ve vidlici a v oku.
- Jednostřižný spoj: otlačení a střih.
- Příčný kolík d = 8 hřídelem D = 32 v náboji D_N = 50: tau, p_W, p_N a p_D z Rm_part.
- Podélný kolík: tau, p = 2 tau a dovolené napětí pro míjivé zatížení.
- Odmítnutí: chybějící tloušťky, D_N <= D, ani Rm, ani všechna tři dovolená napětí.

`tests/test_analytic_verification.py`, příklady 9.1 až 9.4 z [1]:
- 9.1, čep s přesahem v oku: F = 9 kN, K_A = 1,8, d = 16, otlačení vidlice na 6,5 mm: tau_max = 54 MPa, p = 78 MPa,
  dovolená napětí 60, 80 a 90 MPa (míjivé, Rm 400 / 360).
- 9.2, volný čep: F = 32 kN, K_A = 1,1, t_S = 50, t_G = 20, d = 40: M_o = 3,6e5 N mm, p = 18 MPa, sigma_o = 62 MPa
  s 0,1 d^3 knihy (zde 63,0 MPa).
- 9.3, příčný kolík d = 5 v hřídeli 20 a náboji 40 mm, T = 18 N m: p_N = 12, p_W = 54, tau = 46 MPa.
- 9.4, podélné kolíky d = 16, D = 210, l = 29, T = 1060 N m na dva kolíky, K_A = 1,3: p = 28 MPa.

### Zdroje
1. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21. vydání, Springer Vieweg 2013 (čteno 4. 12. 2026), 9.2 až 9.6 (rovnice 9.1 až 9.4, 9.15 až 9.17, příklady 9.1 až 9.4, s. 301-306).
2. Součinitel otlačení 0,15 Rm pro střídavé zatížení je odhad FEAB. Pro návrh zadejte dovolená napětí vlastní normy.

## rivet

### Účel
Nýtový spoj pod silou ve směru spoje:
- přeplátovaný spoj s jednou střižnou rovinou;
- tupý spoj se dvěma příložkami se dvěma střižnými rovinami.

Kalkulačka posuzuje střih nýtů, otlačení plechu, oslabený průřez a vzdálenosti od konce a okraje. Ocelové spoje s nýty
nýtovanými za tepla se posuzují podle EN 1993-1-8:2005. Hliník a plechy se posuzují dovolenými napětími. Trhací nýty
používají únosnost ve střihu a v tahu od výrobce.

### Metoda
Společné pro obě metody:
- F_v,Ed = F / (n m), kde m = 1 (přeplátování) nebo 2 (příložky) a n je počet nýtů na jedné straně spoje.
- F_b,Ed = F / n.
- Tloušťka pro otlačení t = min(t1, t2) u přeplátování a min(t1, 2 t2) u příložek.
- A_net = (b - n / rows d0) t.

EN 1993-1-8 [1]:
- Tabulka 3.4:
  - F_v,Rd = 0,6 f_ur A0 / gamma_M2, kde A0 = pi d0^2 / 4;
  - F_t,Rd = 0,6 f_ur A0 / gamma_M2;
  - F_b,Rd = k1 alpha_b fu d0 t / gamma_M2 s průměrem roznýtovaného nýtu d0. alpha_b a k1 jsou nejmenší z krajních
    a vnitřních, resp. okrajových a vnitřních nýtů (`bolt_en1993.bearing_resistance`);
  - kombinace střihu a tahu: F_v / F_v,Rd + F_t / (1,4 F_t,Rd) <= 1.
- Článek 3.8: beta_Lf = 1 - (L_j - 15 d0) / (200 d0), v mezích 0,75 ... 1, kde L_j = (rows - 1) p1.
- Článek 6.2.3: oslabený průřez 0,9 A_net fu / gamma_M2 a plný průřez A fy / gamma_M0.
- Tabulka 3.3: nejmenší vzdálenosti e1, e2 >= 1,2 d0, p1 >= 2,2 d0 a p2 >= 2,4 d0 (řádky s účinkem = minimum).
  Vzdálenosti nad maximy 4 t + 40 a min(14 t, 200) dají varování.

Dovolená napětí:
- tau = F_v / A0 <= tau_D, nebo u trhacího nýtu F_v <= F_v,n;
- p = F_b / (d0 t) <= p_D;
- sigma = F / A_net <= sigma_D;
- trhací nýty v tahu: F_v / F_v,D + F_t / F_t,D <= 1.

Únosnost spoje F_Rd = F / (největší využití ze střihu, otlačení a průřezu).

### Proč tato volba
EN 1993-1-8 je platná norma pro nýtované ocelové spoje, které se vyskytují ve starých konstrukcích a při opravách.
Posudek dovolenými napětími pokrývá spoje lehkých kovů a plechů, kde rozhodují údaje výrobce.

### Vnitřní postup
- Kód: `feab/analytic/mech_joints.py`, `RivetCalc`. Pro otlačení a interakci využívá `bolt_en1993`.
- n musí být dělitelné počtem řad.
- Řádky vzdáleností se započítávají jen podle EN 1993-1-8; u dovolených napětí jsou informativní.
- Dovolená napětí odmítnou plné nýty v tahu.
- Ohyb plechů z excentricity přeplátovaného spoje není zahrnut.

### Kontroly
Vlastní kontrola:
- n m F_v,Ed = F (1e-12).
- Při F = F_Rd je největší využití přesně 1 (1e-12).

### Ověření
`tests/test_analytic_mech_joints.py`. Hodnoty jsou přepočteny ručně podle článků [1].
- Přeplátování, 4 nýty ve 2 řadách, d0 = 17, t = 10, e1 = 40, e2 = 30, p1 = p2 = 60, f_ur = 400, fu = 360:
  - F_v,Rd = 43,58 kN;
  - F_b,Rd = 2,5 x 0,784 x 360 x 17 x 10 / 1,25 = 96,0 kN;
  - N_u,Rd = 0,9 x 860 x 360 / 1,25;
  - minimum p2 = 2,4 d0;
  - F_Rd = 4 F_v,Rd, protože rozhoduje střih.
- Příložky se 4 řadami po p1 = 100 (L_j = 300 > 15 d0): beta_Lf a F_v,Ed = F / 8.
- Trhací nýty s tahem, dovolená napětí: interakce, otlačení a oslabený průřez.
- Plné hliníkové nýty: F_Rd z otlačení.
- Odmítnutí: n nedělitelné počtem řad, chybějící pevnosti EN, plné nýty v tahu, žádná šířka oslabeného průřezu.

`tests/test_analytic_verification.py`: příklad 7.1 z [3], dva hliníkové nýty d = 8,4 mm, R_m,nýt = 300, plechy
R_m = 310, t = 6 mm, e1 = 18, e2 = 20, p = 25 mm, N_Ed = 16 kN, vzorci tabulky 3.4: F_v,Rd = 7,92 kN < 8 kN (7,98 kN
s pi d^2 / 4 = 55,4 místo vytištěných 55 mm^2), alpha_b = 0,71, k1 = 2,47 (kniha bere p2 = 25 mm), F_b,Rd = 21,92 kN
(22,02 kN z nezaokrouhlených součinitelů), N_u,Rd = 52,9 kN (A_net = 237 mm^2) v rámci 1 %. Řešený příklad ocelového
nýtového spoje podle EN 1993-1-8 se nenašel (článek Gent, Ianakiev: „Assessing riveted connections to Eurocode 3“, ICE
Engineering History and Heritage 170 (2), 2017, se nepodařilo stáhnout; znovu hledáno 4. 12. 2026: podklady VUT Brno
BO002 uvádějí vzorce bez čísel, disertace Kronfuß (TU Wien 2009) srovnává jen průměry nýtů, úloha 7.4 sbírky
Roloff/Matek počítá podle DIN 18800, ne EN 1993-1-8).

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků. Tabulka 3.3
   (vzdálenosti), tabulka 3.4 (nýty: 0,6 f_ur A0 / gamma_M2; otlačení), 3.8 (dlouhé spoje), 2.2 (gamma_M2 = 1,25).
   Článek 6.2.3 EN 1993-1-1:2005 (oslabený průřez).
2. Dovolená napětí metody dovolených napětí zadává uživatel (např. podle EN 1999-1-1 nebo údajů výrobce nýtů).
3. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21. vydání, Springer Vieweg 2013 (čteno 4. 12. 2026), 7.9, příklad 7.1 (s. 219-220). Tabulka 3.4 (řádky nýtů, A0 = plocha otvoru) citována také ve
   Stahlbau-Kalender 2015 (Ungermann, Schneider: DIN EN 1993-1-8, ukázková kapitola, wiley-vch.de); f_ur = 400 MPa
   „as driven“ pro nýty S235 podle 3.6.1 (15). Otlačení: tabulka 3.4 píše d (spojovací prostředek); FEAB bere průměr
   vyplněného otvoru d0 jako [3].

## flange

### Účel
Šroubový přírubový spoj s těsněním pod vnitřním přetlakem: stačí šrouby na dosednutí těsnění a na jeho těsnost za
provozu a jsou prstenec příruby a její krk namáhány v mezích dovolených napětí? Integrální přivařovací příruba
s kuželovým krkem, volná prstencová příruba bez krku, nebo volná příruba s krkem.

### Metoda
ASME BPVC Section VIII Division 1, povinná příloha 2 (metoda Taylor-Forge):
- Těsnění (2-5): b0 = N/2 (rovná těsnicí plocha, náčrty 1a/1b, nebo zadaná), b = b0 pro b0 <= 6 mm, jinak
  b = 0,5 sqrt(25,4 b0); G = střední průměr dosedací plochy (b0 <= 6 mm) nebo její vnější průměr - 2 b. Součinitele m, y
  z tabulky 2-5.1 nebo zadané.
- Síly ve šroubech: H = pi/4 G^2 P, H_p = 2 b pi G m P, W_m1 = H + H_p, W_m2 = pi b G y, A_m = max(W_m1 / S_b,
  W_m2 / S_a) <= A_b (plocha jádra šroubů, metrický hrubý závit ISO); výpočtová síla pro dosednutí W = (A_m + A_b) S_a / 2.
- Momenty (2-3, tabulka 2-6): H_D = pi/4 B^2 P, H_G = W_m1 - H, H_T = H - H_D; integrální R = (C - B)/2 - g1,
  h_D = R + g1/2, h_T = (R + g1 + h_G)/2; volná h_D = (C - B)/2, h_T = (h_D + h_G)/2; h_G = (C - G)/2;
  M_o = H_D h_D + H_T h_T + H_G h_G, M_o' = W h_G.
- Napětí (tabulka 2-7.1), K = A/B: integrální S_H = f M / (L g1^2 B), S_R = (1,33 t e + 1) M / (L t^2 B),
  S_T = Y M / (t^2 B) - Z S_R, e = F / h0, d = U h0 g0^2 / V, L = (t e + 1)/T + t^3/d, h0 = sqrt(B g0); volná příruba
  s krkem tytéž vztahy s e = F_L / h0, d = U h0 g0^2 / V_L a f = 1; volný prstenec S_T = Y M / (t^2 B). T, U, Y, Z
  z rovnic obrázku 2-7.1, F, V, f a F_L, V_L (obrázky 2-7.4, 2-7.5) z uzavřených vztahů tabulky předpisu [8] (ne odečtem
  z grafů): F_L, V_L jsou rovnice integrální příruby s C36 = C37 = 0, F_L = -[C18 (1/2 + A/6) + C21 (1/4 + 11 A/84) +
  C24 (1/70 + A/105) - (1/40 + A/72)] / ((C/2,73)^(1/4) (1 + A)^3 / C),
  V_L = [1/4 - C24/5 - 3 C21/2 - C18] / ((2,73/C)^(1/4) (1 + A)^3).
- Kontroly pro každý stav (provoz s S_fo, dosednutí s S_fa): S_H <= 1,5 S_f, S_R <= S_f, S_T <= S_f,
  (S_H + S_R)/2 <= S_f, (S_H + S_T)/2 <= S_f; tuhost (2-14) J = 52,14 V M / (L E g0^2 K_I h0) <= 1 (K_I = 0,3), volná
  příruba s krkem J = 52,14 V_L M / (L E g0^2 K_L h0) <= 1 (K_L = 0,2), volný prstenec J = 109,4 M / (E t^3 K_L ln K) <= 1 (K_L = 0,2); informativně N_min = A_b S_a / (2 y pi G) <= N.

### Proč tato volba
Postup ASME je nejrozšířenější kontrola přírub v uzavřeném tvaru (základ i mnoha národních předpisů) a vystačí s rozměry
z výkresu; EN 1591-1 potřebuje údaje o těsnění (Q_min, Q_smax, E_G), které bývají zřídka k dispozici.

### Vnitřní postup
`feab/analytic/flange.py`, `FlangeCalc`; `k_factors(K)`, `fvf_integral(g1/g0, h/h0)`, `fv_loose(g1/g0, h/h0)`.

Jen vnitřní přetlak (bez vnějšího momentu a osové síly), rovná nebo vyvýšená těsnicí plocha; možnost B1 = B + g1 pro
B < 20 g1 se nepoužívá (na bezpečné straně); mez S_H min(1,5 S_f, 2,5 S_n) se bere jako 1,5 S_f. Volná příruba s krkem používá ramena volných přírub
kromě přeplátovaných (h_T = (h_D + h_G)/2); přeplátovaná příruba (lap joint: h_T = h_G, průměr dosedu lemu v h_G) a smyk
v lemu (<= 0,8 S_n) nejsou zahrnuty. Vydání 2025 přesouvá přílohu 2 do VIII-2 4.16 s aproximacemi F_L, V_L (v rozmezí
-1,8 až +3,8 % od uzavřených vztahů) a vlastními součiniteli navařovacích přírub [6]; zde jsou použity uzavřené vztahy
vydání do roku 2023.

### Kontroly
Kontrola: H_D + H_T + H_G = W_m1; A_m S_b >= W_m1 a A_m S_a >= W_m2; napětí zpět na moment.

### Ověření
`tests/test_analytic_flange.py`: T, U, Y, Z proti tabulce 2-7.1 (K = 1,5 a 2,0); F, V, f přímého krku (g1/g0 = 1) proti
hodnotám grafů F = 0,908920, V = 0,550103, f = 1 a trendům grafů; přivařovací příruba přepočtená ručně (šířka těsnění,
síly, plochy, momenty, S_H, S_R, S_T, J); volná prstencová příruba s vlastním těsněním; odmítnutí nesouhlasné
geometrie, chybějícího krku, neznámého šroubu a vlastního těsnění bez m, y.

`tests/test_analytic_verification.py`:
- Řešený příklad [4] (integrální příruba, A = 22, B = 16, C = 20,25, t = 1,75, g0 = g1 = 0,75, h = 0,375 in,
  16 šroubů, m = 3, y = 10 000 psi, P = 100 psi): b0, b, G, H, H_p, W_m1, W_m2, A_m, W, H_D, H_G, ramena, M_o,
  moment usazení, h0, F, V, f, K, T, U, Y, Z, d, e, L, S_H, S_R, S_T a J při usazení i provozu v rámci 0,1 %
  (listy počítají pi jako 0,785 a 3,14; H_T = H - H_D v rámci 0,5 %).
- T, U, Y, Z a F, V, f kuželového krku (g1/g0 = 2,689, h/h0 = 0,238: F 0,884, V 0,299, f 4,381) ze zprávy PV Elite [5];
  T, U, Y, Z při K = 1,2625 a F, V, f řetězce přílohy 2 při g1/g0 = 2, h/h0 = 0,4725 (0,8318; 0,2352; 1,3239) z [6].
- Volná prstencová příruba bez krku z [7] (A = 14,75, B = 10,875, C = 13, t = 1,375 in, kruhové těsnění vnější průměr
  12,125, N = 0,5 in, m = 1, y = 200 psi, P = 201 psi, 8 šroubů s 0,302 in^2, S_a = S_b = 25 000, S_fa = 20 000,
  S_fo = 18 600 psi): b0, b, G, H, H_p, W_m1 = 25 004 lb, W_m2, A_b, H_D, H_T, h_D, h_G, h_T, K a Y = 6,5293 (6,5290
  z nezaokrouhleného K) v rámci 0,01 %. Zpráva přenáší do A_m a H_G W_m1 = 41 173 lb (v ní nevysvětleno); se
  součinitelem těsnění, který toto W_m1 dává (m = 5,405, náhradní hodnota), souhlasí A_m, W, H_G, M_o = 35 807,
  M_o' = 34 915 in lb, S_T = 11 371 / 11 088 psi (provoz / usazení) a J = 0,93 / 0,85 v rámci 0,01 % (J na vytištěné
  číslice).
- Volná příruba s krkem, úloha Taylor Forge převzatá do návodu CAEPIPE [9] (A = 40,375, B = 33,25, C = 38,25,
  t = 2,125, g0 = 0,875, g1 = 1,125, h = 2,5 in, 44 šroubů 1 in, těsnění 35,75 / 34,25 in, m = 2,75, y = 3700 psi,
  P = 400 psi): S_H, S_R, S_T v provozu (CAEPIPE 21 153, 11 110, 13 826 psi) a při usazení (14 623, 7681, 9558 psi)
  v rámci 0,15 % (zde F_L = 1,668, V_L = 1,403), hodnoty učebnice (odečet z grafů: 20 800, 11 100, 13 800 / 14 400,
  7660, 9500 psi) v rámci 2,5 %; F_L = 2,128, V_L = 2,324 při g1/g0 = 24/14, h/h0 = 0,371 z [6].
`tests/test_analytic_flange.py` dále: F_L, V_L dlouhého přímého krku (h/h0 = 3) se blíží F, V a u krátkého krku rostou;
volná příruba s krkem přepočtená ručně (f = 1, ramena volné příruby, K_L = 0,2).

### Zdroje
1. ASME BPVC Section VIII Division 1 (2021), povinná příloha 2, 2-3, 2-5, 2-7 (tabulka 2-7.1, obrázek 2-7.1,
   tabulka 2-7.6), 2-14; tabulka 2-5.1 (součinitele těsnění).
2. ASME BPVC Section VIII Division 2 (2021), 4.16, tabulky 4.16.4 a 4.16.5 (tytéž uzavřené vztahy).
3. Moss, D. R., Basic, M.: Pressure Vessel Design Manual, 4. vyd., Butterworth-Heinemann 2013, kapitola 2 (návrh přírub). (neověřeno)
4. Pressure Vessel Engineering: Loads on Flanges (pveng.com, 2016), výpočtové listy ASME VIII-1, příloha 2.
5. Pressure Vessel Engineering: PV Elite 2017 code calculations 11110c-1 (pveng.com, 2017), součinitele přírub.
6. Kezar Engineering: ASME VIII-1 2025 flange design changes (kezareng.com), kontrolní body součinitelů K a F, V, f.
7. Pressure Vessel Engineering: Sample5_APV.pdf (pveng.com, 2016), zpráva Advanced Pressure Vessel 10.0.2 podle ASME
   VIII-1 2007, strany 19-21, 10" vstupní příruba F1 (volná prstencová příruba).
8. Uzavřené vztahy F_L, V_L: CoDesign Engineering, Flange design per Appendix 2 (codesignengg.com, 2025, podle VIII-1
   2023, tabulka 2-7.1: V_L jak je vytištěno, e = F_L / h0, d = U h0 g0^2 / V_L, f = 1, tuhost volné příruby s krkem
   s K_L = 0,2); F_L podle otevřeného programu pableeee/asp (GitHub, recipientes_presion/app/models/brida.py, převzato
   z programu VB6 podle tabulky 2-7.1). Text ASME samotný nebyl čten.
9. SST Systems: Tutorial on flange qualification using CAEPIPE, úloha 1 (sstcae.com, čteno 4. 12. 2026), podle Taylor
   Forge, Modern Flange Design (1961).

## fatigue_life

### Účel
Únavová životnost dílu, jehož průběh napětí v kritickém místě je znám (z ručního výpočtu nebo jako jmenovité napětí),
bez sítě: součet poškození, životnost v cyklech a v opakováních bloku zatížení, bezpečnost k amplitudě napětí.

### Metoda
- Wöhlerova křivka v amplitudách (Basquin se zlomem): N = N_D (S_D / S)^k pro S >= S_D; pod bodem zlomu podle varianty
  Minerova pravidla (Haibach 2006, 6.2): původní = mez únavy (bez poškození), elementární = sklon k, Haibach =
  k2 = 2k - 1, vlastní k2.
- Mez únavy součásti S_D = sigma_W C_s C_d C_R / K_f (nebo sigma_W / K_total); sigma_W zadaná nebo odhad f_W Rm
  (směrnice FKM 2020: f_W podle skupiny materiálu `group`, ocel 0,45, hliník 0,30); C_R podle Shigleyho tabulky 6-5.
- Střední napětí: ekvivalentní amplituda souměrného cyklu S_ar = S_a S_D / S_A(S_m) s Goodmanem 1 - S_m/Rm, Gerberem
  1 - (S_m/Rm)^2, Soderbergem 1 - S_m/Re (tlakové střední napětí nepomáhá); FKM (4.4.2.3) M = a_M 1e-3 Rm + b_M
  podle `group` (ocel 0,35, -0,10; ocelolitina 0,35, 0,05; tvárná litina 0,35, 0,08; temperovaná litina 0,35, 0,13; šedá litina
  0, 0,5; tvářený hliník 1,0, -0,04; litý hliník 1,0, 0,20; hodnoty směrnice zpaměti, neověřeno), S_ar = S_W Haighova diagramu procházejícího bodem podle oblasti: R > 1 S_a (1 - M), -inf < R <= 0 S_a + M S_m,
  0 < R < 0,5 (1 + M)(S_a + M S_m / 3)/(1 + M/3), R >= 0,5 S_a (1 + M)^2/(1 + M/3); SWT S_ar = sqrt((S_a + S_m) S_a).
- Zatížení: stálá amplituda, spektrum (amplituda, střední napětí, cykly) nebo časový průběh počítaný metodou rainflow
  (ASTM E1049-85 (2017) 5.4.4, tříbodová metoda; zbytek jako půlcykly; opakovaný blok se nejprve pootočí k největší
  absolutní hodnotě, takže se všechny cykly uzavřou).
- Palmgren-Miner: D = opakování sum n_i / N_i <= D_limit; životnost = D_limit / D_1 opakování; bezpečnost j = součinitel
  všech amplitud (střední napětí pevná), při kterém D = D_limit (Brentova metoda; u původního pravidla nejmenší takový).
- Křivky: Haighův diagram {x = S_m, S_a} zvoleného kritéria přes S_D, Wöhlerova křivka {x = N, S_a}.

### Proč tato volba
Přístup jmenovitých nebo místních napětí směrnice FKM a Haibacha pro rychlý odhad životnosti před výpočtem únavy na síti
(nebo místo něj).

### Vnitřní postup
`feab/analytic/fatigue_life.py`, `FatigueLifeCalc`; `rainflow(x, close)` (vlastní kompaktní počítání: analytická vrstva
nesmí importovat `feab.kernel.rainflow`).

Jednoosé napětí, vysokocyklová únava (N > 1e4, pružně), lineární kumulace poškození bez vlivu pořadí; odhad z Rm má velký
rozptyl (pravděpodobnost přežití 50 %).

### Kontroly
Kontrola: součet poškození přepočtený z S_ar; u otevřeného průběhu 2 sum(počty) = počet obratů - 1; D při 0,999999 j je
pod a při 1,000001 j nad D_limit.

### Ověření
`tests/test_analytic_fatigue_life.py`: příklad rainflow z ASTM E1049, obr. 6 (rozkmity 3, 4, 6, 8, 9 s 0,5, 1,5, 0,5,
1,0, 0,5 cyklu) a jeho uzavřený blok; stálá amplituda ručně pro tři varianty Minerova pravidla (N, D, životnost,
bezpečnost); šest kritérií středního napětí a čtyři oblasti FKM ručně; spektrum s vrubovým součinitelem, součinitelem
povrchu a spolehlivosti; časový průběh; odmítnutí. `tests/test_analytic_verification.py`: součinitele spolehlivosti jsou k_e = 1 - 0,08 z_a podle [4]
(vzorec, z něhož vychází tabulka 6-5).

### Zdroje
1. ASTM E1049-85 (potvrzena 2017): Standard Practices for Cycle Counting in Fatigue Analysis, 5.4.4.
2. Směrnice FKM: Rechnerischer Festigkeitsnachweis für Maschinenbauteile, 7. vyd., VDMA 2020, 4.2, 4.4.2.3.
3. Haibach, E.: Betriebsfestigkeit, 3. vyd., Springer 2006, 6.2.
4. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10. vyd., McGraw-Hill 2015, 6.9-6.12,
   tabulka 6-5.

## hardness

### Účel
Převod jedné hodnoty tvrdosti nebo pevnosti oceli do ostatních stupnic (HV, HBW, HRB, HRC, Rm) s informativními odhady
pevnosti v tahu a meze únavy.

### Metoda
- ISO 18265:2013, příloha A, tabulka A.1 (nelegované a nízkolegované oceli, ocelolitina; = dřívější DIN 50150):
  HV 80 ... 940, Rm a HBW do 650 HV, HRB 85 ... 250 HV, HRC od 240 HV. Zadaná hodnota se lineárně interpoluje ve svém
  sloupci na HV (sloupce jsou monotónní), z HV na ostatní; mimo rozsah sloupce hodnota není (varování).
- Odhady: Rm = 3,2 HV = 3,4 HB (sklon tabulky; Shigley 2.17), sigma_W = 0,45 Rm (FKM, ocel, tah-tlak),
  tau_W = 0,577 sigma_W.

### Proč tato volba
Tabulka normy místo jednoho vzorce: platí v celém rozsahu včetně ohybu průběhu HRC.

### Vnitřní postup
`feab/analytic/hardness.py`, `HardnessCalc`; tabulka jako data `TABLE`.

Nelegované a nízkolegované oceli; ne pro materiál tvářený za studena, austenitický nebo cementovaný. Převody jsou
přibližné (ISO 18265: jen orientační; pevnost v tahu je nejméně spolehlivá).

### Kontroly
Kontrola: převod tam a zpět hodnota -> HV -> hodnota.

### Ověření
`tests/test_analytic_hardness.py`: řádky tabulky A.1 (HV 200, 300, 400, 600) oběma směry z každé stupnice;
interpolovaná hodnota HRC; varování mimo rozsah nad 650 HV; odmítnutí hodnot mimo tabulku.
`tests/test_analytic_verification.py`: celá tabulka proti publikované kopii tabulky A.1 [4] (97 řádků: Rm, HV, HBW, HRB, HRC); tím se našla a opravila
Rm při 120 HV (385, bylo 380). HRB 81,7 a 85,0 je při 160 a 170 HV jako v [5] ([4] obě buňky posouvá o řádek); HRC při
720 HV je 61,0 ([4] uvádí 61,5, mimo monotónní sloupec).

### Zdroje
1. ISO 18265:2013: Metallic materials - Conversion of hardness values, příloha A, tabulka A.1.
2. Směrnice FKM, 7. vyd., VDMA 2020, 4.2 (f_W = 0,45 pro ocel).
3. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10. vyd., 2.8 (Rm = 3,4 HB).
4. ws-stahl.de: Härtevergleichstabelle, „entsprechen der Norm DIN EN ISO 18265, Tabelle A.1 (Ausgabe Februar 2014)“.
5. Studer-Biennaform: Vergleichstabelle Zugfestigkeit - Härte, JAS-003 (2025).

## shaft

### Účel
Pevnost plné nebo duté kruhové hřídele v jednom průřezu podle DIN 743 (2012) [1-3]: je průřez bezpečný proti únavě
(trvalá pevnost) a proti kluzu při největším zatížení? Průřez nese střední a střídavou osovou sílu, ohybový moment
a krouticí moment a jeden vrub: osazení se zaoblením, drážku, příčný otvor, drážku pro pero, nalisování, vrub se zadaným
tvarovým součinitelem nebo zadané vrubové součinitele.

### Metoda
Tři složky tah-tlak (zd), ohyb (b) a krut (t) se počítají vedle sebe [1, 2]:
- Jmenovitá napětí: sigma_zd = F / A, sigma_b = M_b / W_b, tau_t = T / W_t, W_b = pi d^3 / 32 (1 - (d_i / d)^4), W_t = 2 W_b;
  střední hodnota a amplituda zvlášť.
- Velikost materiálu: sigma_B(d) = K1(d_eff) R_m, sigma_S(d) = K1(d_eff) R_e, meze únavy materiálu
  sigma_W(d) = K1 sigma_W(d_B). K1 pro zušlechtěnou ocel: 1 do 16 mm, R_m 1 - 0,26 lg(d_eff / 16 mm), R_e
  1 - 0,34 lg(d_eff / 16 mm) (nové ve vydání 2012 [8]) do 300 mm.
  Konstrukční ocel: R_m 1 do 100 mm, pak 1 - 0,23 lg(d_eff / 100 mm); R_e 1 do 32 mm, pak 1 - 0,26 lg(d_eff / 32 mm);
  nad 300 mm stálé. `material = none`: K1 = 1 (pevnosti už platí pro díl).
- Bez zadaných mezí únavy: sigma_bW = 0,5 R_m, sigma_zdW = 0,4 R_m, tau_tW = 0,3 R_m (ocel, [3]).
- Vrubový součinitel z tvarového: beta = alfa / n, opěrné číslo n = 1 + sqrt(G' mm) 10^-(0,33 + sigma_S(d) / 712 MPa).
  - Osazení (t = (D - d) / 2): alfa = 1 + 1 / sqrt(a r/t + b r/d (1 + 2 r/d)^2 + c (r/t)^k d/D), (a, b, c, k) =
    tah (0,62; 7; 0; 0), ohyb (0,62; 11,6; 0,2; 3), krut (3,4; 38; 1; 2).
  - Drážka: tah (0,22; 2,74), ohyb (0,2; 5,5), krut (0,7; 20,6), c = 0.
  - Poměrný spád napětí G' = 2,3 (1 + phi) / r (osazení; drážka 2,0), krut 1,15 / r (drážka 1,0),
    phi = 1 / (4 sqrt(t / r) + 2) pro t / d <= 0,25 nebo D / d <= 1,5, jinak 0.
  - Příčný otvor a vrub se zadaným alfa: alfa zadané, G' = 2,3 / r a 1,15 / r (otvor: r = d_0 / 2).
- Drážka pro pero a nalisování: zkušební hodnoty při d_BK = 40 mm [2]: pero beta_sigma = 3 (sigma_B(d) / 1000 MPa)^0,38,
  beta_tau = 0,56 beta_sigma + 0,1; nalisování beta_sigma = 2,7 (sigma_B(d) / 1000 MPa)^0,43, beta_tau = 0,65 beta_sigma;
  přepočet na d: beta(d) = beta(d_BK) K3(d_BK) / K3(d), K3(d) = 1 - 0,2 lg beta(d_BK) lg(d / 7,5 mm) / lg 20.
- Celkový součinitel vlivu K = (beta / K2(d) + 1 / K_F - 1) / K_V; K2(d) = 1 - 0,2 lg(d / 7,5 mm) / lg 20 (7,5 až 150 mm;
  tah K2 = 1); K_F,sigma = 1 - 0,22 lg(R_z / um) (lg(sigma_B(d) / 20 MPa) - 1), K_F,tau = 0,575 K_F,sigma + 0,425.
- Součást: sigma_WK = sigma_W(d) / K, psi_K = sigma_WK / (2 sigma_B(d) - sigma_WK), mez kluzu součásti
  sigma_FK = K1 K2F gamma_F R_e (krut / sqrt 3). K2F (tabulka DIN 743-1) = 1,2 ohyb a krut plné hřídele, 1,1 ohyb duté
  hřídele, 1,0 tah, povrchově zpevněná vrstva (K_V > 1) a krut duté hřídele; gamma_F = 1; 1,05; 1,1; 1,15 pro alfa <= 1,5; 2; 3; > 3 (tah a ohyb,
  bez zpevnění) [1].
- Ekvivalentní střední napětí sigma_mv = sqrt((sigma_zdm + sigma_bm)^2 + 3 tau_tm^2), tau_mv = sigma_mv / sqrt 3.
- Dovolená amplituda (Haighův diagram součásti omezený přímkou kluzu):
  - zatěžovací případ 1 (sigma_mv stálé): sigma_ADK = min(sigma_WK - psi sigma_mv, sigma_FK - sigma_mv);
  - zatěžovací případ 2 (sigma_mv / sigma_a stálé): sigma_ADK = min(sigma_WK / (1 + psi sigma_mv / sigma_a), sigma_FK / (1 + sigma_mv / sigma_a)).
  Číslování podle DIN 743-1 (Fall 1, Fall 2); některé webové stránky ([4]) obě čísla zaměňují.
- Bezpečnost: S_D = 1 / sqrt((sigma_zda / sigma_zdADK + sigma_ba / sigma_bADK)^2 + (tau_ta / tau_tADK)^2); S_F stejně
  s největšími napětími |střední| + amplituda proti sigma_FK.

### Proč tato volba
DIN 743 je běžná metoda výpočtu hřídelí v německé a české praxi (Roloff/Matek, Decker). Nepotřebuje model MKP;
vrubový součinitel z alfa a G' pokryje osazení a drážky libovolné velikosti.

### Vnitřní postup
- `feab/analytic/shaft_din743.py`, `ShaftCalc`; složky jsou pole numpy (zd, b, t).
- `alpha_sigma`, `alpha_zd`, `alpha_tau` nahradí hodnoty ze vzorců osazení nebo drážky (hodnota z grafu nebo z MKP);
  geometrie pak dává jen G'.
- Střední napětí za přímkou kluzu součásti (sigma_ADK <= 0) kalkulačka odmítne.
- Řádky: `fatigue` S_min <= S_D, `yield` S_min <= S_F (využití S_min / S).
- Varování: odhadnuté meze únavy, K_V převzaté jak je zadané, zkušební hodnoty pera a nalisování, D / d > 2 nebo
  r / d < 0,02 (rozsah vzorců alfa).
- Nezahrnuto: časovaná pevnost, skládání vrubů (osazení se zápichem), vlastní křivky K1 cementačních a nitridačních
  ocelí (zadejte pevnosti dílu a `material = none`), d_eff dutých polotovarů (zadejte `d_eff`).

### Kontroly
Kontrola: každá dovolená amplituda leží na hranici Haighova diagramu součásti:
min(sigma_WK - psi sigma_m, sigma_FK - sigma_m) - sigma_ADK = 0 při mezním středním napětí zatěžovacího případu (1e-9).

### Ověření
`tests/test_analytic_shaft.py`:
- Řešený příklad [4] (42CrMo4, osazení d = 50, D = 60, r = 3 mm, alfa 1,65 / 1,32 zadané, Rz = 10 um, M_ba = 600 N m,
  T = 500 +- 150 N m, stálé střední napětí = zatěžovací případ 1; [4] ho čísluje 2 a bere K1 R_m i pro R_e podle
  vydání 2000, proto jsou zadány pevnosti dílu): K1 0,871, K2 0,873, K_F 0,850 / 0,914, phi 0,140, G' 0,874 / 0,383,
  n 1,035 / 1,023, beta 1,59 / 1,29, K 2,00 / 1,57, sigma_bWK 239,4, tau_tWK 182,9, psi_tau 0,106, tau_tADK 180,8,
  sigma_bADK 234, S_D 4,73: vše v rámci poloviny poslední vytištěné číslice.
- Příklad ZN743 [6] (36CrNiMo4, osazení d = 40, D = 50, r = 3 mm, Rz = 5 um, všechny tři složky, zatěžovací případ 1):
  alfa 1,97 / 1,80 / 1,40, G', n, beta, K2, K_F, K, sigma_WK, psi, K2F, gamma_F, sigma_FK, sigma_zdADK, tau_tADK,
  sigma_mv, S_D 1,24, S_F 1,40 v rámci poloviny vytištěné číslice; sigma_bADK 158,3 proti vytištěným 157 (příručka
  počítá se zaokrouhleným psi 0,14; 1 %).
- DIN 743 Beiblatt 1 [7], příklad 4.1 (osazení d = 42, D = 50, r = 5 mm): alfa 1,557 / 1,283, G' 0,542 / 0,23,
  n 1,036 / 1,024, beta 1,503 / 1,253, K2F, gamma_F, sigma_bFK 878,0, tau_tFK 482,7; příklad 4.3: K1(R_e) 0,849
  konstrukční oceli při d_eff = 122 mm.
- Zatěžovací případ 2 ručně; větev kluzu v případu 2 (krut) a v případu 1; sigma_FK = K1(R_e) 1,2 1,05 R_e; S_F ručně.
- Vzorce osazení ručně; alfa drážky > alfa osazení, větší zaoblení alfa snižuje; G' otvoru.
- beta(d_BK) drážky pro pero a přepočet K3; hladká hřídel K = 1 / K2; K2F plné, duté a povrchově zpevněné
  hřídele (tabulky 3 a 4 v [1]: ohyb 1,2 / 1,1 / 1,1, krut 1,2 / 1,0 / 1,1, dutá zpevněná 1,0), gamma_F = 1 při zpevnění.
- Odmítnutí: chybí D, d_i >= d, R_e >= R_m, otvor bez alfa, beta bez hodnot, zatěžovací případ 3, střední napětí nad
  mezí kluzu.

### Zdroje
1. DIN 743-1:2012-12 Tragfähigkeitsberechnung von Wellen und Achsen - Teil 1: Grundlagen. Beuth, Berlín.
   (norma nečtena: zatěžovací případy (Fall 1 sigma_mv stálé, Fall 2 sigma_mv / sigma_a stálé), K2F (tabulky 3, 4)
   a gamma_F (tabulka 2) z textu vydání 2000 a [8]; řetězec reprodukují příklady [4], [6], [7])
2. DIN 743-2:2012-12 Teil 2: Formzahlen und Kerbwirkungszahlen. (norma nečtena: vzorce alfa osazení reprodukují [6] a [7];
   phi, G', n, beta, K2 a K_F reprodukují [4], [6], [7]; K1 (článek 6.2) podle [8]. Neověřeno: vzorce alfa drážky
   a zkušební hodnoty pera a nalisování, publikovaný příklad nebyl k dispozici)
3. DIN 743-3:2012-12 Teil 3: Werkstoff-Festigkeitswerte. (nečteno; K1 meze kluzu konstrukční oceli reprodukuje [7]
   příklad 4.3; K1 pevnosti konstrukční oceli (1 - 0,23 lg(d_eff / 100 mm)) jen podle [8]: [7] příklad 4.3 uvádí 1 při
   d_eff = 122 mm, kde vzorec dává 0,980; neověřeno)
4. dswerk.de: Wellenberechnung DIN 743: Schritt für Schritt mit Beispielen, příklad „Festigkeitsnachweis Getriebewelle“
   (čteno 4. 12. 2026).
5. H. Wittel a kol.: Roloff/Matek Maschinenelemente, kapitola 11 (hřídele a nápravy), Springer Vieweg. (pro tuto
   implementaci nečteno)
6. Příručka ZN743 (Universität Bayreuth, k Decker: Maschinenelemente), baymp.de/docu/n743.pdf, příklad osazení podle
   DIN 743:2000 (čteno 4. 12. 2026).
7. DIN 743 Beiblatt 1:2000-10 Tragfähigkeitsberechnung von Wellen und Achsen - Anwendungsbeispiele, příklady 4.1 a 4.3
   (hodnoty podle citace textu).
8. MESYS AG: Calculation Basis DIN 743, mesys.ch/doc/DIN743_CalculationBasis.pdf (tabulka K1 vydání 2012, zatěžovací
   případy); předmluva DIN 743-2:2012 (doplněn pokles K1 meze kluzu zušlechtěných ocelí).

## critical_speed

### Účel
Ohybové kritické otáčky hřídele: otáčky, při kterých rotace vybudí první ohybový tvar kmitu. Tři modely: hladká hřídel
mezi ložisky, hřídel s kotouči (hmoty v polohách) a zadaná pružina s hmotou. S provozními otáčkami kalkulačka kontroluje
odstup od rezonance.

### Metoda
- Hladká hřídel [1]: omega = lambda^2 / L^2 sqrt(E I / (rho A)), lambda = pi (prostě uložená), 4,73004 (vetknutá na obou
  koncích), 1,87510 (letmá = konzola); n_cr = 30 omega / pi.
- Nosníkový model (referenční hodnota modelů hřídele a kotoučů): kubické Hermitovy nosníkové prvky (48 po hřídeli a uzly
  v kotoučích a v ložisku), konzistentní hmotnost hřídele, hmoty kotoučů v jejich uzlech, ložiska jako tuhé podpory nebo
  radiální pružiny k_b; dva nejnižší kořeny K - omega^2 M (zobecněná úloha se řeší jako M v = (1 / omega^2) K v, takže
  funguje i nehmotná hřídel).
- Dunkerley [2]: 1 / omega_D^2 = 1 / omega_hřídel^2 + suma m_i a_ii, a_ii = poddajnost v místě kotouče i (z K^-1 včetně
  pružin ložisek), omega_hřídel = samotná hřídel. Je to dolní odhad nosníkového modelu (Weylova nerovnost).
- Rayleigh [2]: statický průhyb y = K^-1 f od tíhy f (kotouče a hřídel, je-li její hmotnost započtena),
  omega_R^2 = y^T f / (y^T M y). Je to horní odhad (Rayleighův podíl nosníkového modelu).
- Pružina a hmota: omega = sqrt(k_eff / m), 1 / k_eff = 1 / k + 1 / k_b.
- Poměr otáček q = n / n_cr (n_cr = nosníkový model). Řádek `resonance`: odstup <= |q - 1| (výchozí odstup 0,3: q pod 0,7
  nebo nad 1,3).

### Proč tato volba
Dunkerley a Rayleigh jsou klasické ruční metody; společně kritické otáčky ohraničí a nosníkový model dá hodnotu mezi
nimi. Jeden model pokryje převislé konce a poddajná ložiska, pro která uzavřený vzorec neexistuje.

### Vnitřní postup
- `feab/analytic/critical_speed.py`, `CriticalSpeedCalc`, `beam_model`.
- `uniform`: bez kotoučů; s tuhými ložisky a bez převislého konce také uzavřený vzorec (`n_cr_shaft`). `discs`: aspoň
  jeden kotouč; polohy od levého ložiska (letmé uložení: od vetknutého konce), nejvýše L + převislá délka.
- `k_bearing` a `overhang` jen u prostě uložené hřídele; kotouč na tuhém ložisku kalkulačka odmítne (nepohybuje se).
- Uvádí se největší statický průhyb od tíhy (g = 9810 mm/s^2); průhyb, který mění znaménko (převislý konec), dá
  varování: Rayleigh je pak hrubý horní odhad.
- Varování: blízko rezonance, nadkritický provoz (hřídel prochází n_cr při rozběhu).
- Nezahrnuto: gyroskopické momenty a rotační setrvačnost kotoučů (zvyšují kritické otáčky souběžné precese letmého
  kotouče), smykové deformace, tlumení, vazby v ložiskách, odstupňované hřídele (zadejte ekvivalentní I).

### Kontroly
Kontrola:
- Hladká hřídel s tuhými ložisky: nosníkový model samotné hřídele = hodnota Euler-Bernoulli (1e-6).
- Dunkerley <= nosníkový model <= Rayleigh (1e-9).

### Ověření
`tests/test_analytic_critical_speed.py`:
- Hladká hřídel d = 50, L = 1000 mm (letmá 500 mm): nosníkový model = lambda^2 / L^2 sqrt(E I / mu) pro tři uložení
  (1e-6), Rayleigh nad ním.
- Rayleigh s průhybem od vlastní tíhy prostě uložené hřídele = sqrt(3024 / 31) / pi^2 = 1,000715násobek přesné hodnoty (1e-7).
- Jeden kotouč uprostřed, nehmotná hřídel: omega = sqrt(48 E I / (m L^3)) všemi třemi metodami (1e-9); s pružinami
  ložisek poddajnost L^3 / (48 E I) + 1 / (2 k_b) (1e-9).
- Dva kotouče: Dunkerley ručně s a(x, x) = x^2 (L - x)^2 / (3 E I L) (1e-8); n_D < n_cr < n_R < n_cr2; řádek rezonance
  a jeho varování při n = n_cr.
- Převislý konec s poddajnými ložisky: odhady a varování znaménka; pružina a hmota v sérii.
- Odmítnutí: chybí d, žádné kotouče, kotouče u modelu uniform, kotouč za koncem hřídele nebo na tuhém ložisku, pružiny
  u vetknuté hřídele, chybí hmota, odstup > 1.
`tests/test_analytic_verification.py`:
- Hodnoty lambda jsou kořeny sin(l) = 0 a cos(l) cosh(l) = +-1 (1e-9).
- Příklad 7-5 z [4]: prostě uložená ocelová hřídel d = 1 in, rozpětí 31 in, kola 35 lbf v 7 in a 55 lbf ve 20 in,
  E = 30e6 psi, gamma = 0,282 lbf/in^3: Rayleigh 124,8 rad/s (1192 ot/min) a Dunkerley 120,3 rad/s (1149 ot/min) bez
  hmoty hřídele, samotná hřídel 520,4 rad/s (4970 ot/min) a Dunkerley s hřídelí 117,3 rad/s (1120 ot/min) na
  vytištěné číslice (Dunkerley 120,36 proti 120,3: příklad zaokrouhluje omega_11 a omega_22); nosníkový model
  124,7 rad/s leží mezi odhady.

### Zdroje
1. R. D. Blevins: Formulas for Natural Frequency and Mode Shape. Van Nostrand Reinhold, 1979, tabulka 8-1 (lambda pro
   okrajové podmínky nosníku).
2. S. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4. vydání. Wiley, 1974: Rayleighova metoda
   se statickou průhybovou čarou a Dunkerleyův vzorec. (kapitoly znovu nečteny; hodnota sqrt(3024 / 31) pro hladký
   nosník je odvozena v testu)
3. J. P. Den Hartog: Mechanical Vibrations, 4. vydání. McGraw-Hill, 1956 (Dover 1985): kritické otáčky kotouče na hřídeli.
4. R. G. Budynas, J. K. Nisbett: Shigley's Mechanical Engineering Design, 8. vydání. McGraw-Hill, 2008, oddíl 7-6
   „Critical speeds for shafts“, příklad 7-5 (s. 374-376; ukázková kapitola 7 na highered.mheducation.com, čteno
   4. 12. 2026).

## rolling_bearing

### Účel
Trvanlivost valivého ložiska při stálém radiálním a axiálním zatížení a stálých otáčkách podle ISO 281:2007 [1]:
základní trvanlivost L10, modifikovaná trvanlivost L_nm se součinitelem spolehlivosti a1 a součinitelem modifikace
trvanlivosti a_ISO a statická bezpečnost s0 podle ISO 76 [2].

### Metoda
- Ekvivalentní dynamické zatížení P = X F_r + Y F_a.
  - Jednořadé kuličkové ložisko (`deep_groove_ball`, ISO 281 tabulka 3, normální vůle): e a Y lineárně interpolované
    podle f0 F_a / C0 přes řádky 0,172; 0,345; 0,689; 1,03; 1,38; 2,07; 3,45; 5,17; 6,89 (e = 0,19 ... 0,44,
    Y = 2,30 ... 1,00); F_a / F_r > e: X = 0,56, jinak X = 1, Y = 0.
  - Jednořadé ložisko s kosoúhlým stykem (`angular_contact_ball`, ISO 281 tabulka 3 [1]), stykový úhel alpha: jedno
    ložisko nebo sada v tandemu F_a / F_r > e: (X, Y, e) = 20° (0,43; 1,00; 0,57), 25 (0,41; 0,87; 0,68),
    30 (0,39; 0,76; 0,80), 35 (0,37; 0,66; 0,95), 40 (0,35; 0,57; 1,14), 45 (0,33; 0,50; 1,34), jinak X = 1, Y = 0;
    dvojice do O / do X je dvouřadé ložisko (ISO 281 5.2.2, C a C0 dvojice): F_a / F_r <= e X = 1, Y1 = 1,09; 0,92;
    0,78; 0,66; 0,55; 0,47, nad e X2 = 0,70; 0,67; 0,63; 0,60; 0,57; 0,54, Y2 = 1,63; 1,41; 1,24; 1,07; 0,93; 0,81.
    15°: e, Y interpolované podle f0 i F_a / C0 (0,178 až 7,14: e 0,38 až 0,56, jednořadé Y 1,47 až 1,00 s X = 0,44,
    dvojice Y1 1,65 až 1,12 a Y2 2,39 až 1,63 s X = 0,72).
  - Naklápěcí kuličkové (dvouřadé), soudečkové a dvojice kuželíkových ložisek z katalogového e: cot alpha = 1,5 / e,
    naklápěcí Y1 = 0,42, Y2 = 0,65 cot alpha s X2 = 0,65 (tabulka 3), soudečkové / dvojice kuželíkových Y1 = 0,45,
    Y2 = 0,67 cot alpha s X2 = 0,67 (tabulka 8); P = F_r + Y1 F_a (F_a / F_r <= e), nad e X2 F_r + Y2 F_a; zadané
    katalogové Y1, Y2 mají přednost (SKF je uvádí zaokrouhlené pro každé ložisko).
  - Jednořadé kuželíkové (nebo tandem): e a Y z katalogu, P = F_r (F_a / F_r <= e), nad e 0,4 F_r + Y F_a.
  - Válečkové: P = F_r (ISO 281: alpha = 0); s axiální silou na vodicím ložisku s přírubami pravidlo SKF [7]
    P = 0,92 F_r + Y F_a pro F_a / F_r > e (e = 0,2, Y = 0,6 pro řady 10, 18, 19, 2, 3, 4; e = 0,3, Y = 0,4 pro 12, 20,
    22, 23, 28, 29, 30, 39; zadané), F_a <= 0,5 F_r.
  - Axiální kuličkové: P = F_a (alpha = 90°, bez radiální síly). Axiální soudečkové (SKF [7]): P = F_a + X F_r,
    P0 = F_a + X0 F_r pro F_r <= 0,55 F_a, X = 1,1; 1,2; 1,3 a X0 = 2,5; 2,7; 2,9 pro řady 292, 293, 294 (tvar ISO 281
    tabulky 11 X = tan alpha, ISO 76 2,3 tan alpha při alpha asi 50°; SKF dovoluje 0,88 (F_a + X F_r), když házení
    nenarušuje rozdělení zatížení, nepoužito: na straně bezpečnosti).
  - Jiná ložiska (`ball`, `roller`): X, Y zadané; se zadaným e dá F_a / F_r <= e X = 1, Y = 0.
- Základní trvanlivost L10 = (C / P)^p [10^6 otáček], p = 3 kuličková, 10/3 válečková ložiska; L10h = 10^6 L10 / (60 n).
- Modifikovaná trvanlivost L_nm = a1 a_ISO L10; a1 z tabulky 12 (90 % 1; 95 % 0,64; 96 % 0,55; 97 % 0,47; 98 % 0,37;
  99 % 0,25; 99,2 % 0,22; 99,4 % 0,19; 99,6 % 0,16; 99,8 % 0,12; 99,9 % 0,093; 99,92 % 0,087; 99,94 % 0,08; 99,95 % 0,077).
- a_ISO: zadané (výchozí 1), nebo s C_u a e_C podle rovnic ISO 281:2007 pro radiální ložiska:
  a_ISO = 0,1 [1 - (c1 - c2 / kappa^x)^q (e_C C_u / P)^s]^-w <= 50,
  kuličková c1 = 2,5671, q = 0,83, s = 1/3, w = 9,3; válečková c1 = 1,5859, q = 1, s = 0,4, w = 9,185;
  (c2, x) = kuličková (2,2649; 0,054381), (1,9987; 0,19087), (1,9987; 0,071739), válečková (1,3993; 0,054381),
  (1,2348; 0,19087), (1,2348; 0,071739) pro kappa v [0,1; 0,4), [0,4; 1), [1; 4].
  axiální kuličková s e_C C_u / (3 P), axiální válečková s e_C C_u / (2,5 P) (rovnice (37)-(42));
  kappa = nu / nu1 zadané, nebo nu1 = 45000 n^-0,83 d_m^-0,5 (n < 1000 1/min), 4500 n^-0,5 d_m^-0,5 (n >= 1000) [mm^2/s].
- Staticky: P0 = max(X0 F_r + Y0 F_a, F_r) (výchozí X0 = 0,6, Y0 = 0,5 u kuličkových ložisek), s0 = C0 / P0.
  - X0, Y0 podle druhu (ISO 76 [2]; zadané X0, Y0 mají přednost): s kosoúhlým stykem jednořadé X0 = 0,5,
    Y0 = 0,46; 0,42; 0,38; 0,33; 0,29; 0,26; 0,22 (15 až 45°), dvojice X0 = 1 a dvojnásobné Y0; naklápěcí kuličkové,
    soudečkové, dvojice kuželíkových X0 = 1, Y0 = 0,44 cot alpha; jednořadé kuželíkové X0 = 0,5, Y0 = 0,22 cot alpha
    (nebo katalogové Y0); válečkové P0 = F_r; axiální kuličkové P0 = F_a; axiální soudečkové výše.

### Proč tato volba
ISO 281 je společný základ všech katalogů ložisek; s katalogovými C, C0, f0 a C_u souhlasí výsledky s nástroji výrobců,
které používají a_ISO (SKF používá vlastní a_SKF, který se liší).

### Vnitřní postup
- `feab/analytic/bearing_iso281.py`, `RollingBearingCalc`, `a_iso`, `nu1`.
- Řádky: `life` L_req <= L_nmh (je-li zadané `L_req`), `static` s0_min <= s0.
- kappa < 0,1 kalkulačka odmítne (a_ISO není definováno); kappa > 4 se bere jako 4 s varováním.
- Varování: f0 F_a / C0 mimo tabulku, F_a > 0,5 C0 (kuličkové), P > 0,5 C, a1 nad 99 % nebo a_ISO jiné než 1.
- Odmítnutí: ložisko s kosoúhlým stykem bez alpha (nebo 15° s F_a bez f0), kuželíkové bez e a Y, soudečkové / naklápěcí
  bez e, válečkové s F_a bez e, Y, radiální síla na axiálním kuličkovém, F_r > 0,55 F_a na axiálním soudečkovém.
- Nezahrnuto: proměnné spektrum zatížení a otáček, indukované axiální síly dvojice jednotlivých ložisek (s kosoúhlým
  stykem, kuželíková: F_a je síla na ložisko, určí ji uživatel), tabulka e_C (e_C je vstup), provozní vůle, teplotní součinitel.

### Kontroly
Kontrola: P zpět z trvanlivosti, C / L10^(1/p) = P (1e-9).

### Ověření
`tests/test_analytic_rolling_bearing.py`:
- 6309 (C = 55,3 kN, C0 = 31,5 kN), F_r = 10 kN, 3000 1/min: L10 = 5,53^3 = 169,1 * 10^6 otáček, L10h = 939,5 h, s0 = 3,15.
- Tabulka 3: řádek f0 F_a / C0 = 1,03 (e = 0,28, Y = 1,55, X = 0,56) a P, P0 ručně; v polovině mezi 1,03 a 1,38:
  e = 0,29, Y = 1,50; F_a / F_r <= e: X = 1.
- a1 = 0,25 při 99 %, L_nmh = a1 a_ISO L10h, řádek trvanlivosti; a_ISO s nu1 z n a d_m ručně (rovnice kuličkových ložisek).
- a_ISO: spojité při kappa = 0,4 a 1 (1e-3), strop 50, roste s kappa a s e_C C_u / P, rovnice válečkových ložisek ručně.
- Válečkové ložisko p = 10/3.
- Druhy ručně: s kosoúhlým stykem 40° jednotlivě i ve dvojici, 25°, 15° na řádku tabulky (jednotlivě a ve dvojici s i = 2);
  soudečkové 22220 E s e = 0,26 (Y1 = 2,6 z e jako v tabulce SKF) a s katalogovými Y; naklápěcí kuličkové; jednořadé
  kuželíkové (Y0 zadané i z e); válečkové s axiální silou i bez ní; axiální kuličkové; axiální soudečkové 293, 294;
  a_ISO axiálních ložisek s 3 P a 2,5 P; odmítnutí.
- Odmítnutí: F_a bez f0, spolehlivost mimo tabulku 12, C_u bez e_C nebo kappa, kappa < 0,1, žádné zatížení, válečkové
  ložisko bez X0, Y0.
`tests/test_analytic_verification.py`:
- Tabulka 3 a tabulka 12 proti textu ISO 281:2007.
- Řešené příklady 2 a 3 z [4]: 6308, F_r = 3500 N, F_a = 1000 N, 800 1/min, nu = 20 mm^2/s, D_pw = 65 mm, e_C = 0,5,
  C_u = 1850 N, 96 %: f0 F_a / C0 = 0,550, e = 0,24, Y = 1,82, nu1 = 21,7, kappa = 0,92, e_C C_u / P = 0,24,
  a_ISO = 7,7 (7,67) v rámci vytištěných číslic; P = 3783 proti 3780 N, L10h = 50 740 proti 50 900 h a L4m = 213 900
  proti 216 000 h (příklad násobí zaokrouhlené hodnoty).
- Statická bezpečnost: příklad 6206 z [6] (C0 = 10,85 kN, F_r = 4 kN, F_a = 1,5 kN: 0,6 F_r + 0,5 F_a = 3,15 kN < F_r,
  tedy P0 = 4 kN, s0 = 2,7; F_r = 9 kN: s0 = 1,2), přímka X0, Y0 pro F_a / F_r > 0,8 [5] a příklad 5 z [3] (soudečkové
  ložisko 24026, C0 = 815 kN, P0 = 500 kN: s0 = 1,63).
- Další druhy, vytištěné P a trvanlivost: příklad C.3 z [7] (dvojice 7312 BECBP do O, 40°, F_r = 1,45 kN, F_a = 11,5 kN,
  3000 1/min: P = 0,57 F_r + 0,93 F_a = 11,52 kN, L10h = 17 400 h), aplikovaný příklad 4 z [4] (kuželíkové 30209 JR,
  e = 0,40, Y = 1,48, F_r = 6800 N, F_a = 3225 N: P = 7493 N, L10 = 3140 * 10^6 otáček), příklad 4 z [8] (32908XU,
  Y = 2,07, e = 0,29, F_r = 4,18 kN, F_a = 1,45 kN: P = 4,67 kN) a příklad 4 z [9] (soudečkové 23126CE4, F_r = 45 kN,
  F_a = 8 kN pod e, Y = 2,4: P = 64 200 N). Žádný katalogový příklad netiskne P0 při F_r + F_a; P0 druhů je ověřeno
  ručně proti součinitelům ISO 76.

### Zdroje
1. ISO 281:2007 Rolling bearings - Dynamic load ratings and rating life. ISO, Ženeva. (tabulka 3, tabulka 12, rovnice
   a_ISO (31)-(36) a nu1 (28), (29) porovnány s textem; reprodukuje je [4]; nu1 také v katalogu NTN)
2. ISO 76:2006 Rolling bearings - Static load ratings. (text 2006 nečten; X0, Y0 druhů čteny v ukázkách ISO 76:1987
   tabulka 2 a ISO 76:1978 tabulky 1, 2 na standards.iteh.ai, P0 >= F_r podle [5])
3. SKF: General Catalogue 5000 E (2003), příklad 5 (s. 80-81, statická bezpečnost); katalog valivých ložisek SKF,
   oddíl „Volba velikosti ložiska“ (údaje 6309; znovu neověřeno).
4. JTEKT (Koyo): Bearing knowledge 5-7, příklady výpočtu trvanlivosti 2 a 3 (jtekt.co.jp, čteno 4. 12. 2026).
5. Tabulky statického ekvivalentního zatížení (čteno 4. 12. 2026): SKF Rolling bearings PUB BU/P1 17000/1 EN (2018),
   s. 105-106, 254, 398-400 (kuličkové P0 = 0,6 F_r + 0,5 F_a, P0 < F_r -> P0 = F_r; s kosoúhlým stykem 0,5 F_r + Y0 F_a;
   tabulky s0 7, 8); NSK CAT. E728, tabulka 2 (X0, Y0 podle druhu ložiska a stykového úhlu); NTN CAT. 2203/E, A-41
   a záhlaví tabulky kuličkových ložisek; Schaeffler TPI 165, s. 8 (P0 = F0r pro F0a / F0r <= 0,8); JTEKT Bearing
   knowledge 5-5 (rovnice 5-40, 5-41).
6. FULI Bearings: Static vs dynamic load rating (blog fuli-bearings.com, čteno 4. 12. 2026), příklad 6206 (stránka
   prodejce ložisek; příklad výrobce, který skládá F_r a F_a, se nenašel).
7. SKF Rolling bearings PUB BU/P1 17000 EN (2018): s kosoúhlým stykem s. 398-400 (tabulka 10), kuželíková s. 680,
   válečková s. 509, naklápěcí kuličková s. 445, soudečková s. 784, axiální kuličková s. 469, axiální soudečková s. 917,
   příklad C.3 s. 228-230 (čteno 4. 12. 2026). ISO 281:2007 tabulky 3, 8, 11 a rovnice (37)-(42) čteny v kopii normy.
8. NTN CAT. 2203/E, Bearing load calculation, s. A-44, příklad 4 (ntnglobal.com, čteno 4. 12. 2026).
9. NSK CAT. E1103, s. A054-A055, příklady 4 a 5 (čteno 4. 12. 2026).
