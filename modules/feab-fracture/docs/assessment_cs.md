# crack_assessment

## Účel
Inženýrské posouzení trhliny v místě vyřešeného statického modelu tak, jak to dělají BS 7910 a API 579-1 část 9 na
napětí přes stěnu: je trhlina přípustná (diagram posouzení porušení), jak velká smí být (kritická velikost) a za kolik
cyklů k ní doroste (Parisův růst).

## Metoda
Linie klasifikace napětí od `start` (povrch s trhlinou) do `end` (protější povrch) se linearizuje příkazem
`path_results`; otevírací napětí je normálová složka n.sigma.n membránového a ohybového tenzoru, n = největší hlavní směr
napříč dráhou (nebo `normal`). Těleso s trhlinou `geometry` (deska, válec, tyč, otvor) a trhlina `crack` vyberou jednu
položku registru `feab_fracture.solutions.SOLUTIONS`: geometrické součinitele Y ve dvou bodech čela trhliny,
referenční napětí, meze platnosti a mezní velikost (tabulka níže). Faktor intenzity napětí desky (K = Y sigma sqrt(pi a),
MPa sqrt(m)):
- povrchová trhlina (hloubka a, poloviční délka c): Newman-Raju 1981, K = (sigma_m + H sigma_b) sqrt(pi a / Q) F
  v nejhlubším a v povrchovém bodě, konečná šířka f_w = sqrt(sec(pi c / W sqrt(a/t)));
- průchozí trhlina (2c): K = (sigma_m + sigma_b) sqrt(pi c) sqrt(sec(pi c / W));
- okrajová trhlina (a): Tada, F_t = r (0,752 + 2,02 x + 0,37 (1 - sin h)^3), F_b = r (0,923 + 0,199 (1 - sin h)^4),
  x = a/t, h = pi x / 2, r = sqrt(tan h / h) / cos h.
Plastický kolaps desky: referenční napětí podle BS 7910 přílohy P (normální omezení ohybu), sigma_ref = (P_b +
sqrt(P_b^2 + 9 P_m^2 (1 - alpha)^2)) / (3 (1 - alpha)^2), alpha = (a/t) / (1 + t/c) (povrchová, W >= 2 (c + t), jinak
2 a c / (t W)), a/t (okrajová trhlina s `bending_restrained`, povrchová vada s c -> nekonečno); průchozí trhlina sigma_ref = (P_b + sqrt(P_b^2 +
9 P_m^2)) / (3 (1 - 2c/W)). Okrajová trhlina volná v ohybu (výchozí) používá plastický kloub ligamentu s výstředným
tahem, (zeta P_m + P_b / 3 + sqrt((zeta P_m + P_b / 3)^2 + (1 - zeta)^2 P_m^2)) / (1 - zeta)^2, zeta = a/t ([10] L4,
[13] L4). FAD varianta 1 podle BS 7910:2019 (7.3.3, spojitá mez kluzu): K_r = max K / K_mat,
L_r = sigma_ref / Re, f(L_r) = (1 + L_r^2 / 2)^-0,5 (0,3 + 0,7 exp(-mu L_r^6)) pro L_r <= 1, nad ním f(1)
L_r^((N - 1) / (2 N)), 0 za L_r,max = (Re + Rm) / (2 Re); mu = min(0,001 E / Re; 0,6), N = 0,3 (1 - Re / Rm),
E = 210 000 MPa (ocel). Součinitel zatížení = násobek všech napětí, který posune
bod na čáru (bisekce). Růst: da/dN = C dK_A^m v nejhlubším bodě a dc/dN = C dK_C^m v povrchovém bodě (pod dK_th trhlina
neroste; stačí, když je nad prahem jeden z obou bodů, integruje se podle něj), rozkmit napětí = `case` - `case_min` nebo `range_factor` x `case`.

Tabelovaná řešení z [13] dávají K = sqrt(pi a) sum sigma_i f_i pro napětí ve stěně sigma(u) = sum sigma_i (u/t)^i od
povrchu s trhlinou; linearizované napětí je sigma_0 = sigma_m + sigma_b, sigma_1 = -2 sigma_b, takže Y_m = f_0 a
Y_b = f_0 - 2 (a/t) f_1 u povrchové trhliny, f_0 - 2 f_1 u průchozí trhliny (K se sqrt(pi c)), (1 - 2d/t) f_0 -
2 (a/t) f_1 u vnitřní trhliny. Tabulky se interpolují multilineárně v t/Ri, a/l a a/t (t/Ri = 0: tabulky rovinné desky
K1, K2 u osové trhliny, řádek Ri/t = nekonečno tabulek K15, K16 u obvodové); mimo ně příkaz skončí chybou. Referenční
napětí válce jsou ta z [13] přílohy L pro membránu (globální ohyb 0) plus ohybový podíl řešení desky se stejnou trhlinou
(P_b stěny).

| těleso / trhlina | vstup | řešení K | referenční napětí | platnost (jinak `CommandError`) |
|---|---|---|---|---|
| deska / povrchová (surface) | a, c, `width` | Newman-Raju [1], konečná šířka; volitelně M_k paty svaru [15] | příloha P [8] | 0 < a/c <= 2, a < 0,8 t |
| deska / vnitřní (embedded) | a (poloviční výška), c, `d` (střed pod `start`, 0 = střed stěny) | [13] K4, K5 | [13] L7 | a/c <= 1, 2a/t <= 0,5, a/d <= 0,9 k bližšímu povrchu; roste s pevným a/c do min(0,25 t; 0,9 d) |
| deska / rohová (corner) | a (podél dráhy), c (podél povrchu) | Newman-Raju [14] rovnice 37-52 | příloha P, povrchová vada | 0,2 <= a/c <= 2, a < 0,8 t, c/W < 0,5 |
| deska / průchozí (through) | c, `width` | sqrt(pi c) sqrt(sec(pi c / W)) | příloha P | c <= 0,4 W |
| deska / okrajová (edge) | a | Tada [4] | volná v ohybu [13] L4 (výchozí); `bending_restrained`: příloha P | a < 0,8 t |
| válec / povrchová, `orientation` osová | a, c, `Ri`, `location` | [13] K7, K8 (uvnitř), K10, K11 (vně); volitelně M_k | [13] L13, L19 | Ri/t >= 4, 2 <= 2c/a <= 10, a < 0,8 t |
| válec / povrchová, obvodová | jako výše | [13] K15, K16 (uvnitř), K18, K19 (vně); volitelně M_k | [13] L28-L29, L34-L35 | Ri/t >= 1 (uvnitř), 5 (vně), 2 <= 2c/a <= 32, a < 0,8 t |
| válec / průchozí, osová | c, `Ri`, `location` | [13] K13, K14 (včetně vyboulení skořepiny) | [13] L25 (součinitel typu Folias) | 5 <= Ri/t <= 100, 1 <= 2c/t <= 50 |
| válec / průchozí, obvodová | jako výše | [13] K21, K22 | [13] L40-L41 | 5 <= Ri/t <= 100, 2c/Rm <= 1 (a nad nejkratší tabelovanou délkou) |
| tyč / povrchová | a, c, `D` (0 = délka dráhy) | Raju-Newman [16] tabulka 3 | plastický čistý průřez kruhového ligamentu | 0,6 <= a/c <= 1, 0,05 <= a/D <= 0,35 |
| tyč / obvodová (circumferential) | a (po celém obvodu) | Tada 27.1, 27.2 [4] (Benthem-Koiter) | [13] L49-L52 | a <= 0,4 D |
| otvor / průchozí | c od stěny otvoru, `hole_radius`, `cracks` 1 / 2, `width` | Bowie, Newmanův fit [17] rovnice 14, konečná šířka | čistý průřez (2r + n c) / W | (2r + n c) / (W - 2c + n c) <= 0,8 |

Součinitel M_k paty svaru (`weld_toe`, délka připojení `weld_L` od paty k patě) podle Bownesse a Leeho, jak je otištěn
v [15] (A.80-A.83, T spoj / koutový svar, 45°, 3D fity v nejhlubším a povrchovém bodě), násobí povrchovou trhlinu desky
nebo válce; platnost 0,005 < a/t < 1, 0,05 <= a/2c <= 0,5, L/t >= 0,5 (L/t nad 2,75 se bere 2,75), M_k pod 1 je 1.
Nezahrnuto: rohová trhlina u otvoru (rovnice Newmana a Rajua [14] 62-94 je ve stěně otvoru pro a/c >= 1 až o 54 % nad
tabulkou MKP Rajua a Newmana (NASA TM-78728) a data, na která byla fitována, nebyla k dispozici), trhlina s rovným čelem
v tyči (rovnice otištěná v [15] A.88 obsahuje zjevnou tiskovou chybu).

## Proč tato volba
- Varianta 1 potřebuje jen Re, Rm a K_mat a je konzervativní pro všechny kovy; fity Newmana a Rajua jsou standardní
  řešení povrchové trhliny (asi do 5 % od jejich dat MKP pro a/t <= 0,8).
- Tabulky válců, vnitřní trhliny a tyče ze švédské příručky [13] jsou data MKP pro polynomické napětí (linearizované
  napětí se do nich vejde přesně), obecnější než rovnice BS 7910 přílohy M; jsou v jednom datovém souboru
  (`feab_fracture/fracture_tables.json`) čteném jednou interpolací.
- Okrajová trhlina je ve výchozím stavu volná v ohybu: pás zatížený tahem, jehož ligament se může natočit (obvyklý případ
  submodelu MKP); hodnota přílohy P se zabráněným ohybem je při a/t = 0,5 až 2,4krát nižší a tam nekonzervativní.
  (Změna: dřívější výchozí hodnota byla ta se zabráněným ohybem.)
- Linearizované napětí linie je to, pro co jsou řešení dělaná (membrána + ohyb desky); špičkové napětí se nepoužívá
  (konzervativní jen když je malé: trhlina ve vrubu potřebuje řešení váhovou funkcí).
- Společná integrace a a c nechá tvar trhliny vyvíjet podle obou hodnot K.

## Vnitřní postup
- Všechna napětí primární: žádné sekundární napětí, žádná interakce plasticity rho, žádné zbytkové napětí.
- Integrace Parisova zákona: 200 kroků RK4 rovnoměrně v ln(a) (ln(c) u průchozí trhliny) s cykly a druhým rozměrem jako
  stavem; geometrické součinitele se počítají jednou na velikost trhliny pro oba body, rozkmit i maximální napětí.
  Dvoubodová řešení rostou v a z nejhlubšího bodu a v c z povrchového bodu; jednobodová v hlavním rozměru (okrajová
  a obvodová trhlina tyče: a; průchozí trhliny: c s větším K konců; vnitřní: a s pevným a/c, větší K konců). Končí při
  mezní velikosti tělesa (a = 0,8 t u povrchové trhliny, c = 0,4 W u průchozí trhliny v desce, sloupce tabulek), na konci
  oblasti platnosti (`end` = 'validity') nebo kde součinitel zatížení při maximálních napětích klesne na 1 (lineární
  interpolace v posledním kroku). Poměr R a zavírání trhliny se nemodelují (plný rozkmit).
- Kritická velikost drží poměr a/c (bisekce na měřítku trhliny); None = dřív se dosáhne mezní velikosti nebo konce
  oblasti platnosti.
- Re a Rm se bez zadání berou z materiálu dílu v bodě `start`.
- Výchozí Parisovy konstanty: zjednodušený zákon BS 7910 pro ocel na vzduchu (A = 5,21e-13 N, mm = 1,65e-8 mm/cyklus
  s MPa sqrt(m), m = 3, práh 63 N/mm^1,5 = 2 MPa sqrt(m)).

## Kontroly
- Neznámé těleso nebo trhlina tělesa, K_mat, a, c, C nebo m nekladné, chybí Ri válce, chybí poloměr otvoru, pata svaru
  bez `weld_L` nebo ne u povrchové trhliny, rozměr mimo meze platnosti z tabulky výše (a >= 0,8 t u povrchové trhliny),
  chybí Re nebo Rm < Re: `CommandError` s porušenou mezí.
- Řádky kontrol: `fad` (K_r <= f(L_r)), `collapse` (L_r <= L_r,max), `load_factor` (informativní) a `life` při
  `design_blocks` > 0; `pass` = všechny započítané řádky <= 1.
- Dráha mimo síť: chyby `path_results`.

## Ověření
- `tests/test_crack_assessment.py::test_newman_raju_against_hand_values_and_limits`: a/c = a/t = 0,2 F/sqrt(Q) = 1,1222 (ruční
  výpočet); dlouhá mělká trhlina 1,122; mělký půlkruh 0,66 v nejhlubším bodě a 1,1násobek na povrchu.
- `test_through_and_edge_cracks`: uzavřené tvary, Tada F(0,5) = 2,83 a limita 1,122 obou součinitelů okrajové trhliny.
- `test_fad_curve_and_reference_stress`: f(1) = 0,5586, čistý průřez a mezní moment referenčního napětí, součinitel
  zatížení padne na čáru FAD.
- `test_paris_through_crack_against_the_closed_form`: život na 1e-6 integrálu da / (C (dS sqrt(pi a))^m); růst zastavený
  diagramem FAD končí v kritické velikosti (0,2 %).
- `test_command_on_a_plate_in_tension_and_bending`: konzolová deska, membrána 100 MPa a ohyb 150 MPa průřezu z dráhy MKP
  na 2 %, hodnoty K a historie příkazu.
- `test_newman_raju_against_the_finite_element_table_of_nasa_tp_1578`: rovnice proti tabulce MKP [6] (a/c = 0,2 až 2,
  a/t = 0,2 až 0,8, c/b = 0,2, tah a ohyb, nejhlubší a povrchový bod): tah v rámci 5 % pro a/t <= 0,6 a 8 % při
  a/t = 0,8 (rovnice je o 7 % výš při a/c = 0,2, a/t = 0,8), ohyb v rámci 0,07.
- `test_option_1_fad_of_bs_7910_2019`: mu, N, větev nad L_r = 1 a její spojitost, mez L_r,max, jak je cituje [7].
- `test_reference_stress_of_bs_7910_annex_p`: povrchová vada pro W >= 2 (c + t) i pod tím, průchozí vada (rovnice A.1,
  A.2 v [8]).
- `test_saq_handbook_example_reference_stress_and_k`: řešený příklad z [10] (deska t = 40, W = 500 mm, povrchová
  trhlina a = 9, 2c = 36 mm, primární membránové napětí 100 MPa, R_p0,2 = 280 MPa): zeta = 0,0698 (= alfa), L_r = 0,384
  reprodukováno; K v nejhlubším / povrchovém bodě 15,07 / 12,41 MPa sqrt(m) z vlastních tabulek příručky v rámci
  3,4 % / 0,8 % (Newman-Raju); příklad posuzuje na čáře R6 Rev. 3 (0,978 při L_r = 0,384), čára varianty 1 dává 0,964.
- `test_paris_esdep_worked_example`: okrajová trhlina z [9] (2 -> 10 mm, 100 MPa, C = 2e-13 N mm, m = 3, Y = 1,12:
  500 000 cyklů) v rámci 1 % (Tadovo Y je 1,122 až 1,125 místo 1,12).
- `test_every_geometry_assesses_and_grows`: každá položka registru dá bod FAD, kritickou velikost a historii růstu
  končící na mezní velikosti, čáře FAD nebo konci platnosti; dvoubodová řešení rostou v a i c.
- `test_corner_crack_against_the_finite_elements_of_nasa_tm_89070`: [14] rovnice 37-52 proti tabulce MKP [18] (c/b =
  0,04, a/c 0,2 až 2, a/t 0,2, 0,5): tah -3 až +11 % (rovnice výš v nejhlubším bodě při a/c 0,2 až 0,4, a/t = 0,5), ohyb
  -0,05 až +0,11 normovaného součinitele.
- `test_embedded_crack_tables_of_ssm_2018_18_against_newman_raju`: tabulky K4, K5 z [13] (centrovaná, membrána) v rámci
  1 % od rovnice vnitřní trhliny z [14] (rovnice 3-11) pro a/c 0,125 až 1, 2a/t 0,1 až 0,5.
- `test_edge_crack_reference_stress_free_to_bend`: [13] L4 = plastický kloub ligamentu při výstředném tahu (482,84 MPa
  při a/t = 0,5, sigma_m = 100), 1,28násobek hodnoty se zabráněným ohybem při a/t = 0,2.
- `test_cylinder_tables_of_ssm_2018_18`: otištěné buňky z [13] přesně (K7 Ri/t = 10, l/a = 5, a/t = 0,5: 1,058;
  Ri/t = 4, l/a = 2, a/t = 0,2: 0,643; K13-1 Ri/t = 5, l/t = 10: 2,396, 0,987; K21-1 Ri/t = 10, lm/Rm = 0,4: 1,583,
  0,649); začátek na vnějším povrchu prohodí konce a znaménko ohybu.
- `test_axial_through_crack_bulging_against_folias`: střední součinitel konců z K13, K14 v rámci -4,1 až +3,5 %
  součinitele Folias sqrt(1 + 1,255 l^2 - 0,0135 l^4), l = c / sqrt(Rm t) (Erdogan a Kibler; Ri/t 5 až 100, l 0,4 až
  2,1).
- `test_circumferential_outside_crack_against_raju_newman`: K18, K19 z [13] v rámci -1 až +7 % od tabulky MKP 1 z [16]
  (R/t = 10, a/c 0,6 až 1, a/t 0,2, 0,5).
- `test_bar_cracks`: tabulka 3 z [16] reprodukována (a/c = 0,8, a/D = 0,2: 1,131, 1,200 v tahu, 0,830, 1,028 v ohybu);
  obvodová trhlina (Tada) v rámci 3 % v tahu a 4 % v ohybu od [13] K26 (a/R 0,1 až 0,8); čistý průřez mělké trhliny:
  sigma_m a 16 / (3 pi) pružného ohybu.
- `test_through_cracks_at_a_hole_against_bowie`: fit [17] 0 až -3,6 % pod hodnotami hraniční kolokace z [19] tabulky I
  (dvě trhliny, a/R 1,02 až 4); jedna trhlina: 3,39 pro krátkou a 0,707 pro dlouhou trhlinu.
- `test_weld_toe_mk`: M_k >= 1, 2,01 v nejhlubším bodě pro a/B = 0,01, a/2c = 0,05, L/B = 2 (2D řešení z [20] tam dává
  2,56), 1 u hluboké trhliny, součin s řešením desky. (Jen tyto vlastnosti: publikovaná tabulka 3D fitů nenalezena.)

## Zdroje
1. J. C. Newman, I. S. Raju: An empirical stress-intensity factor equation for the surface crack. Eng. Fract. Mech. 15
   (1981) 185-192. (rovnice ověřeny člen po členu proti NASA TM-85793 (1984), rovnice 14-36, a porovnány s [6])
2. BS 7910:2019 Guide to methods for assessing the acceptability of flaws in metallic structures, kapitola 7 (FAD),
   příloha M (intenzita napětí), příloha P (referenční napětí). (neověřeno: norma nečtena a publikované řešené
   posouzení na čáře varianty 1 nenalezeno (žádný příklad s vytištěným mu, N, f(L_r) nebo L_r > 1); čára varianty 1
   podle [7], referenční napětí desky podle [8] (vydání 2005) a L_r povrchové vady z [10]. Okrajová vada (prodloužená
   povrchová vada, BS 7910:2019 P.5.2 podle tabulky článků v [11]) používá limitu c -> nekonečno řešení desky
   s normálním omezením ohybu z [8] (alfa = a/t); vlastní rovnice nečtena. [10] rovnice L5-L6 (podle Willoughby
   a Davey, ASTM STP 1020, 1989) dávají dlouhou povrchovou trhlinu se zanedbatelným omezením ohybu, (zeta sigma_m +
   sigma_b / 3 + sqrt((zeta sigma_m + sigma_b / 3)^2 + (1 - zeta)^2 sigma_m^2)) / (1 - zeta)^2 se zeta = a/t, což je
   více (tah: 1,28krát při a/t = 0,2, 2,41krát při 0,5): výchozí hodnota okrajové trhliny, volné v ohybu.)
3. API 579-1/ASME FFS-1 (2021), část 9. (norma nečtena.) Její čára úrovně 2 je K_r = (1 - 0,14 L_r^2)(0,3 +
   0,7 exp(-0,65 L_r^6)) (čára varianty 1 R6 Rev. 3) s mezí L_r,max = (1 + R_m / R_e) / 2, citováno v [12]: stejná
   mez jako BS 7910, jiná čára (bez mu, bez větve N nad L_r = 1; 0,978 proti 0,964 při L_r = 0,384, [10]). Referenční
   napětí desek z API 579 přílohy 9C nečtena; příklad desky z API 579-2 nenalezen (jeho příklady části 9, 9.5 a 9.6,
   jsou válce).
4. H. Tada, P. C. Paris, G. R. Irwin: The Stress Analysis of Cracks Handbook, 3. vyd., ASME 2000. (neověřeno)
5. T. L. Anderson: Fracture Mechanics, 4. vyd., CRC 2017, kapitoly 2 a 10. (neověřeno)
6. J. C. Newman, I. S. Raju: Analyses of surface cracks in finite plates under tension or bending loads. NASA TP-1578,
   1979, tabulka I.
7. ABS: Guidance Notes on Fracture Analysis for Marine and Offshore Structures, 2022, 6/4.1 (citace čáry varianty 1
   BS 7910).
8. TWI: PVP2011-57255, příloha A (reprodukovaná řešení desek z BS 7910:2005, příloha P).
9. ESDEP, přednáška 12.13 (Fatigue: fracture mechanics), řešený příklad růstu trhliny.
10. B. Andersson a kol.: A procedure for safety assessment of components with cracks - Handbook, 3. přepracované vyd.,
    SAQ/FoU-Report 96/08, SAQ Kontroll AB 1996 (osti.gov 529059), příloha X, příklad (s. 99-104), příloha L, rovnice L3,
    L5, L6 (čteno 4. 12. 2026).
11. D. Kouzoumis, I. Hadley, M. Mostafavi: Validation of BS 7910 fracture assessment procedures: wide plates and
    cylinders. Int. J. Pres. Ves. Pip. (2021) 104309, tabulka 1 (čísla článků BS 7910:2019, příloha P).
12. Zhu a kol.: PVP2025-154006 (osti.gov 2586429), rovnice (12), (13) (citovaná čára a mez API 579-1 úrovně 2).
13. P. Dillström a kol.: Procedure for safety assessment of components with defects - Handbook, 5. vyd., SSM Research
    report 2018:18, příloha K (tabulky K1-K26, geometrické funkce f0, f1 převzaté z PDF a namátkou zkontrolované),
    příloha L (mezní zatížení L4, L7, L13, L19, L25, L28-L29, L34-L35, L40-L41, L49-L52).
14. J. C. Newman, I. S. Raju: Stress-intensity factor equations for cracks in three-dimensional finite bodies subjected
    to tension and bending loads. NASA TM-85793, 1984 (vnitřní rovnice 3-11, povrchová 14-36, rohová 37-52).
15. FITNET Fitness-for-Service Procedure MK7, příloha A (2006): M_k paty svaru podle Bownesse a Leeho (A.80-A.83),
    řešení tyčí (A.88, A.92, A.93; A.93 tiskne -0,313 u členu x^3 ohybové řady, Tada a tabulka K26 z [13] vyžadují
    +0,3125 = 5/16, použito zde).
16. I. S. Raju, J. C. Newman: Stress-intensity factors for circumferential surface cracks in pipes and rods under
    tension and bending loads. NASA TM-87594, 1985, tabulky 1 a 3.
17. J. C. Newman: Predicting failure of specimens with either surface cracks or corner cracks at holes. NASA TN D-8244,
    1976, rovnice 11, 13, 14.
18. I. S. Raju, J. C. Newman: Finite-element analysis of corner cracks in rectangular bars. NASA TM-89070, 1987, tabulka 1.
19. J. C. Newman: An improved method of collocation for the stress analysis of cracked plates with various shaped
    boundaries. NASA TN D-6376, 1971, tabulka I.
20. DNV pro BOEMRE: Fatigue calculations for existing Gulf of Mexico fixed structures, TA&R 675, zpráva
    EP034372-2011-01 rev. 1, 2012 (2D M_k paty svaru podle Bownesse a Leeho).
