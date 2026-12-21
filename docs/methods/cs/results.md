# Zpracování výsledků

Výsledky odvozené z vyřešených analýz: kombinace zatěžovacích stavů a obálky, výsledky podél přímky a linearizace
napětí, síly v řezu, odhad chyby, submodely a posouzení plasticity. Kód: `feab/post/combinations.py`,
`feab/post/path.py`, `feab/post/section.py`, `feab/post/error_estimate.py`, `feab/post/plasticity.py`,
`feab_plugins/submodel.py`, `feab/app/combine.py`, `feab/app/evaluate.py`.

## combinations

### Účel
Kombinace zatěžovacích stavů lineární statické analýzy (`static`, `shell_static`): uživatelské kombinace (součinitel pro každý stav) a kombinace
podle EN 1990 vytvořené z kategorie zatížení každého stavu.

### Metoda
Superpozice: pro kombinaci se součiniteli w_c je U = sum w_c U_c, S = sum w_c S_c (tenzor napětí), dT = sum w_c dT_c,
reakce se sečtou stejně; von Mises z kombinovaného tenzoru. Kombinace se připojí ke stavům výsledku, takže každý
nástroj, který čte stavy (pole, přehled, hot-spoty, protokol, únava), je převezme.

EN 1990 (`en1990_combinations`), zatížení stavu: stálé G, proměnné Q (psi0, psi1, psi2 z tabulky A1.1 podle třídy,
nebo tři čísla), mimořádné A; proměnné stavy jedné vylučovací skupiny nikdy nepůsobí současně.
- MSÚ 6.10: gamma_G G + gamma_Q Q_1 + gamma_Q psi0,i Q_i, jedna kombinace pro každé hlavní Q_1, všechna G s gamma_G,sup = 1,35
  nebo všechna s gamma_G,inf = 1,0, a samotné G; 6.10a: gamma_G G + gamma_Q psi0 sum Q; 6.10b: xi gamma_G,sup G + gamma_Q Q_1 +
  gamma_Q psi0 Q_i.
- Mimořádná 6.11b: G + A_d + psi1,1 (nebo psi2,1) Q_1 + psi2,i Q_i.
- MSP charakteristická 6.14b: G + Q_1 + psi0 Q_i; častá 6.15b: G + psi1 Q_1 + psi2 Q_i; kvazistálá 6.16b: G + psi2 sum Q.

### Proč tato volba
- Výsledky lineární analýzy se sčítají přesně; řešení kombinace by stálo jedno řešení a dalo stejné pole.
- Každé proměnné zatížení se bere jako nepříznivé (působí se svým součinitelem); kombinace bez něj existují také, protože
  každé proměnné zatížení je jednou hlavní a vytvoří se i samotné G. Příznivé části stálého zatížení (gamma_G,inf na
  některá G, gamma_G,sup na jiná) se nevytvářejí: rozdělte takový stav na dva, nebo kombinaci přidejte ručně.

### Vnitřní postup
- Kombinace patří do `Analysis.combinations` (název, součinitele, druh); vytvořené nesou svůj druh (ULS, ULS accidental,
  SLS characteristic, SLS frequent, SLS quasi-permanent) a `replace` odstraní jen je.
- Nulové součinitele se vynechají; stejné kombinace se vytvoří jednou; nejvýše 2000.
- Síly šroubů a zpráva o svěrné síle se nekombinují (info ponechá stavy).
- `shell_static` (vlastní řešič): nejdřív se složí posuvy a výsledky se počítají z nich. Napětí obou povrchů, porušení
  vrstev, síly v prutech a momentové reakce kombinace tak patří součtu zatížení.

### Kontroly
- Kombinace mimo `static` a `shell_static`, u `shell_static` s řešičem calculix, s neznámým stavem, bez součinitele nebo se jménem stavu či jiné kombinace:
  `DiscretizationError` / `CommandError`.
- Třída psi, která není v tabulce a nejsou to tři čísla v 0 ... 1: `CombinationError`.

### Ověření
- `tests/test_combinations.py::test_a_combination_is_the_superposition_of_its_cases`: U, S, von Mises a reakce.
- `tests/test_shell_own.py::test_a_combination_of_shell_cases_is_the_case_of_the_combined_loads`: vrstvená deska se
  žebrem, kombinace se rovná stavu s násobenými zatíženími (napětí 1e-8, rezerva první vrstvy 1e-6).
- `test_en1990_uls_and_sls_factors`, `test_en1990_610ab_accidental_and_exclusive_groups`: součinitele výrazů.
- `test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Zdroje
1. ČSN EN 1990:2004 + A1 Eurokód - Zásady navrhování konstrukcí, 6.4.3, 6.5.3, tabulka A1.1, A1.2(B). (neověřeno)

## envelope

### Účel
Největší (nebo nejmenší) hodnota uzlového pole přes stavy nebo kombinace a který stav kde rozhoduje.

### Metoda
V každém uzlu e = max_c v_c (nebo min); rozhodující stav = argmax. Přes: kombinace, stavy nebo vše, případně jen
kombinace jednoho druhu.

### Proč tato volba
- Obálka požadovaného pole v uzlech (von Mises, složka, |U|) je to, co čte posouzení; obálka složek tenzoru by míchala
  stavy a nebyla by stavem napjatosti.

### Vnitřní postup
- Vrací extrém, jeho uzel a bod, rozhodující stav a stavy, které rozhodují v nejvíce uzlech.

### Kontroly
- Výsledek není statický, neznámé pole, žádný stav k obálce: `CommandError`.

### Ověření
- `tests/test_combinations.py::test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Zdroje
1. ČSN EN 1990:2004, 6.4.3 (návrhová hodnota z rozhodující kombinace). (neověřeno)

## path_results

### Účel
Uzlová pole na přímce skrz model (průběh přes stěnu, přes nosný průřez) a pro statický výsledek linearizace napětí na
ní: membránové, ohybové a špičkové napětí linie klasifikace napětí (tlakové nádoby, ASME VIII-2 příloha 5-A,
EN 13445-3 příloha C).

### Metoda
n rovnoměrně rozložených bodů z A do B; každý se najde ve svém prvku tet10 a uzlová pole se interpolují tvarovými
funkcemi. Linearizace každé složky tenzoru sigma(s), s v [0, t]:
sigma_m = 1/t int sigma ds, sigma_b = 6/t^2 int sigma (t/2 - s) ds (v s = 0, - sigma_b v s = t),
sigma_p(s) = sigma(s) - sigma_m - sigma_b (1 - 2 s/t). Integrály složeným Simpsonovým pravidlem (přesně pro kvadratické
napětí). Ekvivalentní napětí (von Mises a Tresca) membránového tenzoru, membránového + ohybového, celkového a špičkové
části na obou koncích.

### Proč tato volba
- Linearizace složek a ekvivalent linearizovaného tenzoru je postup norem; linearizace ekvivalentního napětí by nebyla
  tenzor.
- Uzlová napětí jsou průměrovaná rekonstrukce FEAB; čára přes málo prvků dá hrubý průběh: použijte 3 a více prvků přes
  tloušťku.

### Vnitřní postup
- Ohyb se počítá pro všech šest složek; normy v některých vydáních vynechávají smyk přes tloušťku (když na tom záleží,
  čtěte hodnoty složek).
- Složky napětí jsou v pořadí FEAB xx, yy, zz, xy, xz, yz (názvy polí Sxz a Syz ho sledují).

### Kontroly
- Bod dál mimo síť, než je tolerance (5 % velikosti prvku): `CommandError` s bodem.
- Začátek rovný konci, méně než 3 body: `CommandError`.

### Ověření
- `tests/test_path.py::test_simpson_and_the_linearization_of_known_fields`: lineární pole nemá špičku, kvadratické má
  přesný průměr a špičku.
- `test_thick_tube_linearization_matches_lame`: obvodová membrána p a / (b - a) na 0,5 %, ohyb Lamého pole na 2 %.
- `test_the_shear_fields_carry_the_kernel_order`.

### Zdroje
1. ASME Boiler and Pressure Vessel Code, Section VIII Division 2, Annex 5-A (Linearization of stress results). (neověřeno)
2. EN 13445-3:2021, příloha C (kategorizace napětí). (neověřeno)

## crack_assessment

### Účel
Inženýrské posouzení trhliny v místě vyřešeného statického modelu tak, jak to dělají BS 7910 a API 579-1 část 9 na
napětí přes stěnu: je trhlina přípustná (diagram posouzení porušení), jak velká smí být (kritická velikost) a za kolik
cyklů k ní doroste (Parisův růst).

### Metoda
Linie klasifikace napětí od `start` (povrch s trhlinou) do `end` (protější povrch) se linearizuje příkazem
`path_results`; otevírací napětí je normálová složka n.sigma.n membránového a ohybového tenzoru, n = největší hlavní směr
napříč dráhou (nebo `normal`). Těleso s trhlinou `geometry` (deska, válec, tyč, otvor) a trhlina `crack` vyberou jednu
položku registru `feab.post.fracture_solutions.SOLUTIONS`: geometrické součinitele Y ve dvou bodech čela trhliny,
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
neroste), rozkmit napětí = `case` - `case_min` nebo `range_factor` x `case`.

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

### Proč tato volba
- Varianta 1 potřebuje jen Re, Rm a K_mat a je konzervativní pro všechny kovy; fity Newmana a Rajua jsou standardní
  řešení povrchové trhliny (asi do 5 % od jejich dat MKP pro a/t <= 0,8).
- Tabulky válců, vnitřní trhliny a tyče ze švédské příručky [13] jsou data MKP pro polynomické napětí (linearizované
  napětí se do nich vejde přesně), obecnější než rovnice BS 7910 přílohy M; jsou v jednom datovém souboru
  (feab/post/data/fracture_tables.json) čteném jednou interpolací.
- Okrajová trhlina je ve výchozím stavu volná v ohybu: pás zatížený tahem, jehož ligament se může natočit (obvyklý případ
  submodelu MKP); hodnota přílohy P se zabráněným ohybem je při a/t = 0,5 až 2,4krát nižší a tam nekonzervativní.
  (Změna: dřívější výchozí hodnota byla ta se zabráněným ohybem.)
- Linearizované napětí linie je to, pro co jsou řešení dělaná (membrána + ohyb desky); špičkové napětí se nepoužívá
  (konzervativní jen když je malé: trhlina ve vrubu potřebuje řešení váhovou funkcí).
- Společná integrace a a c nechá tvar trhliny vyvíjet podle obou hodnot K.

### Vnitřní postup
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

### Kontroly
- Neznámé těleso nebo trhlina tělesa, K_mat, a, c, C nebo m nekladné, chybí Ri válce, chybí poloměr otvoru, pata svaru
  bez `weld_L` nebo ne u povrchové trhliny, rozměr mimo meze platnosti z tabulky výše (a >= 0,8 t u povrchové trhliny),
  chybí Re nebo Rm < Re: `CommandError` s porušenou mezí.
- Řádky kontrol: `fad` (K_r <= f(L_r)), `collapse` (L_r <= L_r,max), `load_factor` (informativní) a `life` při
  `design_blocks` > 0; `pass` = všechny započítané řádky <= 1.
- Dráha mimo síť: chyby `path_results`.

### Ověření
- `tests/test_fracture.py::test_newman_raju_against_hand_values_and_limits`: a/c = a/t = 0,2 F/sqrt(Q) = 1,1222 (ruční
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

### Zdroje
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

## section_force

### Účel
Síla a moment přenášené řezem modelu (rovina nebo rozhraní dílů): vnitřní síly hřídele, oka, šroubované příruby, tok
zatížení konstrukcí; kontrola řezu submodelu.

### Metoda
Kladná strana E+ = prvky, jejichž těžiště leží na straně normály roviny (v zadaných dílech), nebo prvky zadaných dílů.
Uzly řezu = uzly, které E+ sdílí se zbytkem. Vnitřní uzlové síly samotného E+ (včetně teplotního přetvoření) v uzlech
řezu jsou síla záporné strany na kladnou: T = sum f+, M = sum (x - p) x f+. Normálová síla N = - T . n (tah kladný),
posouvající síla, krut M . n, ohybový moment.

### Proč tato volba
- Uzlové síly prvků splňují rovnováhu volného tělesa E+ přesně pro libovolnou síť (rovina mezi stěnami prvků dá
  zubatý řez, stále přesný).
- Integrace uzlových napětí přes řez by nesla chybu rekonstrukce napětí.

### Vnitřní postup
- Plošné pružiny, tuhé plochy a FE šrouby, které řez kříží, nejsou síly prvků a nepočítají se.
- Zatížení nebo podpora v uzlech řezu se rozdělí mezi strany tak, jak je rozdělí síly prvků.

### Kontroly
- Řez bez prvku na jedné straně nebo bez společného uzlu: `CommandError`.

### Ověření
- `tests/test_section.py`: řez konzolou dá posouvající sílu P a moment P (L - z) na 1e-9, rozhraní dvou dílů je rovné
  rovinnému řezu, ohřátá tyč mezi posuvnými podporami nese - E alpha dT A na 1e-9.

### Zdroje
1. K. J. Bathe: Finite Element Procedures, 2. vydání, 2014 (uzlové síly prvků). (neověřeno)

## error_estimate

### Účel
Odhad chyby diskretizace lineárního statického výsledku v energetické normě, celkem a po prvcích: kde zjemnit, a číslo
do protokolu vedle GCI konvergence sítě.

### Metoda
Zienkiewicz-Zhu: sigma_h = C (B u - alpha dT) ve 4 Gaussových bodech, sigma* = rekonstruovaná uzlová napětí
interpolovaná tvarovými funkcemi; ||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV, ||u||_e^2 = int
sigma_h^T C^-1 sigma_h dV (čtyřbodové pravidlo). eta = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2)); indikátor
eta_e = ||e||_e / sqrt(celkem / m) (1 = rovnoměrný podíl).

### Proč tato volba
- Rekonstrukce extrapolací a průměrem v uzlech je původní odhad ZZ; superkonvergentní rekonstrukce (SPR) by byla
  ostřejší, ale potřebuje okolí každého uzlu.
- Energetická norma je norma, kterou řešení MKP minimalizuje; lokální chyby napětí v singularitách se ukážou jako velké
  eta_e, které se zjemněním neklesají.

### Vnitřní postup
- Prvky po blocích 20000 (vektorizovaně, bez matice).
- Výstup: eta pro každý stav, prvky s největším eta_e (těžiště, díl), počet nad 2.

### Kontroly
- Analýza není statická, neznámý stav: `CommandError`.

### Ověření
- `tests/test_error_estimate.py`: napětí v Gaussových bodech se rovnají rekonstrukci jádra; rovnoměrný tah má eta
  < 1e-9; eta konzoly klesá monotónně při třech zjemněních; příkaz určí vetknutý konec jako první.

### Zdroje
1. O. C. Zienkiewicz, J. Z. Zhu: A simple error estimator and adaptive procedure for practical engineering analysis.
   Int. J. Numer. Methods Eng. 24 (1987) 337-357. (neověřeno)

## submodel_boundary

### Účel
Podrobný model oblasti (zaoblení, paty svaru, díry) řízený posuvy hrubého globálního modelu na jeho řezných plochách.

### Metoda
Submodel je analýza na pojmenované síti: jemnější síti, síti některých dílů (`MeshSettings.parts`) nebo vlastní geometrie
(`MeshSettings.geometry`). Relace přenese globální statický výsledek do uzlů submodelu tvarovými funkcemi tet10
globální sítě (`feab.mesh.transfer`); řezné plochy dostanou tyto posuvy (hodnota v každém uzlu, `Context.fix`). Jedna
analýza submodelu sleduje jeden stav nebo kombinaci globální analýzy.

### Proč tato volba
- Řezné hranice řízené posuvy jsou klasické submodelování (interpolace řezné hranice); hranice řízené silami potřebují
  navíc podporu proti tuhému pohybu.
- Předepsané hodnoty FEAB jsou jedna sada pro všechny stavy, stav na analýzu tedy ponechá řešič beze změny.

### Vnitřní postup
- `parts`: síťovač zasíťuje všechny díly a ponechá prvky zadaných; bývalá rozhraní se stanou vnějšími plochami.
- Zatížení uvnitř submodelu (tlak, tíha, teplota) se zadávají v jeho vlastním stavu.
- St. Venant: řez musí ležet daleko od detailu; porovnejte reakci řezu se `section_force` globálního modelu.

### Kontroly
- Zdroj, který není statický výsledek, neznámý stav, výsledky, které nesedí na uzly: `DiscretizationError`.
- Zdroj s FE šrouby nebo otevřenými kontakty na jiné síti: přenos ho odmítne.

### Ověření
- `tests/test_submodel.py::test_a_submodel_on_the_same_nodes_reproduces_the_global_solution`: U a S rovné globálnímu
  řešení, reakce řezu rovná síle v řezu globálního modelu.
- `test_mesh_of_some_parts_only` (pomalý, Gmsh).

### Zdroje
1. A. K. Cormier, B. R. Smallwood, G. B. Sinclair, G. Meda: Aggressive submodelling of stress concentrations.
   Int. J. Numer. Methods Eng. 46 (1999) 889-909. (neověřeno)

## plasticity_assessment

### Účel
Lokální pružně-plastické napětí a přetvoření ve špičkách napětí lineárního výsledku nad mezí kluzu (vruby, zaoblení):
rychlá kontrola před nelineární analýzou a přetvoření pro mezní přetvoření.

### Metoda
Monotónní křivka eps(s) = s / E + eps_p(s), eps_p po částech lineární: bilineární z Re a plastic_Et (H = E Et / (E - Et)),
nebo tabulka plastic_curve (poslední sklon pokračuje). Pružné napětí von Mises e:
Neuber s eps(s) = e^2 / E; Glinka s^2 / (2E) + int s d eps_p = e^2 / (2E). Řešeno půlením intervalu (s <= e); na
dokonale plastické prodlevě s = napětí prodlevy a přetvoření z pravidla.

### Proč tato volba
- Obě pravidla ohraničují lokální přetvoření (Neuber shora, Glinka zdola) pro lokální plastickou zónu; jednoosá křivka
  s ekvivalentním napětím je nejjednodušší víceosé použití (Hoffmann-Seeger bez poměru napětí).
- Stejná data materiálu jako nelineární statika, obě se tedy dají porovnat.

### Vnitřní postup
- Špičky nad Re v každém stavu, nejméně `radius` od sebe (`pick_hotspots`); materiál dílu každého uzlu.
- Díl, jehož podíl uzlů nad Re přesáhne `plastic_zone_limit` (5 %), dostane varování: nejde o lokální zónu.
- `strain_limit` > 0 posoudí přetvoření podle Neubera; lokální napětí nad Rm se označí.

### Kontroly
- Materiál bez Re a bez plastic_curve, křivka, která neroste, Et >= E: hlášeno v uzlu.
- Výsledek není statický: `CommandError`.

### Ověření
- `tests/test_plasticity_assessment.py`: bilineární uzavřené tvary obou pravidel na 1e-9, přetvoření dokonale
  plastického materiálu, tabulka rovná bilineární křivce, příkaz na konzole za mezí kluzu.

### Zdroje
1. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. J. Appl. Mech. 28 (1961) 544-550. (neověřeno)
2. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Mater. Sci. Eng. 50
   (1981) 93-100. (neověřeno)


## margins

### Účel
Tabulka rezerv bezpečnosti (MoS) konstrukce kosmického prostředku ve tvaru ECSS-E-ST-32-10: pro každý díl a mezní
zatěžovací stav rezerva vůči mezi kluzu a mezi pevnosti se součiniteli bezpečnosti, modelovým, projektovým
a kvalifikačním součinitelem, rozhodující stav každého dílu a nejmenší rezerva; kvazistatická zatížení při startu
(osové a příčné g současně) ze tří jednotkových stavů.

### Metoda
- Návrhové napětí sigma_d = KM KP KQ sigma_vM(mezní zatížení); MoS_yield = Re / (FOSY sigma_d) - 1,
  MoS_ultimate = Rm / (FOSU sigma_d) - 1 v místě největšího napětí von Mises každého dílu (Re, Rm materiálu dílu).
  Rezerva >= 0 vyhovuje.
- Kvazistatická zatížení: statické stavy 1 g ve směrech +x, +y, +z (`unit_cases`); zrychlení (gx, gy, gz) [g] má tenzor
  napětí gx S_x + gy S_y + gz S_z (superpozice) a z něj napětí von Mises. Generované vektory (`qsl_vectors`): osové +-a
  s příčným l v `directions` směrech příčné roviny (výchozí 36: nejhorší směr mezi dvěma z nich přidá nejvýše 0,4 %;
  8 směrů 7,6 %), samotné osové +-a a samotné příčné l.

### Proč tato volba
- Součinitele projektu závisí na způsobu ověření (kvalifikační nebo protoletový model, zkouška nebo jen výpočet) podle
  ECSS-E-ST-32-10; jsou to vstupy. Výchozí FOSY 1,1 a FOSU 1,25 jsou obvyklé hodnoty kovových konstrukcí ověřených
  kvalifikační zkouškou.
- Von Mises je podmínka plasticity tvárných kovů; rezerva k mezi pevnosti se stejným napětím je obvyklý tvar pružného
  výpočtu. Kompozity, vložky, šrouby a vzpěr potřebují vlastní kritéria (zde nejsou).
- Tři jednotkové stavy a superpozice dají každý směr příčného zatížení bez statického stavu pro každou kombinaci.

### Vnitřní postup
- `feab/post/margins.py` (numerika), příkaz relace `margins` v `feab/app/evaluate.py` (jen čtení).
- `exclude` = výběry, jejichž uzly a uzly do vzdálenosti `exclude_radius` mm se nepočítají (singularity napětí
  u podpor a bodových zatížení); `parts` omezí tabulku.
- Díl, jehož materiál nemá Re nebo Rm, nedostane rezervu, jen poznámku.
- Uzel na rozhraní dvou dílů se posuzuje jednou pro každý díl, pokaždé s napětím a pevností tohoto dílu.

### Kontroly
- Součinitel menší než 1: `CommandError`. `unit_cases` bez x, y a z nebo bez axial_g / lateral_g: `CommandError`.
- Výsledek, který není statický s napětím: `CommandError`.

### Ověření
- `tests/test_margins.py`: tyč na posuvných podporách v rovnoměrném tahu (sigma = F / A přesně): obě rezervy na 1e-9
  s FOSY 1,25, FOSU 1,4, KM 1,1; totéž s KQ 1,25 nevyhoví; QSL 7,5 g osově s 3 g příčně z jednotkových stavů:
  rozhodující napětí 7,5 sigma_1 a jeho rezerva na 1e-9, 26 vektorů zatížení; vyloučení zatížené plochy; vektory QSL
  a rozhodující řádek; ohřátý hliník na oceli: největší napětí a rezerva každého dílu z jeho vlastních prvků, v obou
  pořadích dílů.

### Zdroje
1. ECSS-E-ST-32-10C Rev.2: Space engineering - Structural factors of safety for spaceflight hardware. ESA-ESTEC, 2019.
   (neověřeno)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013. (neověřeno)


## sine_assessment

### Účel
Vyhodnocení sinusových vibrací kosmického prostředku nebo jednotky v sondě (místo uchycení jednotky, rozhraní):
hledání rezonancí při nízké úrovni, odezva proti kvalifikační úrovni jednotky nebo dovolené hodnotě a primární notching
vstupu, který udrží odezvu na této mezi.

### Metoda
- Odezva na jednotkový vstup H(f) = |odezva(f)| / vstup(f) z průběhů sondy harmonické analýzy se sinusovým buzením
  základny (`input_g`); vektorová veličina jako jedna složka nebo velikost výslednice sqrt(součet |a_c|^2).
- Rezonance: lokální maxima H nad `min_amplification`; Q = f0 / (f2 - f1) z bodů polovičního výkonu
  H = H(f0) / sqrt 2 na obou stranách (lineární interpolace mezi body frekvence).
- Mez (číslo nebo tabulka interpolovaná log-log): rezerva 20 log10(mez / odezva) dB; součinitel zářezu
  min(1, mez / odezva), zářezový vstup = vstup x součinitel (odezva je lineární ve vstupu, takže odezva po zářezu je
  min(odezva, mez)); pásma zářezů s hloubkou a úrovní vstupu po zářezu.

### Proč tato volba
- Průběhy sond už obsahují komplexní odezvu na každé frekvenci, vyhodnocení tedy nepotřebuje nový výpočet.
- Primární notching podle meze odezvy je obvyklá praxe sinusových zkoušek (ECSS-E-HB-32-26): profil vstupu po zářezu
  lze porovnat s profilem zkušebny i komerčního řešiče.
- Velikost výslednice je horní mez každého směru; složka dává hodnotu v ose zkoušky.

### Vnitřní postup
- `feab/post/sine.py` (numerika, také interpolace tabulek log-log `loglog` budicích funkcí), příkaz relace
  `sine_assessment` v `feab/app/evaluate.py` (jen čtení).
- Jeden zatěžovací stav analýzy (výchozí první); bez `input_g` (buzení silou) je H samotná odezva.
- Maximum na konci frekvenčního rozsahu se označí (`at_range_end`): rezonance není rozlišená.

### Kontroly
- Výsledek, který není harmonický se sondami, neznámá sonda, veličina, složka nebo stav: `CommandError`; záporná mez:
  `CommandError`.

### Ověření
- `tests/test_sine.py::test_resonance_search_on_the_single_dof_transmissibility`: maximum přenosu soustavy s jedním
  stupněm volnosti na frekvenci z uzavřeného tvaru (1e-3), zesílení 1 / (2 zeta) (2e-3), Q = 1 / (2 zeta) (2 %).
- `test_notching_keeps_the_response_at_the_limit`: odezva po zářezu <= mez, hloubka = 20 log10(mez / maximum), vstup
  mimo pásmo beze změny.
- `test_command_on_the_cantilever`: harmonické buzení 0,5 g konzoly z `test_response`: první ohybová rezonance (2e-3),
  Q = 1 / (2 zeta) (5 %), mez 1/4 maxima dá rezervu -12,04 dB, pásmo kolem rezonance se součinitelem 0,25 a vstupem
  0,125 g v maximu; tabulka meze napětí bez zářezu.

### Zdroje
1. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013 (sinusová zkouška, notching). (neověřeno)
2. NASA-HDBK-7004C: Force limited vibration testing. NASA, 2012. (neověřeno)
3. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998 (šířka pásma polovičního výkonu).


## steel_check

### Účel
Posouzení prutů ocelového rámu ve tvaru EN 1993-1-1 z vyřešené analýzy `frame_static`: třída průřezu, únosnost
průřezu, vzpěr a klopení a jejich interakce, pro každý prut a zatěžovací stav.

### Metoda
- Pro každý prut a stav: N_Ed = největší tlak a největší tah po délce prutu, M_y,Ed a M_z,Ed = největší |M|, V_y,Ed a V_z,Ed =
  největší |V| každého směru; psi = poměr koncových momentů (menší ku většímu se znaménkem; žádný, když největší moment leží v poli).
- Třída (tabulka 5.2, eps = sqrt(235 / fy)): průřezy I (přečnívající pásnice 9 / 10 / 14 eps, stojina 72 / 83 / 124 eps
  v ohybu, 33 / 38 / 42 eps v tlaku), stěny RHS c = b - 3 t, CHS d / t <= 50 / 70 / 90 eps^2; ostatní tvary třída 3
  předpokládána; třída 4: účinný průřez I a RHS (EN 1993-1-5 4.4; I v ohybu k slabší ose: přečnívající část s největším
  tlakem na volném okraji, k = 0,57 - 0,21 psi + 0,07 psi^2), ostatní tvary označeny.
- Únosnosti: N_Rk = A fy, M_Rk = W_pl fy (třída 1, 2) nebo W_el fy (třída 3), V_pl,Rd = A_v fy / (sqrt 3 gamma_M0);
  posouzení průřezu N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1 (6.2.1(7)) pro tlak i pro tah (N_Rd = A fy / gamma_M0),
  V / V_pl,Rd <= 1 se smykovou plochou každého směru; nad V_pl,Rd / 2 momentová únosnost x (1 - (2 V / V_pl,Rd - 1)^2)
  (6.2.8, pro celý průřez: na bezpečné straně).
- Vzpěr (6.3.1): chi křivky podle tabulky 6.2, L_cr = k L (k pro každý prut, výchozí 1).
- Klopení průřezů I (6.3.2.2): M_cr = C1 pi^2 E I_z / (k L)^2 sqrt(I_w / I_z + (k L)^2 G I_t / (pi^2 E I_z)),
  C1 = 1,88 - 1,40 psi + 0,52 psi^2 <= 2,70 (1,0 s největším momentem v poli), křivka podle tabulky 6.4; uzavřené a plné
  průřezy a podepřené pruty chi_LT = 1.
- Interakce (6.3.3, příloha B): rovnice 6.61 a 6.62 s C_m = 0,6 + 0,4 psi >= 0,4 (1,0 s největším momentem v poli), k podle
  tabulky B.1 (nejsou náchylné ke zkroucení) nebo B.2.

### Proč tato volba
- Výsledky rámu obsahují síly v prutech, průřezy mají Wpl, Wel, Iw, It a rozměry: posouzení plyne bez dalšího modelu,
  stejně jako dimenzování prutů v programech pro rámy.
- Posouzení průřezu 6.2.1(7) je konzervativní lineární součet (plastická interakce 6.2.9 by pro třídu 1, 2 dala více).
- C1 podle koncových momentů a C_m = 1 pro momenty v poli jsou obvyklá zjednodušení na bezpečné straně.

### Vnitřní postup
- `feab/post/steel_check.py` (numerika, `chi_buckling` kalkulačky vzpěru), příkaz relace `steel_check` v
  `feab/app/evaluate.py` (jen čtení): fy = Re materiálu průřezu, G = E / (2 (1 + nu)), gamma_M0 = gamma_M1 = 1,0 (lze
  změnit); `buckling` {prut: {ky, kz, k_LT}}, `restrained` pruty bez klopení; zakřivené pruty se neposuzují.
- Nezahrnuto: třída 4 jiných tvarů než I a RHS, oslabený průřez u děr v tahu, snížení fy tlustých částí (t > 40 mm), kroucení, místní zavedení zatížení, klopení
  jednoose symetrických průřezů (z_j), boulení stojin ve smyku.

### Kontroly
- Materiál bez Re: `CommandError`; výsledek, který není rámový: `CommandError`.

### Ověření
- `tests/test_steel_check.py::test_pinned_column_buckles_about_the_weak_axis`: IPE 200, L = 3 m, 100 kN: třída 1, křivky
  a / b, chi_z shodné s kalkulačkou vzpěru (1e-9), 6.62 = N / N_b,Rd (1e-6).
- `test_uniform_moment_beam_lateral_torsional_buckling`: IPE 200, L = 4 m, koncové momenty 20 kNm: psi = 1, M_cr ručně
  (1e-6), chi_LT křivky a (1e-9); podepřený nosník má chi_LT = 1 a menší 6.61.
- `test_section_classes_and_curves`: IPE 200 třída 1, štíhlý svařovaný I třída 4 (stojina), CHS 100 x 1,6 třída 2 v S235
  a třída 4 v S355, prut třídy 4 nevyhoví.
- `test_tension_and_the_shear_of_the_weak_direction_count`: tah 0,8 s ohybem 0,5 dá 1,3; V_z proti A_v,z, V_y proti A_v,y; při
  V = 0,75 V_pl,Rd klesne momentová únosnost na 3/4. `test_slender_flange_in_weak_axis_bending`: k ručně.

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Obecná pravidla a pravidla pro pozemní stavby (tabulky
   5.2, 6.1, 6.2, 6.4, 6.3.1, 6.3.2.2, 6.3.3, příloha B). (neověřeno proti textu: součinitele přílohy B z literatury)
2. ECCS: Rules for Member Stability in EN 1993-1-1, Background documentation and design guidelines. ECCS No. 119, 2006.
   (neověřeno)
3. Přibližný vztah C1 = 1,88 - 1,40 psi + 0,52 psi^2: např. SN003 (Access Steel), NCCI: Elastic critical moment for LTB.
   (neověřeno)
