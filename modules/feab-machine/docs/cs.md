# Kalkulátory strojních součástí (feab-machine)

Volitelný modul FEABu: třináct analytických kalkulátorů strojních součástí. Jedno heslo pro každý druh kalkulátoru; podobu
výsledku, vlastní kontroly a kalkulátory samotného FEABu (průřezy, nosníky, sloupy, desky, šrouby, svary, frekvence, tlumení)
popisují [analytické kalkulátory](../../../docs/methods/cs/analytic_members.md).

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
`modules/feab-machine/tests/test_analytic_vessels.py`:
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
`modules/feab-machine/tests/test_analytic_springs.py`:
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
`modules/feab-machine/tests/test_analytic_bonded.py`:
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
`feab_machine/elements.py`, `SnapFitCalc`; řádek dovoleného přetvoření při zadaném `eps_allow`.

### Kontroly
Kontrola (stálý průřez): P = 3 E I y / L^3 a eps = P L h / (2 E I) z teorie nosníku na 1e-12.

### Ověření
`modules/feab-machine/tests/test_analytic_machine.py::test_snap_fit_bayer`: přetvoření, síla a síla zacvaknutí ručně; zúžený háček má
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
`feab_machine/elements.py`, `FrictionCalc` (`case`).

### Kontroly
Kontroly: F_nahoru = G sin(a + rho) / cos rho; účinnost = F stoupání / (2 pi T_zdvih); ln(T1 / T2) = mu' theta.
Chybějící pole případu: chyba.

### Ověření
`modules/feab-machine/tests/test_analytic_machine.py::test_friction_cases`: tři případy ručně (pohybový šroub M10, plochý a klínový řemen).

### Zdroje
1. J. E. Shigley, C. R. Mischke: Mechanical Engineering Design. McGraw-Hill (pohybové šrouby, řemeny).
2. H. Wittel et al.: Roloff/Matek Maschinenelemente. Springer Vieweg (třecí úhel závitu rho').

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
- Kód: `feab_machine/mech_joints.py`, `KeySplineCalc`. Tabulka `KEYS` obsahuje DIN 6885-1.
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
`modules/feab-machine/tests/test_analytic_mech_joints.py`. Hodnoty jsou přepočteny ručně vzorci pramenů a porovnány
s tištěnými příklady [7] a [8].
- Řádky DIN 6885-1 pro d = 30; 30,01 a 45; d = 600 se odmítne.
- d = 45, l = 56 tvar A, T = 500 N m:
  - l_tr = 42;
  - p_shaft = F_t / (5,5 x 42), p_hub = F_t / (3,5 x 42), tau = F_t / (14 x 42);
  - dovolené hodnoty 295, 250 a 295 / sqrt 3 MPa;
  - potřebná délka.
- Dvě pera tvaru B s K_A = 1,5.
- ISO 14 8 x 36 x 40 s g = 0,3 a DIN 5480 W 45 x 2 x 21 ručně (d_m = 42, h' = 1,64).
- Odmítnutí: chybí d nebo modul, l_tr <= 0, t1 >= h, tři pera.

`modules/feab-machine/tests/test_analytic_verification.py`:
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
- Kód: `feab_machine/mech_joints.py`, `PinCalc`.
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
`modules/feab-machine/tests/test_analytic_mech_joints.py`. Hodnoty jsou přepočteny ručně vzorci [1].
- Vidlice d = 20, F = 20 kN, t_S = 25, t_G = 12:
  - M = 122,5 N m, sigma_b, tau, p_S = 40 MPa, p_G;
  - odhadnutá dovolená napětí 120, 180 a 210 MPa při Rm = 600;
  - momenty pro čep s přesahem ve vidlici a v oku.
- Jednostřižný spoj: otlačení a střih.
- Příčný kolík d = 8 hřídelem D = 32 v náboji D_N = 50: tau, p_W, p_N a p_D z Rm_part.
- Podélný kolík: tau, p = 2 tau a dovolené napětí pro míjivé zatížení.
- Odmítnutí: chybějící tloušťky, D_N <= D, ani Rm, ani všechna tři dovolená napětí.

`modules/feab-machine/tests/test_analytic_verification.py`, příklady 9.1 až 9.4 z [1]:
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
- Kód: `feab_machine/mech_joints.py`, `RivetCalc`. Pro otlačení a interakci využívá `bolt_en1993`.
- n musí být dělitelné počtem řad.
- Řádky vzdáleností se započítávají jen podle EN 1993-1-8; u dovolených napětí jsou informativní.
- Dovolená napětí odmítnou plné nýty v tahu.
- Ohyb plechů z excentricity přeplátovaného spoje není zahrnut.

### Kontroly
Vlastní kontrola:
- n m F_v,Ed = F (1e-12).
- Při F = F_Rd je největší využití přesně 1 (1e-12).

### Ověření
`modules/feab-machine/tests/test_analytic_mech_joints.py`. Hodnoty jsou přepočteny ručně podle článků [1].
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

`modules/feab-machine/tests/test_analytic_verification.py`: příklad 7.1 z [3], dva hliníkové nýty d = 8,4 mm, R_m,nýt = 300, plechy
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
`feab_machine/flange.py`, `FlangeCalc`; `k_factors(K)`, `fvf_integral(g1/g0, h/h0)`, `fv_loose(g1/g0, h/h0)`.

Jen vnitřní přetlak (bez vnějšího momentu a osové síly), rovná nebo vyvýšená těsnicí plocha; možnost B1 = B + g1 pro
B < 20 g1 se nepoužívá (na bezpečné straně); mez S_H min(1,5 S_f, 2,5 S_n) se bere jako 1,5 S_f. Volná příruba s krkem používá ramena volných přírub
kromě přeplátovaných (h_T = (h_D + h_G)/2); přeplátovaná příruba (lap joint: h_T = h_G, průměr dosedu lemu v h_G) a smyk
v lemu (<= 0,8 S_n) nejsou zahrnuty. Vydání 2025 přesouvá přílohu 2 do VIII-2 4.16 s aproximacemi F_L, V_L (v rozmezí
-1,8 až +3,8 % od uzavřených vztahů) a vlastními součiniteli navařovacích přírub [6]; zde jsou použity uzavřené vztahy
vydání do roku 2023.

### Kontroly
Kontrola: H_D + H_T + H_G = W_m1; A_m S_b >= W_m1 a A_m S_a >= W_m2; napětí zpět na moment.

### Ověření
`modules/feab-machine/tests/test_analytic_flange.py`: T, U, Y, Z proti tabulce 2-7.1 (K = 1,5 a 2,0); F, V, f přímého krku (g1/g0 = 1) proti
hodnotám grafů F = 0,908920, V = 0,550103, f = 1 a trendům grafů; přivařovací příruba přepočtená ručně (šířka těsnění,
síly, plochy, momenty, S_H, S_R, S_T, J); volná prstencová příruba s vlastním těsněním; odmítnutí nesouhlasné
geometrie, chybějícího krku, neznámého šroubu a vlastního těsnění bez m, y.

`modules/feab-machine/tests/test_analytic_verification.py`:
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
`modules/feab-machine/tests/test_analytic_flange.py` dále: F_L, V_L dlouhého přímého krku (h/h0 = 3) se blíží F, V a u krátkého krku rostou;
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
`feab_machine/hardness.py`, `HardnessCalc`; tabulka jako data `TABLE`.

Nelegované a nízkolegované oceli; ne pro materiál tvářený za studena, austenitický nebo cementovaný. Převody jsou
přibližné (ISO 18265: jen orientační; pevnost v tahu je nejméně spolehlivá).

### Kontroly
Kontrola: převod tam a zpět hodnota -> HV -> hodnota.

### Ověření
`modules/feab-machine/tests/test_analytic_hardness.py`: řádky tabulky A.1 (HV 200, 300, 400, 600) oběma směry z každé stupnice;
interpolovaná hodnota HRC; varování mimo rozsah nad 650 HV; odmítnutí hodnot mimo tabulku.
`modules/feab-machine/tests/test_analytic_verification.py`: celá tabulka proti publikované kopii tabulky A.1 [4] (97 řádků: Rm, HV, HBW, HRB, HRC); tím se našla a opravila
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
  střední hodnota a amplituda zvlášť. U příčného otvoru oslabený průřez [9]: A - d_0 (d - d_i), W_b i W_t menší o
  d_0 (d^3 - d_i^3) / (6 d), u plné hřídele tedy W_b = pi d^3 / 32 - d_0 d^2 / 6.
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
  - Příčný otvor (r = d_0 / 2, u = d_0 / d do 0,3) [9]: alfa = 3 - u v tahu, 3 + 1,4 u - 2,8 sqrt(u) v ohybu,
    2,023 - 1,125 sqrt(u) v krutu, vše pro napětí oslabeného průřezu; G' = 2,3 / r a 1,15 / r.
  - Vrub se zadaným alfa: G' = 2,3 / r a 1,15 / r.
- Drážka pro pero a nalisování: zkušební hodnoty při d_BK = 40 mm [2]: pero beta_sigma = 3 (sigma_B(d) / 1000 MPa)^0,38,
  beta_tau = 0,56 beta_sigma + 0,1; nalisování beta_sigma = 2,7 (sigma_B(d) / 1000 MPa)^0,43, beta_tau = 0,65 beta_sigma;
  přepočet na d: beta(d) = beta(d_BK) K3(d_BK) / K3(d), K3(d) = 1 - 0,2 lg beta(d_BK) lg(d / 7,5 mm) / lg 20.
- Celkový součinitel vlivu K = (beta / K2(d) + 1 / K_F - 1) / K_V; K2(d) = 1 - 0,2 lg(d / 7,5 mm) / lg 20 (7,5 až 150 mm;
  tah K2 = 1); K_F,sigma = 1 - 0,22 lg(R_z / um) (lg(sigma_B(d) / 20 MPa) - 1), K_F,tau = 0,575 K_F,sigma + 0,425.
- Součást: sigma_WK = sigma_W(d) / K, psi_K = sigma_WK / (2 sigma_B(d) - sigma_WK), mez kluzu součásti
  sigma_FK = K1 K2F gamma_F R_e (krut / sqrt 3). K2F (tabulky 3 a 4 DIN 743-1): plný hřídel 1,2 v ohybu
  i krutu, s povrchově zpevněnou vrstvou (K_V > 1) 1,1; dutý hřídel 1,1 v ohybu, se zpevněnou vrstvou 1,0, v krutu 1,0;
  tah 1,0; gamma_F = 1; 1,05; 1,1; 1,15 pro alfa <= 1,5; 2; 3; > 3 (tah a ohyb,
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
- `feab_machine/shaft_din743.py`, `ShaftCalc`; složky jsou pole numpy (zd, b, t).
- `alpha_sigma`, `alpha_zd`, `alpha_tau` nahradí hodnoty ze vzorců osazení, drážky nebo otvoru (hodnota z grafu nebo z MKP);
  geometrie pak dává jen G'.
- Střední napětí za přímkou kluzu součásti (sigma_ADK <= 0) kalkulačka odmítne.
- Řádky: `fatigue` S_min <= S_D, `yield` S_min <= S_F (využití S_min / S).
- Varování: odhadnuté meze únavy, K_V převzaté jak je zadané, zkušební hodnoty pera a nalisování, D / d > 2 nebo
  r / d < 0,02 a d_0 / d > 0,3 (rozsah vzorců alfa).
- Nezahrnuto: časovaná pevnost, skládání vrubů (osazení se zápichem), vlastní křivky K1 cementačních a nitridačních
  ocelí (zadejte pevnosti dílu a `material = none`), d_eff dutých polotovarů (zadejte `d_eff`).

### Kontroly
Kontrola: každá dovolená amplituda leží na hranici Haighova diagramu součásti:
min(sigma_WK - psi sigma_m, sigma_FK - sigma_m) - sigma_ADK = 0 při mezním středním napětí zatěžovacího případu (1e-9).

### Ověření
`modules/feab-machine/tests/test_analytic_shaft.py`:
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
- Příčný otvor: oslabený průřez ručně (plná i dutá hřídel), ohybový modul proti číselné integraci průřezu, alfa na konci
  grafu v [9] (u = 0,3: 2,70 / 1,89 / 1,41).
- beta(d_BK) drážky pro pero a přepočet K3; hladká hřídel K = 1 / K2; K2F plné, duté a povrchově zpevněné
  hřídele (tabulky 3 a 4 v [1]: ohyb 1,2 / 1,1 / 1,1, krut 1,2 / 1,0 / 1,1, dutá zpevněná 1,0), gamma_F = 1 při zpevnění.
- Odmítnutí: chybí D, d_i >= d, R_e >= R_m, otvor bez d_0 nebo příliš velký, beta bez hodnot, zatěžovací případ 3, střední napětí nad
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
9. S. Voigt: Übung Maschinenelemente, Achsen und Wellen: Tragfähigkeitsnachweis nach DIN 743, Hochschule Anhalt, list 24
   (hs-anhalt.de, čteno 22. 12. 2026): vzorce alfa a graf příčného otvoru, jmenovité napětí v ohybu z oslabeného
   průřezu. Oslabené průřezy pro tah a krut jsou odvozeny stejně (v podkladu nejsou vytištěny).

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
- `feab_machine/critical_speed.py`, `CriticalSpeedCalc`, `beam_model`.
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
`modules/feab-machine/tests/test_analytic_critical_speed.py`:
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
`modules/feab-machine/tests/test_analytic_verification.py`:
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
- `feab_machine/bearing_iso281.py`, `RollingBearingCalc`, `a_iso`, `nu1`.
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
`modules/feab-machine/tests/test_analytic_rolling_bearing.py`:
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
`modules/feab-machine/tests/test_analytic_verification.py`:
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
