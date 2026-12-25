# Kalkulátory strojních součástí (feab-machine)

Volitelný modul FEABu: třináct analytických kalkulátorů strojních součástí, jedno heslo pro každý.

| Kalkulátor | Výsledek | Norma nebo metoda | Kód |
|---|---|---|---|
| [press_fit](#press_fit) | únosnost, napětí a montáž nalisovaného spoje | Lamé, styl DIN 7190-1 | `vessels.py` |
| [helical_spring](#helical_spring) | tuhost, napětí a vzpěr šroubovité nebo talířové pružiny | EN 13906, Almen-László | `springs.py` |
| [bonded_lap](#bonded_lap) | špička smyku a odhad odlupování lepeného přeplátovaného spoje | Volkersen, Goland-Reissner | `bonded.py` |
| [snap_fit](#snap_fit) | přetvoření a síly západkového háčku | příručka Bayer | `elements.py` |
| [friction](#friction) | síly a samosvornost: nakloněná rovina, šroub, řemen | Coulomb, Euler-Eytelwein | `elements.py` |
| [key_spline](#key_spline) | tlak a potřebná délka pera nebo drážkování | DIN 6892, DIN 5480, ISO 14 | `mech_joints.py` |
| [pin](#pin) | napětí čepu nebo kolíku | Roloff/Matek | `mech_joints.py` |
| [rivet](#rivet) | únosnost nýtového spoje | EN 1993-1-8, dovolená napětí | `mech_joints.py` |
| [flange](#flange) | šrouby, napětí a tuhost příruby s těsněním | ASME VIII-1, příloha 2 | `flange.py` |
| [hardness](#hardness) | převod mezi stupnicemi tvrdosti a Rm | ISO 18265 | `hardness.py` |
| [shaft](#shaft) | bezpečnost průřezu hřídele proti únavě a kluzu | DIN 743 | `shaft_din743.py` |
| [critical_speed](#critical_speed) | ohybové kritické otáčky hřídele | nosníkový model, Dunkerley, Rayleigh | `critical_speed.py` |
| [rolling_bearing](#rolling_bearing) | trvanlivost a statická bezpečnost | ISO 281, ISO 76 | `bearing_iso281.py` |

Společné pro všechna hesla:
- Podobu výsledku, vlastní kontroly a ostatní kalkulátory (průřezy, nosníky, sloupy, desky, šrouby, svary, frekvence, tlumení)
  popisují [analytické kalkulátory](../../../docs/methods/cs/analytic_members.md).
- Jednotky: mm, N, MPa, t, s; momenty v N mm, otáčky v 1/min. Jiné jednotky jsou uvedené.
- Kód: `modules/feab-machine/feab_machine/`. Testy: `modules/feab-machine/tests/`.
- „Ručně“: test přepočte hodnotu vzorcem pramene. Číslo jako (1e-12) je tolerance.

## press_fit

### Účel
Válcový nalisovaný spoj ve stylu DIN 7190-1 [1]: plná nebo dutá hřídel v náboji stejné délky. Výsledky:
- tlak ve spáře s vlivem teploty a otáček;
- přenositelná osová síla a krouticí moment, síla nalisování;
- napětí v hřídeli a v náboji;
- teplota nasazení za tepla;
- otáčky uvolnění, při kterých rotace spoj uvolní.

### Metoda
Tlak ve spáře z Lamého řešení, rovinná napjatost, otevřené konce [1, 2] (a = náboj, i = hřídel):

```
p = U_eff / (D_F [((1 + Q_a^2) / (1 - Q_a^2) + nu_a) / E_a + ((1 + Q_i^2) / (1 - Q_i^2) - nu_i) / E_i])
Q_a = D_F / D_a      Q_i = D_i / D_F
U_eff = U - 0.8 (Rz_shaft + Rz_hub) + D_F (alpha_i dT_i - alpha_a dT_a) - 2 du_rot
```

- U: průměrový přesah. 0.8 (Rz_shaft + Rz_hub): vyhlazení drsnosti [1]. `Rz_shaft` a `Rz_hub` zadejte v mm.
- dT: provozní teplota minus `T_ref` (výchozí 20 °C), pro každou část.
- du_rot: volné radiální zvětšení díry rotujícího náboje minus zvětšení povrchu hřídele (Lamého řešení s objemovou silou
  rho omega^2 r).

| Výsledek | Vzorec |
|---|---|
| Přenositelná síla a moment | F = mu p_min pi D_F L, T = F D_F / 2 (`mu` 0.15) |
| Řádek `slip` (prokluz) | sqrt(F_ax^2 + (2 T / D_F)^2) <= F |
| Síla nalisování | mu_press p pi D_F L, p = montážní tlak při U_max (`mu_press`: výchozí mu) |
| Náboj v díře | sigma_t = p (1 + Q_a^2) / (1 - Q_a^2), sigma_r = -p |
| Dutá hřídel v díře | sigma_t = -2 p / (1 - Q_i^2) |
| Plná hřídel | sigma_r = sigma_t = -p |
| Teplota nasazení náboje | T = T_ref + (U_max + s) / (alpha_a D_F), s = montážní vůle (výchozí 0.001 D_F) [1] |
| Otáčky uvolnění | otáčky, při kterých 2 du_rot = U_eff pro U_min v provozu bez členu rotace |

### Proč tato volba
Lamé s rovinnou napjatostí je základem DIN 7190-1 i učebnic. Nepotřebuje model MKP a pokryje rozsah tolerancí najednou.

### Vnitřní postup
- Čtyři stavy: montáž (T_ref, bez otáček) a provoz, každý s U_min a U_max.
- p_min, nejmenší tlak stavů s U_min, dává odolnost proti prokluzu. Největší tlak dává řádky napětí.
- `Re` hřídele nebo náboje přidá řádek von Mises.
- Varování: volný spoj v provozu; L / D_F > 1.5 (tlak není rovnoměrný); rotace (její napětí se nepřičítají).
- Odmítnuto: průměry mimo 0 <= D_i < D_F < D_a, U_min > U_max.
- Nezahrnuto: špičky tlaku na koncích náboje.

### Kontroly
Vlastní kontrola:
- Lamého radiální posuvy náboje a hřídele uzavřou mezeru U_eff / 2 (1e-10), nezávisle na vzorci pro tlak.
- Stejné materiály, plná hřídel: p = E U_eff (1 - Q_a^2) / (2 D_F) (1e-12).
- Stejné alpha a stejná teplota: žádná tepelná změna.

### Ověření
`test_analytic_vessels.py`, síla nalisování `test_analytic_machine.py`:

| Případ | Referenční hodnota | Mez |
|---|---|---|
| Ocelová hřídel i náboj, D_F 50, D_a 100, U 0.05 mm | p 78.75 MPa; sigma_t v díře náboje 131.25 MPa; moment ručně | 1e-12 |
| Hliníkový náboj na ocelové hřídeli, obojí při 80 °C | dU = D_F (alpha_s - alpha_h) dT = -0.033 mm | 1e-12 |
| Vyhlazení 0.8 (4 + 6) um, teplota nasazení, díra duté hřídele, síla nalisování | ručně | 1e-12 |
| Spoj při vlastních otáčkách uvolnění | provozní tlak 0 | 1e-9 |
| Lamého válec, r 50 / 100 mm, 100 MPa, proti statice FEABu, tet10 | u_r; sigma_theta | 2e-3; 2e-2 |

### Zdroje
1. DIN 7190-1:2017 Pressverbände - Teil 1: Berechnungsgrundlagen und Gestaltungsregeln für zylindrische Pressverbände
   (nalisované spoje, výpočet a zásady návrhu). (neověřeno: název, součinitel vyhlazení 0.8 a montážní vůle 0.001 D_F)
2. S. Timoshenko, J. N. Goodier: Theory of Elasticity, 3. vydání. McGraw-Hill, New York, 1970. Tlustostěnný válec.
   (kapitola nepřečtena; Lamého vzorce potvrzuje [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968 (kontrola 29. 11. 2026):
   - s. 459, příklad 12: stejné materiály, plný čep, p = E delta / (2 a) (1 - a^2 / b^2), vzorec vlastní kontroly FEABu;
   - s. 569: F = pi d f l p, M_k = 0.5 pi d^2 l p f;
   - s. 570, vzorec tlaku FEABu: přesah plného a dutého čepu s C_1 = (1 + Q_a^2) / (1 - Q_a^2) a
     C_2 = (1 + Q_i^2) / (1 - Q_i^2);
   - s. 573, teplota nasazení FEABu: t_n = t_o + (Delta d_max + v) / (alpha_n d).

   Pro dva vstupy kniha používá jiné hodnoty:
   - ztráta přesahu drsností 1.2 (k_1 R_a1 + k_2 R_a2) se střední aritmetickou drsností R_a (FEAB: 0.8 (R_z,hřídel + R_z,náboj));
   - montážní vůle v >= (0.006 až 0.012) sqrt(d) s d a v v cm (FEAB výchozí 0.001 D_F). Pro D_F = 50 mm kniha dává 0.13 až
     0.27 mm, FEAB 0.05 mm. Pro postup knihy zadejte `joining_clearance`.

## helical_spring

### Účel
Válcové šroubovité pružiny z kruhového drátu a talířové pružiny:

| `type` | Výsledky |
|---|---|
| `compression` (tlačná) | tuhost, napětí s korekčním součinitelem, délka na doraz, vzpěr, hmotnost, vlastní frekvence |
| `extension` (tažná) | totéž bez délky na doraz a vzpěru, s předpětím |
| `torsion` (zkrutná) | úhlová tuhost, ohybové napětí |
| `disc` (talířová) | síla, tuhost, síla v rovinné poloze, napětí v bodech OM a I-IV |

### Metoda
Tlačná a tažná pružina, w = D / d [1, 2]:

```
R = G d^4 / (8 D^3 n)           F = F0 + R s            F0 = předpětí (tažná pružina)
tau = 8 F D / (pi d^3)          tau_k = k tau           k = (w + 0.5) / (w - 0.75)  (Bergsträsser)
L_c = n_t d                     výchozí n_t = n + 2
f_e = d / (2 pi n D^2) sqrt(G / (2 rho)) = (1/2) sqrt(R / m)        oba konce vetknuté
```

Wahlův součinitel (4w - 1) / (4w - 4) + 0.615 / w se uvádí pro porovnání.

Vzpěrné stlačení tlačné pružiny [1]; záporný výraz pod odmocninou znamená, že vzpěr nenastane:

```
s_K = L0 0.5 / (1 - G/E) [1 - sqrt(1 - (1 - G/E) / (0.5 + G/E) (pi D / (nu L0))^2)]
```

Součinitel uložení nu (`seating`) je 0.5 pro oba konce vetknuté (výchozí), 0.7, 1 pro oba konce vedené a volně otočné,
nebo 2 pro jeden konec volný.

Zkrutná pružina [3], R_M na radián:

```
R_M = E d^4 / (64 D n)      sigma = 32 M / (pi d^3)      sigma_q = q sigma      q = (w + 0.07) / (w - 0.75)
```

Talířová pružina, Almen-László [4, 5, 6], delta = De / Di:

```
K1 = (1/pi) ((delta - 1) / delta)^2 / ((delta + 1) / (delta - 1) - 2 / ln delta)
K2 = (6/pi) ((delta - 1) / ln delta - 1) / ln delta
K3 = (3/pi) (delta - 1) / ln delta
F = 4 E / (1 - mu^2) t^4 / (K1 De^2) (s/t) [(h0/t - s/t)(h0/t - s/(2t)) + 1]
```

Napětí v bodech OM a I-IV (záporné = tlak) plynou z normových vzorců s K1, K2, K3.

### Proč tato volba
Uzavřené vzorce norem potřebují jen rozměry a pružné konstanty. Dávají stejná čísla jako tabulky výrobců.

### Vnitřní postup
- Vstup: stlačení `s` nebo síla `F` (obojí najednou se odmítne); u zkrutné pružiny moment `M`.
- Výchozí materiál: pružinová ocel G = 81.5 GPa, E = 206 GPa, rho = 7.85e-9 t/mm^3; talířové pružiny mu = 0.3.
- Tlačná pružina s `L0` dává také s_K, stav vzpěru a hodnoty na doraz: stlačení s_c, sílu, nekorigované napětí tau_c (statická
  kontrola EN 13906-1) a tau_kc = k tau_c.
- Jedna síla talířové pružiny může mít více stlačení. FEAB vzorkuje F(s) na 0..h0 (400 intervalů) a první průsečík od s = 0
  najde půlením intervalu. Ostatní jsou v `s_other_roots` a ve varování.

| Pružina | Varování |
|---|---|
| Šroubovitá | index w mimo 4-20 |
| Tlačná | s nad s_K; s za dorazem (síla a napětí neplatí) |
| Talířová | s > 0.75 h0; s > h0 (síla a napětí neplatí); h0/t > sqrt(2) (klesající charakteristika); De/Di mimo 1.5-3.5 |

- Odmítnuto: síla talíře nad největší vzorkovanou silou, h0 <= 0, t <= 0, De <= Di.
- Nezahrnuto: meze materiálu (dovolená napětí, únavové diagramy), oka tažných pružin, ramena zkrutných pružin, tření v sadách
  talířů, dosedací plošky (K4 = 1).

### Kontroly
Vlastní kontrola:
- Tlačná a tažná pružina (1e-12):
  - tuhost z energie krutu drátu, 4 G Ip / (pi D^3 n);
  - napětí ze stlačení, G d s / (pi n D^2) = 8 F D / (pi d^3) (tažná: F - F0);
  - vlastní frekvence f_e = (1/2) sqrt(R / m).
- Zkrutná pružina: tuhost z energie ohybu, E I / (pi D n) (1e-12).
- Talíř: F(h0) = 4 E t^3 h0 / ((1 - mu^2) K1 De^2) (1e-12); analytická tuhost proti centrální diferenci (1e-6).

### Ověření
`test_analytic_springs.py`. Talířové pružiny De 40 / Di 20.4 mm, E = 210 GPa, proti tabulce ČSN 02 6060 v [5, s. 637],
vše do 0.05 %:

| t [mm] | h0 [mm] | F(h0) [N] | F(0.75 h0) [N] | sigma_III [MPa] |
|---|---|---|---|---|
| 2.0 | 1.1 | 7399 | 5812 | 1678 |
| 2.2 | 0.9 | 8058 | 6201 | 1420 |
| 1.0 | 1.4 | 1177 | 1153 | 1454 |

Další případy:
- Tlačná pružina d = 4, D = 32, n = 8, G = 78.5 GPa: R ručně. f_e 173.77 Hz proti 173.83 Hz ze zkráceného vzorce pro ocel
  3.56e5 d / (n D^2) z [1] (0.03 %).
- Mez vzpěru L0 / D = 5.16 (ocel, oba konce vetknuté): o 1 % níže stabilní, o 1 % výše s_K > 0.
- Talířová pružina s h0/t = 2: obě stlačení pro jednu sílu.
- Zkrutná a tažná pružina ručně.

### Zdroje
1. EN 13906-1:2013 Cylindrical helical springs made from round wire and bar - Calculation and design - Part 1: Compression
   springs. CEN, Brusel, 2013. (norma nepřečtena; její rovnice (4) až (9), (12), (15) a (20) potvrzuje výběr v [5],
   s. 623-624: R = G d^4 / (8 D^3 n), tau = 8 D F / (pi d^3) = G d s / (pi n D^2), tau_k = k tau, n_t = n + 2,
   L_c <= n_t d, f_e = 3560 d / (n D^2) sqrt(G / rho). Zde je G v N/mm^2 a rho v kg/dm^3: vzorec FEABu v jiných
   jednotkách.)
2. EN 13906-2:2013 Part 2: Extension springs. CEN, 2013. (neověřeno)
3. EN 13906-3:2014 Part 3: Torsion springs. CEN, 2014. (neověřeno)
4. EN 16983:2016 Disc springs - Calculation. CEN, 2016 (vzorce Almen-László, shodné s DIN 2092). (norma nepřečtena;
   výsledky FEABu souhlasí s tabulkou v [5], s. 637)
5. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8. Strany 620-639
   (šroubovité pružiny podle ČSN EN 13906-1, -2; talířové pružiny podle ČSN 02 6060, tabulka na s. 637).
6. J. O. Almen, A. László: The uniform-section disk spring. Transactions of the ASME 58 (1936), 305-314.
7. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968 (kontrola 29. 11. 2026).
   - s. 979-980: y = 8 D^3 n F / (d^4 G) a tau = 8 phi D F / (pi d^3) s Wahlovým součinitelem
     phi = (D/d - 0.25) / (D/d - 1) + 0.615 / (D/d). FEAB používá Bergsträsserův součinitel podle EN 13906-1.
   - s. 190, rovnice (137): k = d^4 G / (8 i D^3).

## bonded_lap

### Účel
Smykové napětí v lepidle jednostřižného nebo dvojstřižného přeplátovaného spoje: špička proti střední hodnotě F / (b L).
Jednostřižný spoj dává také ohybový moment na konci přeplátování a odhad odlupovacího napětí.

### Metoda
Volkersenův model smykového zpoždění pro jednu spáru se silou P na šířku [1, 3]. P vstupuje do adherendu 1 v x = 0
a vystupuje z adherendu 2 v x = L:

```
tau'' = lambda^2 tau              lambda^2 = (G_a / t_a) (1 / (E1 t1) + 1 / (E2 t2))
tau'(0) = -(G_a / t_a) P / (E1 t1)      tau'(L) = (G_a / t_a) P / (E2 t2)
stejné adherendy:  tau_max / tau_avg = (lambda L / 2) coth(lambda L / 2)
```

- Dvojstřižný spoj: každá ze dvou spár nese F / 2 mezi vnějším adherendem a polovinou vnitřního adherendu.
- tau(x) = A exp(-lambda x) + B exp(-lambda (L - x)): tento tvar nepřeteče ani pro dlouhé přeplátování (lambda L několik set).

Součinitel momentu k podle Golanda a Reissnera (jednostřižný spoj, stejné adherendy) [2], moment na konci M0:

```
k = cosh(u c) / (cosh(u c) + 2 sqrt(2) sinh(u c))
u = (1/t) sqrt(3 (1 - nu^2) sigma / (2E))      sigma = P / t      c = L / 2      M0 = k P t / 2
```

Odhad odlupovacího napětí, odvození FEABu: adherendy jsou desky na pružném lepidle (modul E_a / t_a) pod opačnými koncovými
momenty M0, s dlouhým přeplátováním:

```
sigma_peel = 2 beta^2 M0      beta^4 = E_a / (2 D t_a)      D = E t^3 / (12 (1 - nu^2))
```

**Odlupovací napětí není ověřené proti Golandovi a Reissnerovi: berte ho řádově** (říká to i varování).

### Proč tato volba
Volkersenův model dává špičku smyku na koncích přeplátování v uzavřeném tvaru. Součinitel podle Golanda a Reissnera dává moment
od excentricity jednostřižného spoje. Jejich úplné řešení odlupování nebylo k dispozici v ověřeném tvaru, proto FEAB počítá
odlupování jen z koncového momentu.

### Vnitřní postup
- `joint`: `single` nebo `double`. Prázdný adherend 2 přebírá hodnoty adherendu 1. Dvojstřižný spoj: `t2` = celá tloušťka
  vnitřního adherendu.
- Prázdné `Ea` = 2 (1 + 0.4) G_a. Průběh tau(x) má `points` míst (výchozí 21).
- Jednostřižný spoj s různými adherendy: k a odlupování používají adherend 1 (varování).
- Nezahrnuto: ohyb adherendů ve smyku, koncová posouvající síla v odlupování, plasticita lepidla, výronek lepidla, teplotní
  nesoulad.

### Kontroly
Vlastní kontrola:
- Integrál tau přes přeplátování se rovná P (uzavřený tvar, 1e-10).
- tau_avg <= tau_max.
- Stejné adherendy: vzorec s coth výše (1e-10).
- Goland-Reissner k >= 1 / (1 + 2 sqrt 2).

### Ověření
`test_analytic_bonded.py`:

| Případ | Referenční hodnota | Mez |
|---|---|---|
| Hliník 1.6 mm, G_a 1000 MPa, t_a 0.2 mm, L 12.5 mm, 5 kN na 25 mm | tau_avg 16 MPa, tau_max 31.34 MPa = 1.959 tau_avg (vzorec s coth) | 1e-12 |
| Tuhé adherendy, E 1e13 MPa | tau_max = F / (b L) | 1e-4 |
| Různé adherendy | špička na konci poddajnějšího adherendu | |
| Dvojstřižný spoj, t_vnitřní = 2 t_vnější | vyvážený: stejné konce | |
| Dlouhé přeplátování, lambda L 756 | tau_max = P lambda / 2 | 1e-12 |
| Goland-Reissner k | 1 pro malé zatížení; 0.261 pro velké zatížení | 1e-6; 1e-9 |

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
Západkový háček (konzola) plastového dílu: přetvoření u kořene při průhybu o podříznutí proti dovolenému přetvoření a síly
průhybu, zacvaknutí a uvolnění.

### Metoda
Rameno obdélníkového průřezu (Bayer) [1], průhyb y = podříznutí:

```
eps = y h / (c L^2)             c = 2/3 (stálý průřez), 1.09 (tloušťka klesá na h/2 na konci)
P = b h^2 E_s eps / (6 L)       E_s = sečný modul při tomto přetvoření
W = P (mu + tan alpha) / (1 - mu tan alpha)
```

Síla uvolnění používá ve stejném vzorci zpětný úhel. Při 90° nebo mu tan alpha >= 1 je háček samosvorný.

Výchozí hodnoty: `taper` stálý průřez, náběhový úhel `alpha` 30°, `alpha_release` 90°, `mu` 0.3.

### Proč tato volba
Jsou to návrhové vzorce výrobců plastů pro rychlé dimenzování před nelineární kontrolou MKP.

### Vnitřní postup
`eps_allow` přidá řádek dovoleného přetvoření. Varování: ostrý roh u kořene zvyšuje přetvoření; použijte zaoblení r >= h / 2.

### Kontroly
Vlastní kontrola (stálý průřez): P = 3 E I y / L^3 a eps = P L h / (2 E I) z teorie nosníku (1e-12).

### Ověření
`test_analytic_machine.py`, ručně (1e-12): přetvoření, síla průhybu, síla zacvaknutí. Zúžený háček má přetvoření menší
v poměru (2/3) / 1.09. Zpětný úhel 90° je samosvorný.

### Zdroje
1. Bayer MaterialScience: Snap-Fit Joints for Plastics - A Design Guide. (neověřeno)

## friction

### Účel
Coulombovo tření tří strojních případů: tíha na nakloněné rovině, pohybový šroub, řemen na kladce.

### Metoda

| `case` | Vzorce | Samosvornost |
|---|---|---|
| `inclined_plane` | F_nahoru = G (sin a + mu cos a), F_dolů = G (mu cos a - sin a), podél roviny | tan a <= mu |
| `screw` [1, 2] | T_zdvih = F d2 / 2 tan(phi + rho'), T_spouštění = F d2 / 2 tan(rho' - phi), účinnost tan phi / tan(phi + rho') | phi <= rho' |
| `belt` (Euler-Eytelwein) [1] | T1 / T2 = exp(mu' theta), F = T1 - T2 | |

- Šroub: phi = atan(stoupání / (pi d2)), rho' = atan(mu / cos(beta / 2)), výchozí `thread_angle` beta 60° (lichoběžníkový závit
  30).
- Řemen: mu' = mu, pro klínový řemen mu / sin(gamma / 2). Výchozí úhel opásání theta 180°. Zadejte `T_tight` nebo `T_slack`.
- Záporné F_dolů nebo T_spouštění: tíha sjede dolů, šroub se sám vytočí zpět.

### Proč tato volba
Jsou to uzavřené vzorce učebnic. Šroub nemá tření pod hlavou; to má kalkulátor šroubu VDI 2230.

### Vnitřní postup
`case` určuje, která pole se použijí. Chybějící pole případu je chyba.

### Kontroly
Vlastní kontrola: F_nahoru = G sin(a + rho) / cos rho, kde rho = atan mu; účinnost = F stoupání / (2 pi T_zdvih);
ln(T1 / T2) = mu' theta.

### Ověření
`test_analytic_machine.py`: tři případy ručně (pohybový šroub M10, plochý a klínový řemen).

### Zdroje
1. J. E. Shigley, C. R. Mischke: Mechanical Engineering Design. McGraw-Hill (pohybové šrouby, řemeny).
2. H. Wittel et al.: Roloff/Matek Maschinenelemente. Springer Vieweg (třecí úhel závitu rho').

## key_spline

### Účel
Spojení hřídele s nábojem, které přenáší krouticí moment tvarem: tlak na bocích na straně hřídele a náboje, napětí pera ve střihu,
dovolené hodnoty a potřebná délka.

| `connection` | Vstup |
|---|---|
| `parallel_key` (těsné pero) | průměr hřídele `d`; b, h, t1, t2 z DIN 6885-1 [1] podle d (26 řádků, d nad 6 do 500 mm), nebo zadané |
| `involute_spline` (evolventní drážkování) | z, modul m, vztažný průměr d_B (DIN 5480 [3]) |
| `straight_spline` (rovnoboké drážkování) | z, d, D, sražení g (ISO 14 / DIN 5462 [4]) |

### Metoda
Špičkový moment T_max = K_A T. Těsné pero, DIN 6892 metoda C [2]:

```
p = 2 T_max K_lambda / (d h' l_tr n phi)        tau = 2 T_max K_lambda / (d b l_tr n phi)
```

| Symbol | Hodnota |
|---|---|
| h' | strana hřídele t1; strana náboje min(h - t1, t2). Pera DIN 6885-1 mají t1 + t2 > h, takže je to h - t1 |
| l_tr | l - b (tvar A), l - b/2 (tvar C), l (tvar B); nejvýše délka náboje L_hub |
| n, phi | počet per; phi = 1 pro jedno pero, 0.75 pro dvě pera po 180° |
| K_lambda | špička zatížení po délce pera, výchozí 1 (rovnoměrné) |

Drážkování, Roloff/Matek [5] rovnice (12.2):

```
p = 2 T_max / (d_m h' L z phi)
```

| Drážkování | d_m | h' |
|---|---|---|
| Evolventní | roztečný průměr m z | 0.5 (d_a1 - (d_a2 + 0.16 m)) = 0.82 m |
| Rovnoboké | (D + d) / 2 | (D - d) / 2 - 2 g (kniha: ~ 0.4 (D - d)) |

- Průměry hlav DIN 5480: d_a1 = d_B - 0.2 m (hřídel), d_a2 = d_B - 2 m (náboj); 0.16 m je na sražení hlav.
- phi, podíl zubů, které nesou, je ve výchozím stavu 0.75. Některé české texty uvádějí 0.5 pro evolventní a jemné drážkování.
- U obou druhů lze zadat `d_m` a `h_eff` (h').

Dovolené hodnoty:

```
p_D = f_S Re / S_F  (nebo zadaný p_allow)        tau_D = Re_key / (sqrt 3 S_F)
```

- Pero: Re = min(Re_shaft, Re_key) na straně hřídele a min(Re_hub, Re_key) na straně náboje. Výchozí `Re_key` je 295 MPa.
- Drážkování: Re hřídele a Re náboje.
- Výchozí `K_A`, `f_S` a `S_F` jsou 1.

Potřebná délka je nosná délka krát největší využití; u pera se přičtou zaoblené konce.

### Proč tato volba
Střední tlak na bocích je návrhová kontrola DIN 6892 i učebnic. Stačí mu rozměry; nerovnoměrné zatížení po délce dlouhého pera
pokryje K_lambda.

### Vnitřní postup
- Řádky posudku: `p_shaft`, `p_hub` a u pera `tau_key`.
- Varování: pero s l > 1.3 d, drážkování s L > 1.5 d_m (nerovnoměrné zatížení po délce).
- Nezahrnuto: sražení pera a drážky, ohyb a střih paty zubů.
- Odmítnuto: chybějící rozměr, d mimo DIN 6885-1 bez b, h, t1, t2, l_tr <= 0, t1 >= h, tři a více per.

### Kontroly
Vlastní kontrola (1e-12):
- Pero, strana náboje: p h' l_tr d n phi / (2 T_max K_lambda) = 1. Při potřebné délce je největší využití přesně 1.
- Drážkování: p d_m h' L z phi / (2 T_max) = 1.

### Ověření
Ručně, včetně odmítnutí, `test_analytic_mech_joints.py`:

| Případ | Hodnoty |
|---|---|
| DIN 6885-1 | řádky pro d = 30, 30.01 a 45 |
| Pero, d 45, l 56, tvar A, T 500 N m, Re_shaft 370, Re_hub 250 | F_t = 2 T / d, l_tr 42, p_shaft = F_t / (5.5 x 42), p_hub = F_t / (3.5 x 42), tau = F_t / (14 x 42); dovolené hodnoty 295, 250 a 295 / sqrt 3 MPa; potřebná délka |
| Totéž, dvě pera, tvar B, K_A 1.5 | l_tr 56, p_hub |
| ISO 14 8 x 36 x 40, g 0.3 | d_m 38, h' 1.4, p, potřebná délka |
| DIN 5480 W 45 x 2 x 21 | d_m 42, h' 1.64, p |

Publikované hodnoty, `test_analytic_verification.py`:

| Pramen | Případ | Vytištěno | FEAB |
|---|---|---|---|
| [6] | celá tabulka DIN 6885-1: 26 řádků, b, h, t1, t2 | | shodné |
| [7] | d 40, T 500 N m, pero 12 x 8 x 80 tvar A, l_tr 68, R_e,hub 265, f_S 0.9 | p_shaft 73.5 MPa (h' = t1), p_hub 122.5 MPa (h' = h - t1), p_D,hub = 0.9 R_e = 238.5 MPa | na poslední číslici |
| [5] TB 12-4b | W 20 x 1.25 x 14, 45 x 2 x 21, 55 x 3 x 17, 90 x 5 x 16 | d = m z, d_a1 = d_B - 0.2 m, d_a2 = d_B - 2 m | shodné; z nich d_m a h' |
| [8] úloha 12.3 | DIN ISO 14 - 6 x 26 x 30, 12 kW při 1600 1/min, K_A 2, d_m 28, h' 1.6 mm, p_D ~ 65 MPa | L ~ 22 mm | L_req 21.9 mm; p 64.6 MPa při L 22 mm, phi 0.75 |
| [9] | jemné drážkování d 42, h 2 mm, z 38, l 75 mm, M_k 2 992 000 N mm, podíl 0.5 | p 49.99 MPa | 49.99 MPa |

Vytištěný příklad evolventního drážkování DIN 5480 (h' = 0.82 m) se nenašel; [5] potvrzuje jeho průměry hlav a vzorec drážkování.
Prohledáno: Roloff/Matek, Decker, Haberhauer, Niemann, KISSsoft, eAssistant.

### Zdroje
1. DIN 6885-1:1968 Mitnehmerverbindungen ohne Anzug; Paßfedern, Nuten, hohe Form. (tabulka ověřena proti [6])
2. DIN 6892:2012-08 Mitnehmerverbindungen ohne Anzug - Passfedern - Berechnung und Gestaltung. Nahrazena DIN 6892:2025-10.
   (norma nečtena: metoda C s h' = t1 v hřídeli a h - t1 v náboji podle [7] a de.wikipedia „Passfeder“)
   - f_S normy (příručka eAssistant, tabulka B.1: pero 1.1-1.4, hřídel 1.3-1.7, náboj z oceli 1.5, z šedé litiny 2.0) se ve
     výchozím stavu nepoužije: f_S = 1 je na straně bezpečnosti.
   - Cvičný list kurzu („WNV Aufgaben 1“, Bildungsportal Sachsen) uvádí týž vzorec s K_lambda = 1 a phi = 0.75 pro dvě pera.
3. DIN 5480-1:2006 Passverzahnungen mit Evolventenflanken und Bezugsdurchmesser. (norma nečtena; průměry hlav
   z tabulky TB 12-4b v [5])
4. ISO 14:1982 Straight-sided splines for cylindrical shafts with internal centering. (norma nečtena; vzorec podle [5])
5. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21. vydání, Springer Vieweg 2013 (čteno
   4. 12. 2026), 12.2.2 (rovnice 12.2, drážkování), tabulka TB 12-4b (výtah z DIN 5480).
6. fasten.it: DIN 6885-1 (1968), tabulka rozměrů per a drážek (čteno 4. 12. 2026); řádky 10 ... 110 mm také na dswerk.de.
7. maschinenbaurechner.de: Passfeder DIN 6892, řešený příklad (čteno 4. 12. 2026).
8. Roloff/Matek Maschinenelemente Aufgabensammlung, 12. vyd. Vieweg 2003 (s. 222) a 15. vyd. Vieweg+Teubner 2010,
   úloha 12.3 (výsledky čteny 4. 12. 2026).
9. VUT Brno, bakalářská práce „Pásové vozidlo pro dopravu nákladu“ (2024), oddíl 5.2, s. 48-49 (vut.cz).

## pin

### Účel
Čepy a kolíky strojních spojů: napětí ve střihu, v otlačení a v ohybu proti dovoleným napětím.

| `case` | Spoj |
|---|---|
| `clevis` | čep ve vidlici a oku |
| `single_shear` | čep mezi dvěma plechy |
| `radial_pin` | příčný kolík hřídelem a nábojem pod krouticím momentem |
| `longitudinal_pin` | podélný kolík ve spáře hřídele a náboje |

### Metoda
Všechny vzorce jsou podle Roloff/Matek [1]. F je K_A krát síla, T je K_A krát moment, A = pi d^2 / 4 je průřez čepu.

| `case` | Střih tau | Otlačení p |
|---|---|---|
| `clevis` | 4/3 F / (2 A), špička v neutrální ose (rovnice 9.3) | oko p_S = F / (d t_S), vidlice p_G = F / (2 d t_G) |
| `single_shear` | 4/3 F / A | plech i: p_i = F / (d t_i) |
| `radial_pin` | T / (D A): dvě střižné roviny, každá T / D | hřídel p_W = 6 T / (d D^2), lineárně od osy; náboj p_N = 4 T / (d (D_N^2 - D^2)), rovnoměrně |
| `longitudinal_pin` | (2 T / D) / (d l) | (2 T / D) / (l d / 2) |

Ohyb čepu ve vidlici, sigma_o = M / (pi d^3 / 32). [1] počítá s 0.1 d^3, což dává napětí o 1.8 % nižší.

| `fit` | Čep | M |
|---|---|---|
| `loose` (výchozí) | volný | F (t_S + 2 t_G) / 8 |
| `fixed_fork` | s přesahem ve vidlici | F t_S / 8 |
| `fixed_rod` | s přesahem v oku | F t_G / 4 |

Dovolená napětí jsou zadaná, nebo odhadnutá jako součinitel krát Rm:

| `load` | tau_D | sigma_o,D | p_D |
|---|---|---|---|
| `static` (statické) | 0.2 | 0.3 | 0.35 |
| `pulsating` (míjivé) | 0.15 | 0.2 | 0.25 |
| `alternating` (střídavé) | 0.1 | 0.15 | 0.15, odhad FEABu [2] |

- tau_D a sigma_o,D používají Rm čepu jako v [1] (k rovnicím 9.1 a 9.3). p_D používá slabší z čepu a součásti (`Rm_part`).
- Součinitele 0.7 (p) a 0.8 (tau) z [1] pro rýhované kolíky se nepoužijí: zadejte dovolená napětí.

### Proč tato volba
Tyto kontroly jmenovitých napětí z knih o částech strojů slouží k dimenzování čepu před podrobným výpočtem.

### Vnitřní postup
- Řádky posudku: tau, sigma_o (`sigma_b`, jen vidlice) a jeden řádek otlačení pro každou součást.
- Varování: ohyb čepu v jednostřižném spoji se neposuzuje (plechy se naklopí); příčný kolík s d / D mimo 0.2 ... 0.3; díra
  příčného kolíku je vrub v hřídeli, který se zde neposuzuje.
- Odmítnuto: chybějící tloušťka, D_N <= D, chybějící Rm bez všech tří dovolených napětí.

### Kontroly
Vlastní kontrola:
- Vidlice: moment uprostřed volného čepu ze spojitých zatížení (oko F / t_S, vidlice F / (2 t_G)) se rovná
  F (t_S + 2 t_G) / 8 (1e-12).
- Příčný kolík: moment trojúhelníkového tlaku v hřídeli (obdélníkové pravidlo, 2000 pásků) se rovná T (1e-6), stejně tak moment
  rovnoměrného tlaku v náboji (1e-12).
- Jednostřižný spoj, podélný kolík: tau dává zpět F nebo T (1e-12).

### Ověření
Ručně, včetně odmítnutí, `test_analytic_mech_joints.py`:
- Vidlice d 20, F 20 kN, t_S 25, t_G 12, Rm 600: M 122.5 N m, p_S 40 MPa, sigma_o, tau, p_G, dovolená napětí 120, 180 a 210 MPa;
  M obou uložení s přesahem.
- Příčný kolík d 8, D 32, D_N 50 s p_D z `Rm_part`; podélný kolík, míjivé zatížení (p = 2 tau); jednostřižný spoj.

Příklady 9.1 až 9.4 z [1], `test_analytic_verification.py`, na poslední vytištěnou číslici:

| Příklad | Vstup | Vytištěno |
|---|---|---|
| 9.1, čep s přesahem v oku | F 9 kN, K_A 1.8, d 16, otlačení vidlice na 6.5 mm, Rm 400 / 360, míjivé | tau_max 54, p 78 MPa; dovolená napětí 60, 80 a 90 MPa |
| 9.2, volný čep | F 32 kN, K_A 1.1, t_S 50, t_G 20, d 40 | M_o 3.6e5 N mm (bez K_A), p 18 MPa, sigma_o 62 MPa s 0.1 d^3 (zde 63.0 MPa) |
| 9.3, příčný kolík | d 5, hřídel 20, náboj 40 mm, T 18 N m | p_N 12, p_W 54, tau 46 MPa |
| 9.4, dva podélné kolíky | d 16, D 210, l 29, T 1060 N m na oba, K_A 1.3 | p 28 MPa |

### Zdroje
1. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21. vydání, Springer Vieweg 2013 (čteno
   4. 12. 2026), 9.2 až 9.6 (rovnice 9.1 až 9.4, 9.15 až 9.17, příklady 9.1 až 9.4, s. 301-306).
2. Součinitel otlačení 0.15 Rm pro střídavé zatížení je odhad FEABu. Pro návrh zadejte dovolená napětí vlastní normy.

## rivet

### Účel
Nýtový spoj pod silou ve směru spoje: střih nýtů, otlačení, oslabený průřez, vzdálenosti od konce a okraje. `joint` je `lap`
(přeplátovaný, jedna střižná rovina) nebo `butt` se dvěma příložkami (dvě střižné roviny).

| `method` | Použití |
|---|---|
| `en1993` | ocelové spoje s nýty nýtovanými za tepla, EN 1993-1-8:2005 |
| `allowable` | hliník a plechy, dovolená napětí |

Trhací nýty (`rivet` blind) používají v obou metodách únosnost ve střihu a v tahu od výrobce.

### Metoda
n je počet nýtů na jedné straně spoje, m = 1 (přeplátovaný) nebo 2 (s příložkami):

```
F_v = F / (n m)      F_b = F / n      F_t = tah celého spoje / n
A0 = pi d0^2 / 4     A_net = (b - n / rows d0) t      t = min(t1, t2) (přeplátovaný), min(t1, 2 t2) (s příložkami)
```

| Kontrola | EN 1993-1-8 [1] | Dovolená napětí [2] |
|---|---|---|
| Střih | F_v <= F_v,Rd = beta_Lf 0.6 f_ur A0 / gamma_M2 | F_v / A0 <= tau_D; trhací F_v <= F_v,nýt |
| Otlačení | F_b <= F_b,Rd = k1 alpha_b fu d0 t / gamma_M2 | F_b / (d0 t) <= p_D |
| Oslabený průřez | F <= 0.9 A_net fu / gamma_M2 (6.2.3) | F / A_net <= sigma_D |
| Plný průřez, s `fy` | F <= b t fy / gamma_M0 (6.2.3) | |
| Tah | F_t <= F_t,Rd = 0.6 f_ur A0 / gamma_M2 | jen trhací: F_t <= F_t,nýt |
| Střih a tah | F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1 | F_v / F_v,D + F_t / F_t,D <= 1 |

EN 1993-1-8 podrobně:
- Tabulka 3.4: alpha_b je menší hodnota z krajních a vnitřních nýtů, k1 z okrajových a vnitřních nýtů. Otlačení počítá
  s průměrem roznýtovaného nýtu d0.
- Článek 3.8, plné nýty: beta_Lf = 1 - (L_j - 15 d0) / (200 d0), v mezích 0.75 ... 1, kde L_j = (rows - 1) p1.
- Tabulka 3.3: e1, e2 >= 1.2 d0, p1 >= 2.2 d0, p2 >= 2.4 d0. Vzdálenosti nad maximy 4 t + 40 (e) a min(14 t, 200) (p) dají
  varování.
- Výchozí hodnoty: gamma_M0 1.0, gamma_M2 1.25.

Únosnost spoje je F_Rd = F / (největší využití ze střihu, otlačení a průřezu).

### Proč tato volba
EN 1993-1-8 je návrhová norma pro nýtované ocelové spoje, které jsou ve starých konstrukcích a při opravách. Dovolená napětí
pokrývají spoje lehkých kovů a plechů, kde rozhodují údaje výrobce.

### Vnitřní postup
- Otlačení a interakce používají vzorce šroubů EN 1993-1-8 z FEABu.
- Řádky vzdáleností se započítávají jen podle EN 1993-1-8; u dovolených napětí jsou informativní.
- Varování: nezadané p1 nebo p2 (bez kontroly vnitřních nýtů), f_ur mimo 400-500 MPa, plné nýty v tahu.
- Odmítnuto: n nedělitelné `rows`, chybějící pevnost, žádná šířka oslabeného průřezu, plné nýty v tahu s dovolenými napětími.
- Nezahrnuto: ohyb plechů z excentricity přeplátovaného spoje.

### Kontroly
Vlastní kontrola: n m F_v = F a největší využití při F = F_Rd je přesně 1 (1e-12).

### Ověření
Ručně, včetně odmítnutí, `test_analytic_mech_joints.py`:
- Přeplátovaný spoj, 4 nýty ve 2 řadách, d0 = 17, t = 10, b = 120, e1 = 40, e2 = 30, p1 = p2 = 60, f_ur = 400, fu = 360:
  - F_v,Rd = 43.58 kN; rozhoduje střih, F_Rd = 4 F_v,Rd;
  - F_b,Rd = 2.5 x 0.784 x 360 x 17 x 10 / 1.25 = 96.0 kN;
  - N_u,Rd = 0.9 x 860 x 360 / 1.25; minimum p2 = 2.4 d0.
- Spoj s příložkami se 4 řadami po p1 = 100 (L_j = 300 > 15 d0): beta_Lf a F_v = F / 8.
- Dovolená napětí: trhací nýty s tahem (interakce, otlačení, oslabený průřez); plné hliníkové nýty, F_Rd z otlačení.

Příklad 7.1 z [3], `test_analytic_verification.py`: dva hliníkové nýty d = 8.4 mm, R_m,nýt = 300, plechy R_m = 310,
t = 6 mm, e1 = 18, e2 = 20, p = 25 mm, N_Ed = 16 kN, vzorce tabulky 3.4. Všechny hodnoty souhlasí do 1 %:

| Hodnota | Vytištěno | FEAB |
|---|---|---|
| F_v,Rd | 7.92 kN < 8 kN (plocha 55 mm^2) | 7.98 kN (pi d^2 / 4 = 55.4 mm^2) |
| alpha_b, k1 (kniha bere p2 = 25 mm) | 0.71, 2.47 | 0.71, 2.47 |
| F_b,Rd | 21.92 kN | 22.02 kN (nezaokrouhlené součinitele) |
| N_u,Rd (A_net = 237 mm^2) | 52.9 kN | 52.9 kN |

Řešený příklad ocelového nýtového spoje podle EN 1993-1-8 se nenašel:
- bez čísel: podklady VUT Brno BO002; disertace Kronfuß (TU Wien 2009) srovnává jen průměry nýtů;
- DIN 18800: úloha 7.4 sbírky Roloff/Matek Aufgabensammlung;
- nedostupné: Gent, Ianakiev, „Assessing riveted connections to Eurocode 3“, ICE Engineering History and Heritage 170 (2), 2017.

### Zdroje
1. EN 1993-1-8:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-8: Navrhování styčníků. Tabulka 3.3
   (vzdálenosti), tabulka 3.4 (nýty: 0.6 f_ur A0 / gamma_M2; otlačení), 3.8 (dlouhé spoje), 2.2 (gamma_M2 = 1.25).
   Článek 6.2.3 EN 1993-1-1:2005 (oslabený průřez).
2. Dovolená napětí metody dovolených napětí zadává uživatel (např. podle EN 1999-1-1 nebo údajů výrobce nýtů).
3. H. Wittel, D. Jannasch, J. Voßiek, C. Spura: Roloff/Matek Maschinenelemente, 21. vydání, Springer Vieweg 2013 (čteno
   4. 12. 2026), 7.9, příklad 7.1 (s. 219-220).
   - Tabulka 3.4 (řádky nýtů, A0 = plocha otvoru) citována také ve Stahlbau-Kalender 2015 (Ungermann, Schneider:
     DIN EN 1993-1-8, ukázková kapitola, wiley-vch.de); f_ur = 400 MPa „as driven“ pro nýty S235 podle 3.6.1 (15).
   - Otlačení: tabulka 3.4 píše d (spojovací prostředek); FEAB bere průměr roznýtovaného nýtu d0 jako [3].

## flange

### Účel
Šroubový přírubový spoj s těsněním pod vnitřním přetlakem: stačí šrouby na dosednutí těsnění a na jeho těsnost a jsou prstenec
příruby a její krk v mezích dovolených napětí?

| `flange_type` | Příruba |
|---|---|
| `integral` (výchozí) | přivařovací příruba s kuželovým krkem |
| `loose_ring` | volná prstencová příruba bez krku |
| `loose_hub` | volná příruba s krkem |

### Metoda
ASME BPVC Section VIII Division 1, povinná příloha 2, metoda Taylor-Forge [1].

Těsnění (2-5):
- b0 = N/2 (rovná těsnicí plocha, náčrty 1a/1b), nebo zadané.
- b0 <= 6 mm: b = b0, G = střední průměr dosedací plochy. Jinak b = 0.5 sqrt(25.4 b0), G = její vnější průměr - 2 b.
- Součinitele m a y jsou z tabulky 2-5.1 podle `gasket`, nebo zadané.

Šrouby; A_b = plocha jádra šroubů (metrický hrubý závit ISO, nebo `bolt_area`), W = výpočtová síla pro dosednutí:

```
H = pi/4 G^2 P      H_p = 2 b pi G m P      W_m1 = H + H_p      W_m2 = pi b G y
A_m = max(W_m1 / S_b, W_m2 / S_a) <= A_b    W = (A_m + A_b) S_a / 2
```

Momenty (2-3, tabulka 2-6):

```
H_D = pi/4 B^2 P      H_G = W_m1 - H      H_T = H - H_D      h_G = (C - G)/2
integrální: R = (C - B)/2 - g1      h_D = R + g1/2      h_T = (R + g1 + h_G)/2
volná:      h_D = (C - B)/2         h_T = (h_D + h_G)/2
provoz:     M_o = H_D h_D + H_T h_T + H_G h_G           dosednutí: M_o' = W h_G
```

Napětí (tabulka 2-7.1), K = A/B, h0 = sqrt(B g0), M = M_o nebo M_o':

```
s krkem:        S_H = f M / (L g1^2 B)      S_R = (1.33 t e + 1) M / (L t^2 B)      S_T = Y M / (t^2 B) - Z S_R
                L = (t e + 1)/T + t^3/d
  integrální:   e = F / h0        d = U h0 g0^2 / V
  volná:        e = F_L / h0      d = U h0 g0^2 / V_L      f = 1
volný prstenec: S_T = Y M / (t^2 B)
```

- T, U, Y, Z jsou z rovnic obrázku 2-7.1.
- F, V, f a F_L, V_L (obrázky 2-7.4, 2-7.5) jsou z uzavřených vztahů tabulky předpisu [2, 8], ne odečtem z grafů.
- F_L, V_L jsou rovnice integrální příruby s C36 = C37 = 0. V nich A = g1/g0 - 1 a C = 43.68 (h/h0)^4:

```
F_L = -[C18 (1/2 + A/6) + C21 (1/4 + 11 A/84) + C24 (1/70 + A/105) - (1/40 + A/72)] / ((C/2.73)^(1/4) (1 + A)^3 / C)
V_L = [1/4 - C24/5 - 3 C21/2 - C18] / ((2.73/C)^(1/4) (1 + A)^3)
```

Kontroly obou stavů s S_f = `S_fo`, S_n = `S_no` a E = `E_o` v provozu, `S_fa`, `S_na` a `E_a` při dosednutí. Výchozí `E_a` je 2.0e5 MPa, výchozí
`E_o` je `E_a`:

| Kontrola | Příruba |
|---|---|
| S_H <= min(1.5 S_f, 2.5 S_n) | integrální; S_n = dovolené napětí hrdla nebo trubky přivařené ke krku |
| S_H <= 1.5 S_f | volná s krkem |
| S_R <= S_f, (S_H + S_R)/2 <= S_f, (S_H + S_T)/2 <= S_f | s krkem |
| S_T <= S_f | všechny |
| Tuhost (2-14) J = 52.14 V M / (L E g0^2 K_I h0) <= 1, K_I = 0.3 | integrální |
| J = 52.14 V_L M / (L E g0^2 K_L h0) <= 1, K_L = 0.2 | volná s krkem |
| J = 109.4 M / (E t^3 K_L ln K) <= 1, K_L = 0.2 | volný prstenec |
| N_min = A_b S_a / (2 y pi G) <= N (těsnění se nerozdrtí) | všechny, informativně |

### Proč tato volba
Postup ASME je nejrozšířenější kontrola přírub v uzavřeném tvaru a základ mnoha národních předpisů. Vystačí s rozměry z výkresu.
EN 1591-1 potřebuje údaje o těsnění (Q_min, Q_smax, E_G), které bývají zřídka k dispozici.

### Vnitřní postup
- Rovná nebo vyvýšená těsnicí plocha; pro kroužkové těsnění (ring joint) zadejte b0 = w/8 (varování).
- Možnost B1 = B + g1 pro B < 20 g1 se nepoužívá (na straně bezpečnosti, varování).
- Bez `S_na`, `S_no` je mez integrální příruby 1.5 S_f. Varování uvede S_n, které hrdlo potřebuje.
- Integrální příruba, jejíž krk tvoří přímo materiál hrdla, má v normě mez 1.5 S_n: ta se neposuzuje. (neověřeno)
- Volné příruby s krkem používají ramena volných přírub kromě přeplátovaných.
- Nezahrnuto: vnější moment a osová síla; přeplátovaná příruba (lap joint: h_T = h_G, průměr dosedu lemu v h_G) a smyk v lemu
  (<= 0.8 S_n).
- Uzavřené vztahy jsou z vydání do roku 2023. Vydání 2025 přesouvá přílohu 2 do VIII-2 4.16. Má aproximace F_L, V_L
  (-1.8 ... +3.8 % od uzavřených vztahů) a jiné součinitele navařovacích přírub [6].
- Odmítnuto: geometrie mimo B <= vnitřní průměr těsnění < G_o < C < A, chybějící nebo nesouhlasný krk, neznámý šroub bez
  `bolt_area`, vlastní těsnění bez m, y.

### Kontroly
Vlastní kontrola: H_D + H_T + H_G = W_m1; A_m S_b >= W_m1 a A_m S_a >= W_m2; s krkem dávají S_T a S_R zpět moment (1e-12).

### Ověření
`test_analytic_flange.py`, včetně odmítnutí:
- T, U, Y, Z proti tabulce 2-7.1 (K = 1.5 a 2.0).
- F, V, f přímého krku (g1/g0 = 1) proti hodnotám grafů 0.908920, 0.550103, 1 a trendům grafů.
- F_L, V_L se pro dlouhý krk (h/h0 = 3) blíží F, V přímého krku a pro krátký krk rostou.
- Mez S_H s `S_na`, `S_no` i bez nich, u integrální a volné příruby s krkem; varování s potřebným S_n.
- Ručně od těsnění po J (1e-12): přivařovací příruba, volný prstenec s vlastním těsněním, volná příruba s krkem.

`test_analytic_verification.py`, publikované součinitele:

| Pramen | Vstup | Referenční hodnota |
|---|---|---|
| [5] PV Elite, kuželový krk | g1/g0 2.689, h/h0 0.238 | F 0.884, V 0.299, f 4.381; T, U, Y, Z |
| [6] | K 1.2625 | T, U, Y, Z |
| [6], řetězec přílohy 2 | g1/g0 2, h/h0 0.4725 | F 0.8318, V 0.2352, f 1.3239 |
| [6] | g1/g0 24/14, h/h0 0.371 | F_L 2.128, V_L 2.324 |

`test_analytic_verification.py`, řešené příklady (rozměry v in, napětí v psi):
- Integrální příruba z [4]: A = 22, B = 16, C = 20.25, t = 1.75, g0 = g1 = 0.75, h = 0.375, 16 šroubů, m = 3, y = 10 000, P = 100.
  - Všechny síly, plochy, ramena, momenty, součinitele, napětí a J obou stavů souhlasí do 0.1 %.
  - Listy počítají pi jako 0.785 a 3.14; H_T = H - H_D souhlasí do 0.5 %.
- Volná prstencová příruba z [7]: A = 14.75, B = 10.875, C = 13, t = 1.375, kruhové těsnění vnějšího průměru 12.125, N = 0.5,
  m = 1, y = 200, P = 201, 8 šroubů s 0.302 in^2, S_a = S_b = 25 000, S_fa = 20 000, S_fo = 18 600.
  - Síly, ramena a K souhlasí do 0.01 %, W_m1 = 25 004 lb, Y = 6.5293 (6.5290 z nezaokrouhleného K).
  - Zpráva přenáší do A_m a H_G hodnotu W_m1 = 41 173 lb a nevysvětluje ji. Toto W_m1 dává součinitel těsnění m = 5.405 (náhradní
    hodnota). S ním A_m, W, H_G, M_o = 35 807 a M_o' = 34 915 in lb souhlasí do 0.01 %.
  - Stejně tak S_T = 11 371 / 11 088 psi (provoz / dosednutí); J = 0.93 / 0.85 souhlasí na vytištěné číslice.
- Volná příruba s krkem, úloha Taylor Forge v návodu CAEPIPE [9]: A = 40.375, B = 33.25, C = 38.25, t = 2.125, g0 = 0.875,
  g1 = 1.125, h = 2.5, 44 šroubů 1 in, těsnění 35.75 / 34.25, m = 2.75, y = 3700, P = 400. FEAB má F_L = 1.668, V_L = 1.403:

| S_H, S_R, S_T [psi] | Provoz | Dosednutí | FEAB do |
|---|---|---|---|
| CAEPIPE | 21 153, 11 110, 13 826 | 14 623, 7681, 9558 | 0.15 % |
| Učebnice (odečet z grafů) | 20 800, 11 100, 13 800 | 14 400, 7660, 9500 | 2.5 % |

### Zdroje
1. ASME BPVC Section VIII Division 1 (2021), povinná příloha 2, 2-3, 2-5, 2-7 (tabulka 2-7.1, obrázek 2-7.1,
   tabulka 2-7.6), 2-14; tabulka 2-5.1 (součinitele těsnění).
2. ASME BPVC Section VIII Division 2 (2021), 4.16, tabulky 4.16.4 a 4.16.5 (tytéž uzavřené vztahy).
3. Moss, D. R., Basic, M.: Pressure Vessel Design Manual, 4. vyd., Butterworth-Heinemann 2013, kapitola 2 (návrh
   přírub). (neověřeno)
4. Pressure Vessel Engineering: Loads on Flanges (pveng.com, 2016), výpočtové listy ASME VIII-1, příloha 2.
5. Pressure Vessel Engineering: PV Elite 2017 code calculations 11110c-1 (pveng.com, 2017), součinitele přírub.
6. Kezar Engineering: ASME VIII-1 2025 flange design changes (kezareng.com), kontrolní body součinitelů K a F, V, f a meze S_H.
7. Pressure Vessel Engineering: Sample5_APV.pdf (pveng.com, 2016), zpráva Advanced Pressure Vessel 10.0.2 podle ASME
   VIII-1 2007, strany 19-21, 10" vstupní příruba F1 (volná prstencová příruba).
8. Uzavřené vztahy F_L, V_L. Text ASME samotný nebyl čten.
   - CoDesign Engineering, Flange design per Appendix 2 (codesignengg.com, 2025, podle VIII-1 2023, tabulka 2-7.1): V_L jak
     je vytištěno, e = F_L / h0, d = U h0 g0^2 / V_L, f = 1, tuhost volné příruby s krkem s K_L = 0.2.
   - F_L podle otevřeného programu pableeee/asp (GitHub, recipientes_presion/app/models/brida.py, převzato z programu VB6
     podle tabulky 2-7.1).
9. SST Systems: Tutorial on flange qualification using CAEPIPE, úloha 1 (sstcae.com, čteno 4. 12. 2026), podle Taylor
   Forge, Modern Flange Design (1961).

## hardness

### Účel
Převod jedné hodnoty tvrdosti nebo pevnosti oceli do ostatních stupnic (HV, HBW, HRB, HRC, Rm). Odhady pevnosti v tahu a meze
únavy jsou informativní.

### Metoda
ISO 18265:2013, příloha A, tabulka A.1 [1], dřívější DIN 50150, pro nelegované a nízkolegované oceli a ocelolitinu:

| Stupnice | Rozsah |
|---|---|
| HV | 80 ... 940 |
| Rm, HBW | do 650 HV |
| HRB | 85 ... 250 HV |
| HRC | od 240 HV |

- FEAB zadanou hodnotu lineárně interpoluje v jejím sloupci na HV a z HV na ostatní. Sloupce jsou monotónní.
- Mimo rozsah sloupce hodnota není (varování). Zadaná hodnota mimo svůj sloupec se odmítne.
- Odhady: Rm = 3.2 HV = 3.4 HB (sklon tabulky; Shigley 2.17 [3]), sigma_W = 0.45 Rm (FKM, ocel, tah-tlak) [2],
  tau_W = 0.577 sigma_W. Nad 650 HV používají Rm = 3.2 HV.

### Proč tato volba
Tabulka normy, ne jeden vzorec: platí v celém rozsahu včetně ohybu průběhu HRC.

### Vnitřní postup
Neplatí pro materiál tvářený za studena, austenitický nebo cementovaný. Převody jsou přibližné: ISO 18265 je označuje jen za
orientační a pevnost v tahu je nejméně spolehlivá.

### Kontroly
Vlastní kontrola: převod tam a zpět hodnota -> HV -> hodnota.

### Ověření
- `test_analytic_hardness.py`: řádky tabulky A.1 (HV 200, 300, 400, 600) oběma směry z každé stupnice, interpolovaná hodnota HRC,
  varování mimo rozsah nad 650 HV, odmítnutí.
- `test_analytic_verification.py`: celá tabulka se rovná publikované kopii tabulky A.1 [4] (97 řádků: Rm, HV, HBW, HRB, HRC),
  kromě:
  - HRB 81.7 a 85.0 je při 160 a 170 HV jako v [5]; [4] obě buňky posouvá o řádek;
  - HRC při 720 HV je 61.0; [4] uvádí 61.5, což je mimo monotónní sloupec.

### Zdroje
1. ISO 18265:2013: Metallic materials - Conversion of hardness values, příloha A, tabulka A.1.
2. Směrnice FKM, 7. vyd., VDMA 2020, 4.2 (f_W = 0.45 pro ocel).
3. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10. vyd., 2.8 (Rm = 3.4 HB).
4. ws-stahl.de: Härtevergleichstabelle, „entsprechen der Norm DIN EN ISO 18265, Tabelle A.1 (Ausgabe Februar 2014)“.
5. Studer-Biennaform: Vergleichstabelle Zugfestigkeit - Härte, JAS-003 (2025).

## shaft

### Účel
Je průřez plné nebo duté kruhové hřídele bezpečný proti únavě (trvalá pevnost) a proti kluzu při největším zatížení? Metoda je
DIN 743 (2012) [1-3]. Průřez nese střední a střídavou osovou sílu, ohybový moment a krouticí moment a jeden vrub:

| `notch` | Vrub | Vstup |
|---|---|---|
| `plain` | žádný | |
| `shoulder` (výchozí), `groove` | osazení se zaoblením, drážka | D, r |
| `hole` | příčný otvor | `d_hole` (d_0) |
| `key_seat`, `interference_fit` | drážka pro pero, nalisování | |
| `alpha` | vrub se zadanými tvarovými součiniteli | r, `alpha_sigma`, `alpha_tau` |
| `beta` | vrub se zadanými vrubovými součiniteli | `beta_sigma`, `beta_tau` |

### Metoda
Složky tah-tlak (zd), ohyb (b) a krut (t) se počítají vedle sebe [1, 2].

1. Jmenovitá napětí, střední hodnota a amplituda zvlášť:

```
sigma_zd = F / A      sigma_b = M_b / W_b      tau_t = T / W_t
W_b = pi d^3 / 32 (1 - (d_i / d)^4)      W_t = 2 W_b
```

U příčného otvoru platí oslabený průřez [9]: A menší o d_0 (d - d_i), W_b i W_t menší o d_0 (d^3 - d_i^3) / (6 d). U plné
hřídele je W_b = pi d^3 / 32 - d_0 d^2 / 6.

2. Velikost materiálu, sigma_B(d) = K1 R_m, sigma_S(d) = K1 R_e, sigma_W(d) = K1 sigma_W(d_B) s K1 pro R_m:

| `material` | K1 pro R_m | K1 pro R_e |
|---|---|---|
| `quenched_tempered` (zušlechtěná ocel, výchozí) | 1 do 16 mm, pak 1 - 0.26 lg(d_eff / 16 mm) | 1 do 16 mm, pak 1 - 0.34 lg(d_eff / 16 mm) (vydání 2012 [8]) |
| `structural` (konstrukční ocel) | 1 do 100 mm, pak 1 - 0.23 lg(d_eff / 100 mm) | 1 do 32 mm, pak 1 - 0.26 lg(d_eff / 32 mm) |
| `none` | 1: pevnosti už platí pro díl | 1 |

K1 je nad 300 mm stálé. Výchozí `d_eff` je d. Bez zadaných mezí únavy je sigma_bW = 0.5 R_m, sigma_zdW = 0.4 R_m,
tau_tW = 0.3 R_m (ocel, [3]).

3. Vrubový součinitel z tvarového, s opěrným číslem n a poměrným spádem napětí G':

```
beta = alpha / n      n = 1 + sqrt(G' mm) 10^-(0.33 + sigma_S(d) / 712 MPa)
osazení, drážka:  alpha = 1 + 1 / sqrt(a r/t + b r/d (1 + 2 r/d)^2 + c (r/t)^k d/D)      t = (D - d) / 2
phi = 1 / (4 sqrt(t / r) + 2)  pro t / d <= 0.25 nebo D / d <= 1.5, jinak 0
```

| Vrub | Tah | Ohyb | Krut |
|---|---|---|---|
| Osazení: a, b, c, k | 0.62, 7, 0, 0 | 0.62, 11.6, 0.2, 3 | 3.4, 38, 1, 2 |
| Osazení: G' | 2.3 (1 + phi) / r | 2.3 (1 + phi) / r | 1.15 / r |
| Drážka: a, b (c = 0) | 0.22, 2.74 | 0.2, 5.5 | 0.7, 20.6 |
| Drážka: G' | 2.0 (1 + phi) / r | 2.0 (1 + phi) / r | 1.0 / r |
| Otvor: alpha [9], u = d_0 / d do 0.3 | 3 - u | 3 + 1.4 u - 2.8 sqrt(u) | 2.023 - 1.125 sqrt(u) |
| Otvor (r = d_0 / 2), zadané alpha: G' | 2.3 / r | 2.3 / r | 1.15 / r |

Tvarové součinitele otvoru platí pro napětí oslabeného průřezu.

4. Drážka pro pero a nalisování: zkušební hodnoty při d_BK = 40 mm [2], přepočtené na d:

| Vrub | beta_sigma(d_BK) | beta_tau(d_BK) |
|---|---|---|
| Drážka pro pero | 3 (sigma_B(d) / 1000 MPa)^0.38 | 0.56 beta_sigma + 0.1 |
| Nalisování | 2.7 (sigma_B(d) / 1000 MPa)^0.43 | 0.65 beta_sigma |

```
beta(d) = beta(d_BK) K3(d_BK) / K3(d)      K3(d) = 1 - 0.2 lg beta(d_BK) lg(d / 7.5 mm) / lg 20
```

5. Celkový součinitel vlivu s drsností `Rz` (výchozí 6.3 um) a součinitelem zpevnění povrchu `K_V` (výchozí 1):

```
K = (beta / K2(d) + 1 / K_F - 1) / K_V
K2(d) = 1 - 0.2 lg(d / 7.5 mm) / lg 20      7.5 až 150 mm; tah K2 = 1
K_F,sigma = 1 - 0.22 lg(R_z / um) (lg(sigma_B(d) / 20 MPa) - 1)      K_F,tau = 0.575 K_F,sigma + 0.425
```

6. Pevnosti součásti, v sigma_FK s K1 pro R_e (krut: děleno sqrt 3):

```
sigma_WK = sigma_W(d) / K      psi_K = sigma_WK / (2 sigma_B(d) - sigma_WK)      sigma_FK = K1 K2F gamma_F R_e
```

| K2F (DIN 743-1, tabulky 3 a 4) | Ohyb | Krut |
|---|---|---|
| Plná hřídel | 1.2 | 1.2 |
| Plná hřídel, zpevněná povrchová vrstva (K_V > 1) | 1.1 | 1.1 |
| Dutá hřídel | 1.1 | 1.0 |
| Dutá hřídel, zpevněná povrchová vrstva | 1.0 | 1.0 |

- Tah: K2F = 1.0.
- gamma_F = 1, 1.05, 1.1, 1.15 pro alpha <= 1.5, 2, 3, > 3 (tah a ohyb, bez zpevnění) [1]. V ostatních případech je 1, také
  u vrubu bez alpha (drážka pro pero, nalisování, zadané beta).

7. Dovolená amplituda: Haighův diagram součásti omezený přímkou kluzu (`load_case`, výchozí 1):

```
sigma_mv = sqrt((sigma_zdm + sigma_bm)^2 + 3 tau_tm^2)      tau_mv = sigma_mv / sqrt 3
zatěžovací případ 1, sigma_mv stálé:            sigma_ADK = min(sigma_WK - psi sigma_mv, sigma_FK - sigma_mv)
zatěžovací případ 2, sigma_mv / sigma_a stálé:  sigma_ADK = min(sigma_WK / (1 + psi sigma_mv / sigma_a),
                                                                sigma_FK / (1 + sigma_mv / sigma_a))
```

Číslování je podle DIN 743-1 (Fall 1, Fall 2). Některé webové stránky ([4]) obě čísla zaměňují.

8. Bezpečnost proti únavě; S_F je stejná s největšími napětími |střední| + amplituda proti sigma_FK:

```
S_D = 1 / sqrt((sigma_zda / sigma_zdADK + sigma_ba / sigma_bADK)^2 + (tau_ta / tau_tADK)^2)
```

### Proč tato volba
DIN 743 je běžná metoda výpočtu hřídelí v německé a české praxi (Roloff/Matek, Decker). Nepotřebuje model MKP. Vrubový součinitel
z alpha a G' pokryje osazení a drážky libovolné velikosti.

### Vnitřní postup
- `alpha_sigma`, `alpha_zd`, `alpha_tau` (z grafu nebo z MKP) nahradí vzorce osazení, drážky nebo otvoru. Geometrie pak dává jen
  G'. Prázdné `alpha_zd` převezme hodnotu pro ohyb; u otvoru použije vzorec.
- Řádky: `fatigue` S_min <= S_D, `yield` S_min <= S_F (`S_min` 1.2, využití S_min / S).
- Varování: odhadnuté meze únavy, K_V převzaté tak, jak je zadané, zkušební hodnoty drážky pro pero nebo nalisování.
  Mimo rozsah vzorců alpha: D / d > 2, r / d < 0.02, d_0 / d > 0.3.
- Odmítnuto: střední napětí za přímkou kluzu součásti (sigma_ADK <= 0), chybějící rozměr nebo vrubový součinitel, otvor, po kterém
  nezbude žádný průřez. Také D <= d, d_i >= d, R_e >= R_m.
- Nezahrnuto:
  - časovaná pevnost (Zeitfestigkeit) a skládání vrubů (osazení se zápichem);
  - křivky K1 cementačních a nitridačních ocelí: zadejte pevnosti dílu a `material` none;
  - d_eff dutých polotovarů: zadejte `d_eff`.

### Kontroly
Vlastní kontrola: každá dovolená amplituda leží na hranici Haighova diagramu při mezním středním napětí zatěžovacího případu,
min(sigma_WK - psi sigma_m, sigma_FK - sigma_m) - sigma_ADK = 0 (1e-9).

### Ověření
`test_analytic_shaft.py`. FEAB souhlasí s publikovanými příklady do poloviny poslední vytištěné číslice, není-li uvedeno jinak.

Příklad z [4]: 42CrMo4, osazení d = 50, D = 60, r = 3 mm, zadané alpha 1.65 / 1.32, Rz = 10 um. Zatížení je M_ba = 600 N m a T =
500 +- 150 N m se stálým středním napětím (zatěžovací případ 1; [4] ho čísluje 2). [4] používá K1 pevnosti R_m také pro R_e
podle vydání 2000, proto test zadává pevnosti dílu. Vytištěné hodnoty (sigma / tau):

| K1 | K2 | K_F | phi | G' | n | beta | K |
|---|---|---|---|---|---|---|---|
| 0.871 | 0.873 | 0.850 / 0.914 | 0.140 | 0.874 / 0.383 | 1.035 / 1.023 | 1.59 / 1.29 | 2.00 / 1.57 |

| sigma_bWK | tau_tWK | psi_tau | tau_tADK | sigma_bADK | S_D |
|---|---|---|---|---|---|
| 239.4 | 182.9 | 0.106 | 180.8 | 234 | 4.73 |

Další příklady:
- [6], ZN743, 36CrNiMo4, osazení d = 40, D = 50, r = 3 mm, Rz = 5 um, všechny tři složky, zatěžovací případ 1:
  - alpha 1.97 / 1.80 / 1.40, S_D 1.24, S_F 1.40 a všechny hodnoty mezi nimi;
  - sigma_bADK 158.3 proti vytištěným 157 (1 %): příručka počítá se zaokrouhleným psi 0.14.
- [7], DIN 743 Beiblatt 1:
  - příklad 4.1, osazení d = 42, D = 50, r = 5 mm: alpha 1.557 / 1.283, G' 0.542 / 0.23, n 1.036 / 1.024, beta 1.503 / 1.253,
    K2F, gamma_F, sigma_bFK 878.0, tau_tFK 482.7;
  - příklad 4.3: K1(R_e) 0.849 konstrukční oceli při d_eff = 122 mm.

Ručně, včetně odmítnutí:
- Zatěžovací případ 2 s větví kluzu v krutu; větev kluzu zatěžovacího případu 1; sigma_FK = K1(R_e) 1.2 1.05 R_e; S_F.
- Vzorce osazení; alpha drážky > alpha osazení; větší zaoblení alpha snižuje.
- Otvor: oslabený průřez, G', ohybový modul proti číselné integraci. Alpha na konci grafu v [9] (u = 0.3): 2.70 / 1.89 / 1.41
  (mez 0.02).
- beta(d_BK) drážky pro pero s přepočtem K3; hladká hřídel K = 1 / K2; K2F; gamma_F = 1 při zpevnění.

### Zdroje
1. DIN 743-1:2012-12 Tragfähigkeitsberechnung von Wellen und Achsen - Teil 1: Grundlagen. Beuth, Berlín. (norma nečtena)
   - Z textu vydání 2000 a z [8]: zatěžovací případy (Fall 1 sigma_mv stálé, Fall 2 sigma_mv / sigma_a stálé), K2F (tabulky 3, 4)
     a gamma_F (tabulka 2).
   - Řetězec reprodukují příklady [4], [6], [7].
2. DIN 743-2:2012-12 Teil 2: Formzahlen und Kerbwirkungszahlen. (norma nečtena)
   - Reprodukováno: vzorce alpha osazení podle [6] a [7]; phi, G', n, beta, K2 a K_F podle [4], [6], [7]. K1 (článek 6.2) podle
     [8].
   - Neověřeno, publikovaný příklad nebyl k dispozici: vzorce alpha drážky a zkušební hodnoty drážky pro pero a nalisování.
3. DIN 743-3:2012-12 Teil 3: Werkstoff-Festigkeitswerte. (nečteno)
   - K1 pro R_e konstrukční oceli reprodukuje [7] příklad 4.3.
   - K1 pro R_m konstrukční oceli (1 - 0.23 lg(d_eff / 100 mm)) je jen podle [8]. [7] příklad 4.3 uvádí 1 při d_eff = 122 mm,
     kde vzorec dává 0.980 (neověřeno).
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
   (hs-anhalt.de, čteno 22. 12. 2026): vzorce alpha a graf příčného otvoru, jmenovité napětí v ohybu z oslabeného
   průřezu. Oslabené průřezové moduly pro tah a krut jsou odvozeny stejně (v podkladu nejsou vytištěny).

## critical_speed

### Účel
Ohybové kritické otáčky hřídele, při kterých rotace budí ohybový vlastní tvar, a odstup provozních otáček `n` od rezonance.

| `model` | Hřídel |
|---|---|
| `uniform` (výchozí) | hladká hřídel mezi ložisky |
| `discs` | hřídel s kotouči (hmoty v polohách) |
| `spring_mass` | zadaná pružina a hmota |

### Metoda
Uzavřený vzorec hladké hřídele [1]; lambda je pi pro `simply_supported` (prostě uložená), 4.73004 pro `clamped` (vetknutá na obou
koncích) a 1.87510 pro `overhung` (letmá, konzola):

```
omega = lambda^2 / L^2 sqrt(E I / (rho A))      n_cr = 30 omega / pi
```

Nosníkový model, referenční hodnota n_cr modelů `uniform` a `discs`:
- kubické Hermitovy nosníkové prvky: 48 po hřídeli a uzly v kotoučích a v ložisku;
- konzistentní hmotnost hřídele, hmoty kotoučů v jejich uzlech, ložiska tuhá nebo jako radiální pružiny k_b;
- kritické otáčky z M v = (1 / omega^2) K v, takže funguje i nehmotná hřídel.

Odhady nosníkového modelu [2]:

```
Dunkerley (dolní):  1 / omega_D^2 = 1 / omega_hřídel^2 + suma m_i a_ii
Rayleigh (horní):   omega_R^2 = y^T f / (y^T M y)      y = K^-1 f
```

- Dunkerley, jen `discs`: a_ii je poddajnost v místě kotouče i (z K^-1 včetně pružin ložisek), omega_hřídel samotná hřídel. Dolní
  odhad podle Weylovy nerovnosti.
- Rayleigh: y je statický průhyb od tíhy f kotoučů a hřídele, je-li její hmotnost započtena. Horní odhad, protože jde
  o Rayleighův podíl nosníkového modelu.

Pružina a hmota: hmota visí na pružině hřídele k a pružině ložiska k_b v sérii, poddajnosti se tedy sčítají:

```
omega = sqrt(k_eff / m)      1 / k_eff = 1 / k + 1 / k_b
```

`k_bearing` je zde jedna pružina: pro hmotu uprostřed mezi dvěma stejnými ložisky zadejte součet obou tuhostí.

Řádek `resonance`: margin <= |n / n_i - 1| pro nejbližší kritické otáčky n_i nosníkového modelu (první a všechny do 2 n). Výchozí
`margin` 0.3 drží n / n_i pod 0.7 nebo nad 1.3.

### Proč tato volba
Dunkerley a Rayleigh, klasické ruční metody, kritické otáčky ohraničí. Nosníkový model dává hodnotu mezi nimi. Pokryje také
převislé konce a poddajná ložiska, pro která uzavřený vzorec neexistuje.

### Vnitřní postup
- Polohy kotoučů se měří od levého ložiska (letmá: od vetknutého konce), nejvýše L + `overhang`.
- `shaft_mass` (výchozí zapnuto) započte hmotnost hřídele v modelu `discs`.
- Tuhá ložiska bez převislého konce dávají také uzavřený vzorec samotné hřídele (`n_cr_shaft`).
- Výsledkem je i největší statický průhyb od tíhy (g = 9810 mm/s^2).
- Varování: blízko rezonance; nadkritický provoz (hřídel prochází n_cr při rozběhu a doběhu); průhyb, který mění znaménko
  (převislý konec), kde je Rayleigh hrubý horní odhad.
- Odmítnuto:
  - `uniform` s kotouči nebo bez d, `discs` bez kotouče, `spring_mass` bez hmoty;
  - kotouč za koncem hřídele nebo na tuhém ložisku (nepohybuje se);
  - `k_bearing` nebo `overhang` bez `simply_supported`; margin > 1.
- Nezahrnuto: gyroskopické momenty a rotační setrvačnost kotoučů (zvyšují kritické otáčky souběžné precese letmého kotouče),
  smykové deformace, tlumení, vazby v ložiskách, odstupňované hřídele (zadejte ekvivalentní `I`).

### Kontroly
Vlastní kontrola:
- Samotná hřídel s tuhými ložisky, bez převislého konce: nosníkový model = hodnota Euler-Bernoulli (1e-6).
- Dunkerley <= nosníkový model <= Rayleigh (1e-9).

### Ověření
`test_analytic_critical_speed.py`, včetně odmítnutí; rezonance s druhými kritickými otáčkami: `test_machine_revision.py`.

| Případ | Referenční hodnota | Mez |
|---|---|---|
| Hladká hřídel d 50, L 1000 mm (letmá 500 mm), tři uložení | uzavřený vzorec; Rayleigh nad ním | 1e-6 |
| Rayleigh s průhybem od vlastní tíhy, prostě uložená | sqrt(3024 / 31) / pi^2 = 1.000715 x přesná hodnota | 1e-7 |
| Jeden kotouč uprostřed, nehmotná hřídel, všechny tři metody | omega = sqrt(48 E I / (m L^3)) | 1e-9 |
| Totéž s pružinami ložisek | poddajnost L^3 / (48 E I) + 1 / (2 k_b) | 1e-9 |
| Dva kotouče, Dunkerley | ručně, a(x, x) = x^2 (L - x)^2 / (3 E I L) | 1e-8 |
| Dva kotouče; převislý konec s poddajnými ložisky | n_D < n_cr < n_R < n_cr2; varování | |
| Pružina a hmota | vzorec série ručně | |

`test_analytic_verification.py`:
- Hodnoty lambda jsou kořeny sin(l) = 0 a cos(l) cosh(l) = +-1 (1e-9).
- Příklad 7-5 z [4]: prostě uložená ocelová hřídel d = 1 in, rozpětí 31 in, kola 35 lbf v 7 in a 55 lbf ve 20 in, E = 30e6 psi,
  gamma = 0.282 lbf/in^3:

| Metoda | Vytištěno [rad/s] | Vytištěno [ot/min] | FEAB |
|---|---|---|---|
| Rayleigh, bez hmoty hřídele | 124.8 | 1192 | na poslední číslici |
| Dunkerley, bez hmoty hřídele | 120.3 | 1149 | 120.36 rad/s; příklad zaokrouhluje omega_11 a omega_22 |
| Nosníkový model, bez hmoty hřídele | | | 124.7 rad/s, mezi odhady |
| Samotná hřídel | 520.4 | 4970 | na poslední číslici |
| Dunkerley s hřídelí | 117.3 | 1120 | na poslední číslici |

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
Trvanlivost valivého ložiska při stálém radiálním a axiálním zatížení a stálých otáčkách podle ISO 281:2007 [1]: základní
trvanlivost L10 a modifikovaná trvanlivost L_nm (spolehlivost a1, mazání a znečištění a_ISO). Statická bezpečnost s0 je podle
ISO 76 [2].

### Metoda

```
P = X F_r + Y F_a        L10 = (C / P)^p [10^6 otáček]      L10h = 10^6 L10 / (60 n)      L_nm = a1 a_ISO L10
P0 = max(X0 F_r + Y0 F_a, F_r)      s0 = C0 / P0            p = 3 (kuličková), 10/3 (válečková, kuželíková, soudečková)
```

Součinitele podle `type`, s cot alpha = 1.5 / e:

| `type` | X, Y pro F_a / F_r <= e | X, Y nad e | X0, Y0 [2] |
|---|---|---|---|
| `deep_groove_ball` (kuličkové), jednořadé, normální vůle | 1, 0 | 0.56, Y z tabulky 3 | 0.6, 0.5 |
| `angular_contact_ball` (s kosoúhlým stykem), jednotlivé nebo tandem | 1, 0 | X, Y podle alpha | 0.5, Y0 podle alpha |
| `angular_contact_ball`, dvojice | 1, Y1 podle alpha | X2, Y2 podle alpha | 1, 2 Y0 |
| `self_aligning_ball` (naklápěcí kuličkové), dvouřadé | 1, 0.42 cot alpha | 0.65, 0.65 cot alpha (tabulka 3) | 1, 0.44 cot alpha |
| `spherical_roller` (soudečkové); `tapered_roller`, dvojice | 1, 0.45 cot alpha | 0.67, 0.67 cot alpha (tabulka 8) | 1, 0.44 cot alpha |
| `tapered_roller` (kuželíkové), jednotlivé nebo tandem | 1, 0 | 0.4, Y z katalogu | 0.5, 0.22 cot alpha |
| `cylindrical_roller` (válečkové) | 1, 0 | 0.92, Y zadané | 1, 0 |
| `thrust_ball` (axiální kuličkové, alpha = 90°) | P = F_a | | P0 = F_a |
| `thrust_spherical_roller` (axiální soudečkové) | P = F_a + X F_r | | P0 = F_a + X0 F_r |
| `ball`, `roller` (vlastní X, Y) | se zadaným e: 1, 0 | X, Y zadané | kuličkové 0.6, 0.5; válečkové zadané |

Zadané X0 nebo Y0 má přednost, stejně tak katalogové Y1, Y2 dvouřadého ložiska (SKF uvádí zaokrouhlené hodnoty pro každé ložisko).

Kuličkové ložisko, ISO 281 tabulka 3, lineární interpolace:

| f0 F_a / C0 | 0.172 | 0.345 | 0.689 | 1.03 | 1.38 | 2.07 | 3.45 | 5.17 | 6.89 |
|---|---|---|---|---|---|---|---|---|---|
| e | 0.19 | 0.22 | 0.26 | 0.28 | 0.30 | 0.34 | 0.38 | 0.42 | 0.44 |
| Y | 2.30 | 1.99 | 1.71 | 1.55 | 1.45 | 1.31 | 1.15 | 1.04 | 1.00 |

Ložisko s kosoúhlým stykem, ISO 281 tabulka 3 [1], Y0 podle ISO 76:

| alpha [°] | e | X | Y | Y1 | X2 | Y2 | Y0 |
|---|---|---|---|---|---|---|---|
| 15 | 0.38 ... 0.56 | 0.44 | 1.47 ... 1.00 | 1.65 ... 1.12 | 0.72 | 2.39 ... 1.63 | 0.46 |
| 20 | 0.57 | 0.43 | 1.00 | 1.09 | 0.70 | 1.63 | 0.42 |
| 25 | 0.68 | 0.41 | 0.87 | 0.92 | 0.67 | 1.41 | 0.38 |
| 30 | 0.80 | 0.39 | 0.76 | 0.78 | 0.63 | 1.24 | 0.33 |
| 35 | 0.95 | 0.37 | 0.66 | 0.66 | 0.60 | 1.07 | 0.29 |
| 40 | 1.14 | 0.35 | 0.57 | 0.55 | 0.57 | 0.93 | 0.26 |
| 45 | 1.34 | 0.33 | 0.50 | 0.47 | 0.54 | 0.81 | 0.22 |

- 15°: e a Y se interpolují podle f0 i F_a / C0 (0.178 ... 7.14), i = 1 pro jednotlivé ložisko, 2 pro dvojici.
- `arrangement` pro dvojici do O nebo do X je dvouřadé ložisko (ISO 281 5.2.2): zadejte C a C0 dvojice.

Válečkové ložisko: P = F_r (ISO 281: alpha = 0). Pro axiální sílu na vodicím ložisku s přírubami platí pravidlo SKF [7], do
F_a = 0.5 F_r (nad tím varování). Zadejte e a Y:
- e = 0.2, Y = 0.6 pro řady 10, 18, 19, 2, 3, 4;
- e = 0.3, Y = 0.4 pro řady 12, 20, 22, 23, 28, 29, 30, 39.

Axiální soudečkové ložisko, SKF [7], pro F_r <= 0.55 F_a:

| `series` | 292 | 293 (výchozí) | 294 |
|---|---|---|---|
| X | 1.1 | 1.2 | 1.3 |
| X0 | 2.5 | 2.7 | 2.9 |

Je to tvar ISO 281 tabulky 11 (X = tan alpha) a ISO 76 (2.3 tan alpha) při alpha asi 50°. SKF dovoluje 0.88 (F_a + X F_r), když
házení nenarušuje rozdělení zatížení. FEAB to nepoužívá (na straně bezpečnosti).

Součinitel spolehlivosti a1, ISO 281 tabulka 12 (`reliability`, výchozí 90 %):

| % | 90 | 95 | 96 | 97 | 98 | 99 | 99.2 | 99.4 | 99.6 | 99.8 | 99.9 | 99.92 | 99.94 | 99.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a1 | 1 | 0.64 | 0.55 | 0.47 | 0.37 | 0.25 | 0.22 | 0.19 | 0.16 | 0.12 | 0.093 | 0.087 | 0.08 | 0.077 |

Součinitel modifikace trvanlivosti: zadané `a_ISO` (výchozí 1), nebo s `C_u` a `e_C` podle rovnic ISO 281:2007:

```
a_ISO = 0.1 [1 - (c1 - c2 / kappa^x)^q (e_C C_u / P)^s]^-w <= 50
kappa = nu / nu1      nu1 = 45000 n^-0.83 d_m^-0.5 (n < 1000 1/min), 4500 n^-0.5 d_m^-0.5 (n >= 1000) [mm^2/s]
```

| Ložiska | c1 | q | s | w | c2, x: kappa v [0.1, 0.4) | [0.4, 1) | [1, 4] |
|---|---|---|---|---|---|---|---|
| Kuličková | 2.5671 | 0.83 | 1/3 | 9.3 | 2.2649, 0.054381 | 1.9987, 0.19087 | 1.9987, 0.071739 |
| Válečková, kuželíková, soudečková | 1.5859 | 1 | 0.4 | 9.185 | 1.3993, 0.054381 | 1.2348, 0.19087 | 1.2348, 0.071739 |

- `kappa` lze také zadat.
- Axiální kuličková ložiska používají e_C C_u / (3 P), axiální soudečková e_C C_u / (2.5 P) (rovnice (37)-(42)).

### Proč tato volba
ISO 281 je společný základ katalogů ložisek. S katalogovými C, C0, f0 a C_u souhlasí výsledky s nástroji výrobců, které používají
a_ISO. SKF používá vlastní a_SKF, který se liší.

### Vnitřní postup
- Řádky: `life` L_req <= L_nmh (je-li zadané `L_req`), `static` s0_min <= s0 (`s0_min` 1).
- kappa > 4 se bere jako 4 (varování).
- Další varování: f0 F_a / C0 mimo tabulku, F_a > 0.5 C0 (kuličkové), P > 0.5 C, a1 nad 99 % nebo a_ISO jiné než 1.

| Ložisko | Odmítnuto |
|---|---|
| Kuličkové; s kosoúhlým stykem 15° | F_a bez f0 |
| S kosoúhlým stykem | bez alpha |
| Kuželíkové, jednotlivé | bez e nebo Y |
| Soudečkové, naklápěcí, dvojice kuželíkových | bez e |
| Válečkové | F_a bez e a Y |
| Axiální kuličkové | radiální síla |
| Axiální soudečkové | F_r > 0.55 F_a |
| `roller` (vlastní X, Y) | bez X0 nebo Y0 |
| Všechna | žádné zatížení; spolehlivost mimo tabulku 12; C_u bez e_C nebo kappa (nebo nu, d_m, n); kappa < 0.1 (a_ISO není definováno) |

Nezahrnuto:
- proměnné spektrum zatížení a otáček, provozní vůle, teplotní součinitel;
- indukované axiální síly dvojice jednotlivých ložisek (s kosoúhlým stykem, kuželíková): nejdřív určete F_a každého ložiska;
- tabulka e_C: e_C je vstup.

### Kontroly
Vlastní kontrola: P zpět z trvanlivosti, C / L10^(1/p) = P (1e-9).

### Ověření
Ručně, včetně odmítnutí, `test_analytic_rolling_bearing.py`:
- 6309 (C = 55.3 kN, C0 = 31.5 kN), F_r = 10 kN, 3000 1/min: L10 = 5.53^3 = 169.1 * 10^6 otáček, L10h = 939.5 h, s0 = 3.15.
- Tabulka 3: řádek f0 F_a / C0 = 1.03 (e = 0.28, Y = 1.55, X = 0.56) s P a P0; v polovině mezi 1.03 a 1.38 je e = 0.29, Y = 1.50.
- a1 = 0.25 při 99 % a L_nmh = a1 a_ISO L10h.
- a_ISO podle obou řádků tabulky: spojité při kappa = 0.4 a 1 (1e-3), strop 50, roste s kappa a s e_C C_u / P.
- Každý `type`: s kosoúhlým stykem 15° (jednotlivé, a dvojice s i = 2), 25°, 40° (jednotlivé a dvojice); soudečkové 22220 E
  s e = 0.26 (Y1 = 2.6 jako v tabulce SKF); axiální soudečkové 293 a 294; a_ISO axiálních ložisek s 3 P a 2.5 P.

`test_analytic_verification.py`: tabulka 3 (kuličkové) a tabulka 12 se rovnají textu ISO 281:2007. Publikované příklady:

| Pramen | Ložisko a zatížení | Vytištěno; FEAB, když se liší |
|---|---|---|
| [4] příklady 2, 3 | 6308, F_r 3500 N, F_a 1000 N, 800 1/min, nu 20 mm^2/s, D_pw 65 mm, e_C 0.5, C_u 1850 N, 96 % | f0 F_a / C0 0.550, e 0.24, Y 1.82, nu1 21.7, kappa 0.92, e_C C_u / P 0.24, a_ISO 7.7 (7.67) |
| [4], totéž | trvanlivost; příklad násobí zaokrouhlené hodnoty | P 3780 N (3783), L10h 50 900 h (50 740), L4m 216 000 h (213 900) |
| [6] | 6206, C0 10.85 kN, F_r 4 kN, F_a 1.5 kN | 0.6 F_r + 0.5 F_a = 3.15 kN < F_r, tedy P0 4 kN, s0 2.7 |
| [6] | totéž, F_r 9 kN | s0 1.2 |
| [3] příklad 5 | soudečkové 24026, C0 815 kN, P0 500 kN | s0 1.63 |
| [7] příklad C.3 | dvojice 7312 BECBP do O, 40°, F_r 1.45 kN, F_a 11.5 kN, 3000 1/min | P = 0.57 F_r + 0.93 F_a = 11.52 kN, L10h 17 400 h |
| [4] aplikovaný příklad 4 | kuželíkové 30209 JR, e 0.40, Y 1.48, F_r 6800 N, F_a 3225 N | P 7493 N, L10 3140 * 10^6 otáček |
| [8] příklad 4 | 32908XU, Y 2.07, e 0.29, F_r 4.18 kN, F_a 1.45 kN | P 4.67 kN |
| [9] příklad 4 | soudečkové 23126CE4, F_r 45 kN, F_a 8 kN (pod e), Y 2.4 | P 64 200 N |

Přímka X0, Y0 pro F_a / F_r > 0.8 je podle [5]. Žádný katalogový příklad netiskne P0 při F_r + F_a: P0 druhů je ověřeno ručně
proti součinitelům ISO 76.

### Zdroje
1. ISO 281:2007 Rolling bearings - Dynamic load ratings and rating life. ISO, Ženeva. (tabulka 3, tabulka 12, rovnice
   a_ISO (31)-(36) a nu1 (28), (29) porovnány s textem; reprodukuje je [4]; nu1 také v katalogu NTN)
2. ISO 76:2006 Rolling bearings - Static load ratings. (text 2006 nečten; X0, Y0 druhů čteny v ukázkách ISO 76:1987
   tabulka 2 a ISO 76:1978 tabulky 1, 2 na standards.iteh.ai, P0 >= F_r podle [5])
3. SKF: General Catalogue 5000 E (2003), příklad 5 (s. 80-81, statická bezpečnost); katalog valivých ložisek SKF,
   oddíl „Volba velikosti ložiska“ (údaje 6309; znovu neověřeno).
4. JTEKT (Koyo): Bearing knowledge 5-7, příklady výpočtu trvanlivosti 2 a 3 (jtekt.co.jp, čteno 4. 12. 2026).
5. Tabulky statického ekvivalentního zatížení (čteno 4. 12. 2026):
   - SKF Rolling bearings PUB BU/P1 17000/1 EN (2018), s. 105-106, 254, 398-400: kuličkové P0 = 0.6 F_r + 0.5 F_a,
     P0 < F_r -> P0 = F_r; s kosoúhlým stykem 0.5 F_r + Y0 F_a; tabulky s0 7, 8;
   - NSK CAT. E728, tabulka 2 (X0, Y0 podle druhu ložiska a stykového úhlu);
   - NTN CAT. 2203/E, A-41 a záhlaví tabulky kuličkových ložisek;
   - Schaeffler TPI 165, s. 8 (P0 = F0r pro F0a / F0r <= 0.8);
   - JTEKT Bearing knowledge 5-5 (rovnice 5-40, 5-41).
6. FULI Bearings: Static vs dynamic load rating (blog fuli-bearings.com, čteno 4. 12. 2026), příklad 6206 (stránka
   prodejce ložisek; příklad výrobce, který skládá F_r a F_a, se nenašel).
7. SKF Rolling bearings PUB BU/P1 17000 EN (2018), čteno 4. 12. 2026:
   - s kosoúhlým stykem s. 398-400 (tabulka 10), kuželíková s. 680, válečková s. 509, naklápěcí kuličková s. 445,
     soudečková s. 784;
   - axiální kuličková s. 469, axiální soudečková s. 917, příklad C.3 s. 228-230.

   ISO 281:2007 tabulky 3, 8, 11 a rovnice (37)-(42) čteny v kopii normy.
8. NTN CAT. 2203/E, Bearing load calculation, s. A-44, příklad 4 (ntnglobal.com, čteno 4. 12. 2026).
9. NSK CAT. E1103, s. A054-A055, příklady 4 a 5 (čteno 4. 12. 2026).
