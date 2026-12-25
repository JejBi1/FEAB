# Analýzy: rámy

Rámové typy nepotřebují síť. Co znamená výchozí hodnota „povinné“: [analýzy: statika](analyses_statics.md).

## frame_static

### Účel
Statika rámů a příhradových konstrukcí bez sítě: posuvy uzlů, reakce, průběhy N, V, T, M a krajní normálové napětí.

### Metoda
Přesný prostorový Timošenkův prutový prvek [1] (lokální x = osa prutu, y a z = hlavní osy průřezu):
osově EA/L, krut GJ/L (J = Saint-Venantova konstanta), ohyb v rovinách xy a xz nezávisle s
phi = 12 EI / (G A_s L^2). Jeden prvek na přímý prut je přesný pro uzlová zatížení, lineární spojitá zatížení a teplotu.
Ekvivalentní zatížení lineárního q: integrál N^T q dx s Timošenkovými tvarovými funkcemi (3 Gaussovy body, přesné do stupně 5).
Klouby (uvolněné koncové síly): statická kondenzace K* = K_rr - K_rc K_cc^-1 K_cr.
Průběhy plynou analyticky z koncových sil (N, V kvadratické, M kubický, posuvy do stupně 5), vzorkované rovnoměrně a navíc v každém V = 0.

### Proč tato volba
- Přesný prvek nepotřebuje dělení, takže soustava je malá a průběhy jsou přesné.
- Smyková deformace je ve výchozím stavu zahrnuta (`Frame.shear`); A_s = nekonečno dává Eulerův-Bernoulliho prut.

### Vnitřní postup
- Nastavení: `samples` 21 na prut (méně pro rámy nad 150 nebo 600 prutů: 11 nebo 7).
- Smykové plochy: [analytika: shear_areas](analytic_members.md#shear_areas). Střed smyku = těžiště, bez deplanace.
- Oblouky: tětivy nejvýše `arc_angle` (výchozí 2 stupně), nejméně 8 úseků (chyba O(h^2)).
- Osa z průřezu bez zadaného `up` je globální Z; prut do 18 stupňů od svislice (|x_z| >= 0,95) bere globální X, průřez se
  tedy při překročení této meze otočí. U skloněných sloupů proto zadejte `up`.
- Uvolněný krut na konci oblouku se kondenzuje v krajním prvku jako kloub (krut se podél oblouku mění s ohybem). Krajní prvek je
  tětiva, chyba proto klesá s délkou úseku: čtvrtkruh po 2 stupních má největší krut o 8 % jiný, po 0,5 stupně o 2 %.
- Přímé pruty bez krutu (příhradové, uvolněný krut) mají J = 0; jejich vnitřní uzly dostanou pružinu ve směru osy prutu
  s největší rotační tuhostí, takže otáčení kolem osy má tuhost (`_spin_penalty`). Řešení se nezmění.
- Teplota: osově alpha dT a křivost alpha dT_g / h (h = výška obrysu průřezu).
- Jeden rozklad rslab ve float64 pro všechny stavy, zpřesnění do 1e-14 (nejvýše 5 kroků).
- Mechanismus se hlásí se svým uzlem: tři kroky inverzní iterace s K + 1e-8 diag(K) najdou největší volný pohyb.

### Kontroly
- Globální rovnováha sil a momentů s přesně integrovaným zatížením: nerovnováha nad 1e-6 je chyba. Měřítko má dolní mez
  1e-9 max(EA) (síla poměrné deformace 1e-9).
- Uzlové reziduum volných posuvů se hlásí (`node_residual`).
- Uzel, který nic nedrží, zatížení uzlu, který nenese žádný prut, uvolněné síly, které se vylučují: chyba s názvem.

### Ověření
`tests/test_frame_cases.py`: F1 konzola se smykem a krutem s 1e-9; F2 prostý nosník s 1e-9; F3 portálový rám (metoda deformační) s 1e-5;
F4 čtvrtkruhový oblouk proti Castiglianovi 2e-4 (tětivy 0,5 stupně) a 2e-3 (2 stupně); F5 příhrada s 1e-10; F6 Gerberův nosník 1e-10;
F10 natočený průřez a rotační pružina 1e-10; F11 rovnováha uzlů prostorového rámu 1e-10; F14 teplota 1e-12.
`tests/test_frame.py`: tuhost = energie deformace (rtol 1e-11), jádro tuhých pohybů, kondenzace kloubu (3qL/8 s 1e-12), hlášení mechanismu.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, New York, 1968 (dotisk Dover 1985).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012.

## frame_modal

### Účel
Vlastní frekvence rámu.

### Metoda
K phi = lambda M phi s konzistentní Timošenkovou hmotou: posuv rho A, rotační setrvačnost rho I, krut rho (I_y + I_z),
integrováno 4 Gaussovými body (přesné do stupně 7). Hmota na jednom prvku není přesná (chyba O(h^2)), proto se přímé pruty
dělí na `segments` prvků. Řešič vlastních čísel je stejný jako u `modal` ([řešiče: arpack](solvers.md#arpack)).

### Proč tato volba
Stejný ovladač jako u `modal` dává úplnost dokázanou Sturmovým počtem i pro rámy (starší kód FEA Studia používal prosté `eigsh`).

### Vnitřní postup
- Nastavení: `modes` 10, `segments` 8. Hustý LAPACK do 900 volných stupňů volnosti.
- Podepřený rám se nejprve rozloží: mechanismus se hlásí se svým uzlem.
- Rám bez podpor a pružin je volné těleso: o 6 tvarů více, posun 1e-6 min(K_ii / M_ii), tuhý tvar při
  lambda < 1e-8 max(K_ii / M_ii) matice bez pružin proti otáčení.
- Participace, efektivní hmoty a celková hmota jako u `modal` (volné stupně volnosti, rotace kolem počátku).

### Kontroly
Reziduum každé pružné dvojice, úplnost podle Sturma, hustota každého materiálu průřezu.

### Ověření
- `tests/test_frame_cases.py::test_f7_natural_frequencies_of_a_simple_beam`: 1e-4, 1e-3, 5e-3 pro první tři ohybové tvary; krut 3e-3.
- `tests/test_frame_cases.py::test_f12_torsional_frequency_converges_with_order_two`: poměr chyb 4,0 +- 5 % mezi 8 a 16 prvky.
- `tests/test_frame.py::test_modal_simply_supported_timoshenko_and_buckling_euler`: Timošenkova frekvence s 2e-4.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968.
2. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.

## frame_buckling

### Účel
Lineární vzpěr rámu: součinitele kritického zatížení jednoho referenčního zatěžovacího stavu a tvary vybočení.

### Metoda
(K + lambda K_G) phi = 0. K_G = integrál N(x) N_v'^T N_v' dx s Timošenkovými funkcemi (3 Gaussovy body), N kladné v tahu.
Tlačený prut má záporné K_G, takže ovladač řeší K phi = lambda B phi s B = -K_G jako
B phi = nu K phi, lambda = 1/nu, největší nu první. Sturmův počet čte inerci K + sigma K_G: počet jejích záporných
pivotů je počet součinitelů zatížení v (0, sigma). Timošenkovy funkce automaticky dávají Engesserovu korekci na smyk [2].

### Proč tato volba
- Vlastní geometrická tuhost nad společným ovladačem vlastních čísel dává dokázanou sadu nejnižších součinitelů.
- Starší kontrola FEA Studia programem MYSTRAN u prostorových rámů s ohybově-zkrutnými tvary nekonvergovala.

### Vnitřní postup
- Nastavení: `modes` 4, `segments` 8, `torsion` 0 (1 přidá člen N (I_y + I_z) / (A L) Saint-Venantova krutu).
- Právě jeden zatěžovací stav (referenční zatížení); nejprve proběhne jeho statika.
- Hlásí se jen lambda > 0; lambda < 0 by obrátilo zatížení.
- Tvary se normují na max |posuv| = 1.
- Meze: lineární (bez imperfekcí, bez plasticity), bez deplanace, bez klopení. Pruty posuďte také podle EN 1993-1-1, 6.3.

### Kontroly
Žádný tlačený prut (N < -1e-12 max |N|): chyba. Žádný kladný součinitel: chyba. Reziduum každé dvojice.

### Ověření
- `tests/test_frame_cases.py::test_f13_column_buckling`: Euler beta = 1, 2, 0,699 (20,19 EI/L^2) a Engesser, 1e-3 až 1e-4 podle dělení.
- `tests/test_frame_cases.py::test_f9_buckling_euler_with_engesser`: 2e-4.
- `tests/test_frame.py::test_buckling_without_compression_is_an_error`.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (geometrická tuhost).
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (oddíl 2.17, vliv posouvající síly na kritické zatížení).
3. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1: Obecná pravidla a pravidla pro pozemní stavby, článek 6.3.
