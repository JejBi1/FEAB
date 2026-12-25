# Analýzy: rámy

Rámy a příhradové konstrukce z uzlů, prutů a průřezů, bez sítě: statika, vlastní frekvence a lineární vzpěr.
Co znamená výchozí hodnota „povinné“: [analýzy: statika](analyses_statics.md).

## frame_static

### Účel
Posuvy uzlů, reakce, průběhy N, V, T a M a krajní normálové napětí rámů a příhradových konstrukcí.

### Metoda
Přesný prostorový Timošenkův prutový prvek [1]; lokální x = osa prutu, y a z = hlavní osy průřezu:

```
osově EA/L      krut GJ/L (J = Saint-Venantova konstanta)
ohyb v rovinách xy a xz, v každé   phi = 12 EI / (G A_s L^2)
```

- Jeden prvek na přímý prut je přesný pro uzlová zatížení, lineární spojitá zatížení a teplotu.
- Ekvivalentní zatížení lineárního q: integrál N^T q dx s Timošenkovými tvarovými funkcemi (3 Gaussovy body, přesné do stupně 5).
- Klouby (uvolněné koncové síly): statická kondenzace K* = K_rr - K_rc K_cc^-1 K_cr.
- Průběhy plynou analyticky z koncových sil: N a V kvadratické, M kubický, posuvy do stupně 5. Vzorkují se rovnoměrně
  a navíc v každém místě s V = 0.

### Proč tato volba
- Přesný prvek nepotřebuje dělení: soustava je malá a průběhy jsou přesné.
- Smyková deformace je ve výchozím stavu zahrnuta (`Frame.shear`); A_s = nekonečno dává Eulerův-Bernoulliho prut.

### Vnitřní postup
- Nastavení: `samples` 21 na prut; nad 150 prutů nejvýše 11, nad 600 nejvýše 7.
- Osy průřezu: bez `up` míří z podle globální osy Z. Prut do 18 stupňů od svislice (|x_z| >= 0.95) bere globální X.
  **Když prut tuto mez překročí, průřez se otočí: u skloněných sloupů zadejte `up`.**
- Smykové plochy: [shear_areas](analytic_members.md#shear_areas) [2]. Střed smyku = těžiště, bez deplanace.
- Oblouky: tětivy nejvýše `arc_angle` (výchozí 2 stupně), nejméně 8 (chyba O(h^2)).
- Krut uvolněný na konci oblouku se kondenzuje v krajní tětivě, i když se podél oblouku mění. Největší krut čtvrtkruhu se
  s tětivami po 2 stupních liší o 8 %, po 0.5 stupně o 2 %.
- Přímé pruty bez krutu (příhradové, uvolněný krut) mají J = 0. Otáčení jejich vnitřních uzlů kolem osy prutu brání
  pružina; řešení nemění.
- Teplota: osové přetvoření alpha dT, křivost alpha dT_g / h (h = výška obrysu průřezu).
- Jeden rozklad rslab ve float64 pro všechny stavy, zpřesnění do 1e-14 (nejvýše 5 kroků).

### Kontroly
- Rovnováha sil a momentů s přesně integrovaným zatížením: nerovnováha nad 1e-6 je chyba. Měřítko je nejméně
  1e-9 max(EA), síla poměrného přetvoření 1e-9. Uzlové reziduum se uvádí (`node_residual`).
- Mechanismus: chyba s jeho uzlem. Tři kroky inverzní iterace s K + 1e-8 diag(K) najdou největší volný pohyb.
- Uzel, který nic nedrží, zatížení uzlu bez prutu, uvolněné síly, které se vylučují: chyba s názvem.

### Ověření
| Případ (`tests/test_frame_cases.py`) | Mez |
|---|---|
| F1 konzola se smykem a krutem; F2 prostý nosník | 1e-9 |
| F3 portálový rám (deformační metoda) | 1e-5 |
| F4 čtvrtkruhový oblouk proti Castiglianovi | 2e-4 (tětivy 0.5 stupně), 2e-3 (2 stupně) |
| F5 příhrada; F6 Gerberův nosník; F10 natočený průřez, rotační pružina; F11 rovnováha uzlů v prostoru | 1e-10 |
| F14 teplota | 1e-12 |

`tests/test_frame.py`: tuhost = energie deformace (1e-11), jádro tuhých pohybů, kloub (3qL/8 na 1e-12), hlášení mechanismu.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, New York, 1968 (dotisk Dover 1985).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012.

## frame_modal

### Účel
Vlastní frekvence a vlastní tvary rámu.

### Metoda
K phi = lambda M phi s konzistentní Timošenkovou hmotností [1]: posuv rho A, rotační setrvačnost rho I, krut rho (I_y + I_z).
4 Gaussovy body ji integrují přesně do stupně 7. Jeden prvek není pro hmotnost přesný (chyba O(h^2)), proto se přímé pruty
dělí na `segments` prvků.

### Proč tato volba
Řešič vlastních čísel z `modal` Sturmovým počtem dokazuje, že žádný tvar nechybí ([řešiče: arpack](solvers.md#arpack)) [2].

### Vnitřní postup
- Nastavení: `modes` 10, `segments` 8. Hustý LAPACK do 900 volných stupňů volnosti, nad nimi ARPACK.
- Faktory účasti, efektivní hmotnosti, celková hmotnost a pravidlo pro tuhé tvary: jako u [modal](analyses_dynamics.md#modal).
- Rám bez podpor a pružin je volné těleso: o 6 tvarů více, posun 1e-6 min(K_ii / M_ii). Měřítko tuhých tvarů
  max(K_ii / M_ii) nezahrnuje pružiny proti otáčení.

### Kontroly
- Reziduum každé pružné dvojice, úplnost Sturmovým počtem.
- Mechanismus podepřeného rámu (s jeho uzlem), materiál průřezu bez hustoty: chyba.

### Ověření
| Případ | Mez |
|---|---|
| F7 prostý nosník: ohybové tvary 1, 2, 3 (měkká osa); tuhá osa; krut | 1e-4, 1e-3, 5e-3; 5e-4; 3e-3 |
| F12 krut: chyba s 8 prvky / chyba s 16 | 4.0 +- 5 % (druhý řád) |
| Timošenkova frekvence prostého nosníku (`tests/test_frame.py`) | 2e-4 |

F7 a F12: `tests/test_frame_cases.py`.

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968.
2. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.

## frame_buckling

### Účel
Lineární vzpěr: součinitele kritického zatížení jednoho referenčního zatěžovacího stavu a tvary vybočení.
**Bez imperfekcí, plasticity, deplanace a klopení: pruty posuďte také podle EN 1993-1-1, 6.3 [3].**

### Metoda
```
(K + lambda K_G) phi = 0        K_G = integrál N(x) N_v'^T N_v' dx      N > 0 v tahu
```

- K_G [1] používá Timošenkovy funkce (3 Gaussovy body); ty zahrnují Engesserovu korekci na smyk [2].
- K_G tlačeného prutu je záporná. FEAB řeší B phi = nu K phi, B = -K_G, lambda = 1/nu, od největšího nu.
- Sturmův počet pro K + sigma K_G dává počet součinitelů v intervalu (0, sigma).

### Proč tato volba
- Vlastní geometrická tuhost se společným řešičem vlastních čísel dává dokázanou sadu nejnižších součinitelů.
- MYSTRAN jako kontrola neslouží: u prostorových rámů s ohybově-zkrutnými tvary nekonvergoval.

### Vnitřní postup
- Nastavení: `modes` 4, `segments` 8, `torsion` 0 (1 přidá k Saint-Venantovu krutu člen N (I_y + I_z) / (A L)).
- Právě jeden zatěžovací stav, referenční zatížení; nejprve proběhne jeho statika.
- Hustý LAPACK do 900 volných stupňů volnosti, nad nimi ARPACK.
- Uvádí se jen lambda > 0; lambda < 0 znamená obrácené zatížení. Tvary mají max |posuv| = 1.

### Kontroly
- Žádný tlačený prut (N < -1e-12 max |N|), žádný kladný součinitel: chyba.
- Reziduum každé dvojice.

### Ověření
| Případ (`tests/test_frame_cases.py`) | Mez |
|---|---|
| F13 Euler, beta = 1 (4 / 8 prvků) a beta = 2 (2 / 4 prvky) | 1e-3 / 1e-4 |
| F13 Euler, beta = 0.699 (20.19 EI/L^2) | 5e-4 |
| F9, F13 s Engesserovou korekcí | 2e-4 |

### Zdroje
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (geometrická tuhost).
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (oddíl 2.17, vliv posouvající síly na kritické zatížení).
3. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1: Obecná pravidla a pravidla pro pozemní stavby, článek 6.3.
