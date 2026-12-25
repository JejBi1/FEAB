# Kalkulátory: průřezy, nosníky, pruty

Kalkulátor dá v milisekundách výsledek jednoho prutu z uzavřených vzorců, bez sítě. Příkaz `calculator_kinds` vypíše
kalkulátory a jejich vstupy, `calculate` jeden spustí. Další kalkulátory:
- šrouby, skupiny šroubů, svary, desky: [analytic_joints](analytic_joints.md);
- únavová životnost: modul [feab-fatigue](../../../modules/feab-fatigue/docs/fatigue_life_cs.md);
- strojní součásti (`press_fit`, `helical_spring`, `bonded_lap`, `snap_fit`, `friction`, `key_spline`, `pin`, `rivet`, `flange`,
  `hardness`, `shaft`, `critical_speed`, `rolling_bearing`): modul [feab-machine](../../../modules/feab-machine/docs/cs.md).

Každý výsledek má stejný tvar:

| Pole | Obsah |
|---|---|
| `results`, `units` | hodnoty a jejich jednotky |
| `method`, `validity` | vzorce, předpoklady, meze metody |
| `warnings` | co je v tomto případu rizikové |
| `checks` | řádky s `key` (pro programy), `title`, `demand`, `limit`, `utilization`; `counts` false = jen informativní |
| `self_check` | kontrolní výpočty s `value`, `limit`, `ok` |
| `ok` | pravdivé, jen když projde každá vlastní kontrola; o využití neříká nic |

Jednotky: mm, N, MPa, N mm. Znaménka přímých nosníků: x doprava, zatížení a průhyb w kladné dolů, M kladný pro tah dole,
reakce kladné nahoru.

## section

### Účel
Průřezové charakteristiky a hmotnost na délku profilu EN nebo parametrického tvaru v hlavních osách: y silná, z slabá,
počátek v těžišti.

### Metoda
Zadejte `profile` ([profile_data](#profile_data)), nebo `shape` (`rect`, `circle`, `tube`, `rhs`, `i`, `tee`, `channel`, `angle`,
nebo `sheet_channel` pro U ohýbaný z plechu) s rozměry `dims`.

- Dvojose symetrické tvary: uzavřené vzorce. U, L, T a jednoose symetrický svařovaný I: integrace obrysu Greenovou větou,
  přesná pro mnohoúhelník.
- Hlavní osy: alpha = 0.5 atan2(-2 I_yz, I_y0 - I_z0), Iy a Iz z Mohrovy kružnice.
- Plastický modul: W_pl = 2 integrál_{z >= c} z dA, c je osa půlící plochu, obrys se ořízne v c [5].
- Výsečový moment I_w: t_f b^3 (h - t_f)^2 / 24 pro průřez I, tenkostěnně pro U, L, T.
- Hmotnost na délku: A rho 1e6 [kg/m], `density` je ve výchozím stavu 7.85e-9 t/mm^3 (ocel).

| Průřez | Moment tuhosti v krutu I_t |
|---|---|
| obdélník | Saint-Venantova řada [4], 50 členů |
| válcovaný I | 2/3 (b - 0.63 t_f) t_f^3 + h_w t_w^3 / 3 + 2 alpha D^4 (spoje) [3] |
| L, U, T | pásy podle Roarka [1] plus člen spoje |
| `sheet_channel` | L t^3 / 3 (tenkostěnně) |
| RHS, SHS | t^3 h_p / 3 + 2 K A_h, příloha EN 10219-2 [6] |

Méně přesné: W_t otevřeného tvaru je nominální, I_t / t_max. Proti MKP je I_w průřezu U do +-8 %, střed smyku U, L, T do 3-7 %.

### Proč tato volba
Uzavřené vzorce jsou přesné a rychlé; integrace obrysu je kontroluje. Řešič průřezu metodou konečných prvků by potřeboval
vlastní síťovač a standardní tvary ho nepotřebují.

### Vnitřní postup
- Zaoblené rohy: 32 úseků na čtvrtkruh (chyba plochy pod 1e-5). W_pl kruhu: mnohoúhelník s 1024 body.
- Člen spoje u L, U, T je kubická náhrada v rho = r / t pro tabulku tau = t_w / t_f. Je kalibrovaná podle MKP programu
  sectionproperties 3.10 [7] (tri6, síť t^2/25; chyba náhrady pod 1e-3 t^4).

### Kontroly
- Vlastní kontrola: A, Iy, Iz, W_pl,y, W_pl,z ze vzorce proti obrysu téhož tvaru (2e-4); Iz <= Iy; A_v <= A; všechny moduly
  kladné.
- Odmítnuto: neznámý tvar nebo rozměr (zpráva vypíše známé); jednoose symetrický I se zaoblením.

### Ověření
`tests/test_analytic_sections.py`, katalogové tabulky ArcelorMittal a EN 10219-2 / 10210-2:

| Případ | Mez |
|---|---|
| tabulky: A, Iy, Iz / I_t / hmotnost | 1 % / 3 % / 1.2 % |
| tabulky: I_w, W_pl,y, W_pl,z, W_el,y, A_v,z | 1 % |
| uzavřené vzorce proti obrysu | 2e-4 |
| obdélník v krutu, Timoshenko a Goodier: J / W_t | 2e-3 / 4e-3 |
| obrys kruhů: A, I / W_pl | 1e-14 / 1e-4 |
| IPE 200: A / hmotnost 22.36 kg/m (`tests/test_analytic_calculators.py`) | 1e-4 / 1e-3 |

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
   čtverce (0.1406 a^4, 0.208 a^3), přibližný vzorec obdélníku a tenkostěnné otevřené průřezy. Shodují se s FEAB.

## profile_data

### Účel
Tabulky rozměrů válcovaných a dutých profilů EN, `feab/analytic/data/profiles_en.json`.

### Metoda
Soubor obsahuje jen rozměry; všechny charakteristiky z nich počítá [section](#section).

| Řada | Řádky | Norma |
|---|---|---|
| IPE | 18 | EN 10365:2017 |
| HEA, HEB, HEM | 24, 19, 19 | EN 10365:2017 (dříve Euronorm 53-62) |
| UPE | 14 | EN 10365:2017 (DIN 1026-2), rovnoběžné pásnice |
| UPN | 16 | EN 10365:2017 (DIN 1026-1), sklon vnitřní plochy pásnice 8 % (h <= 300) / 5 % (h > 300) |
| L rovnoramenné, L nerovnoramenné | 41, 27 | EN 10056-1:2017, r2 = r1 / 2 |
| CHS | 87 | EN 10219-2 / EN 10210-2 |
| SHS, RHS | 67, 41 | EN 10219-2:2019 tvarované za studena; dokončené za tepla (přípona HF) podle EN 10210-2:2019 od velikosti 40 |

- Názvy: „IPE 200“, „HE 200 B“, „U 200“ (= UPN), „L 50x5“, „CHS 60.3x4“, „SHS 100x5 HF“. Přijímá se „×“, „*“, „Ø“,
  desetinná čárka a chybějící mezery.
- CHS, SHS nebo RHS mimo řadu se počítá ze svých rozměrů s poznámkou v `source`.
- Průřez I, U nebo L musí být v tabulkách: jeho poloměry zaoblení jinak nejsou známy.

### Proč tato volba
Rozměry jsou údaje norem. Spočtené charakteristiky souhlasí s katalogem asi na 1 % a pro všechny řady platí jedna metoda.

### Vnitřní postup
- Poloměry rohů dutých profilů tvarovaných za studena: r_o = 2t (t <= 6), 2.5t (t <= 10), jinak 3t; r_i = r_o - t. Dokončené
  za tepla: r_o = 1.5t, r_i = t.
- UPN: tloušťka pásnice t_f je v b/2 (h <= 300) nebo ve středu přesahu (h > 300), jako v DIN 1026-1.
- Poloměry nerovnoramenných úhelníků jsou méně jisté (vliv na A pod 0.5 %).

### Kontroly
Test vyžaduje normu u každé řady.

### Ověření
`tests/test_analytic_sections.py`: katalogové hodnoty jako u [section](#section) a plochy celých řad.

### Zdroje
1. EN 10365:2017 Za tepla válcované ocelové profily U, I a H - Rozměry a hmotnosti.
2. EN 10056-1:2017 Rovnoramenné a nerovnoramenné úhelníky z konstrukční oceli - Část 1: Rozměry.
3. EN 10219-2:2019 Svařované duté profily tvarované za studena - Část 2: Mezní úchylky, rozměry a průřezové charakteristiky.
4. EN 10210-2:2019 Duté profily z ocelí dokončené za tepla - Část 2: Mezní úchylky, rozměry a průřezové charakteristiky.
5. DIN 1026-1 a DIN 1026-2, za tepla válcované profily U (se sklonem a s rovnoběžnými pásnicemi). (vydání neověřena)
6. ArcelorMittal: Sections and Merchant Bars, katalog výrobků (referenční hodnoty testů). (neověřeno)
7. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 296-297 (ČSN 42 5553 IPE; ČSN 42 5570 U se sklonem
   pásnic 8 %): A, J_x, J_y, W_x a W_y profilů IPE 80, 200, 360 a U 80, 100, 200, 300 se shodují s hodnotami, které FEAB
   počítá ze svých rozměrů, do 0.6 % (kniha uvádí 3 platná místa; kontrola 29. 11. 2026).

## shear_areas

### Účel
Průřez má dvě různé smykové plochy:
- A_v pro smykovou únosnost (`Av_y`, `Av_z`);
- A_s pro smykovou tuhost, Timošenkovu deformaci (`As_y`, `As_z`).

### Metoda
A_v podle EN 1993-1-1:2005, 6.2.6(3), s eta = 1.0 (na bezpečné straně) [1]:

| Tvar | A_v podél výšky z |
|---|---|
| válcovaný I | A - 2 b t_f + (t_w + 2r) t_f, nejméně eta h_w t_w |
| válcovaný U | A - 2 b t_f + (t_w + r) t_f |
| svařovaný I, U ohýbaný z plechu | h_w t_w |
| válcovaný T; svařovaný T | 0.9 (A - b t_f); (h - t_f) t_w |
| L | h t |
| RHS | A h / (b + h) |
| trubka; plný | 2A / pi; A |

Podél šířky y: I a U A - h_w t_w, T b t_f, L b t, RHS A b / (b + h).

A_s je pružná hodnota, kde existuje uzavřený tvar: obdélník 5/6 A, kruh 0.9 A, trubka k A podle Cowpera [2] s nu = 0.3 (ne
s nu materiálu):

```
k = 6 (1 + nu)(1 + m^2)^2 / ((7 + 6 nu)(1 + m^2)^2 + (20 + 12 nu) m^2)        m = d / D
```

Tuhost bere A_s, nebo A_v u tvarů bez A_s:
- rámy: 5/6 A, když je hodnota nulová; nekonečno se `shear` false (Euler-Bernoulli);
- `column`, `ring`: nejprve zadaná `A_s`; 5/6 A, když je známá jen plocha;
- `beam`: nejprve zadaná `A_s`; s `I` místo průřezu je `A_s` povinná.

### Proč tato volba
- A_v je plastická plocha únosnosti, ne tuhost. Pro tenkou kruhovou trubku je A_v = 0.637 A, pružná hodnota je ale 0.53 A.
- Pro tenkostěnné I, U a RHS je plocha stojiny A_v obvyklou náhradou smykové tuhosti.

### Vnitřní postup
Nesymetrické tvary v natočených hlavních osách berou pro obě osy min(A_v,y, A_v,z) (přiblížení).

### Kontroly
Vlastní kontrola `section`: A_v <= A.

### Ověření
- `tests/test_analytic_sections.py`: RHS, kruh a trubka.
- `tests/test_frame_cases.py`: konzola a prostý nosník s těmito smykovými plochami v referenci (1e-9).

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1, článek 6.2.6(3).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. ArcelorMittal: Resistance to transverse force tables (Blue Book). https://orangebook.arcelormittal.com/node/168

## torsion_section

### Účel
Saint-Venantův krut průřezu: moment tuhosti v krutu I_t, průřezový modul v krutu W_t, největší smykové napětí a jeho místo,
zkroucení a smykové toky uzavřených tenkostěnných průřezů.

### Metoda
`T` je krouticí moment; `G` a `length` dají zkroucení theta = T / (G I_t), phi = theta L.

| Tvar | I_t | Největší smykové napětí |
|---|---|---|
| `circle` [1] | pi d^4 / 32 | T / W_t, W_t = pi d^3 / 16 |
| `tube` [1] | pi (D^4 - d^4) / 32 | T / W_t, W_t = I_t / (D/2) |
| `ellipse`, poloosy a >= b [1] | pi a^3 b^3 / (a^2 + b^2) | 2 T / (pi a b^2), na koncích vedlejší osy |
| `open`, pásy L x t | součet L t^3 / 3 | T t / I_t |
| `closed`, jedna komora | 4 A^2 / (integrál ds / t) | q / t, q = T / (2 A) |

`rectangle` a >= b, n liché, největší napětí uprostřed delších stran [1]:

```
I_t = a b^3 / 3 [1 - 192 b / (pi^5 a) součet tanh(n pi a / 2b) / n^5]
tau_max = T b / I_t [1 - 8 / pi^2 součet 1 / (n^2 cosh(n pi a / 2b))]
```

Otevřený pás má `free_ends` 0, 1 nebo 2 pro korekci konců podle Roarka [2] (0 = žádná).

`closed` s více komorami (Bredt-Batho) [3]: zadejte plochy uvnitř střednic stěn a pro každou stěnu její délku, tloušťku
a komory po obou stranách (0 = vnějšek):

```
součet (q_i - q_j) s / t = 2 A_i G theta        pro každou komoru i
T = součet 2 A_i q_i,   I_t = T / (G theta)
```

Napětí tenkých stěn je střední hodnota po tloušťce. Nezahrnuto, a výsledek to uvádí: špičky napětí ve vnitřních rozích a ve
stycích, bráněná deplanace.

### Proč tato volba
Řada i uzavřené vzorce jsou v rámci Saint-Venantovy teorie přesné. Rovnice Bredta a Batha dávají smykový tok v každé stěně
vícekomorové skříně.

### Vnitřní postup
Řada obdélníku má ve výchozím stavu 200 lichých členů (`terms`). Program ji porovná s dvojnásobným počtem.

### Kontroly
Vlastní kontrola:
- kruh: I_t = Iy + Iz (1e-14); elipsa a obdélník: I_t <= Iy + Iz;
- obdélník: n proti 2n členům (I_t 1e-9, W_t 1e-8) a přibližný vzorec podle Roarka (5e-3);
- trubka: Bredtova / přesná hodnota = 1 / (1 + (t / 2 r_m)^2) (1e-12);
- otevřený: korekce konců I_t jen zmenší;
- uzavřený: rovnice komor, T = součet 2 A q, jedna komora I_t = 4 A^2 / integrál ds/t (1e-12).

Varování: pás s L < 10 t; trubka s t / D >= 0.1 (I_t je přesný, Bredt je jen porovnání).

Odmítnuto: stěna trubky >= D/2, chybné číslo komory, komora bez stěn, komory, které se navenek neuzavřou.

### Ověření
`tests/test_analytic_torsion.py`:

| Případ | Odchylka nebo mez |
|---|---|
| obdélník, h/b = 1, 1.5, 2, 3, 5, 10, proti Timoshenkovi a Goodierovi a Strojnickým tabulkám s. 38 (I_t je tam gamma); čtverec 0.208 / 0.1406 | 6e-4 |
| obdélník proti `section` (50 členů) | 1.2e-7 |
| tenký pás | limita 1 - 0.630 b/a |
| trubka proti `section` | 1e-12 |
| skříň 100 x 50, stěny 4 / 2 | 4 A^2 / integrál ds/t |
| čtvercová skříň proti RHS ze `section`, který přičítá t^3 h_p / 3 | -0.48 % |
| dvě stejné komory | střední stěnou neteče žádný tok |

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
   (0.1406 a^4, 0.208 a^3), obdélník a b^3 [1/3 - 0.21 b/a (1 - b^4 / (12 a^4))] (stejný vzorec jako kontrola podle Roarka
   ve FEAB), uzavřený skříňový průřez (Bredt) a tenkostěnné otevřené průřezy (I_t = 1/3 sum t^3 b, W_t = sum t^3 b /
   (3 t_max)). Vše se shoduje s FEAB (kontrola 29. 11. 2026).

## beam

### Účel
Nosník o jednom poli s konstantní EI: reakce, V, M, natočení a průhyb s extrémy.

### Metoda
- Konce `left`, `right`: free (volný, V = M = 0), pinned (kloub, w = M = 0, výchozí), fixed (vetknutí, w = phi = 0), guided
  (posuvné vetknutí, phi = V = 0).
- `inner`: kloubové podpory uvnitř pole. `settlement`: pokles, jedna hodnota na podporu zleva.
- Tuhost: `I`, nebo `section` s `axis` (y = silná osa).
- Zatížení: `force` (síla), `moment` (M skočí o +C), `distributed` (lineární od hodnoty v x do `value_end` v `end`; část za
  koncem nosníku se ořízne).

Macaulayovy funkce [2]: každé zatížení je člen m <x - a>^k / k! momentu M(x). Malá lineární soustava okrajových podmínek dá V,
M, phi, w v x = 0 a reakce vnitřních podpor (Roark, tabulka 8.1 [1]).

`shear` true (výchozí false) dá Timošenkův nosník [3] se [smykovou plochou](#shear_areas) A_s, a pokud není zadané `G`, s
G = E / (2 (1 + nu)), nu 0.3:

```
EI phi' = -M,   w' = phi + V / (G A_s)
```

### Proč tato volba
Uzavřené řešení je přesné pro libovolnou kombinaci osamělých sil, momentů a lineárních spojitých zatížení.

### Vnitřní postup
- Průběhy: 201 bodů, polohy zatížení a v každém skoku V nebo M obě limity.
- Extrémy M, phi a w se zpřesní 4 koly po 33 bodech.

### Kontroly
- Vlastní kontrola na 1e-9 měřítka zatížení: rovnováha sil, rovnováha momentů k x = 0, w v každé podpoře = její pokles,
  phi = 0 ve vetknutí.
- Varování: EI / (G A_s L^2) nad 0.1 (malá štíhlost, velký smykový člen).
- Odmítnuto: mechanismus (tolerance hodnosti 1e-10 největší položky), zatížení nebo vnitřní podpora mimo nosník, `end` <= x,
  chybný počet poklesů.

### Ověření
`tests/test_analytic_beams.py`:

| Případ | Mez |
|---|---|
| prostý nosník, konzola, oboustranné vetknutí, vetknutí s kloubem; osamělé, rovnoměrné a trojúhelníkové zatížení, proti vzorcům z příruček | 1e-12 |
| superpozice | 1e-11 |
| Timošenkův nosník proti vzorcům / proti řešení diferenciální rovnice | 1e-12 / 1e-7 |

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (tabulka 8.1).
2. W. H. Macaulay: A note on the deflection of beams. Messenger of Mathematics 48, 129-130, 1919. (strany po 129 neověřeny)
3. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
4. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 44-45: reakce, momenty, koncová natočení a průhyby
   konzol a prostých nosníků (osamělá síla, spojité zatížení, koncový moment). FEAB se shoduje na 1e-15 (kontrola
   29. 11. 2026). Hodnota y_max = 0.0642 M l^2 / EI v x = 0.422 l pro koncový moment je v knize zaokrouhlená (přesně
   1 / (9 sqrt 3) = 0.06415 v 0.4226 l).
5. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 438-443, tabulka 5.3: stejné případy a nosník vetknutý
   s kloubem a koncovým momentem (R = 1.5 M_0 / l, w_max = M_0 l^2 / (27 EJ), phi_A = M_0 l / (4 EJ)). FEAB se shoduje.

## continuous_beam

### Účel
Nosník o více polích, také s převislými konci: momenty nad podporami, reakce, průběhy.

### Metoda
1. Clapeyronova rovnice tří momentů [1] dá momenty nad podporami (`support_moments`): natočení je spojité nad každou vnitřní
   podporou a nulové ve vetknutém konci.
2. Každé pole je pak prostý nosník se svými dvěma momenty nad podporami, řešený jako [beam](#beam).
3. Převislý konec je konzola v podpoře, posunutá poklesem a natočením této podpory.

- `I` je jedna hodnota, nebo jedna na pole; převislý konec bere hodnotu sousedního pole.
- x zatížení začíná na levém konci včetně převislého konce. Osamělá síla nebo moment přesně nad podporou přejde do ní.
- Krajní podpory: kloub nebo vetknutí; převislý konec jen s kloubem.
- Smyková deformace není zahrnuta (Euler-Bernoulli).

### Proč tato volba
Rovnice je pro Eulerovy-Bernoulliho nosníky přesná a má pro n polí jen n + 1 neznámých momentů nad podporami.

### Vnitřní postup
101 bodů na úsek.

### Kontroly
Vlastní kontrola jako u [beam](#beam) (1e-9).

### Ověření
`tests/test_analytic_beams.py`:

| Případ | Mez |
|---|---|
| dvě a tři pole, rovnoměrné zatížení: -qL^2/8, -qL^2/10 | 1e-12 |
| proti Macaulayovu řešení `beam` | 1e-9 |
| EI po polích: poklesy / natočení ve vetknutí | 1e-9 / 1e-12 |

Převislý konec a vetknutí: `tests/test_analytic_calculators.py`.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012.
2. S. P. Timoshenko: Strength of Materials, Part I, 3. vydání. Van Nostrand, 1955 (rovnice tří momentů). (kniha
   nepřečtena; výsledky potvrzuje [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 442-443, tabulka 5.3: dvě stejná pole se spojitým
   zatížením obou polí nebo jednoho pole a se silou ve středu obou polí nebo jednoho pole. Reakce, moment nad podporou
   a M_max se shodují s FEAB na všechna vytištěná místa (například R_B = 1.25 q l, M_B = -0.125 q l^2, kontrola
   29. 11. 2026). Průhyby v knize jsou o 0 až 4 % menší než maxima FEAB: pro spojité zatížení obou polí kniha uvádí
   průhyb uprostřed pole 0.00520 q l^4 / EJ = q l^4 / (192 EJ); maximum je 0.005416 q l^4 / EI v 0.4215 l od krajní podpory.

## curved_beam

### Účel
Napětí v prutu zakřiveném ve své rovině od momentu M a osové síly N (Winkler-Bach).

### Metoda
Vstup: průřez, poloměr těžiště `R` nebo poloměr vnitřního vlákna `r_inner` a `radial` (`+z`, `-z`, `+y`, `-y`; výchozí `+z`),
osa průřezu, která míří od středu křivosti. N > 0 je tah, M > 0 zvětšuje křivost [1, 2]:

```
sigma(r) = N / A + M (r - r_n) / (A e r)
r_n = A / integrál dA / r,   e = R - r_n
```

Program počítá e ve tvaru, který zůstane přesný i pro R / h -> nekonečno:

```
Q = integrál (r - R)^2 / r dA,   integrál dA / r = A / R + Q / R^2,   e = R Q / (A R + Q)
```

Výsledky: sigma_i a sigma_o ve vnitřním a vnějším vlákně, hodnoty přímého prutu a součinitele K_i, K_o.

**Tenké pásnice nebo stěny (I, U, T, L, trubka, RHS) s R / h < 20: výsledek není na bezpečné straně.** Radiální síla ohýbá
pásnice napříč prutu (Bleich), což Winkler-Bach nemá. Skutečné napětí může být několikrát větší. Program varuje; díl ověřte
pomocí MKP.

### Proč tato volba
- Winkler-Bach je standardní výsledek pro silně zakřivené pruty. Vzorec přímého prutu podhodnocuje napětí na vnitřní straně.
- Šířka se bere z celého obrysu s otvory. Trubka braná jako plný kruh by dala +7 % ve vnitřním a -6 % ve vnějším vlákně.

### Vnitřní postup
Integrály používají šestnáctibodové Gaussovo pravidlo na pásech širokých nejvýše r / 2, takže 1/r se integruje na zaokrouhlení.

### Kontroly
- Vlastní kontrola pravidlem středních bodů s 20 000 body: plocha 1e-5, neutrální osa 1e-5 výšky h, výslednice N a M z napětí
  1e-4 měřítka zatížení.
- Varování: R / h > 10, stačí vzorec přímého prutu.

### Ověření
`tests/test_analytic_curved.py`, trubka v `tests/test_analytic_calculators.py`:

| Případ | Hodnota | Mez |
|---|---|---|
| obdélník, Roark | K_i = 1.52, K_o = 0.73 | 0.005 |
| r_n proti uzavřeným tvarům | | 1e-12 |
| velký poloměr: e = I / (A R) | | 1e-7 |
| trubka 60 x 3, R = 100 | K_i = 1.2046, K_o = 0.8575 (plný kruh 1.2885 / 0.8092) | 1e-4 |

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (kapitola 9, zakřivené pruty).
2. A. P. Boresi, R. J. Schmidt: Advanced Mechanics of Materials, 6. vydání. Wiley, 2003 (zakřivené pruty). (kniha
   nepřečtena; součinitele K_i souhlasí s diagramem [3])
3. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 446-447: sigma_max = k M e / J, rovnice (47), k z diagramu
   na obrázku 5.24 (průřezy I, obdélníky, kruhy a trubky v závislosti na 2c/R). Odečteno z diagramu (29. 11. 2026):
   obdélník 2c/R = 1.0: k = 1.5, 2c/R = 1.5: k = 2.3; plný kruh 2c/R = 1.0: k = 1.6. FEAB K_i: 1.523, 2.273, 1.616.
   Shoda je v přesnosti odečtu z diagramu (asi 0.05).

## beam_torsion

### Účel
Nosník nebo hřídel v ohybu a krutu, například mezi ložisky s ozubenými koly nebo řemenicemi: průběhy M a T, napětí,
rozhodující průřez, průhyb, zkroucení a posudek k mezi kluzu.

Vrubové součinitele zde nejsou: pro únavu hřídele s osazením, drážkou nebo perem použijte kalkulátor `shaft` (DIN 743).

### Metoda
Ohyb: podpory a zatížení jako u [beam](#beam), kolem osy průřezu `axis` (výchozí y). Krut: krouticí momenty T_i v x_i, kladné
kolem +x. `twist_held` je konec, který drží zkroucení: left (výchozí), right nebo both.

```
T(x) = -T_A - součet T_i vlevo od x
left:   T_A = -součet T_i          right: T_B = -součet T_i
both:   T_A = -součet T_i (L - x_i) / L        z phi(L) = 0, konstantní G I_t [1]
```

Napětí v x a zkroucení od drženého konce:

```
sigma_b = |M| / W_el,   tau_t = |T| / W_t,   phi = integrál T / (G I_t) dx
von Mises:  sigma_eq = sqrt(sigma_b^2 + 3 tau_t^2)    kruhový hřídel M_eq = sqrt(M^2 + 0.75 T^2)
Tresca:     sigma_eq = sqrt(sigma_b^2 + 4 tau_t^2)    kruhový hřídel M_eq = sqrt(M^2 + T^2)        [2]
```

- `criterion`: von_mises (výchozí) nebo tresca. `E` je ve výchozím stavu 210000 MPa.
- `Re` přidá posudek sigma_eq <= Re / `safety` (1.5) a výsledek `safety_factor`.
- V průřezu, který není kruhový, působí největší napětí od ohybu a od krutu v různých bodech. Jejich složení je na bezpečné
  straně a výsledek to uvádí.
- Smykové napětí od V se zanedbává (štíhlý prut).

### Proč tato volba
Teorie nosníku a Saint-Venantův krut jsou pro štíhlý prizmatický prut přesné. Na povrchu kruhového průřezu působí obě napětí
ve stejném bodě.

### Vnitřní postup
Napětí se počítají v bodech průběhů nosníku a po obou stranách každého krouticího momentu.

### Kontroly
- Vlastní kontrola: rovnováha nosníku; T_A + T_B + součet T_i = 0 (1e-9); při držení na obou koncích phi(L) = 0 (1e-6
  největšího zkroucení).
- Varování: průřez není kruhový; žádný krouticí moment.
- Odmítnuto: krouticí moment mimo prut.

### Ověření
`tests/test_beam_torsion.py`, proti ručním hodnotám:
- kruhový hřídel se silou a krouticím momentem: M = F a b / L, tau = 16 T / (pi d^3), sigma_eq podle von Misese a Trescy;
- držené oba konce: T_A = -T (L - a) / L;
- zkroucení: T a / (G I_t).

### Zdroje
1. S. P. Timoshenko: Strength of Materials, Part I, 3rd edition. Van Nostrand, 1955, kapitola IX (krut, staticky neurčité
   hřídele). (číslo kapitoly neověřeno)
2. Leinveber J., Vávra P.: Strojnické tabulky, 6. vydání, Albra, Úvaly 2017 (kombinace ohybu a krutu, redukované napětí
   podle HMH a podle největšího smykového napětí). (strana neověřena)

## column

### Účel
Vzpěr tlačeného prutu:
- pružná (Eulerova) síla F_cr;
- návrhová únosnost N_b,Rd ocelového prutu podle EN 1993-1-1: zadejte `curve` a `fy`;
- kritické napětí podle oblasti (Euler, Tetmajer, krátký prut) jako v českých příručkách [3, 4], pro strojní součásti
  a materiály bez křivky EN: zadejte `tetmajer`.

### Metoda
Euler se vzpěrnou délkou L_cr = beta L a Engesserova korekce na smyk (volitelně) [2]:

```
F_cr = pi^2 E I / (beta L)^2        se smykem: F_cr / (1 + F_cr / (G A_s))
```

| `case` | fixed-free (vetknutí, volný konec) | pinned-pinned (klouby, výchozí) | fixed-pinned (vetknutí, kloub) | fixed-fixed (vetknutí) |
|---|---|---|---|---|
| beta | 2 | 1 | pi / 4.4934 = 0.699 | 0.5 |

Zadané `beta` tabulku nahradí. S průřezem a bez zadané osy se bere slabší osa.

EN 1993-1-1, 6.3.1.2 [1], `gamma_M1` ve výchozím stavu 1.0:

```
lambda_rel = sqrt(A f_y / F_cr)
Phi = 0.5 (1 + alpha (lambda_rel - 0.2) + lambda_rel^2)
chi = 1 / (Phi + sqrt(Phi^2 - lambda_rel^2)) <= 1        chi = 1 pro lambda_rel <= 0.2
N_b,Rd = chi A f_y / gamma_M1
```

| `curve` (tabulka 6.1) | a0 | a | b | c | d |
|---|---|---|---|---|---|
| alpha | 0.13 | 0.21 | 0.34 | 0.49 | 0.76 |

**Otevřené průřezy (L, T, U) s `curve`: vybočení zkroucením a prostorový vzpěr (EN 1993-1-1, 6.3.1.4) se nekontrolují, takže
N_b,Rd krátkého prutu může být příliš velká.** Program varuje.

Oblasti [3, 4], lambda = L_cr / i, F_k = sigma_k A, `safety` = F_k / N_Ed:

| Štíhlost | Oblast | sigma_k |
|---|---|---|
| lambda >= lambda_p | Euler | F_cr / A |
| lambda_0 <= lambda < lambda_p | Tetmajer | a - b lambda + c lambda^2; nad f_y: krátký prut, f_y |
| lambda < lambda_0 | krátký prut | f_y |

Materiály ze Strojnických tabulek s. 37 [3] (a, b, c v MPa; lambda_p = horní mez rozsahu platnosti; lambda_0 = „kontrola na
prostý tlak pro lambda menší než“; výchozí f_y = dolní mez rozsahu R_e v knize):

| `tetmajer` | Řádek knihy | a | b | c | lambda_0 | lambda_p | výchozí f_y |
|---|---|---|---|---|---|---|---|
| steel_11373 | Ocel 11 373 | 289 | 0.82 | 0 | 60 | 100 | 200 |
| steel_11500 | Ocel 11 500 | 335 | 0.62 | 0 | 60 | 100 | 260 |
| steel_class17 | Ocel tř. 17 | 589 | 3.82 | 0 | 22 | 86 | 380 |
| grey_cast_iron | Litina | 776 | 12 | 0.053 | 0 | 80 | - |
| softwood | Dřevo jehličnaté, rovnoběžně s vlákny | 29.3 | 0.194 | 0 | 0 | 100 | - |
| hardwood | Dřevo bukové a dubové, rovnoběžně s vlákny | 37.5 | 0.275 | 0 | 0 | 100 | - |

Jiné materiály: `tetmajer` „custom“ s tet_a, tet_b, tet_c, lambda_0 a s lambda_p nebo sigma_p
(lambda_p = pi sqrt(E / sigma_p)).

### Proč tato volba
Euler se vzpěrnými délkami je učebnicový výsledek a křivky chi jsou návrhové pravidlo pro ocelové pruty. Pod mezí úměrnosti
je Eulerova síla příliš velká; příručky [3, 4] tam používají Tetmajerovu přímku, krátké empirické pravidlo.

### Vnitřní postup
- Křivky chi platí jen pro ocelové pruty; uvádí to `validity`.
- 4.493409457909064 je první kořen rovnice tan x = x.
- Oblasti jen přidají výsledky; výsledky Euler a EN se nezmění. V Eulerově oblasti obsahuje F_k Engesserovu korekci, když je
  zapnutá.
- Strana 50 v [3] tabulku opakuje s „776 - 12 lambda - 0.053 lambda^2“ pro litinu, s ocelí „11 423“ místo 11 373 a s
  „legovaná ocel 22 až 86“. FEAB používá s. 37: znaménko + dává sigma_k(80) = 155.2 MPa = Euler s E = 100.6 GPa. Znaménko -
  dává záporné napětí.

### Kontroly
- Řádky N_Ed <= F_cr (bez křivky) a N_Ed <= F_k jsou jen informativní (`counts` false): F_cr a F_k nejsou návrhové únosnosti.
  Knihy berou pro F_k bezpečnost 1.5 až 4.
- Vlastní kontrola (1e-12): F_cr,Euler L_cr^2 / (pi^2 E I) = 1; chi^2 lambda_rel^2 - 2 Phi chi + 1 = 0.
- Varování: sigma_cr > f_y, prut zplastizuje dřív, než pružně vybočí.
- Varování: skok mezi dvěma oblastmi nad 2 %:

```
jump_lambda_p = sigma_Tetmajer(lambda_p) / sigma_Euler(lambda_p) - 1
jump_lambda_0 = sigma_Tetmajer(lambda_0) / f_y - 1
```

Odmítnuto s `tetmajer`:
- chybí plocha; lambda_0 > 0 bez f_y; vlastní pole spolu s materiálem z knihy;
- custom: chybí součinitel, zadáno obojí nebo nic z lambda_p a sigma_p, lambda_0 >= lambda_p, přímka není mezi lambda_0
  a lambda_p kladná a klesající.

### Ověření

| Případ | Výsledek | Mez |
|---|---|---|
| Eulerova síla; beta pro vetknutí a kloub 0.6992 | | 1e-14; 1e-4 |
| tyč d 40, ocel 11 373, lambda 80 / 50 / 120 | Tetmajer 223.4 / krátký 235 / Euler 143.93 MPa | 1e-12 |
| totéž bez `tetmajer` | výsledky Euler a EN shodné bit po bitu | |
| litina, lambda 40 | 380.8 MPa | |

Testy: `tests/test_analytic_beams.py` (první řádek), `tests/test_analytic_calculators.py` (také HEB 200 kolem z, odmítnutí).
Knihy k tabulce řešený příklad nemají.

Skoky se součiniteli z knihy (v lambda_0 je přímka ocelí nad rozsahem meze kluzu, rozhoduje f_y):

| Materiál | V lambda_p | V lambda_0, výchozí f_y |
|---|---|---|
| 11 373, E = 210 GPa | -0.13 % | +19.9 % |
| 11 500 | +31.7 % (přímka odpovídá E = 277 GPa) | +14.5 % |
| tř. 17 | -7.1 % | +32.9 % |
| litina, E = 100 GPa | +0.64 % | |
| měkké; tvrdé dřevo, E = 10 GPa | +0.31 %; +1.3 % | |

### Zdroje
1. EN 1993-1-1:2005 Eurokód 3: Navrhování ocelových konstrukcí - Část 1-1: Obecná pravidla a pravidla pro pozemní stavby, článek 6.3.1 a tabulka 6.1.
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2. vydání. McGraw-Hill, 1961 (oddíl 2.17).
3. J. Leinveber, P. Vávra: Strojnické tabulky, 6. vydání. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, s. 36 (Eulerova tabulka: l_0 = 2 l, l, l / sqrt 2, l / 2;
   platnost sigma_kr < sigma_u), s. 37 (rovnice Tetmajera-Jasinského pro nepružný vzpěr: tabulka součinitelů výše) a s. 50
   (mezní štíhlost lambda_m, tatáž tabulka znovu).
4. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 455, rovnice (56) až (59) a obrázek 5.29 (l_red = 2 l, l,
   0.7 l, 0.5 l; Tetmajer sigma_kr = a - b lambda pro lambda < lambda_m).
   Kontrola s knihami (29. 11. 2026): beta = 2, 1 a 0.5 se shodují přesně. Pro vetknutí s kloubem knihy používají přibližnou
   hodnotu 0.7 [4] nebo 1 / sqrt 2 [3] (F_kr = 2 pi^2 E I / l^2). FEAB používá přesnou hodnotu 0.6992; jeho F_cr je o 2.3 %
   větší než 2 pi^2 E I / l^2. Knihy omezují Eulerův vzorec na sigma_cr pod mezí úměrnosti sigma_u a pod lambda_m používají
   Tetmajerův vzorec. FEAB má oblasti jako volbu (`tetmajer`). Tabulka 5.7 z [4] (tištěné s. 456 až 457) v dostupném skenu
   není; součinitele jsou z [3].

## ring

### Účel
Uzavřený tenký prstenec stlačený dvěma protilehlými silami F: změny průměru a ohybové momenty.

### Metoda
Castigliano na čtvrtině; moment v místě síly plyne z nulového natočení na ose symetrie (Roark, tabulka 9.2, případ 1 [1]).
F > 0 prstenec stlačuje, M > 0 zvětšuje křivost, dD < 0 je kratší průměr. Jen ohyb:

```
v místě síly:   M_load = -F R / pi              dD_load = -(pi/4 - 2/pi) F R^3 / EI
o 90 stupňů:    M_side = F R (1/2 - 1/pi)       dD_perp = (2/pi - 1/2) F R^3 / EI       N = -F/2
```

Volby `axial` a `shear` přidají svou energii. Potřebují průřez nebo `A`.

### Proč tato volba
Staticky neurčitý prstenec má uzavřené řešení. Energetická metoda přidá členy osové síly a smyku bez nových vzorců.

### Vnitřní postup
Gaussovo-Legendreovo pravidlo s 64 body na čtvrtině; celý prstenec jsou čtyři čtvrtiny.

### Kontroly
Vlastní kontrola: M_side - M_load - F R / 2 = 0 (1e-12); bez `axial` a `shear` také dD_load a M_load proti uzavřeným tvarům
(1e-10).

### Ověření
`tests/test_analytic_curved.py`: Roarkovy součinitele 0.1488 / 0.1366 na 2e-4, uzavřené tvary na 1e-12, prstenec = dva oblouky
na 1e-12.

### Zdroje
1. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8. vydání. McGraw-Hill, 2012 (tabulka 9.2).
2. S. Černoch: Strojně technická příručka, díl 1, 12. vydání. SNTL, Praha, 1968, s. 448, tabulka 5.4: M_A = -0.3183 F r a M_B = +0.1817 F r
   (hodnoty FEAB -1/pi a 1/2 - 1/pi), radiální posuvy -0.0745 a +0.0685 F r^3 / EJ. FEAB dává -0.0744 a +0.0683 (polovina
   dD). Obecný vzorec téže tabulky pro n stejných sil dává s n = 2 přesně hodnoty FEAB, obě čísla tabulky jsou tedy
   zaokrouhlená (kontrola 29. 11. 2026).

## natural_frequency

### Účel
Rychlé vlastní frekvence jednoduchých prvků, například pro kontrolu požadavku nosné rakety na tuhost dřív, než existuje model
MKP. Požadovanou frekvenci `f_required` zadáte vy: program žádná data nosičů nemá.

### Metoda

| `model` | Okrajové podmínky |
|---|---|
| `beam` (ohyb) | konce free, pinned, fixed, guided (výchozí fixed - free) |
| `bar` (podélné kmitání) | konce fixed nebo free |
| `circular_plate` | okraj vetknutý (výchozí) nebo prostě uložený |
| `rect_plate` | prosté uložení |
| `spring_mass`, `dunkerley` | hmota na pružině; dílčí frekvence f_i |

- `modes` je ve výchozím stavu 3 (1 až 50), nu 0.3.
- Hmota M na pravém konci: nosník s koncem free nebo guided, prut s koncem free. Moment setrvačnosti J: nosník s pravým koncem
  free nebo pinned.

Nosník (Euler-Bernoulli) [1], xi = x / L. Determinant okrajové matice 4 x 4 je ve vlastních číslech lambda_i nulový:

```
w = A cos(lambda xi) + B sin(lambda xi) + C e^(-lambda xi) + D e^(-lambda (1 - xi))
f_i = lambda_i^2 / (2 pi L^2) sqrt(E I / m)
hmota: EI w''' = -M omega^2 w        moment setrvačnosti: EI w'' = J omega^2 w'
```

Prut v podélném kmitání [1]:

```
u = A cos(beta xi) + B sin(beta xi),   f_i = beta_i / (2 pi L) sqrt(E A / m)
hmota: EA u'(L) = M omega^2 u(L)
```

Desky [1, 2] a soustavy [1]:

```
kruhová deska:      f = l^2 / (2 pi a^2) sqrt(D / (rho t))
  vetknutí          J_n(l) I_n+1(l) + I_n(l) J_n+1(l) = 0
  prosté uložení    J_n+1/J_n + I_n+1/I_n = 2 l / (1 - nu)
obdélníková deska:  f_mn = pi / 2 ((m/a)^2 + (n/b)^2) sqrt(D / (rho t))
hmota na pružině:   f = sqrt(k / m) / (2 pi)
Dunkerley:          1 / f^2 = součet 1 / f_i^2        dolní odhad
```

Efektivní hmota pro posuv základny; u kruhové desky jen osově souměrných tvarů:

```
(integrál m w dx + M w(L))^2 / zobecněná hmota
obdélníková deska: 64 / (m^2 n^2 pi^4) celkové hmoty, lichá m a n
```

Posudek: f_required <= f_1, MS = f_1 / f_required - 1.

- Tvary tuhého tělesa (frekvence 0) se neuvádějí; výsledek dá varování.
- Tvary kruhové desky s n >= 1 uzlovými průměry jsou dvojnásobné; seznam uvádí každý jednou. `lambda` je pak l^2.
- Hmota na prutu s vetknutým levým koncem přidá horní odhad `f_rayleigh`, v ohybu také dolní odhad `f_dunkerley`.

### Proč tato volba
Přesné řešení rovnic nosníku a desky je levné a jeden determinant pokryje všechna uložení i hmotu na konci. Efektivní hmota
říká, kolik hmoty vlastní tvar pohne; to požadavek nosiče používá.

### Vnitřní postup
- Kořeny nosníku: hledání po kroku 0.01 od lambda = 0.05, potom Brentova metoda (1e-14). Pro těžkou hmotu nebo velký moment
  setrvačnosti začíná hledání pod dolním odhadem podle Dunkerleyho, takže první kořen neunikne.
- Báze s e^(-lambda xi) a e^(-lambda (1 - xi)) zůstává omezená, vyšší tvary tedy neztrácejí přesnost.
- Kruhová deska: rodiny n = 0, 1, 2 ... se přidávají, dokud nejnižší kořen další rodiny není nad posledním vypsaným tvarem,
  takže vypsané tvary jsou nejnižší.

### Kontroly
Vlastní kontrola:
- nosník: poměr singulárních čísel okrajové matice v kořenech (1e-8), hmotová ortogonalita tvarů včetně hmoty a momentu
  setrvačnosti na konci (1e-5), lambda_1 proti Blevinsovi (1e-8);
- konzola s hmotou: Dunkerley <= f_1 <= Rayleigh; prut s hmotou: beta tan beta = m L / M;
- kruhová deska: vetknutí l^2 = 10.2158 (1e-5), prosté uložení moment na okraji M_r(a) = 0 (1e-9), efektivní hmoty <= celková
  hmota;
- obdélníková deska: efektivní hmoty všech tvarů = celková hmota (1e-2);
- Dunkerley: f <= min f_i.

Varování: L / i < 20 (smyk a rotační setrvačnost nejsou zahrnuty); t / rozpětí > 0.1 (tlustá deska).

### Ověření
`tests/test_analytic_frequencies.py`:

| Případ | Mez |
|---|---|
| lambda_1..3 osmi uložení, Blevins, tabulka 8-1 | 1e-8 |
| konzola: efektivní hmoty 0.6131 a 0.1883 z m L | 2e-4 |
| hmota M = m L: lambda_1 = 1.24792 | 2e-5 |
| velmi těžká hmota: lambda_1 | 1e-8 |
| prut s hmotou: beta = 0.86033 | |
| kruhová deska, vetknutí: l^2 = 10.2158, 21.260, 34.877, 39.771; prosté uložení (nu 0.3): 4.935, 13.898 | 2e-3 |
| kruhová deska: 150 osově souměrných tvarů nese 0.995 hmoty | |
| konzola IPE 200, L = 4 m, proti `frame_modal`: 4.0439 a 4.0442 Hz | změřeno -7e-5 (rám má rotační setrvačnost) |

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
Převod mezi mírami tlumení: odezvové analýzy berou zeta, eta nebo Rayleighovo tlumení, zkušební protokoly udávají Q nebo šířku
pásma.

### Metoda
Zadejte právě jednu hodnotu, nebo dva Rayleighovy body. Výsledek má všechny míry, nebo alpha [1/s] a beta [s].

| Míra | Vztah k poměrnému útlumu zeta |
|---|---|
| ztrátový součinitel eta | zeta = eta / 2 |
| zesílení Q | zeta = 1 / (2 Q) |
| šířka pásma polovičního výkonu f1 až f2 u f_n | zeta = (f2 - f1) / (2 f_n), malé tlumení |
| logaritmický dekrement delta | delta = 2 pi zeta / sqrt(1 - zeta^2) |
| Rayleigh, body (f1, zeta1) a (f2, zeta2) | zeta(w) = alpha / (2 w) + beta w / 2 |

### Proč tato volba
Všechny míry se převádějí na jednom místě. Odezvové analýzy potřebují jen tři.

### Vnitřní postup
`feab/analytic/damping.py`.

### Kontroly
- Vlastní kontrola: logaritmický dekrement zpět na zeta, oba Rayleighovy body (1e-12).
- Odmítnuto: žádná nebo více než jedna hodnota, zeta >= 1, stejné Rayleighovy frekvence.

### Ověření
`tests/test_analytic_damping.py`: všech pět vstupů zeta = 0.02 dá Q = 25; dvojice Rayleighových bodů.

### Zdroje
1. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998.
