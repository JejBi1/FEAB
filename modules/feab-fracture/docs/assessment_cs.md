# crack_assessment

## Účel
Inženýrské posouzení trhliny v místě vyřešeného statického modelu způsobem BS 7910 a API 579-1 část 9. Pracuje s napětím přes
stěnu a odpovídá na tři otázky:
- je trhlina přípustná (diagram posouzení porušení, FAD);
- jak velká smí být (kritická velikost);
- za kolik cyklů k ní doroste (Parisův růst).

Na trhlinu jsou dva nástroje; oba potřebují vyřešenou analýzu `static` se sítí tet10:

| | `crack_assessment` | [`stress_intensity`](cs.md) |
|---|---|---|
| Trhlina | zadání, v síti není | součást sítě, rovné čelo |
| K | příručkové řešení z tabulky níže | J-integrál z řešení MKP |
| Výsledek | FAD, kritická velikost, životnost | J, K_I, K_II, K_III podél čela |
| Kdy použít | tvary a meze tabulky, napětí ve stěně blízké membráně + ohybu | jiná geometrie, kombinovaný mód, strmé napětí (vrub) |

Pole zadání a výchozí hodnoty: [nástroje modulu](tools_cs.md#posouzení-trhliny-bs-7910-fad-paris).

## Metoda
- Jednotky: délky v mm, napětí v MPa, K v MPa sqrt(m).
- Trhlina: a = hloubka, c = poloviční délka na povrchu, l = 2c.
- Těleso: t = tloušťka stěny, W = `width` (0 = široká deska), Ri = vnitřní poloměr, D = průměr tyče.

Napětí: [path_results](../../../docs/methods/cs/results.md#path_results) linearizuje úsečku od `start` (povrch s trhlinou) do
`end` (protější povrch). Otevírací napětí n.sigma.n membránového a ohybového tenzoru dává sigma_m a sigma_b. n je největší hlavní
směr napříč dráhou, nebo `normal`.

Těleso `geometry` a trhlina `crack` vyberou řešení (`feab_fracture/solutions.py`):

| těleso / trhlina | vstup | řešení K | referenční napětí | platnost (jinak chyba) |
|---|---|---|---|---|
| deska / povrchová (`surface`) | a, c, `width` | Newman-Raju [1], konečná šířka; volitelně M_k paty svaru [15] | příloha P [8] | 0 < a/c <= 2, a < 0.8 t |
| deska / vnitřní (`embedded`) | a (poloviční výška), c, `d` (střed pod `start`, 0 = střed stěny) | [13] K4, K5 | [13] L7 | a/c <= 1, 2a/t <= 0.5, a/d <= 0.9 k bližšímu povrchu |
| deska / rohová (`corner`) | a (podél dráhy), c (podél povrchu) | Newman-Raju [14] rovnice 37-52 | příloha P, povrchová vada | 0.2 <= a/c <= 2, a < 0.8 t, c/W < 0.5 |
| deska / průchozí (`through`) | c, `width` | sqrt(pi c) sqrt(sec(pi c / W)) | příloha P | c <= 0.4 W |
| deska / okrajová (`edge`) | a | Tada [4] | volný ohyb [13] L4 (výchozí); `bending_restrained`: příloha P | a < 0.8 t |
| válec / povrchová, `orientation` podélná | a, c, `Ri`, `location` | [13] K7, K8 (uvnitř), K10, K11 (vně); volitelně M_k | [13] L13, L19 | Ri/t >= 4, 2 <= 2c/a <= 10, a < 0.8 t |
| válec / povrchová, obvodová | jako výše | [13] K15, K16 (uvnitř), K18, K19 (vně); volitelně M_k | [13] L28-L29, L34-L35 | Ri/t >= 1 (uvnitř), 5 (vně), 2 <= 2c/a <= 32, a < 0.8 t |
| válec / průchozí, podélná | c, `Ri`, `location` | [13] K13, K14 (včetně vyboulení skořepiny) | [13] L25 (součinitel typu Folias) | 5 <= Ri/t <= 100, 1 <= 2c/t <= 50 |
| válec / průchozí, obvodová | jako výše | [13] K21, K22 | [13] L40-L41 | 5 <= Ri/t <= 100, 2c/Rm <= 1 a nad nejkratší tabelovanou délkou (Rm = střední poloměr) |
| tyč / povrchová | a, c, `D` (0 = délka dráhy) | Raju-Newman [16] tabulka 3 | plastický čistý průřez kruhového ligamentu | 0.6 <= a/c <= 1, 0.05 <= a/D <= 0.35 |
| tyč / obvodová (`circumferential`) | a (po celém obvodu) | Tada 27.1, 27.2 [4] (Benthem-Koiter) | [13] L49-L52 | a <= 0.4 D |
| díra / průchozí | c od stěny díry, `hole_radius` r, `cracks` n = 1 nebo 2, `width` | Bowie, Newmanův fit [17] rovnice 14, konečná šířka | čistý průřez (2r + n c) / W | (2r + n c) / (W - 2c + n c) <= 0.8 |

Pata svaru (`weld_toe`): součinitel M_k podle Bownesse a Leeho násobí K povrchové trhliny desky nebo válce.
- 3D fity, jak jsou otištěny v [15] (A.80-A.83), v nejhlubším a povrchovém bodě; T spoj nebo koutový svar, 45 stupňů.
- L = `weld_L` je délka přípoje od paty k patě.
- Platnost: 0.005 < a/t < 1, 0.05 <= a/2c <= 0.5, L/t >= 0.5; L/t nad 2.75 se bere jako 2.75.
- M_k pod 1 je 1. Fit pro ohyb v nejhlubším bodě končí při a/t = 0.5; nad ním je toto M_k rovno 1.

Nezahrnuto:
- rohová trhlina u díry: rovnice Newmana a Rajua [14] 62-94 je pro a/c >= 1 ve stěně díry až o 54 % nad výsledky MKP (tabulka
  Rajua a Newmana, NASA TM-78728). Data, na která byla fitována, nebyla k dispozici;
- trhlina s rovným čelem v tyči: rovnice otištěná v [15] A.88 obsahuje zjevnou tiskovou chybu.

Faktor intenzity napětí desky, K = Y sigma sqrt(pi a) se součiniteli geometrie Y ve dvou bodech čela trhliny:

```
povrchová [1]:  K = (sigma_m + H sigma_b) sqrt(pi a / Q) F      konečná šířka v F: f_w = sqrt(sec(pi c / W sqrt(a/t)))
průchozí:       K = (sigma_m + sigma_b) sqrt(pi c) sqrt(sec(pi c / W))
okrajová [4]:   F_t = r (0.752 + 2.02 x + 0.37 (1 - sin h)^3)   tah
                F_b = r (0.923 + 0.199 (1 - sin h)^4)           ohyb
                x = a/t,  h = pi x / 2,  r = sqrt(tan h / h) / cos h
```

Tabelovaná řešení [13]: napětí ve stěně je polynom v hloubce u a K = sqrt(pi a) sum sigma_i f_i. Z linearizovaného napětí plynou
součinitele geometrie Y_m (membrána) a Y_b (ohyb):

```
povrchová: sigma(u) = sum sigma_i (u/a)^i,  u od povrchu s trhlinou
           sigma_0 = sigma_m + sigma_b,               sigma_1 = -2 (a/t) sigma_b
           Y_m = f_0,  Y_b = f_0 - 2 (a/t) f_1
vnitřní:   sigma(u) = sum sigma_i (u/a)^i,  u od středu trhliny v hloubce d
           sigma_0 = sigma_m + (1 - 2d/t) sigma_b,    sigma_1 = -2 (a/t) sigma_b
           Y_m = f_0,  Y_b = (1 - 2d/t) f_0 - 2 (a/t) f_1
průchozí:  sigma(u) = sum sigma_i (u/t)^i,  u od povrchu v bodě `start`,  K se sqrt(pi c)
           sigma_0 = sigma_m + sigma_b,               sigma_1 = -2 sigma_b
           Y_m = f_0,  Y_b = f_0 - 2 f_1
```

Interpolace je multilineární, u povrchové trhliny válce v t/Ri, a/l a a/t. Rovinná deska, t/Ri = 0, se bere u podélné trhliny
z tabulek K1, K2 a u obvodové z řádku Ri/t = nekonečno tabulek K15, K16.

Referenční napětí desky pro plastický kolaps, P_m = |sigma_m|, P_b = |sigma_b|:

```
příloha P, normální omezení ohybu [8]:
  povrchová: sigma_ref = (P_b + sqrt(P_b^2 + 9 P_m^2 (1 - alpha)^2)) / (3 (1 - alpha)^2)
             alpha = (a/t) / (1 + t/c)  pro W >= 2 (c + t),  jinak 2 a c / (t W)
  okrajová, bending_restrained:  totéž s alpha = a/t  (povrchová vada s c -> nekonečno)
  průchozí:  sigma_ref = (P_b + sqrt(P_b^2 + 9 P_m^2)) / (3 (1 - 2c/W))
okrajová, volný ohyb ([10] L4, [13] L4), zeta = a/t, q = zeta P_m + P_b / 3:
             sigma_ref = (q + sqrt(q^2 + (1 - zeta)^2 P_m^2)) / (1 - zeta)^2
```

- Volný ohyb = plastický kloub ligamentu s výstředným tahem.
- Válec: membránové řešení z [13] přílohy L (globální ohyb 0) plus ohybový podíl řešení desky se stejnou trhlinou.

FAD varianta 1 podle BS 7910:2019 (7.3.3, spojitá mez kluzu):

```
K_r = max K / K_mat            L_r = sigma_ref / Re          L_r,max = (Re + Rm) / (2 Re)
f(L_r) = (1 + L_r^2 / 2)^-0.5 (0.3 + 0.7 exp(-mu L_r^6))     pro L_r <= 1
f(L_r) = f(1) L_r^((N - 1) / (2 N))                          pro 1 < L_r <= L_r,max;  0 dál
mu = min(0.001 E / Re, 0.6)    N = 0.3 (1 - Re / Rm)
```

E je modul materiálu dílu (210 000 MPa, ocel, když ho materiál nemá). Součinitel zatížení je násobek všech napětí, který posune
bod na čáru.

Růst (Paris) s rozkmitem napětí `case` - `case_min`, nebo `range_factor` x `case`:

```
da/dN = C dK_A^m  v nejhlubším bodě        dc/dN = C dK_C^m  v povrchovém bodě
```

Pod `dK_th` bod neroste. K růstu stačí, když je nad prahem jeden z obou bodů.

## Proč tato volba
- Varianta 1 potřebuje jen Re, Rm a K_mat a je konzervativní pro všechny kovy. Fity Newmana a Rajua jsou standardní řešení
  povrchové trhliny (asi do 5 % od jejich dat MKP pro a/t <= 0.8).
- Tabulky válce a vnitřní trhliny [13] jsou data MKP pro polynomické napětí, takže se do nich linearizované napětí vejde přesně.
  Jsou obecnější než rovnice BS 7910 přílohy M. S tabulkou tyče [16] tvoří jeden datový soubor
  (`feab_fracture/fracture_tables.json`), který čte jedna interpolace.
- Okrajová trhlina má ve výchozím stavu volný ohyb: pás v tahu, jehož ligament se může natočit, obvyklý případ submodelu MKP.
  **Hodnota přílohy P se zabráněným ohybem je při a/t = 0.5 až 2.4krát nižší a tam nekonzervativní.**
- Řešení jsou dělaná pro linearizované napětí (membrána + ohyb desky). Špičkové napětí se nepoužívá. To je konzervativní, jen když
  je malé: trhlina ve vrubu potřebuje řešení váhovou funkcí.
- Společná integrace a a c nechá tvar trhliny sledovat obě hodnoty K.

## Vnitřní postup
- Všechna napětí jsou primární: žádné sekundární napětí, žádná interakce plasticity rho, žádné zbytkové napětí.
- `Re`, `Rm` 0 = hodnoty materiálu dílu v bodě `start`.
- Výchozí Parisovy konstanty: zjednodušený zákon BS 7910 pro ocel na vzduchu. A = 5.21e-13 (N, mm) = 1.65e-8 mm/cyklus s MPa
  sqrt(m), m = 3, práh 63 N/mm^1.5 = 2 MPa sqrt(m).
- Kritická velikost drží poměr a/c. None = dřív se dosáhne mezní velikosti nebo konce oblasti platnosti.
- Poměr R a zavírání trhliny se nemodelují: počítá se plný rozkmit.

Integrace Parisova zákona: 200 kroků RK4 rovnoměrně v logaritmu hlavního rozměru.

| Trhlina | Rostoucí rozměr | Mezní velikost |
|---|---|---|
| povrchová, rohová | a z nejhlubšího bodu, c z povrchového bodu | a = 0.8 t (tyč 0.35 D) |
| okrajová; obvodová v tyči | a | 0.8 t; 0.4 D |
| průchozí (deska, válec, díra) | c s větším K konců | deska c = 0.4 W; válec, díra: konec platnosti |
| vnitřní | a s pevným a/c, větší K konců | min(0.25 t, 0.9 d) |

Kde povrchová trhlina roste v c mnohem rychleji než v a, nebo je nad `dK_th` jen její povrchový bod, jdou kroky v ln(c).

`end` říká, co růst zastavilo:
- `limit`: mezní velikost;
- `validity`: konec oblasti platnosti;
- `fad`: součinitel zatížení při maximálních napětích klesl na 1 (lineární interpolace v posledním kroku);
- `threshold`: žádný bod není nad `dK_th`, životnost je nekonečná.

## Kontroly
Odmítne se, s porušenou mezí ve zprávě:
- neznámé těleso nebo trhlina, kterou těleso nemá;
- K_mat, a, c, C nebo m nekladné; válec bez `Ri`; díra bez `hole_radius`;
- pata svaru bez `weld_L` nebo jinde než u povrchové trhliny desky či válce;
- rozměr mimo meze platnosti z tabulky;
- chybí Re, nebo Rm < Re.

Dráha mimo síť dá chyby `path_results`.

Řádky kontrol: `fad` (K_r <= f(L_r)), `collapse` (L_r <= L_r,max), `load_factor` (informativní), `life` při `design_blocks` > 0.
`pass` = všechny započítané řádky <= 1.

## Ověření
`modules/feab-fracture/tests/test_crack_assessment.py`.

Faktor intenzity napětí:

| Případ | Reference | Odchylka nejvýše |
|---|---|---|
| Newman-Raju, a/c = a/t = 0.2 | ručně: F/sqrt(Q) = 1.1222; dlouhá mělká trhlina 1.122; mělký půlkruh 0.66 v nejhlubším bodě, na povrchu 1.1krát více | 0.02 %; 1 % |
| Newman-Raju, a/c 0.2 ... 2, a/t 0.2 ... 0.8, c/b = 0.2 | tabulka MKP z [6] | tah 5 % pro a/t <= 0.6, 8 % při 0.8 (o 7 % výš při a/c = 0.2); ohyb 0.07 |
| Řešený příklad z [10] (níže) | 15.07 / 12.41 MPa sqrt(m), nejhlubší / povrchový bod | 3.4 % / 0.8 % |
| Okrajová trhlina | Tada F(0.5) = 2.83; limita 1.122 obou součinitelů | 0.2 %; 0.1 % |
| Rohová trhlina [14], c/b = 0.04, a/c 0.2 ... 2, a/t 0.2, 0.5 | tabulka MKP z [18] | tah -3 ... +11 % (výš v nejhlubším bodě při a/c 0.2 ... 0.4, a/t = 0.5); ohyb -0.05 ... +0.11 |
| Vnitřní trhlina, tabulky K4, K5 z [13], ve středu, membrána | rovnice 3-11 z [14], a/c 0.125 ... 1, 2a/t 0.1 ... 0.5 | 1 % |
| Tabulky válce z [13] | otištěné buňky: K7 (Ri/t = 10, l/a = 5, a/t = 0.5) 1.058; (4, 2, 0.2) 0.643; K13-1 (Ri/t = 5, l/t = 10) 2.396, 0.987; K21-1 (Ri/t = 10, lm/Rm = 0.4) 1.583, 0.649 | přesně |
| Podélná průchozí trhlina, K13, K14, průměr konců | součinitel Folias sqrt(1 + 1.255 l^2 - 0.0135 l^4), l = c / sqrt(Rm t) (Erdogan a Kibler), Ri/t 5 ... 100, l 0.4 ... 2.1 | -4.1 ... +3.5 % |
| Obvodová vnější trhlina, K18, K19 | tabulka MKP 1 z [16], R/t = 10, a/c 0.6 ... 1, a/t 0.2, 0.5 | -1 ... +7 % |
| Tyč, povrchová trhlina, a/c = 0.8, a/D = 0.2 | tabulka 3 z [16]: tah 1.131, 1.200, ohyb 0.830, 1.028 | přesně |
| Tyč, obvodová trhlina (Tada), a/R 0.1 ... 0.8 | [13] K26 | tah 3 %, ohyb 4 % |
| Dvě trhliny u díry, a/R 1.02 ... 4, fit [17] | hraniční kolokace z [19] tabulky I | 0 ... -3.6 % |
| Jedna trhlina u díry | 3.39 krátká, 0.707 dlouhá | 1 % |
| Pata svaru, a/B = 0.01, a/2c = 0.05, L/B = 2 | M_k 2.01 v nejhlubším bodě (2D řešení z [20]: 2.56) | 0.02 |

- Začátek `start` na vnějším povrchu válce prohodí konce a znaménko ohybu.
- Pata svaru: také M_k >= 1, 1 u hluboké trhliny a součin s řešením desky. Ověřeny jsou jen tyto vlastnosti: publikovaná tabulka
  3D fitů nebyla nalezena.

FAD, referenční napětí a růst:

| Případ | Reference | Odchylka nejvýše |
|---|---|---|
| Čára varianty 1 | mu, N, větev nad L_r = 1, její spojitost a mez L_r,max, jak je cituje [7]; f(1) = 0.5586 pro mu = 0.6 | přesně |
| Příloha P: povrchová vada, W nad a pod 2 (c + t); průchozí vada | rovnice A.1, A.2 z [8] | přesně |
| Okrajová trhlina, volný ohyb | plastický kloub: 482.84 MPa při a/t = 0.5, sigma_m = 100; 1.28násobek hodnoty se zabráněným ohybem při a/t = 0.2 | přesně |
| Tyč, mělká povrchová trhlina | plastický kruhový průřez: sigma_m a 3 pi / 16 pružného sigma_b | 0.1 % |
| Součinitel zatížení | vynásobený bod leží na čáře FAD | přesně |
| Řešený příklad z [10] | zeta = 0.0698 (= alpha), L_r = 0.384 | přesně na otištěné číslice |
| Paris, průchozí trhlina | integrál da / (C (dS sqrt(pi a))^m) | 1e-6 |
| Růst zastavený diagramem FAD | končí v kritické velikosti | 0.2 % |
| Okrajová trhlina z [9], 2 -> 10 mm, 100 MPa, C = 2e-13 (N, mm), m = 3, Y = 1.12 | 500 000 cyklů | 1 % (Tadovo Y je 1.122 ... 1.125) |
| Růst jen v povrchovém bodě | kroková integrace obou bodů | 5 % |
| Příkaz na konzolové desce | membrána 100 MPa, ohyb 150 MPa průřezu z dráhy MKP | 2 % |

- Řešený příklad z [10]: deska t = 40, W = 500 mm, povrchová trhlina a = 9, 2c = 36 mm. Primární membrána 100 MPa, R_p0.2 = 280
  MPa. Jeho K je z tabulek příručky. Posuzuje na čáře R6 Rev. 3 (0.978 při L_r = 0.384); čára varianty 1 dává 0.964.
- Každé řešení dá bod FAD, kritickou velikost a historii růstu, která končí na mezní velikosti, čáře FAD nebo konci platnosti.
  Dvoubodová řešení rostou v a i c.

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
   více (tah: 1.28krát při a/t = 0.2, 2.41krát při 0.5): výchozí hodnota okrajové trhliny, volné v ohybu.)
3. API 579-1/ASME FFS-1 (2021), část 9. (norma nečtena.) Její čára úrovně 2 je K_r = (1 - 0.14 L_r^2)(0.3 +
   0.7 exp(-0.65 L_r^6)) (čára varianty 1 R6 Rev. 3) s mezí L_r,max = (1 + R_m / R_e) / 2, citováno v [12]: stejná
   mez jako BS 7910, jiná čára (bez mu, bez větve N nad L_r = 1; 0.978 proti 0.964 při L_r = 0.384, [10]). Referenční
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
    řešení tyčí (A.88, A.92, A.93; A.93 tiskne -0.313 u členu x^3 ohybové řady, Tada a tabulka K26 z [13] vyžadují
    +0.3125 = 5/16, použito zde).
16. I. S. Raju, J. C. Newman: Stress-intensity factors for circumferential surface cracks in pipes and rods under
    tension and bending loads. NASA TM-87594, 1985, tabulky 1 a 3.
17. J. C. Newman: Predicting failure of specimens with either surface cracks or corner cracks at holes. NASA TN D-8244,
    1976, rovnice 11, 13, 14.
18. I. S. Raju, J. C. Newman: Finite-element analysis of corner cracks in rectangular bars. NASA TM-89070, 1987, tabulka 1.
19. J. C. Newman: An improved method of collocation for the stress analysis of cracked plates with various shaped
    boundaries. NASA TN D-6376, 1971, tabulka I.
20. DNV pro BOEMRE: Fatigue calculations for existing Gulf of Mexico fixed structures, TA&R 675, zpráva
    EP034372-2011-01 rev. 1, 2012 (2D M_k paty svaru podle Bownesse a Leeho).
