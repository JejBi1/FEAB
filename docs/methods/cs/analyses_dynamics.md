# Analýzy: kmitání, odezva v čase, kontrola modelu

Lineární dynamika objemových modelů, kontrola modelu před výpočtem zatížení a křivky ve zvolených bodech. O analýze
rozhoduje zatížení:

| Zatížení nebo otázka | Analýza |
|---|---|
| Vlastní frekvence, efektivní hmotnosti, zpevnění napětím | [modal](#modal) |
| Ustálený sinus: síly nebo zrychlení základny (`sine_base`) | [harmonic](#harmonic) |
| Náhodné kmitání: PSD zrychlení základny (`random_base`) | [random_vibration](#random_vibration) |
| Ráz zadaný spektrem rázové odezvy, SRS (`shock_base`) | [response_spectrum](#response_spectrum) |
| Pomalý děj: zatížení nebo zrychlení základny v čase | [transient](#transient) |
| Krátký děj bez kontaktu: rázový puls, šíření vln | [explicit_dynamics](#explicit_dynamics) |
| Kontakt, plasticita nebo počáteční rychlost (`initial_velocity`) v čase | [nonlinear_dynamic](analyses_nonlinear.md#nonlinear_dynamic) |
| Chyby modelu, kvalita modální báze | [model_check](#model_check) |
| Křivky ve zvolených bodech | [probes](#probes) |

- `harmonic`, `random_vibration` a `response_spectrum` potřebují modální analýzu (vazba `basis`).
- Zatížení sleduje svůj průběh `curve` v `transient`, `explicit_dynamics` a `nonlinear_dynamic` (kromě teplot), tepelné zatížení
  v `transient_heat`. Ostatní analýzy berou zatížení se součinitelem 1.
- `base_acceleration_history` je zatížení jen pro `transient` a `explicit_dynamics`.
- `load_history` patří únavové analýze [fatigue](../../../modules/feab-fatigue/docs/cs.md#fatigue).

Značky: K, M = tuhost a hmotnost; phi_j, f_j = vlastní tvary a frekvence; omega_j = 2 pi f_j, lambda_j = omega_j^2;
zeta = `damping`, eta = `eta`, a = `rayleigh_a`, b = `rayleigh_b`.

Kde analýza běží a co znamená výchozí hodnota „povinné“: [analýzy: statika](analyses_statics.md).

## modal

### Účel
Vlastní frekvence, vlastní tvary, faktory účasti a efektivní hmotnosti podepřeného nebo volného tělesa.
Výsledek je báze odezvových analýz ([vazby: basis](links.md#basis)).

### Metoda
K phi = lambda M phi s konzistentní hmotností; nejnižších `modes` vlastních tvarů.

| Výsledek | Definice |
|---|---|
| vlastní tvar | normovaný na phi^T M phi = 1 |
| faktor účasti | Gamma = phi^T M r, r = šest tuhých pohybů x, y, z, rx, ry, rz volných stupňů volnosti kolem globálního počátku |
| efektivní hmotnost | Gamma^2 |
| celková hmotnost | r^T M r volných stupňů volnosti; hmotnost v podepřených stupních volnosti se nemůže pohybovat a nepočítá se |

Do 600 volných stupňů volnosti řeší úlohu hustý LAPACK. Nad nimi ARPACK (Lanczos s posunutou inverzí) používá jeden rozklad
K + s M v rslab a Sturmův počet dokazuje, že žádný tvar nechybí ([řešiče: arpack](solvers.md#arpack)).

Zpevnění napětím (nepovinná vazba [base_state](links.md#base_state) na analýzu `static`): (K + K_G) phi = lambda M phi.
K_G je geometrická tuhost statického stavu, viz [buckling](analyses_nonlinear.md#buckling). Změkčení rotací ani sledující
členy v modelu nejsou.

### Proč tato volba
- Volba řešiče vlastních čísel: [řešiče: arpack](solvers.md#arpack).
- Efektivní hmotnosti jsou standardní míra kvality báze pro buzení základny.

### Vnitřní postup
| Nastavení | Výchozí | Význam |
|---|---|---|
| `modes` | 10 | počet vlastních tvarů; volné těleso jich dostane o 6 víc |
| `base_case` | "" | zatěžovací stav analýzy z vazby `base_state`; prázdné = její jediný stav |
| `include_preload` | 1 | výchozí stav se šrouby: 1 = stav předpětí + zatěžovací stav, 0 = samotný zatěžovací stav |
| `material_temperature` | "" | teplota všech dílů pro materiály závislé na teplotě, bez teplotního přetvoření |

- Materiály závislé na teplotě berou teplotu výchozího stavu, jinak `material_temperature`, jinak své konstanty s varováním
  ([temperature_dependent_material](kernel.md#temperature_dependent_material)).
- Posun s = 1e-9 min(K_ii / M_ii). Volné těleso, podepřené těleso, které se ještě může pohnout, a předpjaté těleso mají 1e-6.
  U kritického zatížení je K + K_G téměř singulární a s 1e-9 se ztratil Sturmův počet (změřeno při 98 %).
- Tuhý tvar volného tělesa: více než polovina kinetické energie je v šesti tuhých pohybech, nebo
  lambda < 1e-13 max(K_ii / M_ii) (oddělená tělesa, mechanismy). Jeho frekvence se uvádí jako 0, největší vypočtená je
  v `info["rigid_max_Hz"]`.
- Samotná velikost lambda nestačí: K_ii / M_ii roste s 1/h^2 a první ohybové tvary štíhlého dílu s jemnou sítí leží pod
  1e-8 této hodnoty.
- Modální analýza bez podpor převezme podpory výchozího stavu. K_G = 0 dá bit po bitu výsledek bez vazby.
- Síť z prvků hex20 nebo wedge15 řeší CalculiX.

Šrouby MKP ([spoje: bolt](connections.md#bolt)) používají stejnou eliminaci vazeb jako `static`: T^T K T a T^T M T.
- Šrouby přidají svou tuhost a hmotnost dříku, hlavy, matice a podložek; tuhé dosedací plochy vlastní hmotnost nepřidávají.
  Gamma, efektivní hmotnosti i celková hmotnost šrouby zahrnují.
- Předpětí K nemění. S výchozím stavem je K_G z celkového stavu spoje (`include_preload`).
- Velké hmotnosti na tuhých plochách mohou pokazit tvary volného tělesa. Když kontrola rezidua nevyjde, FEAB řeší znovu
  s posunem x 100, nejvýše dvakrát (`info["shift_retries"]`).

### Kontroly
- Reziduum každé pružné dvojice: poměrné 1e-8, nebo zpětná chyba 1e-12. Úplnost Sturmovým počtem.
- Materiál bez hustoty: chyba.
- Tlak nad kritickým zatížením udělá K + K_G indefinitní: chyba „above the critical load“.
- Výchozí stav musí mít stejné šrouby jako modální analýza, jinak chyba.
- `material_temperature` spolu s výchozím stavem, který má materiály závislé na teplotě: chyba.

### Ověření
| Případ (`tests/test_modal.py`) | Odchylka | Mez |
|---|---|---|
| ARPACK proti LAPACK: vlastní čísla; efektivní hmotnosti | 6e-10 | 1e-8; 1e-7 |
| Konzola: f1 proti Eulerovu-Bernoulliho nosníku; obě frekvence násobné dvojice | | 2 %; 2e-3 |
| Konzola, podíl efektivní hmotnosti dvojice | | 0.613 +- 0.03 |
| Volné těleso, efektivní hmotnost tuhých tvarů = hmotnost | | 1e-6 |
| Volný pásek 1 x 10 x 300 mm proti Eulerovu-Bernoulliho nosníku, 59 / 163 / 319 Hz | | 0.5 % |
| Efektivní hmotnosti všech tvarů = celková hmotnost | | 1e-9 |
| Osový tvar tyče vetknuté na jednom konci: frekvence; podíl hmotnosti 8/pi^2 | | 1 %; 2 % |

Dvě oddělená volná tělesa mají dvanáct nulových tvarů.

| Případ (`tests/test_prestress.py`), kloubový sloup, N_cr z `buckling` na stejné síti | Odchylka | Mez |
|---|---|---|
| f^2 = f0^2 (1 - N / N_cr) [4], N / N_cr = -0.5, 0.5, 0.9 | 1e-4 | 5e-4 |
| Totéž při 98 % N_cr | | 1 % |
| f0 proti teorii nosníku | -0.1 % | |

Šrouby: `tests/test_fe_bolt_eigen.py`, viz [spoje: bolt](connections.md#bolt).

### Zdroje
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.
2. T. Ericsson, A. Ruhe: Mathematics of Computation 35 (152), 1251-1268, 1980.
3. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026 (tuhé tvary, efektivní hmotnost). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
4. S. P. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4. vydání. Wiley, 1974 (nosník s osovou silou: f^2 = f0^2 (1 + N / N_cr) pro prostý nosník). (neověřeno)

## harmonic

### Účel
Ustálená odezva na harmonické síly nebo na harmonické zrychlení základny v rozsahu frekvencí. Výsledky jsou obálky přes
frekvence: amplituda posuvu, napětí von Mises a absolutní zrychlení.

### Metoda
Dvě nezávislé metody (nastavení `method`) se kontrolují navzájem. F = amplituda zatížení, p_j = phi_j^T F:

```
modal (výchozí)   u = sum_j phi_j q_j + r / (1 + i (eta + omega b))
                  q_j = p_j / (lambda_j (1 + i eta) - omega^2 + i omega (2 zeta omega_j + a + b lambda_j))
                  r = K^-1 F - sum_j phi_j p_j / lambda_j
direct            (K (1 + i eta) + i omega (a M + b K) - omega^2 M) u = F
```

- r je statická korekce (metoda modálního zrychlení) za vynechané tvary [1]. Je kvazistatická, nese proto tlumení úměrné
  tuhosti, které jí dává přímá metoda.
- `direct` dělá jednu symbolickou analýzu a jeden komplexní rozklad LDL^T na frekvenci (rslab).
- Buzení základny: všechny podepřené stupně volnosti se pohybují společně jako tuhý vibrační stůl. Zatížení je
  F = -M R d a_b, kde R d = tuhé posunutí ve směru d a a_b = zrychlení základny. u je relativní k základně.
- Absolutní zrychlení = -omega^2 u + zrychlení základny, v g (9810 mm/s^2).
- Největší napětí von Mises za periodu komplexního napětí s = s_1 + i s_2:

```
sqrt((A + B)/2 + sqrt(((A - B)/2)^2 + C^2))     A = vm^2(s_1), B = vm^2(s_2), C = bilineární forma s_1 a s_2
```

Šrouby MKP ([spoje: bolt](connections.md#bolt)): odezva je lineární porucha kolem statického stavu šroubu.
- Vnitřní síly N, Vy, Vz, T, My a Mz na obou koncích a svěrná síla ([bolt_clamp](connections.md#bolt_clamp)) jsou veličiny
  odezvy stejně jako napětí.
- Celková osová síla = N_static +/- amplituda.
- N_static je předpětí F_V, bez smyku a ohybu. Nepovinná vazba `base_state` na statickou analýzu ji nahradí stavem předpětí
  + stavem `base_case` (prázdné = samotný stav předpětí).

### Proč tato volba
- Superpozice vlastních tvarů je levná: jeden rozklad K, vše ostatní je malé.
- Statická korekce zachová kvazistatickou část vynechaných tvarů, takže odezva je správná i pod prvním tvarem. Bez tlumení
  K v korekci je špatně fáze veličiny, kterou nesou vysoké tvary. Změřeno na sešroubovaných deskách s eta = 0.02:
  imaginární část síly šroubu N byla 10krát menší.
- `direct` žádné tvary nevynechává a kontroluje `modal`. Poměrné tlumení tvaru v ní neexistuje.
- Model je lineární, takže předpětí šroubů K nemění. Celková síla ukáže, zda spoj zůstane sevřený.

### Vnitřní postup
| Nastavení | Výchozí | Význam |
|---|---|---|
| `f_min`, `f_max` | povinné | rozsah frekvencí v Hz, 0 < f_min < f_max |
| `points`, `spacing` | 200, log | základní řada frekvencí; `spacing` log nebo linear |
| `method` | modal | modal nebo direct |
| `damping` | 0.01 | zeta každého tvaru; **pro `method` direct nastavte 0** |
| `eta` | 0 | strukturní tlumení |
| `rayleigh_a`, `rayleigh_b` | 0 | Rayleighovo tlumení a M + b K |
| `base_case` | "" | stav z vazby `base_state` (šrouby) |

- Každý tvar přidá k základní řadě 7 frekvencí, u obou metod:

```
f_j (1 + z x),  x = -3, -1, -0.5, 0, 0.5, 1, 3      z = max(zeta + eta/2 + a / (2 omega_j) + b omega_j / 2, 1e-4)
```

- Amplituda síly je přes frekvence stálá. `sine_base` má úroveň `g` nebo tabulku (Hz, g), interpolovanou v log-log
  a mimo rozsah nulovou.
- Podpory se berou z báze, a když analýza nemá vlastní spoje, i spoje
  ([vazby: supports_inheritance](links.md#supports_inheritance)).
- Hmotnost spojená s podepřenými stupni volnosti nedostane zatížení od základny, stejně jako v CalculiX a FEA Studiu.
- Předpjatá báze a báze s materiály závislými na teplotě si v odezvě drží své K + K_G a E(T).
- Skořepinový nebo smíšený model bere bázi `shell_modal`, bez šroubů: [shell_response](shells.md#shell_response).
- Pole `u_mm`, `von_mises_MPa`, `acc_g`; křivky `max_u_mm`, `max_vm_MPa`, `max_acc_g`; [probes](#probes).

Výsledky šroubů:
- Souhrn pro šroub a zatěžovací stav: `F_axial_amplitude` s její frekvencí, `F_shear_amplitude`, `M_bending_amplitude`
  (největší přes fázi a oba konce), `M_torsion_amplitude`, statický stav, `F_axial_max`, `F_axial_min`.
- `bolt_curves(analysis, bolt, case)`: velikost a fáze 9 složek na každé frekvenci.
- `info["bolt_preload"]` uvádí zdroj statického stavu.

### Kontroly
Chyby:
- předepsaný posuv (použijte `sine_base`), zatěžovací stav bez síly i buzení, záporné tlumení;
- `direct` s `damping` > 0 (použijte `eta` nebo Rayleighovo tlumení);
- báze jiného modelu, například bez bodové hmoty. S K a M odezvy musí pro každý tvar platit K phi = lambda M phi
  (poměrné reziduum 1e-4 nebo zpětná chyba 1e-10) a phi^T M phi = 1 (1e-4);
- báze nebo výchozí stav s jinými šrouby, neznámý `base_case`, tvary, které nesledují tuhé plochy šroubů (poměrné
  reziduum proložení nad 1e-6).

Varování:
- báze nese v buzeném směru méně než 90 % hmotnosti, cíl NASA-STD-5002B [3];
- N_static - amplituda < 0: spoj se může otevřít a lineární model se spojenými díly tam neplatí.

### Ověření
| Případ (`tests/test_response.py`) | Mez |
|---|---|
| modal = direct, všechny křivky a von Mises | 1e-7 |
| Zkrácená báze se statickou korekcí = direct: posuv; zrychlení | 2e-3; 1e-2 |
| 0.1 Hz = statické zatížení 1 g | 1e-5 |
| Předpjatý pásek, 6 tvarů: kvazistatický průhyb konce = součet předpjatých tvarů | 2e-3 |
| Stejné podpory a hmoty zadané znovu = převzaté z báze | 1e-9 |

| Případ (`tests/test_fe_bolt_dynamics.py`), dvě spojené desky s M10, f1 = 20.7 kHz | Odchylka | Mez |
|---|---|---|
| N modal = direct, 30 tvarů, 100 až 6000 Hz, eta 0.02 | 6e-4 (10 tvarů: 3.6e-3) | 1e-3 |
| Smyk a ohyb, totéž | 1e-5 při 100 Hz | 1e-4 |
| 0.5 Hz, osová a příčná síla = statické síly šroubu | 4e-10 | 1e-6 |
| N_static = stav předpětí + `base_case` | | 1e-12 |
| K phi = lambda M phi a phi^T M phi = 1 v redukovaných neznámých | | 1e-7; 1e-9 |

Sílu šroubu nesou vysoké tvary, potřebuje jich proto víc než posuv.

### Zdroje
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.
2. R. W. Clough, J. Penzien: Dynamics of Structures, 2. vydání. McGraw-Hill, 1993 (superpozice vlastních tvarů, Rayleighovo tlumení). (neověřeno)
3. NASA-STD-5002B, oddíl 4.9.1.2: součty efektivní hmotnosti „often above 80 percent, with a goal of being greater than 90 percent“. NASA, 10. 3. 2026.

## random_vibration

### Účel
Efektivní hodnota (RMS, 1 sigma) odezvy na stacionární náhodné zrychlení základny zadané výkonovou spektrální hustotou (PSD).

### Metoda
Superpozice vlastních tvarů se statickou korekcí dá přenosovou funkci H(f) každého výstupu na jednotkové zrychlení základny,
stejně jako v [harmonic](#harmonic). S(f) = vstupní PSD.

| Výstup | Rozptyl |
|---|---|
| posuv, složka napětí | integrál \|H\|^2 S df |
| absolutní zrychlení | integrál \|-omega^2 H + d\|^2 S df (g na g základny, takže S zůstává v g^2/Hz) |
| von Mises (Segalmanův ekvivalent, E[sigma^T P sigma]) [2] | integrál (vm^2(Re H) + vm^2(Im H)) S df |
| vnitřní síla šroubu | integrál \|H_B\|^2 S df |
| smyk šroubu; ohyb šroubu | var Vy + var Vz; var My + var Mz horšího konce |

RMS = odmocnina z rozptylu; integrály počítá lichoběžníkové pravidlo. Několik zatížení `random_base` v jednom stavu je
nekorelovaných: jejich rozptyly se sčítají.

### Proč tato volba
- Metoda je přesná pro lineární soustavu a stacionární gaussovský vstup.
- RMS von Mises podle Segalmana je přesná; von Mises z RMS složek není.
- Milesův vzorec [1] bere jeden tvar, proto je jen kontrolou ([probes](#probes)).

### Vnitřní postup
Nastavení: `f_min` 0 a `f_max` 0 (0 = rozsah tabulek PSD), `points` 200, `spacing` log; tlumení a `base_case` jako
v [harmonic](#harmonic).

- `random_base`: tabulka (Hz, g^2/Hz), interpolovaná v log-log, mimo rozsah nulová.
- Každý tvar přidá 41 frekvencí f_j (1 + z x), x = 2 tan(t), t od -1.45 do 1.45, protože jeho vrchol je široký jen asi 2 z f_j.
  z je stejné jako v [harmonic](#harmonic).
- Pole `u_rms_mm`, `von_mises_rms_MPa`, `acc_rms_g`; křivky `input_psd_g2Hz`, `max_acc_psd_g2Hz`. `input_grms` =
  sqrt(integrál S df) pro každý stav. Souhrn přidá 3 sigma (`max_3sigma`).
- `vm_eq`: momenty m0, m1, m2, m4 [MPa^2 Hz^p] ekvivalentního napětí von Mises v každém uzlu, pro spektrální únavu
  ([fatigue](../../../modules/feab-fatigue/docs/cs.md#fatigue)).
- Šrouby MKP: statický stav a vazby jako v [harmonic](#harmonic). Souhrn: `F_axial_rms`, `F_axial_3sigma`, `F_shear_rms`,
  `M_bending_rms`, `M_torsion_rms`, statický stav, `F_axial_max` / `F_axial_min` = N_static +/- 3 sigma. `bolt_curves`
  dává PSD 9 složek [N^2/Hz, (N mm)^2/Hz].

### Kontroly
Jako v [harmonic](#harmonic), s těmito rozdíly:
- síla v zatěžovacím stavu: chyba (jen náhodné buzení základny);
- varování o otevření spoje používá N_static - 3 sigma.

### Ověření
| Případ (`tests/test_response.py`) | Mez |
|---|---|
| RMS konce proti vzorci jednoho tvaru | 3 % |
| `input_grms` | 1e-3 |
| Pod prvním tvarem se konec pohybuje se základnou: RMS zrychlení; největší PSD | 1 %; 2 % |
| 150 proti 3000 bodům, s Rayleighovým a, b nebo eta | 0.5 % |

`tests/test_fe_bolt_dynamics.py`: PSD šroubu = |N na g z `harmonic`|^2 S na 1e-9; její RMS = odmocnina integrálu na 1e-12.

### Zdroje
1. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
2. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
3. NASA-STD-5002B, oddíl 4.9.1.2 (cíl efektivní hmotnosti 90 %). NASA, 10. 3. 2026.

## response_spectrum

### Účel
Špičková odezva na ráz základny zadaný spektrem rázové odezvy (SRS).

### Metoda
SRS se čte jako pseudozrychlení. Špička tvaru j pro směr základny d je

```
q_j = |Gamma_j . d| SRS(f_j) / omega_j^2      CQC drží znaménko modálního zatížení
```

- Špičky tvarů se kombinují metodou SRSS, nebo CQC s korelací podle Der Kiureghiana [1, 2]:

```
rho_ij = 8 zeta^2 (1 + r) r^1.5 / ((1 - r^2)^2 + 4 zeta^2 r (1 + r)^2)        r = omega_j / omega_i
```

- Chybějící hmotnost, kterou vypočtené tvary nenesou, je statická korekce x ZPA. Přičítá se metodou SRSS. ZPA je zrychlení
  nulové periody, tedy SRS na nejvyšší frekvenci tabulky.
- Posuvy, složky napětí a vnitřní síly šroubů se kombinují po složkách. Von Mises se počítá ze zkombinovaných složek:
  běžná praxe, ale znaménka složek se ztratí.
- Špička smyku šroubu je sqrt(Vy^2 + Vz^2) zkombinovaných složek, špička ohybu totéž z My a Mz na horším konci.
- Několik směrů `shock_base` v jednom stavu se kombinuje metodou SRSS.

### Proč tato volba
- Metoda spektra odezvy je standardní rychlý odhad pro ráz. CQC je správná i pro blízké tvary.
- Člen chybějící hmotnosti zachová kvazistatickou část vynechaných tvarů.

### Vnitřní postup
| Nastavení | Výchozí | Význam |
|---|---|---|
| `combination` | srss | srss nebo cqc |
| `damping` | 0.05 | jen pro CQC; mělo by mu odpovídat Q spektra SRS |
| `base_case` | "" | jako v [harmonic](#harmonic) |

- `shock_base`: tabulka (Hz, g), interpolovaná v log-log. Nad tabulkou tvar sleduje základnu a dostane ZPA.
- Pod tabulkou pokračuje první sklon; tabulka, která začíná poklesem, tam drží svou první hodnotu. **Zadejte SRS od
  frekvence pod prvním buzeným tvarem**: jinak je výsledek extrapolace, s varováním.
- Sondy: špičkové hodnoty stejnou kombinací, absolutní zrychlení v g ([probes](#probes)).
- Šrouby MKP: statický stav a vazby jako v [harmonic](#harmonic). Souhrn: `F_axial_peak`, `F_shear_peak`, `M_bending_peak`,
  `M_torsion_peak`, statický stav, N_static +/- špička. `bolt_curves` dává špičky 9 složek.

### Kontroly
Jako v [harmonic](#harmonic), s těmito rozdíly:
- síla v zatěžovacím stavu: chyba;
- pod tabulkou leží tvar s více než 1e-3 modálního zatížení: varování;
- varování o otevření spoje používá N_static - špička.

### Ověření
| Případ | Mez |
|---|---|
| Posuv konce SRSS proti dominantnímu tvaru | 3 % |
| CQC = SRSS pro oddělené tvary | 1 % |
| Osová špička šroubu, 4 tvary, SRSS = ruční kombinace s chybějící hmotností ze samostatného řešení | 1e-6 |
| Modální zatížení = -Gamma_z báze | 1e-9 |

Ploché SRS od 10 Hz a od 500 Hz (nad prvním tvarem) dá stejný posuv, druhé s varováním.
Testy: `tests/test_response.py`, šrouby `tests/test_fe_bolt_dynamics.py`.

### Zdroje
1. A. Der Kiureghian: A response spectrum method for random vibration analysis of MDF systems. Earthquake Engineering and Structural Dynamics 9 (5), 419-435, 1981.
2. E. L. Wilson, A. Der Kiureghian, E. P. Bayo: A replacement for the SRSS method in seismic analysis. Earthquake Engineering and Structural Dynamics 9 (2), 187-192, 1981. (neověřeno)

## transient

### Účel
Implicitní dynamika: průběh posuvů při zatížení, teplotách nebo zrychlení základny, které se mění v čase.
Zatížení bez průběhu je skok v t = 0.

### Metoda
HHT-alpha [2], pro alpha = 0 Newmarkova metoda [1]:

```
M a_{n+1} + (1 + alpha)(C v_{n+1} + K u_{n+1}) - alpha (C v_n + K u_n) = (1 + alpha) F_{n+1} - alpha F_n
beta = (1 - alpha)^2 / 4      gamma = (1 - 2 alpha) / 2      -1/3 <= alpha <= 0      C = a M + b K
```

Zatížení má stejné vážení alpha jako vnitřní síly [2]. Hmotnost je konzistentní. Jeden rozklad slouží všem krokům a všem
zatěžovacím stavům:

```
c0 M + c1 C + (1 + alpha) K      c0 = 1/(beta dt^2)      c1 = (1 + alpha) gamma / (beta dt)
```

Zatížení stavu s průběhy a_i(t):

```
síly      F(t) = F_0 + sum_i a_i(t) F_i - M R d a_b(t)
teplota   dT(t) = dT_0 + sum_j a_j(t) dT_j + dT_h(t)
```

- F_0 a dT_0 = zatížení bez průběhu; a_b(t) = zrychlení základny ve směru d; R d = tuhé posunutí.
- Základna pohybuje všemi podepřenými stupni volnosti společně. Odezva je relativní k ní.
- dT_h(t) = průběh nestacionární tepelné analýzy (`follow_source_time`), lineární mezi jejími výstupními snímky.
- Teplotní síla je lineární v dT, takže každá část má svou sílu. Napětí používají teplotní přetvoření alpha dT(t) ve svém čase.

Šrouby MKP ([spoje: bolt](connections.md#bolt)): počáteční stav je statický stav předpětí u_0 v klidu (N = F_V v každém
předepjatém šroubu). Předpětí působí v každém zatěžovacím stavu po celou dobu.

### Proč tato volba
- alpha = 0 (průměrné zrychlení) je bezpodmínečně stabilní a nemá numerické tlumení. Zachovává celkovou energii lineární
  netlumené soustavy se stálým zatížením.
- alpha < 0 tlumí nejvyšší frekvence (frekvence sítě).
- Každý krok je stabilní, `dt` proto volte podle přesnosti: asi T/20 nejvyššího sledovaného tvaru a krátký proti nejrychlejší
  změně průběhu.
- Každé zatížení má vlastní průběh, takže jeden stav může spojit stálé zatížení a puls.
- Zatížení od základny má stejnou konvenci jako odezvové analýzy: hmotnost spojená s podepřenými stupni volnosti ho nedostane.
- Předpětí je počáteční stav, protože spoj se montuje před dějem. Jako skok by šroub a desky rozkmitalo, což není fyzikální.

### Vnitřní postup
| Nastavení | Výchozí | Význam |
|---|---|---|
| `end_time`, `dt` | povinné | s; `end_time` je celý počet kroků `dt` |
| `frames` | 10 | výstupní snímky polí, nejméně 1 |
| `rayleigh_a`, `rayleigh_b` | 0 | tlumení C = a M + b K |
| `alpha` | 0 | -1/3 až 0 |

Průběh `curve` mají zatížení `force`, `pressure`, `acceleration`, `remote_force`, `uniform_temperature`,
`temperature_expression` a `temperature_field`:

| `shape` | Součinitel |
|---|---|
| `table` | lineárně mezi body (čas, součinitel), mimo ně platí krajní hodnoty; `period` > 0 tabulku opakuje (časy mezi 0 a periodou) |
| `ramp` | 0 do `start`, lineárně na 1 v `start` + `duration`, potom 1 |
| `half_sine` | sin(pi (t - start) / duration) během pulsu, jinak 0 |
| `sine` | sin(2 pi `frequency` (t - start)) od `start` po dobu `duration` (0 = bez konce), jinak 0 |

- `base_acceleration_history`: `direction` a `table` (čas s, zrychlení g), nebo `curve` krát úroveň `g` (výchozí 1).
- Předepsané posuvy jsou v čase stálé a působí jako skok.
- Změna teploty s průběhem je a(t) (T - T_ref).
- `temperature_field` s `follow_source_time` bere teplotu nestacionárního tepelného zdroje v každém čase; po jeho konci platí
  poslední snímek. Ostatní analýzy berou konec zdroje.
- Paměť pro `follow_source_time`: 2 x uzly x snímky pro teploty a 3 x uzly x snímky pro síly, ve float64.
  Příklad: 100 000 uzlů a 100 snímků = 0.4 GB. Každý snímek stojí jedno sestavení teplotní síly. Méně tepelných snímků
  stojí méně, ale interpolace je hrubší.
- **Materiály závislé na teplotě si po celý průběh drží hodnoty při T_ref** (upozorní na to varování).
- Počáteční zrychlení M^-1 (F(0) - K u_0) počítá metoda sdružených gradientů s diagonálním předpodmíněním, poměrné reziduum 1e-12.
  M se rozloží jen tehdy, když metoda nekonverguje za 1000 iterací. Se 45 625 uzly potřebuje 1.1 s a 4 MB místo 7.4 s
  a 1.5 GB, shoda na 2.4e-13.

Výsledky:
- Výstupní snímky: relativní posuv, napětí von Mises, absolutní zrychlení v g a energie 0.5 v^T M v + 0.5 u^T K u - W.
  W je práce zatížení: u^T F pro skok, jinak lichoběžníkové pravidlo v každém kroku.
- Každý krok: max |u|, [sondy](#probes) a síly šroubů. Snímek a sonda ve stejném čase používají stejnou teplotu.
- Síly šroubů jsou celkové, s předpětím. Souhrn: `F_axial_max` a `F_axial_min` s jejich časy, `F_axial_final`,
  `F_shear_max`, `M_bending_max`, `M_torsion_max`, `preload_N`. `bolt_curves` dává 9 složek v každém kroku.
- Zatížení zrychlením a zrychlení základny působí i na hmotnosti šroubů.

### Kontroly
Kontrola rovnováhy tu není. Chyby:
- `alpha` mimo [-1/3, 0], záporné tlumení, materiál bez hustoty, `end_time`, které není násobek `dt`;
- průběh bez bodů, časy, které nerostou, rampa nebo půlsinus bez kladné doby, sinus bez kladné frekvence, body nebo `period`
  u jiného tvaru než `table`;
- `follow_source_time` spolu s průběhem nebo s `time`, nebo se zdrojem, který není nestacionární;
- buzení základny sinem, PSD nebo SRS;
- šrouby MKP se změnou teploty (teplotní prodloužení šroubu umí jen `static`), nebo předpětí, které model neudrží
  (jako ve `static`).

Varování: osová síla šroubu je v některém kroku pod nulou. Spoj se otevře a lineární model se spojenými díly tam neplatí.

### Ověření
T1 = perioda prvního tvaru.

| Případ | Odchylka | Mez |
|---|---|---|
| Skok, bez tlumení: rozsah energie / práce; maximum = 2 x statický průhyb | | 1e-9; 3 % |
| Tlumený skok se ustálí na statickém řešení | | 1e-3 |
| Konstantní průběh = skok, také pro teplotu | bit po bitu | |
| Rampa 20 T1: maximum / statika; konečný stav | 1.006 | 0.5 % |
| Půlsinus délky T1 na tyči, modální řada 200 tvarů [4] (první nese 89 %) | 0.06 % | |
| Zrychlení základny 100 g pomalou rampou: konec rho a L^2 / (2 E); absolutní zrychlení | 0.6 %; 0.8 % | |
| dT 100 K rampou 20 T1: statické teplotní řešení; maximum / (alpha dT L) | 0.46 %; 1.007 | 1 %; 1.01 |
| Tyč držená na obou koncích: von Mises 0 v t = 0, E alpha dT na konci | 6e-5 | 1 % |
| `follow_source_time`: posuv konce = alpha integrál (T(z, t) - T_ref) dz v každém snímku | 0.3 % | 1 % |
| Rampa dT: sonda v uzlu = napětí snímku = dopočet s dT(t) | | 1e-9 z E alpha dT |
| Sešroubované desky, M10, F_V = 10 kN, jen předpětí: N = F_V v každém kroku; posuv | 2e-16 | 1e-6; 1e-8 |
| Sešroubované desky, tlumený skok (zeta asi 0.5), 20 T1: N šroubu; smyk; ohyb = statika | 1.2e-7; 5e-9; 5e-8 | 1e-4 |

S alpha = -0.1 energie klesá a řešení zůstává stabilní.
Testy: `tests/test_dynamics.py`, `tests/test_load_curves.py`, `tests/test_thermal_curves.py`, `tests/test_fe_bolt_dynamics.py`.

### Zdroje
1. N. M. Newmark: A method of computation for structural dynamics. Journal of the Engineering Mechanics Division, ASCE 85 (EM3), 67-94, 1959.
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977 (vážení zatížení s alpha). (neověřeno)
3. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
4. A. K. Chopra: Dynamics of Structures, 4. vydání. Prentice Hall, 2012 (odezva na půlvlnu sinusového pulsu; superpozice vlastních tvarů). (neověřeno)

## explicit_dynamics

### Účel
Explicitní dynamika pro krátké děje bez kontaktu: rázový puls, otřes, šíření vln. Zatížení, teploty a zrychlení základny
v čase jsou stejné jako v [transient](#transient).

### Metoda
Centrální diference se soustředěnou hmotností (HRZ) M_L [2] a dílčím krokem h:

```
u_{n+1}   = u_n + h v_{n+1/2}
a_{n+1}   = M_L^-1 (F(t_{n+1}) - K u_{n+1} - C v_{n+1/2})
v_{n+3/2} = v_{n+1/2} + h a_{n+1}
```

Metoda je druhého řádu a podmíněně stabilní [1]:

```
h < (2 / omega_max)(sqrt(1 + xi^2) - xi)      xi = 0.5 (b omega_max + a / omega_max), poměrné tlumení nejvyššího tvaru
```

- Každé zatížení dílčího kroku, i teplotní síla, se bere v čase jeho posuvu. Zatížení od základny je -M_L R d a_b(t).
- Start z klidu: a_0 = M_L^-1 (F(0) - K u_0), v_{1/2} = 0.5 h a_0. u_0 je stav předpětí šroubů, jinak 0.
- Šrouby MKP: M_L je blokově diagonální. Volné stupně volnosti sítě mají své diagonální hmotnosti. Každý šroub má jeden blok
  12 x 12: hmotnosti jeho dvou tuhých ploch a šroubu. M_L^-1 je přesná, blok po bloku.

### Proč tato volba
- Žádný rozklad ani paměť pro něj: jen součiny K u a diagonála (se šrouby navíc malé bloky).
- Kritický krok je asi doba, za kterou vlna napětí projde nejmenším prvkem, metoda se proto hodí pro krátké děje.
  Implicitní `transient` se hodí pro pomalé.
- Dílčí kroky jsou krátké, takže sledují rychlé pulsy bez zvláštního nastavení.
- Uzly tuhé plochy šroubu se pohybují jako jedno těleso. Diagonální hmotnost by ztratila její rotační setrvačnost; přesná
  inverze bloku 12 x 12 nic nestojí.

### Vnitřní postup
- Nastavení: jako v [transient](#transient) bez `alpha`, navíc `max_substeps` 1e6.
- Průběhy, paměť, výstupní snímky, energie a souhrn šroubů: jako v [transient](#transient). Práce zatížení se počítá v každém
  dílčím kroku.
- omega_max^2 = min(Geršgorinova mez, 1.1 x mocninný odhad). `dt` se rozdělí na stejné dílčí kroky, nejvýše 0.9 tlumené meze.
  Součinitel 1.1 je rezerva, ne záruka ([jádro: mass](kernel.md#mass)).
- Bloky šroubů jsou v mezi stability zahrnuté: omega_max^2 patří matici M_L^-1/2 K M_L^-1/2.
- K se rozloží jednou, a to jen když má některý šroub předpětí, pro počáteční stav.
- Tlumení úměrné hmotnosti používá rychlost v polovině kroku (první řád v tlumení).
- Sondy, síly šroubů a max |u| se ukládají v každém kroku `dt`, ne v dílčích krocích.

### Kontroly
Jako v [transient](#transient). Další chyby:
- více dílčích kroků než `max_substeps`, NaN v řešení (nestabilita);
- blok hmotnosti šroubů, který není kladně definitní nebo který váže více než 60 neznámých.

### Ověření
| Případ, proti `transient` nebo uzavřenému vzorci | Odchylka | Mez |
|---|---|---|
| Skok: průběh max \|u\| / implicitní maximum; rozsah energie / práce | | 3 %; 1e-4 |
| Půlsinusový puls: průběh max \|u\| / implicitní maximum | 0.08 % | |
| Zrychlení základny 100 g pomalou rampou: posuv konce; absolutní zrychlení | 0.02 %; 0.07 % | |
| dT 100 K rampou 20 T1: statické teplotní řešení | 0.013 % | 1 % |
| Sešroubované desky, rampa síly 2 T1: průběh N - F_V / implicitní maximum | 1.4 % (dt = T1/40), 2.8 % (T1/160) | 5 % |
| Sešroubované desky, totéž: max \|u\| | | 1 % |
| Sešroubované desky, jen předpětí: N = F_V | 0 | 1e-6 |
| r^T M_L r = hmotnost volných stupňů volnosti + šroubu; M_L^-1 M_L x = x | | 1e-12; 1e-9 |

- Odchylka síly šroubu je rozdíl soustředěné a konzistentní hmotnosti.
- Absolutní zrychlení jednotlivých uzlů se s `transient` neporovnává. Při síle na konci k němu všechny tvary přispívají
  stejným dílem a obě hmotnosti se tam liší asi o 20 %.
- `follow_source_time` se testuje jen s `transient`: tepelný průběh v sekundách je pro kritický krok (na té tyči asi 0.1 us)
  příliš dlouhý.

Testy: soubory z [transient](#transient). Konstantní průběh a napětí snímků a sond se tam testují pro obě analýzy.

### Zdroje
1. T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary: Nonlinear Finite Elements for Continua and Structures, 2. vydání. Wiley, 2014 (kritický krok s tlumením). (neověřeno)
2. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
3. A. K. Chopra: Dynamics of Structures, 4. vydání. Prentice Hall, 2012 (odezva na půlvlnu sinusového pulsu). (neověřeno)

## model_check

### Účel
Kontroly kvality objemového modelu před výpočtem zatížení (NASA-STD-5002B 4.9.3.1 [LAR 69] a, b, c, d [1] a běžná praxe).
Jeden výpočet dá tabulku: hodnota, mez, stav (vyhovuje, nevyhovuje, varování, nelze použít), odkaz a vysvětlení každé kontroly.

### Metoda
R = šest tuhých pohybů. „Volný model“ = model bez podpor.

| Kontrola | Co dělá |
|---|---|
| Hmotnostní vlastnosti | R^T M R konzistentní hmotnosti všech stupňů volnosti: hmotnost, těžiště, tenzor setrvačnosti k počátku a k těžišti, hlavní momenty |
| Tvary volného tělesa | nejnižších 6 + `free_modes` tvarů volného modelu; frekvence tuhých tvarů = Ritzovy hodnoty K na 6 nejnižších vektorech |
| Deformační energie | 0.5 r^T K r a \|K r\| šesti jednotkových tuhých pohybů (1 mm; 1 rad kolem těžiště) volného modelu |
| Jednotkové 1 g | statika s podporami při 9810 mm/s^2 v X, Y a Z: součet reakcí proti tíze |
| Modální báze | nepovinná vazba `basis` na analýzu `modal`: efektivní hmotnost v každém směru; nejvyšší tvar proti 1.5 x `cutoff_Hz` |
| Singularity uzlů | stupně volnosti volného modelu bez tuhosti |
| Jednotková teplota | rovnoměrné +1 K na staticky určité podpoře 3-2-1 (ECSS-E-ST-32-03 [4]): model s jednou alpha musí zůstat bez napětí |

Podpora 3-2-1 drží uzel a v x, y, z; uzel b, daleko od a, ve dvou směrech kolmých k a-b; uzel c, daleko od přímky a-b, ve
směru normály roviny a-b-c. Podpory a pružiny modelu se vynechají. Uzly vázané rovnicemi se nepoužijí.

### Proč tato volba
Kontroly najdou chyby, které výpočet zatížení neukáže:
- chybnou hmotnost;
- uzemnění: tuhý pohyb, který ukládá energii;
- mechanismy: více než 6 nulových tvarů;
- neúplnou modální bázi;
- cesty zatížení do země mimo podpory. Kontrola 1 g ve standardu není; je to běžná průmyslová praxe;
- prvky, které se neroztahují s konstrukcí: tuhé plochy bodových hmot, tuhá spojení, vazbové rovnice. V modelu pro Nastran
  je to typicky RBE2 s alpha 0.

### Vnitřní postup
| Nastavení | Výchozí | Význam |
|---|---|---|
| `free_modes` | 4 | pružné tvary v kontrole volného tělesa |
| `target_mass`, `mass_tol` | 0 t, 0.01 | očekávaná hmotnost a její poměrná tolerance; 0 = bez kontroly |
| `target_cg_x`, `target_cg_y`, `target_cg_z`, `cg_tol` | 0 mm | očekávané těžiště; `cg_tol` 0 = bez kontroly |
| `cutoff_Hz` | 0 | nejvyšší frekvence zatížení; 0 = bez kontroly |

Meze:

| Kontrola | Nevyhovuje | Varování |
|---|---|---|
| Hmotnostní vlastnosti | hmotnost 0; odchylka nad `mass_tol`; těžiště dál než `cg_tol` | |
| Tvary volného tělesa | pod mezí 1e-4 Hz (LAR 69 a) není právě 6 tvarů; první pružný tvar pod 1e3 x mez (konvence FEAB) | tuhé tvary nad 1e-4 Hz, ale pod mezí zaokrouhlení |
| Deformační energie | energie nad 1e-10 max K_ii max \|r\|^2; síla nad 1e-10 max K_ii max \|r\| | |
| Jednotkové 1 g | \|reakce + zatížení\| / tíha nad 1e-6 v některém směru; mechanismus | |
| Modální báze | nejvyšší tvar pod 1.5 x `cutoff_Hz` (LAR 26) | efektivní hmotnost pod 90 % (cíl standardu; obvykle 80 %); báze volného tělesa (má mít vetknutou základnu) |
| Singularity | | K_ii nejvýše 1e-12 max K_ii |
| Jednotková teplota | jedna alpha, von Mises nad 1e-6 E alpha dT (s uzlem) | díly s různou alpha: napětí plyne z návrhu |

- Mez zaokrouhlení: ve float64 nemohou frekvence tuhých tvarů klesnout pod f_floor. U jemné tuhé sítě je nad 1e-4 Hz (ocel,
  tet10 10 mm: asi 1e-2 Hz). Pak je mezí ona a to, že model není uzemněný, dokazuje deformační energie.

```
f_floor = sqrt(eps max |r|^T |K| |r| / r^T M r) / (2 pi)
```

- Mez deformační energie 1e-10 je výchozí hodnota MSC Nastran GROUNDCHECK, ne hodnota NASA.
- Nelze použít: 1 g bez podpor, modální báze bez vazby, jednotková teplota bez alpha.
- Pružiny [elastic_support](loads.md#elastic_support) se počítají jako podpory: zahrnuje je jen kontrola 1 g, i s jejich
  reakcemi. Kontroly volného tělesa a deformační energie kvůli nim neselžou.
- Bodové a plošné hmoty jsou v hmotnosti (`point_surface_mass_t`).
- Šrouby MKP ([spoje: bolt](connections.md#bolt)): všechny kontroly zahrnují tuhost a hmotnost šroubů (`bolt_mass_t`).
  U singulárního stupně volnosti kontrola uvede, že patří bodu tuhého tělesa.
- Jednotková teplota se šrouby: dosedací plochy se roztahují se svým dílem a šrouby se prodlouží o alpha L, jako ve `static`.
  Tuhá plocha bodové hmoty nebo tuhého vzdáleného zatížení se neroztahuje, proto ji kontrola najde.

### Kontroly
- Matice hmotnosti a nezávislá integrace po prvcích souhlasí v hmotnosti a těžišti na 1e-9 (šrouby ve svých těžištích).
- Kontrola, kterou nelze provést, nevyhovuje a uvede důvod.

### Ověření
| Případ (`tests/test_model_check.py`) | Mez |
|---|---|
| Kvádr: hmotnost rho V, těžiště, setrvačnost k těžišti a k počátku | 1e-9 |
| Hrubý kvádr 2 m: 6 tuhých tvarů | 1e-4 Hz |
| Tuhé pohyby: energie / (max K_ii max \|r\|^2) | 1e-14 |
| Reakce 1 g = tíha | 1e-9 |
| Jednotková teplota, jeden materiál: poměrné napětí | 1e-9 |

- Jemná tuhá síť má tuhé tvary pod f_floor: varování, ne selhání.
- Tuhost 1 N/mm do země mimo podpory nevyhoví v kontrolách volného tělesa, deformační energie a 1 g.
- Tuhá bodová hmota na horní ploše nevyhoví v jednotkové teplotě, s největším napětím na té ploše. Spojené díly z oceli
  a hliníku dají varování.
- Sešroubované desky (`tests/test_fe_bolt_eigen.py`): hmotnost = síť + šroub na 1e-12, 6 tuhých tvarů, poměr sil tuhých
  pohybů pod 1e-12, reakce 1 g = tíha i se šroubem. Jednotková teplota s jednou alpha vyhoví.

### Zdroje
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026, 4.9.3.1 [LAR 69] (kontroly modelu), 4.9.1.2 [LAR 51] (cíl efektivní hmotnosti), 4.4.2.2 [LAR 26] (1.5 x mezní frekvence). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. ATA Engineering: FEA model checking procedures (jednotková tíže, tvary volného tělesa); webinář o uzemnění (práh GROUNDCHECK 1e-10 x největší diagonální tuhost). https://ata-e.com/resources/fea-model-checking-procedures (neověřeno proti příručce MSC)
3. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2. vydání. SIAM, 2002 (mez zaokrouhlení kvadratické formy).
4. ECSS-E-ST-32-03C: Space engineering - Structural finite element models. ESA-ESTEC, 2008 (kontroly modelu). (neověřeno)

## probes

### Účel
Odezva ve zvolených bodech, například v místě, kde na panelu sedí přístroj. Sonda je bod nebo výběr ploch.
Ukládá křivky, ne pole, ve třech odezvových analýzách, `transient`, `explicit_dynamics` a `nonlinear_dynamic`.

### Metoda
| Sonda | Hodnota |
|---|---|
| bod, `location` interpolate | sum_i N_i(r, s, t) v_i prvku tet10, ve kterém bod leží; r, s, t dají Newtonovy iterace na zakřiveném prvku |
| bod, `location` node | nejbližší uzel |
| výběr | prostý průměr přes uzly jeho ploch; rohové a středové uzly mají stejnou váhu |
| bod skořepinového modelu | nejbližší bod střednicové plochy; napětí je z horního povrchu |

Napětí je interpolovaný uzlový (průměrovaný) tenzor napětí a von Mises se počítá z něj. Zrychlení je absolutní, v g.

| Analýza | Co se ukládá |
|---|---|
| `harmonic` | komplexní posuv, zrychlení a napětí na každé frekvenci; von Mises = největší přes fázi; přenos = zrychlení / buzení základny (g na g); buzení |
| `random_vibration` | jednostranné PSD složek na každé frekvenci, PSD von Mises a vstupní PSD; RMS = odmocnina lichoběžníkového integrálu |
| `response_spectrum` | špičkové hodnoty kombinací analýzy s chybějící hmotností |
| `transient`, `explicit_dynamics` | průběh v každém kroku `dt`, nejen ve výstupních snímcích |
| [nonlinear_dynamic](analyses_nonlinear.md#nonlinear_dynamic) | průběh ve výstupních snímcích; zrychlení = centrální diference rychlosti |

```
PSD von Mises [1]               G_vm = (vm^2(Re H) + vm^2(Im H)) S(f)
zrychlení v response_spectrum   tvar j: -phi_j p_j SRS(f_j)     chybějící hmotnost: (d + sum_j phi_j p_j) ZPA     p_j = -Gamma_j . d
```

### Proč tato volba
- Tvarové funkce dají hodnotu přímo v bodě, i mezi uzly.
- Průměr přes výběr je pohyb tuhého přístroje připevněného k ploše.
- Sonda stojí jen několik čísel na krok nebo frekvenci, bez ohledu na velikost sítě.
- PSD von Mises z kvadratické formy se integruje na Segalmanovu RMS. PSD samotné hodnoty von Mises neexistuje.

### Vnitřní postup
Příkaz `add_probe(analysis, name, point | selection, quantities, location, tolerance)`:

| Pole | Výchozí | Význam |
|---|---|---|
| `quantities` | displacement, acceleration, von_mises | také `stress` |
| `location` | interpolate | interpolate nebo node |
| `tolerance` | 0 | mm; 0 = 5 % velikosti prvku u bodu |

- Bod těsně mimo síť (zakřivená plocha za tětivou, zaokrouhlení) se v rámci tolerance přesune na nejbližší prvek. Když to
  selže, použije se nejbližší uzel v toleranci a `info["probes"]` uvede metodu „node“.
- Časové integrace: napětí se průměrují přes všechny prvky kolem uzlů sondy, jsou proto stejná jako na celé síti. Změna
  teploty v čase použije změnu každého kroku.
- `probe_curves(analysis, probe, quantity, case)` dává křivky jako JSON se 6 platnými číslicemi. Komplexní hodnoty jsou velikost
  a fáze ve stupních; hodnota, která neexistuje (bez buzení základny), je null. Ukládají se jen požadované veličiny.

| Analýza | Klíče |
|---|---|
| `random_vibration` | `u_psd_mm2Hz`, `acc_psd_g2Hz`, `S_psd_MPa2Hz`, `von_mises_psd_MPa2Hz`, `input_psd_g2Hz` |
| ostatní | `u_mm`, `acc_g`, `S_MPa`, `von_mises_MPa`; `harmonic` také `transmissibility`, `input_g` |

Souhrn uvádí špičky každé sondy a zatěžovacího stavu s jejich frekvencí nebo časem. Pro `random_vibration` uvádí RMS, RMS
složek, 3 sigma a špičku PSD. Dvě Milesovy hodnoty [2] kontrolují RMS jedním tvarem, ve špičce PSD sondy f_n
s Q = 1 / (2 zeta):

```
grms      = sqrt(pi/2 f_n G_out(f_n) / Q)      ze špičky sondy
grms_sdof = sqrt(pi/2 f_n Q G_in(f_n))         klasický Milesův vzorec
```

- RMS kontrolujte hodnotou `grms`: obsahuje přenos k sondě. `grms_sdof` patří jednomu oscilátoru.
- Zde zeta = max(`damping`, eta/2). Milesovy hodnoty potřebují veličinu acceleration a zeta > 0.

### Kontroly
Chyby:
- sonda v jiném typu analýzy;
- zadaný bod i výběr, nebo ani jedno; neznámá veličina; název použitý dvakrát;
- bod mimo síť dál, než je tolerance.

### Ověření
| Případ (`tests/test_probes.py`) | Mez |
|---|---|
| Tvarové funkce reprodukují bod; váha 1 v uzlu | 1e-10 mm |
| Bod 1e-4 mm mimo: přesune se na síť; 10 mm mimo: chyba | |
| `harmonic`, konec: \|T\| = 1 při 1 Hz; \|T\| = Q Gamma phi v první rezonanci | 1e-4; 3 % |
| `harmonic`, sonda v uzlu = obálka zrychlení | 1e-9 |
| `random_vibration`: RMS z PSD = RMS pole v uzlu; rozptyl von Mises = m0 | 1e-9 |
| `random_vibration`: `grms` = RMS pásma prvního tvaru | 5 % |
| `response_spectrum`: posuv a von Mises = pole | 1e-9 |
| `response_spectrum`, ploché SRS: zrychlení = 100 g sqrt(sum (Gamma phi)^2 + (1 - sum Gamma phi)^2) | 1e-9 (SRSS), 2 % (CQC) |
| `transient`, `explicit_dynamics` ve snímcích: posuv, zrychlení = pole; von Mises | 1e-12; 1e-9 |

Průměr výběru se rovná průměru uzlů jeho ploch.

### Zdroje
1. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
2. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
