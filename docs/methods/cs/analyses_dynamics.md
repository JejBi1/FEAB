# Analýzy: kmitání, odezva v čase, kontrola modelu

Kde analýza běží a co znamená výchozí hodnota „povinné“: [analýzy: statika](analyses_statics.md).

## modal

### Účel
Vlastní frekvence a tvary, participační součinitele, efektivní hmoty a tuhé tvary volného tělesa.
Výsledek je bází odezvových analýz ([vazby: basis](links.md#basis)).

### Metoda
K phi = lambda M phi s konzistentní hmotou; nejnižších `modes` tvarů.
Hustý LAPACK do 600 volných stupňů volnosti, jinak Lanczos s posunutou inverzí (ARPACK) nad jedním rozkladem K + s M v rslab,
úplnost dokázaná Sturmovým počtem ([řešiče: arpack](solvers.md#arpack)).
Tvary jsou normované hmotou (phi^T M phi = 1). Participace Gamma = phi^T M r pro šest tuhých pohybů r kolem počátku
(x, y, z, rx, ry, rz) volných stupňů volnosti; efektivní hmota Gamma^2; celková hmota r^T M r volných stupňů volnosti.
S předpětím (nepovinná vazba [base_state](links.md#base_state)): (K + K_G) phi = lambda M phi s geometrickou tuhostí statického
stavu ([buckling](analyses_nonlinear.md#buckling)): zpevnění napětím. Bez změkčení rotací, bez sledujících členů.

### Proč tato volba
Viz [řešiče: arpack](solvers.md#arpack). Efektivní hmoty jsou standardní míra kvality báze pro buzení základnou.

### Vnitřní postup
- Nastavení: `modes` 10. Analýza přijímá volné těleso (`REQUIRES_SUPPORT` False).
- Posun s = 1e-9 min(K_ii / M_ii); volné těleso používá 1e-6 min(K_ii / M_ii) a žádá o 6 tvarů více.
- Tuhý tvar volného tělesa: více než polovina jeho kinetické energie je v šesti tuhých pohybech, nebo lambda < 1e-13
  max(K_ii / M_ii) (nula v mezích zaokrouhlení: oddělená tělesa, mechanismy); jeho frekvence se uvede jako 0, největší
  vypočtená je v `info["rigid_max_Hz"]`. Samotná velikost lambda nestačí: K_ii / M_ii roste s 1/h^2, takže první ohybové
  tvary štíhlého dílu s jemnou sítí leží pod jeho 1e-8.
- Celková hmota počítá jen volné stupně volnosti: hmota ve vázaných stupních volnosti se nemůže pohybovat.
- Participace rotací je ke globálnímu počátku, ne k těžišti.
- Předpětí: nastavení `base_case` "" a nepovinná vazba `base_state` -> analýza `static`; podpory se od ní převezmou, když modální
  analýza vlastní nemá. Nulové předpětí (K_G = 0) dá bit po bitu prostou analýzu. S předpětím je posun
  1e-6 min(K_ii / M_ii): blízko kritického zatížení je K + K_G téměř singulární a posun 1e-9 ztratil Sturmův počet (změřeno při 98 %).
- Tlakové předpětí nad kritickým zatížením udělá K + K_G indefinitní: chyba „above the critical load“.
- Šrouby ([spoje: bolt](connections.md#bolt)): analýza eliminuje stejné rovnice vazeb jako `static`
  (`feab/analyses/_space.py`). K = T^T K T s nosníky šroubů. M = T^T M T hmotnosti tet10 a k tomu konzistentní
  hmotnost nosníku každého dříku a tuhé hmoty jeho hlavy, matice a podložek na jeho extra uzlech. Tuhé dosedací plochy
  nepřidávají vlastní hmotnost. Volné těleso, jehož tvary neprojdou kontrolou rezidua, se řeší znovu s posunem x 100
  (nejvýše dvakrát, `info["shift_retries"]`; potřebují to velké hmoty na tuhých plochách). Tuhé pohyby r
  jsou redukované pohyby s T r = tuhý pohyb sítě, takže Gamma, efektivní hmoty a celková hmota obsahují hmotnost šroubu.
  Předpětí K nemění. S předpětím analýzy je K_G stavu spoje (nastavení `include_preload` 1: případ předpětí +
  zatěžovací případ; 0: samotný zatěžovací případ).

### Kontroly
Reziduum každé pružné dvojice (1e-8, nebo zpětná chyba 1e-12), úplnost podle Sturma, hustota každého materiálu.
Se šrouby a s předpětím: výchozí stav a modální analýza musí mít stejné šrouby.

### Ověření
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: rtol 1e-8 (změřeno 6e-10), efektivní hmoty 1e-7.
- `tests/test_modal.py::test_cantilever_against_beam_theory_and_the_repeated_pair`: f1 na 2 % od Eulerova-Bernoulliho nosníku; násobná dvojice s 2e-3; efektivní hmota dvojice 0,613 +- 0,03.
- `tests/test_modal.py::test_free_body_has_six_rigid_modes`: efektivní hmota tuhých tvarů = hmota s 1e-6.
- `tests/test_modal.py::test_the_slow_bending_modes_of_a_slender_free_strip_are_not_rigid`: 1 x 10 x 300 mm, 59 / 163 / 319 Hz na
  0,5 % od Eulera-Bernoulliho; `test_two_separate_free_bodies_have_twelve_zero_modes`.
- `tests/test_modal.py::test_all_modes_sum_to_the_total_mass`: rtol 1e-9.
- `tests/test_modal.py::test_axial_mode_of_a_fixed_free_bar`: frekvence 1 %, podíl hmoty 8/pi^2 na 2 %.
- `tests/test_prestress.py::test_stress_stiffening_follows_the_axial_force`: kloubový sloup, f^2 = f0^2 (1 - N / N_cr) pro N / N_cr = -0,5, 0,5, 0,9
  s N_cr z `buckling` na stejné síti, rtol 5e-4 (změřeno 1e-4); `test_frequency_goes_to_zero_at_the_critical_load` (98 %: 1 %);
  `test_zero_prestress_is_the_plain_analysis_exactly`; `test_plain_frequency_against_beam_theory` (změřeno -0,1 %).
- `tests/test_fe_bolt_eigen.py::test_modal_with_a_bolt_equals_the_dense_reduced_pencil`, `test_free_bolted_assembly_total_mass_and_rigid_modes`,
  `test_prestress_with_and_without_the_preload`: viz [spoje: bolt](connections.md#bolt).

### Zdroje
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.
2. T. Ericsson, A. Ruhe: Mathematics of Computation 35 (152), 1251-1268, 1980.
3. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026 (tuhé tvary, efektivní hmota). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
4. S. P. Timoshenko, D. H. Young, W. Weaver: Vibration Problems in Engineering, 4. vydání. Wiley, 1974 (nosník s osovou silou: f^2 = f0^2 (1 + N / N_cr) pro prostě uložený nosník). (neověřeno)

## harmonic

### Účel
Ustálená harmonická odezva na síly nebo na harmonické buzení základnou ve frekvenčním rozsahu: obálky amplitudy posuvu,
napětí podle von Misese a absolutního zrychlení.

### Metoda
Dvě nezávislé metody, které se navzájem kontrolují:
- `modal` (výchozí): u(omega) = suma_j phi_j q_j + r, q_j = p_j / d_j(omega),
  d_j = lambda_j (1 + i eta) - omega^2 + i omega (2 zeta omega_j + a + b lambda_j).
  r = K^-1 F - suma_j phi_j p_j / lambda_j je statická korekce (metoda modálního zrychlení) za vynechané tvary [1].
- `direct`: (K (1 + i eta) + i omega (a M + b K) - omega^2 M) u = F v každé frekvenci; jedna symbolická analýza a jeden
  komplexní rozklad LDL^T pro každou frekvenci (rslab `SymmetricSweep`).
Buzení základnou: všechny vázané stupně volnosti se pohybují společně (tuhý stůl); u je relativní k základně; zatížení je -M r a_b.
Statická korekce nese tlumení úměrné tuhosti K: r / (1 + i (eta + omega b)). Je kvazistatická, takže je to tlumení,
které jí dá přímá metoda.
Šrouby MKP ([spoje: bolt](connections.md#bolt)): K, M a zatížení redukovaných neznámých z u = T w + c, stejně jako
báze. Odezva je lineární porucha okolo statického stavu šroubu. Vnitřní síly šroubu (N, Vy, Vz, T, My a Mz na obou
koncích) jsou ve w lineární: jejich komplexní amplitudy jsou veličina odezvy jako napětí. Celková osová síla =
N_static +/- amplituda.
Největší napětí podle von Misese za periodu komplexního napětí s = a + i b je
sqrt((A + B)/2 + sqrt(((A - B)/2)^2 + C^2)) s A = vm^2(a), B = vm^2(b), C = bilineární forma a a b.

### Proč tato volba
- Modální superpozice je levná: jeden rozklad K, vše ostatní je malé.
- Statická korekce zachová kvazistatickou část vynechaných tvarů, takže odezva je správná i pod prvním tvarem.
- Přímá metoda nemá useknutí báze a kontroluje modální metodu; modální poměrné tlumení v ní neexistuje.
- Statická korekce s tlumením K: bez něj je korekce reálná a fáze veličiny, kterou nesou vyšší tvary (síla šroubu ve
  spojeném spoji), je špatná. Změřeno na sešroubovaných deskách s eta = 0,02: imaginární část N byla 10krát menší.
- Síly šroubu jako porucha: model je lineární, takže předpětí K nemění. Celková síla ukáže, zda spoj zůstane sevřený.

### Vnitřní postup
- Nastavení: `f_min`, `f_max` (povinné), `points` 200, `spacing` log, `method` modal, `damping` 0,01, `eta` 0, `rayleigh_a` 0, `rayleigh_b` 0, `base_case` "".
- Frekvenční síť: základní síť plus 7 bodů kolem každého tvaru, f_j (1 + z x), x = -3, -1, -0,5, 0, 0,5, 1, 3,
  z = max(zeta, eta/2, 1e-4).
- Buzení `sine_base`: konstantní úroveň g nebo tabulka (Hz, g) interpolovaná v log-log; mimo tabulku nulová.
- Podpory pocházejí z analýzy báze ([vazby: supports_inheritance](links.md#supports_inheritance)).
- Konvence pohybu základny je stejná jako u CalculiX a FEA Studia: hmota spojená s vázanými stupni volnosti se nezatěžuje.
- Absolutní zrychlení = -omega^2 u + zrychlení základny, v g (9810 mm/s^2).
- Sondy ([probes](#probes)): komplexní odezva na každé frekvenci, přenos v g na g.
- Šrouby MKP (`feab/analyses/_space.py`, `_response.System`): analýza bez vlastních spojů převezme spoje své báze
  ([vazby: supports_inheritance](links.md#supports_inheritance)). Vlastní tvary báze drží jen stupně volnosti sítě.
  Přídavné neznámé (posunutí a pootočení každé tuhé plochy) se získají metodou nejmenších čtverců ze závislých řádků
  (přesně: uzly plochy sledují u_ref + theta x (x - p)). Síly šroubu z tvarů a ze statické korekce: lokální koncové
  síly T_b K_b u_e nosníku. `modal`: B(omega) = suma_j B_j q_j + B_r W / (1 + i (eta + omega b)); `direct`: B řešení.
  Uloženo pro šroub: `forces` (frekvence x 8 x stavy, komplexní).
- Statický stav šroubů: vazba `base_state` (volitelná) -> statická analýza; N_static = její stav předpětí + stav
  `base_case` ("" = jen stav předpětí). Bez vazby: F_V šroubu (bez smyku, bez ohybu). `info["bolt_preload"]` uvádí zdroj.
- Souhrn pro šroub a stav (`summary()["bolts"]`): `F_axial_amplitude` (největší přes frekvence) a jeho frekvence,
  `F_shear_amplitude`, `M_bending_amplitude` (největší přes fázi a oba konce), `M_torsion_amplitude`, statický stav,
  `F_axial_max`, `F_axial_min`. Příkaz `bolt_curves(analysis, bolt, case)`: velikost a fáze pro každou frekvenci.

### Kontroly
- Předepsané posuvy se odmítnou (použijte `sine_base`).
- `direct` s damping > 0 se odmítne (použijte eta nebo Rayleigha).
- Varování, když báze nese v buzeném směru méně než 90 % hmoty (cíl NASA-STD-5002B [3]).
- Báze musí patřit k tomuto modelu: s K a M analýzy odezvy platí K phi = lambda M phi (poměrné reziduum 1e-4 nebo zpětná
  chyba 1e-10) a phi^T M phi = 1 (1e-4) pro každý tvar, jinak chyba (například vlastní podpory bez bodové hmoty z modální
  analýzy).
- Předepjatá báze (K + K_G): stav pro K_G se ukládá s tvary a analýza odezvy (statická korekce, přímé řešení) používá
  stejnou K + K_G.
- Šrouby MKP: báze s jinými šrouby než analýza, nebo vlastní tvary, které nesledují tuhé plochy (poměrné residuum
  proložení nad 1e-6): chyba. Základní stav s jinými šrouby nebo bez stavu `base_case`: chyba.
  N_static - amplituda < 0: varování (spoj se může otevřít; lineární model se spojenými díly tam neplatí).

### Ověření
- `tests/test_response.py::test_modal_superposition_equals_the_direct_solution`: všechny křivky rtol 1e-7, von Mises rtol 1e-7.
- `tests/test_response.py::test_truncated_basis_with_static_correction_matches_direct`: posuv rtol 2e-3, zrychlení 1e-2.
- `tests/test_response.py::test_low_frequency_sine_is_the_static_inertia_load`: odezva při 0,1 Hz = statické zatížení 1 g s 1e-5.
- `tests/test_response.py::test_a_basis_of_another_model_is_refused`: ztracená bodová hmota je chyba, znovu zadané stejné
  prvky dají zděděný výsledek na 1e-9.
- `tests/test_response.py::test_the_response_on_a_prestressed_basis_has_its_stiffness`: pásek v tahu, 6 tvarů: kvazistatický
  průhyb konce = součet předepjatých tvarů na 2e-3.
- `tests/test_fe_bolt_dynamics.py::test_harmonic_bolt_force_modal_equals_direct`: dvě spojené desky s M10, 30 tvarů,
  100 ... 6000 Hz (f1 = 20,7 kHz), eta 0,02: N modálně = přímo na 1e-3 (změřeno 6e-4; 10 tvarů 3,6e-3: sílu šroubu
  nesou vyšší tvary), smyk a ohyb na 1e-4, při 100 Hz 1e-5.
- `tests/test_fe_bolt_dynamics.py::test_harmonic_low_frequency_bolt_force_is_the_static_one`: 0,5 Hz, osová a příčná
  síla: N, smyk a ohyb = statické síly šroubu při stejném zatížení (změřeno 4e-10, mez 1e-6).
- `tests/test_fe_bolt_dynamics.py::test_base_state_gives_the_static_state_and_a_separation_warning`: N_static = stav
  předpětí + `base_case` připojené statické analýzy na 1e-12; zatížení s amplitudou nad N_static dá varování.
- `tests/test_fe_bolt_dynamics.py::test_the_mode_shapes_are_recovered_in_the_reduced_unknowns`: K phi = lambda M phi
  získaných redukovaných tvarů na 1e-7, phi^T M phi = 1 na 1e-9.

### Zdroje
1. R. E. Cornwell, R. R. Craig, C. P. Johnson: On the application of the mode-acceleration method to structural engineering problems. Earthquake Engineering and Structural Dynamics 11 (5), 679-688, 1983.
2. R. W. Clough, J. Penzien: Dynamics of Structures, 2. vydání. McGraw-Hill, 1993 (modální superpozice, Rayleighovo tlumení). (neověřeno)
3. NASA-STD-5002B, oddíl 4.9.1.2: součty efektivní hmoty „often above 80 percent, with a goal of being greater than 90 percent“. NASA, 10. 3. 2026.

## random_vibration

### Účel
Efektivní hodnota (RMS, 1 sigma) odezvy na stacionární náhodné zrychlení základny zadané spektrální hustotou (PSD).

### Metoda
Pro každý výstup se z modální superpozice se statickou korekcí určí komplexní přenos H(f) na jednotkové zrychlení základny.
Rozptyl je integrál |H(f)|^2 S(f) df lichoběžníkovým pravidlem. Několik buzení `random_base` v jednom stavu je
nekorelovaných (jejich rozptyly se sčítají). RMS napětí podle von Misese je Segalmanův ekvivalent sqrt(E[sigma^T P sigma]) [2]:
integrál vm^2(Re H) + vm^2(Im H) krát S(f).
Šrouby MKP: přenos každé vnitřní síly šroubu H_B(f) = suma_j B_j H_j + B_r / (1 + i (eta + omega b)), jako u
`harmonic`. Její PSD je |H_B|^2 S(f), její RMS odmocnina z integrálu. RMS smyku je sqrt(var Vy + var Vz), RMS ohybu
sqrt(var My + var Mz) horšího konce (stejná kvadratická forma jako RMS podle von Misese).

### Proč tato volba
- Metoda ve frekvenční oblasti je přesná pro lineární soustavu a stacionární gaussovský vstup.
- RMS podle von Misese dle Segalmana je přesné; von Mises z RMS složek není.
- Jednotvarový odhad podle Milese [1] je jen kontrola; metoda bere všechny tvary a statickou korekci.

### Vnitřní postup
- Nastavení: `f_min` 0, `f_max` 0 (0 = rozsah tabulek PSD), `points` 200, `spacing` log, tlumení jako u `harmonic`, `base_case` "".
- Síť: základní síť plus 41 bodů kolem každého tvaru, f_j (1 + z x) s x = 2 tan(t), t od -1,45 do 1,45:
  vrcholy jsou široké jen asi 2 z f_j, z = zeta + eta / 2 + a / (2 w_j) + b w_j / 2 každého tvaru (všechna nastavení tlumení).
- Výsledky jsou 1 sigma; souhrn uvádí i 3 sigma (`max_3sigma`). `input_grms` = sqrt(integrál S df) pro každý stav.
- Pole: `u_rms_mm`, `von_mises_rms_MPa`, `acc_rms_g`; křivky `input_psd_g2Hz`, `max_acc_psd_g2Hz`.
- Momenty `vm_eq` (n, 4, nc): m0, m1, m2, m4 [MPa^2 Hz^p] procesu ekvivalentního napětí podle von Misese, pro spektrální únavu ([fatigue](../../../modules/feab-fatigue/docs/cs.md#fatigue)).
- Přenos absolutního zrychlení -omega^2 H + d je bezrozměrný (g na g základny), a proto násobí vstupní PSD v g^2/Hz přímo.
- Sondy ([probes](#probes)): PSD odezvy na každé frekvenci, RMS, 3-sigma a Milesovy kontroly v souhrnu.
- Šrouby MKP: redukovaná soustava, statický stav a vazby jako u `harmonic`. Uloženo pro šroub: `psd` (frekvence x 8 x
  stavy) [N^2/Hz, (N mm)^2/Hz]. Souhrn: `F_axial_rms`, `F_axial_3sigma`, `F_shear_rms`, `M_bending_rms`,
  `M_torsion_rms`, statický stav, `F_axial_max` / `F_axial_min` = N_static +/- 3 sigma.

### Kontroly
- Síly ve stavu se odmítnou (jen náhodné buzení základnou).
- Varování při méně než 90 % efektivní hmoty jako u `harmonic`.
- Šrouby MKP: jako u `harmonic`; varování o otevření spoje používá N_static - 3 sigma.

### Ověření
- `tests/test_response.py::test_random_tip_rms_against_the_single_mode_formula`: RMS konce na 3 % od jednotvarového vzorce; `input_grms` s 1e-3.
- `tests/test_response.py::test_random_acceleration_below_the_first_mode_equals_the_input`: pod prvním tvarem se konstrukce pohybuje
  se základnou: RMS zrychlení konce = vstupní grms na 1 %, největší PSD zrychlení = vstupní PSD na 2 %.
- `tests/test_response.py::test_the_random_response_does_not_depend_on_the_grid`: 150 a 3000 bodů, Rayleigh a, b nebo eta: 0,5 %.
- `tests/test_fe_bolt_dynamics.py::test_random_bolt_psd_is_the_harmonic_transfer_and_its_rms_the_integral`: PSD síly
  šroubu = |N na g harmonické analýzy|^2 x S na společných frekvencích na 1e-9; RMS = odmocnina lichoběžníkového
  integrálu PSD na 1e-12.

### Zdroje
1. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
2. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
3. NASA-STD-5002B, oddíl 4.9.1.2 (cíl efektivní hmoty 90 %). NASA, 10. 3. 2026.

## response_spectrum

### Účel
Špičková odezva na ráz základny zadaný spektrem rázové odezvy (SRS).

### Metoda
Tvar j odpovídá špičkovým modálním posuvem |Gamma_j . d| SRS(f_j) / omega_j^2 (SRS čtené jako pseudozrychlení).
Modální špičky se kombinují metodou SRSS nebo CQC s korelací podle Der Kiureghiana [1, 2]:
rho_ij = 8 zeta^2 (1 + r) r^1,5 / ((1 - r^2)^2 + 4 zeta^2 r (1 + r)^2), r = omega_j / omega_i.
Chybějící hmota (to, co spočtené tvary nenesou) je statická korekce krát zrychlení nulové periody (SRS při
nejvyšší frekvenci); přičítá se metodou SRSS.
Šrouby MKP: každá vnitřní síla šroubu se kombinuje jako složka napětí (modální špičky B_j krát modální špička se
znaménkem, SRSS nebo CQC, plus B_r ZPA metodou SRSS). Špička smyku = sqrt(Vy^2 + Vz^2) zkombinovaných složek, špička
ohybu stejně pro horší konec.

### Proč tato volba
- Metoda spektra odezvy je standardní rychlý odhad pro ráz; CQC je správná i pro blízké tvary.
- Člen chybějící hmoty zachová kvazistatickou část vynechaných tvarů.

### Vnitřní postup
- Nastavení: `combination` srss, `damping` 0,05 (jen pro CQC; Q spektra SRS by mu mělo odpovídat), `base_case` "".
- Posuvy a složky napětí se kombinují po složkách; von Mises se počítá ze zkombinovaných složek
  (běžná praxe; znaménka složek se ztratí).
- Několik směrů `shock_base` v jednom stavu se kombinuje metodou SRSS.
- Tabulka SRS se interpoluje v log-log. Nad tabulkou má tvar hodnotu nejvyšší frekvence (ZPA: sleduje základnu). Pod tabulkou
  pokračuje její první sklon (tabulka, která tam klesá: její první hodnota) s varováním, když tam leží buzený tvar: zadejte
  SRS od nižší frekvence.
- Sondy ([probes](#probes)): špičkové hodnoty stejnou kombinací, špičkové absolutní zrychlení v g.
- Šrouby MKP: redukovaná soustava, statický stav a vazby jako u `harmonic`. Uloženo pro šroub: `peak` (1 x 8 x stavy).
  Souhrn: `F_axial_peak`, `F_shear_peak`, `M_bending_peak`, `M_torsion_peak`, statický stav, N_static +/- špička.

### Kontroly
Síly ve stavu se odmítnou. Varování při méně než 90 % efektivní hmoty jako u `harmonic`. Šrouby MKP: jako u
`harmonic`; varování o otevření spoje používá N_static - špička.

### Ověření
- `tests/test_response.py::test_shock_tip_against_the_dominant_mode`: posuv konce SRSS na 3 % od dominantního tvaru; CQC = SRSS na 1 % pro oddělené tvary.
- `tests/test_response.py::test_a_shock_spectrum_above_the_first_mode_still_loads_it`: ploché SRS od 10 Hz a od 500 Hz (nad prvním
  tvarem) dají stejný posuv; druhé s varováním.
- `tests/test_fe_bolt_dynamics.py::test_srs_bolt_peak_is_the_hand_mode_combination`: 4 tvary, SRSS: špička osové síly
  šroubu = ruční kombinace modálních sil šroubu a chybějící hmoty ze samostatného řídkého řešení K^-1 (-M r) na 1e-6;
  modální zatížení = -Gamma_z báze na 1e-9.

### Zdroje
1. A. Der Kiureghian: A response spectrum method for random vibration analysis of MDF systems. Earthquake Engineering and Structural Dynamics 9 (5), 419-435, 1981.
2. E. L. Wilson, A. Der Kiureghian, E. P. Bayo: A replacement for the SRSS method in seismic analysis. Earthquake Engineering and Structural Dynamics 9 (2), 187-192, 1981. (neověřeno)

## transient

### Účel
Implicitní dynamika konstrukcí: časový průběh posuvů při zatížení, které se mění v čase (časové průběhy zatížení),
nebo při průběhu zrychlení základny. Zatížení bez průběhu je skok v t = 0.

### Metoda
HHT-alpha [2] (Newmark [1] pro alpha = 0):
M a_{n+1} + (1 + alpha)(C v_{n+1} + K u_{n+1}) - alpha (C v_n + K u_n) = (1 + alpha) F_{n+1} - alpha F_n,
beta = (1 - alpha)^2 / 4, gamma = (1 - 2 alpha) / 2, -1/3 <= alpha <= 0.
Zatížení má stejné vážení alpha jako vnitřní síly [2].
Konzistentní hmota, Rayleighovo tlumení C = a M + b K. Jeden rozklad c0 M + c1 C + (1 + alpha) K,
c0 = 1/(beta dt^2), c1 = (1 + alpha) gamma / (beta dt), slouží všem krokům a všem stavům.
Zatížení stavu: F(t) = F_0 + součet_i a_i(t) F_i. F_0 = zatížení bez průběhu, F_i = zatížení s vlastním průběhem a_i(t).
Průběh zrychlení základny: všechny podepřené stupně volnosti se pohybují společně se zrychlením a_b(t) d (tuhý stůl).
Odezva je relativní vůči základně. Zatížení je -M r d a_b(t), r = tuhé posunutí volných stupňů volnosti.
Změna teploty v čase: dT(t) = dT_0 + součet_j a_j(t) dT_j + dT_h(t). Teplotní síla je v dT lineární, takže je
f_th(dT_0) + součet_j a_j(t) f_th(dT_j) + f_th(dT_h(t)). dT_h(t) = průběh nestacionární tepelné analýzy
(`follow_source_time`), lineárně mezi jejími výstupními snímky. Napětí každého výstupního snímku používají teplotní
přetvoření alpha dT(t) v čase snímku.
Šrouby MKP ([spoje: bolt](connections.md#bolt)): neznámé jsou redukované neznámé w z u = T w + c. K = T^T K T,
M = T^T M T + hmoty nosníků šroubů. S předpětím je počáteční stav statický stav předpětí u_0 = K^-1 k g B
(N = F_V v každém předepjatém šroubu), v klidu. Zatížení předpětím k g B zůstává v každém stavu po celou dobu.

### Proč tato volba
- alpha = 0 (průměrné zrychlení) je bezpodmínečně stabilní, nemá numerické tlumení a zachovává celkovou energii
  lineární netlumené soustavy s konstantním zatížením.
- alpha < 0 tlumí nejvyšší frekvence (frekvence sítě).
- Každý krok je stabilní; volí se podle přesnosti: asi T/20 nejvyššího sledovaného tvaru a krátký proti nejrychlejší
  změně průběhu.
- Každé zatížení má vlastní průběh, takže jeden stav může spojit konstantní zatížení a puls.
- Zatížení od základny -M r d a_b má stejnou konvenci jako analýzy odezvy (`harmonic`, `random_vibration`,
  `response_spectrum`): hmota vázaná na podepřené stupně volnosti zatížení nedostane.
- Předpětí šroubu jako počáteční stav: start z nuly s předpětím jako skokem rozkmitá šroub i desky. Takové kmitání
  není fyzikální (spoj je sestavený před dějem). Statický stav předpětí je rovnováha: F(0) - K u_0 je jen ostatní
  zatížení, takže průběh začne bez nepravého kmitání.

### Vnitřní postup
- Nastavení: `end_time` (povinné), `dt` (povinné), `frames` 10, `rayleigh_a` 0, `rayleigh_b` 0, `alpha` 0.
- Průběh: pole `curve` u `force`, `pressure` a `acceleration`. Tvary:
  `table` = lineárně mezi body (čas, součinitel), mimo tabulku platí krajní hodnoty; `period` > 0 tabulku opakuje
  (časy bodů leží mezi 0 a periodou);
  `ramp` = 0 do `start`, lineárně na 1 v `start` + `duration`, potom 1;
  `half_sine` = sin(pi (t - start) / duration) během pulsu, mimo něj 0;
  `sine` = sin(2 pi `frequency` (t - start)) od `start` po dobu `duration` (0 = bez konce), mimo ni 0.
  Ostatní analýzy (například `static`) používají zatížení se součinitelem 1.
- `base_acceleration_history`: `direction` a `table` bodů (čas s, zrychlení g), nebo `curve` krát úroveň `g`.
  Směr se normalizuje.
- Diskrétní model drží každé zatížení s průběhem jako samostatný vektor (`curve_F`, `curve_case`) vedle F_0
  (`F_step`). Úplné F (součinitel 1) zůstává pro ostatní analýzy.
- Bez průběhů a bez buzení základny program použije dosavadní cestu: skokové zatížení, bit po bitu.
- Předepsané posuvy jsou v čase konstantní a působí jako skok.
- Změny teploty: bez průběhu skok v t = 0. `uniform_temperature` a `temperature_field` mají `curve` (změna je
  a(t) (T - T_ref)). `temperature_field` s `follow_source_time` = true bere teplotu nestacionárního tepelného zdroje
  v každém čase: lineárně mezi jeho výstupními snímky, po jeho konci poslední snímek. Průběh nebo `time` spolu
  s `follow_source_time` se odmítne. Ostatní analýzy používají součinitel 1, nebo konec zdroje.
- Uložení: `dT_step` (změny bez průběhu), `dT_curve` (n x průběhy) s `dT_curve_case`, `dT_follow<i>` (n x snímky zdroje)
  s `dT_follow<i>_t`. Teplotní síla každého snímku zdroje se spočítá jednou (volné stupně volnosti x snímky).
  Paměť: 2 x uzly x snímky pro teploty plus 3 x uzly x snímky pro síly, ve float64; například 100 000 uzlů a 100
  snímků = 0,4 GB. Méně snímků tepelné analýzy stojí méně paměti, ale interpolace mezi nimi je hrubší. Cena je jedna
  sestava teplotních sil na snímek.
- Napětí se změnou teploty v čase: dopočet napětí výstupních snímků bere dT v čase každého snímku
  (`Recorder.results`, jeden dopočet). Sondy berou dT v každém kroku. Snímek a sonda ve stejném čase tedy používají
  stejnou teplotu. Bez změny v čase je dopočet stejný jako dříve, bit po bitu.
- Počáteční zrychlení a0 = M^-1 (F(0) - K u_0) pochází z metody sdružených gradientů na konzistentní matici hmotnosti
  s její diagonálou jako předpodmíněním (`transient.initial_acceleration`, relativní reziduum 1e-12, po sloupcích);
  konzistentní matice hmotnosti škálovaná diagonálou je dobře podmíněná, takže desítky iterací nahradí rozklad M (45
  625 uzlů, 2 sloupce: 7,4 s / špička 1,5 GB -> 1,1 s / 4 MB, shoda na 2,4e-13). Jen když metoda nekonverguje za 1000
  iterací, M se rozloží. Bez předpětí šroubů u_0 = 0.
- Šrouby MKP (`feab/analyses/_space.py`, `_dynamics.bolt_start`): prostor neznámých sestaví T^T K T a T^T M T + hmoty
  nosníků (dřík, hlava, matice, podložky). Zatížení jsou T^T F. Zatížení od základny používá redukované tuhé posunutí,
  takže hmoty šroubů dostanou také -m a_b. Zatížení zrychlením zatíží i hmoty šroubů (s jeho průběhem).
  Předpětí: jeden další rozklad K, jednotkové stavy "šroub j prodloužený o 1 mm", C g = F_V
  (`constraints.preload_gaps`), u_0 = suma_j g_j x_j. Recorder ukládá vnitřní síly každého šroubu v každém kroku:
  N, Vy, Vz, T a My, Mz u hlavy a u matice, CELKOVÉ síly (s předpětím). Uložení: klíč výsledku `bolts`
  (ns x 8 x nc pro šroub). Souhrn pro šroub a stav: `F_axial_max`, `F_axial_min` s jejich časy, `F_axial_final`,
  `F_shear_max`, `M_bending_max`, `M_torsion_max`, `preload_N`. Příkaz `bolt_curves(analysis, bolt, case)`.
- Energie ve výstupních snímcích: 0,5 v^T M v + 0,5 u^T K u - W. W = u^T F pro skokové zatížení, jinak práce
  zatížení lichoběžníkovým pravidlem v každém kroku. Max |u| v každém kroku.
- Výstupní snímky: relativní posuvy, napětí podle von Misese a absolutní zrychlení v g
  (relativní zrychlení + zrychlení základny; `accel_g`).
- Napětí se dopočítají jen ve výstupních snímcích.
- Sondy ([probes](#probes)): průběh v každém časovém kroku (ne jen ve výstupních snímcích).

### Kontroly
alpha mimo [-1/3, 0], záporné tlumení, materiál bez hustoty: chyba.
Průběh bez bodů, časy, které nerostou, rampa nebo půlsinus bez kladné doby, sinus bez kladné frekvence: chyba.
Buzení základny sinem, PSD nebo SRS v časové integraci: chyba. Kontrola rovnováhy není.
Šrouby MKP: změna teploty ve stejné analýze je chyba (teplotní prodloužení šroubu a roztahující se dosedací plochy
jsou jen ve `static`). Osová síla šroubu pod nulou v některém kroku je varování: spoj se otevře a lineární model se
spojenými díly tam neplatí. C předpětí není záporně definitní: chyba (jako `static`).

### Ověření
- `tests/test_dynamics.py::test_newmark_keeps_the_energy_and_doubles_the_static_tip`: rozsah energie pod 1e-9 práce; maximum = dvojnásobek statického (dynamický součinitel) na 3 %.
- `tests/test_dynamics.py::test_damped_response_settles_on_the_static_solution`: do 1e-3 od statického řešení.
- `tests/test_dynamics.py::test_hht_damps_and_stays_stable`: alpha = -0,1, energie klesá.
- `tests/test_load_curves.py::test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same`: konstantní průběh dává stejné posuvy jako skok, bit po bitu.
- `tests/test_load_curves.py::test_slow_ramp_gives_the_static_solution_without_overshoot`: doba náběhu 20 T1, maximum 1,006 krát statické, konečný stav do 0,5 %.
- `tests/test_load_curves.py::test_half_sine_pulse_against_the_closed_form_modal_series`: půlsinus délky T1 na prutu, maximum do 0,06 % od uzavřené modální řady [4] (200 tvarů; první tvar nese 89 % maxima).
- `tests/test_load_curves.py::test_ramped_constant_base_acceleration_gives_the_static_inertia_solution`: 100 g pomalou rampou, posuv konce do 0,6 % od rho a L^2 / (2 E), absolutní zrychlení do 0,8 % od 100 g.
- `tests/test_thermal_curves.py::test_a_slow_temperature_ramp_gives_the_static_thermal_solution`: dT 100 K rampou
  20 T1, konečný stav do 1 % od statického teplotního řešení (změřeno 0,46 %; explicitní 0,013 %), maximum
  1,007 alpha dT L (mez 1,01).
- `tests/test_thermal_curves.py::test_stresses_take_the_thermal_strain_of_each_frame`: prut držený na obou koncích,
  napětí podle von Misese 0 v t = 0 a E alpha dT na konci (změřeno 6e-5, mez 1 %).
- `tests/test_thermal_curves.py::test_follow_source_time_tracks_the_heat_history`: prut ohřívaný na jednom konci; posuv
  konce v každém snímku (také mezi dvěma tepelnými snímky) proti alpha integrál (T(z, t) - T_ref) dz: největší rozdíl
  0,3 % konečné hodnoty (mez 1 %); statická analýza bere konec zdroje.
- `tests/test_thermal_curves.py::test_without_a_temperature_curve_the_result_is_unchanged`: konstantní průběh, bit po bitu.
- `tests/test_thermal_curves.py::test_frame_and_probe_stresses_take_the_temperature_of_the_same_time`: rampa dT; sonda
  v uzlu se rovná napětí podle von Misese snímku v časech snímků a snímky se rovnají dopočtu s dT(t) v čase každého
  snímku, na 1e-9 E alpha dT (také `explicit_dynamics`).
- `tests/test_fe_bolt_dynamics.py::test_transient_with_the_preload_only_stays_at_rest`: dvě spojené desky, M10,
  F_V = 10 kN, žádné jiné zatížení: N = F_V v každém kroku (změřeno 2e-16 poměrně, mez 1e-6), posuv = statický stav
  předpětí na 1e-8.
- `tests/test_fe_bolt_dynamics.py::test_transient_step_load_settles_to_the_static_bolt_force`: skoková zatížení
  s Rayleighovým tlumením (zeta asi 0,5 pro první tvar), 20 T1: síla šroubu minus předpětí = statická síla šroubu
  ve stavu (změřeno N 1,2e-7, smyk 5e-9, ohyb 5e-8 poměrně; mez 1e-4).
- `tests/test_fe_bolt_dynamics.py::test_a_temperature_change_with_bolts_is_refused_in_the_time_integrations`.

### Zdroje
1. N. M. Newmark: A method of computation for structural dynamics. Journal of the Engineering Mechanics Division, ASCE 85 (EM3), 67-94, 1959.
2. H. M. Hilber, T. J. R. Hughes, R. L. Taylor: Improved numerical dissipation for time integration algorithms in structural dynamics. Earthquake Engineering and Structural Dynamics 5 (3), 283-292, 1977 (vážení zatížení s alpha). (neověřeno)
3. T. J. R. Hughes: The Finite Element Method: Linear Static and Dynamic Finite Element Analysis. Dover, 2000.
4. A. K. Chopra: Dynamics of Structures, 4. vydání. Prentice Hall, 2012 (odezva na půlvlnu sinusového pulsu; superpozice tvarů). (neověřeno)

## explicit_dynamics

### Účel
Explicitní dynamika konstrukcí pro krátké děje: ráz, otřes, šíření vln. Zatížení se může měnit v čase (časové průběhy
zatížení) a průběh zrychlení základny může pohybovat podporami.

### Metoda
Centrální diference se soustředěnou (HRZ) hmotou M_L:
u_{n+1} = u_n + h v_{n+1/2},
a_{n+1} = M_L^-1 (F(t_{n+1}) - K u_{n+1} - C v_{n+1/2}),
v_{n+3/2} = v_{n+1/2} + h a_{n+1}.
Druhý řád, podmíněně stabilní: h < (2 / omega_max)(sqrt(1 + xi^2) - xi), xi = poměrné tlumení nejvyššího tvaru [1].
Zatížení dílčího kroku se bere v čase jeho posuvu. Časové průběhy a zrychlení základny: jako `transient`, se
soustředěnou hmotou v zatížení od základny -M_L r d a_b(t).
Šrouby MKP: hmota HRZ se redukuje stejnou maticí T. M_L je potom blokově diagonální: volné stupně volnosti sítě mají
své diagonální hmoty a každý šroub má jeden blok 12 x 12 na svých čtyřech přídavných uzlech (hmoty jeho dvou tuhých
ploch a hmota nosníku šroubu). M_L^-1 je přesná, blok po bloku.

### Proč tato volba
- Žádný rozklad a žádná paměť pro rozklad: jen součiny K u a diagonála (se šrouby: diagonála a malé bloky).
- Blok hmoty šroubu: uzly tuhé plochy se pohybují jako jedno tuhé těleso. T^T diag(m) těchto uzlů T je přesná hmota
  tuhé plochy (hmota, statický moment a setrvačnost k p). Jeho diagonála ztratí rotační setrvačnost plochy. Blok hmoty
  nosníku (konzistentní, s hlavou, maticí a podložkami) zůstane ve stejném bloku. Blok je malý (12 x 12), takže jeho
  přesná inverze nic nestojí.
- Kritický krok je asi čas, za který vlna napětí projde nejmenším prvkem, takže metoda se hodí pro krátké děje.
  Implicitní `transient` se hodí pro pomalé.
- Dílčí kroky jsou krátké, takže metoda sleduje rychlé pulsy bez zvláštního nastavení kroku.

### Vnitřní postup
- Nastavení: jako `transient` bez alpha, navíc `max_substeps` 1e6.
- Průběhy, `base_acceleration_history` a změny teploty v čase (`curve`, `follow_source_time`): stejná pole, tvary,
  uložení, paměť a dopočet napětí jako `transient`. Teplotní síla dílčího kroku se bere v čase jeho posuvu, stejně
  jako ostatní zatížení.
- omega_max z lambda = min(Geršgorin, 1,1 krát mocninný odhad), xi = 0,5 (b omega_max + a / omega_max);
  použitý krok je 0,9 krát tlumená mez. Zadané dt (výstupní krok) se rozdělí na stejné dílčí kroky.
- Tlumení úměrné hmotě používá rychlost v půlkroku (první řád v tlumení).
- Start: a_0 = M_L^-1 (F(0) - K u_0), v_{1/2} = 0,5 h a_0 (v klidu; u_0 = stav předpětí šroubů, jinak 0).
- Šrouby MKP (`Space.lumped_mass`): M_L = T^T diag(m_HRZ) T + bloky hmot nosníků šroubů. Vazby se najdou jako souvislé
  složky mimodiagonálních členů; každá složka (jeden šroub, 12 neznámých) se invertuje rozkladem na vlastní čísla
  (kladně definitní, jinak chyba). Stabilita: největší vlastní číslo M_L^-1/2 K M_L^-1/2 (stejná mocninná metoda
  a Geršgorinova mez jako bez šroubů, na transformované matici), takže bloky šroubů jsou v mezi zahrnuté. Předpětí:
  JEDEN rozklad K pro počáteční stav (jen když má některý šroub předpětí); samotné kroky žádný rozklad nemají. Síly
  šroubů v každém kroku a souhrn: jako `transient`.
- Bez průběhů a bez buzení základny program použije dosavadní cestu: skokové zatížení, bit po bitu.
- Energie: jako `transient`; práce proměnného zatížení lichoběžníkovým pravidlem v každém dílčím kroku.
- Výstupní snímky: relativní posuvy, napětí podle von Misese a absolutní zrychlení v g.
- Rezerva 1,1 u mocninného odhadu není záruka ([jádro: mass](kernel.md#mass)).
- Sondy ([probes](#probes)): průběh v každém kroku dt (ne jen ve výstupních snímcích; podkroky se neukládají).

### Kontroly
Více dílčích kroků než `max_substeps`, NaN v řešení: chyba. Kontroly průběhů a buzení základny: jako `transient`.
Šrouby MKP: jako `transient`; blok soustředěné hmoty, který není kladně definitní nebo který váže více než 60 neznámých:
chyba.

### Ověření
- `tests/test_dynamics.py::test_explicit_agrees_with_implicit`: průběh max |u| do 3 % maxima implicitního výsledku;
  rozsah energie pod 1e-4 práce; použitý krok je pod kritickým krokem.
- `tests/test_load_curves.py::test_implicit_and_explicit_agree_on_a_pulse`: půlsinusový puls, průběh max |u| do 0,08 % maxima implicitního výsledku.
- `tests/test_load_curves.py::test_ramped_constant_base_acceleration_gives_the_static_inertia_solution`: posuv konce do 0,02 %, absolutní zrychlení do 0,07 % od 100 g.
- `tests/test_load_curves.py::test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same`.
- `tests/test_thermal_curves.py::test_a_slow_temperature_ramp_gives_the_static_thermal_solution`: také s
  `explicit_dynamics`. Test sledování tepelného průběhu (sekundy) je pro explicitní kritický krok (na tom prutu asi
  0,1 us) příliš dlouhý, proto běží jen s `transient`.
- Absolutní zrychlení jednotlivých uzlů se s `transient` neporovnává: při síle na konci dávají všechny tvary stejný
  podíl zrychlení konce a soustředěná a konzistentní hmota se tam liší asi o 20 %.
- `tests/test_fe_bolt_dynamics.py::test_explicit_agrees_with_implicit_for_the_bolt_force`: dvě spojené desky
  s předepjatým M10, rampa síly za 2 T1: průběh síly šroubu minus F_V do 5 % maxima implicitního výsledku (změřeno
  1,4 % při dt = T1/40, 2,8 % při T1/160: soustředěná proti konzistentní hmotě), max |u| do 1 %.
- `tests/test_fe_bolt_dynamics.py::test_the_explicit_lumped_mass_keeps_the_mass_of_the_bolts`: r^T M_L r = hmota HRZ
  volných stupňů volnosti + hmota šroubu na 1e-12; M_L^-1 M_L x = x a M_L^-1/2 M_L^-1/2 M_L x = x na 1e-9.
- `tests/test_fe_bolt_dynamics.py::test_transient_with_the_preload_only_stays_at_rest`: také explicitně, N = F_V
  v každém kroku (změřeno 0).

### Zdroje
1. T. Belytschko, W. K. Liu, B. Moran, K. Elkhodary: Nonlinear Finite Elements for Continua and Structures, 2. vydání. Wiley, 2014 (kritický krok s tlumením). (neověřeno)
2. E. Hinton, T. Rock, O. C. Zienkiewicz: A note on mass lumping and related processes in the finite element method. Earthquake Engineering and Structural Dynamics 4 (3), 245-249, 1976.
3. A. K. Chopra: Dynamics of Structures, 4. vydání. Prentice Hall, 2012 (odezva na půlvlnu sinusového pulsu). (neověřeno)

## model_check

### Účel
Kontroly kvality objemového modelu před výpočtem zatížení: hmotové vlastnosti, tvary volného tělesa, deformační energie
tuhých pohybů (NASA-STD-5002B 4.9.3.1 [LAR 69] a, b, c, d), reakce při jednotkovém 1 g a kvalita připojené modální báze.
Jeden výpočet dá tabulku: každá kontrola má hodnotu, mez, stav (vyhovuje, nevyhovuje, varování, nelze použít), odkaz a vysvětlení.

### Metoda
- Hmotové vlastnosti: tuhá matice hmotnosti R^T M R konzistentní hmoty všech stupňů volnosti (podpory se nepoužijí),
  R = šest tuhých pohybů kolem počátku. Dá hmotu, těžiště, tenzor setrvačnosti k počátku a k těžišti a hlavní momenty.
- Tvary volného tělesa: nejnižších 6 + `free_modes` tvarů modelu bez podpor (vlastní řešič analýzy `modal`).
  Frekvence tuhých tvarů jsou Ritzovy hodnoty K na 6 nejnižších vypočtených vektorech.
- Deformační energie: 0,5 r^T K r a |K r| šesti jednotkových tuhých pohybů (1 mm, 1 rad kolem těžiště), K bez podpor.
- Jednotkové 1 g: statika s podporami pod 9810 mm/s^2 v X, Y a Z; součet reakcí proti tíze.
- Modální báze (vazba `basis`, nepovinná): kumulativní efektivní hmota v každém směru; nejvyšší tvar proti 1,5 x `cutoff_Hz`.
- Singularity uzlů: stupně volnosti K bez podpor, které nemají tuhost.
- Jednotková teplota (termoelastická kontrola ECSS-E-ST-32-03): model na staticky určité podpoře 3-2-1 (uzel a: x, y, z;
  uzel b daleko od a: dvě složky napříč a-b; uzel c daleko od přímky a-b: složka ve směru normály roviny a-b-c; uzly
  vázané rovnicemi se nepoužijí; podpory a pružiny se pominou) pod rovnoměrným +1 K s alfa každého materiálu (teplotní
  síly tet10 analýzy `static`). Model s jednou alfa se volně roztáhne, největší napětí von Mises musí být pod 1e-6 x
  E alfa dT.

### Proč tato volba
Kontroly NASA-STD-5002B najdou chyby modelu, které výpočet zatížení neukáže: chybnou hmotu, uzemnění (tuhý pohyb, který
ukládá energii), mechanismy (více než 6 nulových tvarů) a neúplnou modální bázi. Jeden typ analýzy je drží pohromadě s odkazy,
takže je protokol může citovat. Kontrola 1 g ve standardu není; je to běžná průmyslová praxe a najde cesty zatížení do země,
které podpory nevidí.

### Vnitřní postup
- Nastavení: `free_modes` 4, `target_mass` 0 t (0 = bez kontroly), `mass_tol` 0,01, `target_cg_x/y/z` 0 mm, `cg_tol` 0 mm
  (0 = bez kontroly), `cutoff_Hz` 0 (0 = bez kontroly). Analýza přijímá volné těleso (`REQUIRES_SUPPORT` False).
- Mez tuhých tvarů 1e-4 Hz (LAR 69 a). Ve float64 nemohou frekvence tuhých tvarů klesnout pod mez zaokrouhlení uložené K,
  f_floor = sqrt(eps max |r|^T |K| |r| / r^T M r) / (2 pi). Jemná tuhá síť má f_floor nad 1e-4 Hz (ocel, tet10 10 mm:
  asi 1e-2 Hz). Pak je mezí f_floor a stav je varování, ne selhání; důkazem, že model není uzemněný, je kontrola deformační energie.
- Nevyhovuje: počet tvarů pod mezí není 6, nebo první pružný tvar je pod 1e3 x mez (konvence FEAB).
- Mez deformační energie: 1e-10 x max K_ii x max |r|^2 (energie) a 1e-10 x max K_ii x max |r| (síla). To je výchozí
  hodnota MSC Nastran GROUNDCHECK, ne hodnota NASA.
- 1 g: tíha W = m g, m z hmotových vlastností; vyhovuje, když |součet reakcí + součet zatížení| / W <= 1e-6 v každém směru.
  Model bez podpor dá "nelze použít"; mechanismus dá selhání.
- Efektivní hmota: 90 % a obvyklých 80 % je cíl standardu, ne požadavek: nižší hodnota je varování.
  Báze má být s vetknutým základem (LAR 26); báze volného tělesa dá varování.
- Další bloky tuhosti diskrétního modelu (`arrays` `stiffness_conn`, `stiffness_blocks`) se přidají ke K, takže pružina do
  země se ukáže v kontrolách volného tělesa, deformační energie a 1 g.
- Jednotková teplota: `MATERIAL_DATA` = relace zkopíruje pole materiálů (alfa); nevyhovuje = jedna alfa a napětí nad
  mezí, s uzlem největšího napětí; varování = díly s různou alfa (napětí je dané návrhem); nelze použít = žádný materiál
  s alfa. Kontrola najde prvky, které se neroztahují s konstrukcí: tuhé plochy bodových hmot (RBE2), tuhé spoje, šrouby
  a vazbové rovnice uvnitř modelu. Opěrné plochy FE šroubů se roztahují s dílem a nosníky šroubů se prodlouží o alfa L
  jako ve `static` (posuny na 1 K: `con_th1_dof`, `con_th1_off`, `con_beam_gth1`); tuhá plocha bodové hmoty nebo tuhého
  vzdáleného zatížení se neroztahuje, a proto ji kontrola najde.
- Šrouby ([spoje: bolt](connections.md#bolt)): každá kontrola používá redukované neznámé eliminace vazeb:
  K = T^T K T s nosníky šroubů, M = T^T M T a k tomu hmotnost šroubu (dřík, hlava, matice, podložky), tuhé pohyby převedené přes T.
  Hmotové vlastnosti zahrnují hmotnost šroubů (`bolt_mass_t`). Kontrola 1 g zatíží i hmotnost šroubů.
  Singulární stupeň volnosti bodu tuhého tělesa je pojmenovaný jako takový.

### Kontroly
Shoda matice hmotnosti a integrace po prvcích (hmota a těžiště s 1e-9; se šrouby integrace přidá hmotnost
každého šroubu v jeho těžišti `cg_mm`); každá kontrola, kterou nelze provést, nevyhoví s důvodem.

### Ověření
- `tests/test_model_check.py::test_mass_properties_of_a_box_against_the_closed_form`: hmota rho V, těžiště a tenzory setrvačnosti (těžiště, počátek) s 1e-9.
- `tests/test_model_check.py::test_free_free_six_rigid_modes_below_the_nasa_limit`: 6 tuhých tvarů pod 1e-4 Hz (hrubý kvádr 2 m).
- `tests/test_model_check.py::test_fine_stiff_mesh_is_at_the_rounding_floor_warning_not_failure`: tuhé tvary pod f_floor.
- `tests/test_model_check.py::test_rigid_motion_strain_energy_is_zero`: energie pod 1e-14 max K_ii max |r|^2.
- `tests/test_model_check.py::test_unit_gravity_reactions_equal_the_weight`: reakce = tíha s 1e-9.
- `tests/test_model_check.py::test_grounded_model_fails_strain_energy_and_free_free`: pružina 1 N/mm do země nevyhoví ve 3 kontrolách.
- `tests/test_model_check.py::test_session_without_and_with_a_modal_basis`: nepovinná vazba, efektivní hmota, mezní frekvence.
- `tests/test_fe_bolt_eigen.py::test_model_check_passes_on_the_bolted_assembly`: dvě sešroubované desky, hmota = síť + šroub
  s 1e-12, 6 tuhých tvarů, poměr sil tuhých pohybů pod 1e-12, reakce 1 g = tíha i se šroubem.
- `tests/test_model_check.py::test_unit_temperature_of_one_material_is_stress_free`: poměrné napětí pod 1e-9.
- `test_unit_temperature_finds_a_rigid_face_and_two_alphas`: tuhá bodová hmota na horní ploše nevyhoví a největší
  napětí je na té ploše; spojené díly z oceli a hliníku dají varování.
- `tests/test_fe_bolt_eigen.py::test_unit_temperature_of_the_bolted_assembly_is_stress_free`: desky a M10 s jednou alfa
  vyhoví.

### Zdroje
1. NASA-STD-5002B: Load Analyses of Spacecraft and Payloads. NASA, 10. 3. 2026, 4.9.3.1 [LAR 69] (kontroly modelu), 4.9.1.2 [LAR 51] (cíl efektivní hmoty), 4.4.2.2 [LAR 26] (1,5 x mezní frekvence). https://standards.nasa.gov/standard/NASA/NASA-STD-5002
2. ATA Engineering: FEA model checking procedures (jednotková tíže, tvary volného tělesa); webinář o uzemnění (práh GROUNDCHECK 1e-10 x největší diagonální tuhost). https://ata-e.com/resources/fea-model-checking-procedures (neověřeno proti příručce MSC)
3. N. J. Higham: Accuracy and Stability of Numerical Algorithms, 2. vydání. SIAM, 2002 (mez zaokrouhlení kvadratické formy).
4. ECSS-E-ST-32-03C: Space engineering - Structural finite element models. ESA-ESTEC, 2008 (kontroly modelu). (neověřeno)

## probes

### Účel
Odezva ve zvolených bodech modelu, například v místě, kde na panelu sedí přístroj. Sonda je bod nebo výběr ploch.
Ukládá jen křivky, ne celá pole. Sondy zaznamenávají analýzy `harmonic`, `random_vibration`, `response_spectrum`,
`transient` a `explicit_dynamics`.

### Metoda
- Bod, `location` interpolate: program najde prvek tet10, ve kterém bod leží. Newtonovy iterace na zakřiveném
  zobrazení prvku dají místní souřadnice (r, s, t). Váhy jsou 10 tvarových funkcí N_i(r, s, t). Hodnota sondy je
  sum_i N_i v_i pro každou uzlovou veličinu v.
- Bod, `location` node: nejbližší uzel, váha 1.
- Výběr: prostý průměr přes uzly jeho ploch. Rohové a středové uzly mají stejnou váhu.
- Napětí sondy je interpolovaný uzlový (průměrovaný) tenzor napětí. Von Mises je von Mises tohoto tenzoru.
- Absolutní zrychlení v g = relativní zrychlení + zrychlení základny.

Podle typu analýzy:
- `harmonic`: komplexní hodnota na každé frekvenci (amplituda a fáze): posuv, absolutní zrychlení, složky napětí.
  Von Mises: největší hodnota přes fázi. Přenos (transmissibility) = absolutní zrychlení / amplituda buzení základny
  (g na g) a amplituda buzení.
- `random_vibration`: jednostranné PSD na každé frekvenci sítě: složky posuvu, složky absolutního zrychlení, složky
  napětí a ekvivalentní PSD von Mises G_vm = (vm^2(Re H) + vm^2(Im H)) S(f), kvadratická forma podle Segalmana [1],
  a PSD buzení. RMS = odmocnina lichoběžníkového integrálu přes tutéž síť.
- `response_spectrum`: špičkové hodnoty v sondě kombinací analýzy (SRSS nebo CQC) a chybějící hmota. Špičkové
  absolutní zrychlení: tvar j přidá své pseudozrychlení -phi_j p_j SRS(f_j); chybějící hmota přidá
  (d + sum_j phi_j p_j) ZPA (p_j = -Gamma_j . d).
- `transient`, `explicit_dynamics`: průběh v každém časovém kroku dt, ne jen ve výstupních snímcích: posuv, absolutní
  zrychlení, složky napětí a von Mises. Explicitní podkroky se neukládají.

### Proč tato volba
- Interpolace tvarovými funkcemi dá hodnotu přímo v bodě, mezi uzly. Program hlásí náhradu uzlem, takže uživatel ví,
  ke kterému bodu hodnoty patří.
- Průměr přes výběr je pohyb tuhého přístroje upevněného na plochu.
- Jen křivky: sonda stojí několik čísel na časový krok nebo frekvenci. Paměť analýzy neroste s počtem sond úměrně síti.
- PSD von Mises podle kvadratické formy dá po integraci RMS podle Segalmana. PSD samotné hodnoty von Mises neexistuje.
- Milesův vzorec [2] je jednotvarová kontrola RMS. Není to výsledek.

### Vnitřní postup
- Příkaz `add_probe(analysis, name, point | selection, quantities, location, tolerance)`. Přidá prvek `probe`
  (doména tool) do seznamu `probes` analýzy. `quantities`: libovolné z displacement, acceleration, von_mises, stress;
  výchozí první tři.
- Diskretizace: jeden řádek vah přes uzly na sondu (pole CSR `probe_ptr`, `probe_node`, `probe_w`) a popis každé
  sondy v `info["probes"]` (metoda, prvek, místní souřadnice, vzdálenost).
- Bod těsně mimo síť (zakřivená plocha za tětivou, zaokrouhlovací chyba) se přesune na nejbližší prvek, když je v
  toleranci. Tolerance `tolerance` [mm]; 0 = 5 % velikosti prvku u bodu. Když to selže, program vezme nejbližší uzel v
  toleranci a popis to uvede (metoda "node").
- Časové integrace: posuv a zrychlení sondy se ukládají v každém kroku. Ukládají se také posuvy záplaty prvků kolem
  uzlů sondy. Na konci dá jedno dopočítání napětí na této záplatě napětí všech kroků. Záplata má všechny prvky kolem
  uzlů sondy, takže uzlové průměry jsou stejné jako na celé síti. Změna teploty v čase použije změnu každého kroku.
- Výsledky: `probes[name][key]`. Klíče u_mm, acc_g, transmissibility, input_g, S_MPa, von_mises_MPa (`harmonic`,
  `response_spectrum`, `transient`, `explicit_dynamics`); u_psd_mm2Hz, acc_psd_g2Hz, S_psd_MPa2Hz,
  von_mises_psd_MPa2Hz, input_psd_g2Hz (`random_vibration`). Osa 0 = frekvence, časový krok nebo jeden řádek
  (špičkové hodnoty). Zůstanou jen klíče požadovaných veličin.
- Souhrn (`summary`): pro každou sondu a zatěžovací stav špičky s jejich frekvencí nebo časem. Náhodné kmitání: RMS,
  RMS složek, 3-sigma, špička PSD a dvě Milesovy kontroly s Q = 1 / (2 zeta) ve špičce PSD sondy f_n:
  `grms` = sqrt(pi/2 f_n G_out(f_n) / Q) ze špičky sondy, `grms_sdof` = sqrt(pi/2 f_n Q G_in(f_n)).
  Rozhodnutí vlastníka (29. 11. 2026): hlavní kontrolní hodnota je `grms`, klasický Miles zůstává vedle jako `grms_sdof`.
- Příkaz `probe_curves(analysis, probe, quantity, case)`: křivky jako JSON se 6 platnými číslicemi; komplexní hodnoty
  jako velikost a fáze ve stupních; hodnota, která neexistuje (bez buzení základny), je null.

### Kontroly
- Sonda v typu analýzy, který sondy nezaznamenává: chyba (`add_probe` i diskretizace).
- Není zadán právě jeden z bodu a výběru, neznámá veličina, jméno použité dvakrát: chyba.
- Bod mimo síť dál, než je tolerance: chyba.

### Ověření
- `tests/test_probes.py::test_locate_interpolates_inside_and_refuses_outside`: tvarové funkce reprodukují bod na
  1e-10 mm; v uzlu je váha tohoto uzlu 1; bod 1e-4 mm mimo se přesune na síť; 10 mm mimo: chyba.
- `tests/test_probes.py::test_harmonic_transmissibility_at_the_tip`: na 1 Hz |T| = 1 na 1e-4; v první ohybové rezonanci
  |T| = Q Gamma phi jednoho tvaru na 3 %; sonda v uzlu = obálka zrychlení v tomto uzlu na 1e-9.
- `tests/test_probes.py::test_random_psd_of_a_probe_integrates_to_the_field_rms`: RMS z PSD sondy (posuv, zrychlení,
  von Mises) = RMS pole v tomto uzlu na 1e-9; rozptyl von Mises = m0; Milesův `grms` = RMS pásma prvního tvaru na 5 %.
- `tests/test_probes.py::test_response_spectrum_probe_at_a_node_equals_the_field`: posuv a von Mises = pole na 1e-9;
  zrychlení při plochém SRS = 100 g sqrt(sum (Gamma phi)^2 + (1 - sum Gamma phi)^2) na 1e-9 (SRSS), 2 % (CQC).
- `tests/test_probes.py::test_transient_probe_history_at_every_step_equals_the_frames` (`transient`, `explicit_dynamics`):
  ve výstupních snímcích posuv a absolutní zrychlení = pole na 1e-12, von Mises na 1e-9; průměr výběru = průměr uzlů
  jeho ploch.
- `tests/test_probes.py::test_probe_refusals`, `tests/test_probes.py::test_probes_are_saved_with_the_project`.

### Zdroje
1. D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field: An efficient method for calculating RMS von Mises stress in a random vibration environment. Journal of Sound and Vibration 230 (2), 393-410, 2000.
2. J. W. Miles: On structural fatigue under random loading. Journal of the Aeronautical Sciences 21 (11), 753-762, 1954.
