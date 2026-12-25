# Kalkulátor únavové životnosti

Podoba výsledku a vlastní kontroly: [analytické kalkulátory](../../../docs/methods/cs/analytic_members.md).

## fatigue_life

### Účel
Únavová životnost dílu, jehož průběh napětí v kritickém místě je znám (z ručního výpočtu nebo jako jmenovité napětí),
bez sítě: součet poškození, životnost v cyklech a v opakováních bloku zatížení, bezpečnost k amplitudě napětí.

### Metoda
- Wöhlerova křivka v amplitudách (Basquin se zlomem): N = N_D (S_D / S)^k pro S >= S_D; pod bodem zlomu podle varianty
  Minerova pravidla (Haibach 2006, 6.2): původní = mez únavy (bez poškození), elementární = sklon k, Haibach =
  k2 = 2k - 1, vlastní k2.
- Mez únavy součásti S_D = sigma_W C_s C_d C_R / K_f (nebo sigma_W / K_total); sigma_W zadaná nebo odhad f_W Rm
  (směrnice FKM 2020: f_W podle skupiny materiálu `group`, ocel 0,45, hliník 0,30); C_R podle Shigleyho tabulky 6-5.
- Střední napětí: ekvivalentní amplituda souměrného cyklu S_ar = S_a S_D / S_A(S_m) s Goodmanem 1 - S_m/Rm, Gerberem
  1 - (S_m/Rm)^2, Soderbergem 1 - S_m/Re (tlakové střední napětí nepomáhá); FKM (4.4.2.3) M = a_M 1e-3 Rm + b_M
  podle `group` (ocel 0,35, -0,10; ocelolitina 0,35, 0,05; tvárná litina 0,35, 0,08; temperovaná litina 0,35, 0,13; šedá litina
  0, 0,5; tvářený hliník 1,0, -0,04; litý hliník 1,0, 0,20; hodnoty směrnice zpaměti, neověřeno), S_ar = S_W Haighova diagramu procházejícího bodem podle oblasti: R > 1 S_a (1 - M), -inf < R <= 0 S_a + M S_m,
  0 < R < 0,5 (1 + M)(S_a + M S_m / 3)/(1 + M/3), R >= 0,5 S_a (1 + M)^2/(1 + M/3); SWT S_ar = sqrt((S_a + S_m) S_a).
- Zatížení: stálá amplituda, spektrum (amplituda, střední napětí, cykly) nebo časový průběh počítaný metodou rainflow
  (ASTM E1049-85 (2017) 5.4.4, tříbodová metoda; zbytek jako půlcykly; opakovaný blok se nejprve pootočí k největší
  absolutní hodnotě, takže se všechny cykly uzavřou).
- Palmgren-Miner: D = opakování sum n_i / N_i <= D_limit; životnost = D_limit / D_1 opakování; bezpečnost j = součinitel
  všech amplitud (střední napětí pevná), při kterém D = D_limit (Brentova metoda; u původního pravidla nejmenší takový).
- Křivky: Haighův diagram {x = S_m, S_a} zvoleného kritéria přes S_D, Wöhlerova křivka {x = N, S_a}.

### Proč tato volba
Přístup jmenovitých nebo místních napětí směrnice FKM a Haibacha pro rychlý odhad životnosti před výpočtem únavy na síti
(nebo místo něj).

### Vnitřní postup
`feab_fatigue/fatigue_life.py`, `FatigueLifeCalc`; `rainflow(x, close)` (vlastní kompaktní počítání bez numba, aby
kalkulátor začal hned).

Jednoosé napětí, vysokocyklová únava (N > 1e4, pružně), lineární kumulace poškození bez vlivu pořadí; odhad z Rm má velký
rozptyl (pravděpodobnost přežití 50 %).

### Kontroly
Kontrola: součet poškození přepočtený z S_ar; u otevřeného průběhu 2 sum(počty) = počet obratů - 1; D při 0,999999 j je
pod a při 1,000001 j nad D_limit.

### Ověření
`modules/feab-fatigue/tests/test_analytic_fatigue_life.py`: příklad rainflow z ASTM E1049, obr. 6 (rozkmity 3, 4, 6, 8, 9 s 0,5, 1,5, 0,5,
1,0, 0,5 cyklu) a jeho uzavřený blok; stálá amplituda ručně pro tři varianty Minerova pravidla (N, D, životnost,
bezpečnost); šest kritérií středního napětí a čtyři oblasti FKM ručně; spektrum s vrubovým součinitelem, součinitelem
povrchu a spolehlivosti; časový průběh; odmítnutí. Součinitele spolehlivosti jsou k_e = 1 - 0,08 z_a podle [4]
(vzorec, z něhož vychází tabulka 6-5).

### Zdroje
1. ASTM E1049-85 (potvrzena 2017): Standard Practices for Cycle Counting in Fatigue Analysis, 5.4.4.
2. Směrnice FKM: Rechnerischer Festigkeitsnachweis für Maschinenbauteile, 7. vyd., VDMA 2020, 4.2, 4.4.2.3.
3. Haibach, E.: Betriebsfestigkeit, 3. vyd., Springer 2006, 6.2.
4. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10. vyd., McGraw-Hill 2015, 6.9-6.12,
   tabulka 6-5.
