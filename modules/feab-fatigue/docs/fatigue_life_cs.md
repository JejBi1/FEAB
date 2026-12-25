# Kalkulátor únavové životnosti

Podoba výsledku a vlastní kontroly: [analytické kalkulátory](../../../docs/methods/cs/analytic_members.md). Únava modelu MKP:
[fatigue](cs.md#fatigue).

## fatigue_life

### Účel
Únavová životnost bez sítě, když je znám průběh napětí v kritickém místě (ruční výpočet nebo jmenovité napětí). Dává součet
poškození, životnost v cyklech a v opakováních bloku zatížení a bezpečnost k amplitudě napětí.

### Metoda
Wöhlerova křivka v amplitudách (Basquin se zlomem) a mez únavy součásti:

```
N = N_D (S_D / S)^k    pro S >= S_D           výchozí N_D = 1e6, k = 5
S_D = sigma_W C_s C_d C_R / K_f               nebo sigma_W / K_total
```

- `sigma_W` se zadá, nebo odhadne jako `f_W` Rm podle skupiny materiálu `group` (směrnice FKM [2]).
- C_s = `C_surface`, C_d = `C_size`. C_R podle Shigleyho tabulky 6-5 [4] ze spolehlivosti `reliability`: 50 % 1, 90 % 0.897,
  95 % 0.868, 99 % 0.814, 99.9 % 0.753, 99.99 % 0.702.
- Pod bodem zlomu (`miner`) [3]: original = mez únavy, bez poškození; elementary = sklon k; haibach (výchozí) = 2k - 1; custom = `k2`.

| `group` | f_W | a_M | b_M |
|---|---|---|---|
| ocel (steel) | 0.45 | 0.35 | -0.10 |
| ocelolitina (cast steel) | 0.34 | 0.35 | 0.05 |
| tvárná litina (ductile iron) | 0.34 | 0.35 | 0.08 |
| temperovaná litina (malleable iron) | 0.30 | 0.35 | 0.13 |
| šedá litina (grey iron) | 0.30 | 0 | 0.5 |
| tvářený hliník (wrought aluminium) | 0.30 | 1.0 | -0.04 |
| litý hliník (cast aluminium) | 0.30 | 1.0 | 0.20 |

Hodnoty a_M a b_M jsou ze směrnice zpaměti, neověřeno.

Střední napětí (`mean_stress`, výchozí goodman): ekvivalentní amplituda souměrného cyklu S_ar = S_a S_D / S_A(S_m).

| Kritérium | S_A / S_D nebo S_ar |
|---|---|
| goodman, gerber, soderberg | 1 - S_m/Rm, 1 - (S_m/Rm)^2, 1 - S_m/Re; tlakové střední napětí nepomáhá |
| swt | S_ar = sqrt((S_a + S_m) S_a) |
| fkm (4.4.2.3), R > 1 | S_ar = S_a (1 - M) |
| fkm, -inf < R <= 0 | S_ar = S_a + M S_m |
| fkm, 0 < R < 0.5 | S_ar = (1 + M)(S_a + M S_m / 3)/(1 + M/3) |
| fkm, R >= 0.5 | S_ar = S_a (1 + M)^2/(1 + M/3) |

M = a_M 1e-3 Rm + b_M, nejméně 0. S_ar kritéria fkm je S_W Haighova diagramu procházejícího bodem.

Zatížení (`load`): stálá amplituda, spektrum (amplituda, střední napětí, cykly) nebo časový průběh. Průběh počítá rainflow tříbodovou
metodou ASTM E1049-85 (2017) 5.4.4, zbytek jako půlcykly. Opakovaný blok se nejprve pootočí k největší absolutní hodnotě, takže se
všechny cykly uzavřou.

Palmgren-Miner:

```
D = opakování sum n_i / N_i <= D_limit            životnost = D_limit / D_1 opakování
```

Bezpečnost j = součinitel všech amplitud (střední napětí pevná), při kterém D = D_limit; u původního pravidla nejmenší takový.

Křivky: Haighův diagram {x = S_m, S_a} zvoleného kritéria přes S_D, Wöhlerova křivka {x = N, S_a}.

### Proč tato volba
Přístup jmenovitých nebo místních napětí směrnice FKM a Haibacha dá rychlý odhad před výpočtem únavy na síti (nebo místo něj).

### Vnitřní postup
`feab_fatigue/fatigue_life.py`; vlastní počítání rainflow bez numba, takže kalkulátor začne hned. Bezpečnost hledá Brentova metoda.

Platí pro jednoosé napětí a pružnou vysokocyklovou únavu (N > 1e4), s lineární kumulací poškození bez vlivu pořadí. Odhad z Rm má
velký rozptyl (pravděpodobnost přežití 50 %).

### Kontroly
- Vlastní kontrola: součet poškození přepočtený z S_ar; u otevřeného průběhu 2 sum(počty) = počet obratů - 1; D při 0.999999 j je
  pod a při 1.000001 j nad D_limit.
- Odmítne se: chybějící hodnoty zatížení, soderberg bez `Re`, custom bez `k2`.
- Varování: střední napětí dosáhne pevnosti (nekonečné poškození); největší napětí je nad Re (bez něj nad Rm); všechny cykly jsou
  pod mezí únavy původního pravidla (u spekter není na straně bezpečnosti).

### Ověření
`modules/feab-fatigue/tests/test_analytic_fatigue_life.py`, vše proti ručnímu výpočtu:
- příklad rainflow z ASTM E1049, obr. 6 (rozkmity 3, 4, 6, 8, 9 s 0.5, 1.5, 0.5, 1.0, 0.5 cyklu) a jeho uzavřený blok;
- stálá amplituda pro tři varianty Minerova pravidla (N, D, životnost, bezpečnost);
- kritéria středního napětí a čtyři oblasti FKM, konstanty FKM podle skupiny;
- spektrum s vrubovým součinitelem, součinitelem povrchu a spolehlivosti; časový průběh; odmítnutí;
- součinitele spolehlivosti jsou k_e = 1 - 0.08 z_a podle [4], vzorec, z něhož vychází tabulka 6-5.

### Zdroje
1. ASTM E1049-85 (potvrzena 2017): Standard Practices for Cycle Counting in Fatigue Analysis, 5.4.4.
2. Směrnice FKM: Rechnerischer Festigkeitsnachweis für Maschinenbauteile, 7. vyd., VDMA 2020, 4.2, 4.4.2.3.
3. Haibach, E.: Betriebsfestigkeit, 3. vyd., Springer 2006, 6.2.
4. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10. vyd., McGraw-Hill 2015, 6.9-6.12,
   tabulka 6-5.
