# Calculator of the fatigue life

The form of the result and the self-checks: [analytic calculators](../../../docs/methods/en/analytic_members.md).

## fatigue_life

### Purpose
Fatigue life of a part whose stress history at the critical point is known (from a hand calculation or a nominal
stress), without a mesh: damage sum, life in cycles and in repetitions of the load block, safety factor on the stress
amplitude.

### Method
- S-N curve in amplitudes (Basquin with a knee): N = N_D (S_D / S)^k for S >= S_D; below the knee by the Miner variant
  (Haibach 2006, 6.2): original = fatigue limit (no damage), elementary = slope k, Haibach = k2 = 2k - 1, custom k2.
- Component fatigue strength S_D = sigma_W C_s C_d C_R / K_f (or sigma_W / K_total); sigma_W given or estimated
  f_W Rm (FKM guideline 2020: f_W of the material `group`, steel 0.45, aluminium 0.30); C_R of Shigley table 6-5.
- Mean stress: equivalent fully reversed amplitude S_ar = S_a S_D / S_A(S_m) with Goodman 1 - S_m/Rm, Gerber
  1 - (S_m/Rm)^2, Soderberg 1 - S_m/Re (a compressive mean gives no benefit); FKM (4.4.2.3) M = a_M 1e-3 Rm + b_M
  of the `group` (steel 0.35, -0.10; cast steel 0.35, 0.05; ductile iron 0.35, 0.08; malleable iron 0.35, 0.13; grey iron 0, 0.5;
  wrought aluminium 1.0, -0.04; cast aluminium 1.0, 0.20; from memory of the guideline, not verified), S_ar = the S_W of the Haigh diagram through the point by regime: R > 1 S_a (1 - M), -inf < R <= 0 S_a + M S_m,
  0 < R < 0.5 (1 + M)(S_a + M S_m / 3)/(1 + M/3), R >= 0.5 S_a (1 + M)^2/(1 + M/3); SWT S_ar = sqrt((S_a + S_m) S_a).
- Load: a constant amplitude, a spectrum (amplitude, mean, cycles) or a time series counted by rainflow (ASTM E1049-85
  (2017) 5.4.4, three-point method; the residue as half cycles; a repeated block is first rotated to its largest
  absolute value so all cycles close).
- Palmgren-Miner: D = repetitions sum n_i / N_i <= D_limit; life = D_limit / D_1 repetitions; safety j = the factor on
  all amplitudes (means fixed) at which D = D_limit (Brent's method; for the original rule the smallest such factor).
- Curves: Haigh diagram {x = S_m, S_a} of the chosen criterion through S_D, S-N curve {x = N, S_a}.

### Why this option
The nominal or local stress approach of the FKM guideline and of Haibach, for the quick life estimate before (or
instead of) a fatigue run on a mesh.

### Internal procedure
`feab_fatigue/fatigue_life.py`, `FatigueLifeCalc`; `rainflow(x, close)` (own compact counter without numba, so the
calculator starts at once).

Uniaxial stress, high-cycle fatigue (N > 1e4, elastic), linear damage accumulation without sequence effects; the
estimate from Rm has a large scatter (50 % survival).

### Checks
Self-check: the damage sum recomputed from S_ar; for an open history 2 sum(counts) = reversals - 1; D at 0.999999 j is
below and at 1.000001 j above D_limit.

### Validation
`modules/feab-fatigue/tests/test_analytic_fatigue_life.py`: the rainflow example of ASTM E1049 figure 6 (ranges 3, 4, 6, 8, 9 with 0.5, 1.5,
0.5, 1.0, 0.5 cycles) and its closed block; constant amplitude by hand for the three Miner rules (N, D, life, safety);
the six mean stress criteria and the four FKM regimes by hand; a spectrum with notch, surface and reliability factors;
a history; refusals. The reliability factors equal k_e = 1 - 0.08 z_a of [4] (the formula behind table 6-5).

### Sources
1. ASTM E1049-85 (reapproved 2017): Standard Practices for Cycle Counting in Fatigue Analysis, 5.4.4.
2. FKM guideline: Analytical Strength Assessment of Components, 7th ed., VDMA 2020, 4.2, 4.4.2.3.
3. Haibach, E.: Betriebsfestigkeit, 3rd ed., Springer 2006, 6.2.
4. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10th ed., McGraw-Hill 2015, 6.9-6.12, table 6-5.
