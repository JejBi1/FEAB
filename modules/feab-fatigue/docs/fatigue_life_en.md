# Calculator of the fatigue life

The form of the result and the self-checks: [analytic calculators](../../../docs/methods/en/analytic_members.md). Fatigue of an FE
model: [fatigue](en.md#fatigue).

## fatigue_life

### Purpose
Fatigue life without a mesh, when the stress history at the critical point is known (hand calculation or nominal stress). It gives
the damage sum, the life in cycles and in repetitions of the load block, and the safety factor on the stress amplitude.

### Method
S-N curve in amplitudes (Basquin with a knee) and the fatigue strength of the component:

```
N = N_D (S_D / S)^k    for S >= S_D           N_D = 1e6, k = 5 by default
S_D = sigma_W C_s C_d C_R / K_f               or sigma_W / K_total
```

- `sigma_W` is given or estimated as `f_W` Rm by the material `group` (FKM guideline [2]).
- C_s = `C_surface`, C_d = `C_size`. C_R of Shigley table 6-5 [4] from the `reliability`: 50 % 1, 90 % 0.897, 95 % 0.868, 99 % 0.814,
  99.9 % 0.753, 99.99 % 0.702.
- Below the knee (`miner`) [3]: original = fatigue limit, no damage; elementary = slope k; haibach (default) = 2k - 1; custom = `k2`.

| `group` | f_W | a_M | b_M |
|---|---|---|---|
| steel | 0.45 | 0.35 | -0.10 |
| cast steel | 0.34 | 0.35 | 0.05 |
| ductile iron | 0.34 | 0.35 | 0.08 |
| malleable iron | 0.30 | 0.35 | 0.13 |
| grey iron | 0.30 | 0 | 0.5 |
| wrought aluminium | 0.30 | 1.0 | -0.04 |
| cast aluminium | 0.30 | 1.0 | 0.20 |

a_M and b_M are from memory of the guideline, not verified.

Mean stress (`mean_stress`, default goodman): the equivalent fully reversed amplitude S_ar = S_a S_D / S_A(S_m).

| Criterion | S_A / S_D or S_ar |
|---|---|
| goodman, gerber, soderberg | 1 - S_m/Rm, 1 - (S_m/Rm)^2, 1 - S_m/Re; a compressive mean gives no benefit |
| swt | S_ar = sqrt((S_a + S_m) S_a) |
| fkm (4.4.2.3), R > 1 | S_ar = S_a (1 - M) |
| fkm, -inf < R <= 0 | S_ar = S_a + M S_m |
| fkm, 0 < R < 0.5 | S_ar = (1 + M)(S_a + M S_m / 3)/(1 + M/3) |
| fkm, R >= 0.5 | S_ar = S_a (1 + M)^2/(1 + M/3) |

M = a_M 1e-3 Rm + b_M, not below 0. S_ar of fkm is the S_W of the Haigh diagram through the point.

Load (`load`): a constant amplitude, a spectrum (amplitude, mean, cycles) or a time series. Rainflow counts the series by the
three-point method of ASTM E1049-85 (2017) 5.4.4, the residue as half cycles. A repeated block is first rotated to its largest
absolute value, so all cycles close.

Palmgren-Miner:

```
D = repetitions sum n_i / N_i <= D_limit          life = D_limit / D_1 repetitions
```

Safety j = the factor on all amplitudes (means fixed) at which D = D_limit; for the original rule the smallest such factor.

Curves: the Haigh diagram {x = S_m, S_a} of the criterion through S_D, the S-N curve {x = N, S_a}.

### Why this option
The nominal or local stress approach of the FKM guideline and of Haibach gives a quick estimate before (or instead of) a fatigue run
on a mesh.

### Internal procedure
`feab_fatigue/fatigue_life.py`; its own rainflow counter without numba, so the calculator starts at once. The safety comes from
Brent's method.

Valid for uniaxial stress and elastic high-cycle fatigue (N > 1e4), with linear damage accumulation without sequence effects. The
estimate from Rm has a large scatter (50 % survival).

### Checks
- Self-check: the damage sum recomputed from S_ar; for an open history 2 sum(counts) = reversals - 1; D at 0.999999 j is below and
  at 1.000001 j above D_limit.
- Refused: missing load values, soderberg without `Re`, custom without `k2`.
- Warnings: the mean stress reaches the strength (infinite damage); the maximum stress is above Re (without it Rm); all cycles
  are below the fatigue limit of the original rule (not conservative for spectra).

### Validation
`modules/feab-fatigue/tests/test_analytic_fatigue_life.py`, all by hand:
- the rainflow example of ASTM E1049 figure 6 (ranges 3, 4, 6, 8, 9 with 0.5, 1.5, 0.5, 1.0, 0.5 cycles) and its closed block;
- constant amplitude for the three Miner rules (N, D, life, safety);
- the mean stress criteria and the four FKM regimes, the FKM constants of the group;
- a spectrum with notch, surface and reliability factors; a history; refusals;
- the reliability factors equal k_e = 1 - 0.08 z_a of [4], the formula behind table 6-5.

### Sources
1. ASTM E1049-85 (reapproved 2017): Standard Practices for Cycle Counting in Fatigue Analysis, 5.4.4.
2. FKM guideline: Analytical Strength Assessment of Components, 7th ed., VDMA 2020, 4.2, 4.4.2.3.
3. Haibach, E.: Betriebsfestigkeit, 3rd ed., Springer 2006, 6.2.
4. Budynas, R. G., Nisbett, J. K.: Shigley's Mechanical Engineering Design, 10th ed., McGraw-Hill 2015, 6.9-6.12, table 6-5.
