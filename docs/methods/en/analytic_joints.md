# Calculators: bolts, welds, plates

The form of a result and the sign conventions: [calculators: members](analytic_members.md).

A weld is a line with a throat thickness a; the mesh has no weld bodies.

## bolt_joint

### Purpose
One concentric bolted joint by VDI 2230 Part 1: compliances, load factor, assembly preload and tightening torque, embedding,
thermal preload change, residual clamp force, slip, working stress, fatigue, surface pressure and thread stripping.
Optionally the bolt resistances of EN 1993-1-8:2005.

### Method
VDI 2230 Part 1:2015 [1], concentric clamping and loading:
- Bolt compliance delta_S = sum of the pieces: head l_SK / (E A_N) with l_SK = 0.5 d (hexagon) or 0.4 d (socket),
  shank pieces L / (E A), free thread l / (E A_d3), engaged thread 0.5 d / (E A_d3), nut 0.4 d / (E_M A_N) or tapped thread 0.33 d / (E_M A_N).
- Clamped parts: the deformation cone with tan(phi) of the guideline:
  through-bolt joint (DSV) 0.362 + 0.032 ln(beta_L / 2) + 0.153 ln y, tapped joint (ESV) 0.348 + 0.013 ln beta_L + 0.193 ln y,
  beta_L = l_K / d_W, y = D_A / d_W with the real outside diameter D_A of the basic solid.
- Two cones start at the two bearing faces (each with its own bearing diameter and the same angle) and meet; where the cone
  reaches D_A it continues as a sleeve. delta_P is integrated exactly layer by layer, with the E of each layer.
- Load factor Phi_K = delta_P / (delta_S + delta_P); tapped joint Phi_K = (delta_P + delta_M) / (delta_S + delta_P).
  Phi_n = n Phi_K; F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A.
- Assembly preload F_M,zul = A_0 nu R_p0.2 / sqrt(1 + 3 [3/2 d_2/d_0 (P / (pi d_2) + 1.155 mu_G)]^2);
  torque M_A = F_M (0.16 P + 0.58 d_2 mu_G + mu_K D_Km / 2), D_Km = (d_W + d_h) / 2.
- f_Z of the table by roughness: thread + bearing faces + inner interfaces; with a transverse load F_Q the larger values of
  the table (roughness 10 to 40 um: 3 + 2 x 4.5 + 2.5 um instead of 3 + 2 x 3 + 2). (All values of the table checked against [15].)
- Embedding F_Z = f_Z / (delta_S + delta_P). Thermal preload change for every temperature case:
  dF_Vth = (alpha_S dT_S l_K - sum alpha_i t_i dT_P) / (delta_S + delta_P), positive = loss.
- Residual clamp force F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth (largest loss); F_S,max = F_M,max + F_SA + largest gain.
- Working stress sigma_red = sqrt(sigma_z^2 + 3 (k_tau tau)^2), k_tau = 0.5.
- Fatigue limit sigma_ASV = 0.85 (150 / d + 45) (thread rolled before heat treatment); rolled after heat treatment
  (2 - F_Sm / F_0.2min) sigma_ASV.
- Thread stripping by Alexander [2]: shear areas A_SGM, A_SGS, strength ratio R_S, factors C1 (nut dilation), C2, C3 (thread bending);
  m_ges,min = m_eff,min + m_zu with the allowance m_zu = 2 P (VDI 2230-1:2015, 5.5.5, eq. (213) [1]; the 2015 edition changed
  1.2 P to 2 P [10]) so that the bolt breaks before the thread strips. The breaking force of the bolt for
  m_eff,min is F_mS = R_m,max A_s with R_m,max = 1.2 R_m,min of the property class [10]; the shear strengths and R_S use R_m,min.
  The stripping forces F_mGM, F_mGS use the effective engaged length m_eff = m - 2 P of the given length m.
- Standard nut exemption: ISO 898-2 [13] designs a regular nut (style 1, ISO 4032) or a high nut (style 2, ISO 4033) so that
  it mates with bolts up to a property class. Nut class 5, 6, 8, 10, 12 mates with bolts up to 5.8, 6.8, 8.8, 10.9, 12.9
  (5.2.1, clause 6, table 2). A nut of a higher class can replace a nut of a lower class. ISO/TR 16224 [14] gives the design
  criteria so that stripping does not occur under static tensile overload. Thus the stripping and engagement-length rows
  are informative (they do not count) when all these conditions are true: a steel bolt of ISO 898-1, a regular or high nut,
  a coarse thread M5 ... M39, a nut class not below the bolt class, and no `m_engaged` and no `Rm_M`.
  Otherwise the rows count. Thin nuts (style 0, classes 04, 05) are not designed to prevent stripping (5.2.2), so
  the rows count for them too.
- EN 1993-1-8 option [3], table 3.4: shear alpha_v f_ub A / gamma_M2 (alpha_v 0.6 for 4.6, 5.6, 8.8 or the shank, else 0.5),
  tension k2 f_ub A_s / gamma_M2 (k2 0.9, countersunk 0.63), combined F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1,
  punching 0.6 pi d_m t_p f_u / gamma_M2, bearing k1 alpha_b f_u d t / gamma_M2 (a plate between two shear planes takes the
  force of both, 2 F_v,Ed); slip 3.9 with F_p,C = 0.7 f_ub A_s; gamma_M2 = gamma_M3 = 1.25.

#### Load introduction factor n
- What n is. The working load F_A does not enter the clamped parts at the head and at the nut. It enters at a point
  inside the clamped parts. n tells where this point is, as a fraction of the grip l_K. n = 1: the load enters
  directly under the head and under the nut. n = 0: the load enters at the interface (the joint plane).
  The load introduction height is n l_K.
- What n does. n scales the load factor: Phi_n = n Phi_K. The bolt gets the additional force F_SA = Phi_n F_A.
  The clamped parts lose the force F_PA = (1 - Phi_n) F_A.
- A large n gives a larger F_SA and a larger stress amplitude in the bolt (fatigue, working stress).
  A small n gives a larger F_PA, so the residual clamp force against opening and slip becomes smaller.
  Thus no single value of n is conservative for all checks. Do not use a guessed n = 0.5. Give n, or get n from table 2.
- Joint types of VDI 2230 picture 22 (words only, from mechCalc [7]; the picture of the standard was not available). The basic solid is the part of the
  clamped block that the preload compresses. The connecting solids are the parts that bring the working load into
  the basic solid.
  - SV1: the upper connecting solid is at the top face, the lower connecting solid is at the bottom face.
  - SV2: the upper connecting solid is a little below the top face, the lower one is at the bottom face.
  - SV3: the mirror of SV2: the upper one is below the top face, the lower one is above the bottom face.
  - SV4: the lower edge of the upper connecting solid is at half the plate height, the lower one is at the bottom face.
  - SV5: the upper position as in SV4, the lower connecting solid a little above the bottom face.
  - SV6: both connecting solids are near the interface, one just above it and one just below it.
- Quantities of the table (all in mm):
  - h: height between the head and the nut. Usually h = l_K. A tapped joint (ESV): h is the height of the upper plate only.
    With a countersunk thread, h starts at the start of the thread. A sleeve under the head or the nut is not part of h.
  - l_A: distance from the basic solid to the load introduction point in the connecting solid. Concentric load: l_A = 0.
  - a_k: distance from the edge of the preloading area to the load introduction point at the basic solid.
  - A tapped joint can only be SV1, SV2 or SV4 (the threaded part is the lower plate). The program refuses SV3, SV5, SV6 for it.
- Table 2 of VDI 2230 Part 1:2015, page 62 [6]: n for the ratios l_A/h and a_k/h. A group of four columns starts with **l_A/h = ...**; in the group the columns are a_k/h = 0, 0.1, 0.3, >= 0.5.
  The values come from the FVA Workbench 9.2 help [6], which quotes the table. They were not compared with the printed standard.

| SV \ a_k/h | **l_A/h = 0**: 0 | 0.1 | 0.3 | >= 0.5 | **l_A/h = 0.1**: 0 | 0.1 | 0.3 | >= 0.5 | **l_A/h = 0.2**: 0 | 0.1 | 0.3 | >= 0.5 | **l_A/h = >= 0.3**: 0 | 0.1 | 0.3 | >= 0.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SV1 | 0.70 | 0.55 | 0.30 | 0.13 | 0.52 | 0.41 | 0.22 | 0.10 | 0.34 | 0.28 | 0.16 | 0.07 | 0.16 | 0.14 | 0.12 | 0.04 |
| SV2 | 0.57 | 0.46 | 0.30 | 0.13 | 0.44 | 0.36 | 0.21 | 0.10 | 0.30 | 0.25 | 0.16 | 0.07 | 0.16 | 0.14 | 0.12 | 0.04 |
| SV3 | 0.44 | 0.37 | 0.26 | 0.12 | 0.35 | 0.30 | 0.20 | 0.09 | 0.26 | 0.23 | 0.15 | 0.07 | 0.16 | 0.14 | 0.12 | 0.04 |
| SV4 | 0.42 | 0.34 | 0.25 | 0.12 | 0.33 | 0.27 | 0.16 | 0.08 | 0.23 | 0.19 | 0.12 | 0.06 | 0.14 | 0.13 | 0.12 | 0.03 |
| SV5 | 0.30 | 0.25 | 0.22 | 0.10 | 0.24 | 0.21 | 0.15 | 0.07 | 0.19 | 0.17 | 0.12 | 0.06 | 0.14 | 0.13 | 0.10 | 0.03 |
| SV6 | 0.15 | 0.14 | 0.14 | 0.07 | 0.13 | 0.12 | 0.10 | 0.06 | 0.11 | 0.11 | 0.11 | 0.06 | 0.10 | 0.10 | 0.08 | 0.03 |

- How to read the table. Calculate the ratios x = l_A/h and y = a_k/h. Find the row of the joint type. Interpolate
  linearly in x and in y (bilinear interpolation in the cell of the grid). A ratio above the last column (">= 0.3",
  ">= 0.5") takes the last column; the program does not extrapolate and gives a warning. Negative l_A or a_k, or h <= 0, are refused.
- Worked reading (kadkraft example [9], SV4, l_A = 0, a_k = 3.89 mm, h = l_K = 42 mm): x = 0, y = 3.89 / 42 = 0.0926.
  Between a_k/h = 0 (0.42) and 0.1 (0.34): n = 0.42 - 0.926 x 0.08 = 0.346. The printout gives n = 0.35 and the load
  application height 14.53 mm = 0.3459 x 42 mm.
- The classic method (`load_introduction = "classic"`): n = 1. The load acts at the head and at the nut, as in the Czech
  handbooks [11, 12] (F0 = F (psi + c1 / (c1 + c2))). The bolt then gets the largest additional force; the residual clamp
  force is the largest. Use it to compare with these handbooks, not as a conservative value for the clamp force.
- Warnings: n <= 0.2 (the joint can open; the simplified method of VDI 2230 can be outside its limits, 5.2.2.2);
  layers of different E with the table (the table is for a homogeneous block); a bending moment M_b (n and Phi_n are for
  concentric clamping and loading only).
- The bending moment M_b of the bolt goes with F_A, its range is M_b (1 - F_A,min / F_A). The fatigue row has it:
  sigma_a = |range of F_SA| / (2 A_s) + range of M_b / (2 W_s), W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi). The static bending
  row is informative.

### Why this option
- VDI 2230 is the established method for highly stressed bolted joints; it gives the preload chain (assembly, embedding,
  temperature, working load) that a resistance code alone does not give.
- EN 1993-1-8 gives the design resistances of steel structures; both views are in one result, and the rows keep them apart.
- The exact layer-wise cone integration covers parts of several materials and different bearing diameters.
  The old FEA Studio code used the mean of 1/E and stopped the cone iteration after 3 steps (port review C2, C3).

### Internal procedure
- Input is a plain joint description: the clamped layers (thickness, E, alpha) from the head side, d_W, d_h, D_A, shank pieces. No CAD positions.
- Defaults from the tables (see `fastener_data`): pitch ISO 261, d_W of the head / nut, d_h ISO 273 medium.
- D_A not given: y = D_A,Gr / d_W is solved as a self-consistent fixed point (wide plate). This is not a VDI rule; the result says so in `validity`.
- `d_W_nut` None with a tapped joint: the ESV cone goes into the threaded part (w = 2); a value makes the end face a bearing face, as in VDI annex B1.
- Embedding table (um): roughness < 10, 10-40, 40-160 gives thread 3, 3, 3; bearing face 2.5, 3, 4; interface 1.5, 2, 3;
  with a transverse load 3, 3, 3; 3, 4.5, 6.5; 2, 2.5, 3.5.
- Load introduction factor n: give exactly one of `n` (0 ... 1), `load_introduction_table` (joint type SV1 ... SV6, h,
  l_A >= 0, a_k >= 0 in mm) or `load_introduction = "classic"` (n = 1). With none of them, the input is refused (no default).
  The result gives `n`, `n_origin` (input, table with the type, h, l_A/h, a_k/h, the clipping and the four corner values,
  or classic with the citation), `load_introduction_height` = n l_K and `Phi_n`.
- Engagement length: R_m,max = 1.2 R_m,min of the bolt class, or the given `Rm_max` (not below R_m,min).
  ISO 898-1 gives only R_m,min; the factor 1.2 is the VDI 2230 convention as HEXAGON computes it [4, 10].
  The result gives `Rm_max` and `Rm_max_source`. A custom bolt material gets a warning (give `Rm_max`).
- Length allowance m_zu = 2 P: the result gives `m_zu`, `m_zu_source`, `m_eff` (= m - 2 P), `m_eff_min` and `m_ges_min`.
  With this allowance and R_m,max a standard ISO 4032 nut can fail the engagement-length row (M10 8.8, m = 8.4 mm:
  m_ges,min = 8.63 mm). With a nut of the matching class this row is informative (standard nut exemption, see Method).
- Nut inputs: `nut_class` (04, 05, 5, 6, 8, 10, 12; None = the class that matches the bolt class: 8 for 8.8, 10 for 10.9,
  12 for 12.9) and `nut_style` (regular, high, thin). Classes 04 and 05 must have `nut_style = "thin"`, and a thin nut must
  have class 04 or 05. A thin nut needs `m_engaged` (the ISO 4035 heights are not in the table).
  A high nut uses the ISO 4032 height when it is checked (conservative; warning).
- Default Rm of the nut thread: R_m,min of the bolt for a nut class not below the bolt class (as before);
  100 x the nut class for a lower class; 100 x the second digit for a thin nut (approximate values).
  A nut class below the bolt class gives a warning.
- The result `stripping` gives `exempt` and `nut` (`class`, `style`, `Rm_M`, `Rm_M_source`, `exempt`, `reason`, `source`).
  An exempt row has the reason and the source in its `note`. `reason` of a checked nut names the failed conditions.
- p_G not given: no surface pressure row, with a warning.
- Several temperature cases: the largest loss reduces the residual clamp force, the largest gain raises F_S,max. E does not depend on the temperature.
- Rows: assembly preload (counts only for a given preload), clamp force, working stress, slip (with F_Q), fatigue (with a load range;
  counts only for steel classes of ISO 898-1), surface pressure, bending (informative: eccentric loading is not implemented),
  thread stripping and engagement length.
- Thread stripping of a tapped joint needs `m_engaged` and `Rm_M`; else it is not assessed (warning). tau_B / Rm of the bolt is an approximate table value.
- Bolt classes outside EN 1993-1-8 table 3.1 (9.8, 12.9, custom) make the EN rows informative with f_ub = Rm.
- Units: the tightening torque is in N mm (`M_A`) and also in N m (`M_A_Nm`).

### Checks
Self-check: F_SA + F_PA = F_A (1e-9); D_A,Gr = d_W + w l_K tan(phi) (1e-9); the fixed point y d_W = D_A,Gr (1e-9, without D_A);
for one material and equal bearing diameters the layer-wise delta_P equals the closed formula of the guideline (1e-12);
for a given torque M_A(F_M,max) equals the torque (1e-12).

### Validation
- `tests/test_analytic_bolts.py::test_vdi_2230_annex_b1`: VDI 2230-1:2015 annex B1 (piston on a piston rod, ISO 4762 M12 x 60, 10.9, tapped)
  as computed by HEXAGON SR1+ V19.8 [4]: all compliance pieces, delta_S, delta_P, Phi_K, F_Z, F_M,zul, M_A, F_SA, F_PA, F_KR,min,
  F_S,max, sigma_red, S_F, sigma_AS, S_D, p_B, D_A,Gr, phi agree to the printed digits.
  n = 0.35 is given directly, as in the HEXAGON screen. Table 2 with the B1 data (SV4, l_A = 0, a_k = 3.89, h = 42) gives
  0.3459, which rounds to 0.35.
- `test_vdi_2230_annex_b1_engagement_length`: R_m,max = 1248 MPa (1.2 x 1040) and R_S = 0.988 agree with the HEXAGON screen [4].
  The screen prints "m tr = h M - 2,0 P" = 14.5 mm (m_geo = 18 mm), "m eff min Rmmax VDI 2230" = 9.5 mm and the
  ratio m tr / m min = 1.52. So 9.5 mm is m_eff,min (without the allowance), and 14.5 mm is the available effective length.
  The program gives m_eff = 18 - 2 x 1.75 = 14.5 mm, which agrees (asserted).
  The program gives m_eff,min = 7.71 mm with R_m,max (6.43 mm with R_m,min); HEXAGON gives 9.5 mm. Thus m_ges,min = 7.71 + 3.5 = 11.21 mm;
  HEXAGON does not print m_ges,min (9.5 + 3.5 = 13.0 mm follows from its values). The ratio is 1.88, not 1.52.
  The difference in m_eff,min stays. Possible causes: the program uses nominal thread dimensions without the ISO 965 tolerances
  (Ruoss [10]: with tolerances R_S > 1), and the Alexander C2 / C3 polynomials are not confirmed against the guideline text.
  The test asserts 7.71 mm as a regression value, not 9.5 mm, and m_ges,min = m_eff,min + 2 P.
- `test_load_introduction_table_kadkraft_example`: SV4, a_k = 3.89, h = 42 gives n = 0.3459 (1e-4) and n l_K = 14.53 mm, as the printout [9].
- `test_load_introduction_table_values`: corner values (SV1 at a_k/h = 0: 0.70, 0.52, 0.34, 0.16; first column 0.70, 0.57, 0.44,
  0.42, 0.30, 0.15, as mechCalc [7]), the centre of a cell, clipping above the last column, refusal of negative values.
- `test_load_introduction_inputs_are_explicit`: no n and no table is refused; n and the table together are refused; SV3 for a tapped
  joint is refused; classic gives n = 1 with the citation. `test_load_introduction_warnings`: small n, different E, clipping, M_b.
- `test_cone_closed_forms_and_layers`: layer-wise = closed formulas (DSV, ESV, cone + sleeve) to 1e-12; the wide-plate fixed point converges (more than 3 steps).
- `test_thermal_preload_change`: dF_Vth to 1e-12, its effect on F_KR,min and F_S,max to 1e-12.
- `test_vdi_preload_and_torque`, `test_vdi_compliance_shank` (1e-12), `test_settlement_that_consumes_the_preload`, `test_vdi_assess_opening_and_slip`,
  `test_vdi_fatigue_limit`, `test_auto_preload_limited_by_pressure_is_a_row`.
- `test_thread_stripping_nut_hand` (F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4.694 mm, m_ges,min 7.694 mm), `test_thread_stripping_tapped_aluminium` (R_S 0.45636, m_ges,min 9.967 mm): hand calculations with the same formulas.
- `test_vdi_assess_opening_and_slip`: the ISO 4032 nut M10 gives m_ges,min = 8.633 mm against m = 8.4 mm (the 2 P allowance).
  The row is informative (class 8 nut on an 8.8 bolt) and its note cites ISO 898-2.
- `test_standard_nut_of_the_bolt_class_is_exempt_from_stripping`: 8.8 / 8, 10.9 / 10, 12.9 / 12, a higher nut class and a
  high nut are exempt; the rows stay, informative; m_ges,min does not change.
- `test_stripping_still_checked_where_the_exemption_does_not_apply`: tapped hole, nut class below the bolt class (warning,
  Rm = 800 MPa for class 8), given `m_engaged` or `Rm_M`, thin nut, fine thread and a stainless bolt are checked;
  inconsistent nut inputs are refused.
- `test_en1993_resistances_s2`, `test_en1993_bearing_s3_and_spacing_warning`: EN 1993-1-8 resistances by hand.
- `test_bolt_joint_calculator_with_en1993`: all rows present; d_h = 11 (ISO 273 medium), d_W = 14.63 (ISO 4017).

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. E. M. Alexander: Analysis and design of threaded assemblies. SAE Technical Paper 770420, 1977, doi:10.4271/770420. (content not verified: only the abstract was read)
3. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints, table 3.4 and clause 3.9. (not verified)
4. HEXAGON Industriesoftware: VDI 2230 examples, screenshots with HEXAGON SR1+ V19.8 (example B1). https://hexagon.de/rs/vdibspe.htm (screen image878.gif read for n, Rm,max, R_S and m_eff,min)
5. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs. (gives R_m,min only)
6. FVA Workbench 9.2 help, attribute "Krafteinleitungsfaktor" (load introduction factor), PMID_19113. https://adoc.fva-service.de/help/9.2/de/attr/PMID_19113.htm
   It quotes VDI 2230 Blatt 1, VDI Verlag, Duesseldorf 2015, p. 62, table 2 (source of all 96 values; not compared with the printed standard).
7. mechCalc: VDI 2230-1 bolt calculation (section 5.2.2.2, picture 22, table 2, examples B1 and B4). https://mechcalc.net/calc/machine_elements/vdi2230-bolt-calculation
8. eAssistant handbook, chapter 14 "Bolted Joints according to VDI 2230". https://www.eassistant.eu/fileadmin/dokumente/eassistant/etc/HTMLHandbuch/en/eAssistantHandbch14.html
9. Bolted joint 01 Bolts (VDI 2230 Example 1), calculation printout (kadkraft). https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
10. F. Ruoss (HEXAGON): errata to VDI 2230-1:2014 / 2015, example B3, R11: R_m,max = 1.2 R_m,min; equation (213) of the 2015 edition: m_zu = 2 P (was 1.2 P). https://hexagon.de/rs/vdi2230e.pdf, https://www.hexagon.de/rs/vdi2230f.pdf
11. Černoch S.: Strojně technická příručka, 12th edition, SNTL, Prague 1968, volume 1, pp. 518-519: F_0 = F_p (psi +
    c_1 / (c_1 + c_2)) with the compliances c_1 (bolt) and c_2 (parts) (checked 29. 11. 2026). An earlier version of this
    list named the 13th edition (1977) by mistake; the pages are those of the 12th edition.
12. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017, p. 403.
13. ISO 898-2:2022 Fasteners - Mechanical properties of fasteners made of carbon steel and alloy steel - Part 2: Nuts with specified property classes.
    5.2.1, 5.2.2, clause 6 and table 2 read in the official preview (https://standards.iteh.ai, sample of ISO 898-2:2022).
    The 2012 edition was not read; that it has the same rule is not verified.
14. ISO/TR 16224:2012 Technical aspects of nut design (abstract read: https://knowledge.bsigroup.com/products/technical-aspects-of-nut-design;
    text not read). VDI 2230-1:2015, 5.5.5 about standard nuts: no public quotation found, not verified.
15. schweizer-fn.de, Schraubenverbindung (https://www.schweizer-fn.de/maschinenelemente/schraube/schraubenverbindung.php): the whole embedding table quoted from VDI 2230;
    dswerk.de/schraubenverbindungen-vdi-2230 quotes the row below 10 um as table 5 of VDI 2230-1:2015 (22. 12. 2026).

## bolt_group

### Purpose
Forces of equal bolts under a rigid plate: in-plane shear and torsion, axial force and bending. Optional EN 1993-1-8 rows for the most loaded bolt.

### Method
Elastic method with a rigid plate [1]. The loads act at a point (default the centroid of the bolts) and move to the centroid.
- Shear: Q_i = V / n + M_x (e_x x r_i) / sum r^2, r_i from the centroid.
- Axial: F_i = a + b y_i + c z_i, with a, b, c from N = sum F, M_y = sum z F, M_z = -sum y F (least squares).

### Why this option
The elastic method is the standard distribution for a group of equal bolts; it is simple and conservative for shear.
FEA Studio showed that a bonded FE joint concentrates the shear at the ends of a lap; the group method is the assessment rule.

### Internal procedure
- Bolt positions (y, z) in the joint plane; x is normal to the plane (N > 0 tension).
- No plate contact and no prying: negative axial forces mean that the plate presses on the joint there (warning).
- The EN rows use max |Q| and max F, which can belong to two different bolts (warning).
- One bolt or coincident bolts cannot carry a torsion moment: error.

### Checks
Self-check: the bolt forces summed back equal every applied load component (1e-9 of the load scale, times the lever arm for moments).

### Validation
`tests/test_analytic_bolts.py::test_group_shear_s3_and_torsion`: two bolts share 20 kN (10 kN each); torsion of four bolts in a square;
N with M_y; back-summed loads to 1e-9. `test_bolt_group_calculator`: sum F = N, the EN rows exist.

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints. (not verified)

## fastener_data

### Purpose
The tables of standard fasteners and weld filler metals in `feab/analytic/data/fasteners.json`, read by `feab/analytic/fasteners.py`.

### Method
- Metric ISO thread [1]: d2 = d - 0.649519 P, d3 = d - 1.226869 P, d1 = d - 1.082532 P, stress area A_s = pi/4 ((d2 + d3) / 2)^2.
- Tables, each with its standard as named in the file:

| Table | Sizes | Standard |
|---|---|---|
| pitch | M2 ... M42 | ISO 261 (coarse) |
| hex_head (s, k, d_w) | M2 ... M42 | ISO 4014 / ISO 4017, product grade A |
| socket_head (d_k, k, s, d_w) | M2 ... M36 | ISO 4762:1997 |
| nut (m) | M2 ... M42 | ISO 4032 (s and d_w as the hexagon head) |
| washer (d1, d2, h) | M2 ... M36 | ISO 7089 |
| clearance (fine, medium, coarse) | M2 ... M42 | ISO 273 |
| classes (Rm, Rp0.2, f_ub, f_yb, E, alpha, tau_B / Rm) | 4.6 ... 12.9, A2 / A4 -50 / -70 / -80 | ISO 898-1, ISO 3506-1, f_ub and f_yb of EN 1993-1-8 table 3.1 |
| fillers (Re, Rm) | 9 filler metals | ISO 14341-A, ISO 2560-A, ISO 14343-A, AWS A5.18 |

### Why this option
Data in one file with its standard per table can be checked and replaced without a code change.
A size that a table does not have is an error, never a silent estimate (the old FEA Studio tables estimated the M2 / M2.5 rows silently).

### Internal procedure
- The rows were taken from secondary web sources (manufacturer tables), not from the standards themselves.
- A check against a printed handbook [9] found agreement for M2 to M24 in these tables: ISO 273 clearance holes,
  ISO 4014/4017 heads (s, k, d_w of product grade A), ISO 4032 nut heights and ISO 7089 washers.
- The handbook [9] supplied three missing values: d_w of the hexagon head for M2 (3.07 mm) and M2.5 (4.07 mm), and the
  ISO 7089 washer of M2.5 (d1 2.7, d2 6.0, h 0.5 mm).
- The handbook lists ISO 4762 only from M3. M3 and M4 agree. The M2 and M2.5 socket-head rows stay unchecked.
- The nut uses d_w and s of the hexagon head table. The handbook gives the nut d_w separately (M2: 3.1 mm); the
  difference is below 0.05 mm.
  The program then refuses with "not sourced; give the value explicitly" instead of estimating.
- Class 8.8 has the higher minimum (Rm 830, Rp0.2 660) above d = 16 mm.
- alpha is typical (steel 11.5e-6, austenitic 16e-6 1/K); tau_B / Rm comes from the VDI 2230 literature and is approximate.
- A custom bolt material (A286, titanium, Inconel ...) takes the user's values and is not an EN 1993-1-8 class.
- The socket head row uses the 1997 edition of ISO 4762; the current edition is ISO 4762:2004 (rows not compared).

### Checks
`FastenerError` for an unknown size, class or a null value; a custom material needs 0 < Rp0.2 <= Rm, E > 0, 0 < tau_B / Rm <= 1.

### Validation
`tests/test_analytic_bolts.py::test_thread_tables` (A_s of M10 58.0, M8 36.6, M16 157, M20 245 mm^2 as ISO 898-1),
`test_small_sizes_and_clear_errors` (M2 / M2.5 values from the handbook [9]), `test_a_value_that_is_not_sourced_is_refused`, `test_custom_bolt_material`, `test_weld_filler_table`.

### Sources
1. ISO 261:1998 ISO general purpose metric screw threads - General plan; ISO 724 (basic dimensions) and ISO 965-1 (tolerances). (ISO 724 and ISO 965-1 not verified)
2. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs with specified property classes.
3. ISO 3506-1:2020 Fasteners - Mechanical properties of corrosion-resistant stainless steel fasteners - Part 1.
4. ISO 4762:2004 Hexagon socket head cap screws (the table is labelled ISO 4762:1997).
5. ISO 4014 / ISO 4017 Hexagon head bolts / screws, product grades A and B. (edition not verified)
6. ISO 4032:2012 Hexagon regular nuts (style 1). ISO 7089:2000 Plain washers - Normal series - Product grade A. ISO 273:1979 Fasteners - Clearance holes for bolts and screws.
7. EN 1993-1-8:2005, table 3.1 (nominal f_yb, f_ub). (not verified)
8. ISO 14341, ISO 2560, ISO 14343 and AWS A5.18 (filler metals; values as listed in the file). (not verified)
9. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017, ISBN 978-80-7361-111-8 (standards valid on
   1 January 2017): pages 401 (ČSN EN 20273), 412 (ČSN EN ISO 4014/4017), 420 (ČSN EN ISO 4762), 432 (ČSN EN ISO 4032),
   446 (ČSN EN ISO 7089).

## weld

### Purpose
Fillet welds as lines with a throat thickness a in the joint plane under N, V and M: throat stresses, the directional method of
EN 1993-1-8, the simplified method as information, and S-N fatigue (EN 1993-1-9 or IIW).

### Method
- Weld group: straight lines in the joint plane (y, z); x is normal to the plane. The elastic method on the throat areas folded into the plane:
  the normal stress sigma_x = c0 + c1 y' + c2 z' carries N, M_y, M_z; the in-plane shear is V / A plus the torsion of a rigid plate
  M_x r / I_p about the centroid. The integrals along each line use Simpson's rule (exact for a quadratic integrand).
- The stress is resolved on the 45 degree throat of an equal-leg fillet: sigma_perp = (sigma_x + s tau_t) / sqrt 2,
  tau_perp = (sigma_x - s tau_t) / sqrt 2, tau_par = tau_l; s = side of the weld (+1 / -1; 0 = both sides, the worse governs).
- EN 1993-1-8, 4.5.3.2 [1]: sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) and sigma_perp <= 0.9 f_u / gamma_M2.
  beta_w (table 4.1) by f_y: S235 0.8, S275 0.85, S355 0.9, S420 / S460 1.0. Simplified method 4.5.3.3: f_vw,d = f_u / (sqrt 3 beta_w gamma_M2).
- Fatigue: Delta sigma_w = sqrt(Delta sigma_perp^2 + Delta tau_perp^2), Delta tau_w = Delta tau_par; Miner sum D_sigma + D_tau with gamma_Ff gamma_Mf.
  - EN 1993-1-9 [2]: normal stress m = 3 to 5e6 cycles (0.737 FAT), m = 5 to 1e8 (cut-off 0.405 FAT); shear m = 5 to 1e8 (cut-off 0.457 FAT). Damage limit 1.0.
  - IIW [3]: normal m = 3 to the knee at 1e7, shear m = 5 to the knee at 1e8 (section 3.2). Beyond the knee m = 22 applies
    only to constant amplitude with very high numbers of cycles (section 3.2, figure (3.2)-2).
    `amplitude = "variable"` (default): a Miner sum with m2 = 2 m1 - 1 beyond the knee (5 normal, 9 shear) and the damage
    limit D = 0.5 (section 4.3.1, table {4.3}-2). For a strongly varying mean stress, section 4.3.1 and table {4.3}-1 give D = 0.2:
    set `mean_stress = "varying"`.
  - IIW, `amplitude = "constant"`: one stress range with n cycles (one spectrum entry). Section 4.3: the resistance ranges
    Delta sigma_R,k(n) and Delta tau_R,k(n) at the required cycles come from the S-N curve of section 3.2 (m = 22 beyond the knee),
    Delta sigma_R,d = Delta sigma_R,k / gamma_Mf, Delta sigma_S,d = gamma_Ff Delta sigma_w. Criterion eq. (4.2):
    (Delta sigma_S,d / Delta sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1.0 (table {4.3}-1, proportional stresses).
    For one range this is the same as the damage n / N <= 1. No Miner sum and no D = 0.5 or 0.2.

### Why this option
- Owner decision: a weld is only a line with a throat a. The weld-body model of FEA Studio needed about 450 lines of mesh code;
  the line model works with the forces of a static result or with given loads.
- The directional method is the general method of EN 1993-1-8; the simplified method is shown for information only.
- The elastic method of a weld group is the usual hand method; the back-integration check proves that the stresses carry the loads.

### Internal procedure
- Default detail categories: FAT 36 for sigma_w (EN 1993-1-9 table 8.5, detail 36*) and FAT 80 for tau_w. The code uses the normal
  curve of FAT 36. Reason: EN 1993-1-9:2005, 7.1(3) NOTE 3, puts the starred details one category lower than their test data,
  so the normal curve of 36 is the standard assessment. The alternative of NOTE 3 (category 40 with the knee at 1e7, figure 7.3)
  is not used; figure 7.3 was not read. EN 1993-1-9:2025 replaces the 2005 edition; it was not read.
- Damage limit: `D_limit`, else 1.0 for EN 1993-1-9 and for an IIW variable amplitude 0.5 (`mean_stress = "steady"`) or 0.2 (`"varying"`).
  `mean_stress = "varying"` with the EN curve gives a warning and does not change the limit.
- IIW constant amplitude: rows `fatigue_sigma`, `fatigue_tau` (range against the resistance range) and `fatigue` (eq. (4.2), CV = 1.0).
  More than one spectrum entry is refused. `D_limit` and `mean_stress = "varying"` are not used (warnings).
  The load range scales all stress components together, so the stresses are proportional (CV = 1.0).
  The result gives the design ranges, the resistance ranges, CV, the cycles and the damages n / N (information).
  `amplitude = "constant"` with the EN curve gives a warning and does not change the EN check.
- gamma_Mf default 1.15, gamma_Ff 1.0, gamma_M2 1.25.
- A filler metal weaker than the base metal lowers f_u to the Rm of the filler (EN 1993-1-8, 4.2) with a warning; filler table see `fastener_data`.
- Base material "other" (for example aluminium): the rows become informative; aluminium welds need EN 1999-1-1 with the heat-affected zone.
- a < 3 mm: warning (EN 1993-1-8, 4.5.2).
- The stresses are evaluated at both ends of every line (the extremes of the linear field).
- The bending stiffness of the throat itself is neglected; the legs are equal.
- `welds.hot_spot` (IIW type "a", 1.67 s(0.4 t) - 0.67 s(1.0 t), coarse 1.5 s(0.5 t) - 0.5 s(1.5 t)) exists for FE results; the calculator does not use it.

### Checks
Self-check: the throat stresses integrated back (2-point Gauss per line, rebuilt from the resolved components) equal every load (1e-9);
with fatigue, 2e6 cycles at FAT give D = 1 (1e-12); for an IIW constant amplitude, the resistance range at 2e6 cycles equals FAT (1e-12)
and N(Delta sigma_R(n)) = n (1e-9), for normal and shear stress.

### Validation
`tests/test_analytic_welds.py`: two longitudinal welds tau_par = F / (2 a L) = 10 MPa; a transverse weld sigma_perp = tau_perp = 50 / sqrt 2;
bending sigma_x = M y / I; a rectangle all round: torsion tau = M_x r / I_p and back-integration to 1e-12; beta_w table;
S-N curves of EN 1993-1-9 and IIW (slopes, knees, cut-offs); hot-spot weights; the calculator (limit f_u / (0.8 x 1.25), simplified row informative,
the tau cut-off, aluminium rows informative, a < 3 mm warning). `test_iiw_damage_limit_for_a_varying_mean_stress`: IIW D = 0.5 and 0.2,
EN 1.0 with a warning; the validity text cites section 4.3.1. `test_sn_range_is_the_inverse_of_sn_cycles`: both curves and amplitudes,
m = 22 and m = 5 beyond the IIW knee, the EN cut-off. `test_iiw_constant_amplitude_compares_the_range_with_the_sn_curve`: a transverse weld,
Delta sigma_w = 16 MPa, 1e8 cycles: the resistance range by hand, CV = (16 / Delta sigma_R,d)^2, the damage n / N = ratio^22; the same
range as a variable amplitude gives the Miner sum with m2 = 5 and D = 0.5. `test_iiw_constant_amplitude_shear_and_input_rules`: normal and
shear ranges with gamma_Ff = 1.1 by hand, two spectrum entries refused, warnings for `D_limit`, `mean_stress` and the EN curve.

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints, clauses 4.2, 4.5.2, 4.5.3 and table 4.1. (not verified)
2. EN 1993-1-9:2005 Eurocode 3: Design of steel structures - Part 1-9: Fatigue, clause 7.1 (with NOTE 3 of 7.1(3)) and table 8.5 (detail 36* confirmed by a secondary source: New Steel Construction, June 2019, https://newsteelconstruction.com/wp/wp-content/uploads/digi/NSC_June2019_Digi/page_27.html).
3. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components. IIW document IIW-1823-07 (ex doc. XIII-2151r4-07 / XV-1254r4-07), December 2008,
   section 3.2 (knees 1e7 / 1e8, m = 22, figure (3.2)-2), section 4.3 (constant amplitude, eq. (4.2), table {4.3}-1: CV = 1.0) and section 4.3.1 (m2 = 2 m1 - 1, D = 0.5, D = 0.2). Freely available: https://svv.cz/files/IIW182307FatigueRecomm20121017.pdf
4. A. Hobbacher: Recommendations for Fatigue Design of Welded Joints and Components, 2nd edition. Springer (IIW Collection), Cham, 2016, doi:10.1007/978-3-319-23757-2.
5. EN 1999-1-1 Eurocode 9: Design of aluminium structures - Part 1-1 (named in a warning only). (not verified)
6. J. Leinveber, P. Vávra: Strojnické tabulky, 6th edition. Albra, Úvaly, 2017, ISBN 978-80-7361-111-8, pp. 711-712 (selection of ČSN 05 0120): two longitudinal
   fillet welds tau_par = N / (2 x 0.7 t l), bending of two fillet welds 3 M_o / (a l^2). The FEAB line model gives the same
   nominal throat stresses. ČSN 05 0120 compares the whole throat stress with an allowable stress; EN 1993-1-8 resolves it
   into sigma_perp, tau_perp and tau_par, as FEAB does (checked 29. 11. 2026).

## plate

### Purpose
Bending of thin flat plates of constant thickness: circular and annular plates with any pair of edge conditions, and
rectangular plates that are simply supported or clamped on all four edges. The calculator gives w_max, the moments,
sigma_max and its place, the reactions and, if a density is given, the first natural frequency.

### Method
- Kirchhoff plate theory: D = E t^3 / (12 (1 - nu^2)), sigma = 6 M / t^2 at the surfaces [1].
- Circular and annular plates: the exact axisymmetric solution w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D)
  with rho = r / a, one set (A, B, C, K) per radial segment [1, chapter 3].
  - The segments end at the inner and outer edge, at the limits of the pressure band and at the ring loads.
  - At a segment end w, the slope and M_r are continuous. The total shear 2 pi r Q_r jumps by the ring force.
  - Edge conditions: clamped (w = 0, slope = 0), simply_supported (w = 0, M_r = 0), free (M_r = 0, shear = edge ring force),
    guided (slope = 0, shear = edge ring force). A solid plate has no ln rho term; a central point force P sets K = P a^2 / (8 pi D).
  - M_r = -D (w'' + nu w' / r), M_t = -D (w' / r + nu w'').
- A central force on a solid plate with a load radius r_o < 0.5 t: `sigma_centre_equivalent_radius` is the centre stress
  with the equivalent radius r'_o = sqrt(1.6 r_o^2 + t^2) - 0.675 t [2, chapter 11]. A point force (r_o = 0) uses this
  value as `sigma_max`. For 0 < r_o < 0.5 t, `sigma_max` is the larger of the two values. This is the thin-plate value on
  the real load circle (on the safe side; about 25 % above the r'_o value at r_o = 0.1 t).
- Rectangular plate, simply supported: the Navier double sine series [1, chapter 5]:
  w = sum W_mn sin(m pi x / a) sin(n pi y / b), W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2).
  Uniform pressure: q_mn = 16 q / (pi^2 m n) for odd m, n. A patch u x v with the force P at (x0, y0):
  q_mn = 4 P / (a b) sin(alpha x0) sinc(alpha u / 2) sin(beta y0) sinc(beta v / 2).
  The edge reaction is the Kirchhoff shear V = Q + dM_xy/ds; the corner forces are 2 M_xy.
- Rectangular plate, clamped, uniform pressure: the Ritz method. The functions are x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j
  (even Legendre polynomials, 7 x 7 functions). The energy is D/2 int (Laplace w)^2 dA - q int w dA. The Gauss-curvature term
  integrates to zero for clamped edges [1].
- First natural frequency: f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)).
  - Circular plate: lambda from the Bessel characteristic equation [3, chapter 2].
  - Simply supported rectangle: exact, lambda^2 = pi^2 (1 + (a / b)^2).
  - Clamped rectangle: the lowest eigenvalue of the Ritz stiffness and mass matrices.

### Why this option
- The segment solution is exact for every load mix that the calculator accepts. One solver replaces the many cases of the
  handbook tables, so the tables become independent checks.
- The Navier series is the standard exact solution of a simply supported rectangle. It works for any patch position.
- A clamped rectangle has no simple closed form. The Ritz method with clamped polynomial functions converges fast and is
  short. It is a calculation, not a copy of a table; the table values check it.

### Internal procedure
- The circular plate solves a dense 4n x 4n system (n = number of segments). The condition number is checked; above 1e12
  the calculator gives a warning.
- At least one edge must be clamped or simply_supported. Otherwise the plate can move as a rigid body; the calculator refuses.
- A ring load on a held edge goes directly into the reaction of that edge.
- The profile has `points` radii plus all segment ends. Under a point force the moments are singular at r = 0; the profile
  starts at r > 0 and w_max is taken at r = 0.
- The Navier series uses 200 x 200 terms. A small patch increases the number of terms up to 1000. The reactions use 2000
  terms because the Kirchhoff shear converges slowly.
- Point force on a rectangle (u = 0 or v = 0): only w is given. The stresses are singular; give a patch size.
- Warnings: w_max > t / 2 (membrane action is not small, the linear result is too large), t > span / 10 (thick plate, no
  shear deformation).
- f1 is given only for a solid circular plate (clamped or simply supported) and for the two rectangular cases.

### Checks
Self-check:
- The sum of the edge reactions equals the total load (circular 1e-9, rectangular with 2000 terms 1e-3).
- Element equilibrium d(r M_r)/dr - M_t = r Q_r by central differences at interior points, independent of the solve (1e-5).
- Solid circular plate with full uniform pressure or a point force: w(0), M(0) and the clamped edge moment against the closed
  forms of [1] (1e-9).
- Navier: the change of the governing moment between N and N/2 terms (5e-3).
- Rectangle with nu = 0.3 and b/a = 1, 1.5 or 2: w_max and M_max against table 8 of [1]. Square: the edge reaction at the
  middle (0.420 q a) and the corner force (0.065 q a^2).
- Clamped rectangle: the edge moment with 7 x 7 and with 5 x 5 functions (2e-3). Square: the values of [4] (5e-3 limit,
  1e-3 typical); b/a = 1.5 and 2: table 35 of [1] (three digits).
- Natural frequency: clamped circle lambda^2 = 10.2158 [3]; clamped square lambda^2 = 35.99 [3].

### Validation
`tests/test_analytic_plates.py`:
- Clamped circle q = 0.1 MPa, a = 100, t = 5: w = q a^4 / (64 D) = 0.0650 mm, edge stress 3 q a^2 / (4 t^2) = 30 MPa (to 1e-12).
  Simply supported: w = 0.265 mm, centre stress 49.5 MPa (1e-12).
- Point force 1000 N, clamped: w = P a^2 / (16 pi D) (1e-6). A load circle c = 10 mm, simply supported: M(0) and w(0) by the
  closed forms of [1], section 19 (1e-12).
- A free hole of radius 0.001 a: w equals the solid plate (1e-4); the hoop stress at the hole is twice the solid centre
  stress (1e-4).
- Annular plate, clamped outside, guided inside: Maxwell-Betti reciprocity of two ring loads (1e-10).
- Simply supported rectangle, b/a = 1, 1.5, 2: table 8 of [1] (alpha, beta) within 0.06 %. Square: edge reaction 0.09 %,
  corner force 0.05 %.
- Clamped rectangle: square w 8e-7, edge moment 1.6e-4, centre moment 4e-6 against [4]; b/a = 1.5 and 2 within 0.3 % of table 35.
- Frequencies: clamped circle lambda^2 = 10.21583 (2.6e-6 against 10.2158); simply supported circle 4.9351 against 4.935;
  clamped square 35.985 against 35.99 [3].

### Sources
1. S. Timoshenko, S. Woinowsky-Krieger: Theory of Plates and Shells, 2nd edition. McGraw-Hill, New York, 1959. Chapter 3
   (circular plates, sections 15 to 19), chapter 5 (Navier solution), table 8 (simply supported rectangle, nu = 0.3) and
   table 35 (clamped rectangle). (table numbers and values not verified against the book)
2. W. C. Young, R. G. Budynas: Roark's Formulas for Stress and Strain, 7th edition. McGraw-Hill, New York, 2002. Chapter 11
   (flat plates), equivalent radius r'_o for a concentrated load. (section not read; the point-load result is confirmed
   in [5])
3. A. W. Leissa: Vibration of Plates. NASA SP-160, Washington, 1969. Chapter 2 (circular plates), chapter 4 (rectangular
   plates). (lambda values not verified against the book)
4. R. L. Taylor, S. Govindjee: Solution of clamped rectangular plate problems. Communications in Numerical Methods in
   Engineering 20 (2004), 757-765. (values not verified)
5. S. Černoch: Strojně technická příručka, volume 1, 12th edition. SNTL, Prague, 1968, pp. 461-462, table 5.9 (nu = 0.3; checked 29. 11. 2026).
   Circular plate, uniform pressure, simply supported / clamped: w_max = 0.7 / 0.17 p r^4 / (E t^3) (FEAB 0.6956 / 0.1706),
   sigma_max = 1.25 / 0.75 p (r/t)^2 (FEAB 1.2375 / 0.75; the book rounds 3 (3 + nu) / 8). Central force: w_max = 0.55 /
   0.215 F r^2 / (E t^3) (FEAB 0.5515 / 0.2172) and sigma_max = F / t^2 (0.63 lg (r/t) + 1.15), clamped + 0.675. The
   coefficient 0.63 = 3 (1 + nu) / (2 pi) belongs to the natural logarithm, so 'lg' in the book is ln. With ln the book
   gives the FEAB point-force value (r'_o at r_o = 0) to 0.2 % (r/t = 20: 3.037 / 3.035 and 2.562 / 2.557).
   Square plate: clamped w = 0.0138 p a^4 / (E t^3) and sigma = 0.308 p (a/t)^2 (FEAB 0.01382 / 0.3080); simply
   supported w = 0.0443 (FEAB 0.04436), but sigma = 0.278 p (a/t)^2 is 3.2 % below FEAB 0.2873 (= 6 x 0.0479, the moment
   coefficient of [1]); the book does not explain its value.
