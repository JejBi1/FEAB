# Calculators: bolts, welds, plates

| Entry | Use it for |
|---|---|
| [bolt_joint](#bolt_joint) | one bolted joint: preload, torque, clamp force, stress, fatigue, thread |
| [bolt_group](#bolt_group) | the force of each bolt under a rigid plate |
| [fastener_data](#fastener_data) | the tables of threads, bolts, nuts, washers and filler metals |
| [weld](#weld) | fillet welds under static and fatigue loads |
| [plate](#plate) | circular and rectangular plates in bending |

The form of a result, the rows and the sign conventions: [calculators: members](analytic_members.md). An informative row (`counts`
false) shows a value and is not a criterion.

## bolt_joint

### Purpose
One bolted joint by VDI 2230 Part 1 [1]: tightening, loss of preload, clamp force, slip, stress, fatigue, surface pressure and
thread stripping. Optionally the bolt resistances of EN 1993-1-8:2005 [3]. **Concentric clamping and loading only**: eccentric
loading is not implemented, the bending row is informative.

Give always:

| Input | Meaning |
|---|---|
| `d` | thread diameter |
| `layers` | clamped parts from the head side: thickness, E, alpha; a washer is a layer too |
| `n`, `load_introduction_table` or `load_introduction` = "classic" | where the working load enters; exactly one, no default (see below) |
| `F_A`, `F_A_min` | axial working load, largest and smallest (default 0) |

Give when it applies:

| Input | For | Without it |
|---|---|---|
| `F_Q`, `mu_T` 0.15, `q_F` 1 | transverse load, friction and number of interfaces | no slip row |
| `M_b` | bending moment of the bolt, in phase with F_A | no bending |
| `F_K_req` | required clamp force (sealing) | 0 |
| `dT` | temperature changes (bolt, parts), one pair per case | no change |
| `p_G` | limiting surface pressure | no pressure row, warning |
| `D_A` | outside diameter of narrow parts | wide plate |
| `m_engaged`, `Rm_M` | engaged length and strength of a tapped thread | stripping not assessed, warning |
| `preload` = "force" or "torque", `preload_value` | a given F_M,max or torque | F_M,max = F_M,zul |
| `en1993` | the EN 1993-1-8 rows; `fu` of the plates is required | no EN rows |

Defaults to check: `bolt_class` 8.8, `head` hex, `connection` nut (or tapped), `mu_G` and `mu_K` 0.12, `nu` 0.9, `alpha_A` 1.6,
`roughness` 10-40 um, `rolled` before (heat treatment), `S_G_min` 1.2 (use 1.8 for an alternating load), `S_D_min` 1.2. Pitch,
bearing diameters and hole come from [fastener_data](#fastener_data).

### Method
Compliances. A_N = nominal area, A_d3 = core area, l_K = grip.

| Piece of the bolt | delta |
|---|---|
| Head | l_SK / (E A_N), l_SK = 0.5 d (hexagon) or 0.4 d (socket) |
| Shank pieces; free thread | L / (E A); l / (E A_d3) |
| Engaged thread | 0.5 d / (E A_d3) |
| Nut; tapped thread (delta_M) | 0.4 d / (E_M A_N); 0.33 d / (E_M A_N) |

Clamped parts: two deformation cones start at the bearing faces with the same angle phi and meet. A cone that reaches D_A
continues as a sleeve. delta_P is integrated exactly, layer by layer, with the E of each layer.

```
through bolt (DSV)   tan(phi) = 0.362 + 0.032 ln(beta_L / 2) + 0.153 ln y
tapped joint (ESV)   tan(phi) = 0.348 + 0.013 ln beta_L + 0.193 ln y
beta_L = l_K / d_W   y = D_A / d_W
```

Forces:

```
Phi_K = delta_P / (delta_S + delta_P)       tapped: (delta_P + delta_M) / (delta_S + delta_P)
Phi_n = n Phi_K     F_SA = Phi_n F_A (bolt)     F_PA = (1 - Phi_n) F_A (parts)
F_M,zul = A_0 nu R_p0.2 / sqrt(1 + 3 [3/2 d_2/d_0 (P / (pi d_2) + 1.155 mu_G)]^2)
M_A = F_M (0.16 P + 0.58 d_2 mu_G + mu_K D_Km / 2)      D_Km = (d_W + d_h) / 2
F_Z = f_Z / (delta_S + delta_P)
dF_Vth = (alpha_S dT_S l_K - sum alpha_i t_i dT_P) / (delta_S + delta_P)       positive = loss
F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth (largest loss)
F_S,max = F_M,max + F_SA + largest thermal gain
```

d_0, A_0 = diameter and area of the smallest cross section.

Embedding f_Z [um] = thread + bearing faces + inner interfaces [15]. For 10-40 and one interface: 3 + 2 x 3 + 2, with F_Q
3 + 2 x 4.5 + 2.5.

| Roughness Rz | Thread | Bearing face, axial / with F_Q | Interface, axial / with F_Q |
|---|---|---|---|
| < 10 | 3 | 2.5 / 3 | 1.5 / 2 |
| 10-40 | 3 | 3 / 4.5 | 2 / 2.5 |
| 40-160 | 3 | 4 / 6.5 | 3 / 3.5 |

Stresses:

```
sigma_red = sqrt(sigma_z^2 + 3 (k_tau tau)^2)      k_tau = 0.5
sigma_ASV = 0.85 (150 / d + 45)                    rolled after heat treatment: (2 - F_Sm / F_0.2min) sigma_ASV
sigma_a = |range of F_SA| / (2 A_s) + range of M_b / (2 W_s)
range of M_b = M_b (1 - F_A,min / F_A)      W_s = pi d_s^3 / 32      d_s = sqrt(4 A_s / pi)
```

| Row | Criterion | Counts |
|---|---|---|
| Assembly preload | F_M,max <= F_M,zul | with a given preload |
| Clamp force | max(F_K_req, F_Q / (q_F mu_T)) + F_PA + F_Z + dF_Vth <= F_M,max / alpha_A | yes |
| Slip | S_G F_Q <= F_KR,min q_F mu_T | with F_Q |
| Working stress | sigma_red <= R_p0.2 | yes |
| Fatigue | S_D sigma_a <= sigma_AS | with a load range; steel classes of ISO 898-1 only |
| Surface pressure | F_S,max / A_p <= p_G | with p_G |
| Bending | sigma_z + sigma_b <= R_p0.2 | informative |
| Thread stripping | F_S,max <= min(F_mGM, F_mGS) | see below |
| Engagement length | m_ges,min <= m | see below |

Load introduction factor n: F_A enters the clamped parts between the head and the nut. n l_K is the load introduction height.

| n | F_A enters | Effect |
|---|---|---|
| 1 | directly under the head and the nut | largest F_SA: worst for the stress and the fatigue of the bolt |
| 0 | at the interface | largest F_PA: worst for the clamp force and the slip |

**No single n is conservative for all rows. Do not use a guessed n = 0.5**: give n, or take it from table 2 [6] of VDI 2230.

| Joint type [7] | Upper connecting solid | Lower connecting solid |
|---|---|---|
| SV1 | at the top face | at the bottom face |
| SV2 | a little below the top face | at the bottom face |
| SV3 (mirror of SV2) | below the top face | above the bottom face |
| SV4 | its lower edge at half the plate height | at the bottom face |
| SV5 | as SV4 | a little above the bottom face |
| SV6 | just above the interface | just below the interface |

The basic solid is the part of the block that the preload compresses. The connecting solids bring the working load into it. A
tapped joint takes SV1, SV2 or SV4 only, because its lower plate has the thread. The types are described in words by [7]; the
picture 22 of the standard was not available.

- `h`: height between head and nut, usually l_K, without sleeves. Tapped joint: the upper plate only. A countersunk thread: from
  the start of the thread.
- `l_A`: distance from the basic solid to the load introduction point in the connecting solid (concentric load: 0).
- `a_k`: distance from the edge of the preloading area to the load introduction point at the basic solid.

Table 2, n for l_A/h and a_k/h. The values come from the FVA Workbench help [6]; they were not compared with the printed standard.

| l_A/h | a_k/h | SV1 | SV2 | SV3 | SV4 | SV5 | SV6 |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0.70 | 0.57 | 0.44 | 0.42 | 0.30 | 0.15 |
| 0 | 0.1 | 0.55 | 0.46 | 0.37 | 0.34 | 0.25 | 0.14 |
| 0 | 0.3 | 0.30 | 0.30 | 0.26 | 0.25 | 0.22 | 0.14 |
| 0 | >= 0.5 | 0.13 | 0.13 | 0.12 | 0.12 | 0.10 | 0.07 |
| 0.1 | 0 | 0.52 | 0.44 | 0.35 | 0.33 | 0.24 | 0.13 |
| 0.1 | 0.1 | 0.41 | 0.36 | 0.30 | 0.27 | 0.21 | 0.12 |
| 0.1 | 0.3 | 0.22 | 0.21 | 0.20 | 0.16 | 0.15 | 0.10 |
| 0.1 | >= 0.5 | 0.10 | 0.10 | 0.09 | 0.08 | 0.07 | 0.06 |
| 0.2 | 0 | 0.34 | 0.30 | 0.26 | 0.23 | 0.19 | 0.11 |
| 0.2 | 0.1 | 0.28 | 0.25 | 0.23 | 0.19 | 0.17 | 0.11 |
| 0.2 | 0.3 | 0.16 | 0.16 | 0.15 | 0.12 | 0.12 | 0.11 |
| 0.2 | >= 0.5 | 0.07 | 0.07 | 0.07 | 0.06 | 0.06 | 0.06 |
| >= 0.3 | 0 | 0.16 | 0.16 | 0.16 | 0.14 | 0.14 | 0.10 |
| >= 0.3 | 0.1 | 0.14 | 0.14 | 0.14 | 0.13 | 0.13 | 0.10 |
| >= 0.3 | 0.3 | 0.12 | 0.12 | 0.12 | 0.12 | 0.10 | 0.08 |
| >= 0.3 | >= 0.5 | 0.04 | 0.04 | 0.04 | 0.03 | 0.03 | 0.03 |

n is interpolated linearly in both ratios. A ratio above the last value takes the last value, with a warning. Example [9]: SV4,
l_A = 0, a_k = 3.89 mm, h = 42 mm: a_k/h = 0.0926, n = 0.42 - 0.926 x 0.08 = 0.346, height 14.53 mm.

`load_introduction` = "classic": n = 1, as in the Czech handbooks [11, 12] with F0 = F (psi + c1 / (c1 + c2)). The bolt gets the
largest additional force and the clamp force stays the largest. **Use it to compare with these handbooks, not as a conservative
clamp force.**

Thread stripping by Alexander [2]: shear areas A_SGM (nut), A_SGS (bolt), strength ratio R_S, factors C1 (nut dilation), C2, C3
(thread bending). The bolt must break before the thread strips:

```
m_ges,min = m_eff,min + m_zu      m_zu = 2 P      (VDI 2230-1:2015, 5.5.5, eq. (213) [1, 10]; before the 2015 edition 1.2 P)
F_mS = R_m,max A_s = breaking force of the bolt for m_eff,min      R_m,max = 1.2 R_m,min of the class [10], or the input Rm_max
m_eff = m - 2 P for F_mGM and F_mGS of the given length m
```

The shear strengths and R_S use R_m,min.

Standard nuts are designed against stripping by ISO 898-2 [13] (5.2.1, clause 6, table 2; criteria in ISO/TR 16224 [14]). So the
stripping and engagement rows are informative when all these conditions are true:
- a steel bolt of ISO 898-1 and a coarse thread M5 ... M39;
- a regular nut (style 1, ISO 4032) or a high nut (style 2, ISO 4033);
- a nut class not below the bolt class: 5, 6, 8, 10, 12 for bolts up to 5.8, 6.8, 8.8, 10.9, 12.9;
- no `m_engaged` and no `Rm_M`.

Thin nuts (style 0, classes 04, 05) are not designed against stripping (5.2.2), so their rows count.

EN 1993-1-8 rows, table 3.4 and clause 3.9 [3]; gamma_M2 = gamma_M3 = 1.25:

| Row | Resistance |
|---|---|
| Shear | alpha_v f_ub A / gamma_M2; alpha_v 0.6 for 4.6, 5.6, 8.8 or the shank, else 0.5 |
| Tension | k2 f_ub A_s / gamma_M2; k2 0.9, countersunk 0.63 |
| Combined | F_v / F_v,Rd + F_t / (1.4 F_t,Rd) <= 1 |
| Punching | 0.6 pi d_m t_p f_u / gamma_M2 |
| Bearing | k1 alpha_b f_u d t / gamma_M2; a plate between two shear planes takes 2 F_v,Ed |
| Slip (category B, C) | with F_p,C = 0.7 f_ub A_s |

### Why this option
- VDI 2230 gives the chain of the preload (assembly, embedding, temperature, working load). A resistance code alone does not give
  it.
- EN 1993-1-8 gives the design resistances of steel structures. The result shows both, in separate rows.
- The exact integration of the cone covers parts of several materials and different bearing diameters; a mean of 1/E is not exact.

### Internal procedure
Assumptions and choices of the program:
- `D_A` not given: y = D_A,Gr / d_W is solved as a fixed point (wide plate). This is not a rule of VDI; `validity` of the result
  says so.
- Tapped joint without `d_W_nut`: the cone goes into the threaded part (w = 2). A value makes the end face a bearing face, as in
  VDI annex B1.
- Several temperature cases: the largest loss reduces F_KR,min, the largest gain raises F_S,max. E does not depend on the
  temperature.
- R_m,max: ISO 898-1 gives only R_m,min [5]. The factor 1.2 is the convention of VDI 2230 as HEXAGON computes it [4, 10].
- tau_B / Rm of the bolt is an approximate table value; the internal thread has `tau_ratio_M` 0.65.
- EN rows of classes outside EN 1993-1-8 table 3.1 (9.8, 12.9, custom) are informative, with f_ub = Rm.
- Stainless bolts A2 / A4: f_ub and alpha_v 0.5 (thread) / 0.6 (shank) of EN 1993-1-4 [3]. The slip row is informative with a
  warning: preloaded stainless bolts need tests for a slip resistance.

Nut:

| Input | Rule |
|---|---|
| `nut_class` | 04, 05, 5, 6, 8, 10, 12; empty = the class of the bolt (8 for 8.8, 10 for 10.9, 12 for 12.9) |
| `nut_style` | regular, high, thin; thin belongs to 04 and 05 and needs `m_engaged` (ISO 4035 heights are not in the table) |
| High nut that is assessed | height of ISO 4032 (conservative, warning) |
| Rm of the nut thread, class not below the bolt class | R_m,min of the bolt |
| Rm, lower class | 100 x the class (approximate), warning |
| Rm, thin nut | 100 x the second digit (approximate) |

A standard ISO 4032 nut can fail the engagement row: M10 8.8, m = 8.4 mm, m_ges,min = 8.63 mm. With a nut of the matching class
the row is informative.

Results to look at: `n_origin` (where n comes from, with the corner values of the table), `M_A` in N mm and `M_A_Nm` in N m,
`F_KR_min`, `S_F`, `S_D`. `stripping` has `m_eff`, `m_eff_min`, `m_zu`, `m_ges_min`, `Rm_max` with their sources, and for the nut
`exempt` with the `reason`.

### Checks
The program refuses:
- no layer; none or more than one way to give n; a negative l_A or a_k, h <= 0; SV3, SV5, SV6 for a tapped joint;
- a hole not smaller than the bearing diameter; a shank longer than the grip; an engaged length m <= 2 P;
- `Rm_max` below R_m,min; class 04 or 05 without `nut_style` = "thin" and the reverse; a thin nut without `m_engaged`.

Warnings:
- n <= 0.2: the joint can open, the simplified method can be outside its limits (5.2.2.2);
- layers of different E with table 2, which is for a homogeneous block;
- M_b: n and Phi_n are for concentric loading only;
- a preload above F_M,zul; a custom bolt material without `Rm_max`.

Self-check: F_SA + F_PA = F_A, D_A,Gr = d_W + w l_K tan(phi) and the fixed point y d_W = D_A,Gr (1e-9). For one material and equal
bearing diameters the layer-wise delta_P equals the closed formula (1e-12). For a given torque M_A(F_M,max) equals it (1e-12).

### Validation
`tests/test_analytic_bolts.py`:

| Case | Result |
|---|---|
| VDI 2230-1:2015 annex B1 as computed by HEXAGON SR1+ V19.8 [4]: ISO 4762 M12 x 60, 10.9, tapped, n = 0.35 | compliances, forces, torque, stresses, S_F, S_D, p_B, D_A,Gr, phi agree to the printed digits |
| B1, R_m,max = 1248 MPa (1.2 x 1040), R_S = 0.988, m_eff = 18 - 2 x 1.75 = 14.5 mm | agree with HEXAGON |
| B1, m_eff,min | **7.71 mm, HEXAGON 9.5 mm: not explained** (see below) |
| Table 2 for B1 and kadkraft [9]: SV4, a_k = 3.89, h = 42 | n = 0.3459 (1e-4), height 14.53 mm; the printout gives 0.35 |
| Table 2, corner values against mechCalc [7], centre of a cell, clipping | agree |
| Cone by layers against closed formulas (DSV, ESV, cone + sleeve) | 1e-12 |
| Thermal preload change and its effect on F_KR,min and F_S,max; shank compliance | 1e-12 |
| Nut thread by hand: F_mGM 84 009 N, F_mGS 71 154 N, m_eff,min 4.694 mm, m_ges,min 7.694 mm | agree |
| Tapped aluminium by hand: R_S 0.45636, m_ges,min 9.967 mm | agree |
| ISO 4032 nut M10 8.8: m_ges,min 8.633 mm against m = 8.4 mm | row informative, note cites ISO 898-2 |
| Exemption of nuts: 8.8 / 8, 10.9 / 10, 12.9 / 12, higher class, high nut; the opposite cases are checked | |
| EN 1993-1-8 resistances and bearing by hand; d_h = 11 (ISO 273), d_W = 14.63 (ISO 4017) for M10 | agree |

The open difference in B1:

| | FEAB | HEXAGON |
|---|---|---|
| m_eff,min with R_m,max | 7.71 mm (6.43 mm with R_m,min) | 9.5 mm |
| m_ges,min = m_eff,min + 3.5 mm | 11.21 mm | 13.0 mm (not printed) |
| m_eff / m_eff,min | 1.88 | 1.52 |

Possible causes:
- the program uses nominal thread dimensions without the ISO 965 tolerances (with tolerances R_S > 1 [10]);
- the polynomials of Alexander for C2 and C3 are not confirmed against the text of the guideline.

The test holds 7.71 mm as a regression value. Fatigue with M_b, bearing of an inner plate and larger embedding:
`tests/test_revision_calculators.py`.

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. E. M. Alexander: Analysis and design of threaded assemblies. SAE Technical Paper 770420, 1977, doi:10.4271/770420. (content not verified: only the abstract was read)
3. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints, table 3.4 and clause 3.9. (not verified) Stainless bolts: EN 1993-1-4:2006, 2.2.2, 6.2 and table 2.2 (text read).
4. HEXAGON Industriesoftware: VDI 2230 examples, screenshots with HEXAGON SR1+ V19.8 (example B1). https://hexagon.de/rs/vdibspe.htm (screen image878.gif read for n, Rm,max, R_S and m_eff,min)
5. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs. (gives R_m,min only)
6. FVA Workbench 9.2 help, attribute "Krafteinleitungsfaktor" (load introduction factor), PMID_19113. https://adoc.fva-service.de/help/9.2/de/attr/PMID_19113.htm
   It quotes VDI 2230 Blatt 1, VDI Verlag, Duesseldorf 2015, p. 62, table 2 (source of all 96 values; not compared with the printed standard).
7. mechCalc: VDI 2230-1 bolt calculation (section 5.2.2.2, picture 22, table 2, examples B1 and B4). https://mechcalc.net/calc/machine_elements/vdi2230-bolt-calculation
8. eAssistant handbook, chapter 14 "Bolted Joints according to VDI 2230". https://www.eassistant.eu/fileadmin/dokumente/eassistant/etc/HTMLHandbuch/en/eAssistantHandbch14.html
9. Bolted joint 01 Bolts (VDI 2230 Example 1), calculation printout (kadkraft). https://www.kadkraft.com/wp-content/uploads/2022/11/01-Bolts-VDI-2230-Example-1.pdf
10. F. Ruoss (HEXAGON): errata to VDI 2230-1:2014 / 2015, example B3, R11: R_m,max = 1.2 R_m,min; equation (213) of the 2015 edition: m_zu = 2 P (was 1.2 P). https://hexagon.de/rs/vdi2230e.pdf, https://www.hexagon.de/rs/vdi2230f.pdf
11. Černoch S.: Strojně technická příručka, 12th edition, SNTL, Prague 1968, volume 1, pp. 518-519: F_0 = F_p (psi +
    c_1 / (c_1 + c_2)) with the compliances c_1 (bolt) and c_2 (parts) (checked 29. 11. 2026). The pages are those of the 12th
    edition, not of the 13th (1977).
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
Forces of equal bolts under a rigid plate: shear and torsion in the plane, axial force and bending. With `d` and the plate
thickness `t` also the EN 1993-1-8 rows of the most loaded bolt.

### Method
Elastic method with a rigid plate [1]. `points` = positions (y, z) in the joint plane; x is normal to it, N > 0 is tension. The
loads act at `centre` (default: the centroid of the bolts) and move to the centroid. r_i = the vector from the centroid.

```
shear   Q_i = V / n + M_x (e_x x r_i) / sum r^2
axial   F_i = a + b y_i + c z_i      a, b, c from N = sum F, M_y = sum z F, M_z = -sum y F (least squares)
```

### Why this option
- The elastic method is the standard distribution for equal bolts; it is simple and conservative for shear.
- A bonded FE joint concentrates the shear at the ends of a lap. The group method is the rule for the assessment.

### Internal procedure
- **No plate contact and no prying.** A negative axial force means that the plate presses on the joint there (warning).
- The EN rows combine max |Q| and max F, which can belong to two different bolts (warning).

### Checks
- One bolt or coincident bolts with a torsion moment: error.
- Self-check: the summed bolt forces equal every load component (1e-9 of the load scale, times the lever arm for moments).

### Validation
- `tests/test_analytic_bolts.py`: two bolts share 20 kN (10 kN each); torsion of four bolts in a square; N with M_y; back-summed
  loads to 1e-9.

### Sources
1. EN 1993-1-8:2005 Eurocode 3: Design of steel structures - Part 1-8: Design of joints. (not verified)

## fastener_data

### Purpose
The tables of standard fasteners and weld filler metals that the calculators and the FE bolts use:
`feab/analytic/data/fasteners.json`.

### Method
Metric ISO thread [1]:

```
d2 = d - 0.649519 P      d3 = d - 1.226869 P      d1 = d - 1.082532 P
A_s = pi/4 ((d2 + d3) / 2)^2      stress area
```

| Table | Sizes | Standard |
|---|---|---|
| pitch | M2 ... M42 | ISO 261 (coarse) |
| hex_head (s, k, d_w) | M2 ... M42 | ISO 4014 / ISO 4017, product grade A |
| socket_head (d_k, k, s, d_w) | M2 ... M36 | ISO 4762:1997 |
| nut (m) | M2 ... M42 | ISO 4032 (s and d_w as the hexagon head) |
| washer (d1, d2, h) | M2 ... M36 | ISO 7089 |
| clearance (fine, medium, coarse) | M2 ... M42 | ISO 273 |
| classes (Rm, Rp0.2, f_ub, f_yb, E, alpha, tau_B / Rm) | 4.6 ... 12.9, A2 / A4 -50 / -70 / -80 | ISO 898-1, ISO 3506-1; f_ub and f_yb of EN 1993-1-8 table 3.1, stainless of EN 1993-1-4 table 2.2 [7] |
| fillers (Re, Rm) | 9 filler metals | ISO 14341-A, ISO 2560-A, ISO 14343-A, AWS A5.18 |

- Class 8.8 has the higher minimum (Rm 830, Rp0.2 660) above d = 16 mm.
- alpha is typical: steel 11.5e-6, austenitic 16e-6 1/K. tau_B / Rm comes from the VDI 2230 literature and is approximate.
- A custom bolt material (A286, titanium, Inconel ...) takes the values of the user and is not a class of EN 1993-1-8.

### Why this option
- Data in one file with the standard of each table can be checked and replaced without a code change.
- A size that a table does not have is an error, never a silent estimate.

### Internal procedure
Origin of the values: secondary web sources (tables of manufacturers), not the standards. Check against a printed handbook [9]:

| Rows | Result |
|---|---|
| M2 to M24: ISO 273 holes, ISO 4014/4017 heads (s, k, d_w), ISO 4032 nut heights, ISO 7089 washers | agree |
| d_w of the hexagon head M2 (3.07 mm) and M2.5 (4.07 mm); washer M2.5 (d1 2.7, d2 6.0, h 0.5 mm) | taken from the handbook |
| ISO 4762, M3 and M4 | agree |
| ISO 4762, M2 and M2.5 | not checked: the handbook starts at M3 |
| d_w of the nut | taken from the hexagon head; the handbook has its own value (M2: 3.1 mm), difference below 0.05 mm |

The socket head table is the 1997 edition of ISO 4762; the current edition is 2004 (rows not compared).

### Checks
`FastenerError` and "give the value explicitly":
- a size that is not in the table (for example a socket head above M36), or a pitch that is not in the table;
- a value without a source (null in the file). No dimension has one at present; f_ub and f_yb are missing for 9.8 and 12.9, so
  their EN 1993-1-8 rows are informative.

Also refused: an unknown class; a custom material without 0 < Rp0.2 <= Rm, E > 0 and 0 < tau_B / Rm <= 1.

### Validation
- `tests/test_analytic_bolts.py`: A_s of M8 36.6, M10 58.0, M16 157, M20 245 mm^2 as ISO 898-1; the M2 and M2.5 values of the
  handbook [9]; the refusals; custom material; filler metals.

### Sources
1. ISO 261:1998 ISO general purpose metric screw threads - General plan; ISO 724 (basic dimensions) and ISO 965-1 (tolerances). (ISO 724 and ISO 965-1 not verified)
2. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs with specified property classes.
3. ISO 3506-1:2020 Fasteners - Mechanical properties of corrosion-resistant stainless steel fasteners - Part 1.
4. ISO 4762:2004 Hexagon socket head cap screws (the table is labelled ISO 4762:1997).
5. ISO 4014 / ISO 4017 Hexagon head bolts / screws, product grades A and B. (edition not verified)
6. ISO 4032:2012 Hexagon regular nuts (style 1). ISO 7089:2000 Plain washers - Normal series - Product grade A. ISO 273:1979 Fasteners - Clearance holes for bolts and screws.
7. EN 1993-1-8:2005, table 3.1 (nominal f_yb, f_ub). (not verified) EN 1993-1-4:2006, table 2.2 (stainless bolts, table read).
8. ISO 14341, ISO 2560, ISO 14343 and AWS A5.18 (filler metals; values as listed in the file). (not verified)
9. Leinveber J., Vávra P.: Strojnické tabulky, 6th edition, Albra, Úvaly 2017, ISBN 978-80-7361-111-8 (standards valid on
   1 January 2017): pages 401 (ČSN EN 20273), 412 (ČSN EN ISO 4014/4017), 420 (ČSN EN ISO 4762), 432 (ČSN EN ISO 4032),
   446 (ČSN EN ISO 7089).

## weld

### Purpose
Fillet welds as lines with a throat thickness a in the joint plane, under N, V and M. Results: throat stresses, the directional
method of EN 1993-1-8 [1], the simplified method as information, and S-N fatigue by EN 1993-1-9 [2] or IIW [3]. A weld in an FE
model: [weld](connections.md#weld).

Give:
- `lines`: start, end (y, z), `a`, `side`;
- `fu`, `fy` of the weaker part;
- the loads N, V_y, V_z, M_x, M_y, M_z at the point `ref` (default (0, 0));
- `fatigue`: `load_range` and `spectrum` = pairs (fraction of the range, cycles).

### Method
Weld group: the throat areas are folded into the joint plane; x is normal to it.
- Normal stress sigma_x = c0 + c1 y' + c2 z' carries N, M_y, M_z.
- Shear in the plane = V / A plus the torsion of a rigid plate M_x r / I_p about the centroid.

On the 45 degree throat of a fillet with equal legs (s = `side`, +1 or -1; 0 = both sides, the worse governs):

```
sigma_perp = (sigma_x + s tau_t) / sqrt 2      tau_perp = (sigma_x - s tau_t) / sqrt 2      tau_par = tau_l
```

EN 1993-1-8, 4.5.3.2 (directional) and 4.5.3.3 (simplified):

```
sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2)      sigma_perp <= 0.9 f_u / gamma_M2
f_vw,d = f_u / (sqrt 3 beta_w gamma_M2)
```

beta_w by f_y (table 4.1): S235 0.8, S275 0.85, S355 0.9, S420 and S460 1.0. gamma_M2 1.25.

Fatigue ranges: Delta sigma_w = sqrt(Delta sigma_perp^2 + Delta tau_perp^2), Delta tau_w = Delta tau_par.

| `curve`, `amplitude` | Normal stress | Shear | Criterion |
|---|---|---|---|
| EN 1993-1-9 (default) | m = 3 to 5e6 cycles (0.737 FAT), m = 5 to 1e8 (cut-off 0.405 FAT) | m = 5 to 1e8 (cut-off 0.457 FAT) | D_sigma + D_tau <= 1.0 |
| IIW, variable (default `amplitude`) | m = 3 to 1e7, then m2 = 5 | m = 5 to 1e8, then m2 = 9 | D_sigma + D_tau <= 0.5; 0.2 for a varying mean stress |
| IIW, constant | m = 3 to 1e7, then m = 22 | m = 5 to 1e8, then m = 22 | eq. (4.2) below |

- Miner sums use gamma_Ff (default 1.0) and gamma_Mf (default 1.15).
- **Set `mean_stress` = "varying" when the mean stress varies strongly**: IIW then has D = 0.2 (section 4.3.1, table {4.3}-1).
- m2 = 2 m1 - 1 and D = 0.5: section 4.3.1, table {4.3}-2. The slope 22 is only for constant amplitude with very many cycles
  (section 3.2, figure (3.2)-2).

IIW with a constant amplitude: one stress range with n cycles, no Miner sum (section 4.3).

```
(Delta sigma_S,d / Delta sigma_R,d)^2 + (Delta tau_S,d / Delta tau_R,d)^2 <= CV = 1.0      eq. (4.2)
Delta sigma_S,d = gamma_Ff Delta sigma_w      Delta sigma_R,d = Delta sigma_R,k(n) / gamma_Mf      (tau in the same way)
```

Delta sigma_R,k(n) comes from the S-N curve. CV = 1.0 is for proportional stresses (table {4.3}-1); they are proportional because
the load range scales all components together. For one range the criterion is the same as n / N <= 1.

### Why this option
- A weld is a line with a throat. A model of the weld bodies would need about 450 lines of mesh code; the line works with the
  forces of a static result or with given loads.
- The directional method is the general method of EN 1993-1-8.
- The elastic method of a weld group is the usual hand method. The back-integration proves that the stresses carry the loads.

### Internal procedure
- Default detail categories: FAT 36 for sigma_w (EN 1993-1-9 table 8.5, detail 36*) and FAT 80 for tau_w.
- Detail 36* uses the normal curve of FAT 36. By 7.1(3) NOTE 3 the starred details are one category lower than their test data.
  The alternative of the note (category 40 with the knee at 1e7, figure 7.3) is not used; figure 7.3 was not read.
- EN 1993-1-9:2025 replaces the 2005 edition; it was not read.
- `D_limit` replaces the damage limit. It has no effect for IIW with a constant amplitude (warning), and neither has
  `mean_stress`.
- With the EN curve, `mean_stress` = "varying" and `amplitude` = "constant" give a warning and change nothing.
- IIW with a constant amplitude has the rows `fatigue_sigma`, `fatigue_tau` (range against resistance) and `fatigue` (eq. (4.2)).
- `filler`: a filler metal weaker than the base metal lowers f_u to its Rm (EN 1993-1-8, 4.2), with a warning.
- The stresses are evaluated at both ends of every line, where the linear field has its extremes.
- The bending stiffness of the throat itself is neglected; the legs are equal.
- A hot-spot formula for FE results exists in `feab.analytic.welds`: IIW type "a", 1.67 s(0.4 t) - 0.67 s(1.0 t), coarse mesh
  1.5 s(0.5 t) - 0.5 s(1.5 t). The calculator does not use it.

### Checks
- `base_material` = "other" (aluminium): the rows are informative. Aluminium needs EN 1999-1-1 [5] with the heat-affected zone.
- a < 3 mm: warning (EN 1993-1-8, 4.5.2).
- Refused: no line, a line without length or a, an unknown filler, IIW constant amplitude with more than one entry of the spectrum
  or without cycles.

Self-check:
- the throat stresses integrated back equal every load (1e-9);
- 2e6 cycles at FAT give D = 1 (1e-12); with an IIW constant amplitude the resistance range at 2e6 cycles is FAT (1e-12);
- N(Delta sigma_R(n)) = n (1e-9), normal and shear.

### Validation
`tests/test_analytic_welds.py`, against hand calculation:

| Case | Reference |
|---|---|
| Two longitudinal welds | tau_par = F / (2 a L) = 10 MPa |
| Transverse weld | sigma_perp = tau_perp = 50 / sqrt 2 |
| Bending; rectangle all round in torsion | M y / I; M_x r / I_p, back-integration 1e-12 |
| beta_w; limit f_u / (0.8 x 1.25) | table 4.1 |
| S-N curves of EN and IIW: slopes, knees, cut-offs; range as the inverse of the cycles | m = 22 and m = 5 beyond the IIW knee |
| IIW damage limit; varying mean stress | 0.5; 0.2; EN 1.0 with a warning |
| IIW constant amplitude, transverse weld, 16 MPa, 1e8 cycles | CV = (16 / Delta sigma_R,d)^2, n / N = ratio^22 |
| The same range as a variable amplitude | Miner sum with m2 = 5, D = 0.5 |
| Normal and shear ranges, gamma_Ff = 1.1; hot-spot weights; aluminium, a < 3 mm, refusals and warnings | |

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
Bending of thin flat plates of constant thickness: w_max, the moments, sigma_max and its place, the reactions, and with a density
the first natural frequency.

| Plate | Edges | Loads |
|---|---|---|
| Circular, annular | any pair of clamped, simply_supported, free, guided | uniform pressure or a band of it, ring loads, a central force (solid plate) |
| Rectangular, simply_supported | all four edges | uniform pressure, a force P on a patch u x v |
| Rectangular, clamped | all four edges | uniform pressure |

f1 is given for a solid circular plate (clamped or simply supported) and for the two rectangular plates. nu is 0.3 by default.

### Method
Kirchhoff plate theory [1]: D = E t^3 / (12 (1 - nu^2)), sigma = 6 M / t^2 at the surfaces.

Circular and annular plates: the exact axisymmetric solution [1, chapter 3], with constants A, B, C, K for each radial segment,
rho = r / a:

```
w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D)
M_r = -D (w'' + nu w' / r)      M_t = -D (w' / r + nu w'')
```

- Segments end at the edges, at the limits of the pressure band and at the ring loads. There w, the slope and M_r are continuous;
  the shear 2 pi r Q_r jumps by the ring force.
- A solid plate has no ln rho term. A central point force sets K = P a^2 / (8 pi D).

| Edge | Conditions |
|---|---|
| clamped | w = 0, slope = 0 |
| simply_supported | w = 0, M_r = 0 |
| free | M_r = 0, shear = ring force at the edge |
| guided | slope = 0, shear = ring force at the edge |

Central force on a small circle, r_o < 0.5 t: the thin-plate stress is too large there. The equivalent radius [2, chapter 11]
replaces r_o:

```
r'_o = sqrt(1.6 r_o^2 + t^2) - 0.675 t
```

`sigma_max` is then the centre stress with r'_o, also in `sigma_centre_equivalent_radius`. The thin-plate value on the real circle
would be larger (about 25 % at r_o = 0.1 t) and is not used.

Rectangular plate, simply supported: the Navier double sine series [1, chapter 5]; alpha = m pi / a, beta = n pi / b:

```
w = sum W_mn sin(m pi x / a) sin(n pi y / b)      W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2)
uniform pressure    q_mn = 16 q / (pi^2 m n), odd m, n
patch at (x0, y0)   q_mn = 4 P / (a b) sin(alpha x0) sinc(alpha u / 2) sin(beta y0) sinc(beta v / 2)
```

The edge reaction is the Kirchhoff shear V = Q + dM_xy/ds; the corner forces are 2 M_xy.

Rectangular plate, clamped: the Ritz method with x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j (even Legendre polynomials, 7 x 7 functions).
The energy is D/2 int (Laplace w)^2 dA - q int w dA; the Gauss-curvature term is zero for clamped edges [1].

First natural frequency: f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)).

| Plate | lambda |
|---|---|
| Circular | the Bessel characteristic equation [3, chapter 2] |
| Simply supported rectangle | exact, lambda^2 = pi^2 (1 + (a / b)^2) |
| Clamped rectangle | the lowest eigenvalue of the Ritz stiffness and mass matrices |

### Why this option
- The segment solution is exact for every load mix of the calculator. It replaces the many cases of the handbooks, so their tables
  are independent checks.
- The Navier series is the standard exact solution for a simply supported rectangle and any position of the patch.
- A clamped rectangle has no simple closed form. The Ritz method converges fast; the table values check it.

### Internal procedure
- The profile has `points` radii (default 41) plus the ends of the segments. Under a point force the moments are singular at r =
  0, so the profile starts at r > 0; w_max is taken at r = 0.
- A ring load on a held edge goes directly into the reaction of that edge.
- The Navier series has 200 x 200 terms, for a small patch up to 1000. The reactions use 2000 terms, because the Kirchhoff shear
  converges slowly.
- **Point force on a rectangle (u = 0 or v = 0): only w is given.** The stresses are singular; give the size of the patch.

### Checks
Refused:
- a circular plate without a clamped or simply_supported edge (it can move as a rigid body);
- a central force on an annular plate, a patch beyond the edge, a load other than uniform pressure on a clamped rectangle.

Warnings:
- w_max > t / 2: membrane action, the linear result is too large;
- t > span / 10: thick plate, the shear deformation is not in the theory;
- a condition number above 1e12;
- always for a clamped rectangle: the edge moment converges more slowly than w.

| Self-check | Limit |
|---|---|
| Sum of the edge reactions = load | circular 1e-9, rectangular 1e-3 |
| Element equilibrium d(r M_r)/dr - M_t = r Q_r by differences, independent of the solution | 1e-5 |
| Solid circular plate, uniform pressure or point force: w(0), M(0), edge moment against closed forms [1] | 1e-9 |
| Navier: governing moment with N and N/2 terms | 5e-3 |
| Simply supported, nu = 0.3, b/a = 1, 1.5, 2: w_max and M_max against table 8 of [1] | 2e-3 |
| Simply supported square: edge reaction 0.420 q a; corner force 0.065 q a^2 | 3e-3; 1e-2 |
| Clamped rectangle: edge moment with 7 x 7 and 5 x 5 functions | 2e-3 |
| Clamped square against [4]; b/a = 1.5 and 2 against table 35 of [1] (three digits) | 5e-3 (typically 1e-3) |
| Clamped circle lambda^2 = 10.2158; clamped square 35.99 [3] | 5e-5; 1e-3 |

### Validation
`tests/test_analytic_plates.py`:

| Case | Deviation or limit |
|---|---|
| Clamped circle, q = 0.1 MPa, a = 100, t = 5: w = q a^4 / (64 D) = 0.0650 mm, edge stress 3 q a^2 / (4 t^2) = 30 MPa | 1e-12 |
| The same simply supported: w = 0.265 mm, centre stress 49.5 MPa | 1e-12 |
| Point force 1000 N, clamped: w = P a^2 / (16 pi D) | 1e-6 |
| Load circle 10 mm, simply supported: M(0), w(0), closed forms of [1], section 19 | 1e-12 |
| Free hole of radius 0.001 a: w as the solid plate, hoop stress twice the solid centre stress | 1e-4 |
| Annular plate, clamped outside, guided inside: reciprocity of two ring loads (Maxwell-Betti) | 1e-10 |
| Simply supported rectangle, b/a = 1, 1.5, 2, table 8 of [1] | 0.06 % |
| Simply supported square: edge reaction; corner force | 0.09 %; 0.05 % |
| Clamped square against [4]: w; edge moment; centre moment | 8e-7; 1.6e-4; 4e-6 |
| Clamped rectangle, b/a = 1.5 and 2, table 35 | 0.3 % |
| lambda^2 of the clamped circle 10.21583 against 10.2158 | 2.6e-6 |
| lambda^2 of the simply supported circle 4.9351 against 4.935; clamped square 35.985 against 35.99 [3] | |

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
