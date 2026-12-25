# Spacecraft (feab-space)

Optional FEAB module with what a spacecraft structure needs and the usual calculation does not:

| Part | Command or load | In the window |
|---|---|---|
| Orbital heating (the Sun with the eclipse, albedo, infrared of the planet) | load `orbit_load` | Loads of a thermal analysis |
| The orbit from a report of GMAT | `gmat_orbit`, `import_gmat` | Tools > Model Setup |
| Margins of safety of the structure by ECSS-E-ST-32-10 | `margins` | Results > Assess > Margins; Tools > Assessments |
| Bolt margins by ECSS-E-HB-32-23 | `bolt_margins` | Results > Assess > Bolt margins; Tools > Assessments |

Install into the environment of FEAB: `pip install -e modules/feab-space` (ZIP: `"Install FEAB.bat" --modules space`). The
`.exe` and `.run` setups contain the module. FEAB finds it through the entry point `feab.modules`; the window switches
it off (Tools > Optional modules). Without the module these commands are not in the window, MCP or the command line. A project
with an `orbit_load` still opens: the load stays in it, inactive, and its analysis is not solved. Help of the tools:
[tools_en.md](tools_en.md).

Code: `modules/feab-space/feab_space/` (`orbit_load.py` the load, `orbit_heat.py` its numerics, `margins.py`,
`bolt_margins.py`, `gmat_reader.py` the report reader, `gmat_orbit.py` the orbit, `commands.py` the commands). Tests:
`python -m pytest modules/feab-space/tests` from the FEAB folder.

## The orbit from GMAT

The module reads a report of GMAT and makes an `orbit_load` from it. It does not contain or start GMAT.

**Status:** tested on made-up reports in the format of GMAT, not yet on a file written by GMAT itself. After the first import
compare the period, the altitude and the eclipse of the command `gmat_orbit` with what GMAT shows.

### What to set in GMAT

```
Create ReportFile FeabReport;
FeabReport.Filename = 'feab.txt';
FeabReport.WriteHeaders = true;
FeabReport.Precision = 16;
FeabReport.Add = {Sat.UTCGregorian, Sat.ElapsedSecs, Sat.EarthMJ2000Eq.X, Sat.EarthMJ2000Eq.Y, Sat.EarthMJ2000Eq.Z, Sat.EarthMJ2000Eq.VX, Sat.EarthMJ2000Eq.VY, Sat.EarthMJ2000Eq.VZ, Sat.Q1, Sat.Q2, Sat.Q3, Sat.Q4};
```

- Propagate at least one whole revolution. A step of 60 s is enough on a low orbit; two rows may be 30 deg of the orbit apart
  at most.
- The columns `VX` to `VZ` and `Q1` to `Q4` are optional. Without `Q1` to `Q4` use the attitude `nadir` or `sun`.
- `UTCModJulian` or `A1ModJulian` can replace `UTCGregorian`. The delimiter can be a space, comma, semicolon or tab.
- The direction to the Sun is computed from the date. More exact: add the position in a coordinate system with its origin in
  the Sun, MJ2000Eq axes and a name that starts with `Sun`. The direction is checked against the date (at most 1 deg apart);
  a report without a date needs `MJ2000Eq` or `ICRF` in the name. Positions in turning or ecliptic axes are refused.
- Moon: `planet` = `Moon` and the position in a system with its origin in the Moon and MJ2000Eq axes (give its name as `frame`).

### Steps

1. `gmat_orbit(path)`: period, altitude, angle beta, part of the eclipse and solar flux. Choose the hot and the cold case with
   them.
2. `import_gmat(analysis, case, path, selections, absorptivity, emissivity)`: adds the load to a case of a `heat` or
   `transient_heat` analysis. `duration` 0 = one revolution, repeated.
3. Add the support `radiation` on the same faces with an ambient of -270 degC and the same `emissivity`.
4. In `transient_heat` take a `dt` of some tens of seconds at most and an `end_time` of several revolutions, until the
   temperatures repeat.

MCP: the tools `feab_gmat_orbit` and `feab_import_gmat`. In the window: Tools > Model Setup.

### Attitude

| `attitude` | Meaning |
|---|---|
| `file` | The axes of the model are the body axes of GMAT; the rotation is from `Q1` to `Q4`. |
| `nadir` | The axis `pointing_axis` of the model (default -z) looks at the planet, `velocity_axis` (default +x) is near the flight direction. |
| `sun` | The axis `pointing_axis` looks at the Sun, `velocity_axis` is near the flight direction. |

`Q4` is the scalar part and the quaternion turns inertial components into body components. This is from the source code of GMAT
(`Attitude::ToCosineMatrix`, `CSFixed`). Check: for a satellite that points to the Earth, `file` and `nadir` must give the same
table.

### Assumptions

- The planet is a sphere without an atmosphere; the half-shadow is included.
- Defaults: Earth albedo 0.30 and 237 W/m^2; Moon albedo 0.12, 5 W/m^2 and 1190 W/m^2 more under the Sun. They are mean values. For
  the hot and the cold case give your own (`albedo`, `planet_infrared`, `planet_infrared_day`, `flux`).
- The direction to the Sun from the date is exact to about 0.01 deg (at the Moon 0.15 deg).

# Methods

The paths of the tests and the code below are in the folder `modules/feab-space/`.

## orbit_load

### Purpose
Heat absorbed by the faces of a spacecraft on an orbit: the Sun with the eclipse, the sunlight reflected by the planet
(albedo) and the infrared radiation of the planet. The table of the orbit is in the axes of the model; it is typed in, or
the command `import_gmat` makes it from a report of GMAT. The emission of the faces is a support of its own
(`radiation`, or `cavity_radiation` to space).

### Method
- Sun: as `solar_load` (parallel beam, shadows of the model), times the visible part of the Sun.
- The planet is a sphere with a diffuse surface. A face sees it as a cap of the sky of the half angle asin(R / d). The cap is
  divided into rays: Gauss points in sin^2 of the angle from its centre (`rings`) times 12 directions. Every ray is a beam
  with the shadows of the model.
- Radiance of a ray: solar band a S mu / pi, infrared (q + q_day mu) / pi. mu = max(cos zeta, 0), zeta is the zenith angle of the
  Sun where the ray meets the surface. Absorbed: alpha times the solar band, eps times the infrared.
- Time: every point of the table is one load vector with a triangular load-time curve, so the load is linear between the
  points. `period` repeats the table. The weights of the curves are chosen so that the sum at factor 1 is the time mean: the
  steady `heat` analysis uses it.

### Why this option
The absorbed heat does not depend on the temperature, so it is a load. The load holds the numbers of the orbit, so a project
needs neither the report file nor GMAT, only this module. For a face that sees the whole planet the integration over the cap
is exact.

### Internal procedure
- `feab_space.orbit_heat`: `cap_rays`, `PlanetView` (a planet direction that changes by less than 0.25 deg shares the shadow tests), `hat_tables`.
- Memory: one load vector per point of the table in `transient_heat`. A large model needs tens of points, not hundreds.
- Not included: reflections between the faces, a different albedo of ocean and land, mirror-like reflection. The time step `dt`
  must be short against the eclipse; edges shorter than the step are only approximate.

### Checks
- `info["orbit"]`: the times and the absorbed power from the Sun, the albedo and the planet [W] at every point, and the means.
- Refused: times that do not increase, a zero direction, a distance below the surface of the planet, a face in two selections.

### Validation
`tests/test_orbit_load.py`: the view factor of a sphere (R/d)^2 cos(lambda) and a plate parallel to the direction of the
planet; the albedo and the day side of a Lambert sphere (2/3); the time mean in the steady analysis; a thin plate over two
revolutions against the ordinary differential equation.

### Sources
1. D. G. Gilmore (ed.): Spacecraft Thermal Control Handbook, Vol. I. The Aerospace Press, 2002 (orbit environment). (not verified)
2. J. R. Howell: A Catalog of Radiation Heat Transfer Configuration Factors (sphere and plane element). (not verified)

## margins

### Purpose
The margin-of-safety table of a spacecraft structure in the form of ECSS-E-ST-32-10: per part and limit load case the
yield and ultimate margins with the factors of safety, the model, project and qualification factors, the governing case
of every part and the smallest margin; the quasi-static launch loads (axial and lateral g acting together) from three unit
cases.

### Method
- Design stress sigma_d = KM KP KQ sigma_vM(limit load); MoS_yield = Re / (FOSY sigma_d) - 1,
  MoS_ultimate = Rm / (FOSU sigma_d) - 1 at the largest von Mises stress of each part (Re, Rm of the material of the part).
  A margin >= 0 passes.
- Quasi-static loads: static cases of 1 g along +x, +y, +z (`unit_cases`); an acceleration (gx, gy, gz) [g] has the stress
  tensor gx S_x + gy S_y + gz S_z (superposition) and its von Mises stress. Generated vectors (`qsl_vectors`): axial +-a
  with the lateral l in `directions` directions of the lateral plane (default 36: a worst direction between two of them adds
  at most 0.4 %; 8 directions 7.6 %), axial +-a alone and lateral l alone.

### Why this option
- The factors of the project depend on the verification approach (qualification or protoflight model, test or analysis
  only) of ECSS-E-ST-32-10; they are inputs. The defaults FOSY 1.1 and FOSU 1.25 are the usual values of metallic
  structures verified by a qualification test.
- von Mises is the yield criterion of ductile metals; the ultimate margin with the same stress is the usual elastic
  analysis form. Composites, inserts, bolts and buckling need their own criteria (not here).
- Three unit cases and superposition give every direction of the lateral load without one static case per combination.

### Internal procedure
- `feab_space/margins.py` (numerics), session command `margins` in `feab_space/commands.py` (readonly).
- `exclude` = selections whose nodes, and the nodes within `exclude_radius` mm, do not count (stress singularities at
  supports and at point loads); `parts` limits the table.
- A part whose material has no Re or Rm gets no margin and a note.
- A node on the interface of two parts is assessed once per part, each time with the stresses and the strength of that part.

### Checks
- A factor below 1: `CommandError`. `unit_cases` without x, y and z, or without axial_g / lateral_g: `CommandError`.
- Not a static result with stresses: `CommandError`.

### Validation
- `tests/test_margins.py`: a bar on rollers in uniform tension (sigma = F / A exact): both margins to 1e-9 with
  FOSY 1.25, FOSU 1.4, KM 1.1; the same with KQ 1.25 fails; QSL 7.5 g axial with 3 g lateral from unit cases: the
  governing stress 7.5 sigma_1 and its margin to 1e-9, 26 load vectors; the exclusion of a loaded face; the QSL vectors
  and the governing row; aluminium on steel, heated: the largest stress and the margin of each part from its own elements,
  in both orders of the parts.

### Sources
1. ECSS-E-ST-32-10C Rev.2: Space engineering - Structural factors of safety for spaceflight hardware. ESA-ESTEC, 2019.
   (not verified)
2. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013. (not verified)

## bolt_margins

### Purpose
Margins of safety of the bolted joints of a spacecraft in the form of ECSS-E-HB-32-23: separation (gapping) of the
clamped parts, bolt yield and ultimate, and slip, per FE bolt and load case (session command `bolt_margins`).

### Method
- Forces per case from the FE split of [bolt_assessment](../../../docs/methods/en/connections.md#bolt_assessment): F_SA (bolt force increment), F_PA = F_A - F_SA
  (unloading of the clamped parts), F_Q (transverse force through the joint plane), M_b (bending of the bolt).
- Preload: the FE preload F_V is nominal; F_V,max = (1 + Gamma) F_V, F_V,min = (1 - Gamma) F_V - F_Z - dF_th (Gamma the
  scatter of the tightening method, F_Z the embedding loss of VDI 2230 unless given, dF_th a thermal loss).
- Kd = KM KP KQ. MoS_sep = F_V,min / (FOS_sep Kd F_PA) - 1 (F_PA > 0); MoS_y = 1 / sqrt((sigma / Rp0.2)^2 + 3 (tau / Rp0.2)^2) - 1
  with sigma = (F_V,max + FOSY Kd F_SA+) / A_s + FOSY Kd |M_b| / W_s and tau = FOSY Kd F_Q / A_s; MoS_u the same with Rm and
  FOSU; W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi); MoS_slip = mu q_F (F_V,min - Kd F_PA+) / (FOS_slip Kd F_Q) - 1 (mu > 0).
  The preload is not multiplied by the factors (it is not an external load).
- tau = 0 only when friction carries F_Q (mu given and MoS_slip >= 0). Without a friction coefficient, or when the joint slips,
  the bolt carries the whole F_Q (`F_Q_carried_by`), with the thread in the shear plane.

### Why this option
- The linear FE gives the force split of the joint (the load factor Phi from the stiffness of the real parts); the margins
  of the handbook then need only the preload range and the factors, which are project data (inputs).
- The separation itself (the nonlinear opening) is modelled by `nonlinear_static` with contact and preloaded bolts
  ([analyses: nonlinear_static](../../../docs/methods/en/analyses_nonlinear.md#nonlinear_static)); the margin here is the design check of the linear
  analysis.

### Internal procedure
- `feab_space/bolt_margins.py` (numerics), the session command `bolt_margins` runs `bolt_assessment.assess` for the forces and
  takes d, class and A_s of every bolt from its beam (`info["constraints"]["beams"]`), Rp0.2 and Rm of ISO 898-1 / 3506-1.
- Forces below 1e-6 F_V count as zero (round-off of the preload case).
- Defaults (to be replaced by the values of the project): scatter 0.25, FOSY 1.1, FOSU 1.25, FOS_sep 1.2, FOS_slip 1.1.

### Checks
- A bolt without preload, F_V,min <= 0, a factor below 1, scatter outside 0 ... 1: `CommandError`.

### Validation
- `tests/test_bolt_margins.py::test_ecss_bolt_margins_by_hand`: two plates with M10 8.8, F_V 10 kN, F_A 4 kN, F_Q 500 N:
  the four margins by hand from the FE forces to 1e-12; the preload case has no separation and no slip margin.
- `test_a_bolt_without_friction_carries_the_transverse_force`: M8 8.8 with 20 kN across: negative without friction.

### Sources
1. ECSS-E-HB-32-23A: Space engineering - Threaded fasteners handbook. ESA-ESTEC, 2010. (not verified)
2. VDI 2230 Part 1: Systematic calculation of highly stressed bolted joints. VDI, 2015 (embedding loss F_Z).
3. NASA-STD-5020B: Requirements for threaded fastening systems in spaceflight hardware. NASA, 2021. (not verified)
