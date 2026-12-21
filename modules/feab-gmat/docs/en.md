# Data of GMAT

The module reads a report of GMAT and makes the thermal load of a spacecraft in FEAB from it: the Sun with the eclipse, the
albedo and the infrared radiation of the planet. It does not contain or start GMAT.

**Status:** tested on made-up reports in the format of GMAT, not yet on a file written by GMAT itself. After the first import
compare the period, the altitude and the eclipse of the command `gmat_orbit` with what GMAT shows.

Code: `modules/feab-gmat/feab_gmat/` (`reader.py` reader, `orbit.py` orbit, `commands.py` commands). The physics is in the FEAB
kernel: the load `orbit_load` (`docs/methods/en/kernel.md`).

## What to set in GMAT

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

## Steps

1. `gmat_orbit(path)`: period, altitude, angle beta, part of the eclipse and solar flux. Choose the hot and the cold case with
   them.
2. `import_gmat(analysis, case, path, selections, absorptivity, emissivity)`: adds the load to a case of a `heat` or
   `transient_heat` analysis. `duration` 0 = one revolution, repeated.
3. Add the support `radiation` on the same faces with an ambient of -270 degC and the same `emissivity`.
4. In `transient_heat` take a `dt` of some tens of seconds at most and an `end_time` of several revolutions, until the
   temperatures repeat.

MCP: the tools `feab_gmat_orbit` and `feab_import_gmat`. In the window: Tools > Model Setup.

## Attitude

| `attitude` | Meaning |
|---|---|
| `file` | The axes of the model are the body axes of GMAT; the rotation is from `Q1` to `Q4`. |
| `nadir` | The axis `pointing_axis` of the model (default -z) looks at the planet, `velocity_axis` (default +x) is near the flight direction. |
| `sun` | The axis `pointing_axis` looks at the Sun, `velocity_axis` is near the flight direction. |

`Q4` is the scalar part and the quaternion turns inertial components into body components. This is from the source code of GMAT
(`Attitude::ToCosineMatrix`, `CSFixed`). Check: for a satellite that points to the Earth, `file` and `nadir` must give the same
table.

## Assumptions

- The planet is a sphere without an atmosphere; the half-shadow is included.
- Defaults: Earth albedo 0.30 and 237 W/m^2; Moon albedo 0.12, 5 W/m^2 and 1190 W/m^2 more under the Sun. They are mean values. For
  the hot and the cold case give your own (`albedo`, `planet_infrared`, `planet_infrared_day`, `flux`).
- The direction to the Sun from the date is exact to about 0.01 deg (at the Moon 0.15 deg).
