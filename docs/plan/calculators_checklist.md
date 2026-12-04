# Analytické kalkulačky v pásu nástrojů – výběr (4. 12. 2026)

Vybráno majitelem (zaškrtnuté = chci mít). Nevybrané stávající kalkulačky se z pásu nástrojů okna Kalkulačky skryjí;
kód a příkaz `calculate` (MCP, CLI) zůstávají. Nevybrané návrhy se nedělají.

## V pásu (stávající, 18)
- [x] Průřezové charakteristiky – `section`
- [x] Nosník o jednom poli (Macaulay) – `beam`
- [x] Spojitý nosník – `continuous_beam`
- [x] Zakřivený prut (Winkler-Bach) – `curved_beam`
- [x] Prstenec (Castigliano) – `ring`
- [x] Krut průřezů – `torsion_section`
- [x] Vzpěr prutu – `column`
- [x] Šroubový spoj (VDI 2230, EN 1993-1-8) – `bolt_joint`
- [x] Skupina šroubů – `bolt_group`
- [x] Svary (EN 1993-1-8, únava) – `weld`
- [x] Lepený spoj – `bonded_lap`
- [x] Lisovaný spoj – `press_fit`
- [x] Zaklapávací háček – `snap_fit`
- [x] Ohyb desek – `plate`
- [x] Vlastní frekvence – `natural_frequency`
- [x] Tlumení – `damping`
- [x] Tření – `friction`
- [x] Pružiny – `helical_spring`

## Nové k naprogramování (9)
- [ ] ✚ Pero a drážkování (DIN 6892)
- [ ] ✚ Kolíky a čepy (střih, otlačení)
- [ ] ✚ Nýtový spoj
- [ ] ✚ Příruba (EN 1591, zjednodušeně)
- [ ] ✚ Kritické otáčky hřídele (Dunkerley, Rayleigh)
- [ ] ✚ Hřídel – pevnost a únava (DIN 743)
- [ ] ✚ Valivá ložiska – trvanlivost (ISO 281)
- [ ] ✚ Únava bez sítě (Wöhler, Goodman / Haigh, Miner)
- [ ] ✚ Převod tvrdosti (HB, HV, HRC → Rm)

## Skryté v pásu (stávající, 12)
`arc`, `plate_buckling`, `shell_buckling`, `pressure_cylinder`, `rotating_disc`, `hertz_contact`, `impact`, `drop`,
`stress_concentration`, `thermal_mismatch`, `convection`, `fdm_print`

## Nevybrané návrhy
Rámový roh, klopení M_cr, ozubení ISO 6336, nosník na pružném podloží, tenkostěnná nádoba, izolace vibrací, vedení tepla,
ohřev / chladnutí, lomová mechanika jako kalkulačka.
