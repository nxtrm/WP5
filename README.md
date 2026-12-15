# AE2111-I Spacecraft Design - WP4 & WP5

| Folder | Content | Owner |
|---|---|---|
| `wp4/` | Solar array / RTG lug attachment (`wp4_tool.py`, `design_space.json`) | WP4 team |
| `wp5/` | Main structural shell (`wp5_tool.py`, `wp5_design.json`) | WP5 |

WP5 reads materials, fasteners, safety factors, launch loads, the solar array mass and the
trade-off scores **directly from the WP4 files**, so those values only exist in one place.
The selected WP4 fitting (report Table 6.2) is evaluated with WP4's own `wp4_tool.evaluate()`,
and re-checked on the WP5 shell. Final WP4: github.com/nxtrm/WP4 (report D03_WP4_5).

## Setup (Windows)
```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

## Run
```
python wp5/wp5_tool.py      # -> wp5/results/report_wp5.md, summary.json, materials.csv,
                            #    geometry_sweep.csv, figures
```
WP5 does not need `wp4/results/`: it calls the WP4 code directly. Run `wp4/wp4_tool.py` only
to reproduce the WP4 sweep itself.
`wp5_tool.py` can be run from any folder; all paths are relative to `wp5/wp5_design.json`.

WP5 **stops** if `wp4/config.py` or `wp4/wp4_tool.py` cannot be used, so a report can
never silently contain placeholder WP4 numbers. While WP4 is unfinished you can run
```
python wp5/wp5_tool.py --allow-fallback
```
which uses the PLACEHOLDER `wp4.fallback` values and marks the report **NOT FOR SUBMISSION**.

## Linking the final WP4
1. Copy the WP4 files into `wp4/` (see `wp4/README.md`).
2. `wp5_design.json -> wp4.selected_design` holds the WP4 report Table 6.2 design; the report
   warns if WP4's code gives a different mass than the report (354.9 g).
3. Run `python wp5/wp5_tool.py` (no flag). It must run without "PLACEHOLDER" warnings.
4. Set `baseline.material` to the trade-off winner and rerun. The report re-checks the WP4
   fitting on that shell; send WP4 the final shell material + `t1`.

## Shell geometry (R and L) from the volume
`volume` sets the internal volume the central shell must hold. Current setting: `source = fixed`,
all propellant tanks (max 1.07 m3 combined) sit inside the cylindrical part, so
V = `V_m3` x (1 + `margin_fraction`) with only pi R^2 L counted (`caps_hold_propellant = false`).
Alternative: `source = propellant` (propellant mass / density x (1 + ullage), the shell is the
tank). The design shell (`shell.R_m`, `L_m`) is checked against this volume. The shell radius must equal the radius of an Ariane 6
standard launch adapter (`launcher.adapter_diameters_m` = 937, 1194 and 1666 mm, Ariane 6 User's
Manual, Issue 2 Rev 0, March 2021, section 5.1 and Table 5.4.1a), because the cylinder sits directly
on the adapter's separation ring. `geometry_sweep` tries only those radii; the length follows from
the volume, so every candidate holds the same volume. Only the pressurised shell has end caps: its
total height is H = L + 2R (hemispherical caps), while the unpressurised shell is an open, flat-ended
cylinder with H = L. Each candidate runs the full mass loop (pressure, Euler + shell buckling, brackets),
for every material in `shell.materials` (the same candidates as the trade-off) and every pressure case listed. The report ranks them and marks the lightest
feasible one; `geometry_sweep.png` shows mass, buckling margins, shape and t1 against R.
With `use_best_geometry: true` the best geometry becomes the design; with `false` it only ranks.
The `bounds` block is enforced: the tool stops if `shell.R_m` / `L_m` are outside it or `shell.R_m` is
not an adapter radius, `size_shell` only searches t1 inside `bounds.t1_m`, and a sweep candidate with R,
L or t1 outside the bounds is infeasible.

## Baseline design
`wp5_design.json -> baseline` selects THE design (material + pressurised or not). The mass
breakdown, L-bracket table, WP4 wall check, bounds check, sensitivity
analysis and debris check all use it. The report warns when the trade-off picks a different
material.

## Tests
```
python -m pytest wp5/tests
```
The tests use mock WP4 data in `wp5/tests/fixtures/wp4/` (test data only, not real inputs).

## Folder layout
```
wp4/
  design_space.json   config.py   wp4_tool.py   plot_bruhn.py
  graphs/D12.csv  graphs/D13.csv  graphs/D14.csv  graphs/D15.csv
wp5/
  wp5_design.json     wp5_config.py   wp5_report.py   wp5_tool.py
  data/debris_flux.csv               (paste ORDEM 3.2 / MASTER flux here)
  NOTES_FOR_WP4_TEAM.md              (issues found while linking)
  tests/                             (pytest; fixtures/wp4 = mock WP4 data)
```

## Rules
- Inputs go in the JSON files, never hard-coded in the Python.
- Shared data (materials, fasteners, safety factors) is edited in `wp4/design_space.json` only.
- `results/` folders are not committed; rerun the tools to recreate them.
- The full source code goes in the report appendix as text (does not count toward the page limit).
