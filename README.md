# AE2111-I Spacecraft Design - WP4 & WP5

| Folder | Content | Owner |
|---|---|---|
| `wp4/` | Solar array / RTG lug attachment (`wp4_tool.py`, `design_space.json`) | WP4 team |
| `src/` | Main structural shell (`wp5_tool.py`, `wp5_design.json`) | WP5 |

WP5 reads WP4's materials, fasteners, safety factors, launch loads, solar-array mass,
trade-off scores, and selected-fitting evaluation from a generated JSON snapshot. WP5 does
not import WP4 code. Final WP4: github.com/nxtrm/WP4 (report D03_WP4_5).

## Setup (Windows)
```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

## Run
```
python wp4/export_wp5.py   # refresh wp4-5_interface.json from WP4
python src/wp5_tool.py     # -> console summary + src/results/summary.json and CSVs
```
Regenerate the snapshot whenever WP4 inputs or code change. `wp5_tool.py` can be run from
any folder; configuration paths are relative to `src/wp5_design.json`.

WP5 stops if the WP4 snapshot is missing or invalid. All WP4 inputs, including the selected
fitting and launch accelerations, come from that snapshot.

## Linking the final WP4
1. Update WP4 files in `wp4/` (see `wp4/README.md`).
2. `wp4/design_space.json -> wp5_interface.selected_design` holds the WP4 report Table 6.2 design.
3. Run `python wp4/export_wp5.py`, then `python src/wp5_tool.py`.
4. Set `baseline.material` to the trade-off winner and rerun. WP5 compares the shell wall
   with the wall used for the exported WP4 fitting evaluation; it does not re-run WP4 checks.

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
feasible one (console summary, `geometry_sweep.csv`).
With `use_best_geometry: true` the best geometry becomes the design; with `false` it only ranks.
The `bounds` block is enforced: the tool stops if `shell.R_m` / `L_m` are outside it or `shell.R_m` is
not an adapter radius, `size_shell` only searches t1 inside `bounds.t1_m`, and a sweep candidate with R,
L or t1 outside the bounds is infeasible.

## Baseline design
`src/wp5_design.json -> baseline` selects THE design (material + pressurised or not). The mass
breakdown, L-bracket table, WP4 wall consistency warning, bounds check, sensitivity
analysis all use it. The console summary marks it in the material table.

## Tests
```
python -m pytest src/tests
```
The tests use mock WP4 data in `src/tests/fixtures/wp4/` (test data only, not real inputs).

## Folder layout
```
wp4/
  design_space.json   config.py   wp4_tool.py   export_wp5.py
wp4-5_interface.json  # generated interface snapshot
src/
  wp5_design.json     wp5_config.py   wp5_tool.py
  notes/              (walkthrough and WP4 notes)
  tests/              (pytest; fixtures/wp4 = mock WP4 data)
```

## Rules
- Inputs go in the JSON files, never hard-coded in the Python.
- Shared data (materials, fasteners, safety factors) is edited in `wp4/design_space.json` only;
  regenerate the WP5 snapshot after changes.
- `results/` folders are not committed; rerun the tools to recreate them.
- The full source code goes in the report appendix as text (does not count toward the page limit).
