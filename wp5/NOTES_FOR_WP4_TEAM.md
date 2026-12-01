# Notes for the WP4 code (found while linking WP5) - nothing was changed in wp4/

1. **Bug - tool stops at start:** `design_space.lug_materials` contains `"2024-T3"`, but the material key is
   `"Al2024-T3"`. `load_config` exits with "material '2024-T3' is not in 'materials'". Rename it.
2. **Run-folder dependency:** `wp4_tool.py` loads `graphs/D12.csv` etc. relative to the *current* folder, so it only
   runs from inside `wp4/`. Suggest:
   `HERE = os.path.dirname(os.path.abspath(__file__))` and `load_curves(D12_CURVES, os.path.join(HERE, "graphs", "D12.csv"))`.
3. **Wall = WP5 shell:** WP4 assumes `wall.nominal_thickness_m = 2.12 mm` (Al7075-T73). WP5 currently converges to a
   thinner shell. Once WP5 is final, update `wall.material` / `wall.nominal_thickness_m` and rerun WP4 (WP5 prints a
   warning while they differ).
4. **Optional:** add `"nu"` (Poisson's ratio) to the shared materials; WP5 needs it for shell buckling (now taken from
   `wp5_design.json -> poisson_ratio`).
5. **Interface WP5 relies on** (please keep it stable, or tell WP5 when it changes):
   - `config.build_fitting_loads(design_space)` returns `(_, loads, labels, _, F1_info)` with `loads` an
     (n_cases x 6) array whose first 3 columns are the force per fitting. WP5 takes the largest |F| over the cases.
   - Is that force a **limit** load (no safety factor applied)? WP5 assumes so when scaling the tank attachments.
   - `results/summary.json -> <lug material> -> top[0] -> mass.per_fitting / design / MS`. WP5 reads the
     material set in `wp5_design.json -> wp4.lug_material` (now `Al7075-T6`): tell WP5 which material you select.
