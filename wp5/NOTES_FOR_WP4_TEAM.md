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
