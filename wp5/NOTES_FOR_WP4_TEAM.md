# Notes for the WP4 code (from linking WP5) - nothing was changed in wp4/

Checked against the **final** WP4: github.com/nxtrm/WP4 (commit 7d65055) and report D03_WP4_5.

## Solved in the final WP4
1. ~~`"2024-T3"` material name bug~~ - fixed (`Al2024-T3`).
2. ~~Run-folder dependency~~ - fixed: `config.py` now loads `graphs/` relative to its own file.

## Still open
3. **Repo design space is not the selected design.** `design_space.json -> design_space` is set to the
   M2 "108 bolts" study (report 6.4, 216.4 g), so `results/summary.json` holds that design, not the
   selected M6 3x2 fitting of Table 6.2 (354.9 g). WP5 therefore does **not** read `summary.json`: it
   evaluates the Table 6.2 design with WP4's own `wp4_tool.evaluate()` (see
   `wp5_design.json -> wp4.selected_design`). Suggest restoring the final design space, or adding
   the selected design to the WP4 JSON, so the repo reproduces the report.
4. **Al7075-T73 properties differ between report and code.** Report Table 6.4: E = 72.0 GPa,
   Fty = 435 MPa. `design_space.json`: E = 71.0 GPa, Fty = 386 MPa (F_bry 627 MPa). The code value is
   the one used for the wall checks; please confirm which is right and fix the other.
5. **Wall = WP5 shell.** WP4 assumes `wall.nominal_thickness_m = 2.12 mm` (Al7075-T73). WP5 re-runs
   WP4's `evaluate()` for the Table 6.2 fitting on the WP5 baseline shell (material + thickness) and
   reports the margins, so a different shell material is checked automatically. Once WP5 is final,
   update `wall.material` / `wall.nominal_thickness_m` in WP4 so the WP4 report and code match.
6. **Optional:** add `"nu"` (Poisson's ratio) to the shared materials; WP5 needs it for shell
   buckling (now in `wp5_design.json -> poisson_ratio`).
7. **Bus radius for LC3:** WP4 uses R = 0.78 m (WP4 report Table 2.5). The WP5 shell radius must now
   equal an Ariane 6 standard adapter radius (PLA6 937 / 1194 / 1666 -> R = 0.4685 / 0.597 / 0.833 m,
   Ariane 6 User's Manual Issue 2 Rev 0, 5.1 and Table 5.4.1a). The WP5 design uses 0.833 m; update LC3
   once the final WP5 radius is chosen.

## Interface WP5 relies on (please keep stable, or tell WP5 when it changes)
- `config.build_fitting_loads(cfg)` returns `(cases, loads, labels, thermal_mask, F1_info)`;
  `loads` is (n_vectors x 6) `[Fx, Fy, Fz, Mx, My, Mz]` per fitting, **limit loads** (no factor).
  WP5 takes the largest force magnitude (2326 N = report P). `F1_info` = `(name, F1, F2)`.
- `wp4_tool.Context(cfg)` and `wp4_tool.evaluate(design, ctx)` with the design keys of Table 6.2;
  WP5 uses `mass.per_fitting`, `mass.wall_local`, `MS`, `feasible`.
- `safety_factors.local_design_factor = 1.5` is KQ x KLD (1.25 x 1.2). WP5 needs them apart
  (KLD is not applied to global shell buckling) and checks the product.
- `tradeoff.criteria` weights and `tradeoff.qualitative_scores`: WP5 uses the same weights and
  scores (cost, manufacturability, galvanic_corrosion) for its shell trade-off.
