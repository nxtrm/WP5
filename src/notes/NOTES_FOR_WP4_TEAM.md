# Notes for the WP4 code and WP5 JSON interface

Checked against the **final** WP4: github.com/nxtrm/WP4 (commit 7d65055) and report D03_WP4_5.

## Solved in the final WP4
1. ~~`"2024-T3"` material name bug~~ - fixed (`Al2024-T3`).
2. ~~Run-folder dependency~~ - fixed: `config.py` now loads `graphs/` relative to its own file.

## Still open
3. **Repo design space is not the selected design.** `design_space.json -> design_space` is set to the
   M2 "108 bolts" study (report 6.4, 216.4 g), so `results/summary.json` holds that design, not the
   selected M6 3x2 fitting of Table 6.2 (354.9 g). The selected report design and WP5 launch-axis
   mapping are now stored under `design_space.json -> wp5_interface`; the exporter evaluates and
   writes them with the shared inputs to the repository-level `wp4-5_interface.json`.
4. **Al7075-T73 properties differ between report and code.** Report Table 6.4: E = 72.0 GPa,
   Fty = 435 MPa. `design_space.json`: E = 71.0 GPa, Fty = 386 MPa (F_bry 627 MPa). The code value is
   the one used for the wall checks; please confirm which is right and fix the other.
5. **Wall = WP5 shell.** WP4 assumes `wall.nominal_thickness_m = 2.12 mm` (Al7075-T73). WP5 compares
   the baseline shell against this saved wall, but does not re-evaluate the fitting with WP4 code.
   Update `wall.material` / `wall.nominal_thickness_m` in WP4 and regenerate the JSON snapshot when
   WP5 finalizes its shell.
6. **Optional:** add `"nu"` (Poisson's ratio) to the shared materials; WP5 needs it for shell
   buckling (now in `wp5_design.json -> poisson_ratio`).
7. **Bus radius for LC3:** WP4 uses R = 0.78 m (WP4 report Table 2.5). The WP5 shell radius must now
   equal an Ariane 6 standard adapter radius (PLA6 937 / 1194 / 1666 -> R = 0.4685 / 0.597 / 0.833 m,
   Ariane 6 User's Manual Issue 2 Rev 0, 5.1 and Table 5.4.1a). The WP5 design uses 0.833 m; update LC3
   once the final WP5 radius is chosen.

## Interface WP5 relies on
- Run `python wp4/export_wp5.py` after changes to WP4 data or code. WP5 reads only
  `wp4-5_interface.json`; it does not import `config.py` or `wp4_tool.py`.
- The snapshot contains materials, fasteners, safety factors, wall, solar array mass and fitting
  count, launch accelerations, interface load resultant (limit load), fitting mass and margins,
  and trade-off weights / qualitative scores.
- Keep the JSON schema at version 1 stable or coordinate a corresponding WP5 loader update.
- `safety_factors.local_design_factor = 1.5` is KQ x KLD (1.25 x 1.2). The interface exports
  KQ and KLD separately because WP5 applies KLD only to joints, not global shell buckling.
- `tradeoff.criteria` weights and `tradeoff.qualitative_scores`: WP5 uses the same weights and
  scores (cost, manufacturability, galvanic_corrosion) for its shell trade-off.
