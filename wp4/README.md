# wp4/ - final WP4 code (to be copied in)

Source: github.com/nxtrm/WP4 (final version, commit 7d65055) - report D03_WP4_5.
Copy these files here with the same names, so WP5 finds them:

- `design_space.json`  (WP5 reads: materials, fasteners, safety factors, loads, wall, trade-off scores)
- `config.py`          (WP5 imports `build_fitting_loads`; it loads `graphs/` on import)
- `wp4_tool.py`        (WP5 imports `Context` and `evaluate` to evaluate the selected fitting)
- `plot_bruhn.py`
- `graphs/D12.csv`, `graphs/D13.csv`, `graphs/D14.csv`, `graphs/D15.csv`

(`report.py` from the draft version no longer exists.)

WP5 does **not** need `results/summary.json`: it evaluates the selected WP4 design (report Table 6.2,
`wp5/wp5_design.json -> wp4.selected_design`) with `wp4_tool.evaluate()`. Running `wp4_tool.py`
is only needed to reproduce the WP4 sweep itself.

If a file name or location differs, change the paths in `wp5/wp5_design.json -> "wp4"`
(`config_path`, `config_module`, `tool_module`) instead of editing the Python.
WP5 stops if `config.py` or `wp4_tool.py` cannot be used (`--allow-fallback` overrides this).
See `../wp5/NOTES_FOR_WP4_TEAM.md` for open points in the WP4 code.
