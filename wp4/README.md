# wp4/ - to be added

Copy the WP4 team's files here (same names, so WP5 finds them):

- `design_space.json`  (read by WP5: materials, fasteners, safety factors, loads, wall)
- `config.py`          (WP5 imports `build_fitting_loads` from it)
- `report.py`
- `wp4_tool.py`
- `graphs/D12.csv`, `graphs/D14.csv`, `graphs/D15.csv`

Then run `python wp4_tool.py` from inside this folder once, so `results/summary.json` exists.
If any file name or location differs, change the paths in `wp5/wp5_design.json -> "wp4"`
(`config_path`, `config_module`, `summary_path`) instead of editing the Python.

Before running, see `../wp5/NOTES_FOR_WP4_TEAM.md` (the `"2024-T3"` name bug stops the tool).
WP5 stops if `config.py` or `results/summary.json` cannot be used (`--allow-fallback` overrides this).
