# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

TU Delft AE2111-I (spacecraft design) student project. `wp4/` sizes the lug fitting that attaches a solar array / RTG to the spacecraft wall (WP4 team's code). `wp5/` designs the main structural cylindrical shell (the WP5 assignment, brief = `AE2111-I_2026_Spacecraft_WP5 (2).pdf`, sections 5.1–5.8). WP5 **consumes WP4 outputs**. Both tools are config-driven Python scripts that write a Markdown report, `summary.json`, CSVs and figures. The full source code goes in the report appendix, so keep code readable, and keep comments that cite the brief's section and equation numbers.

## Commands

Setup on Windows (`.vscode/settings.json` expects `.venv`): `python -m venv .venv`, `.venv\Scripts\activate`, `pip install -r requirements.txt` (numpy, matplotlib, pytest).

```
python wp5/wp5_tool.py                # any cwd; outputs in wp5/results/ (calls WP4's code itself)
cd wp4 && python wp4_tool.py          # only to reproduce the WP4 sweep; run from inside wp4/
python wp5/wp5_tool.py --allow-fallback --no-plots   # use PLACEHOLDER WP4 values (report marked NOT FOR SUBMISSION)
python wp5/wp5_tool.py other.json --out DIR
python -m pytest wp5/tests                          # all tests
python -m pytest wp5/tests/test_wp5.py -k bracket   # single test / subset
```

WP5 does not need a WP4 run first: it evaluates the selected WP4 fitting with WP4's own code. `wp5/wp5_tool_walkthrough.md` follows one run step by step. `results/` folders are git-ignored; rerun the tools to recreate them. Tests don't need WP4: they point the config at mock data in `wp5/tests/fixtures/wp4/` (stubs of `config.py` and `wp4_tool.py`, plus `design_space.json` and `results/summary.json`).

## Working with WP4

- `wp4/` is the WP4 team's code. `wp5/NOTES_FOR_WP4_TEAM.md` lists issues to hand back to them rather than fixing them directly. Ask before editing `wp4/`.
- WP4's Bruhn curve data must live in `wp4/graphs/`, because `config.py` resolves that path from its own location.
- When WP4 changes `build_fitting_loads` or `evaluate`, `wp5_config.link_wp4`'s broad `except` turns any mismatch into a WP5 stop, or, with `--allow-fallback`, into silent placeholder values. Update the stubs in `wp5/tests/fixtures/wp4/` to match the real signatures, and after any WP4 change run the real chain without `--allow-fallback`, not only the tests.
- Materials that exist only in the fixture `design_space.json` (not in the real `wp4/design_space.json`) make the tests pass but the real run fail. Put WP5-only materials in `wp5_design.json → extra_materials`.

## Architecture

### Single source of truth across WPs
`wp5_config.load_config()` does **all file I/O** and returns a fully resolved config dict:
- It reads `wp5/wp5_design.json`, and keys starting with `_` are comments (`strip_notes`).
- It copies shared data from `wp4/design_space.json` into `cfg`: materials, fastener catalogue, the safety-factor chain (`model_factor`, `project_factor`, `local_design_factor`, `FOSY`), the pull-through options, the wall material and thickness, and the solar array mass and number of fittings.
- It derives the launch g-levels from the WP4 load cases that have `accel_g`. `wp4.launch_axis_index` maps the WP4 frame to WP5's z axis.
- It imports `wp4/config.py` under the name `wp4_config`, which avoids a clash with `wp4`'s own `from config import *`. It then calls `build_fitting_loads(design_space)` and takes the max |F| (columns 0–2) as the WP4 interface **limit** load.
- It imports `wp4/wp4_tool.py` and runs `evaluate()` on `wp4.selected_design` (WP4 report Table 6.2) for the fitting mass, margins and feasibility (`_link_selected_design`). Only if `selected_design` is removed does it fall back to `wp4/results/summary.json[<wp4.lug_material>].top[0]` (`_link_summary`). The imported modules live in the module-level `_WP4`, not in `cfg`, because `cfg` is deep-copied.
- It stores everything in `cfg["wp4_resolved"]`. A failure calls `sys.exit` unless `allow_fallback`. In that case it uses the `wp4.fallback` values, records them in `fallbacks_used` and adds them to `load_warnings`.
- It adds `extra_materials` (WP4 wins on a name clash) and fills Poisson's ratio from `poisson_ratio`, then validates inputs.

`Context(cfg)` never touches files: it holds the derived safety factors and helper methods. `SF` is the WP4 chain × FOSY, `SF_buckling` is the chain × `FOS_buckling`, and `SF_pressure` is `pressure_factor`. `strength()` falls back to Ftu for composites, and `tau_allow()` and `F_bry()` derive missing allowables. The geometry sweep and sensitivity analysis work by deep-copying the resolved `cfg`, mutating one value (`set_path` with dotted paths such as `"launcher.n_axial_g"`) and building a new `Context`. Keep new code compatible with that pattern: no I/O or caching outside `load_config`.

### WP5 pipeline (`wp5_tool.py`, organised by brief section)
- **5.2** `t_pressure`, `end_caps`: hoop-stress thickness and hemispherical or flat end caps. Caps exist only when pressurised (`has_caps`): the unpressurised shell is an open, flat-ended cylinder, so it has no cap mass, no cap volume (`caps_volume`) and total height H = L (`cap_height`). In the sweep, L and H therefore depend on the pressure case.
- **5.3** `sigma_euler` (eq. 4.1), `sigma_shell` + `k_min` (eqs. 4.2–4.4): `size_shell` steps `t1` up from max(pressure thickness, minimum gauge, `bounds.t1_m` low) by `t_step_m` until both buckling margins are ≥ 0, and raises `RuntimeError` if nothing up to the `bounds.t1_m` high end passes. It reports the driver: pressure, minimum gauge, t1 lower bound or buckling.
- **5.4** sandwich panel mass; `tank_attachments` scales the WP4 fitting mass by the load ratio. Note the `use_brief_ratio_literally` flag: the brief's literal ratio looks inverted.
- **5.5** `size_L_bracket`: a brute-force search over bolts per leg × fastener size × width `b` × thickness `t`, with an optional local wall doubler. The checks are bracket bending, bearing and pull-through on the bracket and the wall, and the bolt tension/shear interaction. They mirror WP4's `part_checks` and `fastener_dims`, so keep the two consistent. `shell_loads` puts panel, component and closing-panel masses through the brackets to get the shell loads Bx/By/Bz and the base moment.
- **5.6** `converge`: a fixed-point loop on structure mass. Total mass gives the compressive load, which gives `size_shell`, which together with `shell_loads` gives a new structure mass. `main` runs it for every `shell.materials` entry × {pressurised, unpressurised}. Then come `tradeoff` (same 1–5 linear scoring as WP4; the quantitative criteria read result keys such as `m_struct_kg` and `cte_mismatch_lug`, and the qualitative ones read `material_scores`), `validate`, `dry_mass_check` (converged dry mass against `mass_budget.wp2_dry_mass_kg`), `wp4_consistency` (WP4's assumed wall must equal the WP5 shell), `check_bounds`, and `sensitivity` (±`delta_fraction`).
- **5.1/5.3 geometry** `required_volume` gives the volume the shell must enclose (`volume` block). The current setting is `source = fixed`: the propellant tanks (1.07 m³ max) sit inside the cylinder, V = `V_m3 × (1 + margin_fraction)`, and the caps are not counted. The alternatives are `propellant` (the shell is the tank) and `current_shell`. `validate` warns when the design shell is smaller than V. The shell radius is **not free**: it must equal a launch adapter radius, `adapter_radii(cfg)` = `launcher.adapter_diameters_m / 2` (Ariane 6 PLA6 937/1194/1666, User's Manual Issue 2 Rev 0, 5.1 and Table 5.4.1a). `load_config` stops if `shell.R_m` is not one of them or if `shell.R_m`/`L_m` are outside `bounds`. `sweep_geometry` takes every adapter radius, computes L = `length_for_volume`, runs `converge` for every `shell.materials` entry (the same list as the trade-off; a separate `geometry_sweep.materials` is rejected) and each `geometry_sweep.pressurised` case, marks a point infeasible if R, L or t1 break the `bounds`, the fairing or the constraints, and picks the lightest feasible one. With `use_best_geometry`, the best geometry becomes the design; otherwise the design keeps `shell.R_m`/`L_m`.
- **5.7** penetration depth `t = K m^0.352 v^0.875 rho^0.167` (in g, km/s, g/cm³ → cm), its inverse `critical_diameter`, and impact probability from a cumulative flux CSV (`debris.flux_csv` = `wp5/data/debris_flux.csv`, columns `diameter_m, flux_per_m2_per_yr`; log-log interpolation, Poisson). That file is **not in the repo yet** (it is to come from ORDEM 3.2 / MASTER). `load_flux` returns `None` when the file is missing or empty, so the impact-probability step is skipped without an error.
- **5.8** (dynamic loading) is qualitative and has no code.

`wp5_design.json → baseline` (material + pressurised) selects **the** design used by every single-design output: mass breakdown, bracket table, WP4 consistency, bounds, sensitivity and debris. `wp5_report.py` turns the result dict into `report_wp5.md` and the console summary.

### Coordinate frames
WP5: z is the shell and launch axis, x and y are lateral, and for brackets y is radial (pull-off). WP4: x is the hinge, y is the wall normal, z is in the wall plane.

## Conventions

- Every input goes in the JSON files (SI units); never hard-code values in Python. Shared data (materials, fasteners, safety factors) is edited **only** in `wp4/design_space.json`; WP5-only materials go in `wp5_design.json → extra_materials`.
- In the JSON a range is a list, a scalar, or `{min, max, step}` (`expand()`). Values marked PLACEHOLDER still need the group's WP1–3 numbers.
- Loads passed between functions are **limit** loads. Safety factors are applied only inside the checks (`ctx.SF`, `ctx.SF_buckling`, `ctx.SF_pressure`).
- Margins of safety: `MS = allowable / applied − 1`, and a design passes when MS ≥ 0.
- Each modelling assumption should be documented (the brief requires assumption IDs plus validity, conservatism and sensitivity). The JSON `_note` fields hold many of the current justifications.
