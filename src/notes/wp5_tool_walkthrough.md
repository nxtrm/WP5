# How `wp5_tool.py` works

This walkthrough follows one normal run from command-line input to generated files. The
main calculation code is in `wp5_tool.py`; configuration loading and the WP4 connection
are in `wp5_config.py`. There is no report or figure generation: results go to the console and to
`summary.json` / CSV files.

## Run it

From the repository root, refresh the WP4 data snapshot when WP4 inputs or code have changed,
then run WP5:

```powershell
python wp4/export_wp5.py
python src/wp5_tool.py
```

WP5 reads `wp4-5_interface.json` and does not import WP4. The exporter evaluates the selected
fitting using WP4's own code without running its full design-space sweep.

The WP5 command accepts an optional design JSON path and `--out DIR` to override the output
directory. Without a config path, it uses `src/wp5_design.json`.

## One run, step by step

1. **Parse the command line.** `main()` in `wp5_tool.py` selects the config file and
   command-line options. The output folder defaults to the `analysis_options.output_dir`
   value in the config, relative to that config file.

2. **Load and resolve the inputs.** `load_config()` in `wp5_config.py` reads the design JSON
   and WP4 snapshot, removing keys beginning with `_` (explanatory notes). The snapshot
   contains WP4's materials, fasteners, shared safety factors, launch accelerations,
   solar-array/RTG mass, fitting mass and evaluation, trade-off data, and interface load.
   WP5-specific choices and layout live in `wp5_design.json`.

3. **Handle missing WP4 data and validate.** The snapshot is required and must use the
   supported schema. Missing required WP4 inputs stop loading; WP5 uses the exported
   values directly rather than comparing them with duplicate values in its design file.
   The loader checks WP5 material names, fastener sizes, baseline selection, and that
   each WP5 trade-off criterion has an exported weight before calculations begin.

4. **Build the calculation context.** `Context` holds the resolved materials, fastener
   catalogue, load factors, launch accelerations, and WP4 data. It also provides helper
   values such as total fixed spacecraft mass (mass not designed by WP5, including
   contingency) and total solar-array/RTG mass including its WP4 fittings.

4b. **Geometry sweep at constant volume.** `required_volume()` gives the volume the shell
   must hold (`volume` block; with `source = fixed` it is the tank volume `V_m3` times
   `1 + margin_fraction`). `validate()` warns when the design shell is smaller than that
   volume. `sweep_geometry()` tries every launch adapter radius
   (`adapter_radii()` = `launcher.adapter_diameters_m` / 2, Ariane 6 User's Manual 5.1 and
   Table 5.4.1a); `length_for_volume()` sets L so that pi R^2 L (+ cap volume) equals
   that volume. Every (R, L) runs `converge()` for every `shell.materials` entry (the trade-off candidates) and each listed pressure case.
   Candidates that do not converge, have a negative margin, or break a bound or constraint
   are marked infeasible; the lightest feasible one per case is the best. With
   `use_best_geometry` the best baseline geometry becomes the design for everything below.

5. **Calculate shared masses and tank attachments.** `main()` computes sandwich-panel
   mass per area and panel masses. `tank_attachments()` estimates the load per
   attachment for each configured attachment count, scales the WP4 fitting mass using
   the configured load ratio, adds fixed per-attachment mass, and chooses the option
   with the smallest total mass.

6. **Size every material and pressure case.** For every material in
   `shell.materials`, `main()` calls `converge()` twice: once pressurised and once
   unpressurised. `size_shell()` searches thickness values starting at the larger of the
   minimum gauge and (when pressurised) the pressure-strength thickness. Each candidate
   must pass both Euler column buckling and shell buckling checks. The code records which
   constraint drives the selected thickness: pressure, buckling, or minimum gauge.

7. **Iterate until structure mass stabilizes.** `converge()` starts with an estimated
   structural mass. It adds that estimate to fixed mass to calculate launch loads, sizes
   the shell, calculates shell and (if pressurised) end-cap masses, and calls
   `shell_loads()` to calculate panel and attachment loads. Those loads determine
   bracket, bolt, and possible local wall-doubler masses. The new structure mass includes
   the shell, caps, panels, brackets/bolts, and tank attachments. The loop stops when
   relative mass change is below `convergence.rel_tolerance`, or when
   `convergence.max_iterations` is reached; the result records whether it converged.

8. **Size brackets and propagate loads.** `shell_loads()` distributes acceleration loads
   across panel attachments and accounts for the higher peak radial load specified by
   `radial_peak_factor`. `size_L_bracket()` searches configured bracket widths,
   thicknesses, bolt counts, and fastener sizes. Candidates must pass bracket bending,
   bearing and pull-through checks, wall checks, and bolt tension/shear checks. If needed,
   it searches for local wall reinforcement; it returns the lightest passing option.
   Panel, tank, and array loads are also combined into shell axial forces and bending
   moment for shell sizing.

9. **Select the baseline and run design checks.** `baseline.material` and
   `baseline.pressurised` select the already-calculated case used for the detailed mass
   breakdown, bracket tables, WP4 wall-consistency check, and bounds check. `validate()` checks layout and launcher/fairing constraints. These checks
   report warnings; they do not silently change the design.

10. **Run the comparison analyses.**
    - `tradeoff()` scores materials using structural mass and the qualitative scores and
      weights in the JSON.
    - `sensitivity()` reruns the baseline with each listed parameter changed up and down
      by `sensitivity.delta_fraction`.

11. **Write the outputs.** `main()` writes `summary.json`, `materials.csv` and
    `geometry_sweep.csv` to the output directory, then `print_summary()` prints the
    console summary (warnings, material table, best geometries, trade-off, sensitivity).

## Where to change things

- Change geometry, loads, materials to compare, panel layout, assumptions, and analysis
  options in `wp5_design.json`.
- Shared WP4-owned data should be changed in the WP4 files, then refreshed with
  `python wp4/export_wp5.py`.
- Change calculation logic in `wp5_tool.py`; change input linking and validation in
  `wp5_config.py`; change the console summary in `print_summary()`.
- Run the suite with `python -m pytest src/tests`. The tests use fixture WP4 JSON data,
  so they do not depend on generated real WP4 results.
