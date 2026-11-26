# AE2111-I Spacecraft Design - WP4 & WP5

| Folder | Content | Owner |
|---|---|---|
| `wp4/` | Solar array / RTG lug attachment (`wp4_tool.py`, `design_space.json`) | WP4 team |
| `wp5/` | Main structural shell (`wp5_tool.py`, `wp5_design.json`) | WP5 |

WP5 reads materials, fasteners, safety factors, launch loads, the solar array mass and the
WP4 fitting mass **directly from the WP4 files**, so those values only exist in one place.

## Setup (Windows)
```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

## Run (order matters)
```
cd wp4
python wp4_tool.py          # -> wp4/results/summary.json
cd ..
python wp5/wp5_tool.py      # -> wp5/results/report_wp5.md, summary.json, figures
```
`wp5_tool.py` can be run from any folder; all paths are relative to `wp5/wp5_design.json`.
Without `wp4/results/summary.json` WP5 still runs, using `wp4.fallback` values (a warning is printed).

## Folder layout
```
wp4/
  design_space.json   config.py   report.py   wp4_tool.py
  graphs/D12.csv  graphs/D14.csv  graphs/D15.csv
wp5/
  wp5_design.json     wp5_config.py   wp5_report.py   wp5_tool.py
  data/debris_flux.csv               (paste ORDEM 3.2 / MASTER flux here)
  NOTES_FOR_WP4_TEAM.md              (issues found while linking)
```

## Rules
- Inputs go in the JSON files, never hard-coded in the Python.
- Shared data (materials, fasteners, safety factors) is edited in `wp4/design_space.json` only.
- `results/` folders are not committed; rerun the tools to recreate them.
- The full source code goes in the report appendix as text (does not count toward the page limit).
