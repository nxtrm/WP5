"""
WP5 configuration: reads wp5_design.json and links it to the WP4 files.

All file I/O happens in load_config(). It returns a fully RESOLVED config dict
(WP4 values copied in), so Context(cfg) never touches files. That makes
sensitivity runs simple: deep-copy the resolved cfg, change one value, build a
new Context.

What is taken from WP4 (single source of truth):
  - materials, fasteners (catalogue, head type, engagement), safety factors
  - analysis_options.pull_through_shear_diameter / pull_through_criterion
  - launch accelerations (LC cases with accel_g)
  - solar array / RTG mass and number of fittings
  - WP4 interface load resultant (via wp4/config.py build_fitting_loads)
  - mass of one WP4 fitting (wp4/results/summary.json)
  - wall material + nominal thickness (= the shell WP5 designs; consistency check)
"""

from __future__ import annotations

import copy
import importlib.util
import json
import math
import os
import sys
from typing import Any, Union

import numpy as np

Config = dict[str, Any]
Material = dict[str, Any]
Result = dict[str, Any]
Number = Union[float, int]

g0 = 9.80665


# ======================================================================================
# Helpers (same behaviour as in wp4_tool.py)
# ======================================================================================

def strip_notes(obj: Any) -> Any:
    """Recursively drop keys starting with '_' (comments in the JSON)."""
    if isinstance(obj, dict):
        return {k: strip_notes(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [strip_notes(v) for v in obj]
    return obj


def expand(spec: Union[Number, list[Any], dict[str, Number]]) -> list[Any]:
    """A range entry is a list, a scalar, or {min, max, step}. Returns a list."""
    if isinstance(spec, dict):
        lo, hi, st = spec["min"], spec["max"], spec["step"]
        n = int(math.floor((hi - lo) / st + 1e-9)) + 1
        return [round(lo + i * st, 10) for i in range(n)]
    if isinstance(spec, list):
        return spec
    return [spec]


def get_path(d: Config, path: str) -> Any:
    for k in path.split("."):
        d = d[k]
    return d


def set_path(d: Config, path: str, value: Any) -> None:
    keys = path.split(".")
    for k in keys[:-1]:
        d = d[k]
    d[keys[-1]] = value


# ======================================================================================
# WP4 link
# ======================================================================================

def _import_wp4_config(path: str):
    """Import the colleagues' wp4/config.py under the name 'wp4_config' (no name clash)."""
    spec = importlib.util.spec_from_file_location("wp4_config", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def link_wp4(cfg: Config, base: str, warnings: list[str], allow_fallback: bool = False) -> None:
    """Copy everything WP5 needs from the WP4 files into cfg['wp4_resolved'].

    design_space.json is always required. If wp4/config.py or wp4/results/summary.json
    cannot be used, the tool STOPS unless allow_fallback is True (then the placeholder
    values in wp4.fallback are used and every substitution is listed as a warning, so a
    report can never silently contain placeholder WP4 numbers).
    """
    w = cfg["wp4"]
    fb = w["fallback"]
    res: Result = dict(fallbacks_used=[])

    def fallback(what: str, why: str) -> None:
        msg = f"{what}: {why}"
        if not allow_fallback:
            sys.exit(f"WP4 link failed - {msg}\n"
                     "Fix the WP4 files / paths in wp5_design.json -> 'wp4', or run with "
                     "--allow-fallback to use the PLACEHOLDER values in wp4.fallback.")
        res["fallbacks_used"].append(what)
        warnings.append(f"PLACEHOLDER WP4 VALUE USED - {msg}")

    cfg_path = os.path.normpath(os.path.join(base, w["config_path"]))
    if not os.path.exists(cfg_path):
        sys.exit("WP5 needs the WP4 design_space.json for materials, fasteners and safety factors.\n"
                 f"Set wp4.config_path correctly (looked for {cfg_path}).")
    with open(cfg_path) as f:
        wp4 = strip_notes(json.load(f))
    res["source"] = w["config_path"]

    # shared data
    cfg["materials"] = copy.deepcopy(wp4["materials"])
    cfg["fasteners"] = copy.deepcopy(wp4["fasteners"])
    sf4 = wp4["safety_factors"]
    for k in ("model_factor", "project_factor", "local_design_factor", "FOSY"):
        cfg["safety_factors"][k] = sf4[k]
    ao = wp4.get("analysis_options", {})
    cfg["analysis_options"]["pull_through_shear_diameter"] = ao.get("pull_through_shear_diameter", "Dfo")
    cfg["analysis_options"]["pull_through_criterion"] = ao.get("pull_through_criterion", "shear")
    res["wall_material"] = wp4["wall"]["material"]
    res["wall_nominal_thickness_m"] = wp4["wall"]["nominal_thickness_m"]

    # solar array / RTG
    L4 = wp4["loads"]
    res["system_mass_kg"] = L4["system_mass_kg"]
    res["n_fittings_per_unit"] = L4["n_fittings"]

    # launch accelerations from the accel_g load cases
    ax = w["launch_axis_index"]
    acc = [np.array(c["accel_g"], float) for c in L4["load_cases"]
           if c.get("enabled", True) and "accel_g" in c]
    if w["use_wp4_launch_loads"] and not acc:
        fallback(f"launch accelerations ({fb['n_axial_g']} g / {fb['n_lateral_g']} g)",
                 "no enabled WP4 load case has 'accel_g'")
    if acc:
        res["n_axial_g"] = float(max(abs(a[ax]) for a in acc))
        res["n_lateral_g"] = float(max(np.hypot(*[a[i] for i in range(3) if i != ax]) for a in acc))
    else:
        res["n_axial_g"], res["n_lateral_g"] = fb["n_axial_g"], fb["n_lateral_g"]
    if w["use_wp4_launch_loads"]:
        cfg["launcher"]["n_axial_g"] = res["n_axial_g"]
        cfg["launcher"]["n_lateral_g"] = res["n_lateral_g"]

    # WP4 interface resultant per fitting (step 1 of 5.4), using their own load builder
    mod_path = os.path.normpath(os.path.join(base, w["config_module"]))
    try:
        wp4cfg = _import_wp4_config(mod_path)
        _, loads, labels, _, F1_info = wp4cfg.build_fitting_loads(wp4)
        R = np.linalg.norm(loads[:, :3], axis=1)
        i = int(np.argmax(R))
        res["resultant_N"] = float(R[i])
        res["resultant_case"] = labels[i]
        res["F1_max_N"] = float(max(f for _, f in F1_info)) if F1_info else 0.0
    except Exception as e:                                       # noqa: BLE001  (any WP4 error)
        res["resultant_N"] = fb["resultant_N"]
        fallback(f"WP4 interface resultant ({fb['resultant_N']} N)",
                 f"could not use {mod_path}: {type(e).__name__}: {e}")

    # mass of one WP4 fitting (step 4 of 5.4)
    sum_path = os.path.normpath(os.path.join(base, w["summary_path"]))
    lm = w["lug_material"]
    try:
        with open(sum_path) as f:
            summ = json.load(f)
        top = summ[lm]["top"][0]
        res["mass_per_fitting_kg"] = top["mass"]["per_fitting"]
        res["wp4_design"] = top["design"]
        res["wp4_min_MS"] = min(v for v in top["MS"].values() if v is not None)
    except FileNotFoundError:
        res["mass_per_fitting_kg"] = fb["mass_per_fitting_kg"]
        fallback(f"WP4 fitting mass ({fb['mass_per_fitting_kg']} kg)",
                 f"{sum_path} not found - run wp4_tool.py first")
    except (KeyError, IndexError, TypeError, ValueError) as e:
        res["mass_per_fitting_kg"] = fb["mass_per_fitting_kg"]
        fallback(f"WP4 fitting mass ({fb['mass_per_fitting_kg']} kg)",
                 f"no usable design for lug material '{lm}' in {sum_path} ({type(e).__name__}: {e}); "
                 f"check wp4.lug_material")
    cfg["wp4_resolved"] = res


# ======================================================================================
# Load + validate
# ======================================================================================

def load_config(path: str, allow_fallback: bool = False) -> Config:
    base = os.path.dirname(os.path.abspath(path))
    with open(path) as f:
        cfg: Config = strip_notes(json.load(f))
    warnings: list[str] = []
    link_wp4(cfg, base, warnings, allow_fallback)

    # extra WP5 materials (WP4 wins on a name clash)
    for name, m in cfg.get("extra_materials", {}).items():
        if name in cfg["materials"]:
            warnings.append(f"material '{name}' exists in WP4 and in extra_materials -> WP4 values used")
        else:
            cfg["materials"][name] = m
    # Poisson's ratio
    nu = cfg["poisson_ratio"]
    for name, m in cfg["materials"].items():
        if m.get("nu") is None:
            m["nu"] = nu.get(name, nu["default"])

    problems = []
    mats = cfg["materials"]
    for m in cfg["shell"]["materials"]:
        if m not in mats:
            problems.append(f"shell material '{m}' is not in WP4 materials or extra_materials")
        elif (mats[m].get("Fty") or mats[m].get("Ftu")) is None:
            problems.append(f"shell material '{m}' needs Fty (or Ftu for composites)")
    la = cfg["l_attachments"]
    for m in (la["material"], la["fastener_material"]):
        if m not in mats:
            problems.append(f"l_attachments material '{m}' is not defined")
    if la["material"] == la["fastener_material"]:
        problems.append("L-bracket and fastener material must differ (same rule as WP4 4.10)")
    for s in la["fastener_sizes"]:
        if s not in cfg["fasteners"]["catalogue"]:
            problems.append(f"fastener size '{s}' not in the WP4 catalogue")
    if cfg["baseline"]["material"] not in cfg["shell"]["materials"]:
        problems.append(f"baseline.material '{cfg['baseline']['material']}' must be one of shell.materials")
    fm = mats.get(la["fastener_material"], {})
    if fm and not (fm.get("Fty") or fm.get("Ftu")):
        problems.append(f"fastener material '{la['fastener_material']}' needs Fty (bolt tension / shear check)")
    wsum = sum(c["weight"] for c in cfg["tradeoff"]["criteria"].values())
    if abs(wsum - 1) > 1e-6:
        problems.append(f"tradeoff weights sum to {wsum:.3f}, must be 1")
    if problems:
        sys.exit("Input errors:\n  " + "\n  ".join(problems))
    cfg["load_warnings"] = warnings
    cfg["base_dir"] = base
    return cfg


# ======================================================================================
# Context: everything that is fixed for one run (built from a resolved cfg, no I/O)
# ======================================================================================

class Context:
    cfg: Config
    mats: dict[str, Material]
    cat: dict[str, dict[str, float]]
    SF: float
    SF_buckling: float
    SF_pressure: float
    n_axial: float
    n_lateral: float
    wp4: Result

    def __init__(self, cfg: Config) -> None:
        self.cfg = cfg
        self.mats = cfg["materials"]
        self.cat = cfg["fasteners"]["catalogue"]
        sf = cfg["safety_factors"]
        chain = sf["model_factor"] * sf["project_factor"] * sf["local_design_factor"]
        self.SF = chain * sf["FOSY"]                    # identical to WP4 Context.SF
        self.SF_buckling = chain * sf["FOS_buckling"]
        self.SF_pressure = sf["pressure_factor"]
        self.n_axial = cfg["launcher"]["n_axial_g"]
        self.n_lateral = cfg["launcher"]["n_lateral_g"]
        self.wp4 = cfg["wp4_resolved"]
        self.opts = cfg["analysis_options"]

    # convenience -----------------------------------------------------------------
    def strength(self, m: Material) -> float:
        """Yield strength; composites have no Fty -> Ftu."""
        return m["Fty"] if m.get("Fty") else m["Ftu"]

    def tau_allow(self, m: Material) -> float:
        return m["F_sy"] if m.get("F_sy") else self.strength(m) / math.sqrt(3)

    def F_bry(self, m: Material) -> float:
        return m["F_bry"] if m.get("F_bry") else 1.5 * self.strength(m)

    def panels(self) -> list[Result]:
        return self.cfg["transverse_panels"]["list"]

    def components(self) -> list[Result]:
        return self.cfg["components"]["list"]

    def solar_mass_total(self) -> float:
        """Solar arrays/RTG + their WP4 fittings."""
        n = self.cfg["solar_arrays"]["n_units"]
        return n * (self.wp4["system_mass_kg"]
                    + self.wp4["n_fittings_per_unit"] * self.wp4["mass_per_fitting_kg"])

    def fixed_mass(self) -> float:
        """Everything not designed in WP5 (incl. contingency)."""
        t = self.cfg["propellant_tanks"]
        m = (sum(c["mass_kg"] for c in self.components()) + self.cfg["mass_budget"]["propellant_kg"]
             + t["n_tanks"] * t["mass_each_kg"] + self.solar_mass_total())
        return m * (1 + self.cfg["mass_budget"]["contingency_fraction"])
