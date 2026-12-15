"""
WP5 configuration: reads wp5_design.json and links it to the WP4 files.

All file I/O happens in load_config(). It returns a fully RESOLVED config dict
(WP4 values copied in), so Context(cfg) never touches files. That makes
sensitivity runs simple: deep-copy the resolved cfg, change one value, build a
new Context.

What is taken from WP4 (single source of truth, final WP4 = github.com/nxtrm/WP4):
  - materials, fasteners (catalogue, head type, engagement), safety factors
  - analysis_options.pull_through_shear_diameter / pull_through_criterion
  - launch accelerations (LC cases with accel_g)
  - solar array mass and number of fittings per array
  - WP4 interface load resultant (via wp4/config.py build_fitting_loads)
  - the SELECTED WP4 fitting (report Table 6.2), evaluated with WP4's own
    wp4_tool.evaluate(): mass per fitting, margins of safety, feasibility
  - trade-off scores (cost, manufacturability, galvanic corrosion)
  - wall material + nominal thickness (= the shell WP5 designs; consistency check)

WP4 runtime objects (the imported modules and WP4's config) are kept in _WP4
(module level), not in cfg, because cfg is deep-copied for the sensitivity runs.
"""

from __future__ import annotations

import copy
import importlib.util
import json
import math
import os
import sys
from typing import Any, Optional, Union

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

# Runtime handles to the WP4 code (filled by link_wp4, used by wp4_recheck_wall).
_WP4: dict[str, Any] = {}


def _import_module(name: str, path: str):
    """Import a .py file under a chosen module name (no clash with WP5 modules)."""
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _import_wp4_config(path: str):
    """Import the colleagues' wp4/config.py under the name 'wp4_config'.
    The final config.py loads its Bruhn curves from graphs/ next to itself on import."""
    return _import_module("wp4_config", path)


def _import_wp4_tool(path: str):
    """Import wp4/wp4_tool.py. It does 'from config import *', so the wp4 folder must be
    on sys.path while it loads; it is removed again afterwards."""
    folder = os.path.dirname(path)
    other_config = sys.modules.pop("config", None)     # make sure WP4's own config.py is used
    sys.path.insert(0, folder)
    try:
        return _import_module("wp4_tool", path)
    finally:
        if sys.path and sys.path[0] == folder:
            sys.path.pop(0)
        sys.modules.pop("config", None)
        if other_config is not None:
            sys.modules["config"] = other_config


def _resultant(loads: np.ndarray, labels: list[str]) -> tuple[float, str]:
    """Largest |F| over WP4's per-fitting load vectors. Works for the old 4-column and the
    final 6-column (Fx, Fy, Fz, Mx, My, Mz) format: only the 3 force columns are used."""
    R = np.linalg.norm(np.asarray(loads, float)[:, :3], axis=1)
    i = int(np.argmax(R))
    return float(R[i]), labels[i]


def _F1_max(F1_info: list) -> float:
    """Largest couple force. Final WP4: (name, F1, F2) triples; older: (name, F1) pairs."""
    vals = [abs(float(v)) for item in (F1_info or []) for v in list(item)[1:]]
    return max(vals) if vals else 0.0


def link_wp4(cfg: Config, base: str, warnings: list[str], allow_fallback: bool = False) -> None:
    """Copy everything WP5 needs from the WP4 files into cfg['wp4_resolved'].

    design_space.json is always required. If wp4/config.py, wp4/wp4_tool.py or (when
    no selected_design is given) wp4/results/summary.json cannot be used, the tool
    STOPS unless allow_fallback is True (then the placeholder values in wp4.fallback are
    used and every substitution is listed as a warning, so a report can never silently
    contain placeholder WP4 numbers).
    """
    _WP4.clear()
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
    t4 = wp4.get("tradeoff", {})
    res["tradeoff_weights"] = {c: s["weight"] for c, s in t4.get("criteria", {}).items()}
    res["qualitative_scores"] = copy.deepcopy(t4.get("qualitative_scores", {}))

    # solar array
    L4 = wp4["loads"]
    res["system_mass_kg"] = L4["system_mass_kg"]
    res["n_fittings_per_unit"] = L4.get("n_fittings", 1)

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
        res["resultant_N"], res["resultant_case"] = _resultant(loads, labels)
        res["n_load_vectors"] = int(len(loads))
        res["F1_max_N"] = _F1_max(F1_info)
    except Exception as e:                                       # noqa: BLE001  (any WP4 error)
        res["resultant_N"] = fb["resultant_N"]
        fallback(f"WP4 interface resultant ({fb['resultant_N']} N)",
                 f"could not use {mod_path}: {type(e).__name__}: {e}")

    # the selected WP4 fitting (step 4 of 5.4)
    sel = w.get("selected_design")
    if sel:
        _link_selected_design(w, sel, base, res, fallback, warnings)
    else:
        _link_summary(w, base, res, fallback)
    cfg["wp4_resolved"] = res


def _link_selected_design(w: Config, sel: Config, base: str, res: Result, fallback, warnings) -> None:
    """Evaluate the SELECTED WP4 design (report Table 6.2) with WP4's own evaluate().
    The WP4 summary.json holds whatever design space was swept last, which is not
    necessarily the selected design, so it is not used here."""
    tool_path = os.path.normpath(os.path.join(base, w["tool_module"]))
    cfg_path = os.path.normpath(os.path.join(base, w["config_path"]))
    design = {k: v for k, v in sel.items() if k not in ("source", "expected_mass_per_fitting_kg")}
    res["wp4_design"] = design
    res["wp4_design_source"] = sel.get("source", "wp5_design.json -> wp4.selected_design")
    try:
        tool = _import_wp4_tool(tool_path)
        with open(cfg_path) as f:
            cfg4 = strip_notes(json.load(f))
        ev = tool.evaluate(design, tool.Context(cfg4))
        if "mass" not in ev:
            raise ValueError("; ".join(ev.get("warnings", [])) or "WP4 evaluate() returned no mass")
        res["mass_per_fitting_kg"] = float(ev["mass"]["per_fitting"])
        res["wp4_mass_breakdown_kg"] = {k: float(v) for k, v in ev["mass"].items()}
        res["wp4_MS"] = {k: float(v) for k, v in ev["MS"].items()}
        res["wp4_min_MS"] = min(res["wp4_MS"].values())
        res["wp4_feasible"] = bool(ev["feasible"])
        res["wp4_warnings"] = list(ev.get("warnings", []))
        _WP4.update(tool=tool, cfg4=cfg4, design=design)
    except SystemExit as e:                                      # WP4 load_config/Context exits
        res["mass_per_fitting_kg"] = w["fallback"]["mass_per_fitting_kg"]
        fallback(f"WP4 fitting mass ({w['fallback']['mass_per_fitting_kg']} kg)", f"WP4 stopped: {e}")
        return
    except Exception as e:                                       # noqa: BLE001
        res["mass_per_fitting_kg"] = w["fallback"]["mass_per_fitting_kg"]
        fallback(f"WP4 fitting mass ({w['fallback']['mass_per_fitting_kg']} kg)",
                 f"could not evaluate the selected design with {tool_path}: {type(e).__name__}: {e}")
        return
    if not res["wp4_feasible"]:
        warnings.append(f"the selected WP4 design is NOT feasible in WP4's own check "
                        f"(min MS = {res['wp4_min_MS']:+.3f}) - check wp4.selected_design")
    exp = sel.get("expected_mass_per_fitting_kg")
    if exp and abs(res["mass_per_fitting_kg"] / exp - 1) > 0.005:
        warnings.append(f"WP4 evaluate() gives {res['mass_per_fitting_kg']*1e3:.1f} g per fitting, the WP4 "
                        f"report states {exp*1e3:.1f} g - WP4 code or inputs changed since the report")


def _link_summary(w: Config, base: str, res: Result, fallback) -> None:
    """Older route: lightest design of wp4.lug_material in wp4/results/summary.json."""
    sum_path = os.path.normpath(os.path.join(base, w["summary_path"]))
    lm = w["lug_material"]
    fb = w["fallback"]
    try:
        with open(sum_path) as f:
            summ = json.load(f)
        top = summ[lm]["top"][0]
        res["mass_per_fitting_kg"] = top["mass"]["per_fitting"]
        res["wp4_design"] = top["design"]
        res["wp4_design_source"] = f"{w['summary_path']} (lightest {lm} design of the last WP4 sweep)"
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


def wp4_recheck_wall(shell_material: str, t_shell: float, mats: dict[str, Material]) -> Optional[Result]:
    """Re-run WP4's evaluate() for the selected fitting with the WP4 wall replaced by the
    WP5 shell (material + nominal thickness). The fitting's local wall thickness t3 stays as
    WP4 chose it; only the wall material and the local-reinforcement mass change.
    Returns None when the WP4 code is not linked (summary route or fallback)."""
    if "tool" not in _WP4:
        return None
    tool, cfg4 = _WP4["tool"], copy.deepcopy(_WP4["cfg4"])
    if shell_material not in cfg4["materials"]:
        cfg4["materials"][shell_material] = copy.deepcopy(mats[shell_material])
    cfg4["wall"]["material"] = shell_material
    cfg4["wall"]["nominal_thickness_m"] = t_shell
    try:
        ev = tool.evaluate(dict(_WP4["design"]), tool.Context(cfg4))
        return dict(material=shell_material, t_shell_m=t_shell,
                    MS={k: float(v) for k, v in ev["MS"].items()}, feasible=bool(ev["feasible"]),
                    mass_per_fitting_kg=float(ev["mass"]["per_fitting"]),
                    wall_local_kg=float(ev["mass"]["wall_local"]), error=None)
    except (SystemExit, Exception) as e:                         # noqa: BLE001
        return dict(material=shell_material, t_shell_m=t_shell, MS={}, feasible=False,
                    mass_per_fitting_kg=None, wall_local_kg=None,
                    error=f"{type(e).__name__}: {e} (e.g. a composite has no Fty for WP4's pull-through check)")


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
    # 5.1/5.3: shell radius = a launch adapter radius; 5.6: R, L and t1 inside the bounds
    bnd, sh = cfg["bounds"], cfg["shell"]
    ad = cfg["launcher"].get("adapter_diameters_m")
    if not isinstance(ad, list) or not ad or not all(isinstance(d, (int, float)) and d > 0 for d in ad):
        problems.append("launcher.adapter_diameters_m must be a non-empty list of diameters > 0 [m]")
    else:
        radii = [d / 2 for d in ad]
        if not any(math.isclose(sh["R_m"], Ra, abs_tol=1e-6) for Ra in radii):
            problems.append(f"shell.R_m = {sh['R_m']} m must equal a launch adapter radius "
                            f"(launcher.adapter_diameters_m / 2 = {radii} m)")
        for Ra in radii:
            if not bnd["R_m"][0] <= Ra <= bnd["R_m"][1]:
                warnings.append(f"adapter radius {Ra} m is outside bounds.R_m {bnd['R_m']}: "
                                f"the geometry sweep marks it infeasible")
    for key in ("R_m", "L_m"):
        if not bnd[key][0] <= sh[key] <= bnd[key][1]:
            problems.append(f"shell.{key} = {sh[key]} m is outside bounds.{key} {bnd[key]}")
    if sh["t_min_gauge_m"] > bnd["t1_m"][1]:
        problems.append(f"shell.t_min_gauge_m = {sh['t_min_gauge_m']} m is above bounds.t1_m {bnd['t1_m']}")
    gs, vol = cfg["geometry_sweep"], cfg["volume"]
    for m in gs.get("materials") or []:
        if m not in mats:
            problems.append(f"geometry_sweep material '{m}' is not defined")
    if vol["source"] not in ("propellant", "fixed", "current_shell"):
        problems.append(f"volume.source must be 'propellant', 'fixed' or 'current_shell' (got '{vol['source']}')")
    if vol["source"] == "fixed" and not vol.get("V_m3"):
        problems.append("volume.source = 'fixed' needs volume.V_m3")
    mf = vol.get("margin_fraction", 0.0)
    if not isinstance(mf, (int, float)) or mf < 0:
        problems.append(f"volume.margin_fraction must be a number >= 0 (got {mf!r})")
    if gs.get("objective", "m_struct_kg") not in ("m_struct_kg", "m_total_kg"):
        problems.append("geometry_sweep.objective must be 'm_struct_kg' or 'm_total_kg'")
    fm = mats.get(la["fastener_material"], {})
    if fm and not (fm.get("Fty") or fm.get("Ftu")):
        problems.append(f"fastener material '{la['fastener_material']}' needs Fty (bolt tension / shear check)")
    wsum = sum(c["weight"] for c in cfg["tradeoff"]["criteria"].values())
    if abs(wsum - 1) > 1e-6:
        problems.append(f"tradeoff weights sum to {wsum:.3f}, must be 1")
    # same trade-off weights as WP4 (warning only: WP5 may argue for different ones)
    w4 = cfg["wp4_resolved"].get("tradeoff_weights", {})
    w5 = {c: s["weight"] for c, s in cfg["tradeoff"]["criteria"].items()}
    if w4 and w4 != w5:
        warnings.append(f"WP5 trade-off weights {w5} differ from WP4 {w4} - justify or align them")
    # qualitative scores: WP4's table first, WP5 material_scores add / override
    scores = copy.deepcopy(cfg["wp4_resolved"].get("qualitative_scores", {}))
    for name, sc in cfg.get("material_scores", {}).items():
        scores.setdefault(name, {}).update(sc)
    cfg["tradeoff_scores"] = scores
    # KQ x KLD must reproduce WP4's local_design_factor
    sf = cfg["safety_factors"]
    if abs(sf["KQ"] * sf["KLD"] - sf["local_design_factor"]) > 1e-9:
        warnings.append(f"KQ x KLD = {sf['KQ']*sf['KLD']:.3f} but WP4 local_design_factor = "
                        f"{sf['local_design_factor']} - check safety_factors")
    lug = cfg["wp4"]["lug_material"]
    if lug not in mats:
        problems.append(f"wp4.lug_material '{lug}' is not in the WP4 materials")
    for m in cfg["shell"]["materials"]:
        if m in mats and mats[m].get("alpha") is None:
            problems.append(f"shell material '{m}' needs alpha (CTE mismatch criterion)")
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
    DLL: float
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
        # WP4 report Table 3.1 / eq. 3.2:  DLL = KQ KM KP LL (1.725),  DYL = FOSY KLD DLL (2.588).
        # WP4's JSON folds KQ into local_design_factor (1.5 = KQ 1.25 x KLD 1.2), so WP5 takes
        # KQ and KLD separately from wp5_design.json and checks that their product matches.
        self.DLL = sf["KQ"] * sf["model_factor"] * sf["project_factor"]
        # joints (L-brackets, bolts, local wall): same factor as WP4 -> 2.588
        self.SF = sf["model_factor"] * sf["project_factor"] * sf["local_design_factor"] * sf["FOSY"]
        # global shell buckling: KLD is a LOCAL (joint) factor, so by default it is not applied
        kld = sf["KLD"] if sf.get("apply_KLD_to_shell", False) else 1.0
        self.SF_buckling = self.DLL * kld * sf["FOS_buckling"]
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
