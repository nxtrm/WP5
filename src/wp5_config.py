"""
WP5 configuration: reads wp5_design.json and the WP4-generated JSON snapshot.

All file I/O happens in load_config(). It returns a fully RESOLVED config dict
(WP4 values copied in), so Context(cfg) never touches files. That makes
sensitivity runs simple: deep-copy the resolved cfg, change one value, build a
new Context.

WP4's exporter places the shared values and selected-fitting evaluation in one JSON file.
WP5 reads that file without importing or executing WP4 code.
"""

from __future__ import annotations

import copy
import json
import math
import os
import sys
from typing import Any, Optional, Union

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
# WP4 JSON snapshot
# ======================================================================================

def link_wp4(cfg: Config, base: str, warnings: list[str]) -> None:
    """Load WP4 values from the authoritative JSON snapshot."""
    w = cfg["wp4"]
    path = os.path.normpath(os.path.join(base, w["interface_path"]))
    if not os.path.exists(path):
        sys.exit(f"WP5 needs the WP4 interface JSON at {path}.\n"
                 "Generate it with `python wp4/export_wp5.py` before running WP5.")
    with open(path, encoding="utf-8") as f:
        interface = strip_notes(json.load(f))
    if not isinstance(interface, dict):
        sys.exit(f"Invalid WP4 interface JSON at {path}; the top-level value must be an object.")

    required = (
        "materials", "fasteners", "safety_factors.model_factor", "safety_factors.project_factor",
        "safety_factors.local_design_factor", "safety_factors.FOSY", "safety_factors.KQ",
        "safety_factors.KLD", "wall.material", "wall.nominal_thickness_m",
        "loads.system_mass_kg", "loads.n_fittings", "tradeoff.criteria",
        "analysis_options.pull_through_shear_diameter", "analysis_options.pull_through_criterion",
        "launch.launch_axis_index", "launch.n_axial_g", "launch.n_lateral_g",
        "interface_load.resultant_N", "interface_load.resultant_case",
        "interface_load.n_load_vectors", "interface_load.F1_max_N", "selected_design.lug_material",
        "evaluation.mass_per_fitting_kg", "evaluation.mass_breakdown_kg", "evaluation.MS",
        "evaluation.min_MS", "evaluation.feasible",
    )

    def has_path(root: Any, path: str) -> bool:
        value = root
        for key in path.split("."):
            if not isinstance(value, dict) or key not in value:
                return False
            value = value[key]
        return True

    missing = [field for field in required if not has_path(interface, field)]
    if missing:
        sys.exit(f"Invalid WP4 interface JSON at {path}; missing: {', '.join(missing)}.")

    cfg["materials"] = copy.deepcopy(interface["materials"])
    cfg["fasteners"] = copy.deepcopy(interface["fasteners"])
    for key in ("model_factor", "project_factor", "local_design_factor", "FOSY", "KQ", "KLD"):
        cfg["safety_factors"][key] = interface["safety_factors"][key]
    cfg["launcher"]["n_axial_g"] = interface["launch"]["n_axial_g"]
    cfg["launcher"]["n_lateral_g"] = interface["launch"]["n_lateral_g"]
    wp4_options = interface["analysis_options"]
    cfg["analysis_options"]["pull_through_shear_diameter"] = wp4_options["pull_through_shear_diameter"]
    cfg["analysis_options"]["pull_through_criterion"] = wp4_options["pull_through_criterion"]

    load = interface["loads"]
    eval_data = interface["evaluation"]
    selected = interface["selected_design"]
    interface_load = interface["interface_load"]
    res: Result = {
        "source": w["interface_path"],
        "launch_axis_index": interface["launch"]["launch_axis_index"],
        "wall_material": interface["wall"]["material"],
        "wall_nominal_thickness_m": interface["wall"]["nominal_thickness_m"],
        "tradeoff_weights": {c: s["weight"] for c, s in interface["tradeoff"]["criteria"].items()},
        "qualitative_scores": copy.deepcopy(interface["tradeoff"].get("qualitative_scores", {})),
        "system_mass_kg": load["system_mass_kg"],
        "n_fittings_per_unit": load["n_fittings"],
        "resultant_N": interface_load["resultant_N"],
        "resultant_case": interface_load["resultant_case"],
        "n_load_vectors": interface_load["n_load_vectors"],
        "F1_max_N": interface_load["F1_max_N"],
        "wp4_design": selected,
        "wp4_design_source": interface.get("selected_design_source", "WP4 interface JSON"),
        "mass_per_fitting_kg": eval_data["mass_per_fitting_kg"],
        "wp4_mass_breakdown_kg": eval_data["mass_breakdown_kg"],
        "wp4_MS": eval_data["MS"],
        "wp4_min_MS": eval_data["min_MS"],
        "wp4_feasible": eval_data["feasible"],
        "wp4_warnings": eval_data.get("warnings", []),
    }

    res["n_axial_g"] = cfg["launcher"]["n_axial_g"]
    res["n_lateral_g"] = cfg["launcher"]["n_lateral_g"]
    if not res["wp4_feasible"]:
        warnings.append(f"the selected WP4 design is NOT feasible in WP4's own check "
                        f"(min MS = {res['wp4_min_MS']:+.3f}) - see the WP4 interface source design")

    cfg["wp4_resolved"] = res


# ======================================================================================
# Load + validate
# ======================================================================================

def tank_input_problems(cfg: Config) -> list[str]:
    """Checks on the 'propellant_tanks' inputs used when volume.source = 'tanks'."""
    pt, out = cfg["propellant_tanks"], []
    for name, f in pt.get("fluids", {}).items():
        for k in ("V_total_m3", "m_contents_kg", "density", "MEOP_Pa"):
            if not isinstance(f.get(k), (int, float)) or f[k] <= 0:
                out.append(f"propellant_tanks.fluids.{name}.{k} must be a number > 0")
        if not 0 <= f.get("p_launch_min_Pa", -1) <= f.get("MEOP_Pa", 0):
            out.append(f"propellant_tanks.fluids.{name}.p_launch_min_Pa must be between 0 and MEOP_Pa")
        if not f.get("n_tanks") or any(n not in (1, 2, 3) for n in f["n_tanks"]):
            out.append(f"propellant_tanks.fluids.{name}.n_tanks must be a list with 1, 2 and / or 3")
        if not f.get("shapes") or any(s not in ("sphere", "cylinder") for s in f["shapes"]):
            out.append(f"propellant_tanks.fluids.{name}.shapes must be a list with 'sphere' and / or 'cylinder'")
    if not pt.get("fluids"):
        out.append("propellant_tanks.fluids is empty")
    if not pt.get("extra_mass_per_tank_kg", -1) >= 0:
        out.append("propellant_tanks.extra_mass_per_tank_kg must be a number >= 0")
    if any(not 0 < q < 1 for q in expand(pt["r_ratio"])):
        out.append("propellant_tanks.r_ratio values must lie between 0 and 1 (1 = sphere, always added by 'shapes')")
    return out


def load_config(path: str) -> Config:
    base = os.path.dirname(os.path.abspath(path))
    with open(path) as f:
        cfg: Config = strip_notes(json.load(f))
    warnings: list[str] = []
    link_wp4(cfg, base, warnings)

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
    # 5.1: transverse panels = rectangles around the shell
    for p in cfg["transverse_panels"]["list"]:
        size = [p.get("width_m"), p.get("depth_m")]
        if not all(isinstance(x, (int, float)) and x > 0 for x in size):
            problems.append(f"transverse panel '{p['name']}' needs width_m and depth_m > 0")
        elif math.hypot(*size) > cfg["launcher"]["fairing_diameter_m"]:
            warnings.append(f"panel '{p['name']}': diagonal {math.hypot(*size):.2f} m is larger than the fairing diameter")
    z = [p["z_m"] for p in cfg["transverse_panels"]["list"]]
    if len(set(z)) != len(z):
        problems.append("transverse_panels: every deck needs its own z_m")
    # 5.1/5.4: closing panels follow from the decks and the closed sides
    cp = cfg["closing_panels"]
    if "list" in cp:
        problems.append("closing_panels.list is no longer used: give closing_panels.closed_sides")
    sides = cp.get("closed_sides")
    if not isinstance(sides, list) or len(set(sides)) != len(sides) or not set(sides) <= {"+x", "-x", "+y", "-y"}:
        problems.append("closing_panels.closed_sides must be a list with '+x', '-x', '+y' and / or '-y', each at most once")
    gs, vol = cfg["geometry_sweep"], cfg["volume"]
    if "materials" in gs:
        problems.append("geometry_sweep.materials is no longer used: the sweep runs every shell.materials entry")
    if vol["source"] not in ("tanks", "propellant", "fixed", "current_shell"):
        problems.append(f"volume.source must be 'tanks', 'propellant', 'fixed' or 'current_shell' (got '{vol['source']}')")
    if vol["source"] == "tanks":
        problems += tank_input_problems(cfg)
    if vol["source"] == "fixed" and not vol.get("V_m3"):
        problems.append("volume.source = 'fixed' needs volume.V_m3")
    mf = vol.get("margin_fraction", 0.0)
    if not isinstance(mf, (int, float)) or mf < 0:
        problems.append(f"volume.margin_fraction must be a number >= 0 (got {mf!r})")
    if gs.get("objective", "m_struct_kg") not in ("m_struct_kg", "m_struct_tanks_kg", "m_total_kg"):
        problems.append("geometry_sweep.objective must be 'm_struct_kg', 'm_struct_tanks_kg' or 'm_total_kg'")
    if vol["source"] == "tanks" and gs.get("objective", "m_struct_kg") == "m_struct_kg":
        problems.append("volume.source = 'tanks' needs geometry_sweep.objective 'm_struct_tanks_kg' or 'm_total_kg': "
                        "'m_struct_kg' leaves out the tank mass, so heavy tanks would win")
    fm = mats.get(la["fastener_material"], {})
    if fm and not (fm.get("Fty") or fm.get("Ftu")):
        problems.append(f"fastener material '{la['fastener_material']}' needs Fty (bolt tension / shear check)")
    # WP4's exported weights are authoritative; WP5 retains its own score keys and criteria kinds.
    wp4_criteria = cfg["wp4_resolved"]["tradeoff_weights"]
    for criterion, spec in cfg["tradeoff"]["criteria"].items():
        if criterion not in wp4_criteria:
            problems.append(f"WP4 interface JSON is missing trade-off weight '{criterion}'")
        else:
            spec["weight"] = wp4_criteria[criterion]
    # qualitative scores: WP4's table first, WP5 material_scores add / override
    scores = copy.deepcopy(cfg["wp4_resolved"].get("qualitative_scores", {}))
    for name, sc in cfg.get("material_scores", {}).items():
        scores.setdefault(name, {}).update(sc)
    cfg["tradeoff_scores"] = scores
    lug = cfg["wp4_resolved"]["wp4_design"]["lug_material"]
    if lug not in mats:
        problems.append(f"selected WP4 lug material '{lug}' is not in the WP4 materials")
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
        # WP4's JSON folds KQ into local_design_factor; the interface exports both separately.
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

    # propellant tanks: sized set (volume.source = 'tanks', see wp5_tanks.py) or the typed values
    def tank_set(self) -> Optional[Result]:
        """The selected tank set, or None when the tanks are not sized by WP5."""
        return self.cfg["propellant_tanks"].get("selected") if self.cfg["volume"]["source"] == "tanks" else None

    def tank_mass(self) -> float:
        """Empty mass of all propellant tanks."""
        t, ts = self.cfg["propellant_tanks"], self.tank_set()
        return ts["m_tanks_kg"] if ts else t["n_tanks"] * t["mass_each_kg"]

    def propellant_mass(self) -> float:
        """Loaded propellant + pressurant: contents of the sized tanks, or mass_budget.propellant_kg."""
        if self.cfg["volume"]["source"] == "tanks":
            return sum(f["m_contents_kg"] + f.get("m_ullage_gas_kg", 0.0)
                       for f in self.cfg["propellant_tanks"]["fluids"].values())
        return self.cfg["mass_budget"]["propellant_kg"]

    def tank_groups(self) -> list[tuple[str, int, float]]:
        """(name, number of tanks, loaded mass of one tank) per fluid; one lump if not sized."""
        ts = self.tank_set()
        if ts:
            gas = {f: v.get("m_ullage_gas_kg", 0.0) for f, v in self.cfg["propellant_tanks"]["fluids"].items()}
            return [(f, o["n"], o["m_loaded_kg"] + gas[f] / o["n"]) for f, o in ts["tanks"].items()]
        return [("all tanks", 1, self.tank_mass() + self.propellant_mass())]

    def tank_attachment_mass(self, m_loaded: float, n: int) -> float:
        """Brief 5.4 steps 2-4: mass of one of n attachments that carry a loaded tank.
        Step 3 uses F_att / F_WP4 (inverse of the brief): a bigger load must give a heavier part."""
        ta = self.cfg["tank_attachments"]
        F_att = m_loaded * g0 * math.hypot(self.n_axial, self.n_lateral) / n                  # step 2
        ratio = F_att / self.wp4["resultant_N"]                                               # step 3
        return (max(self.wp4["mass_per_fitting_kg"] * ratio, ta["min_mass_per_attachment_kg"])  # step 4
                + ta["fixed_mass_per_attachment_kg"])

    def fixed_mass(self) -> float:
        """Everything that is not main structure (incl. contingency); the tanks are included."""
        m = (sum(c["mass_kg"] for c in self.components()) + self.propellant_mass()
             + self.tank_mass() + self.solar_mass_total())
        return m * (1 + self.cfg["mass_budget"]["contingency_fraction"])
