from __future__ import annotations
from typing import Any, Union
import numpy as np
from numpy.typing import NDArray
import sys
import itertools
import math
import json
import os

# ======================================================================================
# Bruhn lug curves
# ======================================================================================

def load_curves(curves: dict[str, list[tuple[float, float]]], path: str) -> None:
    with open(path, "r", encoding="utf-8") as f:
        first_row = f.readline().strip().split(";")

    labels = [first_row[i] for i in range(0, len(first_row), 2) if first_row[i] != ""]
    data = np.genfromtxt(path, delimiter=";", skip_header=2)
    for idx, label in enumerate(labels):
        x = data[:, 2 * idx]
        y = data[:, 2 * idx + 1]

        # Remove NaN values so each curve ends at its last valid point
        valid = ~np.isnan(x) & ~np.isnan(y)
        points = zip(x[valid], y[valid])
        curves[label] = [
            (float(x_value), float(y_value))
            for x_value, y_value in sorted(points, key=lambda point: point[0])
        ]
_GRAPHS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "graphs")
D12_CURVES: dict[str, list[tuple[float, float]]] = {}
D14_CURVES: dict[str, list[tuple[float, float]]] = {}
D15_CURVES: dict[str, list[tuple[float, float]]] = {}
load_curves(D12_CURVES, os.path.join(_GRAPHS, "D12.csv"))
load_curves(D14_CURVES, os.path.join(_GRAPHS, "D14.csv"))
load_curves(D15_CURVES, os.path.join(_GRAPHS, "D15.csv"))

def Kt(w_over_D: float, curve: int) -> float:
    xs, ys = zip(*D12_CURVES[str(curve)])
    if w_over_D < xs[0]:
        #dont warn as graphs are malformed
        return ys[0]
    if w_over_D > xs[-1]:
        raise ValueError("w_over_D out of bounds: ", w_over_D)

    return np.interp(w_over_D, xs, ys)

def Kbry(e_over_D: float, t_over_D: float) -> float:
    THRESHOLDS = (0.6, 0.4, 0.3, 0.2, 0.15, 0.12, 0.1, 0.08, 0.06)
    dataset = next((t for t in THRESHOLDS if t_over_D >= t), None)
    if dataset is None:
        raise ValueError("t_over_D out of bounds: ", t_over_D)

    curve = D14_CURVES[str(dataset)]
    xs, ys = zip(*curve)
    if e_over_D < xs[0]:
        #print("Using minimum value of Kbry = ", ys[0])
        return ys[0]
    if e_over_D > xs[-1]:
        #print("Using maximum value of Kbry = ", ys[-1])
        return ys[-1]

    return np.interp(e_over_D, xs, ys)

def Kty(aav_over_abr: float) -> float:
    curve = D15_CURVES["3"]
    xs, ys = zip(*curve)
    if aav_over_abr < xs[0]:
        #dont warn as graphs are malformed
        return ys[0]
    if aav_over_abr > xs[-1]:
        #print("Using maximum value of Kty = ", ys[-1], aav_over_abr, xs[-1])
        return ys[-1]

    return np.interp(aav_over_abr, xs, ys)

# ======================================================================================
# Input handling
# ======================================================================================

def mm(x: float) -> str:
    return f"{x*1e3:.2f}"
def ms(x: float) -> str:
    return "inf" if not np.isfinite(x) else f"{x:+.3f}"

def strip_notes(obj: Any) -> Any:
    """ignore json comments"""
    if isinstance(obj, dict):
        return {k: strip_notes(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [strip_notes(v) for v in obj]
    return obj

def expand(spec: Union[Number, str, list[Any], dict[str, Number]]) -> list[Any]:
    """parse numerical design space entry"""
    if isinstance(spec, dict):
        lo, hi, st = spec["min"], spec["max"], spec["step"]
        n = int(math.floor((hi - lo) / st + 1e-9)) + 1
        return [round(lo + i * st, 10) for i in range(n)]
    if isinstance(spec, list):
        return spec
    return [spec]

def load_config(path: str) -> Config:
    with open(path) as f:
        cfg: Config = strip_notes(json.load(f))
    mats = cfg["materials"]
    cat = cfg["fasteners"]["catalogue"]
    ds = cfg["design_space"]
    problems = []
    for m in ds["lug_materials"] + ds["fastener_materials"] + [cfg["wall"]["material"]]:
        if m not in mats:
            problems.append(f"material '{m}' is not in 'materials'")
    for s in ds["fastener_sizes"]:
        if s not in cat:
            problems.append(f"fastener size '{s}' is not in the catalogue")
    for m in ds["lug_materials"]:
        if m in mats and (mats[m].get("kt_curve") is None):
            problems.append(f"lug material '{m}' needs a kt_curve")
    if mats.get(cfg["wall"]["material"], {}).get("F_bry") is None:
        problems.append("wall material needs F_bry")
    if problems:
        sys.exit("Input errors:\n  " + "\n  ".join(problems))
    return cfg

def json_safe(o: Any) -> Any:
    if isinstance(o, dict):
        return {k: json_safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.ndarray):
        return json_safe(o.tolist())
    return o

# MS = margin of safety
MS_KEYS = ["lug_oblique", "lug_bending", "bp_bearing", "bp_bearing_thermal", "bp_pull_through",
           "wall_bearing", "wall_bearing_thermal", "wall_pull_through"]

# type aliases 
Config = dict[str, Any]          # whole JSON input (notes stripped)
Material = dict[str, Any]        # one entry of cfg["materials"]
Design = dict[str, Any]          # one design point 
Result = dict[str, Any]          # analysis output dict
FloatArray = NDArray[np.float64]
Number = Union[float, int]

# ======================================================================================
# Context: everything that is fixed for a run
# ======================================================================================

class Context:
    cfg: Config
    mats: dict[str, Material]
    cat: dict[str, dict[str, float]]
    opts: dict[str, Any]
    SF: float
    SF_th: float
    double: bool
    n_flanges: int
    h: float
    L: float
    e_over_w: float
    gap: float
    cases: list[Result]
    loads: FloatArray
    load_labels: list[str]
    thermal_mask: NDArray[np.bool_]
    F1_info: list[tuple[str, float, float]]

    def __init__(self, cfg: Config) -> None:
        self.cfg = cfg
        self.mats = cfg["materials"]
        self.cat = cfg["fasteners"]["catalogue"]
        self.opts = cfg["analysis_options"]
        sf = cfg["safety_factors"]
        # DYL from esa thing
        self.SF = sf["FOSY"] * sf["local_design_factor"] * sf["model_factor"] * sf["project_factor"]
        self.SF_th = self.SF * sf["thermal_load_factor"]
        conf = cfg["configuration"]
        self.double = conf["type"].lower() == "double"
        self.n_flanges = 2 if self.double else 1
        hcfg = conf["h"]
        if not self.double:
            self.h = 0.0
        elif hcfg["mode"] == "auto":
            self.h = hcfg["system_edge_thickness_m"] + 2 * hcfg["clearance_each_side_m"]
        else:
            self.h = hcfg["value_m"]
        self.L = conf["hole_offset_L_m"]
        self.e_over_w = conf["lug_end_e_over_w"]
        if self.e_over_w < 0.5:
            sys.exit("configuration.lug_end_e_over_w must be >= 0.5")
        self.gap = conf["fastener_to_flange_gap_m"]
        self.cases, self.loads, self.load_labels, self.thermal_mask, self.F1_info = build_fitting_loads(cfg)

def build_load_cases(cfg: Config) -> list[Result]:
    """Total interface loads per enabled load case: F = m*g0*a + F_direct, M = r_cg x (m*g0*a) + M_direct."""
    L = cfg["loads"]
    m, g0 = L["system_mass_kg"], L["g0"]
    r = np.array(L["system_cg_from_hinge_m"], float)
    out = []
    for c in L["load_cases"]:
        if not c.get("enabled", True):
            continue
        F_in = m * g0 * np.array(c.get("accel_g", [0, 0, 0]), float)
        F = F_in + np.array(c.get("forces_N", [0, 0, 0]), float)
        M = np.cross(r, F_in) + np.array(c.get("moments_Nm", [0, 0, 0]), float)
        out.append({"name": c["name"], "F": F, "M": M, "apply_thermal": c.get("apply_thermal", True)})
    if not out:
        sys.exit("No enabled load cases.")
    return out

LOAD_COMPONENTS = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")


def build_fitting_loads(
    cfg: Config,
) -> tuple[list[Result], FloatArray, list[str], NDArray[np.bool_], list[tuple[str, float, float]]]:
    """Per-fitting load vectors Fx, Fy, Fz, Mx, My, Mz for every case and sign combination.
    """
    L = cfg["loads"]
    cases = build_load_cases(cfg)
    couple_factor = 0.0 #as there is only one lug
    signs = list(itertools.product((1, -1), repeat=6)) if L.get("envelope_signs", True) else [(1,) * 6]
    rows, labels, therm = [], [], []
    F1_info = []
    for c in cases:
        Fx, Fy, Fz = c["F"]
        Mx, My, Mz = c["M"]
        F1 = abs(Mx) * couple_factor
        F2 = abs(My) * couple_factor
        F1_info.append((c["name"], F1, F2))
        seen = set()
        for sg in signs:
            sx, sy, sz, smx, smy, smz = sg
            vec = (sx * Fx, sy * Fy, sz * Fz, smx * Mx, smy * My, smz * Mz)
            key = tuple(round(v, 9) for v in vec)
            if key in seen:
                continue
            seen.add(key)
            rows.append(vec)
            labels.append(f"{c['name']} [" + " ".join(("+" if sgn > 0 else "-") + comp
                                                     for sgn, comp in zip(sg, LOAD_COMPONENTS)) + "]")
            therm.append(c["apply_thermal"])
    return cases, np.array(rows), labels, np.array(therm, bool), F1_info