"""TEST STUB of wp4/wp4_tool.py - mimics Context(cfg) and evaluate(design, ctx) only.

Masses and margins are made up but react to the wall the way the real WP4 code does:
the local wall reinforcement mass uses (t3 - nominal wall) and the wall density, the wall
bearing margin uses the wall F_bry, and the wall pull-through margin needs the wall Fty
(a composite without Fty raises, like the real part_checks()).
"""
import math


class Context:
    def __init__(self, cfg):
        self.cfg = cfg
        self.mats = cfg["materials"]


def evaluate(des, ctx):
    wall = ctx.cfg["wall"]
    wm = ctx.mats[wall["material"]]
    plate = 0.115 * des["w_m"]
    m_wall = max(des["t3_m"] - wall["nominal_thickness_m"], 0.0) * plate * wm["density"]
    MS = {"lug_oblique": 1.105, "lug_bending": 0.001, "bp_bearing": 4.7, "bp_bearing_thermal": 0.275,
          "bp_pull_through": 0.081, "wall_bearing": 4.5,
          "wall_bearing_thermal": wm["F_bry"] / 475e6 - 1,
          "wall_pull_through": (wm["Fty"] / math.sqrt(3)) / 215e6 - 1}
    mass = dict(flanges=0.1667, backplate=0.0574, fasteners=0.0862, wall_local=m_wall)
    mass["per_fitting"] = sum(mass.values())
    mass["total"] = mass["per_fitting"]
    return {"design": des, "warnings": [], "MS": MS, "mass": mass,
            "feasible": all(v >= 0 for v in MS.values())}
