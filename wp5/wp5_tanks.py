"""
WP5 propellant tanks: size every tank option and pack the tanks INSIDE the main shell.

Method (brief 5.1 / 5.3: "update the propellant tank R, t1, L")
  1. tank_options()  every stored fluid x 1-3 tanks x sphere / cylinder x radius ratio.
                     The tank volume is given, so one number fixes the shape:
                     r_ratio = r / r_sphere. r_ratio = 1 is the sphere; r_ratio < 1 is a
                     cylinder with hemispherical domes, L_cyl = V / (pi r^2) - 4 r / 3.
  2. size_tank()     wall thickness from the WP2 sheet's load cases (STRUCT rows 79-125):
                     burst, proof, burst + launch, proof + launch, then launch buckling.
                     Buckling depends on the tank mass, so t is stepped up and the mass
                     recalculated until every margin of safety is >= 0.
  3. tank_layouts()  tanks stacked in tiers inside the shell radius. Symmetric per fluid:
                     1 tank on the axis, 2 opposed, 3 at 120 deg. Returns the Pareto front
                     (no other layout is both lighter and shorter).
  4. wp5_tool.sweep_geometry() runs the WP5 mass loop on that front and keeps the lightest
     shell + tanks. Dropping the other layouts is safe: the structure mass never goes
     down when the tanks get heavier or the shell gets longer.

Every input lives in wp5_design.json -> 'propellant_tanks'. No file I/O here.
"""

from __future__ import annotations

import math
from itertools import combinations, product
from typing import Iterator, Optional

from wp5_config import Result, expand, g0


# ======================================================================================
# 1-2. Size one tank
# ======================================================================================

def _round_up(t: float, step: float) -> float:
    return math.ceil(t / step - 1e-9) * step


def launch_factors(ctx) -> tuple[float, float]:
    """(ultimate, yield) factor on the launch loads: FOSD KP KM x FOSU or FOSY (sheet L82, L83)."""
    sf = ctx.cfg["propellant_tanks"]["safety_factors"]
    dl = sf["FOSD"] * sf["KP"] * sf["KM"]
    return dl * sf["FOSU"], dl * sf["FOSY"]


def buckling_line_load(r: float, t: float, L_cyl: float, sphere: bool, ctx) -> float:
    """Critical compressive line load N_cr = gamma E t^2 / (r sqrt(3 (1 - nu^2))) [N/m].
    gamma: sphere = input (NASA SP-8032 lower bound); cylinder = 1 - 0.901 (1 - exp(-sqrt(r/t)/16))
    (NASA SP-8007, the formula the WP2 sheet uses for the primary structure)."""
    pt = ctx.cfg["propellant_tanks"]
    m = pt["material"]
    gamma = (pt["buckling"]["knockdown_sphere"] if sphere
             else 1 - 0.901 * (1 - math.exp(-math.sqrt(r / t) / 16)))
    return gamma * m["E"] * t ** 2 / (r * math.sqrt(3 * (1 - m["nu"] ** 2)))


def size_tank(fluid: str, n: int, r_ratio: float, ctx) -> Result:
    """One of n equal tanks for 'fluid'. Loads are LIMIT loads, factors only in the checks.

    Membrane stress: sphere and domes p r / 2t, cylinder hoop p r / t.
    Launch adds the pressure of the accelerated fluid column p_a = rho a h (Welle eq. 23),
    h = inner height (tank axis = launch axis).
    Buckling: tank carried on a ring at radius r. Compressive line load (sheet L107, L108)
      N = m nx g / (2 pi r) + m ny g / (pi r) x (1 + L_cyl / 2r)
    (the L_cyl term is the bending of a cylindrical tank; 0 for a sphere), relieved by the
    LOWEST internal pressure at launch, p_min r / 2."""
    pt = ctx.cfg["propellant_tanks"]
    f, m, sf = pt["fluids"][fluid], pt["material"], pt["safety_factors"]
    V = f["V_total_m3"] / n
    r = r_ratio * (3 * V / (4 * math.pi)) ** (1 / 3)
    sphere = r_ratio >= 1 - 1e-9
    L_cyl = 0.0 if sphere else V / (math.pi * r ** 2) - 4 * r / 3
    h = 2 * r + L_cyl

    # strength: required dome (= sphere) thickness per load case; the cylinder needs twice that
    p, p_a = f["MEOP_Pa"], f["density"] * ctx.n_axial * g0 * h
    fu, fy = launch_factors(ctx)
    cases = {"burst": (sf["j_burst"] * p, m["Ftu"]), "proof": (sf["j_proof"] * p, m["Fty"]),
             "burst + launch": (sf["j_burst"] * p + fu * p_a, m["Ftu"]),
             "proof + launch": (sf["j_proof"] * p + fy * p_a, m["Fty"])}
    t_req = {k: pe * r / (2 * s) for k, (pe, s) in cases.items()}
    driver = max(t_req, key=t_req.get)
    t_min, step = pt["t_min_gauge_m"], pt["t_step_m"]
    t_dome = _round_up(max(t_req[driver], t_min), step)
    t_cyl = t_dome if sphere else _round_up(max(2 * t_req[driver], t_min), step)
    if t_req[driver] * (1 if sphere else 2) <= t_min:
        driver = "minimum gauge"

    # launch buckling: thicker wall -> heavier tank -> higher load, so iterate
    m_cont = f["m_contents_kg"] / n
    p_min = f["p_launch_min_Pa"] * sf["stabilising_pressure"]
    while True:
        m_tank = pt["extra_mass_per_tank_kg"] + m["density"] * (4 / 3 * math.pi * ((r + t_dome) ** 3 - r ** 3)
                                                                + math.pi * ((r + t_cyl) ** 2 - r ** 2) * L_cyl)
        m_load = m_cont + m_tank
        N = fu * m_load * g0 * (ctx.n_axial / (2 * math.pi * r)
                                + ctx.n_lateral / (math.pi * r) * (1 + L_cyl / (2 * r)))
        N_cr = buckling_line_load(r, t_dome if sphere else t_cyl, L_cyl, sphere, ctx)
        N_net = N - p_min * r / 2
        MS_b = math.inf if N_net <= 0 else N_cr / N_net - 1
        if not pt["buckling"]["enabled"] or MS_b >= 0:
            break
        driver = "launch buckling"
        if sphere:
            t_dome = t_cyl = t_dome + step
        else:
            t_cyl += step

    t_eff = min(t_dome, t_cyl if sphere else t_cyl / 2)          # weakest part, in dome thickness
    MS = {k: t_eff / v - 1 for k, v in t_req.items()}
    if pt["buckling"]["enabled"]:
        MS["launch buckling"] = MS_b
    r_out = r + max(t_dome, t_cyl)
    return dict(fluid=fluid, n=n, shape="sphere" if sphere else "cylinder", r_ratio=r_ratio,
                V_m3=V, r_in_m=r, L_cyl_m=L_cyl, t_dome_m=t_dome, t_cyl_m=t_cyl, r_out_m=r_out,
                H_out_m=L_cyl + 2 * (r + t_dome), m_tank_kg=m_tank, m_all_kg=n * m_tank,
                m_loaded_kg=m_load, driver=driver, MS=MS, MS_min=min(MS.values()),
                p_launch_needed_Pa=max(0.0, 2 * (N - N_cr) / r))


def tank_options(ctx) -> dict[str, list[Result]]:
    """Every sized tank per fluid: n_tanks x (sphere + one cylinder per r_ratio)."""
    pt = ctx.cfg["propellant_tanks"]
    out = {}
    for name, f in pt["fluids"].items():
        ratios = ([1.0] if "sphere" in f["shapes"] else []) + \
                 (list(expand(pt["r_ratio"])) if "cylinder" in f["shapes"] else [])
        out[name] = [size_tank(name, n, q, ctx) for n in f["n_tanks"] for q in ratios]
    return out


# ======================================================================================
# 3. Pack the tanks inside the shell
# ======================================================================================

def positions(o: Result, Ri: float, phase: float) -> list[tuple[float, float]]:
    """(x, y) of the n tanks: on the axis for n = 1, else evenly spaced against the shell wall."""
    a = 0.0 if o["n"] == 1 else Ri - o["r_out_m"]
    return [(a * math.cos(phase + 2 * math.pi * i / o["n"]), a * math.sin(phase + 2 * math.pi * i / o["n"]))
            for i in range(o["n"])]


def _single_fits(o: Result, Ri: float, gap: float) -> bool:
    """n equal tanks of one fluid side by side inside radius Ri."""
    r, n = o["r_out_m"], o["n"]
    return r <= Ri if n == 1 else (Ri - r) * math.sin(math.pi / n) >= r + gap / 2 - 1e-12 and Ri > r


def _clear(a: Result, pa: float, b: Result, pb: float, Ri: float, gap: float) -> bool:
    d = a["r_out_m"] + b["r_out_m"] + gap - 1e-9
    return all(math.hypot(x1 - x2, y1 - y2) >= d
               for x1, y1 in positions(a, Ri, pa) for x2, y2 in positions(b, Ri, pb))


def _phases(o: Result) -> list[float]:
    """Rotations tried for a ring of n tanks (one period in 12 steps)."""
    return [0.0] if o["n"] == 1 else [2 * math.pi / o["n"] * j / 12 for j in range(12)]


def _tier_phases(group: tuple[Result, ...], Ri: float, gap: float) -> Optional[list[float]]:
    """Rotation of each fluid's ring so that no two tanks of the tier are closer than gap."""
    def place(done: list[float]) -> Optional[list[float]]:
        k = len(done)
        if k == len(group):
            return done
        for ph in ([0.0] if k == 0 else _phases(group[k])):
            if all(_clear(group[i], done[i], group[k], ph, Ri, gap) for i in range(k)):
                res = place(done + [ph])
                if res:
                    return res
        return None
    return place([])


def _partitions(items: tuple[str, ...]) -> Iterator[list[tuple[str, ...]]]:
    """All ways to divide the fluids over tiers."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for k in range(len(rest) + 1):
        for mates in combinations(rest, k):
            left = tuple(x for x in rest if x not in mates)
            for p in _partitions(left):
                yield [(first,) + mates] + p


def _pareto(entries: list[tuple]) -> list[tuple]:
    """Keep the entries (mass, height, ...) that no other entry beats on both."""
    out: list[tuple] = []
    for e in sorted(entries, key=lambda e: (e[0], e[1])):
        if not out or e[1] < out[-1][1] - 1e-9:
            out.append(e)
    return out


def tier_entries(options: dict[str, list[Result]], R: float, ctx) -> dict[tuple[str, ...], list[tuple]]:
    """Every feasible tier per group of fluids: (mass, height, (tanks), (phases), stacked).
    mass = tanks + their attachments. A single fluid that does not fit side by side may also
    be stacked on the axis, one tank above the other."""
    lay = ctx.cfg["propellant_tanks"]["layout"]
    Ri, gap = R - lay["wall_clearance_m"], lay["tank_gap_m"]
    names = tuple(options)
    mass = {id(o): o["m_all_kg"] + min(ctx.tank_attachment_mass(o["m_loaded_kg"], k) * k
                                       for k in ctx.cfg["tank_attachments"]["n_options"]) * o["n"]
            for opts in options.values() for o in opts}
    fit = {f: [o for o in options[f] if _single_fits(o, Ri, gap)] for f in names}
    out: dict[tuple[str, ...], list[tuple]] = {}
    for f in names:
        ring = {id(o) for o in fit[f]}
        out[(f,)] = [(mass[id(o)], o["H_out_m"], (o,), (0.0,), False) for o in fit[f]]
        out[(f,)] += [(mass[id(o)], o["n"] * o["H_out_m"] + (o["n"] - 1) * gap, (o,), (0.0,), True)
                      for o in options[f] if id(o) not in ring and o["r_out_m"] <= Ri]
    pair_ok: set[tuple[int, int]] = set()
    for size in range(2, len(names) + 1):
        for g in combinations(names, size):
            rows = []
            base = out[g[:-1]] if size > 2 else [(mass[id(o)], o["H_out_m"], (o,)) for o in fit[g[0]]]
            for e in base:
                for o in fit[g[-1]]:
                    tanks = e[2] + (o,)
                    if sum(x["n"] == 1 for x in tanks) > 1:
                        continue                                          # only one tank fits on the axis
                    if size > 2 and not all((id(x), id(o)) in pair_ok for x in e[2]):
                        continue
                    ph = _tier_phases(tanks, Ri, gap)
                    if ph is None:
                        continue
                    if size == 2:
                        pair_ok.add((id(tanks[0]), id(o)))
                    rows.append((e[0] + mass[id(o)], max(e[1], o["H_out_m"]), tanks, tuple(ph), False))
            out[g] = rows
    return out


def layouts_from_tiers(tiers: dict[tuple[str, ...], list[tuple]], R: float, ctx,
                       keep: Optional[tuple[str, int, str]] = None) -> list[Result]:
    """Pareto front (tank + attachment mass against shell length) of complete tank sets.
    Mass and height both add up over the tiers, so the fronts of the tiers can be combined.
    keep = (fluid, n, shape): only the sets that use this option."""
    lay = ctx.cfg["propellant_tanks"]["layout"]
    Ri, gap = R - lay["wall_clearance_m"], lay["tank_gap_m"]
    names = tuple(ctx.cfg["propellant_tanks"]["fluids"])
    fronts = {}
    for g, rows in tiers.items():
        if keep and keep[0] in g:
            i = g.index(keep[0])
            rows = [e for e in rows if (e[2][i]["n"], e[2][i]["shape"]) == keep[1:]]
        fronts[g] = _pareto(rows)
    sets: list[tuple] = []
    for part in _partitions(names):
        acc: list[tuple] = [(0.0, gap, ())]
        for g in part:
            acc = _pareto([(a[0] + e[0], a[1] + e[1] + gap, a[2] + ((g, e),)) for a in acc for e in fronts[g]])
        sets += acc
    return [_tank_set(s, R, Ri, gap) for s in _pareto(sets)]


def tank_layouts(ctx, R: float) -> list[Result]:
    """Pareto front of the tank sets that fit inside a shell of radius R."""
    return layouts_from_tiers(tier_entries(tank_options(ctx), R, ctx), R, ctx)


def _widest_phases(group: tuple[Result, ...], phases: tuple[float, ...], Ri: float) -> tuple[float, ...]:
    """Rotate the rings of a tier that fits so that the smallest space between two fluids is largest."""
    def space(ph: tuple[float, ...]) -> float:
        return min(math.hypot(x1 - x2, y1 - y2) - a["r_out_m"] - b["r_out_m"]
                   for (a, pa), (b, pb) in combinations(list(zip(group, ph)), 2)
                   for x1, y1 in positions(a, Ri, pa) for x2, y2 in positions(b, Ri, pb))
    if len(group) == 1:
        return phases
    return max([tuple(phases)] + [(0.0,) + p for p in product(*(_phases(o) for o in group[1:]))], key=space)


def _tank_set(s: tuple, R: float, Ri: float, gap: float) -> Result:
    """Readable description of one complete tank set; heaviest tier at the adapter end (z = 0)."""
    tiers, tanks, z = [], {}, gap
    for g, e in sorted(s[2], key=lambda x: -sum(o["n"] * o["m_loaded_kg"] for o in x[1][2])):
        tiers.append(dict(fluids=list(g), z0_m=z, H_m=e[1], stacked=e[4],
                          phases=dict(zip(g, _widest_phases(e[2], e[3], Ri)))))
        tanks.update(dict(zip(g, e[2])))
        z += e[1] + gap
    return dict(R_m=R, L_m=s[1], m_tanks_kg=sum(o["m_all_kg"] for o in tanks.values()),
                n_tanks=sum(o["n"] for o in tanks.values()), tanks=tanks, tiers=tiers,
                label=", ".join(f"{o['n']}x {f} {o['shape']}" for f, o in tanks.items()))


def resize_tanks(ctx) -> None:
    """Size the selected tanks again (same n and r_ratio) after an input changed (sensitivity)."""
    ts = ctx.cfg["propellant_tanks"].get("selected")
    if ts:
        ts["tanks"] = {f: size_tank(f, o["n"], o["r_ratio"], ctx) for f, o in ts["tanks"].items()}
        ts["m_tanks_kg"] = sum(o["m_all_kg"] for o in ts["tanks"].values())


# ======================================================================================
# Checks on the final design
# ======================================================================================

def tank_places(ts: Result, ctx) -> list[Result]:
    """Centre (x, y) and bottom z of every single tank of a set (for the checks and the figure)."""
    lay = ctx.cfg["propellant_tanks"]["layout"]
    Ri, gap = ts["R_m"] - lay["wall_clearance_m"], lay["tank_gap_m"]
    out = []
    for tier in ts["tiers"]:
        for f in tier["fluids"]:
            o = ts["tanks"][f]
            H = o["H_out_m"]
            if tier["stacked"]:
                out += [dict(fluid=f, x=0.0, y=0.0, z0=tier["z0_m"] + i * (H + gap), tank=o) for i in range(o["n"])]
            else:
                out += [dict(fluid=f, x=x, y=y, z0=tier["z0_m"] + (tier["H_m"] - H) / 2, tank=o)
                        for x, y in positions(o, Ri, tier["phases"][f])]
    return out


def section_radius(place: Result, z: float) -> float:
    """Outer radius of a tank cut by the plane at height z (0 = the plane misses the tank)."""
    o = place["tank"]
    rd, s = o["r_in_m"] + o["t_dome_m"], z - place["z0"]
    if not 0 < s < o["H_out_m"]:
        return 0.0
    d = rd - s if s < rd else max(0.0, s - rd - o["L_cyl_m"])       # height from the dome's base
    return o["r_out_m"] if d == 0 else math.sqrt(max(rd ** 2 - d ** 2, 0.0))


def fit_check(ts: Result, t1: float, L: float, ctx) -> Result:
    """Independent check of the final design: smallest clearance to the shell wall (with its real
    thickness t1), between tanks and at the shell ends."""
    pl = tank_places(ts, ctx)
    wall = min(ts["R_m"] - t1 / 2 - math.hypot(p["x"], p["y"]) - p["tank"]["r_out_m"] for p in pl)
    ends = min(min(p["z0"], L - p["z0"] - p["tank"]["H_out_m"]) for p in pl)
    between = math.inf
    for a, b in combinations(pl, 2):
        # tanks = capsules around their axis: distance between the two axis segments - both radii
        # (above each other on the axis: the domes meet, so the dome radius; else the largest radius)
        side = math.hypot(a["x"] - b["x"], a["y"] - b["y"])
        ra, rb = (q["tank"]["r_out_m"] if side > 0 else q["tank"]["r_in_m"] + q["tank"]["t_dome_m"] for q in (a, b))
        lo = [q["z0"] + q["tank"]["r_in_m"] + q["tank"]["t_dome_m"] for q in (a, b)]
        hi = [z + q["tank"]["L_cyl_m"] for z, q in zip(lo, (a, b))]
        dz = max(0.0, lo[1] - hi[0], lo[0] - hi[1])
        between = min(between, math.hypot(side, dz) - ra - rb)
    com = [sum(p["tank"]["m_loaded_kg"] * p[k] for p in pl) / sum(p["tank"]["m_loaded_kg"] for p in pl) for k in "xy"]
    return dict(wall_m=wall, ends_m=ends, between_m=between, com_offset_m=math.hypot(*com),
                ok=wall > 0 and ends >= -1e-9 and between > 0)


def deck_clashes(ts: Result, ctx) -> list[str]:
    """Transverse panels whose cut-out is smaller than the tanks passing through them."""
    out = []
    for p in ctx.panels():
        area = sum(section_radius(q, p["z_m"]) ** 2 for q in tank_places(ts, ctx)) / ts["R_m"] ** 2
        if area > p["cutout_fraction"]:
            out.append(f"panel '{p['name']}' at z = {p['z_m']:.2f} m cuts through the tanks: they fill {area:.0%} of the "
                       f"section, the cut-out is {p['cutout_fraction']:.0%} - move the deck between two tiers")
    return out
