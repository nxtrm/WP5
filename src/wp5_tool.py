"""
AE2111-I WP5 - main structural shell (same structure as wp4/wp4_tool.py)

  5.1   propellant tanks sized (1-3 spheres / cylinders per fluid) and packed inside
        the shell, so that they set its length (wp5_tanks.py)
  5.2   shell thickness t1 from the 5 bar internal pressure + end caps
  5.3   Euler column buckling (eq. 4.1) and shell buckling (eq. 4.2-4.4),
        with and without pressure; effect of pressure; geometry sweep at constant volume
  5.4   sandwich panel mass, tank attachments scaled from the WP4 fitting
  5.5   loads per L-attachment, L-bracket + bolt sizing (yield, bearing,
        pull-through, same checks as WP4), loads into the shell Bx, By, Bz
  5.6   mass loop until convergence, bounds check, sensitivity analysis,
        material trade-off

Every WP5 input lives in wp5_design.json. Shared data (materials, fasteners,
safety factors, launch loads, solar array mass, trade-off scores) and the
selected-fitting evaluation are read from the WP4 JSON snapshot. See wp5_config.py.

Run:  python wp5_tool.py [wp5_design.json] [--out DIR]
Outputs: a console summary, and in analysis_options.output_dir summary.json
(every result), materials.csv, geometry_sweep.csv, tanks.csv (every sized tank)
and tank_options.csv (best design per tank option). 'baseline' in the JSON
selects THE design used for every single-design result (breakdown, brackets,
WP4 wall consistency, bounds, sensitivity).
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import math
import os
import sys
from typing import Any, Optional, Sequence

import numpy as np

import wp5_tanks as wt
from wp5_config import (Config, Context, Material, Result, expand, g0, get_path,
                        load_config, set_path)

# ======================================================================================
# 5.2 Pressure: shell thickness and end caps
# ======================================================================================

def t_pressure(R: float, m: Material, ctx: Context) -> float:
    """Closed cylinder: hoop stress p R / t governs (2x the axial stress).
    Strength case = full internal pressure (in orbit, vacuum outside)."""
    p = ctx.SF_pressure * ctx.cfg["shell"]["p_internal_Pa"]
    return p * R / ctx.strength(m)


def end_caps(R: float, m: Material, ctx: Context) -> tuple[float, float]:
    """Mass [kg] and thickness [m] of the two closing caps."""
    s = ctx.cfg["shell"]
    p = ctx.SF_pressure * s["p_internal_Pa"]
    if s["end_caps"] == "flat":
        t = R * math.sqrt(3 * p / (4 * ctx.strength(m)))     # clamped circular plate
        area = 2 * math.pi * R ** 2
    else:
        t = p * R / (2 * ctx.strength(m))                     # hemisphere membrane
        area = 2 * 2 * math.pi * R ** 2
    t = max(t, s["t_min_gauge_m"])
    return area * t * m["density"], t


# ======================================================================================
# 5.3 Buckling
# ======================================================================================

def sigma_euler(R: float, t: float, L: float, m: Material) -> float:
    """Eq. 4.1, thin-walled tube: I = pi R^3 t, A = 2 pi R t."""
    A = 2 * math.pi * R * t
    I = math.pi * R ** 3 * t
    return math.pi ** 2 * m["E"] * I / (A * L ** 2)


def k_min(R: float, t: float, L: float, m: Material) -> tuple[float, float]:
    """Minimise eq. 4.4, k = lambda + c / lambda.
    dk/dlambda = 0 -> lambda* = sqrt(c), k = 2 sqrt(c). lambda >= 1 (one half-wave)."""
    c = 12 * L ** 4 * (1 - m["nu"] ** 2) / (math.pi ** 4 * R ** 2 * t ** 2)
    lam = max(math.sqrt(c), 1.0)
    return lam + c / lam, lam


def sigma_shell(R: float, t: float, L: float, dp: float, m: Material) -> float:
    """Eq. 4.2 with Q from eq. 4.3."""
    Q = dp / m["E"] * (R / t) ** 2
    k, _ = k_min(R, t, L, m)
    return ((1.983 - 0.983 * math.exp(-23.14 * Q)) * k * math.pi ** 2 * m["E"]
            / (12 * (1 - m["nu"] ** 2)) * (t / L) ** 2)


def buckling_check(R: float, t: float, L: float, F_comp: float, M_bend: float, dp: float,
                   m: Material, ctx: Context) -> Result:
    """Applied stress = SF_buckling * (F/A + M/(pi R^2 t)) [- p R / 2t if relief on]."""
    A = 2 * math.pi * R * t
    sig = ctx.SF_buckling * (F_comp / A + M_bend / (math.pi * R ** 2 * t))
    if ctx.cfg["shell"]["include_pressure_relief"] and dp > 0:
        sig -= dp * R / (2 * t)
    se, ss = sigma_euler(R, t, L, m), sigma_shell(R, t, L, dp, m)
    if sig <= 0:
        return dict(sig=sig, sig_cr_euler=se, sig_cr_shell=ss, MS_euler=math.inf, MS_shell=math.inf)
    return dict(sig=sig, sig_cr_euler=se, sig_cr_shell=ss, MS_euler=se / sig - 1, MS_shell=ss / sig - 1)


def size_shell(R: float, L: float, F_comp: float, M_bend: float, pressurised: bool,
               m: Material, ctx: Context) -> tuple[float, Result, str]:
    """Thinnest t1 passing pressure strength, minimum gauge and both buckling checks, searched
    only inside bounds.t1_m (5.6). Returns (t1, buckling result, driving constraint)."""
    s = ctx.cfg["shell"]
    t_lo, t_hi = ctx.cfg["bounds"]["t1_m"]
    dp = (s["p_internal_Pa"] - s["p_atm_Pa"]) if pressurised else 0.0   # smallest stabilising dp: lift-off
    t_p = t_pressure(R, m, ctx) if pressurised else 0.0
    t0 = max(t_p, s["t_min_gauge_m"], t_lo)
    for t in np.arange(t0, t_hi + 1e-12, s["t_step_m"]):
        b = buckling_check(R, t, L, F_comp, M_bend, dp, m, ctx)
        if b["MS_euler"] >= 0 and b["MS_shell"] >= 0:
            if t > t0 + 1e-12:
                driver = "buckling"
            elif t_p >= max(s["t_min_gauge_m"], t_lo):
                driver = "pressure"
            elif s["t_min_gauge_m"] >= t_lo:
                driver = "minimum gauge"
            else:
                driver = "t1 lower bound"
            b["MS_pressure"] = (ctx.strength(m) / (ctx.SF_pressure * s["p_internal_Pa"] * R / t) - 1
                                if pressurised else math.inf)
            return float(t), b, driver
    raise RuntimeError(f"no shell thickness inside bounds.t1_m = [{t_lo}, {t_hi}] m passes pressure and "
                       f"buckling (R = {R} m, L = {L} m, F = {F_comp:.0f} N): change R, L or the material")


# ======================================================================================
# 5.4 Sandwich panels and tank attachments
# ======================================================================================

def sandwich_mass_per_m2(ctx: Context) -> float:
    s = ctx.cfg["sandwich"]
    faces = 2 * s["n_layers_per_face"] * s["t_layer_m"] * s["rho_fabric"]
    return faces + s["t_core_m"] * s["rho_core"]


def sandwich_thickness(ctx: Context) -> float:
    s = ctx.cfg["sandwich"]
    return s["t_core_m"] + 2 * s["n_layers_per_face"] * s["t_layer_m"]


def closing_panels(ctx: Context) -> list[Result]:
    """One closing panel per closed side between each pair of neighbouring decks (5.1). A panel on
    side +-x spans the deck depth, one on side +-y the deck width (mean of the two decks)."""
    decks = sorted(ctx.panels(), key=lambda p: p["z_m"])
    out = []
    for lo, hi in zip(decks, decks[1:]):
        for side in ctx.cfg["closing_panels"]["closed_sides"]:
            key = "depth_m" if side[1] == "x" else "width_m"
            out.append(dict(name=f"{side} {lo['name']} - {hi['name']}", carried_by=[lo["name"], hi["name"]],
                            area_m2=(lo[key] + hi[key]) / 2 * (hi["z_m"] - lo["z_m"])))
    return out


def panel_masses(R: float, ctx: Context) -> tuple[dict[str, float], dict[str, float]]:
    """Transverse panels are rectangles around the shell, with a circular hole of radius R for it (5.1)."""
    q = sandwich_mass_per_m2(ctx)
    trans = {p["name"]: q * max(p["width_m"] * p["depth_m"] - math.pi * R ** 2, 0.0) for p in ctx.panels()}
    closing = {c["name"]: q * c["area_m2"] for c in closing_panels(ctx)}
    return trans, closing


def tank_attachments(ctx: Context) -> tuple[Result, list[Result]]:
    """Brief 5.4 steps 1-5 (limit loads on both sides of the ratio). n = attachments PER TANK when
    the tanks are sized (wp5_tanks), else for all tanks together. Force and mass each = heaviest tank."""
    ta = ctx.cfg["tank_attachments"]
    groups = ctx.tank_groups()
    n_tanks = sum(k for _, k, _ in groups)
    m_max = max(m for _, _, m in groups)
    F_wp4 = ctx.wp4["resultant_N"]                                          # step 1
    rows = []
    for n in ta["n_options"]:
        F_att = m_max * g0 * math.hypot(ctx.n_axial, ctx.n_lateral) / n     # step 2
        m_all = sum(k * n * ctx.tank_attachment_mass(m, n) for _, k, m in groups)     # steps 3-5
        rows.append(dict(n=n, n_total=n * n_tanks, F_att_N=F_att, ratio=F_att / F_wp4,
                         m_one_kg=ctx.tank_attachment_mass(m_max, n), m_all_kg=m_all))
    best = min(rows, key=lambda r: (r["m_all_kg"], r["n"]))
    return best, rows


# ======================================================================================
# 5.5 L-brackets (same bearing / pull-through philosophy as WP4 part_checks)
# ======================================================================================

def fastener_dims(size: str, ctx: Context) -> dict[str, float]:
    """Same as wp4_tool.fastener_dims: head bears on the bracket, nut on the shell wall."""
    f = ctx.cat[size]
    head = ctx.cfg["fasteners"]["head_type"]
    return dict(d=f["d"], d3=f["d3"], hole=f["hole"],
                Dfo_head=f["dw_hex"] if head == "hexagon" else f["dk_socket"],
                Dfo_nut=f["dw_hex"],
                k_head=f["k_hex"] if head == "hexagon" else f["k_socket"], m_nut=f["m_nut"])


def pull_through_MS(F: float, t: float, Dfo: float, Dfi: float, m: Material, ctx: Context) -> float:
    """Reader 4.9, with the same options as WP4 (shear diameter + criterion)."""
    Dsh = Dfo if ctx.opts["pull_through_shear_diameter"] == "Dfo" else Dfi
    tau = ctx.SF * F / (math.pi * Dsh * t)
    if ctx.opts["pull_through_criterion"] == "von_mises" and m.get("Fty"):
        sig_n = ctx.SF * F / (math.pi / 4 * (Dfo ** 2 - Dfi ** 2))
        return m["Fty"] / math.sqrt(sig_n ** 2 + 3 * tau ** 2) - 1
    return ctx.tau_allow(m) / tau - 1


def fastener_mass(fd: dict[str, float], grip: float, fmat: Material) -> float:
    """Same volume model as wp4_tool.masses()."""
    d = fd["d"]
    v = (math.pi / 4 * d ** 2 * (grip + fd["m_nut"] + 0.5 * d)
         + math.pi / 4 * fd["Dfo_head"] ** 2 * fd["k_head"]
         + math.pi / 4 * (fd["Dfo_nut"] ** 2 - d ** 2) * fd["m_nut"])
    return v * fmat["density"]


def size_L_bracket(F_vec: Sequence[float], t_wall: float, wall: Optional[Material], ctx: Context) -> Result:
    """Lightest L-bracket (+ bolts + local wall doubler) for a limit load F_vec = (Fx, Fy, Fz),
    WP5 frame (y = radial, pulling the bracket off the shell wall).
    wall = None: the bracket joins two sandwich panels (closing panel to deck). Sandwich failure is
    ignored (brief 5.1), so only the bracket and its bolts are checked; t_wall = sandwich thickness.

    Model (document as an assumption):
      in-plane load F_ip = sqrt(Fx^2 + Fz^2) acts on the panel leg at a = leg_length from the
      corner; the radial load Fy acts at the corner, e = bolt_arm from the wall bolt line.
      Worst sign (both bend the wall leg the same way): M = F_ip a + Fy e at the bolt line
      bracket yield on the net section (bolt holes removed, like the WP4 lugs), b_n = b - n d_hole:
      sigma = 6 M / (b_n t^2) + Fy / (b_n t)
      bolt shear (bearing) = F_ip / n_bolts
      bolt tension (pull-through) = Fy / n + prying M / (n e): the wall leg presses on the wall
      at a distance e from the bolts, so it is 2 e long (e to the corner, e to the free edge)
      each bolt clamps the bracket leg + the part under it: shell wall or sandwich panel
      bolt itself: tension P_pull and shear P_bear on the minor-diameter area
      A = pi/4 d3^2, interaction sqrt((sigma/Fty)^2 + (tau/F_sy)^2) <= 1
    All checks use the WP4 load factor ctx.SF. If the shell wall fails, the wall is
    locally thickened (doubler) like WP4 'wall_local'.
    """
    la = ctx.cfg["l_attachments"]
    lr = la["local_reinforcement"]
    bm, fm = ctx.mats[la["material"]], ctx.mats[la["fastener_material"]]
    Fx, Fy, Fz = (abs(f) for f in F_vec)
    F_ip = math.hypot(Fx, Fz)
    a, e = la["leg_length_m"], la["bolt_arm_m"]
    M, L_wall, t_sw = F_ip * a + Fy * e, 2 * e, sandwich_thickness(ctx)
    walls = [t_wall]
    if wall and lr["enabled"]:
        walls += [w for w in expand({"min": t_wall + lr["step_m"], "max": lr["max_m"], "step": lr["step_m"]})]
    best: Optional[Result] = None
    for nb in expand(la["n_bolts_per_leg"]):
        P_bear = F_ip / nb
        P_pull = Fy / nb + M / (nb * e)
        for size in la["fastener_sizes"]:
            fd = fastener_dims(size, ctx)
            d, hole = fd["d"], fd["hole"]
            A_b = math.pi / 4 * fd["d3"] ** 2
            sig_bt, tau_b = ctx.SF * P_pull / A_b, ctx.SF * P_bear / A_b
            MS_bolt = 1 / math.hypot(sig_bt / ctx.strength(fm), tau_b / ctx.tau_allow(fm)) - 1
            if MS_bolt < 0:
                continue
            # thinnest wall (nominal or locally reinforced) that passes under this bolt
            tw = None
            for t_try in walls:
                if wall is None:
                    tw, MS_bw, MS_pw = t_try, math.inf, math.inf
                    break
                MS_bw = ctx.F_bry(wall) / (ctx.SF * P_bear / (d * t_try)) - 1
                MS_pw = pull_through_MS(P_pull, t_try, fd["Dfo_nut"], hole, wall, ctx)
                if MS_bw >= 0 and MS_pw >= 0:
                    tw = t_try
                    break
            if tw is None:
                continue
            b_min = 2 * la["edge_factor"] * d + (nb - 1) * la["pitch_factor"] * d
            for b in expand(la["b_m"]):
                if b < b_min - 1e-12:
                    continue
                b_net = b - nb * hole
                for t in expand(la["t_m"]):
                    sig = ctx.SF * (6 * M / (b_net * t ** 2) + Fy / (b_net * t))
                    MS_bend = ctx.strength(bm) / sig - 1
                    MS_bb = ctx.F_bry(bm) / (ctx.SF * P_bear / (d * t)) - 1
                    MS_pb = pull_through_MS(P_pull, t, fd["Dfo_head"], hole, bm, ctx)
                    if min(MS_bend, MS_bb, MS_pb) < 0:
                        continue
                    m_br = (a + L_wall) * b * t * bm["density"]
                    m_b = nb * (fastener_mass(fd, t + tw, fm) + fastener_mass(fd, t + t_sw, fm))
                    pad = (b + lr["pad_margin_m"]) * (L_wall + lr["pad_margin_m"])
                    m_pad = (tw - t_wall) * pad * wall["density"] if wall else 0.0
                    total = m_br + m_b + m_pad
                    if best is None or total < best["mass_kg"]:
                        best = dict(size=size, n_bolts_per_leg=nb, b_m=b, t_m=t, t_wall_local_m=tw,
                                    mass_kg=total, bracket_kg=m_br, bolts_kg=m_b, doubler_kg=m_pad,
                                    MS_bend=MS_bend, MS_bear_bracket=MS_bb, MS_pull_bracket=MS_pb,
                                    MS_bear_wall=MS_bw, MS_pull_wall=MS_pw, MS_bolt=MS_bolt)
                    break                                       # thicker t only adds mass
    if best is None:
        raise RuntimeError(f"no L-bracket found for F = {F_vec} N on a {t_wall*1e3:.2f} mm {'wall' if wall else 'sandwich'} "
                           f"- widen l_attachments ranges, fastener_sizes or local_reinforcement.max_m")
    return best


def shell_loads(R: float, L: float, t_wall: float, wall: Material, ctx: Context) -> Result:
    """Brief Fig. 5.4: masses -> force per attachment -> bracket sizing -> bracket mass
    -> loads into the shell (limit loads; factors are applied inside the checks).
    Bx and By are the shell loads for the lateral load acting along x OR along y (not
    both at once); they are equal because the lateral load factor has no direction."""
    na, nl = ctx.n_axial * g0, ctx.n_lateral * g0
    kr = ctx.cfg["l_attachments"]["radial_peak_factor"]

    def att_load(m: float, n: int) -> tuple[float, float, float]:
        """Limit load on the most loaded of n attachments on a ring: (tangential, radial, axial).
        A lateral load on a ring is not shared equally in the radial direction: the peak
        radial share is about 2 F / n (radial_peak_factor)."""
        return (nl * m / n, kr * nl * m / n, na * m / n)

    trans, closing = panel_masses(R, ctx)
    on_panel = dict(trans)
    for c in ctx.components():
        on_panel[c["panel"]] += c["mass_kg"]

    cp = ctx.cfg["closing_panels"]
    m_brackets = 0.0
    closing_rows = []
    sized: dict[tuple[float, float, float], Result] = {}      # equal panels have equal brackets
    for c in closing_panels(ctx):
        m_c, n = closing[c["name"]], cp["n_att_each"]
        F = att_load(m_c, n)
        if F not in sized:                                    # attached to the decks, not to the shell
            sized[F] = size_L_bracket(F, sandwich_thickness(ctx), None, ctx)
        br = sized[F]
        m_brackets += n * br["mass_kg"]
        closing_rows.append(dict(name=c["name"], mass_kg=m_c, n_att=n, F_att_N=F, bracket=br))
        for p in c["carried_by"]:
            on_panel[p] += (m_c + n * br["mass_kg"]) / len(c["carried_by"])

    Bx = By = Bz = M_base = 0.0
    panel_rows = []
    for p in ctx.panels():
        m_p, n = on_panel[p["name"]], p["n_att"]
        F = att_load(m_p, n)
        br = size_L_bracket(F, t_wall, wall, ctx)
        m_tot = m_p + n * br["mass_kg"]
        m_brackets += n * br["mass_kg"]
        Bx += nl * m_tot
        By += nl * m_tot
        Bz += na * m_tot
        M_base += nl * m_tot * p["z_m"]
        panel_rows.append(dict(name=p["name"], mass_kg=m_p, n_att=n, F_att_N=F, bracket=br))

    # tanks and solar arrays/RTG load the shell directly (assumed at mid-length)
    m_direct = ctx.tank_mass() + ctx.propellant_mass() + ctx.solar_mass_total()
    Bx += nl * m_direct
    By += nl * m_direct
    Bz += na * m_direct
    M_base += nl * m_direct * L / 2
    return dict(Bx_N=Bx, By_N=By, Bz_N=Bz, M_base_Nm=M_base, m_brackets_kg=m_brackets,
                m_trans_kg=sum(trans.values()), m_closing_kg=sum(closing.values()),
                panels=panel_rows, closing=closing_rows)


# ======================================================================================
# 5.6 Mass convergence
# ======================================================================================

def converge(mat_name: str, pressurised: bool, ctx: Context,
             R: Optional[float] = None, L: Optional[float] = None) -> Result:
    """Steps 5.3 -> 5.5 repeated until the structure mass stops changing.

      1. guess the structure mass (fraction of the fixed mass)
      2. total mass -> compressive launch load on the shell end
      3. size_shell(): thinnest t1 passing pressure + minimum gauge + buckling
      4. new structure mass = shell + caps + panels + brackets + tank attachments
      5. repeat until |m_new - m_old| / m_new < rel_tolerance
    """
    s = ctx.cfg["shell"]
    R = s["R_m"] if R is None else R
    L = s["L_m"] if L is None else L
    m = ctx.mats[mat_name]
    cv = ctx.cfg["convergence"]
    m_fixed = ctx.fixed_mass()
    m_struct = cv["initial_structure_fraction"] * m_fixed
    tank_best, _ = tank_attachments(ctx)
    history: list[Result] = []
    sl: Optional[Result] = None
    t_loads = None                                            # shell thickness 'sl' was sized for
    m_shell = m_caps = 0.0
    converged = False
    for it in range(1, cv["max_iterations"] + 1):
        m_total = m_fixed + m_struct
        if s["compressive_load"] == "Bz" and sl:
            F_comp = sl["Bz_N"] + ctx.n_axial * g0 * (m_shell + m_caps)   # + shell's own weight
        else:
            F_comp = ctx.n_axial * g0 * m_total
        M_bend = sl["M_base_Nm"] if (sl and s["include_lateral_bending"]) else 0.0
        t1, buck, driver = size_shell(R, L, F_comp, M_bend, pressurised, m, ctx)
        m_shell = 2 * math.pi * R * L * t1 * m["density"]
        m_caps, t_cap = end_caps(R, m, ctx) if pressurised else (0.0, 0.0)
        if t1 != t_loads:                                     # brackets only change with the wall
            sl, t_loads = shell_loads(R, L, t1, m, ctx), t1
        m_new = (m_shell + m_caps + sl["m_trans_kg"] + sl["m_closing_kg"]
                 + sl["m_brackets_kg"] + tank_best["m_all_kg"])
        history.append(dict(it=it, m_total_kg=m_total, t1_m=t1, m_struct_kg=m_new))
        done = abs(m_new - m_struct) / m_new < cv["rel_tolerance"]
        m_struct = m_new
        if done:
            converged = True
            break
    return dict(material=mat_name, pressurised=pressurised, R_m=R, L_m=L, t1_m=t1, t_cap_m=t_cap,
                driver=driver, buckling=buck, F_comp_N=F_comp, converged=converged,
                masses_kg=dict(shell=m_shell, caps=m_caps, transverse_panels=sl["m_trans_kg"],
                               closing_panels=sl["m_closing_kg"], L_brackets_and_bolts=sl["m_brackets_kg"],
                               tank_attachments=tank_best["m_all_kg"]),
                n_tank_att=tank_best["n_total"], m_struct_kg=m_struct, m_tanks_kg=ctx.tank_mass(),
                m_struct_tanks_kg=m_struct + ctx.tank_mass(), m_total_kg=m_fixed + m_struct,
                cte_mismatch_lug=cte_mismatch_lug(mat_name, ctx), loads=sl, history=history)


def cte_mismatch_lug(mat_name: str, ctx: Context) -> float:
    """|alpha_shell - alpha_lug| in 1e-6/K: the WP4 back-up plate is bolted to this shell
    (WP4 used the same criterion with the lug and the wall, 'cte_mismatch_wall')."""
    lug = ctx.mats[ctx.wp4["wp4_design"]["lug_material"]]
    return abs(ctx.mats[mat_name]["alpha"] - lug["alpha"]) * 1e6


def validate(R: float, L: float, ctx: Context, pressurised: bool = False) -> list[str]:
    """Consistency checks between the work packages. The volume check uses the given pressure
    case; the default (unpressurised, no caps) is the strictest, as used for the design shell."""
    w = []
    names = {p["name"] for p in ctx.panels()}
    for c in ctx.components():
        if c["panel"] not in names:
            w.append(f"component '{c['name']}' sits on unknown panel '{c['panel']}'")
    for p in ctx.panels():
        if not 0 <= p["z_m"] <= L:
            w.append(f"panel '{p['name']}' at z = {p['z_m']} m is outside the shell (L = {L:.2f} m)")
        if min(p["width_m"], p["depth_m"]) <= 2 * R:
            w.append(f"panel '{p['name']}' ({p['width_m']} x {p['depth_m']} m) is not larger than the shell "
                     f"diameter {2 * R:.3f} m: the shell does not fit through it")
        lo, hi = ctx.cfg["bounds"]["n_att_per_panel"]
        if not lo <= p["n_att"] <= hi:
            w.append(f"panel '{p['name']}': n_att = {p['n_att']} outside bounds [{lo}, {hi}]")
    qual = ctx.cfg.get("tradeoff_scores", {})
    for name in ctx.cfg["shell"]["materials"]:
        for c, spec in ctx.cfg["tradeoff"]["criteria"].items():
            if spec["kind"] == "qualitative" and c not in qual.get(name, {}):
                w.append(f"trade-off score missing: '{name}' has no '{c}' score in WP4 qualitative_scores or "
                         f"WP5 material_scores (its trade-off total becomes nan)")
    ts, source = ctx.tank_set(), ctx.cfg["volume"]["source"]
    if source == "tanks":
        # 5.1: the sized tanks must fit inside the shell as solid bodies, not only by volume
        if ts and (not math.isclose(ts["R_m"], R) or ts["L_m"] > L + 1e-9):
            w.append(f"the tank set ({ts['label']}) needs R = {ts['R_m']:.3f} m, L >= {ts['L_m']:.2f} m "
                     f"and does not fit in the shell R = {R:.3f} m, L = {L:.2f} m")
    # separate tanks inside the shell must fit; not when the shell itself is the tank (volume.source)
    elif source != "propellant" and ctx.cfg["propellant_tanks"]["R_m"] >= R:
        w.append(f"tank radius {ctx.cfg['propellant_tanks']['R_m']} m does not fit in shell radius {R:.2f} m")
    # 5.1: the shell must enclose the required volume (all propellant, incl. margin / ullage)
    V_req, V_note = required_volume(ctx.cfg)
    V_in = math.pi * R ** 2 * L + caps_volume(R, ctx.cfg, pressurised)
    if source != "tanks" and V_in < V_req * (1 - 1e-9):
        w.append(f"shell volume {V_in:.3f} m3 < required {V_req:.3f} m3 ({V_note}): the propellant does not fit "
                 f"-> L >= {length_for_volume(R, V_req, ctx.cfg, pressurised):.2f} m at R = {R:.2f} m")
    lv = ctx.cfg["launcher"]
    if 2 * R > lv["fairing_diameter_m"]:
        w.append("shell diameter larger than the fairing")
    if L > lv["fairing_height_m"]:
        w.append("shell longer than the fairing")
    if not any(math.isclose(R, Ra, abs_tol=1e-6) for Ra in adapter_radii(ctx.cfg)):
        w.append(f"shell radius {R:.4f} m is not a launch adapter radius "
                 f"({', '.join(f'{Ra:.4f}' for Ra in adapter_radii(ctx.cfg))} m)")
    return w


def wp4_consistency(r: Result, ctx: Context) -> list[str]:
    """Compare the WP5 shell against the wall used for the exported WP4 fitting evaluation."""
    w = []
    wm, wt = ctx.wp4.get("wall_material"), ctx.wp4.get("wall_nominal_thickness_m")
    if wm and wm != r["material"]:
        w.append(f"WP4 assumes wall material {wm}, WP5 baseline shell is {r['material']}")
    if wt and abs(wt - r["t1_m"]) > 1e-4:
        w.append(f"WP4 assumes nominal wall {wt*1e3:.2f} mm, WP5 baseline shell t1 = {r['t1_m']*1e3:.2f} mm")
    if w:
        w.append("WP4 fitting margins are for the exported WP4 wall and were not recalculated for this WP5 shell")
    return w


def dry_mass_check(r: Result, ctx: Context) -> Optional[Result]:
    """Converged dry mass (total - propellant) against the WP2 dry mass, if given."""
    ref = ctx.cfg["mass_budget"].get("wp2_dry_mass_kg")
    if not ref:
        return None
    dry = r["m_total_kg"] - ctx.propellant_mass()
    return dict(wp5_dry_kg=dry, wp2_dry_kg=ref, diff_pct=(dry / ref - 1) * 100)


def check_bounds(r: Result, ctx: Context) -> dict[str, Result]:
    b = ctx.cfg["bounds"]
    return {k: dict(value=r[k], lo=b[k][0], hi=b[k][1], ok=b[k][0] <= r[k] <= b[k][1])
            for k in ("R_m", "L_m", "t1_m")}


# ======================================================================================
# 5.1 / 5.3 Geometry sweep at constant volume
# ======================================================================================

def has_caps(pressurised: bool, cfg: Config) -> bool:
    """5.2: end caps only close a pressurised shell. Unpressurised, the cylinder is open and
    flat-ended: it stands on the adapter ring and the decks / closing panels close it."""
    return pressurised and cfg["shell"]["end_caps"] == "hemispherical"


def cap_height(R: float, pressurised: bool, cfg: Config) -> float:
    """Height the two end caps add to the cylinder (one radius each for hemispheres, 0 if flat / none)."""
    return 2 * R if has_caps(pressurised, cfg) else 0.0


def caps_volume(R: float, cfg: Config, pressurised: bool) -> float:
    """Volume inside the two end caps that also holds propellant (pressurised hemispherical caps only)."""
    if not cfg["volume"].get("caps_hold_propellant", True):
        return 0.0
    return 4 / 3 * math.pi * R ** 3 if has_caps(pressurised, cfg) else 0.0


def required_volume(cfg: Config) -> tuple[float, str]:
    """Internal volume the central shell has to enclose [m^3] and where it comes from.
      source 'tanks'         : V = sum of the tank volumes (information only: the shell length
                               follows from the real tank layout, see wp5_tanks.py)
      source 'propellant'    : V = m_prop / rho x (1 + ullage)        (shell = propellant tank)
      source 'fixed'         : V = V_m3 x (1 + margin_fraction)        (tanks inside the shell)
      source 'current_shell' : V of the shell R_m, L_m in wp5_design.json"""
    v = cfg["volume"]
    if v["source"] == "tanks":
        fl = cfg["propellant_tanks"]["fluids"]
        return (sum(f["V_total_m3"] for f in fl.values()),
                "tanks: " + " + ".join(f"{n} {f['V_total_m3']:.4f}" for n, f in fl.items()) + " m3")
    if v["source"] == "fixed":
        mf = v.get("margin_fraction") or 0.0
        return (float(v["V_m3"]) * (1 + mf),
                f"tanks V_m3 = {v['V_m3']} m3 x (1 + {mf:.2f} margin)")
    if v["source"] == "current_shell":
        R, L = cfg["shell"]["R_m"], cfg["shell"]["L_m"]
        V = math.pi * R ** 2 * L + caps_volume(R, cfg, cfg["baseline"]["pressurised"])
        return V, f"current shell R = {R} m, L = {L} m"
    m = v["propellant_kg"] if v.get("propellant_kg") is not None else cfg["mass_budget"]["propellant_kg"]
    V = m / v["density_kgm3"] * (1 + v["ullage_fraction"])
    return V, (f"propellant {m:.1f} kg / {v['density_kgm3']:.0f} kg/m3 x "
               f"(1 + {v['ullage_fraction']:.2f} ullage)")


def adapter_radii(cfg: Config) -> list[float]:
    """5.1/5.3: the cylinder sits on the launch adapter's separation ring, so its radius is one of
    the adapter radii (Ariane 6 User's Manual, Issue 2 Rev 0, 5.1 and Table 5.4.1a)."""
    return [d / 2 for d in cfg["launcher"]["adapter_diameters_m"]]


def length_for_volume(R: float, V: float, cfg: Config, pressurised: bool) -> float:
    """Cylindrical length L so that pi R^2 L + cap volume = V (<= 0: the caps alone are too big)."""
    return (V - caps_volume(R, cfg, pressurised)) / (math.pi * R ** 2)


def _geometry_cfg(cfg: Config, R: float, L: float, tank_set: Optional[Result] = None) -> Config:
    """Copy of cfg with the shell set to (R, L) and, if given, the tank set selected; panel heights
    scaled with L if configured."""
    c2 = copy.deepcopy(cfg)
    if tank_set:
        c2["propellant_tanks"]["selected"] = copy.deepcopy(tank_set)
    L0 = cfg["shell"]["L_m"]
    if cfg["geometry_sweep"].get("scale_panels_with_L", True) and L > 0 and L0 > 0:
        for p in c2["transverse_panels"]["list"]:
            p["z_m"] *= L / L0
    c2["shell"]["R_m"], c2["shell"]["L_m"] = R, L
    return c2


def geometry_candidates(cfg: Config, R: float, pressurised: bool,
                        layouts: Optional[list[Result]] = None) -> list[tuple[float, Optional[Result]]]:
    """(L, tank set) options at radius R. Volume-based sources give one length. With source 'tanks'
    there is one option per tank set on the Pareto front: L = height of the tank stack."""
    if cfg["volume"]["source"] != "tanks":
        return [(length_for_volume(R, required_volume(cfg)[0], cfg, pressurised), None)]
    if layouts is None:
        layouts = wt.tank_layouts(Context(cfg), R)
    L_lo = cfg["bounds"]["L_m"][0]
    return [(max(ts["L_m"], L_lo), ts) for ts in layouts]


def geometry_rows(cfg: Config, R: float, p: bool, mats: Sequence[str],
                  candidates: list[tuple[float, Optional[Result]]]) -> list[Result]:
    """Full mass loop for one radius and pressure case: per material the best candidate (feasible
    first, then lowest objective)."""
    b, con, lv = cfg["bounds"], cfg["geometry_sweep"].get("constraints", {}), cfg["launcher"]
    obj = cfg["geometry_sweep"].get("objective", "m_struct_kg")
    if not candidates:
        return [dict(R_m=R, L_m=0.0, H_m=0.0, L_over_D=0.0, material=m, pressurised=p, feasible=False,
                     converged=False, problems=["no tank set fits inside this shell radius"]) for m in mats]
    found: dict[str, list[Result]] = {m: [] for m in mats}
    for L, ts in candidates:
        H = L + cap_height(R, p, cfg)
        geo = dict(R_m=R, L_m=L, H_m=H, L_over_D=L / (2 * R), tanks=ts["label"] if ts else None, tank_set=ts)
        if L <= 0:
            for m in mats:
                found[m].append(geo | dict(material=m, pressurised=p, feasible=False, converged=False,
                                           problems=["end caps alone are larger than the required volume"]))
            continue
        ctx = Context(_geometry_cfg(cfg, R, L, ts))
        checks = [x for x in validate(R, L, ctx, p) if "trade-off score" not in x]
        problems = [x for x in checks if "fairing" not in x]              # fairing checked below
        for key, val in (("R_m", R), ("L_m", L)):
            if not b[key][0] <= val <= b[key][1]:
                problems.append(f"{key} = {val:.3f} outside bounds {b[key]}")
        if 2 * R > lv["fairing_diameter_m"]:
            problems.append("diameter larger than the fairing")
        if H > lv["fairing_height_m"]:
            problems.append(f"total height {H:.2f} m larger than the fairing")
        if con.get("H_min_m") is not None and H < con["H_min_m"]:
            problems.append(f"total height {H:.2f} m < H_min {con['H_min_m']} m")
        if con.get("H_max_m") is not None and H > con["H_max_m"]:
            problems.append(f"total height {H:.2f} m > H_max {con['H_max_m']} m")
        if con.get("L_over_D_min") is not None and L / (2 * R) < con["L_over_D_min"]:
            problems.append(f"L/D = {L/(2*R):.2f} < {con['L_over_D_min']}")
        if con.get("L_over_D_max") is not None and L / (2 * R) > con["L_over_D_max"]:
            problems.append(f"L/D = {L/(2*R):.2f} > {con['L_over_D_max']}")
        for m in mats:
            try:
                r = converge(m, p, ctx, R, L)
            except RuntimeError as e:                          # e.g. no bracket / thickness found
                found[m].append(geo | dict(material=m, pressurised=p, feasible=False, converged=False,
                                           problems=problems + [str(e)]))
                continue
            bk = r["buckling"]
            ms_min = min(bk["MS_euler"], bk["MS_shell"], bk.get("MS_pressure", math.inf))
            found[m].append(geo | dict(
                material=m, pressurised=p, t1_m=r["t1_m"], driver=r["driver"],
                sig_Pa=bk["sig"], sig_cr_euler_Pa=bk["sig_cr_euler"], sig_cr_shell_Pa=bk["sig_cr_shell"],
                MS_euler=bk["MS_euler"], MS_shell=bk["MS_shell"], MS_pressure=bk.get("MS_pressure", math.inf),
                m_shell_kg=r["masses_kg"]["shell"], m_caps_kg=r["masses_kg"]["caps"],
                m_struct_kg=r["m_struct_kg"], m_tanks_kg=r["m_tanks_kg"],
                m_struct_tanks_kg=r["m_struct_tanks_kg"], m_total_kg=r["m_total_kg"], converged=r["converged"],
                feasible=r["converged"] and ms_min >= -1e-9 and not problems,   # tol: t = t_pressure gives MS = 0 +- round-off
                problems=problems))
    return [min(found[m], key=lambda r: (not r["feasible"], r.get(obj, math.inf))) for m in mats]


def sweep_geometry(cfg: Config) -> Result:
    """Every launch adapter radius (adapter_radii) for every shell.materials entry (the trade-off
    candidates) and pressure case listed. The length comes from the required volume or, with
    volume.source = 'tanks', from the tank layouts that fit inside that radius (wp5_tanks): then
    the number, shape and size of the tanks are optimised together with the shell. Only a pressurised
    shell has end caps, so H (and L for the volume sources) depends on the pressure case. Each geometry
    runs the full mass loop. It is feasible when it converges with all margins >= 0, R, L and t1 lie
    inside 'bounds' (size_shell only searches t1 inside them) and it passes the geometric checks;
    the best one per case has the lowest 'objective'."""
    gs = cfg["geometry_sweep"]
    V, V_note = required_volume(cfg)
    mats = cfg["shell"]["materials"]                          # same candidates as the trade-off
    press = gs.get("pressurised") or [cfg["baseline"]["pressurised"]]
    rows = []
    for R in adapter_radii(cfg):
        layouts = wt.tank_layouts(Context(cfg), R) if cfg["volume"]["source"] == "tanks" else None
        for p in press:                       # caps (height, volume) exist only when pressurised
            rows += geometry_rows(cfg, R, p, mats, geometry_candidates(cfg, R, p, layouts))
    obj = gs.get("objective", "m_struct_kg")
    best = {}
    for m in mats:
        for p in press:
            ok = [r for r in rows if r["material"] == m and r["pressurised"] == p and r["feasible"]]
            if ok:   # lowest objective; tie -> larger smallest buckling margin
                best[(m, p)] = min(ok, key=lambda r: (round(r[obj], 6), -min(r["MS_euler"], r["MS_shell"])))
    bl = cfg["baseline"]
    return dict(V_m3=V, V_note=V_note, objective=obj, rows=rows, best=best,
                best_baseline=best.get((bl["material"], bl["pressurised"])))


# ======================================================================================
# 5.1 Propellant tanks inside the shell (sizing and packing in wp5_tanks.py)
# ======================================================================================

def design_with_tanks(cfg: Config) -> Result:
    """Tank set and length for the design radius shell.R_m, baseline material and pressure case.
    layout.size_shell_length = true: L follows from the tanks (lightest shell + tanks). false: L stays
    shell.L_m and the lightest tank set that fits inside it is used."""
    s, bl = cfg["shell"], cfg["baseline"]
    R = s["R_m"]
    cand = geometry_candidates(cfg, R, bl["pressurised"])
    if not cfg["propellant_tanks"]["layout"]["size_shell_length"]:
        cand = [(s["L_m"], ts) for L, ts in cand if L <= s["L_m"] + 1e-9]
    row = geometry_rows(cfg, R, bl["pressurised"], [bl["material"]], cand)[0]
    if not row.get("tank_set"):
        sys.exit(f"No tank set fits inside the shell R = {R} m, L = {s['L_m']} m: choose another adapter radius, "
                 f"a longer shell, or set propellant_tanks.layout.size_shell_length = true")
    return row


def compare_tank_options(cfg: Config) -> list[Result]:
    """For the design radius and baseline case: the lightest complete design that uses each
    fluid x number of tanks x shape (the other fluids stay free). None = does not fit."""
    ctx, bl, R = Context(cfg), cfg["baseline"], cfg["shell"]["R_m"]
    options = wt.tank_options(ctx)
    tiers = wt.tier_entries(options, R, ctx)
    rows = []
    for f, opts in options.items():
        for n, shape in dict.fromkeys((o["n"], o["shape"]) for o in opts):
            alone = min((o for o in opts if (o["n"], o["shape"]) == (n, shape)), key=lambda o: o["m_all_kg"])
            sets = wt.layouts_from_tiers(tiers, R, ctx, keep=(f, n, shape))
            row = geometry_rows(cfg, R, bl["pressurised"], [bl["material"]],
                                geometry_candidates(cfg, R, bl["pressurised"], sets))[0] if sets else None
            rows.append(dict(fluid=f, n=n, shape=shape, lightest=alone, design=row))
    return rows


def write_tanks_csv(cfg: Config, path: str) -> None:
    """Every sized tank option (one row per fluid x n_tanks x r_ratio)."""
    cols = ["fluid", "n", "shape", "r_ratio", "V_m3", "r_in_m", "L_cyl_m", "t_dome_m", "t_cyl_m", "r_out_m",
            "H_out_m", "m_tank_kg", "m_all_kg", "m_loaded_kg", "driver", "MS_min", "p_launch_needed_Pa"]
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        ms = None
        for opts in wt.tank_options(Context(cfg)).values():
            for o in opts:
                if ms is None:
                    ms = list(o["MS"])
                    wr.writerow(cols + [f"MS {k}" for k in ms])
                vals = [o[c] for c in cols] + [o["MS"][k] for k in ms]
                wr.writerow([round(v, 6) if isinstance(v, float) and math.isfinite(v) else v for v in vals])


def write_geometry_csv(geometry: Result, path: str) -> None:
    cols = ["material", "pressurised", "R_m", "L_m", "H_m", "L_over_D", "t1_m", "driver", "MS_euler",
            "MS_shell", "MS_pressure", "m_shell_kg", "m_caps_kg", "m_struct_kg", "m_tanks_kg",
            "m_struct_tanks_kg", "m_total_kg", "feasible", "tanks"]
    with open(path, "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(cols + ["problems"])
        for r in geometry["rows"]:
            vals = [r.get(c) for c in cols]
            vals = [round(v, 5) if isinstance(v, float) and math.isfinite(v) else v for v in vals]
            wr.writerow(vals + ["; ".join(r["problems"])])


def apply_geometry(cfg: Config, R: float, L: float, tank_set: Optional[Result] = None) -> None:
    """Make (R, L) and the tank set the design (panel heights scaled with L, as in the sweep)."""
    c2 = _geometry_cfg(cfg, R, L, tank_set)
    if tank_set:
        cfg["propellant_tanks"]["selected"] = c2["propellant_tanks"]["selected"]
    cfg["shell"]["R_m"], cfg["shell"]["L_m"] = R, L
    cfg["transverse_panels"]["list"] = c2["transverse_panels"]["list"]


def sensitivity(cfg: Config) -> list[Result]:
    """+-delta on every listed parameter. Result = structure mass, plus the tank mass when the tanks are
    sized by WP5. The tank set keeps its layout and is sized again; for a 'propellant_tanks.' parameter
    the layout is chosen again too, because the parameter decides what fits."""
    s, bl = cfg["sensitivity"], cfg["baseline"]
    sized = cfg["volume"]["source"] == "tanks"

    def mass(c: Config, path: str = "") -> float:
        if sized and path.startswith("propellant_tanks."):
            return design_with_tanks(c).get("m_struct_tanks_kg", math.nan)
        ctx = Context(c)
        wt.resize_tanks(ctx)
        return converge(bl["material"], bl["pressurised"], ctx)["m_struct_tanks_kg" if sized else "m_struct_kg"]

    base = mass(cfg)
    rows = []
    for path in s["parameters"]:
        out = []
        if path.startswith("propellant_tanks.") and not sized:
            continue
        for f in (1 - s["delta_fraction"], 1 + s["delta_fraction"]):
            c2 = copy.deepcopy(cfg)
            set_path(c2, path, get_path(cfg, path) * f)
            out.append(mass(c2, path))
        rows.append(dict(parameter=path, base_kg=base, low_kg=out[0], high_kg=out[1],
                         low_pct=(out[0] / base - 1) * 100, high_pct=(out[1] / base - 1) * 100))
    return rows


def tradeoff(results: list[Result], ctx: Context) -> list[Result]:
    """Same scoring scheme as wp4_tool.tradeoff (linear 1-5 mapping, weighted sum)."""
    tc = ctx.cfg["tradeoff"]
    crit = tc["criteria"]
    qual = ctx.cfg.get("tradeoff_scores", {})
    rs = [r for r in results if r["pressurised"] == tc["pressurised"]]
    rows = []
    for r in rs:
        scores, raw = {}, {}
        for c, spec in crit.items():
            if spec["kind"] == "quantitative":
                vals = [x[spec["key"]] for x in rs]
                lo, hi = min(vals), max(vals)
                v = r[spec["key"]]
                frac = 0.0 if hi - lo < 1e-15 else (v - lo) / (hi - lo)
                scores[c] = 5 - 4 * frac if spec["better"] == "lower" else 1 + 4 * frac
                raw[c] = v
            else:
                scores[c] = raw[c] = qual.get(r["material"], {}).get(c, float("nan"))
        total = sum(crit[c]["weight"] * scores[c] for c in crit)
        rows.append(dict(material=r["material"], raw=raw, scores=scores, weighted_total=total))
    rows.sort(key=lambda x: -x["weighted_total"] if np.isfinite(x["weighted_total"]) else 0)
    return rows


def write_tank_options_csv(rows: list[Result], path: str) -> None:
    """One row per fluid x number of tanks x shape: lightest complete design that uses it."""
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["fluid", "n", "shape", "lightest_tanks_kg", "fits", "best_design_m_struct_tanks_kg", "r_ratio",
                     "shell_L_m", "tank_set"])
        for r in rows:
            d = r["design"]
            fits = bool(d and d["feasible"])
            wr.writerow([r["fluid"], r["n"], r["shape"], round(r["lightest"]["m_all_kg"], 3), fits] + (
                [round(d["m_struct_tanks_kg"], 3), d["tank_set"]["tanks"][r["fluid"]]["r_ratio"], round(d["L_m"], 4),
                 d["tanks"]] if fits else [""] * 4))


# ======================================================================================
# Output: console summary and JSON
# ======================================================================================

def all_warnings(res: Result) -> list[str]:
    return res["load_warnings"] + res["validation"] + res["wp4_consistency"]


def print_summary(res: Result, ctx: Context) -> None:
    w4 = ctx.wp4
    base = res["baseline"]
    print(f"\nWP4 link: {w4['source']} | n_axial {ctx.n_axial:.2f} g, n_lateral {ctx.n_lateral:.2f} g | "
          f"SF joints {ctx.SF:.3f}, buckling {ctx.SF_buckling:.3f} | fitting {w4['mass_per_fitting_kg']*1e3:.1f} g, "
          f"resultant {w4['resultant_N']:.0f} N")
    for w in all_warnings(res):
        print(f"  WARNING: {w}")
    print(f"\nFixed (non-WP5) mass {res['fixed_mass_kg']:.1f} kg | sandwich {res['sandwich_kg_m2']:.3f} kg/m2 | "
          f"tank attachments: {res['tank_best']['n_total']} x max {res['tank_best']['m_one_kg']*1e3:.1f} g, "
          f"{res['tank_best']['m_all_kg']:.2f} kg in total")
    if res.get("tanks"):
        ts, fit = res["tanks"]["set"], res["tanks"]["fit"]
        print(f"\nPropellant tanks inside the shell (R = {ctx.cfg['shell']['R_m']:.3f} m, L = {ctx.cfg['shell']['L_m']:.3f} m): "
              f"{ts['m_tanks_kg']:.2f} kg, wall clearance {fit['wall_m']*1e3:.1f} mm, {'fits' if fit['ok'] else 'DOES NOT FIT'}")
        for f, o in ts["tanks"].items():
            t = f"{o['t_dome_m']*1e3:.1f}" + (f" (dome) / {o['t_cyl_m']*1e3:.1f} (cyl)" if o["L_cyl_m"] else "")
            print(f"  {f:<5} {o['n']} x {o['shape']:<9} D = {2*o['r_out_m']:.3f} m, H = {o['H_out_m']:.3f} m, t = {t} mm, "
                  f"{o['m_tank_kg']:.2f} kg each, min MS {o['MS_min']:+.3f} ({o['driver']})")
    print(f"\n  {'material':<13}{'5bar':>5}{'t1[mm]':>8}{'driver':>15}{'MS Euler':>10}{'MS shell':>10}"
          f"{'m_str[kg]':>11}{'m_tot[kg]':>11}")
    for r in res["designs"]:
        b = r["buckling"]
        tag = "  <- baseline" if r is base else ""
        print(f"  {r['material']:<13}{'yes' if r['pressurised'] else 'no':>5}{r['t1_m']*1e3:>8.2f}{r['driver']:>15}"
              f"{b['MS_euler']:>10.1f}{b['MS_shell']:>10.3f}{r['m_struct_kg']:>11.2f}{r['m_total_kg']:>11.1f}{tag}")
    g = res.get("geometry")
    if g:
        print("\nGeometry sweep around the sized tanks:" if res.get("tanks") else
              f"\nGeometry sweep at V = {g['V_m3']:.3f} m3 ({g['V_note']}):")
        for (m, p), r in g["best"].items():
            print(f"  best {m:<13} {'5 bar' if p else 'no pres.':<8} R = {r['R_m']:.3f} m, L = {r['L_m']:.3f} m, "
                  f"H = {r['H_m']:.3f} m, t1 = {r['t1_m']*1e3:.2f} mm ({r['driver']}), m_struct = {r['m_struct_kg']:.2f} kg"
                  + (f", with tanks {r['m_struct_tanks_kg']:.2f} kg ({r['tanks']})" if res.get("tanks") else ""))
        if not g["best"]:
            print("  no feasible geometry in the range - see geometry_sweep.csv")
        if g.get("applied"):
            print(f"  -> design geometry set to R = {g['applied']['R_m']:.3f} m, L = {g['applied']['L_m']:.3f} m")
    print("\nTrade-off (weighted total, higher = better):")
    for r in res["tradeoff"]:
        print(f"  {r['material']:13s} {r['weighted_total']:.2f}")
    print(f"\nSensitivity of baseline structure {'+ tank ' if res.get('tanks') else ''}mass ({base['material']}):")
    for r in res["sensitivity"]:
        print(f"  {r['parameter']:<45}{r['low_pct']:+7.2f} %{r['high_pct']:+8.2f} %")

        
def json_safe(o: Any) -> Any:
    if isinstance(o, dict):
        return {k: json_safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return json_safe(o.tolist())
    return o


# ======================================================================================
# Main
# ======================================================================================

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="AE2111-I WP5 main structural shell")
    ap.add_argument("config", nargs="?",
                    default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "wp5_design.json"))
    ap.add_argument("--out", help="output directory (overrides analysis_options.output_dir)")
    a = ap.parse_args(argv)

    cfg = load_config(a.config)
    ctx = Context(cfg)
    out_dir = a.out or os.path.join(cfg["base_dir"], cfg["analysis_options"].get("output_dir", "results"))
    os.makedirs(out_dir, exist_ok=True)
    s = cfg["shell"]
    bl = cfg["baseline"]

    # 5.1/5.3 geometry sweep first: with use_best_geometry it decides R and L for everything below
    geometry = None
    if cfg["geometry_sweep"]["enabled"]:
        print("Geometry sweep ..." + (" (tanks re-optimised for every radius)" if cfg["volume"]["source"] == "tanks" else ""))
        geometry = sweep_geometry(cfg)
        bb = geometry["best_baseline"]
        if cfg["geometry_sweep"].get("use_best_geometry") and bb:
            apply_geometry(cfg, bb["R_m"], bb["L_m"], bb.get("tank_set"))
            geometry["applied"] = dict(R_m=bb["R_m"], L_m=bb["L_m"])

    # 5.1 propellant tanks: choose the tank set (and L) for the design radius, then compare the options
    tank_rows = None
    if cfg["volume"]["source"] == "tanks":
        if not ctx.tank_set():
            row = design_with_tanks(cfg)
            apply_geometry(cfg, row["R_m"], row["L_m"], row["tank_set"])
        print("Comparing sphere / cylinder and 1-3 tanks per fluid ...")
        tank_rows = compare_tank_options(cfg)

    res: Result = dict(load_warnings=cfg["load_warnings"], wp4=ctx.wp4,
                       SF=dict(DLL=ctx.DLL, joints=ctx.SF, buckling=ctx.SF_buckling, pressure=ctx.SF_pressure),
                       launch=dict(n_axial_g=ctx.n_axial, n_lateral_g=ctx.n_lateral))
    res["validation"] = validate(s["R_m"], s["L_m"], ctx)
    res["fixed_mass_kg"] = ctx.fixed_mass()
    res["sandwich_kg_m2"] = sandwich_mass_per_m2(ctx)
    res["panel_masses"] = panel_masses(s["R_m"], ctx)
    res["tank_best"], res["tank_rows"] = tank_attachments(ctx)

    print("Converging every material, with and without pressure ...")
    results = [converge(name, p, ctx) for name in s["materials"] for p in (True, False)]
    res["designs"] = results
    res["validation"] += [f"{r['material']} ({'5 bar' if r['pressurised'] else 'no pressure'}): mass loop "
                          f"did NOT converge in {len(r['history'])} iterations" for r in results if not r["converged"]]
    base = next(r for r in results if r["material"] == bl["material"] and r["pressurised"] == bl["pressurised"])
    res["baseline"] = base
    print("Checking the WP5 baseline shell against the saved WP4 fitting evaluation ...")
    res["wp4_consistency"] = wp4_consistency(base, ctx)
    if tank_rows:
        ts = ctx.tank_set()
        fit = wt.fit_check(ts, base["t1_m"], s["L_m"], ctx)
        res["tanks"] = dict(set=ts, options=tank_rows, fit=fit, factors=wt.launch_factors(ctx))
        if not fit["ok"]:
            res["validation"].append("the tanks do NOT fit inside the sized shell - check propellant_tanks.layout")
        bad = [f for f, o in ts["tanks"].items() if o["MS_min"] < -1e-9]
        if bad:
            res["validation"].append(f"tank margins of safety below 0: {', '.join(bad)}")
        write_tanks_csv(cfg, os.path.join(out_dir, "tanks.csv"))
        write_tank_options_csv(tank_rows, os.path.join(out_dir, "tank_options.csv"))
    res["dry_mass"] = dry_mass_check(base, ctx)
    res["bounds"] = check_bounds(base, ctx)
    res["tradeoff"] = tradeoff(results, ctx)
    res["geometry"] = geometry
    print("Sensitivity analysis ...")
    res["sensitivity"] = sensitivity(cfg)

    with open(os.path.join(out_dir, "materials.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["material", "pressurised", "t1_mm", "driver", "MS_pressure", "MS_euler", "MS_shell",
                     "m_struct_kg", "m_total_kg", "cte_mismatch_lug_1e-6_K", "converged"])
        for r in results:
            b = r["buckling"]
            wr.writerow([r["material"], r["pressurised"], round(r["t1_m"] * 1e3, 3), r["driver"],
                         round(b["MS_pressure"], 3), round(b["MS_euler"], 3), round(b["MS_shell"], 4),
                         round(r["m_struct_kg"], 3), round(r["m_total_kg"], 2), round(r["cte_mismatch_lug"], 2),
                         r["converged"]])
    slim = copy.deepcopy(res)
    for r in slim["designs"]:
        r["loads"] = {k: v for k, v in r["loads"].items() if k not in ("panels", "closing")}
    slim["baseline"] = {k: v for k, v in res["baseline"].items() if k != "history"}
    if geometry:
        slim["geometry"] = dict(geometry, best={f"{m} | {'5 bar' if p else 'no pressure'}": r
                                                for (m, p), r in geometry["best"].items()})
        write_geometry_csv(geometry, os.path.join(out_dir, "geometry_sweep.csv"))
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf8") as f:
        json.dump(json_safe(slim), f, indent=2)
    print_summary(res, ctx)
    print(f"\nOutputs written to {os.path.abspath(out_dir)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
