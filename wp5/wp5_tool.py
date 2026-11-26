"""
AE2111-I WP5 - main structural shell (same structure as wp4/wp4_tool.py)

  5.2   shell thickness t1 from the 5 bar internal pressure + end caps
  5.3   Euler column buckling (eq. 4.1) and shell buckling (eq. 4.2-4.4),
        with and without pressure; effect of pressure; radius sweep
  5.4   sandwich panel mass, tank attachments scaled from the WP4 fitting
  5.5   loads per L-attachment, L-bracket + bolt sizing (yield, bearing,
        pull-through, same checks as WP4), loads into the shell Bx, By, Bz
  5.6   mass loop until convergence, bounds check, sensitivity analysis,
        material trade-off
  5.7   penetration depth + impact probability from an ORDEM/MASTER flux file

Every input lives in wp5_design.json. Shared data (materials, fasteners,
safety factors, launch loads, solar array mass, WP4 fitting mass) is read from
the WP4 files, see wp5_config.py.

Run:  python wp5_tool.py [wp5_design.json] [--out DIR] [--no-plots]
Outputs (analysis_options.output_dir): report_wp5.md, summary.json,
materials.csv and figures.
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
    """Thinnest t1 passing pressure strength, minimum gauge and both buckling checks.
    Returns (t1, buckling result, driving constraint)."""
    s = ctx.cfg["shell"]
    dp = (s["p_internal_Pa"] - s["p_atm_Pa"]) if pressurised else 0.0   # smallest stabilising dp: lift-off
    t_p = t_pressure(R, m, ctx) if pressurised else 0.0
    t0 = max(t_p, s["t_min_gauge_m"])
    for t in np.arange(t0, 0.05, s["t_step_m"]):
        b = buckling_check(R, t, L, F_comp, M_bend, dp, m, ctx)
        if b["MS_euler"] >= 0 and b["MS_shell"] >= 0:
            if t > t0 + 1e-12:
                driver = "buckling"
            elif t_p >= s["t_min_gauge_m"]:
                driver = "pressure"
            else:
                driver = "minimum gauge"
            b["MS_pressure"] = (ctx.strength(m) / (ctx.SF_pressure * s["p_internal_Pa"] * R / t) - 1
                                if pressurised else math.inf)
            return float(t), b, driver
    raise RuntimeError("no shell thickness found below 50 mm")


# ======================================================================================
# 5.4 Sandwich panels and tank attachments
# ======================================================================================

def sandwich_mass_per_m2(ctx: Context) -> float:
    s = ctx.cfg["sandwich"]
    faces = 2 * s["n_layers_per_face"] * s["t_layer_m"] * s["rho_fabric"]
    return faces + s["t_core_m"] * s["rho_core"]


def panel_masses(R: float, ctx: Context) -> tuple[dict[str, float], dict[str, float]]:
    q = sandwich_mass_per_m2(ctx)
    trans = {p["name"]: q * math.pi * R ** 2 * (1 - p["cutout_fraction"]) for p in ctx.panels()}
    closing = {c["name"]: q * c["area_m2"] for c in ctx.cfg["closing_panels"]["list"]}
    return trans, closing


def tank_attachments(ctx: Context) -> tuple[Result, list[Result]]:
    """Brief 5.4 steps 1-5 (limit loads on both sides of the ratio)."""
    ta = ctx.cfg["tank_attachments"]
    t = ctx.cfg["propellant_tanks"]
    F_wp4 = ctx.wp4["resultant_N"]                                          # step 1
    m_tank = t["n_tanks"] * t["mass_each_kg"] + ctx.cfg["mass_budget"]["propellant_kg"]
    F_total = m_tank * g0 * math.hypot(ctx.n_axial, ctx.n_lateral)
    rows = []
    for n in ta["n_options"]:
        F_att = F_total / n                                                 # step 2
        ratio = F_wp4 / F_att if ta["use_brief_ratio_literally"] else F_att / F_wp4   # step 3
        m_one = max(ctx.wp4["mass_per_fitting_kg"] * ratio, ta["min_mass_per_attachment_kg"])  # step 4
        m_one += ta["fixed_mass_per_attachment_kg"]
        rows.append(dict(n=n, F_att_N=F_att, ratio=ratio, m_one_kg=m_one, m_all_kg=n * m_one))  # step 5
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


def size_L_bracket(F_vec: Sequence[float], t_wall: float, wall: Material, ctx: Context) -> Result:
    """Lightest L-bracket (+ bolts + local wall doubler) for a limit load F_vec = (Fx, Fy, Fz),
    WP5 frame (y = radial, pulling the bracket off the shell wall).

    Model (document as an assumption):
      in-plane load F_ip = sqrt(Fx^2 + Fz^2) acts on the panel leg at leg_length from
      the bolt line -> bending at the corner: sigma = 6 F_ip a / (b t^2) + Fy / (b t)
      bolt shear (bearing) = F_ip / n_bolts
      bolt tension (pull-through) = Fy / n + prying F_ip a / (n * bolt_arm)
    All checks use the WP4 load factor ctx.SF. If the shell wall fails, the wall is
    locally thickened (doubler) like WP4 'wall_local'.
    """
    la = ctx.cfg["l_attachments"]
    lr = la["local_reinforcement"]
    bm, fm = ctx.mats[la["material"]], ctx.mats[la["fastener_material"]]
    Fx, Fy, Fz = (abs(f) for f in F_vec)
    F_ip = math.hypot(Fx, Fz)
    a = la["leg_length_m"]
    walls = [t_wall]
    if lr["enabled"]:
        walls += [w for w in expand({"min": t_wall + lr["step_m"], "max": lr["max_m"], "step": lr["step_m"]})]
    best: Optional[Result] = None
    for nb in expand(la["n_bolts_per_leg"]):
        P_bear = F_ip / nb
        P_pull = Fy / nb + F_ip * a / (nb * la["bolt_arm_m"])
        for size in la["fastener_sizes"]:
            fd = fastener_dims(size, ctx)
            d, hole = fd["d"], fd["hole"]
            # thinnest wall (nominal or locally reinforced) that passes under this bolt
            tw = None
            for t_try in walls:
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
                for t in expand(la["t_m"]):
                    sig = ctx.SF * (6 * F_ip * a / (b * t ** 2) + Fy / (b * t))
                    MS_bend = ctx.strength(bm) / sig - 1
                    MS_bb = ctx.F_bry(bm) / (ctx.SF * P_bear / (d * t)) - 1
                    MS_pb = pull_through_MS(P_pull, t, fd["Dfo_head"], hole, bm, ctx)
                    if min(MS_bend, MS_bb, MS_pb) < 0:
                        continue
                    m_br = 2 * a * b * t * bm["density"]
                    m_b = 2 * nb * fastener_mass(fd, t + tw, fm)
                    pad = (b + lr["pad_margin_m"]) * (a + lr["pad_margin_m"])
                    m_pad = (tw - t_wall) * pad * wall["density"]
                    total = m_br + m_b + m_pad
                    if best is None or total < best["mass_kg"]:
                        best = dict(size=size, n_bolts_per_leg=nb, b_m=b, t_m=t, t_wall_local_m=tw,
                                    mass_kg=total, bracket_kg=m_br, bolts_kg=m_b, doubler_kg=m_pad,
                                    MS_bend=MS_bend, MS_bear_bracket=MS_bb, MS_pull_bracket=MS_pb,
                                    MS_bear_wall=MS_bw, MS_pull_wall=MS_pw)
                    break                                       # thicker t only adds mass
    if best is None:
        raise RuntimeError(f"no L-bracket found for F = {F_vec} N on a {t_wall*1e3:.2f} mm wall "
                           f"- widen l_attachments ranges, fastener_sizes or local_reinforcement.max_m")
    return best


def shell_loads(R: float, L: float, t_wall: float, wall: Material, ctx: Context) -> Result:
    """Brief Fig. 5.4: masses -> force per attachment -> bracket sizing -> bracket mass
    -> loads into the shell (limit loads; factors are applied inside the checks)."""
    na, nl = ctx.n_axial * g0, ctx.n_lateral * g0
    trans, closing = panel_masses(R, ctx)
    on_panel = dict(trans)
    for c in ctx.components():
        on_panel[c["panel"]] += c["mass_kg"]

    cp = ctx.cfg["closing_panels"]
    m_brackets = 0.0
    closing_rows = []
    for c in cp["list"]:
        m_c, n = closing[c["name"]], cp["n_att_each"]
        br = size_L_bracket((nl * m_c / n, nl * m_c / n, na * m_c / n), t_wall, wall, ctx)
        m_brackets += n * br["mass_kg"]
        closing_rows.append(dict(name=c["name"], mass_kg=m_c, n_att=n, bracket=br))
        for p in c["carried_by"]:
            on_panel[p] += (m_c + n * br["mass_kg"]) / len(c["carried_by"])

    Bx = By = Bz = M_base = 0.0
    panel_rows = []
    for p in ctx.panels():
        m_p, n = on_panel[p["name"]], p["n_att"]
        F = (nl * m_p / n, nl * m_p / n, na * m_p / n)
        br = size_L_bracket(F, t_wall, wall, ctx)
        m_tot = m_p + n * br["mass_kg"]
        m_brackets += n * br["mass_kg"]
        Bx += nl * m_tot
        By += nl * m_tot
        Bz += na * m_tot
        M_base += nl * m_tot * p["z_m"]
        panel_rows.append(dict(name=p["name"], mass_kg=m_p, n_att=n, F_att_N=F, bracket=br))

    # tanks and solar arrays/RTG load the shell directly (assumed at mid-length)
    t = ctx.cfg["propellant_tanks"]
    m_direct = t["n_tanks"] * t["mass_each_kg"] + ctx.cfg["mass_budget"]["propellant_kg"] + ctx.solar_mass_total()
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
    converged = False
    for it in range(1, cv["max_iterations"] + 1):
        m_total = m_fixed + m_struct
        F_comp = sl["Bz_N"] if (s["compressive_load"] == "Bz" and sl) else ctx.n_axial * g0 * m_total
        M_bend = sl["M_base_Nm"] if (sl and s["include_lateral_bending"]) else 0.0
        t1, buck, driver = size_shell(R, L, F_comp, M_bend, pressurised, m, ctx)
        m_shell = 2 * math.pi * R * L * t1 * m["density"]
        m_caps, t_cap = end_caps(R, m, ctx) if pressurised else (0.0, 0.0)
        sl = shell_loads(R, L, t1, m, ctx)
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
                n_tank_att=tank_best["n"], m_struct_kg=m_struct, m_total_kg=m_fixed + m_struct,
                loads=sl, history=history)


def validate(R: float, L: float, ctx: Context) -> list[str]:
    """Consistency checks between the work packages."""
    w = []
    names = {p["name"] for p in ctx.panels()}
    for c in ctx.components():
        if c["panel"] not in names:
            w.append(f"component '{c['name']}' sits on unknown panel '{c['panel']}'")
    for c in ctx.cfg["closing_panels"]["list"]:
        w += [f"closing panel '{c['name']}' carried by unknown '{n}'" for n in c["carried_by"] if n not in names]
    for p in ctx.panels():
        if not 0 <= p["z_m"] <= L:
            w.append(f"panel '{p['name']}' at z = {p['z_m']} m is outside the shell (L = {L:.2f} m)")
        lo, hi = ctx.cfg["bounds"]["n_att_per_panel"]
        if not lo <= p["n_att"] <= hi:
            w.append(f"panel '{p['name']}': n_att = {p['n_att']} outside bounds [{lo}, {hi}]")
    if ctx.cfg["propellant_tanks"]["R_m"] >= R:
        w.append(f"tank radius {ctx.cfg['propellant_tanks']['R_m']} m does not fit in shell radius {R:.2f} m")
    lv = ctx.cfg["launcher"]
    if 2 * R > lv["fairing_diameter_m"]:
        w.append("shell diameter larger than the fairing")
    if L > lv["fairing_height_m"]:
        w.append("shell longer than the fairing")
    if abs(2 * R - lv["adapter_diameter_m"]) / lv["adapter_diameter_m"] > 0.25:
        w.append(f"shell diameter {2*R:.2f} m differs > 25 % from the launch adapter "
                 f"({lv['adapter_diameter_m']} m): a conical adapter / transition ring is needed")
    return w


def wp4_consistency(r: Result, ctx: Context) -> list[str]:
    """WP4 assumed a wall material and thickness: that wall IS this shell."""
    w = []
    wm, wt = ctx.wp4.get("wall_material"), ctx.wp4.get("wall_nominal_thickness_m")
    if wm and wm != r["material"]:
        w.append(f"WP4 assumes wall material {wm}, WP5 shell is {r['material']} -> align and rerun WP4")
    if wt and abs(wt - r["t1_m"]) > 1e-4:
        w.append(f"WP4 assumes nominal wall {wt*1e3:.2f} mm, WP5 shell t1 = {r['t1_m']*1e3:.2f} mm "
                 f"-> update wall.nominal_thickness_m in WP4 and rerun")
    return w


def check_bounds(r: Result, ctx: Context) -> dict[str, Result]:
    b = ctx.cfg["bounds"]
    return {k: dict(value=r[k], lo=b[k][0], hi=b[k][1], ok=b[k][0] <= r[k] <= b[k][1])
            for k in ("R_m", "L_m", "t1_m")}


def sweep_radius(ctx: Context) -> list[Result]:
    sw = ctx.cfg["radius_sweep"]
    s = ctx.cfg["shell"]
    V = math.pi * s["R_m"] ** 2 * s["L_m"]
    rows = []
    for R in expand(sw["R_m"]):
        L = V / (math.pi * R ** 2) if sw["keep_internal_volume"] else s["L_m"]
        if ctx.cfg["propellant_tanks"]["R_m"] >= R:
            continue
        r = converge(sw["material"], sw["pressurised"], ctx, R, L)
        rows.append(dict(R_m=R, L_m=L, t1_m=r["t1_m"], m_struct_kg=r["m_struct_kg"], driver=r["driver"],
                         MS_shell=r["buckling"]["MS_shell"], fits=not [x for x in validate(R, L, ctx) if "outside" in x]))
    return rows


def sensitivity(cfg: Config) -> list[Result]:
    s = cfg["sensitivity"]
    base = converge(s["material"], s["pressurised"], Context(cfg))["m_struct_kg"]
    rows = []
    for path in s["parameters"]:
        out = []
        for f in (1 - s["delta_fraction"], 1 + s["delta_fraction"]):
            c2 = copy.deepcopy(cfg)
            set_path(c2, path, get_path(cfg, path) * f)
            out.append(converge(s["material"], s["pressurised"], Context(c2))["m_struct_kg"])
        rows.append(dict(parameter=path, base_kg=base, low_kg=out[0], high_kg=out[1],
                         low_pct=(out[0] / base - 1) * 100, high_pct=(out[1] / base - 1) * 100))
    return rows


def tradeoff(results: list[Result], ctx: Context) -> list[Result]:
    """Same scoring scheme as wp4_tool.tradeoff (linear 1-5 mapping, weighted sum)."""
    tc = ctx.cfg["tradeoff"]
    crit = tc["criteria"]
    qual = ctx.cfg.get("material_scores", {})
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


# ======================================================================================
# 5.7 Meteoroids / orbital debris
# ======================================================================================

def penetration(ctx: Context) -> list[Result]:
    K = ctx.cfg["debris"]["K"]
    rows = []
    for p in ctx.cfg["debris"]["particles"]:
        m_g = p["rho_gcm3"] * 4 / 3 * math.pi * (p["d_m"] * 100 / 2) ** 3
        t_cm = K * m_g ** 0.352 * p["v_kms"] ** 0.875 * p["rho_gcm3"] ** 0.167
        rows.append(dict(name=p["name"], mass_g=m_g, t_m=t_cm / 100))
    return rows


def impact_risk(ctx: Context) -> Optional[Result]:
    """N = flux A T, P(>= 1 impact) = 1 - exp(-N) (Poisson)."""
    d = ctx.cfg["debris"]
    path = os.path.join(ctx.cfg["base_dir"], d["flux_csv"])
    if not os.path.exists(path):
        return None
    with open(path) as f:
        data = [r for r in csv.DictReader(f) if r.get("diameter_m")]
    if not data:
        return None
    s = ctx.cfg["shell"]
    A = d["exposed_area_m2"] or 2 * math.pi * s["R_m"] * s["L_m"]
    T = ctx.cfg["mission"]["mission_duration_yr"]
    rows = [dict(d_m=float(r["diameter_m"]), N=float(r["flux_per_m2_per_yr"]) * A * T) for r in data]
    for r in rows:
        r["P_hit"] = 1 - math.exp(-r["N"])
    return dict(A_m2=A, T_yr=T, rows=rows)


# ======================================================================================
# Plots
# ======================================================================================

def make_plots(results: list[Result], sweep: list[Result], ctx: Context, out_dir: str) -> list[str]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []
    s = ctx.cfg["shell"]
    files = []
    r0 = results[0]
    m = ctx.mats[r0["material"]]

    fig, ax = plt.subplots(figsize=(6, 4))
    dps = np.linspace(0, s["p_internal_Pa"], 80)
    for f in (1, 1.5, 2):
        t = f * r0["t1_m"]
        ax.plot(dps / 1e5, [sigma_shell(s["R_m"], t, s["L_m"], p, m) / 1e6 for p in dps], label=f"t1 = {t*1e3:.2f} mm")
    ax.set(xlabel="pressure difference [bar]", ylabel="shell buckling stress [MPa]",
           title=f"Effect of internal pressure ({r0['material']})")
    ax.grid(True); ax.legend(); fig.tight_layout()
    files.append(os.path.join(out_dir, "pressure_effect.png")); fig.savefig(files[-1], dpi=200); plt.close(fig)

    mats = s["materials"]
    mp = [next(r["m_struct_kg"] for r in results if r["material"] == x and r["pressurised"]) for x in mats]
    m0 = [next(r["m_struct_kg"] for r in results if r["material"] == x and not r["pressurised"]) for x in mats]
    x = np.arange(len(mats))
    fig, ax = plt.subplots(figsize=(7.5, 4))
    ax.bar(x - 0.2, mp, 0.4, label="with 5 bar")
    ax.bar(x + 0.2, m0, 0.4, label="without pressure")
    ax.set_xticks(x, mats, rotation=25, ha="right")
    ax.set(ylabel="structure mass [kg]"); ax.grid(True, axis="y"); ax.legend(); fig.tight_layout()
    files.append(os.path.join(out_dir, "material_comparison.png")); fig.savefig(files[-1], dpi=200); plt.close(fig)

    if sweep:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot([r["R_m"] for r in sweep], [r["m_struct_kg"] for r in sweep], "o-")
        ax.set(xlabel="shell radius R [m]", ylabel="structure mass [kg]",
               title=f"Radius sweep ({ctx.cfg['radius_sweep']['material']})")
        ax.grid(True); fig.tight_layout()
        files.append(os.path.join(out_dir, "radius_sweep.png")); fig.savefig(files[-1], dpi=200); plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    for r in results:
        if not r["pressurised"]:
            ax.plot([h["it"] for h in r["history"]], [h["m_total_kg"] for h in r["history"]], "o-", label=r["material"])
    ax.set(xlabel="iteration", ylabel="total spacecraft mass [kg]", title="Mass convergence (unpressurised)")
    ax.grid(True); ax.legend(fontsize=7); fig.tight_layout()
    files.append(os.path.join(out_dir, "convergence.png")); fig.savefig(files[-1], dpi=200); plt.close(fig)
    return files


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


# ======================================================================================
# Main
# ======================================================================================

def main(argv: Optional[Sequence[str]] = None) -> int:
    from wp5_report import report_md, print_summary

    ap = argparse.ArgumentParser(description="AE2111-I WP5 main structural shell")
    ap.add_argument("config", nargs="?",
                    default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "wp5_design.json"))
    ap.add_argument("--out", help="output directory (overrides analysis_options.output_dir)")
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args(argv)

    cfg = load_config(a.config)
    ctx = Context(cfg)
    out_dir = a.out or os.path.join(cfg["base_dir"], cfg["analysis_options"].get("output_dir", "results"))
    os.makedirs(out_dir, exist_ok=True)
    s = cfg["shell"]

    res: Result = dict(load_warnings=cfg["load_warnings"], wp4=ctx.wp4,
                       SF=dict(mechanical=ctx.SF, buckling=ctx.SF_buckling, pressure=ctx.SF_pressure),
                       launch=dict(n_axial_g=ctx.n_axial, n_lateral_g=ctx.n_lateral))
    res["validation"] = validate(s["R_m"], s["L_m"], ctx)
    res["fixed_mass_kg"] = ctx.fixed_mass()
    res["sandwich_kg_m2"] = sandwich_mass_per_m2(ctx)
    res["panel_masses"] = panel_masses(s["R_m"], ctx)
    res["tank_best"], res["tank_rows"] = tank_attachments(ctx)

    print("Converging every material, with and without pressure ...")
    results = [converge(name, p, ctx) for name in s["materials"] for p in (True, False)]
    res["designs"] = results
    first = next(r for r in results if not r["pressurised"])
    res["wp4_consistency"] = wp4_consistency(first, ctx)
    res["bounds"] = check_bounds(first, ctx)
    res["tradeoff"] = tradeoff(results, ctx)
    res["sweep"] = sweep_radius(ctx) if cfg["radius_sweep"]["enabled"] else []
    print("Sensitivity analysis ...")
    res["sensitivity"] = sensitivity(cfg)
    res["penetration"] = penetration(ctx)
    res["impact"] = impact_risk(ctx)

    plots = []
    if cfg["analysis_options"].get("plots", True) and not a.no_plots:
        plots = make_plots(results, res["sweep"], ctx, out_dir)
    res["plots"] = [os.path.basename(p) for p in plots]

    with open(os.path.join(out_dir, "report_wp5.md"), "w") as f:
        f.write(report_md(res, ctx))
    with open(os.path.join(out_dir, "materials.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["material", "pressurised", "t1_mm", "driver", "MS_euler", "MS_shell", "m_struct_kg", "m_total_kg"])
        for r in results:
            wr.writerow([r["material"], r["pressurised"], round(r["t1_m"] * 1e3, 3), r["driver"],
                         round(r["buckling"]["MS_euler"], 3), round(r["buckling"]["MS_shell"], 4),
                         round(r["m_struct_kg"], 3), round(r["m_total_kg"], 2)])
    slim = copy.deepcopy(res)
    for r in slim["designs"]:
        r["loads"] = {k: v for k, v in r["loads"].items() if k not in ("panels", "closing")}
    with open(os.path.join(out_dir, "summary.json"), "w") as f:
        json.dump(json_safe(slim), f, indent=2)
    print_summary(res, ctx)
    print(f"\nOutputs written to {os.path.abspath(out_dir)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
