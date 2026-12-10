import argparse
import csv
import itertools
import json
import math
import os
import sys
import time

from typing import Any, Callable, Optional, Sequence
from numpy.typing import ArrayLike
import numpy as np
from config import *

# ======================================================================================
# 4.3 Lug design (Bruhn D1.13, yield)
# ======================================================================================

def lug_allowables(D1: float, w: float, t1: float, mat: Material, ctx: Context) -> Result:
    """Checks material part of the lug analysis"""
    Fty = mat["Fty"]
    e = ctx.e_over_w * w
    info: Result = {"e": e, "warnings": []}
    if D1 >= w:
        return {"invalid": "D1 >= w"}
    if ctx.L < D1:
        return {"invalid": "hole offset L < D1 (hole too close to back-up plate)"}
    WD, eD, tD = w / D1, e / D1, t1 / D1

    if WD < ctx.opts.get("min_W_over_D", 1.0) - 1e-9:
        info["rule_violations"] = [f"W/D = {WD:.2f} < min_W_over_D = {ctx.opts['min_W_over_D']}"]
    if eD < ctx.opts.get("min_e_over_D", 0.5) - 1e-9:
        info.setdefault("rule_violations", []).append(f"e/D = {eD:.2f} < min_e_over_D = {ctx.opts['min_e_over_D']}")

    At = (w - D1) * t1                       # net tension area
    Abr = D1 * t1                            # bearing area
    try:
        kt = Kt(WD, mat["kt_curve"])
        kbry = Kbry(eD, tD)
    except ValueError as err:
        return {"invalid": str(err)}
    P_t = kt * Fty * At                      # net-section yield (Fty)
    P_bry = kbry * Fty * Abr                 # shear-bearing yield (Bruh D14)
    # Assuming straight side and rounded end 
    a_side = (w - D1) / 2 * t1
    a_end = min((w - D1) / 2, e - D1 / 2) * t1
    A1 = A4 = a_side
    A2 = A3 = a_end
    Aav = 6.0 / (3 / A1 + 1 / A2 + 1 / A3 + 1 / A4)
    ratio = Aav / Abr
    kty = Kty(ratio)
    P_ty = kty * Fty * Abr                   # transverse yield
    info.update(dict(W_over_D=WD, e_over_D=eD, t_over_D=tD, At=At, Abr=Abr, Kt=kt, Kbry=kbry,
                     P_t=P_t, P_bry=P_bry, P_ax_allow=min(P_t, P_bry),
                     axial_mode="net-section tension" if P_t <= P_bry else "shear-bearing",
                     A1=A1, A2=A2, A3=A3, A4=A4, Aav=Aav, Aav_over_Abr=ratio, Kty=kty, P_ty=P_ty))
    return info

def lug_analysis(D1: float, w: float, t1: float, mat: Material, ctx: Context,
                 allow: Optional[Result] = None) -> Result:
    """MS of the lug for every load vector (vectorised). Double/single flange analysis based on config
    """
    if allow is None:
        allow = lug_allowables(D1, w, t1, mat, ctx)
    if "invalid" in allow:
        return allow
    Fx, Fy, Fz, _Mx, My, Mz = ctx.loads.T
    warnings = list(allow["warnings"])
    if ctx.double:
        s_f = ctx.h + t1
        Py = np.stack([Fy / 2 + Mz / s_f, Fy / 2 - Mz / s_f])      # (2 flanges, K)
        Pz = np.stack([Fz / 2 - My / s_f, Fz / 2 + My / s_f])
        M_root_x = np.zeros_like(Fx)                                 # Mz goes into the flange couple
    else:
        Py, Pz = Fy[None, :], Fz[None, :]
        M_root_x = np.abs(Mz)                                        # adds to out of plane root bending!!!
        if np.any(np.abs(My) > 0):
            warnings.append("Single lug with My != 0: torsion of the flange is not covered by the reader's "
                            "method; use a double lug so My is reacted as a force couple.")
    P_ax_f = np.abs(Py)                      # per flange, y
    P_tr_f = np.abs(Pz)                      # per flange, z
    P_f = np.hypot(P_ax_f, P_tr_f)
    SF = ctx.SF
    Ra_f = SF * P_ax_f / allow["P_ax_allow"]
    Rtr_f = SF * P_tr_f / allow["P_ty"]
    denom = (Ra_f ** 1.6 + Rtr_f ** 1.6)
    with np.errstate(divide="ignore"):
        MS_obl_f = np.where(denom > 0, denom ** -0.625 - 1.0, np.inf)   # eq. 13

    # Flange root bending (section w x t1 at distance L from the hole centre).
    # Fx is taken fully by ONE flange. 
    # applied to whichever flange is worse. at least 10% of P.
    mis = ctx.opts["misalignment_fraction"]
    Fx_b_f = np.maximum(np.abs(Fx)[None, :], mis * P_f)
    Fz_b_f = np.maximum(P_tr_f, mis * P_f)
    L = ctx.L
    sig_ax_f = P_ax_f / (w * t1)
    sig_bx_f = 6 * (Fx_b_f * L + M_root_x[None, :]) / (w * t1 ** 2)   # z bending
    sig_bz_f = 6 * Fz_b_f * L / (t1 * w ** 2)                          # x bending
    sig_f = sig_ax_f + sig_bx_f + sig_bz_f
    with np.errstate(divide="ignore"):
        MS_bend_f = np.where(sig_f > 0, mat["Fty"] / (SF * sig_f) - 1.0, np.inf)

    # governing flange per load vector, then governing load vector
    cols = np.arange(P_f.shape[1])
    go = np.argmin(MS_obl_f, axis=0)
    gb = np.argmin(MS_bend_f, axis=0)
    MS_obl = MS_obl_f[go, cols]
    MS_bend = MS_bend_f[gb, cols]
    i_o, i_b = int(np.argmin(MS_obl)), int(np.argmin(MS_bend))
    out = dict(allow)
    out.update(warnings=warnings, MS_oblique=float(MS_obl[i_o]), MS_bending=float(MS_bend[i_b]),
               i_oblique=i_o, i_bending=i_b,
               P_ax=P_ax_f[go, cols], P_tr=P_tr_f[go, cols], P=P_f[go, cols],
               angle_deg=np.degrees(np.arctan2(P_tr_f[go, cols], P_ax_f[go, cols])),   # y axis
               Ra=Ra_f[go, cols], Rtr=Rtr_f[go, cols],
               Fx_b=Fx_b_f[gb, cols], Fz_b=Fz_b_f[gb, cols], sig_ax=sig_ax_f[gb, cols],
               sig_bx=sig_bx_f[gb, cols], sig_bz=sig_bz_f[gb, cols], sig=sig_f[gb, cols])
    return out

# ======================================================================================
# 4.4 Fastener pattern
# ======================================================================================

def fastener_dims(size: str, ctx: Context) -> dict[str, float]:
    f = ctx.cat[size]
    head = ctx.cfg["fasteners"]["head_type"]
    Dfo_head = f["dw_hex"] if head == "hexagon" else f["dk_socket"]
    k_head = f["k_hex"] if head == "hexagon" else f["k_socket"]
    return dict(d=f["d"], d3=f["d3"], hole=f["hole"], Dfo_head=Dfo_head, Dfo_nut=f["dw_hex"],
                k_head=k_head, m_nut=f["m_nut"])

def flange_half_span(t1: float, ctx: Context) -> float:
    return ctx.h / 2 + t1 if ctx.double else t1 / 2

def layout(w: float, t1: float, size: str, rows: int, cols: int, pitch_factor: float,
           edge_factor: float, ctx: Context) -> Result:
    """returns fastener coords [x, z] in the back-up plate (origin = fitting center)."""
    fd = fastener_dims(size, ctx)
    d = fd["d"]
    p, e = pitch_factor * d, edge_factor * d
    req_w = (rows - 1) * p + 2 * e
    x0 = flange_half_span(t1, ctx) + max(e, fd["Dfo_head"] / 2 + ctx.gap)
    zs = (np.arange(rows) - (rows - 1) / 2) * p
    xs = x0 + np.arange(cols) * p
    coords = [(sgn * x, z) for sgn in (-1, 1) for x in xs for z in zs]
    Lx = 2 * (x0 + (cols - 1) * p + e)
    return dict(coords=np.array(coords), n=len(coords), pitch=p, e1=e, e2=e, x0=x0,
                plate_x=Lx, plate_z=w, required_w=req_w, fits=w >= req_w - 1e-12, fd=fd)

# ======================================================================================
# 4.5-4.8 Fastener loads
# ======================================================================================

def pattern_loads(lay: Result, ctx: Context) -> Result:
    """bearing and pull-through fastener loads for every load vector
        signs: positive Fy_i = tension in the fastener.
    """
    xy = lay["coords"]
    x, z = xy[:, 0], xy[:, 1]
    d = lay["fd"]["d"]
    A = np.full(len(x), math.pi * d ** 2 / 4)
    SA = A.sum()
    xcg, zcg = (A * x).sum() / SA, (A * z).sum() / SA          # eq. 4.1
    rx, rz = x - xcg, z - zcg
    xp, zp = -xcg, -zcg                                       # load point rel. to cg
    Fx, Fy, Fz, Mxf, Myf, Mzf = ctx.loads.T

    # in-plane
    My = zp * Fx - xp * Fz + Myf
    SAr2 = (A * (rx ** 2 + rz ** 2)).sum()
    Qx_F = np.outer(Fx, A / SA)
    Qz_F = np.outer(Fz, A / SA)
    Qx_M = np.outer(My, A * rz / SAr2)
    Qz_M = -np.outer(My, A * rx / SAr2)
    Qx, Qz = Qx_F + Qx_M, Qz_F + Qz_M
    P = np.hypot(Qx, Qz)

    # out-of-plane
    L = ctx.L
    Mx_app = L * Fz - zp * Fy + Mxf
    Mz_app = xp * Fy - L * Fx + Mzf
    Fp = np.outer(Fy, A / SA)                                  # eq. 4.6
    SAx2, SAz2 = (A * rx ** 2).sum(), (A * rz ** 2).sum()
    FpMz = np.outer(Mz_app, A * rx / SAx2)                     # eq. 4.7 z
    if SAz2 > 1e-18:
        FpMx = -np.outer(Mx_app, A * rz / SAz2)                # eq. 4.7 x
    else:
        FpMx = np.outer(np.abs(Mx_app), A / SA) / lay["e1"]     # prying plate edge
    Fyi = Fp + FpMz + FpMx
    return dict(A=A, xcg=xcg, zcg=zcg, rx=rx, rz=rz, r=np.hypot(rx, rz), My=My,
                Qx_F=Qx_F, Qz_F=Qz_F, Qx_M=Qx_M, Qz_M=Qz_M, P=P,
                Mx_app=Mx_app, Mz_app=Mz_app, Fp=Fp, FpMz=FpMz, FpMx=FpMx, Fyi=Fyi)

# ======================================================================================
# 4.10 Fastener compliance and force ratio
# ======================================================================================

def fastener_compliance(fd: dict[str, float], Eb: float, Lj: float, ctx: Context) -> float:
    """ECSS-E-HB-32-23A eq. 7.5.5 with Table 7-1 substitution lengths (nut material = bolt material)."""
    fc = ctx.cfg["fasteners"]
    d = fd["d"]
    A_nom = math.pi * d ** 2 / 4
    A3 = math.pi * fd["d3"] ** 2 / 4
    L_h = (0.5 if fc["head_type"] == "hexagon" else 0.4) * d
    L_eng = (0.4 if fc["engagement"] == "nut" else 0.33) * d
    L_n = 0.4 * d
    return (L_h / A_nom + L_eng / A3 + Lj / A_nom) / Eb + L_n / (Eb * A_nom)

def attached_compliance(t: float, Ea: float, Dfo: float, Dfi: float) -> float:
    """eq. 4.8 """
    return 4 * t / (Ea * math.pi * (Dfo ** 2 - Dfi ** 2))

# ======================================================================================
# Part checks (bearing, bearing + thermal, pull-through) -- vectorised over thickness
# ======================================================================================

def part_checks(t: ArrayLike, part_mat: Material, fmat: Material, fd: dict[str, float], Dfo: float,
                other_t: float, which: str, P_mech: float, P_mech_th: float, Fy_max: float,
                ctx: Context) -> Result:
    """Checks for the back-up plate or the wall .

    t        : thicknesses
    other_t  : clamped part thickness
    P_mech   : max fastener load
    P_mech_th: max fastener load * thermal SF
    Fy_max   : max fastener load
    """
    t = np.atleast_1d(np.asarray(t, float))
    SF, SF_th = ctx.SF, ctx.SF_th
    D2, Dfi = fd["d"], fd["hole"]
    # 4.7 bearing
    sig_br = SF * P_mech / (D2 * t)
    MS_br = part_mat["F_bry"] / sig_br - 1
    # 4.10 force ratio for this part
    Eb = fmat["E"]
    d_b = np.array([fastener_compliance(fd, Eb, ti + other_t, ctx) for ti in t])
    d_a = 4 * t / (part_mat["E"] * math.pi * (Dfo ** 2 - Dfi ** 2))
    phi = d_a / (d_a + d_b)
    # 4.11 thermal load
    th = ctx.cfg["thermal"]
    Tref = th["T_reference_C"]
    dT = np.array([th[which]["T_min_C"] - Tref, th[which]["T_max_C"] - Tref])
    A_sm = math.pi * (fd["d"] if ctx.cfg["fasteners"]["A_sm"] == "nominal" else fd["d3"]) ** 2 / 4
    F_dT = (part_mat["alpha"] - fmat["alpha"]) * dT[None, :] * Eb * A_sm * (1 - phi)[:, None]   # (nt, 2)
    F_dT_max = np.abs(F_dT).max(axis=1)
    sig_br_th = (SF * P_mech_th + SF_th * F_dT_max) / (D2 * t)
    MS_br_th = part_mat["F_bry"] / sig_br_th - 1
    # 4.9 pull-through
    Dsh = Dfo if ctx.opts["pull_through_shear_diameter"] == "Dfo" else Dfi
    tau = SF * Fy_max / (math.pi * Dsh * t)
    sig_n = SF * Fy_max / (math.pi / 4 * (Dfo ** 2 - Dfi ** 2))
    if ctx.opts["pull_through_criterion"] == "von_mises":
        vm = np.sqrt(sig_n ** 2 + 3 * tau ** 2)
        MS_pt = part_mat["Fty"] / vm - 1
        tau_allow = None
    else:
        tau_allow = part_mat["Fty"] / math.sqrt(3)
        MS_pt = tau_allow / tau - 1
    return dict(t=t, sig_br=sig_br, MS_br=MS_br, delta_b=d_b, delta_a=d_a, phi=phi, dT=dT, F_dT=F_dT,
                F_dT_max=F_dT_max, sig_br_th=sig_br_th, MS_br_th=MS_br_th, Dsh=Dsh, tau=tau,
                sig_n=sig_n, tau_allow=tau_allow, MS_pt=MS_pt)

# ======================================================================================
# Full evaluation of one design and mass
# ======================================================================================

def masses(D1: float, w: float, t1: float, t2: float, t3: float, lay: Result, lug_mat: Material,
           fmat: Material, ctx: Context) -> dict[str, float]:
    e = ctx.e_over_w * w
    flange_area = ctx.L * w + max(e - w / 2, 0) * w + math.pi * w ** 2 / 8 - math.pi * D1 ** 2 / 4
    m_flanges = ctx.n_flanges * flange_area * t1 * lug_mat["density"]
    fd = lay["fd"]
    m_bp = (lay["plate_x"] * lay["plate_z"] - lay["n"] * math.pi * fd["hole"] ** 2 / 4) * t2 * lug_mat["density"]
    d = fd["d"]
    v_fast = (math.pi / 4 * d ** 2 * (t2 + t3 + fd["m_nut"] + 0.5 * d)
              + math.pi / 4 * fd["Dfo_head"] ** 2 * fd["k_head"]
              + math.pi / 4 * (fd["Dfo_nut"] ** 2 - d ** 2) * fd["m_nut"])
    m_fast = lay["n"] * v_fast * fmat["density"]
    wall = ctx.cfg["wall"]
    m_wall = 0.0
    if wall.get("count_local_reinforcement_mass", True) and t3 > wall["nominal_thickness_m"]:
        m_wall = (t3 - wall["nominal_thickness_m"]) * lay["plate_x"] * lay["plate_z"] * ctx.mats[wall["material"]]["density"]
    per_fitting = m_flanges + m_bp + m_fast + m_wall
    return dict(flanges=m_flanges, backplate=m_bp, fasteners=m_fast, wall_local=m_wall,
                per_fitting=per_fitting, total=per_fitting)

def evaluate(des: Design, ctx: Context) -> Result:
    """des: dict with lug_material, fastener_material, D1_m, w_m, t1_m, fastener_size, rows_per_column,
    columns_per_side, pitch_factor, edge_factor, t2_m, t3_m. Returns a detailed result dict."""
    mats = ctx.mats
    lug_mat, fmat = mats[des["lug_material"]], mats[des["fastener_material"]]
    wall_mat = mats[ctx.cfg["wall"]["material"]]
    D1, w, t1, t2, t3 = des["D1_m"], des["w_m"], des["t1_m"], des["t2_m"], des["t3_m"]
    res: Result = {"design": des, "warnings": [], "notes": []}
    if des["lug_material"] == des["fastener_material"]:
        res["warnings"].append("Fastener material equals back-up plate material (reader 4.10 requires them to differ).")
    lug = lug_analysis(D1, w, t1, lug_mat, ctx)
    res["lug"] = lug
    if "invalid" in lug:
        res["warnings"].append("Lug outside chart range: " + lug["invalid"])
        res["MS"] = {k: float("nan") for k in MS_KEYS}
        res["feasible"] = False
        return res
    res["warnings"] += lug["warnings"] + lug.get("rule_violations", [])
    lay = layout(w, t1, des["fastener_size"], des["rows_per_column"], des["columns_per_side"],
                 des["pitch_factor"], des["edge_factor"], ctx)
    res["layout"] = lay
    if not lay["fits"]:
        res["warnings"].append(f"Fastener pattern does not fit in w: needs w >= {lay['required_w']*1e3:.1f} mm (reader 4.4: update w).")
    pl = pattern_loads(lay, ctx)
    res["pattern"] = pl
    P_all = pl["P"].max(axis=1)
    P_mech = P_all.max()
    P_mech_th = P_all[ctx.thermal_mask].max() if ctx.thermal_mask.any() else 0.0
    Fy_all = np.abs(pl["Fyi"]).max(axis=1)
    Fy_max = Fy_all.max()
    fd = lay["fd"]
    bp = part_checks(t2, lug_mat, fmat, fd, fd["Dfo_head"], t3, "backplate", P_mech, P_mech_th, Fy_max, ctx)
    wl = part_checks(t3, wall_mat, fmat, fd, fd["Dfo_nut"], t2, "wall", P_mech, P_mech_th, Fy_max, ctx)
    res.update(bp=bp, wall=wl, P_mech=P_mech, P_mech_th=P_mech_th, Fy_max=Fy_max,
               i_bearing=int(np.argmax(P_all)), i_pull=int(np.argmax(Fy_all)))
    res["MS"] = {
        "lug_oblique": lug["MS_oblique"], "lug_bending": lug["MS_bending"],
        "bp_bearing": float(bp["MS_br"][0]), "bp_bearing_thermal": float(bp["MS_br_th"][0]),
        "bp_pull_through": float(bp["MS_pt"][0]),
        "wall_bearing": float(wl["MS_br"][0]), "wall_bearing_thermal": float(wl["MS_br_th"][0]),
        "wall_pull_through": float(wl["MS_pt"][0]),
    }
    res["mass"] = masses(D1, w, t1, t2, t3, lay, lug_mat, fmat, ctx)
    res["feasible"] = lay["fits"] and not lug.get("rule_violations") and all(v >= 0 for v in res["MS"].values())
    res["cte_mismatch_wall"] = abs(lug_mat["alpha"] - wall_mat["alpha"]) * 1e6
    return res

# ======================================================================================
# 4.12-4.13 Design-space sweep and tradeoff scoring
# ======================================================================================

def sweep(ctx: Context, log: Callable[[str], None] = print) -> dict[str, list[Result]]:
    ds = ctx.cfg["design_space"]
    mats = ctx.mats
    
    wall_mat = mats[ctx.cfg["wall"]["material"]]
    D1s, ws, t1s = expand(ds["D1_m"]), expand(ds["w_m"]), expand(ds["t1_m"])
    t2s, t3s = np.array(sorted(expand(ds["t2_m"]))), np.array(sorted(expand(ds["t3_m"])))
    pattern_space = list(itertools.product(ds["fastener_sizes"], expand(ds["rows_per_column"]),
                                           expand(ds["columns_per_side"]), expand(ds["pitch_factor"]),
                                           expand(ds["edge_factor"]), ds["fastener_materials"]))
    results = {}
    for mname in ds["lug_materials"]:
        t0 = time.time()
        lug_mat = mats[mname]
        # --- stage 1: lug (D1, w, t1). For each (w, t1) keep the largest feasible D1 (lightest flange).
        best_D1: dict[tuple[float, float], tuple[float, Result]] = {}
        n_lug = n_lug_ok = 0
        for w in ws:
            for t1 in t1s:
                for D1 in D1s:
                    n_lug += 1
                    lug = lug_analysis(D1, w, t1, lug_mat, ctx)
                    if ("invalid" in lug or lug.get("rule_violations") or lug["MS_oblique"] < 0 or lug["MS_bending"] < 0):
                        continue
                    n_lug_ok += 1
                    if D1 > best_D1.get((w, t1), (0,))[0]:
                        best_D1[(w, t1)] = (D1, lug)
        # --- stage 2: fastener pattern, thinnest t2 and t3 that pass
        feas = []
        n_pat = 0
        for (w, t1), (D1, lug) in best_D1.items():
            for size, rows, cols, pf, ef, fname in pattern_space:
                if fname == mname:
                    continue
                lay = layout(w, t1, size, rows, cols, pf, ef, ctx)
                if not lay["fits"]:
                    continue
                n_pat += 1
                fmat = mats[fname]
                pl = pattern_loads(lay, ctx)
                P_all = pl["P"].max(axis=1)
                P_mech = P_all.max()
                P_th = P_all[ctx.thermal_mask].max() if ctx.thermal_mask.any() else 0.0
                Fy_max = np.abs(pl["Fyi"]).max()
                fd = lay["fd"]
                # size t2 with the thickest t3
                # then t3 with the chosen t2,
                # then re-check t2 with the chosen t3.
                t2 = t3 = None
                bp = part_checks(t2s, lug_mat, fmat, fd, fd["Dfo_head"], t3s[-1], "backplate", P_mech, P_th, Fy_max, ctx)
                ok2 = (bp["MS_br"] >= 0) & (bp["MS_br_th"] >= 0) & (bp["MS_pt"] >= 0)
                if not ok2.any():
                    continue
                t2 = t2s[np.argmax(ok2)]
                wl = part_checks(t3s, wall_mat, fmat, fd, fd["Dfo_nut"], t2, "wall", P_mech, P_th, Fy_max, ctx)
                ok3 = (wl["MS_br"] >= 0) & (wl["MS_br_th"] >= 0) & (wl["MS_pt"] >= 0)
                if not ok3.any():
                    continue
                t3 = t3s[np.argmax(ok3)]
                des = dict(lug_material=mname, fastener_material=fname, D1_m=D1, w_m=w, t1_m=t1,
                           fastener_size=size, rows_per_column=rows, columns_per_side=cols,
                           pitch_factor=pf, edge_factor=ef, t2_m=float(t2), t3_m=float(t3))
                # final check of the bp/wall pair
                bpc = part_checks(t2, lug_mat, fmat, fd, fd["Dfo_head"], t3, "backplate", P_mech, P_th, Fy_max, ctx)
                wlc = part_checks(t3, wall_mat, fmat, fd, fd["Dfo_nut"], t2, "wall", P_mech, P_th, Fy_max, ctx)
                MS = {"lug_oblique": lug["MS_oblique"], "lug_bending": lug["MS_bending"],
                      "bp_bearing": float(bpc["MS_br"][0]), "bp_bearing_thermal": float(bpc["MS_br_th"][0]),
                      "bp_pull_through": float(bpc["MS_pt"][0]), "wall_bearing": float(wlc["MS_br"][0]),
                      "wall_bearing_thermal": float(wlc["MS_br_th"][0]), "wall_pull_through": float(wlc["MS_pt"][0])}
                if min(MS.values()) < 0:
                    continue
                m = masses(D1, w, t1, t2, t3, lay, lug_mat, fmat, ctx)
                feas.append({"design": des, "MS": MS, "mass": m, "layout": lay, "pattern": pl})
        feas.sort(key=lambda r: r["mass"]["total"])
        log(f"  {mname}: {n_lug_ok}/{n_lug} lug geometries pass, {n_pat} patterns sized, "
            f"{len(feas)} feasible ({time.time()-t0:.1f} s)")
        results[mname] = feas
    return results

def tradeoff(best: dict[str, Result], ctx: Context) -> list[Result]:
    """Returns rows for the trade-off table."""
    tcfg = ctx.cfg["tradeoff"]
    crit = tcfg["criteria"]
    qual = tcfg.get("qualitative_scores", {})
    mats = list(best)
    raw: dict[str, dict[str, float]] = {m: {} for m in mats}
    for m in mats:
        r = best[m]
        for c, spec in crit.items():
            if spec["kind"] == "quantitative":
                key = spec["key"]
                raw[m][c] = r["mass"]["total"] if key == "total_mass_kg" else r[key]
            else:
                raw[m][c] = qual.get(m, {}).get(c, float("nan"))
    scores: dict[str, dict[str, float]] = {m: {} for m in mats}
    for c, spec in crit.items():
        if spec["kind"] == "quantitative":
            vals = [raw[m][c] for m in mats]
            lo, hi = min(vals), max(vals)
            for m in mats:
                if hi - lo < 1e-15:
                    s = 5.0
                else:
                    frac = (raw[m][c] - lo) / (hi - lo)
                    s = 5 - 4 * frac if spec["better"] == "lower" else 1 + 4 * frac
                scores[m][c] = s
        else:
            for m in mats:
                scores[m][c] = raw[m][c]
    rows = []
    for m in mats:
        total = sum(crit[c]["weight"] * scores[m][c] for c in crit)
        rows.append({"material": m, "raw": raw[m], "scores": scores[m], "weighted_total": total})
    rows.sort(key=lambda r: -r["weighted_total"])
    return rows

def plot_pattern(res: Result, ctx: Context, path: str) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle, Circle
    except ImportError:
        return False
    lay, pl, d = res["layout"], res["pattern"], res["design"]
    k = res["i_bearing"]
    fig, ax = plt.subplots(figsize=(7, 5))
    Lx, Lz = lay["plate_x"] * 1e3, lay["plate_z"] * 1e3
    ax.add_patch(Rectangle((-Lx / 2, -Lz / 2), Lx, Lz, fill=False, lw=1.5, color="0.2"))
    hs = flange_half_span(d["t1_m"], ctx) * 1e3
    t1 = d["t1_m"] * 1e3
    flanges = [(-hs, t1), (hs - t1, t1)] if ctx.double else [(-hs, t1)]
    for x0, wdt in flanges:
        ax.add_patch(Rectangle((x0, -Lz / 2), wdt, Lz, color="0.75"))
    xy = lay["coords"] * 1e3
    Pmax = pl["P"][k].max()
    scale = 0.25 * Lz / Pmax if Pmax > 0 else 1
    for q, (x, z) in enumerate(xy):
        ax.add_patch(Circle((x, z), lay["fd"]["hole"] * 500, fill=False, color="#2a6fb0", lw=1.2))
        ax.annotate("", xy=(x + (pl["Qx_F"][k, q] + pl["Qx_M"][k, q]) * scale,
                            z + (pl["Qz_F"][k, q] + pl["Qz_M"][k, q]) * scale),
                    xytext=(x, z), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.4))
        ax.text(x + 1.0, z - 2.2, f"{q+1}", fontsize=8, color="0.3")
    ax.plot(pl["xcg"] * 1e3, pl["zcg"] * 1e3, marker="+", color="k", ms=10)
    ax.set_aspect("equal")
    pad = 0.15 * max(Lx, Lz)
    ax.set_xlim(-Lx / 2 - pad, Lx / 2 + pad)
    ax.set_ylim(-Lz / 2 - pad, Lz / 2 + pad)
    ax.set_xlabel("x [mm] (hinge axis)")
    ax.set_ylabel("z [mm]")
    ax.set_title(f"{d['lug_material']}, {d['fastener_size']} x {lay['n']}: in-plane fastener loads (governing case)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return True

def edges_hit(des: Design, ctx: Context) -> list[str]:
    """List the design parameters that sit on the lower or upper bound of their range in
    cfg["design_space"]. Parameters with a single (fixed) value are skipped."""
    ds = ctx.cfg["design_space"]
    ranges: dict[str, list[Any]] = {
        "D1_m": expand(ds["D1_m"]), "w_m": expand(ds["w_m"]), "t1_m": expand(ds["t1_m"]),
        "fastener_size": sorted(ds["fastener_sizes"], key=lambda s: ctx.cat[s]["d"]),
        "rows_per_column": expand(ds["rows_per_column"]),
        "columns_per_side": expand(ds["columns_per_side"]),
        "pitch_factor": expand(ds["pitch_factor"]), "edge_factor": expand(ds["edge_factor"]),
        "t2_m": expand(ds["t2_m"]), "t3_m": expand(ds["t3_m"]),
    }
    ignore_keys = ["pitch_factor", "edge_factor"]
    hits = []
    for key, values in ranges.items():
        if len(values) < 3 or key in ignore_keys:
            continue
        v = des[key]
        if key == "fastener_size":
            lo, hi = values[0], values[-1]
            at_lo, at_hi = v == lo, v == hi
        else:
            lo, hi = min(values), max(values)
            at_lo = math.isclose(v, lo, rel_tol=1e-9, abs_tol=1e-12)
            at_hi = math.isclose(v, hi, rel_tol=1e-9, abs_tol=1e-12)
        if at_lo or at_hi:
            hits.append(f"{key} {'(min)' if at_lo else '(max)'}")
    return hits

# ======================================================================================
# Main
# ======================================================================================

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="AE2111-I WP4 lug attachment analysis")
    ap.add_argument("config", nargs="?", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "design_space.json"))
    ap.add_argument("--out", help="output directory (overrides analysis_options.output_dir)")
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args(argv)

    cfg = load_config(a.config)
    ctx = Context(cfg)
    out_dir = a.out or cfg["analysis_options"].get("output_dir", "results")
    os.makedirs(out_dir, exist_ok=True)
    plots = cfg["analysis_options"].get("plots", True) and not a.no_plots
    print(f"Load vectors per fitting: {len(ctx.loads)} | applied load factor {ctx.SF:.3f}")

    print("Sweeping design space ...")
    all_res = sweep(ctx)
    top_n = cfg["analysis_options"].get("top_n", 5)
    best_full: dict[str, Result] = {}
    summary: dict[str, Any] = {}
    for mname, feas in all_res.items():
        path = os.path.join(out_dir, f"feasible_{mname}.csv")
        with open(path, "w", newline="") as f:
            wr = csv.writer(f)
            dkeys = ["lug_material", "fastener_material", "D1_m", "w_m", "t1_m", "fastener_size", "rows_per_column",
                     "columns_per_side", "pitch_factor", "edge_factor", "t2_m", "t3_m"]
            wr.writerow(dkeys + ["MS_" + k_ for k_ in MS_KEYS] + ["mass_total_kg", "mass_per_fitting_kg"])
            for r in feas:
                wr.writerow([r["design"][k_] for k_ in dkeys] + [round(r["MS"][k_], 4) for k_ in MS_KEYS]
                            + [round(r["mass"]["total"], 6), round(r["mass"]["per_fitting"], 6)])
        if not feas:
            print(f"\n{mname}: no feasible design in the design space.")
            continue
        best = evaluate(feas[0]["design"], ctx)
        best_full[mname] = best

        if plots:
            plot_pattern(best, ctx, os.path.join(out_dir, f"pattern_best_{mname}.png"))
        summary[mname] = {"top": feas[:top_n], "n_feasible": len(feas)}
        print(f"\n{mname}: top {min(top_n, len(feas))} of {len(feas)} feasible (by total mass)")
        print(f"  {'mass[g]':>8} {'D1':>5} {'w':>5} {'t1':>5} {'size':>4} {'rxc':>4} {'p/D':>4} {'e/D':>4} "
              f"{'t2':>5} {'t3':>5} {'fast.':>6}  min MS (mode)   [mm]")
        for r in feas[:top_n]:
            #check if design is at the edge of the design space
            dd = r["design"]
            hits = edges_hit(dd, ctx)
            kmin = min(r["MS"], key=r["MS"].get)
            print(f"  {r['mass']['total']*1e3:8.1f} {mm(dd['D1_m']):>5} {mm(dd['w_m']):>5} {mm(dd['t1_m']):>5} "
                  f"{dd['fastener_size']:>4} {str(dd['rows_per_column'])+'x'+str(dd['columns_per_side']):>4} "
                  f"{dd['pitch_factor']:4.1f} {dd['edge_factor']:4.1f} {mm(dd['t2_m']):>5} {mm(dd['t3_m']):>5} {dd['fastener_material']:>6}  "
                  f"{r['MS'][kmin]:+.3f} ({kmin})" + (f" [{', '.join(hits)}]" if hits else ""))
            
            Fyi = r["pattern"]["Fyi"]
            # 1. worst load vector = the one containing the highest |load| on any single bolt
            k = int(np.argmax(np.abs(Fyi).max(axis=1)))

            # 2. rank the bolts in that load vector, highest |load| first
            order = np.argsort(-np.abs(Fyi[k]))
            for rank, i in enumerate(order, 1):
                x, z = r["layout"]["coords"][i] * 1e3
                print(f"{rank:2d}. fastener {i+1} at (x={x:.1f}, z={z:.1f}) mm: {Fyi[k, i]:+.1f} N")

    if len(best_full) >= 1:
        rows = tradeoff(best_full, ctx)
        crit = cfg["tradeoff"]["criteria"]
        lines = ["# 4.13 Material trade-off\n"]
        lines.append("Lightest feasible design per lug material. Quantitative criteria are mapped linearly to 1-5 "
                     "(best = 5); qualitative scores come from the JSON.\n")
        hdr = "| Material | " + " | ".join(f"{c} (w={crit[c]['weight']})" for c in crit) + " | Weighted total |"
        lines += [hdr, "|" + "---|" * (len(crit) + 2)]
        for r in rows:
            cells = []
            for c in crit:
                raw = r["raw"][c]
                rawtxt = f"{raw*1e3:.1f} g" if crit[c].get("key") == "total_mass_kg" else (f"{raw:.2f}" if isinstance(raw, float) else str(raw))
                cells.append(f"{rawtxt} -> {r['scores'][c]:.2f}")
            lines.append(f"| {r['material']} | " + " | ".join(cells) + f" | **{r['weighted_total']:.2f}** |")
        lines.append("\n## Margins of safety of the compared designs\n")
        lines.append("| Material | " + " | ".join(MS_KEYS) + " |")
        lines.append("|" + "---|" * (len(MS_KEYS) + 1))
        for m_, b in best_full.items():
            lines.append(f"| {m_} | " + " | ".join(ms(b["MS"][k_]) for k_ in MS_KEYS) + " |")
        with open(os.path.join(out_dir, "tradeoff.md"), "w") as f:
            f.write("\n".join(lines) + "\n")
        print("\nTrade-off (weighted total, higher = better):")
        for r in rows:
            print(f"  {r['material']:12s} {r['weighted_total']:.2f}")
        summary["tradeoff"] = rows

    with open(os.path.join(out_dir, "summary.json"), "w") as f:
        json.dump(json_safe(summary), f, indent=2)
    print(f"\nOutputs written to {os.path.abspath(out_dir)}")
    return 0

if __name__ == "__main__":
    sys.exit(main())