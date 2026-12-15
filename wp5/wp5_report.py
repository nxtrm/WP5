"""Markdown report + console summary for WP5 (same style as wp4/report.py)."""

from __future__ import annotations

from typing import Optional

import numpy as np

from wp5_config import Context, Result


def mm(x: Optional[float]) -> str:
    return "-" if x is None else f"{x*1e3:.2f}"


def fmtN(x: float) -> str:
    return f"{x:,.1f}"


def MPa(x: float) -> str:
    return f"{x/1e6:.1f}"


def ms(x: Optional[float]) -> str:
    if x is None or not np.isfinite(x):
        return "inf" if x is not None and x > 0 else "-"
    return f"{x:+.3f}"


def all_warnings(res: Result) -> list[str]:
    return res["load_warnings"] + res["validation"] + res["wp4_consistency"]


def report_md(res: Result, ctx: Context) -> str:
    cfg = ctx.cfg
    s = cfg["shell"]
    w4 = ctx.wp4
    base = res["baseline"]
    base_label = f"{base['material']}, {'pressurised (5 bar)' if base['pressurised'] else 'unpressurised'}"
    out = [f"# WP5 main structural shell - {cfg['mission']['name']}\n"]

    if w4["fallbacks_used"]:
        out.append("> **NOT FOR SUBMISSION: placeholder WP4 values were used for: "
                   + "; ".join(w4["fallbacks_used"]) + ".** Rerun without `--allow-fallback` "
                   "once the WP4 files are complete.\n")
    warns = all_warnings(res)
    if warns:
        out.append("**Warnings:**\n")
        out += [f"- {w}" for w in warns]
        out.append("")
    out.append(f"Baseline design (used for every single-design result below): **{base_label}**, "
               f"t1 = {mm(base['t1_m'])} mm, structure mass {base['m_struct_kg']:.2f} kg.\n")

    # inputs taken from WP4
    out.append("## Inputs taken from WP4\n")
    out.append(f"Source: `{w4['source']}`\n")
    out.append("| Quantity | Value |\n|---|---|")
    sf = cfg["safety_factors"]
    rows = [("Launch load factors (axial / lateral)", f"{ctx.n_axial:.2f} g / {ctx.n_lateral:.2f} g"),
            ("Design limit load factor DLL = KQ KM KP", f"{sf['KQ']} x {sf['model_factor']} x "
                                                         f"{sf['project_factor']} = {ctx.DLL:.3f}"),
            ("Joints (L-brackets, bolts): FOSY KLD DLL (= WP4)", f"{ctx.SF:.3f}"),
            ("Shell buckling: FOS_buckling DLL" + (" KLD" if sf.get("apply_KLD_to_shell") else ""),
             f"{ctx.SF_buckling:.3f}"),
            ("Pressure factor (5 bar hoop stress)", f"{ctx.SF_pressure:.3f}"),
            ("Solar array mass per unit", f"{w4['system_mass_kg']:.3f} kg"),
            ("Units x fittings per unit", f"{cfg['solar_arrays']['n_units']} x {w4['n_fittings_per_unit']}"),
            ("WP4 interface resultant (largest force magnitude per fitting, limit load)",
             f"{fmtN(w4['resultant_N'])} N" + (f" ({w4['n_load_vectors']} load vectors)" if w4.get('n_load_vectors') else "")),
            ("WP4 mass of one fitting", f"{w4['mass_per_fitting_kg']*1e3:.1f} g"),
            ("WP4 wall assumption", f"{w4.get('wall_material', '-')}, {mm(w4.get('wall_nominal_thickness_m', 0))} mm")]
    out += [f"| {a} | {b} |" for a, b in rows]
    out.append("")
    d = w4.get("wp4_design")
    if d:
        out.append(f"Selected WP4 fitting ({w4.get('wp4_design_source', '-')}):\n")
        keys = [k for k in ("lug_material", "fastener_material", "D1_m", "w_m", "t1_m", "fastener_size",
                            "rows_per_column", "columns_per_side", "pitch_factor", "edge_factor", "t2_m", "t3_m")
                if k in d]
        out.append("| " + " | ".join(keys) + " |\n|" + "---|" * len(keys))
        out.append("| " + " | ".join(mm(d[k]) if k.endswith("_m") else str(d[k]) for k in keys) + " |\n")
    if w4.get("wp4_MS"):
        out.append("Margins of safety from WP4's own `evaluate()` (WP4 wall):\n")
        out.append("| " + " | ".join(w4["wp4_MS"]) + " |\n|" + "---|" * len(w4["wp4_MS"]))
        out.append("| " + " | ".join(ms(v) for v in w4["wp4_MS"].values()) + " |\n")
    rc = res.get("wp4_recheck")
    if rc:
        out.append(f"### WP4 fitting re-checked on the WP5 baseline shell ({rc['material']}, "
                   f"nominal {mm(rc['t_shell_m'])} mm)\n")
        if rc["error"]:
            out.append(f"Not possible: {rc['error']}\n")
        else:
            out.append("| " + " | ".join(rc["MS"]) + " |\n|" + "---|" * len(rc["MS"]))
            out.append("| " + " | ".join(ms(v) for v in rc["MS"].values()) + " |\n")
            out.append(f"Fitting mass on this shell: {rc['mass_per_fitting_kg']*1e3:.1f} g "
                       f"(local wall reinforcement {rc['wall_local_kg']*1e3:.1f} g) - "
                       f"**{'feasible' if rc['feasible'] else 'NOT feasible'}**.\n")
    dm = res.get("dry_mass")
    if dm:
        out.append(f"Dry mass check: WP5 baseline {dm['wp5_dry_kg']:.1f} kg vs WP2 {dm['wp2_dry_kg']:.1f} kg "
                   f"({dm['diff_pct']:+.1f} %).\n")

    # 5.4
    out.append("## 5.4 Sandwich panels and tank attachments\n")
    out.append(f"Sandwich panel (2 x {cfg['sandwich']['n_layers_per_face']} fabric layers + "
               f"{mm(cfg['sandwich']['t_core_m'])} mm Nomex): **{res['sandwich_kg_m2']:.3f} kg/m2**\n")
    trans, closing = res["panel_masses"]
    out.append("| Panel | Mass [kg] |\n|---|---|")
    out += [f"| {n} | {m:.2f} |" for n, m in {**trans, **closing}.items()]
    ratio = "F_WP4 / F_att (brief, literal)" if cfg["tank_attachments"]["use_brief_ratio_literally"] else "F_att / F_WP4"
    out.append(f"\nTank attachments (scaled from the WP4 fitting, ratio = {ratio}):\n")
    out.append("| n | F per attachment [N] | ratio | mass each [g] | total [g] |\n|---|---|---|---|---|")
    for r in res["tank_rows"]:
        star = " **(chosen)**" if r is res["tank_best"] else ""
        out.append(f"| {r['n']}{star} | {fmtN(r['F_att_N'])} | {r['ratio']:.3f} | {r['m_one_kg']*1e3:.1f} | {r['m_all_kg']*1e3:.1f} |")
    out.append("")

    # 5.2/5.3/5.6
    out.append(f"## 5.2-5.3 Shell sizing (R = {mm(s['R_m'])} mm, L = {mm(s['L_m'])} mm)\n")
    out.append(f"Compressive load: `{s['compressive_load']}`, pressure relief: "
               f"{'on' if s['include_pressure_relief'] else 'off'}, lateral bending: "
               f"{'on' if s['include_lateral_bending'] else 'off'}.\n")
    out.append("| Material | 5 bar | t1 [mm] | driver | sigma applied [MPa] | sigma_cr Euler [MPa] | "
               "sigma_cr shell [MPa] | MS pressure | MS Euler | MS shell | m_struct [kg] | m_total [kg] | iterations |")
    out.append("|" + "---|" * 13)
    for r in res["designs"]:
        b = r["buckling"]
        it = f"{len(r['history'])}" + ("" if r["converged"] else " (NOT converged)")
        out.append(f"| {r['material']} | {'yes' if r['pressurised'] else 'no'} | {mm(r['t1_m'])} | {r['driver']} | "
                   f"{MPa(b['sig'])} | {MPa(b['sig_cr_euler'])} | {MPa(b['sig_cr_shell'])} | {ms(b['MS_pressure'])} | "
                   f"{ms(b['MS_euler'])} | {ms(b['MS_shell'])} | {r['m_struct_kg']:.2f} | {r['m_total_kg']:.1f} | {it} |")
    out.append("")
    drivers = {r["driver"] for r in res["designs"]}
    if drivers == {"minimum gauge"}:
        out.append("> Every design is set by the minimum gauge: buckling and pressure are not active. "
                   "Justify `shell.t_min_gauge_m` in the report.\n")

    out.append(f"### Mass breakdown, baseline ({base_label})\n")
    out.append("| Item | Mass [kg] |\n|---|---|")
    out += [f"| {k.replace('_', ' ')} | {v:.3f} |" for k, v in base["masses_kg"].items()]
    out.append(f"| **structure total** | **{base['m_struct_kg']:.3f}** |")
    lo = base["loads"]
    out.append(f"\nLimit loads into the shell (lateral acting along x or y): Bx = {fmtN(lo['Bx_N'])} N, "
               f"By = {fmtN(lo['By_N'])} N, Bz = {fmtN(lo['Bz_N'])} N, base bending moment = "
               f"{fmtN(lo['M_base_Nm'])} Nm.\n")

    # 5.5
    la = cfg["l_attachments"]
    out.append(f"## 5.5 L-attachments (baseline shell, t1 = {mm(base['t1_m'])} mm)\n")
    out.append(f"Attachment load = (tangential, radial, axial) limit load on the most loaded bracket; "
               f"radial peak factor {la['radial_peak_factor']:.2f}. Bracket {la['material']}, "
               f"bolts {la['fastener_material']}.\n")
    out.append("| Panel | mass [kg] | n | F (t, r, a) [N] | bolt | b [mm] | t [mm] | MS bend | MS bear bracket | "
               "MS pull bracket | MS bear wall | MS pull wall | MS bolt | wall local [mm] | mass each [g] |")
    out.append("|" + "---|" * 15)
    for p in lo["panels"] + lo["closing"]:
        b = p["bracket"]
        F = " / ".join(f"{f:.0f}" for f in p["F_att_N"])
        out.append(f"| {p['name']} | {p['mass_kg']:.1f} | {p['n_att']} | {F} | {b['n_bolts_per_leg']}x{b['size']} | "
                   f"{mm(b['b_m'])} | {mm(b['t_m'])} | {ms(b['MS_bend'])} | {ms(b['MS_bear_bracket'])} | "
                   f"{ms(b['MS_pull_bracket'])} | {ms(b['MS_bear_wall'])} | {ms(b['MS_pull_wall'])} | "
                   f"{ms(b['MS_bolt'])} | {mm(b['t_wall_local_m'])} | {b['mass_kg']*1e3:.1f} |")
    out.append("")

    # 5.1/5.3 geometry sweep at constant volume
    g = res.get("geometry")
    if g:
        gs = cfg["geometry_sweep"]
        out.append("## 5.1/5.3 Shell geometry at constant volume\n")
        out.append(f"The shell radius equals the radius of an Ariane 6 standard launch adapter, "
                   f"D = {', '.join(f'{d*1e3:.0f}' for d in cfg['launcher']['adapter_diameters_m'])} mm "
                   f"(Ariane 6 User's Manual, Issue 2 Rev 0, March 2021, 5.1 and Table 5.4.1a). "
                   f"Required internal volume **V = {g['V_m3']:.3f} m3** ({g['V_note']}). For every radius the "
                   f"cylinder length follows from V = pi R^2 L" +
                   (" + 4/3 pi R^3 (hemispherical caps, pressurised case only)" if cfg["shell"]["end_caps"] == "hemispherical"
                    and cfg["volume"].get("caps_hold_propellant", True) else "") +
                   f". Each geometry runs the full mass loop. Best = lowest `{g['objective']}` among the "
                   f"feasible ones (converged, all margins >= 0, R, L and t1 inside the bounds, geometric "
                   f"checks passed).\n")
        out.append("| Material | 5 bar | best R [m] | L [m] | H [m] | L/D | t1 [mm] | driver | MS Euler | MS shell | "
                   "m_struct [kg] |\n|---|---|---|---|---|---|---|---|---|---|---|")
        for (m, p), r in g["best"].items():
            out.append(f"| {m} | {'yes' if p else 'no'} | {r['R_m']:.3f} | {r['L_m']:.3f} | {r['H_m']:.3f} | "
                       f"{r['L_over_D']:.2f} | {mm(r['t1_m'])} | {r['driver']} | {ms(r['MS_euler'])} | "
                       f"{ms(r['MS_shell'])} | {r['m_struct_kg']:.2f} |")
        if not g["best"]:
            out.append("| - | - | no feasible geometry in the range | | | | | | | | |")
        if g.get("applied"):
            out.append(f"\n**Design geometry set from the sweep** (`use_best_geometry`): R = {g['applied']['R_m']:.3f} m, "
                       f"L = {g['applied']['L_m']:.3f} m. All single-design results below use it.\n")
        else:
            out.append(f"\nThe design still uses R = {cfg['shell']['R_m']} m, L = {cfg['shell']['L_m']} m from "
                       f"`wp5_design.json`; set `geometry_sweep.use_best_geometry` to use the best one.\n")
        bl = cfg["baseline"]
        rows = [r for r in g["rows"] if r["material"] == bl["material"] and r["pressurised"] == bl["pressurised"]]
        out.append(f"All geometries for the baseline ({bl['material']}, {'5 bar' if bl['pressurised'] else 'no pressure'})"
                   f" - every case is in `geometry_sweep.csv`:\n")
        out.append("| R [m] | L [m] | H [m] | L/D | t1 [mm] | driver | sigma [MPa] | sigma_cr Euler [MPa] | "
                   "sigma_cr shell [MPa] | MS Euler | MS shell | m_struct [kg] | feasible | problems |")
        out.append("|" + "---|" * 14)
        bb = g["best"].get((bl["material"], bl["pressurised"]))
        for r in rows:
            star = " **(best)**" if r is bb else ""
            if "m_struct_kg" not in r:
                out.append(f"| {r['R_m']:.3f} | {r['L_m']:.3f} | - | - | - | - | - | - | - | - | - | - | NO | "
                           f"{'; '.join(r['problems'])} |")
                continue
            out.append(f"| {r['R_m']:.3f}{star} | {r['L_m']:.3f} | {r['H_m']:.3f} | {r['L_over_D']:.2f} | {mm(r['t1_m'])} | "
                       f"{r['driver']} | {MPa(r['sig_Pa'])} | {MPa(r['sig_cr_euler_Pa'])} | {MPa(r['sig_cr_shell_Pa'])} | "
                       f"{ms(r['MS_euler'])} | {ms(r['MS_shell'])} | {r['m_struct_kg']:.2f} | "
                       f"{'yes' if r['feasible'] else 'NO'} | {'; '.join(r['problems']) or '-'} |")
        out.append("")

    # 5.6
    out.append("## 5.6 Bounds and sensitivity\n")
    out.append("| Variable | Value | Bounds | OK |\n|---|---|---|---|")
    for k, v in res["bounds"].items():
        out.append(f"| {k} | {v['value']:.4f} | [{v['lo']}, {v['hi']}] | {'yes' if v['ok'] else 'NO'} |")
    d = cfg["sensitivity"]["delta_fraction"] * 100
    out.append(f"\nSensitivity of the baseline structure mass ({res['sensitivity'][0]['base_kg']:.2f} kg, "
               f"+-{d:.0f} %):\n" if res["sensitivity"] else "")
    out.append(f"| Parameter | -{d:.0f} % | +{d:.0f} % |\n|---|---|---|")
    out += [f"| {r['parameter']} | {r['low_pct']:+.2f} % | {r['high_pct']:+.2f} % |" for r in res["sensitivity"]]
    out.append("")

    # trade-off
    crit = cfg["tradeoff"]["criteria"]
    out.append(f"## 5.2 Material trade-off ({'pressurised' if cfg['tradeoff']['pressurised'] else 'unpressurised'})\n")
    out.append("| Material | " + " | ".join(f"{c} (w={crit[c]['weight']})" for c in crit) + " | Weighted total |")
    out.append("|" + "---|" * (len(crit) + 2))
    for r in res["tradeoff"]:
        cells = [f"{r['raw'][c]:.2f} -> {r['scores'][c]:.2f}" for c in crit]
        out.append(f"| {r['material']} | " + " | ".join(cells) + f" | **{r['weighted_total']:.2f}** |")
    if res["tradeoff"] and res["tradeoff"][0]["material"] != base["material"]:
        out.append(f"\n> Trade-off winner is **{res['tradeoff'][0]['material']}**, baseline is "
                   f"{base['material']}: update `baseline.material` once the trade-off is final.")
    out.append("")

    # 5.7
    out.append("## 5.7 Meteoroids and orbital debris\n")
    out.append(f"Wall: baseline shell t1 = {mm(base['t1_m'])} mm {base['material']}.\n")
    out.append("| Particle | d [mm] | mass [g] | penetration [mm] | result | critical d [mm] |\n|---|---|---|---|---|---|")
    for p in res["penetration"]:
        out.append(f"| {p['name']} | {p['d_m']*1e3:.3f} | {p['mass_g']:.2e} | {mm(p['t_m'])} | "
                   f"{'PENETRATES' if p['penetrates'] else 'stopped'} | {p['d_crit_m']*1e3:.3f} |")
    im = res["impact"]
    if im:
        out.append(f"\nImpact probability, A = {im['A_m2']:.2f} m2, T = {im['T_yr']} yr "
                   "(N = flux A T, P = 1 - exp(-N)):\n")
        out.append("| Particle | critical d [mm] | expected penetrating impacts N | P(penetration) |\n|---|---|---|---|")
        out += [f"| {p['name']} | {p['d_crit_m']*1e3:.3f}{' (extrapolated)' if p['extrapolated'] else ''} | "
                f"{p['N']:.3e} | {p['P_pen']:.3e} |" for p in im["penetration"]]
        out.append("\n| d >= [mm] | expected impacts N | P(>= 1) |\n|---|---|---|")
        out += [f"| {r['d_m']*1e3:.3f} | {r['N']:.3e} | {r['P_hit']:.3e} |" for r in im["rows"]]
    else:
        out.append(f"\nNo flux data in `{cfg['debris']['flux_csv']}` (export from ORDEM 3.2 / MASTER).")
    if res["plots"]:
        out.append("\n## Figures\n")
        out += [f"![{p}]({p})" for p in res["plots"]]
    return "\n".join(out) + "\n"


def print_summary(res: Result, ctx: Context) -> None:
    w4 = ctx.wp4
    base = res["baseline"]
    print(f"\nWP4 link: {w4['source']} | n_axial {ctx.n_axial:.2f} g, n_lateral {ctx.n_lateral:.2f} g | "
          f"SF joints {ctx.SF:.3f}, buckling {ctx.SF_buckling:.3f} | fitting {w4['mass_per_fitting_kg']*1e3:.1f} g, "
          f"resultant {w4['resultant_N']:.0f} N")
    for w in all_warnings(res):
        print(f"  WARNING: {w}")
    print(f"\nFixed (non-WP5) mass {res['fixed_mass_kg']:.1f} kg | sandwich {res['sandwich_kg_m2']:.3f} kg/m2 | "
          f"tank attachments: {res['tank_best']['n']} x {res['tank_best']['m_one_kg']*1e3:.1f} g")
    print(f"\n  {'material':<13}{'5bar':>5}{'t1[mm]':>8}{'driver':>15}{'MS Euler':>10}{'MS shell':>10}"
          f"{'m_str[kg]':>11}{'m_tot[kg]':>11}")
    for r in res["designs"]:
        b = r["buckling"]
        tag = "  <- baseline" if r is base else ""
        print(f"  {r['material']:<13}{'yes' if r['pressurised'] else 'no':>5}{r['t1_m']*1e3:>8.2f}{r['driver']:>15}"
              f"{b['MS_euler']:>10.1f}{b['MS_shell']:>10.3f}{r['m_struct_kg']:>11.2f}{r['m_total_kg']:>11.1f}{tag}")
    g = res.get("geometry")
    if g:
        print(f"\nGeometry sweep at V = {g['V_m3']:.3f} m3 ({g['V_note']}):")
        for (m, p), r in g["best"].items():
            print(f"  best {m:<13} {'5 bar' if p else 'no pres.':<8} R = {r['R_m']:.3f} m, L = {r['L_m']:.3f} m, "
                  f"H = {r['H_m']:.3f} m, t1 = {r['t1_m']*1e3:.2f} mm ({r['driver']}), m_struct = {r['m_struct_kg']:.2f} kg")
        if not g["best"]:
            print("  no feasible geometry in the range - see geometry_sweep.csv")
        if g.get("applied"):
            print(f"  -> design geometry set to R = {g['applied']['R_m']:.3f} m, L = {g['applied']['L_m']:.3f} m")
    print("\nTrade-off (weighted total, higher = better):")
    for r in res["tradeoff"]:
        print(f"  {r['material']:13s} {r['weighted_total']:.2f}")
    print(f"\nSensitivity of baseline structure mass ({base['material']}):")
    for r in res["sensitivity"]:
        print(f"  {r['parameter']:<45}{r['low_pct']:+7.2f} %{r['high_pct']:+8.2f} %")
    if w4["fallbacks_used"]:
        print("\n  *** PLACEHOLDER WP4 VALUES USED - results are NOT final ***")
