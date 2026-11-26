"""Markdown report + console summary for WP5 (same style as wp4/report.py)."""

from __future__ import annotations

import math

import numpy as np

from wp5_config import Context, Result


def mm(x: float) -> str:
    return f"{x*1e3:.2f}"


def fmtN(x: float) -> str:
    return f"{x:,.1f}"


def MPa(x: float) -> str:
    return f"{x/1e6:.1f}"


def ms(x: float) -> str:
    return "inf" if not np.isfinite(x) else f"{x:+.3f}"


def report_md(res: Result, ctx: Context) -> str:
    cfg = ctx.cfg
    s = cfg["shell"]
    w4 = ctx.wp4
    out = [f"# WP5 main structural shell - {cfg['mission']['name']}\n"]

    warns = res["load_warnings"] + res["validation"] + res["wp4_consistency"]
    if warns:
        out.append("**Warnings:**\n")
        out += [f"- {w}" for w in warns]
        out.append("")

    # inputs taken from WP4
    out.append("## Inputs taken from WP4\n")
    out.append(f"Source: `{w4['source']}`\n")
    out.append("| Quantity | Value |\n|---|---|")
    rows = [("Launch load factors (axial / lateral)", f"{ctx.n_axial:.2f} g / {ctx.n_lateral:.2f} g"),
            ("Load factor (mechanical, = WP4)", f"{ctx.SF:.3f}"),
            ("Load factor buckling", f"{ctx.SF_buckling:.3f}"),
            ("Pressure factor", f"{ctx.SF_pressure:.3f}"),
            ("Solar array / RTG mass per unit", f"{w4['system_mass_kg']:.3f} kg"),
            ("Units x fittings per unit", f"{cfg['solar_arrays']['n_units']} x {w4['n_fittings_per_unit']}"),
            ("WP4 interface resultant (max per fitting)", f"{fmtN(w4['resultant_N'])} N"),
            ("WP4 mass of one fitting", f"{w4['mass_per_fitting_kg']*1e3:.1f} g"),
            ("WP4 wall assumption", f"{w4.get('wall_material', '-')}, {mm(w4.get('wall_nominal_thickness_m', 0))} mm")]
    out += [f"| {a} | {b} |" for a, b in rows]
    out.append("")

    # 5.4
    out.append("## 5.4 Sandwich panels and tank attachments\n")
    out.append(f"Sandwich panel (2 x {cfg['sandwich']['n_layers_per_face']} fabric layers + "
               f"{mm(cfg['sandwich']['t_core_m'])} mm Nomex): **{res['sandwich_kg_m2']:.3f} kg/m2**\n")
    trans, closing = res["panel_masses"]
    out.append("| Panel | Mass [kg] |\n|---|---|")
    out += [f"| {n} | {m:.2f} |" for n, m in {**trans, **closing}.items()]
    out.append("\nTank attachments (scaled from the WP4 fitting):\n")
    out.append("| n | F per attachment [N] | ratio | mass each [g] | total [g] |\n|---|---|---|---|---|")
    for r in res["tank_rows"]:
        star = " **(chosen)**" if r is res["tank_best"] else ""
        out.append(f"| {r['n']}{star} | {fmtN(r['F_att_N'])} | {r['ratio']:.3f} | {r['m_one_kg']*1e3:.1f} | {r['m_all_kg']*1e3:.1f} |")
    out.append("")

    # 5.2/5.3/5.6
    out.append(f"## 5.2-5.3 Shell sizing (R = {mm(s['R_m'])} mm, L = {mm(s['L_m'])} mm)\n")
    out.append("| Material | 5 bar | t1 [mm] | driver | sigma applied [MPa] | sigma_cr Euler [MPa] | "
               "sigma_cr shell [MPa] | MS Euler | MS shell | m_struct [kg] | m_total [kg] | iterations |")
    out.append("|" + "---|" * 12)
    for r in res["designs"]:
        b = r["buckling"]
        out.append(f"| {r['material']} | {'yes' if r['pressurised'] else 'no'} | {mm(r['t1_m'])} | {r['driver']} | "
                   f"{MPa(b['sig'])} | {MPa(b['sig_cr_euler'])} | {MPa(b['sig_cr_shell'])} | {ms(b['MS_euler'])} | "
                   f"{ms(b['MS_shell'])} | {r['m_struct_kg']:.2f} | {r['m_total_kg']:.1f} | {len(r['history'])} |")
    out.append("")

    first = next(r for r in res["designs"] if not r["pressurised"])
    out.append(f"### Mass breakdown, {first['material']} (unpressurised)\n")
    out.append("| Item | Mass [kg] |\n|---|---|")
    out += [f"| {k.replace('_', ' ')} | {v:.3f} |" for k, v in first["masses_kg"].items()]
    lo = first["loads"]
    out.append(f"\nLimit loads into the shell: Bx = {fmtN(lo['Bx_N'])} N, By = {fmtN(lo['By_N'])} N, "
               f"Bz = {fmtN(lo['Bz_N'])} N, base bending moment = {fmtN(lo['M_base_Nm'])} Nm.\n")

    # 5.5
    out.append(f"## 5.5 L-attachments ({first['material']} shell, t1 = {mm(first['t1_m'])} mm)\n")
    out.append("| Panel | mass [kg] | n | bolt | b [mm] | t [mm] | MS bend | MS bear bracket | MS pull bracket | "
               "MS bear wall | MS pull wall | wall local [mm] | mass each [g] |")
    out.append("|" + "---|" * 13)
    for p in lo["panels"] + lo["closing"]:
        b = p["bracket"]
        out.append(f"| {p['name']} | {p['mass_kg']:.1f} | {p['n_att']} | {b['n_bolts_per_leg']}x{b['size']} | {mm(b['b_m'])} | {mm(b['t_m'])} | "
                   f"{ms(b['MS_bend'])} | {ms(b['MS_bear_bracket'])} | {ms(b['MS_pull_bracket'])} | "
                   f"{ms(b['MS_bear_wall'])} | {ms(b['MS_pull_wall'])} | {mm(b['t_wall_local_m'])} | {b['mass_kg']*1e3:.1f} |")
    out.append("")

    # 5.3 sweep
    if res["sweep"]:
        out.append(f"## 5.3 Radius sweep ({cfg['radius_sweep']['material']})\n")
        out.append("| R [m] | L [m] | t1 [mm] | driver | MS shell | m_struct [kg] | panels fit |\n|---|---|---|---|---|---|---|")
        for r in res["sweep"]:
            out.append(f"| {r['R_m']:.2f} | {r['L_m']:.2f} | {mm(r['t1_m'])} | {r['driver']} | {ms(r['MS_shell'])} | "
                       f"{r['m_struct_kg']:.2f} | {'yes' if r['fits'] else 'NO'} |")
        out.append("")

    # 5.6
    out.append("## 5.6 Bounds and sensitivity\n")
    out.append("| Variable | Value | Bounds | OK |\n|---|---|---|---|")
    for k, v in res["bounds"].items():
        out.append(f"| {k} | {v['value']:.4f} | [{v['lo']}, {v['hi']}] | {'yes' if v['ok'] else 'NO'} |")
    d = cfg["sensitivity"]["delta_fraction"] * 100
    out.append(f"\nSensitivity of the structure mass ({cfg['sensitivity']['material']}, +-{d:.0f} %):\n")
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
    out.append("")

    # 5.7
    out.append("## 5.7 Meteoroids and orbital debris\n")
    out.append(f"| Particle | mass [g] | penetration [mm] | vs shell t1 = {mm(first['t1_m'])} mm |\n|---|---|---|---|")
    for p in res["penetration"]:
        out.append(f"| {p['name']} | {p['mass_g']:.2e} | {mm(p['t_m'])} | "
                   f"{'PENETRATES' if p['t_m'] > first['t1_m'] else 'stopped'} |")
    if res["impact"]:
        im = res["impact"]
        out.append(f"\nImpact probability, A = {im['A_m2']:.2f} m2, T = {im['T_yr']} yr:\n")
        out.append("| d >= [mm] | expected impacts N | P(>= 1) |\n|---|---|---|")
        out += [f"| {r['d_m']*1e3:.3f} | {r['N']:.3e} | {r['P_hit']:.3e} |" for r in im["rows"]]
    else:
        out.append(f"\nNo flux data in `{cfg['debris']['flux_csv']}` (export from ORDEM 3.2 / MASTER).")
    if res["plots"]:
        out.append("\n## Figures\n")
        out += [f"![{p}]({p})" for p in res["plots"]]
    return "\n".join(out) + "\n"


def print_summary(res: Result, ctx: Context) -> None:
    w4 = ctx.wp4
    print(f"\nWP4 link: {w4['source']} | n_axial {ctx.n_axial:.2f} g, n_lateral {ctx.n_lateral:.2f} g | "
          f"SF {ctx.SF:.3f} (buckling {ctx.SF_buckling:.3f}) | fitting {w4['mass_per_fitting_kg']*1e3:.1f} g, "
          f"resultant {w4['resultant_N']:.0f} N")
    for w in res["load_warnings"] + res["validation"] + res["wp4_consistency"]:
        print(f"  WARNING: {w}")
    print(f"\nFixed (non-WP5) mass {res['fixed_mass_kg']:.1f} kg | sandwich {res['sandwich_kg_m2']:.3f} kg/m2 | "
          f"tank attachments: {res['tank_best']['n']} x {res['tank_best']['m_one_kg']*1e3:.1f} g")
    print(f"\n  {'material':<13}{'5bar':>5}{'t1[mm]':>8}{'driver':>15}{'MS Euler':>10}{'MS shell':>10}"
          f"{'m_str[kg]':>11}{'m_tot[kg]':>11}")
    for r in res["designs"]:
        b = r["buckling"]
        print(f"  {r['material']:<13}{'yes' if r['pressurised'] else 'no':>5}{r['t1_m']*1e3:>8.2f}{r['driver']:>15}"
              f"{b['MS_euler']:>10.1f}{b['MS_shell']:>10.3f}{r['m_struct_kg']:>11.2f}{r['m_total_kg']:>11.1f}")
    print("\nTrade-off (weighted total, higher = better):")
    for r in res["tradeoff"]:
        print(f"  {r['material']:13s} {r['weighted_total']:.2f}")
    print("\nSensitivity of structure mass:")
    for r in res["sensitivity"]:
        print(f"  {r['parameter']:<45}{r['low_pct']:+7.2f} %{r['high_pct']:+8.2f} %")
