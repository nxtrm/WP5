"""Tests for the WP5 tool. Run from the repo root or wp5/:  python -m pytest wp5/tests

Uses tests/fixtures/wp4 (TEST DATA, not the real WP4 inputs) so the tests do not
depend on the WP4 team's files.
"""

from __future__ import annotations

import copy
import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
WP5 = os.path.dirname(HERE)
sys.path.insert(0, WP5)

import wp5_config as C  # noqa: E402
import wp5_tool as T    # noqa: E402

FIX = os.path.join(HERE, "fixtures", "wp4")


def write_design(tmp_path, **wp4_paths) -> str:
    """Write a WP4 JSON snapshot fixture and point the copied WP5 config at it."""
    with open(os.path.join(WP5, "wp5_design.json")) as f:
        d = json.load(f)
    with open(os.path.join(FIX, "design_space.json")) as f:
        shared = json.load(f)
    wp4_values = shared["wp5_interface"]
    selected = wp4_values["selected_design"]
    wall_mass = ((selected["t3_m"] - shared["wall"]["nominal_thickness_m"])
                 * 0.115 * selected["w_m"] * shared["materials"]["Al7075-T73"]["density"])
    interface = {
        "schema_version": 2,
        "materials": shared["materials"],
        "fasteners": shared["fasteners"],
        "safety_factors": dict(shared["safety_factors"], KQ=wp4_values["KQ"], KLD=wp4_values["KLD"]),
        "analysis_options": {
            "pull_through_shear_diameter": "Dfo",
            "pull_through_criterion": "shear",
        },
        "wall": shared["wall"],
        "loads": {"system_mass_kg": shared["loads"]["system_mass_kg"],
                  "n_fittings": shared["loads"]["n_fittings"]},
        "launch": {
            "launch_axis_index": wp4_values["launch_axis_index"],
            "n_axial_g": 6.0,
            "n_lateral_g": math.hypot(1.0, 1.5),
        },
        "interface_load": {
            "resultant_N": math.sqrt(1000**2 + 1500**2 + 2000**2),
            "resultant_case": "LC1",
            "n_load_vectors": 2,
            "F1_max_N": 800.0,
        },
        "tradeoff": shared["tradeoff"],
        "selected_design": selected,
        "selected_design_source": selected["source"],
        "evaluation": {
            "mass_per_fitting_kg": 0.1667 + 0.0574 + 0.0862 + wall_mass,
            "mass_breakdown_kg": {
                "flanges": 0.1667, "backplate": 0.0574, "fasteners": 0.0862,
                "wall_local": wall_mass,
            },
            "MS": {
                "lug_oblique": 1.105, "lug_bending": 0.001, "bp_bearing": 4.7,
                "bp_bearing_thermal": 0.275, "bp_pull_through": 0.081,
                "wall_bearing": 4.5, "wall_bearing_thermal": 0.0, "wall_pull_through": 0.0,
            },
            "min_MS": 0.0,
            "feasible": True,
            "warnings": [],
        },
    }
    interface_path = tmp_path / "wp4_interface.json"
    interface_path.write_text(json.dumps(interface))
    d["wp4"]["interface_path"] = str(interface_path)
    d["wp4"].update(wp4_paths)
    p = tmp_path / "wp5_design.json"
    p.write_text(json.dumps(d))
    return str(p)


@pytest.fixture
def cfg(tmp_path):
    return C.load_config(write_design(tmp_path))


@pytest.fixture
def ctx(cfg):
    return C.Context(cfg)


# --------------------------------------------------------------------------- WP4 JSON interface

def test_wp4_json_snapshot_supplies_all_values(cfg):
    w = cfg["wp4_resolved"]
    # final WP4 format: 6 load columns, only the 3 forces count for the resultant
    assert w["resultant_N"] == pytest.approx(math.sqrt(1000**2 + 1500**2 + 2000**2))
    assert w["resultant_case"] == "LC1"
    assert w["F1_max_N"] == 800.0                       # (name, F1, F2) triples
    assert w["launch_axis_index"] == 2
    assert cfg["launcher"]["n_axial_g"] == 6.0          # accel_g[2]
    assert cfg["launcher"]["n_lateral_g"] == pytest.approx(math.hypot(1.0, 1.5))


def test_selected_design_evaluation_is_read_from_snapshot(cfg):
    w = cfg["wp4_resolved"]
    assert w["mass_per_fitting_kg"] == pytest.approx(sum(w["wp4_mass_breakdown_kg"].values()))
    assert w["wp4_feasible"] is True
    assert w["wp4_design"]["fastener_size"] == "M6"
    assert not any("report states" in x for x in cfg["load_warnings"])  # stub mass ~ report 354.9 g


def test_snapshot_values_are_used_without_comparison_to_wp5_config(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    interface_path = d["wp4"]["interface_path"]
    interface = json.loads(open(interface_path).read())
    interface["selected_design"]["t1_m"] = 0.007
    interface["evaluation"]["mass_per_fitting_kg"] = 0.987
    interface["evaluation"]["min_MS"] = -0.5
    interface["evaluation"]["feasible"] = False
    open(interface_path, "w").write(json.dumps(interface))
    open(p, "w").write(json.dumps(d))
    cfg = C.load_config(p)
    w = cfg["wp4_resolved"]
    assert w["wp4_design"]["t1_m"] == 0.007
    assert w["mass_per_fitting_kg"] == 0.987
    assert w["wp4_min_MS"] == -0.5
    assert w["wp4_feasible"] is False


def test_missing_wp4_snapshot_stops_by_default(tmp_path):
    with pytest.raises(SystemExit, match="WP4 interface JSON"):
        C.load_config(write_design(tmp_path, interface_path="missing.json"))


def test_safety_factors_match_wp4_report(ctx):
    """WP4 report eq. 3.2: DLL 1.725, DYL 2.588; buckling uses DLL x FOS_buckling (no KLD)."""
    assert ctx.DLL == pytest.approx(1.725)
    assert ctx.SF == pytest.approx(2.5875)
    assert ctx.SF_buckling == pytest.approx(1.725 * 1.25)
    assert ctx.cfg["safety_factors"]["KQ"] == pytest.approx(1.25)
    assert ctx.cfg["safety_factors"]["KLD"] == pytest.approx(1.2)


def test_tradeoff_uses_wp4_scores_and_weights(cfg):
    assert cfg["tradeoff"]["criteria"]["mass"]["weight"] == pytest.approx(0.55)
    assert cfg["tradeoff_scores"]["Al7075-T73"]["cost"] == 3.8          # from WP4
    assert cfg["tradeoff_scores"]["AlLi2195-T8"]["cost"] == 1.2         # WP5-only material


def test_different_wp5_wall_is_flagged_without_live_wp4_recheck(cfg):
    r = dict(material="MgAZ31B-H24", t1_m=0.002)
    msgs = T.wp4_consistency(r, C.Context(cfg))
    assert any("assumes wall material" in m for m in msgs)
    assert any("were not recalculated" in m for m in msgs)


def test_missing_launch_values_are_required(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    interface_path = d["wp4"]["interface_path"]
    interface = json.loads(open(interface_path).read())
    del interface["launch"]
    open(interface_path, "w").write(json.dumps(interface))
    with pytest.raises(SystemExit, match="launch.n_axial_g"):
        C.load_config(p)


def test_invalid_wp4_snapshot_schema_stops(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    open(d["wp4"]["interface_path"], "w").write(json.dumps({"schema_version": 1}))
    with pytest.raises(SystemExit, match="schema_version"):
        C.load_config(p)


def test_baseline_must_be_a_shell_material(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["baseline"]["material"] = "Unobtainium"
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="baseline.material"):
        C.load_config(p)


# --------------------------------------------------------------------------- hand calculations

def test_hoop_thickness(ctx):
    m = ctx.mats["Al7075-T73"]
    p = ctx.SF_pressure * ctx.cfg["shell"]["p_internal_Pa"]
    assert T.t_pressure(0.5, m, ctx) == pytest.approx(p * 0.5 / m["Fty"])


def test_euler_thin_tube():
    m = {"E": 70e9}
    # I/A = R^2/2 -> sigma = pi^2 E R^2 / (2 L^2)
    assert T.sigma_euler(0.5, 1e-3, 2.0, m) == pytest.approx(math.pi**2 * 70e9 * 0.25 / 8)


def test_k_min_is_minimum_of_eq_4_4():
    m = {"nu": 0.33}
    R, t, L = 0.5, 1e-3, 1.6
    k, lam = T.k_min(R, t, L, m)
    c = 12 * L**4 * (1 - 0.33**2) / (math.pi**4 * R**2 * t**2)
    lams = np.linspace(1, 3 * lam, 20000)
    assert k == pytest.approx(min(lams + c / lams), rel=1e-6)


def test_pressure_raises_shell_buckling_stress():
    m = {"E": 70e9, "nu": 0.33}
    assert T.sigma_shell(0.5, 1e-3, 1.6, 4e5, m) > T.sigma_shell(0.5, 1e-3, 1.6, 0.0, m)


def test_sandwich_mass(ctx):
    s = ctx.cfg["sandwich"]
    expect = 2 * 2 * 0.19805e-3 * 1611.0 + 0.015 * 48.2
    assert T.sandwich_mass_per_m2(ctx) == pytest.approx(expect)
    assert s["n_layers_per_face"] == 2


def test_transverse_panel_is_a_rectangle_with_a_hole_for_the_shell(ctx):
    p = ctx.panels()[0]
    q = T.sandwich_mass_per_m2(ctx)
    for R in (0.4685, 0.597):
        assert T.panel_masses(R, ctx)[0][p["name"]] == pytest.approx(q * (p["width_m"] * p["depth_m"] - math.pi * R**2))


def test_shell_wider_than_a_deck_is_flagged(cfg):
    c = copy.deepcopy(cfg)
    c["transverse_panels"]["list"][0].update(width_m=1.0, depth_m=2.0)
    assert any("does not fit through" in w for w in T.validate(0.597, 1.6, C.Context(c)))
    assert not any("does not fit through" in w for w in T.validate(0.4685, 1.6, C.Context(c)))


def test_transverse_panel_needs_outer_dimensions(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    del d["transverse_panels"]["list"][0]["width_m"]
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="width_m and depth_m"):
        C.load_config(p)


def test_closing_panels_follow_from_the_decks(cfg):
    c = copy.deepcopy(cfg)
    for p, (z, w, d) in zip(c["transverse_panels"]["list"], ((1.5, 1.6, 1.8), (0.9, 1.6, 1.8), (0.2, 1.6, 1.8))):
        p.update(z_m=z, width_m=w, depth_m=d)
    c["closing_panels"]["closed_sides"] = ["+x", "+y"]
    ps = T.closing_panels(C.Context(c))
    assert len(ps) == 4
    assert sum(p["area_m2"] for p in ps) == pytest.approx((1.8 + 1.6) * 1.3)        # +x: depth, +y: width
    c["closing_panels"]["closed_sides"] = []
    assert T.closing_panels(C.Context(c)) == []


def test_bad_closed_sides_stop(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["closing_panels"]["closed_sides"] = ["left"]
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="closed_sides"):
        C.load_config(p)


def test_closing_brackets_do_not_depend_on_the_shell_wall(cfg):
    ctx = C.Context(cfg)
    a, b = (T.shell_loads(0.4685, 1.6, t, ctx.mats["Al7075-T73"], ctx)["closing"][0]["bracket"] for t in (1e-3, 3e-3))
    assert a == b and a["doubler_kg"] == 0


def test_bracket_yield_and_bolt_mass_hand_calculation(ctx):
    Fx, Fy, Fz = 600.0, 1200.0, 2000.0
    la, t_wall = ctx.cfg["l_attachments"], 1e-3
    br = T.size_L_bracket((Fx, Fy, Fz), t_wall, ctx.mats["Al7075-T73"], ctx)
    M = math.hypot(Fx, Fz) * la["leg_length_m"] + Fy * la["bolt_arm_m"]
    fd, fm = T.fastener_dims(br["size"], ctx), ctx.mats[la["fastener_material"]]
    b_net = br["b_m"] - br["n_bolts_per_leg"] * fd["hole"]                             # holes at the bolt line
    sig = ctx.SF * (6 * M / (b_net * br["t_m"]**2) + Fy / (b_net * br["t_m"]))
    assert br["MS_bend"] == pytest.approx(ctx.mats[la["material"]]["Fty"] / sig - 1)
    grips = (br["t_m"] + br["t_wall_local_m"], br["t_m"] + 0.015 + 4 * 0.19805e-3)     # wall leg, panel leg
    assert br["bolts_kg"] == pytest.approx(br["n_bolts_per_leg"] * sum(T.fastener_mass(fd, g, fm) for g in grips))


def test_tank_attachment_mass_increases_with_load(cfg):
    ctx = C.Context(cfg)
    assert ctx.tank_attachment_mass(200.0, 4) > ctx.tank_attachment_mass(100.0, 4)


# --------------------------------------------------------------------------- sizing

def test_bracket_passes_every_check_including_bolt(ctx):
    br = T.size_L_bracket((600.0, 1200.0, 2000.0), 1e-3, ctx.mats["Al7075-T73"], ctx)
    for k, v in br.items():
        if k.startswith("MS_"):
            assert v >= 0, k


def test_radial_peak_factor_doubles_radial_load(cfg):
    lo = T.shell_loads(0.5, 1.6, 1e-3, cfg["materials"]["Al7075-T73"], C.Context(cfg))
    ft, fr, _ = lo["panels"][0]["F_att_N"]
    assert fr == pytest.approx(cfg["l_attachments"]["radial_peak_factor"] * ft)


def test_converge_meets_all_margins(ctx):
    r = T.converge("Al7075-T73", True, ctx)
    b = r["buckling"]
    assert r["converged"]
    assert min(b["MS_euler"], b["MS_shell"], b["MS_pressure"]) >= 0
    assert r["t1_m"] >= ctx.cfg["shell"]["t_min_gauge_m"] - 1e-12


def test_buckling_drives_when_gauge_is_thin(cfg):
    c = copy.deepcopy(cfg)
    c["shell"]["t_min_gauge_m"] = 2e-4
    c["launcher"]["n_axial_g"] = 12.0
    c["l_attachments"]["fastener_sizes"] += ["M8", "M10"]  # 12 g x WP4 factor 2.588 needs bigger bolts
    c["l_attachments"]["b_m"]["max"] = 0.080                 # and a wider bracket: 4 holes at the bolt line
    r = T.converge("Al7075-T73", False, C.Context(c))
    assert r["driver"] == "buckling" and r["converged"]
    assert 0 <= r["buckling"]["MS_shell"] < 0.1          # thinnest passing step


def test_length_for_volume_keeps_the_volume(cfg):
    c = copy.deepcopy(cfg)
    c["volume"].update(source="propellant", propellant_kg=None, caps_hold_propellant=True)
    c["shell"]["end_caps"] = "hemispherical"
    V, _ = T.required_volume(c)
    assert V == pytest.approx(300.0 / 1160 * 1.10)                    # propellant / rho x (1 + ullage)
    for R in (0.2, 0.3, 0.35):
        L = T.length_for_volume(R, V, c, True)
        assert math.pi * R**2 * L + 4 / 3 * math.pi * R**3 == pytest.approx(V)   # hemispherical caps
        assert T.length_for_volume(R, V, c, False) == pytest.approx(V / (math.pi * R**2))  # flat: no caps


def test_fixed_tank_volume_applies_margin_and_uses_cylinder_only(cfg):
    c = copy.deepcopy(cfg)
    c["volume"].update(source="fixed", V_m3=1.07, margin_fraction=0.2, caps_hold_propellant=False)
    V, note = T.required_volume(c)
    assert V == pytest.approx(1.07 * 1.2) and "margin" in note
    assert T.length_for_volume(0.5, V, c, True) == pytest.approx(V / (math.pi * 0.25))   # caps not counted


def test_shell_too_small_for_tanks_is_flagged(cfg):
    c = copy.deepcopy(cfg)
    c["volume"].update(source="fixed", V_m3=1.07, margin_fraction=0.1, caps_hold_propellant=False)
    L_min = 1.07 * 1.1 / (math.pi * 0.5**2)
    assert not any("does not fit" in w for w in T.validate(0.5, L_min * 1.001, C.Context(c)))
    msgs = [w for w in T.validate(0.5, L_min * 0.95, C.Context(c)) if "propellant does not fit" in w]
    assert msgs and f"L >= {L_min:.2f}" in msgs[0]


@pytest.mark.parametrize("val", [-0.1, None, "10%"])
def test_bad_volume_margin_stops(tmp_path, val):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["volume"]["margin_fraction"] = val
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="margin_fraction"):
        C.load_config(p)


def test_geometry_sweep_picks_lightest_feasible(cfg):
    g = T.sweep_geometry(cfg)
    assert g["best"], "at least one feasible geometry"
    for (m, p), best in g["best"].items():
        ok = [r for r in g["rows"] if r["material"] == m and r["pressurised"] == p and r["feasible"]]
        assert best["m_struct_kg"] == pytest.approx(min(r["m_struct_kg"] for r in ok))
        assert min(best["MS_euler"], best["MS_shell"]) >= 0
    for r in g["rows"]:
        assert not any("outside the shell" in x for x in r["problems"])   # decks scale with L
        if r["L_m"] <= 0:
            assert not r["feasible"] and "end caps" in r["problems"][0]


def test_geometry_sweep_respects_constraints(cfg):
    c = copy.deepcopy(cfg)
    c["geometry_sweep"]["constraints"]["H_min_m"] = 2.0
    for r in T.sweep_geometry(c)["rows"]:
        if r["feasible"]:
            assert r["H_m"] >= 2.0


def test_thin_gauge_makes_buckling_drive_in_sweep(cfg):
    c = copy.deepcopy(cfg)
    c["shell"]["t_min_gauge_m"] = 1e-4
    c["geometry_sweep"]["pressurised"] = [False]
    rows = [r for r in T.sweep_geometry(c)["rows"] if r.get("driver")]
    assert any(r["driver"] == "buckling" for r in rows)


def test_geometry_sweep_uses_only_adapter_radii(cfg):
    radii = [d / 2 for d in cfg["launcher"]["adapter_diameters_m"]]
    rows = T.sweep_geometry(cfg)["rows"]
    assert sorted({r["R_m"] for r in rows}) == pytest.approx(sorted(radii))
    b = cfg["bounds"]
    for r in rows:
        if r["feasible"]:
            for key in ("R_m", "L_m", "t1_m"):
                assert b[key][0] <= r[key] <= b[key][1]


def test_unpressurised_shell_is_flat_ended(cfg):
    c = copy.deepcopy(cfg)
    c["shell"]["end_caps"] = "hemispherical"
    c["volume"]["caps_hold_propellant"] = True
    for r in T.sweep_geometry(c)["rows"]:
        if r["pressurised"]:
            assert r["H_m"] == pytest.approx(r["L_m"] + 2 * r["R_m"])
        else:                                   # no caps: no extra height, mass or volume
            assert r["H_m"] == pytest.approx(r["L_m"])
            assert r["L_m"] == pytest.approx(T.required_volume(c)[0] / (math.pi * r["R_m"]**2))
            assert r.get("m_caps_kg", 0.0) == 0.0


def test_geometry_sweep_uses_the_tradeoff_materials(cfg):
    rows = T.sweep_geometry(cfg)["rows"]
    assert {r["material"] for r in rows} == set(cfg["shell"]["materials"])


def test_separate_sweep_material_list_is_rejected(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["geometry_sweep"]["materials"] = ["Al7075-T73"]
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="geometry_sweep.materials"):
        C.load_config(p)


def test_adapter_radius_outside_bounds_is_infeasible(cfg):
    c = copy.deepcopy(cfg)
    c["launcher"]["adapter_diameters_m"] = c["launcher"]["adapter_diameters_m"] + [2.624]
    rows = [r for r in T.sweep_geometry(c)["rows"] if r["R_m"] == pytest.approx(1.312)]
    assert rows and not any(r["feasible"] for r in rows)
    assert all(any("R_m" in x and "outside bounds" in x for x in r["problems"]) for r in rows)


def test_shell_radius_must_be_an_adapter_radius(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["shell"]["R_m"] = 0.78
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="launch adapter radius"):
        C.load_config(p)


def test_shell_length_outside_bounds_stops(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["shell"]["L_m"] = d["bounds"]["L_m"][1] + 1
    open(p, "w").write(json.dumps(d))
    with pytest.raises(SystemExit, match="shell.L_m"):
        C.load_config(p)


def test_size_shell_stays_inside_t1_bounds(ctx):
    m = ctx.mats[ctx.cfg["baseline"]["material"]]
    lo, hi = ctx.cfg["bounds"]["t1_m"]
    t, _, _ = T.size_shell(ctx.cfg["shell"]["R_m"], ctx.cfg["shell"]["L_m"], 1e4, 0.0, False, m, ctx)
    assert lo <= t <= hi
    with pytest.raises(RuntimeError, match="bounds.t1_m"):     # needs far more than 10 mm
        T.size_shell(ctx.cfg["shell"]["R_m"], ctx.cfg["shell"]["L_m"], 1e9, 0.0, False, m, ctx)


def test_use_best_geometry_changes_the_design(tmp_path):
    p = write_design(tmp_path)
    d = json.loads(open(p).read())
    d["geometry_sweep"]["use_best_geometry"] = True
    open(p, "w").write(json.dumps(d))
    out = tmp_path / "out"
    assert T.main([p, "--out", str(out)]) == 0
    s = json.loads((out / "summary.json").read_text())
    applied = s["geometry"]["applied"]
    assert s["baseline"]["R_m"] == pytest.approx(applied["R_m"])
    assert (out / "geometry_sweep.csv").exists()


# --------------------------------------------------------------------------- end to end

def test_main_writes_all_outputs(tmp_path, capsys):
    out = tmp_path / "out"
    assert T.main([write_design(tmp_path), "--out", str(out)]) == 0
    for f in ("summary.json", "materials.csv", "geometry_sweep.csv"):
        assert (out / f).exists()
    assert not list(out.glob("*.png")) and not list(out.glob("*.md"))   # no figures, no report
    s = json.loads((out / "summary.json").read_text())
    assert s["baseline"]["material"] == json.load(open(os.path.join(WP5, "wp5_design.json")))["baseline"]["material"]
    console = capsys.readouterr().out
    assert "Trade-off" in console
