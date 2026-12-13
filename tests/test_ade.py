"""ADE-style session (pmmd-sim ade): state file, design variables, calculator, specs, runs."""
import math

import numpy as np
import pytest

from pmmd import ade, cli


def test_calculator_functions():
    w = ade.Wave([0, 1, 2], [1e-3, 1e-1, 1e1])
    assert ade.value(w, 1) == pytest.approx(0.1)
    assert ade.ymax(w) == 10 and ade.ymin(w) == 1e-3 and ade.xmax(w) == 2
    assert ade.cross(w, 1e-2) == pytest.approx(0.5)            # log interpolation for currents
    assert math.isnan(ade.cross(w, 1e3))
    assert ade.deriv(ade.Wave([0, 1, 2], [0, 2, 4])).y.tolist() == [2, 2, 2]
    with pytest.raises(ValueError, match="outside the sweep"):
        ade.value(w, 3)


def test_specs():
    assert ade.check_spec(5, "> 4") == "pass" and ade.check_spec(4, "> 4") == "fail"
    assert ade.check_spec(4, ">= 4") == "pass" and ade.check_spec(0.2, "< 0.3") == "pass"
    assert ade.check_spec(0.2, "range 0.1 0.3") == "pass" and ade.check_spec(0.4, "range 0.1 0.3") == "fail"
    assert ade.check_spec(1, None) == "" and ade.check_spec(float("nan"), "> 0") == "fail"
    with pytest.raises(ValueError, match="spec must be"):
        ade.check_spec(1, "about 3")


def test_expressions_and_missing_analysis():
    op = dict(id=700.0, gm=1300.0, gds=50.0, gain=26.0, region="saturation")
    rows = ade.evaluate_outputs([{"name": "Av", "expr": "gain", "spec": "> 20"},
                                 {"name": "gm/gds", "expr": "gm / gds", "spec": "< 20"},
                                 {"name": "peak", "expr": "ymax(GM)", "spec": "> 1"},
                                 {"name": "r", "expr": "region"}], op, None)
    assert [r["status"] for r in rows] == ["pass", "fail", "n/a", ""]
    assert rows[1]["value"] == pytest.approx(26.0) and "enable its analysis" in rows[2]["note"]
    assert rows[3]["value"] == "saturation"
    bad = ade.evaluate_outputs([{"name": "x", "expr": "__import__('os')"}], op, None)
    assert bad[0]["value"] is None and "not allowed" in bad[0]["note"]


def test_state_file_and_design_variables(tmp_path):
    p = tmp_path / "s.yaml"
    ade.save_state(ade.DEFAULT_STATE, p)
    st = ade.load_state(p)
    assert st["design_variables"]["L"] == "100nm" and st["analyses"]["dc"]["sweep"] == "vgs"
    changes = ade.set_vars(st, ["L=60nm", "vbs=-1", "mobility=full"])
    assert changes[0] == "L: 100nm -> 60nm"
    ade.save_state(st, p)
    st2 = ade.load_state(p)
    ns = ade.namespace(st2["design_variables"])
    assert ns.L == pytest.approx(60e-7) and ns.vbs == -1.0 and ns.mobility == "full"
    with pytest.raises(ValueError, match="unknown design variable"):
        ade.set_vars(st2, ["Lg=60nm"])
    with pytest.raises(ValueError, match="invalid design variable"):
        ade.set_vars(st2, ["L=abc"])
    with pytest.raises(ValueError, match="no ADE state"):
        ade.load_state(tmp_path / "missing.yaml")


def test_cli_session_dc_and_parametric(tmp_path, capsys):
    state = tmp_path / "ade_state.yaml"
    assert cli.main(["ade", "init", "--state", str(state)]) == 0
    assert cli.main(["ade", "init", "--state", str(state)]) == 2          # refuses to overwrite
    assert cli.main(["ade", "set", "vds=0.05", "--state", str(state)]) == 0
    st = ade.load_state(state)
    st["analyses"]["op"]["enable"] = False
    st["analyses"]["dc"].update({"from": 0.0, "to": 1.0, "step": 0.25})
    st["outputs"] = [{"name": "gm_max", "expr": "ymax(GM)", "unit": "uS/um", "spec": "> 100"},
                     {"name": "Vt", "expr": "cross(ID, 0.1)", "unit": "V", "spec": "range 0 0.4"},
                     {"name": "Id", "expr": "id", "spec": "> 1"}]
    ade.save_state(st, state)
    assert cli.main(["ade", "show", "--state", str(state)]) == 0
    capsys.readouterr()
    out = tmp_path / "run"
    assert cli.main(["ade", "run", "--state", str(state), "--out", str(out), "--log-dir", str(tmp_path / "logs")]) == 0
    text = capsys.readouterr().out
    assert "Results" in text and "specs:   all pass (1 not evaluated" in text
    assert {p.name for p in out.iterdir()} >= {"outputs.csv", "dc.csv", "waveforms.png", "run.json"}
    dc = np.genfromtxt(out / "dc.csv", delimiter=",", names=True)
    assert dc["ID"][-1] > dc["ID"][0] and len(dc) == 5

    st["analyses"]["param"] = {"enable": True, "var": "L", "values": ["200nm", "100nm"]}
    ade.save_state(st, state)
    out2 = tmp_path / "param"
    assert cli.main(["ade", "run", "--state", str(state), "--out", str(out2), "--no-plot",
                     "--log-dir", str(tmp_path / "logs")]) == 0
    rows = (out2 / "outputs_param.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0] == "L,gm_max,Vt,Id" and len(rows) == 3
    vt200, vt100 = (float(r.split(",")[2]) for r in rows[1:])
    assert vt200 > vt100                                                   # V_t roll-off at short L
    assert (out2 / "dc_L_200nm.csv").exists() and (out2 / "dc_L_100nm.csv").exists()


@pytest.mark.slow
def test_operating_point_matches_extract(check, check_range):
    op = ade.operating_point({**ade.DEFAULT_STATE["design_variables"]})
    check("ADE op: I_D at V_GS = V_DS = 1 V (= extract I_on)", op["id"], 737.5, rel=0.01, unit="uA/um")
    check("ADE op: V_th at V_DS = 1 V (= extract V_t,sat)", op["vth"], 0.0949, abs=0.005, unit="V")
    check_range("ADE op: intrinsic gain gm/gds", op["gain"], 20, 35)
    check_range("ADE op: f_T", op["ft"], 100, 150, unit="GHz")
    assert op["region"] == "saturation"


def test_ac_waveforms_and_transit_frequency():
    from pmmd import ac as acmod
    ss = dict(gm=13.43, gds=0.5124, cgg=1.705e-11, cgd=2.26e-12, cdg=7.4e-12, cdd=3e-13)   # S/cm, F/cm
    acw = ade.ac_sweep({"_ss": ss}, {"fmin": 1e8, "fmax": 1e13, "ppd": 20})
    assert set(acw["waves"]) == {"H21", "Y11", "Y21"}
    rows = ade.evaluate_outputs([{"name": "fT", "expr": "cross(H21, 1) / 1e9", "spec": "> 100"},
                                 {"name": "Y21_1G", "expr": "value(Y21, 1e9)"}], None, None, acw)
    assert rows[0]["value"] == pytest.approx(acmod.transit_frequency(ss) / 1e9, rel=0.01)
    assert rows[0]["status"] == "pass" and rows[1]["value"] == pytest.approx(1343, rel=0.01)
