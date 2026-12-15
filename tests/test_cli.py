"""Command-line tool pmmd-sim: argument parsing and end-to-end runs (small, fast grids)."""
import csv

import numpy as np
import pytest

from pmmd import cli


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def test_length_and_voltage_parsing(check):
    check("100nm in cm", cli.length("100nm"), 1e-5, rel=1e-12)
    check("0.1um in cm", cli.length("0.1um"), 1e-5, rel=1e-12)
    assert np.allclose(cli.voltages("0:1:0.25"), [0, 0.25, 0.5, 0.75, 1.0])
    assert np.allclose(cli.voltages("0.05,1.0"), [0.05, 1.0])
    assert cli.vsat_arg("none") is None
    import argparse
    with pytest.raises(argparse.ArgumentTypeError):
        cli.length("10furlong")


def test_negative_voltage_values_are_accepted():
    j = cli._join_negative_values
    assert j(["idvg", "--vgs", "-0.2:1.2:0.05"]) == ["idvg", "--vgs=-0.2:1.2:0.05"]
    assert j(["idvg", "--vgs", "-.5,0,0.5", "--vds", "0.05"]) == ["idvg", "--vgs=-.5,0,0.5", "--vds", "0.05"]
    assert j(["idvg", "--vgs", "0:1:0.1", "--no-plot"]) == ["idvg", "--vgs", "0:1:0.1", "--no-plot"]
    a = cli.build_parser().parse_args(j(["idvg", "--vgs", "-0.2:0.0:0.1"]))
    assert np.allclose(a.vgs, [-0.2, -0.1, 0.0])


def test_help_and_version(capsys):
    with pytest.raises(SystemExit) as e:
        cli.main(["--version"])
    assert e.value.code == 0
    assert "pmmd-sim" in capsys.readouterr().out


def test_idvg_end_to_end(tmp_path, check, plot):
    out = tmp_path / "idvg"
    assert cli.main(["idvg", "--L", "100nm", "--vgs", "0:1.0:0.25", "--vds", "0.05", "--out", str(out)]) == 0
    hdr, rows = read_csv(out / "idvg.csv")
    assert hdr == ["VGS_V", "ID_uA_per_um_VDS_0.05V"] and len(rows) == 5
    i = np.array([float(r[1]) for r in rows])
    assert np.all(np.diff(i) > 0), "I_D must increase with V_GS"
    assert (out / "idvg.png").is_file() and (out / "run.log").is_file()
    check("I_D(V_GS = 1 V, V_DS = 50 mV), L = 100 nm", i[-1], 181.4, rel=0.02, unit="uA/um")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 3)); ax.imshow(mpimg.imread(out / "idvg.png")); ax.axis("off")
    plot(fig, "cli_idvg_output")


@pytest.mark.slow
def test_extract_end_to_end(tmp_path, check):
    out = tmp_path / "extract"
    assert cli.main(["extract", "--L", "100nm", "--vg-step", "0.1", "--out", str(out)]) == 0
    _, rows = read_csv(out / "figures_of_merit.csv")
    res = {r[0]: float(r[1]) for r in rows}
    check("CLI extract: SS (linear)", res["ss_lin"], 72.2, rel=0.03, unit="mV/dec")
    check("CLI extract: DIBL", res["dibl"], 23.8, abs=5.0, unit="mV/V")
    assert (out / "extract.png").is_file()


def test_unreachable_icrit_gives_nan_and_exit_code_3(tmp_path, capsys):
    rc = cli.main(["extract", "--L", "100nm", "--vg-step", "0.5", "--icrit", "1e9", "--out", str(tmp_path / "x")])
    assert rc == cli.NO_OFF_STATE
    assert "never reaches I_crit" in capsys.readouterr().err
    _, rows = read_csv(tmp_path / "x" / "figures_of_merit.csv")
    res = {r[0]: float(r[1]) for r in rows}
    assert np.isnan(res["vt_lin"]) and res["i_on"] > 0


def test_empty_vgs_sweep_is_an_error(tmp_path, capsys):
    assert cli.main(["extract", "--von", "-1", "--no-plot", "--out", str(tmp_path / "x")]) == 2
    assert "fewer than 3 points" in capsys.readouterr().err


def test_run_logs_in_dedicated_folder(tmp_path):
    import json
    logs = tmp_path / "logs"
    rc = cli.main(["idvg", "--L", "100nm", "--vgs", "0.5,1.0", "--vds", "0.05", "--no-plot",
                   "--out", str(tmp_path / "res"), "--log-dir", str(logs)])
    assert rc == 0
    files = sorted((logs / "pmmd-sim").glob("idvg_*.log"))
    assert len(files) == 1
    run_id = files[0].stem.rsplit("_", 1)[-1]
    text = files[0].read_text(encoding="utf-8")
    assert f"pmmd-sim run {run_id}" in text and "command     pmmd-sim idvg" in text   # header
    assert f"run={run_id} dd2d" in text and "bias_point  vgs=1 vds=0.05" in text      # events
    assert "SUMMARY     status=ok  exit_code=0" in text and "bias_points=2" in text  # summary
    assert "gummel_iter" not in text                                                # INFO level
    events = [json.loads(ln) for ln in files[0].with_suffix(".jsonl").read_text(encoding="utf-8").splitlines()]
    assert [e["event"] for e in events].count("bias_point") == 2
    assert events[0]["event"] == "run_start" and events[-1]["event"] == "run_end"
    assert all(e["run_id"] == run_id for e in events)
    assert events[-1]["converged"] == 2 and events[-1]["failed"] == 0
    hist = (logs / "pmmd-sim" / "history.log").read_text(encoding="utf-8")
    assert run_id in hist and "pmmd-sim idvg" in hist and files[0].name in hist
    rec = json.loads((logs / "pmmd-sim" / "history.jsonl").read_text(encoding="utf-8").splitlines()[-1])
    assert rec["run_id"] == run_id and rec["status"] == "ok"
    manifest = json.loads((tmp_path / "res" / "run.json").read_text(encoding="utf-8"))
    assert manifest["run_id"] == run_id and manifest["summary"]["bias_points"] == 2
    assert "packages" in manifest["environment"]
    assert f"run={run_id}" in (tmp_path / "res" / "run.log").read_text(encoding="utf-8")


def test_debug_level_logs_every_iteration(tmp_path):
    logs = tmp_path / "logs"
    assert cli.main(["idvg", "--L", "100nm", "--vgs", "1.0", "--vds", "0.05", "--no-plot",
                     "--out", str(tmp_path / "r"), "--log-dir", str(logs), "--log-level", "DEBUG"]) == 0
    text = next((logs / "pmmd-sim").glob("idvg_*.log")).read_text(encoding="utf-8")
    assert "DEBUG" in text and "gummel_iter  iter=1 " in text


def test_failed_run_is_recorded_in_history(tmp_path):
    import json
    logs = tmp_path / "logs"
    rc = cli.main(["extract", "--L", "100nm", "--von", "-1", "--no-plot",
                   "--out", str(tmp_path / "x"), "--log-dir", str(logs)])
    assert rc == 2
    hist = (logs / "pmmd-sim" / "history.log").read_text(encoding="utf-8")
    assert "error:" in hist and "fewer than 3 points" in hist
    rec = json.loads((logs / "pmmd-sim" / "history.jsonl").read_text(encoding="utf-8").splitlines()[-1])
    assert rec["exit_code"] == 2 and rec["status"].startswith("error:")
    text = next((logs / "pmmd-sim").glob("extract_*.log")).read_text(encoding="utf-8")
    assert "ERROR" in text and "SUMMARY     status=error" in text and "errors=1" in text


def test_log_retention(tmp_path, monkeypatch):
    import pmmd.logs
    for i in range(5):
        pmmd.logs.enable(f"r{i}", base=tmp_path, keep=3)
        pmmd.logs.finish()
    assert len(list((tmp_path / "python").glob("r*.log"))) == 3
    assert len(list((tmp_path / "python").glob("r*.jsonl"))) == 3


def test_python_api_logging(tmp_path):
    import pmmd.logs
    from pmmd.solvers import DD2D
    path = pmmd.logs.enable("api_test", base=tmp_path)
    try:
        DD2D(L=100e-7, hc=2e-7).solve_dd(0.5, 0.05)
    finally:
        res = pmmd.logs.finish()
    assert path.parent == tmp_path / "python"
    assert "bias_point  vgs=0.5 vds=0.05" in path.read_text(encoding="utf-8")
    assert res["bias_points"] == 1 and res["converged"] == 1


def test_profile_and_small_signal_outputs(tmp_path):
    import json
    logs = tmp_path / "logs"
    assert cli.main(["profile", "--L", "100nm", "--vgs", "1.0", "--vds", "0.05,0.3", "--no-plot",
                     "--out", str(tmp_path / "p"), "--log-dir", str(logs)]) == 0
    hdr = (tmp_path / "p" / "profile.csv").read_text(encoding="utf-8").splitlines()[0].split(",")
    assert hdr[0] == "x_nm" and "Ec_eV_VDS_0.3V" in hdr and "v_cm_per_s_VDS_0.05V" in hdr
    rows = (tmp_path / "p" / "profile_summary.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0].startswith("VDS_V,ID_uA_per_um,QG_fC_per_um,x_top_nm") and len(rows) == 3
    log = next((logs / "pmmd-sim").glob("profile_*.log"))
    assert "channel_profile  VDS_V=0.3" in log.read_text(encoding="utf-8")
    events = [json.loads(ln) for ln in log.with_suffix(".jsonl").read_text(encoding="utf-8").splitlines()]
    bp = [e for e in events if e["event"] == "bias_point"]
    assert all("cont_err" in e and e["qg_C_cm"] > 0 for e in bp)
    assert "cont_err_max" in events[-1]

    assert cli.main(["idvg", "--L", "100nm", "--vgs", "0.6:1.0:0.2", "--vds", "0.05", "--no-plot",
                     "--out", str(tmp_path / "g"), "--log-dir", str(logs)]) == 0
    hdr = (tmp_path / "g" / "small_signal_VDS_0.05V.csv").read_text(encoding="utf-8").splitlines()[0]
    assert hdr == "VGS_V,ID_uA_per_um_VDS_0.05V,gm_uS_per_um,gm_over_ID_per_V,QG_fC_per_um,Cgg_fF_per_um,fT_GHz"


def test_body_bias_options(tmp_path):
    import json
    logs = tmp_path / "logs"
    assert cli.main(["idvg", "--L", "100nm", "--vgs", "0.5,1.0", "--vds", "0.05", "--vbs", "-1", "--no-plot",
                     "--out", str(tmp_path / "g"), "--log-dir", str(logs)]) == 0
    log = next((logs / "pmmd-sim").glob("idvg_*.log")).read_text(encoding="utf-8")
    assert "V_BS = -1 V" in log and "vbs=-1 " in log
    assert cli.main(["sweep", "--param", "vbs", "--values", "0,-1", "--L", "100nm", "--vg-step", "0.25", "--no-plot",
                     "--out", str(tmp_path / "s"), "--log-dir", str(logs)]) == 0
    rows = dict(r.split(",")[:2] for r in (tmp_path / "s" / "body_effect.csv").read_text(encoding="utf-8")
                .splitlines()[1:])
    assert 0.1 < float(rows["gamma"]) < float(rows["gamma_theory_long_channel"])
    assert cli.main(["mueff", "--L", "400nm", "--mobility", "field", "--vgs", "0.8,1.2", "--no-plot",
                     "--out", str(tmp_path / "m"), "--log-dir", str(logs)]) == 0
    hdr = (tmp_path / "m" / "mueff.csv").read_text(encoding="utf-8").splitlines()[0]
    assert hdr == "VGS_V,ID_uA_per_um,N_inv_cm2,E_eff_MV_per_cm,mu_eff_cm2_per_Vs,N_dep_cm2"
    last = json.loads((tmp_path / "m" / "run.json").read_text(encoding="utf-8"))
    assert last["summary"]["bias_points"] == 2
