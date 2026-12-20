"""Process variation (pmmd variation / mc): parsing, sampling, statistics, sensitivities, command."""
import csv
import math
import re

import numpy as np
import pytest

from pmmd import batch, cli
from pmmd import variation as var

NM = 1e-7


# ------------------------------------------------------------------ parsing and sampling
def test_parse_vary():
    s = var.parse_vary("L=3%, tox=0.1nm, Na=5e16, phi_m=20mV")
    assert [(x.name, x.relative) for x in s] == [("L", True), ("tox", False), ("Na", False), ("phi_m", False)]
    assert s[0].sigma == pytest.approx(0.03) and s[1].sigma == pytest.approx(0.1 * NM)
    assert s[2].sigma == 5e16 and s[3].sigma == pytest.approx(0.02)
    assert var.parse_vary("phi_m=0.03")[0].sigma == pytest.approx(0.03)
    assert [x.text() for x in s] == ["L 3%", "tox 0.1 nm", "Na 5e+16", "phi_m 20 mV"]


@pytest.mark.parametrize("text,msg", [("L", "PARAM=SIGMA"), ("Lg=3%", "cannot vary"), ("L=3%,L=2%", "twice"),
                                      ("L=0%", "> 0"), ("tox=2%,eot=2%", "not both"), ("", "at least one"),
                                      ("phi_m=lots", "volts")])
def test_bad_vary(text, msg):
    with pytest.raises(ValueError, match=msg):
        var.parse_vary(text)


def test_check_keeps_positive_parameters_positive():
    base = {"L": 60 * NM, "Na": 1e18, "qf": 0.0}
    var.check(var.parse_vary("L=30%"), base)
    with pytest.raises(ValueError, match="3 sigma"):
        var.check(var.parse_vary("L=40%"), base)
    with pytest.raises(ValueError, match="nonzero nominal"):
        var.check(var.parse_vary("qf=5%"), base)
    var.check(var.parse_vary("qf=1e11"), base)                       # absolute sigma about 0 is fine


def test_draw_is_gaussian_truncated_and_repeatable():
    specs = var.parse_vary("L=2%,phi_m=20mV")
    base = {"L": 100 * NM, "phi_m": 4.6}
    a = var.draw(specs, base, 4000, seed=7)
    assert a == var.draw(specs, base, 4000, seed=7)                   # same seed, same samples
    assert a != var.draw(specs, base, 4000, seed=8)
    L = np.array([s["L"] for s in a]); p = np.array([s["phi_m"] for s in a])
    assert L.mean() == pytest.approx(100 * NM, rel=2e-3) and L.std() == pytest.approx(2 * NM, rel=0.05)
    assert p.std() == pytest.approx(0.02, rel=0.05)
    assert np.all(np.abs(L - 100 * NM) <= 3 * 2 * NM + 1e-18)       # cut at 3 sigma
    assert abs(np.corrcoef(L, p)[0, 1]) < 0.05                       # independent


def test_overrides_and_strip():
    assert var.overrides({"L": 61.5 * NM, "Na": 1.05e18, "phi_m": 4.61}) == ["--L=61.5nm", "--Na=1.05e+18",
                                                                         "--phi-m=4.61"]
    p = cli.build_parser()
    sub = next(a for a in p._actions if a.__class__.__name__ == "_SubParsersAction").choices["variation"]
    argv = ["--L", "60nm", "--gate", "TiN", "--vary", "L=3%", "-n", "20", "--seed=3", "-j", "4", "--no-plot",
            "--vds", "1.0", "--format", "pdf"]
    kept = var.strip_options(argv, sub, cli.VARIATION_OWN, drop_gate=False)
    assert kept == ["--L", "60nm", "--gate", "TiN", "--vds", "1.0"]
    assert var.strip_options(argv, sub, cli.VARIATION_OWN, drop_gate=True) == ["--L", "60nm", "--vds", "1.0"]


# ------------------------------------------------------------------ statistics with a known model
def _model(L_nm, Na, phi_m):
    """A linear device: V_t from phi_m, L and Na; I_off exponential in V_t (SS 80 mV/dec)."""
    vt = 0.30 + 1.0 * (phi_m - 4.6) + 0.002 * (L_nm - 60) + 0.10 * (Na / 1e18 - 1)
    return {"vt_lin": vt, "vt_sat": vt - 0.05, "ss_lin": 80.0, "dibl": 50.0, "i_on": 600 - 900 * (vt - 0.3),
            "i_off": 1e-3 * 10 ** (-(vt - 0.3) / 0.080)}


@pytest.fixture
def fake_runner(monkeypatch):
    """batch._run_one replaced by the model: writes figures_of_merit.csv from the --L/--Na/--phi-m given."""
    class Seen(list):
        fail: set

    seen, fail = Seen(), set()

    def run(name, argv, out, log_dir, no_plot, timeout=None):
        def last(opt, conv, default):                  # like argparse: the last occurrence wins
            vals = []
            for k, a in enumerate(argv):
                if a.startswith(opt + "="):
                    vals.append(a.split("=", 1)[1])
                elif a == opt and k + 1 < len(argv):
                    vals.append(argv[k + 1])
            return conv(vals[-1]) if vals else default
        L = last("--L", lambda v: float(v.removesuffix("nm")), 60.0)
        Na = last("--Na", float, 1e18)
        g = {"TiN": 4.65}
        phi = last("--phi-m", float, g.get(last("--gate", str, ""), 4.6))
        d = out / name
        d.mkdir(parents=True, exist_ok=True)
        with open(d / "figures_of_merit.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(["quantity", "value", "unit"])
            for k, v in _model(L, Na, phi).items():
                w.writerow([k, v, ""])
        seen.append((name, list(argv)))
        if name in fail:
            (d / "figures_of_merit.csv").unlink()
            return {"variant": name, "rc": batch.TIMED_OUT, "time_s": 0.0, "cmd": argv, "error": "timed out"}
        return {"variant": name, "rc": 0, "time_s": 0.0, "cmd": argv, "error": ""}
    monkeypatch.setattr(batch, "_run_one", run)
    seen.fail = fail
    return seen


def test_variation_statistics_match_the_model(fake_runner, tmp_path, capsys, monkeypatch):
    monkeypatch.setenv("PMMD_SHOW", "0")
    rc = cli.main(["variation", "--L", "60nm", "--phi-m", "4.6", "--vary", "L=2%,Na=5%,phi_m=10mV", "-n", "400",
                   "--seed", "3", "-j", "4", "--out", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0
    names = [n for n, _ in fake_runner]
    assert len(names) == 1 + 6 + 400 and "nominal" in names and "plus_phi_m" in names
    # model: sigma(V_t) = sqrt((0.002*1.2)^2 + (0.10*0.05)^2 + (1.0*0.010)^2)
    want = math.sqrt((0.002 * 1.2) ** 2 + (0.10 * 0.05) ** 2 + 0.010 ** 2)
    with open(tmp_path / "variation_summary.csv") as f:
        st = {r["quantity"]: r for r in csv.DictReader(f)}
    assert float(st["V_t,lin"]["sigma"]) == pytest.approx(want, rel=0.1)
    assert float(st["V_t,lin"]["nominal"]) == pytest.approx(0.30)
    assert float(st["log10 I_off"]["sigma"]) == pytest.approx(want / 0.080, rel=0.1)   # decades = sigma_Vt / SS
    with open(tmp_path / "sensitivity.csv") as f:
        sens = [r for r in csv.DictReader(f) if r["quantity"] == "V_t,lin"]
    d = {r["parameter (1 sigma)"]: float(r["change per +1 sigma"]) for r in sens}
    assert d["phi_m 10 mV"] == pytest.approx(0.010, rel=1e-4)
    assert d["L 2%"] == pytest.approx(0.002 * 1.2, rel=1e-4)
    assert d["Na 5%"] == pytest.approx(0.10 * 0.05, rel=1e-4)
    assert d["all (linear RSS)"] == pytest.approx(want, rel=1e-4)                         # linear model: exact
    share = {r["parameter (1 sigma)"]: float(r["share of variance (%)"]) for r in sens}
    assert share["phi_m 10 mV"] == pytest.approx(100 * 0.010 ** 2 / want ** 2, rel=1e-4)
    assert "dominated by phi_m 10 mV" in out
    assert "uncertain by about +-4%" in out                                   # 1/sqrt(2 * 399)
    for f in ("samples.csv", "variation.png", "ion_ioff_cloud.png", "sensitivity.png"):
        assert (tmp_path / f).exists()
    rows = list(csv.reader(open(tmp_path / "samples.csv")))
    assert rows[0][:4] == ["sample", "L (nm)", "Na", "phi_m"] and len(rows) == 401


def test_varying_phi_m_replaces_the_gate(fake_runner, tmp_path, monkeypatch):
    monkeypatch.setenv("PMMD_SHOW", "0")
    assert cli.main(["mc", "--gate", "TiN", "--vary", "phi_m=20mV", "-n", "3", "--no-plot",
                     "--no-sensitivity", "--out", str(tmp_path)]) == 0
    for _name, argv in fake_runner:
        assert "--gate" not in argv and not any(a.startswith("--gate=") for a in argv)
        assert any(re.fullmatch(r"--phi-m=4\.65", a) for a in argv)               # TiN as a number
    assert len(fake_runner) == 4                                                      # nominal + 3, no +-1 sigma


def test_failed_samples_are_left_out(fake_runner, tmp_path, capsys, monkeypatch):
    monkeypatch.setenv("PMMD_SHOW", "0")
    fake_runner.fail.update({"mc_2", "mc_4"})
    assert cli.main(["variation", "--vary", "L=2%", "-n", "6", "--no-plot", "--out", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "2 run(s) failed (2 timed out) and are left out: mc_2, mc_4" in out
    with open(tmp_path / "variation_summary.csv") as f:
        st = {r["quantity"]: r for r in csv.DictReader(f)}
    assert st["V_t,lin"]["n"] == "4"
    rows = {r[0]: r[-1] for r in csv.reader(open(tmp_path / "samples.csv"))}
    assert rows["mc_2"] == "FAIL" and rows["mc_1"] == "ok"


def test_failed_sensitivity_run_keeps_the_statistics(fake_runner, tmp_path, capsys, monkeypatch):
    monkeypatch.setenv("PMMD_SHOW", "0")
    fake_runner.fail.add("minus_L")
    assert cli.main(["variation", "--vary", "L=2%,phi_m=10mV", "-n", "5", "--no-plot", "--out", str(tmp_path)]) == 0
    assert "no sensitivity for L" in capsys.readouterr().out
    with open(tmp_path / "sensitivity.csv") as f:
        sens = {r["parameter (1 sigma)"]: r for r in csv.DictReader(f) if r["quantity"] == "V_t,lin"}
    assert sens["L 2%"]["change per +1 sigma"] == "nan"
    assert float(sens["phi_m 10 mV"]["share of variance (%)"]) == pytest.approx(100)
    assert (tmp_path / "variation_summary.csv").exists()


def test_run_one_timeout_kills_the_run(tmp_path):
    r = batch._run_one("slow", ["extract", "--L", "1um"], tmp_path, None, True, timeout=2)
    assert r["rc"] == batch.TIMED_OUT and "timed out after 2 s" in r["error"]
    assert r["time_s"] < 30 and batch._status(r["rc"]) == "timed out"
    assert (tmp_path / "slow" / "stderr.txt").read_text().startswith("timed out")


@pytest.mark.parametrize("argv,msg", [(["--vary", "tox=2%", "--gate-stack", "HfO2:2nm"], "vary eot instead"),
                                      (["--vary", "eot=2%", "--tox", "1nm"], "vary tox instead"),
                                      (["--vary", "L=2%", "-n", "1"], "at least 2"),
                                      (["--vary", "L=50%"], "3 sigma")])
def test_variation_errors(argv, msg, tmp_path, capsys):
    assert cli.main(["variation", *argv, "--out", str(tmp_path)]) == 2
    assert msg in capsys.readouterr().err


@pytest.mark.slow
def test_variation_real_device(tmp_path, monkeypatch):
    """A real (small) run: phi_m dominates V_t at L = 1 um, and V_t moves 1:1 with phi_m."""
    monkeypatch.setenv("PMMD_SHOW", "0")
    rc = cli.main(["variation", "--L", "1um", "--gate", "TiN", "--vary", "L=3%,phi_m=20mV", "-n", "3", "-j", "2",
                   "--no-plot", "--out", str(tmp_path)])
    assert rc == 0
    with open(tmp_path / "sensitivity.csv") as f:
        sens = {r["parameter (1 sigma)"]: r for r in csv.DictReader(f) if r["quantity"] == "V_t,sat"}
    assert float(sens["phi_m 20 mV"]["change per +1 sigma"]) == pytest.approx(0.020, rel=0.1)
    assert float(sens["phi_m 20 mV"]["share of variance (%)"]) > 90
