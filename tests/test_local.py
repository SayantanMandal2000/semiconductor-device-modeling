"""Local variation (pmmd.local, pmmd mismatch, variation --local, inverter --sigma-vt): metal grains, edge roughness."""
import csv

import numpy as np
import pytest

from pmmd import cli, local, rdf
from pmmd import inverter as inv
from pmmd import variation as var
from pmmd.solvers import DD2D

NM = 1e-7
KW = dict(L=60 * NM, tox=2 * NM, Na=1e18, hc=2 * NM, mu0=300, vsat=1e7, phi_m=4.65)


def test_variance_of_a_mean_against_the_integral():
    """v = (2/X^2) int (X - s) r(s) ds, for both correlations; the long-device limits."""
    for u in (0.2, 1.0, 3.0, 20.0):
        s = np.linspace(0, u, 20001)
        num = [2 / u ** 2 * np.trapezoid((u - s) * r, s) for r in (np.maximum(1 - s, 0), np.exp(-s))]
        assert local.mean_grains(u) == pytest.approx(num[0], rel=1e-5)
        assert local.mean_exponential(u) == pytest.approx(num[1], rel=1e-5)
    assert local.mean_grains(1e4) == pytest.approx(1e-4, rel=1e-3)
    assert local.mean_exponential(1e4) == pytest.approx(2e-4, rel=1e-3)
    assert local.mean_grains(1e-6) == pytest.approx(1) and local.mean_exponential(1e-6) == pytest.approx(1)


def test_drawn_edges_and_grains():
    rng = np.random.default_rng(1)
    z = np.linspace(0, 20, 401)
    e = np.array([local.draw_edge(z, 1.0, 1.0, rng) for _ in range(400)])
    assert e.std() == pytest.approx(1, rel=0.05)
    assert np.mean(e[:, 0] * e[:, 20]) == pytest.approx(np.exp(-1), abs=0.12)             # one correlation length
    x = np.linspace(0, 60, 121)
    p = local.draw_grains(x, 10, 0.1, 3000, 2)
    assert p.std() == pytest.approx(0.1, rel=0.05)
    assert np.mean(p[:, 0] * p[:, 10]) == pytest.approx(0.01 * 0.5, rel=0.15)              # 5 of 10 nm apart
    assert np.array_equal(p, local.draw_grains(x, 10, 0.1, 3000, 2))


@pytest.mark.slow
@pytest.mark.parametrize("kw,vgs,vds", [({}, 0.5, 1.0), (dict(poly_n=1e20, phi_m=4.05), 0.0, 0.05),
                                        (dict(polarity="p", mu0=125, vsat=8e6), 0.5, 1.0)])
def test_gate_weight_against_full_solutions(kw, vgs, vds):
    """dV_t per work function of a part of the gate = the device solved again with that part changed."""
    d = DD2D(**{**KW, **kw})
    d.solve_dd(vgs, vds)
    lin = rdf.Linearized(d)
    s = lin.sensitivity()
    w = local.gate_weight(lin, s)
    gate = d._dirichlet(vgs, vds)[0]
    assert w.sum() == pytest.approx(1) and np.all(np.abs(w[~gate]) < 1e-12)
    psi, phin = d.psi.copy(), d.phin.copy()
    for part in (gate & (d.x < d.xs + 25 * NM), gate & (d.x > d.xs + 20 * NM) & (d.x < d.xs + 40 * NM)):
        i = []
        for sg in (1e-3, -1e-3):
            d.gate_dphi, d._recent, d.psi, d.phin = part * sg, [], psi.copy(), phin.copy()
            d.solve_dd(vgs, vds, tol=1e-9)
            i.append(d.drain_current())
        assert -(i[0] - i[1]) / 2e-3 / s["gm"] == pytest.approx(w[part].sum(), rel=0.02)


def test_grains_count_more_than_the_plain_average():
    d = DD2D(**KW)
    for v in (0.05, 0.5, 1.0):
        d.solve_dd(0.55, v)
    lin = rdf.Linearized(d)
    w = local.gate_weight(lin, lin.sensitivity())
    gate = d._dirichlet(d.VG, d.VDS)[0]
    a = local.sigma_grains(d.x[gate], w[gate], 60 * NM, 10 * NM)
    b = local.sigma_grains_mean(60 * NM, 60 * NM, 10 * NM)
    assert 1.2 < a / b < 1.9
    assert local.sigma_grains(d.x[gate], w[gate], 1e-2, 10 * NM) < 0.03 * a                 # wide: averaged out
    assert float(w @ d.x) - d.xs < 32 * NM                                                 # towards the source


def test_sigma_length_and_sources():
    assert local.sigma_length(1e-4, 1 * NM, 25 * NM) == pytest.approx(np.sqrt(4 * 25 / 1000) * NM, rel=0.02)
    assert local.parse_sources("rdf, ler") == ["rdf", "ler"]
    for bad in ("", "x", "rdf,rdf"):
        with pytest.raises(ValueError, match="comma list"):
            local.parse_sources(bad)


# ------------------------------------------------------------------ variation --local
def test_local_and_global_parts_of_a_parameter_add():
    specs = [*var.parse_vary("L=2%"), var.Spec("ler", 1 * NM, False, "L"), var.Spec("grains", 0.02, False, "phi_m")]
    base = {"L": 60 * NM, "phi_m": 4.65}
    var.check(specs, base)
    s = var.draw(specs, base, 4000, 3)
    c = [var.combine(specs, base, q) for q in s]
    assert set(c[0]) == {"L", "phi_m"}
    assert np.std([q["L"] for q in c]) == pytest.approx(np.hypot(1.2, 1.0) * NM, rel=0.05)
    assert "edge roughness" in specs[1].text() and "20 mV" in specs[2].text()
    sens = [["V_t,sat", "V", sp.text(), v, 0] for sp, v in zip(specs, (3.0, 4.0, 3.0), strict=True)]
    assert var.split_variance(specs, sens, "V_t,sat") == (pytest.approx(3.0), pytest.approx(5.0))


def test_local_option_does_not_swallow_the_next_one():
    p = cli.build_parser()
    sub = next(a for a in p._actions if a.__class__.__name__ == "_SubParsersAction").choices["variation"]
    for argv in (["--local", "-n", "2", "--L", "60nm"], ["--local", "rdf,ler", "--L", "60nm", "-n", "2"],
                 ["--L", "60nm", "--local"], ["--local=rdf", "--W", "1um", "--L", "60nm"]):
        assert var.strip_options(argv, sub, cli.VARIATION_OWN, drop_gate=False) == ["--L", "60nm"]


# ------------------------------------------------------------------ inverter with random V_t
def _table(k=1000.0, vt=0.3):
    vg, vd = np.linspace(0, 1, 21), np.linspace(0, 1, 21)
    vov = 0.05 * np.log1p(np.exp((vg - vt) / 0.05))[:, None]
    x = np.minimum(vd[None], vov)
    return inv.Table(vg, vd, k * (vov * x - x * x / 2) * (1 + 0.05 * vd[None]))


def test_shifted_table():
    t = _table()
    for dv in (0.03, -0.03):
        s, ref = inv.Shifted(t, dv), _table(vt=0.3 + dv)
        for g in (0.02, 0.3, 0.6, 0.99):
            assert s(g, 0.5) == pytest.approx(ref(g, 0.5), rel=0.04)


def test_spread_of_vm(check):
    """Two equal transistors: sigma(V_M) = sigma / sqrt 2; slower with a higher V_t."""
    t = _table()
    r = inv.spread(t, t, 1.0, 1.0, 0.02, 0.02, 300, 2)
    check("sigma V_M", r["vm"].std(ddof=1), 0.02 / np.sqrt(2), rel=0.12)
    assert r["failed"] == 0 and np.corrcoef(r["dvt_n"], r["t_fall"])[0, 1] > 0.99
    assert inv.parse_sigma("20mV") == (0.02, 0.02) and inv.parse_sigma("20mV,0.015") == (0.02, 0.015)
    for bad in ("x", "0", "1V", "1mV,2mV,3mV"):
        with pytest.raises(ValueError, match="--sigma-vt"):
            inv.parse_sigma(bad)


# ------------------------------------------------------------------ command
@pytest.mark.slow
def test_mismatch_command(tmp_path, capsys):
    out = tmp_path / "m"
    assert cli.main(["mismatch", "--L", "60nm", "--gate", "TiN", "--out", str(out), "--no-show",
                     "--log-dir", str(tmp_path / "logs")]) == 0
    rows = list(csv.DictReader(open(out / "mismatch_summary.csv", encoding="utf-8")))
    s = [float(r["sigma_Vt_sat_mV"]) for r in rows]
    assert s[3] == pytest.approx(np.sqrt(sum(v * v for v in s[:3])), rel=1e-2)
    assert s[4] == pytest.approx(np.sqrt(2) * s[3], rel=1e-2)
    assert 15 < s[0] < 35 and 12 < s[1] < 35 and 2 < s[2] < 15
    assert {"mismatch.png", "mismatch_width.csv", "gate_weight.csv"} <= {p.name for p in out.iterdir()}


@pytest.mark.parametrize("argv,msg", [(["mismatch", "--sources", "grains"], "poly-silicon"),
                                      (["mismatch", "--direct", "5"], "--direct"),
                                      (["mismatch", "--ler", "25nm"], "more than half"),
                                      (["variation"], "--vary")])
def test_command_errors(argv, msg, capsys, tmp_path):
    assert cli.main([*argv, "--no-show", "--log-dir", str(tmp_path)]) == 2
    assert msg in capsys.readouterr().err
