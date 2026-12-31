"""Random dopant fluctuation (pmmd.rdf, pmmd rdf): adjoint against brute force, closed form, scaling, CLI."""
import csv

import numpy as np
import pytest

from pmmd import cli, rdf
from pmmd.solvers import DD2D

KW = dict(L=100e-7, tox=2e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7)
W = 1e-5


def solved(vgs=0.12, vds=0.05, **kw):
    d = DD2D(**{**KW, **kw})
    d.solve_dd(vgs, vds)
    return d, rdf.Linearized(d).sensitivity()


@pytest.mark.parametrize("kw,vgs,vds", [({}, 0.12, 0.05), ({}, 1.0, 1.0), (dict(quantum=True), 0.2, 1.0),
                                        (dict(mobility="field", poly_n=1e20, dit=1e12), 0.2, 0.05),
                                        (dict(polarity="p", mu0=125, vsat=8e6), 0.12, 1.0)])
def test_adjoint_against_brute_force(kw, vgs, vds):
    """dI per dopant from one adjoint solve = the device solved again with a little more charge; likewise g_m."""
    d, q = solved(vgs, vds, **kw)
    assert q["i"] == pytest.approx(d.drain_current(), rel=1e-6)
    net, psi, phin = d.net.copy(), d.psi.copy(), d.phin.copy()
    for i, y in ((d.nx // 2, 0.0), (d.nx // 2, 5e-7)):
        j = d.j0 + int(np.argmin(np.abs(d.y[d.j0:] - y)))
        cur = []
        for sg in (1, -1):
            d.net = net.copy()
            d.net[i, j] += sg * 100 / d.vol[i, j]                       # 1e-3 atoms in 100 nm of width
            d._recent, d.psi, d.phin = [], psi.copy(), phin.copy()
            d.solve_dd(vgs, vds, tol=1e-9)
            cur.append(d.drain_current())
        assert (cur[0] - cur[1]) / 200 == pytest.approx(q["donor"][i, j - d.j0], rel=0.01)
    d.net = net
    cur = []
    for dv in (1e-3, -1e-3):
        d.solve_dd(vgs + dv, vds, tol=1e-8)
        cur.append(d.drain_current())
    assert (cur[0] - cur[1]) / 2e-3 == pytest.approx(q["gm"], rel=2e-3)


def test_long_channel_formula_and_scaling():
    """L = 1 um: within 15 % of q / C_ox sqrt(N W_d / 3 W L); sigma ~ 1 / sqrt(W); larger than it when short."""
    d, q = solved(L=1e-4)
    s = rdf.sigma_vt(q, d, 1e-4)
    form, fit = rdf.closed_form(d, 1e-4)
    assert form == pytest.approx(1.0e-3, rel=0.02) and fit == pytest.approx(form, rel=0.05)
    assert 1.0 < s["sigma"] / form < 1.15
    assert rdf.sigma_vt(q, d, 4e-4)["sigma"] == pytest.approx(s["sigma"] / 2, rel=1e-9)
    d, q = solved(L=60e-7, vgs=0.05)
    s = rdf.sigma_vt(q, d, 60e-7)
    assert 1.2 < s["sigma"] / rdf.closed_form(d, 60e-7)[0] < 1.7
    assert s["body_share"] > 0.95 and s["y_half"] < 12e-7


def test_more_body_dopants_raise_vt_most_at_the_surface():
    d, q = solved()
    shift = -rdf.vt_shift(q, W)                                         # of one acceptor
    i, j = np.unravel_index(np.argmax(shift), shift.shape)
    assert d.y[d.j0 + j] < 1e-7 and d.xs + 0.25 * d.L < d.x[i] < d.xd - 0.25 * d.L
    deep = (d.y[d.j0:] - d.y[d.j0] > 2e-7) & (d.y[d.j0:] - d.y[d.j0] < 30e-7)
    assert np.all(np.diff(shift[i, deep]) < 0)
    grid = [rdf.sigma_vt(solved(hc=h)[1], solved(hc=h)[0], W)["sigma"] for h in (2e-7, 1e-7)]
    assert grid[0] == pytest.approx(grid[1], rel=5e-3)


def test_random_devices_follow_the_sum():
    d, q = solved()
    dv = (rdf.draw(d, W, 3000, 1) * rdf.vt_shift(q, W)).sum(axis=(1, 2))
    s = rdf.sigma_vt(q, d, W)["sigma"]
    assert dv.std(ddof=1) == pytest.approx(s, rel=0.05) and abs(dv.mean()) < 4 * s / np.sqrt(3000)


def test_cli_rdf(tmp_path, capsys):
    out = tmp_path / "r"
    assert cli.main(["rdf", "--L", "60nm", "--vgs", "0:0.8:0.2", "-n", "30", "--direct", "4", "--out", str(out),
                     "--log-dir", str(tmp_path)]) == 0
    text = capsys.readouterr().out
    assert "sigma V_t,sat" in text and "solved in full" in text and (out / "rdf.png").exists()
    assert len(list(csv.DictReader(open(out / "rdf_samples.csv", encoding="utf-8")))) == 30
    r = list(csv.DictReader(open(out / "rdf_direct.csv", encoding="utf-8")))
    a, b = (np.array([float(x[k]) for x in r]) for k in ("dVt_full_mV", "dVt_linear_mV"))
    assert np.median(np.abs(a - b)) < 0.3 * np.max(np.abs(b))         # a cluster at the barrier may stand out
