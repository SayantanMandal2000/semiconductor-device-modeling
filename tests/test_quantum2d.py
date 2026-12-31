"""Quantum correction (density gradient) and poly depletion in the 2D drift-diffusion solver."""
import csv

import numpy as np
import pytest

from pmmd import cli, cv, qcompare
from pmmd.constants import EPS_SI, Q
from pmmd.quantum import LineDG, poly_charge
from pmmd.solvers import DD2D

L1, KW = 60e-7, dict(tox=2e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7)


def test_off_by_default():
    m = DD2D(L=L1, **KW)
    assert not m.quantum and m.poly_n == 0 and np.all(m.lam_n == 0.0) and np.all(m.lam_p == 0.0)


def test_poly_charge_limits(check):
    """Depletion: V = Q^2 / (2 q eps N); small signal: the Debye capacitance; p+ is the mirror of n+."""
    n, vt, ni = 1e20, 0.025852, 1e10
    q, dq = poly_charge(np.array([-0.3]), n, "n", vt, ni)
    check("depletion charge", q[0], np.sqrt(2 * Q * EPS_SI * n * (0.3 - vt)), rel=1e-3)
    for x in (-0.2, -1e-3, -1e-7, 0.0, 1e-7, 1e-3, 0.05):
        h = 1e-5
        a, b = poly_charge(np.array([x + h]), n, "n", vt, ni)[0], poly_charge(np.array([x - h]), n, "n", vt, ni)[0]
        assert poly_charge(np.array([x]), n, "n", vt, ni)[1][0] == pytest.approx((a - b)[0] / (2 * h), rel=1e-3)
    check("Debye capacitance", -poly_charge(np.array([0.0]), n, "n", vt, ni)[1][0], np.sqrt(Q * EPS_SI * n / vt),
          rel=1e-6)
    assert poly_charge(np.array([0.2]), n, "p", vt, ni)[0][0] == pytest.approx(-poly_charge(
        np.array([-0.2]), n, "n", vt, ni)[0][0])


def test_line_dg_cold_start_equals_warm_start():
    y = np.concatenate([np.arange(0, 5, 0.25), np.arange(5, 30.1, 1.0)]) * 1e-7
    dg = LineDG(y, 0.7, 3.1, 0.025852)
    v = np.array([[0.5], [0.9]]) * np.exp(-y / 3e-7) - 0.4
    w = dg.solve(v)
    assert np.allclose(w, dg.solve(v, w), atol=1e-8)
    assert np.all(w[:, 0] < v[:, 0] - 0.05) and np.allclose(w[:, -1], v[:, -1])


@pytest.mark.parametrize("pol", ["n", "p"])
@pytest.mark.parametrize("poly", [0.0, 1e20])
def test_long_channel_charge_matches_the_1d_solver(pol, poly):
    """V_DS = 0, mid-channel of a long device: the inversion charge is the 1D C-V solver's (itself checked
    against Schroedinger-Poisson) within 2 mV of gate voltage."""
    m = DD2D(L=200e-7, tox=2e-7, Na=1e18, hc=4e-7, polarity=pol, quantum=True, poly_n=poly)
    c = cv.MOSCap.from_device(m, poly_n=poly, poly_type=pol, quantum=True)
    s, i = (1 if pol == "n" else -1), m.nx // 2
    for vg in (0.3, 0.7, 1.2):
        m.solve_dd(vg, 0.0)
        n2 = np.sum(m.n[i, m.j0:] * m.vol[i, m.j0:]) / m.wx[i]
        n1, up, dn = (c.n_inv(c.solve(s * (vg + d))) for d in (0.0, 0.005, -0.005))
        assert abs(np.log(n2 / n1) / (np.log(up / dn) / 0.01)) < 2e-3


def test_gate_charge_with_poly_is_the_oxide_charge():
    """Gauss: with a depleting poly gate Q_G still equals the charge in the silicon (and C_gg = dQ_G/dV_G > 0)."""
    m = DD2D(L=L1, poly_n=1e20, quantum=True, **KW)
    q = []
    for vg in (0.8, 0.9):
        m.solve_dd(vg, 0.05)
        q.append(m.gate_charge())
    metal = DD2D(L=L1, quantum=True, **KW)
    qm = []
    for vg in (0.8, 0.9):
        metal.solve_dd(vg, 0.05)
        qm.append(metal.gate_charge())
    assert 0 < q[1] - q[0] < 0.97 * (qm[1] - qm[0])


def test_quantum_iv_and_current_continuity():
    """V_t up, I_D down at both V_DS; source and drain current equal; the charge peaks below the oxide."""
    for vds in (0.05, 1.0):
        a, b = DD2D(L=L1, **KW), DD2D(L=L1, quantum=True, **KW)
        ia, ib = [], []
        for vg in (-0.1, 0.5, 0.9):
            for m, out in ((a, ia), (b, ib)):
                m.solve_dd(vg, vds)
                assert m.converged and m.continuity_error() < 1e-3
                out.append(m.drain_current())
        r = np.array(ib) / np.array(ia)
        # off state: 48-61 mV at 60 nm (71-74 mV at 100 nm: charge sharing weakens the vertical field)
        assert 0.1 < r[0] < 0.33 and np.all(np.diff(r) > 0) and 0.6 < r[2] < 0.95
    i = b.nx // 2 - 5
    depth = b.y[b.j0 + int(np.argmax(b.n[i, b.j0:]))]
    assert 0.4e-7 < depth < 1.6e-7 and np.argmax(a.n[i, a.j0:]) == 0
    assert np.all(np.isfinite(b.hole_density()))


@pytest.mark.parametrize("quantum", [False, True])
def test_no_zigzag_near_the_drain(quantum):
    """In saturation the carrier density falls smoothly to the drain junction and the average velocity
    stays at v_sat (it zigzagged from node to node, 35 % above v_sat with the quantum correction)."""
    m = DD2D(L=L1, tox=2e-7, Na=1e18, hc=1e-7, mu0=300, vsat=1e7, quantum=quantum)
    for vd in (0.05, 0.4, 1.0):
        m.solve_dd(1.0, vd)
    assert m.converged
    p, x = m.channel_profile(), m.x - m.xs
    assert p["v"][(x > L1 / 2) & (x < L1 - 1e-7)].max() < 1.07e7
    ln = np.log(p["N"][(x > L1 - 20e-7) & (x < L1 - 4e-7)])
    assert np.max(np.abs(np.diff(ln, 2))) < 0.04


def test_change_formatting():
    assert qcompare.change(0.200, 0.287, "mV", 3) == "+87 mV"
    assert qcompare.change(100.0, 75.0, "pct", None) == "-25.0 %"
    assert qcompare.change(1e6, 9e6, "ratio", None) == "x 9"
    assert qcompare.change(1.0, float("nan"), "pct", None) == "nan"


@pytest.mark.parametrize("pol", ["n", "p"])
def test_cli_quantum_compare(tmp_path, capsys, pol):
    out = tmp_path / "q"
    assert cli.main(["quantum", "--type", pol, "--L", "60nm", "--von", "0.8", "--vg-min", "0", "--vg-step", "0.1",
                     "--vds-sat", "0.5", "--vgs-out", "0.8", "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "V_t (linear)" in text and "not converged" not in text
    row = {r["quantity"]: r for r in csv.DictReader(open(out / "quantum_compare.csv", encoding="utf-8"))}
    ch = {k: float(r["change_quantum"]) for k, r in row.items()}
    assert 0.05 < ch["V_t (linear)"] < 0.18 and ch["I_on"] < 0 and ch["I_off"] < 0 and ch["g_m,max"] < 0
    assert ch["T_inv (inversion)"] > 0.2 and ch["charge depth (centroid)"] > 0.7 and ch["C_gg"] < 0
    assert abs(ch["V_FB"]) < 1e-9
    for f in ("characteristics.png", "channel.png", "classical/idvg.csv", "quantum/channel.csv"):
        assert (out / f).exists(), f


def test_cli_options_reach_every_device_command(tmp_path, capsys):
    out = tmp_path / "i"
    assert cli.main(["idvg", "--L", "60nm", "--quantum", "--poly-doping", "1e20", "--vgs", "0.5,0.6", "--vds", "0.05",
                     "--out", str(out), "--no-plot"]) == 0
    assert "poly gate 1e+20 cm^-3, quantum" in capsys.readouterr().out
    assert cli.main(["quantum", "--gate", "TiN", "--poly-doping", "1e20", "--out", str(tmp_path / "x")]) == 2
    assert "needs a poly gate" in capsys.readouterr().err and not (tmp_path / "x").exists()
