"""Self-heating (pmmd.heat, pmmd heat): heat equation against closed forms, power balance, limits, CLI."""
import csv

import numpy as np
import pytest

from pmmd import cli, heat
from pmmd.solvers import DD2D

KW = dict(L=60e-7, tox=2e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7)


def heated(vds=1.0, vgs=1.2, options=None, **kw):
    d = DD2D(self_heating=True, heat_options=options, **{**KW, **kw})
    for v in (0.05, vds):
        d.solve_dd(vgs, v)
    return d


def test_uniform_heat_at_the_surface_against_the_slab():
    """Heat spread evenly over the surface flows straight down: linear T, drop P depth / (k l), then R'."""
    th = heat.Thermal(DD2D(**KW))
    p = np.zeros((th.nx, th.ns))
    p[:, 0] = 0.1 * th.wx / th.length                                  # 0.1 W/cm: small rise, constant k
    T = th.solve(p, np.full(p.shape, 300.0))
    r = heat.spreading_resistance(1e-4, th.length, heat.K_SI)
    assert T[:, -1] == pytest.approx(300 + 0.1 * r, rel=1e-9)
    assert T[:, 0] - T[:, -1] == pytest.approx(0.1 * th.y[-1] / (heat.K_SI * th.length), rel=1e-6)


def test_buried_oxide_without_fins_would_be_hotter():
    d = DD2D(**KW)
    p = np.zeros((d.nx, d.ny - d.j0))
    p[d.nx // 2, 0] = 1.0
    T0 = np.full(p.shape, 300.0)
    rise = {b: heat.Thermal(d, box=b).solve(p, T0).max() - 300 for b in (None, 25e-7, 145e-7)}
    assert rise[None] < rise[25e-7] < rise[145e-7] < 145e-7 / (heat.K_OX * (d.x[-1] - d.x[0]))


@pytest.mark.parametrize("polarity,quantum", [("n", False), ("p", False), ("n", True)])
def test_power_balance_and_lower_current(polarity, quantum):
    d = heated(polarity=polarity, quantum=quantum)
    assert d.converged
    assert d.heat.sum() == pytest.approx(d.drain_current() * 1.0, rel=1e-4)
    cold = DD2D(polarity=polarity, quantum=quantum, **KW)
    for v in (0.05, 1.0):
        cold.solve_dd(1.2, v)
    assert 0.9 < d.drain_current() / cold.drain_current() < 0.999
    r = heat.report(d)
    assert 300 < r["t_source"] < r["t_channel"] < r["t_peak"]
    assert 0.5 * d.L < r["x_peak"] < d.L + 5e-7                        # hot spot at the drain end


def test_no_power_no_change():
    """Without current the heated device is the isothermal one; a good heat sink gives it back at any bias."""
    d, cold = DD2D(self_heating=True, **KW), DD2D(**KW)
    d.solve_dd(1.0, 0.0); cold.solve_dd(1.0, 0.0)
    assert d.T_map == pytest.approx(300.0, abs=1e-6)
    assert d.psi == pytest.approx(cold.psi, abs=1e-6)
    sink = heated(options=dict(k_si=1e4))
    for v in (0.05, 1.0):
        cold.solve_dd(1.2, v)
    assert sink.drain_current() == pytest.approx(cold.drain_current(), rel=1e-4)


def test_given_thermal_resistance():
    d = heated(options=dict(rth=50.0))
    assert heat.report(d)["rth"] == pytest.approx(50.0, rel=1e-3)
    with pytest.raises(ValueError):
        DD2D(self_heating=True, heat_options=dict(rth=50.0, box=1e-5), **KW)


def test_cli_heat(tmp_path, capsys):
    out = tmp_path / "h"
    assert cli.main(["heat", "--L", "60nm", "--rth", "80", "--vgs", "1.2", "--vds", "0:1.2:0.3", "--out", str(out),
                     "--log-dir", str(tmp_path)]) == 0
    assert "negative g_ds" in capsys.readouterr().out and (out / "heat.png").exists()
    r = list(csv.DictReader(open(out / "heat_VGS_1.2V.csv", encoding="utf-8")))
    assert float(r[-1]["ID_heated_uA_per_um"]) < float(r[-1]["ID_isothermal_uA_per_um"])
    assert float(r[-1]["T_channel_K"]) > 330


def test_cli_options_need_self_heating(tmp_path, capsys):
    assert cli.main(["idvd", "--box", "145nm", "--out", str(tmp_path / "x"), "--log-dir", str(tmp_path)]) == 2
    assert "--self-heating" in capsys.readouterr().err
