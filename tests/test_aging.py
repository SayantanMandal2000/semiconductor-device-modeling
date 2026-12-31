"""Aging by BTI and hot carriers (pmmd.aging, pmmd aging): laws, place of the damage, linear against full, CLI."""
import csv

import numpy as np
import pytest

from pmmd import aging as ag, cli
from pmmd.constants import Q
from pmmd.solvers import DD2D

KW = dict(L=100e-7, tox=2e-7, Na=1e18, hc=2e-7, mu0=300, vsat=1e7, T=398.0)
TEN = 10 * ag.YEAR


def stressed(vgs=1.2, vds=1.2, **kw):
    d = DD2D(**{**KW, **kw})
    for v in (0.05, 0.4, 0.8, 1.2, 1.6):
        if v < vds:
            d.solve_dd(vgs, v)
    d.solve_dd(vgs, vds)
    return d


def test_time_laws_and_saturation():
    s = ag.Stress(stressed())
    (b1, h1), (b2, h2) = s.traps(TEN * 1e-8), s.traps(TEN * 1e-6)
    i = len(b1) // 2
    assert np.log10(b2[i] / b1[i]) == pytest.approx(2 / 6, rel=0.02)
    j = int(np.argmax(h1))
    assert np.log10(h2[j] / h1[j]) == pytest.approx(1.0, rel=0.02)
    b, h = s.traps(TEN * 1e12)
    assert max(b.max(), h.max()) <= ag.N0
    assert np.allclose(s.traps(TEN, duty=0.25)[1], s.traps(TEN / 4)[1])


def test_place_and_drivers():
    """BTI over the channel, more of it hot and at a high gate voltage; hot carriers at the drain, none without V_DS."""
    d = stressed()
    b, h = ag.Stress(d).traps(TEN)
    x = (d.x - d.xs) / d.L
    assert x[int(np.argmax(h))] > 0.9 and x[int(np.argmax(b))] < 0.3
    assert ag.carrier_field(d).max() * ag.L_E < 1.2                       # the energy stays below q V_DS
    b0, h0 = ag.Stress(stressed(vds=0.0)).traps(TEN)
    assert h0.max() < 1e-3 * h.max()
    i = len(b0) // 2
    assert np.ptp(b0[i - 10: i + 10]) < 0.01 * b0[i]
    assert ag.Stress(stressed(vds=0.0, T=300.0)).traps(TEN)[0][i] < 0.6 * b0[i]
    e = ag.oxide_field(stressed(vds=0.0))[i]
    e2 = ag.oxide_field(stressed(vgs=1.4, vds=0.0))[i]
    assert e2 - e == pytest.approx(0.2 / 2e-7 * 1e-6, rel=0.1)            # the extra 0.2 V drops in the oxide


@pytest.mark.parametrize("kw", [{}, dict(polarity="p", mu0=125, vsat=8e6), dict(quantum=True)])
def test_traps_shift_vt_and_linear_method(kw):
    d = DD2D(**{**KW, **kw})
    vt, lin, q = ag.find_vt(d, 0.1, 0.05, 1e-3)
    n = np.full(d.nx, 2e11)
    charge = ag.linear_shift(lin, q, n, alpha=0.0)
    assert charge == pytest.approx(Q * 2e11 / d.cox, rel=0.1)
    both = ag.linear_shift(lin, q, n)
    assert both > charge
    ag.apply(d, n)
    v2, _, _ = ag.find_vt(d, vt, 0.05, 1e-3)
    assert v2 - vt == pytest.approx(both, rel=0.05)
    ag.apply(d)
    assert ag.find_vt(d, v2, 0.05, 1e-3)[0] == pytest.approx(vt, abs=2e-5)     # taking them out restores it


def test_damage_at_the_drain_costs_current_not_vt():
    d = DD2D(**KW)
    _, lin, q = ag.find_vt(d, 0.05, 0.05, 1e-3)
    e = DD2D(**KW)
    e.solve_dd(1.2, 0.05)
    lon = ag.Linearized(e)
    qon = lon.sensitivity()
    x = (d.x - d.xs) * 1e7
    strip = {p: np.where(abs(x - p) <= 5, 1e12, 0.0) for p in (50, 90)}
    assert ag.linear_shift(lin, q, strip[90]) < 0.15 * ag.linear_shift(lin, q, strip[50])
    assert ag.linear_loss(lon, qon, strip[90]) > 0.5 * ag.linear_loss(lon, qon, strip[50])


def test_lifetime_solver():
    assert ag.lifetime(lambda t: 1e-3 * t ** 0.5, 0.05) == pytest.approx(2500, rel=1e-6)
    assert ag.lifetime(lambda t: 0.0, 1.0) == float("inf")


def test_cli_aging(tmp_path, capsys):
    out = tmp_path / "a"
    assert cli.main(["aging", "--type", "p", "--vgs", "0:1.2:0.3", "--out", str(out), "--log-dir", str(tmp_path)]) == 0
    text = capsys.readouterr().out
    assert "highest V_DD" in text and (out / "aging.png").exists()
    r = list(csv.DictReader(open(out / "aging_lifetime.csv", encoding="utf-8")))
    life = np.array([float(x["lifetime_both_years"]) for x in r])
    assert np.all(np.diff(life) <= 0) or np.all(np.diff(life[np.isfinite(life)]) < 0)
    full = list(csv.DictReader(open(out / "aging_full.csv", encoding="utf-8")))
    line = list(csv.DictReader(open(out / "aging_time.csv", encoding="utf-8")))
    assert float(full[-1]["dVt_mV"]) == pytest.approx(float(line[-1]["dVt_both_mV"]), rel=0.1)
