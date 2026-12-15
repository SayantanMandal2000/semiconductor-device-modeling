"""Group 2: I_on at a fixed I_off (--iso-ioff), the I_on-I_off trade-off curve, L_met against
depth and the depth of the off-state leakage path."""
import math
import types

import numpy as np
import pytest

from pmmd import cli
from pmmd.solvers.dd2d import DD2D
from pmmd.solvers.poisson2d_bulk import MOS2D

NM = 1e-7


def _args(**kw):
    a = dict(von=1.0, vg_step=0.05, iso_ioff=None)
    a.update(kw)
    return types.SimpleNamespace(**a)


def _curve(v, ss=0.08, i0=1e-1, vt=0.2):
    """Exponential below vt (SS = ss V/dec), linear above it: I(vt) = i0."""
    v = np.asarray(v, float)
    sub = i0 * 10 ** ((v - vt) / ss)
    return np.where(v < vt, sub, i0 + 1000 * (v - vt))


def test_iso_ioff_reads_the_curve_at_von_plus_shift():
    v = np.round(np.arange(-0.3, 1.2001, 0.05), 6)            # reaches V_on + dV: no extension needed
    i = _curve(v)
    r = cli.iso_ioff(_args(iso_ioff=1e-3), v, i, np.ones(len(v), bool), verbose=False)
    dv = 0.2 - 2 * 0.08                            # I = 1e-3 two decades below I(vt) = 0.1
    assert r["dv_iso"] == pytest.approx(dv, abs=2e-3)
    assert r["i_on_iso"] == pytest.approx(float(_curve(1.0 + dv)), rel=0.02)


def test_iso_ioff_outside_the_range_is_nan():
    v = np.round(np.arange(-0.3, 1.0001, 0.05), 6)
    r = cli.iso_ioff(_args(iso_ioff=1e-12), v, _curve(v), np.ones(len(v), bool), verbose=False)
    assert math.isnan(r["i_on_iso"])


def test_tradeoff_curve_is_the_shifted_transfer_curve():
    v = np.round(np.arange(-0.3, 1.0001, 0.05), 6)
    i = _curve(v)
    dv, ioff, ion = cli.iso_ioff(_args(), v, i, np.ones(len(v), bool), verbose=False)["curve"]
    assert dv[0] == pytest.approx(-0.3) and dv[-1] == pytest.approx(0.0)
    assert ioff[-1] == pytest.approx(float(_curve(0.0)), rel=1e-6)
    assert ion[-1] == pytest.approx(float(_curve(1.0)), rel=1e-6)
    assert np.all(np.diff(ioff) > 0) and np.all(np.diff(ion) > 0)


def test_lmet_profile_matches_the_surface_value_and_ends_at_the_junction_depth():
    m = MOS2D(L=100 * NM)
    y, lm = m.metallurgical_length_profile()
    assert lm[0] == pytest.approx(m.metallurgical_length(), rel=1e-9)
    deepest = y[np.isfinite(lm)].max()
    assert 15 * NM < deepest < 30 * NM                     # x_j = 20 nm with graded edges
    assert math.isnan(m.metallurgical_length_at(60 * NM))
    assert m.metallurgical_length_at(0.0) == pytest.approx(lm[0])


def test_leakage_is_deeper_in_a_light_body():
    out = {}
    for name, na in (("heavy", 1e18), ("light", 1e17)):
        m = DD2D(L=60 * NM, Na=na)
        m.solve_dd(0.0, 1.0)
        c = m.current_depth()
        assert np.isclose(np.sum(c["current"]) * 1e2, m.drain_current() * 1e2, rtol=0.05)
        out[name] = c["y_mean"]
    assert out["heavy"] < 3 * NM < 6 * NM < out["light"]


def test_extract_writes_tradeoff_and_leakage(tmp_path):
    out = tmp_path / "x"
    assert cli.main(["extract", "--L", "100nm", "--vg-step", "0.1", "--iso-ioff", "1e-3", "--no-plot",
                     "--out", str(out)]) == 0
    rows = {r[0]: float(r[1]) for r in cli.csv.reader(open(out / "figures_of_merit.csv", encoding="utf-8"))
            if r[0] != "quantity"}
    assert rows["iso_ioff"] == 1e-3 and 0 < rows["i_on_iso"] < rows["i_on"] * 2
    assert 0 < rows["y_leak"] < 5 and rows["lmet_leak"] == pytest.approx(89.1, abs=0.5)
    for f in ("ion_ioff.csv", "leakage_depth.csv", "lmet_depth.csv"):
        assert (out / f).exists()
