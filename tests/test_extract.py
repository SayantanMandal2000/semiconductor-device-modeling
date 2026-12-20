"""Parameter extraction (pmmd.extract) on synthetic I-V curves with known answers."""
import numpy as np
import pytest

from pmmd import extract

VT_TRUE, SS_TRUE = 0.30, 0.080          # V, V/dec


def synthetic_transfer(vgs, vt=VT_TRUE, ss=SS_TRUE, i_t=0.1, k=200.0):
    """Exponential below V_t with swing ss, linear above (continuous): a textbook MOSFET."""
    vgs = np.asarray(vgs, dtype=float)
    sub = i_t * 10 ** ((vgs - vt) / ss)
    above = i_t + k * np.maximum(vgs - vt, 0.0)
    return np.where(vgs < vt, sub, above)


def test_constant_current_vt(check):
    vgs = np.arange(-0.2, 1.01, 0.02)
    check("constant-current V_t", extract.vt_constant_current(vgs, synthetic_transfer(vgs), 0.1),
          VT_TRUE, abs=1e-9, unit="V")


def test_subthreshold_swing_fit_and_minimum(check):
    vgs = np.arange(-0.2, 1.01, 0.02)
    i = synthetic_transfer(vgs)
    check("SS, least-squares in 1e-4..1e-2", extract.subthreshold_swing(vgs, i, 1e-4, 1e-2) * 1e3,
          SS_TRUE * 1e3, rel=1e-9, unit="mV/dec")
    check("SS, default window (2 decades from the floor)", extract.subthreshold_swing(vgs, i) * 1e3,
          SS_TRUE * 1e3, rel=1e-9, unit="mV/dec")


def test_max_gm_extrapolation_on_linear_device(check):
    vgs = np.arange(0.0, 1.21, 0.01)
    i = 50.0 * np.maximum(vgs - 0.4, 0) + 1e-6 * vgs   # linear above V_t = 0.4 V
    check("max-g_m V_t (V_DS = 0)", extract.vt_max_gm(vgs, i), 0.4, abs=0.01, unit="V")


def test_dibl_definition(check):
    check("DIBL", extract.dibl(0.30, 0.25, 0.05, 1.05) * 1e3, 50.0, rel=1e-12, unit="mV/V")


def test_on_off_and_unsorted_input(check):
    vgs = np.arange(-0.2, 1.01, 0.05)
    i = synthetic_transfer(vgs)
    perm = np.random.default_rng(0).permutation(vgs.size)
    i_on, i_off, ratio = extract.on_off(vgs[perm], i[perm], v_on=1.0, v_off=0.0)
    check("I_on", i_on, synthetic_transfer([1.0])[0], rel=1e-9)
    check("I_on / I_off", ratio, i_on / synthetic_transfer([0.0])[0], rel=1e-6)


def test_ioff_below_the_floor_is_extrapolated_along_ss():
    """Deep-off points left out (below the numerical floor): the curve starts at 0.15 V. I_off at
    V_GS = 0 follows the subthreshold slope down; it is not the current at 0.15 V."""
    vgs = np.arange(0.15, 1.01, 0.05)
    i = synthetic_transfer(vgs)
    want = synthetic_transfer([0.0])[0]                     # 0.1 * 10^(-0.3/0.08)
    i_off, frm = extract.off_current(vgs, i, 0.0, i_crit=0.1)
    assert i_off == pytest.approx(want, rel=1e-9) and frm == pytest.approx(0.15)
    assert i_off < i[0] / 10                                # was i[0] before the fix
    _, i_off2, ratio = extract.on_off(vgs, i, v_on=1.0, i_crit=0.1)
    assert i_off2 == pytest.approx(want, rel=1e-9) and ratio == pytest.approx(i[-1] / want, rel=1e-9)


def test_ioff_extrapolation_falls_with_vt():
    """A higher V_t (higher phi_m) gives a lower I_off, by one decade per SS, even when the
    deep-off part of each curve is cut at a different V_GS."""
    out = []
    for vt, cut in ((0.30, 0.15), (0.38, 0.25)):
        vgs = np.arange(cut, 1.01, 0.05)
        out.append(extract.off_current(vgs, synthetic_transfer(vgs, vt=vt), 0.0, i_crit=0.1)[0])
    assert np.log10(out[0] / out[1]) == pytest.approx(0.08 / SS_TRUE, rel=1e-9)


def test_ioff_inside_the_range_is_unchanged():
    vgs = np.arange(-0.2, 1.01, 0.05)
    i_off, frm = extract.off_current(vgs, synthetic_transfer(vgs), 0.0)
    assert i_off == pytest.approx(synthetic_transfer([0.0])[0], rel=1e-9) and np.isnan(frm)
    assert "ioff_extrap_from" not in extract.figures_of_merit(vgs, synthetic_transfer(vgs), synthetic_transfer(vgs),
                                                              0.05, 1.0, 0.1, 1.0)


def test_ioff_cannot_be_extrapolated():
    vgs = np.array([0.3, 0.35, 0.4])
    i_off, frm = extract.off_current(vgs, np.array([1e-3, 0.5, 2.0]), 0.0, i_crit=0.1)
    assert np.isnan(i_off) and frm == pytest.approx(0.3)                  # one subthreshold point only
    i_off, _ = extract.off_current(vgs, np.array([5e-3, 5e-3, 5e-3]), 0.0)
    assert np.isnan(i_off)                                                # flat: no subthreshold slope


def test_ioff_fit_ignores_points_above_threshold():
    """A cut just below V_t: only the subthreshold points set the slope."""
    vgs = np.arange(0.20, 1.01, 0.05)                      # 0.20, 0.25 below V_t = 0.30; 0.30.. above
    i_off, _ = extract.off_current(vgs, synthetic_transfer(vgs), 0.0, i_crit=0.1)
    assert i_off == pytest.approx(synthetic_transfer([0.0])[0], rel=1e-9)


def test_fom_marks_an_extrapolated_ioff():
    vgs = np.arange(0.15, 1.01, 0.05)
    i = synthetic_transfer(vgs)
    r = extract.figures_of_merit(vgs, i, i, 0.05, 1.0, 0.1, 1.0)
    assert r["ioff_extrap_from"] == pytest.approx(0.15)
    assert r["i_off"] == pytest.approx(synthetic_transfer([0.0])[0], rel=1e-9)


def test_vt_outside_range_raises():
    vgs = np.linspace(0, 1, 11)
    with pytest.raises(ValueError):
        extract.vt_constant_current(vgs, synthetic_transfer(vgs), 1e9)


def test_figures_of_merit_bundle(check):
    vgs = np.round(np.arange(-0.2, 1.0001, 0.01), 10)      # both thresholds lie on the grid
    lin = synthetic_transfer(vgs)
    sat = synthetic_transfer(vgs, vt=VT_TRUE - 0.05)      # 50 mV shift at 1 V
    res = extract.figures_of_merit(vgs, lin, sat, 0.05, 1.05, 0.1, 1.0)
    check("bundle: DIBL", res["dibl"] * 1e3, 50.0, rel=1e-6, unit="mV/V")
    check("bundle: SS (sat)", res["ss_sat"] * 1e3, SS_TRUE * 1e3, rel=1e-9, unit="mV/dec")


def test_noise_floor_points_are_ignored(check):
    """A simulated curve dips to ~0 (even negative) at its lowest V_GS: SS must ignore it."""
    vgs = np.round(np.arange(-0.3, 1.0001, 0.1), 10)
    i = synthetic_transfer(vgs, vt=0.45)
    i[0] = -1.2e-9                                          # numerical noise around zero
    check("SS with a negative noise point", extract.subthreshold_swing(vgs, i) * 1e3,
          SS_TRUE * 1e3, rel=1e-6, unit="mV/dec")
    res = extract.figures_of_merit(vgs, i, i, 0.05, 1.0, 0.1, 1.0)
    check("bundle SS near threshold", res["ss_lin"] * 1e3, SS_TRUE * 1e3, rel=1e-6, unit="mV/dec")
