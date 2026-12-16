"""Body (substrate) bias V_BS: body effect on V_t, leakage and swing, and effective mobility
versus effective field with substrate bias (universal mobility, Takagi et al.)."""
import logging

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pmmd import extract
from pmmd.constants import EPS0, EPS_SI, KB_EV, NI_SI_300, Q
from pmmd.solvers import DD2D

VT = KB_EV * 300
LOG = logging.getLogger("pmmd.tests.body_bias")
VG = np.round(np.arange(-0.2, 1.41, 0.1), 6)


def transfer(L, vbs, vds=0.05, **kw):
    d = DD2D(L=L, hc=2e-7, **kw)
    d.vb = vbs
    return np.array([(d.solve_dd(v, vds), d.drain_current() * 1e2)[1] for v in VG]), d


def gamma_theory(d, Na=1e18):
    return np.sqrt(2 * Q * EPS_SI * Na) / (d.kd * EPS0 / d.tox)


def two_phi_f(Na=1e18):
    return 2 * VT * np.log(Na / NI_SI_300)


def test_zero_body_bias_is_the_default(check):
    a, b = DD2D(L=100e-7, hc=2e-7), DD2D(L=100e-7, hc=2e-7)
    a.solve_dd(0.8, 0.05)
    b.solve_dd(0.8, 0.05, VBS=0.0)
    check("I_D with VBS = 0 equals the default", b.drain_current(), a.drain_current(), rel=1e-12, unit="A/cm")
    c = DD2D(L=100e-7, hc=2e-7)
    c.solve_dd(0.8, 0.05, VBS=-1.0)
    check("body bias is kept for later points (vb)", c.vb, -1.0, rel=0)
    c.solve_dd(1.0, 0.05)
    check("... and used by them", c.VB, -1.0, rel=0)


def test_reverse_body_bias_short_channel(check_range):
    """L = 100 nm: V_t rises, leakage falls, the swing improves (smaller depletion capacitance),
    and the body effect is weaker than the long-channel theory (charge sharing with the junctions)."""
    i0, d0 = transfer(100e-7, 0.0)
    i1, d1 = transfer(100e-7, -1.0)
    dvt = extract.vt_max_gm(VG, i1, 0.05) - extract.vt_max_gm(VG, i0, 0.05)
    theory = gamma_theory(d0) * (np.sqrt(two_phi_f() + 1) - np.sqrt(two_phi_f()))
    check_range(f"delta V_t at V_SB = 1 V (long-channel theory {theory:.3f} V)", dvt, 0.05, theory, unit="V")
    check_range("I_off(V_SB = 1 V) / I_off(0) at V_GS = 0", i1[2] / i0[2], 0, 0.1)
    ss0 = extract._ss_near_threshold(VG, i0, 1e-1)        # window below I_crit, wider on a coarse step
    ss1 = extract._ss_near_threshold(VG, i1, 1e-1)
    check_range("SS improves with reverse body bias", (ss0 - ss1) * 1e3, 0.5, 10, unit="mV/dec")
    d1.solve_dd(1.0, 0.05)
    check_range("current continuity with body bias, on state", d1.continuity_error(), 0, 1e-6)


@pytest.mark.slow
def test_body_effect_coefficient_long_channel(check, check_range, plot):
    """L = 400 nm: V_t = V_t0 + gamma (sqrt(2 phi_F + V_SB) - sqrt(2 phi_F)), gamma = sqrt(2 q eps N_a)/C_ox."""
    vbs = np.array([0.0, -0.5, -1.0, -2.0])
    vt = []
    for v in vbs:
        i, d = transfer(400e-7, v)
        vt.append(extract.vt_max_gm(VG, i, 0.05))
    vt = np.array(vt)
    x = np.sqrt(two_phi_f() - vbs)
    gamma, b = np.polyfit(x, vt, 1)
    theory = gamma_theory(d)
    LOG.info("V_t(V_BS) = %s; gamma fit %.3f, theory %.3f V^1/2", np.round(vt, 4).tolist(), gamma, theory)
    check("body-effect coefficient gamma vs sqrt(2 q eps_Si N_a)/C_ox", gamma, theory, rel=0.15, unit="V^1/2")
    check_range("linearity of V_t in sqrt(2 phi_F + V_SB): max residual",
                float(np.max(np.abs(vt - (gamma * x + b)))), 0, 0.01, unit="V")

    fig, ax = plt.subplots(figsize=(4.8, 3.2), layout="constrained")
    ax.plot(x, vt, "o", label="DD2D, L = 400 nm")
    ax.plot(x, gamma * x + b, "-", label=f"fit: γ = {gamma:.3f} V$^{{1/2}}$")
    ax.plot(x, vt[0] + theory * (x - x[0]), "--", label=f"theory: γ = {theory:.3f} V$^{{1/2}}$")
    ax.set_xlabel(r"$\sqrt{2\phi_F + V_{SB}}$ (V$^{1/2}$)"); ax.set_ylabel("V_t (max g_m, V)")
    ax.legend(); ax.grid(alpha=0.3); ax.set_title("Body effect")
    plot(fig, "body_effect")


@pytest.mark.slow
def test_effective_mobility_universal_with_substrate_bias(check_range, plot):
    """mu_eff(E_eff) is one curve whatever the substrate bias (field-degradation mobility model);
    the solver's depletion charge matches sqrt(2 q eps N_a (2 phi_F + V_SB))."""
    curves, ratio = {}, {}
    for v in (0.0, -1.0, -2.0):
        d = DD2D(L=400e-7, hc=2e-7, mobility="field")
        d.vb = v
        pts = []
        for vg in np.arange(0.6, 1.61, 0.2):
            d.solve_dd(vg, 0.02)
            r = d.effective_mobility()
            pts.append((r["e_eff"], r["mu_eff"]))
        curves[v] = np.array(pts).T
        ratio[v] = r["q_dep"] / np.sqrt(2 * EPS_SI * Q * 1e18 * (two_phi_f() - v))
    for v, rr in ratio.items():
        check_range(f"Q_dep from the solver / depletion theory at V_BS = {v:g} V", rr, 0.9, 1.1)
    e_ref = 0.9e6
    mu_ref = np.array([np.interp(e_ref, *curves[v]) for v in curves])
    LOG.info("mu_eff(E_eff = 0.9 MV/cm) at V_BS = 0, -1, -2 V: %s", np.round(mu_ref, 1).tolist())
    # the field-degradation model uses the local field, so it is only approximately universal:
    # at equal E_eff more depletion charge means a weaker surface field and a higher mu_eff
    check_range("universality: spread of mu_eff at 0.9 MV/cm across V_BS (as for N_a)", np.ptp(mu_ref) / mu_ref.mean(),
                0, 0.15)
    lo = [curves[v][0][0] for v in curves]
    check_range("substrate bias raises E_eff at the first V_GS", lo[-1] / lo[0], 1.1, None)

    fig, ax = plt.subplots(figsize=(4.8, 3.2), layout="constrained")
    for v, (e, mu) in curves.items():
        ax.plot(e / 1e6, mu, "o-", label=f"V_BS = {v:g} V")
    ax.set_xlabel("E_eff (MV/cm)"); ax.set_ylabel("µ_eff (cm²/V·s)"); ax.grid(alpha=0.3); ax.legend()
    ax.set_title("Effective mobility with substrate bias (L = 400 nm)")
    plot(fig, "mueff_substrate_bias")
