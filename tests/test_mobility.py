"""Mobility models of the drift-diffusion simulator (DD2D mobility=...)."""
import logging

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pmmd.constants import EPS_SI, KB_EV, NI_SI_300, Q
from pmmd.materials import mobility_ct
from pmmd.solvers import DD2D

LOG = logging.getLogger("pmmd.tests.mobility")
VT = KB_EV * 300.0


def dev(**kw):
    base = dict(L=100e-7, Na=1e18, tox=2e-7, hc=2e-7)
    base.update(kw)
    return DD2D(**base)


def test_unknown_model_rejected():
    with pytest.raises(ValueError):
        dev(mobility="magic")


def test_constant_model_is_unchanged(check):
    d = dev(vsat=1e7)
    d.solve_dd(0.25, 0.05); d.solve_dd(0.5, 0.05); d.solve_dd(0.75, 0.05); d.solve_dd(1.0, 0.05)
    check("constant mobility: I_D(1 V, 50 mV) [golden, C_ox fix]", d.drain_current() * 1e2, 166.84, rel=0.005,
          unit="uA/um")


def test_caughey_thomas_edges(check):
    d = dev(mobility="doping")
    mu = d._low_field_mobility()
    mid = np.argmin(np.abs(d.x - 0.5 * (d.xs + d.xd)))
    # an x-edge in the middle of the channel at the surface, and one in the source
    k_ch = np.where((d._ea[: d._n_xedges] // d.ny == mid) & (d._ea[: d._n_xedges] % d.ny == d.j0))[0][0]
    k_sd = np.where((d._ea[: d._n_xedges] // d.ny == 2) & (d._ea[: d._n_xedges] % d.ny == d.j0))[0][0]
    check("channel edge = Caughey-Thomas mu(N_a = 1e18)", mu[k_ch], float(mobility_ct(1e18)), rel=1e-6, unit="cm2/Vs")
    check("source edge = Caughey-Thomas mu(1e20 + 1e18)", mu[k_sd], float(mobility_ct(1.01e20)), rel=0.02,
          unit="cm2/Vs")


def test_field_degradation_halves_at_ecrit(check):
    d = dev(mobility="field", mu0=300.0, ecrit=1.0e6, nu=1.7)
    d.solve_dd(0.5, 0.0)
    psi = d.psi.copy()
    psi[:, d.j0:] = 1.0e6 * d.y[d.j0:]          # synthetic uniform 1 MV/cm vertical field
    mu = d._edge_mobility(np.zeros(d.nx * d.ny), psi)
    deep = (d._ea[: d._n_xedges] % d.ny) == d.j0 + 5
    check("mu at E_perp = E_c", float(np.median(mu[: d._n_xedges][deep])), 150.0, rel=1e-6, unit="cm2/Vs")


@pytest.mark.slow
def test_models_order_and_transconductance_degradation(check, check_range, plot):
    vg = np.round(np.arange(0.2, 1.61, 0.1), 6)
    curves = {}
    for m in ("constant", "doping", "field", "full"):
        d = dev(vsat=1e7, mobility=m)
        curves[m] = d.sweep_vgs(vg, 0.05) * 1e2
        LOG.info("mobility %-8s I_D(1.0 V) = %.1f uA/um, I_D(1.6 V) = %.1f uA/um", m, curves[m][8], curves[m][-1])
    i = {m: c[8] for m, c in curves.items()}
    check_range("I_D(doping) / I_D(constant)  (S/D series resistance)", i["doping"] / i["constant"], 0.6, 0.95)
    check_range("I_D(field) / I_D(constant)  (surface scattering)", i["field"] / i["constant"], 0.4, 0.9)
    check_range("I_D(full) / I_D(field)", i["full"] / i["field"], 0.6, 1.0)
    gm = np.gradient(curves["full"], vg)
    k = int(np.argmax(gm))
    check_range("full model: V_GS at g_m peak (just above V_t)", vg[k], 0.2, 0.8, unit="V")
    check_range("full model: g_m(1.6 V) / g_m,max  (mobility roll-off)", gm[-1] / gm.max(), 0.0, 0.8)

    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), layout="constrained")
    for m, c in curves.items():
        ax[0].plot(vg, c, label=m)
        ax[1].plot(vg, np.gradient(c, vg), label=m)
    ax[0].set_ylabel("I_D (µA/µm)"); ax[1].set_ylabel("g_m (µS/µm)")
    for a in ax:
        a.set_xlabel("V_GS (V)"); a.grid(alpha=0.3); a.legend(title="mobility")
    fig.suptitle("L = 100 nm, V_DS = 50 mV: mobility models")
    plot(fig, "mobility_models_iv_gm")


@pytest.mark.slow
def test_universal_mobility(check_range, plot):
    """mu_eff versus E_eff collapses onto one curve for different body dopings."""
    L, vds, e_ref = 400e-7, 0.02, 1.1e6
    mu_at_ref, curves = {}, {}
    for Na in (5e17, 1e18, 2e18):
        d = DD2D(L=L, Na=Na, tox=2e-7, hc=2e-7, mobility="field", mu0=300.0)
        qdep = np.sqrt(2 * EPS_SI * Q * Na * 2 * VT * np.log(Na / NI_SI_300))
        pts = []
        for vg in np.arange(0.6, 1.41, 0.2):
            d.solve_dd(vg, vds)
            qinv = Q * d.inversion_charge(0.5 * (d.xs + d.xd))
            pts.append(((qdep + 0.5 * qinv) / EPS_SI, d.drain_current() * L / (qinv * vds)))
        e, mu = np.array(pts).T
        curves[Na] = (e, mu)
        mu_at_ref[Na] = float(np.interp(e_ref, e, mu))
        LOG.info("N_a = %.0e: mu_eff(E_eff = 1.1 MV/cm) = %.1f cm2/Vs", Na, mu_at_ref[Na])
    v = np.array(list(mu_at_ref.values()))
    check_range("universality: spread of mu_eff at 1.1 MV/cm", (v.max() - v.min()) / v.mean(), 0.0, 0.08)
    check_range("mu_eff at E_eff = 1.1 MV/cm", float(v.mean()), 150.0, 260.0, unit="cm2/Vs")

    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    for Na, (e, mu) in curves.items():
        ax.plot(e / 1e6, mu, "o-", label=f"N_a = {Na:.0e}")
    ax.set_xlabel("E_eff (MV/cm)"); ax.set_ylabel("µ_eff (cm²/V·s)"); ax.grid(alpha=0.3); ax.legend()
    ax.set_title("Universal mobility (field model)")
    plot(fig, "universal_mobility")
