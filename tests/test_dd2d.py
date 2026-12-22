"""2D drift-diffusion simulator (pmmd.solvers.DD2D).

Verification levels
1. Discretisation identities  - the Bernoulli function behind Scharfetter-Gummel
2. Conservation laws          - zero current in equilibrium, source current = drain current
3. Analytical limits          - long-channel linear-region drift current, subthreshold swing
4. Device behaviour           - saturation, velocity-saturation limit

Each numerical comparison goes through the ``check`` fixture (logged with measured value,
reference, error and tolerance), and the tests save their I-V curves and device maps
through the ``plot`` fixture into test-results/plots/.
"""
import logging

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pmmd.constants import EPS0, EPS_SI, KB_EV, NI_SI_300, Q
from pmmd.solvers import DD2D
from pmmd.solvers.dd2d import bernoulli

LOG = logging.getLogger("pmmd.tests.dd2d")
VT = KB_EV * 300.0
NA, TOX = 1e18, 2e-7
UA_PER_UM = 1e2            # A/cm -> uA/um


def body_factor():
    cox = 3.9 * EPS0 / TOX
    phif = VT * np.log(NA / NI_SI_300)
    wdm = np.sqrt(2 * EPS_SI * 2 * phif / (Q * NA))
    return 1 + EPS_SI / wdm / cox


def log_device(d, label):
    LOG.info("DEVICE %s: L = %.0f nm, t_ox = %.1f nm, N_a = %.1e cm^-3, mu0 = %g, vsat = %s, grid %d x %d = %d nodes",
             label, d.L * 1e7, d.tox * 1e7, d.Na, d.mu0, d.vsat, d.nx, d.ny, d.nx * d.ny)


def log_bias(d):
    LOG.info("BIAS   V_GS = %.3f V, V_DS = %.3f V: I_D = %.5e A/cm (%.4g uA/um), Gummel iterations %d, converged %s",
             d.VG, d.VDS, d.drain_current(), d.drain_current() * UA_PER_UM, d.history[-1], d.converged)


# ------------------------------------------------------------------ 1. discretisation identities
def test_bernoulli_identities(check, plot):
    x = np.linspace(-30, 30, 601)
    check("B(0)", bernoulli(np.array([0.0]))[0], 1.0, rel=1e-12)
    check("max |B(x) - B(-x) + x|  (drift limit)", np.max(np.abs(bernoulli(x) - bernoulli(-x) + x)), 0.0, abs=1e-10)
    xs = np.array([1e-6, 1e-3, 0.5, 5.0])
    check("max rel. error vs x/(e^x - 1)", np.max(np.abs(bernoulli(xs) / (xs / np.expm1(xs)) - 1)), 0.0, abs=1e-10)

    fig, ax = plt.subplots(figsize=(4, 3))
    ax.semilogy(x, bernoulli(x), label="B(x)")
    ax.semilogy(x, bernoulli(-x), "--", label="B(-x)")
    ax.set_xlabel("x = Δψ / V_T"); ax.set_ylabel("Bernoulli function"); ax.legend(); ax.grid(alpha=0.3)
    ax.set_title("Scharfetter-Gummel weights")
    plot(fig, "bernoulli")


# ------------------------------------------------------------------ 2. conservation laws
@pytest.fixture(scope="module")
def short_device():
    d = DD2D(L=100e-7, Na=NA, tox=TOX, hc=2e-7)
    log_device(d, "short")
    return d


def test_no_current_in_equilibrium(short_device, check):
    d = short_device
    d.solve_dd(1.0, 0.0); log_bias(d)
    i0 = abs(d.drain_current())
    d.solve_dd(1.0, 0.05); log_bias(d)
    check("|I_D(V_DS=0)| / I_D(V_DS=50 mV)", i0 / d.drain_current(), 0.0, abs=1e-8)


def test_current_continuity_source_equals_drain(short_device, check, plot):
    d = short_device
    d.solve_dd(1.0, 0.1); log_bias(d)
    assert d.converged
    check("I_D at drain / I_D at source", d.drain_current("drain") / d.drain_current("source"), 1.0, rel=1e-6)

    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6), layout="constrained")
    X, Y = d.X * 1e7, d.Y * 1e7
    c0 = ax[0].contourf(X, Y, d.psi, 40, cmap="viridis"); fig.colorbar(c0, ax=ax[0], label="ψ (V)")
    c1 = ax[1].contourf(X[:, d.j0:], Y[:, d.j0:], np.log10(np.maximum(d.n, 1))[:, d.j0:], 40, cmap="magma")
    fig.colorbar(c1, ax=ax[1], label="log10 n (cm$^{-3}$)")
    for a, t in zip(ax, ["Potential", "Electron density"], strict=True):
        a.set_ylim(40, -d.tox * 1e7); a.set_xlabel("x (nm)"); a.set_ylabel("y (nm)")
        a.set_title(t)
    fig.suptitle("L = 100 nm, V_GS = 1 V, V_DS = 0.1 V")
    plot(fig, "potential_and_electron_maps")


# ------------------------------------------------------------------ 3. analytical limits
@pytest.mark.slow
def test_linear_region_matches_drift_of_inversion_charge(check, plot):
    L, vds, mu = 400e-7, 0.02, 300.0
    d = DD2D(L=L, Na=NA, tox=TOX, hc=2e-7, mu0=mu); log_device(d, "long")
    vgs = np.arange(0.4, 1.01, 0.1)
    sim, ref = [], []
    for vg in vgs:
        d.solve_dd(vg, vds); log_bias(d)
        sim.append(d.drain_current())
        ref.append(mu * Q * d.inversion_charge(0.5 * (d.xs + d.xd)) * vds / L)
    check("I_D / (mu q Q_inv V_DS / L) at V_GS = 1 V", sim[-1] / ref[-1], 1.0, rel=0.05)

    fig, ax = plt.subplots(figsize=(4.2, 3))
    ax.plot(vgs, np.array(sim) * UA_PER_UM, "o-", label="DD2D simulation")
    ax.plot(vgs, np.array(ref) * UA_PER_UM, "s--", mfc="none", label=r"$\mu q Q_{inv} V_{DS}/L$")
    ax.set_xlabel("V_GS (V)"); ax.set_ylabel("I_D (µA/µm)"); ax.grid(alpha=0.3); ax.legend()
    ax.set_title("Linear region, L = 400 nm, V_DS = 20 mV")
    plot(fig, "linear_region")


@pytest.mark.slow
def test_long_channel_subthreshold_swing(check, plot):
    d = DD2D(L=400e-7, Na=NA, tox=TOX, hc=2e-7); log_device(d, "long")
    vgs = np.arange(-0.1, 0.41, 0.05)
    i = []
    for vg in vgs:
        d.solve_dd(vg, 0.02); log_bias(d); i.append(d.drain_current())
    i = np.array(i)
    k = (vgs >= -0.05) & (vgs <= 0.1)
    ss = 1 / np.polyfit(vgs[k], np.log10(i[k]), 1)[0]
    theory = body_factor() * VT * np.log(10)
    check("long-channel SS", ss * 1e3, theory * 1e3, rel=0.05, unit="mV/dec")

    fig, ax = plt.subplots(figsize=(4.2, 3))
    ax.semilogy(vgs, i * UA_PER_UM, "o-", label="DD2D simulation")
    v = vgs[k]
    ax.semilogy(v, i[k][0] * UA_PER_UM * 10 ** ((v - v[0]) / theory), "--",
                label=f"m V_T ln10 = {theory * 1e3:.1f} mV/dec")
    ax.set_xlabel("V_GS (V)"); ax.set_ylabel("I_D (µA/µm)"); ax.grid(alpha=0.3, which="both"); ax.legend()
    ax.set_title(f"Subthreshold, L = 400 nm: SS = {ss * 1e3:.1f} mV/dec")
    plot(fig, "subthreshold_swing")


# ------------------------------------------------------------------ 4. device behaviour
@pytest.mark.slow
def test_saturation_and_velocity_limit(check, check_range, plot):
    vds = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0])
    curves = {}
    for label, vsat in [("constant mobility", None), ("velocity saturation", 1e7)]:
        d = DD2D(L=100e-7, Na=NA, tox=TOX, hc=2e-7, vsat=vsat); log_device(d, label)
        cur = []
        for v in vds:
            d.solve_dd(1.0, v); log_bias(d); cur.append(d.drain_current())
        curves[label] = np.array(cur)
    c, v = curves["constant mobility"], curves["velocity saturation"]
    assert np.all(np.diff(v) > 0), "output curve must increase monotonically"
    check_range("I_D(1.0 V) / I_D(0.8 V)  (saturation)", v[-1] / v[-2], low=1.0, high=1.05)
    check("low-field current: v_sat / constant mu", v[0] / c[0], 1.0, rel=0.02)
    # analytical n = 1 velocity-saturation model gives ~0.36 here; the softer n = 2 law gives more
    check_range("I_Dsat: v_sat / constant mu", v[-1] / c[-1], low=0.3, high=0.8)

    fig, ax = plt.subplots(figsize=(4.2, 3))
    for (label, cur), st in zip(curves.items(), ["o-", "s--"], strict=True):
        ax.plot(vds, cur * UA_PER_UM, st, label=label)
    ax.set_xlabel("V_DS (V)"); ax.set_ylabel("I_D (µA/µm)"); ax.grid(alpha=0.3); ax.legend()
    ax.set_title("Output characteristic, L = 100 nm, V_GS = 1 V")
    plot(fig, "output_characteristic")


# ------------------------------------------- deep off state: current below the numerical floor
def test_point_below_the_noise_floor_is_accepted_quickly():
    """TiN gate on a 970 nm device, V_DS = 1 V, V_GS = -0.1 V: the drain current (~1e-11 A/cm)
    is numerical noise and most of the body holds n << 1e-20 cm^-3, where phi_n jumps by volts
    every iteration, so the phi_n test can never pass (before: 300 Gummel iterations, then 4
    nested bias splits, still not converged). The potential settles within a few iterations;
    the point is accepted as below the floor, without splitting."""
    d = DD2D(L=970e-7, phi_m=4.65)
    d.solve_dd(-0.3, 1.0)
    d.solve_dd(-0.1, 1.0)
    assert d.converged and d.below_floor and not d.stalled
    assert d.history[-1] <= 2 * d.NOISE_START and d.splits == 0
    assert abs(d.drain_current()) < d.NOISE_FLOOR
    assert d.continuity_error() > d.CONT_ERR_WARN          # noise: extraction leaves it out


def test_noise_floor_does_not_touch_real_currents():
    """A point whose current is above the floor converges by the normal phi_n test, unchanged."""
    d = DD2D(L=100e-7)
    for vg in (0.0, 0.5, 1.0):
        d.solve_dd(vg, 0.05)
        assert d.converged and not d.below_floor
    assert d.drain_current() > 1e4 * d.NOISE_FLOOR and d.continuity_error() < 1e-6
