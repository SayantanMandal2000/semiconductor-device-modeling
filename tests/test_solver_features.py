"""DD2D solver features: temperature, gate work function, bias extrapolation, adaptive stepping."""
import logging

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pmmd import extract
from pmmd.constants import CHI_SI
from pmmd.materials import ni_si
from pmmd.solvers import DD2D

LOG = logging.getLogger("pmmd.tests.solver")
VG = np.round(np.arange(-0.4, 0.81, 0.05), 6)


def long_device(**kw):
    return DD2D(L=400e-7, Na=1e18, tox=2e-7, hc=2e-7, **kw)


def vt_ss(d):
    i = d.sweep_vgs(VG, 0.05) * 1e2
    return extract.vt_constant_current(VG, i, 0.01), extract.subthreshold_swing(VG, i, 1e-6, 1e-3), i


def test_defaults_are_300K_and_n_poly(check):
    d = DD2D(L=100e-7, hc=2e-7)
    check("default T", d.T, 300.0, rel=1e-12, unit="K")
    check("default n_i", d.ni, 1e10, rel=1e-12, unit="cm^-3")
    check("default phi_m = chi_Si (n+ poly)", d.phi_m, CHI_SI, rel=1e-12, unit="eV")
    check("n_i(400 K) from pmmd.materials", DD2D(L=100e-7, hc=2e-7, T=400).ni, float(ni_si(400)), rel=1e-12,
          unit="cm^-3")


@pytest.mark.slow
def test_work_function_shifts_vt_one_for_one(check):
    vt0, ss0, _ = vt_ss(long_device())
    vt1, ss1, _ = vt_ss(long_device(phi_m=CHI_SI + 0.2))
    check("V_t shift for phi_m + 0.2 eV", vt1 - vt0, 0.200, abs=0.003, unit="V")
    check("SS unchanged by phi_m", ss1 / ss0, 1.0, rel=0.01)


@pytest.mark.slow
def test_temperature_dependence(check, check_range, plot):
    res = {}
    for T in (250.0, 300.0, 350.0, 400.0):
        vt, ss, i = vt_ss(long_device(T=T))
        res[T] = (vt, ss, i)
        LOG.info("T = %.0f K: V_t = %.4f V, SS = %.2f mV/dec", T, vt, ss * 1e3)
    ss = {T: r[1] for T, r in res.items()}
    vt = {T: r[0] for T, r in res.items()}
    # SS = m kT/q ln10 is proportional to T (m rises slightly with T)
    check_range("SS(400 K) / SS(300 K)  (ideal 4/3, plus m(T))", ss[400] / ss[300], 1.30, 1.45)
    check_range("SS(250 K) / SS(300 K)  (ideal 5/6)", ss[250] / ss[300], 0.78, 0.86)
    dvdt = np.polyfit(list(vt), list(vt.values()), 1)[0]
    check_range("dV_t/dT", dvdt * 1e3, -2.0, -0.5, unit="mV/K")
    assert vt[250] > vt[300] > vt[350] > vt[400]

    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    for T, (_, s, i) in res.items():
        ax.semilogy(VG, i, label=f"{T:.0f} K: SS = {s * 1e3:.0f} mV/dec")
    ax.set_xlabel("V_GS (V)"); ax.set_ylabel("I_D (µA/µm)"); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7)
    ax.set_title("Temperature, L = 400 nm, V_DS = 50 mV")
    plot(fig, "temperature_transfer")


def test_temperature_300_is_identical_to_default(check):
    a, b = DD2D(L=100e-7, hc=2e-7), DD2D(L=100e-7, hc=2e-7, T=300.0)
    for d in (a, b):
        d.solve_dd(0.5, 0.05)
    check("T = 300 K vs default", b.drain_current() / a.drain_current(), 1.0, rel=1e-12)


@pytest.mark.slow
def test_extrapolation_same_result_fewer_iterations(check, check_range):
    vds = np.round(np.arange(0.05, 1.0001, 0.05), 6)
    runs = {}
    for ex in (False, True):
        d = DD2D(L=100e-7, Na=1e18, tox=2e-7, hc=2e-7, vsat=1e7, extrapolate=ex)
        runs[ex] = (d.sweep_vds(vds, 1.0), sum(d.history))
        LOG.info("extrapolate=%s: %d Gummel iterations", ex, runs[ex][1])
    check("I_D(V_DS = 1 V): extrapolated / plain", runs[True][0][-1] / runs[False][0][-1], 1.0, rel=1e-4)
    check_range("Gummel iterations: extrapolated / plain", runs[True][1] / runs[False][1], 0.5, 0.95)


@pytest.mark.slow
def test_adaptive_bias_stepping_rescues_a_hard_step(check):
    plain = DD2D(L=100e-7, Na=1e18, tox=2e-7, hc=2e-7, vsat=1e7)
    plain.solve_dd(1.0, 0.05)
    plain.solve_dd(1.0, 1.0, maxit=80, max_split=0)
    assert not plain.converged, "test premise: an 80-iteration limit is too small for this jump"
    split = DD2D(L=100e-7, Na=1e18, tox=2e-7, hc=2e-7, vsat=1e7)
    split.solve_dd(1.0, 0.05)
    split.solve_dd(1.0, 1.0, maxit=80)
    assert split.converged and split.splits >= 1
    check("I_D after adaptive stepping (golden I_on)", split.drain_current() * 1e2, 738.5, rel=0.003, unit="uA/um")
