"""Small-signal and channel-profile outputs of DD2D: current continuity, gate charge and
capacitance, g_m/I_D, f_T, and the profile along the channel (field, velocity, barrier)."""
import logging

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pmmd import extract
from pmmd.constants import EPS0, KB_EV, Q
from pmmd.solvers import DD2D

LOG = logging.getLogger("pmmd.tests.small_signal")


def dev(L=100e-7, **kw):
    return DD2D(L=L, hc=2e-7, **kw)


def cox_gate(d):
    """Oxide capacitance of the whole gate electrode (channel plus both overlaps), F per cm of width."""
    return d.kd * EPS0 / d.tox * (d.L + 2 * d.ov)


def test_current_continuity_and_gate_charge(check_range, caplog):
    d = dev()
    for vd in (0.05, 0.5):
        d.solve_dd(1.0, vd)
        check_range(f"continuity error |I_S - I_D|/I_D at V_GS = 1, V_DS = {vd} V", d.continuity_error(), 0, 1e-6)
    deep = dev()
    with caplog.at_level(logging.WARNING, logger="pmmd.solvers.dd2d"):
        deep.solve_dd(-0.45, 0.05)
    check_range("continuity error at the numerical current floor (V_GS = -0.45 V)", deep.continuity_error(),
                deep.CONT_ERR_WARN, None)
    check_range("such a point is logged as a WARNING", sum("bias_point" in r.getMessage() for r in caplog.records
                                                            if r.levelno == logging.WARNING), 1, 1)
    check_range("gate charge Q_G > 0 in inversion", d.gate_charge(), 0, None, unit="C/cm")
    d0 = dev()
    d0.solve_dd(0.0, 0.0)
    check_range("|Q_G| in equilibrium at V_GS = 0 (flat band near 0 for n+ poly on 1e18)", abs(d0.gate_charge()),
                0, 0.3 * cox_gate(d0), unit="C/cm")


def test_gm_over_id_of_exponential_is_one_over_n_vt(check):
    vg = np.linspace(0, 0.3, 31)
    n, vt = 1.3, KB_EV * 300
    eff = extract.gm_over_id(vg, 1e-3 * np.exp(vg / (n * vt)))
    check("g_m/I_D of I_0 exp(V/(n V_T))", eff.mean(), 1 / (n * vt), rel=1e-9, unit="1/V")


def test_gate_capacitance_linear_region(check, check_range, plot):
    vg = np.round(np.arange(-0.25, 1.21, 0.05), 6)   # above the numerical current floor (continuity error < 1 %)
    d = dev()
    i, qg = [], []
    for v in vg:
        d.solve_dd(v, 0.05)
        i.append(d.drain_current() * 1e2); qg.append(d.gate_charge())
    i, qg = np.array(i), np.array(qg)
    cgg = extract.gate_capacitance(vg, qg) / cox_gate(d)
    LOG.info("C_gg / C_ox(L + 2 ov) at V_DS = 50 mV: %s", np.round(cgg, 3).tolist())
    check_range("C_gg/C_ox in depletion (V_GS = -0.25 V)", cgg[0], 0.2, 0.5)
    check_range("C_gg/C_ox in strong inversion (V_GS = 1.2 V)", cgg[-1], 0.95, 1.1)
    check_range("C_gg increases from depletion to inversion", float(np.min(np.diff(cgg[2:]))), -1e-3, None)
    ss = extract.subthreshold_swing(vg, i, i.min(), i.min() * 1e3)   # deepest three decades
    eff = extract.gm_over_id(vg, i)
    check("g_m/I_D max = ln(10)/SS (subthreshold)", eff.max(), np.log(10) / ss, rel=0.02, unit="1/V")
    check_range("g_m/I_D max below the thermionic limit 1/V_T", eff.max(), 0, 1 / (KB_EV * 300), unit="1/V")

    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), layout="constrained")
    ax[0].plot(vg, cgg, "o-"); ax[0].set_ylabel("C_gg / C_ox(L + 2 L_ov)")
    ax[1].semilogy(i, eff, "o-"); ax[1].set_xlabel("I_D (µA/µm)"); ax[1].set_ylabel("g_m / I_D (1/V)")
    ax[1].axhline(1 / (KB_EV * 300), color="0.5", ls="--", lw=0.8)
    ax[0].set_xlabel("V_GS (V)")
    for a in ax:
        a.grid(alpha=0.3)
    fig.suptitle("L = 100 nm, V_DS = 50 mV: gate capacitance and transconductance efficiency")
    plot(fig, "cgg_gm_over_id")


@pytest.mark.slow
def test_saturation_capacitance_long_channel(check_range, plot):
    """Long channel: in saturation the gate couples to 2/3 of the channel (C_gs = 2/3 C_ox W L)."""
    vg = np.round(np.arange(0.4, 1.81, 0.2), 6)
    out = {}
    for vd in (0.05, 1.0):
        d = dev(L=400e-7)
        q = []
        for v in vg:
            d.solve_dd(v, vd); q.append(d.gate_charge())
        out[vd] = extract.gate_capacitance(vg, np.array(q)) / cox_gate(d)
    d = dev(L=400e-7)
    ideal = (2 / 3 * d.L + 2 * d.ov) / (d.L + 2 * d.ov)
    LOG.info("C_gg/C_ox lin %s sat %s (ideal saturation %.3f)", np.round(out[0.05], 3).tolist(),
             np.round(out[1.0], 3).tolist(), ideal)
    check_range("C_gg/C_ox linear, V_GS = 1.8 V", out[0.05][-1], 0.95, 1.1)
    check_range(f"C_gg/C_ox saturation, V_GS = 1.0 V (ideal 2/3 L + overlaps = {ideal:.3f})",
                out[1.0][3], ideal - 0.05, ideal + 0.1)
    fig, ax = plt.subplots(figsize=(5, 3.2), layout="constrained")
    for vd, c in out.items():
        ax.plot(vg, c, "o-", label=f"V_DS = {vd:g} V")
    ax.axhline(ideal, color="0.5", ls="--", lw=0.8, label="2/3 L + overlaps")
    ax.set_xlabel("V_GS (V)"); ax.set_ylabel("C_gg / C_ox(L + 2 L_ov)"); ax.legend(); ax.grid(alpha=0.3)
    ax.set_title("L = 400 nm: gate capacitance, linear vs saturation")
    plot(fig, "cgg_saturation_long_channel")


def test_channel_profile(check, check_range, plot):
    d = dev(vsat=1e7)
    prof = {}
    for vd in (0.05, 0.25, 0.5, 0.75, 1.0):
        d.solve_dd(1.0, vd)
        prof[vd] = d.channel_profile()
    p0, p1 = prof[0.05], prof[1.0]
    xd = d.xd * 1e7
    check_range("peak lateral field grows with V_DS", p1["Ex_peak"] / prof[0.5]["Ex_peak"], 1.5, None)
    check_range("peak lateral field near the drain junction (x - x_d)", p1["x_peak_nm"] - xd, -10, 2, unit="nm")
    check("velocity at the drain end = v_sat", p1["v_max"], 1e7, rel=0.1, unit="cm/s")
    check_range("injection velocity rises with V_DS", p1["v_inj"] / p0["v_inj"], 2.0, None)
    check_range("injection velocity below v_sat", p1["v_inj"], 0, 1e7, unit="cm/s")
    check_range("barrier top at the source end in strong inversion (x_top - x_s)", p1["x_top_nm"] - d.xs * 1e7,
                0, 15, unit="nm")
    mid = int(np.argmin(np.abs(p0["x_nm"] - 0.5 * (d.xs + d.xd) * 1e7)))
    check_range("electron centroid below the interface (classical, strong inversion)", p0["yc_nm"][mid], 0.2, 3,
                unit="nm")
    # charge control: d(qN)/dV_GS at mid channel = C_ox (times C_inv / (C_ox + C_inv) < 1)
    d2 = dev(vsat=1e7)
    d2.solve_dd(0.8, 0.05)
    n08 = d2.channel_profile()["N"][mid]
    cox = d.kd * EPS0 / d.tox
    check_range("q dN/dV_GS / C_ox at mid channel", Q * (p0["N"][mid] - n08) / (cox * 0.2), 0.85, 1.0)

    fig, ax = plt.subplots(1, 3, figsize=(12, 3.2), layout="constrained")
    m = (p0["x_nm"] > d.xs * 1e7 - 10) & (p0["x_nm"] < xd + 10)
    for vd, p in prof.items():
        ax[0].plot(p["x_nm"][m], p["Ec_eV"][m], label=f"{vd:g} V")
        ax[1].semilogy(p["x_nm"][m], p["v"][m], label=f"{vd:g} V")
        ax[2].plot(p["x_nm"][m], np.abs(p["Ex"][m]) / 1e3, label=f"{vd:g} V")
    ax[1].axhline(1e7, color="0.5", ls="--", lw=0.8)
    for a, yl in zip(ax, ["E_c - E_F,s (eV)", "v = I_D/qN (cm/s)", "|E_x| (kV/cm)"], strict=True):
        a.set_xlabel("x (nm)"); a.set_ylabel(yl); a.grid(alpha=0.3)
    ax[0].legend(title="V_DS")
    fig.suptitle("L = 100 nm, V_GS = 1 V: profile along the channel")
    plot(fig, "channel_profile")
