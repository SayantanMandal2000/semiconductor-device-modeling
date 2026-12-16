"""Series resistance (L-array), the virtual-source compact model and the AC small-signal analysis."""
import logging

import numpy as np
import pytest

from pmmd import ac, cli, compact
from pmmd.constants import EPS0, KB_EV, Q
from pmmd.solvers import DD2D

LOG = logging.getLogger("pmmd.tests.compact_ac")
P = dict(vt0=0.30, n0=1.2, delta=0.03, vx0=6e6, mu=300.0, rs=20.0)
L100, CINV = 100e-7, 1.7e-6


# ------------------------------------------------------------------ MVS model and fit
def test_mvs_model_limits(check):
    p = {**P, "rs": 0.0}
    vg = np.linspace(-0.6, -0.4, 21)            # deep subthreshold: the moderate-inversion term has died out
    i = compact.mvs_current(vg, 0.05, p, L100, CINV)
    ss = 1 / np.polyfit(vg, np.log10(i), 1)[0]
    check("MVS subthreshold swing = n0 V_T ln10", ss, p["n0"] * KB_EV * 300 * np.log(10), rel=0.005, unit="V/dec")
    vgs, vds = 1.2, 2.0
    isat = compact.mvs_current(vgs, vds, p, L100, CINV)
    vt = p["vt0"] - p["delta"] * vds
    check("MVS saturation current = C_inv (V_GS - V_T) v_x0", isat, CINV * (vgs - vt) * p["vx0"] * 1e2, rel=0.05,
          unit="uA/um")
    with_rs = compact.mvs_current(vgs, vds, {**p, "rs": 100.0}, L100, CINV)
    assert with_rs < isat


def test_mvs_fit_recovers_known_parameters(check):
    vg = np.round(np.arange(-0.1, 1.21, 0.05), 6)
    vd = np.round(np.arange(0.05, 1.01, 0.05), 6)
    curves = [(vg, np.full_like(vg, x), compact.mvs_current(vg, x, P, L100, CINV)) for x in (0.05, 1.0)]
    curves += [(np.full_like(vd, g), vd, compact.mvs_current(g, vd, P, L100, CINV)) for g in (0.6, 0.8, 1.0)]
    fit = compact.fit_mvs(curves, L100, CINV)
    for k in ("vt0", "n0", "vx0", "mu"):
        check(f"MVS fit recovers {k}", fit["params"][k], P[k], rel=0.03)
    check("MVS fit recovers delta", fit["params"]["delta"], P["delta"], abs=0.003)
    check("MVS fit recovers rs", fit["params"]["rs"], P["rs"], rel=0.15, unit="ohm um")
    assert fit["rms_pct"] < 1


def test_l_array_on_exact_lines(check):
    L = np.array([60.0, 80, 100, 150, 200])
    vov = np.array([0.4, 0.6, 0.8])
    r = 50.0 + np.outer(L - 5.0, [6.0, 4.0, 3.0])
    fit = compact.l_array_rsd(L, vov, r)
    check("L-array R_SD on exact lines", fit["rsd"], 50.0, rel=1e-9, unit="ohm um")
    check("L-array dL on exact lines", fit["dl_nm"], 5.0, rel=1e-9, unit="nm")


@pytest.mark.slow
def test_series_resistance_l_array(check, check_range, plot):
    """R_SD from the solver: constant mobility close to the n+ sheet-resistance estimate; doping-
    dependent mobility several times larger (mu ~ 90 cm^2/Vs at 1e20 cm^-3)."""
    import matplotlib.pyplot as plt
    from pmmd.extract import vt_max_gm
    Ls = np.array([60, 80, 100, 150, 200])
    vg = np.round(np.arange(-0.1, 1.41, 0.05), 6)
    vov = np.array([0.4, 0.6, 0.8, 1.0])
    res, data = {}, {}
    for mob in ("constant", "doping"):
        R = []
        for L in Ls:
            d = DD2D(L=L * 1e-7, mobility=mob, hc=2e-7)
            i = np.array([(d.solve_dd(v, 0.05), d.drain_current() * 1e2)[1] for v in vg])
            R.append(0.05 / np.interp(vt_max_gm(vg, i, 0.05) + vov, vg, i) * 1e6)
        data[mob] = np.array(R)
        res[mob] = compact.l_array_rsd(Ls, vov, data[mob])
    d = DD2D(L=100e-7)
    estimate = 2 * d.xs / (Q * 1e20 * 300.0 * d.xj) * 1e4      # 2 L_sd / (q N_sd mu0 x_j), ohm um (defaults)
    LOG.info("R_SD constant %.2f (estimate %.2f), doping %.2f ohm um", res["constant"]["rsd"], estimate,
             res["doping"]["rsd"])
    check_range(f"R_SD, constant mobility / n+ estimate {estimate:.2f} ohm um", res["constant"]["rsd"] / estimate,
                0.5, 1.5)
    check_range("R_SD doping-dependent / constant mobility", res["doping"]["rsd"] / res["constant"]["rsd"], 3, 12)
    for mob in res:
        check_range(f"R_tot linear in L ({mob}): min r^2", res[mob]["r2_min"], 0.9999, None)
        check_range(f"lines cross at one point ({mob}): spread", res[mob]["spread"], 0, 2, unit="ohm um")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), layout="constrained")
    for a_, mob in zip(ax, res, strict=True):
        for k, v in enumerate(vov):
            a_.plot(Ls, data[mob][:, k], "o", label=f"V_ov = {v:g} V")
            Lp = np.linspace(-5, 210, 20)
            a_.plot(Lp, res[mob]["intercepts"][k] + res[mob]["slopes"][k] * Lp, "-", lw=0.7)
        a_.set_title(f"{mob} mobility: R_SD = {res[mob]['rsd']:.3g} ohm um")
        a_.set_xlabel("L (nm)"); a_.set_ylabel("R_tot (ohm um)"); a_.grid(alpha=0.3)
    ax[0].legend(fontsize=7)
    plot(fig, "l_array_rsd")


@pytest.mark.slow
def test_virtual_source_fit_of_the_solver(check_range):
    """The MVS fit of L = 100 nm curves: physical parameters close to the device's own SS, DIBL
    and v_sat, and the fit error; the simple MVS model cannot follow the super-linear growth of
    the saturation current with overdrive in this drift-diffusion device (a few % rms)."""
    from pmmd.extract import dibl, subthreshold_swing, vt_constant_current
    vg = np.round(np.arange(-0.1, 1.21, 0.05), 6)
    vd = np.round(np.arange(0.05, 1.01, 0.05), 6)
    curves, q = [], []
    for x in (0.05, 1.0):
        d = DD2D(L=L100, vsat=1e7, hc=2e-7)
        i = []
        for v in vg:
            d.solve_dd(v, x); i.append(d.drain_current() * 1e2)
            if x == 0.05 and v >= 0.8:
                q.append((v, Q * d.effective_mobility()["n_inv"]))
        curves.append((vg, np.full_like(vg, x), np.array(i)))
    for g in (0.6, 0.8, 1.0):
        d = DD2D(L=L100, vsat=1e7, hc=2e-7)
        curves.append((np.full_like(vd, g), vd, np.array([(d.solve_dd(g, v), d.drain_current() * 1e2)[1] for v in vd])))
    q = np.array(q)
    cinv = compact.cinv_from_charge(q[:, 0], q[:, 1])
    # classically C_inv < C_ox: the inversion charge sits a little below the interface
    check_range("C_inv / C_ox (classical, no quantum correction)", cinv / (3.9 * EPS0 / 2e-7), 0.90, 1.0)
    fit = compact.fit_mvs(curves, L100, cinv, fix_rs=3.3)
    p = fit["params"]
    lin, sat = curves[0][2], curves[1][2]
    n_ss = subthreshold_swing(vg, lin, 1e-4, 1e-2) / (np.log(10) * KB_EV * 300)
    dibl_vv = dibl(vt_constant_current(vg, lin, 0.1), vt_constant_current(vg, sat, 0.1), 0.05, 1.0)
    LOG.info("MVS %s beta %.2f; rms %.1f %% (sub %.1f, lin %.1f, sat %.1f)", compact.fmt(p), fit["beta"],
             fit["rms_pct"], fit["rms_sub_pct"], fit["rms_lin_pct"], fit["rms_sat_pct"])
    check_range("MVS n0 / SS-derived n", p["n0"] / n_ss, 0.85, 1.05)
    check_range("MVS delta / DIBL", p["delta"] / dibl_vv, 0.3, 1.2)
    check_range("MVS v_x0 / v_sat", p["vx0"] / 1e7, 0.3, 1.0)
    check_range("MVS fit rms error", fit["rms_pct"], 0, 10, unit="%")


# ------------------------------------------------------------------ AC small-signal
def test_y_parameters_and_transit_frequency(check):
    ss = dict(gm=0.1, gds=0.005, cgg=1.7e-11, cgd=2e-12, cdg=7e-12, cdd=1e-12)
    ft = ac.transit_frequency(ss)
    y = ac.y_parameters(ss, [ft])
    check("|h21(f_T)| = 1", abs(y["h21"][0]), 1.0, rel=1e-9)
    expected = 0.1 / (2 * np.pi * np.sqrt(1.7e-11 ** 2 - 7e-12 ** 2))
    check("f_T = g_m / 2 pi sqrt(C_gg^2 - C_dg^2)", ft, expected, rel=1e-12, unit="Hz")
    lo = ac.y_parameters(ss, [1e6])
    check("Y21 -> g_m at low frequency", lo["y21"][0].real, 0.1, rel=1e-12, unit="S/cm")


def test_small_signal_matches_dc_extraction(check):
    d = DD2D(L=L100, vsat=1e7, hc=2e-7)
    for v in (0.05, 0.3, 0.55, 0.8, 1.0):
        d.solve_dd(1.0, v)
    u = ac.in_units(d.small_signal())
    check("C_gg from small_signal = extract C_gg at V_on", u["cgg"], 1.59, rel=0.02, unit="fF/um")
    check("g_m from small_signal", u["gm"], 1249, rel=0.02, unit="uS/um")
    check("charge neutrality: C_gg = C_gs + C_gd + C_gb", u["cgs"] + u["cgd"] + u["cgb"], u["cgg"], rel=1e-9)
    assert d.VDS == 1.0 and d.VG == 1.0                                        # left at the bias point


@pytest.mark.slow
def test_capacitances_long_channel_meyer_ward_dutton(check_range):
    """L = 400 nm: linear C_gs = C_gd = C_dg = C_ox L/2; saturation C_gs = 2/3, C_dg = 4/15 (Ward-Dutton),
    C_gd and C_dd ~ 0 (plus overlap and fringe)."""
    L = 400e-7
    res = {}
    for vd in (0.02, 1.5):
        d = DD2D(L=L, vsat=None, hc=2e-7)
        for v in np.arange(0.02, vd + 1e-9, 0.25):
            d.solve_dd(1.2, float(v))
        d.solve_dd(1.2, vd)
        ss = d.small_signal()
        res[vd] = {k: ss[k] / (3.9 * EPS0 / d.tox * L) for k in ("cgs", "cgd", "cdg", "cdd")}
    LOG.info("normalised capacitances: linear %s, saturation %s", res[0.02], res[1.5])
    for k in ("cgs", "cgd", "cdg"):
        check_range(f"linear: {k} / C_ox L (theory 1/2)", res[0.02][k], 0.45, 0.56)
    # ~9 % below 2/3: finite inversion capacitance and the pinched-off end of the channel
    check_range("saturation: C_gs / C_ox L (theory 2/3)", res[1.5]["cgs"], 0.57, 0.70)
    check_range("saturation: C_dg / C_ox L (Ward-Dutton 4/15)", res[1.5]["cdg"], 0.24, 0.29)
    check_range("saturation: C_gd / C_ox L (overlap and fringe only)", res[1.5]["cgd"], 0, 0.06)
    check_range("saturation: C_dd / C_ox L", res[1.5]["cdd"], -0.01, 0.05)


# ------------------------------------------------------------------ CLI
def test_cli_rsd_vsfit_ac(tmp_path, capsys):
    logs = ["--log-dir", str(tmp_path / "logs"), "--no-plot"]
    assert cli.main(["rsd", "--lengths", "80,100,150nm", "--vov", "0.6,0.8", "--vg-step", "0.1",
                     "--out", str(tmp_path / "r"), *logs]) == 0
    rows = dict(ln.split(",")[:2] for ln in (tmp_path / "r" / "rsd_fit.csv").read_text().splitlines()[1:])
    assert 0 < float(rows["R_SD"]) < 30 and float(rows["linearity_r2_min"]) > 0.999
    assert "pmmd-sim vsfit --rs" in capsys.readouterr().out
    assert cli.main(["ac", "--vgs", "0.6,1.0", "--ppd", "3", "--out", str(tmp_path / "a"), *logs]) == 0
    cv = np.genfromtxt(tmp_path / "a" / "cv.csv", delimiter=",", names=True)
    assert len(cv) == 2 and cv["Cgg_fF_per_um"][1] > cv["Cgg_fF_per_um"][0] and 100 < cv["fT_GHz"][1] < 200
    y = (tmp_path / "a" / "y_params.csv").read_text().splitlines()
    assert y[0].startswith("VGS_V,f_Hz,ReY11_uS_per_um") and len(y) == 1 + 2 * 16
    assert cli.main(["vsfit", "--rs", "3.3", "--vg-step", "0.1", "--vgs-out", "1.0", "--out", str(tmp_path / "v"),
                     *logs]) == 0
    params = (tmp_path / "v" / "mvs_params.csv").read_text().splitlines()
    assert [p.split(",")[0] for p in params[1:]] == ["vt0", "n0", "delta", "vx0", "mu", "rs", "beta", "cinv"]
    assert "fit error (rms)" in capsys.readouterr().out
