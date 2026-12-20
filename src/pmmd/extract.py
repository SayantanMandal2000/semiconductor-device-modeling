"""MOSFET parameter extraction from simulated or measured I-V data.

All functions take plain arrays, so they work on DD2D output, CSV files or measurements.
Voltages in V; currents in any consistent unit (the CLI uses uA/um).
"""
from __future__ import annotations

import numpy as np


def _sorted(x, y):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    k = np.argsort(x)
    return x[k], y[k]


def vt_constant_current(vgs, id_, i_crit: float) -> float:
    """Threshold voltage by the constant-current method: V_GS where I_D = i_crit (log interpolation)."""
    vgs, id_ = _sorted(vgs, id_)
    lg = np.log10(np.maximum(id_, 1e-300))
    if not lg[0] <= np.log10(i_crit) <= lg[-1]:
        raise ValueError(f"I_crit = {i_crit:g} is outside the simulated current range "
                         f"[{id_.min():.3g}, {id_.max():.3g}]")
    return float(np.interp(np.log10(i_crit), np.maximum.accumulate(lg), vgs))


def _vt_or_nan(vgs, id_, i_crit: float) -> float:
    """Constant-current V_t, or nan when the curve never crosses I_crit (a device that does not
    turn off in the simulated V_GS range, or one that never turns on). The figures that need V_t
    (SS, DIBL) are then nan too; the currents, g_m and capacitances are still given."""
    try:
        return vt_constant_current(vgs, id_, i_crit)
    except ValueError:
        return float("nan")


def vt_max_gm(vgs, id_, vds: float = 0.0) -> float:
    """Threshold voltage by linear extrapolation at maximum transconductance.

    V_t = V_GS(gm,max) - I_D/gm,max - V_DS/2   (the V_DS/2 term applies in the linear region).
    """
    vgs, id_ = _sorted(vgs, id_)
    gm = np.gradient(id_, vgs)
    k = int(np.argmax(gm))
    return float(vgs[k] - id_[k] / gm[k] - vds / 2)


def subthreshold_swing(vgs, id_, i_low: float | None = None, i_high: float | None = None,
                       decades: float = 2.0) -> float:
    """Subthreshold swing (V/decade): least-squares slope of log10(I_D) versus V_GS.

    The fit window is [i_low, i_high]. Non-positive currents (numerical noise around zero
    in simulations) are always ignored. By default the window starts 10x above the lowest
    positive current, clear of the noise floor, and spans ``decades`` decades; with a coarse
    V_GS step it is widened to the lowest three usable points.
    """
    vgs, id_ = _sorted(vgs, id_)
    pos = id_ > 0
    if pos.sum() < 2:
        raise ValueError("fewer than two positive current values")
    lg = np.log10(np.where(pos, id_, 1.0))
    auto = i_high is None
    if i_low is None:
        i_low = 10 * float(np.min(id_[pos]))
    if auto:
        i_high = i_low * 10 ** decades
    m = pos & (id_ >= i_low) & (id_ <= i_high)
    if auto and m.sum() < 3:
        cand = np.where(pos & (id_ >= i_low / 10))[0]
        m = np.zeros_like(pos)
        m[cand[np.argsort(id_[cand])[:3]]] = True
    if m.sum() < 2:
        raise ValueError(f"fewer than two points between I = {i_low:.3g} and {i_high:.3g}; "
                         "extend the V_GS range downwards or use a finer step")
    return float(1.0 / np.polyfit(vgs[m], lg[m], 1)[0])


def _ss_near_threshold(vgs, id_, i_crit):
    """SS in [i_crit/1000, i_crit/10] (below V_t, above the noise floor); default window if too few points."""
    try:
        return subthreshold_swing(vgs, id_, i_crit / 1000, i_crit / 10)
    except ValueError:
        return subthreshold_swing(vgs, id_)


def dibl(vt_lin: float, vt_sat: float, vds_lin: float, vds_sat: float) -> float:
    """Drain-induced barrier lowering (V/V): -(V_t,sat - V_t,lin) / (V_DS,sat - V_DS,lin)."""
    return float((vt_lin - vt_sat) / (vds_sat - vds_lin))


def transconductance(vgs, id_):
    """g_m = dI_D/dV_GS at every point (same units as I_D per V)."""
    vgs, id_ = _sorted(vgs, id_)
    return np.gradient(id_, vgs)


def output_conductance(vds, id_):
    """g_ds = dI_D/dV_DS at every point."""
    vds, id_ = _sorted(vds, id_)
    return np.gradient(id_, vds)


def gm_over_id(vgs, id_):
    """Transconductance efficiency g_m/I_D = d ln(I_D)/dV_GS (1/V) at every point.

    In weak inversion it approaches ln(10)/SS, at most 1/V_T ~ 38.7 /V at 300 K (the
    thermionic limit); it falls in strong inversion. Basis of the g_m/I_D design method.
    """
    vgs, id_ = _sorted(vgs, id_)
    return np.gradient(np.log(np.maximum(id_, 1e-300)), vgs)


def gate_capacitance(v, qg):
    """C = dQ_G/dV at every point (units of Q_G per V), e.g. C_gg from Q_G(V_GS)."""
    v, qg = _sorted(v, qg)
    return np.gradient(qg, v)


def transit_frequency(gm, cgg):
    """Unity-current-gain (transit) frequency f_T = g_m / (2 pi C_gg); g_m in S and C_gg in F
    per the same width give Hz."""
    return np.asarray(gm, dtype=float) / (2 * np.pi * np.asarray(cgg, dtype=float))


def off_current(vgs, id_, v_off: float = 0.0, i_crit: float | None = None, n_fit: int = 3) -> tuple[float, float]:
    """(I_off, V_GS it was extrapolated from, or nan if interpolated) at V_GS = v_off.

    Inside the swept range it is interpolated on a log scale. Below it (the deep-off points
    under the numerical current floor were left out, so the curve starts above v_off) it is
    extrapolated along the subthreshold slope of the lowest ``n_fit`` points: log10 I is linear
    in V_GS there (I ~ 10^(V_GS / SS)). np.interp would instead repeat the current of the lowest
    point, i.e. report I(V_GS_min) as I_off. Only subthreshold points (I < i_crit, when given)
    are fitted; without two of them the result is nan."""
    vgs, id_ = _sorted(vgs, id_)
    if v_off >= vgs[0] - 1e-12:
        lg = np.log10(np.maximum(id_, 1e-300))
        return 10 ** float(np.interp(v_off, vgs, lg)), float("nan")
    sub = (id_ > 0) & ((id_ < i_crit) if i_crit is not None else True)
    k = np.flatnonzero(sub)[:n_fit]
    k = k[k < n_fit + 2]                                   # the lowest points of the curve, not later ones
    if len(k) < 2:
        return float("nan"), float(vgs[0])
    slope, icept = np.polyfit(vgs[k], np.log10(id_[k]), 1)         # decades per volt
    if not slope > 0:
        return float("nan"), float(vgs[0])
    return 10 ** float(icept + slope * v_off), float(vgs[0])


def on_off(vgs, id_, v_on: float, v_off: float = 0.0, i_crit: float | None = None) -> tuple[float, float, float]:
    """(I_on, I_off, I_on/I_off): I_on interpolated at V_GS = v_on, I_off at v_off (log scale;
    extrapolated along the subthreshold slope when v_off is below the curve, see off_current)."""
    vgs, id_ = _sorted(vgs, id_)
    lg = np.log10(np.maximum(id_, 1e-300))
    i_on = 10 ** float(np.interp(v_on, vgs, lg))
    i_off, _ = off_current(vgs, id_, v_off, i_crit)
    return i_on, i_off, i_on / i_off


def figures_of_merit(vgs, id_lin, id_sat, vds_lin: float, vds_sat: float, i_crit: float,
                     v_on: float, vds=None, id_out=None, qg_sat=None, qg_out=None) -> dict:
    """All standard figures of merit from a linear and a saturation transfer curve
    (and optionally an output curve at V_GS = v_on).

    Currents in uA/um. With the gate charge on the saturation curve ``qg_sat`` (fC/um) it adds
    C_gg at v_on (fF/um) and f_T (GHz); with the gate charge on the output curve ``qg_out`` it
    adds C_gd = -dQ_G/dV_DS in saturation (fF/um).
    """
    vt_l = _vt_or_nan(vgs, id_lin, i_crit)
    vt_s = _vt_or_nan(vgs, id_sat, i_crit)
    i_on, i_off, ratio = on_off(vgs, id_sat, v_on, i_crit=i_crit)
    _, ioff_from = off_current(vgs, id_sat, 0.0, i_crit)
    gm = transconductance(vgs, id_sat)
    nan = float("nan")
    out = dict(vt_lin=vt_l, vt_sat=vt_s, vt_maxgm=vt_max_gm(vgs, id_lin, vds_lin),
               ss_lin=_ss_near_threshold(vgs, id_lin, i_crit) if np.isfinite(vt_l) else nan,
               ss_sat=_ss_near_threshold(vgs, id_sat, i_crit) if np.isfinite(vt_s) else nan,
               dibl=dibl(vt_l, vt_s, vds_lin, vds_sat), i_on=i_on, i_off=i_off, on_off=ratio,
               gm_max=float(gm.max()), gm_id_max=float(gm_over_id(vgs, id_sat).max()))
    if np.isfinite(ioff_from):
        out["ioff_extrap_from"] = ioff_from          # I_off extrapolated along SS from this V_GS
    if qg_sat is not None:
        cgg = gate_capacitance(vgs, qg_sat)                    # fF/um
        ft = transit_frequency(gm * 1e-6, cgg * 1e-15) / 1e9   # (uS/um, fF/um) -> GHz
        x = _sorted(vgs, vgs)[0]
        out.update(cgg_on=float(np.interp(v_on, x, cgg)), ft_on=float(np.interp(v_on, x, ft)),
                   ft_max=float(ft.max()))
    if vds is not None and id_out is not None:
        gds = output_conductance(vds, id_out)[-1]
        gm_on = float(np.interp(v_on, *_sorted(vgs, gm)))
        out.update(gds_sat=float(gds), ro=float(1 / gds) if gds > 0 else float("inf"),
                   intrinsic_gain=float(gm_on / gds) if gds > 0 else float("inf"))
        if qg_out is not None:
            out.update(cgd_sat=float(-gate_capacitance(vds, qg_out)[-1]))
    return out
