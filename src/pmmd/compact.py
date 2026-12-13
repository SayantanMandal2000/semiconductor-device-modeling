"""Compact-model extraction from simulated curves: L-array series resistance and the MIT
virtual-source (MVS) model.

MVS model (Khakifirooz, Nayfeh and Antoniadis, IEEE TED 56, 1674, 2009), per unit width:

    I_D/W  = Q_ix0 v_x0 F_sat
    Q_ix0  = C_inv n phi_t ln(1 + exp[(V_GS' - (V_T - alpha phi_t F_f)) / (n phi_t)])
    V_T    = V_T0 - delta V_DS'                                    (DIBL)
    F_f    = 1 / (1 + exp[(V_GS' - (V_T - alpha phi_t / 2)) / (alpha phi_t)])
    F_sat  = (V_DS'/V_DSAT) / [1 + (V_DS'/V_DSAT)^beta]^(1/beta)
    V_DSAT = (v_x0 L / mu)(1 - F_f) + phi_t F_f
    V_GS'  = V_GS - I_D R_s,  V_DS' = V_DS - 2 I_D R_s              (series resistance)

v_x0 is the carrier velocity at the virtual source (the top of the source barrier), the
quantity the drift-diffusion channel profile reports as the injection velocity.

L-array series resistance (Terada-Muta, de la Moneda): at a small V_DS the total resistance
R_tot = V_DS / I_D = R_SD + r_ch (L - dL) is linear in L at a fixed gate overdrive. Lines for
several overdrives cross at (dL, R_SD).
"""
from __future__ import annotations

import math

import numpy as np

from .constants import KB_EV

UA_PER_UM = 1e2               # A/cm -> uA/um

MVS_PARAMS = ("vt0", "n0", "delta", "vx0", "mu", "rs")
MVS_UNITS = dict(vt0="V", n0="", delta="V/V", vx0="cm/s", mu="cm^2/V s", rs="ohm um")


# ------------------------------------------------------------------ MVS model
def mvs_current(vgs, vds, p: dict, L: float, cinv: float, T: float = 300.0, alpha: float = 3.5,
                beta: float = 1.8) -> np.ndarray:
    """MVS drain current (uA/um) at arrays vgs, vds; p has vt0, n0, delta, vx0 (cm/s), mu
    (cm^2/V s), rs (ohm um, per side); L in cm, cinv in F/cm^2."""
    vgs, vds = np.broadcast_arrays(np.asarray(vgs, dtype=float), np.asarray(vds, dtype=float))
    phit = KB_EV * T
    rs = p["rs"] * 1e-4                                # ohm um -> ohm cm (resistance x width)

    def intrinsic(vg, vd):
        vt = p["vt0"] - p["delta"] * vd
        ff = 1.0 / (1.0 + np.exp(np.clip((vg - (vt - alpha * phit / 2)) / (alpha * phit), -200, 200)))
        x = np.clip((vg - (vt - alpha * phit * ff)) / (p["n0"] * phit), -200, 200)
        q = cinv * p["n0"] * phit * np.logaddexp(0.0, x)
        vdsat = (p["vx0"] * L / p["mu"]) * (1 - ff) + phit * ff
        r = np.maximum(vd, 0.0) / vdsat
        fsat = r / (1.0 + r ** beta) ** (1.0 / beta)
        return q * p["vx0"] * fsat                     # A/cm

    i = intrinsic(vgs, vds)
    if rs > 0:                                         # fixed point with damping on the IR drops
        for _ in range(200):
            new = intrinsic(vgs - i * rs, vds - 2 * i * rs)
            if np.max(np.abs(new - i) / np.maximum(np.abs(i), 1e-20)) < 1e-10:
                i = new
                break
            i = 0.5 * (i + new)
    return i * UA_PER_UM


def fit_mvs(curves: list[tuple[np.ndarray, np.ndarray, np.ndarray]], L: float, cinv: float, T: float = 300.0,
            guess: dict | None = None, fix_rs: float | None = None, i_floor: float = 1e-6,
            alpha: float = 3.5) -> dict:
    """Fit the MVS model to simulated curves [(vgs, vds, id_uA_um), ...] by least squares on
    log(I_D), which weights subthreshold and strong inversion alike. Fitted: vt0, n0, delta,
    vx0, mu, beta and rs (unless ``fix_rs``, e.g. half the L-array R_SD). Points below i_floor
    (uA/um) are ignored.

    Returns dict(params, beta, rms_pct, rms_sub_pct, rms_lin_pct, rms_sat_pct, max_on_pct,
    n_points, success, vgs, vds, id, model): errors are relative, by region (subthreshold:
    I_D < 1 uA/um; linear: V_DS <= 0.1 V; the rest saturation / output curves).
    """
    from scipy.optimize import least_squares
    vg = np.concatenate([c[0] for c in curves])
    vd = np.concatenate([c[1] for c in curves])
    ii = np.concatenate([c[2] for c in curves])
    m = (ii > i_floor) & (vd > 0)
    vg, vd, ii = vg[m], vd[m], ii[m]
    g = dict(vt0=0.25, n0=1.2, delta=0.03, vx0=5e6, mu=250.0, rs=10.0, beta=1.8)
    g.update(guess or {})
    names = [k for k in (*MVS_PARAMS, "beta") if not (k == "rs" and fix_rs is not None)]
    scale = dict(vt0=1.0, n0=1.0, delta=0.1, vx0=1e7, mu=100.0, rs=100.0, beta=1.0)
    lo = dict(vt0=-0.5, n0=1.0, delta=0.0, vx0=1e5, mu=10.0, rs=0.0, beta=1.2)
    hi = dict(vt0=1.0, n0=3.0, delta=0.5, vx0=1e8, mu=2000.0, rs=2000.0, beta=4.0)

    def unpack(x):
        p = {k: float(x[j] * scale[k]) for j, k in enumerate(names)}
        if fix_rs is not None:
            p["rs"] = float(fix_rs)
        return p

    def model_of(p):
        return mvs_current(vg, vd, p, L, cinv, T, alpha=alpha, beta=p["beta"])

    def resid(x):
        return np.log(np.maximum(model_of(unpack(x)), 1e-30)) - np.log(ii)

    x0 = np.array([g[k] / scale[k] for k in names])
    sol = least_squares(resid, x0, bounds=([lo[k] / scale[k] for k in names], [hi[k] / scale[k] for k in names]),
                        x_scale="jac", max_nfev=4000)
    p = unpack(sol.x)
    mdl = model_of(p)
    err = mdl / ii - 1
    sub, lin = ii < 1.0, (ii >= 1.0) & (vd <= 0.1)
    sat = (ii >= 1.0) & ~lin
    rms = lambda sel: float(100 * np.sqrt(np.mean(err[sel] ** 2))) if sel.any() else float("nan")
    beta = p.pop("beta")
    max_on = float(100 * np.max(np.abs(err[~sub]))) if (~sub).any() else float("nan")
    return dict(params=p, beta=beta, rms_pct=rms(np.ones_like(sub)), rms_sub_pct=rms(sub), rms_lin_pct=rms(lin),
                rms_sat_pct=rms(sat), max_on_pct=max_on,
                n_points=int(len(ii)), success=bool(sol.success), vgs=vg, vds=vd, id=ii, model=mdl)


# ------------------------------------------------------------------ L-array R_SD
def l_array_rsd(L_nm, vov, rtot) -> dict:
    """R_SD and dL from the L-array method.

    L_nm   gate lengths (nm), shape (nL,)
    vov    gate overdrives (V), shape (nV,)
    rtot   total resistance V_DS/I_D (ohm um), shape (nL, nV)

    Fits R_tot = a_k + b_k L for each overdrive and finds the common crossing point (least
    squares): returns dict(rsd, dl_nm, slopes, intercepts, r2_min, spread) with R in ohm um.
    """
    L = np.asarray(L_nm, dtype=float)
    R = np.asarray(rtot, dtype=float)
    a, b, r2 = [], [], []
    for k in range(R.shape[1]):
        bk, ak = np.polyfit(L, R[:, k], 1)
        fit = ak + bk * L
        ss = np.sum((R[:, k] - R[:, k].mean()) ** 2)
        r2.append(1 - np.sum((R[:, k] - fit) ** 2) / ss if ss > 0 else 1.0)
        a.append(ak); b.append(bk)
    a, b = np.array(a), np.array(b)
    # common point (Lc, Rc): minimise sum (a_k + b_k Lc - Rc)^2
    A = np.column_stack([b, -np.ones_like(b)])
    (lc, rc), *_ = np.linalg.lstsq(A, -a, rcond=None)
    spread = float(np.std(a + b * lc))
    return dict(rsd=float(rc), dl_nm=float(lc), slopes=b, intercepts=a, r2_min=float(min(r2)), spread=spread,
                vov=np.asarray(vov, dtype=float))


def cinv_from_charge(vgs, qinv) -> float:
    """Inversion capacitance (F/cm^2) as the slope dQ_inv/dV_GS in strong inversion."""
    vgs, qinv = np.asarray(vgs, dtype=float), np.asarray(qinv, dtype=float)
    return float(np.polyfit(vgs, qinv, 1)[0])


def fmt(p: dict) -> dict:
    """Parameters rounded for display."""
    return {k: (float(f"{v:.4g}") if isinstance(v, float) and math.isfinite(v) else v) for k, v in p.items()}
