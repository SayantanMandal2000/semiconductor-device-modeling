"""Scaling theory and short-channel models.

Book: Ch. 18-22; Appendix D (natural lengths, Frank-Taur mode matching).
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import brentq

from .constants import EPS_OX, EPS_SI, Q, phi_t


def generalised_scaling(kappa: float, alpha: float = 1.0, transport: str = "square") -> dict:
    """Scaling factors under generalised scaling (dimensions 1/kappa, fields x alpha).

    transport 'square' (mobility-limited, I ~ alpha^2/kappa) or 'vsat'
    (velocity-saturated, I ~ alpha/kappa). Factors are found by adding exponents.
    """
    I = alpha**2 / kappa if transport == "square" else alpha / kappa
    V = alpha / kappa
    C = 1 / kappa
    tau = C * V / I
    return dict(length=1 / kappa, voltage=V, doping=alpha * kappa, capacitance=C, current=I,
                power=I * V, delay=tau, pdp=I * V * tau, power_density=I * V * kappa**2,
                field=alpha)


def yau_rolloff(L, Na: float, cox: float, rj: float, Wdm: float, Wj: float | None = None):
    """Threshold shift from Yau charge sharing (V, negative).

    dV_t = -(q Na W_dm / C_ox) (L - L')/(2L), with
    (L - L')/2 = sqrt((r_j + W_j)^2 - W_dm^2) - r_j   (W_j = W_dm gives Yau's
    r_j (sqrt(1 + 2 W_dm / r_j) - 1)). Warns when L' < 0 (trapezoid undefined).
    """
    Wj = Wdm if Wj is None else Wj
    L = np.asarray(L, dtype=float)
    half = np.maximum(np.sqrt(np.maximum((rj + Wj) ** 2 - Wdm**2, 0)) - rj, 0.0)
    if np.any(2 * half > L):
        warnings.warn("Yau trapezoid undefined (L' < 0): use a 2D solver", stacklevel=2)
    return -Q * Na * Wdm / cox * np.minimum(half / L, 1.0)


def yau_effective_length(L, rj: float, Wdm: float):
    """Bottom width of the gate-controlled trapezoid: L' = L - 2 r_j (sqrt(1 + 2 W_dm/r_j) - 1)."""
    return np.asarray(L, dtype=float) - 2 * rj * (np.sqrt(1 + 2 * Wdm / rj) - 1)


def natural_length(kind: str, t: float, tox: float, eps_si: float = EPS_SI, eps_ox: float = EPS_OX) -> float:
    """Short-channel scale length (cm).

    kind:
      'bulk'        sqrt(eps_si/eps_ox * t * tox)   (t = W_dm; ~ sqrt(3 tox W_dm))
      'single'      sqrt(eps_si t tox / eps_ox)     (thin-body single gate, parabolic)
      'double'      sqrt(eps_si t tox / (2 eps_ox)) (double gate, parabolic = L_n)
      'gaa'         cylinder of diameter t (Auth-Plummer parabolic form)
      'frank_taur'  exact lowest mode of the double gate:
                    eps_si tan(k t/2) tan(k tox) = eps_ox,  lambda = 1/k
    """
    if kind in ("bulk", "single"):
        return np.sqrt(eps_si * t * tox / eps_ox)
    if kind == "double":
        return np.sqrt(eps_si * t * tox / (2 * eps_ox))
    if kind == "gaa":
        return np.sqrt((2 * eps_si * t**2 * np.log(1 + 2 * tox / t) + eps_ox * t**2) / (16 * eps_ox))
    if kind == "frank_taur":
        f = lambda k: eps_si * np.tan(k * t / 2) * np.tan(k * tox) - eps_ox
        kmax = min(np.pi / t, np.pi / (2 * tox)) * (1 - 1e-12)
        return 1.0 / brentq(f, 1e-6 / t, kmax)
    raise ValueError(f"unknown kind {kind!r}")


def sinh_profile(x, L: float, lam: float, a: float, b: float):
    """Solution of u'' = u/lambda^2 with u(0) = a, u(L) = b (Appendix B.5)."""
    x = np.asarray(x, dtype=float)
    return (b * np.sinh(x / lam) + a * np.sinh((L - x) / lam)) / np.sinh(L / lam)


def barrier_lowering(L, lam: float, a: float, b: float):
    """Minimum of the sinh profile, ~ 2 sqrt(a b) exp(-L/(2 lambda)) for L >> lambda."""
    L = np.atleast_1d(np.asarray(L, dtype=float))
    out = []
    for Li in L:
        x = np.linspace(0, Li, 4001)
        out.append(sinh_profile(x, Li, lam, a, b).min())
    return np.array(out) if len(out) > 1 else out[0]


def barrier_ss_dibl(L: float, lam: float, vbi: float, vov_ref: float = 0.0, T: float = 300.0):
    """Barrier-based estimates of SS (V/dec) and DIBL (V/V) for a device of scale length lambda.

    The long-channel surface potential is V_GS - V_fb; the contacts sit at V_bi and V_bi + V_DS.
    """
    def pmin(vg, vd):
        x = np.linspace(0, L, 4001)
        a = vbi - vg
        return (vg + sinh_profile(x, L, lam, a, a + vd)).min()
    d = 1e-3
    g = (pmin(vov_ref + d, 0.05) - pmin(vov_ref - d, 0.05)) / (2 * d)
    dd = (pmin(vov_ref, 1.0) - pmin(vov_ref, 0.05)) / 0.95
    return phi_t(T) * np.log(10) / g, dd / g
