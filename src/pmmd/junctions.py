"""p-n and metal-semiconductor junctions.

Book: Ch. 7-9; Appendices E (WKB) and F (depletion approximation).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad

from .constants import EPS_SI, HBAR, M0, NI_SI_300, Q, phi_t


def built_in_potential(Na: float, Nd: float, ni: float = NI_SI_300, T: float = 300.0) -> float:
    """Built-in potential of an abrupt p-n junction: phi_t ln(Na Nd / ni^2), in V."""
    return phi_t(T) * np.log(Na * Nd / ni**2)


def depletion_width(Na: float, Nd: float, V: float = 0.0, ni: float = NI_SI_300, T: float = 300.0,
                    eps: float = EPS_SI):
    """Abrupt-junction depletion width (cm) at applied bias V (forward positive).

    W = sqrt(2 eps (V_bi - V)/q * (1/Na + 1/Nd)).
    """
    vbi = built_in_potential(Na, Nd, ni, T)
    return np.sqrt(2 * eps * (vbi - np.asarray(V, dtype=float)) / Q * (1 / Na + 1 / Nd))


def graded_junction(a: float, VR: float = 0.0, ni: float = NI_SI_300, T: float = 300.0,
                    eps: float = EPS_SI, tol: float = 1e-14):
    """Linearly graded junction (N_d - N_a = a x, a in cm^-4).

    Solves W = (12 eps (phi_bi + V_R) / (q a))^{1/3} together with
    phi_bi = 2 phi_t ln(a W / (2 n_i)) by fixed-point iteration.
    Returns (phi_bi [V], W [cm], F_max [V/cm]) with F_max = q a W^2 / (8 eps).
    """
    W = 1e-5
    for _ in range(200):
        pbi = 2 * phi_t(T) * np.log(a * W / (2 * ni))
        W_new = (12 * eps * (pbi + VR) / (Q * a)) ** (1 / 3)
        if abs(W_new - W) < tol:
            W = W_new
            break
        W = W_new
    return pbi, W, Q * a * W**2 / (8 * eps)


def diode_saturation_current(A: float, Dp: float, Lp: float, Nd: float, ni: float,
                             Wn: float | None = None) -> float:
    """Hole saturation current (A) injected into an n-region: q A D_p n_i^2/(N_d L_p) [coth(W_n/L_p)].

    Long base (W_n None or >> L_p): coth -> 1. Short base: L_p coth(W/L_p) -> W.
    """
    f = 1.0 if Wn is None else 1.0 / np.tanh(Wn / Lp)
    return Q * A * Dp * ni**2 / (Nd * Lp) * f


def diode_current(V, Is: float, T: float = 300.0, n: float = 1.0):
    """Ideal diode law I = I_s (exp(V/(n phi_t)) - 1)."""
    return Is * (np.exp(np.asarray(V, dtype=float) / (n * phi_t(T))) - 1)


def e00(Nd: float, m_eff: float = 0.26, eps: float = EPS_SI) -> float:
    """Characteristic tunnelling energy E_00 = (q hbar / 2) sqrt(N_d / (m* eps)) in eV.

    E_00 << kT: thermionic emission; ~kT: thermionic-field; >> kT: field emission.
    """
    Nd_m3, eps_si = Nd * 1e6, eps * 1e2
    return (Q * HBAR / 2) * np.sqrt(Nd_m3 / (m_eff * M0 * eps_si)) / Q


def wkb_transmission(U, E: float, x0: float, x1: float, m_eff: float = 0.26) -> float:
    """WKB tunnelling probability T = exp(-2 int kappa dx) through barrier U(x) (eV, x in m)."""
    def kappa(x):
        d = U(x) - E
        return np.sqrt(2 * m_eff * M0 * d * Q) / HBAR if d > 0 else 0.0
    return float(np.exp(-2 * quad(kappa, x0, x1, limit=200)[0]))


def richardson_current(phi_b, T: float = 300.0, A_star: float = 112.0):
    """Thermionic saturation current density A* T^2 exp(-phi_B/phi_t) in A/cm^2."""
    return A_star * T**2 * np.exp(-np.asarray(phi_b, dtype=float) / phi_t(T))
