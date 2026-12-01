"""Material parameters and empirical models for silicon.

Book: Ch. 3-5 (statistics and transport), Ch. 21 (velocity saturation).
"""
from __future__ import annotations

import numpy as np

from .constants import EG_SI_300, KB_EV, NI_SI_300


def eg_si(T, model: str = "varshni"):
    """Silicon band gap in eV.

    ``varshni``: E_g(T) = 1.170 - 4.73e-4 T^2 / (T + 636)  (Varshni, Physica 1967).
    ``linear``:  E_g(T) = 1.12 - 0.27e-3 (T - 300), the form printed on the exam papers;
    valid only near room temperature.
    """
    T = np.asarray(T, dtype=float)
    if model == "varshni":
        return 1.170 - 4.73e-4 * T**2 / (T + 636.0)
    if model == "linear":
        return EG_SI_300 - 0.27e-3 * (T - 300.0)
    raise ValueError("model must be 'varshni' or 'linear'")


def ni_si(T, eg_model: str = "varshni"):
    """Intrinsic carrier density of Si in cm^-3, scaled from n_i(300 K) = 1e10.

    n_i = n_i(300) (T/300)^{3/2} exp[-E_g(T)/2kT + E_g(300)/(2k 300)],
    because sqrt(N_c N_v) is proportional to T^{3/2}.
    """
    T = np.asarray(T, dtype=float)
    eg, eg0 = eg_si(T, eg_model), eg_si(300.0, eg_model)
    return NI_SI_300 * (T / 300.0) ** 1.5 * np.exp(-eg / (2 * KB_EV * T) + eg0 / (2 * KB_EV * 300.0))


def mobility_ct(N, carrier: str = "n"):
    """Caughey-Thomas low-field mobility of Si at 300 K versus total doping N (cm^-3).

    mu = mu_min + (mu_max - mu_min) / (1 + (N/N_ref)^alpha), in cm^2/V s.
    """
    p = {"n": (68.5, 1414.0, 9.20e16, 0.711), "p": (44.9, 470.5, 2.23e17, 0.719)}[carrier]
    mu_min, mu_max, nref, a = p
    N = np.asarray(N, dtype=float)
    return mu_min + (mu_max - mu_min) / (1 + (N / nref) ** a)


def vdrift(F, mu: float = 300.0, vsat: float = 1e7, n: float = 1.0):
    """Drift velocity (cm/s) versus field F (V/cm): v = mu F / [1 + (F/F_c)^n]^(1/n), F_c = vsat/mu.

    n = 1 fits holes, n ~ 2 electrons; n = inf gives the piecewise model.
    Note v(F_c) = vsat / 2^(1/n): v_sat is reached only as F -> infinity.
    """
    F = np.abs(np.asarray(F, dtype=float))
    if np.isinf(n):
        return np.minimum(mu * F, vsat)
    return mu * F / (1 + (F * mu / vsat) ** n) ** (1.0 / n)
