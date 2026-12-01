"""Drift, diffusion, generation and recombination.

Book: Ch. 5-6; Appendix C.2.
"""
from __future__ import annotations

import numpy as np

from .constants import phi_t


def einstein_D(mu, T: float = 300.0):
    """Diffusion constant D = mu kT/q (cm^2/s) for non-degenerate carriers."""
    return np.asarray(mu, dtype=float) * phi_t(T)


def diffusion_length(D, tau):
    """Diffusion length L = sqrt(D tau) in cm."""
    return np.sqrt(np.asarray(D, dtype=float) * np.asarray(tau, dtype=float))


def srh_rate(n, p, ni: float, tau_n: float, tau_p: float, Et_minus_Ei: float = 0.0, T: float = 300.0):
    """Shockley-Read-Hall net recombination rate (cm^-3 s^-1) for a single trap level."""
    vt = phi_t(T)
    n1, p1 = ni * np.exp(Et_minus_Ei / vt), ni * np.exp(-Et_minus_Ei / vt)
    return (n * p - ni**2) / (tau_p * (n + n1) + tau_n * (p + p1))


def auger_rate(n, p, ni: float, Cn: float = 2.8e-31, Cp: float = 9.9e-32):
    """Auger recombination rate (cm^-3 s^-1): (C_n n + C_p p)(n p - n_i^2)."""
    return (Cn * n + Cp * p) * (n * p - ni**2)


def decay_length_with_field(F, Ln: float, T: float = 300.0):
    """Decay length (cm) of an excess-carrier profile under a uniform field F (V/cm).

    From D n'' + mu F n' - dn/tau = 0:
    1/lambda = F/(2 phi_t) + sqrt((F/(2 phi_t))^2 + 1/L_n^2).
    Tends to phi_t/F without recombination (mid-sem 2022 Q7) and to L_n at F = 0.
    """
    a = np.asarray(F, dtype=float) / (2 * phi_t(T))
    return 1.0 / (a + np.sqrt(a**2 + 1.0 / Ln**2))
