"""Carrier statistics: occupation functions, densities of states, Fermi-Dirac integrals.

Book: Ch. 1-4; Appendix E.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.special import gamma

from .constants import HBAR, KB, M0, H, Q


def fermi_dirac(E, EF, T: float = 300.0):
    """Occupation probability f(E) = 1 / (1 + exp((E - EF)/kT)), energies in eV."""
    kT = KB * T / Q
    return 1.0 / (1.0 + np.exp((np.asarray(E, dtype=float) - EF) / kT))


def fd_integral(j: float, eta):
    """Normalised Fermi-Dirac integral F_j(eta) = 1/Gamma(j+1) int_0^inf u^j / (1 + e^(u-eta)) du.

    Limits: e^eta for eta << -1 and eta^(j+1)/Gamma(j+2) for eta >> 1.
    """
    def one(e):
        f = lambda u: u**j / (1.0 + np.exp(u - e)) if u - e < 700 else 0.0
        return quad(f, 0, max(e, 0) + 60, limit=200)[0] / gamma(j + 1)
    eta = np.asarray(eta, dtype=float)
    return np.vectorize(one)(eta) if eta.ndim else one(float(eta))


def joyce_dixon(r):
    """Reduced Fermi level eta from r = n/N_c (Joyce-Dixon, two terms; accurate to r ~ 5)."""
    r = np.asarray(r, dtype=float)
    return np.log(r) + r / np.sqrt(8) - (3.0 / 16 - np.sqrt(3) / 9) * r**2


def effective_dos(m_eff: float = 1.08, T: float = 300.0) -> float:
    """Effective density of states N = 2 (2 pi m* kT / h^2)^{3/2} in cm^-3 (m_eff in units of m0)."""
    return 2 * (2 * np.pi * m_eff * M0 * KB * T / H**2) ** 1.5 * 1e-6


def dos(E, d: int = 3, m_eff: float = 1.0):
    """Density of states per unit energy (per J, per m^d) for a parabolic band, E in eV above the edge.

    g_d(E) = 2 S_d k^{d-1} / (2 pi)^d * dk/dE with S_d = 2 pi^{d/2} / Gamma(d/2);
    in 1D the two points +-k are both counted (S_1 = 2), the factor the notes omit.
    """
    E = np.asarray(E, dtype=float)
    m = m_eff * M0
    EJ = np.clip(E, 0, None) * Q
    k = np.sqrt(2 * m * EJ) / HBAR
    S = 2 * np.pi ** (d / 2) / gamma(d / 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        dkdE = np.where(EJ > 0, m / (HBAR**2 * k), np.inf if d == 1 else 0.0)
        g = 2 * S * k ** (d - 1) / (2 * np.pi) ** d * dkdE
    if d == 2:
        g = np.where(E > 0, m / (np.pi * HBAR**2), 0.0)
    return np.where(E > 0, g, 0.0)


def mean_kinetic_energy(eta, T: float = 300.0):
    """Mean kinetic energy of conduction electrons in eV: (3/2) kT F_{3/2}(eta) / F_{1/2}(eta).

    Tends to 3kT/2 (non-degenerate) and 3/5 (E_F - E_c) (degenerate).
    """
    kT = KB * T / Q
    return 1.5 * kT * fd_integral(1.5, eta) / fd_integral(0.5, eta)


def infinite_well_levels(n, L: float, m_eff: float = 1.0):
    """Energies (eV) of a 1D infinite well of width L (m): E_n = n^2 h^2 / (8 m L^2)."""
    n = np.asarray(n, dtype=float)
    return n**2 * H**2 / (8 * m_eff * M0 * L**2) / Q
