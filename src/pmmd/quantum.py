"""Quantum confinement (density gradient) and poly-gate depletion shared by the 1D and 2D solvers.

Density gradient, with S = sqrt(n), V the classical exponent (psi - phi_n for electrons,
phi_p - psi for holes) and w = V_T ln(n / n_i):

    w = V + Lambda,   Lambda = b S'' / S,   b = hbar^2 / (2 m q)
    at the oxide      S' = S / lam,         lam = x_p m_ox / m,   x_p = hbar / sqrt(2 m_ox Phi_B)

so the carriers behave as if the potential were V + Lambda: Lambda < 0 at the oxide (they are
pushed away from it) and Lambda -> 0 in the bulk. The masses are set once against
self-consistent Schroedinger-Poisson (all valleys / hole bands), see tests/test_cv.py.

The 2D solver applies it along every vertical line of the grid (confinement normal to the
oxide); the lateral second derivative, i.e. source-drain tunnelling, matters only below ~10 nm.
"""
from __future__ import annotations

import numpy as np

from .constants import EPS_SI, Q

HB2_2M0 = 0.0380998e-14                  # hbar^2 / (2 m0 q), V cm^2
DG_MN, DG_MP = 0.70, 0.25                # density-gradient masses (m0) normal to (100): electrons, holes
M_OX, PHI_BN, PHI_BP = 0.4, 3.1, 4.5     # SiO2: carrier mass (m0), barriers (eV) for electrons, holes


def dg_coefficients(mass: float, barrier: float) -> tuple[float, float]:
    """(b in V cm^2, penetration length lam in cm)."""
    x_p = np.sqrt(HB2_2M0 / (M_OX * barrier))
    return HB2_2M0 / mass, x_p * M_OX / mass


class LineDG:
    """The density-gradient equation on nx independent vertical lines with the common depth grid y
    (cm, 0 at the oxide). ``solve(V, w0)`` returns w (nx, ny); the last node is classical (w = V)."""

    def __init__(self, y, mass: float, barrier: float, vt: float):
        self.vt = vt
        b, lam = dg_coefficients(mass, barrier)
        h = np.diff(np.asarray(y, float))
        ny = len(y)
        dv = np.zeros(ny)
        dv[:-1] += h / 2
        dv[1:] += h / 2
        self.up = np.zeros(ny)                       # coefficient of S_{j+1} / S_j
        self.dn = np.zeros(ny)                       # coefficient of S_{j-1} / S_j
        self.up[:-1] = b / (h * dv[:-1])
        self.dn[1:-1] = b / (h[:-1] * dv[1:-1])
        self.diag = self.up + self.dn
        self.diag[0] += b / (lam * dv[0])
        self.diag[-1] = 0.0

    def _newton(self, V, w, scale, tol, maxit):
        from scipy.linalg import solve_banded
        nx, ny = V.shape
        up, dn, dg = scale * self.up, scale * self.dn, scale * self.diag
        r, q = np.zeros((nx, ny)), np.zeros((nx, ny))
        ab = np.zeros((3, nx * ny))
        for _ in range(maxit):
            d = np.clip(np.diff(w, axis=1) / (2 * self.vt), -60, 60)
            r[:, :-1] = up[:-1] * np.exp(d)
            q[:, 1:-1] = dn[1:-1] * np.exp(-d[:, :-1])
            F = w - V - (r + q - dg)
            ab[1] = (1 + (r + q) / (2 * self.vt)).ravel()
            ab[0, 1:] = -(r / (2 * self.vt)).ravel()[:-1]
            ab[2, :-1] = -(q / (2 * self.vt)).ravel()[1:]
            dw = -solve_banded((1, 1), ab, F.ravel()).reshape(nx, ny)
            big = np.max(np.abs(dw), axis=1, keepdims=True)
            if not np.all(np.isfinite(big)):
                return None
            w = w + dw * np.minimum(1.0, 0.5 / np.maximum(big, 1e-300))
            if big.max() < tol:
                return w
        return None

    def solve(self, V, w0=None, tol: float = 1e-10):
        """w for the exponent V, from the guess w0; if Newton fails from it, the correction is
        switched on in steps from the classical solution."""
        if w0 is not None:
            w = self._newton(V, w0, 1.0, tol, 60)
            if w is not None:
                return w
        w, scale, step = V.copy(), 0.0, 1e-3
        while scale < 1.0:
            new = self._newton(V, w, min(1.0, scale + step), 1e-6 if scale + step < 1 else tol, 80)
            if new is None:
                step /= 4
                if step < 1e-9:
                    raise RuntimeError("density gradient: the vertical lines did not converge")
                continue
            w, scale = new, min(1.0, scale + step)
            step *= 4
        return w


def poly_charge(dpsi, n_poly: float, kind: str, vt: float, ni: float):
    """Charge per area (C/cm^2) of a uniformly doped poly gate and its derivative (F/cm^2), against
    dpsi = psi(poly/oxide interface) - psi(neutral poly): the exact first integral of the 1D
    Poisson equation, kind "n" (n+ poly) or "p" (p+ poly)."""
    s = 1.0 if kind == "n" else -1.0
    u = np.clip(s * np.asarray(dpsi, float) / vt, -200, 80)
    m = ni * ni / n_poly
    small = np.abs(u) < 1e-4
    us = np.where(small, 1.0, u)
    G = np.where(small, 0.5 * (n_poly + m) * u * u, n_poly * (np.expm1(us) - us) + m * (np.expm1(-us) + us))
    dG = n_poly * np.expm1(u) - m * np.expm1(-u)
    k = 2 * EPS_SI * Q * vt
    q = -np.sign(u) * np.sqrt(k * np.maximum(G, 0.0))
    dq = np.where(small, -np.sqrt(k * (n_poly + m) / 2), 0.5 * k * dG / np.where(small, 1.0, q))
    return s * q, dq / vt
