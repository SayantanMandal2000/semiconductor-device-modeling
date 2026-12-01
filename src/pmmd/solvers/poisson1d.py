"""Nonlinear 1D Poisson solver for the MOS surface region (p-type substrate).

Solves eps phi'' = -q (p - n - Na + n_i^2/Na) with phi(0) = phi_s and phi(L) = 0,
p = Na e^{-phi/phi_t}, n = (n_i^2/Na) e^{phi/phi_t}, by damped Newton iteration on a
uniform finite-difference grid. Converges quadratically; the surface field agrees
with the exact first integral (pmmd.mos.qs_exact) with O(h^2) error.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..constants import EPS_SI, NI_SI_300, Q, phi_t


class Poisson1D:
    def __init__(self, Na: float, n_points: int = 400, depth_LD: float = 30.0, ni: float = NI_SI_300,
                 T: float = 300.0):
        self.Na, self.ni, self.vt = Na, ni, phi_t(T)
        self.LD = np.sqrt(EPS_SI * self.vt / (Q * Na))
        self.x = np.linspace(0, depth_LD * self.LD, n_points)
        self.h = self.x[1] - self.x[0]
        self.residuals: list[float] = []

    def _residual_jacobian(self, phi, phis):
        Na, ni, vt, h, N = self.Na, self.ni, self.vt, self.h, len(phi)
        p = Na * np.exp(-phi / vt)
        n = ni**2 / Na * np.exp(phi / vt)
        rho = Q * (p - n - Na + ni**2 / Na)
        F = np.zeros(N)
        F[1:-1] = EPS_SI * (phi[2:] - 2 * phi[1:-1] + phi[:-2]) / h**2 + rho[1:-1]
        F[0], F[-1] = phi[0] - phis, phi[-1]
        main = np.ones(N)
        main[1:-1] = -2 * EPS_SI / h**2 - Q * (p[1:-1] + n[1:-1]) / vt
        lo = np.full(N - 1, EPS_SI / h**2); up = lo.copy()
        up[0] = 0.0; lo[-1] = 0.0
        return F, sp.diags([lo, main, up], [-1, 0, 1], format="csc")

    def solve(self, phis: float, tol: float = 1e-12, maxit: int = 100, max_step: float = 5.0):
        """Return phi(x) for surface potential phis (V). ``max_step`` limits updates (in phi_t)."""
        phi = phis * np.exp(-self.x / (3 * self.LD))
        self.residuals = []
        for _ in range(maxit):
            F, J = self._residual_jacobian(phi, phis)
            self.residuals.append(float(np.max(np.abs(F[1:-1])) / (Q * self.Na)))
            d = np.clip(spla.spsolve(J, -F), -max_step * self.vt, max_step * self.vt)
            phi = phi + d
            if np.max(np.abs(d)) < tol:
                break
        self.phi = phi
        return phi

    def surface_field(self) -> float:
        """Surface field -dphi/dx at x = 0 (V/cm), second-order one-sided difference."""
        p, h = self.phi, self.h
        return -(-3 * p[0] + 4 * p[1] - p[2]) / (2 * h)
