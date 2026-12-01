"""2D subthreshold Poisson solver for a symmetric double-gate MOSFET / FinFET (lengths in cm).

Linear problem: only the depletion charge -q Na is kept (subthreshold), so the
finite-volume matrix is factorised once per geometry and every bias reuses it.
Potentials are referenced to the intrinsic level with the source quasi-Fermi
level at 0: contacts at V_bi and V_bi + V_DS, both gates at V_GS - V_fb.
The extracted decay length matches the Frank-Taur root to within 1 % for fins up
to 12 nm (book Ch. 22, Appendix D).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..constants import NI_SI_300, Q, phi_t

ESI_R, EOX_R = 11.7, 3.9
EPS0 = 8.8541878128e-14


class DG2D:
    def __init__(self, L: float, tsi: float = 9e-7, tox: float = 1.5e-7, Na: float = 1e16,
                 h: float = 0.25e-7, vfb: float = 0.0, nsd: float = 1e20, T: float = 300.0):
        self.L, self.tsi, self.tox, self.Na, self.h, self.vfb = L, tsi, tox, Na, h, vfb
        self.vt = phi_t(T)
        self.vbi = self.vt * np.log(nsd / NI_SI_300)
        self.x = np.linspace(0, L, int(round(L / h)) + 1)
        ny = int(round((tsi + 2 * tox) / h)) + 1
        self.y = np.linspace(-tox, tsi + tox, ny)
        nx = self.x.size
        self.nx, self.ny = nx, ny
        y, tol = self.y, 1e-3 * h
        insi = (y > tol) & (y < tsi - tol)
        intf = (np.abs(y) < tol) | (np.abs(y - tsi) < tol)
        eps_row = np.where(insi, ESI_R, np.where(intf, 0.5 * (ESI_R + EOX_R), EOX_R))
        ym = 0.5 * (y[1:] + y[:-1])
        eps_ymid = np.where((ym > 0) & (ym < tsi), ESI_R, EOX_R)
        frac_si = np.where(insi, 1.0, np.where(intf, 0.5, 0.0))
        self.si = (y >= -tol) & (y <= tsi + tol)
        rows, cols, vals = [], [], []
        self.kind = np.zeros(nx * ny, int)
        self.rhs0 = np.zeros(nx * ny)
        for i in range(nx):
            for j in range(ny):
                k = i * ny + j
                if j == 0 or j == ny - 1:
                    self.kind[k] = 1
                    continue
                if (i == 0 or i == nx - 1) and self.si[j]:
                    self.kind[k] = 2 if i == 0 else 3
                    continue
                edge = i == 0 or i == nx - 1
                diag = 0.0
                for di in (-1, 1):
                    if 0 <= i + di < nx:
                        w = eps_row[j]
                        rows.append(k); cols.append((i + di) * ny + j); vals.append(w); diag -= w
                for dj in (-1, 1):
                    w = eps_ymid[min(j, j + dj)] * (0.5 if edge else 1.0)
                    rows.append(k); cols.append(i * ny + j + dj); vals.append(w); diag -= w
                rows.append(k); cols.append(k); vals.append(diag)
                self.rhs0[k] = Q * Na * h**2 / EPS0 * frac_si[j] * (0.5 if edge else 1.0)
        for k in np.where(self.kind > 0)[0]:
            rows.append(k); cols.append(k); vals.append(1.0)
        A = sp.csr_matrix((vals, (rows, cols)), shape=(nx * ny, nx * ny))
        self.lu = spla.splu(A.tocsc())

    def solve(self, VG: float, VD: float, Vs: float | None = None):
        """Potential phi(x, y) for gate voltage VG and drain bias VD (V)."""
        vs = self.vbi if Vs is None else Vs
        b = self.rhs0.copy()
        b[self.kind == 1] = VG - self.vfb
        b[self.kind == 2] = vs
        b[self.kind == 3] = vs + VD
        self.phi = self.lu.solve(b).reshape(self.nx, self.ny)
        return self.phi

    def subthreshold_current(self, VG: float, VD: float, mu: float = 200.0) -> float:
        """Subthreshold drift-diffusion current per cm of fin height (A/cm)."""
        phi = self.solve(VG, VD)
        ysi = self.y[self.si]
        nlin = NI_SI_300 * np.trapezoid(np.exp(phi[:, self.si] / self.vt), ysi, axis=1)
        R = np.trapezoid(1.0 / nlin, self.x)
        return Q * mu * self.vt * (1 - np.exp(-VD / self.vt)) / R

    def decay_length(self, window=(3.0, 6.0), lam_guess: float | None = None) -> float:
        """Extract the decay length of phi_s - phi_inf near the source (needs L >> lambda)."""
        from ..scaling import natural_length
        lam = lam_guess or natural_length("frank_taur", self.tsi, self.tox)
        p = self.solve(0.0, 0.0)
        js = int(np.argmin(np.abs(self.y)))
        pinf = p[self.nx // 2, js]
        m = (self.x > window[0] * lam) & (self.x < window[1] * lam)
        return -1.0 / np.polyfit(self.x[m], np.log(np.abs(p[m, js] - pinf)), 1)[0]

    def ss_dibl(self, vg0: float = 0.0, dv: float = 0.02):
        """(SS in V/dec at V_DS = 0.05 V, DIBL in V/V between 0.05 and 1 V) from the current."""
        from scipy.optimize import brentq
        lg = lambda vg, vd: np.log10(self.subthreshold_current(vg, vd))
        ss = 2 * dv / (lg(vg0 + dv, 0.05) - lg(vg0 - dv, 0.05))
        ref = lg(vg0, 0.05)
        lo = vg0 - 0.6
        while lg(lo, 1.0) > ref and lo > vg0 - 4:
            lo -= 0.5
        vt_hi = brentq(lambda v: lg(v, 1.0) - ref, lo, vg0 + 0.3, xtol=1e-6)
        return ss, -(vt_hi - vg0) / 0.95
