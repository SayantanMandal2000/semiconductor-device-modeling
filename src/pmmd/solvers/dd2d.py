"""2D drift-diffusion simulator for a planar bulk n-MOSFET (lengths in cm, currents per cm of width).

Solves, on the MOS2D cross-section (gate oxide + silicon, Gaussian n+ source/drain):

    Poisson:              div(eps grad psi) = -q (p - n + N_D - N_A)
    electron continuity:  div J_n = 0,   J_n = q mu_n n F + q D_n grad n

Holes are taken in equilibrium with the grounded body (phi_p = 0), which is accurate
for an n-MOSFET without impact ionisation or significant body current; recombination
is neglected in the channel (R = 0).

Discretisation
- Poisson: the finite-volume operator of MOS2D, solved by damped Newton for a fixed
  electron quasi-Fermi level phi_n (MOS2D._solve).
- Continuity: Scharfetter-Gummel edge currents on the silicon nodes,
      J_ab = (q mu V_T / h) [ n_b B(d) - n_a B(-d) ],  d = (psi_b - psi_a)/V_T,
      B(x) = x / (e^x - 1)  (Bernoulli function),
  which is exact for constant current and field along an edge and stays stable for
  any potential step (no oscillations when |d| >> 1).
- Coupling: Gummel iteration (Poisson -> continuity -> new phi_n), with the previous
  bias point as the initial guess (bias ramping).

Mobility (``mobility=``), evaluated on every edge and lagged by one Gummel iteration:
    "constant"  mu_low = mu0
    "doping"    mu_low = Caughey-Thomas mu(N_D + N_A)  (low mobility in the heavily doped
                source/drain, i.e. realistic series resistance)
    "field"     mu0 degraded by the vertical (gate) field, surface scattering:
                mu = mu_low / [1 + (E_perp / E_c)^nu]
    "full"      Caughey-Thomas mu_low and the vertical-field degradation
followed, when ``vsat`` is given, by velocity saturation along the edge,
    mu = mu / [1 + (mu F_par / v_sat)^beta]^(1/beta),  F_par = |d phi_n / dx|.
E_perp is |d psi / dy| in the silicon (one-sided at the interface), applied to the
lateral (x) edges that carry the channel current.

Contacts: source and drain are ohmic (charge neutral, phi_n = 0 and V_DS) over the full
height of the side boundaries; the substrate contact at the bottom has phi_n = 0; the
gate is an n+ polysilicon (or equivalent) gate with flat-band set by MOS2D.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..constants import Q
from .poisson2d_bulk import MOS2D, NI, VT


def bernoulli(x):
    """B(x) = x / (exp(x) - 1), evaluated stably (B(0) = 1)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    out[small] = 1.0 - x[small] / 2 + x[small] ** 2 / 12
    xs = x[~small]
    out[~small] = xs / np.expm1(xs)
    return out


class DD2D(MOS2D):
    """Drift-diffusion n-MOSFET. Same geometry arguments as :class:`MOS2D`, plus

    mu0       low-field electron mobility for "constant" and "field" (cm^2/V s)
    vsat      saturation velocity (cm/s); ``None`` for no velocity saturation
    beta      sharpness of the velocity-field curve (2 for electrons in silicon)
    mobility  "constant" | "doping" | "field" | "full" (see module docstring)
    ecrit     critical vertical field E_c of the surface degradation (V/cm); the default
              1.5 MV/cm gives mu_eff ~ 190-200 cm^2/V s at E_eff = 1 MV/cm, independent of
              body doping (universal mobility behaviour)
    nu        exponent of the surface degradation
    """

    MOBILITY_MODELS = ("constant", "doping", "field", "full")

    def __init__(self, *args, mu0: float = 300.0, vsat: float | None = None, beta: float = 2.0,
                 mobility: str = "constant", ecrit: float = 1.5e6, nu: float = 1.5, **kw):
        super().__init__(*args, **kw)
        if mobility not in self.MOBILITY_MODELS:
            raise ValueError(f"mobility must be one of {self.MOBILITY_MODELS}, got {mobility!r}")
        self.mu0, self.vsat, self.beta = mu0, vsat, beta
        self.mobility, self.ecrit, self.nu = mobility, ecrit, nu
        self._build_continuity()
        self.psi = None
        self.phin = np.zeros((self.nx, self.ny))
        self.history: list[int] = []

    # ------------------------------------------------------------------ geometry for continuity
    def _build_continuity(self):
        s = self
        nx, ny = s.nx, s.ny
        hx, hy = np.diff(s.x), np.diff(s.y)
        wx = np.zeros(nx); wx[:-1] += hx / 2; wx[1:] += hx / 2
        j0 = s.j0
        # silicon-only half widths in y (the interface row only has its lower half in silicon)
        wy_si = np.zeros(ny)
        wy_si[j0:-1] += hy[j0:] / 2
        wy_si[j0 + 1:] += hy[j0:] / 2
        idx = lambda i, j: i * ny + j
        J = np.arange(j0, ny)
        I = np.arange(nx)
        # x-edges (i, j) -- (i+1, j) for silicon rows
        ii, jj = np.meshgrid(I[:-1], J, indexing="ij")
        ex_a, ex_b = idx(ii, jj).ravel(), idx(ii + 1, jj).ravel()
        ex_h = hx[ii].ravel(); ex_w = wy_si[jj].ravel()
        # y-edges (i, j) -- (i, j+1) inside silicon
        ii, jj = np.meshgrid(I, J[:-1], indexing="ij")
        ey_a, ey_b = idx(ii, jj).ravel(), idx(ii, jj + 1).ravel()
        ey_h = hy[jj].ravel(); ey_w = wx[ii].ravel()
        s._ea = np.concatenate([ex_a, ey_a]); s._eb = np.concatenate([ex_b, ey_b])
        s._eh = np.concatenate([ex_h, ey_h]); s._ew = np.concatenate([ex_w, ey_w])
        s._n_xedges = ex_a.size
        # Dirichlet nodes for electrons: source column, drain column, substrate row (silicon only)
        dm = np.zeros((nx, ny), bool)
        dm[0, j0:] = True; dm[-1, j0:] = True; dm[:, -1] = True
        s._ndir = dm.ravel()
        s._si_nodes = np.zeros((nx, ny), bool); s._si_nodes[:, j0:] = True
        s._si_flat = s._si_nodes.ravel()
        # edges leaving the source and drain columns, for the terminal currents
        s._src_edges = np.where(ex_a < ny)[0]                  # i = 0 -> i = 1
        s._drn_edges = np.where(ex_b >= (nx - 1) * ny)[0]      # i = nx-2 -> i = nx-1

    # ------------------------------------------------------------------ edge mobility
    def _low_field_mobility(self):
        """Low-field mobility per edge: mu0, or Caughey-Thomas at the edge's total doping."""
        if self.mobility in ("constant", "field"):
            return np.full(self._ea.size, self.mu0)
        if not hasattr(self, "_mu_ct"):
            from ..materials import mobility_ct
            total = (self.net + 2 * self.Na).ravel()      # N_D + N_A, since net = N_D - N_A
            self._mu_ct = mobility_ct(0.5 * (total[self._ea] + total[self._eb]), "n")
        return self._mu_ct

    def perpendicular_field(self, psi=None):
        """|E_y| (V/cm) on every silicon node: one-sided at the interface, central inside."""
        psi = self.psi if psi is None else psi
        j0 = self.j0
        E = np.zeros((self.nx, self.ny))
        E[:, j0:] = np.abs(np.gradient(psi[:, j0:], self.y[j0:], axis=1))
        return E

    def _edge_mobility(self, phin_flat, psi=None):
        mu = self._low_field_mobility().copy()
        if self.mobility in ("field", "full") and psi is not None:
            E = self.perpendicular_field(psi).ravel()
            nx_edges = self._n_xedges
            eperp = 0.5 * (E[self._ea[:nx_edges]] + E[self._eb[:nx_edges]])
            mu[:nx_edges] = mu[:nx_edges] / (1 + (eperp / self.ecrit) ** self.nu)
        if self.vsat is None:
            return mu
        F = np.abs(phin_flat[self._eb] - phin_flat[self._ea]) / self._eh
        return mu / (1 + (mu * F / self.vsat) ** self.beta) ** (1 / self.beta)

    def _edge_currents(self, psi_flat, n_flat, mu):
        """Scharfetter-Gummel current density on every edge, a -> b (A/cm^2)."""
        d = (psi_flat[self._eb] - psi_flat[self._ea]) / VT
        g = Q * mu * VT / self._eh
        return g * (n_flat[self._eb] * bernoulli(d) - n_flat[self._ea] * bernoulli(-d))

    # ------------------------------------------------------------------ continuity solve
    def _solve_continuity(self, psi, VDS, mu):
        s = self
        N = s.nx * s.ny
        pf = psi.ravel()
        d = (pf[s._eb] - pf[s._ea]) / VT
        g = mu * VT / s._eh * s._ew               # q cancels
        Bp, Bm = bernoulli(d), bernoulli(-d)
        a, b = s._ea, s._eb
        # net current out of node a: sum_b g (n_b B(d) - n_a B(-d)) = 0 ; and the mirror for b
        rows = np.concatenate([a, a, b, b])
        cols = np.concatenate([b, a, a, b])
        vals = np.concatenate([g * Bp, -g * Bm, g * Bm, -g * Bp])
        A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
        # Dirichlet rows (contacts) and dummy rows for oxide nodes
        fix = s._ndir | ~s._si_flat
        phin_c = np.zeros((s.nx, s.ny)); phin_c[-1, :] = VDS
        nval = np.where(s._si_flat, NI * np.exp((pf - phin_c.ravel()) / VT), 1.0)
        keep = ~fix
        A = A.tocsr()
        Aff = A[keep][:, keep]
        rhs = -A[keep][:, fix] @ nval[fix]
        # row scaling: diagonal of a continuity row spans many decades -> scale for conditioning
        diag = np.abs(Aff.diagonal()); diag[diag == 0] = 1.0
        Dinv = sp.diags(1.0 / diag)
        n_free = spla.spsolve((Dinv @ Aff).tocsc(), Dinv @ rhs)
        n = nval.copy(); n[keep] = n_free
        return np.maximum(n, 1e-30).reshape(s.nx, s.ny)

    # ------------------------------------------------------------------ Gummel loop
    def solve_dd(self, VG: float, VDS: float, tol: float = 1e-6, maxit: int = 300, damp: float = 1.0):
        """Self-consistent drift-diffusion solution at (VG, VDS). Reuses the last solution as guess."""
        s = self
        if s.psi is None:  # first call: source/drain split of the quasi-Fermi level as the guess
            s.phin = np.where(s.X > 0.5 * (s.xs + s.xd), VDS, 0.0)
        phin = s.phin.copy()
        psi = s.psi
        it, step = 0, np.inf
        for it in range(maxit):  # noqa: B007
            psi = s._solve(VG, VDS, phin, psi)
            mu = s._edge_mobility(phin.ravel(), psi)
            n = s._solve_continuity(psi, VDS, mu)
            new = psi - VT * np.log(n / NI)
            new[~s._si_nodes] = 0.0
            dphi = new - phin
            step = np.max(np.abs(dphi[s._si_nodes]))
            lim = 0.1
            dphi = np.clip(dphi, -lim, lim)
            phin = phin + (damp if step > 10 * tol else 1.0) * dphi
            if step < tol:
                break
        s.psi, s.phin, s.n = psi, phin, n
        s.VG, s.VDS = VG, VDS
        s._mu = s._edge_mobility(phin.ravel(), psi)
        s.history.append(it + 1)
        s.converged = step < tol
        return psi

    # ------------------------------------------------------------------ terminal quantities
    def drain_current(self, at: str = "source") -> float:
        """Drain current per cm of width (A/cm), from the edge currents at the source (or drain) contact."""
        s = self
        Jab = s._edge_currents(s.psi.ravel(), s.n.ravel(), s._mu)
        e = s._src_edges if at == "source" else s._drn_edges
        return float(-np.sum(Jab[e] * s._ew[e]))

    def inversion_charge(self, x: float) -> float:
        """Electron sheet density (cm^-2) at lateral position x, integrated through the silicon."""
        s = self
        i = int(np.argmin(np.abs(s.x - x)))
        return float(np.trapezoid(s.n[i, s.j0:], s.y[s.j0:]))

    def sweep_vgs(self, vgs, VDS: float, **kw):
        """I_D (A/cm) for each gate voltage in ``vgs`` at fixed VDS, ramping from the first value."""
        out = []
        for vg in vgs:
            self.solve_dd(vg, VDS, **kw)
            out.append(self.drain_current())
        return np.array(out)

    def sweep_vds(self, vds, VG: float, **kw):
        """I_D (A/cm) for each drain voltage in ``vds`` at fixed VG, ramping from the first value."""
        out = []
        for vd in vds:
            self.solve_dd(VG, vd, **kw)
            out.append(self.drain_current())
        return np.array(out)
