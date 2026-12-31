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
    mu = mu / [1 + (mu F_par / v_sat)^beta]^(1/beta),  F_par = |d phi_n / dx|
(averaged over neighbouring upstream edges, see _driving_force).
E_perp is |d psi / dy| in the silicon (one-sided at the interface), applied to the
lateral (x) edges that carry the channel current.

Temperature (``T``, inherited from MOS2D): V_T, n_i(T) and E_g(T); the low-field mobility
scales as (T/300)^-1.5 (lattice scattering) and v_sat as 2.4e7 / (1 + 0.8 e^(T/600))
normalised to the given 300 K value. At T = 300 K nothing changes.

Self-heating (``self_heating=True``, pmmd.heat): the Joule heat of the solution gives the lattice temperature
T(x, y) (``T_map``, silicon rows), which changes the solution, and so on until it is steady. The mobility and
v_sat take the temperature of every edge; V_T, n_i and E_g, one value for the whole device, that of the channel
surface at the source, where the barrier controls the current. No thermoelectric current (grad T).

Robustness and speed
- Bias extrapolation: in a sweep (V_G or V_DS stepping), each new point starts from a
  linear extrapolation of the last two solutions (about 15-20 % fewer Gummel
  iterations and the same converged result).
- Adaptive bias stepping: if a point does not converge, the step from the last
  converged point is split in two, recursively (up to ``max_split`` levels).

Contacts: source and drain are ohmic (charge neutral, phi_n = 0 and V_DS) over the full
height of the side boundaries; the substrate contact at the bottom has phi_n = 0; the
gate is an n+ polysilicon (or equivalent) gate with flat-band set by MOS2D.

p-MOSFET (``polarity="p"``, MOS2D): solved as the mirror-image n-channel device, so the
"electrons" of this solver are the holes of the p-MOSFET. VG, VDS and VBS are then V_SG, V_SD
and V_SB, drain_current() is I_SD = -I_D, psi is -psi and n the hole density. The hole
parameters are used: Caughey-Thomas for holes ("doping", "full"), beta = 1 by default, and
E_eff = (Q_dep + Q_inv / 3) / eps_Si in effective_mobility.
"""
from __future__ import annotations

import logging
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..constants import EPS0, EPS_SI, Q
from ..logs import event
from .poisson2d_bulk import MOS2D

LOG = logging.getLogger("pmmd.solvers.dd2d")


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
    beta      sharpness of the velocity-field curve (default 2 for electrons, 1 for holes)
    mobility  "constant" | "doping" | "field" | "full" (see module docstring)
    ecrit     critical vertical field E_c of the surface degradation (V/cm); the default
              1.5 MV/cm gives mu_eff ~ 190-200 cm^2/V s at E_eff = 1 MV/cm, independent of
              body doping (universal mobility behaviour)
    nu        exponent of the surface degradation
    extrapolate  start each sweep point from a linear extrapolation of the last two (default True)
    T, phi_m  temperature (K) and gate work function (eV), see MOS2D
    self_heating  lattice heating by the device's own power; T is then the ambient temperature
    heat_options  dict of pmmd.heat.Thermal: width, k_si, box (cm, cm), rth (K um/mW)
    """

    MOBILITY_MODELS = ("constant", "doping", "field", "full")
    CONT_ERR_WARN = 0.01      # bias points with a larger current-continuity error are logged as WARNING

    def __init__(self, *args, mu0: float = 300.0, vsat: float | None = None, beta: float | None = None,
                 mobility: str = "constant", ecrit: float = 1.5e6, nu: float = 1.5,
                 extrapolate: bool = True, self_heating: bool = False, heat_options: dict | None = None, **kw):
        super().__init__(*args, **kw)
        if beta is None:
            beta = 2.0 if self.polarity == "n" else 1.0          # electrons 2, holes 1
        self.carrier = self.polarity                             # carriers in the channel: n or p
        self.eta = 0.5 if self.polarity == "n" else 1.0 / 3.0    # E_eff weight of the inversion charge
        if mobility not in self.MOBILITY_MODELS:
            raise ValueError(f"mobility must be one of {self.MOBILITY_MODELS}, got {mobility!r}")
        self.mu0, self.vsat, self.beta = mu0, vsat, beta
        self.mobility, self.ecrit, self.nu = mobility, ecrit, nu
        self._build_continuity()
        self.psi = None
        self.phin = np.zeros((self.nx, self.ny))
        self.history: list[int] = []
        self.extrapolate = extrapolate
        self.splits = 0
        self.VB = None                 # body bias of the last converged point
        self._depth = 0
        self._recent: list = []
        self.thermal = self.T_map = self.heat = self._T_edge = None
        self._heating = False
        if self_heating:
            from ..heat import Thermal
            self.thermal = Thermal(self, **(heat_options or {}))
            self.T_map = np.full((self.nx, self.ny - self.j0), self.T)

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
        # Dirichlet nodes for electrons: n+ source and drain contacts on the side walls, substrate row
        src, drn = s.wall_contacts()
        dm = np.zeros((nx, ny), bool)
        dm[0, src] = True; dm[-1, drn] = True; dm[:, -1] = True
        s._ndir = dm.ravel()
        s._si_nodes = np.zeros((nx, ny), bool); s._si_nodes[:, j0:] = True
        s._si_flat = s._si_nodes.ravel()
        # edges leaving the source and drain columns, for the terminal currents
        # terminal currents: net flux through every edge with exactly one end on the contact
        s._contact_edges = {}
        for name, nodes in (("source", idx(0, src)), ("drain", idx(nx - 1, drn)), ("body", idx(I, ny - 1))):
            ina, inb = np.isin(s._ea, nodes), np.isin(s._eb, nodes)
            s._contact_edges[name] = (np.where(ina & ~inb)[0], np.where(inb & ~ina)[0])

    # ------------------------------------------------------------------ edge mobility
    def _temperature_factors(self):
        """(mobility factor, v_sat factor) relative to 300 K; both 1 at 300 K. With self-heating, arrays
        with the values of every edge."""
        T = self.T if self._T_edge is None else self._T_edge
        if self._T_edge is None and T == 300.0:
            return 1.0, 1.0
        f = lambda T: 2.4e7 / (1 + 0.8 * np.exp(T / 600.0))
        return (T / 300.0) ** -1.5, f(T) / f(300.0)

    def _low_field_mobility(self):
        """Low-field mobility per edge: mu0, or Caughey-Thomas at the edge's total doping."""
        kT_mu = self._temperature_factors()[0]
        if self.mobility in ("constant", "field"):
            return np.full(self._ea.size, self.mu0) * kT_mu
        if not hasattr(self, "_mu_ct"):
            from ..materials import mobility_ct
            total = self.dtot.ravel()                    # N_D + N_A from the doping profiles
            self._mu_ct = mobility_ct(0.5 * (total[self._ea] + total[self._eb]), self.carrier)
        return self._mu_ct * kT_mu

    def perpendicular_field(self, psi=None):
        """|E_y| (V/cm) on every silicon node: one-sided at the interface, central inside."""
        psi = self.psi if psi is None else psi
        j0 = self.j0
        E = np.zeros((self.nx, self.ny))
        E[:, j0:] = np.abs(np.gradient(psi[:, j0:], self.y[j0:], axis=1))
        return E

    def _driving_force(self, phin_flat):
        """Slope of phi_n along every edge (V/cm) for the velocity saturation. On the lateral edges
        it is averaged with the two edges upstream (where the electrons come from), weights
        3/4, 1/2, -1/4: second-order accurate, and exactly zero for a node-to-node zigzag. With the
        slope of the edge alone, mu ~ v_sat / F fixes only a mean of the densities at its two ends in
        saturation, so the steep rise at the drain junction launched a zigzag of n and v into the
        channel."""
        g = (phin_flat[self._eb] - phin_flat[self._ea]) / self._eh
        G = g[: self._n_xedges].reshape(self.nx - 1, -1)
        if G.shape[0] < 3:
            return g
        left = np.vstack([G[:1], G[:1], G])               # left[2 + i] = G[i]
        right = np.vstack([G, G[-1:], G[-1:]])
        up = np.where(G >= 0, 0.75 * G + 0.5 * left[1:-1] - 0.25 * left[:-2],
                      0.75 * G + 0.5 * right[1:-1] - 0.25 * right[2:])
        g[: self._n_xedges] = np.where(up * G > 0, up, 0.0).ravel()
        return g

    def _edge_mobility(self, phin_flat, psi=None):
        mu = self._low_field_mobility().copy()
        if self.trap_mu is not None:                             # scattering by the traps of an aged device
            from ..aging import DEPTH_IT
            f = 0.5 * (self.trap_mu[1:] + self.trap_mu[:-1])[:, None] * np.exp(-(self.y[self.j0:]
                                                                               - self.y[self.j0]) / DEPTH_IT)
            mu[: self._n_xedges] /= 1 + f.ravel()
        if self.mobility in ("field", "full") and psi is not None:
            E = self.perpendicular_field(psi).ravel()
            nx_edges = self._n_xedges
            eperp = 0.5 * (E[self._ea[:nx_edges]] + E[self._eb[:nx_edges]])
            mu[:nx_edges] = mu[:nx_edges] / (1 + (eperp / self.ecrit) ** self.nu)
        if self.vsat is None:
            return mu
        vsat = self.vsat * self._temperature_factors()[1]
        F = np.abs(self._driving_force(phin_flat))
        return mu / (1 + (mu * F / vsat) ** self.beta) ** (1 / self.beta)

    def _edge_currents(self, psi_flat, n_flat, mu):
        """Scharfetter-Gummel current density on every edge, a -> b (A/cm^2)."""
        d = (psi_flat[self._eb] - psi_flat[self._ea]) / self.vt
        g = Q * mu * self.vt / self._eh
        return g * (n_flat[self._eb] * bernoulli(d) - n_flat[self._ea] * bernoulli(-d))

    # ------------------------------------------------------------------ continuity solve
    def _solve_continuity(self, psi, VDS, mu):
        s = self
        N = s.nx * s.ny
        pf = psi.ravel()
        d = (pf[s._eb] - pf[s._ea]) / s.vt
        g = mu * s.vt / s._eh * s._ew             # q cancels
        Bp, Bm = bernoulli(d), bernoulli(-d)
        a, b = s._ea, s._eb
        # net current out of node a: sum_b g (n_b B(d) - n_a B(-d)) = 0 ; and the mirror for b
        rows = np.concatenate([a, a, b, b])
        cols = np.concatenate([b, a, a, b])
        vals = np.concatenate([g * Bp, -g * Bm, g * Bm, -g * Bp])
        A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
        # Dirichlet rows (contacts) and dummy rows for oxide nodes
        fix = s._ndir | ~s._si_flat
        phin_c = s.contact_phi(VDS)
        nval = np.where(s._si_flat, s.ni * np.exp((pf - phin_c.ravel()) / s.vt), 1.0)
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
    STALL_START = 150          # Gummel iterations before the stall test may end the loop
    STALL_WINDOW = 20          # iterations over which the drain current must stay constant
    STALL_REL = 1e-7           # relative spread of the drain current in that window
    STALL_STEP = 5e-3          # largest phi_n update (V) still accepted as a stall
    NOISE_FLOOR = 1e-10        # A/cm (1e-8 uA/um): below it the drain current is numerical noise
    NOISE_START = 10           # Gummel iterations before the noise-floor test may end the loop
    NOISE_WINDOW = 5           # iterations the current must stay below the floor
    NOISE_DPSI = 1e-9          # V: the potential has stopped changing

    def _gummel(self, VG, VDS, phin, psi, tol, maxit, damp):
        """Gummel iteration until max |d phi_n| < tol. A point also counts as converged when the
        update has stalled at a small amplitude (< STALL_STEP) while the drain current is constant
        to STALL_REL over STALL_WINDOW iterations: this happens where n is tiny (e.g. ~1e3 cm^-3 in
        a reverse-biased junction next to heavy p doping), so phi_n = psi - V_T ln(n/n_i) is
        numerically noisy there although it carries no current.

        Deep in the off state the drain current itself falls below the numerical floor
        (NOISE_FLOOR): it is then noise, with a continuity error of order 100 %, and neither test
        can pass. Most of the body then holds almost no electrons (n << 1e-20 cm^-3 under a
        reverse-biased drain or an accumulated surface, down to the 1e-30 clamp), where
        phi_n = psi - V_T ln(n/n_i) jumps by volts from one iteration to the next although those
        nodes carry neither current nor charge; the point would run to maxit and be split again
        and again. The potential, set by the doping and the holes, has converged long before
        (to ~1e-14 V). Such a point is accepted once psi has stopped changing (< NOISE_DPSI) and
        |I_D| has stayed below the floor for NOISE_WINDOW iterations (after NOISE_START):
        ``below_floor`` is set and the current is reported as it stands. Extraction leaves these
        points out (their continuity error is far above CONT_ERR_WARN)."""
        s = self
        it, step, n = 0, np.inf, None
        s.stalled = s.below_floor = False
        currents: list[float] = []
        quiet: list[float] = []
        for it in range(maxit):  # noqa: B007
            psi_prev = psi
            dlam = 0.0
            if s.quantum and psi is not None:
                dlam = s.update_quantum(psi, phin)
            psi = s._solve(VG, VDS, phin, psi)
            dpsi = np.inf if psi_prev is None else float(np.max(np.abs(psi - psi_prev)))
            mu = s._edge_mobility(phin.ravel(), psi)
            n = s._solve_continuity(psi + s.lam_n, VDS, mu)
            new = psi + s.lam_n - s.vt * np.log(n / s.ni)
            new[~s._si_nodes] = 0.0
            dphi = new - phin
            step = np.max(np.abs(dphi[s._si_nodes]))
            if s.quantum:                    # lam was taken at the previous psi: both must have settled
                step = max(step, dlam, dpsi)
            dphi = np.clip(dphi, -0.1, 0.1)
            phin = phin + (damp if step > 10 * tol else 1.0) * dphi
            if LOG.isEnabledFor(logging.DEBUG):
                event(LOG, logging.DEBUG, "gummel_iter", iter=it + 1, vgs=round(VG, 6), vds=round(VDS, 6),
                      dphin_max_V=float(f"{step:.3e}"))
            if step < tol:
                break
            if it + 1 >= s.NOISE_START and dpsi < s.NOISE_DPSI:
                quiet = (quiet + [abs(s._current(psi, n, mu))])[-s.NOISE_WINDOW:]
                if len(quiet) == s.NOISE_WINDOW and max(quiet) < s.NOISE_FLOOR:
                    s.below_floor = True
                    event(LOG, logging.INFO, "gummel_noise_floor", vgs=round(VG, 6), vds=round(VDS, 6),
                          iter=it + 1, dpsi_V=float(f"{dpsi:.2e}"), dphin_max_V=float(f"{step:.3e}"),
                          id_A_cm=float(f"{quiet[-1]:.3g}"))
                    return psi, phin, n, it + 1, True
            else:
                quiet = []
            if it + 1 >= s.STALL_START and step < s.STALL_STEP:
                currents = (currents + [s._current(psi, n, mu)])[-s.STALL_WINDOW:]
                if len(currents) == s.STALL_WINDOW:
                    i_mean = abs(np.mean(currents))
                    if i_mean > 0 and (max(currents) - min(currents)) <= s.STALL_REL * i_mean:
                        s.stalled = True
                        event(LOG, logging.INFO, "gummel_stalled", vgs=round(VG, 6), vds=round(VDS, 6),
                              iter=it + 1, dphin_max_V=float(f"{step:.3e}"),
                              id_rel_spread=float(f"{(max(currents) - min(currents)) / i_mean:.2e}"))
                        return psi, phin, n, it + 1, True
            else:
                currents = []
        return psi, phin, n, it + 1, step < tol

    def _guess(self, VG, VDS):
        """Initial (psi, phin): linear extrapolation along the sweep when the last two points allow it."""
        s = self
        h = s._recent
        if s.extrapolate and len(h) == 2:
            (g0, d0, p0, f0), (g1, d1, p1, f1) = h
            same_vds = abs(VDS - d1) < 1e-12 and abs(d1 - d0) < 1e-12 and abs(g1 - g0) > 1e-12
            same_vg = abs(VG - g1) < 1e-12 and abs(g1 - g0) < 1e-12 and abs(d1 - d0) > 1e-12
            if same_vds or same_vg:
                t = (VG - g1) / (g1 - g0) if same_vds else (VDS - d1) / (d1 - d0)
                if 0 < t <= 2.0:
                    return p1 + t * (p1 - p0), f1 + t * (f1 - f0)
        return s.psi, s.phin.copy()

    def solve_dd(self, VG: float, VDS: float, tol: float = 1e-6, maxit: int = 300, damp: float = 1.0,
                 max_split: int = 4, VBS: float | None = None):
        """Self-consistent drift-diffusion solution at (VG, VDS), source grounded. Reuses (or
        extrapolates) the last solutions as the initial guess; splits the bias step if the point
        does not converge.

        VBS  body-source voltage (V); None keeps the present body potential ``vb`` (default 0).
             Negative VBS reverse-biases the source/drain junctions and raises V_t (body effect).
        """
        s = self
        if s.thermal is not None and not s._heating:
            return s._solve_heated(VG, VDS, tol=tol, maxit=maxit, damp=damp, max_split=max_split, VBS=VBS)
        t0 = time.perf_counter()
        splits0 = s.splits
        VB = s.vb if VBS is None else float(VBS)
        vb_prev = s.VB if s.VB is not None else VB
        if VB != vb_prev:
            s._recent = []                    # no extrapolation across a change of body bias
        s.vb = VB
        if s.psi is None:  # first call: source/drain split of the quasi-Fermi level as the guess
            s.phin = np.where(s.X > 0.5 * (s.xs + s.xd), VDS, 0.0)
            event(LOG, logging.INFO, "device", L_nm=round(s.L * 1e7, 4), tox_nm=round(s.tox * 1e7, 4),
                  Na_cm3=float(f"{s.Na:.4g}"), xj_nm=round(s.xj * 1e7, 4), T_K=s.T, phi_m_eV=round(s.phi_m_real, 4),
                  type=f"{s.polarity}-MOSFET",
                  mobility=s.mobility, mu0=s.mu0, vsat="none" if s.vsat is None else float(f"{s.vsat:.4g}"),
                  grid=f"{s.nx}x{s.ny}", nodes=s.nx * s.ny)
        psi0, phin0 = s._guess(VG, VDS)
        psi, phin, n, its, ok = s._gummel(VG, VDS, phin0, psi0, tol, maxit, damp)
        if not ok and psi0 is not None and s.psi is not None and max_split > 0 and hasattr(s, "VG"):
            # adaptive bias stepping: go half way from the last converged point, then on to the target
            g_mid, d_mid, b_mid = 0.5 * (s.VG + VG), 0.5 * (s.VDS + VDS), 0.5 * (vb_prev + VB)
            s.splits += 1
            event(LOG, logging.WARNING, "bias_split", vgs=round(VG, 6), vds=round(VDS, 6), gummel=its,
                  mid_vgs=round(g_mid, 6), mid_vds=round(d_mid, 6), depth=s._depth + 1)
            s._depth += 1
            try:
                s.solve_dd(g_mid, d_mid, tol, maxit, damp, max_split - 1, VBS=b_mid)
            finally:
                s._depth -= 1
                s.vb = VB
            psi, phin, n, its2, ok = s._gummel(VG, VDS, s.phin.copy(), s.psi, tol, maxit, damp)
            its += its2
        s.psi, s.phin, s.n = psi, phin, n
        s.VG, s.VDS, s.VB = VG, VDS, VB
        s._mu = s._edge_mobility(phin.ravel(), psi)
        s.history.append(its)
        s.converged = ok
        s._recent = (s._recent + [(VG, VDS, psi.copy(), phin.copy())])[-2:]
        if s._depth == 0 and not s._heating:  # one event per requested bias point
            s._log_point(its, s.splits - splits0, t0)
        return psi

    def _log_point(self, its, nsplit, t0, **extra):
        s = self
        i_d = s.drain_current()
        cerr = s.continuity_error()
        level = (logging.ERROR if not s.converged else
                 logging.WARNING if nsplit or cerr > s.CONT_ERR_WARN else logging.INFO)
        event(LOG, level, "bias_point", vgs=round(s.VG, 6), vds=round(s.VDS, 6), vbs=round(s.VB, 6),
              id_A_cm=float(f"{i_d:.6g}"), id_uA_um=float(f"{i_d * 1e2:.6g}"),
              qg_C_cm=float(f"{s.gate_charge():.6g}"), gummel=its,
              converged=bool(s.converged), stalled=bool(getattr(s, "stalled", False)),
              below_floor=bool(getattr(s, "below_floor", False)), splits=nsplit,
              cont_err=float(f"{cerr:.3g}"), **extra,
              time_s=round(time.perf_counter() - t0, 3))

    # ------------------------------------------------------------------ self-heating
    HEAT_TOL = 1e-3            # K: largest change of the temperature map accepted as steady
    HEAT_MAXIT = 25

    def _use_temperature(self, T):
        s = self
        s.T_map = T
        flat = np.full((s.nx, s.ny), s.thermal.T0)
        flat[:, s.j0:] = T
        flat = flat.ravel()
        s._T_edge = 0.5 * (flat[s._ea] + flat[s._eb])
        s.set_temperature(s.thermal.mean(T, s.thermal.src))

    def _solve_heated(self, VG, VDS, **kw):
        """Electrical and thermal solution in turn until the temperature is steady. The map moves by w times
        its change, w from the last two changes (secant): the current falls when the device heats, so the plain
        iteration overshoots."""
        from ..heat import joule_heat
        s = self
        t0, splits0, recent, its = time.perf_counter(), s.splits, s._recent, 0
        T, w, last = s.T_map, 1.0, None
        s._heating = True
        try:
            for k in range(s.HEAT_MAXIT):  # noqa: B007
                s._use_temperature(T)
                s.solve_dd(VG, VDS, **kw)
                its += s.history.pop()
                s.heat = joule_heat(s)
                d = s.thermal.solve(s.heat, T) - T
                at = np.unravel_index(int(np.argmax(np.abs(d))), d.shape)
                if abs(d[at]) < s.HEAT_TOL:
                    break
                if last is not None and abs(T[at] - last[0][at]) > 1e-9:
                    m = (d[at] - last[1][at]) / (T[at] - last[0][at])          # slope of the change, < 0
                    w = float(np.clip(-1.0 / m, 0.2, 1.5)) if m < 0 else 0.5
                last = (T, d)
                T = T + w * d
            else:
                s.converged = False
        finally:
            s._heating = False
        s.history.append(its)
        s._recent = (recent + [(VG, VDS, s.psi.copy(), s.phin.copy())])[-2:]
        s._log_point(its, s.splits - splits0, t0, heat_iter=k + 1, t_peak_K=round(float(s.T_map.max()), 3),
                     t_source_K=round(s.T, 3))
        return s.psi

    # ------------------------------------------------------------------ terminal quantities
    def _current(self, psi, n, mu, at: str = "source") -> float:
        """Terminal current (A/cm) for a given potential, electron density and edge mobility."""
        s = self
        Jab = s._edge_currents((psi + s.lam_n).ravel(), n.ravel(), mu) * s._ew
        out_, in_ = s._contact_edges[at]
        flow_in = np.sum(Jab[in_]) - np.sum(Jab[out_])
        return float(flow_in if at == "source" else -flow_in)

    def drain_current(self, at: str = "source") -> float:
        """Drain current per cm of width (A/cm), from the net edge currents at the source (or drain)
        contact. ``at="body"`` gives the electron current into the substrate contact (body current,
        same sign convention; ~0 without generation)."""
        return self._current(self.psi, self.n, self._mu, at)

    def current_depth(self, x: float | None = None) -> dict:
        """Where the drain current flows in depth, on the vertical line through ``x`` (default the
        channel centre): the electron current per row (A/cm, x-edges of that column), its
        current-weighted mean depth ``y_mean`` and the depth of its maximum ``y_peak`` (cm, from
        the silicon surface). In the off state this is the depth of the leakage path."""
        s = self
        x = 0.5 * (s.xs + s.xd) if x is None else x
        i = int(np.clip(np.searchsorted(s.x, x) - 1, 0, s.nx - 2))       # edge column i -- i+1
        ncol = s.ny - s.j0
        k = np.arange(i * ncol, (i + 1) * ncol)                         # x-edges of column i, rows j0..
        J = s._edge_currents((s.psi + s.lam_n).ravel(), s.n.ravel(), s._mu)[k] * s._ew[k]
        y = s.y[s.j0:] - s.y[s.j0]
        J = J * (1.0 if J.sum() >= 0 else -1.0)                         # along the net flow
        Ipos = np.maximum(J, 0.0)
        tot = float(Ipos.sum())
        y_mean = float(np.sum(y * Ipos) / tot) if tot > 0 else float("nan")
        return dict(y=y, current=J, y_mean=y_mean, y_peak=float(y[int(np.argmax(J))]),
                    x=float(0.5 * (s.x[i] + s.x[i + 1])))

    def current_density(self) -> tuple[np.ndarray, np.ndarray]:
        """Electron current density at the nodes, (J_x, J_y) in A/cm^2 (conventional current; zero
        in the oxide): the Scharfetter-Gummel current of each edge, averaged over the edges on
        either side of a node. Positive J_x flows towards +x (drain to source current is
        negative in an n-MOSFET in the on state)."""
        s = self
        ns = s.ny - s.j0
        je = s._edge_currents((s.psi + s.lam_n).ravel(), s.n.ravel(), s._mu)
        jx_e = je[: s._n_xedges].reshape(s.nx - 1, ns)
        jy_e = je[s._n_xedges:].reshape(s.nx, ns - 1)
        jx = np.zeros((s.nx, s.ny)); jy = np.zeros((s.nx, s.ny))
        jx[0, s.j0:], jx[-1, s.j0:] = jx_e[0], jx_e[-1]
        jx[1:-1, s.j0:] = 0.5 * (jx_e[:-1] + jx_e[1:])
        jy[:, s.j0], jy[:, -1] = jy_e[:, 0], jy_e[:, -1]
        jy[:, s.j0 + 1:-1] = 0.5 * (jy_e[:, :-1] + jy_e[:, 1:])
        return jx, jy

    def hole_density(self) -> np.ndarray:
        """Hole density (cm^-3) in the silicon, holes in equilibrium with the body contact
        (phi_p = V_B): p = n_i exp((V_B - psi) / V_t); zero in the oxide."""
        s = self
        vb = s.VB if s.VB is not None else s.vb
        return np.where(s.si, s.ni * np.exp(np.clip((vb - s.psi + s.lam_p) / s.vt, -700, 700)), 0.0)

    def continuity_error(self) -> float:
        """Relative current-continuity error |I_source - I_drain| / max(|I_source|, |I_drain|).

        With no recombination the source and drain currents must be equal; the mismatch measures
        how well the discrete continuity equation is satisfied (a numerical-accuracy indicator).
        It is ~1e-10 in strong inversion and grows in deep subthreshold, where the current reaches
        the numerical floor of the Gummel iteration (on the default device above 1 % for
        I_D below ~1e-7 uA/um); points above ``CONT_ERR_WARN`` are logged as warnings.
        """
        i_s, i_d = self.drain_current("source"), self.drain_current("drain")
        scale = max(abs(i_s), abs(i_d))
        return abs(i_s - i_d) / scale if scale > 0 else 0.0

    def gate_charge(self) -> float:
        """Charge on the gate electrode Q_G (C per cm of width), from Gauss's law.

        The finite-volume operator gives the displacement flux leaving each gate node through
        the oxide, so Q_G = -sum (A psi) over the gate boundary nodes (no charge in the oxide).
        Includes the overlap regions over source and drain (overlap capacitance).
        """
        s = self
        gate = (s.x >= s.xs - s.ov) & (s.x <= s.xd + s.ov)
        flux = (s.A @ s.psi.ravel()).reshape(s.nx, s.ny)
        return float(-np.sum(flux[gate, 0]))

    def drain_charge(self) -> float:
        """Intrinsic drain charge Q_D (C per cm of width) by the Ward-Dutton partition: the channel
        electrons weighted by their position, (x - x_s)/(x_d - x_s), between the junctions.
        In a long channel Q_D = Q_inv/2 in the linear region and 2/5 Q_inv in saturation."""
        s = self
        ch = (s.x >= s.xs) & (s.x <= s.xd)
        w = (s.x[ch] - s.xs) / (s.xd - s.xs)
        col = np.trapezoid(s.n[ch][:, s.j0:], s.y[s.j0:], axis=1)          # electrons per cm^2 at each x
        return float(-Q * np.trapezoid(w * col, s.x[ch]))

    def small_signal(self, dv: float = 0.01) -> dict:
        """Quasi-static small-signal parameters at the present bias, by finite differences.

        Conductances (S/cm): gm = dI_D/dV_G, gds = dI_D/dV_D, gmb = dI_D/dV_B.
        Capacitances (F/cm), with the source as reference: C_ij = -dQ_i/dV_j (i != j),
        C_ii = dQ_i/dV_i; gate row from Q_G (Gauss's law at the gate), drain row from the
        Ward-Dutton drain charge. C_gs = C_gg - C_gd - C_gb. Valid below ~f_T (quasi-static).
        The device is left solved at the original bias.
        """
        s = self
        vg, vd, vb = s.VG, s.VDS, s.vb
        base = dict(i=s.drain_current(), qg=s.gate_charge(), qd=s.drain_charge())
        d = {}
        for name, (g, dd, b) in dict(g=(dv, 0, 0), d=(0, dv, 0), b=(0, 0, dv)).items():
            vals = []
            for sign in (+1, -1):
                s.solve_dd(vg + sign * g, max(vd + sign * dd, 0.0), VBS=vb + sign * b)
                vals.append((s.drain_current(), s.gate_charge(), s.drain_charge(), s.VDS))
            step = (vals[0][3] - vals[1][3]) if name == "d" else 2 * dv
            d[name] = [(vals[0][k] - vals[1][k]) / step for k in range(3)]
        s.solve_dd(vg, vd, VBS=vb)
        di = {k: v[0] for k, v in d.items()}
        dqg = {k: v[1] for k, v in d.items()}
        dqd = {k: v[2] for k, v in d.items()}
        cgg, cgd, cgb = dqg["g"], -dqg["d"], -dqg["b"]
        return dict(gm=di["g"], gds=di["d"], gmb=di["b"], cgg=cgg, cgd=cgd, cgb=cgb, cgs=cgg - cgd - cgb,
                    cdg=-dqd["g"], cdd=dqd["d"], cdb=-dqd["b"], id=base["i"], qg=base["qg"], qd=base["qd"])

    def channel_profile(self) -> dict:
        """Quantities along the channel (x) at the present bias, as arrays over the x grid:

        x_nm        position (nm); source/drain junctions at xs, xd
        psi_s       surface potential (V)
        Ec_eV       conduction-band edge at the surface relative to the source Fermi level
                    (eV), E_c = E_g/2 - psi_s (intrinsic level at midgap)
        phin_s      electron quasi-Fermi potential at the surface (V)
        Ex          lateral electric field at the surface, -d psi_s / dx (V/cm)
        N           electron sheet density through the silicon depth (cm^-2)
        v           average electron velocity I_D / (q N) (cm/s)
        mu_s        electron mobility along the surface (cm^2/V s), including field effects
        yc_nm       depth of the electron centroid below the interface (nm)

        and scalars: qg (gate charge, fC/um), id_A_cm, x_top_nm (barrier top = maximum of E_c in the channel), Ec_top_eV
        (barrier height), N_top, v_inj (velocity at the barrier top, the injection velocity),
        Ex_peak and x_peak_nm (largest |E_x| in the channel), v_max (largest v in the channel).
        """
        s = self
        j0 = s.j0
        x = s.x
        psi_s, phin_s = s.psi[:, j0], s.phin[:, j0]
        n = s.n[:, j0:]
        y = s.y[j0:]
        N = np.trapezoid(n, y, axis=1)
        yc = np.trapezoid(n * y[None, :], y, axis=1) / np.maximum(N, 1e-300)
        i_d = s.drain_current()
        v = i_d / (Q * np.maximum(N, 1e-300))
        Ex = -np.gradient(psi_s, x)
        # surface mobility: x-edges of the interface row, interpolated to the nodes
        ny_si = s.ny - j0
        mu_edge = s._mu[: s._n_xedges].reshape(s.nx - 1, ny_si)[:, 0]
        xm = 0.5 * (x[:-1] + x[1:])
        mu_s = np.interp(x, xm, mu_edge)
        Ec = s.eg / 2 - psi_s
        ch = (x >= s.xs) & (x <= s.xd)
        k_top = np.where(ch)[0][np.argmax(Ec[ch])]
        k_pk = np.where(ch)[0][np.argmax(np.abs(Ex[ch]))]
        return dict(qg=s.gate_charge() * 1e11, x_nm=x * 1e7, psi_s=psi_s, Ec_eV=Ec, phin_s=phin_s, Ex=Ex,
                    N=N, v=v, mu_s=mu_s, yc_nm=yc * 1e7, id_A_cm=i_d,
                    x_top_nm=x[k_top] * 1e7, Ec_top_eV=float(Ec[k_top]),
                    N_top=float(N[k_top]), v_inj=float(v[k_top]), Ex_peak=float(abs(Ex[k_pk])),
                    x_peak_nm=x[k_pk] * 1e7, v_max=float(v[ch].max()))

    def effective_mobility(self) -> dict:
        """Effective mobility and effective field at mid-channel (use a small V_DS, linear region).

        mu_eff = I_D L / (q N_inv V_DS)                       (cm^2/V s)
        E_eff  = (Q_dep + eta Q_inv) / eps_Si = E_s - (1 - eta) q N_inv / eps_Si   (V/cm)

        with eta = 1/2 for electrons and 1/3 for holes (the universal-mobility definitions).

        The surface field E_s comes from the oxide field by Gauss's law (eps_ox E_ox = eps_Si E_s;
        the oxide holds no charge, so E_ox is exact), so Q_dep = eps_Si E_s - q N_inv includes
        any body bias. Returns dict(e_eff, mu_eff, n_inv, q_dep) with charges in C/cm^2.
        """
        s = self
        i = int(np.argmin(np.abs(s.x - 0.5 * (s.xs + s.xd))))
        j0 = s.j0
        # pure-oxide segment (the edge on the interface uses a mixed permittivity)
        e_ox = (s.psi[i, j0 - 2] - s.psi[i, j0 - 1]) / (s.y[j0 - 1] - s.y[j0 - 2])
        e_s = s.kd * EPS0 * e_ox / EPS_SI
        n_inv = float(np.trapezoid(s.n[i, j0:], s.y[j0:]))
        q_inv = Q * n_inv
        mu = s.drain_current() * s.L / (q_inv * s.VDS) if s.VDS > 0 and n_inv > 0 else float("nan")
        return dict(e_eff=float(e_s - (1 - s.eta) * q_inv / EPS_SI), mu_eff=float(mu), n_inv=n_inv,
                    q_dep=float(EPS_SI * e_s - q_inv))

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
