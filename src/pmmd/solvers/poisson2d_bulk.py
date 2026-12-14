"""2D nonlinear Poisson solver for a planar bulk n-MOSFET cross-section (lengths in cm).

Finite-volume discretisation on a non-uniform tensor grid with face-averaged
permittivity, so displacement continuity at Si/SiO2 holds by construction.
Electron quasi-Fermi level is tied to the source before the barrier top and to
the drain after it; the barrier position is iterated in an outer loop.
Used for DIBL, threshold roll-off and the natural-length comparison (book Ch. 19-20).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..constants import CHI_SI, EG_SI_300, EPS0, EPS_SI, KB_EV, NI_SI_300, Q
from ..doping import SourceDrain, Uniform, bind, sum_species

VT = KB_EV * 300.0          # 300 K values, kept for backward compatibility
NI = NI_SI_300


def silicon_at(T: float):
    """(V_T, n_i, E_g) of silicon at temperature T (K).

    At 300 K this returns exactly (kT/q, 1e10 cm^-3, 1.12 eV), the values used throughout
    the package; at other temperatures n_i(T) follows pmmd.materials.ni_si and E_g changes
    by the Varshni shift E_g(T) - E_g(300).
    """
    if T == 300.0:
        return VT, NI, EG_SI_300
    from ..materials import eg_si, ni_si
    return KB_EV * T, float(ni_si(T)), EG_SI_300 + float(eg_si(T) - eg_si(300.0))


def _grid(segs):
    pts = [segs[0][0]]
    for a, b, h in segs:
        n = max(1, int(round((b - a) / h)))
        pts += list(np.linspace(a, b, n + 1)[1:])
    return np.array(pts)


class MOS2D:
    """Planar n-MOSFET: gate length L, oxide tox (relative permittivity kdiel), body Na,
    Gaussian-edged n+ source/drain of depth xj and doping Nsd. Potentials are referenced
    to the intrinsic level with the source quasi-Fermi level at 0.

    T      lattice temperature (K); sets V_T, n_i and E_g (default 300)
    phi_m  gate work function (eV); default None = n+ polysilicon (phi_m = chi_Si = 4.05 eV).
           The gate boundary potential is V_G - (phi_m - chi - E_g/2), so a larger phi_m
           shifts V_t up one-for-one (metal-gate V_t tuning).
    """

    def __init__(self, L=45e-7, tox=2e-7, Na=1e18, Nsd=1e20, xj=20e-7, lsd=40e-7, ov=3e-7,
                 depth=120e-7, sig=3e-7, kdiel=3.9, ny_ox=6, hc=None, T=300.0, phi_m=None,
                 body_type="p", doping=None):
        s = self
        if not sig > 0:
            raise ValueError(f"source/drain edge width sigma must be > 0, got {sig}")
        if lsd < 15e-7:
            raise ValueError(f"source/drain length lsd must be at least 15 nm, got {lsd * 1e7:g} nm")
        if not -L / 2 < ov < lsd:
            raise ValueError(f"gate overlap ov must be between -L/2 and lsd, got {ov * 1e7:g} nm")
        s.T = float(T)
        s.vt, s.ni, s.eg = silicon_at(s.T)
        s.phi_m = CHI_SI if phi_m is None else float(phi_m)
        s.vb = 0.0                     # body (substrate) potential; holes follow phi_p = vb
        s.L, s.tox, s.Na, s.kd, s.xj = L, tox, Na, kdiel, xj
        s.xs, s.xd = lsd, lsd + L
        if hc is None:
            hc = 0.5e-7 if L < 100e-7 else 1e-7
        s.x = _grid([(0, s.xs - 10e-7, 2e-7), (s.xs - 10e-7, s.xd + 10e-7, hc), (s.xd + 10e-7, s.xd + lsd, 2e-7)])
        ys = _grid([(0, 5e-7, 0.25e-7), (5e-7, 30e-7, 1e-7), (30e-7, depth, 4e-7)])
        s.y = np.concatenate([np.linspace(-tox, 0, ny_ox), ys[1:]])
        s.X, s.Y = np.meshgrid(s.x, s.y, indexing="ij")
        s.si = s.Y > -1e-12
        # doping: uniform body + n+ source/drain + any extra profiles (pmmd.doping)

        s.body_type, s.Nsd, s.sig, s.depth = body_type, Nsd, sig, depth
        s.doping = [Uniform(body_type, Na), SourceDrain("n", Nsd, s.xs, s.xd, xj, sig)] + bind(doping or [], s.xs, s.xd)
        s.nd, s.na = sum_species(s.doping, s.X, s.Y)
        s.net = s.nd - s.na
        s.dtot = s.net + 2 * s.na                     # N_D + N_A (doping-dependent mobility)
        ed = kdiel * EPS0
        s.eps = np.where(s.Y > 1e-12, EPS_SI, np.where(s.Y < -1e-12, ed, 0.5 * (EPS_SI + ed)))
        s.ov = ov
        s.nx, s.ny = len(s.x), len(s.y)
        s._build()

    def _build(self):
        s = self
        x, y, nx, ny = s.x, s.y, s.nx, s.ny
        idx = lambda i, j: i * ny + j
        hx, hy = np.diff(x), np.diff(y)
        wx = np.zeros(nx); wx[:-1] += hx / 2; wx[1:] += hx / 2
        wy = np.zeros(ny); wy[:-1] += hy / 2; wy[1:] += hy / 2
        ex = 0.5 * (s.eps[:-1, :] + s.eps[1:, :]); ey = 0.5 * (s.eps[:, :-1] + s.eps[:, 1:])
        I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        rows, cols, vals = [], [], []
        for c, a, b in [(ex * wy[None, :] / hx[:, None], idx(I[:-1], J[:-1]), idx(I[1:], J[1:])),
                        (ey * wx[:, None] / hy[None, :], idx(I[:, :-1], J[:, :-1]), idx(I[:, 1:], J[:, 1:]))]:
            c, a, b = c.ravel(), a.ravel(), b.ravel()
            rows += [a, b, a, b]; cols += [b, a, a, b]; vals += [c, c, -c, -c]
        s.A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                            shape=(nx * ny, nx * ny))
        vf = np.where(s.Y > 1e-12, 1.0, 0.0)
        j0 = int(np.argmin(np.abs(y))); s.j0 = j0
        vf[:, j0] = (y[j0 + 1] - y[j0]) / 2 / wy[j0]
        s.vol = wx[:, None] * wy[None, :] * vf

    @property
    def gate_length(self) -> float:
        """Length of the gate electrode (cm): L + 2 ov (ov < 0: underlapped gate)."""
        return self.L + 2 * self.ov

    def metallurgical_length(self) -> float:
        """Distance (cm) between the source and drain metallurgical junctions (net doping = 0)
        along the silicon surface. Shorter than L by the graded n+ tails, about
        2 sigma erfcinv(2 N_A / N_sd) for the default profiles."""
        net = self.net[:, self.j0]
        sign = np.sign(net)
        cross = np.where(sign[:-1] * sign[1:] < 0)[0]
        if len(cross) < 2:
            return float("nan")
        x = self.x
        xj = [x[k] - net[k] * (x[k + 1] - x[k]) / (net[k + 1] - net[k]) for k in (cross[0], cross[-1])]
        return float(xj[1] - xj[0])

    def _eq(self, net, phi):
        return phi + self.vt * np.arcsinh(net / (2 * self.ni))

    def wall_contacts(self):
        """Row indices of the source (x = 0) and drain (x = end) contacts: the n+ silicon nodes
        of each side wall. The p-type wall below the junctions is a zero-flux (Neumann)
        boundary; the body contact is the substrate row at the bottom."""
        si = self.y > -1e-12
        return (np.where(si & (self.net[0, :] > 0))[0], np.where(si & (self.net[-1, :] > 0))[0])

    def contact_phi(self, VDS):
        """Quasi-Fermi potential of the boundary contact nodes (V): n+ source 0, n+ drain VDS,
        and the p-type substrate row at the body potential ``vb``."""
        s = self
        phi = np.full((s.nx, s.ny), float(s.vb))
        ntype = s.net > 0
        phi[0, :] = np.where(ntype[0, :], 0.0, s.vb)
        phi[-1, :] = np.where(ntype[-1, :], VDS, s.vb)
        phi[:, -1] = s.vb
        return phi

    def _solve(self, VG, VDS, phin, psi0, tol=1e-9, maxit=80):
        s = self
        nx, ny = s.nx, s.ny
        dmask = np.zeros((nx, ny), bool); dval = np.zeros((nx, ny))
        gate = (s.x >= s.xs - s.ov) & (s.x <= s.xd + s.ov)
        dmask[gate, 0] = True; dval[gate, 0] = VG - (s.phi_m - CHI_SI - s.eg / 2)
        cphi = s.contact_phi(VDS)
        src, drn = s.wall_contacts()                  # n+ part of the side walls only
        dmask[0, src] = True; dval[0, src] = s._eq(s.net[0, src], cphi[0, src])
        dmask[-1, drn] = True; dval[-1, drn] = s._eq(s.net[-1, drn], cphi[-1, drn])
        dmask[:, -1] = True; dval[:, -1] = s._eq(s.net[:, -1], cphi[:, -1])
        if psi0 is None:
            psi = np.where(s.si, s._eq(s.net, phin), 0.0)
            for i in range(nx):
                jo = np.where(~s.si[i])[0]
                top = dval[i, 0] if dmask[i, 0] else psi[i, jo[-1] + 1]
                psi[i, jo] = np.linspace(top, psi[i, jo[-1] + 1], len(jo) + 1)[:-1]
        else:
            psi = psi0.copy()
        psi[dmask] = dval[dmask]
        free = ~dmask.ravel()
        it = 0
        for it in range(maxit):  # noqa: B007
            n = s.ni * np.exp((psi - phin) / s.vt); p = s.ni * np.exp((s.vb - psi) / s.vt)
            F = s.A @ psi.ravel() + (Q * (p - n + s.net) * s.vol).ravel()
            Jm = (s.A + sp.diags((-Q * (n + p) / s.vt * s.vol).ravel())).tocsr()[free][:, free]
            d = spla.spsolve(Jm.tocsc(), -F[free])
            dm = np.max(np.abs(d))
            if dm > 0.3:
                d *= 0.3 / dm
            pf = psi.ravel().copy(); pf[free] += d; psi = pf.reshape(nx, ny)
            if dm < tol:
                break
        s.psi, s.phin, s.its = psi, phin, it
        return psi

    def solve(self, VG, VDS, psi0=None, outer=4):
        """Solve for gate voltage VG and drain bias VDS (V); returns psi on the (x, y) grid."""
        s = self
        xb = getattr(s, "xb", 0.5 * (s.xs + s.xd)); psi = psi0
        for _ in range(outer):
            psi = s._solve(VG, VDS, np.where(s.X > xb, VDS, 0.0), psi)
            xn = s.barrier()[0]
            if abs(xn - xb) < 0.6e-7:
                break
            xb = xn
        s.xb = xb; s.VG, s.VDS = VG, VDS
        return psi

    def surface(self):
        """(x, surface potential) along the Si/SiO2 interface."""
        return self.x, self.psi[:, self.j0]

    def barrier(self):
        """(x of the surface-potential minimum in the channel, psi_min, electron sheet density there)."""
        s = self
        m = (s.x >= s.xs) & (s.x <= s.xd)
        k = np.argmin(s.psi[m, s.j0]); ik = np.where(m)[0][k]
        jsi = s.Y[ik] >= -1e-12
        ns = np.trapezoid(s.ni * np.exp((s.psi[ik, jsi] - s.phin[ik, jsi]) / s.vt), s.y[jsi])
        return s.x[ik], s.psi[ik, s.j0], ns
