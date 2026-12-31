"""Random dopant fluctuation (RDF): the spread of V_t and I_D because the dopants are atoms at random places.

The number of dopants in a small volume v is Poisson distributed, mean and variance N v, independently of every
other volume. With s(r) the shift of V_t caused by one more dopant at r, the variances add:

    sigma^2(V_t) = sum over the cells of  s^2 N v          (N = N_D + N_A)

s(r) follows from the linearized 2D device (impedance field method). With R(u, N) = 0 the discrete Poisson and
continuity equations (and the density-gradient lines with --quantum) for the unknowns u = (psi, phi_n, ...), an
output I(u) changes by

    dI = -(dI/du) J^-1 dR,   J = dR/du,    i.e.   dI = -lambda . dR   with   J^T lambda = dI/du,

one linear solve for all positions together. A donor adds q / W to the charge of its cell, an acceptor -q / W. The
shift of V_t at constant current is -dI / g_m, g_m from the same lambda.

J is computed from R by central differences on groups of nodes that no equation shares (7 x 3 colours), so
the mobility models, interface charges, poly gate and quantum correction are all in it. With self-heating the
temperature stays that of the average device. Kept fixed: the mobility against the dopant number, the contacts.

The cross-section is 2D: an atom counts as a line of charge q / W along the width. The current cannot pass
beside it, which misses the lowering of V_t and part of the spread seen in 3D atomistic simulations.

Closed form for a long channel with uniform doping, depletion depth W_d:  s = q / (C_ox W L) (1 - y / W_d), so

    sigma(V_t) = q / C_ox sqrt(N_A W_d / (3 W L)).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .constants import EPS_SI, Q

STEP = 1e-5                 # V: step of the central differences
CX, CY = 7, 3               # colours: an equation reaches 3 nodes sideways (upstream average) and 1 in depth


class Linearized:
    """The discrete equations of a solved DD2D device around its solution."""

    def __init__(self, dev):
        s, self.d = self, dev
        d = dev
        s.shape = (d.nx, d.ny)
        s.N = d.nx * d.ny
        s.vb = d.VB if d.VB is not None else d.vb
        s.phin_c = d.contact_phi(d.VDS)
        s.fix = (d._ndir | ~d._si_flat).reshape(s.shape)
        s.phin_c = np.where(d._si_nodes, s.phin_c, 0.0)
        u = [d.psi, np.where(s.fix, s.phin_c, d.phin)]
        if d.quantum:
            c = slice(1, -1)
            for w, v in ((d._dg_w[0], u[0] - u[1]), (d._dg_w[1], s.vb - u[0])):
                full = v.copy()
                full[c, d.j0:] = w
                u.append(full)
        s.u = np.array(u)

    def _split(self, u):
        d = self.d
        if not d.quantum:
            return u[0], u[1], 0.0, 0.0
        lam = []
        for w, v in ((u[2], u[0] - u[1]), (u[3], self.vb - u[0])):
            x = np.zeros(self.shape)
            x[1:-1, d.j0:] = ((w - v)[1:-1, d.j0:]) * d._dg_window
            lam.append(x)
        return u[0], u[1], *lam

    def _flux(self, u):
        d = self.d
        psi, phin, ln, _ = self._split(u)
        n = np.where(d._si_nodes, d.ni * np.exp(np.clip((psi + ln - phin) / d.vt, -700, 700)), 1.0)
        mu = d._edge_mobility(phin.ravel(), psi)
        return d._edge_currents((psi + ln).ravel(), n.ravel(), mu) * d._ew

    def current(self, u) -> float:
        """Drain current (A/cm)."""
        f = self._flux(u)
        out, into = self.d._contact_edges["source"]
        return float(np.sum(f[into]) - np.sum(f[out]))

    def residual(self, u, VG=None):
        d = self.d
        VG = d.VG if VG is None else VG
        psi, phin, ln, lp = self._split(u)
        gate, dmask, dval, v_gate = d._dirichlet(VG, d.VDS)
        n = d.ni * np.exp(np.clip((psi + ln - phin) / d.vt, -700, 700))
        p = d.ni * np.exp(np.clip((self.vb - psi + lp) / d.vt, -700, 700))
        r = (d.A @ psi.ravel()).reshape(self.shape) + Q * (p - n + d.net) * d.vol
        r = r + Q * (d.qf - d.dit * (psi - phin)) * d.w_if
        if d.trap_q is not None:
            r = r - Q * d.trap_q * d.w_if
        if d.poly_n:
            from .quantum import poly_charge
            dmask = dmask.copy()
            dmask[gate, 0] = False
            r[:, 0] += poly_charge(psi[:, 0] - v_gate, d.poly_n, d.poly_type, d.vt, d.ni)[0] * np.where(gate, d.wx, 0.0)
        out = [np.where(dmask, psi - dval, r)]
        f = self._flux(u)
        div = np.bincount(d._ea, f, self.N) - np.bincount(d._eb, f, self.N)
        out.append(np.where(self.fix, phin - self.phin_c, div.reshape(self.shape)))
        if d.quantum:
            for dg, w, v in ((d._dg[0], u[2], psi - phin), (d._dg[1], u[3], self.vb - psi)):
                eq = w - v
                x = w[1:-1, d.j0:]
                e = np.clip(np.diff(x, axis=1) / (2 * d.vt), -60, 60)
                g = np.zeros(x.shape)
                g[:, :-1] += dg.up[:-1] * np.exp(e)
                g[:, 1:-1] += dg.dn[1:-1] * np.exp(-e[:, :-1])
                eq[1:-1, d.j0:] -= g - dg.diag
                out.append(eq)
        return np.array(out)

    def jacobian(self):
        nx, ny = self.shape
        nf = len(self.u)
        ii, jj = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        rows, cols, vals = [], [], []
        grad = np.zeros(self.u.shape)                       # dI/du
        out, into = self.d._contact_edges["source"]
        for cx in range(CX):
            ci = ii + (cx - ii + CX // 2) % CX - CX // 2    # the node of this colour each equation can see
            for cy in range(CY):
                cj = jj + (cy - jj + CY // 2) % CY - CY // 2
                ok = (ci >= 0) & (ci < nx) & (cj >= 0) & (cj < ny)
                hit = (ii % CX == cx) & (jj % CY == cy)
                for k in range(nf):
                    a, b = self.u.copy(), self.u.copy()
                    a[k][hit] += STEP
                    b[k][hit] -= STEP
                    dr = (self.residual(a) - self.residual(b)) / (2 * STEP)
                    df = (self._flux(a) - self._flux(b)) / (2 * STEP)
                    for ed, sg, end in ((into, 1.0, self.d._ea), (out, -1.0, self.d._eb)):
                        node = end[ed]                      # the contact end lies within the reach as well
                        i, j = node // ny, node % ny
                        ti = i + (cx - i + CX // 2) % CX - CX // 2
                        tj = j + (cy - j + CY // 2) % CY - CY // 2
                        good = (ti >= 0) & (ti < nx) & (tj >= 0) & (tj < ny)
                        np.add.at(grad[k], (ti[good], tj[good]), sg * df[ed][good])
                    for m in range(nf):
                        nz = ok & (dr[m] != 0)
                        rows.append(m * self.N + (ii * ny + jj)[nz])
                        cols.append(k * self.N + (ci * ny + cj)[nz])
                        vals.append(dr[m][nz])
        n = nf * self.N
        J = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        return J, grad.ravel()

    def sensitivity(self) -> dict:
        """Of the drain current (A/cm): ``donor`` dI for +1 elementary charge per cm of width at every silicon node
        ((A/cm) cm), ``gm`` dI/dV_GS (S/cm), ``i`` the current, ``lam`` the adjoint (dI = -lam . dR)."""
        J, grad = self.jacobian()
        scale = 1.0 / np.maximum(np.abs(J).max(axis=1).toarray().ravel(), 1e-300)
        lam = scale * spla.splu((sp.diags(scale) @ J).T.tocsc()).solve(grad)
        dv = (self.residual(self.u, self.d.VG + STEP) - self.residual(self.u, self.d.VG - STEP)) / (2 * STEP)
        free = ~self.d._dirichlet(self.d.VG, self.d.VDS)[1] & (self.d.vol > 0)
        donor = np.where(free, -lam[: self.N].reshape(self.shape) * Q, 0.0)
        return dict(donor=donor[:, self.d.j0:], gm=float(-lam @ dv.ravel()), i=self.current(self.u),
                    lam=lam)


def vt_shift(sens, width: float) -> np.ndarray:
    """Shift of V_t (V) by one more donor charge at every silicon node, for a device of that width (cm)."""
    return -sens["donor"] / width / sens["gm"]


def counts(dev, width: float) -> tuple[np.ndarray, np.ndarray]:
    """Mean number of donors and acceptors in every silicon cell (of the mirrored device for a p-MOSFET)."""
    v = dev.vol[:, dev.j0:] * width
    return dev.nd[:, dev.j0:] * v, dev.na[:, dev.j0:] * v


def sigma_vt(sens, dev, width: float) -> dict:
    """sigma of V_t (V), the part of its variance from the body type and the source/drain type dopants, and the
    depth (cm) above which half of the variance comes from."""
    s2 = vt_shift(sens, width) ** 2
    nd, na = counts(dev, width)
    var = s2 * (nd + na)
    depth = np.cumsum(var.sum(axis=0)) / var.sum()
    y = dev.y[dev.j0:] - dev.y[dev.j0]
    return dict(sigma=float(np.sqrt(var.sum())), body_share=float((s2 * na).sum() / var.sum()),
                y_half=float(np.interp(0.5, depth, y)), var=var)


def closed_form(dev, width: float) -> tuple[float, float]:
    """(sigma(V_t) of the long uniform channel, the fit of Asenov, IEEE TED 45, 2505, 1998, to 3D atomistic
    simulations) in V, from the acceptor doping in mid-channel at the surface."""
    na = float(dev.na[int(np.argmin(np.abs(dev.x - 0.5 * (dev.xs + dev.xd)))), dev.j0])
    phi_f = dev.vt * np.log(na / dev.ni)
    wd = np.sqrt(2 * EPS_SI * max(2 * phi_f - dev.vb, 0.0) / (Q * na))
    area = width * dev.L
    return float(Q / dev.cox * np.sqrt(na * wd / (3 * area))), float(3.19e-8 * dev.eot * na ** 0.4 / np.sqrt(area))


def draw(dev, width: float, n: int, seed: int) -> np.ndarray:
    """n random devices: net number of extra donor charges in every silicon cell, (n, nx, ny_si)."""
    rng = np.random.default_rng(seed)
    nd, na = counts(dev, width)
    return np.array([(rng.poisson(nd) - nd) - (rng.poisson(na) - na) for _ in range(n)])
