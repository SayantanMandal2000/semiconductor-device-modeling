"""Self-heating: the lattice temperature of a 2D device from its own Joule heat.

Heat equation in the silicon of the simulated cross-section (steady state),

    div(k(T) grad T) = -J . F,        k(T) = k_300 (T / 300 K)^-1.3  (silicon: 1.48 W/(cm K)),

F = -grad phi_n. The Joule heat of every edge of the grid is its current times the drop of the quasi-Fermi
potential along it, so the total is exactly I_D V_DS. The oxide, the gate and the source/drain contacts take
no heat (their share is small in bulk, and leaving it out overestimates the temperature a little).

What is under the simulated silicon is a thermal resistance to the ambient, for a device of width W:

bulk    spreading into the wafer from a strip of the length l of the simulated region,
            R' = R W = ln(4 W / l) / (pi k)            (isothermal strip on a half space, W >> l)
SOI     (``box``) the buried oxide under the strip in series with that, and the source/drain silicon on both
        sides working as cooling fins over the same oxide (Su et al., IEEE TED 41, 69, 1994):
            G' = sqrt(k_Si t_Si k_ox / t_box) on each side, t_Si the simulated depth

or, with ``rth``, the measured resistance between the channel and the ambient: the 2D solution then gives only the
shape of T. Resistances are normalized to the width: 1 K cm/W = 10 K um/mW.

Validity: Fourier's law, i.e. too cool at the hot spot (a few 10 nm at the drain, below the phonon mean free
path), and the heat is released where the current flows (hot electrons release it slightly later, in the drain).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

K_SI, K_EXP, K_OX = 1.48, -1.3, 0.014         # W/(cm K) at 300 K, exponent of T/300 K, SiO2
WIDTH = 1e-4                                  # cm: device width of the spreading resistance
RTH_UNIT = 10.0                               # K um/mW per K cm/W
DT_MAX = 1000.0                               # K: cap on the temperature rise (far outside the models)


def k_silicon(T, k300: float = K_SI):
    return k300 * (np.asarray(T, float) / 300.0) ** K_EXP


def spreading_resistance(width: float, strip: float, k: float) -> float:
    """R W (K cm/W) of a strip strip x width on a half space of conductivity k."""
    if not width >= 2 * strip:
        raise ValueError(f"--heat-width must be at least twice the simulated length ({2 * strip * 1e7:.0f} nm)")
    return np.log(4 * width / strip) / (np.pi * k)


class Thermal:
    """Heat equation on the silicon nodes of a DD2D device. ``solve(power, T)`` returns the temperature of every
    node (nx, rows of the silicon) for the heat ``power`` (W per cm of width) released at each node, with the
    conductivity taken at the temperature T."""

    def __init__(self, dev, width: float = WIDTH, k_si: float = K_SI, box: float | None = None,
                 rth: float | None = None):
        s = self
        for name, v in (("width", width), ("k_si", k_si), ("box", box), ("rth", rth)):
            if v is not None and not v > 0:
                raise ValueError(f"self-heating: {name} must be > 0, got {v:g}")
        if box is not None and rth is not None:
            raise ValueError("self-heating: give either the thermal resistance (rth) or a buried oxide (box)")
        s.T0, s.k300, s.box = dev.T, k_si, box
        s.width, s.rth = width, None if rth is None else rth / RTH_UNIT
        s.nx, s.ns = dev.nx, dev.ny - dev.j0
        s.x, s.y = dev.x, dev.y[dev.j0:] - dev.y[dev.j0]
        s.a, s.b = s._local(dev._ea, dev), s._local(dev._eb, dev)
        s.geo = dev._ew / dev._eh
        # surface nodes: the channel, and its quarter at the source (sets the barrier)
        s.chan = (s.x >= dev.xs - 1e-12) & (s.x <= dev.xd + 1e-12)
        s.src = s.chan & (s.x <= dev.xs + 0.25 * dev.L)
        s.wx = dev.wx
        s.length = float(s.x[-1] - s.x[0])
        if s.rth is None:
            spreading_resistance(width, s.length, k_si)           # width large enough?

    def _local(self, flat, dev):
        return flat // dev.ny * self.ns + flat % dev.ny - dev.j0

    def _outside(self, T):
        """Conductance (W/(cm K)) from every node to the ambient."""
        s = self
        g = np.zeros((s.nx, s.ns))
        k0 = float(k_silicon(s.T0, s.k300))
        r = spreading_resistance(max(s.width, 2 * s.length), s.length, k0)
        if s.box is not None:
            r += s.box / (K_OX * s.length)
            h = np.zeros(s.ns)
            h[:-1] += np.diff(s.y) / 2
            h[1:] += np.diff(s.y) / 2
            t = s.y[-1]
            for i in (0, -1):
                g[i] += np.sqrt(k_silicon(np.mean(T[i]), s.k300) * t * K_OX / s.box) * h / t
        g[:, -1] += s.wx / s.length / r
        return g.ravel()

    def solve(self, power, T):
        s = self
        if s.nx * s.ns != np.size(power):
            raise ValueError("power must have one value per silicon node")
        Tf = np.asarray(T, float).ravel()
        c = s.geo * k_silicon(0.5 * (Tf[s.a] + Tf[s.b]), s.k300)
        out = s._outside(np.asarray(T, float).reshape(s.nx, s.ns))
        a, b, n = s.a, s.b, s.nx * s.ns
        A = sp.csc_matrix((np.concatenate([c, c, -c, -c]),
                           (np.concatenate([a, b, a, b]), np.concatenate([a, b, b, a]))), shape=(n, n))
        rise = spla.spsolve(A + sp.diags(out, format="csc"), np.ravel(power)).reshape(s.nx, s.ns)
        if s.rth is not None:                       # the shape from the 2D solution, the level from rth
            rise = np.maximum(rise + s.rth * np.sum(power) - s.mean(rise, s.chan), 0.0)
        return s.T0 + np.minimum(rise, DT_MAX)

    def mean(self, T, nodes) -> float:
        """Mean over surface nodes, weighted with their widths."""
        return float(np.sum((T[:, 0] * self.wx)[nodes]) / np.sum(self.wx[nodes]))


def joule_heat(dev) -> np.ndarray:
    """Heat released at every silicon node (W per cm of width): each edge gives half to each of its ends."""
    s = dev
    i = s._edge_currents((s.psi + s.lam_n).ravel(), s.n.ravel(), s._mu) * s._ew
    f = s.phin.ravel()
    q = 0.5 * i * (f[s._ea] - f[s._eb])
    n = s.nx * s.ny
    p = np.bincount(s._ea, q, n) + np.bincount(s._eb, q, n)
    return p.reshape(s.nx, s.ny)[:, s.j0:]


def report(dev) -> dict:
    """Temperatures (K), power (mW/um) and channel thermal resistance (K um/mW) of a solved device."""
    th, T, p = dev.thermal, dev.T_map, dev.heat
    mean, power = th.mean(T, th.chan), float(np.sum(p))
    i, j = np.unravel_index(int(np.argmax(T)), T.shape)
    return dict(t_channel=mean, t_source=th.mean(T, th.src), t_peak=float(T.max()), x_peak=float(th.x[i] - dev.xs),
                y_peak=float(th.y[j]), power=0.1 * power,
                rth=RTH_UNIT * (mean - th.T0) / power if power > 1e-9 else float("nan"))
