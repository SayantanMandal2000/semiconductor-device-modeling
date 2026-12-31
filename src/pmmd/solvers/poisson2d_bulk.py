"""2D nonlinear Poisson solver for a planar bulk n-MOSFET cross-section (lengths in cm).

Finite-volume discretisation on a non-uniform tensor grid with face-averaged
permittivity, so displacement continuity at Si/SiO2 holds by construction.
Electron quasi-Fermi level is tied to the source before the barrier top and to
the drain after it; the barrier position is iterated in an outer loop.
Used for DIBL, threshold roll-off and the natural-length comparison (book Ch. 19-20).
"""
from __future__ import annotations

import dataclasses
import logging

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..constants import CHI_SI, EG_SI_300, EPS0, EPS_SI, KB_EV, NI_SI_300, Q
from ..doping import SourceDrain, Uniform, bind, sum_species
from ..logs import event

LOG = logging.getLogger("pmmd.solvers.grid")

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


def _graded_segment(a: float, b: float, h0: float, h1: float, ratio: float = 1.3) -> np.ndarray:
    """Points from a to b: spacing h0 at both ends growing geometrically (factor ``ratio``) to at
    most h1 in the middle. Used for the middle of long channels."""
    left, h, x = [], h0, a
    while x + h < 0.5 * (a + b) and h < h1:
        x += h
        left.append(x)
        h = min(h * ratio, h1)
    span_a, span_b = (left[-1] if left else a), b - ((left[-1] - a) if left else 0.0)
    n = max(1, int(round((span_b - span_a) / h1)))
    middle = list(np.linspace(span_a, span_b, n + 1)[1:-1])
    right = [a + b - v for v in reversed(left)]
    return np.array([a, *left, *middle, *right, b])


LONG_CHANNEL = 400e-7        # longer channels get a graded (coarser) grid in the middle
REFINE_TOL = 0.05            # decades: largest error of log-linear doping interpolation between nodes
REFINE_HMIN = 0.25e-7        # smallest spacing the refinement makes (cm)
REFINE_SHARE = 0.05          # an interval is checked where the extra profiles give >= 5 % of the doping


def _interval_errors(pts, total_at, smooth_at, fixed):
    """Per interval: the largest error (decades) of log-linear interpolation of the smooth extra
    profiles between neighbouring nodes, counted only where they give >= REFINE_SHARE of the
    total doping (the built-in body and source/drain never drive the refinement, so a device
    with and without extra profiles is meshed alike everywhere else)."""
    frac = np.linspace(0, 1, 9)[1:-1]
    a, b = pts[:-1], pts[1:]
    err = np.zeros(len(a))
    ia = np.where((a >= fixed[0] - 1e-15) & (b <= fixed[1] + 1e-15) & (b - a > 1e-15))[0]
    if not len(ia):
        return err
    us = (a[ia, None] + (b - a)[ia, None] * frac[None, :]).ravel()
    ext_n = np.log10(np.maximum(smooth_at(pts), 1.0))
    ext = smooth_at(us).reshape(len(ia), len(frac), -1)
    tot = total_at(us).reshape(len(ia), len(frac), -1)
    lin = ext_n[ia, None, :] + (ext_n[ia + 1] - ext_n[ia])[:, None, :] * frac[None, :, None]
    share = ext >= REFINE_SHARE * tot
    err[ia] = np.where(share, np.abs(np.log10(np.maximum(ext, 1.0)) - lin), 0.0).max(axis=(1, 2))
    return err


def _refine_axis(pts, total_at, smooth_at, fixed, tol=REFINE_TOL, hmin=REFINE_HMIN, levels=7):
    """Add points to the sorted 1D grid ``pts`` until the smooth extra profiles are resolved:
    log10 of their doping is linear within ``tol`` decades between neighbouring nodes wherever
    they matter (see _interval_errors).

    total_at(u) / smooth_at(u) -> total doping / smooth extra doping (N_D + N_A) on sample lines
    at positions u, shape (len(u), lines). ``fixed``: the grid stays as given outside
    [fixed[0], fixed[1]]. Returns (points, [(a, b, error)] still under-resolved)."""
    pts = np.asarray(pts, float)
    for _ in range(levels):
        err = _interval_errors(pts, total_at, smooth_at, fixed)
        split = np.where((err > tol) & (np.diff(pts) > 2 * hmin))[0]
        if not len(split):
            break
        pts = np.sort(np.concatenate([pts, 0.5 * (pts[split] + pts[split + 1])]))
    err = _interval_errors(pts, total_at, smooth_at, fixed)
    return pts, [(pts[k], pts[k + 1], float(err[k])) for k in np.where(err > tol)[0]]


def _with_edge_lines(pts, lines):
    """``pts`` plus a line at each step position, unless a node is already within a quarter of the
    local spacing (the cell averaging of step profiles keeps the dose exact either way; the line
    only puts the step close to a cell face)."""
    pts = np.asarray(pts, float)
    for v in sorted(set(lines)):
        if not pts[0] < v < pts[-1]:
            continue
        k = np.searchsorted(pts, v)
        h = pts[k] - pts[k - 1]
        if min(v - pts[k - 1], pts[k] - v) > 0.25 * h:
            pts = np.insert(pts, k, v)
    return pts


MAX_RATIO = 4.5              # neighbouring spacings within 4.5:1 (the fixed grid has 4.09:1 at 30 nm)


def _balance(pts, ratio=MAX_RATIO):
    """Halve an interval while it is more than ``ratio`` times a neighbour (very unequal cells
    slow the Gummel iteration down or stop it converging)."""
    pts = np.asarray(pts, float)
    for _ in range(12):
        h = np.diff(pts)
        big = np.zeros(len(h), bool)
        big[:-1] |= h[:-1] > ratio * h[1:] * (1 + 1e-9)
        big[1:] |= h[1:] > ratio * h[:-1] * (1 + 1e-9)
        if not big.any():
            break
        k = np.where(big)[0]
        pts = np.sort(np.concatenate([pts, 0.5 * (pts[k] + pts[k + 1])]))
    return pts


def _cell_bounds(v):
    """Faces of the finite-volume cells around the nodes v (half-way to the neighbours)."""
    f = np.concatenate([[v[0]], 0.5 * (v[1:] + v[:-1]), [v[-1]]])
    return f[:-1], f[1:]


def _overlap(lo, hi, a, b):
    """Fraction of each cell [lo, hi] inside [a, b] (1 for a zero-width cell inside)."""
    w = hi - lo
    ov = np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0.0, None)
    inside = ((lo >= a) & (hi <= b)).astype(float)
    return np.where(w > 0, ov / np.where(w > 0, w, 1.0), inside)


def cell_averaged_species(profiles, x, y):
    """(N_D, N_A) on the grid x, y with every step profile (uniform region, sharp box, sharp mask
    window) averaged over the finite-volume cell of each node, so its dose is exact whatever
    the grid; smooth profiles are sampled at the nodes. Silicon only (y >= 0)."""
    from ..doping import Box, FileProfile, Gaussian
    X, Y = np.meshgrid(x, y, indexing="ij")
    ysi = np.maximum(y, 0.0)
    xlo, xhi = _cell_bounds(x)
    ylo, yhi = _cell_bounds(ysi)
    nd, na = np.zeros(X.shape), np.zeros(X.shape)
    si = Y > -1e-12
    for p in profiles:
        def fx(a, b):
            return _overlap(xlo, xhi, -np.inf if a is None else a, np.inf if b is None else b)

        def fy(a, b):
            return _overlap(ylo, yhi, -np.inf if a is None else a, np.inf if b is None else b)
        if isinstance(p, Uniform):
            r = p.region
            c = p.conc * np.outer(fx(r.x1, r.x2), fy(r.y1, r.y2))
        elif isinstance(p, Box) and p.sig == 0:
            c = p.conc * np.outer(fx(p.x1, p.x2), fy(p.y1, p.y2))
        elif (isinstance(p, (Gaussian, FileProfile)) and p.sig_x == 0
              and (np.isfinite(p.x1) or np.isfinite(p.x2))):
            c = np.outer(fx(p.x1, p.x2), np.ones(len(y))) * p.depth_profile(Y)
        else:
            c = p.concentration(X, Y)
        c = np.where(si, c, 0.0)
        if p.species == "n":
            nd = nd + c
        else:
            na = na + c
    return nd, na


def _sharp_edges(prof) -> tuple[list[float], list[float], bool, bool]:
    """(x edges, y edges, sharp in x, sharp in y) of a profile with step edges. A step has no
    width to resolve, so it is not refined towards: it gets a grid line where no node is close,
    and its doping is averaged over the finite-volume cells (cell_averaged_species)."""
    from ..doping import Box, FileProfile, Gaussian
    fin: list[float] = []
    if isinstance(prof, Uniform):
        r = prof.region
        xs = [v for v in (r.x1, r.x2) if v is not None and np.isfinite(v)]
        ys = [v for v in (r.y1, r.y2) if v is not None and np.isfinite(v)]
        return xs, ys, True, True
    if isinstance(prof, Box) and prof.sig == 0:
        return ([v for v in (prof.x1, prof.x2) if np.isfinite(v)],
                [v for v in (prof.y1, prof.y2) if np.isfinite(v)], True, True)
    if isinstance(prof, (Gaussian, FileProfile)) and prof.sig_x == 0:
        return [v for v in (prof.x1, prof.x2) if np.isfinite(v)], fin, True, False
    return [], [], False, False


K_SIO2 = 3.9                       # SiO2 relative permittivity: the reference of EOT


def _gate_layers(stack, tox, kdiel) -> list[tuple[float, float]]:
    """The gate dielectric as [(k, thickness cm), ...] from the silicon up; checked."""
    layers = [(float(kdiel), float(tox))] if stack is None else [(float(k), float(th)) for k, th in stack]
    if not layers:
        raise ValueError("the gate stack needs at least one layer")
    for k, th in layers:
        if not k >= 1:
            raise ValueError(f"gate dielectric constant must be >= 1, got {k:g}")
        if not th > 0:
            raise ValueError(f"gate dielectric thickness must be > 0, got {th * 1e7:g} nm")
    return layers


def _oxide_mesh(layers, ny_ox) -> tuple[np.ndarray, np.ndarray]:
    """Oxide node positions (from the gate at y = -t_total down to the interface y = 0) and the k
    of each cell. One layer: ny_ox evenly spaced nodes (as before stacks existed). Several: cells
    shared out by thickness, at least two per layer, a node on every layer boundary."""
    if len(layers) == 1:
        k, th = layers[0]
        return np.linspace(-th, 0, ny_ox), np.full(ny_ox - 1, k)
    total = sum(th for _, th in layers)
    ys, ks, top = [0.0], [], 0.0
    for k, th in layers:                                   # silicon up
        n = max(2, int(round((ny_ox - 1) * th / total)))
        ys += list(-(top + th * np.arange(1, n + 1) / n))
        ks += [k] * n
        top += th
    return np.array(ys[::-1]), np.array(ks[::-1], dtype=float)


class MOS2D:
    """Planar n-MOSFET: gate length L, oxide tox (relative permittivity kdiel), body Na,
    Gaussian-edged n+ source/drain of depth xj and doping Nsd. Potentials are referenced
    to the intrinsic level with the source quasi-Fermi level at 0.

    T      lattice temperature (K); sets V_T, n_i and E_g (default 300)
    phi_m  gate work function (eV); default None = n+ polysilicon (phi_m = chi_Si = 4.05 eV).
           The gate boundary potential is V_G - (phi_m - chi - E_g/2), so a larger phi_m
           shifts V_t up one-for-one (metal-gate V_t tuning).
    qf     fixed oxide charge at the Si/SiO2 interface (cm^-2, positive = positive charge):
           a sheet charge q*qf on the interface row; shifts V_FB by -q qf / C_ox.
    dit    interface-trap density (cm^-2 eV^-1), uniform over the gap with the neutral level at
           midgap: acceptor-like above E_i, donor-like below, so the trapped charge is
           Q_it = -q dit (E_F - E_i) = -q dit (psi - phi_n) at each interface node (traps in
           equilibrium with the electrons). Raises SS by q dit / C_ox and V_t by about
           q dit phi_F / C_ox (n-channel).
    stack  layered gate dielectric, a list of (k, thickness in cm) from the silicon up, e.g.
           [(3.9, 0.5e-7), (22, 2e-7)] = 0.5 nm SiO2 interlayer under 2 nm HfO2. Replaces tox and
           kdiel (tox becomes the total physical thickness). Each layer is meshed with its own
           permittivity (at least two cells per layer, nodes on every layer boundary), so
           C_ox = eps_0 / sum(t_i / k_i) = 3.9 eps_0 / EOT, EOT = sum(t_i 3.9 / k_i).
           Attributes: layers, eot, cox, kd (k of the layer on the silicon).
    polarity  "n" (default) or "p". A p-MOSFET is stored and solved as its mirror image
           (pmmd.polarity): every doping profile changes species, phi_m becomes 2 chi + E_g - phi_m
           and qf changes sign, so the grid, the doping arrays (nd, na, net) and psi describe the
           mirrored n-channel device; body_type, phi_m and qf are given for the real device.
           phi_m_real, qf_real and body_type_real keep the given values. Default gate and body:
           n+ poly and p body (n), p+ poly and n body (p).
    quantum  density-gradient correction of electrons and holes along every vertical line
           (pmmd.quantum): the carriers feel psi + lam_n (electrons) and -psi + lam_p (holes).
    poly_n   doping of a poly-silicon gate (cm^-3), 0 = metal gate. The poly depletes: the potential at
           the top of the oxide is solved with the exact 1D charge of the poly above each node.
           poly_type "n" or "p" of the real device (default: the type of the source/drain).
    """

    def __init__(self, L=45e-7, tox=2e-7, Na=1e18, Nsd=1e20, xj=20e-7, lsd=40e-7, ov=3e-7,
                 depth=120e-7, sig=3e-7, kdiel=3.9, ny_ox=6, hc=None, T=300.0, phi_m=None,
                 body_type=None, doping=None, refine=True, qf=0.0, dit=0.0, stack=None, polarity="n",
                 quantum=False, poly_n=0.0, poly_type=None):
        from .. import polarity as pol
        s = self
        s.polarity = pol.check(polarity)
        body_type = pol.default_body(polarity) if body_type is None else body_type
        if not sig > 0:
            raise ValueError(f"source/drain edge width sigma must be > 0, got {sig}")
        if lsd < 15e-7:
            raise ValueError(f"source/drain length lsd must be at least 15 nm, got {lsd * 1e7:g} nm")
        if not -L / 2 < ov < lsd:
            raise ValueError(f"gate overlap ov must be between -L/2 and lsd, got {ov * 1e7:g} nm")
        s.T = float(T)
        s.vt, s.ni, s.eg = silicon_at(s.T)
        s.gate_dphi = None                           # (nx,) V, added to phi_m along the gate (mirrored device)
        s._phi_default = phi_m is None               # the default p+ poly gate follows E_g(T)
        s.phi_m_real = pol.default_phi_m(polarity, s.eg) if phi_m is None else float(phi_m)
        if not dit >= 0:
            raise ValueError(f"interface-trap density dit must be >= 0, got {dit}")
        s.qf_real, s.body_type_real = float(qf), body_type
        if s.polarity == "p":            # the mirror image: an n-channel problem with the same solution
            s.phi_m = pol.mirror_phi_m(s.phi_m_real, s.eg)
            qf, body_type = -float(qf), pol.swap(body_type)
            doping = [dataclasses.replace(p, species=pol.swap(p.species)) for p in (doping or [])]
        else:
            s.phi_m = s.phi_m_real
        s.qf, s.dit = float(qf), float(dit)
        s.trap_q = s.trap_mu = None    # aging (pmmd.aging): traps holding channel carriers, cm^-2 on (nx, 1); a N on x
        s.quantum = bool(quantum)
        s.lam_n = s.lam_p = 0.0        # quantum potentials (V); arrays (nx, ny) once solved
        s.poly_n = float(poly_n or 0.0)
        if s.poly_n and not s.poly_n >= 1e17:
            raise ValueError(f"poly-gate doping must be >= 1e17 cm^-3 (degenerate poly ~1e20), got {s.poly_n:g}")
        kind = s.polarity if poly_type is None else poly_type
        s.poly_type = pol.swap(kind) if s.polarity == "p" else kind         # of the mirrored device
        s.vb = 0.0                     # body (substrate) potential; holes follow phi_p = vb
        s.layers = _gate_layers(stack, tox, kdiel)
        tox = sum(th for _, th in s.layers)                 # total physical thickness
        s.eot = sum(th * K_SIO2 / k for k, th in s.layers)  # equivalent SiO2 thickness
        s.cox = K_SIO2 * EPS0 / s.eot                       # F/cm^2
        s.L, s.tox, s.Na, s.kd, s.xj = L, tox, Na, s.layers[0][0], xj
        s.xs, s.xd = lsd, lsd + L
        if hc is None:
            hc = 0.5e-7 if L < 100e-7 else 1e-7
        if L > LONG_CHANNEL:
            # long channel: the fine spacing hc only within 60 nm of each junction; in between it
            # grows geometrically (x1.3) to at most 10 nm, where the potential varies slowly
            h_mid = max(hc, min(10e-7, L / 100))
            mid = _graded_segment(s.xs + 60e-7, s.xd - 60e-7, hc, h_mid)
            s.x = np.concatenate([_grid([(0, s.xs - 10e-7, 2e-7), (s.xs - 10e-7, s.xs + 60e-7, hc)]), mid[1:],
                                  _grid([(s.xd - 60e-7, s.xd + 10e-7, hc), (s.xd + 10e-7, s.xd + lsd, 2e-7)])[1:]])
        else:
            s.x = _grid([(0, s.xs - 10e-7, 2e-7), (s.xs - 10e-7, s.xd + 10e-7, hc),
                         (s.xd + 10e-7, s.xd + lsd, 2e-7)])
        ys = _grid([(0, 5e-7, 0.25e-7), (5e-7, 30e-7, 1e-7), (30e-7, depth, 4e-7)])
        # doping: uniform body + n+ source/drain + any extra profiles (pmmd.doping)
        s.body_type, s.Nsd, s.sig, s.depth = body_type, Nsd, sig, depth
        base = [Uniform(body_type, Na), SourceDrain("n", Nsd, s.xs, s.xd, xj, sig)]
        extra = bind(doping or [], s.xs, s.xd)
        s.doping = base + extra
        s.grid_added, s.grid_unresolved = 0, []
        if extra and refine:
            s.x, ys = s._refine_grid(s.x, ys, extra)
        yo, ko = _oxide_mesh(s.layers, ny_ox)
        s.y = np.concatenate([yo, ys[1:]])
        s.cell_k = np.concatenate([ko, np.zeros(len(ys) - 1)])     # k of each oxide cell (0 = silicon)
        s.X, s.Y = np.meshgrid(s.x, s.y, indexing="ij")
        s.si = s.Y > -1e-12
        s.nd, s.na = sum_species(base, s.X, s.Y)
        if extra:
            # the extra profiles: steps averaged over the cells (exact dose) unless refine=False
            nd, na = (cell_averaged_species(extra, s.x, s.y) if refine else sum_species(extra, s.X, s.Y))
            s.nd, s.na = s.nd + nd, s.na + na
        s.net = s.nd - s.na
        s.dtot = s.net + 2 * s.na                     # N_D + N_A (doping-dependent mobility)
        s.ov = ov
        s.nx, s.ny = len(s.x), len(s.y)
        s._build()
        if s.quantum:
            s._build_quantum()

    def set_temperature(self, T: float):
        """Change the temperature of V_T, n_i and E_g (self-heating); the doping, grid and solution stay."""
        from .. import polarity as pol
        s = self
        s.T = float(T)
        s.vt, s.ni, s.eg = silicon_at(s.T)
        if s._phi_default:
            s.phi_m_real = pol.default_phi_m(s.polarity, s.eg)
        s.phi_m = pol.mirror_phi_m(s.phi_m_real, s.eg) if s.polarity == "p" else s.phi_m_real
        if s.quantum:
            for dg in s._dg:
                dg.vt = s.vt

    def _build_quantum(self):
        """Density-gradient lines for the solver's electrons and holes (of the mirrored device for a
        p-MOSFET, whose "electrons" are holes: masses and barriers swap)."""
        from ..quantum import DG_MN, DG_MP, PHI_BN, PHI_BP, LineDG
        s = self
        e, h = (DG_MN, PHI_BN), (DG_MP, PHI_BP)
        if s.polarity == "p":
            e, h = h, e
        y = s.y[s.j0:]
        # the oxide confines carriers in the first few nm only: the correction fades out between 10 and
        # 15 nm (it would otherwise also act on the bottom source/drain junctions, where it has no
        # meaning and makes the Gummel iteration crawl)
        s._dg_window = 0.5 * (1 + np.cos(np.pi * np.clip((y - 10e-7) / 5e-7, 0, 1)))
        s._dg = LineDG(y, *e, s.vt), LineDG(y, *h, s.vt)
        s._dg_w = [None, None]                # last solutions, the start of the next
        s.lam_n, s.lam_p = np.zeros((s.nx, s.ny)), np.zeros((s.nx, s.ny))

    def update_quantum(self, psi, phin) -> float:
        """Quantum potentials lam_n, lam_p at the potentials psi, phin; returns the largest change
        of lam_n (V) weighted to where electrons matter. The contact columns stay classical (ohmic,
        charge neutral)."""
        s = self
        old = s.lam_n
        out = []
        c = slice(1, -1)
        for k, (dg, V) in enumerate(((s._dg[0], psi - phin), (s._dg[1], s.vb - psi))):
            v = V[c, s.j0:]
            new = np.zeros((s.nx, s.ny))
            s._dg_w[k] = w = dg.solve(v, s._dg_w[k])
            new[c, s.j0:] = (w - v) * s._dg_window
            out.append(new)
        s.lam_n, s.lam_p = out
        return float(np.max(np.abs(s.lam_n - old)))

    def _refine_grid(self, x, ys, extra):
        """Doping-aware grid for the extra profiles: grid lines on their sharp edges, then
        bisection where a smooth profile varies faster than the grid resolves (log-linear error
        > REFINE_TOL decades between nodes), in depth on columns across the device and laterally
        on rows through the silicon. The body and source/drain alone never change the grid."""
        s = self
        n0 = len(x) + len(ys)
        edges = [_sharp_edges(p) for p in extra]
        x = _with_edge_lines(x, [v for e in edges for v in e[0]])
        ys = _with_edge_lines(ys, [v for e in edges for v in e[1]])
        smooth_y = [p for p, e in zip(extra, edges, strict=True) if not e[3]]
        smooth_x = [p for p, e in zip(extra, edges, strict=True) if not e[2]]

        def sampler(prof, coords, along):
            def f(u):
                if along == "y":                            # columns x = coords, positions u in depth
                    Ys, Xs = np.meshgrid(u, coords, indexing="ij")
                else:                                       # rows y = coords, positions u along x
                    Xs, Ys = np.meshgrid(u, coords, indexing="ij")
                if not prof:
                    return np.zeros(Xs.shape)
                nd, na = sum_species(prof, Xs, Ys)
                return nd + na
            return f

        bad_y, bad_x = [], []
        if smooth_y:
            cols = np.unique(np.concatenate([x[:: max(1, len(x) // 40)], [s.xs, s.xd, 0.5 * (s.xs + s.xd)]]))
            ys, bad_y = _refine_axis(ys, sampler(s.doping, cols, "y"), sampler(smooth_y, cols, "y"),
                                     (0.0, ys[-1]))
        if smooth_x:
            rows = np.unique(np.concatenate([ys[ys > 0][:: max(1, len(ys) // 40)], [0.5e-7]]))
            x, bad_x = _refine_axis(x, sampler(s.doping, rows, "x"), sampler(smooth_x, rows, "x"),
                                    (0.0, x[-1]))
        x, ys = _balance(x), _balance(ys)
        s.grid_added = len(x) + len(ys) - n0
        s.grid_unresolved = [("y", a, b, e) for a, b, e in bad_y] + [("x", a, b, e) for a, b, e in bad_x]
        event(LOG, logging.INFO, "grid_refined", added_lines=s.grid_added, nx=len(x), ny=len(ys),
              unresolved=len(s.grid_unresolved))
        return x, ys

    def _build(self):
        s = self
        x, y, nx, ny = s.x, s.y, s.nx, s.ny
        idx = lambda i, j: i * ny + j
        hx, hy = np.diff(x), np.diff(y)
        wx = np.zeros(nx); wx[:-1] += hx / 2; wx[1:] += hx / 2
        s.wx = wx
        wy = np.zeros(ny); wy[:-1] += hy / 2; wy[1:] += hy / 2
        # permittivity of each edge = the material it lies in: a vertical edge lies in one cell (one
        # oxide layer, or silicon); a horizontal edge on a row where two materials meet (Si/oxide
        # interface, or a boundary between oxide layers) has half a cell of each above and below,
        # weighted by their heights (a node average would put eps of ~(ox+si)/2 into the last
        # oxide cell and make C_ox several % too large)
        ec = np.where(s.cell_k > 0, s.cell_k * EPS0, EPS_SI)        # each cell row
        ey = np.broadcast_to(ec[None, :], (nx, ny - 1))
        er = np.empty(ny)
        er[0], er[-1] = ec[0], ec[-1]
        a_, b_ = ec[:-1], ec[1:]
        er[1:-1] = np.where(a_ == b_, a_, (a_ * hy[:-1] + b_ * hy[1:]) / (hy[:-1] + hy[1:]))
        s.eps = np.broadcast_to(er[None, :], (nx, ny))             # permittivity at the nodes (F/cm)
        ex = np.broadcast_to(er[None, :], (nx - 1, ny))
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
        s.w_if = np.zeros((nx, ny)); s.w_if[:, s.j0] = wx     # interface length of each node (sheet charges)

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

    def metallurgical_length_profile(self) -> tuple[np.ndarray, np.ndarray]:
        """(depth, L_met) (cm): the source-drain junction distance on every silicon row; nan
        below the junctions (no crossing on that row)."""
        y = self.y[self.j0:] - self.y[self.j0]
        out = np.full(len(y), np.nan)
        x = self.x
        for r, j in enumerate(range(self.j0, self.ny)):
            net = self.net[:, j]
            cross = np.where(np.sign(net[:-1]) * np.sign(net[1:]) < 0)[0]
            if len(cross) >= 2:
                a, b = cross[0], cross[-1]
                xa = x[a] - net[a] * (x[a + 1] - x[a]) / (net[a + 1] - net[a])
                xb = x[b] - net[b] * (x[b + 1] - x[b]) / (net[b + 1] - net[b])
                out[r] = xb - xa
        return y, out

    def metallurgical_length_at(self, depth: float) -> float:
        """L_met (cm) at a depth below the surface (interpolated between rows); nan below the junctions."""
        y, lm = self.metallurgical_length_profile()
        if not np.isfinite(depth) or depth > y[-1]:
            return float("nan")
        k = int(np.searchsorted(y, depth))
        if k == 0:
            return float(lm[0])
        a, b = lm[k - 1], lm[min(k, len(y) - 1)]
        if not (np.isfinite(a) and np.isfinite(b)):
            return float("nan")
        w = (depth - y[k - 1]) / (y[k] - y[k - 1]) if k < len(y) else 0.0
        return float(a + w * (b - a))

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

    def _dirichlet(self, VG, VDS):
        """(gate columns, mask, values, gate potential) of the nodes with a fixed potential."""
        s = self
        nx, ny = s.nx, s.ny
        dmask = np.zeros((nx, ny), bool); dval = np.zeros((nx, ny))
        gate = (s.x >= s.xs - s.ov) & (s.x <= s.xd + s.ov)
        v_gate = VG - (s.phi_m - CHI_SI - s.eg / 2)
        if s.gate_dphi is not None:                   # metal grains: extra work function at every x node
            v_gate = v_gate - s.gate_dphi
        dmask[gate, 0] = True; dval[gate, 0] = np.broadcast_to(v_gate, nx)[gate]
        cphi = s.contact_phi(VDS)
        src, drn = s.wall_contacts()                  # n+ part of the side walls only
        dmask[0, src] = True; dval[0, src] = s._eq(s.net[0, src], cphi[0, src])
        dmask[-1, drn] = True; dval[-1, drn] = s._eq(s.net[-1, drn], cphi[-1, drn])
        dmask[:, -1] = True; dval[:, -1] = s._eq(s.net[:, -1], cphi[:, -1])
        return gate, dmask, dval, v_gate

    def _solve(self, VG, VDS, phin, psi0, tol=1e-9, maxit=80):
        s = self
        nx, ny = s.nx, s.ny
        gate, dmask, dval, v_gate = s._dirichlet(VG, VDS)
        if psi0 is None:
            psi = np.where(s.si, s._eq(s.net, phin), 0.0)
            for i in range(nx):
                jo = np.where(~s.si[i])[0]
                top = dval[i, 0] if dmask[i, 0] else psi[i, jo[-1] + 1]
                psi[i, jo] = np.linspace(top, psi[i, jo[-1] + 1], len(jo) + 1)[:-1]
        else:
            psi = psi0.copy()
        if s.poly_n:                              # poly gate: the top of the oxide floats on the poly charge
            from ..quantum import poly_charge
            dmask[gate, 0] = False
            if psi0 is None:
                psi[gate, 0] = dval[gate, 0]
            wg = np.where(gate, s.wx, 0.0)
        psi[dmask] = dval[dmask]
        free = ~dmask.ravel()
        it = 0
        for it in range(maxit):  # noqa: B007
            if s.quantum:
                n = s.ni * np.exp((psi + s.lam_n - phin) / s.vt)
                p = s.ni * np.exp((s.vb - psi + s.lam_p) / s.vt)
            else:
                n = s.ni * np.exp((psi - phin) / s.vt); p = s.ni * np.exp((s.vb - psi) / s.vt)
            F = s.A @ psi.ravel() + (Q * (p - n + s.net) * s.vol).ravel()
            dg = -Q * (n + p) / s.vt * s.vol
            if s.qf or s.dit:                  # interface sheet charges: fixed oxide charge, traps
                F = F + (Q * (s.qf - s.dit * (psi - phin)) * s.w_if).ravel()
                dg = dg - Q * s.dit * s.w_if
            if s.trap_q is not None:           # filled traps of the aged device
                F = F - (Q * s.trap_q * s.w_if).ravel()
            if s.poly_n:
                qp, dqp = poly_charge(psi[:, 0] - v_gate, s.poly_n, s.poly_type, s.vt, s.ni)
                F.reshape(nx, ny)[:, 0] += qp * wg
                dg[:, 0] += dqp * wg
            Jm = (s.A + sp.diags(dg.ravel())).tocsr()[free][:, free]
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
        lam = s.lam_n[ik, jsi] if s.quantum else 0.0
        ns = np.trapezoid(s.ni * np.exp((s.psi[ik, jsi] + lam - s.phin[ik, jsi]) / s.vt), s.y[jsi])
        return s.x[ik], s.psi[ik, s.j0], ns
