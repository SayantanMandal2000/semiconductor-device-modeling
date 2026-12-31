"""Gate leakage: direct and Fowler-Nordheim tunnelling through the gate dielectric.

At every grid point under the gate the current density follows from the Tsu-Esaki formula

    J = sum_v  q g_v m_dv kT / (2 pi^2 hbar^3)
        * integral T(E) [ln(1 + e^((E_Fs - E)/kT)) - ln(1 + e^((E_Fg - E)/kT))] dE      (E in J)

with the WKB transmission T(E) = exp(-2 integral kappa dy), kappa = sqrt(2 m_t (E_c,ox(y) - E)) / hbar,
through the real band diagram of the solution: surface band edge, local quasi-Fermi level of the
channel or of the source/drain, oxide voltage (shared between the layers of a stack by their k)
and the gate Fermi level. The same expression gives the current of both signs: channel to gate
in the on state, gate to drain overlap in the off state (edge direct tunnelling).

The integral starts at the higher of the two band edges: the silicon conduction band and, for an
n+ / p+ poly gate, the conduction band of the poly. A metal gate has electrons at every energy.
With the quantum correction, where the surface field confines the carriers the integral is a sum
over the levels of the well, T(E_n) times the supply times the level spacing (the same as sheet
density times impact frequency times T).

It is a post-processing step: the tunnelling current does not feed back on the solution (good as
long as I_G << I_D). Not included: valence-band electrons (body current above ~1.2 V), traps in
the dielectric (stress-induced leakage), image-force lowering.

A p-MOSFET is solved mirrored (see pmmd.polarity): its "electrons" are holes, with the valence-band
barriers and hole masses.
"""
from __future__ import annotations

import numpy as np

from .constants import CHI_SI, EPS0, EPS_SI, HBAR, KB_EV, M0, Q

# material: (electron barrier eV, electron tunnelling mass m0, hole barrier eV, hole tunnelling mass m0),
# band offsets to silicon. SiO2 is well known; the high-k values are typical ones, films differ.
MATERIALS = {"SiO2": (3.15, 0.40, 4.70, 0.40), "Si3N4": (2.10, 0.50, 1.90, 0.40),
             "Al2O3": (2.80, 0.28, 4.90, 0.36), "HfSiO": (1.80, 0.25, 3.40, 0.35),
             "Y2O3": (2.30, 0.25, 2.60, 0.35), "HfO2": (1.50, 0.18, 3.30, 0.30),
             "ZrO2": (1.40, 0.20, 3.30, 0.30), "La2O3": (2.30, 0.26, 2.60, 0.35),
             "TiO2": (0.05, 0.30, 2.00, 0.35)}

# valleys / bands of (100) silicon: (mass normal to the oxide, density-of-states mass, degeneracy)
ELECTRONS = ((0.916, 0.190, 2), (0.190, 0.417, 4))
HOLES = ((0.291, 0.433, 1), (0.200, 0.169, 1))

HB2_2M0 = 0.0380998e-14                                         # hbar^2 / (2 m0 q), V cm^2
# spin 2 * q * m0 * q / (4 pi^2 hbar^3) in A/(m^2 eV^2), then per cm^2: J = SUPPLY g m_d kT int T dln dE
SUPPLY = Q * M0 * Q ** 2 / (2 * np.pi ** 2 * HBAR ** 3) * 1e-4


def layer_params(layers, polarity: str = "n", override: dict | None = None) -> list[tuple]:
    """[(k, thickness cm, barrier eV, mass m0)] from the silicon up, for the carrier of the channel, from
    [(name, k, thickness cm)]. override: {name: (barrier, mass)}."""
    out = []
    for name, k, th in layers:
        if override and name.lower() in override:
            b, m = override[name.lower()]
        elif name in MATERIALS:
            v = MATERIALS[name]
            b, m = v[:2] if polarity == "n" else v[2:]
        else:
            raise ValueError(f"gate leakage: no tunnelling barrier known for the layer {name!r}: give it with "
                             f"--ig-layer {name}:BARRIER_eV:MASS, e.g. {name}:1.5:0.2")
        out.append((float(k), float(th), float(b), float(m)))
    return out


def _wkb_layer(top, bot, m, th):
    """2 * integral of kappa over a layer whose barrier above E goes linearly from top to bot (eV)."""
    a, b = np.maximum(top, 0.0), np.maximum(bot, 0.0)
    d = top - bot
    c = 2.0 * np.sqrt(m / HB2_2M0) * th
    flat = np.abs(d) < 1e-6
    dd = np.where(flat, 1.0, d)
    return c * np.where(flat, np.sqrt(0.5 * (a + b)), (2.0 / 3.0) * (a ** 1.5 - b ** 1.5) / dd)


def transmission(E, ec_s, v_ox, layers):
    """WKB T(E). E (..., nE) and ec_s, v_ox (..., 1) in eV / V; the oxide voltage drops by thickness / k."""
    share = np.array([th / k for k, th, _, _ in layers])
    share = share / share.sum()
    s, drop = 0.0, 0.0
    for (_, th, b, m), f in zip(layers, share, strict=True):
        s = s + _wkb_layer(ec_s + b - drop - E, ec_s + b - drop - f * v_ox - E, m, th)
        drop = drop + f * v_ox
    return np.exp(-s)


def _first_level(field, mz):
    """First level (eV) of a triangular well, field in V/cm."""
    f = np.maximum(field, 0.0)
    return (HB2_2M0 / mz) ** (1 / 3) * (9 * np.pi / 8 * f) ** (2 / 3)


def current_density(ec_s, ef_s, ef_g, v_ox, layers, T=300.0, ec_g=None, bands=ELECTRONS, field=None, n_e=240,
                    ec_in=None):
    """J (A/cm^2) of carriers tunnelling from the silicon surface to the gate, > 0 for net flow into the
    gate. Arrays of points: surface band edge ec_s, Fermi levels ef_s, ef_g and (poly) gate band edge ec_g
    in eV, oxide voltage v_ox (V). field: confining field (V/cm) for the subband levels, or None. ec_in: band
    edge a few nm below the surface; where the field is too weak for levels no carriers start below it."""
    ec_s, ef_s, v_ox = (np.atleast_1d(np.asarray(v, float))[:, None] for v in (ec_s, ef_s, v_ox))
    ef_g = np.broadcast_to(np.asarray(ef_g, float), ec_s[:, 0].shape)[:, None]
    kt = KB_EV * T
    J = np.zeros(len(ec_s))
    for mz, md, g in bands:
        lo = ec_s if ec_g is None else np.maximum(ec_s, np.asarray(ec_g, float)[:, None])
        hi = np.maximum(np.maximum(ef_s, ef_g), lo) + 25 * kt
        start = lo if ec_in is None else np.maximum(lo, np.asarray(ec_in, float)[:, None])
        u = np.linspace(0, 1, n_e)[None, :] ** 1.5                       # finer at the band edge
        E = start + (np.maximum(hi, start + 25 * kt) - start) * u
        rate = _net(E, ec_s, ef_s, ef_g, v_ox, layers, kt)
        j = np.trapezoid(rate, E, axis=1)
        if field is not None:
            # discrete levels: the integral becomes a sum of T * supply * (level spacing dE/dn)
            f = np.asarray(field, float)
            n = np.arange(1, 61)[None, :] - 0.25
            e = _first_level(f[:, None], mz) * (n / 0.75) ** (2 / 3)
            r = _net(ec_s + e, ec_s, ef_s, ef_g, v_ox, layers, kt) * (ec_s + e >= lo - 1e-12)
            j = np.where(f > 5e4, np.sum(r * (2 / 3) * e / n, axis=1), j)
        J += SUPPLY * g * md * kt * j
    return J


def _net(E, ec_s, ef_s, ef_g, v_ox, layers, kt):
    """T(E) times the difference of the supply functions of the two sides."""
    sup = np.logaddexp(0, (ef_s - E) / kt) - np.logaddexp(0, (ef_g - E) / kt)
    return transmission(E, ec_s, v_ox, layers) * sup


def gate_current(dev, layers, scale: float = 1.0) -> dict:
    """Gate current of a solved DD2D device. Currents in A per cm of width, > 0 into the gate terminal (for the
    solver's electrons: channel to gate); jg(x) in A/cm^2 on the nodes xg under the gate.

    ig = igs (source overlap) + igc (channel) + igd (drain overlap); igcd is the part of igc that the
    drain supplies (linear partition), so the drain terminal carries I_D - igd - igcd."""
    s = dev
    g = (s.x >= s.xs - s.ov - 1e-12) & (s.x <= s.xd + s.ov + 1e-12)
    psi_s, psi_t = s.psi[g, s.j0], s.psi[g, 0]
    ec_s = s.eg / 2 - psi_s
    v_ox = psi_t - psi_s
    ef_g = -float(s.VG)
    # n+ / p+ poly: no states below its conduction band (at the oxide, with the poly depletion bending)
    poly = s.poly_n or any(abs(s.phi_m - v) < 1e-3 for v in (CHI_SI, CHI_SI + s.eg))
    ec_g = s.eg / 2 - psi_t if poly else None
    field = ec_in = None
    if s.quantum:
        # the carrier-free layer at the oxide bends the band down over ~1 nm even in the flat-band source and
        # drain: a dip too narrow to hold carriers, so there the band edge 2 nm below it counts
        ys = s.y[s.j0:]
        ec_in = s.eg / 2 - np.array([np.interp(2e-7, ys, v) for v in s.psi[g][:, s.j0:]])
        # field felt by the carriers: surface field less half of their own charge
        cl = np.sum(np.array([th / k for k, th, _, _ in layers]))
        fs = EPS0 * v_ox / cl / EPS_SI
        near = s.y[s.j0:] <= 15e-7
        ns = np.sum((s.n * s.vol)[g][:, s.j0:][:, near], axis=1) / s.wx[g]
        field = np.maximum(np.maximum(fs, 0.0) / 2, fs - Q * ns / (2 * EPS_SI))
        field = np.where(s.net[g, s.j0] > 0, 0.0, field)     # source and drain: bulk electrons, no levels
    j = scale * current_density(ec_s, -s.phin[g, s.j0], ef_g, v_ox, layers, s.T, ec_g,
                                ELECTRONS if s.polarity == "n" else HOLES, field, ec_in=ec_in)
    x = s.x[g]
    w = np.minimum(x + _half(x)[1], s.xd + s.ov) - np.maximum(x - _half(x)[0], s.xs - s.ov)
    i = j * w
    src, drn = x < s.xs - 1e-12, x > s.xd + 1e-12
    ch = ~(src | drn)
    part = np.clip((x - s.xs) / (s.xd - s.xs), 0, 1)
    out = dict(ig=float(i.sum()), igs=float(i[src].sum()), igc=float(i[ch].sum()), igd=float(i[drn].sum()),
               igcd=float((i * part)[ch].sum()), xg=x, jg=j)
    out["j_mid"] = float(np.interp(0.5 * (s.xs + s.xd), x, j))
    return out


def _half(x):
    h = np.diff(x) / 2
    return np.concatenate([[0.0], h]), np.concatenate([h, [0.0]])


def bsim_igc(v_g, v_aux, v_ox, toxe):
    """The BSIM4 gate-to-channel tunnelling density (A/cm^2) of an n-MOSFET with the default SiO2 parameters
    (aigc 1.36e-2, bigc 1.71e-3, cigc 0.075), toxe in cm: an independent check of the magnitude."""
    t = toxe * 1e-2
    a = 4.97232e-7 * (3e-9 / t) / t ** 2 * v_g * v_aux
    return 1e-4 * a * np.exp(-7.45669e11 * t * (1.36e-2 - 1.71e-3 * v_ox) * (1 + 0.075 * v_ox))
