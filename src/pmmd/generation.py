"""Leakage generated in the silicon: band-to-band tunnelling (GIDL) and Shockley-Read-Hall (SRH).

GIDL. An electron tunnels from the valence band to the conduction band where the bands bend by more
than the gap E_g within a few nm: at the drain surface under the gate for V_GS <= 0 and high V_DS. From
every point the line along the electric field is followed until the potential has risen by E_g / q; its
length L_t gives the mean field F = E_g / (q L_t) of Kane's rate for silicon (phonon-assisted)

    G = A (F / 1 V/cm)^2.5 exp(-B / F) (f_v - f_c),      A = 4e14 cm^-3 s^-1, B = 1.9e7 V/cm (300 K),

f_v, f_c being the occupancies of the valence state at the start and of the conduction state at the
end. No current flows where the bands do not bend by E_g, nor at zero bias (both would be wrong with
the local field alone).

SRH. Midgap defects: G = (n_i^2 - n p) / (tau_p (n + n_i) + tau_n (p + n_i)), with the lifetimes
tau = tau_max / (1 + N / 1e16 cm^-3), and shortened in a strong field by trap-assisted tunnelling, 1 + Gamma
(Hurkx et al., IEEE TED 39, 331, 1992):

    Gamma = (dE / kT) int_0^1 exp(dE u / kT - K u^1.5) du,   K = 4/3 sqrt(2 m_t dE^3) / (q hbar F),

m_t = 0.25 m0, separately for the electron and the hole; dE = E_g / 2, or the band bending available along
the field if that is less (a hole at the surface cannot tunnel out of the surface).

Both are post-processing: the generated electrons go to the drain and the holes to the body, without feedback
on the solution. Impact ionization is not included. In a p-MOSFET (solved mirrored) the two carriers swap.
"""
from __future__ import annotations

import numpy as np

from .constants import Q

BTBT_A, BTBT_B, BTBT_P = 4e14, 1.9e7, 2.5      # Kane, phonon-assisted, silicon (Hurkx 1992)
EG_300 = 1.12                                  # eV; B scales with E_g^1.5
TAU_N, TAU_P, N_SRH = 1e-5, 3e-6, 1e16         # SRH lifetimes (s) of electrons, holes in light doping; roll-off (cm^-3)
M_TAT = 0.25                                   # tunnelling mass of the trap-assisted process, m0
HB2_2M0 = 0.0380998e-14                        # hbar^2 / (2 m0 q), V cm^2
STEP, REACH = 0.25e-7, 30e-7                   # step and longest length of the tunnelling path, cm


def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(np.clip(x, -500, 500)))


def _bilinear(x, y, f, px, py):
    """f(x_i, y_j) at the points (px, py) inside the grid."""
    i = np.clip(np.searchsorted(x, px, side="right") - 1, 0, len(x) - 2)
    j = np.clip(np.searchsorted(y, py, side="right") - 1, 0, len(y) - 2)
    u, v = (px - x[i]) / (x[i + 1] - x[i]), (py - y[j]) / (y[j + 1] - y[j])
    return ((1 - u) * (1 - v) * f[i, j] + u * (1 - v) * f[i + 1, j] + (1 - u) * v * f[i, j + 1]
            + u * v * f[i + 1, j + 1])


def tunnel_length(x, y, psi, eg):
    """Length (cm) of the path from every node along the field (towards rising psi) over which psi rises by
    eg, and the coordinates of its end; inf where the bands do not bend that much inside the silicon."""
    ex, ey = np.gradient(psi, x, y)
    f = np.hypot(ex, ey)
    length = np.full(psi.shape, np.inf)
    end_x, end_y = np.zeros(psi.shape), np.zeros(psi.shape)
    # candidates only: somewhere in the silicon the potential must be higher by eg, within reach
    ok = (f * REACH > eg) & (psi + eg <= psi.max())
    i, j = np.nonzero(ok)
    if not len(i):
        return length, end_x, end_y
    dx, dy = ex[ok] / f[ok], ey[ok] / f[ok]
    s = np.arange(1, int(REACH / STEP) + 1) * STEP
    px, py = x[i][:, None] + dx[:, None] * s, y[j][:, None] + dy[:, None] * s
    inside = (px >= x[0]) & (px <= x[-1]) & (py >= y[0]) & (py <= y[-1])
    rise = np.where(inside, _bilinear(x, y, psi, np.clip(px, x[0], x[-1]), np.clip(py, y[0], y[-1])), -np.inf)
    rise = rise - psi[ok][:, None]
    rise[~np.logical_and.accumulate(inside, axis=1)] = -np.inf           # the path ends at the oxide
    hit = rise >= eg
    has = hit.any(axis=1)
    k = np.argmax(hit, axis=1)
    r1 = rise[np.arange(len(k)), k]
    r0 = np.where(k > 0, rise[np.arange(len(k)), np.maximum(k - 1, 0)], 0.0)
    lt = s[k] - STEP * np.where(has, (r1 - eg) / np.where(has, np.maximum(r1 - r0, 1e-12), 1.0), 0.0)
    length[i[has], j[has]] = lt[has]
    end_x[i[has], j[has]] = (x[i] + dx * lt)[has]
    end_y[i[has], j[has]] = (y[j] + dy * lt)[has]
    return length, end_x, end_y


def kane(field, a=BTBT_A, b=BTBT_B):
    """Band-to-band generation rate (cm^-3 s^-1) at a uniform field (V/cm)."""
    f = np.maximum(np.asarray(field, float), 1.0)
    return a * f ** BTBT_P * np.exp(-b / f)


def available_bending(x, y, psi, limit):
    """(rise, drop) of the potential (V, at most ``limit``) along the field from every node, forwards and
    backwards, inside the silicon: the energy an electron / a hole can gain by tunnelling out of a trap there."""
    ex, ey = np.gradient(psi, x, y)
    f = np.maximum(np.hypot(ex, ey), 1e-30)
    xx, yy = np.meshgrid(x, y, indexing="ij")
    out = []
    for sg in (1.0, -1.0):
        best, alive = np.zeros(psi.shape), f > 1e4
        for s in np.arange(1, int(REACH / 1e-7) + 1) * 1e-7:
            px, py = xx + sg * ex / f * s, yy + sg * ey / f * s
            alive &= (px >= x[0]) & (px <= x[-1]) & (py >= y[0]) & (py <= y[-1])
            v = _bilinear(x, y, psi, np.clip(px, x[0], x[-1]), np.clip(py, y[0], y[-1]))
            best = np.where(alive, np.maximum(best, sg * (v - psi)), best)
        out.append(np.minimum(best, limit))
    return out


def tat_factor(field, vt, de):
    """Hurkx field-enhancement Gamma for a trap from which a carrier can tunnel over the energy de (eV)."""
    de = np.asarray(de, float)
    k = 4 / 3 * np.sqrt(M_TAT / HB2_2M0) * de ** 1.5 / np.maximum(np.asarray(field, float), 1.0)
    u = np.linspace(0, 1, 201)
    e = (de / vt)[..., None] * u - k[..., None] * u ** 1.5
    return de / vt * np.trapezoid(np.exp(np.clip(e, -700, 700)), u, axis=-1)


def leakage(dev, a: float = BTBT_A, b: float = BTBT_B, tau: float | None = None, tat: bool = True) -> dict:
    """Leakage generated in a solved DD2D device. Currents in A per cm of width (> 0: electrons into the drain,
    holes into the body): i_gidl, i_srh; g_gidl, g_srh are the rates (cm^-3 s^-1) on x and y (cm, from the
    surface). tau: lifetime of both carriers in light doping (s) instead of the defaults."""
    s, j0 = dev, dev.j0
    x, y = s.x, s.y[j0:] - s.y[j0]
    psi, n, p = s.psi[:, j0:], s.n[:, j0:], s.hole_density()[:, j0:]
    phin, vol = s.phin[:, j0:], s.vol[:, j0:]
    vb = s.VB if s.VB is not None else s.vb
    # band to band
    lt, xe, ye = tunnel_length(x, y, psi, s.eg)
    on = np.isfinite(lt)
    g_b = np.zeros(psi.shape)
    if on.any():
        ev = -s.eg / 2 - psi[on]                                    # valence band at the start = conduction at the end
        fv = _sigmoid((ev + vb) / s.vt)
        fc = _sigmoid((ev + _bilinear(x, y, phin, xe[on], ye[on])) / s.vt)
        g_b[on] = kane(s.eg / lt[on], a, b * (s.eg / EG_300) ** 1.5) * (fv - fc)
    # Shockley-Read-Hall
    nd = np.abs(s.net[:, j0:])
    tn, tp = (TAU_N, TAU_P) if tau is None else (tau, tau)
    if s.polarity == "p":
        tn, tp = tp, tn
    roll = 1 + nd / N_SRH
    ex, ey = np.gradient(psi, x, y)
    if tat:
        up, down = available_bending(x, y, psi, s.eg / 2)
        f = np.hypot(ex, ey)
        tn, tp = tn / (1 + tat_factor(f, s.vt, up)), tp / (1 + tat_factor(f, s.vt, down))
    # n p / n_i^2 from the quasi-Fermi levels: with the quantum correction the densities at the oxide are lowered
    # even in equilibrium, and n_i^2 - n p would count that as generation
    g_s = s.ni ** 2 * -np.expm1(np.clip((vb - phin) / s.vt, -500, 50)) / ((tp * (n + s.ni) + tn * (p + s.ni)) / roll)
    g_s = np.maximum(g_s, 0.0)                                       # generation only
    return dict(i_gidl=float(Q * np.sum(g_b * vol)), i_srh=float(Q * np.sum(g_s * vol)), g_gidl=g_b, g_srh=g_s,
                x=x, y=y, f_max=float(np.max(s.eg / lt[on])) if on.any() else 0.0)
