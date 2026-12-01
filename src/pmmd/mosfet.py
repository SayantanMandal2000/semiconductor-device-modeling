"""Four-terminal MOSFET models: I-V, velocity saturation, subthreshold, capacitances.

Book: Ch. 14-17, 21; Appendix C.4 (separation of variables for channel current).
All currents in A for width W and length L in cm; mu in cm^2/V s; cox in F/cm^2.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from .constants import phi_t


def id_square_law(vds, vov, W: float, L: float, mu: float, cox: float, m: float = 1.0):
    """Long-channel bulk-charge (m-model) current, all ON regions.

    Linear:      I = mu C_ox (W/L) (V_ov V_ds - m V_ds^2 / 2)   for V_ds < V_ov/m
    Saturation:  I = mu C_ox (W/L) V_ov^2 / (2m)
    Zero for V_ov <= 0 (subthreshold is handled by ``id_subthreshold``).
    """
    vds = np.asarray(vds, dtype=float)
    vov = np.maximum(np.asarray(vov, dtype=float), 0.0)
    v = np.minimum(vds, vov / m)
    return mu * cox * W / L * (vov * v - m / 2 * v**2)


def vdsat_vsat(vov, L, mu: float = 300.0, vsat: float = 1e7, m: float = 1.2):
    """Saturation voltage with velocity saturation (n = 1 law), rationalised root.

    V_Dsat = (2 V_ov / m) / (1 + sqrt(1 + xi)),  xi = (mu/(L vsat)) (2 V_ov/m).
    Long-channel limit: V_ov/m.
    """
    xi = mu / (np.asarray(L, dtype=float) * vsat) * 2 * np.asarray(vov, dtype=float) / m
    return (2 * np.asarray(vov) / m) / (1 + np.sqrt(1 + xi))


def idsat_vsat(vov, L, W: float = 1e-4, cox: float = 1.727e-6, mu: float = 300.0, vsat: float = 1e7,
               m: float = 1.2):
    """Saturation current with velocity saturation: W C_ox vsat V_ov (sqrt(1+xi) - 1)/(sqrt(1+xi) + 1).

    Equivalent to W C_ox (V_ov - m V_Dsat) vsat: drain-end charge moving at vsat.
    """
    vov = np.asarray(vov, dtype=float)
    xi = mu / (np.asarray(L, dtype=float) * vsat) * 2 * vov / m
    s = np.sqrt(1 + xi)
    return W * cox * vsat * vov * (s - 1) / (s + 1)


def id_vsat(vds, vov, L, W: float = 1e-4, cox: float = 1.727e-6, mu: float = 300.0, vsat: float = 1e7,
            m: float = 1.2):
    """Drain current with the n = 1 velocity-saturation law, clamped beyond V_Dsat."""
    v = np.minimum(np.asarray(vds, dtype=float), vdsat_vsat(vov, L, mu, vsat, m))
    return mu * cox * W / L * (vov - m / 2 * v) * v / (1 + mu * v / (L * vsat))


def id_vsat_numeric(vds: float, vov: float, L: float, n: float = 2.0, W: float = 1e-4, cox: float = 1.727e-6,
                    mu: float = 300.0, vsat: float = 1e7, m: float = 1.2) -> float:
    """Drain current for a general velocity-field sharpness n by integrating the channel.

    Inverts v(F) at each channel potential and finds I such that int dV/F(V) = L.
    Saturation occurs when the drain-end carriers reach vsat.
    """
    def F_of_v(v):
        r = np.clip(v / vsat, 0, 1 - 1e-15)
        return (v / mu) / (1 - r**n) ** (1 / n)

    def length(I, Vd):
        return quad(lambda V: 1.0 / F_of_v(I / (W * cox * (vov - m * V))), 0, Vd, limit=200,
                    epsabs=0, epsrel=1e-10)[0]

    def imax(Vd):
        return W * cox * (vov - m * Vd) * vsat * (1 - 1e-12)

    vd_sat = brentq(lambda Vd: length(imax(Vd), Vd) - L, 1e-6, vov / m * (1 - 1e-9), xtol=1e-12)
    if vds >= vd_sat:
        return imax(vd_sat)
    return brentq(lambda I: length(I, vds) - L, 1e-16, imax(vds) * (1 - 1e-13), xtol=1e-18, rtol=1e-13)


def id_subthreshold(vgs_minus_vt, vds, W: float, L: float, mu: float, cox: float, m: float, T: float = 300.0):
    """Subthreshold diffusion current: mu C_ox (W/L)(m-1) phi_t^2 e^{V_ov/(m phi_t)} (1 - e^{-V_ds/phi_t})."""
    vt = phi_t(T)
    return mu * cox * W / L * (m - 1) * vt**2 * np.exp(np.asarray(vgs_minus_vt) / (m * vt)) * \
        (1 - np.exp(-np.asarray(vds) / vt))


def subthreshold_swing(m: float, T: float = 300.0) -> float:
    """Subthreshold swing m phi_t ln10 in V/decade (>= 59.5 mV/dec at 300 K)."""
    return m * phi_t(T) * np.log(10)


def meyer_capacitances(vds, vov, W: float, L: float, cox: float, m: float = 1.0):
    """Meyer intrinsic capacitances (C_gs, C_gd) in F; both -> WLC_ox/2 at V_ds = 0.

    In saturation C_gs -> (2/3) W L C_ox and C_gd -> 0.
    """
    vds = np.minimum(np.asarray(vds, dtype=float), vov / m)
    C = W * L * cox
    cgs = 2 / 3 * C * (1 - ((vov - m * vds) / (2 * vov - m * vds)) ** 2)
    cgd = 2 / 3 * C * (1 - (vov / (2 * vov - m * vds)) ** 2)
    return cgs, cgd


def gate_charge_saturation(Lg_over_L: float = 1.0) -> float:
    """Gated fraction of the saturation channel charge, in units of W L C_ox V_ov.

    (2/3)[1 - (1 - L_g/L)^{3/2}]; equals 2/3 for a fully gated channel (2020 end-sem Q3).
    """
    return 2 / 3 * (1 - (1 - Lg_over_L) ** 1.5)


def ward_dutton_partition_sat() -> tuple[float, float]:
    """Fractions of the saturation channel charge assigned to (source, drain): (0.6, 0.4)."""
    x = np.linspace(0, 1, 200001)
    q = np.sqrt(1 - x)
    qd = np.trapezoid(x * q, x) / np.trapezoid(q, x)
    return 1 - qd, qd


def transit_frequency(gm, cgg):
    """Intrinsic transit frequency f_T = g_m / (2 pi C_gg) in Hz."""
    return np.asarray(gm) / (2 * np.pi * np.asarray(cgg))
