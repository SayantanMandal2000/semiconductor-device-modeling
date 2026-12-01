"""One-dimensional MOS electrostatics (p-type substrate, potentials from the neutral bulk).

Book: Ch. 10-13; Appendix C.3 (first-integral method), Appendix F (capacitances).
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import brentq

from .constants import CHI_SI, EG_SI_300, EPS_OX, EPS_SI, NI_SI_300, Q, phi_t


def fermi_potential(Na: float, ni: float = NI_SI_300, T: float = 300.0) -> float:
    """Bulk Fermi potential phi_f = phi_t ln(Na/ni) in V."""
    return phi_t(T) * np.log(Na / ni)


def cox(tox: float, eps: float = EPS_OX) -> float:
    """Oxide capacitance per area eps/t_ox in F/cm^2 (t_ox in cm)."""
    return eps / tox


def gamma_body(Na: float, tox: float, eps_ox: float = EPS_OX) -> float:
    """Body-effect coefficient gamma = sqrt(2 eps_si q Na) / C_ox in V^0.5."""
    return np.sqrt(2 * EPS_SI * Q * Na) / cox(tox, eps_ox)


def qs_exact(phis, Na: float, ni: float = NI_SI_300, T: float = 300.0, electrons: bool = True):
    """Total semiconductor charge per area (C/cm^2) from the first integral of Poisson's equation.

    Q_s = -sign(phi_s) sqrt(2 eps q Na phi_t) * [ (e^{-phi_s/phi_t} + phi_s/phi_t - 1)
          + e^{-2 phi_f/phi_t} (e^{phi_s/phi_t} - phi_s/phi_t - 1) ]^{1/2}.
    Valid in accumulation, depletion and inversion. ``electrons=False`` drops the
    electron term (depletion + holes only), used for high-frequency C-V.
    """
    vt = phi_t(T)
    ps = np.asarray(phis, dtype=float)
    pf = fermi_potential(Na, ni, T)
    s = np.exp(-ps / vt) + ps / vt - 1
    if electrons:
        s = s + np.exp(-2 * pf / vt) * (np.exp(ps / vt) - ps / vt - 1)
    return -np.sign(ps) * np.sqrt(2 * EPS_SI * Q * Na * vt * np.maximum(s, 0.0))


def phis_depletion(vgb, Na: float, tox: float, vfb: float = 0.0):
    """Surface potential in depletion/weak inversion (closed form, valid up to ~2 phi_f).

    phi_s = V' + gamma^2/2 - gamma sqrt(V' + gamma^2/4) with V' = V_gb - V_fb.
    """
    g = gamma_body(Na, tox)
    v = np.asarray(vgb, dtype=float) - vfb
    return v + g**2 / 2 - g * np.sqrt(v + g**2 / 4)


def phis_exact(vgb: float, Na: float, tox: float, vfb: float = 0.0, ni: float = NI_SI_300,
               T: float = 300.0) -> float:
    """Surface potential from the exact charge balance V_gb = V_fb + phi_s - Q_s/C_ox."""
    c = cox(tox)
    f = lambda p: vfb + p - qs_exact(p, Na, ni, T) / c - vgb
    return brentq(f, -2.0, 3.0, xtol=1e-12)


def threshold_voltage(Na: float, tox: float, vfb: float = 0.0, vsb: float = 0.0,
                      ni: float = NI_SI_300, T: float = 300.0) -> float:
    """Long-channel n-MOS threshold V_t = V_fb + 2 phi_f + gamma sqrt(2 phi_f + V_sb) (V_sb relative)."""
    pf = fermi_potential(Na, ni, T)
    return vfb + 2 * pf + gamma_body(Na, tox) * np.sqrt(2 * pf + vsb)


def body_factor(Na: float, tox: float, vsb: float = 0.0, ni: float = NI_SI_300, T: float = 300.0) -> float:
    """Body factor m = 1 + C_dm/C_ox = 1 + gamma / (2 sqrt(2 phi_f + V_sb))."""
    pf = fermi_potential(Na, ni, T)
    return 1 + gamma_body(Na, tox) / (2 * np.sqrt(2 * pf + vsb))


def max_depletion_width(Na: float, ni: float = NI_SI_300, T: float = 300.0, vsb: float = 0.0) -> float:
    """W_dm = sqrt(2 eps_si (2 phi_f + V_sb) / (q Na)) in cm."""
    return np.sqrt(2 * EPS_SI * (2 * fermi_potential(Na, ni, T) + vsb) / (Q * Na))


def debye_length(N: float, T: float = 300.0) -> float:
    """Extrinsic Debye length sqrt(eps_si phi_t / (q N)) in cm."""
    return np.sqrt(EPS_SI * phi_t(T) / (Q * N))


def flatband_voltage(Na: float, gate: str = "n+poly", phi_m: float | None = None,
                     ni: float = NI_SI_300, T: float = 300.0, Qox: float = 0.0, tox: float = 1e-6) -> float:
    """Flat-band voltage V_fb = phi_ms - Q_ox/C_ox for a p-substrate.

    gate: 'n+poly' (phi_m = chi), 'p+poly' (phi_m = chi + E_g), or 'metal' with ``phi_m`` in eV.
    """
    pf = fermi_potential(Na, ni, T)
    phi_s = CHI_SI + EG_SI_300 / 2 + pf
    phi_m = {"n+poly": CHI_SI, "p+poly": CHI_SI + EG_SI_300}.get(gate, phi_m)
    if phi_m is None:
        raise ValueError("give phi_m for a metal gate")
    return phi_m - phi_s - Qox / cox(tox)


def cv_curve(vgb, Na: float, tox: float, vfb: float = 0.0, mode: str = "hf", ni: float = NI_SI_300,
             T: float = 300.0):
    """Gate capacitance per area (F/cm^2) versus V_gb.

    mode 'lf': quasi-static (inversion electrons follow the signal).
    mode 'hf': inversion charge frozen; the depletion capacitance is pinned at its
    strong-inversion value for phi_s > 2 phi_f.
    """
    c = cox(tox)
    pf = fermi_potential(Na, ni, T)
    vgb = np.atleast_1d(np.asarray(vgb, dtype=float))
    out = np.empty_like(vgb)
    for i, v in enumerate(vgb):
        p = phis_exact(v, Na, tox, vfb, ni, T)
        h = 1e-5
        if mode == "lf":
            cs = abs(qs_exact(p + h, Na, ni, T) - qs_exact(p - h, Na, ni, T)) / (2 * h)
        else:
            pp = min(p, 2 * pf)
            qp = qs_exact(pp + h, Na, ni, T, electrons=False)
            qm = qs_exact(pp - h, Na, ni, T, electrons=False)
            cs = abs(qp - qm) / (2 * h)
        out[i] = 1 / (1 / c + 1 / max(cs, 1e-30))
    return out


def dqinv_dvgb(cox_: float, cinv, cdep):
    """Rate of change of inversion charge with gate voltage: C_ox C_inv / (C_ox + C_inv + C_dep)."""
    return cox_ * cinv / (cox_ + cinv + cdep)


def check_depletion_range(phis, Na: float, ni: float = NI_SI_300, T: float = 300.0) -> None:
    """Warn if a depletion-only formula is used beyond ~2 phi_f."""
    if np.any(np.asarray(phis) > 2 * fermi_potential(Na, ni, T) + 2 * phi_t(T)):
        warnings.warn("phi_s beyond 2 phi_f: depletion formula neglects inversion charge", stacklevel=2)
