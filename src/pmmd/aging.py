"""Transistor aging: traps created at the Si/SiO2 interface by bias temperature instability (BTI) and hot carriers
(HCI), and what they do to the device.

Both break Si-H bonds. The density of new traps N(x, t) along the channel comes from the stressed 2D solution:

BTI  the oxide field E_ox and the temperature, everywhere under the gate (reaction-diffusion, t^(1/6)):

         N = N_B exp[ G (E_ox - 5 MV/cm) ] exp[ -E_a / k (1/T - 1/398 K) ] (t / 10 years)^(1/6)

HCI  the current and the energy the carriers have gained, at the drain end:

         N = sum_i N_i [ I_D / (500 uA/um)  exp( -phi_i / (l F_e) + phi_i / (l F_r) )  t / 10 years ]^(1/2),  i = 1, 2

     F_e(x) = int F(x') exp(-(x - x') / l_e) dx' / l_e is the lateral field averaged over the energy relaxation
     length l_e = 65 nm upstream: a carrier has the mean energy ~ q l_e F_e, not that of the local field, and
     never more than q V_DS. l is the mean free path, F_r = 0.15 MV/cm the field at which N_i is given. Two ways to
     break a bond: one hot carrier (phi_1 = 1.5 eV, the bond energy; a narrow peak at the drain) and many colder ones
     that heat it up together (phi_2 = 0.5 eV; a broad shoulder into the channel, which costs most of the current).
     The lucky-electron model, one carrier with 3.7 eV in the local field, fails below V_DS ~ 3 V.

Each follows N0 (1 - exp(-N / N0)): only N0 = 5e12 cm^-2 bonds are there to break. The traps hold carriers of the
channel: a charge -q N for electrons (+q N for holes), always raising |V_t|, and they scatter:
mu = mu / (1 + a N), fading over the first nanometres.

The magnitudes N_B, N_i depend on the process by an order of magnitude: calibrate them (bti, hci factors) to stress
data, and with them phi_i, which set how the hot-carrier lifetime depends on V_DD. Not included: recovery of BTI
when the gate is off (the shifts are upper bounds for a switching device), the feedback of the traps on the stress,
traps emptying with the gate voltage, oxide breakdown.
"""
from __future__ import annotations

import numpy as np

from .constants import KB_EV
from .rdf import Linearized

YEAR = 365.25 * 86400.0
T_REF, E_REF = 398.0, 5.0                       # K (125 C), MV/cm
N_BTI = {"p": 4e11, "n": 1e11}                  # cm^-2 at 10 years, 125 C, 5 MV/cm
GAMMA, EA_BTI, N_EXP = 0.6, 0.1, 1 / 6          # cm/MV; eV and time exponent of N
HCI_PATHS = ((1e12, 1.5), (3e12, 0.5))          # one hot, many colder carriers: cm^-2 at 10 years; eV
I_REF, FE_REF = 5.0, 1.5e5                      # A/cm; V/cm
MFP = {"n": 6.7e-7, "p": 4.9e-7}                # cm; the reference F_r uses that of electrons
L_E, M_EXP = 65e-7, 0.5                         # cm; time exponent of the hot-carrier traps
N0 = 5e12                                       # cm^-2
ALPHA, DEPTH_IT = 2e-13, 3e-7                   # cm^2 (mobility, screened by the channel); cm (its range in depth)


def oxide_field(dev) -> np.ndarray:
    """Field (MV/cm, > 0 when the channel is on) in the SiO2 at the interface, on x; 0 outside the gate."""
    s = dev
    d = s.kd * (s.psi[:, s.j0 - 1] - s.psi[:, s.j0]) / (s.y[s.j0] - s.y[s.j0 - 1])         # D / eps0
    gate = (s.x >= s.xs - s.ov) & (s.x <= s.xd + s.ov)
    return np.where(gate, np.maximum(d, 0.0) / 3.9 * 1e-6, 0.0)


def carrier_field(dev) -> np.ndarray:
    """Energy-equivalent field F_e (V/cm) of the carriers moving along the surface from source to drain."""
    s = dev
    f = np.diff(s.phin[:, s.j0]) / np.diff(s.x)                       # driving force, no built-in fields
    out = np.zeros(s.nx)
    for i, h in enumerate(np.diff(s.x)):
        k = np.exp(-h / L_E)
        out[i + 1] = out[i] * k + max(f[i], 0.0) * (1 - k)
    return out


class Stress:
    """What a solved (stressed) device needs to know for its traps at any time."""

    def __init__(self, dev, bti: float = 1.0, hci: float = 1.0):
        s = self
        s.e_ox, s.f_e, s.i_d = oxide_field(dev), carrier_field(dev), abs(dev.drain_current())
        s.T = dev.T_map[:, 0] if dev.thermal is not None else np.full(dev.nx, dev.T)
        on = s.e_ox > 0
        s.b = np.where(on, bti * N_BTI[dev.polarity] * np.exp(GAMMA * (s.e_ox - E_REF))
                       * np.exp(-EA_BTI / KB_EV * (1 / s.T - 1 / T_REF)), 0.0)
        s.h = np.zeros(dev.nx)
        for n, phi in HCI_PATHS:
            e = -phi / MFP[dev.polarity] / np.maximum(s.f_e, 1.0) + phi / MFP["n"] / FE_REF
            s.h += np.where(on, hci * n * (s.i_d / I_REF * np.exp(np.clip(e, -700, 100))) ** M_EXP, 0.0)

    def traps(self, t: float, duty: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
        """(BTI, HCI) traps (cm^-2) along x after the time t (s), stressed for the fraction ``duty`` of it."""
        u = duty * t / (10 * YEAR)
        sat = lambda n: N0 * -np.expm1(-n / N0)
        return sat(self.b * u ** N_EXP), sat(self.h * u ** M_EXP)


def apply(dev, n=None, charge: bool = True, scatter: bool = True, alpha: float = ALPHA) -> None:
    """Put the traps n (cm^-2 on x; None removes them) into the device; the next solve uses them."""
    dev.trap_q = None if n is None or not charge else np.asarray(n, float)[:, None]
    dev.trap_mu = None if n is None or not scatter else alpha * np.asarray(n, float)


def find_vt(dev, vg: float, vds: float, i_crit: float) -> tuple[float, Linearized, dict]:
    """V_GS (V) where the drain current is i_crit (A/cm), with the linearized device there."""
    for _ in range(25):
        dev.solve_dd(vg, vds)
        lin = Linearized(dev)
        q = lin.sensitivity()
        step = np.log(i_crit / q["i"]) * q["i"] / q["gm"]
        if abs(step) < 1e-5:
            return vg, lin, q
        vg += float(np.clip(step, -0.1, 0.1))
    raise ValueError(f"aging: no V_GS found where I_D = {i_crit * 100:g} uA/um at V_DS = {vds:g} V")


def current_change(lin: Linearized, q: dict, n, alpha: float = ALPHA) -> tuple[float, float]:
    """Change of the drain current (A/cm) by the charge of the traps n and by their scattering, to first order, from
    the fresh device linearized at its bias: no new solution."""
    dev = lin.d
    old = dev.trap_q, dev.trap_mu
    di = {}
    try:
        apply(dev)
        r0, i0 = lin.residual(lin.u).ravel(), lin.current(lin.u)
        for key, kw in (("q", dict(scatter=False)), ("mu", dict(charge=False))):
            apply(dev, n, alpha=alpha, **kw)
            di[key] = float(-q["lam"] @ (lin.residual(lin.u).ravel() - r0)) + lin.current(lin.u) - i0
    finally:
        dev.trap_q, dev.trap_mu = old
    return di["q"], di["mu"]


def linear_shift(lin: Linearized, q: dict, n, alpha: float = ALPHA) -> float:
    """Shift of V_t (V) at constant current by the traps n, from the fresh device linearized at its V_t."""
    dq, dmu = current_change(lin, q, n, alpha)
    return float(-dq / q["gm"] - q["i"] / q["gm"] * np.log(max(1 + dmu / q["i"], 1e-6)))


def linear_loss(lin: Linearized, q: dict, n, alpha: float = ALPHA) -> float:
    """Relative loss of the drain current (0.1 = 10 % less) at the bias of ``lin`` by the traps n."""
    return float(-sum(current_change(lin, q, n, alpha)) / q["i"])


def lifetime(shift_of_t, limit: float, t_max: float = 1e6 * YEAR) -> float:
    """Time (s) at which the rising function shift_of_t reaches limit; inf beyond t_max."""
    lo, hi = -6.0, np.log10(t_max)
    if shift_of_t(10 ** hi) < limit:
        return float("inf")
    if shift_of_t(10 ** lo) > limit:
        return 10 ** lo
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if shift_of_t(10 ** mid) > limit else (mid, hi)
    return 10 ** (0.5 * (lo + hi))
