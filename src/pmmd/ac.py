"""Quasi-static AC small-signal analysis of the MOSFET (common source, body grounded for AC).

From the conductances and the capacitance matrix of ``DD2D.small_signal()``:

    Y11 = j w C_gg          Y12 = -j w C_gd
    Y21 = g_m - j w C_dg    Y22 = g_ds + j w C_dd

h21 = Y21 / Y11 is the short-circuit current gain; |h21| = 1 at
f_T = g_m / (2 pi sqrt(C_gg^2 - C_dg^2)), slightly above the usual g_m / (2 pi C_gg).
The quasi-static model holds up to about f_T; above it the channel charge cannot follow
(non-quasi-static effects), so the curves beyond f_T are indicative only.
"""
from __future__ import annotations

import math

import numpy as np

UF = 1e11                     # F/cm  -> fF/um
US = 1e2                      # S/cm  -> uS/um


def y_parameters(ss: dict, freqs) -> dict:
    """Y-parameters (S/cm) and h21 at the frequencies (Hz) from small_signal() values (S/cm, F/cm)."""
    w = 2 * np.pi * np.asarray(freqs, dtype=float)
    y11 = 1j * w * ss["cgg"]
    y12 = -1j * w * ss["cgd"]
    y21 = ss["gm"] - 1j * w * ss["cdg"]
    y22 = ss["gds"] + 1j * w * ss["cdd"]
    return dict(f=np.asarray(freqs, dtype=float), y11=y11, y12=y12, y21=y21, y22=y22, h21=y21 / y11)


def transit_frequency(ss: dict) -> float:
    """f_T where |h21| = 1 (Hz)."""
    den = ss["cgg"] ** 2 - ss["cdg"] ** 2
    return float(ss["gm"] / (2 * math.pi * math.sqrt(den))) if den > 0 and ss["gm"] > 0 else float("nan")


def frequencies(fmin: float, fmax: float, per_decade: int = 10) -> np.ndarray:
    n = int(round(math.log10(fmax / fmin) * per_decade)) + 1
    return np.logspace(math.log10(fmin), math.log10(fmax), n)


def in_units(ss: dict) -> dict:
    """small_signal() values in uS/um, fF/um, uA/um and fC/um."""
    out = {k: ss[k] * US for k in ("gm", "gds", "gmb")}
    out.update({k: ss[k] * UF for k in ("cgg", "cgd", "cgb", "cgs", "cdg", "cdd", "cdb")})
    out.update(id=ss["id"] * 1e2, qg=ss["qg"] * UF, qd=ss["qd"] * UF)
    return out
