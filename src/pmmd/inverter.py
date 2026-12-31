"""CMOS inverter from two simulated devices: voltage transfer curve, gain, noise margins.

The n- and p-MOSFET are each simulated once on a grid of biases (a ``Table``: I(V_G, V_D) with
V_G, V_D in [0, V_DD]; for the p-MOSFET these are the source-referenced V_SG, V_SD and I_SD).
The inverter output at input V_in is the V_out where the two drain currents are equal
(Kirchhoff's current law at the output node, no load current):

    W_n I_n(V_GS = V_in, V_DS = V_out) = W_p I_p(V_SG = V_DD - V_in, V_SD = V_DD - V_out)

The left side rises and the right side falls with V_out, so there is one root in [0, V_DD]
(brentq). Between grid points the current is interpolated with monotone cubics (PCHIP): along
V_G in log10(I), so the subthreshold exponential is followed, and along V_D in I, with I = 0 at
V_D = 0. A different W_p/W_n needs no new simulation.

Quantities (standard definitions):
  V_M          switching threshold, V_out = V_in
  gain         dV_out/dV_in; the peak is at V_M
  V_IL, V_IH   input voltages where the gain is -1 (lowest and highest)
  V_OH, V_OL   output voltages at V_IL and V_IH
  NM_L, NM_H   noise margins V_IL - V_OL and V_OH - V_IH
  I_sc         current through both devices (short-circuit current), peak near V_M
  W_p/W_n for V_M = V_DD/2:  I_n(V_DD/2, V_DD/2) / I_p(V_DD/2, V_DD/2)
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

I_MIN = 1e-12            # uA/um: currents below this are taken as this (log interpolation)


@dataclass
class Table:
    """Drain current i[g, d] (uA/um) at gate voltages vg[g] and drain voltages vd[d] (V).
    vd[0] must be 0 (where i = 0); vg and vd increasing."""
    vg: np.ndarray
    vd: np.ndarray
    i: np.ndarray

    def __post_init__(self):
        from scipy.interpolate import PchipInterpolator
        self.vg = np.asarray(self.vg, float)
        self.vd = np.asarray(self.vd, float)
        self.i = np.asarray(self.i, float)
        if self.i.shape != (len(self.vg), len(self.vd)):
            raise ValueError(f"table shape {self.i.shape} does not match {len(self.vg)} V_G x {len(self.vd)} V_D")
        if len(self.vg) < 3 or len(self.vd) < 3:
            raise ValueError("a table needs at least 3 gate and 3 drain voltages")
        if abs(self.vd[0]) > 1e-12 or np.any(np.diff(self.vg) <= 0) or np.any(np.diff(self.vd) <= 0):
            raise ValueError("table voltages must increase and the drain voltages start at 0")
        self._log = PchipInterpolator(self.vg, np.log10(np.maximum(self.i[:, 1:], I_MIN)), axis=0)

    def along_vd(self, vg: float):
        """I(V_D) at gate voltage vg: a monotone interpolant over [0, max V_D]."""
        from scipy.interpolate import PchipInterpolator
        g = float(np.clip(vg, self.vg[0], self.vg[-1]))
        i = np.concatenate([[0.0], 10.0 ** self._log(g)])
        return PchipInterpolator(self.vd, i)

    def __call__(self, vg: float, vd: float) -> float:
        return float(self.along_vd(vg)(float(np.clip(vd, 0.0, self.vd[-1]))))


class Shifted:
    """The table of the same device with |V_t| higher by dvt: I(V_G - dvt, V_D). Below the table the subthreshold line
    is continued, above it the last slope of the current."""

    def __init__(self, t: Table, dvt: float):
        self.t, self.dvt, self.vg, self.vd = t, float(dvt), t.vg, t.vd

    def along_vd(self, vg: float):
        from scipy.interpolate import PchipInterpolator
        t, g = self.t, vg - self.dvt
        if t.vg[0] <= g <= t.vg[-1]:
            return t.along_vd(g)
        a, b = (0, 1) if g < t.vg[0] else (-2, -1)
        x = (g - t.vg[a]) / (t.vg[b] - t.vg[a])
        ia, ib = np.maximum(t.i[a, 1:], I_MIN), np.maximum(t.i[b, 1:], I_MIN)
        i = ia * (ib / ia) ** x if a == 0 else ia + (ib - ia) * x
        return PchipInterpolator(t.vd, np.concatenate([[0.0], np.maximum(i, 0.0)]))

    def __call__(self, vg: float, vd: float) -> float:
        return float(self.along_vd(vg)(float(np.clip(vd, 0.0, self.vd[-1]))))


def discharge(t, vdd: float) -> float:
    """Time to move the output by V_DD/2 through one transistor, per load capacitance (V/(uA/um))."""
    v = np.linspace(vdd / 2, vdd, 101)
    return float(np.trapezoid(1 / t.along_vd(vdd)(v), v))


def spread(tn, tp, vdd: float, ratio: float, sigma_n: float, sigma_p: float, n: int = 500, seed: int = 1,
           curves: int = 60) -> dict:
    """n inverters whose transistors have independent Gaussian V_t shifts: V_M, noise margins, delays relative to the
    nominal gate; ``vout`` of the first ``curves`` of them. A gate without a noise margin counts in ``failed``."""
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((n, 2)) * [sigma_n, sigma_p]
    t0 = discharge(tn, vdd), discharge(tp, vdd)
    step = vdd / 200

    def one(a, b):
        vi, vo, i = vtc(a, b, vdd, ratio, step=step)
        try:
            m = metrics(vi, vo, i, vdd, vm=switching_point(a, b, vdd, ratio))
        except ValueError:                                  # the curves do not cross: stuck at 0 or 1
            m = dict.fromkeys(("vm", "nml", "nmh"), float("nan"))
        return vi, vo, dict(vm=m["vm"], nml=m["nml"], nmh=m["nmh"], t_fall=discharge(a, vdd) / t0[0],
                            t_rise=discharge(b, vdd) / t0[1])
    vin, vo, nom = one(tn, tp)
    rows, keep = [], []
    for dn, dp in z:
        _, o, m = one(Shifted(tn, dn), Shifted(tp, dp))
        rows.append(m)
        if len(keep) < curves:
            keep.append(o)
    out = {k: np.array([r[k] for r in rows]) for k in nom}
    out.update(vin=vin, vout=keep, nominal={**nom, "vout": vo}, dvt_n=z[:, 0], dvt_p=z[:, 1],
               failed=int(np.sum(~np.isfinite(out["nml"]))))
    return out


def parse_sigma(text: str) -> tuple[float, float]:
    """'20mV' or '20mV,15mV' (or volts) -> (sigma_n, sigma_p) in V."""
    out = []
    for u in str(text).split(","):
        u = u.strip()
        try:
            v = float(u[:-2]) * 1e-3 if u.lower().endswith("mv") else float(u.rstrip("vV"))
        except ValueError:
            v = -1.0
        if not 0 < v < 0.5:
            raise ValueError(f"--sigma-vt: '{u}' is not a spread between 0 and 0.5 V (e.g. 20mV or 20mV,15mV)")
        out.append(v)
    if len(out) > 2:
        raise ValueError("--sigma-vt: give one value, or two (n, p)")
    return out[0], out[-1]


def vtc(tn: Table, tp: Table, vdd: float, ratio: float = 1.0, vin=None, step: float = 0.005):
    """Inverter output and current along V_in: (vin, vout, i_sc) with i_sc in uA per um of W_n
    (W_p = ratio x W_n)."""
    from scipy.optimize import brentq
    _check(tn, tp, vdd)
    vin = np.round(np.arange(0.0, vdd + step / 2, step), 12) if vin is None else np.asarray(vin, float)
    vout, isc = np.empty_like(vin), np.empty_like(vin)
    for k, v in enumerate(vin):
        n_, p_ = tn.along_vd(v), tp.along_vd(vdd - v)
        def f(vo, n_=n_, p_=p_):                                # rises with V_out
            return float(n_(vo)) - ratio * float(p_(vdd - vo))
        lo, hi = f(0.0), f(vdd)
        vout[k] = 0.0 if lo >= 0 else vdd if hi <= 0 else brentq(f, 0.0, vdd, xtol=1e-9)
        isc[k] = float(n_(vout[k]))
    return vin, vout, isc


def switching_point(tn: Table, tp: Table, vdd: float, ratio: float = 1.0) -> float:
    """V_M: the V with W_n I_n(V, V) = W_p I_p(V_DD - V, V_DD - V)."""
    from scipy.optimize import brentq
    _check(tn, tp, vdd)
    h = lambda v: tn(v, v) - ratio * tp(vdd - v, vdd - v)              # noqa: E731 - rises with V
    return float(brentq(h, 0.0, vdd, xtol=1e-9))


def symmetric_ratio(tn: Table, tp: Table, vdd: float) -> float:
    """W_p/W_n that puts V_M at V_DD/2."""
    h = vdd / 2
    return tn(h, h) / tp(h, h)


def metrics(vin, vout, isc, vdd: float, vm: float | None = None) -> dict:
    """V_M, gain, V_IL, V_IH, V_OH, V_OL, NM_L, NM_H and the peak short-circuit current."""
    vin, vout, isc = (np.asarray(x, float) for x in (vin, vout, isc))
    gain = np.gradient(vout, vin)
    if vm is None:
        d = vout - vin
        k = int(np.nonzero(np.diff(np.sign(d)) != 0)[0][0])
        vm = float(vin[k] - d[k] * (vin[k + 1] - vin[k]) / (d[k + 1] - d[k]))
    below = gain <= -1.0
    out = dict(vdd=vdd, vm=vm, gain_max=float(-gain.min()), vin_gain_max=float(vin[np.argmin(gain)]),
               isc_max=float(isc.max()), vin_isc_max=float(vin[np.argmax(isc)]))
    if below.any():
        k0, k1 = int(np.argmax(below)), int(len(below) - 1 - np.argmax(below[::-1]))
        vil = _cross(vin, gain, k0 - 1, k0) if k0 > 0 else float(vin[0])
        vih = _cross(vin, gain, k1, k1 + 1) if k1 < len(vin) - 1 else float(vin[-1])
        voh, vol = float(np.interp(vil, vin, vout)), float(np.interp(vih, vin, vout))
        out.update(vil=vil, vih=vih, voh=voh, vol=vol, nml=vil - vol, nmh=voh - vih)
    else:                              # never a gain of 1: no regenerative region, no noise margins
        out.update({k: float("nan") for k in ("vil", "vih", "voh", "vol", "nml", "nmh")})
    return out


def _cross(x, y, a: int, b: int, level: float = -1.0) -> float:
    """x where y crosses ``level`` between points a and b (linear)."""
    if y[b] == y[a]:
        return float(x[a])
    return float(x[a] + (level - y[a]) * (x[b] - x[a]) / (y[b] - y[a]))


def _check(tn: Table, tp: Table, vdd: float) -> None:
    for name, t in (("n", tn), ("p", tp)):
        if t.vg[0] > 1e-9 or t.vg[-1] < vdd - 1e-9 or t.vd[-1] < vdd - 1e-9:
            raise ValueError(f"the {name}-MOSFET table covers V_G {t.vg[0]:g}..{t.vg[-1]:g} V and V_D up to "
                             f"{t.vd[-1]:g} V; the inverter needs 0..V_DD = {vdd:g} V for both")


def parse_ratios(text: str) -> list:
    """--wp-wn: comma list of W_p/W_n values and/or 'auto' (the ratio for V_M = V_DD/2)."""
    out = []
    for part in str(text).split(","):
        part = part.strip().lower()
        if part == "auto":
            out.append("auto")
            continue
        try:
            r = float(part)
        except ValueError:
            raise ValueError(f"--wp-wn: '{part}' is not a number or 'auto'") from None
        if not r > 0:
            raise ValueError(f"--wp-wn must be > 0, got {r:g}")
        out.append(r)
    if not out:
        raise ValueError("--wp-wn needs at least one value")
    return out


def write_table(path, t: Table, p_type: bool) -> None:
    """A table as CSV: one row per gate voltage, one column per drain voltage."""
    import csv
    g, dname, iname = ("VSG", "VSD", "ISD") if p_type else ("VGS", "VDS", "ID")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([f"{g}_V"] + [f"{iname}_uA_per_um_{dname}_{v:g}V" for v in t.vd])
        for vg, row in zip(t.vg, t.i, strict=True):
            w.writerow([f"{vg:.6g}"] + [f"{x:.6g}" for x in row])


def read_table(path) -> Table:
    import csv
    import re
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    if len(rows) < 2:
        raise ValueError(f"{path}: empty table")
    vd = []
    for h in rows[0][1:]:
        m = re.search(r"_(-?[0-9.eE+-]+)V$", h)
        if not m:
            raise ValueError(f"{path}: column '{h}' does not end in _<V_D>V")
        vd.append(float(m.group(1)))
    data = np.array([[float(x) for x in r] for r in rows[1:] if r])
    return Table(data[:, 0], np.array(vd), data[:, 1:])
