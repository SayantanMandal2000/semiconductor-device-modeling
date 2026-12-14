"""Doping profiles for the 2D device (stage 1: uniform; stage 2: graded boxes; stage 3:
Gaussian implants).

A device's doping is a list of profiles. Each profile has a species, ``"n"`` (donors) or
``"p"`` (acceptors), and gives a non-negative concentration (cm^-3) on the mesh; the solver
uses

    N_D = sum of the n profiles,   N_A = sum of the p profiles,
    net = N_D - N_A,               total = N_D + N_A   (for doping-dependent mobility).

Regions (all in the silicon, y >= 0 below the gate oxide; x along the channel):

    Region.body()                   all silicon
    Region.surface(depth)           0 <= y <= depth
    Region.layer(y1, y2)            y1 <= y <= y2 (a buried slab)
    Region.box(x1, x2, y1, y2)      a rectangle

Profiles:

    Uniform(species, conc, region)              constant in a region, sharp edges
    Box(species, conc, x1, x2, y1, y2, sig)     rectangle with error-function edges of width sig;
                                                an edge at +-inf is open (no grading there)
    Gaussian(species, dose, rp, drp, x1, x2, sig_x)
                                                ion implant: Gaussian in depth (dose in cm^-2,
                                                projected range rp, straggle drp), optionally
                                                through a mask window x1..x2 with lateral
                                                straggle sig_x
    SourceDrain(...)                            the built-in n+ source and drain (two graded boxes)

A graded box is a product of edge functions, one per side:

    N(x, y) = conc * e(x - x1) * e(x2 - x) * e(y - y1) * e(y2 - y),    e(u) = erfc(-u / sig) / 2

so N = conc deep inside, conc/2 on an edge and conc/4 at a corner; sig = 0 gives sharp edges.
Its dose is conc (x2 - x1)(y2 - y1) when the box is much larger than sig.

Text form, used by ``pmmd-sim --dope`` (lengths in nm, um or cm; a bare number is cm):

    uniform:TYPE:CONC[:REGION]            REGION = body | surface:15nm | layer:20nm-50nm |
                                                   box:10nm,50nm,0,30nm
    gauss:TYPE:DOSE:RP:DRP[:X1,X2[:SIGX]] Gaussian implant: DOSE in cm^-2, peak depth RP,
                                          straggle DRP; optional mask window X1,X2 (xs/xd
                                          allowed) with lateral straggle SIGX (default 0)
    box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA]     graded box, SIGMA default 0 (sharp); X1 or Y1 may be
                                          -inf and X2 or Y2 inf for an open edge; X1 and X2 may be
                                          given from the source or drain edge: xs+8nm, xd-15nm
                                          (the box then follows the device when L or lsd change)

x is measured from the left (source) side wall, y down from the silicon surface; the source
edge is at x = lsd and the drain edge at x = lsd + L.

A Gaussian implant is

    N(x, y) = DOSE / (sqrt(2 pi) DRP) * exp(-(y - RP)^2 / (2 DRP^2)) * w(x),
    w(x) = e(x - X1) e(X2 - x) with e(u) = erfc(-u / (sqrt(2) SIGX)) / 2   (w = 1 without a window)

so its peak is DOSE / (2.507 DRP) at y = RP. The part of the Gaussian above the silicon
surface (y < 0) lies in the oxide and is dropped: ``Gaussian.dose_in_silicon()`` gives what
is left.

Later stages add diffused (erfc) and delta profiles and profiles read from a file.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

import numpy as np
from scipy.special import erfc

from .constants import EPS_SI, Q

SPECIES = ("n", "p")


@dataclass(frozen=True)
class Region:
    """A rectangle in the silicon (cm); None means unbounded on that side."""
    kind: str = "body"
    x1: float | None = None
    x2: float | None = None
    y1: float | None = None
    y2: float | None = None

    @classmethod
    def body(cls) -> Region:
        return cls("body")

    @classmethod
    def surface(cls, depth: float) -> Region:
        return cls("surface", y1=0.0, y2=float(depth))

    @classmethod
    def layer(cls, y1: float, y2: float) -> Region:
        if y2 <= y1:
            raise ValueError(f"layer needs y1 < y2, got {y1} and {y2}")
        return cls("layer", y1=float(y1), y2=float(y2))

    @classmethod
    def box(cls, x1: float, x2: float, y1: float, y2: float) -> Region:
        if x2 <= x1 or y2 <= y1:
            raise ValueError("box needs x1 < x2 and y1 < y2")
        return cls("box", float(x1), float(x2), float(y1), float(y2))

    def mask(self, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
        eps = 1e-12
        m = Y > -eps                                           # silicon only
        if self.x1 is not None:
            m &= X >= self.x1 - eps
        if self.x2 is not None:
            m &= X <= self.x2 + eps
        if self.y1 is not None:
            m &= Y >= self.y1 - eps
        if self.y2 is not None:
            m &= Y <= self.y2 + eps
        return m

    def describe(self) -> str:
        nm = lambda v: f"{v * 1e7:g}nm"
        if self.kind == "body":
            return "body"
        if self.kind == "surface":
            return f"surface:{nm(self.y2)}"
        if self.kind == "layer":
            return f"layer:{nm(self.y1)}-{nm(self.y2)}"
        return f"box:{nm(self.x1)},{nm(self.x2)},{nm(self.y1)},{nm(self.y2)}"


@dataclass
class Profile:
    """Base class: a doping profile of one species."""
    species: str

    def __post_init__(self):
        if self.species not in SPECIES:
            raise ValueError(f"species must be 'n' or 'p', got {self.species!r}")

    def concentration(self, X: np.ndarray, Y: np.ndarray) -> np.ndarray:     # pragma: no cover
        raise NotImplementedError

    def describe(self) -> str:                                                 # pragma: no cover
        raise NotImplementedError


@dataclass
class Uniform(Profile):
    """Constant concentration ``conc`` (cm^-3) in ``region``."""
    conc: float = 0.0
    region: Region = field(default_factory=Region.body)

    def __post_init__(self):
        super().__post_init__()
        if not self.conc >= 0:
            raise ValueError(f"concentration must be >= 0, got {self.conc}")

    def concentration(self, X, Y):
        return np.where(self.region.mask(X, Y), float(self.conc), 0.0)

    def describe(self) -> str:
        return f"uniform:{self.species}:{self.conc:.3g}:{self.region.describe()}"


def _edge(u, sig: float):
    """Edge function: 1 for u >> sig, 1/2 at u = 0, 0 for u << -sig; a step when sig = 0."""
    if sig > 0:
        return 0.5 * erfc(-u / sig)
    return np.where(u >= 0, 1.0, 0.0)


@dataclass
class Box(Profile):
    """Rectangle x1 <= x <= x2, y1 <= y <= y2 with error-function edges of width ``sig`` (cm);
    infinite limits are open edges. ``sig = 0`` gives sharp edges."""
    conc: float = 0.0
    x1: float = -math.inf
    x2: float = math.inf
    y1: float = -math.inf
    y2: float = math.inf
    sig: float = 0.0
    x1_ref: str | None = None          # "xs" / "xd": x1 is an offset from that S/D edge
    x2_ref: str | None = None

    def __post_init__(self):
        super().__post_init__()
        if not self.conc >= 0:
            raise ValueError(f"concentration must be >= 0, got {self.conc}")
        if self.x1_ref or self.x2_ref:                  # checked once bound to a device
            if not self.y2 > self.y1:
                raise ValueError(f"box needs y1 < y2, got {self.y1}, {self.y2}")
        elif not (self.x2 > self.x1 and self.y2 > self.y1):
            raise ValueError(f"box needs x1 < x2 and y1 < y2, got {self.x1}, {self.x2}, {self.y1}, {self.y2}")
        if not self.sig >= 0:
            raise ValueError(f"sigma must be >= 0, got {self.sig}")

    def bind(self, xs: float, xd: float) -> Box:
        """This box on a device with source edge xs and drain edge xd (resolves xs/xd offsets)."""
        if not (self.x1_ref or self.x2_ref):
            return self
        edge = {"xs": xs, "xd": xd}
        x1 = self.x1 + edge[self.x1_ref] if self.x1_ref else self.x1
        x2 = self.x2 + edge[self.x2_ref] if self.x2_ref else self.x2
        return Box(self.species, self.conc, x1, x2, self.y1, self.y2, self.sig)

    def concentration(self, X, Y):
        s = self
        if s.x1_ref or s.x2_ref:
            raise ValueError("box with xs/xd positions must be bound to a device first (Box.bind)")
        f = np.full(np.shape(X), float(s.conc))
        for lo, hi, U in ((s.x1, s.x2, X), (s.y1, s.y2, Y)):
            if math.isfinite(lo):
                f = f * _edge(U - lo, s.sig)
            if math.isfinite(hi):
                f = f * _edge(hi - U, s.sig)
        return f

    def describe(self) -> str:
        def nm(v, ref=None):
            if ref:
                return ref + (f"{v * 1e7:+g}nm" if v else "")
            return f"{v * 1e7:g}nm" if math.isfinite(v) else ("inf" if v > 0 else "-inf")
        return (f"box:{self.species}:{self.conc:.3g}:{nm(self.x1, self.x1_ref)},{nm(self.x2, self.x2_ref)},"
                f"{nm(self.y1)},{nm(self.y2)}"
                f":sigma={self.sig * 1e7:g}nm")


def _x_positions(toks: list[str]) -> tuple[list[float], list[str | None]]:
    """x tokens ('30nm', '-inf', 'xs+8nm', 'xd') -> (values, references)."""
    v, refs = [], []
    for tok in toks:
        m = re.fullmatch(r"\s*(xs|xd)\s*(?:([+-])\s*(.+))?", tok.strip().lower())
        if m:
            refs.append(m[1])
            v.append(0.0 if m[2] is None else (1 if m[2] == "+" else -1) * _len(m[3]))
        else:
            refs.append(None)
            v.append(_len(tok))
    return v, refs


def _nm(v, ref=None) -> str:
    if ref:
        return ref + (f"{v * 1e7:+g}nm" if v else "")
    return f"{v * 1e7:g}nm" if math.isfinite(v) else ("inf" if v > 0 else "-inf")


@dataclass
class Gaussian(Profile):
    """Ion implant: Gaussian in depth, optionally through a mask window x1..x2 (cm) with
    lateral straggle ``sig_x``. ``dose`` in cm^-2, ``rp`` and ``drp`` in cm."""
    dose: float = 0.0
    rp: float = 0.0
    drp: float = 1e-7
    x1: float = -math.inf
    x2: float = math.inf
    sig_x: float = 0.0
    x1_ref: str | None = None
    x2_ref: str | None = None

    def __post_init__(self):
        super().__post_init__()
        if not self.dose > 0:
            raise ValueError(f"implant dose must be > 0 cm^-2, got {self.dose}")
        if not self.drp > 0:
            raise ValueError(f"implant straggle must be > 0, got {self.drp}")
        if not self.sig_x >= 0:
            raise ValueError(f"lateral straggle must be >= 0, got {self.sig_x}")
        if not (self.x1_ref or self.x2_ref) and not self.x2 > self.x1:
            raise ValueError(f"implant window needs x1 < x2, got {self.x1}, {self.x2}")

    @property
    def peak(self) -> float:
        """Peak concentration (cm^-3) = dose / (sqrt(2 pi) drp)."""
        return self.dose / (math.sqrt(2 * math.pi) * self.drp)

    def dose_in_silicon(self) -> float:
        """Dose below the silicon surface (cm^-2): the part at y < 0 is in the oxide."""
        return self.dose * 0.5 * float(erfc(-self.rp / (math.sqrt(2) * self.drp)))

    def bind(self, xs: float, xd: float) -> Gaussian:
        if not (self.x1_ref or self.x2_ref):
            return self
        edge = {"xs": xs, "xd": xd}
        x1 = self.x1 + edge[self.x1_ref] if self.x1_ref else self.x1
        x2 = self.x2 + edge[self.x2_ref] if self.x2_ref else self.x2
        return Gaussian(self.species, self.dose, self.rp, self.drp, x1, x2, self.sig_x)

    def concentration(self, X, Y):
        s = self
        if s.x1_ref or s.x2_ref:
            raise ValueError("implant with xs/xd positions must be bound to a device first (Gaussian.bind)")
        f = s.peak * np.exp(-((np.asarray(Y) - s.rp) ** 2) / (2 * s.drp ** 2))
        sx = math.sqrt(2) * s.sig_x
        if math.isfinite(s.x1):
            f = f * _edge(np.asarray(X) - s.x1, sx)
        if math.isfinite(s.x2):
            f = f * _edge(s.x2 - np.asarray(X), sx)
        return f

    def describe(self) -> str:
        text = f"gauss:{self.species}:{self.dose:.3g}:{self.rp * 1e7:g}nm:{self.drp * 1e7:g}nm"
        if math.isfinite(self.x1) or math.isfinite(self.x2) or self.x1_ref or self.x2_ref:
            text += f":{_nm(self.x1, self.x1_ref)},{_nm(self.x2, self.x2_ref)}:{self.sig_x * 1e7:g}nm"
        return text


@dataclass
class SourceDrain(Profile):
    """The default n+ source and drain: boxes from the side walls to the channel edges x_s and x_d,
    down to the junction depth x_j, with error-function edges of width ``sig`` (cm)."""
    conc: float = 1e20
    xs: float = 40e-7
    xd: float = 140e-7
    xj: float = 20e-7
    sig: float = 3e-7

    def concentration(self, X, Y):
        s = self
        return s.conc * 0.25 * (erfc((X - s.xs) / s.sig) * erfc((Y - s.xj) / s.sig)
                                + erfc((s.xd - X) / s.sig) * erfc((Y - s.xj) / s.sig))

    def describe(self) -> str:
        return f"source/drain:{self.species}:{self.conc:.3g}:xj={self.xj * 1e7:g}nm:sigma={self.sig * 1e7:g}nm"


def sum_species(profiles: list[Profile], X, Y) -> tuple[np.ndarray, np.ndarray]:
    """(N_D, N_A) on the mesh, silicon only (zero in the oxide)."""
    nd = np.zeros_like(X, dtype=float)
    na = np.zeros_like(X, dtype=float)
    si = Y > -1e-12
    for p in profiles:
        c = np.where(si, p.concentration(X, Y), 0.0)
        if p.species == "n":
            nd = nd + c
        else:
            na = na + c
    return nd, na


# ------------------------------------------------------------------ text form (CLI)
def _len(text: str) -> float:
    if text.strip().lower() in ("inf", "+inf", "-inf"):
        return -math.inf if text.strip().startswith("-") else math.inf
    m = re.fullmatch(r"\s*([-+0-9.eE]+)\s*(nm|um|cm|m)?\s*", text)
    if not m:
        raise ValueError(f"bad length {text!r}")
    return float(m[1]) * {"nm": 1e-7, "um": 1e-4, "cm": 1.0, "m": 100.0, None: 1.0}[m[2]]


def parse(spec: str) -> Profile:
    """``uniform:...`` or ``box:...`` text -> profile (see the module docstring)."""
    parts = spec.split(":")
    kind = parts[0].strip().lower()
    if kind == "box":
        return _parse_box(spec, parts)
    if kind in ("gauss", "gaussian"):
        return _parse_gauss(spec, parts)
    if kind != "uniform":
        raise ValueError(f"unknown doping type {kind!r} (known: uniform, box, gauss)")
    if len(parts) < 3:
        raise ValueError(f"expected uniform:TYPE:CONC[:REGION], got {spec!r}")
    species, conc = parts[1].strip().lower(), float(parts[2])
    region = Region.body()
    if len(parts) > 3:
        rk = parts[3].strip().lower()
        arg = ":".join(parts[4:]) if len(parts) > 4 else ""
        if rk == "body":
            region = Region.body()
        elif rk == "surface":
            region = Region.surface(_len(arg))
        elif rk == "layer":
            a, b = arg.split("-") if arg.count("-") == 1 else (None, None)
            if a is None:
                raise ValueError(f"layer needs y1-y2, e.g. layer:20nm-50nm, got {arg!r}")
            region = Region.layer(_len(a), _len(b))
        elif rk == "box":
            v = [_len(t) for t in arg.split(",")]
            if len(v) != 4:
                raise ValueError(f"box needs x1,x2,y1,y2, got {arg!r}")
            region = Region.box(*v)
        else:
            raise ValueError(f"unknown region {rk!r}: body, surface:D, layer:Y1-Y2, box:X1,X2,Y1,Y2")
    for v in (region.x1, region.x2, region.y1, region.y2):
        if v is not None and not math.isfinite(v):
            raise ValueError("inf limits are only allowed in box:TYPE:CONC:... profiles")
    return Uniform(species, conc, region)


def _parse_box(spec: str, parts: list[str]) -> Box:
    if len(parts) not in (4, 5):
        raise ValueError(f"expected box:TYPE:CONC:X1,X2,Y1,Y2[:SIGMA], got {spec!r}")
    species, conc = parts[1].strip().lower(), float(parts[2])
    toks = parts[3].split(",")
    if len(toks) != 4:
        raise ValueError(f"box needs X1,X2,Y1,Y2, got {parts[3]!r}")
    refs = []
    v = []
    for k, tok in enumerate(toks):
        m = re.fullmatch(r"\s*(xs|xd)\s*(?:([+-])\s*(.+))?", tok.strip().lower()) if k < 2 else None
        if m:
            refs.append(m[1])
            v.append(0.0 if m[2] is None else (1 if m[2] == "+" else -1) * _len(m[3]))
        else:
            refs.append(None)
            v.append(_len(tok))
    sig = 0.0
    if len(parts) == 5:
        arg = parts[4].strip()
        sig = _len(arg.split("=", 1)[1] if arg.lower().startswith("sigma=") else arg)
    return Box(species, conc, *v, sig=sig, x1_ref=refs[0], x2_ref=refs[1])


def _parse_gauss(spec: str, parts: list[str]) -> Gaussian:
    if len(parts) not in (5, 6, 7):
        raise ValueError(f"expected gauss:TYPE:DOSE:RP:DRP[:X1,X2[:SIGX]], got {spec!r}")
    species, dose = parts[1].strip().lower(), float(parts[2])
    rp, drp = _len(parts[3]), _len(parts[4])
    x, refs, sig_x = [-math.inf, math.inf], [None, None], 0.0
    if len(parts) >= 6:
        toks = parts[5].split(",")
        if len(toks) != 2:
            raise ValueError(f"implant window needs X1,X2, got {parts[5]!r}")
        x, refs = _x_positions(toks)
    if len(parts) == 7:
        sig_x = _len(parts[6])
    return Gaussian(species, dose, rp, drp, x[0], x[1], sig_x, x1_ref=refs[0], x2_ref=refs[1])


def bind(profiles: list[Profile], xs: float, xd: float) -> list[Profile]:
    """Profiles placed on a device: positions given relative to the S/D edges become absolute."""
    return [p.bind(xs, xd) if hasattr(p, "bind") else p for p in profiles]


# ------------------------------------------------------------------ checks
def depletion_width_max(na: float, vt: float, ni: float, vsb: float = 0.0) -> float:
    """Maximum depletion width (cm) at threshold: sqrt(2 eps_Si (2 phi_F + V_SB) / (q N_A))."""
    return math.sqrt(2 * EPS_SI * (2 * vt * math.log(na / ni) + vsb) / (Q * na))
