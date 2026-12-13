"""Doping profiles for the 2D device (stage 1: uniform doping).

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

Text form, used by ``pmmd-sim --dope``: ``uniform:TYPE:CONC[:REGION]`` with REGION one of
``body``, ``surface:15nm``, ``layer:20nm-50nm``, ``box:10nm,50nm,0,30nm`` (lengths in nm, um or
cm; a bare number is cm).

Later stages add graded boxes, Gaussian implants, diffused (erfc) and delta profiles and
profiles read from a file.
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
    m = re.fullmatch(r"\s*([-+0-9.eE]+)\s*(nm|um|cm|m)?\s*", text)
    if not m:
        raise ValueError(f"bad length {text!r}")
    return float(m[1]) * {"nm": 1e-7, "um": 1e-4, "cm": 1.0, "m": 100.0, None: 1.0}[m[2]]


def parse(spec: str) -> Profile:
    """``uniform:TYPE:CONC[:REGION]`` -> Uniform profile (see the module docstring)."""
    parts = spec.split(":")
    kind = parts[0].strip().lower()
    if kind != "uniform":
        raise ValueError(f"unknown doping type {kind!r} (stage 1 knows: uniform)")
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
    return Uniform(species, conc, region)


# ------------------------------------------------------------------ checks
def depletion_width_max(na: float, vt: float, ni: float, vsb: float = 0.0) -> float:
    """Maximum depletion width (cm) at threshold: sqrt(2 eps_Si (2 phi_F + V_SB) / (q N_A))."""
    return math.sqrt(2 * EPS_SI * (2 * vt * math.log(na / ni) + vsb) / (Q * na))
