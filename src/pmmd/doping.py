"""Doping profiles for the 2D device (stage 1: uniform; stage 2: graded boxes; stage 3:
Gaussian implants; stage 4: diffusion and anneals).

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

Diffusion (stage 4), with the diffusion length L_D = sqrt(D t):

    erfc:TYPE:NS:LD[:window=X1,X2]      constant-source diffusion N = NS erfc(y / (2 L_D))
    drive:TYPE:DOSE:LD[:window=X1,X2]   limited-source drive-in, N = DOSE / (sqrt(pi) L_D)
                                        exp(-y^2 / (4 L_D^2)) (dose conserved, reflecting surface)
    ...:anneal=LD                       on gauss/pearson/implant: an anneal after the implant
                                        broadens it, dR_p^2 -> dR_p^2 + 2 L_D^2 (lateral too)

LD is a length (8nm) or a thermal step TEMP/TIME (1000C/30s, 1273K/2min): L_D = sqrt(D t)
with the intrinsic diffusivity D = D0 exp(-Ea / kT) of the species (B, P, As; default B for
p, P for n, or species=As). Transient enhanced diffusion is not modelled.

Delta layers and measured profiles (stage 5 and 6):

    delta:TYPE:DOSE:DEPTH[:width=1nm][:window=X1,X2][:anneal=LD]
                                        a sheet of DOSE (cm^-2) at DEPTH (delta doping, ground
                                        plane); drawn as a Gaussian of straggle WIDTH (default
                                        1 nm) so the grid can resolve it
    file:TYPE:PATH[:col=2][:depth=nm][:scale=1][:background=0][:shift=0][:window=X1,X2]
         [:lateral=0][:anneal=LD]       a depth profile read from a CSV / text file (SIMS, a TCAD
                                        export): column 1 depth (unit DEPTH, default nm), column
                                        COL the concentration (cm^-3, times SCALE, minus
                                        BACKGROUND, e.g. the SIMS floor); lines with #
                                        and a text header are skipped. Log-linear interpolation;
                                        above the first point the first value, below the last 0.
                                        SHIFT moves it down (e.g. a screen oxide that was
                                        stripped: shift=-5nm). anneal=LD diffuses it numerically
                                        (Gaussian kernel of variance 2 LD^2, reflecting surface).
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

    def depth_profile(self, Y):
        """Concentration (cm^-3) against depth, before the mask window."""
        return self.peak * np.exp(-((np.asarray(Y) - self.rp) ** 2) / (2 * self.drp ** 2))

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
        f = s.depth_profile(Y)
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


def _pearson4_shape(s, drp: float, gamma: float, beta: float):
    """Unnormalised Pearson IV density at s = y - R_p for straggle drp, skewness gamma and
    kurtosis beta (Hobler/Gibbons form: d ln f / ds = (s - a) / (b0 + b1 s + b2 s^2))."""
    A = 10 * beta - 12 * gamma ** 2 - 18
    a = -gamma * drp * (beta + 3) / A
    b0 = -drp ** 2 * (4 * beta - 3 * gamma ** 2) / A
    b1 = a
    b2 = -(2 * beta - 3 * gamma ** 2 - 6) / A
    disc = 4 * b0 * b2 - b1 ** 2
    if not disc > 0:
        raise ValueError(f"skewness {gamma} and kurtosis {beta} are not a Pearson IV pair "
                         f"(need a larger kurtosis, e.g. {pearson4_beta(gamma):.2f})")
    q = np.sqrt(disc)
    lnf = (np.log(np.abs(b0 + b1 * s + b2 * s ** 2)) / (2 * b2)
           - (b1 / b2 + 2 * a) / q * np.arctan((2 * b2 * s + b1) / q))
    return np.exp(lnf - np.max(lnf))


def pearson4_beta(gamma: float) -> float:
    """Default kurtosis for a skewness: just inside the Pearson IV region,
    max(3 + 1.5 gamma^2, boundary + 0.2), boundary = (39 g^2 + 48 + 6 (g^2 + 4)^1.5) / (32 - g^2)."""
    g2 = gamma ** 2
    boundary = (39 * g2 + 48 + 6 * (g2 + 4) ** 1.5) / (32 - g2)
    return max(3 + 1.5 * g2, boundary + 0.2)


@dataclass
class Pearson(Gaussian):
    """Skewed implant profile (Pearson IV): moments R_p (mean), drp (standard deviation),
    gamma (skewness; boron < 0, deep tail) and beta (kurtosis, default from pearson4_beta).
    The depth profile is normalised numerically so that its integral over all y is the dose."""
    gamma: float = 0.0
    beta: float | None = None

    def __post_init__(self):
        super().__post_init__()
        if self.beta is None:
            self.beta = pearson4_beta(self.gamma)
        if not -2.5 < self.gamma < 2.5:
            raise ValueError(f"skewness must be between -2.5 and 2.5, got {self.gamma}")
        _pearson4_shape(np.zeros(1), self.drp, self.gamma, self.beta)      # validates the pair
        y = self.rp + self.drp * np.linspace(-15, 15, 30001)
        f = _pearson4_shape(y - self.rp, self.drp, self.gamma, self.beta)
        self._norm = float(np.trapezoid(f, y))
        self._ygrid, self._fgrid = y, f

    def depth_profile(self, Y):
        """Concentration (cm^-3) against depth, before the mask window."""
        f = _pearson4_shape(np.asarray(Y) - self.rp, self.drp, self.gamma, self.beta)
        return self.dose * f / self._norm

    @property
    def peak(self) -> float:
        return float(self.dose * self._fgrid.max() / self._norm)

    def dose_in_silicon(self) -> float:
        y, f = self._ygrid, self._fgrid
        return float(self.dose * np.trapezoid(np.where(y >= 0, f, 0.0), y) / self._norm)

    def bind(self, xs: float, xd: float) -> Pearson:
        if not (self.x1_ref or self.x2_ref):
            return self
        g = Gaussian.bind(self, xs, xd)
        return Pearson(self.species, self.dose, self.rp, self.drp, g.x1, g.x2, self.sig_x,
                       gamma=self.gamma, beta=self.beta)

    def describe(self) -> str:
        text = (f"pearson:{self.species}:{self.dose:.3g}:{self.rp * 1e7:g}nm:{self.drp * 1e7:g}nm:"
                f"{self.gamma:g}:{self.beta:.4g}")
        if math.isfinite(self.x1) or math.isfinite(self.x2) or self.x1_ref or self.x2_ref:
            text += f":{_nm(self.x1, self.x1_ref)},{_nm(self.x2, self.x2_ref)}:{self.sig_x * 1e7:g}nm"
        return text


# --------------------------------------------------------------------- implant by species and energy
# Projected range R_p / straggle dR_p (nm) in silicon from LSS theory, 5-200 keV (the 5 keV row
# extrapolated); interpolated log-log in energy. Source: the LSS table of the semirai ion-implant
# calculator, which agrees with the textbook range charts (B 100 keV: 0.30 / 0.07 um; P 100 keV:
# 0.12 / 0.045 um; As 100 keV: about 0.06 um). BF2+ gives the boron atom 11/49 of its energy.
RANGE_TABLE = {
    "B":  [(5, 17, 10), (10, 33, 17), (20, 66, 28), (50, 161, 50), (100, 299, 71), (200, 523, 96)],
    "P":  [(5, 8, 4), (10, 14, 7), (20, 25, 12), (50, 61, 26), (100, 124, 46), (200, 254, 78)],
    "As": [(5, 6, 2), (10, 10, 4), (20, 16, 6), (50, 32, 12), (100, 58, 21), (200, 110, 38)],
}
SPECIES_TYPE = {"B": "p", "BF2": "p", "P": "n", "As": "n"}


def implant_range(species: str, energy_kev: float) -> tuple[float, float]:
    """(R_p, dR_p) in cm for an implant of ``species`` (B, BF2, P, As) at ``energy_kev`` keV."""
    sp = {k.lower(): k for k in SPECIES_TYPE}.get(species.strip().lower())
    if sp is None:
        raise ValueError(f"unknown implant species {species!r} (known: {', '.join(SPECIES_TYPE)})")
    e = energy_kev * (11 / 49 if sp == "BF2" else 1.0)
    table = RANGE_TABLE["B" if sp == "BF2" else sp]
    lo, hi = table[0][0], table[-1][0]
    if not lo <= e <= hi:
        what = f"{energy_kev:g} keV BF2 ({e:.3g} keV for boron)" if sp == "BF2" else f"{energy_kev:g} keV"
        raise ValueError(f"{what} is outside the range table ({lo}-{hi} keV for {sp if sp != 'BF2' else 'B'})")
    E = np.log([r[0] for r in table])
    rp = float(np.exp(np.interp(np.log(e), E, np.log([r[1] for r in table]))))
    drp = float(np.exp(np.interp(np.log(e), E, np.log([r[2] for r in table]))))
    return rp * 1e-7, drp * 1e-7


def implant(species: str, energy_kev: float, dose: float, screen: float = 0.0, tilt_deg: float = 0.0,
            window: tuple = (-math.inf, math.inf), window_refs: tuple = (None, None),
            lateral: float | None = None, gamma: float | None = None, beta: float | None = None) -> Gaussian:
    """A process-style implant: range from the table, then

    screen    oxide thickness (cm) the ions pass first (a screen oxide, removed afterwards): the
              profile moves up by ``screen`` (equal stopping in SiO2 and Si assumed) and the part
              that stops in the oxide is lost;
    tilt      angle (degrees) from the wafer normal, positive towards +x (the drain side):
              depth R_p cos(t), straggle sqrt((dR_p cos t)^2 + (dR_lat sin t)^2), and the window
              shifts by R_p sin(t) - this is how a halo implant reaches under the gate edge;
    lateral   lateral straggle under the mask edge (default dR_p, a common approximation);
    gamma     skewness: given, a Pearson IV profile instead of a Gaussian (boron: negative).
    """
    rp0, drp0 = implant_range(species, energy_kev)
    lat = drp0 if lateral is None else lateral
    t = math.radians(tilt_deg)
    rp = rp0 * math.cos(t) - screen
    drp = math.hypot(drp0 * math.cos(t), lat * math.sin(t))
    shift = rp0 * math.sin(t)
    sig_x = math.hypot(lat * math.cos(t), drp0 * math.sin(t))
    x1, x2 = window[0] + shift, window[1] + shift
    finite = math.isfinite(window[0]) or math.isfinite(window[1]) or any(window_refs)
    if not finite:
        sig_x = 0.0
    kind = SPECIES_TYPE[{k.lower(): k for k in SPECIES_TYPE}[species.strip().lower()]]
    if gamma is None:
        return Gaussian(kind, dose, rp, drp, x1, x2, sig_x, x1_ref=window_refs[0], x2_ref=window_refs[1])
    return Pearson(kind, dose, rp, drp, x1, x2, sig_x, x1_ref=window_refs[0], x2_ref=window_refs[1],
                   gamma=gamma, beta=beta)


# ------------------------------------------------------------------ diffusion (stage 4)
# Intrinsic diffusivities in silicon, D = D0 exp(-Ea / kT): D0 in cm^2/s, Ea in eV
# (Plummer, Deal, Griffin, "Silicon VLSI Technology", Table 7-5; boron at 1000 C: 1.5e-14 cm^2/s).
DIFFUSIVITY = {"B": (0.76, 3.46), "P": (3.85, 3.66), "As": (0.066, 3.44)}
KB_EV_K = 8.617333e-5


def diffusivity(species: str, temp_k: float) -> float:
    """Intrinsic diffusivity (cm^2/s) of B, P or As in silicon at ``temp_k`` kelvin."""
    sp = {k.lower(): k for k in DIFFUSIVITY}.get(species.strip().lower().replace("bf2", "b"))
    if sp is None:
        raise ValueError(f"no diffusivity for {species!r} (known: {', '.join(DIFFUSIVITY)})")
    if not 600 <= temp_k <= 1700:
        raise ValueError(f"anneal temperature {temp_k - 273.15:.0f} C is outside 327-1427 C")
    d0, ea = DIFFUSIVITY[sp]
    return d0 * math.exp(-ea / (KB_EV_K * temp_k))


def _temperature(text: str) -> float:
    m = re.fullmatch(r"\s*([0-9.eE+-]+)\s*(c|k)\s*", text.lower())
    if not m:
        raise ValueError(f"temperature must end in C or K, e.g. 1000C, got {text!r}")
    return float(m[1]) + (273.15 if m[2] == "c" else 0.0)


def _duration(text: str) -> float:
    m = re.fullmatch(r"\s*([0-9.eE+-]+)\s*(s|ms|min|h)\s*", text.lower())
    if not m:
        raise ValueError(f"time must end in s, ms, min or h, e.g. 30s, got {text!r}")
    v = float(m[1]) * {"s": 1.0, "ms": 1e-3, "min": 60.0, "h": 3600.0}[m[2]]
    if v < 0:
        raise ValueError(f"time must be >= 0, got {text!r}")
    return v


def diffusion_length(text: str, species: str) -> float:
    """L_D = sqrt(D t) (cm) from a length ('8nm') or a thermal step ('1000C/30s')."""
    if "/" in text:
        temp, time_ = text.split("/", 1)
        return math.sqrt(diffusivity(species, _temperature(temp)) * _duration(time_))
    v = _len(text)
    if v < 0:
        raise ValueError(f"diffusion length must be >= 0, got {text!r}")
    return v


def _default_species(kind: str) -> str:
    return "B" if kind == "p" else "P"


@dataclass
class Diffused(Profile):
    """Diffusion from the surface, optionally through a mask window x1..x2 (lateral diffusion
    under the mask edge with the same L_D).

    mode "erfc":  constant surface concentration ``ns``: N = ns erfc(y / (2 ld))
    mode "drive": limited source ``dose`` (cm^-2), reflecting surface:
                  N = dose / (sqrt(pi) ld) exp(-y^2 / (4 ld^2))"""
    mode: str = "erfc"
    value: float = 0.0                 # ns (cm^-3) for erfc, dose (cm^-2) for drive
    ld: float = 1e-7                   # diffusion length sqrt(D t), cm
    x1: float = -math.inf
    x2: float = math.inf
    x1_ref: str | None = None
    x2_ref: str | None = None
    source: str | None = None

    def __post_init__(self):
        super().__post_init__()
        if self.mode not in ("erfc", "drive"):
            raise ValueError(f"diffusion mode must be erfc or drive, got {self.mode!r}")
        if not self.value > 0:
            raise ValueError(f"{'surface concentration' if self.mode == 'erfc' else 'dose'} must be > 0")
        if not self.ld > 0:
            raise ValueError(f"diffusion length must be > 0, got {self.ld}")
        if not (self.x1_ref or self.x2_ref) and not self.x2 > self.x1:
            raise ValueError(f"diffusion window needs x1 < x2, got {self.x1}, {self.x2}")

    @property
    def surface_concentration(self) -> float:
        return self.value if self.mode == "erfc" else self.value / (math.sqrt(math.pi) * self.ld)

    def dose_in_silicon(self) -> float:
        """Dose (cm^-2): 2 ns L_D / sqrt(pi) for erfc (grows with time), the source dose for drive."""
        return 2 * self.value * self.ld / math.sqrt(math.pi) if self.mode == "erfc" else self.value

    def junction_depth(self, background: float) -> float:
        """Depth (cm) where the profile falls to ``background`` (1D, far from the window edges)."""
        ns = self.surface_concentration
        if background >= ns:
            return 0.0
        if self.mode == "erfc":
            from scipy.special import erfcinv
            return 2 * self.ld * float(erfcinv(background / ns))
        return 2 * self.ld * math.sqrt(math.log(ns / background))

    def depth_profile(self, Y):
        y = np.maximum(np.asarray(Y, float), 0.0)
        if self.mode == "erfc":
            return self.value * erfc(y / (2 * self.ld))
        return self.value / (math.sqrt(math.pi) * self.ld) * np.exp(-(y ** 2) / (4 * self.ld ** 2))

    def bind(self, xs: float, xd: float) -> Diffused:
        if not (self.x1_ref or self.x2_ref):
            return self
        edge = {"xs": xs, "xd": xd}
        x1 = self.x1 + edge[self.x1_ref] if self.x1_ref else self.x1
        x2 = self.x2 + edge[self.x2_ref] if self.x2_ref else self.x2
        return Diffused(self.species, self.mode, self.value, self.ld, x1, x2, source=self.source)

    def concentration(self, X, Y):
        s = self
        if s.x1_ref or s.x2_ref:
            raise ValueError("diffusion with xs/xd positions must be bound to a device first (bind)")
        f = s.depth_profile(Y)
        w = 2 * s.ld                       # lateral diffusion under the mask edge: erfc(u / 2 L_D) / 2
        if math.isfinite(s.x1):
            f = f * _edge(np.asarray(X) - s.x1, w)
        if math.isfinite(s.x2):
            f = f * _edge(s.x2 - np.asarray(X), w)
        return f

    def describe(self) -> str:
        v = f"{self.value:.3g}"
        text = f"{self.mode}:{self.species}:{v}:{self.ld * 1e7:g}nm"
        if math.isfinite(self.x1) or math.isfinite(self.x2) or self.x1_ref or self.x2_ref:
            text += f":window={_nm(self.x1, self.x1_ref)},{_nm(self.x2, self.x2_ref)}"
        return text


@dataclass
class Delta(Gaussian):
    """Delta (sheet) doping: ``dose`` cm^-2 at depth ``rp``, drawn with straggle ``drp`` (the
    layer width; default 1 nm). Same model as an implant; only the text form differs."""

    def bind(self, xs: float, xd: float) -> Delta:
        g = Gaussian.bind(self, xs, xd)
        return self if g is self else Delta(g.species, g.dose, g.rp, g.drp, g.x1, g.x2, g.sig_x)

    def describe(self) -> str:
        text = f"delta:{self.species}:{self.dose:.3g}:{self.rp * 1e7:g}nm:width={self.drp * 1e7:g}nm"
        if math.isfinite(self.x1) or math.isfinite(self.x2) or self.x1_ref or self.x2_ref:
            text += f":window={_nm(self.x1, self.x1_ref)},{_nm(self.x2, self.x2_ref)}"
        return text


def read_profile(path: str, col: int = 2, depth_unit: float = 1e-7) -> tuple[np.ndarray, np.ndarray]:
    """(depth cm, concentration cm^-3) from a CSV or whitespace text file: column 1 depth,
    column ``col`` (1-based) concentration. Comment lines (#) and text header lines are skipped."""
    import pathlib
    f = pathlib.Path(path)
    if not f.is_file():
        raise ValueError(f"cannot read profile file {f}: no such file (a relative path is taken from the "
                         "working directory, or from the library's folder for a library type)")
    rows = []
    for k, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        toks = [x for x in re.split(r"[,;\s]+", s) if x]
        try:
            vals = [float(x) for x in toks]
        except ValueError:
            if rows:
                raise ValueError(f"{f}: line {k}: not a number: {line.strip()!r}") from None
            continue                                  # a text header before the data
        if len(vals) < col:
            raise ValueError(f"{f}: line {k}: expected at least {col} columns, got {len(vals)}")
        rows.append((vals[0], vals[col - 1]))
    if len(rows) < 2:
        raise ValueError(f"{f}: needs at least two data rows (depth, concentration)")
    d = np.array(rows)
    order = np.argsort(d[:, 0], kind="stable")
    y, c = d[order, 0] * depth_unit, d[order, 1]
    if np.any(np.diff(y) <= 0):
        raise ValueError(f"{f}: depths must be different (found a repeated depth)")
    if np.any(c < 0):
        raise ValueError(f"{f}: concentrations must be >= 0 (give the species with TYPE, not a sign)")
    return y, c


def _diffuse_numeric(y: np.ndarray, c: np.ndarray, ld: float) -> tuple[np.ndarray, np.ndarray]:
    """A tabulated depth profile after an anneal of diffusion length ``ld``: convolution with a
    Gaussian of variance 2 ld^2 and a reflecting surface (dose kept), on a uniform grid."""
    if ld <= 0:
        return y, c
    s = math.sqrt(2) * ld
    h = min(np.min(np.diff(y)), s / 4)
    ymax = y[-1] + 6 * s
    yy = np.arange(0.0, ymax + h, h)
    cc = _log_interp(yy, y, c)
    k = np.arange(-int(6 * s / h) - 1, int(6 * s / h) + 2) * h
    g = np.exp(-(k ** 2) / (2 * s ** 2))
    g /= g.sum()
    pad = len(k) // 2
    ext = np.concatenate([cc[pad:0:-1], cc, np.zeros(pad)])          # mirror at y = 0: reflecting
    out = np.convolve(ext, g, mode="same")[pad:pad + len(yy)]
    return yy, np.maximum(out, 0.0)


def _log_interp(yq, y, c):
    """Log-linear interpolation of c(y); the first value above y[0], 0 below y[-1]."""
    yq = np.asarray(yq, float)
    lc = np.log(np.maximum(c, 1e-30))
    v = np.exp(np.interp(yq, y, lc))
    v = np.where(c[np.clip(np.searchsorted(y, yq), 0, len(c) - 1)] <= 0, 0.0, v) if np.any(c <= 0) else v
    return np.where(yq > y[-1], 0.0, v)


@dataclass
class FileProfile(Profile):
    """A depth profile from a table (``y`` cm, ``c`` cm^-3), optionally through a mask window
    x1..x2 with lateral spread ``sig_x`` (0: sharp edges)."""
    y: np.ndarray = field(default_factory=lambda: np.zeros(2))
    c: np.ndarray = field(default_factory=lambda: np.zeros(2))
    x1: float = -math.inf
    x2: float = math.inf
    sig_x: float = 0.0
    x1_ref: str | None = None
    x2_ref: str | None = None
    source: str = ""

    def __post_init__(self):
        super().__post_init__()
        if not np.any(self.c > 0):
            raise ValueError(f"{self.source or 'file profile'}: all concentrations are 0")
        if not self.sig_x >= 0:
            raise ValueError(f"lateral spread must be >= 0, got {self.sig_x}")
        if not (self.x1_ref or self.x2_ref) and not self.x2 > self.x1:
            raise ValueError(f"window needs x1 < x2, got {self.x1}, {self.x2}")

    def depth_profile(self, Y):
        return _log_interp(np.maximum(np.asarray(Y, float), 0.0), self.y, self.c)

    @property
    def peak(self) -> float:
        return float(self.c.max())

    def dose_in_silicon(self) -> float:
        yy = np.linspace(0.0, float(self.y[-1]), 20001)
        return float(np.trapezoid(self.depth_profile(yy), yy))

    def bind(self, xs: float, xd: float) -> FileProfile:
        if not (self.x1_ref or self.x2_ref):
            return self
        edge = {"xs": xs, "xd": xd}
        x1 = self.x1 + edge[self.x1_ref] if self.x1_ref else self.x1
        x2 = self.x2 + edge[self.x2_ref] if self.x2_ref else self.x2
        return FileProfile(self.species, self.y, self.c, x1, x2, self.sig_x, source=self.source)

    def concentration(self, X, Y):
        if self.x1_ref or self.x2_ref:
            raise ValueError("file profile with xs/xd positions must be bound to a device first (bind)")
        f = self.depth_profile(Y)
        sx = math.sqrt(2) * self.sig_x
        if math.isfinite(self.x1):
            f = f * _edge(np.asarray(X) - self.x1, sx)
        if math.isfinite(self.x2):
            f = f * _edge(self.x2 - np.asarray(X), sx)
        return f

    def describe(self) -> str:
        return self.source


def anneal(profile: Gaussian, ld: float) -> Gaussian:
    """The implant after an anneal with diffusion length ``ld``: the depth and lateral spreads
    grow as sigma^2 -> sigma^2 + 2 ld^2 (a Gaussian convolution: dose and R_p kept). For a
    Pearson profile the skewness and excess kurtosis shrink as sigma^-3 and sigma^-4 (the third
    and fourth cumulants are unchanged)."""
    if ld <= 0:
        return profile
    drp = math.sqrt(profile.drp ** 2 + 2 * ld ** 2)
    sig_x = math.sqrt(profile.sig_x ** 2 + 2 * ld ** 2) if (
        math.isfinite(profile.x1) or math.isfinite(profile.x2) or profile.x1_ref or profile.x2_ref) else 0.0
    common = dict(x1_ref=profile.x1_ref, x2_ref=profile.x2_ref)
    if isinstance(profile, Pearson):
        r = profile.drp / drp
        gamma = profile.gamma * r ** 3
        beta = 3 + (profile.beta - 3) * r ** 4
        beta = max(beta, pearson4_beta(gamma))
        return Pearson(profile.species, profile.dose, profile.rp, drp, profile.x1, profile.x2, sig_x,
                       gamma=gamma, beta=beta, **common)
    return Gaussian(profile.species, profile.dose, profile.rp, drp, profile.x1, profile.x2, sig_x, **common)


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
    if kind == "pearson":
        return _parse_pearson(spec, parts)
    if kind == "implant":
        return _parse_implant(spec, parts)
    if kind in ("erfc", "drive"):
        return _parse_diffusion(spec, parts)
    if kind == "delta":
        return _parse_delta(spec, parts)
    if kind == "file":
        return _parse_file(spec, parts)
    if kind != "uniform":
        raise ValueError(f"unknown doping type {kind!r} (known: uniform, box, gauss, pearson, implant, erfc, "
                         "drive, delta, file)")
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


def _split_options(parts: list[str], allowed: tuple[str, ...], what: str) -> tuple[list[str], dict]:
    """Positional fields and key=value options of a spec (options after the positional ones)."""
    pos, opts = [], {}
    for item in parts:
        if "=" in item:
            k, v = (s.strip() for s in item.split("=", 1))
            if k.lower() not in allowed:
                raise ValueError(f"unknown {what} option {k!r} (known: {', '.join(allowed)})")
            opts[k.lower()] = v
        elif opts:
            raise ValueError(f"{what}: positional field {item!r} after a key=value option")
        else:
            pos.append(item)
    return pos, opts


def _annealed(prof, opts: dict, species: str):
    if "anneal" not in opts:
        return prof
    sp = opts.get("species", species or _default_species(prof.species))
    return anneal(prof, diffusion_length(opts["anneal"], sp))


def _parse_diffusion(spec: str, parts: list[str]) -> Diffused:
    """erfc:TYPE:NS:LD[:window=X1,X2][:species=As] or drive:TYPE:DOSE:LD[...]."""
    pos, opts = _split_options(parts, ("window", "species"), parts[0])
    if len(pos) != 4:
        what = "NS" if parts[0].lower() == "erfc" else "DOSE"
        raise ValueError(f"expected {parts[0]}:TYPE:{what}:LD[:window=X1,X2][:species=..], got {spec!r}")
    kind, value = pos[1].strip().lower(), float(pos[2])
    if kind not in ("n", "p"):
        raise ValueError(f"species must be 'n' or 'p', got {pos[1]!r}")
    ld = diffusion_length(pos[3], opts.get("species", _default_species(kind)))
    x, refs = [-math.inf, math.inf], [None, None]
    if "window" in opts:
        toks = opts["window"].split(",")
        if len(toks) != 2:
            raise ValueError(f"diffusion window needs X1,X2, got {opts['window']!r}")
        x, refs = _x_positions(toks)
    return Diffused(kind, parts[0].strip().lower(), value, ld, x[0], x[1], x1_ref=refs[0], x2_ref=refs[1],
                    source=spec.strip())


def _window(opts: dict, what: str):
    if "window" not in opts:
        return [-math.inf, math.inf], [None, None]
    toks = opts["window"].split(",")
    if len(toks) != 2:
        raise ValueError(f"{what} window needs X1,X2, got {opts['window']!r}")
    return _x_positions(toks)


def _parse_delta(spec: str, parts: list[str]) -> Gaussian:
    """delta:TYPE:DOSE:DEPTH[:width=1nm][:window=X1,X2][:anneal=LD][:species=S]."""
    pos, opts = _split_options(parts, ("width", "window", "anneal", "species"), "delta")
    if len(pos) != 4:
        raise ValueError(f"expected delta:TYPE:DOSE:DEPTH[:width=W][:window=X1,X2][:anneal=LD], got {spec!r}")
    kind, dose, depth = pos[1].strip().lower(), float(pos[2]), _len(pos[3])
    width = _len(opts["width"]) if "width" in opts else 1e-7
    if depth < 0:
        raise ValueError(f"delta depth must be >= 0 (below the surface), got {pos[3]!r}")
    x, refs = _window(opts, "delta")
    prof = Delta(kind, dose, depth, width, x[0], x[1], 0.0, x1_ref=refs[0], x2_ref=refs[1])
    if "anneal" in opts:
        prof = _annealed(prof, opts, "")
        prof.source = spec.strip()
    return prof


FILE_UNITS = {"nm": 1e-7, "um": 1e-4, "cm": 1.0, "a": 1e-8, "m": 100.0}


def _parse_file(spec: str, parts: list[str]) -> FileProfile:
    """file:TYPE:PATH[:col=2][:depth=nm][:scale=1][:background=0][:shift=0][:window=X1,X2][:lateral=0]
    [:anneal=LD]."""
    # a Windows path has a drive colon (C:\...): glue it back
    pos, opts = _split_options(parts, ("col", "depth", "scale", "background", "shift", "window", "lateral",
                                       "anneal", "species"), "file")
    if len(pos) == 4 and len(pos[2]) == 1 and pos[2].isalpha():
        pos = pos[:2] + [pos[2] + ":" + pos[3]]
    if len(pos) != 3:
        raise ValueError(f"expected file:TYPE:PATH[:col=2][:depth=nm][:scale=1][:shift=0][:window=X1,X2]"
                         f"[:anneal=LD], got {spec!r}")
    kind, path = pos[1].strip().lower(), pos[2].strip()
    if kind not in SPECIES:
        raise ValueError(f"species must be 'n' or 'p', got {pos[1]!r}")
    unit = opts.get("depth", "nm").lower()
    if unit not in FILE_UNITS:
        raise ValueError(f"depth unit must be one of {', '.join(FILE_UNITS)}, got {unit!r}")
    col = int(opts.get("col", "2"))
    if col < 2:
        raise ValueError(f"col is the concentration column (2 or more; column 1 is depth), got {col}")
    y, c = read_profile(path, col, FILE_UNITS[unit])
    c = c * float(opts.get("scale", "1"))
    if "background" in opts:                     # e.g. the SIMS floor or the body doping in the data
        c = np.maximum(c - float(opts["background"]), 0.0)
    if "shift" in opts:
        y = y + _len(opts["shift"])
        keep = y >= 0
        if keep.sum() < 2:
            raise ValueError(f"{path}: shift={opts['shift']} leaves fewer than two points in the silicon")
        if not keep.all():                       # the part moved above the surface is cut off
            y0 = float(np.interp(0.0, y, np.log(np.maximum(c, 1e-30))))
            y, c = np.concatenate([[0.0], y[keep]]), np.concatenate([[math.exp(y0)], c[keep]])
    if "anneal" in opts:
        y, c = _diffuse_numeric(y, c, diffusion_length(opts["anneal"], opts.get("species", _default_species(kind))))
    x, refs = _window(opts, "file")
    sig = _len(opts["lateral"]) if "lateral" in opts else 0.0
    return FileProfile(kind, y, c, x[0], x[1], sig, x1_ref=refs[0], x2_ref=refs[1], source=spec.strip())


def _parse_gauss(spec: str, parts: list[str]) -> Gaussian:
    parts, opts = _split_options(parts, ("anneal", "species"), "gauss")
    prof = _annealed(_parse_gauss_plain(spec, parts), opts, "")
    if opts:
        prof.source = spec.strip()
    return prof


def _parse_gauss_plain(spec: str, parts: list[str]) -> Gaussian:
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


def _parse_pearson(spec: str, parts: list[str]) -> Pearson:
    parts, opts = _split_options(parts, ("anneal", "species"), "pearson")
    prof = _annealed(_parse_pearson_plain(spec, parts), opts, "")
    if opts:
        prof.source = spec.strip()
    return prof


def _parse_pearson_plain(spec: str, parts: list[str]) -> Pearson:
    if len(parts) not in (6, 7, 8, 9):
        raise ValueError(f"expected pearson:TYPE:DOSE:RP:DRP:GAMMA[:BETA][:X1,X2[:SIGX]], got {spec!r}")
    species, dose = parts[1].strip().lower(), float(parts[2])
    rp, drp, gamma = _len(parts[3]), _len(parts[4]), float(parts[5])
    rest = parts[6:]
    beta = None
    if rest and "," not in rest[0]:
        beta = float(rest.pop(0))
    x, refs, sig_x = [-math.inf, math.inf], [None, None], 0.0
    if rest:
        toks = rest[0].split(",")
        if len(toks) != 2:
            raise ValueError(f"implant window needs X1,X2, got {rest[0]!r}")
        x, refs = _x_positions(toks)
        if len(rest) == 2:
            sig_x = _len(rest[1])
    return Pearson(species, dose, rp, drp, x[0], x[1], sig_x, x1_ref=refs[0], x2_ref=refs[1],
                   gamma=gamma, beta=beta)


def _parse_implant(spec: str, parts: list[str]) -> Gaussian:
    """implant:SPECIES:ENERGY:DOSE[:screen=5nm][:tilt=30][:window=X1,X2][:lateral=8nm][:gamma=-0.5][:beta=3.5]"""
    if len(parts) < 4:
        raise ValueError(f"expected implant:SPECIES:ENERGY:DOSE[:key=value...], got {spec!r}")
    species = parts[1].strip()
    m = re.fullmatch(r"\s*([0-9.eE+-]+)\s*(kev)?\s*", parts[2].lower())
    if not m:
        raise ValueError(f"implant energy must be in keV, e.g. 10keV, got {parts[2]!r}")
    energy, dose = float(m[1]), float(parts[3])
    opts = {}
    for item in parts[4:]:
        if "=" not in item:
            raise ValueError(f"implant option must be key=value (screen, tilt, window, lateral, gamma, beta, anneal), "
                             f"got {item!r}")
        k, v = (s.strip() for s in item.split("=", 1))
        if k.lower() not in ("screen", "tilt", "window", "lateral", "gamma", "beta", "anneal"):
            raise ValueError(f"unknown implant option {k!r} (screen, tilt, window, lateral, gamma, beta, anneal)")
        opts[k.lower()] = v
    window, refs = (-math.inf, math.inf), (None, None)
    if "window" in opts:
        toks = opts["window"].split(",")
        if len(toks) != 2:
            raise ValueError(f"implant window needs X1,X2, got {opts['window']!r}")
        w, r = _x_positions(toks)
        window, refs = tuple(w), tuple(r)
    prof = implant(species, energy, dose, screen=_len(opts.get("screen", "0")),
                   tilt_deg=float(opts.get("tilt", 0)), window=window, window_refs=refs,
                   lateral=_len(opts["lateral"]) if "lateral" in opts else None,
                   gamma=float(opts["gamma"]) if "gamma" in opts else None,
                   beta=float(opts["beta"]) if "beta" in opts else None)
    if "anneal" in opts:
        prof = anneal(prof, diffusion_length(opts["anneal"], species))
    if prof.dose_in_silicon() < 0.01 * dose:
        raise ValueError(f"the screen oxide stops {100 * (1 - prof.dose_in_silicon() / dose):.0f} % of the "
                         f"implant; use a higher energy or a thinner screen")
    prof.source = spec.strip()
    return prof


def bind(profiles: list[Profile], xs: float, xd: float) -> list[Profile]:
    """Profiles placed on a device: positions given relative to the S/D edges become absolute."""
    return [p.bind(xs, xd) if hasattr(p, "bind") else p for p in profiles]


# ------------------------------------------------------------------ checks
def depletion_width_max(na: float, vt: float, ni: float, vsb: float = 0.0) -> float:
    """Maximum depletion width (cm) at threshold: sqrt(2 eps_Si (2 phi_F + V_SB) / (q N_A))."""
    return math.sqrt(2 * EPS_SI * (2 * vt * math.log(na / ni) + vsb) / (Q * na))
