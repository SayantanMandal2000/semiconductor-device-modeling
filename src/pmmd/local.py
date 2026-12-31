"""Local variation (mismatch) of one transistor: random dopants, metal grains in the gate, line-edge roughness.

Two neighbouring transistors differ because each is an average over a finite area of something random. For a quantity
f with spread sigma_f and correlation r(d) between two points a distance d apart, the mean over a length X spreads by

    sigma^2(mean) = sigma_f^2 / X^2  int int r(x - x') dx dx' = sigma_f^2 v(X),   v = (2/X^2) int_0^X (X - s) r(s) ds.

- Metal grains of size G, each with its own work function (spread sigma_phi). Two points share a grain with
  probability 1 - d/G per direction (square grains at a random position), which gives with u = X / G

      v(u) = 1 - u/3  (u <= 1),      1/u - 1/(3 u^2)  (u >= 1).

  Along the width all points count the same. Along the channel they do not: w(x) = dV_t / dphi_m(x), the weight of
  the gate strip at x (sum w = 1), comes from the adjoint 2D solution (pmmd.rdf) and peaks over the top of the
  source-drain barrier:

      sigma^2(V_t) = sigma_phi^2 v(W/G) sum_ij w_i w_j r(x_i - x_j).

- Line-edge roughness: each gate edge wanders by sigma_e (rms) with the correlation exp(-|z| / Lambda). A transistor
  sees the mean over its width of the distance of two independent edges:

      sigma_L^2 = 2 sigma_e^2 v(W/Lambda),   v(u) = 2/u - 2 (1 - exp(-u)) / u^2,   sigma(V_t) = |dV_t/dL| sigma_L.

- Random dopants: pmmd.rdf.

For W, L >> G, Lambda every one of them is A_VT / sqrt(W L) (Pelgrom's law).
Not included: the current choosing the easiest path across the width (3D), and any correlation between the sources.
"""
from __future__ import annotations

import numpy as np

SOURCES = {"rdf": "random dopants", "grains": "metal grains", "ler": "edge roughness"}
GRAIN = 10e-7                # cm, grain size of the gate metal
SIGMA_PHI = 0.098            # eV: TiN, 60 % of the grains 4.6 eV, 40 % 4.4 eV (Dadgour, IEEE TED 57, 2504, 2010)
EDGE = 1e-7                  # cm, rms roughness of one gate edge (3 sigma = 3 nm)
CORR = 25e-7                 # cm, correlation length of the edge


def mean_grains(u):
    """Variance of the mean over a length of u grains, relative to that of one grain."""
    u = np.maximum(np.asarray(u, float), 1e-12)
    return np.where(u <= 1, 1 - u / 3, 1 / u - 1 / (3 * u ** 2))


def mean_exponential(u):
    """Variance of the mean over a length of u correlation lengths, for the correlation exp(-|z|)."""
    u = np.maximum(np.asarray(u, float), 1e-12)
    return np.where(u < 1e-3, 1 - u / 3, 2 / u - 2 * -np.expm1(-u) / u ** 2)


def gate_weight(lin, sens) -> np.ndarray:
    """dV_t / dphi_m of every gate node (sum 1), from ``lin = rdf.Linearized(dev)`` and ``sens = lin.sensitivity()``."""
    from .rdf import STEP
    d = lin.d
    dv = (lin.residual(lin.u, d.VG + STEP) - lin.residual(lin.u, d.VG - STEP)) / (2 * STEP)
    w = -(sens["lam"].reshape(dv.shape) * dv).sum(axis=0)[:, 0]
    return w / w.sum()


def grain_correlation(x, grain: float) -> np.ndarray:
    return np.maximum(1 - np.abs(np.subtract.outer(x, x)) / grain, 0.0)


def sigma_grains(x, weight, width: float, grain: float = GRAIN, sigma_phi: float = SIGMA_PHI) -> float:
    """sigma of V_t (V) from the grains; x, grain, width in cm."""
    along = float(weight @ grain_correlation(x, grain) @ weight)
    return float(sigma_phi * np.sqrt(along * mean_grains(width / grain)))


def sigma_grains_mean(length: float, width: float, grain: float = GRAIN, sigma_phi: float = SIGMA_PHI) -> float:
    """The same with every point of the gate counting alike: the plain area average."""
    return float(sigma_phi * np.sqrt(mean_grains(length / grain) * mean_grains(width / grain)))


def sigma_length(width: float, edge: float = EDGE, corr: float = CORR) -> float:
    """sigma of the gate length (cm) averaged over the width, two independent edges."""
    return float(edge * np.sqrt(2 * mean_exponential(width / corr)))


def draw_grains(x, grain: float, sigma_phi: float, n: int, seed: int) -> np.ndarray:
    """n random work-function profiles along the gate, (n, len(x)): strips of width ``grain`` at a random position."""
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float) - x[0]
    out = []
    for off in rng.uniform(0, grain, n):
        k = np.floor((x + off) / grain).astype(int)
        out.append(sigma_phi * rng.standard_normal(k.max() + 1)[k])
    return np.array(out)


def draw_edge(z, edge: float, corr: float, rng) -> np.ndarray:
    """One rough edge at the equidistant points z: rms ``edge``, correlation exp(-|z| / corr)."""
    a = np.exp(-(z[1] - z[0]) / corr)
    g = rng.standard_normal(len(z)) * np.where(np.arange(len(z)) == 0, 1.0, np.sqrt(1 - a * a))
    out = np.empty(len(z))
    out[0] = g[0]
    for k in range(1, len(z)):
        out[k] = a * out[k - 1] + g[k]
    return edge * out


def parse_sources(text: str) -> list[str]:
    out = [u.strip().lower() for u in str(text).split(",") if u.strip()]
    bad = [u for u in out if u not in SOURCES]
    if bad or not out or len(set(out)) != len(out):
        raise ValueError(f"local variation: use a comma list of {', '.join(SOURCES)} (each once), got {text!r}")
    return out


def device(a, sources, vd: float, width: float, vt0: float | None = None, dl: float | None = None) -> dict:
    """V_t and the local spreads of the device of the options ``a`` at the drain voltage vd: vt, sigma_L (cm),
    dvt_dl (V/cm), sigma {source: V}, the gate weight (x in cm from the source junction, w)."""
    import copy

    from . import cli, rdf
    from .rdfcmd import find_vt
    if vt0 is None:
        vt0 = coarse_vt(a, vd)
    d, sens, vt, lin = find_vt(a, vt0, vd)
    w = gate_weight(lin, sens)
    gate = d._dirichlet(d.VG, d.VDS)[0]
    out = dict(vt=vt, x=d.x[gate] - d.xs, w=w[gate], dx=d.wx[gate], sigma={}, l=d.L, xd=d.xd - d.xs,
               eot=d.eot, dev=d, lin=lin, sens=sens)
    if "rdf" in sources:
        out["sigma"]["rdf"] = rdf.sigma_vt(sens, d, width)["sigma"]
    if "grains" in sources:
        out["sigma"]["grains"] = sigma_grains(out["x"], out["w"], width, a.grain, a.sigma_phi)
    if "ler" in sources:
        h = dl or max(2e-7, 0.03 * a.L)
        v = []
        for s in (1, -1):
            b = copy.copy(a)
            b.L = a.L + s * h
            cli.make_device(b)
            v.append(find_vt(b, vt, vd)[2])
        out["dvt_dl"] = (v[0] - v[1]) / (2 * h)
        out["sigma_l"] = sigma_length(width, a.ler, a.ler_corr)
        out["sigma"]["ler"] = abs(out["dvt_dl"]) * out["sigma_l"]
    out["total"] = float(np.sqrt(sum(v * v for v in out["sigma"].values())))
    return out


def coarse_vt(a, vd: float) -> float:
    """A start value for the search of V_t: a coarse sweep of V_GS."""
    from . import cli
    from .extract import _vt_or_nan
    from .leakcmd import FLOOR
    d = cli.make_device(a)
    vg = np.arange(-0.4, 1.21, 0.1)
    i = np.array([cli.solve_point(d, float(v), vd) for v in vg])
    ok = i > FLOOR
    if ok.sum() < 2:
        raise ValueError("local variation: the device does not turn on below V_GS = 1.2 V")
    vt = _vt_or_nan(vg[ok], i[ok], a.icrit)
    return float(vt) if np.isfinite(vt) else float(vg[ok][0] if i[ok][0] > a.icrit else vg[ok][-1])


def is_metal(a) -> bool:
    """False for a poly-silicon gate (the default gate, or n+poly / p+poly)."""
    from .cli import GATES, phi_m_of
    if a.gate is None and a.phi_m is None:
        return False
    pm = phi_m_of(a)
    return not any(abs(pm - GATES[k]) < 1e-6 for k in ("n+poly", "p+poly"))
