"""Doping comparison figures for ``pmmd compare`` and ``pmmd batch``.

Every variant folder holds ``doping_map.npz`` (the 2D N_D and N_A of the silicon, written by
every device command). From it:

``doping_compare.png``
    (a) vertical cut at the channel centre, (b) lateral cut at the surface, (c) lateral cut at
    a chosen depth (``--cut-depth``, default x_j of the first variant). The net doping is drawn
    signed: n-type above the axis, p-type below, so junctions are clean zero crossings (dots)
    and counter-doping shows as a change of side. ``--abs`` draws |net| on a log axis instead;
    ``--relative-to NAME`` draws net - net(NAME), only what each variant adds.
``doping_maps.png``
    one small 2D map per variant (at most MAX_MAPS) with the junction contour.
``doping_compare_<group>.png``
    with groups (``compare --group``): the same figure for each group of the library.

Styles: ten colours times four line styles, so up to 40 variants are all distinct; the legend
sits to the right of the panels with each variant's metallurgical length.
"""
from __future__ import annotations

import math
import pathlib
from dataclasses import dataclass, field

import numpy as np
from .plotting.save import save as save_fig

FLOOR = 14.0                 # lowest floor: log10 of the smallest |net| shown (cm^-3)
MAX_MAPS = 8
STYLES = ("-", "--", "-.", ":")


@dataclass
class View:
    """How the doping comparison is drawn (all optional)."""
    cut_depth_nm: float | None = None      # lateral cut (c); None: x_j of the first variant
    ymax_nm: float | None = None           # depth axis limit; None: the usual device depth
    highlight: str | None = None           # drawn bold, the rest faded
    relative_to: str | None = None         # draw net - net(this variant)
    absolute: bool = False                 # |net| on a log axis (the old view)
    groups: dict[str, str] = field(default_factory=dict)    # variant -> group (compare --group)


@dataclass
class Variant:
    name: str
    x: np.ndarray            # nm
    y: np.ndarray            # nm, 0 at the silicon surface
    net: np.ndarray          # cm^-3, shape (x, y)
    xj: float                # nm, from run.log (nan when unknown)
    lmet: float              # nm


def load(folder: pathlib.Path, name: str, lmet: float, xj: float) -> Variant | None:
    f = folder / "doping_map.npz"
    if not f.exists():
        return None
    with np.load(f) as z:
        return Variant(name, z["x_nm"], z["y_nm"], z["nd_cm3"] - z["na_cm3"], xj, lmet)


def signed_log(v, floor: float = FLOOR):
    """n-type above 0, p-type below: sign * (log10|v| - floor), 0 when |v| < 10^floor."""
    v = np.asarray(v, dtype=float)
    return np.sign(v) * np.maximum(np.log10(np.maximum(np.abs(v), 1e-30)) - floor, 0.0)


def floor_for(variants: list[Variant]) -> float:
    """One decade below the lightest channel doping of the variants (14 to 17): no axis wasted
    on concentrations no variant has."""
    lows = []
    for v in variants:
        i = int(np.argmin(np.abs(v.x - 0.5 * (v.x[0] + v.x[-1]))))
        lows.append(np.median(np.abs(v.net[i, :])))
    lows = [x for x in lows if x > 0]
    return float(min(max(math.floor(math.log10(min(lows))) - 1, FLOOR), 17.0)) if lows else FLOOR


def _signed_axis(ax, lo: float, hi: float, floor: float) -> None:
    from matplotlib.ticker import FuncFormatter, MultipleLocator
    ax.set_ylim(lo, hi)
    ax.yaxis.set_major_locator(MultipleLocator(2 if hi - lo > 8 else 1))
    ax.yaxis.set_major_formatter(FuncFormatter(
        lambda s, _: "0" if abs(s) < 1e-9 else rf"{'n' if s > 0 else 'p'} $10^{{{abs(s) + floor:.0f}}}$"))
    ax.axhline(0, color="0.5", lw=0.4, zorder=0)


def junctions(x: np.ndarray, net: np.ndarray) -> np.ndarray:
    """Positions where the net doping changes sign (linear interpolation between nodes)."""
    s = np.sign(net)
    k = np.nonzero(s[:-1] * s[1:] < 0)[0]
    return x[k] - net[k] * (x[k + 1] - x[k]) / (net[k + 1] - net[k])


def _cuts(v: Variant, cut_depth: float):
    """(depth, net) at the channel centre; (x, net) at the surface; (x, net) at cut_depth."""
    i = int(np.argmin(np.abs(v.x - 0.5 * (v.x[0] + v.x[-1]))))
    j = np.searchsorted(v.y, cut_depth)
    if j <= 0:
        lat = v.net[:, 0]
    elif j >= len(v.y):
        lat = np.full(len(v.x), np.nan)                    # this variant is shallower than the cut
    else:
        w = (cut_depth - v.y[j - 1]) / (v.y[j] - v.y[j - 1])
        lat = (1 - w) * v.net[:, j - 1] + w * v.net[:, j]
    return (v.y, v.net[i, :]), (v.x, v.net[:, 0]), (v.x, lat)


def _style(k: int, n: int, name: str, view: View, ref: str | None):
    import matplotlib.pyplot as plt
    color = plt.get_cmap("tab10")(k % 10)
    st = dict(color=color, ls=STYLES[(k // 10) % 4], lw=0.9)
    if name == ref:
        st.update(color="k", ls="-", lw=1.3)
    if view.highlight:
        if name == view.highlight:
            st.update(lw=2.0, zorder=5)
        elif name != ref:
            st.update(color="0.6", alpha=0.6, lw=0.6)
    return st


def compare_figure(variants: list[Variant], view: View, title: str = "", ref: str | None = None):
    """The three-panel comparison figure; returns the matplotlib figure."""
    from .cli import figure
    plt, ieee = figure()
    depth = view.ymax_nm or float(np.median([v.y[-1] for v in variants]))
    xj0 = next((v.xj for v in variants if math.isfinite(v.xj)), 20.0)
    cut = view.cut_depth_nm if view.cut_depth_nm is not None else xj0
    base = next((v for v in variants if v.name == view.relative_to), None) if view.relative_to else None
    floor = floor_for(variants) if base is None else FLOOR
    fig, ax = plt.subplots(1, 3, figsize=ieee.figsize(2, 0.40), gridspec_kw=dict(width_ratios=[1, 1.25, 1.25]))
    lo = hi = 0.0
    handles = []
    for k, v in enumerate(variants):
        st = _style(k, len(variants), v.name, view, ref)
        cuts = _cuts(v, cut)
        if base is not None:
            bcuts = _cuts(base, cut)
            cuts = tuple((p, q - np.interp(p, bp, bq)) for (p, q), (bp, bq) in zip(cuts, bcuts, strict=True))
        lab = v.name + (f"  ({v.lmet:.0f} nm)" if math.isfinite(v.lmet) else "")
        for n, (p, q) in enumerate(cuts):
            if view.absolute:
                h, = ax[n].semilogy(p, np.maximum(np.abs(q), 1e10), label=lab, **st)
            else:
                s = signed_log(q, floor)
                h, = ax[n].plot(p, s, label=lab, **st)
                fin = s[np.isfinite(s)]
                if fin.size:
                    lo, hi = min(lo, fin.min()), max(hi, fin.max())
                if n > 0 and base is None:               # junction dots on the lateral cuts
                    xs = junctions(p, q)
                    ax[n].plot(xs, np.zeros_like(xs), "o", ms=2.5, color=st["color"], alpha=st.get("alpha", 1))
            if n == 0:
                handles.append(h)
    what = "net doping" if base is None else f"net $-$ net({base.name})"
    if view.absolute:
        for a in ax:
            a.set_ylim(1e14, 1e21)
        ax[0].set_ylabel(f"|{what}| (cm$^{{-3}}$)")
    else:
        lo, hi = math.floor(min(lo, -1)), math.ceil(max(hi, 1))
        for a in ax:
            _signed_axis(a, lo - 0.3, hi + 0.3, floor)
        ax[0].set_ylabel(f"{what} (cm$^{{-3}}$): n up, p down")
    ax[0].set_xlim(0, depth)
    ax[0].set(xlabel="depth y (nm)")
    ax[0].set_title("(a) vertical, channel centre", fontsize=7)
    ax[1].set(xlabel="x (nm)")
    dots = not view.absolute and base is None
    ax[1].set_title("(b) lateral, at the surface" + (" (dots = junctions)" if dots else ""), fontsize=7)
    ax[2].set(xlabel="x (nm)")
    ax[2].set_title(f"(c) lateral, at depth y = {cut:g} nm", fontsize=7)
    ncol = 1 if len(variants) <= 14 else 2
    right = 0.82 if ncol == 1 else 0.70                 # room for the legend inside the figure,
    fig.set_figwidth(fig.get_figwidth() / right)        # so a plot window shows it too
    if title:
        fig.suptitle(title, fontsize=8)
    fig.tight_layout(rect=(0, 0, right, 1))
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(right, 0.5), fontsize=6, ncol=ncol,
               title="variant  (L$_{met}$)", title_fontsize=6, frameon=False)
    return fig


def maps_figure(variants: list[Variant], view: View):
    """One small net-doping map per variant, a common colour scale, the junction in black."""
    from .cli import figure
    plt, ieee = figure()
    n = len(variants)
    cols = min(4, n)
    rows = math.ceil(n / cols)
    depth = view.ymax_nm or float(np.median([v.y[-1] for v in variants]))
    fig, axes = plt.subplots(rows, cols, figsize=ieee.figsize(2, 0.26 * rows), squeeze=False)
    from matplotlib.colors import TwoSlopeNorm
    floor = floor_for(variants)
    s_all = [signed_log(v.net, floor) for v in variants]
    hi = max(max(float(s.max()) for s in s_all), 0.5)          # n side and p side scaled apart,
    lo = min(min(float(s.min()) for s in s_all), -0.5)         # so a p body is not washed out by n+
    norm = TwoSlopeNorm(vcenter=0.0, vmin=lo, vmax=hi)
    pc = None
    for a, v in zip(axes.flat, variants, strict=False):
        X, Y = np.meshgrid(v.x, v.y, indexing="ij")
        pc = a.pcolormesh(X, Y, signed_log(v.net, floor), cmap="RdBu_r", norm=norm,
                          shading="auto", rasterized=True)
        a.contour(X, Y, v.net, levels=[0], colors="k", linewidths=0.6)
        a.set_ylim(depth, 0)
        title = v.name + (f", L$_{{met}}$ {v.lmet:.0f} nm" if math.isfinite(v.lmet) else "")
        a.set_title(title, fontsize=6)
        a.tick_params(labelsize=5)
    for a in axes.flat[n:]:
        a.axis("off")
    for a in axes[-1]:
        a.set_xlabel("x (nm)", fontsize=6)
    for a in axes[:, 0]:
        a.set_ylabel("y (nm)", fontsize=6)
    fig.tight_layout()
    cb = fig.colorbar(pc, ax=axes.ravel().tolist(), pad=0.01, fraction=0.03)
    cb.set_label(rf"net: n (+), p ($-$), log$_{{10}}$|net| $-$ {floor:.0f}", fontsize=5)
    cb.ax.tick_params(labelsize=5)
    return fig


def draw(variants: list[Variant], out: pathlib.Path, view: View, keep_open: bool) -> list[pathlib.Path]:
    """Write doping_compare.png, doping_maps.png (few variants) and one figure per group."""
    import matplotlib.pyplot as plt
    files = []

    def save(fig, name):
        save_fig(fig, out / name, bbox_inches="tight")
        files.append(out / name)
        if not keep_open:
            plt.close(fig)

    save(compare_figure(variants, view), "doping_compare.png")
    if len(variants) <= MAX_MAPS:
        save(maps_figure(variants, view), "doping_maps.png")
    if view.groups:
        refs = [v for v in variants if view.groups.get(v.name) == "reference"]
        if view.relative_to:
            refs += [v for v in variants if v.name == view.relative_to and v not in refs]
        order = []
        for v in variants:
            g = view.groups.get(v.name) or "other"
            if g != "reference" and g not in order:
                order.append(g)
        for g in order:
            members = [v for v in variants if (view.groups.get(v.name) or "other") == g and v not in refs]
            group = refs + members
            ref = refs[0].name if refs else None
            save(compare_figure(group, view, title=f"group: {g}", ref=ref), f"doping_compare_{g}.png")
            if len(group) <= MAX_MAPS:
                save(maps_figure(group, view), f"doping_maps_{g}.png")
    return files
