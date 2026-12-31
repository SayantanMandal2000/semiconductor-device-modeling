"""The look of OriginLab Origin graphs: Arial, a full black frame with ticks pointing outwards and one minor tick
between the major ones, solid lines in Origin's colours (black, red, blue, green, ...), and a symbol per curve
(square, circle, triangles, diamond, ...).

    from pmmd.plotting import origin
    origin.use()                 # fonts, frame, colours
    ...                          # draw
    origin.finish(fig)           # minor ticks and symbols, once everything is drawn

The simulator uses it for every figure; ``--plot-style ieee`` or PMMD_STYLE=ieee gives the IEEE style.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt

from .ieee import figsize  # noqa: F401  (the same widths)

STYLE = Path(__file__).with_name("origin.mplstyle")
SYMBOLS = ("s", "o", "^", "v", "D", "<", ">", "p")
WINDOWS_FONTS = ("/mnt/c/Windows/Fonts", "C:/Windows/Fonts")       # Arial of the Windows side under WSL
FEW, MANY, SHOWN = 4, 45, 14        # points of a curve that gets symbols; about how many symbols are drawn


def use(size: float | None = None) -> None:
    """Activate the style for all following figures; ``size`` scales the fonts (points of the normal text)."""
    from matplotlib import font_manager
    names = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in names:
        for d in WINDOWS_FONTS:
            for f in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
                try:
                    font_manager.fontManager.addfont(f"{d}/{f}")
                    names.add("Arial")
                except (OSError, RuntimeError):
                    pass
    plt.style.use(str(STYLE))
    rc = plt.rcParams
    rc["font.family"] = [f for f in rc["font.family"] if f in names] or ["DejaVu Sans"]
    first = rc["font.family"][0]
    rc.update({"mathtext.fontset": "custom", "mathtext.rm": first, "mathtext.it": f"{first}:italic",
               "mathtext.bf": f"{first}:bold", "mathtext.bfit": f"{first}:italic:bold", "mathtext.sf": first,
               "mathtext.cal": first, "mathtext.tt": "DejaVu Sans Mono", "mathtext.fallback": "stixsans"})
    if size is not None:
        k = size / rc["font.size"]
        for key in ("font.size", "axes.titlesize", "axes.labelsize", "xtick.labelsize", "ytick.labelsize",
                    "legend.fontsize", "axes.linewidth", "lines.linewidth", "lines.markersize",
                    *(f"{a}tick.{m}.{b}" for a in "xy" for m in ("major", "minor") for b in ("size", "width"))):
            rc[key] = rc[key] * k


def _colour(c):
    from matplotlib.colors import to_hex
    try:
        return to_hex(c)
    except ValueError:
        return None


def finish(fig) -> None:
    """Minor ticks on linear axes, a symbol on the curves, and room for legends that would cover a curve.

    A symbol goes on every solid curve in one of the style's colours that has few enough points; long smooth curves,
    thin bundles, thick background curves and dashed lines stay as they are."""
    from matplotlib.ticker import AutoMinorLocator, NullLocator, ScalarFormatter
    cycle = [_colour(c) for c in plt.rcParams["axes.prop_cycle"].by_key()["color"]]
    lw = plt.rcParams["lines.linewidth"]
    plain = getattr(fig, "pmmd_plain", False)            # a band diagram: no symbols
    for ax in fig.axes:
        if hasattr(ax, "_colorbar"):
            continue
        for axis in (ax.xaxis, ax.yaxis):
            if axis.get_scale() == "linear" and isinstance(axis.get_major_formatter(), ScalarFormatter) \
                    and isinstance(axis.get_minor_locator(), NullLocator):
                axis.set_minor_locator(AutoMinorLocator(2))
        width = ax.get_position().width * fig.get_figwidth()          # inches: smaller symbols in small panels
        for ln in ax.lines:
            n, c = len(ln.get_xdata()), _colour(ln.get_color())
            if (not plain and ln.get_marker() in ("None", None, "", " ") and ln.get_linestyle() == "-"
                    and FEW <= n <= MANY and c in cycle and ln.get_alpha() in (None, 1)
                    and 0.5 * lw <= ln.get_linewidth() <= 1.6 * lw):
                ln.set_marker(SYMBOLS[cycle.index(c) % len(SYMBOLS)])
                ln.set_markevery(max(1, round(n / SHOWN)))
                ln.set_markersize(plt.rcParams["lines.markersize"] * min(1.0, max(0.5, width / 2.4)))
        leg = ax.get_legend()
        if leg is not None:                              # the legend was made before the symbols
            _renew_legend(ax, leg)
    _legend_room(fig)


def _covered(ax, leg) -> bool:
    """Does the legend cover a point of a curve of its axes?"""
    import numpy as np
    box = leg.get_window_extent()
    for ln in ax.lines:
        if not ln.get_visible() or ln.get_transform() != ax.transData:
            continue
        x, y = (np.asarray(v, float) for v in ln.get_data())
        with np.errstate(all="ignore"):
            p = ax.transData.transform(np.column_stack([x, y]))
        p = p[np.all(np.isfinite(p), axis=1)]
        if len(p) > 1:
            u = np.linspace(0, len(p) - 1, max(400, len(p)))
            k = np.arange(len(p))
            px, py = np.interp(u, k, p[:, 0]), np.interp(u, k, p[:, 1])
            if np.any((px > box.x0) & (px < box.x1) & (py > box.y0) & (py < box.y1)):
                return True
    return False


def _legend_room(fig) -> None:
    """Raise the upper limit of an automatically scaled axis until the legend has a free place."""
    axes = [ax for ax in fig.axes if ax.get_legend() is not None and ax.get_autoscaley_on() and ax.lines
            and not ax.yaxis_inverted() and len(ax.get_shared_y_axes().get_siblings(ax)) == 1]
    if not axes:
        return
    fig.canvas.draw()
    for ax in axes:
        log = ax.get_yscale() == "log"
        for _ in range(6):
            if not _covered(ax, ax.get_legend()):
                break
            lo, hi = ax.get_ylim()
            ax.set_ylim(top=hi * (hi / lo) ** 0.1 if log else hi + 0.1 * (hi - lo))
            fig.canvas.draw()


def _renew_legend(ax, leg) -> None:
    """Copy the symbols of the curves to the lines of the legend."""
    from matplotlib.lines import Line2D
    by_label = {}
    for a in (ax, *ax.figure.axes):
        for ln in a.lines:
            by_label.setdefault(ln.get_label(), ln)
    for h, t in zip(leg.legend_handles, leg.get_texts(), strict=False):
        src = by_label.get(t.get_text())
        if isinstance(h, Line2D) and src is not None and h.get_marker() in ("None", None, "", " "):
            h.set_marker(src.get_marker())
            h.set_markersize(min(src.get_markersize(), 0.8 * plt.rcParams["legend.fontsize"]))
            h.set_markevery([0] if len(h.get_xdata()) < 3 else [1])
