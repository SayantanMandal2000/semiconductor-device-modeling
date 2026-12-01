"""IEEE-style matplotlib settings, applied on top of whatever a notebook sets.

- Times-like serif text (TeX Gyre Termes) with STIX math, 8 pt
- inward ticks on all four sides, no grid, thin black frame
- colour + line-style cycle so curves stay distinguishable in grayscale
- every figure is rescaled to the book text width so fonts print at true size
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cycler import cycler

TEXT_W = 7.0          # inches: rendered width of a full-width figure
MIN_H = 2.1

IEEE = {
    "font.family": ["TeX Gyre Termes", "STIXGeneral", "DejaVu Sans"],
    "font.serif": ["TeX Gyre Termes", "STIXGeneral", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
    "figure.titlesize": 8.5, "axes.titleweight": "normal",
    "axes.linewidth": 0.6, "lines.linewidth": 1.0, "lines.markersize": 3.5,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "axes.grid": False,
    "legend.frameon": True, "legend.edgecolor": "black", "legend.fancybox": False,
    "legend.framealpha": 1.0, "legend.borderpad": 0.3, "legend.handlelength": 2.2,
    "patch.linewidth": 0.5,
    "axes.prop_cycle": cycler(color=["#000000", "#0047AB", "#C1121F", "#2A7F3E", "#E07A00",
                                     "#6A3D9A", "#00838F", "#8B5A2B", "#555555", "#B8860B"])
                     + cycler(linestyle=["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1)),
                                         "-", "--", "-.", ":"]),
    "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    "axes.titlepad": 4,
}

def _apply():
    dict.update(matplotlib.rcParams, {k: v for k, v in IEEE.items()})
    matplotlib.rcParams.validate = matplotlib.rcParams.validate if hasattr(matplotlib.rcParams, "validate") else None

def install():
    for k, v in IEEE.items():
        matplotlib.rcParams[k] = v
    rc = matplotlib.rcParams
    orig_update = type(rc).update
    def update(self_or_d=None, *a, **kw):
        # called as plt.rcParams.update(d) -> bound via instance attribute below
        orig_update(rc, self_or_d if self_or_d is not None else {}, *a, **kw)
        for k, v in IEEE.items():
            rc[k] = v
    rc.update = update                      # instance attribute shadows the method

    def scale(figsize):
        if figsize is None:
            return (TEXT_W, TEXT_W*0.42)
        w, h = figsize
        target = 8.0 if w >= 13 else TEXT_W
        s = target/w if w > target else 1.0
        return (w*s, max(h*s, MIN_H if w > 9 else h*s))
    orig_subplots, orig_figure = plt.subplots, plt.figure
    def subplots(*a, **kw):
        kw["figsize"] = scale(kw.get("figsize"))
        return orig_subplots(*a, **kw)
    def figure(*a, **kw):
        kw["figsize"] = scale(kw.get("figsize"))
        return orig_figure(*a, **kw)
    plt.subplots, plt.figure = subplots, figure

    # strip any explicit grid calls' effect and tidy every figure before saving
    import matplotlib.axes as maxes
    maxes.Axes.grid = lambda self, *a, **k: None

def install_thin():
    """Notebooks pass explicit lw=2, ms=4, legend fontsize=8 for 15-inch figures; rescale them."""
    import matplotlib.lines as mlines, matplotlib.axes as maxes
    orig_lw, orig_ms = mlines.Line2D.set_linewidth, mlines.Line2D.set_markersize
    def set_lw(self, w):
        w = float(w) if w is not None else matplotlib.rcParams["lines.linewidth"]
        return orig_lw(self, w*0.55 if w > 1.05 else w)
    def set_ms(self, s):
        s = float(s) if s is not None else matplotlib.rcParams["lines.markersize"]
        return orig_ms(self, min(s*0.7, 4.0))
    mlines.Line2D.set_linewidth, mlines.Line2D.set_markersize = set_lw, set_ms
    orig_leg = maxes.Axes.legend
    def legend(self, *a, **kw):
        kw["fontsize"] = 6.5
        kw.setdefault("handlelength", 2.2)
        return orig_leg(self, *a, **kw)
    maxes.Axes.legend = legend
    import matplotlib.figure as mfig
    orig_suptitle = mfig.Figure.suptitle
    def suptitle(self, t, **kw):
        kw["fontsize"] = 8
        return orig_suptitle(self, t, **kw)
    mfig.Figure.suptitle = suptitle

def install_symbols():
    import matplotlib.text as mtext
    orig = mtext.Text.set_text
    def set_text(self, s):
        if isinstance(s, str):
            s = s.replace("★", "*").replace("●", "circle").replace("■", "square")
        return orig(self, s)
    mtext.Text.set_text = set_text
