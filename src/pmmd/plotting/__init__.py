"""Plotting helpers: the Origin look (default) and the IEEE publication style."""
import os

from . import ieee, origin

STYLES = {"origin": origin, "ieee": ieee}


def style_name() -> str:
    """The style of the figures: $PMMD_STYLE (set by --plot-style), else origin."""
    s = os.environ.get("PMMD_STYLE", "").strip().lower() or "origin"
    if s not in STYLES:
        raise ValueError(f"unknown plot style {s!r}: use {' or '.join(STYLES)}")
    return s


def use() -> None:
    STYLES[style_name()].use()


def colour(k: int) -> str:
    """Colour of the k-th device or variant in a comparison: the style's eight, then more of the same kind."""
    import matplotlib.pyplot as plt
    c = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    more = ["#8E8E00", "#FB6501", "#6699CC", "#6FB802"]                 # further colours of Origin's list
    c = [v if v.startswith("#") else f"#{v}" for v in c] + more
    return c[k % len(c)]


def finish(fig) -> None:
    """Last touches of the style, just before a figure is saved or shown."""
    if style_name() == "origin":
        origin.finish(fig)
