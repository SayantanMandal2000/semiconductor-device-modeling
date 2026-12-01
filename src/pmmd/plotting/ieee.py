"""IEEE publication style for pmmd figures.

IEEE column widths: 3.5 in (single column) and 7.16 in (double column).
``save`` writes a vector PDF (print) and a 300-dpi PNG (web) side by side.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt

STYLE = Path(__file__).with_name("ieee.mplstyle")
SINGLE, DOUBLE = 3.5, 7.16


def use() -> None:
    """Activate the IEEE style for all subsequent figures."""
    plt.style.use(str(STYLE))


def figsize(columns: int = 1, aspect: float = 0.75) -> tuple[float, float]:
    """Figure size in inches for a 1- or 2-column IEEE figure with height = aspect * width."""
    w = SINGLE if columns == 1 else DOUBLE
    return (w, w * aspect)


def panel_labels(axes, start: str = "a", loc=(0.02, 0.95)) -> None:
    """Write (a), (b), ... in the top-left corner of each axes."""
    for k, ax in enumerate(axes):
        ax.text(*loc, f"({chr(ord(start) + k)})", transform=ax.transAxes, va="top", ha="left")


def save(fig, name: str, root: str | Path = "figures") -> tuple[Path, Path]:
    """Save ``fig`` as <root>/<name>.pdf and .png; returns both paths."""
    base = Path(root) / name
    base.parent.mkdir(parents=True, exist_ok=True)
    pdf, png = base.with_suffix(".pdf"), base.with_suffix(".png")
    fig.savefig(pdf)
    fig.savefig(png)
    return pdf, png
