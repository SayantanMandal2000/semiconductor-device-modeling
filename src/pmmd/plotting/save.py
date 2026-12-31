"""Save a figure as PNG and, on request, also as PDF / SVG / EPS / TIFF next to it.

    pmmd idvg --format pdf,svg            # idvg.png + idvg.pdf + idvg.svg
    pmmd design --dpi 600                 # sharper PNG
    export PMMD_FORMAT=pdf                # the default for every run (and batch sub-runs)
    export PMMD_DPI=300
    pmmd idvg --plot-style ieee           # IEEE instead of Origin look (or export PMMD_STYLE=ieee)

The PNG is always written (the run summary, ``--show`` and the testbench use it); the other
formats are copies of the same figure: PDF / SVG / EPS vector (papers, slides, the thesis),
TIFF raster at the same dpi (journals that ask for it). The settings
live in the environment (``PMMD_FORMAT``, ``PMMD_DPI``, ``PMMD_STYLE``) so that runs started by ``batch`` and
``compare`` inherit them; ``--format`` / ``--dpi`` set them for the run.
"""
from __future__ import annotations

import os
import pathlib

FORMATS = ("png", "pdf", "svg", "eps", "tiff")
ALIASES = {"tif": "tiff"}


def parse_formats(text: str) -> tuple[str, ...]:
    """'png,pdf,svg' -> ('pdf', 'svg'): the formats written besides the PNG; checked."""
    out = []
    for f in [u.strip().lower().lstrip(".") for u in str(text).split(",") if u.strip()]:
        f = ALIASES.get(f, f)
        if f not in FORMATS:
            raise ValueError(f"unknown figure format {f!r}: use {', '.join(FORMATS)}")
        if f != "png" and f not in out:
            out.append(f)
    return tuple(out)


def extra_formats() -> tuple[str, ...]:
    return parse_formats(os.environ.get("PMMD_FORMAT", ""))


def dpi() -> float | None:
    v = os.environ.get("PMMD_DPI", "").strip()
    return float(v) if v else None


def configure(formats: str | None = None, dpi_: float | None = None, style: str | None = None) -> None:
    """Set the figure output of this run (and of the runs it starts)."""
    if style is not None:
        os.environ["PMMD_STYLE"] = style
    if formats is not None:
        parse_formats(formats)                             # fail early on a typo
        os.environ["PMMD_FORMAT"] = formats
    if dpi_ is not None:
        if not dpi_ > 0:
            raise ValueError(f"--dpi must be > 0, got {dpi_:g}")
        os.environ["PMMD_DPI"] = f"{dpi_:g}"


def save(fig, path, **kw) -> list[pathlib.Path]:
    """fig.savefig(path) plus a copy in every extra format; returns the files written."""
    path = pathlib.Path(path)
    from ..polarity import relabel_figure
    from . import finish
    finish(fig)                        # minor ticks and symbols of the plot style
    relabel_figure(fig)                # p-MOSFET run: V_SG, V_SD, I_SD in every label
    d = dpi()
    if d is not None:
        kw["dpi"] = d
    fig.savefig(path, **kw)
    files = [path]
    for f in extra_formats():
        if f != path.suffix.lstrip(".").lower():
            out = path.with_suffix("." + f)
            fig.savefig(out, **kw)
            files.append(out)
    return files
