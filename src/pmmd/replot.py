"""Redraw or overlay the results of earlier runs from their CSV files, without simulating again.

    pmmd plot sim-results/idvg_A                      # every plot this run has, redrawn
    pmmd plot runA runB runC --what idvg,sweep        # overlay three runs
    pmmd plot runA runB --what design --format pdf    # the 8 design panels, both runs, as PDF too
    pmmd plot runA --list                             # what can be plotted

A plot name is the stem of a CSV in the run folders (idvg, idvd, gds, small_signal, sweep,
profile, mueff, cv, bands_vertical, bands_lateral, cut_x_30nm, ion_ioff, ...) or one of:
``design`` (the 8 design panels from idvg/idvd/gds/small_signal) and ``fom`` (figures of merit
of each run as bars). In a CSV the first column is the x axis; the other columns are curves,
grouped into one panel per quantity: ``ID_uA_per_um_VDS_0.05V`` is quantity ``ID_uA_per_um`` at
``VDS_0.05V``. A panel is logarithmic when its values are positive and span more than three
decades (``--log y`` / ``--log none`` to force).

A p-MOSFET run (``--type p``) writes source-referenced columns (``VSG_V``,
``ISD_uA_per_um_VSD_1V``, ``minusQG_fC_per_um``). They are the same quantities as the n-MOSFET
columns, positive when on, so they share the panels with n runs: ``ISD`` goes with ``ID``, a
mixed overlay names both on the axes ("VGS (n) / VSG (p)"), and the legend keeps each run's own
bias tag.
"""
from __future__ import annotations

import csv
import pathlib
import re

import numpy as np

SKIP = {"figures_of_merit", "doping", "lmet_depth", "outputs", "op", "rsd_fit", "mvs_params", "profile_summary",
        "body_effect", "fair", "summary"}                        # tables, not curves
SPECIAL = ("design", "fom")
TAG = re.compile(r"^(.*?)_((?:VDS|VGS|VBS|VSD|VSG|VSB)_.*)$")
P_NAMES = (("ISD_", "ID_"), ("minusQG_", "QG_"), ("gm_over_ISD", "gm_over_ID"))   # p-MOSFET column -> n name
P_X = {"VSG_V": "VGS_V", "VSD_V": "VDS_V", "VSB_V": "VBS_V"}


def read(path: pathlib.Path):
    """(header, columns as float arrays) of a CSV; text cells become NaN."""
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    if len(rows) < 2:
        return rows[0] if rows else [], []
    hdr, body = rows[0], rows[1:]

    def num(v):
        try:
            return float(v)
        except ValueError:
            return np.nan
    cols = [np.array([num(r[k]) if k < len(r) else np.nan for r in body]) for k in range(len(hdr))]
    return hdr, cols


def available(runs) -> dict[str, list[pathlib.Path]]:
    """{plot name: [runs that have it]} over the runs."""
    out: dict[str, list[pathlib.Path]] = {}
    for r in runs:
        names = {p.stem for p in r.glob("*.csv") if p.stem not in SKIP}
        if names & {"idvg", "idvd"}:
            names.add("design")
        if (r / "figures_of_merit.csv").exists():
            names.add("fom")
        for n in names:
            out.setdefault(n, []).append(r)
    return dict(sorted(out.items()))


def _split(h: str) -> tuple[str, str]:
    """(quantity, bias tag); a p-MOSFET quantity gets its n-MOSFET name so both share a panel."""
    m = TAG.match(h)
    q, tag = (m.group(1), m.group(2)) if m else (h, "")
    for a, b in P_NAMES:
        if q.startswith(a):
            q = b + q[len(a):]
    return q, tag


def n_name(h: str) -> str:
    """The n-MOSFET name of a column (p-MOSFET runs write ISD_, minusQG_, gm_over_ISD, VSG_V ...)."""
    if h in P_X:
        return P_X[h]
    for a_, b in P_NAMES:
        if h.startswith(a_):
            return b + h[len(a_):]
    return h


def _is_p(hdr) -> bool:
    return bool(hdr) and hdr[0] in P_X


def _pretty(q: str) -> str:
    return (q.replace("_uA_per_um", " (µA/µm)").replace("_uS_per_um", " (µS/µm)").replace("_fF_per_um", " (fF/µm)")
            .replace("_fC_per_um", " (fC/µm)").replace("_per_V", " (1/V)").replace("_GHz", " (GHz)")
            .replace("_eV", " (eV)").replace("_nm", " (nm)").replace("_V", " (V)").replace("_cm3", " (cm⁻³)")
            .replace("_per_", "/"))


def curves_figure(name, runs, labels, log="auto", title=""):
    """Panels of the curves of <name>.csv of every run, one panel per quantity."""
    from .cli import figure
    plt, ieee = figure()
    data = [(lab, *read(r / f"{name}.csv")) for r, lab in zip(runs, labels, strict=True)]
    xs = [hdr[0] for _, hdr, _ in data if hdr]
    kinds = {_is_p(hdr) for _, hdr, _ in data if hdr}
    mixed = len(kinds) > 1                       # n and p runs together: both names on the axes
    x0 = P_X.get(xs[0], xs[0]) if xs else "x"
    inv = {v: k for k, v in P_X.items()}
    if mixed and x0 in inv:                      # e.g. "VGS (n) / VSG (p) (V)"
        xlabel = f"{x0[:-2]} (n) / {inv[x0][:-2]} (p) (V)"
    else:
        xlabel = _pretty(xs[0]) if xs else "x"
    quantities: list[str] = []
    for _, hdr, _ in data:
        for h in hdr[1:]:
            q = _split(h)[0]
            if q not in quantities:
                quantities.append(q)
    nc = min(3, len(quantities)) or 1
    nr = -(-len(quantities) // nc) or 1
    fig, axs = plt.subplots(nr, nc, figsize=(3.2 * nc, 2.4 * nr), layout="constrained", squeeze=False)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    styles = ["-", "--", ":", "-."]
    many = len(runs) > 1
    for qi, q in enumerate(quantities):
        ax = axs.flat[qi]
        vals = []
        for ri, (lab, hdr, cols) in enumerate(data):
            tags = [(k, _split(h)[1]) for k, h in enumerate(hdr) if k and _split(h)[0] == q]
            for ti, (k, tag) in enumerate(tags):
                x, y = cols[0], cols[k]
                vals.append(y[np.isfinite(y)])
                text = ", ".join(t for t in ((lab if many else ""), tag.replace("_", " ")) if t)
                ax.plot(x, y, color=colors[ri % len(colors)], ls=styles[ti % 4], lw=1.0, label=text or None)
        v = np.concatenate(vals) if vals else np.array([])
        use_log = log == "y" or (log == "auto" and v.size and np.all(v > 0) and v.max() / v.min() > 1e3)
        if use_log:
            ax.set_yscale("log")
        ylab = _pretty(q)
        if mixed and q.startswith("ID_"):
            ylab = ylab.replace("ID", "ID (n) / ISD (p)", 1)
        elif mixed and q.startswith("QG_"):
            ylab = ylab.replace("QG", "QG (n) / -QG (p)", 1)
        ax.set_xlabel(xlabel); ax.set_ylabel(ylab, fontsize=7)
        if ax.get_legend_handles_labels()[0] and (many or len(ax.lines) > 1):
            ax.legend(fontsize=5)
    for k in range(len(quantities), nr * nc):
        axs.flat[k].set_visible(False)
    fig.suptitle(title or name, fontsize=8)
    return fig


def fom_figure(runs, labels, title=""):
    """Figures of merit of every run as grouped bars, one panel per quantity."""
    from .cli import figure
    plt, ieee = figure()
    tabs = []
    for r in runs:
        with open(r / "figures_of_merit.csv", encoding="utf-8") as f:
            tabs.append({row["quantity"]: (float(row["value"]), row.get("unit", "")) for row in csv.DictReader(f)
                         if row.get("value") not in (None, "", "nan")})
    qs = [q for q in tabs[0] if all(q in t for t in tabs)]
    nc = min(4, len(qs)) or 1
    nr = -(-len(qs) // nc) or 1
    fig, axs = plt.subplots(nr, nc, figsize=(2.3 * nc, 1.9 * nr), layout="constrained", squeeze=False)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for k, q in enumerate(qs):
        ax = axs.flat[k]
        v = [t[q][0] for t in tabs]
        ax.bar(range(len(v)), v, color=[colors[i % len(colors)] for i in range(len(v))])
        ax.set_xticks(range(len(v)), labels, rotation=30, ha="right", fontsize=5)
        ax.set_title(f"{q} ({tabs[0][q][1]})" if tabs[0][q][1] else q, fontsize=6)
        if all(x > 0 for x in v) and max(v) / min(v) > 1e3:
            ax.set_yscale("log")
    for k in range(len(qs), nr * nc):
        axs.flat[k].set_visible(False)
    fig.suptitle(title or "figures of merit", fontsize=8)
    return fig, qs
