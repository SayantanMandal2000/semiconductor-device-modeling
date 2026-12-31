"""The design-curve figure: eight panels from the CSV files of a ``pmmd design`` run, for
one device or overlaid for several (``compare --command design``, ``batch``).

    (a) I_D-V_GS, log, linear and saturation V_DS     (b) I_D-V_GS, linear scale
    (c) I_D-V_DS output family                         (d) g_m-V_GS (saturation)
    (e) g_m/I_D-I_D (sizing chart)                     (f) g_ds-V_DS (log)
    (g) C_gg-V_GS (saturation)                         (h) f_T-g_m/I_D (speed vs efficiency)
"""
from __future__ import annotations

import csv
import pathlib

import numpy as np

PANELS = ["(a) $I_D$–$V_{GS}$ (log)", "(b) $I_D$–$V_{GS}$ (linear)", "(c) $I_D$–$V_{DS}$",
          r"(d) $g_m$–$V_{GS}$ (sat)", r"(e) $g_m/I_D$–$I_D$ (sat)", r"(f) $g_{ds}$–$V_{DS}$",
          r"(g) $C_{gg}$–$V_{GS}$ (sat)", r"(h) $f_T$–$g_m/I_D$ (sat)"]
STYLES = ["-", "--", ":", "-."]


def _read(path: pathlib.Path):
    if not path.exists():
        return None, None
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    if len(rows) < 2:
        return None, None
    return rows[0], np.array([[float(v) for v in r] for r in rows[1:]])


def design_figure(_out, entries, title: str = ""):
    """entries: [(folder, label, colour)]; returns the matplotlib figure."""
    from .cli import figure
    plt, ieee = figure()
    fig, axs = plt.subplots(2, 4, figsize=ieee.figsize(2, 0.62))
    ax = axs.ravel()
    many = len(entries) > 1

    def look(color, j):
        """Curve j of a device: one device: a colour each; several: the colour of the device and a line style."""
        return dict(color=color, ls=STYLES[(j - 1) % 4]) if many else dict(color=f"C{(j - 1) % 8}", ls="-")
    for folder, label, color in entries:
        folder = pathlib.Path(folder)
        tag = f"{label}, " if many else ""
        h, d = _read(folder / "idvg.csv")
        if d is not None:
            for j in (1, 2):
                vds = h[j].rsplit("_", 1)[-1]
                kw = dict(**look(color, j), label=f"{tag}{vds}")
                ax[0].semilogy(d[:, 0], np.where(d[:, j] > 1e-9, d[:, j], np.nan), **kw)   # no floor plateau
                ax[1].plot(d[:, 0], d[:, j], **kw)
        h, d = _read(folder / "idvd.csv")
        if d is not None:
            for j in range(1, d.shape[1]):
                ax[2].plot(d[:, 0], d[:, j], **look(color, j),
                           label=f"{tag}{h[j].rsplit('_', 1)[-1]}")
        h, d = _read(folder / "gds.csv")
        if d is not None:
            for j in range(1, d.shape[1]):
                ok = d[:, 0] > 0.04
                ax[5].semilogy(d[ok, 0], np.maximum(d[ok, j], 1e-6), **look(color, j))
        h, d = _read(folder / "small_signal.csv")
        if d is not None:
            from .replot import n_name
            c = {n_name(name): k for k, name in enumerate(h)}           # p-MOSFET columns too
            idc = d[:, 1]
            on = idc > 1e-4                                   # above the numerical noise floor
            ax[3].plot(d[:, 0], d[:, c["gm_uS_per_um"]], color=color, ls="-", label=label or None)
            ax[4].semilogx(idc[on], d[on, c["gm_over_ID_per_V"]], color=color, ls="-", label=label or None)
            if "Cgg_fF_per_um" in c:
                ax[6].plot(d[:, 0], d[:, c["Cgg_fF_per_um"]], color=color, ls="-")
                ft = d[:, c["fT_GHz"]]
                good = on & (ft > 0)
                ax[7].semilogy(d[good, c["gm_over_ID_per_V"]], ft[good], color=color, ls="-")
    labels = [(r"$V_{GS}$ (V)", r"$I_D$ ($\mu$A/$\mu$m)"), (r"$V_{GS}$ (V)", r"$I_D$ ($\mu$A/$\mu$m)"),
              (r"$V_{DS}$ (V)", r"$I_D$ ($\mu$A/$\mu$m)"), (r"$V_{GS}$ (V)", r"$g_m$ ($\mu$S/$\mu$m)"),
              (r"$I_D$ ($\mu$A/$\mu$m)", r"$g_m/I_D$ (1/V)"), (r"$V_{DS}$ (V)", r"$g_{ds}$ ($\mu$S/$\mu$m)"),
              (r"$V_{GS}$ (V)", r"$C_{gg}$ (fF/$\mu$m)"), (r"$g_m/I_D$ (1/V)", r"$f_T$ (GHz)")]
    for k, a in enumerate(ax):
        a.set_title(PANELS[k], fontsize=6)
        a.set_xlabel(labels[k][0], fontsize=5)
        a.set_ylabel(labels[k][1], fontsize=5)
        a.tick_params(labelsize=4.5)
    if many:
        if ax[3].get_legend_handles_labels()[0]:          # no g_m data (no small_signal.csv): no legend
            ax[3].legend(fontsize=4)
        ax[0].text(0.02, 0.97, "solid: lin V_DS, dashed: sat V_DS", transform=ax[0].transAxes,
                   fontsize=4, va="top")
        ax[2].text(0.02, 0.97, "line style: V_GS (solid lowest)", transform=ax[2].transAxes, fontsize=4,
                   va="top")
    else:
        for i in (0, 2):
            ax[i].legend(fontsize=4)
    if title:
        fig.suptitle(title, fontsize=7)
    fig.tight_layout()
    return fig
