"""``pmmd heat``: the output curves with and without self-heating, the temperature it costs and where the device is
hot."""
from __future__ import annotations

import contextlib
import copy
import multiprocessing
import os
import time

import numpy as np

HOT = 600.0                 # K: beyond it the mobility and n_i models are extrapolated


def _curve(job):
    from . import cli
    key, a, vg = job
    heat: list = []
    return key, cli.output(a, a.vds, vg, heat=heat), heat


def cmd_heat(a) -> int:
    from . import cli
    a.vgs, a.vds = np.unique(a.vgs), np.unique(a.vds)
    if len(a.vds) < 3 or a.vds[0] < 0:
        raise ValueError("heat: --vds needs at least 3 values, none negative")
    a.self_heating = True
    cold = copy.copy(a)
    cold.self_heating, cold.rth, cold.box = False, None, None
    cli.make_device(a)                                              # options valid? before the simulation
    d = cli.out_dir(a, "heat"); cli.start_log(d, "heat", a, doping=False)
    cli.write_doping(d, a, show=False)
    desc = cli.describe(a)
    cli.say(f"self-heating  |  {desc}")
    todo = [((vg, h), b, vg) for vg in map(float, a.vgs) for h, b in ((True, a), (False, cold))]
    jobs = min(a.jobs or os.cpu_count() or 1, len(todo))
    par = jobs > 1 and "fork" in multiprocessing.get_all_start_methods()
    cli.say(f"  {len(todo)} curves of {len(a.vds)} points" + (f" ({jobs} at a time)" if par else "") + " ...")
    t0, res, got = time.perf_counter(), {}, {}
    with (multiprocessing.get_context("fork").Pool(jobs) if par else contextlib.nullcontext()) as pool:
        for key, i, heat in (pool.imap_unordered(_curve, todo) if par else map(_curve, todo)):
            got[key] = i, heat
    cli.say(f"  done in {time.perf_counter() - t0:.0f} s")
    for vg in map(float, a.vgs):
        i0, (i1, hot) = got[vg, False][0], got[vg, True]
        res[vg] = dict(i0=i0, i1=i1, heat=hot, g0=np.gradient(i0, a.vds), g1=np.gradient(i1, a.vds))
        cli.write_csv(d / f"heat_VGS_{vg:g}V.csv",
                      ["VDS_V", "ID_isothermal_uA_per_um", "ID_heated_uA_per_um", "power_mW_per_um", "T_channel_K",
                       "T_source_K", "T_peak_K"],
                      [[v, i0[k], i1[k], q["power"], q["t_channel"], q["t_source"], q["t_peak"]]
                       for k, (v, q) in enumerate(zip(a.vds, hot, strict=True))])
    hdr = ["V_GS", "V_DS", "I_D isothermal", "I_D heated", "change", "g_ds isothermal", "g_ds heated", "power",
           "T channel", "T peak", "R_th"]
    rows = []
    for vg, r in res.items():
        q = r["heat"][-1]
        rows.append([f"{vg:g}", f"{a.vds[-1]:g}", f"{r['i0'][-1]:.4g}", f"{r['i1'][-1]:.4g}",
                     f"{100 * (r['i1'][-1] / r['i0'][-1] - 1):+.1f} %", f"{r['g0'][-1]:.3g}", f"{r['g1'][-1]:.3g}",
                     f"{q['power']:.3g}", f"{q['t_channel']:.1f}", f"{q['t_peak']:.1f}", f"{q['rth']:.3g}"])
    cli.write_csv(d / "heat_summary.csv", hdr, rows)
    cli.say(); cli.say(cli.table(hdr, rows, ["{}"] * len(hdr)))
    cli.say("  I_D in uA/um, g_ds in uS/um, power in mW/um, T in K, R_th (channel to ambient) in K um/mW")
    q = res[max(res)]["heat"][-1]
    cli.say(f"  hottest point: {q['t_peak'] - a.T:.1f} K above the ambient, {q['x_peak'] * 1e7:.0f} nm from the "
            f"source junction (channel: 0 to {a.L * 1e7:g} nm), {q['y_peak'] * 1e7:.1f} nm deep")
    if any(r["g1"][-1] < 0 for r in res.values()):
        cli.say("  negative g_ds: the current falls with V_DS because the device heats faster than the field helps")
    if q["t_peak"] > HOT:
        cli.say(f"  warning: above {HOT:g} K the models are extrapolated; use these values with care")
    if not a.no_plot:
        cli.save_fig(_figure(a, res, desc.split(", mu0")[0]), d / "heat.png")
    cli.say(); cli.say(f"results: {d}")
    return 0


def _figure(a, res, title):
    from . import cli
    plt, ieee = cli.figure()
    fig, axs = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.75))
    ax = axs.ravel()
    for k, (vg, r) in enumerate(res.items()):
        lab = f"$V_{{GS}}$ = {vg:g} V"
        ax[0].plot(a.vds, r["i0"], color=f"C{k}", ls="--")
        ax[0].plot(a.vds, r["i1"], color=f"C{k}", ls="-", label=lab)
        p = [q["power"] for q in r["heat"]]
        ax[1].plot(p, [q["t_channel"] for q in r["heat"]], color=f"C{k}", ls="-", label=lab)
        ax[1].plot(p, [q["t_peak"] for q in r["heat"]], color=f"C{k}", ls=":")
    q = res[max(res)]["heat"][-1]
    m, dev_x, y = q["T"], q["x"], q["y"]
    im = ax[2].pcolormesh(dev_x, y, m.T, cmap="inferno", shading="nearest", rasterized=True)
    ax[2].invert_yaxis()
    ax[2].plot([0, a.L * 1e7], [0, 0], color="w", lw=2.5, clip_on=False)
    fig.colorbar(im, ax=ax[2]).set_label("T (K)", fontsize=6)
    ax[3].plot(dev_x, m[:, 0], color="C3", label="temperature")
    ax[3].axvspan(0, a.L * 1e7, color="0.92", zorder=0)
    twin = ax[3].twinx()
    twin.plot(dev_x, q["line"], color="0.4", ls="--", lw=0.9, label="heat released")
    twin.set_ylabel(r"heat (mW/$\mu$m per nm)", fontsize=6); twin.tick_params(labelsize=6)
    twin.set_ylim(0, None)
    bias = f"$V_{{GS}}$ = {max(res):g} V, $V_{{DS}}$ = {a.vds[-1]:g} V"
    for s, (t, xl, yl) in zip(ax, [
            ("(a) solid: self-heating, dashed: isothermal", "$V_{DS}$ (V)", r"$I_D$ ($\mu$A/$\mu$m)"),
            ("(b) channel (solid) and hottest point (dotted)", r"power (mW/$\mu$m)", "temperature (K)"),
            (f"(c) temperature, {bias}", "x from the source junction (nm)", "depth (nm)"),
            ("(d) along the surface (grey: channel)", "x from the source junction (nm)", "temperature (K)")],
            strict=True):
        s.set_title(t, fontsize=6); s.set_xlabel(xl); s.set_ylabel(yl)
    for s in ax[:2]:
        s.legend(fontsize=5)
    h1, l1 = ax[3].get_legend_handles_labels(); h2, l2 = twin.get_legend_handles_labels()
    ax[3].legend(h1 + h2, l1 + l2, fontsize=5, loc="upper left")
    fig.suptitle(f"self-heating  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig
