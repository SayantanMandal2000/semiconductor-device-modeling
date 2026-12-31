"""``pmmd ig``: gate leakage against V_GS, its split over source overlap, channel and drain overlap, and a
comparison of oxide thicknesses or of a high-k stack with SiO2 of the same EOT."""
from __future__ import annotations

import contextlib
import copy
import io
import multiprocessing
import os
import time

import numpy as np

PARTS = ("ig", "igs", "igc", "igd", "igcd")
HEADER = ["VGS_V", "ID_uA_per_um", "IG_uA_per_um", "IG_source_overlap", "IG_channel", "IG_drain_overlap",
          "IG_channel_from_drain", "ID_total_uA_per_um", "JG_midchannel_A_per_cm2"]


def rows_of(vgs, i_d, ig) -> list:
    """CSV rows of one curve (currents in uA/um); the drain terminal carries I_D - I_gd - I_gcd."""
    return [[v, i, *(q[k] for k in PARTS), i - q["igd"] - q["igcd"], q["j_mid"]]
            for v, i, q in zip(vgs, i_d, ig, strict=True)]


def variants(a) -> list[tuple[str, str, object]]:
    """[(label, folder, args)] of the run."""
    from . import cli
    lay = cli.gate_layers(a)
    plain = len(lay) == 1 and lay[0][0] == "SiO2"
    names = "/".join(n for n, _, _ in lay)
    if a.eot_list:
        out = []
        for e in a.eot_list:
            b = copy.copy(a)
            b.tox, b.eot = None, e
            t = f"{e * 1e7:g} nm"
            out.append((f"SiO2 {t}" if plain else f"{names}, EOT {t}", f"eot_{e * 1e7:g}nm", b))
    else:
        t = f"{cli.eot_of(lay) * 1e7:.3g} nm"
        out = [(f"SiO2 {t}" if plain else f"{names}, EOT {t}", "device", a)]
    if a.vs_sio2:
        if plain:
            raise ValueError("--vs-sio2 compares a high-k stack with SiO2 of the same EOT: give the stack with "
                             "--gate-stack, e.g. --gate-stack SiO2:0.5nm,HfO2:8nm")
        for label, f, b in list(out):
            c = copy.copy(b)
            c.gate_stack, c.tox, c.eot = None, None, cli.eot_of(cli.gate_layers(b))
            out.append((label.replace(names + ", EOT", "SiO2"), f + "_sio2", c))
    return out


def _run(x):
    from . import cli
    k, b = x
    text, t0 = io.StringIO(), time.perf_counter()
    res = {}
    with contextlib.redirect_stdout(text):
        for vd in b.vds:
            ig = []
            i_d = cli.transfer(b, b.vgs, float(vd), ig=ig)
            res[float(vd)] = (i_d, ig)
    return k, res, text.getvalue(), time.perf_counter() - t0


def _at(vgs, y, v):
    return float(np.interp(v, vgs, y)) if vgs[0] - 1e-9 <= v <= vgs[-1] + 1e-9 else float("nan")


def cmd_ig(a) -> int:
    from . import cli
    a.gate_leakage = True
    a.vgs, a.vds = np.unique(a.vgs), np.unique(a.vds)
    if len(a.vgs) < 3:
        raise ValueError("ig: --vgs needs at least 3 values")
    todo = variants(a)
    for _, _, b in todo:                               # barriers and gate checked before any simulation
        cli.tunnel_layers(b)
        cli.device_kwargs(b)
    d = cli.out_dir(a, "ig"); cli.start_log(d, "ig", a, doping=False)
    cli.write_doping(d, a, show=False)                 # saved; --show opens only the leakage figure
    desc = cli.describe(a)
    if a.eot_list:                                     # the thickness differs per run: list them instead
        lay = cli.gate_layers(a)
        now = [t for t in desc.split(", ") if t.startswith(("t_ox", "gate stack", "EOT"))]
        name = "EOT" if a.gate_stack else "t_ox"
        if now:
            desc = desc.replace(now[0], f"{name} = {' / '.join(f'{e * 1e7:g}' for e in a.eot_list)} nm"
                                + (f" ({'/'.join(n for n, _, _ in lay)})" if a.gate_stack else ""), 1)
    cli.say(f"gate leakage  |  {desc}")
    jobs = min(a.jobs or os.cpu_count() or 1, len(todo))
    par = jobs > 1 and "fork" in multiprocessing.get_all_start_methods()
    cli.say(f"  {len(todo)} gate stack(s) x {len(a.vds)} V_DS x {len(a.vgs)} V_GS"
            + (f", {jobs} at a time" if par else "") + " ...")
    done, args = {}, [(k, b) for k, (_, _, b) in enumerate(todo)]
    with (multiprocessing.get_context("fork").Pool(jobs) if par else contextlib.nullcontext()) as pool:
        for k, res, text, t in (pool.imap_unordered(_run, args) if par else map(_run, args)):
            done[k] = res
            cli.say(f"  {todo[k][0]}: done in {t:.0f} s")
            for ln in text.splitlines():
                if "warning" in ln:
                    cli.say(ln)
    vlo, vhi, von = float(a.vds[0]), float(a.vds[-1]), float(a.vgs[-1])
    table = []
    for k, (label, f, _) in enumerate(todo):
        (d / f).mkdir(exist_ok=True)
        for vd, (i_d, ig) in done[k].items():
            cli.write_csv(d / f / f"gate_current_VDS_{vd:g}V.csv", HEADER, rows_of(a.vgs, i_d, ig))
        i_lo, g_lo = done[k][vlo]
        i_hi, g_hi = done[k][vhi]
        tot = np.array([i - q["igd"] - q["igcd"] for i, q in zip(i_hi, g_hi, strict=True)])
        g0 = _at(a.vgs, np.array([q["ig"] for q in g_hi]), 0.0)
        table.append([label, g_lo[-1]["j_mid"], g_lo[-1]["ig"], g0, _at(a.vgs, i_hi, 0.0), _at(a.vgs, tot, 0.0)])
        if abs(g_lo[-1]["ig"]) > 0.05 * abs(i_lo[-1]):
            cli.say(f"  warning ({label}): I_G is {100 * abs(g_lo[-1]['ig'] / i_lo[-1]):.0f} % of I_D at V_GS = "
                    f"{von:g} V: its feedback on the channel is not included, so take both as estimates")
    hdr = ["gate stack", f"J_G at {von:g} V (A/cm2)", f"I_G at {von:g} V (uA/um)", "I_G off", "I_D off",
           "I_D off + I_G"]
    cli.write_csv(d / "ig_summary.csv", ["gate_stack", "JG_on_A_per_cm2", "IG_on_uA_per_um", "IG_off_uA_per_um",
                                         "ID_off_uA_per_um", "ID_off_total_uA_per_um"], table)
    cli.say(); cli.say(cli.table(hdr, table, ["{}"] + ["{:.3g}"] * 5))
    cli.say(f"  on: V_GS = {von:g} V, V_DS = {vlo:g} V (J_G at mid-channel); off: V_GS = 0, V_DS = {vhi:g} V; "
            + ("I_G > 0 flows into the gate" if cli.polarity_of(a) == "n" else
               "I_G > 0: holes from the channel to the gate"))
    if not a.no_plot:
        fig = _figure(a, todo, done, vlo, vhi, desc.split(", mu0")[0])
        cli.save_fig(fig, d / "ig.png")
    cli.say(); cli.say(f"results: {d}")
    return 0


def _figure(a, todo, done, vlo, vhi, title):
    from . import cli
    plt, ieee = cli.figure()
    fig, axs = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.75))
    ax = axs.ravel()

    def mag(y):
        y = np.abs(np.asarray(y, float))
        return np.where(y > max(1e-30, 1e-12 * np.nanmax(y)), y, np.nan)      # hide numerical zeros
    for k, (label, _, _) in enumerate(todo):
        ax[0].semilogy(a.vgs, mag([q["j_mid"] for q in done[k][vlo][1]]), color=f"C{k}", label=label)
    i_d, ig = done[0][vhi]
    for key, lab, ls in (("ig", "total", "-"), ("igs", "source overlap", "--"), ("igc", "channel", "-."),
                         ("igd", "drain overlap", ":")):
        ax[1].semilogy(a.vgs, mag([q[key] for q in ig]), ls=ls, label=lab)
    ax[2].semilogy(a.vgs, mag(i_d), label="$I_D$ (channel)")
    ax[2].semilogy(a.vgs, mag([q["ig"] for q in ig]), "--", label="$|I_G|$")
    ax[2].semilogy(a.vgs, mag([r[7] for r in rows_of(a.vgs, i_d, ig)]), ":", label="$I_D$ + gate leakage")
    k0 = int(np.argmin(np.abs(a.vgs)))
    for k, ls in ((len(a.vgs) - 1, "-"), (k0, "--")):
        q = ig[k]
        ax[3].semilogy(q["xg"], mag(q["jg"]), ls=ls, label=f"$V_{{GS}}$ = {a.vgs[k]:g} V")
    first = todo[0][0]
    for q, (t, xl, yl) in zip(ax, [
            (f"(a) mid-channel, $V_{{DS}}$ = {vlo:g} V", "$V_{GS}$ (V)", "$|J_G|$ (A/cm$^2$)"),
            (f"(b) {first}: where it flows, $V_{{DS}}$ = {vhi:g} V", "$V_{GS}$ (V)", r"$|I_G|$ ($\mu$A/$\mu$m)"),
            (f"(c) {first}: against $I_D$, $V_{{DS}}$ = {vhi:g} V", "$V_{GS}$ (V)", r"current ($\mu$A/$\mu$m)"),
            (f"(d) {first}: along the gate, $V_{{DS}}$ = {vhi:g} V", "x from the source (nm)",
             "$|J_G|$ (A/cm$^2$)")], strict=True):
        q.set_title(t, fontsize=6); q.set_xlabel(xl); q.set_ylabel(yl); q.legend(fontsize=5)
    fig.suptitle(f"gate leakage  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig
