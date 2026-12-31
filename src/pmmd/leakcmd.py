"""``pmmd leakage``: the off-state drain current split into its mechanisms (subthreshold, gate tunnelling, GIDL,
SRH) against V_GS, the V_GS of least leakage, and where GIDL and SRH are generated."""
from __future__ import annotations

import time

import numpy as np

MECH = [("sub", "subthreshold"), ("gate", "gate leakage"), ("gidl", "GIDL"), ("srh", "SRH")]
FLOOR = 1e-7                # uA/um: below it the drift-diffusion current is close to numerical noise


def subthreshold(vgs, i_d):
    """I_D with the points under FLOOR replaced by the exponential through the two lowest points above it
    (0 if there are no two such points in the subthreshold region)."""
    vgs, i = np.asarray(vgs, float), np.asarray(i_d, float).copy()
    bad = i < FLOOR
    good = np.flatnonzero(~bad)
    if bad.any():
        k = good[:2]
        if len(k) == 2 and i[k[0]] < 1e-1 and i[k[1]] > i[k[0]]:
            slope = np.log(i[k[1]] / i[k[0]]) / (vgs[k[1]] - vgs[k[0]])
            i[bad] = i[k[0]] * np.exp(slope * (vgs[bad] - vgs[k[0]]))
        else:
            i[bad] = 0.0
    return i


def split(vgs, i_d, ig, gen) -> dict:
    """Drain current of every mechanism (uA/um) and the total, from the solver current, the gate_leak and the
    drain_leak results of each point."""
    sub = subthreshold(vgs, i_d)
    out = dict(sub=sub, gate=np.array([-(q["igd"] + q["igcd"]) for q in ig]),
               gidl=np.array([g["i_gidl"] for g in gen]), srh=np.array([g["i_srh"] for g in gen]))
    out["total"] = sum(out[k] for k, _ in MECH)
    out["body"] = out["gidl"] + out["srh"]
    return out


def dominant(c, k) -> str:
    return max(MECH, key=lambda m: abs(c[m[0]][k]))[1]


def cmd_leakage(a) -> int:
    from . import cli
    a.gate_leakage = a.gidl = True
    a.vgs, a.vds = np.unique(a.vgs), np.unique(a.vds)
    if len(a.vgs) < 3:
        raise ValueError("leakage: --vgs needs at least 3 values")
    cli.tunnel_layers(a)                                    # barriers known? before the simulation
    d = cli.out_dir(a, "leakage"); cli.start_log(d, "leakage", a, doping=False)
    cli.write_doping(d, a, show=False)
    desc = cli.describe(a)
    cli.say(f"leakage by mechanism  |  {desc}")
    res, maps = {}, None
    for vd in map(float, a.vds):
        t0 = time.perf_counter()
        ig, gen = [], []
        i_d = cli.transfer(a, a.vgs, vd, ig=ig, gen=gen)
        res[vd] = split(a.vgs, i_d, ig, gen)
        maps = gen[0]                                       # lowest V_GS at the highest V_DS
        cli.write_csv(d / f"leakage_VDS_{vd:g}V.csv",
                      ["VGS_V", "subthreshold_uA_per_um", "gate_uA_per_um", "GIDL_uA_per_um", "SRH_uA_per_um",
                       "total_uA_per_um", "body_uA_per_um", "dominant"],
                      [[v, *(res[vd][m][k] for m in ("sub", "gate", "gidl", "srh", "total", "body")),
                        dominant(res[vd], k)] for k, v in enumerate(a.vgs)])
        cli.say(f"  V_DS = {vd:g} V: {len(a.vgs)} points in {time.perf_counter() - t0:.0f} s")
    rows = []
    for vd, c in res.items():
        m = int(np.argmin(np.abs(c["total"])))
        pick = {0: "lowest V_GS", m: "least leakage"}
        k0 = int(np.argmin(np.abs(a.vgs)))
        if abs(a.vgs[k0]) < 1e-9:
            pick[k0] = "off (V_GS = 0)" + (", least leakage" if k0 == m else "")
        for k in sorted(pick):
            rows.append([f"{vd:g}", f"{a.vgs[k]:g}", pick[k], *(f"{c[q][k]:.3g}" for q in
                                                               ("sub", "gate", "gidl", "srh", "total", "body")),
                         dominant(c, k)])
    hdr = ["V_DS", "V_GS", "point", "subthreshold", "gate", "GIDL", "SRH", "total", "body", "largest"]
    cli.write_csv(d / "leakage_summary.csv", hdr, rows)
    cli.say(); cli.say(cli.table(hdr, rows, ["{}"] * len(hdr)))
    cli.say("  currents into the drain in uA/um; body: holes of GIDL and SRH leaving through the body contact")
    cli.say(f"  subthreshold below {FLOOR:g} uA/um (numerical floor) is extrapolated along its slope")
    if not a.no_plot:
        cli.save_fig(_figure(a, res, maps, desc.split(", mu0")[0]), d / "leakage.png")
    cli.say(); cli.say(f"results: {d}")
    return 0


def _figure(a, res, gen, title):
    from . import cli
    plt, ieee = cli.figure()
    fig, axs = plt.subplots(2, 2, figsize=ieee.figsize(2, 0.75))
    ax = axs.ravel()

    def mag(y):
        y = np.abs(y)
        return np.where(y > 1e-14, y, np.nan)
    vd = max(res)
    c = res[vd]
    ax[0].semilogy(a.vgs, mag(c["total"]), color="0.6", lw=2.5, label="total")
    for k, (key, lab) in enumerate(MECH):
        ax[0].semilogy(a.vgs, mag(c[key]), color=f"C{k}", ls=("-", "--", "-.", ":")[k], label=lab)
    m = int(np.argmin(np.abs(c["total"])))
    ax[0].plot(a.vgs[m], abs(c["total"][m]), "o", ms=4, mfc="none", color="k")
    top = max(1e-2, 3 * abs(c["total"][int(np.argmin(np.abs(a.vgs)))]))
    ax[0].set_ylim(1e-11, top)
    share = np.array([np.abs(c[key]) for key, _ in MECH])
    share = 100 * share / np.maximum(share.sum(axis=0), 1e-30)
    ax[1].stackplot(a.vgs, share, labels=[lab for _, lab in MECH], colors=[f"C{k}" for k in range(4)], alpha=0.75)
    ax[1].set_ylim(0, 100); ax[1].set_xlim(a.vgs[0], a.vgs[-1])
    for k, v in enumerate(res):
        ax[2].semilogy(a.vgs, mag(res[v]["total"]), color=f"C{k}", label=f"$V_{{DS}}$ = {v:g} V")
        ax[2].semilogy(a.vgs, mag(res[v]["body"]), color=f"C{k}", ls=":", label=f"body, {v:g} V")
    ax[2].set_ylim(1e-11, top)
    x, y = gen["x"], gen["y"]
    near = y <= 60
    g = np.log10(np.maximum((gen["g_gidl"] + gen["g_srh"])[:, near], 1.0)).T
    im = ax[3].pcolormesh(x, y[near], g, cmap="inferno", shading="nearest", vmin=max(g.max() - 10, 0), rasterized=True)
    ax[3].invert_yaxis()
    fig.colorbar(im, ax=ax[3]).set_label("log$_{10}$ G (cm$^{-3}$s$^{-1}$)", fontsize=6)
    for q, (t, xl, yl) in zip(ax, [
            (f"(a) drain leakage, $V_{{DS}}$ = {vd:g} V (circle: least)", "$V_{GS}$ (V)", r"current ($\mu$A/$\mu$m)"),
            (f"(b) share of each mechanism, $V_{{DS}}$ = {vd:g} V", "$V_{GS}$ (V)", "share (%)"),
            ("(c) total and body current", "$V_{GS}$ (V)", r"current ($\mu$A/$\mu$m)"),
            (f"(d) GIDL + SRH generation, $V_{{GS}}$ = {a.vgs[0]:g} V, $V_{{DS}}$ = {vd:g} V",
             "x from the source (nm)", "depth (nm)")], strict=True):
        q.set_title(t, fontsize=6); q.set_xlabel(xl); q.set_ylabel(yl)
    for q in ax[:3]:
        q.legend(fontsize=5)
    fig.suptitle(f"leakage by mechanism  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig
