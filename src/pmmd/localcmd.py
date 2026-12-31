"""``pmmd mismatch``: the local spread of V_t from random dopants, metal grains and line-edge roughness, its shares,
A_VT, and Pelgrom's law."""
from __future__ import annotations

import time

import numpy as np

from . import local


def add_args(g, cli):
    """The options of the three sources (shared by mismatch and variation --local)."""
    g.add_argument("--W", type=cli.length, default=None, help="device width (default: the gate length, a square gate)")
    g.add_argument("--grain", type=cli.length, default=local.GRAIN, help="grain size of the gate metal (default 10nm)")
    g.add_argument("--sigma-phi", type=cli.positive, default=local.SIGMA_PHI,
                   help="1-sigma spread of the work function from grain to grain, eV (default 0.098, TiN)")
    g.add_argument("--ler", type=cli.length, default=local.EDGE,
                   help="line-edge roughness: rms of ONE edge (default 1nm; papers often quote 3 sigma)")
    g.add_argument("--ler-corr", type=cli.length, default=local.CORR,
                   help="correlation length of the edge along the width (default 25nm)")


def check(a):
    for v, n in ((a.grain, "--grain"), (a.ler, "--ler"), (a.ler_corr, "--ler-corr"), (a.W or a.L, "--W")):
        if not v > 0:
            raise ValueError(f"{n} must be > 0")
    if 3 * local.sigma_length(a.W or a.L, a.ler, a.ler_corr) >= 0.5 * a.L:
        raise ValueError("--ler: 3 sigma of the mean gate length is more than half of L; use a smaller roughness")


def pick_sources(a, text) -> list[str]:
    """The sources asked for; by default all, the grains only with a metal gate."""
    if text is None:
        return [s for s in local.SOURCES if s != "grains" or local.is_metal(a)]
    s = local.parse_sources(text)
    if "grains" in s and not local.is_metal(a):
        raise ValueError("grains: this device has a poly-silicon gate; choose a metal, e.g. --gate TiN")
    return s


def direct_grains(a, r, n: int):
    """V_t shift of n random grain patterns (strips) solved in full at the nominal V_t, and by the weight (V)."""
    d = r["dev"]
    psi, phin, i0 = d.psi.copy(), d.phin.copy(), d.drain_current()
    gate = d._dirichlet(d.VG, d.VDS)[0]
    pat = local.draw_grains(d.x[gate], a.grain, a.sigma_phi, n, a.seed)
    full = []
    for p in pat:
        g = np.zeros(d.nx)
        g[gate] = p
        d.gate_dphi, d._recent, d.psi, d.phin = g, [], psi.copy(), phin.copy()
        d.solve_dd(d.VG, d.VDS)
        full.append(-np.log(d.drain_current() / i0) * r["sens"]["i"] / r["sens"]["gm"] if d.converged else np.nan)
    d.gate_dphi, d.psi, d.phin = None, psi, phin
    return np.array(full), pat @ r["w"]


def cmd_mismatch(a) -> int:
    from . import cli
    check(a)
    src = pick_sources(a, a.sources)
    if not 0 < a.vds_lin < a.vds_sat:
        raise ValueError("mismatch: --vds-lin must be above 0 and below --vds-sat")
    if a.direct < 0 or a.direct == 1 or (a.direct and "grains" not in src):
        raise ValueError("mismatch: --direct needs at least 2 patterns and the source grains (a metal gate)")
    cli.make_device(a)
    d = cli.out_dir(a, "mismatch"); cli.start_log(d, "mismatch", a, doping=False)
    cli.write_doping(d, a, show=False)
    w, desc = a.W or a.L, cli.describe(a)
    cli.say(f"local variation (mismatch)  |  W = {w * 1e7:g} nm  |  {desc}")
    if a.sources is None and "grains" not in src:
        cli.say("  metal grains left out: the gate is poly-silicon (use e.g. --gate TiN)")
    t0 = time.perf_counter()
    res, vt = {}, None
    for k, vd in (("lin", a.vds_lin), ("sat", a.vds_sat)):
        res[k] = local.device(a, src, vd, w, vt)
        vt = res[k]["vt"]
    cli.say(f"  done in {time.perf_counter() - t0:.0f} s")
    um = np.sqrt(w * a.L) * 1e4
    hdr = ["source", "sigma_Vt_lin_mV", "sigma_Vt_sat_mV", "share_sat_%", "A_VT_sat_mV_um"]
    lab = {"rdf": "random dopants", "grains": f"metal grains, {a.grain * 1e7:g} nm, {1e3 * a.sigma_phi:g} mV",
           "ler": f"edge roughness, {a.ler * 1e7:g} nm rms, {a.ler_corr * 1e7:g} nm"}
    s, t = res["lin"], res["sat"]
    rows = [[lab[k], f"{1e3 * s['sigma'][k]:.2f}", f"{1e3 * t['sigma'][k]:.2f}",
             f"{100 * (t['sigma'][k] / t['total']) ** 2:.0f}", f"{1e3 * t['sigma'][k] * um:.3g}"] for k in src]
    rows.append(["together (root of the sum of squares)", f"{1e3 * s['total']:.2f}", f"{1e3 * t['total']:.2f}", "100",
                 f"{1e3 * t['total'] * um:.3g}"])
    rows.append(["difference of a matched pair (x sqrt 2)", f"{1e3 * np.sqrt(2) * s['total']:.2f}",
                 f"{1e3 * np.sqrt(2) * t['total']:.2f}", "", f"{1e3 * np.sqrt(2) * t['total'] * um:.3g}"])
    cli.say(); cli.say(cli.table(hdr, rows, ["{}"] * 5))
    cli.write_csv(d / "mismatch_summary.csv", hdr, rows)
    if "ler" in src:
        cli.say(f"  gate length averaged over W: sigma_L = {t['sigma_l'] * 1e7:.2f} nm;  dV_t/dL = "
                f"{s['dvt_dl'] * 1e-4:.2f} (lin), {t['dvt_dl'] * 1e-4:.2f} (sat) mV/nm")
    if "grains" in src:
        cli.say(f"  grains with every point of the gate counting alike: "
                f"{1e3 * local.sigma_grains_mean(a.L, w, a.grain, a.sigma_phi):.2f} mV")
    if a.direct:
        full, lin = direct_grains(a, t, a.direct)
        g = np.isfinite(full)
        cli.say(f"  {int(g.sum())} grain patterns along the channel solved in full: sigma V_t,sat = "
                f"{1e3 * full[g].std(ddof=1):.1f} mV, from the weight {1e3 * lin[g].std(ddof=1):.1f} mV, correlation "
                f"{np.corrcoef(full[g], lin[g])[0, 1]:.4f}  (strips: no averaging along W)")
        cli.write_csv(d / "mismatch_direct.csv", ["pattern", "dVt_full_mV", "dVt_weight_mV"],
                      [[k + 1, 1e3 * x, 1e3 * y] for k, (x, y) in enumerate(zip(full, lin, strict=True))])
    ws = np.geomspace(0.3 * w, 100 * w, 60)
    cur = {k: _against_width(k, t, w, ws, a) for k in src}
    cur["total"] = np.sqrt(sum(v ** 2 for v in cur.values()))
    cli.write_csv(d / "mismatch_width.csv", ["W_nm", *(f"sigma_{k}_mV" for k in cur)],
                  [[1e7 * x, *(1e3 * v[m] for v in cur.values())] for m, x in enumerate(ws)])
    cli.write_csv(d / "gate_weight.csv", ["x_nm", "weight_lin_per_nm", "weight_sat_per_nm"],
                  [[1e7 * x, p, q] for x, p, q in zip(t["x"], _density(s), _density(t), strict=True)])
    if not a.no_plot:
        cli.save_fig(_figure(a, src, res, ws, cur, desc.split(", mu0")[0]), d / "mismatch.png")
    cli.say(); cli.say(f"results: {d}")
    return 0


def _density(r):
    """The weight per nm of gate."""
    return r["w"] / (r["dx"] * 1e7)


def _against_width(k, r, w, ws, a):
    s = r["sigma"][k]
    if k == "rdf":
        return s * np.sqrt(w / ws)
    f, c = (local.mean_grains, a.grain) if k == "grains" else (local.mean_exponential, a.ler_corr)
    return s * np.sqrt(f(ws / c) / f(w / c))


def _figure(a, src, res, ws, cur, title):
    from . import cli
    plt, ieee = cli.figure()
    fig, ax = plt.subplots(1, 3, figsize=ieee.figsize(2, 0.4))
    col = {"rdf": "C1", "grains": "C2", "ler": "C3", "total": "k"}
    for k, c, l in (("lin", "k", a.vds_lin), ("sat", "C1", a.vds_sat)):
        ax[0].plot(res[k]["x"] * 1e7, 1e3 * _density(res[k]), "-", color=c, label=f"$V_{{DS}}$ = {l:g} V")
    ax[0].axhline(1e3 / (a.L * 1e7), color="0.5", ls=":", lw=0.8, label="plain average")
    ax[0].set_xlabel("x from the source junction (nm)"); ax[0].set_ylabel("weight in $V_t$ (mV/V per nm)")
    ax[0].set_title("(a) which part of the gate sets $V_t$", fontsize=7); ax[0].legend(fontsize=5)
    names = [*src, "total"]
    for m, k in enumerate(("lin", "sat")):
        v = [1e3 * (res[k]["sigma"][n] if n != "total" else res[k]["total"]) for n in names]
        ax[1].bar(np.arange(len(names)) + 0.38 * (m - 0.5), v, 0.36, color=("0.7", "C1")[m], edgecolor="k", lw=0.6,
                  label=("linear", "saturation")[m])
    ax[1].set_xticks(range(len(names)), [{"rdf": "dopants", "grains": "grains", "ler": "edges", "total": "all"}[n]
                                         for n in names], fontsize=6)
    ax[1].set_ylabel(r"$\sigma(V_t)$ (mV)"); ax[1].legend(fontsize=5)
    ax[1].set_title(f"(b) sources, W = {(a.W or a.L) * 1e7:g} nm", fontsize=7)
    for k in names:
        ax[2].plot(1 / np.sqrt(ws * a.L * 1e8), 1e3 * cur[k], color=col[k], ls="-" if k == "total" else "--",
                   label={**local.SOURCES, "total": "all"}[k])
    ax[2].set_xlabel(r"$1/\sqrt{WL}$ (1/$\mu$m)"); ax[2].set_ylabel(r"$\sigma(V_t)$ (mV)")
    ax[2].set_xlim(0, None); ax[2].set_ylim(0, None); ax[2].legend(fontsize=5)
    ax[2].set_title(f"(c) other widths, $V_{{DS}}$ = {a.vds_sat:g} V", fontsize=7)
    fig.suptitle(f"local variation  |  {title}", fontsize=7)
    fig.tight_layout()
    return fig
