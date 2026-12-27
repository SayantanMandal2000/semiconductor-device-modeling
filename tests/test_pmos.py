"""p-MOSFET (--type p): the mirror image of the n-MOSFET, hole parameters, source-referenced labels."""
import csv

import numpy as np
import pytest

from pmmd import cli, polarity
from pmmd.doping import parse
from pmmd.solvers import DD2D, MOS2D


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def test_mirror_of_the_device_description(check):
    """The p device is stored as its mirror image: species swapped, phi_m' = 2 chi + E_g - phi_m,
    Q_f' = -Q_f; the real values are kept. Defaults: p+ poly gate and n body."""
    n = MOS2D(L=60e-7, hc=2e-7, qf=-1e12, doping=[parse("uniform:p:5e17:surface:15nm")])
    p = MOS2D(L=60e-7, hc=2e-7, qf=+1e12, doping=[parse("uniform:n:5e17:surface:15nm")], polarity="p")
    check("default p+ poly gate", p.phi_m_real, 5.17, rel=1e-12)
    check("mirrored gate = n+ poly", p.phi_m, 4.05, rel=1e-12)
    assert (n.body_type_real, p.body_type_real, p.body_type) == ("p", "n", "p")
    check("mirrored Q_f", p.qf, n.qf, rel=1e-12)
    assert p.qf_real == 1e12
    assert np.allclose(n.net, p.net) and np.allclose(n.nd, p.nd)
    assert MOS2D(L=60e-7, hc=2e-7, phi_m=4.65, polarity="p").phi_m == pytest.approx(2 * 4.05 + 1.12 - 4.65)
    with pytest.raises(ValueError, match="device type"):
        MOS2D(L=60e-7, polarity="x")


def test_hole_parameters():
    n = DD2D(L=60e-7, hc=2e-7, mobility="doping")
    p = DD2D(L=60e-7, hc=2e-7, mobility="doping", polarity="p")
    assert (n.beta, p.beta, n.carrier, p.carrier) == (2.0, 1.0, "n", "p")
    assert (n.eta, p.eta) == (0.5, pytest.approx(1 / 3))
    # Caughey-Thomas for holes: about a third of the electron mobility in the lightly doped body
    ratio = p._low_field_mobility() / n._low_field_mobility()
    assert 0.25 < ratio.min() and ratio.max() < 0.75


@pytest.mark.slow
def test_pmos_is_the_exact_mirror_of_the_nmos(check):
    """Same transport model for both carriers: I_SD of the p-MOSFET at (V_SG, V_SD) equals I_D of the
    mirrored n-MOSFET at (V_GS, V_DS) = (V_SG, V_SD), with Q_f, D_it and extra doping included."""
    kw = dict(L=60e-7, Na=1e18, hc=2e-7, mobility="field", mu0=300.0, vsat=1e7, beta=2.0, ecrit=1.5e6, dit=5e11)
    n = DD2D(**kw, qf=-1e12, doping=[parse("uniform:p:5e17:surface:15nm")])
    p = DD2D(**kw, qf=+1e12, doping=[parse("uniform:n:5e17:surface:15nm")], polarity="p")
    for vg in (0.4, 1.0):
        n.solve_dd(vg, 0.5)
        p.solve_dd(vg, 0.5)
        check(f"I_SD(p) = I_D(n) at V = {vg}", p.drain_current(), n.drain_current(), rel=1e-6)
        assert p.history[-1] == n.history[-1]


def test_labels_of_a_p_run():
    polarity.ACTIVE["p"] = False
    assert polarity.text("I_D at V_GS = 0") == "I_D at V_GS = 0"         # n runs unchanged
    polarity.ACTIVE["p"] = True
    try:
        assert polarity.text("I_D-V_GS at V_DS = 1 V, V_BS = 0") == "I_SD-V_SG at V_SD = 1 V, V_SB = 0"
        assert polarity.text("(b) electron sheet density") == "(b) hole sheet density"
        assert polarity.csv_header(["VGS_V", "ID_uA_per_um_VDS_1V", "QG_fC_per_um"]) == \
            ["VSG_V", "ISD_uA_per_um_VSD_1V", "minusQG_fC_per_um"]
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        ax.set_xlabel("$V_{GS}$ (V)"); ax.set_ylabel(r"$I_D$ ($\mu$A/$\mu$m)")
        ax.plot([0, 1], [0, 1], label="$V_{DS}$ = 1 V"); ax.legend()
        polarity.relabel_figure(fig)
        assert ax.get_xlabel() == "$V_{SG}$ (V)" and ax.get_ylabel().startswith("$I_{SD}$")
        assert ax.get_legend().get_texts()[0].get_text() == "$V_{SD}$ = 1 V"
        plt.close(fig)
    finally:
        polarity.ACTIVE["p"] = False


def test_type_defaults():
    a = cli.build_parser().parse_args(["idvg", "--type", "p"])
    cli.resolve_type(a)
    assert (a.mu0, a.vsat, a.ecrit, a.body_type) == (125.0, 8e6, 0.85e6, "n")
    assert cli.phi_m_of(a) == 5.17 and cli.vt_sign(a) == -1.0
    b = cli.resolve_type(cli.build_parser().parse_args(["idvg"]))
    assert (b.mu0, b.vsat, b.ecrit, b.body_type) == (300.0, 1e7, 1.5e6, "p")
    c = cli.resolve_type(cli.build_parser().parse_args(["idvg", "--type", "p", "--mu0", "90", "--vsat", "none"]))
    assert (c.mu0, c.vsat) == (90.0, None)                                # given values win
    assert "p-MOSFET" in cli.describe(a) and "N_d" in cli.describe(a)


def test_idvg_p_type_end_to_end(tmp_path, capsys):
    out = tmp_path / "p"
    assert cli.main(["idvg", "--type", "p", "--L", "100nm", "--vgs", "0.5,1", "--vds", "0.05",
                     "--out", str(out), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "V_SG = -V_GS" in text and "I_SD-V_SG" in text and "I_D-V_GS" not in text
    hdr, rows = read_csv(out / "idvg.csv")
    assert hdr == ["VSG_V", "ISD_uA_per_um_VSD_0.05V"]
    i = [float(r[1]) for r in rows]
    assert 0 < i[0] < i[1]                                                # on, rising with V_SG
    dh, drows = read_csv(out / "doping.csv")                               # the real device: n body
    assert float(drows[0][2]) == pytest.approx(1e18) and float(drows[0][4]) > 0
    assert not polarity.ACTIVE["p"]                                       # reset after the run


def test_field_commands_refuse_p_type(tmp_path, capsys):
    for cmd in ("bands", "maps"):
        assert cli.main([cmd, "--type", "p", "--out", str(tmp_path / cmd), "--no-plot"]) == 2
        assert "not available for --type p" in capsys.readouterr().err


def test_plot_overlays_n_and_p_runs_on_the_same_axes(tmp_path):
    """pmmd plot puts the p-MOSFET columns (VSG_V, ISD_...) in the same panel as the n columns."""
    from pmmd import replot
    assert replot._split("ISD_uA_per_um_VSD_1V") == ("ID_uA_per_um", "VSD_1V")
    assert replot.n_name("gm_over_ISD_per_V") == "gm_over_ID_per_V" and replot.n_name("VSG_V") == "VGS_V"
    for name, (x, i) in {"n": ("VGS_V", "ID_uA_per_um_VDS_1V"), "p": ("VSG_V", "ISD_uA_per_um_VSD_1V")}.items():
        (tmp_path / name).mkdir()
        (tmp_path / name / "idvg.csv").write_text(f"{x},{i}\n0,1e-3\n0.5,10\n1,100\n", encoding="utf-8")
    fig = replot.curves_figure("idvg", [tmp_path / "n", tmp_path / "p"], ["nMOS", "pMOS"])
    axes = [a for a in fig.axes if a.get_visible()]
    assert len(axes) == 1 and len(axes[0].lines) == 2                     # one panel, both curves
    assert axes[0].get_xlabel() == "VGS (n) / VSG (p) (V)"
    assert axes[0].get_ylabel().startswith("ID (n) / ISD (p)")
    import matplotlib.pyplot as plt
    plt.close(fig)


def lombardi_holes(e_eff, n_body=1e17, t=300.0):
    """Hole inversion-layer mobility of the Lombardi model with its TCAD default hole parameters
    (surface roughness delta 2.05e14 V/s; acoustic phonons mu1 9.93e7, mu2 8.84e5, alpha 0.0317)
    and Caughey-Thomas for the bulk term, combined by Matthiessen's rule."""
    from pmmd.materials import mobility_ct
    mu_ac = 9.93e7 / (t * e_eff) + 8.84e5 * n_body ** 0.0317 / (t * e_eff ** (1 / 3))
    mu_sr = 2.05e14 / e_eff ** 2
    return 1 / (1 / float(mobility_ct(n_body, "p")) + 1 / mu_ac + 1 / mu_sr)


@pytest.mark.slow
def test_hole_mobility_follows_the_universal_curve(check_range):
    """Default hole parameters with --mobility field: mu_eff(E_eff) of a long p-MOSFET stays within
    8 % of the Lombardi hole curve from 0.3 to 1.2 MV/cm (E_eff with Q_inv/3)."""
    d = DD2D(L=1000e-7, Na=1e17, hc=2e-7, mobility="field", polarity="p",
             mu0=polarity.HOLE_MU0, vsat=polarity.HOLE_VSAT, ecrit=polarity.HOLE_ECRIT)
    for vg in (0.8, 1.2, 1.8):
        d.solve_dd(vg, 0.02)
        r = d.effective_mobility()
        assert 0.3e6 < r["e_eff"] < 1.25e6
        check_range(f"mu_eff / Lombardi at E_eff = {r['e_eff'] / 1e6:.2f} MV/cm",
                    r["mu_eff"] / lombardi_holes(r["e_eff"]), 0.92, 1.08)
