"""Plotting features: figure formats, band diagrams, field maps and cutlines, animations, replot."""
import csv
import os

import numpy as np
import pytest

from pmmd import cli, fields, replot
from pmmd.plotting import save as figsave
from pmmd.solvers.dd2d import DD2D

NM = 1e-7
STACK = [(3.9, 0.5 * NM), (22.0, 2 * NM)]


@pytest.fixture(scope="module")
def dev():
    d = DD2D(L=100 * NM, stack=STACK, phi_m=4.65)
    for vd in (0.05, 0.25, 0.5):
        d.solve_dd(1.0, vd)
    return d


@pytest.fixture(autouse=True)
def _no_env(monkeypatch):
    monkeypatch.delenv("PMMD_FORMAT", raising=False)
    monkeypatch.delenv("PMMD_DPI", raising=False)
    monkeypatch.setenv("PMMD_SHOW", "0")


def _rows(path):
    with open(path) as f:
        return list(csv.reader(f))


# ------------------------------------------------------------------ figure formats
def test_parse_formats():
    assert figsave.parse_formats("png,pdf,svg") == ("pdf", "svg")
    assert figsave.parse_formats("PDF, .svg,pdf") == ("pdf", "svg")
    assert figsave.parse_formats("") == ()
    with pytest.raises(ValueError, match="unknown figure format"):
        figsave.parse_formats("bmp")


def test_tiff_and_alias():
    assert figsave.parse_formats("tif,TIFF,pdf") == ("tiff", "pdf")


def test_gif_kept_alive_for_show(tmp_path):
    """With --show in a window the animation object is kept, so the window plays it."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    (ln,) = ax.plot([0, 1], [0, 0])
    try:
        cli.SHOW["backend"] = "agg"
        out = cli.save_gif(fig, lambda k: ln.set_ydata([k, k]), 3, tmp_path / "a.gif", 5)
        assert out.exists() and len(cli.ANIMATIONS) == 1
    finally:
        cli.SHOW.clear(); cli.ANIMATIONS.clear(); plt.close(fig)
    cli.save_gif(*plt.subplots()[:1], lambda k: None, 2, tmp_path / "b.gif", 5)
    assert cli.ANIMATIONS == []                                            # no window: nothing kept


def test_save_writes_every_format(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(); ax.plot([0, 1])
    figsave.configure("pdf,svg,eps,tiff", 120)
    files = figsave.save(fig, tmp_path / "a.png")
    assert [f.name for f in files] == ["a.png", "a.pdf", "a.svg", "a.eps", "a.tiff"]
    assert all(f.stat().st_size > 0 for f in files)
    with pytest.raises(ValueError, match="> 0"):
        figsave.configure(None, 0)


def test_cli_format_is_for_that_run_only(tmp_path, capsys):
    assert cli.main(["doping", "--format", "pdf", "--dpi", "90", "--out", str(tmp_path)]) == 0
    assert (tmp_path / "doping.pdf").exists() and (tmp_path / "doping.png").exists()
    assert "PMMD_FORMAT" not in os.environ and "PMMD_DPI" not in os.environ
    with pytest.raises(SystemExit):
        cli.main(["doping", "--format", "bmp"])
    assert "unknown figure format" in capsys.readouterr().err


# ------------------------------------------------------------------ quantities
def test_current_density_integrates_to_the_drain_current(dev):
    """The node current density across the channel centre carries the terminal current."""
    jx, _ = dev.current_density()
    i = int(np.argmin(np.abs(dev.x - 0.5 * (dev.xs + dev.xd))))
    y = dev.y[dev.j0:]
    assert abs(np.trapezoid(jx[i, dev.j0:], y)) == pytest.approx(abs(dev.drain_current()), rel=0.03)
    assert np.all(jx[:, :dev.j0] == 0)                                     # no current in the oxide


def test_hole_density_follows_the_body(dev):
    p, n = dev.hole_density(), dev.n
    si = (slice(None), slice(dev.j0, None))
    want = dev.ni ** 2 * np.exp((dev.VB - dev.phin[si]) / dev.vt)          # p n = n_i^2 exp((phi_p - phi_n)/V_t)
    assert np.allclose(p[si] * n[si], want, rtol=1e-6)
    assert np.all(p[:, :dev.j0] == 0)


def test_displacement_continuity_across_the_stack(dev):
    """k_1 E_1 = k_2 E_2: the field in SiO2 is 22/3.9 times the field in HfO2."""
    _, ey = fields.electric_field(dev)
    i = int(np.argmin(np.abs(dev.x - 0.5 * (dev.xs + dev.xd))))
    col = dev.psi[i]
    at = lambda yy: col[int(np.argmin(np.abs(dev.y - yy)))]
    e_sio2 = -(at(0.0) - at(-0.5 * NM)) / (0.5 * NM)
    e_hfo2 = -(at(-0.5 * NM) - at(-2.5 * NM)) / (2 * NM)
    assert e_sio2 / e_hfo2 == pytest.approx(22 / 3.9, rel=0.01)
    assert e_sio2 > 0                                                       # points into the Si at V_G > 0


def test_snapshot_keeps_the_state(dev):
    s = fields.Snapshot(dev)
    for nm in fields.FIELDS:
        assert np.array_equal(np.nan_to_num(fields.quantity(s, nm)), np.nan_to_num(fields.quantity(dev, nm)))


def test_bad_field_name(dev):
    with pytest.raises(ValueError, match="unknown field"):
        fields.quantity(dev, "temperature")


# ------------------------------------------------------------------ band diagrams
def test_vertical_bands(dev):
    v = fields.bands_vertical(dev, names=["SiO2", "HfO2"])
    si = v["si"]
    assert np.allclose((v["Ec"] - v["Ev"])[si], dev.eg)
    assert v["EFgate"] == pytest.approx(-1.0) and np.nanmax(np.abs(v["EFp"])) == 0
    assert len(v["ox_segments"]) == 2
    j0 = int(np.argmin(np.abs(dev.y)))
    ys, ecs, evs = v["ox_segments"][0]                                      # SiO2, on the silicon
    assert ecs[-1] == pytest.approx(v["Ec"][j0] + fields.BANDS["SiO2"][1])
    assert np.allclose(ecs - evs, fields.BANDS["SiO2"][0])
    ys, ecs, evs = v["ox_segments"][1]                                      # HfO2 above it
    assert ys.min() == pytest.approx(-2.5 * NM) and ys.max() == pytest.approx(-0.5 * NM)


def test_unknown_dielectric_has_no_oxide_bands(dev):
    v = fields.bands_vertical(dev, names=["SiO2", "k22"])
    assert len(v["ox_segments"]) == 1


def test_lateral_bands_barrier(dev):
    lat = fields.bands_lateral(dev, 0.0)
    ch = (dev.x >= dev.xs) & (dev.x <= dev.xd)
    assert np.allclose(lat["Ec"] - lat["Ev"], dev.eg)
    assert lat["EFn"][-1] == pytest.approx(-0.5, abs=1e-6)                 # drain quasi-Fermi level = -q V_DS
    assert np.max(lat["Ec"][ch]) < 0.1                                      # on state: low barrier


def test_bands_command(tmp_path, capsys):
    rc = cli.main(["bands", "--L", "100nm", "--gate-stack", "SiO2:0.5nm,HfO2:2nm", "--gate", "TiN",
                   "--vgs", "0,1", "--vds", "0.05", "--out", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0
    for f in ("bands.png", "bands_vertical.csv", "bands_lateral.csv"):
        assert (tmp_path / f).exists()
    hdr = _rows(tmp_path / "bands_vertical.csv")[0]
    assert hdr[0] == "y_nm" and "Ec_ox_eV_VGS_1_VDS_0.05" in hdr and len(hdr) == 1 + 2 * 5
    assert "E_ox per layer" in out and "displacement continuity" in out


def test_bands_needs_animate_for_many_points(tmp_path, capsys):
    rc = cli.main(["bands", "--vgs", "0:1:0.1", "--out", str(tmp_path)])
    assert rc == 2 and "--animate" in capsys.readouterr().err


def test_bands_cut_outside(tmp_path, capsys):
    rc = cli.main(["bands", "--L", "100nm", "--x", "500nm", "--vgs", "0", "--out", str(tmp_path)])
    assert rc == 2 and "outside the device" in capsys.readouterr().err


def test_bands_animation(tmp_path):
    from PIL import Image
    rc = cli.main(["bands", "--L", "100nm", "--vgs", "0:0.6:0.2", "--animate", "--fps", "5", "--out", str(tmp_path)])
    assert rc == 0
    with Image.open(tmp_path / "bands.gif") as im:
        assert im.n_frames == 4


# ------------------------------------------------------------------ maps and cutlines
def test_parse_cut():
    assert cli.parse_cut("x=20nm") == ("x", pytest.approx(20 * NM))
    assert cli.parse_cut("Y=-1nm") == ("y", pytest.approx(-1 * NM))
    for bad in ("z=1nm", "20nm"):
        with pytest.raises(Exception, match="cutline"):
            cli.parse_cut(bad)


def test_maps_fields_and_cuts(tmp_path, capsys):
    rc = cli.main(["maps", "--L", "100nm", "--vgs", "1", "--vds", "0.3", "--fields", "psi,n,p,E,J,phin,Ec,doping",
                   "--cut", "x=50nm", "--cut", "y=1nm", "--format", "svg", "--out", str(tmp_path)])
    assert rc == 0, capsys.readouterr().err
    for f in ("maps.png", "maps.svg", "cuts.png", "cuts.svg", "cut_x_50nm.csv", "cut_y_1nm.csv", "fields.npz"):
        assert (tmp_path / f).exists(), f
    rows = _rows(tmp_path / "cut_x_50nm.csv")
    assert rows[0][0] == "y_nm" and "J_A_cm^2".replace("/", "_per_") in rows[0][5] or "J_" in rows[0][5]
    z = np.load(tmp_path / "fields.npz")
    for k in ("p_cm3", "Ex_V_cm", "Ey_V_cm", "Jx_A_cm2", "Jy_A_cm2", "net_doping_cm3"):
        assert k in z


def test_maps_default_is_unchanged(tmp_path):
    assert cli.main(["maps", "--L", "100nm", "--vgs", "0.5", "--vds", "0", "--out", str(tmp_path)]) == 0
    assert {"maps.png", "surface_potential.csv", "fields.npz"} <= {p.name for p in tmp_path.iterdir()}
    assert not (tmp_path / "cuts.png").exists()


@pytest.mark.parametrize("argv,msg", [(["--fields", "psi,temperature"], "unknown field"),
                                      (["--vgs", "0,1"], "--animate"),
                                      (["--cut", "x=900nm"], "outside the device")])
def test_maps_errors(tmp_path, capsys, argv, msg):
    assert cli.main(["maps", "--L", "100nm", *argv, "--out", str(tmp_path)]) == 2
    assert msg in capsys.readouterr().err


def test_maps_animation(tmp_path):
    from PIL import Image
    rc = cli.main(["maps", "--L", "100nm", "--vgs", "0,0.5,1", "--vds", "0.2", "--fields", "n,J", "--animate",
                   "--out", str(tmp_path)])
    assert rc == 0
    with Image.open(tmp_path / "maps.gif") as im:
        assert im.n_frames == 3


# ------------------------------------------------------------------ replot
@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    base = tmp_path_factory.mktemp("runs")
    os.environ["PMMD_SHOW"] = "0"
    for name, extra in (("a", []), ("b", ["--tox", "3nm"])):
        assert cli.main(["idvg", "--L", "1um", "--vgs", "0:1:0.25", "--vds", "0.05,1", *extra,
                         "--out", str(base / name)]) == 0
    return base / "a", base / "b"


def test_replot_split_and_read(runs):
    assert replot._split("ID_uA_per_um_VDS_0.05V") == ("ID_uA_per_um", "VDS_0.05V")
    assert replot._split("Ec_eV_VGS_0_VDS_0.05") == ("Ec_eV", "VGS_0_VDS_0.05")
    assert replot._split("gm_uS_per_um") == ("gm_uS_per_um", "")
    hdr, cols = replot.read(runs[0] / "idvg.csv")
    assert hdr[0] == "VGS_V" and len(cols) == 3 and np.allclose(cols[0], [0, 0.25, 0.5, 0.75, 1.0])
    assert {"idvg", "design"} <= set(replot.available(list(runs)))


def test_plot_list(runs, capsys):
    assert cli.main(["plot", str(runs[0]), str(runs[1]), "--list"]) == 0
    out = capsys.readouterr().out
    assert "* idvg" in out and "* design" in out


def test_plot_overlay(runs, tmp_path, capsys):
    rc = cli.main(["plot", str(runs[0]), str(runs[1]), "--what", "idvg,design", "--labels", "2nm,3nm",
                   "--format", "pdf", "--out", str(tmp_path)])
    assert rc == 0, capsys.readouterr().err
    for f in ("plot_idvg.png", "plot_idvg.pdf", "plot_design.png", "plot_design.pdf"):
        assert (tmp_path / f).exists()


@pytest.mark.parametrize("extra,msg", [(["--labels", "one"], "--labels has 1"),
                                       (["--what", "bands_vertical"], "no bands_vertical.csv")])
def test_plot_errors(runs, tmp_path, capsys, extra, msg):
    assert cli.main(["plot", str(runs[0]), str(runs[1]), *extra, "--out", str(tmp_path)]) == 2
    assert msg in capsys.readouterr().err


def test_plot_missing_run(tmp_path, capsys):
    assert cli.main(["plot", str(tmp_path / "nope")]) == 2
    assert "run folder not found" in capsys.readouterr().err
