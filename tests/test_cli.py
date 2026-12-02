"""Command-line tool pmmd-sim: argument parsing and end-to-end runs (small, fast grids)."""
import csv

import numpy as np
import pytest

from pmmd import cli


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def test_length_and_voltage_parsing(check):
    check("100nm in cm", cli.length("100nm"), 1e-5, rel=1e-12)
    check("0.1um in cm", cli.length("0.1um"), 1e-5, rel=1e-12)
    assert np.allclose(cli.voltages("0:1:0.25"), [0, 0.25, 0.5, 0.75, 1.0])
    assert np.allclose(cli.voltages("0.05,1.0"), [0.05, 1.0])
    assert cli.vsat_arg("none") is None
    import argparse
    with pytest.raises(argparse.ArgumentTypeError):
        cli.length("10furlong")


def test_negative_voltage_values_are_accepted():
    j = cli._join_negative_values
    assert j(["idvg", "--vgs", "-0.2:1.2:0.05"]) == ["idvg", "--vgs=-0.2:1.2:0.05"]
    assert j(["idvg", "--vgs", "-.5,0,0.5", "--vds", "0.05"]) == ["idvg", "--vgs=-.5,0,0.5", "--vds", "0.05"]
    assert j(["idvg", "--vgs", "0:1:0.1", "--no-plot"]) == ["idvg", "--vgs", "0:1:0.1", "--no-plot"]
    a = cli.build_parser().parse_args(j(["idvg", "--vgs", "-0.2:0.0:0.1"]))
    assert np.allclose(a.vgs, [-0.2, -0.1, 0.0])


def test_help_and_version(capsys):
    with pytest.raises(SystemExit) as e:
        cli.main(["--version"])
    assert e.value.code == 0
    assert "pmmd-sim" in capsys.readouterr().out


def test_idvg_end_to_end(tmp_path, check, plot):
    out = tmp_path / "idvg"
    assert cli.main(["idvg", "--L", "100nm", "--vgs", "0:1.0:0.25", "--vds", "0.05", "--out", str(out)]) == 0
    hdr, rows = read_csv(out / "idvg.csv")
    assert hdr == ["VGS_V", "ID_uA_per_um_VDS_0.05V"] and len(rows) == 5
    i = np.array([float(r[1]) for r in rows])
    assert np.all(np.diff(i) > 0), "I_D must increase with V_GS"
    assert (out / "idvg.png").is_file() and (out / "run.log").is_file()
    check("I_D(V_GS = 1 V, V_DS = 50 mV), L = 100 nm", i[-1], 181.4, rel=0.02, unit="uA/um")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 3)); ax.imshow(mpimg.imread(out / "idvg.png")); ax.axis("off")
    plot(fig, "cli_idvg_output")


@pytest.mark.slow
def test_extract_end_to_end(tmp_path, check):
    out = tmp_path / "extract"
    assert cli.main(["extract", "--L", "100nm", "--vg-step", "0.1", "--out", str(out)]) == 0
    _, rows = read_csv(out / "figures_of_merit.csv")
    res = {r[0]: float(r[1]) for r in rows}
    check("CLI extract: SS (linear)", res["ss_lin"], 72.2, rel=0.03, unit="mV/dec")
    check("CLI extract: DIBL", res["dibl"], 23.8, abs=5.0, unit="mV/V")
    assert (out / "extract.png").is_file()


def test_bad_icrit_returns_error_code(tmp_path, capsys):
    rc = cli.main(["extract", "--L", "100nm", "--vg-step", "0.5", "--icrit", "1e9", "--out", str(tmp_path / "x")])
    assert rc == 2
    assert "outside the simulated current range" in capsys.readouterr().err
