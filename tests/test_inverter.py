"""CMOS inverter (pmmd inverter, pmmd.inverter): VTC from two I-V tables, V_M, gain, noise margins."""
import csv

import numpy as np
import pytest

from pmmd import cli
from pmmd import inverter as inv


def square_law(k, vt=0.3, lam=0.05, vdd=1.0, gstep=0.1, dstep=0.05):
    """A long-channel square-law table with a smooth subthreshold tail."""
    vg, vd = np.arange(0, vdd + 1e-9, gstep), np.arange(0, vdd + 1e-9, dstep)
    i = np.zeros((len(vg), len(vd)))
    for a, g in enumerate(vg):
        vov = 0.08 * np.log1p(np.exp((g - vt) / 0.08))
        for b, d in enumerate(vd):
            x = min(d, vov)
            i[a, b] = k * (vov * x - x * x / 2) * (1 + lam * d)
    return inv.Table(vg, vd, i)


def test_symmetric_devices(check):
    """Equal n and p: V_M = V_DD/2, NM_L = NM_H, W_p/W_n = 1, peak gain and current at V_M."""
    t = square_law(1000)
    vin, vout, isc = inv.vtc(t, t, 1.0)
    m = inv.metrics(vin, vout, isc, 1.0)
    check("V_M", m["vm"], 0.5, abs=1e-6)
    check("NM_L = NM_H", m["nml"], m["nmh"], abs=1e-6)
    check("W_p/W_n for V_M = V_DD/2", inv.symmetric_ratio(t, t, 1.0), 1.0, rel=1e-9)
    check("peak gain at V_M", m["vin_gain_max"], 0.5, abs=0.006)
    assert vout[0] > 0.999 and vout[-1] < 0.001 and np.all(np.diff(vout) <= 1e-12)
    assert m["vol"] < m["vil"] < m["vm"] < m["vih"] < m["voh"] and m["gain_max"] > 10


def test_weak_pmos_and_sizing(check):
    """A p-MOSFET 2.5 times weaker: V_M below V_DD/2 at W_p = W_n, and W_p/W_n = 2.5 restores it;
    V_M rises with W_p/W_n and the short-circuit current with the stronger pull-up."""
    tn, tp = square_law(1000), square_law(400)
    r = inv.symmetric_ratio(tn, tp, 1.0)
    check("W_p/W_n", r, 2.5, rel=1e-6)
    vm = [inv.switching_point(tn, tp, 1.0, x) for x in (1.0, r, 5.0)]
    assert vm[0] < 0.5 < vm[2]
    check("V_M at the symmetric ratio", vm[1], 0.5, abs=1e-6)
    isc = [inv.vtc(tn, tp, 1.0, x)[2].max() for x in (1.0, 5.0)]
    assert isc[1] > isc[0]


def test_metrics_vm_from_the_curve_matches_the_direct_solve(check):
    tn, tp = square_law(1000), square_law(600)
    vin, vout, isc = inv.vtc(tn, tp, 1.0, 1.3, step=0.002)
    check("V_M", inv.metrics(vin, vout, isc, 1.0)["vm"], inv.switching_point(tn, tp, 1.0, 1.3), abs=2e-4)


def test_table_and_options_errors(tmp_path):
    with pytest.raises(ValueError, match="at least 3"):
        inv.Table([0, 1], [0, 1], np.zeros((2, 2)))
    with pytest.raises(ValueError, match="start at 0"):
        inv.Table([0, 0.5, 1], [0.1, 0.5, 1], np.ones((3, 3)))
    t = square_law(1000, vdd=0.8)
    with pytest.raises(ValueError, match="needs 0..V_DD"):
        inv.vtc(t, t, 1.0)
    assert inv.parse_ratios("auto, 1,2.5") == ["auto", 1.0, 2.5]
    for bad in ("x", "-1", "0"):
        with pytest.raises(ValueError, match="--wp-wn"):
            inv.parse_ratios(bad)
    inv.write_table(tmp_path / "p.csv", t, p_type=True)
    back = inv.read_table(tmp_path / "p.csv")
    assert np.allclose(back.i, t.i, rtol=1e-5) and np.allclose(back.vd, t.vd)
    assert (tmp_path / "p.csv").read_text().startswith("VSG_V,ISD_uA_per_um_VSD_0V")


def test_cli_with_tables(tmp_path, capsys):
    """pmmd inverter --tables: VTC, summary and plot from saved tables, without simulation."""
    src = tmp_path / "tables"
    src.mkdir()
    inv.write_table(src / "nmos_table.csv", square_law(1000), p_type=False)
    inv.write_table(src / "pmos_table.csv", square_law(400), p_type=True)
    out = tmp_path / "inv"
    assert cli.main(["inverter", "--tables", str(src), "--wp-wn", "auto,1", "--vin-step", "0.01",
                     "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "W_p/W_n for V_M = V_DD/2: 2.500" in text and "NM_L" in text
    with open(out / "inverter_summary.csv", encoding="utf-8") as f:
        rows = {r[0]: r for r in csv.reader(f)}
    assert rows["quantity"] == ["quantity", "unit", "wpwn_auto", "wpwn_1"]
    assert float(rows["wp_wn"][2]) == pytest.approx(2.5, rel=1e-6)
    assert float(rows["vm"][2]) == pytest.approx(0.5, abs=1e-4) and float(rows["vm"][3]) < 0.5
    with open(out / "inverter.csv", encoding="utf-8") as f:
        hdr = next(csv.reader(f))
    assert hdr == ["VIN_V", "VOUT_V_wpwn_auto", "gain_wpwn_auto", "ISC_uA_wpwn_auto",
                   "VOUT_V_wpwn_1", "gain_wpwn_1", "ISC_uA_wpwn_1"]
    assert (out / "inverter.png").exists()


def test_cli_rejects_single_device_options(tmp_path, capsys):
    for opt in (["--type", "p"], ["--gate", "TiN"], ["--mu0", "200"]):
        assert cli.main(["inverter", *opt, "--out", str(tmp_path / "x"), "--no-plot"]) == 2
        assert "cannot be used" in capsys.readouterr().err
    assert cli.main(["inverter", "--wp-wn", "abc", "--out", str(tmp_path / "y")]) == 2


@pytest.mark.slow
def test_inverter_end_to_end(tmp_path, check_range):
    """A real (coarse) run: V_t matched to 0.3 V, auto sizing puts V_M at V_DD/2, the p-MOSFET
    needs to be wider, noise margins and gain are sensible."""
    out = tmp_path / "inv"
    assert cli.main(["inverter", "--L", "100nm", "--table-vg-step", "0.125", "--table-vd-step", "0.25",
                     "--vin-step", "0.01", "--wp-wn", "auto", "--out", str(out), "--no-plot"]) == 0
    with open(out / "inverter_summary.csv", encoding="utf-8") as f:
        rows = {r[0]: r for r in csv.reader(f)}
    v = {k: float(rows[k][2]) for k in ("wp_wn", "vm", "nml", "nmh", "gain_max", "isc_max")}
    check_range("W_p/W_n", v["wp_wn"], 1.2, 2.5)
    check_range("V_M", v["vm"], 0.49, 0.51)
    check_range("NM_L", v["nml"], 0.3, 0.48)
    check_range("NM_H", v["nmh"], 0.3, 0.48)
    check_range("peak gain", v["gain_max"], 10, 100)
    assert (out / "nmos_table.csv").exists() and (out / "pmos" / "doping.csv").exists()


def test_doping_plots_are_not_opened_by_show(tmp_path, monkeypatch):
    """With --show the inverter opens only inverter.png: write_doping(show=False) saves the doping
    plot and closes it, so it gets no window."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.close("all")
    monkeypatch.setitem(cli.SHOW, "backend", "Agg")                 # as if --show were active
    a = cli.resolve_type(cli.build_parser().parse_args(["inverter", "--L", "100nm"]))
    cli.write_doping(tmp_path, a, show=False)
    assert (tmp_path / "doping.png").exists() and plt.get_fignums() == []
    cli.write_doping(tmp_path, a)                                    # other commands: stays open for --show
    assert len(plt.get_fignums()) == 1
    plt.close("all")
