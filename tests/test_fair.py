"""compare --fair: I_on at equal V_t,lin, equal V_t,sat and equal I_off, from trade-off curves."""
import csv
import math

import numpy as np
import pytest

from pmmd import batch, cli


def _device(folder, shift, vt_lin, vt_sat, von=1.0, step=0.05, vmin=-0.3, span=0.4):
    """A variant folder: an exponential-then-linear transfer curve shifted by ``shift`` V."""
    folder.mkdir(parents=True)
    v = np.round(np.arange(vmin, von + span + 1e-9, step), 6)

    def cur(x):
        x = np.asarray(x) - shift
        return np.where(x < 0.3, 0.1 * 10 ** ((x - 0.3) / 0.08), 0.1 + 900 * (x - 0.3))
    dv = np.round(np.arange(v[0], v[-1] - von + 1e-9, step), 6)
    with open(folder / "ion_ioff.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["dV_V", "I_off_uA_per_um", "I_on_uA_per_um"])
        w.writerows(zip(dv, cur(dv), cur(dv + von), strict=True))
    with open(folder / "figures_of_merit.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "value", "unit"])
        w.writerows([["vt_lin", vt_lin, "V"], ["vt_sat", vt_sat, "V"], ["i_on", float(cur(von)), "uA/um"],
                     ["i_off", float(cur(0.0)), "uA/um"]])


def test_a_pure_vt_shift_is_equal_in_every_fair_comparison(tmp_path):
    _device(tmp_path / "ref", 0.0, 0.30, 0.25)
    _device(tmp_path / "shifted", 0.10, 0.40, 0.35)          # same device, V_t 0.1 V higher
    res = [{"variant": "ref", "rc": 0}, {"variant": "shifted", "rc": 0}]
    h, rows, _ = batch.fair_table(res, tmp_path, "ref")
    r = dict(zip(h, rows[1], strict=True))
    assert r["I_on raw (%)"] < -5                            # raw I_on punishes the higher V_t
    for k in ("equal V_t,lin (%)", "equal V_t,sat (%)", "equal I_off (%)"):
        assert r[k] == pytest.approx(0.0, abs=0.5), k


def test_equal_vt_sat_slides_the_curve_by_the_vt_sat_difference(tmp_path):
    """Same curves, but the variant reports a 60 mV higher V_t,sat (less DIBL): matching V_t,sat
    slides it 60 mV down, so it gains current at the reference's V_t,sat."""
    _device(tmp_path / "ref", 0.0, 0.30, 0.22)
    _device(tmp_path / "steep", 0.0, 0.30, 0.28)
    res = [{"variant": "ref", "rc": 0}, {"variant": "steep", "rc": 0}]
    h, rows, _ = batch.fair_table(res, tmp_path, "ref")
    r = dict(zip(h, rows[1], strict=True))
    assert r["equal V_t,lin (%)"] == pytest.approx(0.0, abs=0.5)
    assert r["equal V_t,sat (%)"] > 5


def test_missing_reference_is_an_error(tmp_path):
    _device(tmp_path / "a", 0.0, 0.3, 0.25)
    with pytest.raises(ValueError, match="reference"):
        batch.fair_table([{"variant": "a", "rc": 0}], tmp_path, "zz")


def test_out_of_range_is_nan(tmp_path):
    _device(tmp_path / "ref", 0.0, 0.30, 0.25)
    _device(tmp_path / "far", 0.9, 1.2, 1.15)                # would need V_GS far above the sweep
    res = [{"variant": "ref", "rc": 0}, {"variant": "far", "rc": 0}]
    h, rows, _ = batch.fair_table(res, tmp_path, "ref")
    assert math.isnan(dict(zip(h, rows[1], strict=True))["equal V_t,lin (%)"])


def test_fair_needs_extract(tmp_path, capsys):
    assert cli.main(["compare", "--types", "baseline", "--command", "doping", "--set", "iso_ioff=auto",
                     "--out", str(tmp_path / "c")]) == 2
    assert "--fair" in capsys.readouterr().err


def test_snap_gate_and_vt_at_options_parse():
    p = cli.build_parser()
    a = p.parse_args(["extract", "--vt-target", "0.3", "--vt-at", "sat", "--snap-gate", "--span-up", "0.4"])
    assert a.vt_at == "sat" and a.snap_gate and a.span_up == 0.4
