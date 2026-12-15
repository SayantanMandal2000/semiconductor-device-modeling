"""Stage 5 (delta layers), stage 6 (profiles from a file) and the no-off-state extraction."""
import math

import numpy as np
import pytest

from pmmd import doping as d, doping_lib
from pmmd.extract import figures_of_merit
from pmmd.solvers.poisson2d_bulk import MOS2D

NM = 1e-7


def _write(tmp_path, text, name="p.csv"):
    f = tmp_path / name
    f.write_text(text, encoding="utf-8")
    return f


# ------------------------------------------------------------------ delta
def test_delta_dose_peak_and_round_trip():
    p = d.parse("delta:p:5e12:25nm")
    assert isinstance(p, d.Delta)
    assert p.dose_in_silicon() == pytest.approx(5e12)
    assert p.peak == pytest.approx(5e12 / (math.sqrt(2 * math.pi) * 1 * NM))
    assert d.parse(p.describe()).describe() == p.describe() == "delta:p:5e+12:25nm:width=1nm"


def test_delta_options():
    p = d.parse("delta:n:1e13:10nm:width=2nm:window=xs-10nm,xs")
    assert p.drp == pytest.approx(2 * NM) and p.x1_ref == "xs"
    b = p.bind(40 * NM, 140 * NM)
    assert isinstance(b, d.Delta) and b.x1 == pytest.approx(30 * NM)
    a = d.parse("delta:p:5e12:25nm:anneal=4nm")
    assert a.drp == pytest.approx(math.sqrt(1 + 2 * 16) * NM) and a.dose == 5e12


def test_delta_dose_on_the_device_grid():
    m = MOS2D(L=100 * NM, doping=[d.parse("delta:p:5e12:25nm")])
    i = int(np.argmin(np.abs(m.x - 0.5 * (m.xs + m.xd))))
    ys = m.y[m.j0:] - m.y[m.j0]
    assert np.trapezoid(m.na[i, m.j0:] - 1e18, ys) == pytest.approx(5e12, rel=0.01)
    assert m.grid_added > 0


@pytest.mark.parametrize("spec", ["delta:p:5e12", "delta:p:5e12:-3nm", "delta:p:0:5nm", "delta:p:5e12:5nm:bogus=1"])
def test_delta_errors(spec):
    with pytest.raises(ValueError):
        d.parse(spec)


# ------------------------------------------------------------------ file
def test_file_profile_reads_header_comments_and_interpolates_log_linear(tmp_path):
    f = _write(tmp_path, "# SIMS\ndepth_nm,boron\n0,1e18\n10,1e16\n20,1e14\n")
    p = d.parse(f"file:p:{f}")
    assert p.depth_profile(np.array([5 * NM]))[0] == pytest.approx(1e17)       # log-linear
    assert p.depth_profile(np.array([30 * NM]))[0] == 0.0                         # below the last point
    assert p.peak == 1e18


def test_file_profile_options(tmp_path):
    f = _write(tmp_path, "0 1 2e18\n50 1 2e18\n100 1 2e18\n", "w.txt")       # whitespace, 3 columns
    p = d.parse(f"file:p:{f}:col=3:depth=nm:scale=0.5:background=2e17")
    assert p.depth_profile(np.array([20 * NM]))[0] == pytest.approx(8e17)
    s = d.parse(f"file:p:{f}:col=3:shift=-20nm")
    assert s.y[0] == 0 and s.y[-1] == pytest.approx(80 * NM)
    u = d.parse(f"file:p:{f}:col=3:depth=um")
    assert u.y[-1] == pytest.approx(100e-4)


def test_file_anneal_matches_analytic_gaussian(tmp_path):
    g = d.parse("gauss:p:1e13:60nm:10nm")
    y = np.arange(0, 200.5, 0.5)
    f = _write(tmp_path, "\n".join(f"{a:g},{c:.8g}" for a, c in zip(y, g.depth_profile(y * NM), strict=True)))
    p = d.parse(f"file:p:{f}:anneal=8nm")
    ref = d.anneal(g, 8 * NM)
    assert p.peak == pytest.approx(ref.peak, rel=1e-3)
    assert p.dose_in_silicon() == pytest.approx(1e13, rel=1e-3)


def test_file_window_is_a_sharp_edge_on_the_grid(tmp_path):
    f = _write(tmp_path, "0,1e18\n30,1e18\n")
    m = MOS2D(L=100 * NM, doping=[d.parse(f"file:p:{f}:window=xs+10nm,xd-10nm")])
    assert any(abs(v - (m.xs + 10 * NM)) < 0.3 * NM for v in m.x)


@pytest.mark.parametrize("text", ["0,1e18\n", "0,1e18\n0,1e17\n", "0,-1e18\n10,1e18\n", "0,1e18\nx,y\n"])
def test_file_errors(tmp_path, text):
    f = _write(tmp_path, text)
    with pytest.raises(ValueError):
        d.parse(f"file:p:{f}")


def test_file_missing():
    with pytest.raises(ValueError, match="cannot read profile file"):
        d.parse("file:p:/no/such/profile.csv")


def test_library_file_paths_are_relative_to_the_library(tmp_path):
    (tmp_path / "prof").mkdir()
    _write(tmp_path / "prof", "0,1e18\n20,1e16\n", "a.csv")
    lib = _write(tmp_path, "doping_types:\n  t:\n    dope: file:p:prof/a.csv:scale=2\n", "lib.yaml")
    spec = doping_lib.load(lib)["t"]["dope"][0]
    assert spec == f"file:p:{(tmp_path / 'prof' / 'a.csv').resolve()}:scale=2"
    assert d.parse(spec).peak == 2e18


def test_every_new_library_type_parses():
    lib = doping_lib.load()
    for name in ("delta_ground_plane", "delta_vt_adjust", "sims_punch_stop", "combo_short_channel",
                 "combo_process", "combo_rf"):
        for s in lib[name]["dope"]:
            d.parse(s)


# ------------------------------------------------------------------ no off-state
def test_extraction_without_off_state_gives_nan_not_an_error():
    v = np.linspace(-0.3, 1.0, 27)
    lin = 10 ** (0.5 + v)                 # always above I_crit = 0.1
    sat = 10 ** (1.0 + v)
    r = figures_of_merit(v, lin, sat, 0.05, 1.0, 0.1, 1.0)
    assert math.isnan(r["vt_lin"]) and math.isnan(r["dibl"]) and math.isnan(r["ss_lin"])
    assert r["i_on"] == pytest.approx(10 ** 2.0) and r["gm_max"] > 0


def test_log_pruning_survives_a_file_removed_by_another_run(tmp_path, monkeypatch):
    import pathlib

    from pmmd import logs
    for k in range(5):
        (tmp_path / f"run_{k}.log").write_text("x", encoding="utf-8")
    real = pathlib.Path.stat

    def flaky(self, *a, **kw):
        if self.name == "run_2.log":
            raise FileNotFoundError(2, "gone", str(self))
        return real(self, *a, **kw)
    monkeypatch.setattr(pathlib.Path, "stat", flaky)
    logs._prune(tmp_path, keep=2)
    assert len(list(tmp_path.glob("*.log"))) <= 3
