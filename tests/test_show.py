"""--show: plots in matplotlib windows after a run, with fallbacks to the system image viewer.

No test opens a real window: the display, the GUI backend and plt.show are replaced."""
import matplotlib
import matplotlib.pyplot as plt
import pytest

from pmmd import cli
from pmmd.plotting import show as display


@pytest.fixture(autouse=True)
def _agg_afterwards():
    yield
    plt.close("all")
    matplotlib.use("Agg", force=True)


def test_flag_and_environment(monkeypatch):
    monkeypatch.delenv("PMMD_SHOW", raising=False)
    assert display.wanted(None) is False and display.wanted(True) is True
    monkeypatch.setenv("PMMD_SHOW", "1")
    assert display.wanted(None) is True and display.wanted(False) is False   # --no-show wins


def test_no_display_keeps_agg(monkeypatch):
    monkeypatch.setattr(display.sys, "platform", "linux")
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
    backend, reason = display.pick_backend()
    assert backend is None and "no display" in reason
    assert matplotlib.get_backend().lower() == "agg"


def test_window_then_fallback_to_viewer(tmp_path, monkeypatch):
    png = tmp_path / "a.png"
    png.write_bytes(b"")
    shown, opened = [], []
    monkeypatch.setattr(plt, "show", lambda: shown.append(len(plt.get_fignums())))
    monkeypatch.setattr(display, "open_file", lambda p: opened.append(p) or True)
    plt.figure()
    assert display.show([png], "QtAgg", say=lambda *_: None) == "window" and shown == [1] and not opened

    def broken():
        raise RuntimeError("cannot connect to display")
    monkeypatch.setattr(plt, "show", broken)
    assert display.show([png], "QtAgg", say=lambda *_: None) == "viewer" and opened == [png]
    assert display.show([png], None, say=lambda *_: None) == "viewer"            # no backend: viewer directly


def test_cli_show_opens_the_run_figures(tmp_path, monkeypatch, capsys):
    shown = []
    monkeypatch.setattr(display, "pick_backend", lambda: ("Agg", ""))          # stands in for TkAgg/QtAgg
    monkeypatch.setattr(plt, "show", lambda: shown.append(len(plt.get_fignums())))
    rc = cli.main(["idvd", "--L", "100nm", "--vgs", "1.0", "--vds", "0.05,0.2", "--show",
                   "--out", str(tmp_path / "r"), "--log-dir", str(tmp_path / "logs")])
    assert rc == 0 and shown == [2]                                            # idvd.png + doping.png
    assert "close the windows to finish" in capsys.readouterr().out
    log = next((tmp_path / "logs" / "pmmd-sim").glob("idvd_*.log")).read_text(encoding="utf-8")
    assert "display  backend=Agg" in log


def test_cli_show_without_display_falls_back(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(display, "pick_backend", lambda: (None, "no display (test)"))
    monkeypatch.setattr(display, "open_file", lambda p: False)
    rc = cli.main(["idvd", "--L", "100nm", "--vgs", "1.0", "--vds", "0.05", "--show",
                   "--out", str(tmp_path / "r"), "--log-dir", str(tmp_path / "logs")])
    out = capsys.readouterr().out
    assert rc == 0 and "no display (test)" in out and "idvd.png" in out


def test_cli_show_rejects_no_plot(tmp_path):
    with pytest.raises(SystemExit) as e:
        cli.main(["idvd", "--vgs", "1.0", "--vds", "0.05", "--show", "--no-plot", "--out", str(tmp_path)])
    assert e.value.code == 2


def test_cli_doping_command_shows_the_profile(tmp_path, monkeypatch, capsys):
    shown = []
    monkeypatch.setattr(display, "pick_backend", lambda: ("Agg", ""))
    monkeypatch.setattr(plt, "show", lambda: shown.append(len(plt.get_fignums())))
    rc = cli.main(["doping", "--dope", "uniform:p:5e17:surface:15nm", "--show",
                   "--out", str(tmp_path / "r"), "--log-dir", str(tmp_path / "logs")])
    out = capsys.readouterr().out
    assert rc == 0 and shown == [1] and "close the window to finish" in out
    assert "vertical cut: N_A 1e+18 .. 1.5e+18" in out
    assert {"doping.csv", "doping.png"} <= {f.name for f in (tmp_path / "r").iterdir()}
