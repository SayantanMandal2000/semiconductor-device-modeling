"""The Origin look of the figures (pmmd.plotting.origin) and the switch to the IEEE style."""
import matplotlib
import numpy as np
import pytest

from pmmd import plotting
from pmmd.plotting import origin
from pmmd.plotting import save as figsave

matplotlib.use("Agg")


@pytest.fixture(autouse=True)
def _clean(monkeypatch):
    monkeypatch.delenv("PMMD_STYLE", raising=False)
    monkeypatch.delenv("PMMD_FORMAT", raising=False)
    yield
    matplotlib.pyplot.close("all")
    matplotlib.rcdefaults()


def test_default_look():
    import matplotlib.pyplot as plt
    plotting.use()
    assert plotting.style_name() == "origin"
    assert plt.rcParams["xtick.direction"] == "out" and not plt.rcParams["xtick.top"]
    assert plt.rcParams["axes.prop_cycle"].by_key()["color"][:2] == ["#000000", "#F14040"] or \
        plt.rcParams["axes.prop_cycle"].by_key()["color"][:2] == ["000000", "F14040"]


def test_finish_adds_symbols_and_minor_ticks():
    import matplotlib.pyplot as plt
    origin.use()
    fig, ax = plt.subplots()
    x = np.linspace(0, 1, 12)
    a, = ax.plot(x, x, label="first")
    b, = ax.plot(x, 2 * x, label="second")
    c, = ax.plot(x, 3 * x, "--", label="reference")
    d, = ax.plot(np.linspace(0, 1, 400), np.linspace(0, 1, 400), label="smooth")
    ax.legend()
    origin.finish(fig)
    assert (a.get_marker(), b.get_marker()) == ("s", "o")
    assert c.get_marker() in ("None", None) and d.get_marker() in ("None", None)
    assert [h.get_marker() for h in ax.get_legend().legend_handles][:2] == ["s", "o"]
    assert len(ax.xaxis.get_minorticklocs()) > 0


def test_legend_gets_room():
    import matplotlib.pyplot as plt
    origin.use()
    fig, ax = plt.subplots(figsize=(3, 2.4))
    x = np.linspace(0, 1, 13)
    for k in range(1, 6):
        ax.plot(x, k * np.tanh(8 * x), label=f"curve {k}")
    ax.legend(loc="upper left")
    top = ax.get_ylim()[1]
    origin.finish(fig)
    assert ax.get_ylim()[1] > top


def test_ieee_on_request(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    monkeypatch.setenv("PMMD_STYLE", "ieee")
    plotting.use()
    assert plt.rcParams["xtick.direction"] == "in"
    fig, ax = plt.subplots()
    ln, = ax.plot(range(10), range(10))
    figsave.save(fig, tmp_path / "a.png")
    assert ln.get_marker() in ("None", None)
    monkeypatch.setenv("PMMD_STYLE", "excel")
    with pytest.raises(ValueError, match="unknown plot style"):
        plotting.use()
