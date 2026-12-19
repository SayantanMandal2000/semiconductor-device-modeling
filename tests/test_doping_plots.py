"""Doping comparison figures (pmmd.doping_plots) and their compare / batch options."""
from __future__ import annotations

import csv
import pathlib

import numpy as np
import pytest

from pmmd import cli, doping_lib, doping_plots as dp

ROOT = pathlib.Path(__file__).resolve().parents[1]
LIB = ROOT / "src" / "pmmd" / "decks" / "doping_types.yaml"


def _variant(name, na=1e18, lmet=80.0, extra=0.0):
    x = np.linspace(0, 180, 91)
    y = np.linspace(0, 120, 61)
    X, Y = np.meshgrid(x, y, indexing="ij")
    sd = ((X < 40) | (X > 140)) & (Y < 20)
    net = np.where(sd, 1e20, -na) - extra * np.exp(-((Y - 45) / 10) ** 2)
    return dp.Variant(name, x, y, net, 20.0, lmet)


def test_signed_log():
    s = dp.signed_log([1e20, -1e18, 1e10, 0.0], floor=14)
    assert np.allclose(s, [6, -4, 0, 0])


def test_junctions_interpolated():
    x = np.array([0.0, 1.0, 2.0, 3.0])
    net = np.array([1.0, 1.0, -1.0, -1.0])
    assert np.allclose(dp.junctions(x, net), [1.5])


def test_floor_follows_the_lightest_channel():
    assert dp.floor_for([_variant("a", na=1e18)]) == 17
    assert dp.floor_for([_variant("a", na=1e18), _variant("b", na=1e17)]) == 16
    assert dp.floor_for([_variant("c", na=1e14)]) == dp.FLOOR


@pytest.mark.parametrize("view", [dp.View(), dp.View(absolute=True), dp.View(relative_to="base", cut_depth_nm=45),
                                  dp.View(highlight="stop", ymax_nm=80)])
def test_figures_in_every_mode(tmp_path, view):
    vs = [_variant("base"), _variant("stop", extra=3e18), _variant("light", na=1e17)]
    files = dp.draw(vs, tmp_path, view, keep_open=False)
    assert {f.name for f in files} == {"doping_compare.png", "doping_maps.png"}


def test_forty_styles_are_distinct():
    seen = {(s["color"], s["ls"]) for s in (dp._style(k, 40, f"v{k}", dp.View(), None) for k in range(40))}
    assert len(seen) == 40


def test_group_figures(tmp_path):
    vs = [_variant("baseline"), _variant("p1", extra=3e18), _variant("h1")]
    view = dp.View(groups={"baseline": "reference", "p1": "punch", "h1": "halo"})
    names = {f.name for f in dp.draw(vs, tmp_path, view, keep_open=False)}
    assert {"doping_compare_punch.png", "doping_compare_halo.png", "doping_maps_punch.png"} <= names


def test_every_library_type_has_a_group():
    groups = {t["group"] for t in doping_lib.load(LIB).values()}
    assert groups <= {"reference", "body", "vt", "punch", "sd", "halo", "combo"} and "reference" in groups


def test_compare_options_and_doses(tmp_path, capsys):
    out = tmp_path / "c"
    rc = cli.main(["compare", "--doping-lib", str(LIB), "--types", "punch_stop,implant_counter_doping",
                   "--command", "doping", "--relative-to", "baseline", "--group", "--cut-depth", "45nm",
                   "--out", str(out)])
    assert rc == 0
    with open(out / "summary.csv", encoding="utf-8") as f:
        s = {r["variant"]: r for r in csv.DictReader(f)}
    assert set(s) == {"baseline", "punch_stop", "implant_counter_doping"}       # the reference is added
    assert float(s["punch_stop"]["extra p dose (cm^-2)"]) == pytest.approx(9e12, rel=0.02)   # 3e18 x 30 nm
    assert float(s["baseline"]["extra p dose (cm^-2)"]) == 0
    assert float(s["implant_counter_doping"]["n dose (cm^-2)"]) > 1e11
    for f in ("doping_compare.png", "doping_maps.png", "doping_compare_punch.png", "baseline/doping_map.npz"):
        assert (out / f).exists(), f


def test_batch_rejects_an_unknown_highlight(tmp_path, capsys):
    deck = tmp_path / "d.yaml"
    deck.write_text("command: doping\nvariants:\n  a: {}\n  b: {L: 80nm}\n", encoding="utf-8")
    assert cli.main(["batch", str(deck), "--highlight", "zz", "--out", str(tmp_path / "o")]) == 2
    assert "not a variant" in capsys.readouterr().err
