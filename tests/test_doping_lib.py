"""Doping-type library (decks/doping_types.yaml), --doping-type and pmmd compare."""
from __future__ import annotations

import csv
import pathlib

import numpy as np
import pytest

from pmmd import cli, doping, doping_lib
from pmmd.solvers.poisson2d_bulk import MOS2D

NM = 1e-7
ROOT = pathlib.Path(__file__).resolve().parents[1]
LIB = ROOT / "src" / "pmmd" / "decks" / "doping_types.yaml"


def _args(*argv):
    p = cli.build_parser()
    joined = cli._join_negative_values(list(argv))
    a = p.parse_args(joined)
    doping_lib.apply(a, joined, p)
    return a


def test_library_loads_and_every_type_builds_a_device():
    types = doping_lib.load(LIB)
    assert "baseline" in types and len(types) >= 10
    for name in types:
        kw = cli.device_kwargs(_args("doping", "--doping-lib", str(LIB), "--doping-type", name))
        m = MOS2D(hc=2 * NM, **kw)
        assert np.isfinite(m.metallurgical_length()), name


def test_type_options_and_profiles_are_applied():
    a = _args("idvg", "--doping-lib", str(LIB), "--doping-type", "light_body")
    assert a.Na == 1e17 and a.depth == pytest.approx(210 * NM)
    a = _args("idvg", "--doping-lib", str(LIB), "--doping-type", "sd_extensions")
    assert a.xj == pytest.approx(30 * NM) and [p.describe() for p in a.dope] == [
        "box:n:2e+19:-inf,xs+8nm,0nm,10nm:sigma=2nm", "box:n:2e+19:xd-8nm,inf,0nm,10nm:sigma=2nm"]


def test_command_line_wins_and_dope_adds():
    a = _args("idvg", "--doping-lib", str(LIB), "--doping-type", "light_body", "--Na", "2e17",
              "--dope", "uniform:p:5e17:surface:15nm")
    assert a.Na == 2e17 and a.depth == pytest.approx(210 * NM)           # Na from the command line
    a = _args("idvg", "--doping-lib", str(LIB), "--doping-type", "vt_implant",
              "--dope", "uniform:p:3e18:layer:30nm-60nm")
    assert [p.describe() for p in a.dope] == ["uniform:p:5e+17:surface:15nm", "uniform:p:3e+18:layer:30nm-60nm"]


def test_relative_box_follows_the_device():
    """xs/xd positions keep a type's meaning when L changes: extensions reach 8 nm under each edge."""
    for L in (60 * NM, 100 * NM, 200 * NM):
        kw = cli.device_kwargs(_args("idvg", "--doping-lib", str(LIB), "--doping-type", "sd_extensions",
                                     "--L", f"{L / NM:g}nm"))
        m = MOS2D(hc=1 * NM, **kw)
        assert m.metallurgical_length() == pytest.approx(L - 19.8 * NM, abs=1 * NM)


def test_relative_box_parse_and_bind():
    p = doping.parse("box:p:2e18:xs-5nm,xs+15nm,10nm,30nm:3nm")
    assert (p.x1_ref, p.x2_ref) == ("xs", "xs") and doping.parse(p.describe()).describe() == p.describe()
    b = p.bind(40 * NM, 140 * NM)
    assert (b.x1, b.x2) == pytest.approx((35 * NM, 55 * NM)) and b.x1_ref is None
    with pytest.raises(ValueError):
        p.concentration(np.zeros(2), np.zeros(2))                       # not bound yet
    with pytest.raises(ValueError):
        doping.parse("box:n:1e19:xd,xs,0,5nm").bind(40 * NM, 140 * NM)  # x2 < x1 once bound


@pytest.mark.parametrize("text, msg", [
    ("doping_types: {}\n", "at least one type"),
    ("doping_types:\n  a:\n    colour: red\n", "unknown key"),
])
def test_bad_library(tmp_path, text, msg):
    p = tmp_path / "lib.yaml"
    p.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match=msg):
        doping_lib.load(p)


@pytest.mark.parametrize("body, msg", [
    ("    options: {frobnicate: 3}\n", "not a device option"),
    ("    options: {mobility: magic}\n", "choose from"),
    ("    options: {xj: tall}\n", "xj"),
    ("    dope: uniform:q:1e18\n", "species"),
])
def test_bad_type_is_reported(tmp_path, body, msg):
    p = tmp_path / "lib.yaml"
    p.write_text("doping_types:\n  bad:\n" + body, encoding="utf-8")
    with pytest.raises(ValueError, match=msg):
        _args("idvg", "--doping-lib", str(p), "--doping-type", "bad")


def test_unknown_type_and_missing_library(tmp_path):
    with pytest.raises(ValueError, match="unknown doping type"):
        _args("idvg", "--doping-lib", str(LIB), "--doping-type", "nope")
    with pytest.raises(ValueError, match="not found"):
        _args("idvg", "--doping-lib", str(tmp_path / "none.yaml"), "--doping-type", "baseline")


def test_ade_doping_type():
    from pmmd.ade import namespace
    a = namespace({"L": "100nm", "doping_type": "halo_box", "doping_lib": None})
    assert len(a.dope) == 2 and a.dope[0].x1_ref == "xs"


def test_compare_doping_types_run(tmp_path, capsys, check):
    out = tmp_path / "c"
    rc = cli.main(["compare", "--doping-lib", str(LIB), "--types", "baseline,sd_extensions,graded_sd",
                   "--command", "doping", "-j", "2", "--out", str(out)])
    text = capsys.readouterr().out
    assert rc == 0 and "compare doping types (doping)" in text
    with open(out / "summary.csv", encoding="utf-8") as f:
        s = {r["variant"]: r for r in csv.DictReader(f)}
    check("L_met baseline", float(s["baseline"]["L_met (nm)"]), 89.12, abs=0.05, unit="nm")
    check("L_met sd_extensions", float(s["sd_extensions"]["L_met (nm)"]), 80.265, abs=0.05, unit="nm")
    assert (out / "doping_compare.png").exists()


def test_compare_sweep_overlay(tmp_path, capsys):
    """Sweep mode: one sweep per type, merged into sweep_compare.csv and plotted together."""
    out = tmp_path / "c"
    rc = cli.main(["compare", "--doping-lib", str(LIB), "--types", "baseline,vt_implant",
                   "--sweep", "L", "--values", "200nm,100nm", "--set", "grid=fast", "-j", "2",
                   "--out", str(out), "--check"])
    assert rc == 0 and "pmmd sweep over 2 variant(s)" in capsys.readouterr().out


def test_list(capsys):
    assert cli.main(["compare", "--doping-lib", str(LIB), "--list"]) == 0
    assert "punch_stop" in capsys.readouterr().out
