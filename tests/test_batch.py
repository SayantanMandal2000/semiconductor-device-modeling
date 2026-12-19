"""pmmd batch: YAML decks of device variants (doping and geometry) run and compared."""
from __future__ import annotations

import csv
import pathlib

import pytest

from pmmd import batch, cli

DECK = """
command: {command}
common:
  L: 100nm
  dope: uniform:p:5e17:surface:15nm
variants:
  base: {{}}
  graded:
    sd_sigma: 6nm
  ext:
    xj: 30nm
    dope:
      - box:n:2e19:-inf,48nm,0,10nm:2nm
      - box:n:2e19:132nm,inf,0,10nm:2nm
{extra}"""


def _deck(tmp_path: pathlib.Path, command="doping", extra="") -> pathlib.Path:
    p = tmp_path / "deck.yaml"
    p.write_text(DECK.format(command=command, extra=extra), encoding="utf-8")
    return p


def test_values_stay_text(tmp_path):
    """Ranges and exponents reach pmmd as written (YAML 1.1 reads 0:1:0.5 as 60.5)."""
    p = tmp_path / "d.yaml"
    p.write_text("command: idvg\nvariants:\n  a:\n    vgs: 0:1:0.5\n    Na: 1e17\n    show_flag: false\n",
                 encoding="utf-8")
    assert batch.variant_args(batch.load(p), "a") == ["--vgs=0:1:0.5", "--Na=1e17"]


def test_variant_args_merge_common_and_own(tmp_path):
    deck = batch.load(_deck(tmp_path))
    assert batch.variant_args(deck, "base") == ["--L=100nm", "--dope=uniform:p:5e17:surface:15nm"]
    assert batch.variant_args(deck, "graded") == ["--L=100nm", "--sd-sigma=6nm",
                                                  "--dope=uniform:p:5e17:surface:15nm"]
    ext = batch.variant_args(deck, "ext")
    assert ext[:2] == ["--L=100nm", "--xj=30nm"] and len([a for a in ext if a.startswith("--dope=")]) == 3


def test_check_parses_every_variant(tmp_path):
    argvs = batch.check(batch.load(_deck(tmp_path, "extract")))
    assert list(argvs) == ["base", "graded", "ext"] and all(v[0] == "extract" for v in argvs.values())


@pytest.mark.parametrize("text, msg", [
    ("command: idvg\n", "variants"),
    ("command: rsd\nvariants:\n  a: {}\n", "command must be"),
    ("variants:\n  'a b': {}\n", "variant name"),
    ("variants:\n  a:\n    out: x\n", "set by the batch command"),
    ("variants:\n  a:\n    frobnicate: 3\n", "unrecognized arguments"),
    ("variants:\n  a:\n    dope: box:n:1e19:60nm,30nm,0,10nm\n", "box needs x1 < x2"),
    ("variants:\n  a:\n    ov: -80nm\n    L: 100nm\n", None),          # parses; fails in the run
])
def test_deck_errors(tmp_path, text, msg):
    p = tmp_path / "d.yaml"
    p.write_text(text, encoding="utf-8")
    if msg is None:
        batch.check(batch.load(p))
        return
    with pytest.raises(ValueError, match=msg):
        batch.check(batch.load(p))


def _summary(out: pathlib.Path) -> dict[str, dict[str, str]]:
    with open(out / "summary.csv", encoding="utf-8") as f:
        return {r["variant"]: r for r in csv.DictReader(f)}


def test_batch_doping_run(tmp_path, check, capsys):
    out = tmp_path / "b"
    rc = cli.main(["batch", str(_deck(tmp_path)), "-j", "2", "--out", str(out)])
    text = capsys.readouterr().out
    assert rc == 0 and "pmmd doping over 3 variant(s)" in text
    s = _summary(out)
    assert [s[v]["status"] for v in ("base", "graded", "ext")] == ["ok"] * 3
    from scipy.special import erfcinv
    lmet = {v: float(s[v]["L_met (nm)"]) for v in s}
    # surface N_A = 1e18 + 5e17: L_met = L - 2 sigma erfcinv(2 N_A / N_sd), 2 nm grid
    check("L_met base vs theory", lmet["base"], 100 - 6 * erfcinv(2 * 1.5e18 / 1e20), abs=1.5, unit="nm")
    assert lmet["graded"] < lmet["base"] - 5 and lmet["ext"] < lmet["base"] - 5
    for f in ("summary.csv", "doping_compare.png", "batch.log", "base/doping.csv", "ext/run.log"):
        assert (out / f).exists(), f


def test_batch_idvg_compare_and_failure(tmp_path):
    out = tmp_path / "b"
    extra = "  bad:\n    ov: -80nm\n"                     # impossible geometry: this run fails
    deck = _deck(tmp_path, "idvg", extra)
    text = deck.read_text(encoding="utf-8").replace("  L: 100nm\n", "  L: 100nm\n  vgs: 0:1:0.5\n  vds: 0.05\n")
    deck.write_text(text, encoding="utf-8")
    rc = cli.main(["batch", str(deck), "-j", "2", "--out", str(out)])
    assert rc == 1                                        # one variant failed
    s = _summary(out)
    assert s["bad"]["status"].startswith("FAIL") and s["base"]["status"] == "ok"
    col = next(k for k in s["base"] if k.startswith("ID_uA_per_um_VDS_0.05V"))
    assert float(s["ext"][col]) > float(s["base"][col])  # shorter channel with the extensions
    assert (out / "idvg_compare.png").exists() and "gate overlap" in (out / "bad" / "stderr.txt").read_text()


def test_example_deck_is_valid():
    root = pathlib.Path(__file__).resolve().parents[1]
    argvs = batch.check(batch.load(root / "src" / "pmmd" / "decks" / "doping_variants.yaml"))
    assert len(argvs) == 8 and "baseline" in argvs and "--doping-type=halo_box" in argvs["halo_plus_implant"]


def test_sweep_and_fom_comparison_plots(tmp_path):
    """sweep_compare.csv/png and fom_compare.png from per-variant results (synthetic data)."""
    import numpy as np
    hdr = "L (nm),\"V_t,lin (V)\",DIBL (mV/V),I_off (uA/um)\n"
    for k, name in enumerate(("a", "b")):
        d = tmp_path / name
        d.mkdir()
        (d / "sweep.csv").write_text(hdr + f"200,{0.2 + k * 0.05},10,1e-4\n100,{0.15 + k * 0.05},25,1e-3\n",
                                     encoding="utf-8")
        (d / "figures_of_merit.csv").write_text(f"quantity,value,unit\nvt_lin,{0.1 + k},V\ni_off,1e-3,uA/um\n",
                                                encoding="utf-8")
        (d / "doping.csv").write_text("cut,position_nm,ND_cm3,NA_cm3,net_cm3\nvertical,0,0,1e18,-1e18\n"
                                      "vertical,10,0,1e18,-1e18\nlateral,0,1e20,1e18,9.9e19\n"
                                      "lateral,10,0,1e18,-1e18\n", encoding="utf-8")
        nd = np.zeros((3, 2)); nd[0] = 1e20
        np.savez(d / "doping_map.npz", x_nm=np.array([0.0, 10, 20]), y_nm=np.array([0.0, 10]),
                 nd_cm3=nd, na_cm3=np.full((3, 2), 1e18))
    files = batch.plots([{"variant": "a", "rc": 0}, {"variant": "b", "rc": 0}], tmp_path, keep_open=False)
    names = {f.name for f in files}
    assert {"doping_compare.png", "fom_compare.png", "sweep_compare.png", "sweep_compare.csv"} <= names
    rows = (tmp_path / "sweep_compare.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0].startswith("variant,L (nm)") and len(rows) == 5 and rows[3].startswith("b,200")


def _fake_design(folder: pathlib.Path, scale: float) -> None:
    """The CSV files of a `pmmd design` run (synthetic but well formed)."""
    import numpy as np
    folder.mkdir(parents=True)
    vgs = np.linspace(-0.3, 1.0, 14)
    sub = 1e-3 * np.exp(vgs / 0.03) / (1 + np.exp((vgs - 0.3) / 0.03))
    i_lin = scale * (sub + 50 * np.clip(vgs - 0.3, 0, None))
    i_sat = 3 * i_lin
    rows = "\n".join(f"{v},{a},{b}" for v, a, b in zip(vgs, i_lin, i_sat, strict=True))
    (folder / "idvg.csv").write_text("VGS_V,ID_uA_per_um_VDS_0.05V,ID_uA_per_um_VDS_1V\n" + rows + "\n",
                                     encoding="utf-8")
    gm = np.gradient(i_sat, vgs)
    ss = "\n".join(f"{v},{i},{g},{g / i},0.1,1.2,{g / 10}" for v, i, g in zip(vgs, i_sat, gm, strict=True))
    (folder / "small_signal.csv").write_text(
        "VGS_V,ID_uA_per_um_VDS_1V,gm_uS_per_um,gm_over_ID_per_V,QG_fC_per_um,Cgg_fF_per_um,fT_GHz\n" + ss + "\n",
        encoding="utf-8")
    vds = np.linspace(0, 1, 6)
    (folder / "idvd.csv").write_text("VDS_V,ID_uA_per_um_VGS_0.6V,ID_uA_per_um_VGS_1V\n" + "\n".join(
        f"{v},{scale * 300 * np.tanh(v / 0.2)},{scale * 700 * np.tanh(v / 0.3)}" for v in vds) + "\n", encoding="utf-8")
    (folder / "gds.csv").write_text("VDS_V,gds_uS_per_um_VGS_0.6V,gds_uS_per_um_VGS_1V\n" + "\n".join(
        f"{v},{1000 / (1 + 10 * v)},{2000 / (1 + 10 * v)}" for v in vds) + "\n", encoding="utf-8")
    (folder / "figures_of_merit.csv").write_text(f"quantity,value,unit\nvt_lin,{0.1 * scale},V\n"
                                                 f"intrinsic_gain,{25 * scale},V/V\n", encoding="utf-8")


def test_design_compare_figure(tmp_path):
    """design_compare.png overlays every design curve of the variants; the summary has the gain."""
    for k, n in enumerate(("a", "b")):
        _fake_design(tmp_path / n, 1 + k)
        (tmp_path / n / "doping.csv").write_text("cut,position_nm,ND_cm3,NA_cm3,net_cm3\nvertical,0,0,1e18,-1e18\n"
                                                 "lateral,0,1e20,1e18,9.9e19\n", encoding="utf-8")
    res = [{"variant": "a", "rc": 0, "time_s": 1.0}, {"variant": "b", "rc": 0, "time_s": 1.0}]
    names = {f.name for f in batch.plots(res, tmp_path, keep_open=False)}
    assert {"design_compare.png", "idvg_compare.png", "idvd_compare.png", "fom_compare.png"} <= names
    header, rows = batch.summarize(res, tmp_path)
    assert "gain g_m/g_ds (V/V)" in header and rows[1][header.index("gain g_m/g_ds (V/V)")] == 50


def test_design_parser_and_deck():
    from pmmd.cli import build_parser
    a = build_parser().parse_args(["design", "--vgs-out", "0.5,1.0", "--vds-step", "0.1"])
    assert list(a.vgs_out) == [0.5, 1.0] and a.vds_step == 0.1
    assert "design" in batch.COMMANDS


def test_missing_deck_is_a_clean_error(tmp_path, capsys):
    assert cli.main(["batch", str(tmp_path / "nope.yaml")]) == 2
    assert "not found" in capsys.readouterr().err


def test_grid_check_deck_is_valid():
    root = pathlib.Path(__file__).resolve().parents[1]
    argvs = batch.check(batch.load(root / "src" / "pmmd" / "decks" / "grid_check.yaml"))
    assert "--no-refine" in argvs["thin_layer_old"] and "--no-refine" not in argvs["thin_layer_new"]
