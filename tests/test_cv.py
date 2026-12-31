"""C-V of the MOS gate (pmmd cv, pmmd.cv): 1D solver against theory, extraction, calibration."""
import csv

import numpy as np
import pytest

from pmmd import cli
from pmmd import cv
from pmmd.constants import EPS0, EPS_SI, Q

COX5 = 3.9 * EPS0 / 5e-7                     # 5 nm SiO2


def cap(n=1e17, ptype=True, cox=COX5, phi_m=None, **kw):
    phi_m = (4.05 if ptype else 5.17) if phi_m is None else phi_m
    return cv.MOSCap.from_profile([0, 1e-5], [(-n if ptype else n)] * 2, cox=cox, phi_m=phi_m, **kw)


def test_ideal_capacitor_matches_theory(check):
    """Flat band at phi_ms; QS returns to C_ox in accumulation and inversion; the HF minimum is the
    series C_ox - C_dep(W_max)."""
    c = cap()
    vg = np.arange(-3, 3.0001, 0.02)
    r = c.sweep(vg)
    check("V_FB = phi_ms (no charge)", c.v_fb(), c.phi_ms(), abs=1e-9)
    check("V_FB of n+ poly on p 1e17", c.v_fb(), -0.9767, abs=1e-3)
    assert r["c_qs"][0] / COX5 > 0.96 and r["c_qs"][-1] / COX5 > 0.97 and r["c_hf"][-1] / COX5 < 0.15
    # HF plateau: W_max = sqrt(2 eps (2 phi_F + a few V_T) / q N); the depletion formula with 2 phi_F
    # only is 5 % high
    wmax = np.sqrt(4 * EPS_SI * c.phi_f() / (Q * 1e17))
    check("HF minimum vs depletion approximation", r["c_hf"].min(), 1 / (1 / COX5 + wmax / EPS_SI), rel=0.06)
    assert np.all(np.diff(r["psi_s"]) > 0)                         # psi_s rises with V_G
    # QS and HF agree in accumulation and depletion, part in inversion
    k = np.searchsorted(vg, -1.5)
    check("QS = HF in accumulation", r["c_hf"][k], r["c_qs"][k], rel=1e-6)


def test_extraction_recovers_the_device(check):
    vg = np.arange(-3, 3.0001, 0.01)
    for n, cox in ((1e17, COX5), (3e18, 3.9 * EPS0 / 2e-7), (1e16, 3.9 * EPS0 / 10e-7)):
        c = cap(n, cox=cox)
        r = c.sweep(vg)
        e = cv.extract(vg, r["c_hf"], r["c_qs"], cox=cox, phi_m=4.05)
        check(f"N (Mott-Schottky), N = {n:g}", e["n_dep"], n, rel=0.01)
        check(f"V_FB (flat-band capacitance), N = {n:g}", e["v_fb"], c.v_fb(), abs=0.002)
        assert abs(e["qf"]) < 1e10 and abs(e["dit_mid"]) < 1e9


def test_fixed_charge_and_interface_traps(check):
    vg = np.arange(-3, 3.0001, 0.01)
    c = cap(qf=5e11)
    check("V_FB shift by Q_f", c.v_fb() - cap().v_fb(), -Q * 5e11 / COX5, rel=1e-9)
    r = c.sweep(vg)
    e = cv.extract(vg, r["c_hf"], r["c_qs"], cox=COX5, phi_m=4.05)
    check("Q_f from V_FB", e["qf"], 5e11, rel=0.01)
    c = cap(1e16, cox=3.9 * EPS0 / 10e-7, dit=2e11)
    r = c.sweep(vg)
    e = cv.extract(vg, r["c_hf"], r["c_qs"], cox=3.9 * EPS0 / 10e-7, phi_m=4.05)
    check("D_it by the high-low method", e["dit_mid"], 2e11, rel=0.02)
    # with D_it, the V_FB method sees Q_f + the trap charge at flat band (-D_it psi_b)
    check("apparent Q_f = trap charge at flat band", e["qf"], -2e11 * c.psi_b, rel=0.15)


def test_n_body_is_the_mirror_of_p_body(check):
    """n body with the mirrored gate: C(V) = C_p(-V)."""
    vg = np.arange(-2, 2.0001, 0.02)
    rp, rn = cap().sweep(vg), cap(ptype=False, phi_m=2 * 4.05 + 1.12 - 4.05).sweep(-vg)
    check("C_QS mirror", float(np.max(np.abs(rn["c_qs"] - rp["c_qs"]) / COX5)), 0.0, abs=1e-8)
    check("C_HF mirror", float(np.max(np.abs(rn["c_hf"] - rp["c_hf"]) / COX5)), 0.0, abs=1e-8)
    e = cv.extract(vg, cap(ptype=False).sweep(vg)["c_hf"], cox=COX5, phi_m=5.17, p_body=False)
    check("n-body V_FB", e["v_fb"], cap(ptype=False).v_fb(), abs=0.002)


def test_doping_profile_of_an_implant(check_range):
    """N(W) from C-V follows a retrograde (implanted) profile where the method applies."""
    y = np.linspace(0, 200e-7, 400)
    net = -(1e17 + 1e18 * np.exp(-((y - 60e-7) / 25e-7) ** 2))
    c = cv.MOSCap.from_profile(y, net, cox=COX5, phi_m=4.05)
    vg = np.arange(-3, 4.0001, 0.01)
    e = cv.extract(vg, c.sweep(vg)["c_hf"], cox=COX5)
    w, n = e["profile_w"], e["profile_n"]
    ok = (w > 30e-7) & (w < 70e-7)
    assert ok.sum() > 5
    ratio = n[ok] / np.abs(np.interp(w[ok], y, net))
    check_range("N(W) / device doping, 30-70 nm", float(np.median(ratio)), 0.85, 1.15)


def test_calibration_recovers_parameters(check):
    true = cap(2e17, cox=3.9 * EPS0 / 1.8e-7, phi_m=4.25)
    vg = np.arange(-2, 2.0001, 0.04)
    meas = true.sweep(vg)["c_hf"] * (1 + 0.003 * np.random.default_rng(1).standard_normal(len(vg)))
    start = cap(1e17, cox=3.9 * EPS0 / 2e-7, phi_m=4.05)
    m, vals, rms = cv.fit(start, vg, meas, ["eot", "phi_m", "na"])
    check("fitted EOT", vals["eot"], 1.8e-7, rel=0.01)
    check("fitted phi_m", vals["phi_m"], 4.25, abs=0.01)
    check("fitted doping scale", vals["na"], 2.0, rel=0.04)
    assert rms < 0.005
    with pytest.raises(ValueError, match="exclude|one of them"):
        cv.fit(start, vg, meas, ["phi_m", "qf"])
    with pytest.raises(ValueError, match="unknown"):
        cv.fit(start, vg, meas, ["tox"])


def test_read_measured_units(tmp_path, check):
    f = tmp_path / "m.csv"
    f.write_text("V_G (V),C (pF)\n" + "".join(f"{v:.2f},{100 + v:.3f}\n" for v in np.arange(-1, 1.01, 0.1)),
                 encoding="utf-8")
    v, c = cv.read_measured(f, "pF", area_um2=1e4)
    check("pF on 100x100 um^2 -> F/cm^2", c[10], 100e-12 / 1e-4, rel=1e-9)
    with pytest.raises(ValueError, match="needs --area"):
        cv.read_measured(f, "pF")
    g = tmp_path / "m.txt"
    g.write_text("# V C\n" + "".join(f"{v} 10\n" for v in range(6)), encoding="utf-8")
    assert cv.read_measured(g, "fF/um2")[1][0] == pytest.approx(10 * cv.FF_PER_UM2)


def test_cli_cv_end_to_end(tmp_path, capsys):
    """pmmd cv: files, table, real V_G for a p-MOSFET gate (no source-referenced relabelling),
    negative --vg range, calibration to a measured file."""
    out = tmp_path / "cv"
    assert cli.main(["cv", "--tox", "5nm", "--Na", "1e17", "--vg", "-3:3:0.02", "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "doping N in depletion" in text and "V_FB" in text
    for f in ("cv.csv", "cv_extract.csv", "cv_doping_profile.csv", "cv.png", "doping.csv"):
        assert (out / f).exists()
    with open(out / "cv.csv", encoding="utf-8") as fh:
        hdr = next(csv.reader(fh))
    assert hdr[:3] == ["VG_V", "C_QS_fF_per_um2", "C_HF_fF_per_um2"]
    rows = {r[0]: r for r in csv.reader(open(out / "cv_extract.csv", encoding="utf-8"))}
    assert float(rows["V_FB (flat-band capacitance)"][3]) == pytest.approx(-0.9767, abs=0.003)
    # p-MOSFET gate: n body, accumulation at positive V_G, no V_SG relabelling
    assert cli.main(["cv", "--type", "p", "--out", str(tmp_path / "p"), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "n-type body" in text and "V_SG" not in text
    # measured (pF, area) + calibration
    c = cap(6e17, cox=3.9 * EPS0 / 2.3e-7, phi_m=4.15)
    v = np.arange(-2.5, 2.5001, 0.05)
    cm = c.sweep(v)["c_hf"] * 1e4 * 1e-8 / 1e-12
    (tmp_path / "w.csv").write_text("V,C\n" + "".join(f"{a},{b}\n" for a, b in zip(v, cm, strict=True)),
                                    encoding="utf-8")
    fo = tmp_path / "fit"
    assert cli.main(["cv", "--tox", "2nm", "--Na", "1e18", "--measured", str(tmp_path / "w.csv"), "--c-unit", "pF",
                     "--area", "1e4", "--fit", "eot,phi_m,na", "--vg", "-2.5:2.5:0.02", "--out", str(fo),
                     "--no-plot"]) == 0
    fit = {r[0]: r for r in csv.reader(open(fo / "cv_fit.csv", encoding="utf-8"))}
    assert float(fit["eot"][2]) == pytest.approx(2.3, rel=0.01)
    assert float(fit["phi_m"][2]) == pytest.approx(4.15, abs=0.01)
    assert float(fit["na"][2]) == pytest.approx(6e17, rel=0.03)
    assert (fo / "cv_fit_curve.csv").exists()
    assert cli.main(["cv", "--fit", "eot", "--out", str(tmp_path / "x"), "--no-plot", "--measured",
                     str(tmp_path / "nofile.csv")]) == 2


def test_cli_cv_variants_and_sweep(tmp_path, capsys):
    """--variant and --sweep: every variant's C-V in one run, one table, one overlay figure;
    common options apply to all; options with commas (gate stack) work inside a variant."""
    out = tmp_path / "cmp"
    assert cli.main(["cv", "--Na", "5e17", "--vg", "-2:2:0.02",
                     "--variant", "thin: --tox 2nm", "--variant", "thick: --tox 4nm",
                     "--variant", "high-k: --gate-stack SiO2:0.5nm,HfO2:2nm",
                     "--variant", "Q_f: --qf 5e11", "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "C-V of 4 variants" in text and "high-k" in text
    rows = list(csv.reader(open(out / "cv_compare.csv", encoding="utf-8")))
    assert [r[0] for r in rows[1:]] == ["thin", "thick", "high-k", "Q_f"]
    cet = [float(r[3]) for r in rows[1:]]
    assert cet[2] < cet[0] < cet[1]                                   # high-k thinnest, 4 nm thickest
    n = [float(r[5]) for r in rows[1:]]
    assert all(abs(x / 5e17 - 1) < 0.02 for x in n)                   # the common --Na reached every variant
    vfb = [float(r[6]) for r in rows[1:]]
    assert vfb[3] < vfb[0]                                            # positive Q_f: V_FB to the left
    assert (out / "cv_compare.png").exists() and (out / "variant_03" / "cv.csv").exists()
    assert "--gate-stack SiO2:0.5nm,HfO2:2nm" in (out / "variant_03" / "variant.txt").read_text()
    out2 = tmp_path / "sw"
    assert cli.main(["cv", "--sweep", "tox=2nm,3nm,5nm", "--out", str(out2), "--no-plot"]) == 0
    rows = list(csv.reader(open(out2 / "cv_compare.csv", encoding="utf-8")))
    assert [r[0] for r in rows[1:]] == ["tox = 2nm", "tox = 3nm", "tox = 5nm"]
    assert cli.main(["cv", "--sweep", "tox", "--out", str(tmp_path / "e")]) == 2
    assert "NAME=V1,V2" in capsys.readouterr().err
    assert cli.main(["cv", "--variant", "bad: --nosuch 1", "--out", str(tmp_path / "f")]) == 2
    assert cli.main(["cv", "--sweep", "tox=2nm,3nm", "--fit", "eot", "--measured", str(out2 / "cv_compare.csv"),
                     "--out", str(tmp_path / "g")]) == 2


def test_compare_flags_changes_and_units(tmp_path, capsys):
    """The comparison marks a Q_f that is not a fixed charge (*), gives the changes against the
    first variant, and --unit uF/cm2 changes every C (1 fF/um2 = 0.1 uF/cm2)."""
    out = tmp_path / "c"
    assert cli.main(["cv", "--variant", "ref: --tox 2nm", "--variant", "TiN: --gate TiN",
                     "--variant", "traps: --dit 3e11", "--out", str(out), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "* not a fixed oxide charge: traps: trap charge at flat band" in text
    rows = {r[0]: r for r in csv.reader(open(out / "cv_compare.csv", encoding="utf-8"))}
    hdr = rows["variant"]
    k = hdr.index("dV_FB (V)")
    assert float(rows["ref"][k]) == 0 and float(rows["TiN"][k]) == pytest.approx(0.60, abs=0.005)
    assert rows["traps"][hdr.index("Q_f_note")] == "trap charge at flat band" and rows["ref"][-1] == ""
    ou = tmp_path / "u"
    assert cli.main(["cv", "--unit", "uF/cm2", "--out", str(ou), "--no-plot"]) == 0
    h = next(csv.reader(open(ou / "cv.csv", encoding="utf-8")))
    assert h[1] == "C_QS_uF_per_cm2"
    ex = {r[0]: r for r in csv.reader(open(ou / "cv_extract.csv", encoding="utf-8"))}
    cox = ex["C_ox (gate stack)"]
    assert cox[1] == "uF/cm2" and float(cox[2]) == pytest.approx(1.727, rel=1e-3)


def test_batch_deck_runs_cv(tmp_path):
    """command: cv in a batch deck: the C-V values in the summary and one overlay figure."""
    deck = tmp_path / "cv.yaml"
    deck.write_text("command: cv\ncommon: {gate: TiN}\nvariants:\n  base: {}\n  thick: {tox: 4nm}\n",
                    encoding="utf-8")
    out = tmp_path / "out"
    assert cli.main(["batch", str(deck), "--out", str(out)]) == 0
    rows = {r[0]: r for r in csv.reader(open(out / "summary.csv", encoding="utf-8"))}
    hdr = rows["variant"]
    cet = hdr.index("CET (nm)")
    assert float(rows["base"][cet]) == pytest.approx(2.04, abs=0.03)
    assert float(rows["thick"][cet]) == pytest.approx(4.09, abs=0.05)
    assert (out / "cv_compare.png").exists()


def test_shown_figures_get_a_screen_size(monkeypatch):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pmmd.plotting import show
    fig = plt.figure(figsize=(7.16, 5))
    assert show.screen_size(fig) == pytest.approx(1250 / 7.16)
    monkeypatch.setenv("PMMD_SHOW_WIDTH", "900")
    assert show.screen_size(fig) == pytest.approx(900 / 7.16)
    assert show.screen_size(plt.figure(figsize=(20, 5))) == 100.0          # never below 100 dpi
    plt.close("all")


def test_cet_independent_of_range_and_auto_range(tmp_path, capsys):
    """CET is read at V_FB - 2 V, so it does not change with --vg; without --vg the comparison picks
    V_FB - 1 V .. V_t + 1 V of all variants; the default table has the key columns, --wide all."""
    c = cap()
    assert c.cet() == pytest.approx(cap().cet()) and 5e-7 < c.cet() < 5.3e-7
    for vg in ("-3:3:0.02", "-1.5:1.5:0.01"):
        out = tmp_path / vg.replace(":", "_")
        assert cli.main(["cv", f"--vg={vg}", "--out", str(out), "--no-plot"]) == 0
        ex = {r[0]: r for r in csv.reader(open(out / "cv_extract.csv", encoding="utf-8"))}
        assert float(ex["EOT / CET"][3]) == pytest.approx(2.056, abs=0.002)
    capsys.readouterr()
    out = tmp_path / "auto"
    assert cli.main(["cv", "--sweep", "gate=n+poly,TiN", "--out", str(out), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "V_G range -2.1 .. 1.9 V" in text and "N (M-S)" not in text and "--wide adds" in text
    v = np.loadtxt(out / "variant_01" / "cv.csv", delimiter=",", skiprows=1)[:, 0]
    assert v[0] == pytest.approx(-2.1) and v[-1] == pytest.approx(1.9)
    assert cli.main(["cv", "--sweep", "gate=n+poly,TiN", "--wide", "--out", str(tmp_path / "w"), "--no-plot"]) == 0
    assert "N (M-S)" in capsys.readouterr().out


# ---------------------------------------------------------------- poly-gate depletion
def poly_cap(n, **kw):
    kw.setdefault("phi_m", 4.05)
    return cv.MOSCap.from_profile([0, 1e-5], [-1e18] * 2, cox=3.9 * EPS0 / 2e-7, poly_n=n, **kw)


def test_metal_gate_is_the_default_and_unchanged():
    """No poly doping: one gate contact node, C = C_ox (dpsi_gate - dpsi_s) is the old metal formula."""
    m = poly_cap(0.0)
    assert m.s == 1 and m.n_nodes == len(m.y) + 1 and not m.is_poly.any()
    r = m.sweep(np.array([-2.0, 0.0, 1.5]))
    assert np.all(r["v_poly"] == pytest.approx(0.0, abs=1e-12))
    assert r["c_qs"][0] / m.cox == pytest.approx(0.94, abs=0.01)        # accumulation: C_ox in series with L_D


def test_poly_depletion_matches_the_depletion_approximation(check):
    """In inversion the poly depletes: V_poly ~ Q_G^2 / (2 q eps N_poly) (the solver also has the poly
    Debye tail, a few 10 mV more), T_inv rises ~0.4 nm at 1e20 on 2 nm SiO2; V_FB does not move."""
    m = poly_cap(0.0)
    for n, dt_lo, dt_hi in ((1e20, 0.3, 0.5), (2e19, 1.3, 1.8)):
        p = poly_cap(n)
        assert p.v_fb() == pytest.approx(m.v_fb())
        r = p.sweep(np.array([1.5]))
        approx = r["q_g"][0] ** 2 / (2 * Q * EPS_SI * n)
        check(f"V_poly at N_poly {n:g}", r["v_poly"][0], approx, rel=0.25)
        dt = (p.tinv(0.27) - m.tinv(0.27)) * 1e7
        assert dt_lo < dt < dt_hi, dt
    # in accumulation the poly accumulates too: only a small series Debye capacitance
    acc = poly_cap(1e20).sweep(np.array([-2.0]))["c_qs"][0] / m.sweep(np.array([-2.0]))["c_qs"][0]
    assert 0.94 < acc < 0.99


def test_p_poly_on_n_body_is_the_mirror(check):
    a = cv.MOSCap.from_profile([0, 1e-5], [1e18] * 2, cox=3.9 * EPS0 / 2e-7, phi_m=5.17, poly_n=1e20, poly_type="p")
    b = poly_cap(1e20, phi_m=2 * 4.05 + 1.12 - 5.17)
    vg = np.linspace(-2, 2, 21)
    ra, rb = a.sweep(-vg), b.sweep(vg)
    assert np.max(np.abs(ra["c_qs"] - rb["c_qs"])) / a.cox < 1e-9
    assert np.max(np.abs(ra["c_hf"] - rb["c_hf"])) / a.cox < 1e-9


def test_poly_aware_extraction_and_fit(check):
    """V_FB from the flat-band capacitance with the poly Debye length in series stays exact, and
    --fit poly recovers the poly doping from the inversion capacitance."""
    p = poly_cap(3e19)
    vg = np.arange(-2.0, 2.0001, 0.02)
    r = p.sweep(vg)
    ex = cv.extract(vg, r["c_hf"], r["c_qs"], cox=p.cox, phi_m=p.phi_m, poly_n=p.poly_n)
    check("V_FB with a poly gate", ex["v_fb"], p.v_fb(), abs=0.005)
    start = poly_cap(1e20)
    with pytest.raises(ValueError, match="needs a poly gate"):
        cv.fit(poly_cap(0.0), vg, r["c_qs"], ["poly"], freq="qs")
    fcap, vals, rms = cv.fit(start, vg, r["c_qs"], ["poly"], freq="qs")
    check("fitted poly doping", vals["poly"], 3e19, rel=0.02)
    assert rms < 1e-3


def test_cli_poly_doping(tmp_path, capsys):
    out = tmp_path / "poly"
    assert cli.main(["cv", "--poly-doping", "1e20", "--out", str(out), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "gate: n+ poly, 1e+20 cm^-3" in text and "poly depletion: T_inv" in text
    ex = {r[0]: r for r in csv.reader(open(out / "cv_extract.csv", encoding="utf-8"))}
    assert float(ex["T_inv (inversion CET, V_t + 1 V)"][3]) > float(ex["EOT / CET"][3]) + 0.2
    # a metal gate does not deplete: --poly-doping with it is an error
    assert cli.main(["cv", "--gate", "TiN", "--poly-doping", "1e20", "--out", str(tmp_path / "x")]) == 2
    assert "needs a poly gate" in capsys.readouterr().err and not (tmp_path / "x").exists()
    # metal and poly side by side (the variant with a metal gate ignores the common --poly-doping)
    out = tmp_path / "cmp"
    assert cli.main(["cv", "--poly-doping", "1e20", "--variant", "poly: --gate n+poly", "--variant", "TiN: --gate TiN",
                     "--out", str(out), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "T_inv (nm)" in text and "dT_inv (nm)" in text
    rows = list(csv.reader(open(out / "cv_compare.csv", encoding="utf-8")))
    k = rows[0].index("T_inv (nm)")
    assert float(rows[1][k]) > float(rows[2][k]) + 0.2


# ---------------------------------------------------------------- quantum correction (density gradient)
class SchrodingerPoisson(cv.MOSCap):
    """Reference: the minority carriers from the subbands of a hard-wall Schroedinger equation (two
    electron valley pairs, heavy and light holes; Boltzmann occupation), iterated with Poisson."""
    BANDS = {True: ((0.916, 0.19, 2), (0.19, 0.417, 4)), False: ((0.291, 0.433, 1), (0.200, 0.169, 1))}
    ratio = None                                       # quantum / classical density

    majority = False                                   # quantize the majority carriers (accumulation)

    def _carriers(self, psi):
        n, p = super()._carriers(psi)
        if self.ratio is not None:
            n, p = (n * self.ratio, p) if self.p_body != self.majority else (n, p * self.ratio)
        return n, p

    def _ratio(self, psi):
        electrons = self.p_body != self.majority
        from scipy.linalg import eigh_tridiagonal
        zmax = 25e-7
        z = np.linspace(0, zmax, 1001)[1:-1]
        h, cl = z[1] - z[0], (-psi if electrons else psi)              # potential energy, eV
        u, bands = np.interp(z, self.y, cl), self.BANDS[electrons]
        tot, dens = sum(g * md * mz ** 0.5 for mz, md, g in bands), 0.0
        for mz, md, g in bands:
            t = cv.HB2_2M0 / mz / h ** 2
            e, v = eigh_tridiagonal(u + 2 * t, np.full(len(z) - 1, -t), select="v",
                                    select_range=(u.min() - 1, u.min() + 1.0))
            dens += g * md * mz ** 0.5 / tot * np.sqrt(4 * np.pi * cv.HB2_2M0 / (mz * self.vt)) \
                * (v ** 2 / h @ np.exp(-e / self.vt))
        ratio = np.interp(self.y, np.r_[0, z], np.r_[0, dens * np.exp(u / self.vt)])
        far = np.clip((self.y / zmax - 0.4) / 0.2, 0, 1)               # classical in the bulk
        return np.maximum(ratio * (1 - far) + far, 1e-30)

    def solve_sp(self, vg):
        self.ratio = None
        psi = self.solve(vg)
        for _ in range(200):
            self.ratio = self._ratio(psi[self.s:])
            new = self.solve(vg, psi)
            done, psi = np.max(np.abs(new - psi)) < 1e-8, new
            if done:
                return psi
        raise AssertionError("Schroedinger-Poisson did not converge")


def qm_cap(na=1e18, cls=cv.MOSCap, p_body=True, tox=2e-7, **kw):
    return cls.from_profile([0, 1e-5], [-na if p_body else na] * 2, cox=3.9 * EPS0 / tox,
                            phi_m=4.05 if p_body else 5.17, **kw)


@pytest.mark.parametrize("p_body", [True, False], ids=["electrons", "holes"])
@pytest.mark.parametrize("na", [1e17, 1e18, 5e18])
def test_density_gradient_matches_schrodinger_poisson(p_body, na):
    """T_inv within 0.06 nm, V_t shift within 25 % and centroid within 10 % of Schroedinger-Poisson."""
    from scipy.optimize import brentq
    sg = 1 if p_body else -1
    cl, qm, sp = qm_cap(na, p_body=p_body), qm_cap(na, p_body=p_body, quantum=True), \
        qm_cap(na, SchrodingerPoisson, p_body)
    vc, vq = cl.v_t(), qm.v_t()
    target = np.log(cl.n_inv(cl.solve(vc)))
    vs = brentq(lambda v: np.log(sp.n_inv(sp.solve_sp(v))) - target, *sorted((vc, vc + sg * 0.6)), xtol=1e-5)
    q_g = [sp.cox * (x[0] - x[1]) for x in (sp.solve_sp(vs + sg + dv) for dv in (-0.005, 0.005))]
    t_sp = 3.9 * EPS0 / ((q_g[1] - q_g[0]) / 0.01)
    assert abs(qm.tinv(vq) - t_sp) < 0.06e-7
    assert abs((vq - vc) / (vs - vc) - 1) < 0.25
    assert qm.centroid(qm.solve(vq + sg)) == pytest.approx(sp.centroid(sp.solve_sp(vs + sg)), rel=0.10)


@pytest.mark.parametrize("p_body", [True, False], ids=["holes", "electrons"])
def test_density_gradient_in_accumulation(p_body):
    """C/C_ox 0.5, 1 and 2 V into accumulation within 0.02 of Schroedinger-Poisson (classical: 0.1-0.17 off)."""
    qm, sp = qm_cap(p_body=p_body, quantum=True), qm_cap(cls=SchrodingerPoisson, p_body=p_body)
    sp.majority = True
    for ov in (0.5, 1.0, 2.0):
        v = qm.v_fb() + (-ov if p_body else ov)
        q_g = [sp.cox * (x[0] - x[1]) for x in (sp.solve_sp(v - 0.005), sp.solve_sp(v + 0.005))]
        c = (q_g[1] - q_g[0]) / 0.01 / sp.cox
        assert abs(qm.c_at(v)[0] / qm.cox - c) < 0.02 and qm_cap(p_body=p_body).c_at(v)[0] / qm.cox - c > 0.09


def test_quantum_off_is_default_and_classical_limit():
    """Off by default; with very heavy carriers the density gradient returns to the classical curve."""
    assert not qm_cap().quantum
    vg = np.linspace(-2, 2, 21)
    a, b = qm_cap().sweep(vg), qm_cap(quantum=True)
    b = cv.replace(b, dg_mn=1e6, dg_mp=1e6).sweep(vg)
    assert np.max(np.abs(a["c_qs"] - b["c_qs"])) / qm_cap().cox < 0.003


@pytest.mark.parametrize("poly", [0.0, 1e20])
def test_quantum_capacitance_is_dq_dv(poly):
    """The small-signal C is the derivative of the gate charge of the coupled system."""
    m = qm_cap(quantum=True, poly_n=poly)
    for v in (-2.0, -0.5, 0.5, 1.5):
        q_g = [m.cox * (x[0, m.s - 1] - x[0, m.s]) for x in (m.solve(v - 1e-3), m.solve(v + 1e-3))]
        assert m.capacitance(m.solve(v), v)[0] == pytest.approx((q_g[1] - q_g[0]) / 2e-3, rel=1e-4)


def test_quantum_robust_at_high_field():
    """0.6 nm EOT, light to heavy doping, both bodies, +-3 V: converges, C below C_ox."""
    for na in (1e15, 1e17, 1e19):
        for p_body in (True, False):
            m = qm_cap(na, p_body=p_body, tox=0.6e-7, quantum=True)
            c = m.sweep(np.arange(-3, 3.01, 0.1))["c_qs"]
            assert np.all((c > 0) & (c < m.cox))


def test_quantum_extraction_and_fit(check):
    """V_FB is recovered with the dark space in C_FB; a classical fit reads EOT 0.3 nm too thick, the
    quantum fit recovers EOT, phi_m and doping from noisy data."""
    m = qm_cap(8e17, tox=1.7e-7, quantum=True)
    vg = np.arange(-2.5, 2.01, 0.05)
    r = m.sweep(np.arange(-3, 3.001, 0.02))
    ex = cv.extract(r["vg"], r["c_hf"], r["c_qs"], cox=m.cox, phi_m=m.phi_m, qm=m.qm_terms())
    check("V_FB, quantum", ex["v_fb"], m.v_fb(), abs=0.003)
    check("V_t, quantum", ex["v_t"], m.v_t(), abs=0.005)
    c = m.sweep(vg)["c_qs"] * (1 + 0.003 * np.random.default_rng(1).standard_normal(len(vg)))
    start = qm_cap(1e18, quantum=True)
    q, vals, rms = cv.fit(start, vg, c, ["eot", "phi_m", "na"], freq="qs")
    check("EOT (nm)", q.eot * 1e7, 1.7, abs=0.01)
    check("phi_m", q.phi_m, 4.05, abs=0.005)
    check("doping scale", vals["na"], 0.8, rel=0.03)
    assert rms < 0.004
    k, _, _ = cv.fit(qm_cap(1e18), vg, c, ["eot", "phi_m", "na"], freq="qs")
    assert 0.2 < k.eot * 1e7 - 1.7 < 0.4


def test_cli_quantum(tmp_path, capsys):
    out = tmp_path / "q"
    assert cli.main(["cv", "--quantum", "--out", str(out), "--no-plot"]) == 0
    text = capsys.readouterr().out
    assert "quantum correction: T_inv" in text and "classical model" not in text
    rows = list(csv.DictReader(open(out / "cv_quantum.csv", encoding="utf-8")))
    peak = max(rows, key=lambda x: float(x["n_quantum_cm3"]))
    assert 0.5 < float(peak["depth_nm"]) < 1.5
    assert max(rows, key=lambda x: float(x["n_classical_cm3"]))["depth_nm"] in ("0", "0.0")
    out = tmp_path / "c"
    assert cli.main(["cv", "--quantum", "--variant", "cl: --no-quantum", "--variant", "qm: --tox 2nm",
                     "--out", str(out), "--no-plot"]) == 0
    rows = list(csv.DictReader(open(out / "cv_compare.csv", encoding="utf-8")))
    assert 0.2 < float(rows[1]["T_inv (nm)"]) - float(rows[0]["T_inv (nm)"]) < 0.3
