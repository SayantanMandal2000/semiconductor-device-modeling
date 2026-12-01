import pytest

from pmmd import mosfet


def test_vdsat_long_channel_limit():
    assert mosfet.vdsat_vsat(1.0, 1.0, m=1.2) == pytest.approx(1.0 / 1.2, rel=1e-3)


def test_closed_form_matches_numerical_channel_solver():
    for L in (1e-4, 45e-7):
        for vds in (0.1, 0.3, 1.0):
            assert mosfet.id_vsat_numeric(vds, 1.0, L, n=1) == pytest.approx(mosfet.id_vsat(vds, 1.0, L), rel=1e-8)


def test_idsat_equals_drain_charge_times_vsat():
    L, vov, m, W, cox = 45e-7, 1.0, 1.2, 1e-4, 1.727e-6
    vd = mosfet.vdsat_vsat(vov, L, m=m)
    assert mosfet.idsat_vsat(vov, L, W, cox, m=m) == pytest.approx(W * cox * (vov - m * vd) * 1e7, rel=1e-12)


def test_n2_gives_more_current_than_n1():
    assert mosfet.id_vsat_numeric(2.0, 1.0, 100e-7, n=2) > 1.2 * mosfet.idsat_vsat(1.0, 100e-7)


def test_subthreshold_swing_limit():
    assert mosfet.subthreshold_swing(1.0) * 1e3 == pytest.approx(59.5, abs=0.1)


def test_meyer_saturation_two_thirds():
    cgs, cgd = mosfet.meyer_capacitances(10.0, 1.0, 1.0, 1.0, 1.0, m=1.2)
    assert cgs == pytest.approx(2 / 3) and cgd == pytest.approx(0.0, abs=1e-12)


def test_ward_dutton_40_60():
    s, d = mosfet.ward_dutton_partition_sat()
    assert (s, d) == (pytest.approx(0.6, abs=1e-4), pytest.approx(0.4, abs=1e-4))


def test_gate_underlap_2020_q3a():
    assert mosfet.gate_charge_saturation(0.75) == pytest.approx(7 / 12)
