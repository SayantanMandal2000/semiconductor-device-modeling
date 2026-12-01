import numpy as np
import pytest

from pmmd import scaling


def test_natural_lengths_finfet():
    assert scaling.natural_length("double", 9e-7, 1.5e-7) * 1e7 == pytest.approx(4.50, abs=0.01)
    assert scaling.natural_length("frank_taur", 9e-7, 1.5e-7) * 1e7 == pytest.approx(5.28, abs=0.01)


def test_parabolic_underestimates_frank_taur():
    # tan x ~ x gives the parabolic L_n; the exact root is always longer (10-25 % for t_si/t_ox = 1-6)
    for r in (1, 2, 3, 6):
        ratio = scaling.natural_length("frank_taur", r * 1e-7, 1e-7) / scaling.natural_length("double", r * 1e-7, 1e-7)
        assert 1.0 < ratio < 1.25


def test_yau_2020_endsem_q1(cox_1nm_hfo2):
    dvt = scaling.yau_rolloff(7e-7, 1e19, cox_1nm_hfo2, 0.7e-7, 10e-7)
    assert dvt * 1e3 == pytest.approx(-36.5, abs=0.1)      # official -0.3647 V drops r_j/L
    assert scaling.yau_effective_length(7e-7, 0.7e-7, 10e-7) * 1e7 == pytest.approx(0.787, abs=1e-3)


def test_yau_generalised_reduces_to_yau(cox_1nm_hfo2):
    a = scaling.yau_rolloff(45e-7, 1e18, cox_1nm_hfo2, 10e-7, 35e-7)
    b = scaling.yau_rolloff(45e-7, 1e18, cox_1nm_hfo2, 10e-7, 35e-7, Wj=35e-7)
    assert a == pytest.approx(b)


def test_yau_warns_when_trapezoid_undefined(cox_1nm_hfo2):
    with pytest.warns(UserWarning):
        scaling.yau_rolloff(10e-7, 1e18, cox_1nm_hfo2, 40e-7, 35e-7)


def test_pdp_is_cv_squared_for_any_transport():
    for tr in ("square", "vsat"):
        f = scaling.generalised_scaling(2.0, 1.5, tr)
        assert f["pdp"] == pytest.approx(1.5**2 / 2.0**3)


def test_barrier_asymptote():
    lam, a, b = 1.0, 1.0, 1.6
    for L in (6.0, 10.0):
        assert scaling.barrier_lowering(L, lam, a, b) == pytest.approx(2 * np.sqrt(a * b) * np.exp(-L / 2), rel=0.01)
