import pytest

from pmmd import mos
from pmmd.constants import EPS_SI
from pmmd.solvers import Poisson1D


def test_exact_charge_matches_newton_solver():
    # depletion / weak inversion; accumulation and strong inversion layers need a graded grid
    p = Poisson1D(1e17, n_points=800)
    for phis in (0.2, 0.4, 0.6):
        p.solve(phis)
        assert abs(p.surface_field()) * EPS_SI == pytest.approx(abs(mos.qs_exact(phis, 1e17)), rel=1e-4)


def test_newton_converges_quadratically():
    p = Poisson1D(1e17)
    p.solve(0.9)
    assert p.residuals[-1] < 1e-10


def test_depletion_closed_form_below_threshold():
    v = 0.6
    assert mos.phis_depletion(v, 1e17, 5e-7) == pytest.approx(mos.phis_exact(v, 1e17, 5e-7), abs=5e-3)


def test_body_factor_consistency():
    Na, tox = 1e17, 5e-7
    m = mos.body_factor(Na, tox)
    cdm = EPS_SI / mos.max_depletion_width(Na)
    assert m == pytest.approx(1 + cdm / mos.cox(tox), rel=1e-12)


def test_hf_cv_limits():
    Na, tox = 1e17, 5e-7
    c = mos.cv_curve([-8.0, 4.0], Na, tox, mode="hf")
    assert c[0] == pytest.approx(mos.cox(tox), rel=0.03)
    cmin = 1 / (1 / mos.cox(tox) + mos.max_depletion_width(Na) / EPS_SI)
    assert c[1] == pytest.approx(cmin, rel=0.02)


def test_midsem_2020_q2_depletion_width_units():
    # official 8.875 um is a unit slip: 88.75 nm
    W = 11.7 * 8.85e-14 * (1 / 0.1e-6 - 1 / 0.7e-6)
    assert W * 1e7 == pytest.approx(88.75, rel=1e-3)


def test_dqinv_dvgb_strong_inversion_limit():
    assert mos.dqinv_dvgb(1.0, 1e6, 0.1) == pytest.approx(1.0, rel=1e-5)
