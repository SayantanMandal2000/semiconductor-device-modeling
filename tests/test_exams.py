"""Every corrected examination answer recorded in errata/errata.yaml."""
from pathlib import Path

import numpy as np
import pytest
import yaml

from pmmd import scaling

ERRATA = yaml.safe_load((Path(__file__).parents[1] / "errata" / "errata.yaml").read_text())


def test_errata_register_is_complete():
    exams = [e for e in ERRATA if e["source"].startswith(("2020", "2021", "2022"))]
    assert len(exams) == 17
    for e in ERRATA:
        assert {"id", "source", "location", "issue", "correction"} <= set(e)


def test_2020_mid_q1a_fdsoi_thickness():
    w = np.sqrt(4 * 11.7 * 8.85e-14 * 0.35 / (1.6e-19 * 1e16))
    assert w * 1e7 == pytest.approx(301, abs=1)


def test_2020_end_q2b_gbw_scaling():
    f = scaling.generalised_scaling(5.0, 1.4)
    gain_rl, bw = 1.4, 1 / f["capacitance"]
    assert gain_rl * bw == pytest.approx(7.0)


def test_2020_end_q3b_pinchoff_charge_negative_for_official_answer():
    vov, m = 0.2, 1.0
    assert vov - m * (2 * vov / m) < 0         # official 2V_ov/m implies negative charge


def test_2021_end_q6c_fdsoi_body_factor():
    tox, tbox, tsi = 2e-7, 100e-7, 10e-7
    m_fd = 1 + tox / (tbox + tsi * 3.9 / 11.7)
    pf = 0.026 * np.log(1e19 / 1.45e10)
    wdm = np.sqrt(4 * 11.7 * 8.85e-14 * pf / (1.6e-19 * 1e19))
    m_b = 1 + 3 * tox / wdm
    assert (m_b - m_fd) / m_b * 100 == pytest.approx(32.6, abs=0.3)
    assert ((m_b - 1) - (m_fd - 1)) / (m_b - 1) * 100 == pytest.approx(96.2, abs=0.3)
