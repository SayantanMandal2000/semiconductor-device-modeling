"""Shared fixtures for the pmmd test suite."""
import pytest

from pmmd.constants import EPS0


@pytest.fixture
def cox_1nm_hfo2():
    """C_ox of 1 nm HfO2 with the exam-paper eps0 (F/cm^2)."""
    return 22 * 8.85e-14 / 1e-7


@pytest.fixture
def cox_2nm_sio2():
    return 3.9 * EPS0 / 2e-7
