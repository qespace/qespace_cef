"""Tests of ``qespace_cft.constants`` against CODATA 2022 and v1.

The reference values are written here from CODATA 2022, read from NIST
(https://physics.nist.gov/cuu/Constants/index.html, "Source: 2022 CODATA"),
not imported from the module under test. v1 is imported only to compare.
"""

import pytest

import qespace_cef.constants as v1
from qespace_cft import constants as C

# CODATA 2022, SI units.
E_CHARGE = 1.602176634e-19  # C, exact (SI 2019)
PLANCK = 6.62607015e-34  # J s, exact (SI 2019)
LIGHT = 299792458.0  # m/s, exact (SI 2019)
BOLTZMANN = 1.380649e-23  # J/K, exact (SI 2019)
BOHR_MAGNETON = 9.2740100657e-24  # J/T, uncertainty 0.0000000029e-24
NEUTRON_MOMENT = -1.91304276  # mu_n / mu_N, uncertainty 0.00000045
ELECTRON_RADIUS = 2.8179403205e-15  # m, uncertainty 0.0000000013e-15
BARN = 1e-28  # m^2


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("mu_B", 1e3 * BOHR_MAGNETON / E_CHARGE),  # meV/T
        ("k_B", 1e3 * BOLTZMANN / E_CHARGE),  # meV/K
        ("invcm2meV", 1e3 * 100 * PLANCK * LIGHT / E_CHARGE),  # meV per cm^-1
        ("gamma_n", abs(NEUTRON_MOMENT)),
        ("r0", ELECTRON_RADIUS),  # m
        ("gamma_r0_sq", (NEUTRON_MOMENT * ELECTRON_RADIUS) ** 2 / BARN),  # barn
    ],
)
def test_constants_from_codata_2022(name, expected):
    """Each constant follows from CODATA 2022, to rounding."""
    assert getattr(C, name) == pytest.approx(expected, rel=1e-15, abs=0)


@pytest.mark.parametrize(
    ("name", "v1_name"),
    [
        ("mu_B", "uB"),
        ("k_B", "K2meV"),
        ("invcm2meV", "invcm2meV"),
        ("gamma_n", "gamma_n"),
        ("r0", "r0"),
        ("gamma_r0_sq", "gamma_r0_sq"),
    ],
)
def test_constants_equal_v1(name, v1_name):
    """Every constant equals v1's, bit for bit (ADR-0005: v2 is checked against v1)."""
    assert getattr(C, name) == getattr(v1, v1_name)


def test_public_names():
    """The public names of ADR-0006; the SI values are private (rule 9)."""
    assert C.__all__ == ["mu_B", "k_B", "invcm2meV", "gamma_n", "r0", "gamma_r0_sq"]
    assert all(
        name.startswith("_") or name in C.__all__ for name in vars(C) if not name.startswith("__")
    )
