"""Tests of ``qespace_cft.IonData``: every ion equal to v1's ``Ion``, immutability.

v1 (``qespace_cef``) is imported only to compare (ADR-0005).
"""

import numpy as np
import pytest

import qespace_cef as v1
import qespace_cft as cft

IONS = ["Ce", "Pr", "Nd", "Sm", "Tb", "Dy", "Ho", "Er", "Tm", "Yb"]
QNORM = np.linspace(0.0, 12.0, 1201)  # 1/A, step 0.01


@pytest.mark.parametrize("name", IONS)
def test_ion_data_equals_v1(name):
    """J, gJ, alpha, beta, gamma and the coefficients equal v1's Ion, bit for bit."""
    ion, old = cft.IonData(name), v1.Ion(name)
    assert ion.name == name
    assert (ion.J, ion.gJ) == (old.J, old.gJ)
    assert (ion.alpha, ion.beta, ion.gamma) == (old.Alpha, old.Beta, old.Gamma)
    for key in ("j0", "j2"):
        assert ion.form_factor_coefficients[key].tolist() == old.mffCoefficients[key]


@pytest.mark.parametrize("name", IONS)
def test_form_factor_equals_v1(name):
    """F(|Q|) equals v1's mff bit for bit on |Q| = 0 ... 12 1/A (1201 points), and for a scalar."""
    ion, old = cft.IonData(name), v1.Ion(name)
    assert np.array_equal(ion.form_factor(QNORM), old.mff(QNORM))
    assert ion.form_factor(1.5) == old.mff(1.5)


def test_form_factor_keeps_the_shape():
    assert cft.IonData("Ho").form_factor(np.ones((2, 3))).shape == (2, 3)


@pytest.mark.parametrize("Qnorm", [-1.0, np.nan, [1.0, np.inf]])
def test_form_factor_rejects_negative_or_non_finite(Qnorm):
    with pytest.raises(ValueError):
        cft.IonData("Ce").form_factor(Qnorm)


@pytest.mark.parametrize("name", ["Gd", "Eu", "Ce3+", ""])
def test_unknown_ion_raises_value_error(name):
    with pytest.raises(ValueError):
        cft.IonData(name)


@pytest.mark.parametrize(
    "attribute", ["name", "J", "gJ", "alpha", "beta", "gamma", "form_factor_coefficients", "new"]
)
def test_attributes_cannot_be_assigned_or_deleted(attribute):
    """IonData is immutable (ADR-0008)."""
    ion = cft.IonData("Ce")
    with pytest.raises(AttributeError):
        setattr(ion, attribute, 1.0)
    with pytest.raises(AttributeError):
        delattr(ion, attribute)


@pytest.mark.parametrize("key", ["j0", "j2"])
def test_form_factor_coefficients_are_read_only(key):
    """The coefficient arrays are read-only, and the mapping cannot be changed (ADR-0008)."""
    ion = cft.IonData("Ce")
    with pytest.raises(ValueError):
        ion.form_factor_coefficients[key][0] = 0.0
    with pytest.raises(TypeError):
        ion.form_factor_coefficients[key] = np.zeros(7)
    assert ion.form_factor_coefficients[key][0] == v1.Ion("Ce").mffCoefficients[key][0]
