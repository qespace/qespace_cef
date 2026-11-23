"""Tests of ``qespace_cft.operators``: the J matrices (CONV-0005).

The expected values come from the formulas of CONV-0005 written here. v1
(``qespace_cef.cefmatrices``) is imported only to compare: v2's matrices
must equal v1's bit for bit (ADR-0005).
"""

import math

import numpy as np
import pytest

import qespace_cef.cefmatrices as v1
from qespace_cft.operators import J_m, J_p, J_x, J_y, J_z

# Total angular momenta J = 1/2 ... 8, covering the rare-earth ions.
J_VALUES = [float(J) for J in np.arange(1, 17) / 2]


def _close(a, b):
    """True if ``a`` equals ``b`` to 1e-10 of the largest element of ``a``."""
    return np.allclose(a, b, atol=np.max(np.abs(a)) * 1e-10)


def _m_values(J):
    """The m of the basis states, in the order of CONV-0005: J, J-1, ..., -J."""
    return [J - i for i in range(int(2 * J + 1))]


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_jz_diagonal(J):
    """CONV-0005: J_z = diag(J, J-1, ..., -J), so <J|J_z|J> = J for the first state."""
    Jz = J_z(J)
    assert Jz.shape == (int(2 * J + 1),) * 2
    assert Jz[0, 0] == J
    assert _close(Jz, np.diag(_m_values(J)))
    assert np.count_nonzero(Jz - np.diag(np.diag(Jz))) == 0


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_jplus_condon_shortley(J):
    """CONV-0005: <m+1|J+|m> = sqrt(J(J+1) - m(m+1)), real, non-negative, on the first superdiagonal.

    Row i is the state m_i = J - i, so <m+1|J+|m> sits in row i, column i+1,
    with m = m_{i+1}.
    """
    ms = _m_values(J)
    n = len(ms)
    expected = np.zeros((n, n))
    for i in range(n - 1):
        m = ms[i + 1]
        expected[i, i + 1] = math.sqrt(J * (J + 1) - m * (m + 1))
    Jp = J_p(J)
    assert np.isrealobj(Jp)
    assert np.all(np.diag(Jp, 1) >= 0)
    assert _close(Jp, expected)
    assert np.count_nonzero(Jp[~np.eye(n, k=1, dtype=bool)]) == 0


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_jminus_jx_jy(J):
    """CONV-0005: J- = J+^dagger, J_x = (J+ + J-)/2, J_y = (J+ - J-)/2i."""
    Jp = J_p(J)
    assert _close(J_m(J), Jp.conj().T)
    assert _close(J_x(J), (Jp + Jp.conj().T) / 2)
    assert _close(J_y(J), (Jp - Jp.conj().T) / 2j)


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_commutator_and_j_squared(J):
    """CONV-0005: [J_x, J_y] = i J_z and J_x^2 + J_y^2 + J_z^2 = J(J+1)."""
    Jx, Jy, Jz = J_x(J), J_y(J), J_z(J)
    assert _close(Jx @ Jy - Jy @ Jx, 1j * Jz)
    assert _close(Jx @ Jx + Jy @ Jy + Jz @ Jz, J * (J + 1) * np.eye(int(2 * J + 1)))


V1_NAMES = {J_x: v1.J_x, J_y: v1.J_y, J_z: v1.J_z, J_p: v1.J_plus, J_m: v1.J_minus}


@pytest.mark.parametrize("J", J_VALUES)
def test_j_matrices_equal_v1(J):
    """Each of the five J matrices equals v1's bit for bit, with its dtype (ADR-0005)."""
    for v2_func, v1_func in V1_NAMES.items():
        a, b = v2_func(J), v1_func(J)
        assert a.dtype == b.dtype and np.array_equal(a, b), v2_func.__name__


@pytest.mark.parametrize("J", [0.75, -0.5, 1.2, float("nan"), float("inf")])
@pytest.mark.parametrize("func", [J_x, J_y, J_z, J_p, J_m])
def test_j_matrices_reject_j_not_a_multiple_of_one_half(func, J):
    """J must be a non-negative multiple of 1/2."""
    with pytest.raises(ValueError):
        func(J)
