"""Tests of ``qespace_cft.operators``: the J matrices (CONV-0005) and the Stevens operators (CONV-0001).

The expected values come from the formulas of CONV-0005 written here. v1
(``qespace_cef.cefmatrices``) is imported only to compare: v2's matrices
must equal v1's bit for bit (ADR-0010).
"""

import math

import numpy as np
import pytest
from reference import mcphase

import qespace_cef.cefmatrices as v1
from qespace_cft.operators import J_m, J_p, J_x, J_y, J_z, StevensOperators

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
    dim = len(ms)
    expected = np.zeros((dim, dim))
    for i in range(dim - 1):
        m = ms[i + 1]
        expected[i, i + 1] = math.sqrt(J * (J + 1) - m * (m + 1))
    Jp = J_p(J)
    assert np.isrealobj(Jp)
    assert np.all(np.diag(Jp, 1) >= 0)
    assert _close(Jp, expected)
    assert np.count_nonzero(Jp[~np.eye(dim, k=1, dtype=bool)]) == 0


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_jminus_jx_jy(J):
    """CONV-0005: J- = J+^dagger, J_x = (J+ + J-)/2, J_y = (J+ - J-)/2i."""
    Jp = J_p(J)
    assert _close(J_m(J), Jp.conj().T)
    assert _close(J_x(J), (Jp + Jp.conj().T) / 2)
    assert _close(J_y(J), (Jp - Jp.conj().T) / 2j)


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_j_squared(J):
    """CONV-0005: J^2 = J_x^2 + J_y^2 + J_z^2 = J(J+1) 1, and [J^2, J_a] = 0 for a = x, y, z."""
    J2 = sum(Ja @ Ja for Ja in (J_x(J), J_y(J), J_z(J)))
    _assert_equal_on_scale(J2, J * (J + 1) * np.eye(int(2 * J + 1)), J)
    for Ja in (J_x(J), J_y(J), J_z(J)):
        _assert_equal_on_scale(_commutator(J2, Ja), np.zeros_like(J2), J)


# The Levi-Civita symbol, written out: +1 for cyclic (x, y, z), -1 for anticyclic.
AXES = "xyz"
LEVI_CIVITA = {
    ("x", "y", "z"): 1,
    ("y", "z", "x"): 1,
    ("z", "x", "y"): 1,
    ("x", "z", "y"): -1,
    ("z", "y", "x"): -1,
    ("y", "x", "z"): -1,
}
J_COMPONENT = {"x": J_x, "y": J_y, "z": J_z}


def _commutator(A, B):
    return A @ B - B @ A


def _assert_equal_on_scale(a, b, J):
    """a == b to 1e-12 of J(J+1), the scale of products of two J matrices (CLAUDE.md 5.6)."""
    assert np.abs(a - b).max() <= 1e-12 * max(J * (J + 1), 1.0)


@pytest.mark.parametrize("b", AXES)
@pytest.mark.parametrize("a", AXES)
@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_commutators(J, a, b):
    """CONV-0005, hbar = 1: [J_a, J_b] = i sum_c eps_abc J_c, for every ordered pair (a, b).

    a = b gives zero; the reversed pair gives the opposite sign.
    """
    expected = sum(1j * LEVI_CIVITA.get((a, b, c), 0) * J_COMPONENT[c](J) for c in AXES)
    commutator = _commutator(J_COMPONENT[a](J), J_COMPONENT[b](J))
    _assert_equal_on_scale(commutator, expected, J)


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0005_ladder_commutators(J):
    """CONV-0005: [J_z, J_+] = J_+, [J_z, J_-] = -J_-, [J_+, J_-] = 2 J_z."""
    Jz, Jp, Jm = J_z(J), J_p(J), J_m(J)
    _assert_equal_on_scale(_commutator(Jz, Jp), Jp, J)
    _assert_equal_on_scale(_commutator(Jz, Jm), -Jm, J)
    _assert_equal_on_scale(_commutator(Jp, Jm), 2 * Jz, J)


V1_NAMES = {J_x: v1.J_x, J_y: v1.J_y, J_z: v1.J_z, J_p: v1.J_plus, J_m: v1.J_minus}


@pytest.mark.parametrize("J", J_VALUES)
def test_j_matrices_equal_v1(J):
    """Each of the five J matrices equals v1's bit for bit, with its dtype (ADR-0010)."""
    for v2_func, v1_func in V1_NAMES.items():
        a, b = v2_func(J), v1_func(J)
        assert a.dtype == b.dtype and np.array_equal(a, b), v2_func.__name__


@pytest.mark.parametrize("J", [0.75, -0.5, 1.2, float("nan"), float("inf")])
@pytest.mark.parametrize("func", [J_x, J_y, J_z, J_p, J_m])
def test_j_matrices_reject_j_not_a_multiple_of_one_half(func, J):
    """J must be a non-negative multiple of 1/2."""
    with pytest.raises(ValueError):
        func(J)


# --- Stevens operators (CONV-0001) ----------------------------------------

# Every (l, m) with l = 0 ... 6 and m = -l ... l.
ALL_LM = [(l, m) for l in range(7) for m in range(-l, l + 1)]  # noqa: E741


def _v1_name(l, m):  # noqa: E741
    """v1's label of O_lm: '4m3' for (4, -3)."""
    return f"{l}{m}" if m >= 0 else f"{l}m{-m}"


@pytest.mark.parametrize("J", J_VALUES)
def test_conv_0001_operators(J):
    """CONV-0001: every even-rank O_lm equals the McPhase definition, signs included.

    The reference (tests/reference/mcphase.py) is built from the formulas and
    the polynomials copied into CONV-0001, for l = 2, 4, 6 and m = -l ... l.
    """
    mismatches = [
        lm for lm in mcphase.LM if not _close(StevensOperators(J)[lm], mcphase.stevens(J, *lm))
    ]
    assert mismatches == []


@pytest.mark.parametrize("J", J_VALUES)
def test_stevens_operators_equal_v1(J):
    """Every implemented operator equals v1's StevensBase bit for bit, dtype included (ADR-0010)."""
    ops = v1.StevensBase(J)
    different = []
    for l, m in ALL_LM:  # noqa: E741
        a, b = StevensOperators(J)[l, m], ops[_v1_name(l, m)]
        if not (a.dtype == b.dtype and np.array_equal(a, b)):
            different.append((l, m))
    assert different == []


@pytest.mark.parametrize("J", J_VALUES)
def test_stevens_operators_hermitian(J):
    """Every O_lm is Hermitian, real for m >= 0 and purely imaginary for m < 0."""
    for l, m in ALL_LM:  # noqa: E741
        op = StevensOperators(J)[l, m]
        assert np.allclose(op, op.conj().T, atol=1e-12 * max(np.abs(op).max(), 1.0))
        if m < 0:
            assert np.allclose(op.real, 0)
        else:
            assert np.allclose(np.imag(op), 0)


@pytest.mark.parametrize(
    "index", [[2, 0], 2, "20", (7, 0), (2,), (2, 0, 0), (2.0, 0), (True, 0), ([2], 0), None]
)
def test_stevens_operators_index_not_an_implemented_lm_raises_value_error(index):
    """Anything but an implemented pair of integers (l, m) raises ValueError, a list included."""
    with pytest.raises(ValueError):
        StevensOperators(2.5)[index]


@pytest.mark.parametrize(("l", "m"), [(7, 0), (2, 3), (2, -3), (-1, 0), (6, 7)])  # noqa: E741
def test_stevens_operators_reject_what_they_do_not_implement(l, m):  # noqa: E741
    with pytest.raises(ValueError):
        StevensOperators(2.5)[l, m]
    with pytest.raises(ValueError):
        StevensOperators(2.5).stack([(2, 0), (l, m)])


def test_stevens_operators_reject_bad_j():
    with pytest.raises(ValueError):
        StevensOperators(0.75)


def test_stevens_operators_are_read_only_and_built_once():
    """ops[l, m] is built once and read-only; writing it raises (ADR-0010)."""
    ops = StevensOperators(2.5)
    O20 = ops[2, 0]
    assert O20 is ops[2, 0] and O20 is ops[(2, 0)]
    with pytest.raises(ValueError):
        O20[0, 0] = 99.0
    assert np.array_equal(O20, np.diag([10.0, -2.0, -8.0, -8.0, -2.0, 10.0]))


def test_one_instance_per_J():
    """StevensOperators(J) is one object per J, shared by every caller (ADR-0010)."""
    assert StevensOperators(2.5) is StevensOperators(5 / 2)
    assert StevensOperators(2.5) is not StevensOperators(3.5)
    with pytest.raises(AttributeError):
        StevensOperators(2.5).J = 3.0


@pytest.mark.parametrize("J", [0.5, 2.5, 8.0])
def test_stack_is_the_operators_built_once_read_only(J):
    """stack(indices)[k] is ops[indices[k]], complex, built once per tuple, read-only."""
    ops = StevensOperators(J)
    indices = [(2, 0), (4, -3), (6, 6), (0, 0)]
    stack = ops.stack(indices)
    dim = int(2 * J + 1)
    assert stack.shape == (4, dim, dim) and stack.dtype == complex
    for k, index in enumerate(indices):
        assert np.array_equal(stack[k], ops[index])
    assert ops.stack(tuple(indices)) is stack
    with pytest.raises(ValueError):
        stack[0, 0, 0] = 1.0


def test_two_ions_of_the_same_J_share_one_stack():
    """Every Ion of the same J fills and uses the one instance's stack (ADR-0010).

    Reads the private cache: an Ion's use of the shared stack has no public trace.
    """
    import qespace_cft as cft

    indices = [(6, -5), (2, 1)]  # used by no other test, so the stack is new here
    ops = cft.StevensOperators(6.0)  # Tb3+
    assert tuple(indices) not in ops._stacks
    p = cft.CrystalFieldParameters(indices, [1e-4, 0.1])
    cft.Ion(cft.IonData("Tb"), p).hamiltonian
    stack = ops._stacks[tuple(indices)]
    cft.Ion(cft.IonData("Tb"), p.with_values([[2e-4, 0.2], [0.0, 0.3]])).hamiltonian
    assert ops._stacks[tuple(indices)] is stack and ops.stack(indices) is stack
