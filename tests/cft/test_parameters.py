"""Tests of ``qespace_cft.CrystalFieldParameters`` and ``allowed``.

v1 (``qespace_cef``) is imported only to compare (ADR-0005).
"""

import warnings

import numpy as np
import pytest

import qespace_cef as v1
import qespace_cft as cft
from qespace_cft import tables
from qespace_cft.parameters import allowed

# Every even-rank (l, m), with test values in the given units.
EVEN_LM = [(l, m) for l in (0, 2, 4, 6) for m in range(-l, l + 1)]  # noqa: E741
TEST_VALUES = {lm: 0.37 * (k + 1) * (-1) ** k / 10 ** (lm[0] // 2) for k, lm in enumerate(EVEN_LM)}


def _v1_label(l, m):  # noqa: E741
    return f"B{l}{m}" if m >= 0 else f"B{l}m{-m}"


@pytest.mark.parametrize("units", ["meV", "K", "invcm"])
def test_values_in_meV_equal_v1(units):
    """All 28 even-rank parameters, given in meV, K or cm^-1, are stored in meV as v1's CEFpars, bit for bit."""
    p = cft.CrystalFieldParameters(TEST_VALUES, units=units)
    old = v1.CEFpars({_v1_label(*lm): v for lm, v in TEST_VALUES.items()}, units=units)
    assert len(p.values) == len(old.Bpars) == 28
    for (l, m), value in p.values.items():  # noqa: E741
        assert value.shape == () and float(value) == old.Bpars[_v1_label(l, m)]


def test_loop_shape_is_the_broadcast_of_the_values():
    """Arrays broadcast to the loop shape S_p (ADR-0007); each value keeps its own shape."""
    p = cft.CrystalFieldParameters({(2, 0): np.ones((3, 1)), (4, 4): np.arange(4.0), (6, 0): 1e-4})
    assert p.shape == (3, 4)
    assert [p.values[lm].shape for lm in [(2, 0), (4, 4), (6, 0)]] == [(3, 1), (4,), ()]
    assert cft.CrystalFieldParameters({}).shape == ()


def test_values_that_do_not_broadcast_raise():
    with pytest.raises(ValueError):
        cft.CrystalFieldParameters({(2, 0): np.ones(3), (4, 0): np.ones(4)})


def test_stored_values_do_not_follow_the_input():
    """A value array given by the caller is copied: changing it later changes nothing."""
    given = np.array([1.0, 2.0])
    p = cft.CrystalFieldParameters({(2, 0): given})
    given[0] = 99.0
    assert p.values[(2, 0)].tolist() == [1.0, 2.0]


@pytest.mark.parametrize("attribute", ["values", "shape", "notation", "point_group", "new"])
def test_attributes_cannot_be_assigned_or_deleted(attribute):
    """CrystalFieldParameters is immutable (ADR-0008)."""
    p = cft.CrystalFieldParameters({(2, 0): 1.0})
    with pytest.raises(AttributeError):
        setattr(p, attribute, 1.0)
    with pytest.raises(AttributeError):
        delattr(p, attribute)


def test_values_cannot_be_written():
    """The mapping and its arrays are read-only (ADR-0008)."""
    p = cft.CrystalFieldParameters({(2, 0): [1.0, 2.0], (4, 0): 0.1})
    with pytest.raises(TypeError):
        p.values[(2, 0)] = np.zeros(2)
    with pytest.raises(TypeError):
        p.values[(6, 0)] = 1.0
    with pytest.raises(ValueError):
        p.values[(2, 0)][0] = 0.0
    with pytest.raises(ValueError):
        p.values[(4, 0)][...] = 0.0
    assert p.values[(2, 0)].tolist() == [1.0, 2.0] and float(p.values[(4, 0)]) == 0.1


@pytest.mark.parametrize("notation", ["wybourne", "Stevens", "Lea"])
def test_other_notations_are_not_implemented(notation):
    """Stevens only (ADR-0008)."""
    with pytest.raises(NotImplementedError):
        cft.CrystalFieldParameters({(2, 0): 1.0}, notation=notation)


@pytest.mark.parametrize(
    "values",
    [
        {"B20": 1.0},
        {(2,): 1.0},
        {(2, 0, 0): 1.0},
        {(2.0, 0): 1.0},
        {(True, 0): 1.0},
        {(7, 0): 1.0},
        {(2, 3): 1.0},
        {(2, -3): 1.0},
        {(2, 0): np.nan},
        {(2, 0): [1.0, np.inf]},
    ],
)
def test_bad_keys_and_values_raise(values):
    """A key that isn't two integers, an (l, m) without operator, a non-finite value."""
    with pytest.raises(ValueError):
        cft.CrystalFieldParameters(values)


@pytest.mark.parametrize(
    ("units", "point_group"), [("eV", "C1"), ("cm-1", "C1"), ("meV", "Ci"), ("meV", "D5")]
)
def test_unknown_units_or_point_group_raise(units, point_group):
    with pytest.raises(ValueError):
        cft.CrystalFieldParameters({(2, 0): 1.0}, units=units, point_group=point_group)


@pytest.mark.parametrize("lm", [(1, 0), (3, -2), (5, 5)])
def test_odd_rank_warns(lm):
    """Odd ranks are accepted with a UserWarning, as v1 (Q12)."""
    with pytest.warns(UserWarning, match="odd rank"):
        p = cft.CrystalFieldParameters({lm: 0.1})
    assert float(p.values[lm]) == 0.1


def test_even_rank_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cft.CrystalFieldParameters(TEST_VALUES)


def _every_point_group_name():
    names = set()
    for row in tables._POINT_GROUPS:
        names |= set(row)
    return sorted(names, key=str)


@pytest.mark.parametrize("name", _every_point_group_name())
def test_allowed_and_point_group_equal_v1(name):
    """For every name v1 knows: allowed() equals v1's allowed_Bpars as (l, m), and the stored point group v1's."""
    expected = [
        (int(b[1]), -int(b[3:]) if b[2] == "m" else int(b[2:]))
        for b in v1.CEFpars.allowed_Bpars(name)
    ]
    assert allowed(name) == expected
    p = cft.CrystalFieldParameters({(2, 0): 1.0}, point_group=name)
    assert p.point_group == v1.CEFpars({"B20": 1.0}, pointGroup=name).symmetry["Sch"]


@pytest.mark.xfail(
    strict=True,
    reason="AUDIT_GPT H6: the table allows m = +-3 for C2, which a twofold axis along z "
    "forbids (only even m), and has no Ci; the crystallography symmetry API replaces it",
)
def test_allowed_c2_even_m_and_ci_known():
    assert all(m % 2 == 0 for _, m in allowed("C2"))
    allowed("Ci")


def test_allowed_rejects_unknown_point_group():
    with pytest.raises(ValueError):
        allowed("D5")
