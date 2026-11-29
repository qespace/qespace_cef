"""Tests of ``qespace_cft.observables`` (ADR-0011, ADR-0012): ``boltzmann_population``.

v1 (``qespace_cef``) is imported only to compare (ADR-0005). v1's Zeeman term
has the opposite sign of CONV-0006 (AUDIT P21), so v2 in a field B is
compared with v1 at -B.
"""

import numpy as np
import pytest

import qespace_cef as v1
import qespace_cft as cft
from qespace_cef.observables import boltzman_population as v1_population
from qespace_cft.observables import _read_conditions

# (ion, parameters in meV as {(l, m): value}), test values, as in test_ion.py
CASES = [
    ("Ce", {(2, 0): 0.5, (4, 0): 0.01, (4, 4): 0.1}),
    ("Pr", {(4, 0): 0.01, (4, 4): 0.05, (6, 0): 1e-4, (6, 4): -21e-4}),
    ("Ho", {(2, 0): 0.1, (2, 2): 0.05, (4, 0): 1e-3, (4, 3): 2e-3, (6, 6): 1e-5}),
    ("Yb", {(2, 0): 0.4, (4, 0): 0.02, (4, 3): 0.1}),
]
FIELDS = [(0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.3, -0.5, 2.0)]  # T
TEMPERATURES = [0.5, 2.0, 10.0, 300.0]  # K


def _label(l, m):  # noqa: E741
    return f"B{l}{m}" if m >= 0 else f"B{l}m{-m}"


def _ion(name, pars, Bxyz=(0.0, 0.0, 0.0), n_sets=None):
    """One set, or n_sets sets: the parameters scaled by 0.5 ... 1.5."""
    values = list(pars.values())
    if n_sets is not None:
        values = np.outer(np.linspace(0.5, 1.5, n_sets), values)
    return cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(list(pars), values), Bxyz)


def _v1(name, pars, field):
    return v1.CEFion(
        v1.Ion(name), v1.CEFpars({_label(*lm): v for lm, v in pars.items()}), Hfield=list(field)
    )


# --- equal to v1 --------------------------------------------------------------------


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_equal_v1_in_each_field_and_temperature(name, pars):
    """3 fields as the Ion's rows, 4 temperatures as rows: each [N, M] equals v1's at -B.

    Tolerance config.rtol of the largest population (1): v1 uses its own k_B
    and v1's energies, equal to v2's to 1e-12 of their spread.
    """
    p = cft.boltzmann_population(_ion(name, pars, FIELDS), TEMPERATURES)
    n = int(2 * v1.Ion(name).J + 1)
    assert p.shape == (len(FIELDS), len(TEMPERATURES), n)
    for k, B in enumerate(FIELDS):
        old = _v1(name, pars, -np.asarray(B))
        for j, T in enumerate(TEMPERATURES):
            assert np.abs(p[k, j] - v1_population(old.energies, T)).max() <= cft.config.rtol


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_sums_to_one_and_follows_the_energies(name, pars):
    """N = 5 sets, M = 4 temperatures: sums to 1 along the states, falls with the energy."""
    ion = _ion(name, pars, n_sets=5)
    p = cft.boltzmann_population(ion, TEMPERATURES)
    assert np.allclose(p.sum(axis=-1), 1.0, rtol=0, atol=cft.config.rtol)
    assert np.all(np.diff(p, axis=-1) <= cft.config.rtol)  # energies ascending
    assert np.all(p >= 0)


def test_limits_of_temperature():
    """Ce3+ in a field, no degeneracy: T -> 0 fills the ground state; T -> inf all states equally."""
    ion = _ion(*CASES[0], (0.0, 0.0, 1.0))
    cold, hot = cft.boltzmann_population(ion, [1e-3, 1e12])
    assert cold[0] == pytest.approx(1.0, abs=1e-12) and hot == pytest.approx(np.full(6, 1 / 6))


def test_degenerate_states_share_the_population():
    """Kramers doublets in zero field: both states of a level have the same population."""
    p = cft.boltzmann_population(_ion(*CASES[0]), 10.0)
    assert np.allclose(p[0::2], p[1::2], rtol=0, atol=1e-12)


# --- shapes (ADR-0011, rule 4) -------------------------------------------------------------


def test_shapes_follow_the_form_of_the_input():
    """[N] + [M] + (2J+1,), Ho3+ (17 states): the axes follow the form, not the length."""
    name, pars = CASES[2]
    one, sets = _ion(name, pars), _ion(name, pars, n_sets=50)
    fields = _ion(name, pars, np.outer(np.linspace(0, 5, 30), [0.0, 0.0, 1.0]))
    T_rows = np.linspace(1, 300, 20)
    assert cft.boltzmann_population(one, 10.0).shape == (17,)
    assert cft.boltzmann_population(one, T_rows).shape == (20, 17)
    assert cft.boltzmann_population(one, [10.0]).shape == (1, 17)  # a list of one: a row axis
    assert cft.boltzmann_population(sets, 10.0).shape == (50, 17)
    assert cft.boltzmann_population(sets, T_rows).shape == (50, 20, 17)
    assert cft.boltzmann_population(fields, T_rows).shape == (30, 20, 17)
    assert cft.boltzmann_population(_ion(name, pars, [(0, 0, 1)]), 10.0).shape == (1, 17)


def test_rows_equal_single_calls():
    ion = _ion(*CASES[0], n_sets=2)
    p = cft.boltzmann_population(ion, TEMPERATURES)
    for j, T in enumerate(TEMPERATURES):
        assert np.array_equal(p[:, j], cft.boltzmann_population(ion, T))


def test_n_and_m_of_equal_length_are_not_paired():
    """N = M = 3 gives (3, 3, n), not (3, n): rows of a condition never pair with the axis N."""
    p = cft.boltzmann_population(_ion(*CASES[0], n_sets=3), [2.0, 5.0, 10.0])
    assert p.shape == (3, 3, 6)


# --- errors (ADR-0011, rule 5) -------------------------------------------------------------


@pytest.mark.parametrize(
    "temperature",
    [[[1.0, 2.0]], np.ones((2, 2)), np.nan, [1.0, np.inf], 0.0, -1.0, [5.0, 0.0], []],
)
def test_bad_temperature_raises(temperature):
    """Not one value or (M,), not finite, or not positive."""
    with pytest.raises(ValueError):
        cft.boltzmann_population(_ion(*CASES[0]), temperature)


def test_ion_must_be_an_ion():
    with pytest.raises(TypeError):
        cft.boltzmann_population("Ce", 10.0)


@pytest.mark.parametrize(("value", "core"), [(np.zeros(0), ()), (np.zeros((0, 3)), (3,)), ([], ())])
def test_a_condition_without_rows_raises(value, core):
    """No rows (length 0) is an error, not an empty result (ADR-0011, rule 5)."""
    with pytest.raises(ValueError, match="no rows"):
        _read_conditions(condition=(value, core))


def test_conditions_of_different_row_lengths_raise():
    """ADR-0011, rule 3: 3 temperature rows against 200 Q rows raise, never pair silently.

    boltzmann_population has one condition, so the rule is tested on the reader every
    observable uses.
    """
    with pytest.raises(ValueError, match="same length"):
        _read_conditions(temperature=([2.0, 5.0, 10.0], ()), Q=(np.zeros((200, 3)), (3,)))
    _, M, read = _read_conditions(temperature=(np.ones(200), ()), Q=(np.zeros((200, 3)), (3,)))
    assert M == 200 and read == {"temperature": "200 rows", "Q": "200 rows"}
    _, M, read = _read_conditions(temperature=(10.0, ()), Q=((0.0, 0.0, 1.0), (3,)))
    assert M is None and read == {"temperature": "one value", "Q": "one value"}
