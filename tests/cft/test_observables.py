"""Tests of ``qespace_cft.observables`` (ADR-0011, ADR-0012): ``energies_in_field``.

v1 (``qespace_cef``) is imported only to compare (ADR-0005). v1's Zeeman term
has the opposite sign of CONV-0006 (AUDIT P21), so v2 in a field B is
compared with v1 at -B. These are the tests of the Ion in a field that moved
here when the field left the Ion (ADR-0010).
"""

import numpy as np
import pytest

import qespace_cef as v1
import qespace_cft as cft
from qespace_cft.observables import _read_conditions

# (ion, parameters in meV as {(l, m): value}), test values, as in test_ion.py
CASES = [
    ("Ce", {(2, 0): 0.5, (4, 0): 0.01, (4, 4): 0.1}),
    (
        "Ce",
        {
            (2, 0): 0.3,
            (2, 2): -0.1,
            (4, 0): 0.01,
            (4, -3): 0.02,
            (4, 4): 0.03,
            (6, 0): 1e-4,
            (6, -6): 2e-4,
        },
    ),
    ("Pr", {(4, 0): 0.01, (4, 4): 0.05, (6, 0): 1e-4, (6, 4): -21e-4}),
    ("Ho", {(2, 0): 0.1, (2, 2): 0.05, (4, 0): 1e-3, (4, 3): 2e-3, (6, 6): 1e-5}),
    ("Er", {(2, 0): -0.02, (2, 2): 0.01, (4, 0): 1e-4, (4, 3): 3e-4, (6, 6): 1e-6}),
    ("Yb", {(2, 0): 0.4, (4, 0): 0.02, (4, 3): 0.1}),
]
FIELDS = [(0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.3, -0.5, 2.0), (5.0, 0.0, 0.0)]  # T

# CODATA 2022 (NIST): mu_B = 9.2740100657(29)e-24 J/T, e = 1.602176634e-19 C exact.
MU_B = 1e3 * 9.2740100657e-24 / 1.602176634e-19  # meV/T


def _label(l, m):  # noqa: E741
    return f"B{l}{m}" if m >= 0 else f"B{l}m{-m}"


def _ion(name, pars, n_sets=None):
    """One set, or n_sets sets: the parameters scaled by 0.5 ... 1.5."""
    values = list(pars.values())
    if n_sets is not None:
        values = np.outer(np.linspace(0.5, 1.5, n_sets), values)
    return cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(list(pars), values))


def _v1(name, pars, field):
    return v1.CEFion(
        v1.Ion(name), v1.CEFpars({_label(*lm): v for lm, v in pars.items()}), Hfield=list(field)
    )


def _close(E, E_ref):
    return np.abs(E - E_ref).max() <= 1e-12 * max(np.ptp(E_ref), 1.0)


# --- equal to v1 --------------------------------------------------------------------


@pytest.mark.parametrize("Bxyz", FIELDS)
@pytest.mark.parametrize(("name", "pars"), CASES)
def test_energies_in_field_equal_v1_at_minus_B(name, pars, Bxyz):
    """One field: the energies equal v1's at -B (P21), to 1e-12 of the spread."""
    E = cft.energies_in_field(_ion(name, pars), Bxyz)
    assert _close(E, _v1(name, pars, -np.asarray(Bxyz)).energies)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_rows_and_sets_equal_v1(name, pars):
    """N = 3 sets and the 4 fields as rows: each [set, row] equals v1's at -B."""
    E = cft.energies_in_field(_ion(name, pars, n_sets=3), FIELDS)
    n = int(2 * v1.Ion(name).J + 1)
    assert E.shape == (3, len(FIELDS), n)
    for k, f in enumerate(np.linspace(0.5, 1.5, 3)):
        scaled = {lm: v * f for lm, v in pars.items()}
        for j, B in enumerate(FIELDS):
            assert _close(E[k, j], _v1(name, scaled, -np.asarray(B)).energies)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_zero_field_equals_the_ion(name, pars):
    ion = _ion(name, pars)
    assert _close(cft.energies_in_field(ion, (0.0, 0.0, 0.0)), ion.energies)


# --- CONV-0006 and CONV-0014 in a field -------------------------------------------------


@pytest.mark.parametrize("name", ["Ce", "Ho", "Yb"])
@pytest.mark.parametrize("B", [0.5, 3.0])  # T
def test_conv_0014_and_0006_free_ion_in_a_field(name, B):
    """Free ion, B along z: E_0 = -gJ muB J B, the ground state the one with the moment along B."""
    ion = _ion(name, {})
    J, gJ = ion.ion_data.J, ion.ion_data.gJ
    E = cft.energies_in_field(ion, (0.0, 0.0, B))
    assert E[0] == pytest.approx(-gJ * MU_B * J * B, rel=1e-12)
    assert E[-1] == pytest.approx(+gJ * MU_B * J * B, rel=1e-12)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_conv_0006_first_order_splitting(name, pars):
    """Hellmann-Feynman to first order: a small B along z shifts the states of each level by
    gJ muB times the eigenvalues of J_z inside the level (CONV-0006 sign)."""
    ion = _ion(name, pars)
    E = ion.energies
    gaps = np.diff(E)
    breaks = np.flatnonzero(gaps > 1e-9 * max(np.ptp(E), 1.0)) + 1
    # B small against the smallest gap between levels (Ho3+ here has a pair 1.1e-4 meV
    # apart), so that the second-order shift is 1e-3 of the first.
    scale = ion.ion_data.gJ * MU_B * ion.ion_data.J  # meV/T
    B = 1e-3 * gaps[breaks - 1].min() / scale  # T
    shift = (cft.energies_in_field(ion, (0.0, 0.0, B)) - E) / B
    for s in np.split(np.arange(len(E)), breaks):
        Jz_level = ion.Jxyz[2][np.ix_(s, s)]
        expected = np.sort(ion.ion_data.gJ * MU_B * np.linalg.eigvalsh(Jz_level))
        assert np.allclose(shift[s], expected, rtol=0, atol=1e-2 * scale)


@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_conv_0006_moment_along_a_large_field(name, pars):
    """The ground-state moment along B, -dE_0/dB / muB, approaches gJ J as the field grows."""
    direction = np.array([0.3, -0.5, 1.0]) / np.linalg.norm([0.3, -0.5, 1.0])
    ion = _ion(name, pars)
    along = []
    for B in [10.0, 100.0, 1e3, 1e4, 1e5]:  # T; cubic Pr needs 1e5 T for 1e-4
        h = 1e-6 * B
        E = cft.energies_in_field(ion, [(B + h) * direction, (B - h) * direction])
        along.append(-(E[0, 0] - E[1, 0]) / (2 * h) / MU_B)
    target = ion.ion_data.gJ * ion.ion_data.J
    deviation = np.abs(np.array(along) - target) / target
    assert np.all(np.diff(deviation) < 0) and deviation[-1] < 1e-4 and along[0] > 0


# --- shapes (ADR-0011) -------------------------------------------------------------------


def test_shapes_follow_the_form_of_the_input():
    """[N] + [M] + (2J+1,): one set and one field give (17,), as ADR-0011's examples for Ho3+."""
    pars = CASES[3][1]
    one, many = _ion("Ho", pars), _ion("Ho", pars, n_sets=50)
    B_one, B_rows = (0.0, 0.0, 1.0), np.outer(np.linspace(0, 5, 30), [0.0, 0.0, 1.0])
    assert cft.energies_in_field(one, B_one).shape == (17,)
    assert cft.energies_in_field(one, B_rows).shape == (30, 17)
    assert cft.energies_in_field(many, B_one).shape == (50, 17)
    assert cft.energies_in_field(many, B_rows).shape == (50, 30, 17)
    assert cft.energies_in_field(one, [B_one]).shape == (1, 17)  # a list of one value: a row axis


def test_rows_equal_single_calls():
    ion = _ion("Ce", CASES[1][1], n_sets=2)
    E = cft.energies_in_field(ion, FIELDS)
    for j, B in enumerate(FIELDS):
        assert np.array_equal(E[:, j], cft.energies_in_field(ion, B))


# --- errors -------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "Bxyz",
    [1.0, [1.0, 0.0], [[1.0, 0.0]], np.zeros((2, 2, 3)), [0.0, np.nan, 0.0], [[np.inf, 0, 0]]],
)
def test_bad_field_raises(Bxyz):
    """Not (3,) or (M, 3), or not finite (ADR-0011, rule 5)."""
    with pytest.raises(ValueError):
        cft.energies_in_field(_ion(*CASES[0]), Bxyz)


def test_ion_must_be_an_ion():
    with pytest.raises(TypeError):
        cft.energies_in_field("Ce", (0.0, 0.0, 1.0))


def test_conditions_of_different_row_lengths_raise():
    """ADR-0011, rule 3: 3 temperature rows against 200 field rows raise, never pair silently.

    energies_in_field has one condition, so the rule is tested on the reader every
    observable uses.
    """
    with pytest.raises(ValueError, match="same length"):
        _read_conditions(temperature=([2.0, 5.0, 10.0], ()), Bxyz=(np.zeros((200, 3)), (3,)))
    _, M, read = _read_conditions(temperature=(np.ones(200), ()), Bxyz=(np.zeros((200, 3)), (3,)))
    assert M == 200 and read == {"temperature": "200 rows", "Bxyz": "200 rows"}
    _, M, read = _read_conditions(temperature=(10.0, ()), Bxyz=((0.0, 0.0, 1.0), (3,)))
    assert M is None and read == {"temperature": "one value", "Bxyz": "one value"}
