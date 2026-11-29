"""Tests of ``qespace_cft.observables`` (ADR-0011, ADR-0012): the thermal observables.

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


# --- thermodynamics (ADR-0012, CONV-0003, CONV-0014) ---------------------------------------

# CODATA 2022 (NIST): k_B = 1.380649e-23 J/K exact, e = 1.602176634e-19 C exact,
# mu_B = 9.2740100657(29)e-24 J/T.
K_B = 1e3 * 1.380649e-23 / 1.602176634e-19  # meV/K
MU_B = 1e3 * 9.2740100657e-24 / 1.602176634e-19  # meV/T
NAMES = ["partition_function", "internal_energy", "free_energy", "entropy", "heat_capacity"]


def _thermo_close(a, b, scale):
    """Equal to 1e-12 of the scale (CLAUDE.md 5.6)."""
    return np.abs(np.asarray(a) - np.asarray(b)).max() <= 1e-12 * scale


def test_thermodynamics_is_a_named_tuple():
    t = cft.thermodynamics(_ion(*CASES[0]), 10.0)
    assert list(t._fields) == NAMES and type(t).__name__ == "Thermodynamics"
    assert t.entropy is t[3] and all(np.shape(x) == () for x in t)


@pytest.mark.parametrize("T", [0.5, 2.0, 10.0, 20.0])  # K
def test_two_level_limit(T):
    """Ce3+, B20 = 10 meV and 0.5 T: up to 20 K the ground doublet, split by the field,
    is a two-level system; the next doublet is 60 meV up, its weight checked below and
    allowed for in the tolerance. Schottky: S = ln(1 + e^-x) + x / (1 + e^x),
    C = x^2 e^x / (1 + e^x)^2, U = E_0 + Delta / (1 + e^x), x = Delta / k_B T."""
    ion = _ion("Ce", {(2, 0): 10.0}, (0.0, 0.0, 0.5))
    E = ion.energies
    delta, kT = E[1] - E[0], K_B * T
    assert np.exp(-(E[2] - E[0]) / kT) < 1e-5  # the third state is out of the game
    t = cft.thermodynamics(ion, T)
    x = delta / kT
    tolerance = 1e-12 + 10 * np.exp(-(E[2] - E[0]) / kT)  # the left-out states
    assert abs(t.entropy - (np.log1p(np.exp(-x)) + x / (1 + np.exp(x)))) <= tolerance
    assert abs(t.heat_capacity - x**2 * np.exp(x) / (1 + np.exp(x)) ** 2) <= tolerance
    U = E[0] + delta / (1 + np.exp(x))
    assert abs(t.internal_energy - U) <= tolerance * np.ptp(E)


@pytest.mark.parametrize("B", [0.0, 0.5, 5.0])  # T
@pytest.mark.parametrize("name", ["Ce", "Ho"])
def test_free_ion_limit(name, B):
    """The free ion in B along z: energies gJ muB B m, m = -J ... J (CONV-0006); Z, U, F,
    S and C from those energies written out here, to 1e-12."""
    ion = _ion(name, {}, (0.0, 0.0, B))
    J, gJ = ion.ion_data.J, ion.ion_data.gJ
    E = gJ * MU_B * B * np.arange(-J, J + 1)  # meV
    T = np.array([0.5, 5.0, 50.0, 500.0])
    kT = K_B * T[:, None]
    w = np.exp(-E / kT)
    Z = w.sum(-1)
    p = w / Z[:, None]
    U = (p * E).sum(-1)
    C = (p * (E - U[:, None]) ** 2).sum(-1) / (K_B * T) ** 2
    t = cft.thermodynamics(ion, T)
    assert np.allclose(t.partition_function, Z, rtol=1e-12, atol=0)
    assert _thermo_close(t.internal_energy, U, max(np.ptp(E), 1.0))
    assert _thermo_close(t.free_energy, -K_B * T * np.log(Z), max(np.ptp(E), 1.0) + K_B * T.max())
    assert _thermo_close(t.entropy, (U + K_B * T * np.log(Z)) / (K_B * T), np.log(2 * J + 1))
    assert _thermo_close(t.heat_capacity, C, 1.0)
    if B == 0.0:
        assert np.allclose(t.entropy, np.log(2 * J + 1), rtol=1e-12) and np.all(
            t.heat_capacity == 0
        )


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_entropy_from_the_ground_level_to_all_states(name, pars):
    """S -> ln g of the ground level (CONV-0015) as T -> 0, -> ln(2J+1) as T -> inf, in k_B."""
    ion = _ion(name, pars)
    g = ion.get_degeneracies()[0][1]
    S_cold, S_hot = cft.thermodynamics(ion, [1e-2, 1e9]).entropy
    assert S_cold == pytest.approx(np.log(g), abs=1e-9)
    assert S_hot == pytest.approx(np.log(2 * ion.ion_data.J + 1), abs=1e-9)


@pytest.mark.parametrize("Bxyz", [(0.0, 0.0, 0.0), (0.3, -0.5, 2.0)])
@pytest.mark.parametrize(("name", "pars"), CASES)
def test_free_energy_is_U_minus_TS(name, pars, Bxyz):
    t = cft.thermodynamics(_ion(name, pars, Bxyz), TEMPERATURES)
    kT = K_B * np.asarray(TEMPERATURES)
    assert _thermo_close(
        t.free_energy, t.internal_energy - kT * t.entropy, np.abs(t.free_energy).max()
    )


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_b00_moves_U_and_F_not_S_and_C(name, pars):
    """CONV-0014: B00 shifts U and F by B00; S, C and the populations do not change."""
    B00 = 2.5  # meV
    t0 = cft.thermodynamics(_ion(name, pars), TEMPERATURES)
    t1 = cft.thermodynamics(_ion(name, {**pars, (0, 0): B00}), TEMPERATURES)
    assert np.allclose(t1.internal_energy - t0.internal_energy, B00, rtol=0, atol=1e-12)
    assert np.allclose(t1.free_energy - t0.free_energy, B00, rtol=0, atol=1e-12)
    assert np.allclose(t1.entropy, t0.entropy, rtol=0, atol=1e-12)
    assert np.allclose(t1.heat_capacity, t0.heat_capacity, rtol=0, atol=1e-12)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_thermodynamics_equal_v1_at_minus_B(name, pars):
    """3 fields as rows, 4 temperatures as rows: each of the five equals v1's at -B, to
    config.rtol of its scale (v1 has its own k_B; P21 for the field)."""
    t = cft.thermodynamics(_ion(name, pars, FIELDS), TEMPERATURES)
    for k, B in enumerate(FIELDS):
        old = v1.thermodynamics(_v1(name, pars, -np.asarray(B)), np.asarray(TEMPERATURES))
        for name_, a, b in zip(NAMES, [x[k] for x in t], old):
            scale = np.abs(b).max() if name_ != "partition_function" else 1.0
            assert np.all(np.abs(a - b) <= cft.config.rtol * np.maximum(np.abs(b), scale)), name_


def test_thermodynamics_finite_for_a_large_spread_at_low_temperature():
    """Ho3+ with B20 = 10 meV, spread ~ 2 eV, at 0.1 K: U, F, S and C finite; Z leaves the
    float range (it is exp(+10^5)), as the docstring says."""
    ion = _ion("Ho", {(2, 0): 10.0})
    t = cft.thermodynamics(ion, [0.1, 1.0, 300.0])
    for x in t[1:]:
        assert np.all(np.isfinite(x))
    g = ion.get_degeneracies()[0][1]  # the singlet |0> for B20 > 0
    assert t.entropy[0] == pytest.approx(np.log(g), abs=1e-12)
    assert np.isinf(t.partition_function[0]) and np.isfinite(t.partition_function[2])


def test_thermodynamics_shapes():
    """[N] + [M] + (): ADR-0011, rule 4, for each of the five."""
    name, pars = CASES[2]
    cases = [
        (_ion(name, pars), 10.0, ()),
        (_ion(name, pars), [10.0], (1,)),
        (_ion(name, pars), np.linspace(1, 300, 20), (20,)),
        (_ion(name, pars, n_sets=50), 10.0, (50,)),
        (_ion(name, pars, n_sets=50), np.linspace(1, 300, 20), (50, 20)),
        (_ion(name, pars, np.zeros((30, 3))), np.linspace(1, 300, 20), (30, 20)),
    ]
    for ion, T, shape in cases:
        assert all(np.shape(x) == shape for x in cft.thermodynamics(ion, T))


@pytest.mark.parametrize("temperature", [0.0, -1.0, np.nan, [[1.0]], []])
def test_thermodynamics_bad_temperature_raises(temperature):
    with pytest.raises(ValueError):
        cft.thermodynamics(_ion(*CASES[0]), temperature)
    with pytest.raises(TypeError):
        cft.thermodynamics("Ce", 10.0)


# --- magnetization (CONV-0006) ------------------------------------------------------------


def _brillouin(J, x):
    """B_J(x) = (2J+1)/2J coth((2J+1)x/2J) - 1/2J coth(x/2J), written out here."""
    a, b = (2 * J + 1) / (2 * J), 1 / (2 * J)
    return a / np.tanh(a * x) - b / np.tanh(b * x)


@pytest.mark.parametrize("name", ["Ce", "Ho", "Yb"])
@pytest.mark.parametrize("B", [0.1, 1.0, 10.0])  # T
def test_conv_0006_free_ion_gives_the_brillouin_function(name, B):
    """Free ion, B along z: M_z = +gJ J B_J(gJ muB J B / k_B T) along B, M_x = M_y = 0.

    To 1e-12 against the sum over m of -gJ m p_m, the states m of energy gJ muB B m; to
    1e-8 against the closed form of B_J, which loses digits to cancellation at small x."""
    ion = _ion(name, {}, (0.0, 0.0, B))
    J, gJ = ion.ion_data.J, ion.ion_data.gJ
    T = np.array([0.5, 2.0, 10.0, 100.0])
    Mxyz = cft.magnetization(ion, T)
    m = np.arange(-J, J + 1)
    w = np.exp(-gJ * MU_B * B * m / (K_B * T[:, None]))
    by_sum = -gJ * (m * w).sum(-1) / w.sum(-1)
    assert np.allclose(Mxyz[:, 2], by_sum, rtol=1e-12, atol=0)
    expected = gJ * J * _brillouin(J, gJ * MU_B * J * B / (K_B * T))
    assert np.allclose(Mxyz[:, 2], expected, rtol=1e-8, atol=0)
    assert np.all(np.abs(Mxyz[:, :2]) <= 1e-12 * gJ * J)


@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_conv_0006_magnetization_along_a_large_field(name, pars):
    """At 1 K, M along B approaches gJ J (muB) as the field grows, and turns towards B."""
    direction = np.array([0.3, -0.5, 1.0]) / np.linalg.norm([0.3, -0.5, 1.0])
    fields = np.outer([10.0, 100.0, 1e3, 1e4, 1e5], direction)  # T; cubic Pr needs 1e5 T
    M = cft.magnetization(_ion(name, pars, fields), 1.0)
    target = cft.IonData(name).gJ * cft.IonData(name).J
    along = M @ direction
    deviation = np.abs(along - target) / target
    assert np.all(np.diff(deviation) < 0) and deviation[-1] < 1e-4 and along[0] > 0
    # Near saturation (from 1e3 T on here) the part across B falls as the crystal field
    # over the Zeeman energy, tenfold per decade of field.
    across = np.linalg.norm(M - np.outer(along, direction), axis=-1) / target
    assert np.all(across[3:] < 0.2 * across[2:-1]) and across[-1] < 2e-3


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_magnetization_equals_minus_v1_at_minus_B(name, pars):
    """3 fields as rows, 4 temperatures as rows: M = -(v1's at -B), to config.rtol of gJ J.

    v1's moment is +gJ <J> and its Zeeman term has the other sign (AUDIT P21)."""
    fields = [(0.0, 0.0, 0.1), (0.3, -0.5, 2.0), (5.0, 0.0, 0.0)]  # T
    ion = _ion(name, pars, fields)
    M = cft.magnetization(ion, TEMPERATURES)
    scale = ion.ion_data.gJ * ion.ion_data.J
    for k, B in enumerate(fields):
        for j, T in enumerate(TEMPERATURES):
            old = v1.magnetization(_v1(name, pars, (0.0, 0.0, 0.0)), T, -np.asarray(B))
            assert np.abs(M[k, j] + np.array(old)).max() <= cft.config.rtol * scale


@pytest.mark.parametrize("Bxyz", [(0.0, 0.0, 0.0), (0.3, -0.5, 2.0), (0.0, 4.0, 0.0)])
@pytest.mark.parametrize(("name", "pars"), CASES)
def test_magnetization_is_minus_dF_dB(name, pars, Bxyz):
    """muB M = -dF/dB by a central difference over 6 fields made with with_field (h = 1e-4 T)."""
    ion = _ion(name, pars, Bxyz)
    h = 1e-4  # T
    steps = np.vstack([np.eye(3) * h, -np.eye(3) * h])
    T = [2.0, 20.0]  # K
    F = cft.thermodynamics(ion.with_field(np.asarray(Bxyz) + steps), T).free_energy  # (6, 2)
    dF_dB = (F[:3] - F[3:]) / (2 * h)  # (3, 2): d/dB_b at each T, meV/T
    M = cft.magnetization(ion, T)  # (2, 3)
    scale = ion.ion_data.gJ * ion.ion_data.J
    assert np.allclose(MU_B * M, -dF_dB.T, rtol=0, atol=1e-6 * MU_B * scale)


def test_magnetization_shapes():
    """[N] + [M] + (3,) (ADR-0011, rules 4 and 6)."""
    name, pars = CASES[2]
    cases = [
        (_ion(name, pars), 10.0, (3,)),
        (_ion(name, pars), [10.0], (1, 3)),
        (_ion(name, pars, n_sets=50), np.linspace(1, 300, 20), (50, 20, 3)),
        (_ion(name, pars, np.zeros((30, 3))), 10.0, (30, 3)),
        (_ion(name, pars, np.zeros((30, 3))), np.linspace(1, 300, 20), (30, 20, 3)),
    ]
    for ion, T, shape in cases:
        assert cft.magnetization(ion, T).shape == shape


def test_magnetization_zero_at_zero_field():
    """Time reversal: no moment at B = 0, for a Kramers and a non-Kramers ion."""
    for name, pars in CASES:
        M = cft.magnetization(_ion(name, pars), TEMPERATURES)
        assert np.abs(M).max() <= 1e-12


@pytest.mark.parametrize("temperature", [0.0, -1.0, np.nan, [[1.0]], []])
def test_magnetization_bad_temperature_raises(temperature):
    with pytest.raises(ValueError):
        cft.magnetization(_ion(*CASES[0]), temperature)
    with pytest.raises(TypeError):
        cft.magnetization("Ce", 10.0)
