"""Tests of ``qespace_cft.Ion``.

v1 (``qespace_cef``) is imported only to compare (ADR-0005). v1's Zeeman term
has the opposite sign of CONV-0006 (AUDIT P21), so v2 in a field B is
compared with v1 at -B.
"""

import numpy as np
import pytest

import qespace_cef as v1
import qespace_cft as cft

# (ion, parameters in meV as {(l, m): value}), test values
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


def _label(l, m):  # noqa: E741
    return f"B{l}{m}" if m >= 0 else f"B{l}m{-m}"


def _table(pars):
    """{(l, m): value} as CrystalFieldParameters: one set, or N sets if a value is an array (N,)."""
    indices = list(pars)
    columns = [np.ravel(v) for v in pars.values()]
    if all(c.size == 1 for c in columns):
        return cft.CrystalFieldParameters(indices, [float(c[0]) for c in columns])
    n = max(c.size for c in columns)
    return cft.CrystalFieldParameters(
        indices, np.column_stack([np.broadcast_to(c, (n,)) for c in columns])
    )


def _ion(name, pars, Bxyz=(0.0, 0.0, 0.0)):
    return cft.Ion(cft.IonData(name), _table(pars), Bxyz)


def _v1(name, pars, field=(0.0, 0.0, 0.0)):
    return v1.CEFion(
        v1.Ion(name), v1.CEFpars({_label(*lm): v for lm, v in pars.items()}), Hfield=list(field)
    )


# --- the Hamiltonian --------------------------------------------------------


@pytest.mark.parametrize("Bxyz", FIELDS)
@pytest.mark.parametrize(("name", "pars"), CASES)
def test_hamiltonian_equals_v1_at_minus_B(name, pars, Bxyz):
    """H(B) equals v1's H(-B): the same CEF, the Zeeman sign of CONV-0006 (P21); in zero field equal.

    To 1e-14 of the largest element; measured: at most a few ulp.
    """
    H = _ion(name, pars, Bxyz).hamiltonian
    H_v1 = _v1(name, pars, -np.asarray(Bxyz)).hamiltonian
    assert H.shape == H_v1.shape
    assert np.abs(H - H_v1).max() <= 1e-14 * np.abs(H_v1).max()


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_hamiltonian_hermitian(name, pars):
    H = _ion(name, pars, (0.3, -0.5, 2.0)).hamiltonian
    assert np.allclose(H, H.conj().T, rtol=0, atol=1e-14 * np.abs(H).max())


def _grid():
    """3 parameter sets and fields of loop shape (4, 1): S = (4, 3), point [j, i]."""
    B20 = np.array([0.3, 0.5, -0.2])  # meV
    pars = {(2, 0): B20, (4, 0): 0.01, (4, 4): np.array([0.05, 0.1, 0.0]), (6, 6): 1e-4}
    fields = np.array(FIELDS)[:, None, :]  # (4, 1, 3)
    return pars, fields


def test_grid_shape():
    pars, fields = _grid()
    ion = _ion("Ce", pars, fields)
    assert ion.shape == (4, 3) and ion.hamiltonian.shape == (4, 3, 6, 6)


def _point(pars, fields, i, j):
    """Set i in field j of the grid, which the grid holds at [j, i]."""
    return {lm: np.broadcast_to(v, (3,))[i] for lm, v in pars.items()}, fields[j, 0]


def test_grid_hamiltonian_equals_loop():
    """A grid equals a loop over its single points, bit for bit (ADR-0007)."""
    pars, fields = _grid()
    H = _ion("Ce", pars, fields).hamiltonian
    for i in range(3):
        for j in range(4):
            assert np.array_equal(H[j, i], _ion("Ce", *_point(pars, fields, i, j)).hamiltonian)


# --- inputs and immutability -------------------------------------------------


@pytest.mark.parametrize("wrong", ["ion_data", "parameters"])
def test_wrong_input_types_raise(wrong):
    """ion_data must be an IonData, parameters a CrystalFieldParameters."""
    args = {
        "ion_data": cft.IonData("Ce"),
        "parameters": cft.CrystalFieldParameters([(2, 0)], [1.0]),
    }
    args[wrong] = "Ce" if wrong == "ion_data" else {(2, 0): 1.0}
    with pytest.raises(TypeError):
        cft.Ion(**args)


@pytest.mark.parametrize(
    "Bxyz", [1.0, [1.0, 0.0], [[0.0, 0.0]], [0.0, np.nan, 0.0], [np.inf, 0, 0], np.zeros((5, 3))]
)
def test_bad_field_raises(Bxyz):
    """A field needs 3 finite components on its last axis and a loop shape that broadcasts."""
    pars = cft.CrystalFieldParameters([(2, 0)], np.ones((4, 1)))  # 4 sets
    with pytest.raises(ValueError):
        cft.Ion(cft.IonData("Ce"), pars, Bxyz)


@pytest.mark.parametrize(
    "attribute", ["ion_data", "parameters", "Bxyz", "shape", "hamiltonian", "new"]
)
def test_ion_is_immutable(attribute):
    ion = _ion(*CASES[0], (0.0, 0.0, 1.0))
    with pytest.raises(AttributeError):
        setattr(ion, attribute, 1.0)
    with pytest.raises(AttributeError):
        delattr(ion, attribute)


def test_arrays_are_read_only():
    """Bxyz and the Hamiltonian cannot be written; a later change of the caller's field changes nothing."""
    field = np.array([0.0, 0.0, 1.0])
    ion = _ion(*CASES[0], field)
    field[2] = 99.0
    assert ion.Bxyz.tolist() == [0.0, 0.0, 1.0]
    for array in (ion.Bxyz, ion.hamiltonian):
        with pytest.raises(ValueError):
            array[...] = 0.0


# --- the eigensystem ----------------------------------------------------------

# CODATA 2022 (NIST): mu_B = 9.2740100657(29)e-24 J/T, e = 1.602176634e-19 C exact.
MU_B = 1e3 * 9.2740100657e-24 / 1.602176634e-19  # meV/T


def _level_slices(E):
    """Levels of ascending energies E, split where a gap exceeds 1e-9 of the spread (test's own rule)."""
    breaks = np.flatnonzero(np.diff(E) > 1e-9 * max(E[-1] - E[0], 1.0)) + 1
    bounds = [0, *breaks.tolist(), len(E)]
    return [slice(a, b) for a, b in zip(bounds[:-1], bounds[1:])]


@pytest.mark.parametrize("Bxyz", FIELDS)
@pytest.mark.parametrize(("name", "pars"), CASES)
def test_energies_and_projectors_equal_v1(name, pars, Bxyz):
    """Energies equal v1's at -B to 1e-12 of the spread; the projector on each level equals v1's.

    v1's eigenvectors are rows (review M1), so its projector is V[s].T V[s]*; v2's
    columns give U[:, s] U[:, s]^dagger. Projectors to 1e-9.
    """
    ion, old = _ion(name, pars, Bxyz), _v1(name, pars, -np.asarray(Bxyz))
    E = ion.energies
    scale = max(E[-1] - E[0], 1.0)
    assert np.abs(E - old.energies).max() <= 1e-12 * scale
    for s in _level_slices(E):
        P = ion.eigenvectors[:, s] @ ion.eigenvectors[:, s].conj().T
        P_v1 = old.eigenvectors[s].T @ old.eigenvectors[s].conj()
        assert np.abs(P - P_v1).max() <= 1e-9


@pytest.mark.parametrize("B00", [0.0, 2.5])  # meV
@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_conv_0014_energies_average_to_B00(name, pars, B00):
    """The energies are the eigenvalues of H, not shifted: their mean is B00, in every field."""
    ion = _ion(name, {**pars, (0, 0): B00}, (0.3, -0.5, 2.0))
    assert np.mean(ion.energies) == pytest.approx(B00, abs=1e-12 * max(np.ptp(ion.energies), 1.0))


def test_conv_0014_excitation_energies():
    """excitation_energies[..., i, f] = E_f - E_i: zero diagonal, antisymmetric."""
    pars, fields = _grid()
    ion = _ion("Ce", pars, fields)
    eps, E = ion.excitation_energies, ion.energies
    assert eps.shape == (4, 3, 6, 6)
    i, f = 1, 4
    assert np.array_equal(eps[..., i, f], E[..., f] - E[..., i])
    assert np.array_equal(eps, -np.swapaxes(eps, -1, -2))
    assert np.all(np.diagonal(eps, axis1=-2, axis2=-1) == 0)


@pytest.mark.parametrize("name", ["Ce", "Ho", "Yb"])
@pytest.mark.parametrize("B", [0.5, 3.0])  # T
def test_conv_0014_and_0006_free_ion_in_a_field(name, B):
    """Free ion, B along z: E_0 = -gJ muB J B (CONV-0014), its ground state has <J_z> = -J (CONV-0006)."""
    ion = _ion(name, {}, (0.0, 0.0, B))
    J, gJ = ion.ion_data.J, ion.ion_data.gJ
    assert ion.energies[0] == pytest.approx(-gJ * MU_B * J * B, rel=1e-12)
    assert ion.Jxyz[2, 0, 0].real == pytest.approx(-J, rel=1e-12)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_hellmann_feynman(name, pars):
    """dE_n/dB_z = gJ muB <n|J_z|n> for the non-degenerate states in a field (CONV-0006 sign)."""
    B, h = np.array([0.3, -0.5, 2.0]), 1e-5  # T
    ion = _ion(name, pars, B)
    dE = (_ion(name, pars, B + [0, 0, h]).energies - _ion(name, pars, B - [0, 0, h]).energies) / (
        2 * h
    )
    expected = ion.ion_data.gJ * MU_B * np.diagonal(ion.Jxyz[2]).real
    assert np.allclose(dE, expected, rtol=0, atol=1e-6 * np.abs(expected).max())


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_conv_0002_eigenvectors_are_columns(name, pars):
    """U^dagger H U = diag(energies); an operator to the eigenbasis and back: U (U^dagger J U) U^dagger = J."""
    ion = _ion(name, pars, (0.3, -0.5, 2.0))
    U, H = ion.eigenvectors, ion.hamiltonian
    scale = max(np.ptp(ion.energies), 1.0)
    assert np.abs(U.conj().T @ H @ U - np.diag(ion.energies)).max() <= 1e-12 * scale
    J = ion.ion_data.J
    J_free = np.array([cft.operators.J_x(J), cft.operators.J_y(J), cft.operators.J_z(J)])
    assert np.abs(U @ ion.Jxyz @ U.conj().T - J_free).max() <= 1e-12 * max(J, 1.0)


def test_grid_eigensystem_equals_loop():
    """On a grid of S = (3, 4): energies, Jxyz diagonals and level projectors equal a loop over the points."""
    pars, fields = _grid()
    ion = _ion("Ce", pars, fields)
    assert ion.energies.shape == (4, 3, 6) and ion.eigenvectors.shape == (4, 3, 6, 6)
    assert ion.Jxyz.shape == (4, 3, 3, 6, 6)
    for i in range(3):
        for j in range(4):
            point = _ion("Ce", *_point(pars, fields, i, j))
            E = point.energies
            assert np.abs(ion.energies[j, i] - E).max() <= 1e-12 * max(np.ptp(E), 1.0)
            for s in _level_slices(E):
                P = ion.eigenvectors[j, i][:, s] @ ion.eigenvectors[j, i][:, s].conj().T
                P_point = point.eigenvectors[:, s] @ point.eigenvectors[:, s].conj().T
                assert np.abs(P - P_point).max() <= 1e-9
                # the trace of J over a level is basis independent
                tr = np.trace(ion.Jxyz[j, i][:, s, s], axis1=-2, axis2=-1)
                assert np.allclose(
                    tr, np.trace(point.Jxyz[:, s, s], axis1=-2, axis2=-1), atol=1e-10
                )


def test_eigensystem_read_only():
    ion = _ion(*CASES[0], (0.0, 0.0, 1.0))
    for array in (ion.energies, ion.eigenvectors, ion.excitation_energies, ion.Jxyz):
        with pytest.raises(ValueError):
            array[...] = 0


def test_eigensystem_cached():
    """A second read returns the same cached array object."""
    ion = _ion(*CASES[0], (0.0, 0.0, 1.0))
    assert (
        ion.energies is ion.energies and ion.Jxyz is ion.Jxyz and ion.hamiltonian is ion.hamiltonian
    )


def test_jxyz_is_built_only_when_read():
    """Reading energies does not build Jxyz (ADR-0005), observed by memory, without private names.

    Ho3+ on 2000 points: Jxyz takes 2000 x 3 x 17^2 x 16 B = 27.7 MB, H and the
    eigenvectors 9.2 MB each. Reading energies keeps H, U and E (about 18.5 MB),
    less than one Jxyz; reading Jxyz then keeps at least one Jxyz more.
    """
    import tracemalloc

    pars = {(2, 0): np.linspace(-0.2, 0.2, 2000), (4, 0): 1e-3, (6, 6): 1e-5}
    ion = _ion("Ho", pars)
    jxyz_bytes = 2000 * 3 * 17**2 * 16
    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        ion.energies
        after_energies = tracemalloc.get_traced_memory()[0]
        ion.Jxyz
        after_jxyz = tracemalloc.get_traced_memory()[0]
    finally:
        tracemalloc.stop()
    assert after_energies - before < jxyz_bytes
    assert after_jxyz - after_energies >= jxyz_bytes


# --- moments and levels ---------------------------------------------------------


@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_conv_0006_moment_along_a_large_field(name, pars):
    """The ground-state moment along B approaches gJ J (muB) as the field grows (CONV-0006).

    The moment is -gJ <J>, along B, not against it.
    """
    direction = np.array([0.3, -0.5, 1.0]) / np.linalg.norm([0.3, -0.5, 1.0])
    along = []
    for B in [10.0, 100.0, 1e3, 1e4, 1e5]:  # T; cubic Pr needs 1e5 T for 1e-4
        ion = _ion(name, pars, B * direction)
        along.append(ion.magnetic_moment[0] @ direction)
    target = ion.ion_data.gJ * ion.ion_data.J
    deviation = np.abs(np.array(along) - target) / target
    assert np.all(np.diff(deviation) < 0) and deviation[-1] < 1e-4 and along[0] > 0


@pytest.mark.parametrize("Bxyz", FIELDS)
@pytest.mark.parametrize(("name", "pars"), CASES)
def test_level_moments_and_degeneracies_equal_v1(name, pars, Bxyz):
    """Per level, the summed moment is minus v1's at -B (v1's moment +gJ<J>, P21); levels equal v1's."""
    ion, old = _ion(name, pars, Bxyz), _v1(name, pars, -np.asarray(Bxyz))
    levels = ion.get_degeneracies()
    assert [d for _, d in levels] == [d for _, d in old.get_degeneracies()]
    assert np.allclose(
        [e for e, _ in levels],
        [e for e, _ in old.get_degeneracies()],
        rtol=0,
        atol=1e-12 * max(np.ptp(ion.energies), 1),
    )
    start = 0
    for _, d in levels:
        s = slice(start, start + d)
        assert np.allclose(ion.magnetic_moment[s].sum(0), -old.magnetic_moment[s].sum(0), atol=1e-9)
        start += d


def test_basis_labels_equal_v1():
    for name in ["Ce", "Pr", "Ho"]:
        assert (
            list(_ion(name, {}).basis_labels) == v1.CEFion(v1.Ion(name), v1.CEFpars({})).freeionkets
        )


def test_get_degeneracies_on_a_grid_raises():
    pars, fields = _grid()
    with pytest.raises(ValueError):
        _ion("Ce", pars, fields).get_degeneracies()


KRAMERS_IONS = ["Ce", "Nd", "Sm", "Dy", "Er", "Yb"]
CEF_SCALE = {2: 0.5, 4: 0.01, 6: 1e-4}  # meV, test values


def _random_low_symmetry(rng):
    """Every B_lm of rank 2, 4, 6, random: no symmetry left but time reversal."""
    return {(r, m): CEF_SCALE[r] * rng.normal() for r in (2, 4, 6) for m in range(-r, r + 1)}


def test_conv_0015_kramers_doublets_are_one_level():
    """In 60 low-symmetry Hamiltonians of Kramers ions every level is one exact doublet."""
    rng = np.random.default_rng(15)
    for k in range(60):
        ion = _ion(KRAMERS_IONS[k % len(KRAMERS_IONS)], _random_low_symmetry(rng))
        assert [d for _, d in ion.get_degeneracies()] == [2] * (len(ion.energies) // 2)


@pytest.mark.parametrize("name", ["Ce", "Pr", "Nd", "Sm", "Tb", "Dy", "Ho", "Er", "Tm", "Yb"])
def test_conv_0015_free_ion_is_one_level(name):
    ion = _ion(name, {})
    assert ion.get_degeneracies() == [[0.0, int(2 * ion.ion_data.J + 1)]]


@pytest.mark.parametrize("B00", [0.0, 10.0])  # meV
def test_conv_0015_grouping_independent_of_B00(B00):
    """Ce3+ with B20 = 5e-11 meV keeps three doublets with B00 = 10 meV (review M5)."""
    assert [d for _, d in _ion("Ce", {(2, 0): 5e-11, (0, 0): B00}).get_degeneracies()] == [2, 2, 2]


def test_conv_0015_tolerance_read_from_config_at_call_time(monkeypatch):
    """rtol comes from qespace_cft.config when get_degeneracies is called."""
    ion = _ion("Ce", {(2, 0): 5e-11})  # three doublets split by 3e-10 and 4.5e-10 meV
    assert [d for _, d in ion.get_degeneracies()] == [2, 2, 2]
    monkeypatch.setattr(cft.config, "rtol", 1e-9)  # tolerance 1e-9 meV: one level
    assert [d for _, d in ion.get_degeneracies()] == [6]


# --- summary: the canonical basis of CONV-0011 ---------------------------------

CANONICAL_CASES = [  # (ion, parameters in meV, field in T), test values
    ("Ce", {(2, 0): 0.5, (4, 0): 0.01, (4, 4): 0.1}, (0, 0, 0)),  # Kramers doublets
    ("Ce", CASES[1][1], (0, 0, 0)),
    ("Nd", {(4, 0): 0.01, (4, 4): 0.05, (6, 0): 1e-4, (6, 4): -21e-4}, (0, 0, 0)),  # quartets
    ("Pr", {(2, 0): 0.3, (4, 0): 0.01, (4, 4): 0.05}, (0, 0, 0)),  # non-Kramers doublets
    ("Er", CASES[4][1], (0.1, 0.2, 0.3)),  # a field: no degeneracy
]


def _printed_basis(text, labels):
    """The states summary prints, one array per level, rows in the free-ion basis."""
    import re

    levels = []
    for block in text.strip().split("\n\n")[1:]:
        rows = []
        for line in block.splitlines()[1:]:
            v = np.zeros(len(labels), complex)
            for coefficient, ket in re.findall(r"\(([^()]*)\)(\|[^>]*>)", line):
                v[labels.index(ket)] = complex(coefficient)
            rows.append(v)
        levels.append(np.array(rows))
    return levels


def _jz(J):
    return np.diag(np.arange(J, -J - 1, -1))


def _time_reversed(v, J):
    """Theta|m> = (-1)^(J-m) |-m>, then complex conjugation; v in |J>, ..., |-J>."""
    m = np.arange(J, -J - 1, -1)
    out = np.zeros_like(v)
    for i, mi in enumerate(m):
        out[list(m).index(-mi)] = (-1) ** round(J - mi) * np.conj(v[i])
    return out


@pytest.mark.parametrize(("name", "pars", "field"), CANONICAL_CASES)
def test_conv_0011_printed_basis_equals_v1(name, pars, field):
    """The printed canonical basis equals v1's (at -B), which v1 tests for invariance
    under a rotation inside each level; numerically, at precision 12."""
    ion, old = _ion(name, pars, field), _v1(name, pars, -np.asarray(field, float))
    labels = list(ion.basis_labels)
    mine = _printed_basis(ion.summary(precision=12), labels)
    theirs = _printed_basis(old.summary(precision=12), labels)
    assert len(mine) == len(theirs)
    for a, b in zip(mine, theirs):
        assert np.allclose(a, b, rtol=0, atol=1e-9)


@pytest.mark.parametrize(("name", "pars", "field"), CANONICAL_CASES)
def test_conv_0011_jz_ascending_phases_and_level(name, pars, field):
    """<J_z> ascends in each level; the states with their own phase have their largest
    component real and positive; every printed state lies in its level (rules 1-3)."""
    ion = _ion(name, pars, field)
    J = ion.ion_data.J
    kramers = J % 1 == 0.5 and not np.any(field)
    start = 0
    for states in _printed_basis(ion.summary(precision=12), list(ion.basis_labels)):
        d = len(states)
        U = ion.eigenvectors[:, start : start + d]
        assert np.abs(states.T - U @ (U.conj().T @ states.T)).max() < 1e-9
        jz = np.einsum("ik,kl,il->i", states.conj(), _jz(J), states).real
        assert np.all(np.diff(jz) >= -1e-9)
        for v in states[jz < 0] if kramers else states:
            largest = v[np.argmax(np.abs(v))]
            assert abs(largest.imag) <= 1e-9 and largest.real > 0
        start += d


@pytest.mark.parametrize(("name", "pars", "field"), CANONICAL_CASES[:3])
def test_conv_0011_kramers_partners_by_time_reversal(name, pars, field):
    """Kramers ion in zero field: the partner of each state with <J_z> < 0 is Theta of it."""
    ion = _ion(name, pars, field)
    J = ion.ion_data.J
    for states in _printed_basis(ion.summary(precision=12), list(ion.basis_labels)):
        d = len(states)
        for i in range(d // 2):
            assert np.allclose(_time_reversed(states[i], J), states[d - 1 - i], rtol=0, atol=1e-9)


def test_summary_odd_rank_pairs_nothing_and_states_lie_in_level():
    """Ce3+ with B20=1, B10=-6 meV: the ground level is |1/2>, |3/2> (review H5)."""
    with pytest.warns(UserWarning):
        pars = cft.CrystalFieldParameters([(2, 0), (1, 0)], [1.0, -6.0])
    ion = cft.Ion(cft.IonData("Ce"), pars)
    ground = _printed_basis(ion.summary(precision=12), list(ion.basis_labels))[0]
    labels = list(ion.basis_labels)
    weights = np.abs(ground) ** 2
    assert np.allclose(weights.sum(0)[[labels.index("|1/2>"), labels.index("|3/2>")]], 1.0)


def test_summary_format_and_precision_zero():
    """The text of v1: E_0 in the header, one block per level; precision=0 keeps pure kets."""
    ion = _ion("Ce", {(2, 0): 1.0})
    text = ion.summary()
    assert "(E_0 = -8.000 meV)" in text
    for level, energy in enumerate(["0.000", "6.000", "18.000"]):
        assert f"E({level}) =\t{energy} meV\t 2-fold degenerate" in text
    lines = [line for line in ion.summary(precision=0).splitlines() if line.startswith("ev_")]
    assert len(lines) == 6 and all("|" in line for line in lines)
    assert "ev_" not in ion.summary(show_eigenvectors=False)


def test_summary_on_a_grid_raises():
    pars, fields = _grid()
    with pytest.raises(ValueError):
        _ion("Ce", pars, fields).summary()
