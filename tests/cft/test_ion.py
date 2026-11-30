"""Tests of ``qespace_cft.Ion`` in its crystal field and a field, with an axis N (ADR-0010, ADR-0011).

v1 (``qespace_cef``) is imported only to compare (ADR-0010). v1's Zeeman term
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


def _label(l, m):  # noqa: E741
    return f"B{l}{m}" if m >= 0 else f"B{l}m{-m}"


def _table(pars):
    """{(l, m): value} as CrystalFieldParameters: one set, or N sets if a value is an array (N,)."""
    indices = list(pars)
    columns = [np.ravel(v) for v in pars.values()]
    if all(c.size == 1 for c in columns):
        return cft.CrystalFieldParameters(indices, [float(c[0]) for c in columns])
    n_sets = max(c.size for c in columns)
    return cft.CrystalFieldParameters(
        indices, np.column_stack([np.broadcast_to(c, (n_sets,)) for c in columns])
    )


FIELDS = [(0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.3, -0.5, 2.0), (5.0, 0.0, 0.0)]  # T


def _ion(name, pars, Bxyz=(0.0, 0.0, 0.0)):
    return cft.Ion(cft.IonData(name), _table(pars), Bxyz)


def _v1(name, pars, field=(0.0, 0.0, 0.0)):
    return v1.CEFion(
        v1.Ion(name), v1.CEFpars({_label(*lm): v for lm, v in pars.items()}), Hfield=list(field)
    )


# --- the Hamiltonian --------------------------------------------------------


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_hamiltonian_equals_v1(name, pars):
    """In zero field H equals v1's, to 1e-14 of the largest element; Hermitian."""
    H = _ion(name, pars).hamiltonian
    H_v1 = _v1(name, pars).hamiltonian
    assert H.shape == H_v1.shape
    assert np.abs(H - H_v1).max() <= 1e-14 * np.abs(H_v1).max()
    assert np.allclose(H, H.conj().T, rtol=0, atol=1e-14 * np.abs(H).max())


def _sets(name, pars, n_sets=4):
    """n_sets sets: the parameters of one case scaled by 0.5 ... 1.5, one row each."""
    scale = np.linspace(0.5, 1.5, n_sets)
    return {lm: v * scale for lm, v in pars.items()}, [
        {lm: v * f for lm, v in pars.items()} for f in scale
    ]


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_n_sets_equal_v1_and_a_loop(name, pars):
    """N = 4 sets: H, energies and level projectors of each set equal v1's and the single-set Ion's."""
    table, singles = _sets(name, pars)
    ion = _ion(name, table)
    dim = int(2 * ion.ion_data.J + 1)
    assert ion.hamiltonian.shape == (4, dim, dim) and ion.energies.shape == (4, dim)
    assert ion.eigenvectors.shape == (4, dim, dim) and ion.Jxyz.shape == (4, 3, dim, dim)
    for k, single in enumerate(singles):
        one, old = _ion(name, single), _v1(name, single)
        H_one = (
            one.hamiltonian
        )  # a BLAS product of (N, K) or (K,): equal to rtol, not bit for bit (F3)
        assert np.abs(ion.hamiltonian[k] - H_one).max() <= cft.config.rtol * np.abs(H_one).max()
        assert (
            np.abs(ion.hamiltonian[k] - old.hamiltonian).max()
            <= 1e-14 * np.abs(old.hamiltonian).max()
        )
        E = ion.energies[k]
        assert np.abs(E - old.energies).max() <= 1e-12 * max(np.ptp(E), 1.0)
        assert np.abs(E - one.energies).max() <= 1e-12 * max(np.ptp(E), 1.0)
        for s in _level_slices(E):
            P = ion.eigenvectors[k][:, s] @ ion.eigenvectors[k][:, s].conj().T
            P_v1 = old.eigenvectors[s].T @ old.eigenvectors[s].conj()
            assert np.abs(P - P_v1).max() <= 1e-9


def test_one_set_of_length_one_keeps_its_axis():
    """values (1, K) give a set axis of length 1 (ADR-0011, rule 4)."""
    ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [[1.0]]))
    assert ion.energies.shape == (1, 6) and ion.hamiltonian.shape == (1, 6, 6)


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
    "attribute", ["ion_data", "parameters", "values", "Bxyz", "hamiltonian", "energies", "new"]
)
def test_ion_is_immutable(attribute):
    ion = _ion(*CASES[0])
    with pytest.raises(AttributeError):
        setattr(ion, attribute, 1.0)
    with pytest.raises(AttributeError):
        delattr(ion, attribute)


@pytest.mark.parametrize(
    ("values", "Bxyz", "axis"),
    [
        ([1.0, 0.1], (0.0, 0.0, 1.0), ()),
        ([[1.0, 0.1]] * 4, (0.0, 0.0, 1.0), (4,)),
        ([1.0, 0.1], [(0.0, 0.0, b) for b in range(4)], (4,)),
        ([[1.0, 0.1]], (0.0, 0.0, 1.0), (1,)),
        ([1.0, 0.1], [(0.0, 0.0, 1.0)], (1,)),
    ],
)
def test_axis_follows_the_form_of_values_and_field(values, Bxyz, axis):
    """(K,) + (3,) no axis; (N, K) + (3,) and (K,) + (N, 3) axis N; (1, K) or (1, 3) an axis of 1."""
    ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0), (4, 4)], values), Bxyz)
    assert ion.hamiltonian.shape == axis + (6, 6) and ion.energies.shape == axis + (6,)


@pytest.mark.parametrize("n_fields", [3, 4])
def test_rows_of_both_values_and_field_raise(n_fields):
    """(N, K) with (N, 3) or (L, 3): ValueError, also for equal lengths (ADR-0010)."""
    p = cft.CrystalFieldParameters([(2, 0)], np.ones((3, 1)))
    with pytest.raises(ValueError):
        cft.Ion(cft.IonData("Ce"), p, np.zeros((n_fields, 3)))


@pytest.mark.parametrize(
    "Bxyz",
    [
        1.0,
        [1.0, 0.0],
        [[0.0, 0.0]],
        np.zeros((2, 2, 3)),
        [0.0, np.nan, 0.0],
        [[np.inf, 0, 0]],
        np.zeros((0, 3)),
    ],
)
def test_bad_field_raises(Bxyz):
    """A field is (3,) or (N, 3), N >= 1 (ADR-0011, rule 5), finite."""
    with pytest.raises(ValueError):
        cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [1.0]), Bxyz)


@pytest.mark.parametrize(
    ("values", "Bxyz"), [([[1.0]], (0.0, 0.0, 1.0)), ([1.0], [(0.0, 0.0, 1.0)])]
)
def test_index_required_for_an_axis_of_one(values, Bxyz):
    """(1, K) or (1, 3) give an axis of length 1: index is required, also for N = 1 (ADR-0011, rule 4)."""
    ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], values), Bxyz)
    with pytest.raises(ValueError):
        ion.get_degeneracies()
    with pytest.raises(ValueError):
        ion.summary()
    assert (
        ion.get_degeneracies(index=0)
        == _ion("Ce", {(2, 0): 1.0}, (0.0, 0.0, 1.0)).get_degeneracies()
    )


# --- rows describe themselves (C1, draft ADR-0010) ------------------------------------


def _set_rows_and_field_rows(n_rows=4):
    """Two kinds of Ce3+ Ion whose rows coincide: n_rows parameter sets in one field, one set in
    n_rows fields.

    Row k: the parameters of CASES[1] scaled by 0.5 ... 1.5, in the field FIELDS[2]. Returns
    the rows (n_rows, K) in meV, the field, the Ion of n_rows sets and the n_rows Ions of n_rows
    fields (one per set).
    """
    _, singles = _sets(*CASES[1], n_sets=n_rows)
    indices = list(CASES[1][1])
    rows = np.array([[single[lm] for lm in indices] for single in singles])
    field = FIELDS[2]
    by_sets = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters(indices, rows), field)
    by_fields = [
        cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters(indices, rows[k]), [field] * n_rows)
        for k in range(n_rows)
    ]
    return rows, field, by_sets, by_fields


def test_values_and_field_of_every_row():
    """values[k] and Bxyz[k] are the inputs of row k; the one given once a read-only view."""
    rows, field, by_sets, by_fields = _set_rows_and_field_rows()
    assert by_sets.values.shape == (4, 7) and by_sets.Bxyz.shape == (4, 3)
    for k in range(4):
        assert by_sets.values[k].tolist() == rows[k].tolist()
        assert by_sets.Bxyz[k].tolist() == list(field)
        ion = by_fields[k]
        assert ion.values.shape == (4, 7) and ion.Bxyz.shape == (4, 3)
        assert all(ion.values[j].tolist() == rows[k].tolist() for j in range(4))
        assert all(ion.Bxyz[j].tolist() == list(field) for j in range(4))
        assert np.shares_memory(ion.values, ion.parameters.values)  # repeated, not copied
        assert ion.parameters.values.shape == (7,)  # parameters stay as given
    assert by_sets.Bxyz.strides[0] == 0  # the field repeated as a view, no copy
    assert by_sets.values is by_sets.parameters.values
    for array in (by_sets.values, by_sets.Bxyz, by_fields[0].values, by_fields[0].Bxyz):
        with pytest.raises(ValueError):
            array[0, 0] = 1.0


def test_without_the_axis_the_inputs_as_given():
    ion = _ion(*CASES[0], (0.0, 0.0, 1.0))
    assert ion.values is ion.parameters.values and ion.values.shape == (3,)
    assert ion.Bxyz.shape == (3,) and ion.Bxyz.tolist() == [0.0, 0.0, 1.0]


def test_repr_says_which_input_has_the_rows():
    _, _, by_sets, by_fields = _set_rows_and_field_rows()
    assert repr(by_sets) == "Ion(IonData('Ce'), 4 parameter sets)"
    assert repr(by_fields[0]) == "Ion(IonData('Ce'), 4 fields)"
    one = repr(_ion(*CASES[0], (0.0, 0.0, 1.0)))
    assert one.startswith("Ion(IonData('Ce'), CrystalFieldParameters(3 indices")
    assert one.endswith(", Bxyz=(0.0, 0.0, 1.0))") and "np." not in one


def test_summary_of_a_row_prints_its_values_and_field():
    """summary(index=k) starts with row k's values and field; equal for Ions whose rows coincide."""
    rows, field, by_sets, by_fields = _set_rows_and_field_rows()
    indices = by_sets.parameters.indices
    for k in range(4):
        text = by_sets.summary(index=k)
        inputs = ", ".join(f"{lm}: {float(v)!r}" for lm, v in zip(indices, rows[k]))
        head = text.splitlines()[:2]
        assert head == [f"Parameter values in meV: {inputs}", "Field in T: (0.3, -0.5, 2.0)"]
        assert text == by_fields[k].summary(index=k)


# --- with_field (ADR-0010) ---------------------------------------------------------------


@pytest.mark.parametrize("Bxyz", [(0.3, -0.5, 2.0), FIELDS, [(0.0, 0.0, 1.0)]])
@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_with_field_equals_a_new_ion_bit_for_bit(name, pars, Bxyz):
    """with_field(B) equals Ion(ion_data, parameters, B) to the last bit; the old Ion unchanged."""
    ion = _ion(name, pars)
    H_before, E_before = ion.hamiltonian.copy(), ion.energies.copy()
    new = ion.with_field(Bxyz)
    ref = cft.Ion(ion.ion_data, ion.parameters, Bxyz)
    assert new is not ion and new.ion_data is ion.ion_data and new.parameters is ion.parameters
    for a in ("hamiltonian", "energies", "eigenvectors", "Jxyz", "Bxyz", "values"):
        assert np.array_equal(getattr(new, a), getattr(ref, a)), a
    assert repr(new) == repr(ref)
    assert ion.Bxyz.tolist() == [0.0, 0.0, 0.0]
    assert np.array_equal(ion.hamiltonian, H_before) and np.array_equal(ion.energies, E_before)


@pytest.mark.parametrize(
    "Bxyz", [np.zeros((3, 3)), np.zeros((4, 3)), [1.0, 0.0], np.zeros((0, 3)), [0.0, np.nan, 0.0]]
)
def test_with_field_checks_as_the_constructor(Bxyz):
    """Rows of both sets and fields raise, as do bad fields, as in the constructor."""
    ion = _ion("Ce", _sets(*CASES[0])[0])  # 4 sets
    with pytest.raises(ValueError) as from_with_field:
        ion.with_field(Bxyz)
    with pytest.raises(ValueError) as from_constructor:
        cft.Ion(ion.ion_data, ion.parameters, Bxyz)
    assert str(from_with_field.value) == str(from_constructor.value)


def test_with_field_of_n_sets_in_one_field():
    table, _ = _sets(*CASES[0])
    new = _ion("Ce", table).with_field((0.0, 0.0, 1.0))
    assert new.energies.shape == (4, 6) and new.Bxyz.shape == (4, 3)
    assert repr(new) == "Ion(IonData('Ce'), 4 parameter sets)"


def test_with_field_shares_the_stack_of_stevens_operators():
    """The new Ion uses the one stack of its indices (ADR-0010).

    Reads the private cache: the sharing has no public trace.
    """
    indices = [(6, -2), (4, -1)]  # used by no other test, so the stack is new here
    ion = cft.Ion(cft.IonData("Dy"), cft.CrystalFieldParameters(indices, [1e-5, 1e-3]))
    ion.hamiltonian
    ops = cft.StevensOperators(ion.ion_data.J)
    stack = ops._stacks[tuple(indices)]
    ion.with_field(FIELDS).hamiltonian
    assert (
        ops._stacks[tuple(indices)] is stack
        and len([k for k in ops._stacks if k == tuple(indices)]) == 1
    )


def test_field_is_a_read_only_copy():
    field = np.array([0.0, 0.0, 1.0])
    ion = _ion(*CASES[0], field)
    field[2] = 99.0
    assert ion.Bxyz.tolist() == [0.0, 0.0, 1.0]
    with pytest.raises(ValueError):
        ion.Bxyz[0] = 1.0


# --- the eigensystem ----------------------------------------------------------

# CODATA 2022 (NIST): mu_B = 9.2740100657(29)e-24 J/T, e = 1.602176634e-19 C exact.
MU_B = 1e3 * 9.2740100657e-24 / 1.602176634e-19  # meV/T


def _level_slices(E):
    """Levels of ascending energies E, split where a gap exceeds 1e-9 of the spread (test's own rule)."""
    breaks = np.flatnonzero(np.diff(E) > 1e-9 * max(E[-1] - E[0], 1.0)) + 1
    bounds = [0, *breaks.tolist(), len(E)]
    return [slice(a, b) for a, b in zip(bounds[:-1], bounds[1:])]


@pytest.mark.parametrize("B00", [0.0, 2.5])  # meV
@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_conv_0014_energies_average_to_B00(name, pars, B00):
    """The energies are the eigenvalues of H, not shifted: their mean is B00."""
    ion = _ion(name, {**pars, (0, 0): B00})
    assert np.mean(ion.energies) == pytest.approx(B00, abs=1e-12 * max(np.ptp(ion.energies), 1.0))


def test_conv_0014_excitation_energies():
    """excitation_energies[..., i, f] = E_f - E_i: zero diagonal, antisymmetric."""
    table, _ = _sets(*CASES[1])
    ion = _ion("Ce", table)
    eps, E = ion.excitation_energies, ion.energies
    assert eps.shape == (4, 6, 6)
    i, f = 1, 4
    assert np.array_equal(eps[..., i, f], E[..., f] - E[..., i])
    assert np.array_equal(eps, -np.swapaxes(eps, -1, -2))
    assert np.all(np.diagonal(eps, axis1=-2, axis2=-1) == 0)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_conv_0002_eigenvectors_are_columns(name, pars):
    """U^dagger H U = diag(energies); an operator to the eigenbasis and back: U (U^dagger J U) U^dagger = J."""
    table, _ = _sets(name, pars)
    ion = _ion(name, table)  # 4 sets
    U, H = ion.eigenvectors, ion.hamiltonian
    U_dagger = np.conj(np.swapaxes(U, -1, -2))
    scale = max(np.ptp(ion.energies), 1.0)
    D = np.zeros_like(H)
    D[..., np.arange(H.shape[-1]), np.arange(H.shape[-1])] = ion.energies
    assert np.abs(U_dagger @ H @ U - D).max() <= 1e-12 * scale
    J = ion.ion_data.J
    J_free = np.array([cft.operators.J_x(J), cft.operators.J_y(J), cft.operators.J_z(J)])
    back = U[:, None] @ ion.Jxyz @ U_dagger[:, None]
    assert np.abs(back - J_free).max() <= 1e-12 * max(J, 1.0)


def test_eigensystem_read_only():
    ion = _ion(*CASES[0])
    for array in (ion.energies, ion.eigenvectors, ion.excitation_energies, ion.Jxyz):
        with pytest.raises(ValueError):
            array[...] = 0


def test_eigensystem_cached():
    """A second read returns the same cached array object."""
    ion = _ion(*CASES[0])
    assert (
        ion.energies is ion.energies and ion.Jxyz is ion.Jxyz and ion.hamiltonian is ion.hamiltonian
    )


def test_jxyz_is_built_only_when_read():
    """Reading energies does not build Jxyz (ADR-0010), observed by memory, without private names.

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


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_level_moments_and_degeneracies_equal_v1(name, pars):
    """Per level, the summed moment is minus v1's (v1's moment +gJ<J>, P21); levels equal v1's."""
    ion, old = _ion(name, pars), _v1(name, pars)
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


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_get_degeneracies_of_one_set(name, pars):
    """With N sets, set_index picks one; the result equals the single-set Ion's (ADR-0012)."""
    table, singles = _sets(name, pars)
    ion = _ion(name, table)
    for k, single in enumerate(singles):
        one = _ion(name, single).get_degeneracies()
        mine = ion.get_degeneracies(index=k)
        assert [d for _, d in mine] == [d for _, d in one]
        assert np.allclose([e for e, _ in mine], [e for e, _ in one], rtol=0, atol=1e-12)


@pytest.mark.parametrize("index", [None, 4, -1, 1.0, True, "0"])
def test_index_required_and_checked_with_n_sets(index):
    ion = _ion("Ce", _sets(*CASES[0])[0])  # 4 sets
    with pytest.raises(ValueError):
        ion.get_degeneracies(index=index)
    with pytest.raises(ValueError):
        ion.summary(index=index)


def test_index_not_allowed_without_the_axis():
    ion = _ion(*CASES[0])
    with pytest.raises(ValueError):
        ion.get_degeneracies(index=0)
    with pytest.raises(ValueError):
        ion.summary(index=0)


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

CANONICAL_CASES = [  # (ion, parameters in meV), test values; the Ion is at zero field
    ("Ce", {(2, 0): 0.5, (4, 0): 0.01, (4, 4): 0.1}),  # Kramers doublets
    ("Ce", CASES[1][1]),
    ("Nd", {(4, 0): 0.01, (4, 4): 0.05, (6, 0): 1e-4, (6, 4): -21e-4}),  # quartets
    ("Pr", {(2, 0): 0.3, (4, 0): 0.01, (4, 4): 0.05}),  # non-Kramers doublets
    ("Er", CASES[4][1]),  # Kramers doublets, low symmetry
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


@pytest.mark.parametrize(("name", "pars"), CANONICAL_CASES)
def test_conv_0011_printed_basis_equals_v1(name, pars):
    """The printed canonical basis equals v1's (at -B), which v1 tests for invariance
    under a rotation inside each level; numerically, at precision 12."""
    ion, old = _ion(name, pars), _v1(name, pars)
    labels = list(ion.basis_labels)
    mine = _printed_basis(ion.summary(precision=12), labels)
    theirs = _printed_basis(old.summary(precision=12), labels)
    assert len(mine) == len(theirs)
    for a, b in zip(mine, theirs):
        assert np.allclose(a, b, rtol=0, atol=1e-9)


@pytest.mark.parametrize(("name", "pars"), CANONICAL_CASES)
def test_conv_0011_jz_ascending_phases_and_level(name, pars):
    """<J_z> ascends in each level; the states with their own phase have their largest
    component real and positive; every printed state lies in its level (rules 1-3)."""
    ion = _ion(name, pars)
    J = ion.ion_data.J
    kramers = J % 1 == 0.5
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


@pytest.mark.parametrize(("name", "pars"), CANONICAL_CASES[:3])
def test_conv_0011_kramers_partners_by_time_reversal(name, pars):
    """Kramers ion in zero field: the partner of each state with <J_z> < 0 is Theta of it."""
    ion = _ion(name, pars)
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


def test_summary_of_one_set_equals_the_single_set_ion():
    table, singles = _sets(*CASES[0])
    ion = _ion("Ce", table)
    for k, single in enumerate(singles):
        assert ion.summary(index=k, precision=6) == _ion("Ce", single).summary(precision=6)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_hamiltonians_equal_the_sum_over_operators(name, pars):
    """H of each of N sets is sum_k B_k O_k, to config.rtol of its largest element (a BLAS product, F3)."""
    table, _ = _sets(name, pars)
    ion = _ion(name, table)
    J = ion.ion_data.J
    for row, H in zip(ion.parameters.values, ion.hamiltonian):
        expected = np.zeros_like(H)
        for value, (l, m) in zip(row, ion.parameters.indices):  # noqa: E741
            expected += value * cft.StevensOperators(J)[l, m]
        assert np.abs(H - expected).max() <= cft.config.rtol * np.abs(expected).max()


# --- in a field (CONV-0006, CONV-0014; v1 at -B, AUDIT P21) ------------------------------


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_field_rows_equal_v1_at_minus_B(name, pars):
    """4 fields as rows: each Hamiltonian, its energies and level projectors equal v1's at -B."""
    ion = _ion(name, pars, FIELDS)
    assert ion.energies.shape[0] == len(FIELDS)
    for k, B in enumerate(FIELDS):
        old = _v1(name, pars, -np.asarray(B))
        assert (
            np.abs(ion.hamiltonian[k] - old.hamiltonian).max()
            <= 1e-14 * np.abs(old.hamiltonian).max()
        )
        E = ion.energies[k]
        assert np.abs(E - old.energies).max() <= 1e-12 * max(np.ptp(E), 1.0)
        for s in _level_slices(E):
            P = ion.eigenvectors[k][:, s] @ ion.eigenvectors[k][:, s].conj().T
            P_v1 = old.eigenvectors[s].T @ old.eigenvectors[s].conj()
            assert np.abs(P - P_v1).max() <= 1e-9


@pytest.mark.parametrize("B", FIELDS[1:])
@pytest.mark.parametrize(("name", "pars"), CASES[:2])
def test_one_field_equals_v1_at_minus_B(name, pars, B):
    ion, old = _ion(name, pars, B), _v1(name, pars, -np.asarray(B))
    assert np.abs(ion.energies - old.energies).max() <= 1e-12 * max(np.ptp(old.energies), 1.0)


@pytest.mark.parametrize("name", ["Ce", "Ho", "Yb"])
@pytest.mark.parametrize("B", [0.5, 3.0])  # T
def test_conv_0014_and_0006_free_ion_in_a_field(name, B):
    """Free ion, B along +z: E_0 = -gJ muB J B (CONV-0014); its ground state has <J_z> = -J (CONV-0006)."""
    ion = _ion(name, {}, (0.0, 0.0, B))
    J, gJ = ion.ion_data.J, ion.ion_data.gJ
    assert ion.energies[0] == pytest.approx(-gJ * MU_B * J * B, rel=1e-12)
    assert ion.Jxyz[2, 0, 0].real == pytest.approx(-J, rel=1e-12)


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_hellmann_feynman(name, pars):
    """dE_n/dB_z = gJ muB <n|J_z|n> for the non-degenerate states in a field (CONV-0006 sign)."""
    B, h = np.array([0.3, -0.5, 2.0]), 1e-5  # T
    E = _ion(name, pars, [B + [0, 0, h], B - [0, 0, h]]).energies
    ion = _ion(name, pars, B)
    expected = ion.ion_data.gJ * MU_B * np.diagonal(ion.Jxyz[2]).real
    assert np.allclose(
        (E[0] - E[1]) / (2 * h), expected, rtol=0, atol=1e-6 * np.abs(expected).max()
    )


@pytest.mark.parametrize(("name", "pars"), CASES[:3])
def test_conv_0006_moment_along_a_large_field(name, pars):
    """The ground-state moment along B approaches gJ J (muB) as the field grows; along B, not against it."""
    direction = np.array([0.3, -0.5, 1.0]) / np.linalg.norm([0.3, -0.5, 1.0])
    fields = np.outer([10.0, 100.0, 1e3, 1e4, 1e5], direction)  # T; cubic Pr needs 1e5 T for 1e-4
    ion = _ion(name, pars, fields)
    along = ion.magnetic_moment[:, 0] @ direction
    target = ion.ion_data.gJ * ion.ion_data.J
    deviation = np.abs(along - target) / target
    assert np.all(np.diff(deviation) < 0) and deviation[-1] < 1e-4 and along[0] > 0


@pytest.mark.parametrize(("name", "pars"), CASES)
def test_level_moments_and_degeneracies_in_a_field_equal_v1(name, pars):
    """Per level in each field, the summed moment is minus v1's at -B; the levels equal v1's."""
    ion = _ion(name, pars, FIELDS)
    for k, B in enumerate(FIELDS):
        old = _v1(name, pars, -np.asarray(B))
        levels = ion.get_degeneracies(index=k)
        assert [d for _, d in levels] == [d for _, d in old.get_degeneracies()]
        start = 0
        for _, d in levels:
            s = slice(start, start + d)
            assert np.allclose(
                ion.magnetic_moment[k][s].sum(0), -old.magnetic_moment[s].sum(0), atol=1e-9
            )
            start += d


def test_summary_in_a_field_equals_v1():
    """Er3+ in a field: no degeneracy, one phase per state (CONV-0011, rule 3); equal to v1's at -B."""
    name, pars, B = "Er", CASES[4][1], (0.1, 0.2, 0.3)
    ion, old = _ion(name, pars, B), _v1(name, pars, -np.asarray(B))
    labels = list(ion.basis_labels)
    mine = _printed_basis(ion.summary(precision=12), labels)
    theirs = _printed_basis(old.summary(precision=12), labels)
    for a, b in zip(mine, theirs):
        assert np.allclose(a, b, rtol=0, atol=1e-9)


# --- the levels of CONV-0015 in one place: _level_index ------------------------------------


def test_level_index_equals_levels_and_get_degeneracies():
    """_level_index, the private grouping every level-based result uses, for N = 4 fields:
    each row has the levels of _levels and of get_degeneracies (CONV-0015)."""
    from qespace_cft.ion import _level_index, _levels

    for name, pars in CASES:
        ion = _ion(name, pars, FIELDS)
        level = _level_index(ion.energies)
        assert level.shape == ion.energies.shape and level.dtype == np.int64
        for k in range(len(FIELDS)):
            slices = _levels(ion.energies[k])
            assert [s.stop - s.start for s in slices] == [
                d for _, d in ion.get_degeneracies(index=k)
            ]
            for j, s in enumerate(slices):
                assert np.all(level[k, s] == j)


@pytest.mark.parametrize(("gap", "levels"), [(0.5, 3), (2.0, 5), (6.0, 6)])  # tolerances
def test_level_index_near_the_tolerance(gap, levels):
    """Ce3+, B20 = 1 meV: three doublets |+-5/2>, |+-3/2>, |+-1/2>, split by a field along z
    by gap, 3/5 gap and 1/5 gap times config.rtol * spread; a doublet is two levels where its
    splitting exceeds the tolerance: 3, 5 or 6 levels, the field-free row 3."""
    from qespace_cft.ion import _level_index

    ion = _ion("Ce", {(2, 0): 1.0})
    spread = np.ptp(ion.energies)  # 18 meV, > E_floor
    tolerance = cft.config.rtol * spread
    # the splitting of the ground doublet |+-5/2> is gJ muB B (2 * 5/2) = 5 gJ muB B
    B = gap * tolerance / (5 * ion.ion_data.gJ * MU_B)  # T
    split = ion.with_field([(0.0, 0.0, B), (0.0, 0.0, 0.0)])
    level = _level_index(split.energies)
    assert level[0, -1] + 1 == levels and level[1, -1] + 1 == 3
    assert len(split.get_degeneracies(index=0)) == levels


def test_level_index_reads_the_tolerance_at_call_time(monkeypatch):
    from qespace_cft.ion import _level_index

    E = np.array([0.0, 1e-6, 1.0, 2.0])  # meV
    assert _level_index(E).tolist() == [0, 1, 2, 3]
    monkeypatch.setattr(cft.config, "rtol", 1e-5)
    assert _level_index(E).tolist() == [0, 0, 1, 2]
