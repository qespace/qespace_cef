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


def _ion(name, pars, Bxyz=(0.0, 0.0, 0.0)):
    return cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(pars), Bxyz)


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
    """Parameters of loop shape (3, 1) and fields of loop shape (4,): S = (3, 4)."""
    B20 = np.array([[0.3], [0.5], [-0.2]])  # meV
    pars = {(2, 0): B20, (4, 0): 0.01, (4, 4): np.array([[0.05], [0.1], [0.0]]), (6, 6): 1e-4}
    fields = np.array(FIELDS)  # (4, 3)
    return pars, fields


def test_grid_shape():
    pars, fields = _grid()
    ion = _ion("Ce", pars, fields)
    assert ion.shape == (3, 4) and ion.hamiltonian.shape == (3, 4, 6, 6)


def _point(pars, fields, i, j):
    """The single point (i, j) of the grid."""
    return {lm: np.broadcast_to(v, (3, 1))[i, 0] for lm, v in pars.items()}, fields[j]


def test_grid_hamiltonian_equals_loop():
    """A grid equals a loop over its single points, bit for bit (ADR-0007)."""
    pars, fields = _grid()
    H = _ion("Ce", pars, fields).hamiltonian
    for i in range(3):
        for j in range(4):
            assert np.array_equal(H[i, j], _ion("Ce", *_point(pars, fields, i, j)).hamiltonian)


# --- inputs and immutability -------------------------------------------------


@pytest.mark.parametrize("wrong", ["ion_data", "parameters"])
def test_wrong_input_types_raise(wrong):
    """ion_data must be an IonData, parameters a CrystalFieldParameters."""
    args = {"ion_data": cft.IonData("Ce"), "parameters": cft.CrystalFieldParameters({(2, 0): 1.0})}
    args[wrong] = "Ce" if wrong == "ion_data" else {(2, 0): 1.0}
    with pytest.raises(TypeError):
        cft.Ion(**args)


@pytest.mark.parametrize(
    "Bxyz", [1.0, [1.0, 0.0], [[0.0, 0.0]], [0.0, np.nan, 0.0], [np.inf, 0, 0], np.zeros((5, 3))]
)
def test_bad_field_raises(Bxyz):
    """A field needs 3 finite components on its last axis and a loop shape that broadcasts."""
    pars = cft.CrystalFieldParameters({(2, 0): np.ones(4)})  # S_p = (4,)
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
