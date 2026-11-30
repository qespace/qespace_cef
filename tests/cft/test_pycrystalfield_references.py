"""``qespace_cft`` against frozen references of PyCrystalField, without PyCrystalField.

``tests/data/pycrystalfield_references.json`` was written from PyCrystalField
(its commit inside) by ``tests/crosscheck/write_references.py``, in its own
definitions; here they are mapped to ours as ``tests/crosscheck/_pcf.py``
names them: its basis m = -J ... J (CONV-0005), its constants (fields and
temperatures with the same Zeeman energy and k_B T), its moment +gJ <J>
(CONV-0006). The file is regenerated only when the pin changes (CLAUDE.md 6.7).
"""

import json
import pathlib

import numpy as np
import pytest

import qespace_cft as cft
from qespace_cft.ion import _levels

DATA = json.loads(
    (pathlib.Path(__file__).parents[1] / "data" / "pycrystalfield_references.json").read_text(
        encoding="utf-8"
    )
)
CONST = DATA["constants"]
R_MU = CONST["mu_B_meV_per_T"] / cft.constants.mu_B  # its field in ours: B * R_MU
CASES = {case["ion"]: case for case in DATA["cases"]}


def _temperature(T, k_B=CONST["k_B_meV_per_K"]):
    """Its temperature as ours, in K: the same k_B T."""
    return np.asarray(T, dtype=float) * k_B / cft.constants.k_B


def _ions(case):
    """Our Ion of the case in each of its fields (mapped): one Ion with the fields as rows."""
    p = cft.CrystalFieldParameters([tuple(lm) for lm in case["indices"]], case["values_meV"])
    return cft.Ion(cft.IonData(case["ion"]), p, np.asarray(case["fields_T"]) * R_MU)


def test_the_file_names_its_source():
    assert DATA["commit"] == "de5abbfbb70e53c60dd758c4ee1a3246663c8460"
    size = (
        (pathlib.Path(__file__).parents[1] / "data" / "pycrystalfield_references.json")
        .stat()
        .st_size
    )
    assert size < 200e3


@pytest.mark.parametrize("name", list(CASES))
def test_energies(name):
    """The energies, unshifted (CONV-0014), to config.rtol of their spread."""
    case = CASES[name]
    ion = _ions(case)
    for k, E in enumerate(case["energies_meV"]):
        assert np.abs(ion.energies[k] - E).max() <= cft.config.rtol * np.ptp(E)


@pytest.mark.parametrize("name", [n for n, c in CASES.items() if "level_projectors" in c])
def test_level_projectors(name):
    """The projector of each level of CONV-0015, its basis reversed to ours, to 1e-8."""
    case = CASES[name]
    ion = _ions(case)
    for k, levels in enumerate(case["level_projectors"]):
        mine = _levels(ion.energies[k])
        assert [[s.start, s.stop] for s in mine] == [lv["states"] for lv in levels]
        U = ion.eigenvectors[k]
        for s, lv in zip(mine, levels):
            theirs = (np.asarray(lv["real"]) + 1j * np.asarray(lv["imag"]))[::-1, ::-1]
            assert np.abs(U[:, s] @ U[:, s].conj().T - theirs).max() <= 1e-8


@pytest.mark.parametrize("name", list(CASES))
def test_magnetization(name):
    """Its +gJ <J> is minus our moment (CONV-0006), to 1e-12 of the largest |M|."""
    case = CASES[name]
    ion = _ions(case)
    M = cft.magnetization(ion, _temperature(case["temperatures_K"]))  # (fields, T, 3)
    theirs = np.asarray(case["magnetization_muB"])
    assert np.abs(theirs + M).max() <= 1e-12 * max(np.abs(M).max(), 1.0)


@pytest.mark.parametrize("name", list(CASES))
def test_susceptibility_along_the_field(name):
    """Its five-point dM/dB along B is -(chi @ B_hat) * R_MU (draft CONV-0016), to 1e-8."""
    case = CASES[name]
    ion = _ions(case)
    chi = cft.susceptibility(ion, _temperature(case["temperatures_K"]))  # (fields, T, 3, 3)
    for k, (B, theirs) in enumerate(
        zip(case["fields_T"], case["susceptibility_along_field_muB_per_T"])
    ):
        if theirs is None:
            continue
        mine = -(chi[k] @ (np.asarray(B) / np.linalg.norm(B))) * R_MU
        assert np.abs(np.asarray(theirs) - mine).max() <= 1e-8 * np.abs(mine).max()


@pytest.mark.parametrize(
    "name", [n for n, c in CASES.items() if "susceptibility_pert_powder_muB_per_T" in c]
)
def test_perturbative_powder_susceptibility(name):
    """At zero field (row 0): Tr chi / 3 * R_MU (CONV-0013), to 1e-12."""
    case = CASES[name]
    ion = _ions(case)
    assert case["fields_T"][0] == [0.0, 0.0, 0.0]
    chi = cft.susceptibility(ion, _temperature(case["temperatures_K"]))[0]
    mine = np.trace(chi, axis1=-2, axis2=-1) / 3 * R_MU
    theirs = np.asarray(case["susceptibility_pert_powder_muB_per_T"])
    assert np.abs(theirs - mine).max() <= 1e-12 * mine.max()


@pytest.mark.parametrize("name", [n for n, c in CASES.items() if "transition_intensities" in c])
def test_transition_intensities(name):
    """p_i sum_a |<i|J_a|f>|^2 (real Hamiltonians) = sum_a W_if^aa of scattering_weights, summed
    over each pair of levels, to 1e-12 (CONV-0007)."""
    case = CASES[name]
    ion = _ions(case)
    for k, entry in enumerate(case["transition_intensities"]):
        T = _temperature(entry["temperature_K"], CONST["k_B_spectra_meV_per_K"])
        mine = np.einsum("ifaa->if", cft.scattering_weights(ion, T)[k]).real
        theirs = np.asarray(entry["intensity"])
        blocks = _levels(ion.energies[k])
        a = np.array([[mine[si, sf].sum() for sf in blocks] for si in blocks])
        b = np.array([[theirs[si, sf].sum() for sf in blocks] for si in blocks])
        assert np.abs(a - b).max() <= 1e-12 * a.max()
