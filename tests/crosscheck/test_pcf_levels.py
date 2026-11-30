"""Levels and eigenstates against PyCrystalField (CONV-0005, CONV-0014, CONV-0015).

The ten ions of IonData, random parameter sets of every (l, m) both codes
implement (ranks 1 to 4 and 6, the sine type included), at zero field and in
fields. Opt-in: ``uv run --group crosscheck pytest -m crosscheck``.
"""

import pytest

pytest.importorskip("PyCrystalField")

import numpy as np  # noqa: E402
from crosscheck import _pcf  # noqa: E402

import qespace_cft as cft  # noqa: E402

pytestmark = pytest.mark.crosscheck

COMMON_LM, EVEN_LM = _pcf.COMMON_LM, _pcf.EVEN_LM
FIELDS_PCF = [(0.0, 0.0, 0.0), (0.3, -0.5, 2.0), (0.0, 4.0, 0.0)]  # T, PyCrystalField's
SETS = _pcf.random_sets(3)  # 3 sets of all 39 common (l, m) per ion


def _level_projectors(energies, vectors, degeneracies):
    """The projector onto each level, levels by the degeneracies of CONV-0015 (ours)."""
    projectors, start = [], 0
    for d in degeneracies:
        v = vectors[:, start : start + d]
        projectors.append(v @ v.conj().T)
        start += d
    return projectors


def test_banded_eigenvectors_of_pycrystalfield_are_conjugated():
    """Difference 10 of _pcf, a bug of PyCrystalField: its default diagonalize() (banded)
    returns the complex conjugates of the eigenvectors of a complex H, with the right
    energies. Ho3+ with sine-type parameters: its eigenvectors miss H U = U E by order 1,
    their conjugates satisfy it to 1e-13 of the spread; ours do too. If PyCrystalField fixes
    it, this test fails and the helper may use the banded path."""
    indices, values = [(2, 0), (2, -2), (4, 3), (6, -5)], [0.1, 0.05, 2e-3, 2e-5]  # meV
    ion = cft.Ion(cft.IonData("Ho"), cft.CrystalFieldParameters(indices, values))
    H, spread = ion.hamiltonian, np.ptp(ion.energies)
    E, U = _pcf.solve_in_field(_pcf.levels("Ho", indices, values), "Ho", (0, 0, 0), banded=True)
    assert np.abs(E - ion.energies).max() <= cft.config.rtol * spread
    assert np.abs(H @ U - U * E).max() > 0.1 * spread
    assert np.abs(H @ U.conj() - U.conj() * E).max() <= 1e-13 * spread
    assert np.abs(H @ ion.eigenvectors - ion.eigenvectors * ion.energies).max() <= 1e-13 * spread


@pytest.mark.parametrize("B_pcf", FIELDS_PCF)
@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_energies_and_level_projectors_equal(name, B_pcf):
    """For 3 random sets: the energies equal to config.rtol of their spread, unshifted
    (CONV-0014); the projector of each level of CONV-0015 equal to 1e-8 (dimensionless; the
    eigenvectors of two eigensolvers agree to eps times spread over the gap)."""
    for values in SETS[name]:
        ion = cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(COMMON_LM, values))
        ion = ion.with_field(_pcf.field_ours(B_pcf))
        E, U = _pcf.solve_in_field(_pcf.levels(name, COMMON_LM, values), name, B_pcf)
        spread = np.ptp(ion.energies)
        assert np.abs(E - ion.energies).max() <= cft.config.rtol * spread
        degeneracies = [d for _, d in ion.get_degeneracies()]
        mine = _level_projectors(ion.energies, ion.eigenvectors, degeneracies)
        theirs = _level_projectors(E, U, degeneracies)
        assert max(np.abs(a - b).max() for a, b in zip(mine, theirs)) <= 1e-8


@pytest.mark.parametrize("name", _pcf.KRAMERS)
def test_kramers_doublets_equal(name):
    """Kramers ions at zero field with the even ranks of the random sets (odd ranks are odd
    under time reversal and split the doublets): both codes give doublets only, and
    PyCrystalField's energies, grouped by our rule of CONV-0015, have our degeneracies."""
    from qespace_cft.ion import _levels

    for values in SETS[name]:
        even = [v for (l, _), v in zip(COMMON_LM, values) if l % 2 == 0]  # noqa: E741
        ion = cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(EVEN_LM, even))
        E, _ = _pcf.solve_in_field(_pcf.levels(name, EVEN_LM, even), name, (0.0, 0.0, 0.0))
        degeneracies = [d for _, d in ion.get_degeneracies()]
        assert set(degeneracies) == {2}
        assert [s.stop - s.start for s in _levels(E)] == degeneracies
