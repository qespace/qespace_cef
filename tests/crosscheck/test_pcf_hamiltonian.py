"""The helper that builds PyCrystalField from our inputs: operators and Hamiltonians (CONV-0001, CONV-0005).

Opt-in: ``uv run --group crosscheck pytest -m crosscheck``. PyCrystalField at
``de5abbf`` is an independent code; the conventions it differs in are named
in ``_pcf``.
"""

import pytest

pytest.importorskip("PyCrystalField")

import contextlib  # noqa: E402
import io  # noqa: E402

import numpy as np  # noqa: E402
from crosscheck import _pcf  # noqa: E402

import qespace_cft as cft  # noqa: E402

with contextlib.redirect_stdout(io.StringIO()):
    from pcf_lib.Operators import Operator  # noqa: E402
    from pcf_lib.StevensOperators import StevensOp  # noqa: E402

pytestmark = pytest.mark.crosscheck

# Every (l, m) both codes implement: l = 1 ... 4 and 6, m = -l ... l (no rank 5 in
# PyCrystalField; O_0^0 differs, see test_b00_is_not_given_to_pycrystalfield).
COMMON_LM = [(l, m) for l in (1, 2, 3, 4, 6) for m in range(-l, l + 1)]  # noqa: E741
HO_INDICES = [(2, 0), (2, -2), (4, 3), (4, -4), (6, 6), (6, -5)]
HO_VALUES = [0.1, 0.05, 2e-3, -1e-3, 1e-5, 2e-5]  # meV, test values


@pytest.mark.parametrize("J", [0.5, 2.5, 4.0, 8.0])
def test_j_matrices_equal_after_reversing_the_basis(J):
    """CONV-0005: PyCrystalField's J_x, J_y, J_z equal ours with the basis reversed."""
    for theirs, ours in zip(
        [Operator.Jx(J).O, Operator.Jy(J).O, Operator.Jz(J).O],
        [cft.operators.J_x(J), cft.operators.J_y(J), cft.operators.J_z(J)],
    ):
        assert np.abs(_pcf.to_ours(theirs) - ours).max() <= 1e-14 * J


@pytest.mark.parametrize("J", [2.5, 3.5, 4.0, 6.0, 7.5, 8.0])
def test_stevens_operators_equal_sine_type_included(J):
    """CONV-0001: every O_l^m of both codes, m < 0 the sine type, equal with the basis
    reversed, to 1e-13 of the largest element of each."""
    ops = cft.StevensOperators(J)
    different = []
    for l, m in COMMON_LM:  # noqa: E741
        ours, theirs = ops[l, m], _pcf.to_ours(StevensOp(J, l, m))
        if np.abs(ours - theirs).max() > 1e-13 * max(np.abs(ours).max(), 1.0):
            different.append((l, m))
    assert different == []


def test_hamiltonian_equals_ours():
    """Ho3+, cosine and sine type: H of PyCrystalField equals ours, to 1e-14 of its largest
    element; in a field, with the field mapped to the same Zeeman energy, too."""
    ion = cft.Ion(cft.IonData("Ho"), cft.CrystalFieldParameters(HO_INDICES, HO_VALUES))
    cf = _pcf.levels("Ho", HO_INDICES, HO_VALUES)
    scale = np.abs(ion.hamiltonian).max()
    assert np.abs(ion.hamiltonian - _pcf.to_ours(cf.H)).max() <= 1e-14 * scale
    B = np.array([0.3, -0.5, 2.0])  # T, PyCrystalField's
    in_field = ion.with_field(_pcf.field_ours(B))
    theirs = _pcf.to_ours(_pcf.hamiltonian_in_field(cf, "Ho", B))
    assert np.abs(in_field.hamiltonian - theirs).max() <= 1e-14 * np.abs(theirs).max()


def test_b00_is_not_given_to_pycrystalfield():
    """O_0^0: ours the identity (B00 shifts every energy, CONV-0014), PyCrystalField's the
    zero matrix; the helper leaves B00 out, and the energies differ by B00."""
    assert not np.any(StevensOp(2.5, 0, 0))
    assert np.array_equal(cft.StevensOperators(2.5)[0, 0], np.eye(6))
    B00 = 3.0  # meV
    indices, values = [(0, 0), (2, 0)], [B00, 0.5]
    ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters(indices, values))
    cf = _pcf.levels("Ce", indices, values)
    cf.diagonalize()
    assert np.allclose(ion.energies - cf.eigenvaluesNoNorm, B00, rtol=0, atol=1e-12)


def test_rank_5_is_refused():
    """PyCrystalField's StevensOp implements no rank 5; the helper says so."""
    with pytest.raises(ValueError, match="rank 5"):
        _pcf.levels("Ce", [(5, 0)], [1e-3])


def test_constants_are_mapped_not_tolerated():
    """PyCrystalField's mu_B and k_B differ from CODATA 2022 by 1e-9 to 4e-7 relative; the
    helper maps fields and temperatures so that the energies are the same."""
    assert _pcf.field_ours(1.0) * cft.constants.mu_B == pytest.approx(_pcf.MU_B_PCF, rel=1e-15)
    assert _pcf.temperature_ours(1.0) * cft.constants.k_B == pytest.approx(_pcf.K_B_PCF, rel=1e-15)
    for theirs, ours in [
        (_pcf.MU_B_PCF, cft.constants.mu_B),
        (_pcf.K_B_PCF, cft.constants.k_B),
        (_pcf.K_B_PCF_SPECTRA, cft.constants.k_B),
    ]:
        assert 0 < abs(theirs / ours - 1) < 1e-6
