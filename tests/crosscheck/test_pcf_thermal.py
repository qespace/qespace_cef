"""Thermodynamics, magnetisation and susceptibility against PyCrystalField.

PyCrystalField offers: ``partition_func`` and ``Cp_from_CEF`` of the shifted
energies; ``CFLevels.magnetization`` (+gJ <J>, the moment of the other sign,
CONV-0006); ``susceptibility``, a five-point numerical dM/dB along the field
or a powder average of it; ``susceptibilityPert``, the powder susceptibility
at zero field (CONV-0013). Compared in its definitions, mapped by ``_pcf``
(differences 5, 6, 9, 11). Opt-in: ``uv run --group crosscheck pytest -m crosscheck``.
"""

import pytest

pytest.importorskip("PyCrystalField")

import numpy as np  # noqa: E402
from crosscheck import _pcf  # noqa: E402

import qespace_cft as cft  # noqa: E402

pytestmark = pytest.mark.crosscheck

pcf = _pcf.pcf
SETS = _pcf.random_sets(1)  # one set of all 39 common (l, m) per ion
T_PCF = np.array([1.0, 5.0, 20.0, 100.0, 300.0])  # K, PyCrystalField's
FIELDS_PCF = [(0.3, -0.5, 2.0), (0.0, 4.0, 0.0), (6.0, 0.0, 0.0)]  # T, PyCrystalField's
R_MU = _pcf.MU_B_PCF / cft.constants.mu_B  # dB_ours / dB_pcf, difference 5


def _both(name):
    """(PyCrystalField's CFLevels, diagonalised; our Ion at zero field) of the ion's set."""
    values = SETS[name][0]
    cf = _pcf.levels(name, _pcf.COMMON_LM, values)
    cf.diagonalize()
    return cf, cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(_pcf.COMMON_LM, values))


@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_partition_function_and_heat_capacity(name):
    """partition_func of the shifted energies is our z = sum_n exp(-(E_n - E_0)/k_B T), ln z
    from our free energy (CONV-0014), to 1e-12; Cp_from_CEF / R is our heat capacity in k_B,
    to 1e-12 of its largest value (difference 9). Temperatures mapped (difference 5)."""
    cf, ion = _both(name)
    T = _pcf.temperature_ours(T_PCF)
    t = cft.thermodynamics(ion, T)
    ln_z = (ion.energies[0] - t.free_energy) / (cft.constants.k_B * T)
    Z_pcf = np.array([pcf.partition_func(cf.eigenvalues, x) for x in T_PCF])
    assert np.abs(np.log(Z_pcf) - ln_z).max() <= 1e-12 * max(ln_z.max(), 1.0)
    C_pcf = pcf.Cp_from_CEF(cf.eigenvalues, T_PCF) / _pcf.R_PCF
    assert np.abs(C_pcf - t.heat_capacity).max() <= 1e-12 * t.heat_capacity.max()


@pytest.mark.parametrize("B_pcf", FIELDS_PCF)
@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_magnetization_is_minus_ours(name, B_pcf):
    """magnetization returns +gJ <J>; ours is -gJ <J> (CONV-0006, difference 6), at the same
    Zeeman energy and k_B T: M_pcf = -M, to 1e-12 of the largest |M|."""
    cf, ion = _both(name)
    M_pcf = np.asarray(cf.magnetization(_pcf.IONS[name], T_PCF, list(B_pcf)))  # (5, 3)
    M = cft.magnetization(ion.with_field(_pcf.field_ours(B_pcf)), _pcf.temperature_ours(T_PCF))
    assert np.abs(M_pcf + M).max() <= 1e-12 * np.abs(M).max()


@pytest.mark.parametrize("B_pcf", FIELDS_PCF)
@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_susceptibility_in_a_field_is_minus_ours_along_the_field(name, B_pcf):
    """PyCrystalField's susceptibility with a field vector: dM_pcf/dB along B, by a five-point
    difference (dB = 1e-3 T); ours the formula of the draft CONV-0016, term in <J>
    included: dM_pcf/dB = -(chi @ B_hat) * dB_ours/dB_pcf, to 1e-8 of the largest element
    (the error of the difference, delta^4 and rounding over delta)."""
    cf, ion = _both(name)
    chi_pcf = np.asarray(cf.susceptibility(_pcf.IONS[name], T_PCF, np.array(B_pcf), 1e-3))
    in_field = ion.with_field(_pcf.field_ours(B_pcf))
    chi = cft.susceptibility(in_field, _pcf.temperature_ours(T_PCF))  # (5, 3, 3)
    B_hat = np.asarray(B_pcf) / np.linalg.norm(B_pcf)
    mine = -(chi @ B_hat) * R_MU
    assert np.abs(chi_pcf - mine).max() <= 1e-8 * np.abs(mine).max()


@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_powder_susceptibility_in_a_field(name):
    """susceptibility with a scalar field B: (dM_x/dB_x at B x_hat + ... ) / 3, five-point;
    ours -(chi_xx(B x_hat) + chi_yy(B y_hat) + chi_zz(B z_hat)) / 3, to 1e-8."""
    cf, ion = _both(name)
    B = 1.0  # T, PyCrystalField's
    powder = np.asarray(cf.susceptibility(_pcf.IONS[name], T_PCF, B, 1e-3))
    T = _pcf.temperature_ours(T_PCF)
    axes = [
        cft.susceptibility(ion.with_field(_pcf.field_ours(B * np.eye(3)[a])), T)[:, a, a]
        for a in range(3)
    ]
    mine = -sum(axes) / 3 * R_MU
    assert np.abs(powder - mine).max() <= 1e-8 * np.abs(mine).max()


def _even(name):
    """(CFLevels, diagonalised; our Ion) of the even ranks of the ion's set: B = 0 is then
    even under time reversal, <J> = 0 (CONV-0013)."""
    values = [v for (l, _), v in zip(_pcf.COMMON_LM, SETS[name][0]) if l % 2 == 0]  # noqa: E741
    cf = _pcf.levels(name, _pcf.EVEN_LM, values)
    cf.diagonalize()
    return cf, cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(_pcf.EVEN_LM, values))


def _powder(ion, T_pcf):
    """Our Tr chi / 3 at zero field in PyCrystalField's units (its mu_B, difference 5)."""
    chi = cft.susceptibility(ion, _pcf.temperature_ours(T_pcf))
    return np.trace(chi, axis1=-2, axis2=-1) / 3 * R_MU


@pytest.mark.parametrize("name", [n for n in _pcf.IONS if n not in _pcf.KRAMERS])
def test_perturbative_susceptibility_at_zero_field(name):
    """susceptibilityPert: the powder susceptibility at zero field (CONV-0013), Tr chi / 3;
    non-Kramers ions, even ranks, no degenerate level: to 1e-12 of the largest value."""
    cf, ion = _even(name)
    assert all(d == 1 for _, d in ion.get_degeneracies())
    pert = np.asarray(cf.susceptibilityPert(_pcf.IONS[name], T_PCF))
    mine = _powder(ion, T_PCF)
    assert np.abs(pert - mine).max() <= 1e-12 * mine.max()


@pytest.mark.parametrize("name", _pcf.KRAMERS)
def test_perturbative_susceptibility_fails_for_kramers_ions(name):
    """Difference 11: within each Kramers doublet susceptibilityPert divides p_j - p_i by
    E_i - E_j: NaN where the two energies are bit-equal, off by up to 10 % where they differ
    by rounding. Ours is finite. If PyCrystalField fixes it, this test fails and the
    comparison above can take the Kramers ions."""
    cf, ion = _even(name)
    with np.errstate(invalid="ignore", divide="ignore"):
        pert = np.asarray(cf.susceptibilityPert(_pcf.IONS[name], T_PCF))
    mine = _powder(ion, T_PCF)
    assert np.all(np.isfinite(mine))
    assert np.any(np.isnan(pert)) or np.abs(pert / mine - 1).max() > 1e-6


@pytest.mark.parametrize("name", [n for n in _pcf.IONS if n not in _pcf.KRAMERS])
def test_odd_ranks_give_a_moment_at_zero_field(name):
    """With parameters of odd rank (odd under time reversal) <J> != 0 at B = 0, and the term
    -gJ^2 muB <J_a><J_b> / k_B T of the draft CONV-0016 doesn't vanish; susceptibilityPert,
    CONV-0013's formula, leaves it out. So susceptibilityPert = Tr chi / 3 + gJ^2 muB
    |<J>|^2 / (3 k_B T), <J> = -M / gJ from our magnetization, to 1e-10."""
    cf, ion = _both(name)
    assert all(d == 1 for _, d in ion.get_degeneracies())
    T = _pcf.temperature_ours(T_PCF)
    gJ = ion.ion_data.gJ
    mean_J = -cft.magnetization(ion, T) / gJ  # (5, 3)
    term = gJ**2 * cft.constants.mu_B * (mean_J**2).sum(-1) / (3 * cft.constants.k_B * T) * R_MU
    assert term.max() > 1e-3 * _powder(ion, T_PCF).max()  # the term matters here
    pert = np.asarray(cf.susceptibilityPert(_pcf.IONS[name], T_PCF))
    expected = _powder(ion, T_PCF) + term
    assert np.abs(pert - expected).max() <= 1e-10 * expected.max()
