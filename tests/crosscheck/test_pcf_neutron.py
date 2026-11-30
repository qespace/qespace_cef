"""Neutron spectra against PyCrystalField (CONV-0007, CONV-0014).

PyCrystalField's intensities are p_i sum_a |<i|J_a|f>|^2, from the real part
of its eigenvectors, without the factors of the cross section; its spectra
put k_f/k_i on them, and the 2D one the form factor F^2 and a Debye-Waller
factor (``_pcf``, differences 7, 8, 12, 13). It has no single-crystal cross
section. Opt-in: ``uv run --group crosscheck pytest -m crosscheck``.
"""

import pytest

pytest.importorskip("PyCrystalField")

import contextlib  # noqa: E402
import io  # noqa: E402

import numpy as np  # noqa: E402
from crosscheck import _pcf  # noqa: E402

import qespace_cft as cft  # noqa: E402
from qespace_cft.ion import _levels  # noqa: E402

with contextlib.redirect_stdout(io.StringIO()):
    from pcf_lib.form_factors import RE_FormFactor  # noqa: E402

pytestmark = pytest.mark.crosscheck

# Cosine type only (m >= 0) and fields along x or z: a real Hamiltonian with real
# eigenvectors, where PyCrystalField's intensities hold (difference 7).
COSINE_LM = [(l, m) for l, m in _pcf.EVEN_LM if m >= 0]  # noqa: E741
SETS = _pcf.random_sets(1, COSINE_LM, seed=20261201)
REAL_FIELDS_PCF = [(0.0, 0.0, 0.0), (0.0, 0.0, 2.0), (3.0, 0.0, 0.0)]  # T, PyCrystalField's
T_PCF = 10.0  # K, PyCrystalField's (its k_B of the spectra, difference 5)
E_INCIDENT = 60.0  # meV, test value


def _both(name, B_pcf, indices=COSINE_LM, values=None):
    """PyCrystalField's CFLevels in the field (diagonalised) and our Ion, the same set."""
    values = SETS[name][0] if values is None else values
    cf = _pcf.levels(name, indices, values)
    field = _pcf.pcf.CFLevels.Hamiltonian(_pcf.hamiltonian_in_field(cf, name, B_pcf))
    field.diagonalize()
    ion = cft.Ion(cft.IonData(name), cft.CrystalFieldParameters(indices, values))
    return field, ion.with_field(_pcf.field_ours(B_pcf))


def _by_levels(w, E):
    """w [i, f] summed over each pair of levels of E (CONV-0015, CONV-0014)."""
    blocks = _levels(E)
    return np.array([[w[si, sf].sum() for sf in blocks] for si in blocks])


@pytest.mark.parametrize("B_pcf", REAL_FIELDS_PCF)
@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_transition_intensities_equal_for_real_eigenvectors(name, B_pcf):
    """transitionIntensity(i, f, T) = p_i sum_a |<i|J_a|f>|^2 = sum_a W_if^aa of our
    scattering_weights, summed over each pair of levels, to 1e-12 of the largest; a real
    Hamiltonian (cosine type, B along x or z)."""
    field, ion = _both(name, B_pcf)
    assert np.abs(np.asarray(field.eigenvectors).imag).max() == 0
    T = _pcf.temperature_ours(T_PCF, _pcf.K_B_PCF_SPECTRA)
    mine = np.einsum("ifaa->if", cft.scattering_weights(ion, T)).real
    dim = len(ion.energies)
    theirs = np.array(
        [[field.transitionIntensity(i, f, T_PCF) for f in range(dim)] for i in range(dim)]
    )
    a, b = _by_levels(mine, ion.energies), _by_levels(theirs, ion.energies)
    assert np.abs(a - b).max() <= 1e-12 * a.max()


def test_transition_intensities_of_a_complex_hamiltonian_break_the_sum_rule():
    """Difference 7: for complex eigenvectors (sine type) PyCrystalField keeps their real
    part only; its intensities no longer sum to J(J+1) (CONV-0007), ours do. Ho3+."""
    indices, values = [(2, 0), (2, -2), (4, 3), (6, -5)], [0.1, 0.05, 2e-3, 2e-5]  # meV
    field, ion = _both("Ho", (0.0, 0.0, 0.0), indices, values)
    J = ion.ion_data.J
    dim = len(ion.energies)
    theirs = sum(field.transitionIntensity(i, f, T_PCF) for i in range(dim) for f in range(dim))
    mine = np.einsum("ifaa->", cft.scattering_weights(ion, 10.0)).real
    assert mine == pytest.approx(J * (J + 1), rel=1e-12)
    assert abs(theirs / (J * (J + 1)) - 1) > 0.1


@pytest.mark.parametrize("B_pcf", REAL_FIELDS_PCF[:2])
@pytest.mark.parametrize("name", list(_pcf.IONS))
def test_powder_spectrum_equals_our_powder_cross_section(name, B_pcf):
    """neutronSpectrum, as δ-peaks (a lineshape 1 at the excitation, 0 elsewhere): at each
    excitation energy eps, the sum over its pairs of p_i sum_a |<i|J_a|f>|^2 k_f/k_i, for
    p_i > 1e-3 only (difference 7). Ours: cross_section_powder divided by
    (gamma r0)^2 (gJ F/2)^2 (2/3) at |Q| = 0 (F(0) of the table, no Debye-Waller), the same pairs; to
    1e-12 of the largest. Checks k_f/k_i = sqrt(1 - eps/E_i) and the 2/3 of the powder."""
    field, ion = _both(name, B_pcf)
    T = _pcf.temperature_ours(T_PCF, _pcf.K_B_PCF_SPECTRA)
    w = cft.cross_section_powder(ion, T, 0.0, E_INCIDENT)
    gJ = ion.ion_data.gJ
    F0 = ion.ion_data.form_factor(0.0)  # the tabulated coefficients sum to 1 within 1e-3
    w = w / (cft.constants.gamma_r0_sq * (gJ * F0 / 2) ** 2 * 2 / 3)
    p = cft.boltzmann_population(ion, T)
    eps = ion.excitation_energies
    keep = (p[:, np.newaxis] > 1e-3) & (eps < E_INCIDENT)
    tolerance = 1e-9 * max(np.ptp(ion.energies), 1.0)  # meV, to group equal excitations
    excitations = np.sort(eps[keep])
    starts = np.concatenate([[True], np.diff(excitations) > tolerance])
    energies = excitations[starts]  # one excitation of each group, not rounded: k_f/k_i there

    def peak(x, x0):
        return (np.abs(x) < tolerance).astype(float)

    theirs = _pcf.pcf.CFLevels.neutronSpectrum_customLineshape(
        field, energies, T_PCF, E_INCIDENT, peak
    )
    mine = np.array([w[keep & (np.abs(eps - e) < tolerance)].sum() for e in energies])
    assert np.abs(mine - theirs).max() <= 1e-12 * mine.max()


@pytest.mark.parametrize("name", [n for n in _pcf.IONS if n != "Ce"])
def test_form_factor_squared_equals_ours(name):
    """RE_FormFactor is F^2 (difference 8): equal to our form_factor squared, |Q| = 0 ... 12
    1/A, to 1e-14 (the same dipole formula and table)."""
    Q = np.linspace(0.0, 12.0, 121)
    ours = cft.IonData(name).form_factor(Q) ** 2
    assert np.abs(RE_FormFactor(Q, _pcf.IONS[name]) - ours).max() <= 1e-14


def test_form_factor_of_ce3_is_missing():
    """Difference 12: PyCrystalField's table has no Ce3+; ours has it, F(0) = 1."""
    with pytest.raises(IndexError):
        RE_FormFactor(np.array([1.0]), "Ce3+")
    assert cft.IonData("Ce").form_factor(0.0) == pytest.approx(1.0, abs=1e-2)


def test_debye_waller_factor_of_the_2d_spectrum_has_the_other_sign():
    """Difference 8: neutronSpectrum2D scales by exp(+Q^2 u^2 / 3), u its DebyeWaller; CONV-0007
    and ours have exp(-Q^2 <u^2> / 3). The ratio with and without u is exp(+Q^2 u^2 / 3)."""
    field, ion = _both("Yb", (0.0, 0.0, 0.0))
    E = np.linspace(1.0, 20.0, 40)  # meV
    Q = np.array([1.0, 3.0])  # 1/A
    u = 0.1  # A

    def gauss(x):
        return 0.5 + 0 * x

    with_u = field.neutronSpectrum2D(E, Q, T_PCF, E_INCIDENT, gauss, 0.1, "Yb3+", DebyeWaller=u)
    without = field.neutronSpectrum2D(E, Q, T_PCF, E_INCIDENT, gauss, 0.1, "Yb3+", DebyeWaller=0)
    ratio = with_u[without > 0] / without[without > 0]
    expected = np.broadcast_to(np.exp(+(Q**2) * u**2 / 3), without.shape)[without > 0]
    assert np.allclose(ratio, expected, rtol=1e-12, atol=0)
    ours = cft.cross_section_powder(ion, 10.0, Q, E_INCIDENT, u2=u**2)
    ours_0 = cft.cross_section_powder(ion, 10.0, Q, E_INCIDENT, u2=0.0)
    ok = np.isfinite(ours) & (ours_0 > 0)
    ratio_ours = ours[ok] / ours_0[ok]
    assert np.allclose(
        ratio_ours, np.broadcast_to(np.exp(-(Q**2) * u**2 / 3)[:, None, None], ours.shape)[ok]
    )


def test_no_single_crystal_cross_section():
    """Difference 13 (AUDIT T2, P23): CFLevels offers no spectrum for a Q direction; its
    neutron methods take |Q| at most."""
    methods = [m for m in dir(_pcf.pcf.CFLevels) if "eutron" in m or "ransition" in m]
    assert methods and not any("Qxyz" in m or "crystal" in m.lower() for m in methods)
