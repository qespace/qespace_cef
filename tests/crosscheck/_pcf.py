"""PyCrystalField built from the same ion and parameters as ``qespace_cft``, mapped to ours.

The one place where the conventions of the two codes meet. PyCrystalField
(asche1/PyCrystalField, ``de5abbf``, the dependency group ``crosscheck``)
is an independent code; every difference to ``qespace_cft`` found so far is
named here, with the CONV it touches and PyCrystalField's own definition:

1. Basis order (CONV-0005). Ours is m = J, J-1, ..., -J; PyCrystalField's
   ``Operator`` has ``m = np.arange(-J, J + 1)``, ascending. Matrices and
   kets are mapped by reversing the basis (``to_ours``).
2. O_0^0 (CONV-0001, CONV-0014). Ours is the identity, so B00 shifts every
   energy; PyCrystalField's ``StevensOp(J, 0, 0)`` is the zero matrix. B00
   is not given to PyCrystalField; the energies differ by B00.
3. Rank 5. ``StevensOp`` implements l = 1, 2, 3, 4, 6 only; an index of
   rank 5 is refused here (``ValueError``).
4. Energies (CONV-0014). ``eigenvalues`` are shifted to the ground state;
   ``eigenvaluesNoNorm`` are the eigenvalues as written, which are ours.
5. Constants (CONV-0003). PyCrystalField writes its own: mu_B =
   5.7883818012e-2 meV/T, k_B = 8.6173303e-2 meV/K (magnetization,
   susceptibility, partition_func, Cp_from_CEF), and k_B = 8.61733e-2 meV/K
   (transitionIntensity and the neutron spectra); ours are CODATA 2022.
   They are mapped, not tolerated: a field B of PyCrystalField is ours at
   ``B * MU_B_PCF / cft.constants.mu_B`` (the same Zeeman energy), a
   temperature T at ``T * K_B / cft.constants.k_B`` (the same k_B T).
6. The moment (CONV-0006). Both write the Zeeman term +gJ muB J.B, but
   ``magnetization`` returns +gJ <J>, the moment of the other convention;
   ours is -gJ <J>. So PyCrystalField's M is minus ours, and its
   ``susceptibility`` (a numerical dM/dB) minus ours too.
7. Neutron intensities (CONV-0007). ``transitionIntensity(i, j, T)`` is
   p_i sum_a |<i|J_a|j>|^2, with no (gamma r0)^2, no (gJ/2)^2, no 2/3 and
   no form factor, computed from ``eigenvectors.real``: it holds only where
   the eigenvectors are real. The spectra skip initial states with
   p_i <= 1e-3.
8. ``RE_FormFactor`` returns F^2, not F; ``neutronSpectrum2D`` takes the
   Debye-Waller factor as exp(+Q^2 u^2 / 3), with u (not u^2) and the
   opposite sign of CONV-0007's exp(-Q^2 <u^2> / 3).
9. Heat capacity. ``Cp_from_CEF`` is in J/(K mol), R = 8.31432 J/(K mol)
   written in it; ours is in k_B per ion.
10. Eigenvectors of a complex Hamiltonian. ``CFLevels.diagonalize()``, by
    default ``scipy.linalg.eig_banded`` on ``_findbands``, gives the band
    from the upper diagonals of H as the lower band: it solves the complex
    conjugate of H, with the same energies and conjugated eigenvectors (a
    bug of PyCrystalField, test_pcf_levels). ``diagonalize(old=True)``,
    ``scipy.linalg.eigh`` on H, is right; the helper uses it. The
    intensities and the perturbative susceptibility, sums of
    |<i|J_a|j>|^2, don't change under the conjugation; the magnetisation
    diagonalises H itself.
11. ``susceptibilityPert`` (zero field, powder) divides p_j - p_i by
    E_i - E_j for every pair i != j, the two states of a degenerate level
    included: NaN where their energies are bit-equal, and a value up to
    10 % off where they differ by rounding (the quotient cancels). Its
    Curie term is that of the diagonal i = j only. Compared where no level
    is degenerate. It is CONV-0013's formula, without the term in <J> of
    the draft CONV-0016, which isn't zero at B = 0 if parameters of odd
    rank are given.
12. The form factor of Ce3+. ``pcf_lib/RE_formfactors.pck`` has Ce2+ but
    no Ce3+, and ``RE_FormFactor(Q, "Ce3+")`` raises IndexError; for the
    other nine ions its F^2 equals ours squared.
13. No single-crystal cross section. Every neutron spectrum of ``CFLevels``
    sums p_i |<i|J_a|f>|^2 over the three a: the powder's sum, without the
    projector of a Q direction (CONV-0007), so a single crystal can't be
    compared (AUDIT T2, P23).
"""

import contextlib
import io

import numpy as np

import qespace_cft as cft

with contextlib.redirect_stdout(io.StringIO()):  # PyCrystalField prints a banner on import
    import PyCrystalField as pcf
    from pcf_lib.Operators import Operator

PCF_COMMIT = "de5abbfbb70e53c60dd758c4ee1a3246663c8460"

# PyCrystalField's own constants, as written in PyCrystalField.py at PCF_COMMIT.
MU_B_PCF = 5.7883818012e-2  # meV/T, CFLevels.magnetization and susceptibilityPert
K_B_PCF = 8.6173303e-2  # meV/K, magnetization, susceptibility, partition_func, Cp_from_CEF
K_B_PCF_SPECTRA = 8.61733e-2  # meV/K, transitionIntensity and the neutron spectra
R_PCF = 8.31432  # J/(K mol), Cp_from_CEF

# The ten ions of IonData, by their names in PyCrystalField.
IONS = {name: f"{name}3+" for name in ["Ce", "Pr", "Nd", "Sm", "Tb", "Dy", "Ho", "Er", "Tm", "Yb"]}
KRAMERS = ["Ce", "Nd", "Sm", "Dy", "Er", "Yb"]

# Every (l, m) both codes implement: l = 1 ... 4 and 6 (no rank 5 in PyCrystalField, and
# O_0^0 differs, difference 2), m = -l ... l, m < 0 the sine type.
COMMON_LM = [(l, m) for l in (1, 2, 3, 4, 6) for m in range(-l, l + 1)]  # noqa: E741
EVEN_LM = [(l, m) for l, m in COMMON_LM if l % 2 == 0]  # noqa: E741
SCALE = {1: 0.05, 2: 0.5, 3: 5e-3, 4: 5e-3, 6: 5e-5}  # meV, test values of each rank


def random_sets(n_sets, indices=COMMON_LM, seed=20261130):
    """n_sets random parameter sets for each of the ten ions, uniform in +-SCALE, in meV.

    A fixed seed, so every run compares the same sets: {name: (n_sets, K)}.
    """
    rng = np.random.default_rng(seed)
    scale = np.array([SCALE[l] for l, _ in indices])  # noqa: E741
    return {name: rng.uniform(-1, 1, (n_sets, len(indices))) * scale for name in IONS}


def field_ours(Bxyz_pcf):
    """A field of PyCrystalField as ours, in T: the same Zeeman energy (difference 5)."""
    return np.asarray(Bxyz_pcf, dtype=float) * MU_B_PCF / cft.constants.mu_B


def temperature_ours(T_pcf, k_B_pcf=K_B_PCF):
    """A temperature of PyCrystalField as ours, in K: the same k_B T (difference 5)."""
    return np.asarray(T_pcf, dtype=float) * k_B_pcf / cft.constants.k_B


def to_ours(matrix):
    """A matrix in PyCrystalField's basis, m ascending, in ours, m descending (difference 1)."""
    return np.asarray(matrix)[::-1, ::-1]


def label(l, m):  # noqa: E741
    """PyCrystalField's name of B_l^m, e.g. 'B4-3' (``CFLevels.Bdict`` reads l = Bnm[1], m = Bnm[2:])."""
    return f"B{l}{m}"


def levels(name, indices, values):
    """``CFLevels`` of PyCrystalField for one parameter set in meV, without B00 (difference 2).

    Parameters
    ----------
    name : str
        The ion as ``IonData`` names it, e.g. ``"Ho"``.
    indices : sequence of (int, int)
        The (l, m) of the parameters; rank 5 raises (difference 3).
    values : sequence of float
        The Stevens parameters B_l^m in meV (CONV-0001), one set.
    """
    if any(l == 5 for l, _ in indices):  # noqa: E741
        raise ValueError("PyCrystalField has no Stevens operator of rank 5.")
    Bdict = {label(l, m): float(v) for (l, m), v in zip(indices, values) if (l, m) != (0, 0)}  # noqa: E741
    return pcf.CFLevels.Bdict(IONS[name], Bdict)


def hamiltonian_in_field(cf, name, Bxyz_pcf):
    """H + gJ muB J.B in PyCrystalField's basis, with its constants and operators.

    As ``CFLevels.magnetization`` builds it (its step A): the Zeeman term
    +gJ muB J.B, ``LandeGFactor`` and ``MU_B_PCF``.
    """
    J = cf.J
    gJ = pcf.LandeGFactor(IONS[name])
    B = np.asarray(Bxyz_pcf, dtype=float)
    J_ops = [Operator.Jx(J).O, Operator.Jy(J).O, Operator.Jz(J).O]
    return cf.H + gJ * MU_B_PCF * sum(b * Ja for b, Ja in zip(B, J_ops))


def solve_in_field(cf, name, Bxyz_pcf, banded=False):
    """(energies, eigenvectors as columns) of the Hamiltonian in a field, in our basis.

    PyCrystalField's own ``CFLevels.diagonalize`` on ``CFLevels.Hamiltonian``,
    by ``eigh`` (``old=True``) unless ``banded`` (difference 10); energies
    unshifted (``eigenvaluesNoNorm``), the kets of ``eigenvectors`` (rows)
    turned into columns in our basis.
    """
    field = pcf.CFLevels.Hamiltonian(hamiltonian_in_field(cf, name, Bxyz_pcf))
    field.diagonalize(old=not banded)
    return np.asarray(field.eigenvaluesNoNorm), np.asarray(field.eigenvectors)[:, ::-1].T
