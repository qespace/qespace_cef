"""NdPd5Al2: crystal-field levels, neutron spectra and susceptibility of Nd3+.

Goal: reproduce Table 2 (energies and wave functions), the INS spectra at
2 K and 80 K with E_i = 13.7 and 28.9 meV, and the inverse susceptibility
in 1 T for H along a and c, from the crystal-field parameters of Table 2
(figure `NdPd5Al2-published.png`).

Reference: as given on the figure: J. Zubáč et al., "Crystal field in
NdPd5Al2 investigated by inelastic neutron scattering", J. Phys.:
Condens. Matter 30, 255801 (2018); Table 2, Fig. 7 and the INS figure.

Packages: qespace_cft, numpy, matplotlib (dev group).
    uv run python examples/NdPd5Al2/NdPd5Al2.py

Status: partial. Energies and wave functions reproduce; the spectra and
χ⁻¹ are single-ion only, with a line width and |Q| taken here (# approx),
and without the paper's molecular field (# WISH).

CONVs: CONV-0001 (Stevens operators), CONV-0003 (units), CONV-0004 (local
frame), CONV-0005 (basis), CONV-0006 (Zeeman term), CONV-0007 (cross
section), CONV-0011 (basis inside a level), CONV-0014 (energies,
excitations as pairs), CONV-0015 (levels), draft CONV-0016
(susceptibility in a field).
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import qespace_cft as cft

HERE = Path(__file__).parent
K_PER_MEV = 1 / cft.constants.k_B  # k_B in meV/K, CODATA 2022 (package)

# --- Parameters ---------------------------------------------------------------
# Table 2 of Zubáč et al. (2018): B20 in K, the others in mK. The package
# takes K, meV or cm^-1, not mK, so mK are converted here (x 1e-3).
PARAMETERS_K = {
    (2, 0): -1.006,  # B_2^0 = -1.006 K, Table 2
    (4, 0): 5.23e-3,  # B_4^0 = 5.23 mK, Table 2
    (4, 4): -91.0e-3,  # B_4^4 = -91.0 mK, Table 2
    (6, 0): -0.802e-3,  # B_6^0 = -0.802 mK, Table 2
    (6, 4): -9.65e-3,  # B_6^4 = -9.65 mK, Table 2
}
# OPEN: the figure does not print the paper's operator convention. Table 2
# uses B_l^m with m >= 0 only, so only the cosine-type operators enter; they
# are taken as CONV-0001's (Stevens, as McPhase). The wave functions below
# test the relative sign of B_4^4 and B_6^4 against B_l^0.

nd = cft.IonData("Nd")
parameters = cft.CrystalFieldParameters(
    list(PARAMETERS_K), list(PARAMETERS_K.values()), units="K", point_group="4mm"
)
ion = cft.Ion(nd, parameters)  # zero field

# --- Table 2: energies and wave functions --------------------------------------
# Rows: E (K), then the coefficients on |9/2>, |7/2>, ..., |-9/2>, the
# basis order of CONV-0005.
TABLE_2 = np.array(
    [
        [198.7, -0.42, 0, 0, 0, 0.85, 0, 0, 0, -0.31, 0],
        [198.7, 0, 0.31, 0, 0, 0, -0.85, 0, 0, 0, 0.42],
        [99.3, 0.28, 0, 0, 0, -0.2, 0, 0, 0, -0.94, 0],
        [99.3, 0, 0.94, 0, 0, 0, 0.2, 0, 0, 0, -0.28],
        [85.9, 0, 0, 0, 0.93, 0, 0, 0, 0.37, 0, 0],
        [85.9, 0, 0, -0.37, 0, 0, 0, -0.93, 0, 0, 0],
        [35.0, 0, 0, 0, -0.37, 0, 0, 0, 0.93, 0, 0],
        [35.0, 0, 0, 0.93, 0, 0, 0, -0.37, 0, 0, 0],
        [0.0, 0, -0.15, 0, 0, 0, -0.48, 0, 0, 0, -0.86],
        [0.0, 0.86, 0, 0, 0, 0.48, 0, 0, 0, 0.15, 0],
    ]
)[::-1]  # ascending energy
paper_E = TABLE_2[:, 0]
paper_vectors = TABLE_2[:, 1:].T  # columns, CONV-0002
paper_vectors = paper_vectors / np.linalg.norm(paper_vectors, axis=0)

levels = ion.get_degeneracies()  # [[E (meV), g], ...], CONV-0015
level_of_state = np.repeat(np.arange(len(levels)), [g for _, g in levels])
E_K = (ion.energies - ion.energies[0]) * K_PER_MEV  # Δ_n, CONV-0014

print("Levels in K above the ground state (Table 2 against qespace_cft):")
print(f"  {'paper':>7} {'package':>9} {'diff':>7}")
for n in range(0, 10, 2):
    print(f"  {paper_E[n]:7.1f} {E_K[n]:9.2f} {E_K[n] - paper_E[n]:7.2f}")

# Inside a Kramers doublet the eigenvectors are any orthonormal pair
# (CONV-0015), so compare what is basis independent: the projector onto
# each level. |P v| = 1 for a paper vector v in the package's level.
U = ion.eigenvectors
print("\nWave functions: |P_level v| for each vector v of Table 2, and the")
print("largest difference of the level projectors (1 = all in the level):")
worst_projector = 0.0
for k in range(len(levels)):
    cols = level_of_state == k
    P = U[:, cols] @ U[:, cols].conj().T
    v = paper_vectors[:, 2 * k : 2 * k + 2]
    P_paper = v @ v.conj().T
    inside = np.linalg.norm(P @ v, axis=0)
    d = np.abs(P - P_paper).max()
    worst_projector = max(worst_projector, d)
    print(f"  {paper_E[2 * k]:6.1f} K: |P v| = {inside.round(4)}, max|P - P_paper| = {d:.3f}")
print(f"  (Table 2 has two decimals; the largest difference is {worst_projector:.3f})")

print("\nThe package's states in the canonical basis of CONV-0011:")
print(ion.summary(precision=2))

# --- INS spectra (CONV-0007) ----------------------------------------------------
# Powder cross section per ion as excitations, broadened here by a Gaussian.
# OPEN: the figure shows neither |Q| nor whether the sample is a powder or
# a single crystal; a powder at |Q| = 1 1/A is taken (# approx).
# WISH: a line shape for the excitations; CONV-0014 leaves it to the user,
# so the Gaussian is in this script. Its FWHM is taken as 4 % of E_i at
# every energy transfer (# approx; the paper's resolution is not on the
# figure).
Q_NORM = 1.0  # 1/A, approx
FWHM_FRACTION = 0.04  # of E_i, approx
eps = ion.excitation_energies  # [i, f], meV
names = ["I", "II", "III", "IV", "V"]


def broadened(w, E_incident, omega):
    """Sum of Gaussians at the excitation energies, barn sr^-1 meV^-1 per ion.

    w : (2J+1, 2J+1) cross-section weights in barn sr^-1 per ion, NaN where
    the neutron can't make the excitation. omega : energies in meV.
    """
    sigma = FWHM_FRACTION * E_incident / (2 * np.sqrt(2 * np.log(2)))
    ok = np.isfinite(w)
    g = np.exp(-0.5 * ((omega[:, None] - eps[ok][None, :]) / sigma) ** 2)
    return g @ w[ok] / (sigma * np.sqrt(2 * np.pi))


def transition_sums(w):
    """Cross section summed over each pair of levels (a -> b), barn sr^-1 per ion."""
    n = len(levels)
    s = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            block = w[np.ix_(level_of_state == a, level_of_state == b)]
            s[a, b] = np.nansum(block)
    return s


TEMPERATURES = [2.0, 80.0]  # K
E_INCIDENT = [13.7, 28.9]  # meV
spectra = {}
print("Cross section of each transition between levels, barn sr^-1 per ion,")
print(f"|Q| = {Q_NORM} 1/A (# approx):")
for Ei in E_INCIDENT:
    w = cft.cross_section_powder(ion, TEMPERATURES, Q_NORM, Ei)  # (2, 10, 10)
    for t, T in enumerate(TEMPERATURES):
        spectra[Ei, T] = w[t]
        s = transition_sums(w[t])
        lines = [
            f"{names[a]}->{names[b]} {s[a, b]:.4f}"
            for a in range(5)
            for b in range(5)
            if a != b and s[a, b] > 1e-4 and np.isfinite(s[a, b])
        ]
        print(f"  E_i = {Ei} meV, T = {T} K: " + ", ".join(lines))

# The figure (bottom left, T = 2 K) shows I->IV about twice I->III in
# height (1.43 against 0.72, read by eye, # approx).
s2 = transition_sums(spectra[13.7, 2.0])
print(
    f"  I->IV / I->III at 2 K, E_i = 13.7 meV: {s2[0, 3] / s2[0, 2]:.2f} (figure, peak heights: about 2.0)"
)

# --- Susceptibility in 1 T (draft CONV-0016) ----------------------------------
# The paper's χ is measured in a field of 1 T; it is taken as M/B from the
# magnetisation at 1 T, and dM/dB at 1 T (CONV-0016) is printed beside it.
# OPEN: the figure doesn't say whether its χ is M/H or dM/dH; M/H is the
# usual magnetometry quantity.
# The local frame: z along c (the fourfold axis), x along a (CONV-0004).
# OPEN: the figure doesn't give the frame of the parameters; z along c is
# the usual setting for the 4/mmm site, and in-plane x along a, not [110].
# WISH: the paper's molecular field (λ_a = -1.36e5, λ_c = -2.24e5 mol m^-3)
# is not in qespace_cft (magnetization_exchange is in the ADR-0013 register
# but not in __all__); single-ion curves only.
# Units: χ in μB/T per ion -> SI molar χ in m^3 mol^-1:
#   χ_mol = μ0 N_A μB χ, with CODATA 2022 values (not in cft.constants):
MU_0 = 1.25663706127e-6  # N A^-2, CODATA 2022
N_A = 6.02214076e23  # mol^-1, exact (SI 2019), CODATA 2022
MU_B_SI = 9.2740100657e-24  # J T^-1, CODATA 2022
TO_M3_PER_MOL = MU_0 * N_A * MU_B_SI  # (m^3 mol^-1) per (μB T^-1 per ion)

T = np.linspace(2, 300, 150)  # K
inverse_chi = {}
for label, direction in (("a", [1.0, 0, 0]), ("c", [0, 0, 1.0])):
    n = np.array(direction)
    in_field = ion.with_field(n * 1.0)  # 1 T
    M = cft.magnetization(in_field, T) @ n  # μB per ion
    chi_MB = M / 1.0  # μB/T
    chi_diff = np.einsum("i,tij,j->t", n, cft.susceptibility(in_field, T), n)
    inverse_chi[label] = 1 / (chi_MB * TO_M3_PER_MOL) / 1e6  # 10^6 mol m^-3
    k = np.argmin(np.abs(T - 300))
    print(
        f"H || {label}, 1 T, 300 K: M/B = {chi_MB[k]:.5f}, dM/dB = {chi_diff[k]:.5f} muB/T; "
        f"1/chi = {inverse_chi[label][k]:.2f} x 10^6 mol m^-3"
    )
# Read by eye at 300 K (# approx): a about 15.3, c about 14.3 x 10^6 mol m^-3.
print("  figure at 300 K (read, approx): a 15.3, c 14.3 x 10^6 mol m^-3")

# --- Plots ---------------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(11, 8))
ax = axes[0, 0]
for Ei, lo, hi in ((13.7, -10, 10.5), (28.9, 10.5, 20)):
    omega = np.linspace(lo, hi, 600)
    for T_, style in ((2.0, "k-"), (80.0, "C1--")):
        ax.plot(
            omega,
            broadened(spectra[Ei, T_], Ei, omega),
            style,
            label=f"{T_:g} K" if Ei == 13.7 else None,
        )
ax.axvline(10.5, color="0.5", ls=":")
ax.set(
    xlabel="ħω (meV)",
    ylabel="d²σ/dΩdE (barn sr⁻¹ meV⁻¹ per ion)",
    title="E_i = 13.7 | 28.9 meV, powder, |Q| = 1 Å⁻¹",
)
# Label the transitions at their energies (CONV-0014).
level_E = np.array([e for e, _ in levels]) - levels[0][0]
ymax = ax.get_ylim()[1]
for a, b in ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)):
    x = level_E[b] - level_E[a]
    ax.text(
        x, ymax * 0.95, f"{names[a]}→{names[b]}", rotation=90, ha="center", va="top", fontsize=7
    )
ax.legend()

ax = axes[0, 1]
omega = np.linspace(1, 10.5, 400)
for T_ in (2, 10, 15, 20, 40, 80):
    w = cft.cross_section_powder(ion, float(T_), Q_NORM, 13.7)
    ax.plot(omega, broadened(w, 13.7, omega), label=f"{T_} K")
ax.set(xlabel="ħω (meV)", ylabel="barn sr⁻¹ meV⁻¹ per ion", title="E_i = 13.7 meV")
ax.legend(fontsize=8)

ax = axes[1, 0]
ax.plot(T, inverse_chi["a"], "b-", label="H ∥ a (single ion)")
ax.plot(T, inverse_chi["c"], "k-", label="H ∥ c (single ion)")
ax.plot([300, 300], [15.3, 14.3], "x", color="r", label="figure at 300 K (read)")
ax.set(
    xlabel="T (K)", ylabel="χ⁻¹ (10⁶ mol m⁻³)", title="μ0H = 1 T, M/B", xlim=(0, 300), ylim=(0, 16)
)
ax.legend()

ax = axes[1, 1]
for n in range(0, 10, 2):
    ax.hlines(paper_E[n], 0, 0.8, color="r")
    ax.hlines(E_K[n], 1.2, 2.0, color="k")
ax.set(xticks=[0.4, 1.6], xticklabels=["Table 2", "qespace_cft"], ylabel="E (K)", title="levels")
fig.tight_layout()
fig.savefig(HERE / "NdPd5Al2-qespace_cft.png", dpi=110)
print(f"\nSaved {HERE / 'NdPd5Al2-qespace_cft.png'}")
