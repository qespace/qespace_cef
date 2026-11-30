"""NdRhIn5: crystal-field levels, susceptibility, magnetisation and heat capacity of Nd3+.

Goal: reproduce the table of energies and wave functions, χ(T) and 1/χ(T)
for [100] and [001], M(H) at 1.3 K up to 50 T and the heat capacity and
entropy, from the crystal-field parameters of the table (figure
`NdRhIn5-Hieu-JPSJ-2007.png`, part (C) NdRhIn5).

Reference: as given on the figure: Hieu et al., J. Phys. Soc. Jpn.
(2007); the figure shows no title, volume or page.

Packages: qespace_cft, numpy, matplotlib (dev group).
    uv run python examples/NdRhIn5/NdRhIn5.py

Status: partial. Energies and wave functions reproduce; χ, M(H), C and S
are single-ion curves, without the paper's molecular field λ, its χ0 and
the antiferromagnetic order (# WISH).

CONVs: CONV-0001 (Stevens operators), CONV-0003 (units), CONV-0004 (local
frame), CONV-0005 (basis), CONV-0006 (Zeeman term), CONV-0011 (basis
inside a level), CONV-0013 (χ at zero field), CONV-0014 (energies),
CONV-0015 (levels), draft CONV-0016 (χ in a field, not used here).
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
# The table on the figure, "CEF parameters", in K.
PARAMETERS_K = {
    (2, 0): -1.21,  # B_2^0, figure table
    (4, 0): -0.013,  # B_4^0, figure table
    (4, 4): 0.03,  # B_4^4, figure table
    (6, 0): 0.0019,  # B_6^0, figure table
    (6, 4): -0.003,  # B_6^4, figure table
}
# OPEN: the figure doesn't print the paper's operator convention; with
# m >= 0 only the cosine-type operators enter, taken as CONV-0001's. The
# wave functions below test the relative sign of B_4^4 and B_6^4.

nd = cft.IonData("Nd")
parameters = cft.CrystalFieldParameters(
    list(PARAMETERS_K), list(PARAMETERS_K.values()), units="K", point_group="4mm"
)
ion = cft.Ion(nd, parameters)  # zero field

# --- The table: energies and wave functions ------------------------------------
# Rows: E (K), then the coefficients on |9/2>, |7/2>, ..., |-9/2>, the
# basis order of CONV-0005.
TABLE = np.array(
    [
        [226.2, 0, 0, -0.930, 0, 0, 0, -0.368, 0, 0, 0],
        [226.2, 0, 0, 0, -0.368, 0, 0, 0, -0.930, 0, 0],
        [163.6, 0, 0, -0.368, 0, 0, 0, 0.930, 0, 0, 0],
        [163.6, 0, 0, 0, 0.930, 0, 0, 0, -0.368, 0, 0],
        [68.3, 0.925, 0, 0, 0, -0.380, 0, 0, 0, -0.015, 0],
        [68.3, 0, -0.015, 0, 0, 0, -0.380, 0, 0, 0, 0.925],
        [22.5, 0.380, 0, 0, 0, 0.918, 0, 0, 0, 0.111, 0],
        [22.5, 0, 0.111, 0, 0, 0, 0.918, 0, 0, 0, 0.380],
        [0.0, 0, -0.994, 0, 0, 0, 0.109, 0, 0, 0, 0.028],
        [0.0, -0.028, 0, 0, 0, -0.109, 0, 0, 0, 0.994, 0],
    ]
)[::-1]  # ascending energy
paper_E = TABLE[:, 0]
paper_vectors = TABLE[:, 1:].T  # columns, CONV-0002
paper_vectors = paper_vectors / np.linalg.norm(paper_vectors, axis=0)

levels = ion.get_degeneracies()  # CONV-0015
level_of_state = np.repeat(np.arange(len(levels)), [g for _, g in levels])
E_K = (ion.energies - ion.energies[0]) * K_PER_MEV  # Δ_n, CONV-0014

print("Levels in K above the ground state (table against qespace_cft):")
print(f"  {'paper':>7} {'package':>9} {'diff':>7}")
for n in range(0, 10, 2):
    print(f"  {paper_E[n]:7.1f} {E_K[n]:9.2f} {E_K[n] - paper_E[n]:7.2f}")

# Inside a Kramers doublet only the projector is basis independent
# (CONV-0015): |P v| = 1 for a paper vector v in the package's level.
U = ion.eigenvectors
print("\nWave functions: |P_level v| for each vector v of the table, and the")
print("largest difference of the level projectors:")
worst_projector = 0.0
for k in range(len(levels)):
    cols = level_of_state == k
    P = U[:, cols] @ U[:, cols].conj().T
    v = paper_vectors[:, 2 * k : 2 * k + 2]
    d = np.abs(P - v @ v.conj().T).max()
    worst_projector = max(worst_projector, d)
    print(
        f"  {paper_E[2 * k]:6.1f} K: |P v| = {np.linalg.norm(P @ v, axis=0).round(4)}, max|P - P_paper| = {d:.4f}"
    )
print(f"  (the table has three decimals; the largest difference is {worst_projector:.4f})")

print("\nThe package's states in the canonical basis of CONV-0011:")
print(ion.summary(precision=3))

# --- Units ----------------------------------------------------------------------
# Not in cft.constants; CODATA 2022 (NIST, https://physics.nist.gov/cuu/Constants/):
N_A = 6.02214076e23  # mol^-1, exact
K_B_SI = 1.380649e-23  # J K^-1, exact
MU_B_CGS = 9.2740100657e-21  # erg G^-1 (= emu), CODATA 2022 value of μB in J/T x 1e3
R = N_A * K_B_SI  # J K^-1 mol^-1
# χ in μB/T per ion -> emu mol^-1 (Oe^-1): N_A μB(emu) χ / (10^4 Oe per T)
EMU_PER_MOL = N_A * MU_B_CGS / 1e4

# --- Susceptibility at zero field (CONV-0013) ----------------------------------
# OPEN: the figure doesn't give the measuring field; χ is taken at B = 0,
# the linear response of CONV-0013.
# Frame: z along [001] (the fourfold axis), x along [100] (CONV-0004).
# OPEN: the figure doesn't state the frame of the parameters; z along c is
# the usual setting of the 4/mmm site.
# WISH: the paper's λ (λ_xy = -7.5, λ_z = -4.0 (emu/mol)^-1) and χ0
# (χ0^xy = -3.0e-4, χ0^z = -5.0e-4 emu/mol) are not single-ion; there is no
# mean-field susceptibility in qespace_cft. Single-ion curves only.
T = np.linspace(2, 300, 300)  # K
chi = cft.susceptibility(ion, T)  # (300, 3, 3) μB/T per ion
chi_100 = chi[:, 0, 0] * EMU_PER_MOL
chi_001 = chi[:, 2, 2] * EMU_PER_MOL
k300 = -1
print(f"chi at 300 K, emu/mol: [100] {chi_100[k300]:.5f}, [001] {chi_001[k300]:.5f}")
print(f"1/chi at 300 K, mol/emu: [100] {1 / chi_100[k300]:.1f}, [001] {1 / chi_001[k300]:.1f}")
# Read by eye at 300 K (# approx): [100] about 205, [001] about 188 mol/emu.
print("  figure at 300 K (read, approx): [100] 205, [001] 188 mol/emu (with lambda and chi0)")

# --- Magnetisation at 1.3 K (CONV-0006) ----------------------------------------
# WISH: the paper's M(H) includes the molecular field and the metamagnetic
# steps of the ordered state; single-ion curves only.
B = np.linspace(0, 50, 201)  # T, B = μ0 H
M_curves = {}
for label, n in (("[100]", np.array([1.0, 0, 0])), ("[001]", np.array([0, 0, 1.0]))):
    in_field = ion.with_field(np.outer(B, n))  # N = 201 fields
    M_curves[label] = cft.magnetization(in_field, 1.3) @ n  # (201,) μB per ion
for label, M in M_curves.items():
    print(
        f"M at 1.3 K along {label}: "
        + ", ".join(f"{b:g} T {M[np.argmin(abs(B - b))]:.2f}" for b in (1, 10, 20, 30, 50))
        + " muB/Nd"
    )
# Read by eye (# approx): [001] calculated 2.5 μB at every field; [100]
# calculated about 0.8 at 22 T, 2.0 at 35 T, 2.45 at 50 T.
print(
    "  figure (calculated lines, read, approx): [001] 2.5 flat; [100] 0.8 at 22 T, 2.0 at 35 T, 2.45 at 50 T"
)

# --- Heat capacity and entropy -------------------------------------------------
# WISH: the antiferromagnetic transition at T_N and the phonons (YRhIn5)
# are not single-ion; only the Schottky part is computed.
T_C = np.linspace(0.5, 80, 300)  # K
th = cft.thermodynamics(ion, T_C)
C = th.heat_capacity * R  # J K^-1 mol^-1
S = th.entropy * R  # J K^-1 mol^-1
for t in (10, 40, 80):
    k = np.argmin(abs(T_C - t))
    print(
        f"T = {t} K: C_mag = {C[k]:.2f} J/(K mol), C_mag/T = {C[k] / T_C[k]:.4f} J/(K^2 mol), S_mag = {S[k]:.2f} J/(K mol)"
    )
print(
    f"  S at the lowest T: {S[0]:.2f} = R ln 2 {R * np.log(2):.2f}; R ln 10 = {R * np.log(10):.2f} J/(K mol)"
)
# Read by eye (# approx): the calculated S_mag starts at about 5.8 and
# reaches about 17.8 J/(K mol) at 80 K.
print("  figure (calculated S_mag, read, approx): 5.8 at 0 K, 17.8 at 80 K")

# --- Plots ---------------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(14, 8))
ax = axes[0, 0]
ax.plot(T, chi_100, "C0-", label="χ [100]")
ax.plot(T, chi_001, "C3-", label="χ [001]")
ax.set(
    xlabel="T (K)", ylabel="χ (emu/mol)", title="single ion, B = 0", xlim=(0, 300), ylim=(0, 0.1)
)
axr = ax.twinx()
axr.plot(T, 1 / chi_100, "C0--", label="1/χ [100]")
axr.plot(T, 1 / chi_001, "C3--", label="1/χ [001]")
axr.plot([300, 300], [205, 188], "kx", label="figure at 300 K (read)")
axr.set(ylabel="1/χ (mol/emu)", ylim=(0, 220))
ax.legend(loc="upper center")
axr.legend(loc="center right", fontsize=8)

ax = axes[0, 1]
ax.plot(B, M_curves["[001]"], "C3-", label="H ∥ [001]")
ax.plot(B, M_curves["[100]"], "C0-", label="H ∥ [100]")
ax.plot([22, 35, 50], [0.8, 2.0, 2.45], "kx", label="figure, [100] line (read)")
ax.set(
    xlabel="μ0H (T)", ylabel="M (μB/Nd)", title="T = 1.3 K, single ion", xlim=(0, 50), ylim=(0, 3)
)
ax.legend()

ax = axes[0, 2]
for n in range(0, 10, 2):
    ax.hlines(paper_E[n], 0, 0.8, color="r")
    ax.hlines(E_K[n], 1.2, 2.0, color="k")
ax.set(xticks=[0.4, 1.6], xticklabels=["table", "qespace_cft"], ylabel="E (K)", title="levels")

ax = axes[1, 0]
ax.plot(T_C, C)
ax.set(xlabel="T (K)", ylabel="C_mag (J/K mol)", title="Schottky, single ion")
ax = axes[1, 1]
ax.plot(T_C, C / T_C)
ax.set(xlabel="T (K)", ylabel="C_mag/T (J/K² mol)")
ax = axes[1, 2]
ax.plot(T_C, S, label="single ion")
ax.axhline(R * np.log(10), ls="--", color="k", label="R ln 10")
ax.plot([0, 80], [5.8, 17.8], "kx", label="figure, calculated (read)")
ax.set(xlabel="T (K)", ylabel="S_mag (J/K mol)", ylim=(0, 20))
ax.legend()
fig.suptitle("NdRhIn5, Nd3+: qespace_cft")
fig.tight_layout()
fig.savefig(HERE / "NdRhIn5-qespace_cft.png", dpi=110)
print(f"\nSaved {HERE / 'NdRhIn5-qespace_cft.png'}")
