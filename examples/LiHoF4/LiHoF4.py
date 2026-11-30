"""LiHoF4: crystal-field levels of Ho3+ in a transverse field, 0-10 T.

Goal: reproduce the Zeeman diagram of LiHoF4 for B along x (figure
`LiHoF4-CEF-B-scheme.png`, panel c and the inset with the lowest three
levels) from the crystal-field parameters of Rønnow et al. as listed in
Phys. Rev. B 70, 144411 (2004), "Theory of the magnetic phase diagram of
LiHoF4", Eq. (A3), in K; and check that the operators printed there, Eq.
(A1), are the Stevens operators of CONV-0001.

Reference: as given on the figure: Phys. Rev. B 70, 144411 (2004), Eqs.
(A1)-(A3), citing Rønnow et al. for the parameters. The source of panel c
and of the inset is not named on the figure.

Packages: qespace_cft, numpy, matplotlib (dev group).
    uv run python examples/LiHoF4/LiHoF4.py

Status: runs. The operator check passes; the levels are compared with
values read off the figure by eye (# approx), see the printed table.

CONVs: CONV-0001 (Stevens operators, sine type for m < 0), CONV-0003
(units), CONV-0004 (local frame), CONV-0005 (basis, J matrices), CONV-0006
(Zeeman term; the energies don't depend on its sign), CONV-0014 (energies
not shifted).
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import qespace_cft as cft

HERE = Path(__file__).parent

# --- Parameters ---------------------------------------------------------------
# Phys. Rev. B 70, 144411 (2004), Eq. (A3), in K, "the CFP's proposed by
# Rønnow et al.". Eq. (A2): V_C = B20 O20 + B40 O40 + B60 O60 + B44(C) O44(C)
# + B64(C) O64(C) + B64(S) O64(S). The upper equation on the figure (V_CF)
# also has B44(S) O44(S); Eq. (A3) gives no value for it, so it is left out.
# Index (l, -m) is the sine type of CONV-0001; that it is the paper's (S)
# operator is checked below.
PARAMETERS_K = {
    (2, 0): -0.696,  # B_2^0, Eq. (A3)
    (4, 0): 4.06e-3,  # B_4^0, Eq. (A3)
    (6, 0): 4.64e-6,  # B_6^0, Eq. (A3)
    (4, 4): 0.0418,  # B_4^4(C), Eq. (A3)
    (6, 4): 8.12e-4,  # B_6^4(C), Eq. (A3)
    (6, -4): 1.137e-4,  # B_6^4(S), Eq. (A3)
}

ho = cft.IonData("Ho")
parameters = cft.CrystalFieldParameters(list(PARAMETERS_K), list(PARAMETERS_K.values()), units="K")
K_PER_MEV = 1 / cft.constants.k_B  # k_B in meV/K, CODATA 2022 (package)


# --- Check: Eq. (A1) against StevensOperators (CONV-0001) ----------------------
def ladder_matrices(J):
    """J+, J-, Jz built here from CONV-0005, independently of the package.

    Basis |J>, |J-1>, ..., |-J>; <m+1|J+|m> = sqrt(J(J+1) - m(m+1)).
    Returns three complex arrays of shape (2J+1, 2J+1).
    """
    m = J - np.arange(int(round(2 * J)) + 1)  # J, J-1, ..., -J
    Jp = np.zeros((m.size, m.size), dtype=complex)
    for k in range(1, m.size):  # row k-1 is m[k] + 1
        Jp[k - 1, k] = np.sqrt(J * (J + 1) - m[k] * (m[k] + 1))
    return Jp, Jp.conj().T, np.diag(m).astype(complex)


def operators_eq_a1(J):
    """The six operators as printed in Eq. (A1) of PRB 70, 144411."""
    Jp, Jm, Jz = ladder_matrices(J)
    X = J * (J + 1)
    one = np.eye(Jz.shape[0])
    Jz2 = Jz @ Jz
    Jz4 = Jz2 @ Jz2
    Jz6 = Jz4 @ Jz2
    Jp4 = np.linalg.matrix_power(Jp, 4)
    Jm4 = np.linalg.matrix_power(Jm, 4)
    P64 = 11 * Jz2 - X * one - 38 * one

    def hc(A):  # A + H.c.
        return A + A.conj().T

    return {
        (2, 0): 3 * Jz2 - X * one,
        (4, 0): 35 * Jz4 - 30 * X * Jz2 + 25 * Jz2 - 6 * X * one + 3 * X**2 * one,
        (6, 0): 231 * Jz6
        - 315 * X * Jz4
        + 735 * Jz4
        + 105 * X**2 * Jz2
        - 525 * X * Jz2
        + 294 * Jz2
        - 5 * X**3 * one
        + 40 * X**2 * one
        - 60 * X * one,
        (4, 4): (Jp4 + Jm4) / 2,
        (6, 4): hc((Jp4 + Jm4) @ P64 / 4),
        (6, -4): hc((Jp4 - Jm4) @ P64 / 4j),
    }


def check_operators(J):
    """Largest relative difference of each Eq. (A1) operator to the package's."""
    ops = cft.StevensOperators(J)
    print(f"Eq. (A1) against StevensOperators(J={J}) (CONV-0001):")
    worst = 0.0
    for index, paper in operators_eq_a1(J).items():
        package = ops[index]
        diff = np.abs(paper - package).max() / np.abs(paper).max()
        flipped = np.abs(paper + package).max() / np.abs(paper).max()
        worst = max(worst, diff)
        print(
            f"  O{index}: max|A1 - package| / max|A1| = {diff:.1e}"
            f"   (with the opposite sign: {flipped:.1e})"
        )
    # The J matrices of the package against the ones built here (CONV-0005).
    Jp, Jm, Jz = ladder_matrices(J)
    for name, mine, theirs in (
        ("J+", Jp, cft.operators.J_p(J)),
        ("J-", Jm, cft.operators.J_m(J)),
        ("Jz", Jz, cft.operators.J_z(J)),
    ):
        d = np.abs(mine - theirs).max()
        worst = max(worst, d / np.abs(mine).max())
        print(f"  {name}: max difference {d:.1e}")
    return worst


worst = check_operators(ho.J)
assert worst < 1e-12, "Eq. (A1) is not CONV-0001"
# OPEN: Eq. (A1) writes J+ = Jx + iJy but not the phases of its matrix
# elements; the check assumes Condon-Shortley (CONV-0005), as the paper's
# J_z-diagonal form of O_2^0 ... O_6^0 suggests but does not fix.

# --- Zeeman diagram, B along x -------------------------------------------------
# The paper's x is the field direction of panel c, "B_x" in the inset. It is
# taken as x of the frame of the parameters (CONV-0004), z the fourfold
# axis.
# OPEN: the figure does not say that its x is the x of the parameters'
# frame (the S4 site of LiHoF4 makes x and y equivalent, but not x and
# the a axis rotated by B44(S) = 0).
B = np.linspace(0, 10, 101)  # T
Bxyz = np.column_stack([B, np.zeros_like(B), np.zeros_like(B)])
ion = cft.Ion(ho, parameters, Bxyz)  # N = 101 fields
E_K = ion.energies * K_PER_MEV  # (101, 17), not shifted (CONV-0014)

# The figure's zero is the ground state at B = 0, the same at every field
# (its ground state goes down to about -27 K at 10 T). CONV-0014 keeps the
# eigenvalues unshifted; shifting them by one constant for the plot keeps
# the field dependence.
E0 = E_K[0, 0]
E_plot = E_K - E0

# --- Comparison with the figure -----------------------------------------------
# Read off the figure by eye, in K (# approx: about +-2 K in panel c, +-1 K
# in the inset).
READ_B0 = [0, 0, 11, 32, 71, 83, 110, 329, 405, 407, 410, 420, 438, 443, 470]  # approx
READ_INSET = {0.0: (0.0, 0.0, 10.8), 10.0: (-27.0, -18.0, 19.5)}  # approx

print("\nLevels at B = 0 in K above the ground state (17 states):")
levels = ion.get_degeneracies(index=0)
print("  package:", ", ".join(f"{(e * K_PER_MEV - E0):.1f}({g})" for e, g in levels))
print("  figure (read, approx):", READ_B0)
# Panel c doesn't resolve near-degenerate curves (e.g. 404/410 K), so the
# comparison above is by eye; the inset is compared state by state.
print("\nLowest three states, K, against the inset:")
print(f"  {'B (T)':>6} {'state':>5} {'package':>9} {'figure':>8} {'diff':>7}")
for b, read in READ_INSET.items():
    k = int(np.argmin(np.abs(B - b)))
    for n in range(3):
        print(f"  {b:6.1f} {n:5d} {E_plot[k, n]:9.2f} {read[n]:8.1f} {E_plot[k, n] - read[n]:7.2f}")

print("\nThe two lowest levels at B = 0 (CONV-0011 basis):")
print(cft.Ion(ho, parameters).summary(precision=3).split("E(2)")[0])

# --- Plots ---------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.5), gridspec_kw={"width_ratios": [1.3, 1]})
ax1.plot(B, E_plot)
ax1.set(
    xlabel="B (T), along x", ylabel="E (K)", xlim=(0, 10), title="LiHoF4, Ho3+: the J = 8 multiplet"
)
ax2.plot(B, E_plot[:, 0], "o-", ms=3, label="ground state")
ax2.plot(B, E_plot[:, 1], "s-", ms=3, label="first excited state")
ax2.plot(B, E_plot[:, 2], "D-", ms=3, label="second excited state")
for b, read in READ_INSET.items():
    ax2.plot([b] * 3, read, "kx", ms=8)
ax2.plot([], [], "kx", label="figure (read by eye)")
ax2.set(xlabel="B_x (T)", ylabel="E (K)", xlim=(0, 10), ylim=(-30, 30), title="lowest three levels")
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "LiHoF4-qespace_cft.png", dpi=120)
print(f"\nSaved {HERE / 'LiHoF4-qespace_cft.png'}")
