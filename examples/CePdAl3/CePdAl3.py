"""CePdAl3: crystal-field levels, neutron spectra and their Q-direction dependence for Ce3+.

Goal: reproduce Table II (parameters, levels, eigenvectors), the powder
spectra S(E) at 1.5-150 K (panel e of the spectra figure) and Fig. 9 (the
spectral weight of the 2.05 and 7.05 meV levels in the (hkh) plane at
10 K, panels c and d, and its dependence on the angle phi, panels e and f)
from the figure `CePdAl3-Stekiel.png`; compare the (hkh) maps with
`CePdAl3-TOF-spectra.png`, computed earlier by the maintainer with older
code and parameters (energies 2.08 and 7.15 meV).

Reference: Stekiel et al., Physical Review Research 6, 023117 (2024),
doi:10.1103/PhysRevResearch.6.023117 (given by the maintainer; the
figure shows no reference): Table II and Fig. 9.

Packages: qespace_cft, numpy, matplotlib (dev group).
    uv run python examples/CePdAl3/CePdAl3.py

Status: partial. Levels and eigenvectors reproduce. The spectra and the
maps rest on a frame, an (hkh) setting, E_i, |Q| and a line width taken
here (# OPEN, # approx).

CONVs: CONV-0001 (Stevens operators), CONV-0002 (eigenvectors as
columns), CONV-0003 (units), CONV-0004 (local frame), CONV-0005 (basis),
CONV-0007 (cross section), CONV-0011 (basis inside a level), CONV-0014
(energies, excitations as pairs, sums over an energy window), CONV-0015
(levels).
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import qespace_cft as cft

HERE = Path(__file__).parent

# --- Parameters ---------------------------------------------------------------
# Table II of Stekiel et al., Phys. Rev. Research 6, 023117 (2024),
# doi:10.1103/PhysRevResearch.6.023117, in meV; the uncertainty of the
# last digits in brackets as printed.
PARAMETERS_MEV = {
    (2, 0): 0.224,  # B_2^0 = 0.224(16) meV, Table II
    (2, 2): -0.200,  # B_2^2 = -0.200(27) meV, Table II
    (4, 0): 0.01408,  # B_4^0 = 0.01408(44) meV, Table II
    (4, 2): -0.0458,  # B_4^2 = -0.0458(46) meV, Table II
    (4, 4): 0.015,  # B_4^4 = 0.015(10) meV, Table II
}
# OPEN: the figure doesn't print the operator convention; with m >= 0 only
# the cosine-type operators enter, taken as CONV-0001's.

ce = cft.IonData("Ce")
parameters = cft.CrystalFieldParameters(
    list(PARAMETERS_MEV), list(PARAMETERS_MEV.values()), units="meV"
)
ion = cft.Ion(ce, parameters)  # zero field

# --- Table II: levels and eigenvectors ------------------------------------------
# Columns |+-5/2>, |+-1/2>, |-+3/2>, E (meV). The caption writes
# Gamma+ = a|5/2> + b|3/2> + c|-1/2>, the column headers a|5/2> + b|1/2> +
# c|-3/2>. With only even m in the Hamiltonian a state mixes m differing by
# 2 or 4 (5/2, 1/2, -3/2), never by 1, so the caption can't describe an
# eigenvector of these parameters.
# OPEN: the caption and the column headers of Table II disagree; the
# headers are used, and the caption's reading is tested below.
TABLE_II = {  # E (meV): (alpha, beta, gamma)
    0.0: (0.096, 0.105, -0.990),
    2.05: (0.415, 0.900, 0.136),
    7.05: (0.905, -0.424, 0.043),
}
basis = [float(m) for m in np.arange(2.5, -3, -1)]  # 5/2 ... -5/2, CONV-0005


def ket(coefficients):
    """A state of the J = 5/2 basis of CONV-0005 from {m: coefficient}, normalised."""
    v = np.zeros(6, dtype=complex)
    for m, c in coefficients.items():
        v[basis.index(m)] = c
    return v / np.linalg.norm(v)


levels = ion.get_degeneracies()  # [[E (meV), g], ...], CONV-0015
level_of_state = np.repeat(np.arange(len(levels)), [g for _, g in levels])
U = ion.eigenvectors  # columns, CONV-0002
E = ion.energies - ion.energies[0]  # the row of the ground state, CONV-0014


def projector(k):
    """Projector onto level k, (6, 6); basis independent (CONV-0015)."""
    cols = level_of_state == k
    return U[:, cols] @ U[:, cols].conj().T


print("Levels in meV above the ground state (Table II against qespace_cft):")
print(f"  {'paper':>6} {'package':>9} {'diff':>7}")
for k, E_paper in enumerate(TABLE_II):
    print(f"  {E_paper:6.2f} {E[2 * k]:9.4f} {E[2 * k] - E_paper:7.4f}")

print("\nEigenvectors: |P_level v| for Gamma+ and Gamma- of Table II, the largest")
print("difference of the level projectors, and the same for the caption's reading:")
worst = 0.0
for k, (a, b, c) in enumerate(TABLE_II.values()):
    plus = ket({2.5: a, 0.5: b, -1.5: c})  # column headers
    minus = ket({-2.5: a, -0.5: b, 1.5: c})
    P = projector(k)
    v = np.column_stack([plus, minus])
    d = np.abs(P - v @ v.conj().T).max()
    worst = max(worst, d)
    caption = ket({2.5: a, 1.5: b, -0.5: c})  # caption: a|5/2> + b|3/2> + c|-1/2>
    print(
        f"  E = {list(TABLE_II)[k]:4.2f} meV: |P v| = {np.linalg.norm(P @ v, axis=0).round(4)}, "
        f"max|P - P_paper| = {d:.4f}; caption: |P v| = {np.linalg.norm(P @ caption):.3f}"
    )
print(f"  (Table II has three decimals; the largest difference is {worst:.4f})")

print("\nThe package's states in the canonical basis of CONV-0011:")
print(ion.summary(precision=3))

# --- Frame and lattice ------------------------------------------------------------
# Lattice from the maintainer's earlier analysis, CePdAl3-analysis.py,
# line 14: Lattice([6.91, 6.97, 10.6, 90, 90, 90]), taken in Angstrom.
# There, Q = hkl2Q([h, h, k]) is labelled "(h k h)": the paper's k runs
# along the 10.6 A axis and its h along the two 6.9 A axes together.
# OPEN: the paper's setting of (hkh) is inferred from the labels of that
# script; the figure doesn't give it.
# OPEN: which crystal axis is the z of the parameters (CONV-0004). The
# figure doesn't say. The table printed below gives, for each of the six
# assignments of the axes (a, b, c) to the local (x, y, z), the ratio of the
# weight along (h 0 h) to that along k. Only the two with c as local y
# reproduce the anisotropy of Fig. 9 and of the earlier maps (2.05 meV
# strongest along k, 7.05 meV along (h 0 h), the elastic line along k); with
# c as z (what passing the earlier script's Cartesian Q would mean) or as x
# (B_2^2, B_4^2 of the other sign) it comes out the other way round. The
# frame used here is x = b, y = c, z = a. Whether z is along a or b, the
# (hkh) maps can't tell: a and b differ by 1 %.
# WISH: Q from hkl and a lattice is done here with numpy; the suite's
# crystallography package would give it.
A_LATTICE = np.array([6.91, 6.97, 10.6])  # A (a, b, c), CePdAl3-analysis.py line 14
LOCAL_FROM_CRYSTAL = [1, 2, 0]  # local (x, y, z) = crystal (b, c, a); OPEN, see above


def Q_from_hkh(h, k, local_from_crystal=LOCAL_FROM_CRYSTAL):
    """Q in 1/A in the local frame for the paper's (h k h), arrays of any shape.

    The paper's (h k h) is the earlier script's (h, h, k) on the lattice
    (6.91, 6.97, 10.6) A: in the crystal frame Q = 2 pi (h/a, h/b, k/c),
    orthogonal axes; its components are then reordered to the local frame.
    """
    h, k = np.broadcast_arrays(np.asarray(h, float), np.asarray(k, float))
    crystal = 2 * np.pi * np.stack([h / A_LATTICE[0], h / A_LATTICE[1], k / A_LATTICE[2]], axis=-1)
    return crystal[..., local_from_crystal]


W10 = cft.scattering_weights(ion, 10.0)  # (6, 6, 3, 3), 10 K
print("\nFrames: weight along (h 0 h) over weight along k at 10 K, sum (delta - QQ) W")
print("summed over each window; local (x, y, z) = the crystal axes named:")
print("  Fig. 9 (model, read): 2.05 meV 0.85, 7.05 meV 2.33; earlier maps (read):")
print("  0 meV 0.59, 2.08 meV 0.76, 7.15 meV 2.35")
for perm in ([0, 1, 2], [1, 0, 2], [0, 2, 1], [1, 2, 0], [2, 0, 1], [2, 1, 0]):
    ratios = []
    for E0 in (0.0, 2.05, 7.05):
        mask = np.abs(ion.excitation_energies - E0) <= 0.5
        weight = []
        for h, k in ((1.0, 0.0), (0.0, 1.0)):
            qh = Q_from_hkh(h, k, perm)
            qh = qh / np.linalg.norm(qh)
            weight.append(
                np.einsum("ab,ifab->if", np.eye(3) - np.outer(qh, qh), W10).real[mask].sum()
            )
        ratios.append(f"{E0:4.2f} meV {weight[0] / weight[1]:6.2f}")
    used = "  <- used" if perm == LOCAL_FROM_CRYSTAL else ""
    print("  " + "".join("abc"[i] for i in perm) + ":  " + "   ".join(ratios) + used)

e_k = Q_from_hkh(0.0, 1.0) / np.linalg.norm(Q_from_hkh(0.0, 1.0))  # the paper's k direction
e_h = Q_from_hkh(1.0, 0.0) / np.linalg.norm(Q_from_hkh(1.0, 0.0))  # the (h 0 h) direction

# --- Window sums of the cross section (CONV-0014) -----------------------------
eps = ion.excitation_energies  # [i, f] meV


def window(E0, half_width=0.5):
    """Mask of the pairs (i, f) whose excitation energy lies within E0 +- half_width meV."""
    return np.abs(eps - E0) <= half_width


def projected_weight(w, Qxyz, E_incident):
    """w divided by its |Q|-dependent factors: sum (delta - QQ) W, dimensionless.

    w : (..., 6, 6) barn sr^-1 per ion from cross_section_crystal, the
    factors of its docstring: (gamma r0)^2 sqrt(1 - eps/E_i) [gJ F(|Q|)/2]^2.
    """
    Qnorm = np.linalg.norm(Qxyz, axis=-1)
    F = ce.form_factor(Qnorm)
    radial = cft.constants.gamma_r0_sq * (0.5 * ce.gJ * F) ** 2
    kf_ki = np.sqrt(np.clip(1 - eps / E_incident, 0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        return w / (radial[..., None, None] * kf_ki)


# --- Fig. 9 (c, d): maps in the (hkh) plane at 10 K ------------------------------
# OPEN: E_i of the maps is not on Fig. 9; 15 meV, as the earlier script.
E_I_MAPS = 15.0  # meV, approx
T_MAPS = 10.0  # K, Fig. 9 caption
N = 161
h_axis = np.linspace(-3, 3, N)  # paper's h, r.l.u.
k_axis = np.linspace(-8, 8, N)  # paper's k, r.l.u.
H, Kk = np.meshgrid(h_axis, k_axis, indexing="ij")
Qgrid = Q_from_hkh(H, Kk).reshape(-1, 3)
nonzero = np.linalg.norm(Qgrid, axis=1) > 0
Qrows = Qgrid[nonzero]
w_map = cft.cross_section_crystal(ion, T_MAPS, Qrows, E_I_MAPS)  # (M, 6, 6)

# Check: the documented formula, from scattering_weights and the projector.
W = cft.scattering_weights(ion, T_MAPS)  # (6, 6, 3, 3)
Qhat = Qrows / np.linalg.norm(Qrows, axis=1, keepdims=True)
proj = np.eye(3) - Qhat[:, :, None] * Qhat[:, None, :]  # (M, 3, 3)
by_hand = np.einsum("mab,ifab->mif", proj, W).real
pw = projected_weight(w_map, Qrows, E_I_MAPS)
ok = np.isfinite(pw)
print(
    "cross_section_crystal / (|Q| factors) against sum (delta - QQ) W of "
    f"scattering_weights: largest relative difference {np.abs(pw[ok] - by_hand[ok]).max() / np.abs(by_hand).max():.1e}"
)

maps = {}
for E0 in (0.0, 2.05, 7.05):
    m = np.full(N * N, np.nan)
    m[nonzero] = np.nansum(np.where(window(E0), by_hand, 0.0), axis=(1, 2))
    maps[E0] = m.reshape(N, N)

# --- Fig. 9 (e, f): dependence on phi ---------------------------------------------
# phi is the angle of Q from the k axis towards (h 0 h), in the Cartesian
# plane; the cross section summed over |Q| = 1 ... 4 1/A (the radial
# integral), the form factor included.
# OPEN: whether the paper's phi is measured in A^-1 or in r.l.u., and the
# |Q| range of its radial integral, are not on the figure (approx here).
phi = np.radians(np.arange(-180, 181, 5))
q = np.linspace(1.0, 4.0, 31)  # 1/A, approx
PHI, QQ = np.meshgrid(phi, q, indexing="ij")
Qphi = QQ[..., None] * (np.cos(PHI)[..., None] * e_k + np.sin(PHI)[..., None] * e_h)
w_phi = cft.cross_section_crystal(ion, T_MAPS, Qphi.reshape(-1, 3), E_I_MAPS).reshape(
    phi.size, q.size, 6, 6
)
radial_integral = {
    E0: np.trapezoid(np.nansum(np.where(window(E0), w_phi, 0.0), axis=(-2, -1)), q, axis=1)
    for E0 in (2.05, 7.05)
}
# Read by eye from the modelled curves of Fig. 9 (# approx): 2.05 meV,
# about 3.3 at phi = 0 and 180, 2.8 at +-90; 7.05 meV, about 1.65 at 0
# and 3.85 at +-90 (a.u.).
READ_PHI = {2.05: (3.3, 2.8), 7.05: (1.65, 3.85)}
print("\nPhi dependence at 10 K (radial integral): value at phi = 90 over phi = 0")
for E0, curve in radial_integral.items():
    at0 = curve[np.argmin(np.abs(phi))]
    at90 = curve[np.argmin(np.abs(phi - np.pi / 2))]
    paper = READ_PHI[E0][1] / READ_PHI[E0][0]
    print(f"  {E0:4.2f} meV: {at90 / at0:.3f}   (Fig. 9, modelled, read: {paper:.2f})")

# The earlier maps (CePdAl3-TOF-spectra.png), read by eye at the colour bar
# (# approx): along k and along (h 0 h). Their parameters gave 2.08 and
# 7.15 meV, so the values differ by the change of parameters as well.
READ_TOF = {0.0: (2.2, 1.3), 2.05: (1.9, 1.45), 7.05: (0.85, 2.0)}  # (along k, along h0h)
print("\nProjected weight sum (delta - QQ) W at 10 K, along k and along (h 0 h):")
print(f"  {'E (meV)':>7} {'along k':>8} {'along h0h':>10} {'earlier map (read)':>20}")
for E0 in (0.0, 2.05, 7.05):
    along_k = maps[E0][N // 2, -1]
    along_h = maps[E0][-1, N // 2]
    print(
        f"  {E0:7.2f} {along_k:8.3f} {along_h:10.3f} {READ_TOF[E0][0]:>9.2f} {READ_TOF[E0][1]:>9.2f}"
    )

# --- Panel (e): powder S(E) against temperature ---------------------------------
# The powder weights don't depend on the frame. From Table II's states,
# I->II (|-3/2> -> |-1/2>, J+ element^2 = 8) is stronger than I->III
# (|-3/2> -> |-5/2>, 5); panel (e) shows the 2.05 meV peak weaker than the
# one near 7 meV. Not resolved here; reported.
# OPEN: panels (a)-(d) are powder data against |Q|; panel (e) is taken as a
# powder spectrum at E_i = 15 meV and |Q| = 1.5 1/A (approx); the figure
# doesn't give its Q range or E_i.
# WISH: a line shape for the excitations; the Gaussian is here, FWHM 0.6
# meV (approx, the width of the "dE" bar on the figure). The elastic line
# of the figure is mostly nuclear; only the magnetic part is computed.
TEMPERATURES = [1.5, 10.0, 25.0, 50.0, 100.0, 150.0]  # K, panel (e)
E_I_POWDER = 15.0  # meV, approx
Q_POWDER = 1.5  # 1/A, approx
FWHM = 0.6  # meV, approx
sigma = FWHM / (2 * np.sqrt(2 * np.log(2)))
omega = np.linspace(-3, 11, 700)
w_powder = cft.cross_section_powder(ion, TEMPERATURES, Q_POWDER, E_I_POWDER)  # (6, 6, 6)
ok = np.isfinite(w_powder[0])
gauss = np.exp(-0.5 * ((omega[:, None] - eps[ok][None, :]) / sigma) ** 2) / (
    sigma * np.sqrt(2 * np.pi)
)
S_E = np.array([gauss @ w[ok] for w in w_powder])  # (6, 700) barn sr^-1 meV^-1 per ion
print("\nPowder, |Q| = 1.5 1/A: cross section of I->II and I->III, barn sr^-1 per ion")
for T_, w in zip(TEMPERATURES, w_powder):
    s2 = np.nansum(np.where(window(2.05), w, 0))
    s7 = np.nansum(np.where(window(7.05), w, 0))
    print(f"  T = {T_:5.1f} K: 2.05 meV {s2:.4f}, 7.05 meV {s7:.4f}, ratio {s2 / s7:.3f}")

# --- Plots ---------------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(15, 8))
for ax, E0, title in ((axes[0, 0], 2.05, "E = 2.05 meV"), (axes[0, 1], 7.05, "E = 7.05 meV")):
    mesh = ax.pcolormesh(k_axis, h_axis, maps[E0], shading="auto", cmap="jet")
    fig.colorbar(mesh, ax=ax, label="sum (δ - Q̂Q̂) W at 10 K")
    ax.set(xlabel="k (r.l.u.)", ylabel="h (r.l.u.)", title=f"(hkh), {title}")
ax = axes[0, 2]
for k, E_paper in enumerate(TABLE_II):
    ax.hlines(E_paper, 0, 0.8, color="r")
    ax.hlines(E[2 * k], 1.2, 2.0, color="k")
ax.set(xticks=[0.4, 1.6], xticklabels=["Table II", "qespace_cft"], ylabel="E (meV)", title="levels")

for ax, E0, label in ((axes[1, 0], 2.05, "(e) 2.05 meV"), (axes[1, 1], 7.05, "(f) 7.05 meV")):
    curve = radial_integral[E0]
    # Scaled to the paper's maximum for the comparison of shapes.
    ax.plot(
        np.degrees(phi), curve / curve.max() * max(READ_PHI[E0]), "r-", label="qespace_cft, scaled"
    )
    ax.plot(
        [0, 90, -90],
        [READ_PHI[E0][0], READ_PHI[E0][1], READ_PHI[E0][1]],
        "kx",
        label="Fig. 9 model (read)",
    )
    ax.set(
        xlabel="φ (deg)",
        ylabel="S(Q, ω) (a.u.)",
        title=f"{label}, 10 K",
        xlim=(-180, 180),
        xticks=range(-180, 181, 90),
    )
    ax.legend(fontsize=8)

ax = axes[1, 2]
offset = 0.25 * S_E.max()
for n, (T_, s) in enumerate(zip(TEMPERATURES, S_E)):
    ax.plot(omega, s + n * offset, label=f"{T_:g} K")
ax.axvline(2.05, color="C0", ls=":")
ax.axvline(7.05, color="C3", ls=":")
ax.set(
    xlabel="E (meV)",
    ylabel="d²σ/dΩdE (barn sr⁻¹ meV⁻¹), offset",
    title="powder, |Q| = 1.5 Å⁻¹, magnetic only",
    xlim=(-2, 11),
)
ax.set_ylim(0, (len(TEMPERATURES) + 1) * offset)
ax.legend(fontsize=8, title="T")
fig.suptitle("CePdAl3, Ce3+: qespace_cft")
fig.tight_layout()
fig.savefig(HERE / "CePdAl3-qespace_cft.png", dpi=110)

# The earlier maps, same layout as CePdAl3-TOF-spectra.png: (0 k 0)
# horizontal, (h 0 h) vertical, three energies.
fig, axes = plt.subplots(3, 1, figsize=(4.2, 12))
for ax, E0 in zip(axes, (0.0, 2.05, 7.05)):
    mesh = ax.pcolormesh(k_axis, h_axis, maps[E0], shading="auto", cmap="jet", vmin=0.5, vmax=2.2)
    fig.colorbar(mesh, ax=ax)
    ax.set(xlabel="(0 k 0)", ylabel="(h 0 h)", title=f"Cut (hkh), E={E0:.2f} meV", xlim=(-7, 7))
fig.tight_layout()
fig.savefig(HERE / "CePdAl3-TOF-qespace_cft.png", dpi=110)
print(f"\nSaved {HERE / 'CePdAl3-qespace_cft.png'} and {HERE / 'CePdAl3-TOF-qespace_cft.png'}")
