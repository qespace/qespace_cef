"""CePdAl3: crystal-field levels, neutron spectra and their Q-direction dependence for Ce3+.

Goal: reproduce Table II (parameters, levels, eigenvectors), the
single-crystal spectra S(E) at 1.5-150 K (panel e of the spectra figure)
and Fig. 9 (the spectral weight of the 2.05 and 7.05 meV levels in the
(hkh) plane at 10 K, panels c and d, and its dependence on the angle phi,
panels e and f) from the figure `CePdAl3-Stekiel.png`; compare the (hkh)
maps with `CePdAl3-TOF-spectra.png`, computed earlier by the maintainer
with older code and parameters (energies 2.08 and 7.15 meV).

Reference: Stekiel et al., Physical Review Research 6, 023117 (2024),
doi:10.1103/PhysRevResearch.6.023117 (given by the maintainer; the
figure shows no reference): Table I (cell), Table II and Fig. 9.

Packages: qespace_cft, numpy, matplotlib (dev group).
    uv run python examples/CePdAl3/CePdAl3.py

Status: partial. Levels and eigenvectors reproduce. The spectra and the
maps rest on a frame (z along a or c, OPEN), E_i, |Q| and a line width
taken here (# OPEN, # approx).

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
# Columns |+-5/2>, |+-1/2>, |-+3/2>, E (meV): Gamma+ = a|5/2> + b|1/2> +
# c|-3/2>, Gamma- = a|-5/2> + b|-1/2> + c|3/2>. The caption of Table II
# writes a|5/2> + b|3/2> + c|-1/2> instead; that is an error in the paper
# (confirmed by the maintainer): with only even m in the Hamiltonian a
# state mixes m differing by 2 or 4, never by 1. The column headers are
# right; the caption's reading is printed below as a check.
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
    caption = ket({2.5: a, 1.5: b, -0.5: c})  # the caption's error
    print(
        f"  E = {list(TABLE_II)[k]:4.2f} meV: |P v| = {np.linalg.norm(P @ v, axis=0).round(4)}, "
        f"max|P - P_paper| = {d:.4f}; caption: |P v| = {np.linalg.norm(P @ caption):.3f}"
    )
print(f"  (Table II has three decimals; the largest difference is {worst:.4f})")

print("\nThe package's states in the canonical basis of CONV-0011:")
print(ion.summary(precision=3))

# --- Cell, (hkh) plane and frame ---------------------------------------------------
# Cell: Table I of the paper (x-ray, ambient temperature), orthorhombic
# Cmcm, a = 6.3785(6), b = 10.402(2), c = 5.972(2) A.
# The (hkh) plane: Q = h a* + k b* + h c*, k along b (the long axis), h
# along the a+c diagonal (the maintainer); orthogonal axes, so
# Q = 2 pi (h/a, k/b, h/c) in the crystal frame (a, b, c).
# Frame (CONV-0004): local y along b, which the INS fixed. Which of a and c
# is z, the INS couldn't tell (the (hkh) plane holds them symmetrically, up
# to a/c = 1.07).
# OPEN (Q140): z along a (x = c) or along c (x = a). Both are computed and
# their difference printed and plotted; the figures use z = a.
# WISH: Q from hkl and a cell is done here with numpy; the suite's
# crystallography package would give it.
CELL = np.array([6.3785, 10.402, 5.972])  # A (a, b, c), PRR 6, 023117 (2024), Table I
FRAMES = {  # name: local (x, y, z) as crystal axes (indices into a, b, c)
    "z=a": [2, 1, 0],  # x = c, y = b, z = a; used for the figures
    "z=c": [0, 1, 2],  # x = a, y = b, z = c
}


def Q_from_hkh(h, k, frame):
    """Q in 1/A in the local frame for (h k h), arrays of any shape.

    Q = 2 pi (h/a, k/b, h/c) in the crystal frame, its components then
    taken in the order of the local (x, y, z) of ``frame``.
    """
    h, k = np.broadcast_arrays(np.asarray(h, float), np.asarray(k, float))
    crystal = 2 * np.pi * np.stack([h / CELL[0], k / CELL[1], h / CELL[2]], axis=-1)
    return crystal[..., FRAMES[frame]]


def unit(v):
    """v / |v| along the last axis."""
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


# The six assignments of the axes, as evidence for y along b: the weight
# along (h 0 h) over that along k at 10 K, for the elastic line and the two
# excitations (sum (delta - QQ) W over each window).
W10 = cft.scattering_weights(ion, 10.0)  # (6, 6, 3, 3), 10 K
eps = ion.excitation_energies  # [i, f] meV
print("\nAssignments of (a, b, c) to local (x, y, z): weight along (h 0 h) over along k")
print("at 10 K. Fig. 9 (model, read): 2.05 meV 0.85, 7.05 meV 2.33; earlier maps")
print("(read): 0 meV 0.59, 2.08 meV 0.76, 7.15 meV 2.35")
for perm in ([0, 1, 2], [2, 1, 0], [1, 0, 2], [1, 2, 0], [0, 2, 1], [2, 0, 1]):
    ratios = []
    for E0 in (0.0, 2.05, 7.05):
        mask = np.abs(eps - E0) <= 0.5
        weight = []
        for h, k in ((1.0, 0.0), (0.0, 1.0)):
            crystal = 2 * np.pi * np.array([h / CELL[0], k / CELL[1], h / CELL[2]])
            qh = unit(crystal[perm])
            weight.append(
                np.einsum("ab,ifab->if", np.eye(3) - np.outer(qh, qh), W10).real[mask].sum()
            )
        ratios.append(f"{E0:4.2f} meV {weight[0] / weight[1]:6.2f}")
    name = "".join("abc"[i] for i in perm)
    tag = {"cba": "  <- z=a (used)", "abc": "  <- z=c"}.get(name, "")
    print(f"  {name}:  " + "   ".join(ratios) + tag)

# --- Window sums of the cross section (CONV-0014) -----------------------------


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


# --- Settings ---------------------------------------------------------------------
# OPEN: E_i of the maps and of panel (e) is not on the figure; 15 meV, as
# the earlier script's maps and panel (b) of the spectra figure (approx).
E_I = 15.0  # meV, approx
T_MAPS = 10.0  # K, Fig. 9 caption
N = 161
h_axis = np.linspace(-3, 3, N)  # r.l.u.
k_axis = np.linspace(-8, 8, N)  # r.l.u.
H, Kk = np.meshgrid(h_axis, k_axis, indexing="ij")
# phi is the angle of Q from k towards (h 0 h), in the Cartesian plane; the
# radial integral of Fig. 9 (e, f) runs over |Q| = 1 ... 4 1/A.
# OPEN: whether the paper's phi is measured in A^-1 or in r.l.u., and the
# |Q| range of its radial integral, are not on the figure (approx here).
phi = np.radians(np.arange(-180, 181, 5))
q = np.linspace(1.0, 4.0, 31)  # 1/A, approx
# Panel (e): a single crystal in the (hkh) scattering plane, the data
# integrated within that plane (the maintainer). The cross section is
# averaged over the in-plane directions and over |Q| = 0.5 ... 4 1/A,
# weighted by |Q| (uniform over the disc).
# OPEN (Q141): the in-plane |Q| range of panel (e) and E_i are not on the
# figure; 0.5 ... 4 1/A (about the range of the maps of Fig. 9) and
# 15 meV; the kinematic limit of each energy transfer is not applied.
q_plane = np.linspace(0.5, 4.0, 36)  # 1/A, approx
phi_plane = np.radians(np.arange(0, 360, 5))
TEMPERATURES = [1.5, 10.0, 25.0, 50.0, 100.0, 150.0]  # K, panel (e)


def compute(frame):
    """Maps, phi curves and in-plane spectra of one frame. Returns a dict."""
    e_k = unit(Q_from_hkh(0.0, 1.0, frame))
    e_h = unit(Q_from_hkh(1.0, 0.0, frame))
    out = {}
    # Maps of Fig. 9 (c, d) and of the earlier figure.
    Qgrid = Q_from_hkh(H, Kk, frame).reshape(-1, 3)
    nonzero = np.linalg.norm(Qgrid, axis=1) > 0
    w_map = cft.cross_section_crystal(ion, T_MAPS, Qgrid[nonzero], E_I)  # (M, 6, 6)
    pw = projected_weight(w_map, Qgrid[nonzero], E_I)
    W = cft.scattering_weights(ion, T_MAPS)
    Qhat = unit(Qgrid[nonzero])
    by_hand = np.einsum("mab,ifab->mif", np.eye(3) - Qhat[:, :, None] * Qhat[:, None, :], W).real
    ok = np.isfinite(pw)
    out["check"] = np.abs(pw[ok] - by_hand[ok]).max() / np.abs(by_hand).max()
    out["maps"] = {}
    for E0 in (0.0, 2.05, 7.05):
        m = np.full(N * N, np.nan)
        m[nonzero] = np.nansum(np.where(window(E0), pw, 0.0), axis=(1, 2))
        out["maps"][E0] = m.reshape(N, N)
    # Fig. 9 (e, f): radial integral against phi, form factor included.
    PHI, QQ = np.meshgrid(phi, q, indexing="ij")
    Qphi = QQ[..., None] * (np.cos(PHI)[..., None] * e_k + np.sin(PHI)[..., None] * e_h)
    w_phi = cft.cross_section_crystal(ion, T_MAPS, Qphi.reshape(-1, 3), E_I)
    w_phi = w_phi.reshape(phi.size, q.size, 6, 6)
    out["phi"] = {
        E0: np.trapezoid(np.nansum(np.where(window(E0), w_phi, 0.0), axis=(-2, -1)), q, axis=1)
        for E0 in (2.05, 7.05)
    }
    # Panel (e): the in-plane average, (T, 6, 6) barn sr^-1 per ion.
    PP, QP = np.meshgrid(phi_plane, q_plane, indexing="ij")
    Qp = (QP[..., None] * (np.cos(PP)[..., None] * e_k + np.sin(PP)[..., None] * e_h)).reshape(
        -1, 3
    )
    weights = QP.reshape(-1) / QP.sum()
    out["plane"] = np.array(
        [
            np.einsum("m,mif->if", weights, cft.cross_section_crystal(ion, T_, Qp, E_I))
            for T_ in TEMPERATURES
        ]
    )
    return out


results = {frame: compute(frame) for frame in FRAMES}
used = results["z=a"]
for frame, r in results.items():
    print(
        f"\n{frame}: cross_section_crystal / (|Q| factors) against sum (delta - QQ) W of "
        f"scattering_weights: largest relative difference {r['check']:.1e}"
    )

# Read by eye from the modelled curves of Fig. 9 (# approx): 2.05 meV,
# about 3.3 at phi = 0 and 180, 2.8 at +-90; 7.05 meV, about 1.65 at 0
# and 3.85 at +-90 (a.u.).
READ_PHI = {2.05: (3.3, 2.8), 7.05: (1.65, 3.85)}
i0 = np.argmin(np.abs(phi))
i90 = np.argmin(np.abs(phi - np.pi / 2))
print("\nPhi dependence at 10 K (radial integral): value at phi = 90 over phi = 0")
print(f"  {'E (meV)':>7} {'z=a':>7} {'z=c':>7} {'Fig. 9 (read)':>14}")
for E0 in (2.05, 7.05):
    r = [results[f]["phi"][E0][i90] / results[f]["phi"][E0][i0] for f in FRAMES]
    print(f"  {E0:7.2f} {r[0]:7.3f} {r[1]:7.3f} {READ_PHI[E0][1] / READ_PHI[E0][0]:14.2f}")

# The earlier maps (CePdAl3-TOF-spectra.png), read by eye at the colour bar
# (# approx): along k and along (h 0 h). Their parameters gave 2.08 and
# 7.15 meV, so the values differ by the change of parameters as well.
READ_TOF = {0.0: (2.2, 1.3), 2.05: (1.9, 1.45), 7.05: (0.85, 2.0)}  # (along k, along h0h)
print("\nProjected weight sum (delta - QQ) W at 10 K, along k and along (h 0 h):")
print(f"  {'E (meV)':>7} {'frame':>5} {'along k':>8} {'along h0h':>10} {'earlier map (read)':>20}")
for E0 in (0.0, 2.05, 7.05):
    for frame, r in results.items():
        along_k = r["maps"][E0][N // 2, -1]
        along_h = r["maps"][E0][-1, N // 2]
        print(
            f"  {E0:7.2f} {frame:>5} {along_k:8.3f} {along_h:10.3f}"
            f" {READ_TOF[E0][0]:>9.2f} {READ_TOF[E0][1]:>9.2f}"
        )

print("\nz=a against z=c: largest |difference| of the maps over the largest value:")
for E0 in (0.0, 2.05, 7.05):
    a_, c_ = results["z=a"]["maps"][E0], results["z=c"]["maps"][E0]
    print(f"  {E0:4.2f} meV: {np.nanmax(np.abs(a_ - c_)) / np.nanmax(np.abs(a_)):.3f}")

# --- Panel (e): in-plane spectra against temperature ----------------------------
# From Table II's states, I->II (|-3/2> -> |-1/2>, J+ element^2 = 8) is
# stronger than I->III (|-3/2> -> |-5/2>, 5) in a powder; panel (e) shows
# the 2.05 meV peak weaker than the one near 7 meV. The in-plane average
# below shows how much the scattering plane changes that ratio.
# WISH: a line shape for the excitations; the Gaussian is here, FWHM 0.6
# meV (approx, the width of the "dE" bar on the figure). The elastic line
# of the figure is mostly nuclear; only the magnetic part is computed.
w_powder = cft.cross_section_powder(ion, TEMPERATURES, 1.5, E_I)  # for comparison
print("\nI->II over I->III, the cross sections summed over each window:")
print(f"  {'T (K)':>6} {'plane z=a':>10} {'plane z=c':>10} {'powder':>8}")
for t, T_ in enumerate(TEMPERATURES):
    row = []
    for w in (results["z=a"]["plane"][t], results["z=c"]["plane"][t], w_powder[t]):
        row.append(
            np.nansum(np.where(window(2.05), w, 0)) / np.nansum(np.where(window(7.05), w, 0))
        )
    print(f"  {T_:6.1f} {row[0]:10.3f} {row[1]:10.3f} {row[2]:8.3f}")

FWHM = 0.6  # meV, approx
sigma = FWHM / (2 * np.sqrt(2 * np.log(2)))
omega = np.linspace(-3, 11, 700)
gauss = np.exp(-0.5 * ((omega[:, None] - eps.reshape(-1)[None, :]) / sigma) ** 2) / (
    sigma * np.sqrt(2 * np.pi)
)
S_E = np.array([gauss @ np.nan_to_num(w.reshape(-1)) for w in used["plane"]])  # barn sr^-1 meV^-1

# --- Plots ---------------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(15, 8))
for ax, E0 in ((axes[0, 0], 2.05), (axes[0, 1], 7.05)):
    mesh = ax.pcolormesh(k_axis, h_axis, used["maps"][E0], shading="auto", cmap="jet")
    fig.colorbar(mesh, ax=ax, label="sum (δ - Q̂Q̂) W at 10 K")
    ax.set(xlabel="k (r.l.u.)", ylabel="h (r.l.u.)", title=f"(hkh), E = {E0} meV, z = a")
ax = axes[0, 2]
for k, E_paper in enumerate(TABLE_II):
    ax.hlines(E_paper, 0, 0.8, color="r")
    ax.hlines(E[2 * k], 1.2, 2.0, color="k")
ax.set(xticks=[0.4, 1.6], xticklabels=["Table II", "qespace_cft"], ylabel="E (meV)", title="levels")

for ax, E0, label in ((axes[1, 0], 2.05, "(e) 2.05 meV"), (axes[1, 1], 7.05, "(f) 7.05 meV")):
    for frame, style in (("z=a", "r-"), ("z=c", "b--")):
        curve = results[frame]["phi"][E0]
        # Scaled to the paper's maximum for the comparison of shapes.
        ax.plot(
            np.degrees(phi),
            curve / curve.max() * max(READ_PHI[E0]),
            style,
            label=f"{frame}, scaled",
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
    title="(hkh) plane average, z = a, magnetic only",
    xlim=(-2, 11),
)
ax.set_ylim(0, (len(TEMPERATURES) + 1) * offset)
ax.legend(fontsize=8, title="T")
fig.suptitle("CePdAl3, Ce3+: qespace_cft")
fig.tight_layout()
fig.savefig(HERE / "CePdAl3-qespace_cft.png", dpi=110)

# The earlier maps, same layout as CePdAl3-TOF-spectra.png: (0 k 0)
# horizontal, (h 0 h) vertical, three energies; z = a.
fig, axes = plt.subplots(3, 1, figsize=(4.2, 12))
for ax, E0 in zip(axes, (0.0, 2.05, 7.05)):
    mesh = ax.pcolormesh(
        k_axis, h_axis, used["maps"][E0], shading="auto", cmap="jet", vmin=0.5, vmax=2.2
    )
    fig.colorbar(mesh, ax=ax)
    ax.set(xlabel="(0 k 0)", ylabel="(h 0 h)", title=f"Cut (hkh), E={E0:.2f} meV", xlim=(-7, 7))
fig.tight_layout()
fig.savefig(HERE / "CePdAl3-TOF-qespace_cft.png", dpi=110)

# The difference of the two frames (Q140): z=a minus z=c.
fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for ax, E0 in zip(axes, (0.0, 2.05, 7.05)):
    diff = results["z=a"]["maps"][E0] - results["z=c"]["maps"][E0]
    lim = np.nanmax(np.abs(diff))
    mesh = ax.pcolormesh(k_axis, h_axis, diff, shading="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
    fig.colorbar(mesh, ax=ax)
    ax.set(xlabel="k (r.l.u.)", ylabel="h (r.l.u.)", title=f"z=a minus z=c, E = {E0} meV")
fig.tight_layout()
fig.savefig(HERE / "CePdAl3-frames-qespace_cft.png", dpi=110)
print(
    "\nSaved CePdAl3-qespace_cft.png, CePdAl3-TOF-qespace_cft.png, CePdAl3-frames-qespace_cft.png"
)
