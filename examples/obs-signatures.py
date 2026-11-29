"""Mock-up: how the observables would be called under ADR-0010 (accepted),
the drafts ADR-0011 and ADR-0012, and ADR-0013 (accepted).

Real today (main, 6af7922): IonData, CrystalFieldParameters, Ion, StevensOperators,
boltzmann_population. Everything else below is a MOCK: it returns zeros of the
shape the ADRs give, so the calls and shapes can be read, not the physics.

Status: mock. The parameter values are made up for shapes only (# approx).
"""

from collections import namedtuple

import numpy as np

import qespace_cft as cft

# --- the mock observables: shapes only ------------------------------------------


def _rows(**conditions):
    """ADR-0011 rules 2, 3, 5: each condition one value or rows; all rows the same M."""
    lengths = {}
    for name, (value, core) in conditions.items():
        a = np.asarray(value, dtype=float)
        if a.shape != core:
            if a.shape[1:] != core or a.ndim != len(core) + 1 or len(a) == 0:
                raise ValueError(f"{name}: one value {core} or rows (M,) + {core}, got {a.shape}")
            lengths[name] = len(a)
    if len(set(lengths.values())) > 1:
        raise ValueError(f"rows of different lengths: {lengths}")
    return next(iter(lengths.values()), None)


def _result(ion, core, **conditions):
    """[N] + [M] + core (ADR-0011, rule 4)."""
    N = ion.energies.shape[:-1]  # () or (N,)
    M = _rows(**conditions)
    return np.zeros(N + (() if M is None else (M,)) + core)


def magnetization(ion, temperature):
    """Mock: the thermal moment in muB at the Ion's field; core (3,)."""
    return _result(ion, (3,), temperature=(temperature, ()))


def susceptibility(ion, temperature):
    """Mock: dM/dB at the Ion's field (draft CONV-0016), muB/T; core (3, 3)."""
    return _result(ion, (3, 3), temperature=(temperature, ()))


Thermodynamics = namedtuple(
    "Thermodynamics",
    ["partition_function", "internal_energy", "free_energy", "entropy", "heat_capacity"],
)


def thermodynamics(ion, temperature):
    """Mock: a named tuple (ADR-0012) of five arrays, core ()."""
    return Thermodynamics(*[_result(ion, (), temperature=(temperature, ())) for _ in range(5)])


def scattering_weights(ion, temperature):
    """Mock: the 3x3 weight of each transition i -> f, core (2J+1, 2J+1, 3, 3).

    The maintainer's layout: the last axes are what the name says, a 3x3 matrix;
    the pair of states (i, f) before it. The draft ADR-0011 says the opposite
    (component axes before the pair axes), so this is NOT the current draft.
    """
    n = ion.energies.shape[-1]
    return _result(ion, (n, n, 3, 3), temperature=(temperature, ()))


def cross_section_crystal(ion, temperature, Qxyz, E_incident=None):
    """Mock: the cross section of each transition at Q, core (2J+1, 2J+1).

    temperature and Qxyz are conditions; E_incident is a setting (one value).
    """
    n = ion.energies.shape[-1]
    return _result(ion, (n, n), temperature=(temperature, ()), Qxyz=(Qxyz, (3,)))


# --- the ion -----------------------------------------------------------------

ho = cft.IonData("Ho")  # J = 8, 2J+1 = 17
indices = [(2, 0), (4, 0), (4, 4), (6, 0), (6, 4)]
one_set = [0.05, 1e-4, 5e-4, 1e-6, 2e-6]  # meV, approx, made up for shapes
p = cft.CrystalFieldParameters(indices, one_set)


def show(label, x):
    print(f"{label:<58} {np.shape(x)}")


print("\n== 1. Observables as a function of field: the field rows are the Ion's ==")
B_scan = np.outer(np.linspace(0, 14, 200), [0, 0, 1])  # (200, 3) T, B along z
ion_B = cft.Ion(ho, p, B_scan)
print(repr(ion_B))
show("ion_B.energies (Zeeman diagram)", ion_B.energies)
show("magnetization(ion_B, temperature=2.0)", magnetization(ion_B, 2.0))
show("magnetization(ion_B, temperature=[2, 5, 10, 20])", magnetization(ion_B, [2, 5, 10, 20]))
print("   axes: fields, temperatures, xyz")
show("susceptibility(ion_B, 2.0)   dM/dB at each field", susceptibility(ion_B, 2.0))
show("thermodynamics(ion_B, 2.0).heat_capacity", thermodynamics(ion_B, 2.0).heat_capacity)
show("boltzmann_population(ion_B, 2.0)   (real)", cft.boltzmann_population(ion_B, 2.0))

print("\n== 2. A measured log of (T, B) pairs: a grid, the log is its diagonal ==")
T_log = np.linspace(2, 4, 200)  # K, logged together with B_scan
M_grid = magnetization(ion_B, T_log)
show("magnetization(ion_B, T_log)", M_grid)
M_log = M_grid[np.arange(200), np.arange(200)]
show("M_grid[k, k]: the 200 measured points", M_log)

print("\n== 3. Spectra as a function of field ==")
ion_B50 = cft.Ion(ho, p, np.outer(np.linspace(0, 10, 50), [1, 0, 0]))  # (50, 3) T, B along x
show("ion_B50.excitation_energies  [., i, f]", ion_B50.excitation_energies)
show("scattering_weights(ion_B50, 5.0)  [., i, f, a, b]", scattering_weights(ion_B50, 5.0))
show(
    "cross_section_crystal(ion_B50, 5.0, Qxyz=(1, 0, 0))",
    cross_section_crystal(ion_B50, 5.0, (1, 0, 0)),
)
show(
    "cross_section_crystal(ion_B50, 5.0, Qxyz=Q_rows (30, 3))",
    cross_section_crystal(ion_B50, 5.0, np.ones((30, 3))),
)

print("\n== 4. A fit or a search: many parameter sets at one field ==")
rng = np.random.default_rng(0)
sets = one_set * rng.uniform(0.5, 1.5, (500, 5))  # meV, approx
ion_500 = cft.Ion(ho, p.with_values(sets), (0, 0, 0.1))
print(repr(ion_500))
show("susceptibility(ion_500, T_300)", susceptibility(ion_500, np.linspace(2, 300, 300)))
show("magnetization(ion_500, 2.0)", magnetization(ion_500, 2.0))

print("\n== 5. Many sets AND a field scan: not one Ion (ADR-0010) ==")
try:
    cft.Ion(ho, p.with_values(sets), B_scan)
except ValueError as e:
    print("   cft.Ion(ho, 500 sets, 200 fields) -> ValueError:", str(e)[:60], "...")
M_sets_B = np.stack([magnetization(cft.Ion(ho, p.with_values(v), B_scan), 2.0) for v in sets[:20]])
show("np.stack over 20 sets of magnetization(Ion(.., B_scan), 2.0)", M_sets_B)
print("   one Ion per set: 20 x 200 eigensystems, a Python loop over the sets")

print("\n== 6. Decided 2026-11-29: the field is always the Ion's; no observable takes one ==")
print("   Not offered: magnetization(ion_500, temperature=T_log, Bxyz=B_log). The (T, B) log is")
print("   the grid of section 2; many sets over a field scan the loop of section 5.")

print("\n== 7. An Ion of one set without field, then the magnetization in a field ==")
ion0 = cft.Ion(ho, p)  # one set, Bxyz = (0, 0, 0)
print(repr(ion0)[:70], "...")


def thermal_moment(ion, temperature):
    """Real, from public names only (not the future observable): sum_n p_n mu_n in muB.

    Basis-independent: inside a degenerate level the populations are equal, and the
    sum of the moments over a level does not depend on the basis (CONV-0015).
    """
    return np.einsum(
        "...n,...na->...a", cft.boltzmann_population(ion, temperature), ion.magnetic_moment
    )


print("   ion0's own field is zero: its moment is zero (a time-even H, no exchange)")
show("thermal_moment(ion0, 2.0)  (real)", thermal_moment(ion0, 2.0))
print("   max |M| =", float(np.abs(thermal_moment(ion0, 2.0)).max()), "muB")

print("\n   Now (ADR-0010): the field is the Ion's, so a field means a new Ion from ion0's inputs")
ion_1T = cft.Ion(ion0.ion_data, ion0.parameters, (0, 0, 1.0))  # 1 T along z
show("magnetization(Ion(ion0.ion_data, ion0.parameters, B), 2.0)", magnetization(ion_1T, 2.0))
show("thermal_moment(ion_1T, 2.0)  (real)", thermal_moment(ion_1T, 2.0))
print("   M =", np.round(thermal_moment(ion_1T, 2.0), 3).tolist(), "muB, along +B (CONV-0006)")
ion_scan = cft.Ion(ion0.ion_data, ion0.parameters, B_scan)  # the same set, 200 fields
show("thermal_moment(Ion(.., B_scan), 2.0)  (real)", thermal_moment(ion_scan, 2.0))
print("   What carries over from ion0: its inputs, and the Stevens operators (one")
print("   StevensOperators(J) per J). What doesn't: ion0's eigensystem; each new Ion")
print("   solves its own Hamiltonians.")


def with_field(ion, Bxyz):
    """Mock of ion.with_field(Bxyz) (draft ADR-0010): a new Ion, the same ion and
    parameters in the field Bxyz, checked as the constructor's field."""
    return cft.Ion(ion.ion_data, ion.parameters, Bxyz)


print("\n   Planned (draft ADR-0010): ion0.with_field(Bxyz), mocked here as with_field(ion0, Bxyz)")
show("magnetization(ion0.with_field(B_scan), 2.0)", magnetization(with_field(ion0, B_scan), 2.0))
show(
    "thermal_moment(ion0.with_field((0, 0, 1)), 2.0)  (real)",
    thermal_moment(with_field(ion0, (0, 0, 1.0)), 2.0),
)
try:
    with_field(ion_500, B_scan)
except ValueError:
    print(
        "   ion_500.with_field(B_scan) -> ValueError: 500 sets and 200 fields, as the constructor"
    )
