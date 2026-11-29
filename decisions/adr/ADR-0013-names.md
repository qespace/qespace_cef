---
id: ADR-0013
title: Names of the public API
status: draft
date: 2026-11-26
supersedes: ADR-0006
superseded_by:
---

## Context

ADR-0006 set the naming rules of v2 and a table of its names. The table
also gave argument lists (`Ion(ion_data, parameters, Bxyz)`, …), which
change with ADR-0010 and ADR-0011 while the names do not. Signatures
belong to the docstrings, which describe the code (ADR-0004).

## Options

1. Keep ADR-0006 and supersede it at every change of a signature.
2. The same rules; a register of names without argument lists.

## Decision

Option 2. The rules, as ADR-0006:

1. snake_case for modules, functions, arguments and attributes; CapWords
   for classes; no camelCase.
2. Class names are written out, without abbreviations.
3. A symbol of the formulas stays a symbol where physicists use it: `J`,
   `gJ`, `Jx`, `Jxyz`, `lam`, `u2`.
4. One name per quantity and one quantity per name, in the package and in
   its documentation.
5. A crystallographic vector carries its basis in its name: `Qxyz`, `Qhkl`,
   `Bxyz`; its length is `Qnorm`. A bare `Q` is not a name. Other vectors
   (moments, magnetisation) carry no suffix.
6. Thermodynamic quantities are written in words: `partition_function`,
   `internal_energy`, `free_energy`, `entropy`, `heat_capacity`.
7. No name stands for 2J + 1; shapes write `(2J+1, 2J+1)`. Other shape
   letters are placeholders local to one document.
8. `precision` is a number of decimal places; a convergence tolerance is
   `conv_tol`.
9. A physical constant is named after itself (`mu_B`, `k_B`); a unit
   conversion after its units (`invcm2meV`).
10. Every module lists its public names in `__all__`, and the package
    imports them explicitly; nothing uses `import *`. Private names start
    with `_`.
11. An observable takes the ion first, as `ion`, then `temperature` and the
    other inputs; the field is the ion's.

The register of names:

| Module | Names |
|---|---|
| `ion_data` | `IonData`: `J`, `gJ`, `alpha`, `beta`, `gamma`, `form_factor`, `form_factor_coefficients` |
| `parameters` | `CrystalFieldParameters`: `indices`, `values`, `notation`, `point_group`, `with_values`; `allowed` |
| `ion` | `Ion`: `ion_data`, `parameters`, `values`, `Bxyz`, `hamiltonian`, `energies`, `excitation_energies`, `eigenvectors`, `Jxyz`, `magnetic_moment`, `basis_labels`, `get_degeneracies`, `summary` |
| `operators` | `J_x`, `J_y`, `J_z`, `J_p`, `J_m`, `StevensOperators`: `J`, `stack` |
| `observables` | `boltzmann_population`, `thermodynamics`, `magnetization`, `magnetization_exchange`, `susceptibility`, `scattering_weights`, `cross_section_crystal`, `cross_section_powder`; later `g_tensor` |
| `constants` | `mu_B`, `k_B`, `invcm2meV`, `gamma_n`, `r0`, `gamma_r0_sq` |
| `config` | `rtol`, `E_floor`, `log_level` |
| `tables` | private lookups (point groups, ions) |

Arguments are named `ion`, `temperature`, `Bxyz`, `Qxyz`, `Qnorm`,
`E_incident`, `u2`, `units`, `method`, `lam`, `conv_tol`,
`max_iterations`, `index`, `show_eigenvectors`, `precision`, as their
quantities. `units` is the unit of the values given; they are stored in
meV. `index` is the position along the `Ion`'s axis N.

What each quantity is, its unit and sign, are the CONVs'; this ADR only
names them.

## Consequences

A new public name follows the rules, enters this register by a new ADR, and
a review checks it. Signatures and argument orders are in the docstrings
and `ARCHITECTURE.md`, and change without a new ADR as long as the names
do not. `NAMING.md` keeps the map from the v1 names.
