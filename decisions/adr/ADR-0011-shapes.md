---
id: ADR-0011
title: Shapes of arguments and results
status: accepted
date: 2026-11-26
supersedes: ADR-0007
superseded_by:
---

## Context

ADR-0007 let every input broadcast as NumPy arrays: the caller placed
`None` axes for a grid, and arrays whose lengths happened to match were
paired silently. With rows in the `Ion` (ADR-0010), a calculation has two
tables: the `Ion`'s Hamiltonians, and the data points of a measurement.
ADR-0007 also put the component axes of a quantity before the axes of the
states it belongs to; the maintainer wants a result to end in the quantity
its name gives.

## Options

1. Keep ADR-0007.
2. Every list adds its own axis; nothing is paired; no axis is dropped.
3. Two tables as rows, an axis only where a table has rows; the quantity's
   own axes last.

## Decision

Option 3, for every observable `f(ion, conditions…, settings…)`.

The leading axes:

1. After the ion, each argument is a **condition**, describing a data
   point, or a **setting**, describing the calculation. A setting is one
   value. The docstring says which an argument is; which quantities are
   arguments at all is the observables' design (ADR-0012).
2. A condition is one value (a number; one 3-vector for a vector) or rows,
   `(M,)` or `(M, 3)`.
3. All conditions given as rows in one call have the same M: row k of each
   belongs to data point k. A condition given as one value is the same in
   every row. A grid of conditions is made into rows first.
4. The result is `[N] + [M] + core`: the `Ion`'s axis N if it has one
   (ADR-0010), the row axis M if any condition was given as rows, then the
   core. The arrays of an `Ion` are `[N] + core`. Whether an axis is there
   follows the form of the input, never its length: one row gives an axis
   of length 1. N and M are never paired: a result over both is their
   grid.
5. Rows of different lengths, no rows (length 0), a condition of more than
   one axis, a vector whose last axis isn't 3, and non-finite values raise
   `ValueError`.

The core:

6. The core ends in the quantity the name gives, its own axes last; the
   axes that index it, a state or a pair of states, come before. A vector's
   components are last, in the frame of CONV-0004; a matrix is stored as
   its matrix, element `[..., i, j]`. So `magnetic_moment` is
   `(…, 2J+1, 3)`, a 3×3 spectral weight of the pair (i, f) is
   `(…, 2J+1, 2J+1, 3, 3)`, and `excitation_energies[..., i, f]` is the
   excitation from i to f (CONV-0014).
7. A matrix of vectors holds them as columns (CONV-0002): the n-th
   eigenvector is `eigenvectors[..., :, n]`.
8. `Jxyz` is the stack of the three matrices of J_x, J_y and J_z in the
   eigenbasis, `(…, 3, 2J+1, 2J+1)`: its quantity is an operator, one
   matrix per component.

## Consequences

Examples, Ho³⁺ (2J+1 = 17), `ion_one` one Hamiltonian, `ion_500` 500:

| Call | Result |
|---|---|
| `susceptibility(ion_one, temperature=10.0)` | `(3, 3)` |
| `susceptibility(ion_500, temperature=T)`, 300 temperatures | `(500, 300, 3, 3)` |
| `scattering_weights(ion_one, temperature=5.0)` | `(17, 17, 3, 3)` |
| `cross_section_crystal(ion_one, temperature=T, Qxyz=Q)`, 200 rows each | `(200, 17, 17)` |
| `cross_section_powder(ion_one, temperature=T, Qnorm=Q)`, 3 against 5 rows | `ValueError` |

Single values give plain results, and rows of different lengths are an
error, never a silent pairing. A result reads from the right as its name:
the last axes are the quantity, the ones before say which state, data
point and Hamiltonian it belongs to. Against ADR-0007 the spectral weights
change their layout; `Jxyz` keeps its own. Each docstring states its
conditions, settings and core; the signatures are not decided here. The
draft is accepted when observables with several conditions, settings and
cores with axes have tried it.
