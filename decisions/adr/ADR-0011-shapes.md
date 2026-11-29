---
id: ADR-0011
title: Shapes of arguments and results
status: draft
date: 2026-11-26
supersedes: ADR-0007
superseded_by:
---

## Context

ADR-0007 let every input broadcast as NumPy arrays: the caller placed
`None` axes for a grid, and arrays whose lengths happened to match were
paired silently. With rows in the `Ion` (ADR-0010), a calculation has two
tables: the `Ion`'s Hamiltonians, one per parameter set or per field, and
the data points of a measurement, each with its own conditions.
ADR-0007's layout of the core axes still holds.

## Options

1. Keep NumPy broadcasting (ADR-0007).
2. Every list adds its own axis; nothing is paired; no axis is dropped.
3. Two tables, the `Ion`'s Hamiltonians and the data points, as rows; an
   axis only where a table has rows.

## Decision

Option 3, for every observable `f(ion, conditions…, settings…)`:

1. After the ion, each argument is a **condition**, describing a data
   point (temperature, Q), or a **setting**, describing the
   calculation (a method, a tolerance, an incident energy). The docstring
   says which. A setting is one value.
2. A condition is one value (a number; one 3-vector for a vector) or rows,
   `(M,)` or `(M, 3)`.
3. All conditions given as rows in one call have the same M: row k of each
   belongs to data point k. A condition given as one value is the same in
   every row. A grid of conditions is made into rows first.
4. The result is `[N] + [M] + core`: the axis N of the `Ion`'s
   Hamiltonians if its parameter values were `(N, K)` or its field
   `(N, 3)`, the row axis M if any condition was given as rows, then the
   core axes. The same holds for the arrays of an `Ion`, without M.
   Whether an axis is there follows the form of the input, never its
   length: values `(1, K)` give an axis N of length 1, a list of one value
   a row axis of length 1. N and M are never paired: a result over both is
   their grid.
5. Rows of different lengths, no rows (length 0), a condition of more
   than one axis, a vector
   whose last axis isn't 3, and non-finite values raise `ValueError`.

The core axes, as ADR-0007: a vector's components last, in the frame of
CONV-0004; a matrix stored as its matrix, element `[..., i, j]`; a matrix
of vectors holds them as columns (CONV-0002), the n-th eigenvector
`eigenvectors[..., :, n]`; the two axes of a pair of states last, 3D
component axes before them, e.g. `Jxyz` `(3, 2J+1, 2J+1)` and
`excitation_energies[..., i, f]`, the excitation from i to f (CONV-0014).

## Consequences

Examples, Ho³⁺ (2J+1 = 17): `ion_one` one set at one field, `ion_500` 500
sets at one field, `ion_B` one set at 200 fields:

| Call | Result |
|---|---|
| `susceptibility(ion_one, temperature=10.0)` | `(3, 3)` |
| `susceptibility(ion_500, temperature=T)`, 300 temperatures | `(500, 300, 3, 3)` |
| `magnetization(ion_B, temperature=[2, 5, 10])` | `(200, 3, 3)`: fields, temperatures, components |
| `magnetization(ion_B, temperature=T_log)`, 200 temperatures logged with the fields | `(200, 200, 3)`; the log is its diagonal |
| `cross_section_powder(ion_one, temperature=T, Qnorm=Q)`, 3 against 5 rows | `ValueError` |

Single values give plain results, and rows of different lengths are an
error, never a silent pairing. Equal lengths among the conditions mean data
points that belong together; a grid of conditions is written as rows. A log
of fields and temperatures is a grid of the `Ion`'s fields and the
temperatures; its cost is in the 200 eigensystems, not in the grid. Each
docstring states its conditions, settings and core shape; the signatures
themselves are not decided here.
