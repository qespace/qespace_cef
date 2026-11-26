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
paired silently. With parameter sets as rows (ADR-0010), a calculation has
two tables: the sets, and the data points of a measurement, each with its
own conditions. ADR-0007's layout of the core axes still holds.

## Options

1. Keep NumPy broadcasting (ADR-0007).
2. Every list adds its own axis; nothing is paired; no axis is dropped.
3. Two tables, sets and data points, as rows; an axis only where a table
   has rows.

## Decision

Option 3, for every observable `f(ion, conditions…, settings…)`:

1. After the ion, each argument is a **condition**, describing a data
   point (temperature, field, Q), or a **setting**, describing the
   calculation (a method, a tolerance, an incident energy). The docstring
   says which. A setting is one value.
2. A condition is one value (a number; one 3-vector for a vector) or rows,
   `(M,)` or `(M, 3)`.
3. All conditions given as rows in one call have the same M: row k of each
   belongs to data point k. A condition given as one value is the same in
   every row. A grid of conditions is made into rows first.
4. The result is `[N] + [M] + core`: the set axis N if the parameter values
   were `(N, K)`, the row axis M if any condition was given as rows, then
   the core axes. The same holds for the arrays of an `Ion`, without M.
   Whether an axis is there follows the form of the input, never its
   length: values `(1, K)` give a set axis of length 1, a list of one value
   a row axis of length 1.
5. Rows of different lengths, a condition of more than one axis, a vector
   whose last axis isn't 3, and non-finite values raise `ValueError`.

The core axes, as ADR-0007: a vector's components last, in the frame of
CONV-0004; a matrix stored as its matrix, element `[..., i, j]`; a matrix
of vectors holds them as columns (CONV-0002), the n-th eigenvector
`eigenvectors[..., :, n]`; the two axes of a pair of states last, 3D
component axes before them, e.g. `Jxyz` `(3, 2J+1, 2J+1)` and
`excitation_energies[..., i, f]`, the excitation from i to f (CONV-0014).

## Consequences

Examples, Ho³⁺ (2J+1 = 17), one set or 500, a log of 200 data points:

| Call | Result |
|---|---|
| `susceptibility(ion_one, temperature=10.0)` | `(3, 3)` |
| `susceptibility(ion_500, temperature=T)`, 300 temperatures | `(500, 300, 3, 3)` |
| `magnetization(ion_one, temperature=T_log, Bxyz=B_log)` | `(200, 3)` |
| `magnetization(ion_one, temperature=[2, 5, 10], Bxyz=B_200)` | `ValueError`: 3 rows against 200 |

Single values give plain results, and a mismatch is an error, never a
silent pairing. Equal lengths always mean data points that belong
together; a grid of conditions is written as rows. Each docstring states
its conditions, settings and core shape; the signatures themselves are not
decided here.
