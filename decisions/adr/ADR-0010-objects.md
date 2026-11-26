---
id: ADR-0010
title: The v2 objects IonData, CrystalFieldParameters and Ion
status: draft
date: 2026-11-26
supersedes: ADR-0005
superseded_by:
---

## Context

ADR-0005 gave the v2 objects their names and roles. It let the parameters
of a `CrystalFieldParameters` broadcast as arrays of any shape and put the
field into the `Ion`. The maintainer's uses, a fit of the parameters to
measured observables and a search for its start values, evaluate one or
many parameter sets at the conditions of a measurement; and the field,
like temperature and Q, is a condition of the measurement, not a property
of the ion (the susceptibility is not a function of it, CONV-0013).

## Options

1. Keep ADR-0005.
2. Parameter sets as a table, one set per row; the field out of the
   `Ion`.

## Decision

Option 2. The package is `qespace_cft`, used as `import qespace_cft as
cft`, built next to the unchanged `qespace_cef` until 2.0, when
`qespace_cef` is removed and the repository renamed.

- `cft.IonData(name)`: the data of the free ion; no operators.
- `cft.CrystalFieldParameters(indices, values, notation='stevens',
  units='meV', point_group='C1')`: a table of parameter sets. `indices`
  lists K pairs `(l, m)`; `values` is one set, `(K,)`, or N sets as rows,
  `(N, K)`, column k the parameter of `indices[k]`. `with_values(values)`
  gives the same indices with new values, the indices checked once. Not
  `CrystalField`: in some notations, Stevens among them, the parameters
  belong to an ion (CONV-0001).
- `cft.Ion(ion_data, parameters)`: the ion in its crystal field, at zero
  field, for the sets of `parameters`. It holds the Hamiltonian, the
  eigensystem and J in the eigenbasis.

All three are immutable. An `Ion` checks its inputs when built and
computes what follows from them on first access, caches it and returns it
read-only; there is no solve flag. Observables are functions that take the
`Ion` first and the field, like the other conditions, as an argument.

## Consequences

Breaking, version 2.0, with the new package name: v1 scripts fail at the
first call, not silently. `Ion` names the ion in its crystal field, not
the free ion of v1. A fit and a search share their code: one set or many.
The shapes of arrays are ADR-0011's, the observables' design ADR-0012's,
the names ADR-0013's.
