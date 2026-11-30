---
id: ADR-0010
title: The v2 objects IonData, CrystalFieldParameters and Ion
status: accepted
date: 2026-11-26
supersedes: ADR-0005
superseded_by:
---

## Context

ADR-0005 gave the v2 objects their names and roles. It let the parameters
of a `CrystalFieldParameters` and the field of an `Ion` broadcast as
arrays of any shape. The field is part of the Hamiltonian and stays in the
`Ion`. The maintainer's uses are of two kinds: most often one parameter set
at many fields, an observable as a function of field; less often many
parameter sets at one field, a fit of the parameters or a search for its
start values. Many sets at many fields at once has no use.

## Options

1. Keep ADR-0005.
2. Parameter sets as a table, one set per row; the `Ion` takes one table,
   of sets or of fields, never both.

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
- `cft.Ion(ion_data, parameters, Bxyz=(0, 0, 0))`: the ion in its crystal
  field and in the field `Bxyz`, in T. The field is one vector, `(3,)`, or
  N fields as rows, `(N, 3)`. At most one of the parameter values and the
  field is given as rows; the rows of that one are the `Ion`'s N
  Hamiltonians. Both as rows raise `ValueError`, also when their lengths
  are equal: such a calculation is built as one `Ion` per field. The `Ion`
  holds the Hamiltonians, the eigensystems and J in the eigenbases. With
  the axis N it gives the values and the field of every row, the one given
  once repeated, so a row reads the same whichever input had the rows;
  its text forms say which one did. `with_field(Bxyz)` gives a new `Ion`
  of the same ion and parameters in the field `Bxyz`, checked by the same
  rules as the constructor's field.
- `cft.StevensOperators(J)`: the Stevens operators of CONV-0001 for one J,
  each built once and returned read-only, and stacks of them for a list of
  indices, built once per list. One instance per J serves every `Ion`.

All are immutable. An `Ion` checks its inputs when built and computes what
follows from them on first access, caches it and returns it read-only;
there is no solve flag. Observables are functions that take the `Ion`
first and the other conditions (temperature, Q) as arguments.

## Consequences

Breaking, version 2.0, with the new package name: v1 scripts fail at the
first call, not silently. `Ion` names the ion in its crystal field, not
the free ion of v1. A fit and a search share their code: one set or many.
A field dependence and a fit share it too: the rows are fields or sets, and
the computation is the same. The two kinds of rows aren't combined, so
there is no rule for pairing or crossing them.
The shapes of arrays are ADR-0011's, the observables' design ADR-0012's,
the names ADR-0013's.
