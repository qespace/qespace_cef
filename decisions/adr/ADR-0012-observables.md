---
id: ADR-0012
title: Observables and inputs of the v2 API
status: draft
date: 2026-11-26
supersedes: ADR-0008
superseded_by:
---

## Context

ADR-0008 fixed what the first release supports, that the inputs are
immutable, and what each observable returns, with shapes and in the ion's
own field. ADR-0010 takes the field out of the `Ion` and ADR-0011 sets
every shape, so the returns are restated here without them.

## Options

1. Keep ADR-0008.
2. Keep its choices, without shapes and signatures, with the field as a
   condition.

## Decision

Option 2.

- **Notations.** The first release supports `notation='stevens'` only;
  another value raises `NotImplementedError`. A further notation of
  CONV-0001 (Table 5) comes with its conversion and tests against an
  independent table.
- **Immutable inputs.** `IonData` and `CrystalFieldParameters` are
  immutable like `Ion`, so a solved `Ion` cannot disagree with its inputs.
- **The field is a condition** of the observables that depend on it:
  populations, thermodynamics, magnetisation, energies in a field. The
  susceptibility takes no field: it is the response at zero field
  (CONV-0013).
- **Spectra return their weights only**; their energies are the
  `Ion`'s excitation energies (CONV-0014).
- **Thermodynamics returns a named tuple** of the quantities of ADR-0013,
  rule 6.
- **What concerns one set**, `get_degeneracies` and `summary`, takes the
  index of the set when there are several.
- **The g-tensor** waits for its convention (AUDIT C7).

Units are CONV-0003's; what each quantity is follows its CONV.

## Consequences

The worker implements one set of choices, and a review checks each
observable against it and ADR-0011. A v1 user meets, beyond the names:
spectra without their energies, thermodynamics with named fields, and the
field passed to the observable instead of the ion. A new observable
follows the same choices; one that needs another is a new ADR.
