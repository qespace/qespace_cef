---
id: ADR-0012
title: Observables and inputs of the v2 API
status: accepted
date: 2026-11-26
supersedes: ADR-0008
superseded_by:
---

## Context

ADR-0008 fixed what the first release supports, that the inputs are
immutable, and what each observable returns, with shapes and in the ion's
own field. ADR-0011 sets every shape, so the returns are restated here
without them; CONV-0016 defines the susceptibility at any field.

## Options

1. Keep ADR-0008.
2. Keep its choices, without shapes and signatures.

## Decision

Option 2.

- **Notations.** The first release supports `notation='stevens'` only;
  another value raises `NotImplementedError`. A further notation of
  CONV-0001 (Table 5) comes with its conversion and tests against an
  independent table.
- **Immutable inputs.** `IonData` and `CrystalFieldParameters` are
  immutable like `Ion`, so a solved `Ion` cannot disagree with its inputs.
- **Every observable is taken at the `Ion`'s field** and takes no field
  of its own; the susceptibility too, as CONV-0016 defines it.
- **Spectra return their weights only**; their energies are the
  `Ion`'s excitation energies (CONV-0014).
- **A cross section is NaN** for an excitation the neutron cannot make,
  `E_f − E_i` above the incident energy: no number stands for an
  impossible event, and a sum over such entries shows it.
- **The incident energy and the mean-square displacement are settings**
  of the cross sections, one value per call; several incident energies
  are several calls.
- **Thermodynamics returns a named tuple** of the quantities of ADR-0013,
  rule 6.
- **What concerns one Hamiltonian**, `get_degeneracies` and `summary`,
  takes its index along N when the `Ion` has rows.
- **The g-tensor** waits for its convention (AUDIT C7).

Units are CONV-0003's; what each quantity is follows its CONV.

## Consequences

The worker implements one set of choices, and a review checks each
observable against it and ADR-0011. A v1 user meets, beyond the names:
spectra without their energies, thermodynamics with named fields, and a
susceptibility in a field. A new observable
follows the same choices; one that needs another is a new ADR.
