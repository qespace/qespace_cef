---
id: ADR-0008
title: Observables and inputs of the v2 API
status: superseded
date: 2026-11-24
supersedes:
superseded_by: ADR-0012
---

> Superseded by ADR-0012 on 2026-11-30: the same choices without shapes
> and signatures, every observable at the Ion's field, NaN cross sections
> and settings; tried in `feat/v2-tables` to `feat/v2-neutron`.

## Context

ADR-0005 fixed the v2 objects, ADR-0006 their names and ADR-0007 the
layout of their arrays. The independent review (`AUDIT_GPT.md`) found
three things these leave open: which parameter notations the first release
supports (M2), whether the inputs of an `Ion` can change after it is solved
(M4: in v1, editing the parameters of a solved ion left its energies
stale), and what each observable returns (M10).

## Options

1. Leave them to the implementation, decided function by function.
2. Decide them here, once for the whole API.

## Decision

Option 2.

- **Notations.** The first release supports `notation='stevens'` only;
  another value raises `NotImplementedError`. Each further notation of
  CONV-0001 (Table 5) is added with its conversion and tests against an
  independent table.
- **Immutable inputs.** `IonData` and `CrystalFieldParameters` are
  immutable like `Ion` (ADR-0005): their values are stored read-only, with
  no setters, so a solved `Ion` cannot disagree with its inputs.
- **Observables.** Each takes the `Ion` first and broadcasts as in
  ADR-0007; S is the loop shape of the ion and the temperature together:

  | Observable | Returns |
  |---|---|
  | `boltzmann_population(ion, temperature)` | populations, `S + (2J+1,)` |
  | `thermodynamics(ion, temperature)` | a named tuple of `partition_function`, `internal_energy`, `free_energy`, `entropy`, `heat_capacity`, each of shape S |
  | `magnetization(ion, temperature)` | `S + (3,)`, in the ion's own field `Bxyz` |
  | `magnetization_exchange(ion, temperature, lam, conv_tol, max_iterations)` | `S + (3,)`, as `magnetization` |
  | `susceptibility(ion, temperature, method)` | `S + (3, 3)`, at zero field (CONV-0013) |
  | `scattering_weights(ion, temperature)` | the weights only, `S + (3, 3, 2J+1, 2J+1)`; the energies are `ion.excitation_energies` |
  | `cross_section_crystal`, `cross_section_powder` | the weights only, `broadcast(S, Q) + (2J+1, 2J+1)` |

  `Ion.get_degeneracies()` is defined for a single point (loop shape
  `()`); on a grid it raises `ValueError`, because the levels differ from
  point to point (ADR-0007). The g-tensor waits for its convention (AUDIT
  C7).

Units are those of CONV-0003; what each quantity is follows its CONV.

## Consequences

The worker implements one contract, and the review checks each observable
against this table. v1 users meet three changes beyond the names: the
spectra no longer return their energies, thermodynamics returns named
fields, and the magnetisation takes its field from the ion. A new
observable follows the same pattern and is added to the table by a new
ADR.
