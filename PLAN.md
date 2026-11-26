# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-tables` (implements the drafts ADR-0010 to ADR-0013)

**Goal.** Bring `qespace_cft` to the drafts ADR-0010 (objects), ADR-0011
(shapes), ADR-0012 (observables) and ADR-0013 (names): parameter sets as a
table, the `Ion` at zero field, the field a condition of the first
observable, `energies_in_field`, and the rest of the logging (ADR-0009).
The drafts are decided in code: where the code shows one of them unclear
or wrong, the report says so as a proposal; they are accepted when this
branch merges. Every result equals v1's (in a field, v1's at −B, AUDIT
P21).

**Steps.** Branch `feat/v2-tables`, one commit each:

1. `refactor: CrystalFieldParameters as a table of sets (ADR-0010)`.
   `CrystalFieldParameters(indices, values, notation, units,
   point_group)`: `indices` K distinct `(l, m)` pairs, `values` `(K,)` or
   `(N, K)`; `indices`, `values`, `with_values(values)`; checks, units,
   the odd-rank warning and immutability as now. Tests: equal to v1's
   `CEFpars` for one set and N sets; `(K,)` gives no set axis, `(1, K)`
   one of length 1; each error.
2. `refactor: Ion at zero field, its sets on the first axis (ADR-0010,
   ADR-0011)`. `Ion(ion_data, parameters)`, without `Bxyz`; arrays
   `[N] + core`; `get_degeneracies(set_index=None)` and
   `summary(set_index=None, ...)` on one set (ADR-0012). Tests: equal to
   v1's in zero field (Hamiltonian, energies, level projectors) for one
   set and N sets; the CONV tests of `Ion` that need no field stay.
3. `perf: one product for the Hamiltonians of N sets`. The Stevens
   operators cached per J and `(l, m)`, stacked per `indices`; the
   Hamiltonians are `values @ stack`. Results bit-identical to step 2.
   Report the time of an `Ion` of Ho³⁺ with one set and with 10⁴ sets,
   before and after.
4. `feat: energies_in_field(ion, Bxyz) (ADR-0011, ADR-0012, CONV-0006)`
   in a new `qespace_cft/observables.py`, the first observable, with the
   rule of ADR-0011: `Bxyz` one 3-vector or rows `(M, 3)`, the result
   `[N] + [M] + (2J+1,)`. Tests: equal to v1's at −B; the Zeeman tests of
   CONV-0006 and CONV-0014 that need a field move here; the shapes of
   ADR-0011's examples; each error.
5. `feat: log messages of the tables (ADR-0009)`. `get_logger` in
   `parameters` and `observables`; `Ion`'s messages in sets; each
   observable logs once per call its sets, rows and how each condition was
   read. Tests with `caplog`.
6. `docs: describe the tables`: `ARCHITECTURE.md`, `CHANGELOG.md`.

**Files.** `qespace_cft/__init__.py`, `qespace_cft/parameters.py`,
`qespace_cft/ion.py`, `qespace_cft/operators.py`,
`qespace_cft/observables.py`, `tests/cft/test_parameters.py`,
`tests/cft/test_ion.py`, `tests/cft/test_operators.py`,
`tests/cft/test_observables.py`, `tests/cft/test_logging.py`,
`ARCHITECTURE.md`, `CHANGELOG.md`.

**The report** gives, besides the numbers, findings for the four drafts:
what the code showed unclear, wrong or awkward, as proposals.

**Not in this step.** The other observables (the next branches); v1.

**Tests.** pytest (the count on `main`, plus the new ones), doctests of
both packages, ruff. No nox.

## After that: the rest of `refactor/api-v2`

Each a branch of its own, each green, each checked against v1 (eigenvectors
transposed, review M1):

1. **Thermal observables:** populations, `thermodynamics`, magnetisation
   with and without exchange, `susceptibility` (ADR-0011, ADR-0012, CONV-0013).
2. **Neutron observables:** `scattering_weights` and the cross sections in
   ADR-0011's shapes (CONV-0007, CONV-0014).
3. **Release 2.0:** remove `qespace_cef/`, the repository renamed
   `qespace_cft` by you, a migration guide, a pinned release (review L4).

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
