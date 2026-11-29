# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-thermal` (tries the drafts ADR-0010 to ADR-0013, CONV-0016)

**Goal.** `Ion.with_field` and the thermal observables of `qespace_cft`:
`thermodynamics`, `magnetization` and `susceptibility`, each at the
`Ion`'s field (draft ADR-0012). They try what the last branch could not:
a core with axes, a named tuple, χ in a field (draft CONV-0016). The
drafts are decided in code: where the code shows one of them unclear or
wrong, the report says so as a proposal; ADR-0010 and ADR-0013 are
accepted when this branch merges. Every result equals v1's (in a field,
v1's at −B, AUDIT P21).

**Steps.** Branch `feat/v2-thermal`, one commit each:

1. `refactor: one check of the field for Ion and with_field`. The
   constructor's checks of `Bxyz` (shape `(3,)` or `(N, 3)`, rows,
   finite, not both values and field as rows) in one private function the
   next step reuses. No change of behaviour: the tests of `Ion` pass
   unchanged.
2. `feat: Ion.with_field(Bxyz) (ADR-0010)`. A new `Ion` of the same
   `ion_data` and `parameters` in the field `Bxyz`, through the same check
   as the constructor. Tests: equal to `Ion(ion.ion_data, ion.parameters,
   Bxyz)` bit for bit, for `(3,)` and `(N, 3)`; the old `Ion` unchanged;
   sets and fields as rows raise as in the constructor; the stack of
   `StevensOperators` shared.
3. `feat: thermodynamics(ion, temperature) as a named tuple (ADR-0012)`.
   `partition_function`, `internal_energy`, `free_energy`, `entropy`,
   `heat_capacity` (ADR-0013, rule 6), core `()`, units of CONV-0003 (meV,
   k_B), the zero of CONV-0014: U and F measured from it, S and C
   independent of it. Tests: two-level and free-ion limits; S → k_B ln g
   of the ground level as T → 0 and → ln(2J+1) as T → ∞; F = U − TS;
   S and C unchanged by `B00`; equal to v1's; shapes of ADR-0011.
4. `feat: magnetization(ion, temperature) (CONV-0006)`. The thermal moment
   in μB per ion, core `(3,)`. Tests: the free ion gives the Brillouin
   function; M along a large field → gJ J; equal to −(v1's at −B); the
   thermodynamic identity `M = −∂F/∂B` by a central difference with
   `with_field`; shapes of ADR-0011.
5. `feat: susceptibility(ion, temperature) (CONV-0016)`. χ in μB/T per
   ion, core `(3, 3)`, at the `Ion`'s field. Tests: every test of
   CONV-0016's Consequences, named `test_conv_0016_*`; at B = 0 equal to
   v1's (CONV-0013); the central difference of `magnetization` with
   `with_field` at B ≠ 0.
6. `docs: describe the thermal observables`: `ARCHITECTURE.md`,
   `CHANGELOG.md`.

**Files.** `qespace_cft/__init__.py`, `qespace_cft/ion.py`,
`qespace_cft/observables.py`, `tests/cft/test_ion.py`,
`tests/cft/test_observables.py`, `tests/cft/test_logging.py`,
`ARCHITECTURE.md`, `CHANGELOG.md`.

**Risks.** The partition function of unshifted energies (CONV-0014)
overflows at low T for a large spread; ln Z, U, F, S and C must not. If
returning Z itself is a problem, the report says so as a proposal.

**The report** gives, besides the numbers, findings on the drafts ADR-0010
to ADR-0013 and CONV-0016, as proposals.

**Not in this step.** `magnetization_exchange` (a mean field needs its
own CONV); the neutron observables; v1.

**Tests.** pytest (the count on `main`, plus the new ones), doctests of
both packages, ruff on `qespace_cft` and `tests`. No nox.

## After that: the rest of `refactor/api-v2`

Each a branch of its own, each green, each checked against v1 (eigenvectors
transposed, review M1):

1. **Neutron observables:** `scattering_weights` and the cross sections in
   ADR-0011's shapes (CONV-0007, CONV-0014); then ADR-0011 and ADR-0012
   are accepted.
2. **Release 2.0:** remove `qespace_cef/`, the repository renamed
   `qespace_cft` by you, a migration guide, a pinned release (review L4).

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
