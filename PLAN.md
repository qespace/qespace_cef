# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-inputs` (ADR-0005, ADR-0006, ADR-0007, ADR-0008, CONV-0001, CONV-0003)

**Goal.** The inputs of an `Ion`: `IonData`, the data of the free ion, and
`CrystalFieldParameters`, the parameters of the crystal field, both
immutable (ADR-0008), in `qespace_cft`. Every value equals v1's, so the
`Ion` branch builds on checked inputs. No computed result of v1 changes.

**Steps.** Branch `feat/v2-inputs`, one commit each:

1. `feat: tables of qespace_cft`. `tables`, private (ADR-0006): the ion
   table (J, gJ, the Stevens factors, the form-factor coefficients) and the
   point groups with their allowed parameters, ported from v1's `ion.py`,
   `data_containers.py` and `CEFpars.allowed_Bpars`. Tests: every entry
   equal to v1's.
2. `feat: IonData of qespace_cft`. `IonData(name)`: `J`, `gJ`, `alpha`,
   `beta`, `gamma`, `form_factor(Qnorm)`, `form_factor_coefficients`
   (ADR-0006); an unknown ion raises `ValueError`; immutable, arrays
   read-only (ADR-0008). P13 and P14 stay in its docstring. Tests: every
   ion equal to v1's `Ion`, the form factor at |Q| = 0 … 12 Å⁻¹ equal to
   v1's `mff`; assigning an attribute or writing an array raises.
3. `feat: CrystalFieldParameters of qespace_cft`.
   `CrystalFieldParameters(values, notation='stevens', units='meV',
   point_group='C1')`: `values` maps `(l, m)` integer tuples to numbers or
   arrays that broadcast to a loop shape S_p (ADR-0007), stored in meV
   (CONV-0003) read-only; `units` `'meV'`, `'K'`, `'invcm'`; another
   `notation` raises `NotImplementedError` (ADR-0008); an (l, m) that
   `stevens_operator` doesn't implement, or a key that isn't two integers,
   raises `ValueError`; an odd rank warns (`UserWarning`, as v1, Q12);
   `allowed(point_group)` gives the `(l, m)` of v1's table, its known
   errors as a strict xfail (review H6). Tests: values and conversions
   equal to v1's `CEFpars`, the loop shape of array values, immutability,
   each error and the warning.
4. `docs: describe the v2 inputs`: `ARCHITECTURE.md` (the module map and
   test tree of `qespace_cft`), `CHANGELOG.md`.

**Files.** `qespace_cft/__init__.py`, `qespace_cft/tables.py`,
`qespace_cft/ion_data.py`, `qespace_cft/parameters.py`,
`tests/cft/test_tables.py`, `tests/cft/test_ion_data.py`,
`tests/cft/test_parameters.py`, `ARCHITECTURE.md`, `CHANGELOG.md`.

**Not in this step.** The conversion between notations (ADR-0008: Stevens
only); the sources of the ion table (P14) and the Ce form factor (P13);
the point groups' errors (H6, for the crystallography symmetry API).

**Tests.** pytest (948 passed, 19 xfailed on `main`, plus the new ones,
one more strict xfail for H6), doctests of both packages, ruff. No nox.

## After that: the rest of `refactor/api-v2`

Each a branch of its own, each green, each checked against v1 (eigenvectors
transposed, review M1):

1. **`Ion`:** the Hamiltonian with the sign of CONV-0006 (P21), the lazy,
   cached, batched eigensystem (ADR-0005, ADR-0007), `energies`,
   `excitation_energies` (A16, CONV-0014), `Jxyz`, levels by CONV-0015,
   `get_degeneracies`, `summary` (CONV-0011).
2. **Thermal observables:** populations, `thermodynamics`, magnetisation
   with and without exchange, `susceptibility` (ADR-0008, CONV-0013).
3. **Neutron observables:** `scattering_weights` and the cross sections in
   ADR-0007's shapes (CONV-0007, CONV-0014).
4. **Release 2.0:** remove `qespace_cef/`, the repository renamed
   `qespace_cft` by you, a migration guide, a pinned release (review L4).

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
