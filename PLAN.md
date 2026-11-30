# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-neutron` (tries the drafts ADR-0011 and ADR-0012)

**Goal.** The neutron observables of `qespace_cft`: `scattering_weights`,
`cross_section_crystal` and `cross_section_powder`, at the `Ion`'s field.
They try what the thermal branch could not: several conditions in one
call (temperature with Q), settings (`E_incident`, `u2`), a core of
`(2J+1, 2J+1, 3, 3)` with the quantity last (ADR-0011, rule 6), and
spectra as weights only, their energies the `Ion`'s `excitation_energies`
(ADR-0012). Where the code shows a draft unclear or wrong, the report says
so as a proposal; ADR-0011 and ADR-0012 are accepted when this branch
merges. Every result equals v1's (in a field, v1's at −B, AUDIT P21).

**Steps.** Branch `feat/v2-neutron`, one commit each:

1. `docs: point to ADR-0010 and ADR-0013`. The docstrings, comments and
   tests of `qespace_cft` and `tests/cft`, and `ARCHITECTURE.md`, cite the
   accepted ADR-0010 and ADR-0013 where they cite the superseded ADR-0005
   and ADR-0006; the rule numbers of ADR-0006 are those of ADR-0013. No
   change of behaviour.
2. `feat: scattering_weights(ion, temperature) (CONV-0007)`. The weights
   `p_i <i|J_α|f><f|J_β|i>` of S^{αβ}, complex and Hermitian in (α, β),
   `[N] + [M] + (2J+1, 2J+1, 3, 3)`, `[..., i, f, α, β]` the transition
   from i to f; the energies are `ion.excitation_energies` (CONV-0014).
   The product of matrix elements is computed once: `_pair_products` of
   `susceptibility` becomes the real part of it. Tests: the CONV-0007 tests
   on S (detailed balance, the sum rule J(J+1)); Hermitian in (α, β);
   equal to v1's `scattering_function` at −B, transposed to the new layout;
   `susceptibility` unchanged; shapes of ADR-0011.
3. `feat: cross_section_crystal(ion, temperature, Qxyz, E_incident, u2)
   (CONV-0007)`. Conditions temperature (K) and `Qxyz` (Å⁻¹, local frame,
   CONV-0004), one value or rows of the same M; settings `E_incident`
   (meV) and `u2` (Å²), one value each. Result `[N] + [M] + (2J+1, 2J+1)`
   in barn sr⁻¹ per ion. Where `E_f − E_i` exceeds `E_incident`, as v1:
   NaN without a warning; the report proposes whether to keep it. Tests:
   equal to v1's at −B; the full projector against the diagonal for Q
   along an axis; rows of temperature and Q paired, of different lengths
   a `ValueError`; a setting given as rows a `ValueError`.
4. `feat: cross_section_powder(ion, temperature, Qnorm, E_incident, u2)
   (CONV-0007)`. The projector averaged to `(2/3) δ_αβ`, `Qnorm` in Å⁻¹.
   Tests: equal to v1's at −B; equal to `cross_section_crystal` averaged
   over Q directions (the CONV-0007 test).
5. `docs: describe the neutron observables`: `ARCHITECTURE.md`,
   `CHANGELOG.md`.

**Files.** `qespace_cft/__init__.py`, `qespace_cft/observables.py`,
`qespace_cft/*.py` and `tests/cft/*.py` for step 1 only,
`tests/cft/test_observables.py`, `tests/cft/test_logging.py`,
`ARCHITECTURE.md`, `CHANGELOG.md`.

**Risks.** Memory: `[N] + [M] + (2J+1, 2J+1, 3, 3)` complex is 2·9·(2J+1)²
floats per data point; the docstring says it, as for χ. Whether
`E_incident` and `u2` are settings or conditions is the observables'
design (ADR-0012); the plan takes them as settings, and the report says if
a use needs them as rows.

**The report** gives, besides the numbers, findings on the drafts ADR-0011
and ADR-0012, as proposals.

**Not in this step.** Polarised cross sections; v1; CONV-0016's
acceptance (the maintainer's check of Eq. 2.1.18).

**Tests.** pytest (the count on `main`, plus the new ones), doctests of
both packages, ruff on `qespace_cft` and `tests`. No nox.

## After that

1. **A grand audit** of the package as it stands, with the maintainer:
   what v2 holds, what is left of AUDIT.md, NAMING.md and ROADMAP.md.
2. **Release 2.0:** remove `qespace_cef/`, the repository renamed
   `qespace_cft` by you, a migration guide, a pinned release (review L4).

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
