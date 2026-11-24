# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-ion` (ADR-0005, ADR-0007, ADR-0008, CONV-0002, CONV-0006, CONV-0011, CONV-0014, CONV-0015)

**Goal.** `Ion`, the core of v2: the ion in its crystal field and a field,
holding the Hamiltonian and, computed lazily, its eigensystem (ADR-0005),
for any loop shape (ADR-0007). Its Zeeman term takes the sign of
CONV-0006, which v1 doesn't (P21); otherwise every result equals v1's.
No computed result of v1 changes.

**Steps.** Branch `feat/v2-ion`, one commit each:

1. `feat: the Hamiltonian of Ion`. `Ion(ion_data, parameters,
   Bxyz=(0, 0, 0))` in `qespace_cft/ion.py`: `hamiltonian`,
   `Σ_lm B_lm O_lm + gJ μB J·B` (CONV-0006), shape `S + (2J+1, 2J+1)`
   with S the broadcast of the parameters' shape and `Bxyz`'s
   `S_f + (3,)` (ADR-0007); inputs checked when built (the types, a
   finite `Bxyz` with 3 components); immutable, read-only arrays
   (ADR-0005, ADR-0008). Tests: in zero field equal to v1's `hamiltonian`;
   in a field B equal to v1's at −B (the two Zeeman signs, P21); a grid of
   parameters and fields equal to a loop of single points.
2. `feat: the lazy eigensystem of Ion`. Computed on first access, cached,
   read-only (ADR-0005): `energies` `S + (2J+1,)`; `eigenvectors`
   `S + (2J+1, 2J+1)` with `[..., m, n] = <m|n>`, the kets as columns
   (CONV-0002, ADR-0007); `excitation_energies` `S + (2J+1, 2J+1)`,
   `[..., i, f] = E_f − E_i` (CONV-0014); `Jxyz` `S + (3, 2J+1, 2J+1)`,
   `U† J U`. One batched `eigh` of H minus its mean, the mean added back
   (CONV-0015). Tests: `test_conv_0014_*` (the energies average to zero
   with `B00 = 0`; ε_if; the free ion in B along z, `E_0 = −gJ μB J B`;
   Hellmann–Feynman), `test_conv_0002_*` (`U† H U` diagonal; an operator
   to the eigenbasis and back), `test_conv_0006_*` (the free ion in B along
   z has ⟨J_z⟩ = −J in its ground state); energies equal to v1's in zero
   field and in a field; projectors on each level equal to v1's (v1's
   eigenvectors are rows, review M1); a grid equal to a loop.
3. `feat: moments and levels of Ion`. `magnetic_moment`, μB per state,
   `S + (2J+1, 3)`, `−gJ ⟨n|J|n⟩` (CONV-0006); `basis_labels`;
   `get_degeneracies()` by CONV-0015 for a single point, `ValueError` on a
   grid (ADR-0008). Tests: `test_conv_0006_*` (the moment along a large
   field approaches gJ μB J), `test_conv_0015_*` ported; per-level moments
   and degeneracies equal to v1's.
4. `feat: summary of Ion`. `summary(show_eigenvectors=True, precision=3)`
   for a single point, the canonical basis of CONV-0011 (Kramers pairs only
   for a time-even Hamiltonian). Tests `test_conv_0011_*` ported, every
   printed state inside its level.
5. `docs: describe Ion`: `ARCHITECTURE.md`, `CHANGELOG.md`, `AUDIT.md`
   (P21: done in v2, v1 keeps its sign until 2.0).

**Files.** `qespace_cft/__init__.py`, `qespace_cft/ion.py`,
`tests/cft/test_ion.py`, `ARCHITECTURE.md`, `CHANGELOG.md`, `AUDIT.md`.

**Not in this step.** The observables (the next branches); the g-tensor
(C7).

**Tests.** pytest (1244 passed, 20 xfailed on `main`, plus the new ones),
doctests of both packages, ruff. No nox.

## After that: the rest of `refactor/api-v2`

Each a branch of its own, each green, each checked against v1 (eigenvectors
transposed, review M1):

1. **Thermal observables:** populations, `thermodynamics`, magnetisation
   with and without exchange, `susceptibility` (ADR-0008, CONV-0013).
2. **Neutron observables:** `scattering_weights` and the cross sections in
   ADR-0007's shapes (CONV-0007, CONV-0014).
3. **Release 2.0:** remove `qespace_cef/`, the repository renamed
   `qespace_cft` by you, a migration guide, a pinned release (review L4).

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
