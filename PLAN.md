# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-scaffold` (ADR-0005, ADR-0006, ADR-0007, CONV-0001, CONV-0005)

**Goal.** The first branch of `refactor/api-v2`: the package `qespace_cft`
next to the unchanged `qespace_cef` (ADR-0005), with the parts that hold no
solved state: constants, the config, and the J and Stevens operators. Every
value equals v1's, so the later branches build on a checked base. No
computed result of v1 changes.

**Steps.** Branch `feat/v2-scaffold`, one commit each:

1. `build: package qespace_cft next to qespace_cef`. The build packages
   both directories (ADR-0005); `qespace_cft/__init__.py` with
   `__version__` from the metadata of the distribution, still
   `qespace_cef`, and an explicit `__all__` (ADR-0006, rule 10). The v2
   tests live in `tests/cft/`, mirroring `qespace_cft/` (CLAUDE.md 6.1);
   pytest gets `--import-mode=importlib` so test files of the same name in
   `tests/` and `tests/cft/` don't collide. Test: `import qespace_cft`, its
   `__version__` equals `qespace_cef.__version__`, and v1's tests are
   unchanged.
2. `feat: constants and config of qespace_cft`. `constants`: `mu_B`
   (meV/T), `k_B` (meV/K), `invcm2meV`, `gamma_n`, `r0`, `gamma_r0_sq`,
   the SI values private, with the CODATA 2022 source (ADR-0006, rule 9;
   N18). `config`: `rtol`, `E_floor`, described by CONV-0015. Tests: the
   values against CODATA 2022 written in the test, and equal to v1's.
3. `feat: angular-momentum matrices of qespace_cft`. `operators`: `J_x`,
   `J_y`, `J_z`, `J_p`, `J_m` (CONV-0005, N1), raising `ValueError` unless
   J is a non-negative multiple of ½. Tests `test_conv_0005_*` ported, and
   the matrices bit-identical to v1's for J = ½ … 8.
4. `feat: stevens_operator(J, l, m) of qespace_cft`. One function in place
   of `StevensBase` (A6, A14, N1, N2): the operator of rank l and order m
   (m < 0 the sine type), raising `ValueError` for an (l, m) it does not
   implement. Tests `test_conv_0001_*` ported, and every implemented
   operator bit-identical to v1's for J = ½ … 8.
5. `fix(config): describe the level tolerance by CONV-0015`. v1's
   `config.py` still describes CONV-0008's `max|E|`.
6. `docs: describe the v2 scaffold`: `ARCHITECTURE.md` (the two packages,
   the module map and test tree of `qespace_cft`), `DEV.md` (the doctest
   command for both packages), `CHANGELOG.md`.

**Files.** `pyproject.toml`, `qespace_cft/__init__.py`,
`qespace_cft/constants.py`, `qespace_cft/config.py`,
`qespace_cft/operators.py`, `qespace_cef/config.py`,
`tests/cft/test_init.py`, `tests/cft/test_constants.py`,
`tests/cft/test_config.py`, `tests/cft/test_operators.py`,
`ARCHITECTURE.md`, `DEV.md`, `CHANGELOG.md`.

**Risks.** Whether `uv_build` packages two top-level modules from one
project; if it can't, stop and report, as a change of build backend needs
the maintainer. `qespace_cft` imports nothing from `qespace_cef`, which
goes at 2.0; its tests import v1 only to compare.

**Tests.** pytest (611 passed, 19 xfailed on `main`, plus the new ones),
doctests of both packages, ruff. No nox.

## After that: the rest of `refactor/api-v2`

Each a branch of its own, each green, each checked against v1 (eigenvectors
transposed, review M1):

1. **Inputs:** `IonData` and `CrystalFieldParameters`, immutable, Stevens
   only, `(l, m)` keys, units, point group, the odd-rank warning (ADR-0005,
   ADR-0008).
2. **`Ion`:** the Hamiltonian with the sign of CONV-0006 (P21), the lazy,
   cached, batched eigensystem (ADR-0005, ADR-0007), `energies`,
   `excitation_energies` (A16, CONV-0014), `Jxyz`, levels by CONV-0015,
   `get_degeneracies`, `summary` (CONV-0011).
3. **Thermal observables:** populations, `thermodynamics`, magnetisation
   with and without exchange, `susceptibility` (ADR-0008, CONV-0013).
4. **Neutron observables:** `scattering_weights` and the cross sections in
   ADR-0007's shapes (CONV-0007, CONV-0014).
5. **Release 2.0:** remove `qespace_cef/`, the repository renamed
   `qespace_cft` by you, a migration guide, a pinned release (review L4).

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
