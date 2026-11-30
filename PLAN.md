# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `test/crosscheck-pycrystalfield` (AUDIT T2, A18; 2.0 item 2)

**Goal.** Compare `qespace_cft` with PyCrystalField, an independent code,
on what both compute: levels and eigenstates, thermodynamics, magnetisation,
susceptibility and neutron spectra. Two kinds of tests: live comparisons,
opt-in (marker `crosscheck`, dependency group `crosscheck`, PyCrystalField
at `de5abbf`), and frozen references written from PyCrystalField once,
checked by the default suite without it. Where the two codes differ, the
difference is recorded and explained, never tuned away; `qespace_cft`
itself does not change in this step.

**Before it starts.** The group `crosscheck` (PyCrystalField and PyYAML)
and the marker are committed on `main` by the maintainer.

**Steps.** Branch `test/crosscheck-pycrystalfield`, one commit each:

1. `test: a crosscheck folder for PyCrystalField`. `tests/crosscheck/`,
   each file starting with `pytest.importorskip("PyCrystalField")`; one
   private helper there that builds the PyCrystalField object from the
   same ion and parameters (its parameter names, the sine type, units)
   and maps its basis and energies to ours (CONV-0005, CONV-0014). A nox
   session `crosscheck`. Tests: the helper on one ion, both codes giving
   the same Hamiltonian or, where their conventions differ, the
   difference named.
2. `test(crosscheck): levels and eigenstates`. The ten ions of `IonData`,
   random parameter sets of every implemented (l, m) (a fixed seed, a
   bounded number), the sine type included; in zero field and in fields.
   Energies to `config.rtol` of their spread; eigenstates by the level
   projectors (CONV-0015).
3. `test(crosscheck): thermodynamics, magnetisation and susceptibility`.
   What PyCrystalField offers of `thermodynamics`, `magnetization` and
   `susceptibility`, in its definitions (M/B or dM/dB, units, sign of the
   field, CONV-0006, CONV-0013, draft CONV-0016), at several fields and
   temperatures.
4. `test(crosscheck): neutron spectra`. The powder cross section and the
   intensity of each transition (CONV-0007: k_f/k_i, form factor, the
   2/3 of the powder); a single-crystal Q direction if PyCrystalField
   computes one, else the report says so (AUDIT T2, P23).
5. `test: frozen references from PyCrystalField`. A script in
   `tests/crosscheck/` that writes, with the group, one small data file
   in `tests/data/` (a few ions and parameter sets: levels, level
   projectors, M, χ, powder weights), with the PyCrystalField commit,
   the parameters and the units in it; and a test in the default suite
   that checks `qespace_cft` against the file without importing
   PyCrystalField. The file is regenerated only when the pin changes
   (CLAUDE.md 6.7). Its size is reported; keep it below 200 kB.
6. `docs: describe the crosscheck tests`. `ARCHITECTURE.md` (test tree:
   `tests/crosscheck/` and `tests/data/`, which don't mirror a module) and
   `DEV.md` (the commands, when to run them).

**Files.** `tests/crosscheck/` (new), `tests/data/` (new), one new test file
for the frozen references in `tests/cft/`, `noxfile.py`, `ARCHITECTURE.md`,
`DEV.md`. Not `qespace_cft/`, `qespace_cef/` or `pyproject.toml`: a
difference that looks like a bug of `qespace_cft` becomes a strict `xfail`
with the numbers and is reported.

**Risks.** The two codes may differ in conventions: the normalisation or
sign of the sine-type operators (CONV-0001), the basis order and phases
(CONV-0005), the Zeeman sign (CONV-0006), the zero of energy (CONV-0014),
what "susceptibility" is, the normalisation of intensities. Each is named
in the test and the report; none is decided in the test (CLAUDE.md 3.1).
PyCrystalField compiles with numba on the first call and prints a banner;
its banner says 2.4.1, its package metadata 2.3.11.

**When the crosscheck tests run.** Not on every commit: in the checks of a
branch that touches the Hamiltonian or the observables, in the advisor's
review of it, and before a release (`uv run nox -s crosscheck`).

**The report** gives, per quantity, the largest deviation and the tolerance,
every convention difference found, the runtime of
`uv run --group crosscheck pytest -m crosscheck`, and the size of the data
file.

**Tests.** pytest (1757 passed, 20 xfailed on `main`, plus the frozen-reference
test), the crosscheck tests with the group, doctests, ruff on `tests`. No
other nox session.

## After that

1. **The rest of the grand audit:** `nox` on v2 (AUDIT T1); NAMING.md and
   ROADMAP.md brought to v2.
2. **Release 2.0:** AUDIT.md, section 5.

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
