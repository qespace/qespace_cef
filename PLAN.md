# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: `feat/v2-logging-trial` (a trial of the draft ADR-0009)

**Goal.** Try the draft ADR-0009 in as few places as possible, to see how
it behaves under pytest and in use before it is accepted. The findings may
revise the ADR; the branch is merged only if they don't contradict it.
Requires `feat/v2-ion` merged: `Ion` is the one place that logs. v1 and
`qespace_cft`'s other modules are not touched.

**Steps.** Branch `feat/v2-logging-trial`, one commit each:

1. `feat: the logging switch of qespace_cft`. `config.log_level = None`,
   documented: `None` prints nothing, a level name (`'DEBUG'`, `'INFO'`,
   …) prints that level and above, read at every message; a user who
   configures logging themselves sets `None` to avoid every line twice.
   `qespace_cft/__init__.py` attaches one handler to the `qespace_cft`
   logger, printing `module | level | message`, with a filter that reads
   `config.log_level`; the logger passes messages on to the root logger.
   Tests: with `None` nothing reaches stderr, yet `caplog` records the
   message; with `'DEBUG'` the line appears, with its module; a change of
   `config.log_level` acts at the next message, without a reload; with a
   root handler of the user's, `None` gives one line and `'DEBUG'` two
   (the documented double line).
2. `feat: debug messages of Ion`. A module logger in `ion.py`, `DEBUG`
   once on first computation: building the `Ion` (J, the number of
   points), solving the Hamiltonians (how many, the time), building
   `Jxyz` (its size in MB). Nothing on later accesses, nothing per point,
   lazy formatting. Tests with `caplog`: each message once; a second
   access logs nothing; the module name is `qespace_cft.ion`; the
   odd-rank `UserWarning` of `CrystalFieldParameters` still shows with
   `config.log_level = None` (`pytest.warns`).
3. `docs: describe the logging trial`: `ARCHITECTURE.md` (the switch, the
   test tree), `CHANGELOG.md`.

**Files.** `qespace_cft/config.py`, `qespace_cft/__init__.py`,
`qespace_cft/ion.py`, `qespace_cft/_logging.py`, `tests/cft/test_logging.py`,
`tests/cft/test_config.py`, `ARCHITECTURE.md`, `CHANGELOG.md`. The last
two source files were added after the review of the trial (2026-11-25),
for the corrections to the revised draft ADR-0009.

**The report** gives, besides the numbers, findings for ADR-0009:
- the output of a full `pytest` run with `None` and with `'DEBUG'`
  (`-p no:logging` and with pytest's own log display), and whether it
  stays readable;
- the cost of logging: an `Ion` of 1 and of 10⁴ points of Ho³⁺, solved
  with `None` and with `'DEBUG'`;
- anything in the ADR that turned out unclear, wrong or awkward to
  implement, as a proposal, not a change.

**Not in this step.** Observables (none exist in `qespace_cft` yet); the
provenance record (with the fits); the default `'INFO'` (at maturity).

**Tests.** pytest (the count on `main` after `feat/v2-ion`, plus the new
ones), doctests of both packages, ruff. No nox.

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
