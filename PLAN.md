# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: the grand audit (advisor with the maintainer; no worker branch)

**Goal.** A summary of `qespace_cft` as it stands after the tables,
thermal and neutron branches, before release 2.0: what it holds, what is
decided, what is open, and what 2.0 needs. Nothing in the package changes
in this step; what the audit finds becomes the plan of the next branches.

**Steps.**

1. **What v2 holds.** The public API (`__all__`) against ADR-0010 to
   ADR-0013 and the accepted CONVs: every name in the register, every
   observable with its conditions, settings, core and units; every
   accepted CONV with a test naming it (CLAUDE.md 6.6). pytest, doctests,
   ruff and `nox` (numpy 1 and 2) on `main`.
2. **What is open.** The `OPEN:` of the draft CONV-0016 (the term in ⟨J⟩
   against Jensen and Mackintosh, Eq. 2.1.18); `magnetization_exchange`
   (a mean field needs its own CONV); the g-tensor (C7); P22 (v1's χ in a
   field); ideas set aside until now (the reuse of shared helpers, Q132).
3. **The tracking files.** AUDIT.md, NAMING.md and ROADMAP.md brought to
   the state of v2: findings fixed or settled by v2 removed, references to
   superseded ADRs replaced.
4. **What 2.0 needs.** The removal of `qespace_cef/` and of the v1
   comparisons in the tests, the repository renamed `qespace_cft` by the
   maintainer, a migration guide from NAMING.md, `examples/` against the
   real API, a pinned release (review L4).

**Files.** The advisor writes only AUDIT.md, NAMING.md, ROADMAP.md and
PLAN.md, each change shown to the maintainer first.

**The result** is a short report to the maintainer and the plan of the
branches for 2.0.

## After that

1. **Release 2.0**, as the audit plans it.

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
