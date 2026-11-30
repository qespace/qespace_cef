# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: the rest of the grand audit (advisor with the maintainer; no worker branch)

**Goal.** Close the grand audit: what is still unchecked on v2, and the
tracking files brought to v2. Nothing in the package changes in this step;
what it finds goes into AUDIT.md and the plan of the branches for 2.0.

**Steps.**

1. **`nox` on v2** (AUDIT T1): every session, numpy 1 and 2, on `main`;
   the numbers into AUDIT.md section 1.
2. **NAMING.md** brought to v2: the map from v1's names to v2's as the
   accepted ADR-0013 and the code have them; the base of the migration
   guide (AUDIT.md section 5, item 4).
3. **ROADMAP.md** brought to v2: what v2 settled removed, the open
   decisions of AUDIT.md section 4 and the ideas set aside (Q132) in.
4. **The plan of the branches for 2.0**, from AUDIT.md section 5, as the
   next *Now*.

**Files.** The advisor writes only AUDIT.md, NAMING.md, ROADMAP.md and
PLAN.md, each change shown to the maintainer first.

## After that

1. **Release 2.0**, as step 4 plans it.

Then **the g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
CONV-0011's basis, returning G or the principal values and axes; then P4
and P17. Other fixes wait for a source: P14 (sources of the ion table).
