# Plan: the next implementation step

The step being worked on now, in the form of CLAUDE.md 2.3. It borrows from
[`AUDIT.md`](AUDIT.md) or comes from a discussion, follows the rules
(`CLAUDE.md` and `decisions/`), and is replaced when the step is done. It is
tracking, not a rule (ADR-0004). Ideas for later are in
[`ROADMAP.md`](ROADMAP.md).

## Now: decisions before v2 (advisor and maintainer, no worker)

**Goal.** The rules `refactor/api-v2` builds on are settled and keep to
their domains (ADR-0004), so v2 is planned once and not reworked.
`fix/pre-v2` is merged (`3e2fdd5`): v1 is the reference v2's tests compare
with (ADR-0005). No package code changes.

**Steps.**

1. **CONV-0007 and CONV-0011:** code names out, pointers to CONV-0014 and
   CONV-0015, the incident energy `E_inc`, Kramers pairs only for a
   time-even Hamiltonian; editorial or superseding, your call.
2. **The v2 details** (review M2, M4, M10): `notation='stevens'` only in
   the first release; `CrystalFieldParameters` and `IonData` immutable
   like `Ion`; what each observable returns.
3. **Plan `refactor/api-v2`:** the branches, each green, batched results
   checked against v1 (ADR-0005, ADR-0007), with P21, A16, M4 and the
   other AUDIT items v2 rewrites; `config.py`'s description of the level
   tolerance (CONV-0015). That plan becomes the next *Now*, for the
   worker.

**Files.** `decisions/`, `PLAN.md`, `AUDIT.md`.

## After that

1. **`refactor/api-v2`**, planned in step 3.
2. **The g-tensor (C7):** a draft CONV on the CONV-0015 grouping and
   CONV-0011's basis, returning G or the principal values and axes. Then P4
   and P17.

Other fixes wait for a source: P14 (sources of the ion table).
