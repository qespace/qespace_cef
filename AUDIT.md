# Audit of qespace_cft before 2.0

The grand audit of 2026-11-30 (PLAN.md), on `main` at `6c0ebb5`. It
replaces the audit of v1; that one is in the history (`git show
b6c4996:AUDIT.md`). This file tracks; it is not a rule (ADR-0004). It cites
the rules by ID; the step being worked on is in [`PLAN.md`](PLAN.md), ideas
in [`ROADMAP.md`](ROADMAP.md). Remove an item when its change lands; IDs
are never reused, new ones continue the old series.

Severity: **bug** = wrong result, run; **rule** = breaks a rule (CLAUDE.md,
an ADR or a CONV); **docs** = the documentation is missing or wrong;
**data** = a value without its source; **open** = not explained yet;
**suggestion** = no rule broken.

## 1. What v2 holds

- **The package** `qespace_cft` (`import qespace_cft as cft`), next to v1
  until 2.0: `IonData`, `CrystalFieldParameters`, `Ion` (with
  `with_field`), `StevensOperators`; the observables
  `boltzmann_population`, `thermodynamics`, `magnetization`,
  `susceptibility`, `scattering_weights`, `cross_section_crystal`,
  `cross_section_powder`; `constants`, `config`.
- **Decided:** ADR-0004 and ADR-0009 to ADR-0013; CONV-0001 to CONV-0007,
  CONV-0011, CONV-0013 to CONV-0015 accepted; CONV-0016 a draft (section 4).
- **Checked:** pytest 1777 passed, 20 xfailed (v1's known problems);
  doctests of both packages; ruff on `qespace_cft` and `tests`. Every
  result of v2 equals v1's (in a field, v1's at −B), to `config.rtol` or
  bit for bit.
- **Against an independent code:** PyCrystalField (group `crosscheck`,
  `de5abbf`; `tests/crosscheck/`, 208 tests, merged in `22dcffa`): for the
  ten ions with random parameter sets, the energies to 2·10⁻¹⁵ of their
  spread, the level projectors, ln Z, C and M to 10⁻¹², χ to 10⁻⁹, the
  transition intensities and the powder spectrum to 10⁻¹², after the
  convention differences named in `tests/crosscheck/_pcf.py`. A frozen copy
  (`tests/data/`) is checked by the default suite without PyCrystalField.
  The examples: the levels of NdPd5Al2, NdRhIn5 and LiHoF4 to 3·10⁻¹³ K,
  the powder intensity ratio of CePdAl3 exactly (1.407).
- **Not checked:** `nox` (numpy 1 and 2) on v2; the Sphinx pages; a
  single-crystal cross section against an independent code.

## 2. Reproducibility of published results

Four examples in `examples/`, written by an agent that read only the
documentation (branch `test/published-examples`, merged in `6c0ebb5`).
Each script states its reference, status and `OPEN:` points.

| Compound | Reference | Reproduces | Doesn't |
|---|---|---|---|
| LiHoF4 | Phys. Rev. B 70, 144411 (2004) | the operators of Eq. (A1) exactly; the Zeeman diagram for B ∥ x to the accuracy of reading it (about 1 K) | – |
| NdPd5Al2 | J. Phys.: Condens. Matter 30, 255801 (2018) | levels to 0.03 K, wave functions to the table's rounding; INS transitions at the paper's energies | χ with the molecular field (D3) |
| NdRhIn5 | J. Phys. Soc. Jpn. (2007), Hieu et al. | levels to 0.05 K, wave functions to 0.0005; S → R ln 2 | λ, χ₀ and the magnetic order (not single-ion; D3) |
| CePdAl3 | Phys. Rev. Research 6, 023117 (2024) | levels to 0.009 meV, wave functions to 0.003; the anisotropy of the 2.05 meV level (Fig. 9e) | P23, P24 |

## 3. Open findings

### 3.1 Physics and data

| ID | Severity | Where | Finding | Proposal |
|---|---|---|---|---|
| P4, P17 | bug (v1) | v1 `observables.gtensor` | g depends on the basis inside the ground doublet, and the `abs()` of P17 makes even g gᵀ wrong in a general basis; v2 has no g-tensor | The g-tensor of v2 with its convention (C7), as G or principal values; v1's goes at 2.0 |
| P13 | data | `tables` (Ce form factor) | Ce's `<j0>`/`<j2>` are Ce²⁺'s, the only Ce entry of the ILL table | Record it as a known approximation with its source (CONV-0007) |
| P14 | data, rule | `tables` | J, gJ, α, β, γ and the form factors have no source next to them (CLAUDE.md 3.2.2) | Stevens (1952) / Hutchings (1964); the ILL / ITC Vol. C tables, with DOI |
| H6 | data | `tables`, `allowed` | The point-group table, copied from v1, allows m = ±3 for C2 and has no Ci (`AUDIT_GPT.md`) | Correct it with a source, or replace it by qespace's crystallography (A7) |
| P23 | open | CePdAl3, Fig. 9(f) | The 7.05 meV level: h0h/k = 10.2 against about 2.3 in the figure, in both frames left by Q140 | Test the single-crystal cross section against an independent calculation (T2); check the paper's model curve (offset, window) |
| P24 | open | CePdAl3, the S(E) panel (e) of the INS figure | The 2.05 meV peak comes out 1.4 (powder) to 1.8 (the (hkh) plane) times the one near 7 meV; the figure shows it weaker. PyCrystalField gives the same 1.407 | Check whether the panel shows S (k_f/k_i removed: powder 1.10), peak heights against areas with an energy-dependent resolution, and the Q range each energy covers |

### 3.2 Documentation (from the reproducibility examples)

| ID | Severity | Finding | Proposal |
|---|---|---|---|
| D1 | docs | `README.md` and the Sphinx pages describe v1 only; v2 has the last section of `ARCHITECTURE.md` and its docstrings | A v2 README and user guide, with 2.0 |
| D2 | docs | `cft.constants` has no N_A, μ₀, k_B in J/K, μB in J/T or emu: every example converts to emu/mol, SI molar χ or J/(K mol) with its own CODATA values | Add them with their sources, or conversion helpers; decide with D1 |
| D3 | docs | `magnetization_exchange` is in ADR-0013's register but not implemented; no mean-field χ | A CONV for the mean field, then the observable (section 4) |
| D4 | docs | Nothing says how the local frame relates to the crystal axes in the plane; `allowed()` says only "z along the main symmetry axis" (CONV-0004: the crystal frame later) | Say it in the docstrings now; the crystal frame with qespace's crystallography |
| D5 | rule | References to superseded ADRs: `ion.py` (`eigenvectors`, ADR-0007), `ion_data.py` (ADR-0008), `tests/cft/test_ion_data.py` (ADR-0008, twice) | Point to ADR-0011 and ADR-0012 |
| D6 | suggestion | No unit mK for parameters; no line shape for excitations (CONV-0014 leaves it to the user) | Leave, or add with D2 |
| D7 | docs (v1) | v1's `ARCHITECTURE.md` (Operators) and the strict `xfail` in `tests/test_cefmatrices.py` say PyCrystalField's O_l^m have the opposite sign for l + m odd. That holds for the copy in `tests/reference/pycrystalfield.py` (run: exactly opposite for 16 operators), not for PyCrystalField at `de5abbf`, which equals CONV-0001 for every (l, m) with its basis reversed (`tests/crosscheck/`) | Say it of the copy, or drop the copy; with the removal of v1 at 2.0 |

### 3.3 Code, dependencies and tests

| ID | Severity | Finding | Proposal |
|---|---|---|---|
| A6 | suggestion | `StevensOperators` builds its 49 operators from hand-written formulas | Generate them from one closed formula later; keep the table as a test fixture |
| A7 | suggestion | `point_group` is stored, not used; `allowed` has no relations between parameters | Decide what point-group support is (ROADMAP.md) |
| A17 | rule | `ruff check .` fails: 21 errors, all in the maintainer's older scripts `examples/fit_cef_mock.py` and `examples/CePdAl3/CePdAl3-analysis*.py` (they use `mikibox`) | Exclude them from ruff, move them out of `examples/`, or update them to v2 |
| T1 | rule | `nox` (numpy 1 and 2, CLAUDE.md 5.7) has not run on v2 | Run before 2.0 |
| T2 | open | No independent single-crystal cross section: PyCrystalField sums over the three components of J without the projector of a Q direction, so `cross_section_crystal` is tested against v1 and its own formula only (P23) | Another code or an analytic case with a Q direction; the CePdAl3 maps |
| T3 | suggestion | `tests/cft/test_pycrystalfield_references.py` imports the private `_levels` (CLAUDE.md 6.2 prefers the public entry point, `get_degeneracies`); the crosscheck run prints 1142 of our own odd-rank warnings, from the parameter sets that include odd ranks on purpose | Use the public name; mark the warnings as expected in those tests |

## 4. Open decisions

| ID | Question | Waits for |
|---|---|---|
| CONV-0016 | Its `OPEN:`: the term −⟨J_α⟩⟨J_β⟩/k_BT against Jensen and Mackintosh, Eq. (2.1.18). PyCrystalField's numerical dM/dB agrees with it to 10⁻⁹; with odd-rank parameters the term stays at B = 0 (now in the draft) | the maintainer's check; then acceptance |
| C7 | The g-tensor: its definition from the ground doublet, what is returned, non-Kramers doublets | a draft CONV (P4, P17) |
| Mean field | `magnetization_exchange` and a mean-field χ (D3) | a draft CONV |
| Q140 | CePdAl3: is the parameters' z along a or c? The data fix y along b only | the maintainer |
| Q141 | CePdAl3, the S(E) panel (e): E_i and the range of Q in the in-plane average | the maintainer |
| Q32 | IDs: our ADR/CONV numbers and copies of suite ADRs can collide; prefix ours, or keep copies apart? | the maintainer |
| Q33 | Sine-type labels: CONV-0001 writes `B4m3`, McPhase `B43S`; v2 indexes by `(l, m)`; matters only when McPhase files are read | the maintainer |
| Q34 | CONV-0001 has no `enforced_by` line; leave it (tests name the CONV) or supersede with one? | the maintainer |

## 5. What 2.0 needs

1. Remove `qespace_cef/` and the findings that go with it (section 6).
   Decide where `qespace_cef/symbolic/` (the maintainer's experiments, A5)
   and v1's files without a use (A9) go.
2. Replace the comparisons with v1 in `tests/cft/` by stored references or
   PyCrystalField, before v1 is removed. Started: the frozen references of
   PyCrystalField in `tests/data/` (`22dcffa`) cover levels, eigenstates,
   M, χ and powder intensities for four ions; the comparisons with v1 are
   still there.
3. The repository renamed `qespace_cft` (the maintainer); the distribution
   name and `__version__` follow.
4. A migration guide from `NAMING.md`; D1.
5. `examples/` against the real API: `obs-signatures.py` is still a
   mock-up of the observables; A17.
6. T1, then a pinned release (review L4).

## 6. The audit of v1, item by item

Every item of the previous audit and of the independent review
(`AUDIT_GPT.md`), with where it stands in v2. **Open** items are in
sections 3 and 4; **settled** ones are done in v2 by the decision named;
**v1** ones end when `qespace_cef` is removed at 2.0 (section 5). The code
still cites P13, P14, P21 and H6.

| ID | Finding of the v1 audit | In v2 |
|---|---|---|
| P4 | g depends on the basis inside the ground doublet | open: C7, section 4 |
| P13 | Ce form factor is Ce²⁺'s | open: section 3.1 |
| P14 | the ion table has no sources | open: section 3.1 |
| P17 | `abs()` in the g-tensor | open: C7, section 4 |
| P21 | v1's moment-parallel Zeeman sign | settled: `Ion` follows CONV-0006; v2 at B equals v1 at −B; v1 |
| P22 | v1's χ at zero field in any field | settled: CONV-0016 (draft); v1 |
| A2 | `CEFion` is stateful | settled: `Ion` immutable, computed on first access (ADR-0010) |
| A3 | the field in two places | settled: the field is the `Ion`'s only (ADR-0010, ADR-0012) |
| A4 | no `__all__` | settled: every module, tested (ADR-0013, rule 10) |
| A5 | a second, sympy construction of the J matrices in `symbolic/` | v2 builds everything from `operators.J_*` (CONV-0005); `symbolic/` is v1's, section 5 |
| A6 | 49 hand-written operators | open: section 3.3 |
| A7 | point group stored, not used | open: section 3.3 |
| A8 | ion data rebuilt in `Ion.__init__` | settled: one private module `tables` |
| A9 | files shipped without a use | v1: section 5 |
| A10 | bare `Exception`, `NameError`, `KeyError`; absolute Hermiticity check | settled: `TypeError`, `ValueError`, `NotImplementedError` at the boundary (run: unknown ion, point group, notation); no Hamiltonian taken as input |
| A11 | tolerances outside `config` | settled: `config.rtol`, `config.E_floor` only; no other tolerance in `qespace_cft` (grep) |
| A14 | two access paths to the operators | settled: `StevensOperators(J)[l, m]` (ADR-0010) |
| A15 | one point per call | settled: rows of sets or fields, one batched solve (ADR-0010, ADR-0011) |
| A16 | excitations as flat entries | settled: pairs `[..., i, f]` (ADR-0011, CONV-0014) |
| Q2 | no naming rule | settled: ADR-0013; v1 names mapped in `NAMING.md` |
| Q11 | which draft next | replaced by section 4 (CONV-0016, C7, mean field) |
| Q32, Q33, Q34 | IDs; sine-type labels; `enforced_by` | open: section 4 |
| H6 | point-group table (C2, Ci) | open: section 3.1 |
| H7, H8 | v2 names and meanings | settled: ADR-0010 to ADR-0013, CONV-0014 |
| M1 | v1 stores eigenvectors as rows | settled: columns (CONV-0002); v1 |
| M2 | what `notation` covers | settled: Stevens only (ADR-0012) |
| M3 | temperature arrays | settled: temperature as rows (ADR-0011) |
| M4 | inputs mutable after solving | settled: immutable inputs (ADR-0012) |
| M7 | the fitting sketch doesn't run | open: A17, section 5 |
| M9 | Ce²⁺ form factor, Stevens-factor sources | open: P13, P14 |
| M10 | exports, return structures | settled: `__all__`, the named tuple of `thermodynamics` (ADR-0012) |
| L3 | references to superseded decisions | open again: D5 |
| L4 | results need the commit | open: section 5 |
