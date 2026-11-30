# Architecture of qespace_cef

How the package is built today (version 1.3.0). Known problems are in
[`AUDIT.md`](AUDIT.md), the next step in [`PLAN.md`](PLAN.md); this file
describes the code as it is and is updated with every change that moves a
module, a name or a convention (CLAUDE.md, section 7).

One distribution, `qespace_cef`, holds two packages (ADR-0010): v1,
`qespace_cef/`, described in the sections below, and v2, `qespace_cft/`,
built next to it and described in the last section. `qespace_cft` imports
nothing from `qespace_cef`, which is removed at 2.0.

## Data flow

```
Ion('Ce')                 J, gJ, Stevens factors, form-factor coefficients
   |
CEFpars({'B20': ...})     CEF parameters B_lm, converted to meV
   |
CEFion(ion, cfp, Hfield)  H = sum B_lm O_lm  - muB gJ J.H     (2J+1 x 2J+1)
   |  diagonalize()       energies (meV, eigenvalues of H, zero at the centre
   |                      of gravity), excitation energies, eigenvectors,
   |                      J operators rotated into the eigenbasis
   v
observables               populations, S(w) and cross sections as excitations,
                          M(H, T), chi(T), g-tensor,
                          Z, U, F, S, Cv
```

Every observable takes a diagonalised `CEFion`. Observables in a field
(`magnetization`, `susceptibility(method='magnetization')`) build a new
`CEFion` with that field from the same `Ion` and `CEFpars`;
`susceptibility(method='magnetization')` builds three per temperature, one
per field axis.

## Module map

| Module | Contents | Depends on |
|---|---|---|
| `__init__.py` | Public API: `Ion`, `CEFpars`, `CEFion`, the module `config` and `from .observables import *`; `__version__` read from the package metadata | all below |
| `config.py` | The one config place for tolerances (A11), read at call time: `rtol = 1e-10` and `E_floor = 1` meV of CONV-0015 | – |
| `constants.py` | Physical constants from CODATA 2022 (e, h, c, k exact; μB), cited in the module docstring, and the unit conversions derived from them: `K2meV` and `meV2K = 1 / K2meV` (meV/K, K/meV), `uB` (meV/T), `invcm2meV` (meV per cm⁻¹); for neutron scattering `gamma_n`, `r0` (m) and `gamma_r0_sq`, (γr₀)² in barn | – |
| `cefmatrices.py` | Angular-momentum matrices `J_x`, `J_y`, `J_z`, `J_plus`, `J_minus`, the one construction of J (CONV-0005); class `StevensBase(J)`, which takes its `Jx`, `Jy`, `Jz`, `Jp`, `Jm` from these functions and gives the Stevens operators `O_lm` for l = 0 to 6, every m, as methods `O20()`, `O4m3()` and as `StevensBase(J)['20']` | numpy |
| `ion.py` | `Ion(name)`: rare-earth ions Ce, Pr, Nd, Sm, Tb, Dy, Ho, Er, Tm, Yb (3+). J, `gJ`, Stevens factors α, β, γ, `<j0>` and `<j2>` coefficients, and `mff(Q)`, the dipole magnetic form factor | numpy |
| `cefpars.py` | `CEFpars(Bdict, units, pointGroup)`: dictionary of `B_lm` in meV, checked against the operators `StevensBase` implements; `allowed_Bpars(pointGroup)`, a table of the non-zero parameters for each point group | `cefmatrices`, `constants`, `data_containers` |
| `data_containers.py` | `point_group_synonyms` (Hermann–Mauguin, Schoenflies, lattice) | numpy |
| `cefion.py` | `_degenerate_levels(energies)`: the levels of CONV-0015 as slices of the ascending energies. `CEFion`: builds the Hamiltonian, checks that it is Hermitian, diagonalises it with `numpy.linalg.eigh` (levels ascending), rotates `Jx`, `Jy`, `Jz` into the eigenbasis; `energies`, `excitation_energies`, `magnetic_moment`, `get_degeneracies` (levels by CONV-0015, mean energies), `summary` (the level scheme as text, levels by CONV-0015, states in the canonical basis of CONV-0011, Kramers pairs only for a time-even Hamiltonian) | `ion`, `cefpars`, `cefmatrices`, `config`, `constants`, numpy |
| `observables.py` | `boltzman_population`, `scattering_function`, `cross_section_crystal`, `cross_section_powder` (one kernel, `_cross_section_unprojected`), `magnetization`, `magnetization_exchange`, `susceptibility`, `gtensor`, `thermodynamics` | `cefion`, `constants` |
| `symbolic/` | Experimental `sympy` scripts and their own `cefmatrices.py`. Not imported, not tested, not API | sympy (dependency group `symbolic`) |
| `atoms-form-factors.txt` | J. Brown's form-factor table (ILL), from which the ion table in `ion.py` was generated (the generator, `composeTables`, is in the history at 747c871) | – |
| `thermodynamics-magnetism.png`, `README.md` (in the package) | A figure and the book reference. Neither is used by the code | – |

Layering inside the package, from the bottom up: `config`, `constants` and
`data_containers` → `cefmatrices` and `ion` → `cefpars` → `cefion` →
`observables`. Nothing imports upward.

## Conventions as implemented

These are what the code does today. The conventions themselves are the CONVs
in `decisions/conventions/`; no row here sets one.

| Topic | Implemented as | Where |
|---|---|---|
| Energy | meV internally; `CEFpars` accepts `meV`, `K`, `invcm`. `energies` are the eigenvalues of H, not shifted: with `B00 = 0` they average to zero, the centre of gravity of the J multiplet. `excitation_energies` are measured from the ground state (CONV-0010, tested) | `cefpars`, `cefion.diagonalize` |
| Temperature, field | K; T (a 3-vector in the frame of the J operators) | `observables`, `CEFion` |
| Momentum transfer | \|Q\| in Å⁻¹ (assumed: the code computes s = Q/4π, as in the ILL tables) | `Ion.mff` |
| Basis | Ground J multiplet, `\|J>, \|J-1>, ..., \|-J>` (the first vector component is m = +J), Condon–Shortley phases; the J matrices are built once, by the module functions, and every other matrix from them (CONV-0005, tested) | `cefmatrices` |
| Operators | Stevens `O_lm`; m < 0 written `m`, e.g. `O4m3`, the sine-type operators. As in McPhase (CONV-0001), tested against its table; PyCrystalField has the opposite sign for l + m odd | `cefmatrices`, `tests/test_cefmatrices.py` |
| Parameters | `B_lm` in the Stevens convention, `H = Σ B_lm O_lm`; named `B20`, `B4m3`, ... | `cefpars`, `cefion` |
| Zeeman term | `H_Z = -μB gJ J·H`; the moment is `+gJ <J>` | `cefion` |
| Neutron spectra | Excitations, not functions of energy (CONV-0012): n² entries (i, f), energies `E_f − E_i` > 0 for neutron energy loss. `scattering_function`: weights `p_i <i\|J_α\|f><f\|J_β\|i>`, no neutron factor. Cross sections: `(γr₀)² (k_f/k_i) [½ g_J F(Q)]² e^{−Q²u2/3} Σ P_αβ W^{αβ}` in barn sr⁻¹ per ion, `P = δ − Q̂Q̂` (crystal) or `(2/3) δ` (powder), `k_f/k_i` at fixed `Ei`, NaN above `Ei` (CONV-0007, tested) | `observables` |
| Thermodynamics | U and F in meV per ion from the zero of CONV-0014, S and the heat capacity in k_B per ion (CONV-0003); Boltzmann factors of `E_n − E_min`, so nothing overflows at low T; Z may leave the float range (tested) | `observables.thermodynamics` |
| Susceptibility | The tensor `χ_αβ` in μB/T per ion, shape `S + (3, 3)` for temperatures of shape `S`, from Van Vleck's formula or a finite difference, at zero field whatever field the ion was solved in (CONV-0013, tested) | `observables.susceptibility` |
| Degenerate levels | Grouped by CONV-0015, `\|E_m − E_n\| ≤ rtol · max(max E − min E, E_floor)` between consecutive energies, in `susceptibility`, `gtensor`, `get_degeneracies` and `summary` (tested). `eigenvectors` inside a level are whatever `eigh` returns; `summary` prints the canonical basis of CONV-0011 (tested), except where no J component splits the level (the cubic Γ3 doublet, strict xfail) | `cefion.degenerate_levels`, `CEFion.summary` |
| Tolerance | Relative, from `config` at call time: `rtol` and `E_floor` for levels (CONV-0015), `rtol · J` for the J_z degeneracy inside a level (CONV-0011). Not yet in `config`: `Eimag_precision` (decimals) in `diagonalize`, the coefficient threshold of `summary`, the field step and tolerance of the observables (A11) | `config`, `cefion`, `observables` |

## Dependencies

Runtime: `numpy>=1.26` only, tested with numpy 1.26.0, 2.0.2 and the newest
on Python 3.12–3.14 (`noxfile.py`, see `DEV.md`). Dependency groups (not
published): `dev` with `pytest`, `ruff`, `nox`, `sphinx`, `furo`; `symbolic`
with `sympy`, for the scripts in `symbolic/`. Build: `uv_build`.

## Tests

```
tests/
  reference/
    mcphase.py          Stevens operators from the formulas and table in
                        CONV-0001 (even l), with its own J matrices
    old_stevens.py      first implementation of the Stevens operators
    pycrystalfield.py   PyCrystalField's StevensOp, with attribution
  test_cefmatrices.py   the J matrices (CONV-0005: J_z, the Condon–Shortley
                        J+, the commutator, J², the matrices StevensBase
                        uses); Stevens matrices vs the three references
                        (CONV-0001 for even l, signs included), Hermiticity,
                        the StevensBase observations; J = 1/2 ... 8; strict
                        xfail where PyCrystalField's sign differs
  test_cefion.py        analytic limits: free ion, B20 alone, cubic, Kramers,
                        Zeeman, ascending energies, orthonormality, H = U E
                        U^dagger, eigenvectors paired with energies, the
                        zero of energy (CONV-0014), the summary print,
                        repeated diagonalisation; the levels (CONV-0015:
                        Kramers doublets, free ion, perturbation, config
                        at call time), get_degeneracies; the printed basis
                        (CONV-0011: rotation inside a level, <J_z>, phases,
                        time reversal), strict xfail for the cubic Γ3
                        doublet
  test_cefpars.py       unit conversion, point-group tables, the parameter
                        labels of CONV-0001
  test_constants.py     the conversions against CODATA 2022 (values written
                        in the test), K2meV and meV2K reciprocal, uB
                        against NIST's value in eV/T; gamma_n, r0 and
                        (gamma r0)^2
  test_ion.py           J and gJ from Hund's rules, form factor, str()
  test_observables.py   susceptibility tensor against the exact formula and
                        CONV-0013, continuity through the CONV-0015
                        tolerance, the levels of χ and the ground doublet
                        of the g-tensor by CONV-0015, thermodynamic
                        identities, the scattering function (CONV-0012:
                        sum rule, detailed balance, rotation inside levels,
                        Hermitian weights), the cross sections (CONV-0007:
                        absolute sum rule, NaN above Ei, powder as the
                        average of the crystal, projector, Debye-Waller,
                        loop shape), g values, the mean-field iteration;
                        input validation; strict xfail for P17
  test_performance.py   timing stubs, marker `perf`, deselected by default
  cft/                  the tests of qespace_cft, see below
  crosscheck/           qespace_cft against PyCrystalField, opt-in, see below
  data/                 frozen references, see below
```

`pyproject.toml` puts `tests/` on the path, so the tests import the
references as `reference.*`, and runs pytest with `--import-mode=importlib`,
so test files of the same name in `tests/` and `tests/cft/` don't collide. A known problem from AUDIT.md is a strict `xfail`
that names its ID; it fails (XPASS) once the problem is fixed, and the fix
removes the marker. A test of a CONV names its ID (`test_conv_0001_*`); a
reference code that disagrees with an accepted CONV is a strict `xfail`
naming the CONV. The expected values come from formulas in the tests, not
from the code under test.

## Documentation

`docs/` is a Sphinx project: `index.rst` and one page per public object
(`source/*.rst`, autodoc), built with `uv run python docs/build.py` into
`docs/_build/html`. The docstrings are in NumPy style (napoleon), with units
and array shapes. Their examples are doctests, run for both packages with
`uv run pytest --doctest-modules qespace_cef qespace_cft --ignore=qespace_cef/symbolic`
(not part of the default `pytest` run). Known problems are marked in the
code as `# AUDIT Pn:` and in Warnings sections of the docstrings; the
findings themselves are in [`AUDIT.md`](AUDIT.md).

`docs/` documents the implementation; the decisions are kept apart in
`decisions/` (ADR-0004): design choices in `decisions/adr/` (`ADR-xxxx`),
physics conventions in `decisions/conventions/` (`CONV-xxxx`), one file per
decision, each from the `_template.md` in its folder. They are not part of
the Sphinx build. `AUDIT.md`, `PLAN.md` and `ROADMAP.md` track the work.

## qespace_cft (v2, in progress)

The v2 package (ADR-0010), used as `import qespace_cft as cft`, with the
names of ADR-0013 and the layout of ADR-0007 and ADR-0011
(ADR-0010 and ADR-0013 accepted; the drafts ADR-0011 and ADR-0012 tried
by the observables).
Built branch by branch (`PLAN.md`); so far the operators, the inputs, the
`Ion` in its crystal field and a field, and the thermal observables,
`boltzmann_population`, `thermodynamics`, `magnetization` and
`susceptibility`, and the neutron observables, `scattering_weights`,
`cross_section_crystal` and `cross_section_powder`, each at the `Ion`'s
field (ADR-0012). The parameter values or the field may have rows
(ADR-0010), one of the two, which give the `Ion` an axis N: every array of
an `Ion` is `[N] + core`, every observable's result `[N] + [M] + core`, M
the rows of its conditions (ADR-0011). Every value equals v1's, checked by its tests,
except the Zeeman sign, which v2 takes from CONV-0006 and v1 doesn't
(AUDIT P21): v2 at B equals v1 at −B.

| Module | Contents | Depends on |
|---|---|---|
| `__init__.py` | Imports `config`, `constants`, `operators`, `parameters`, the classes `IonData`, `CrystalFieldParameters`, `Ion`, `StevensOperators` and the functions `boltzmann_population`, `thermodynamics`, `magnetization`, `susceptibility`, `scattering_weights`, `cross_section_crystal` and `cross_section_powder` explicitly and lists them in `__all__`; `__version__` read from the distribution, still `qespace_cef` | all below |
| `constants.py` | CODATA 2022, cited: `mu_B` (meV/T), `k_B` (meV/K), `invcm2meV`, `gamma_n`, `r0` (m), `gamma_r0_sq` ((γr₀)² in barn); the SI values private (ADR-0013, rule 9) | – |
| `config.py` | `rtol = 1e-10` and `E_floor = 1` meV of CONV-0015, and `log_level = None` (which messages leave the package: `None` none, a level name or number that level and above), read at call time | – |
| `_logging.py` | Private (draft ADR-0009, on trial): `get_logger(name)` gives each module its logger with the gate, a filter reading `config.log_level` at every message (`ValueError` for an invalid value); the package's handler on the `qespace_cft` logger (at `DEBUG`), printing `module \| level \| message` on the current stderr only while the root logger has no handler, so it steps back once the user or pytest has configured logging | `config` |
| `operators.py` | `J_x`, `J_y`, `J_z`, `J_p`, `J_m` (CONV-0005), and `StevensOperators(J)`, one instance per J (ADR-0010): `J`; `ops[l, m]`, O_lm for l = 0 ... 6, m = −l ... l, m < 0 the sine type (CONV-0001), from a private table of one function per (l, m), built once, read-only; `stack(indices)`, (K, 2J+1, 2J+1) complex, built once per tuple of indices, read-only; `ValueError` for any other index (a list, a number, (7, 0)) or a J that is not a non-negative multiple of ½ | numpy |
| `tables.py` | Private (ADR-0013): `_IONS` (J, gJ, Stevens factors, form-factor coefficients of the ten ions; P13, P14), `_POINT_GROUPS` (v1's 31 rows), `_ALLOWED` (allowed (l, m) per Schoenflies symbol, McPhase's table as v1's; H6), `_ion(name)`, `_point_group(name)` | – |
| `ion_data.py` | `IonData(name)` (v1 `Ion`): `name`, `J`, `gJ`, `alpha`, `beta`, `gamma`, `form_factor_coefficients` (read-only), `form_factor(Qnorm)` (dipole, v1's formula); immutable; `ValueError` for an unknown ion | `tables`, numpy |
| `parameters.py` | `CrystalFieldParameters(indices, values, notation='stevens', units='meV', point_group='C1')` (v1 `CEFpars`), `units` the unit of the given values, stored in meV (no `units` attribute, ADR-0013), a table of sets (ADR-0010): `indices`, K distinct `(l, m)` checked once (an odd rank warns); `values`, one set `(K,)` or N sets `(N, K)`, read-only, in meV; `notation`; `point_group` (Schoenflies); `with_values(values)`, the same indices with new values in meV; immutable. `allowed(point_group)`, the allowed (l, m). Logs once per table (`DEBUG`) | `_logging`, `constants`, `operators`, `tables`, numpy |
| `ion.py` | `Ion(ion_data, parameters, Bxyz=(0, 0, 0))` (v1 `CEFion`), the field in T `(3,)` or `(N, 3)`, immutable (ADR-0010); at most one of values and field has rows, which give the axis N, both → `ValueError`, as are rows of length 0; `values` (K,) or (N, K) and `Bxyz` (3,) or (N, 3), the input given once a read-only view repeated along N; `repr` names the input with the rows and their count; `with_field(Bxyz)`, a new `Ion` of the same inputs in another field, through the constructor's check (`_checked_field`); each array `[N] + core`, computed on first access, cached, read-only: `hamiltonian` [N] + (2J+1, 2J+1), Σ B_lm O_lm, one BLAS product of the values with `StevensOperators(J).stack`, plus the Zeeman term gJ μB J·B for each field (CONV-0006); `energies`, `eigenvectors` (kets as columns, CONV-0002), from one batched `eigh` of H minus its mean; `excitation_energies` [..., i, f] = E_f − E_i (CONV-0014); `Jxyz` = U† J U, built only when read; `magnetic_moment` −gJ⟨n\|J\|n⟩; `basis_labels`; `get_degeneracies(index)` and `summary(index, ...)` for one Hamiltonian, grouped by the private `_level_index` (the level of each state, [N] + (2J+1,), CONV-0015), which `susceptibility` uses too; `summary` led by the row's values and field, `index` required whenever the axis N is there (CONV-0015, CONV-0011, ADR-0011, ADR-0013). `DEBUG` once per first computation, counting the axis N; the first solve timed | `_logging`, `config`, `constants`, `ion_data`, `operators`, `parameters`, numpy |
| `observables.py` | The observables, functions of an `Ion` and conditions (ADR-0012). `_read_conditions`, the rule of ADR-0011: each condition one value or rows, all rows of one length, else `ValueError`. `boltzmann_population(ion, temperature)`: temperature in K, one value or `(M,)`, finite and positive; the population of each state, [N] + [M] + (2J+1,), memory N × M × (2J+1). `thermodynamics(ion, temperature)`: a named tuple `Thermodynamics` of `partition_function`, `internal_energy` (meV), `free_energy` (meV), `entropy` (k_B), `heat_capacity` (k_B), each [N] + [M], from the energies above the ground state, so all but Z stay finite (Z may be `inf`). `magnetization(ion, temperature)`: Σ p_n μ_n in μB, [N] + [M] + (3,) (CONV-0006). `susceptibility(ion, temperature)`: dM/dB in μB/T, [N] + [M] + (3, 3), the formula of the draft CONV-0016 from three private helpers: `_pair_weights` (W_nm: Curie for n ≠ m of one level, van Vleck with `expm1`), `_pair_products` (Re⟨n\|J_α\|m⟩⟨m\|J_β\|n⟩, [N] + (2J+1, 2J+1, 3, 3)), contracted by one `einsum`, and `_fluctuation` (the Curie terms n = m and the term in ⟨J⟩ as one covariance). The thermal functions share `_thermal` (checks, populations, the log line), and its `rows(x, core)` adds the axis M to an Ion array; `_thermal` reads the other conditions of a call with the temperature, a single temperature repeated over the rows. `scattering_weights(ion, temperature)`: p_i⟨i\|J_α\|f⟩⟨f\|J_β\|i⟩, complex, [N] + [M] + (2J+1, 2J+1, 3, 3), `[..., i, f, α, β]` the excitation i → f, its energies `ion.excitation_energies` (CONV-0007, CONV-0014); the products of matrix elements come from one private function, `_matrix_element_products`, whose real part is `_pair_products`. `cross_section_crystal(ion, temperature, Qxyz, E_incident, u2=0)` and `cross_section_powder(ion, temperature, Qnorm, E_incident, u2=0)`: barn sr⁻¹ per ion, [N] + [M] + (2J+1, 2J+1); conditions temperature and `Qxyz` (Å⁻¹, local frame) or `Qnorm`, paired by rows; settings `E_incident` (meV) and `u2` (Å²), one value each (`_setting`); NaN without a warning where E_f − E_i > `E_incident`, as v1; one kernel, `_cross_section`, for a projector (δ − Q̂Q̂, or ⅔δ for the powder). `DEBUG` once per call: the axis N, rows, how each condition was read; not timed | `_logging`, `constants`, `ion`, numpy |

Each module lists its public names in `__all__` (ADR-0013, rule 10).

```
tests/cft/
  test_init.py          the version equals qespace_cef's; __all__; no import
                        of qespace_cef and no import * in qespace_cft
  test_constants.py     each constant against CODATA 2022 written in the
                        test, and equal to v1's; only public names public
  test_config.py        the defaults of CONV-0015, equal to v1's
  test_operators.py     the J matrices (CONV-0005, ported from v1), the
                        Stevens operators against McPhase (CONV-0001,
                        ported), Hermiticity; J and every operator equal to
                        v1's bit for bit for J = 1/2 ... 8; ValueError for
                        a bad J or (l, m); StevensOperators one per J,
                        read-only, each stack built once, shared by Ions
  test_tables.py        every ion entry, point-group row and allowed list
                        equal to v1's; the lookups by any name as v1's
  test_ion_data.py      every ion and its form factor (|Q| = 0 ... 12 1/A)
                        equal to v1's bit for bit; immutability; errors
  test_parameters.py    one set and N sets in meV equal to v1's CEFpars from
                        meV, K and cm^-1; (K,) and (1, K); with_values;
                        immutability; each error and the odd-rank warning;
                        allowed() equal to v1's for every point-group name;
                        strict xfail for H6
  test_ion.py           H, energies, level projectors, level moments and
                        degeneracies equal to v1's, one set, N sets and N
                        fields (v1 at −B, P21), each row equal to the
                        single Ion; H the sum over the operators to rtol;
                        the axis N by form, rows of both an error; index;
                        CONV-0006 and CONV-0014 in a field (E_0, ⟨J_z⟩ =
                        −J, Hellmann–Feynman, the moment in a large field);
                        with_field bit for bit equal to a new Ion, checked
                        as the constructor, the stack shared;
                        CONV-0002, CONV-0014, CONV-0015, CONV-0011 (printed
                        basis equal to v1's, states in their level);
                        immutability, read-only, cached, Jxyz built only
                        when read (by memory)
  test_observables.py   boltzmann_population equal to v1's at −B (P21), N
                        fields and M temperatures; sums to 1; limits in T;
                        the shapes [N] + [M] + core, N and M not paired;
                        the errors of rule 5; rows of different lengths
                        (ADR-0011); thermodynamics: two-level and free-ion
                        limits, S from ln g to ln(2J+1), F = U − TS, B00,
                        equal to v1's at −B, finite for a large spread;
                        magnetization: Brillouin, a large field, −(v1's at
                        −B), μB M = −∂F/∂B; susceptibility: the tests of
                        CONV-0016 (test_conv_0016_*), v1's at B = 0, the
                        difference of magnetization in a field; shapes;
                        scattering_weights: detailed balance, the sum rule,
                        Hermitian, v1's at −B summed over pairs of levels;
                        the cross sections: v1's at −B, the projector along
                        an axis, the powder as the crystal averaged over
                        directions, rows paired, settings one value, NaN
                        above E_incident without a warning
  test_logging.py       the trial of ADR-0009: log_level None lets no
                        message out (stderr, caplog, a user's handler); a
                        level name or number lets that level and above
                        through; a change acts at the next message; an
                        invalid value raises; our handler prints without
                        root handlers and steps back with them (a user's
                        basicConfig: one line per message; pytest); Ion's
                        three messages once each, nothing on a second
                        access; the parameters' message per table, one
                        line per call of each thermal observable; warnings still
                        shown
  test_pycrystalfield_references.py
                        qespace_cft against tests/data/, without
                        PyCrystalField: energies, level projectors, M, χ
                        along the field, the perturbative powder χ, the
                        transition intensities, mapped as in
                        tests/crosscheck/_pcf.py
```

The v2 tests import v1 only to compare with it.

`tests/crosscheck/` and `tests/data/` mirror no module. The crosscheck tests
compare `qespace_cft` with PyCrystalField, an independent code (the
dependency group `crosscheck`, pinned in `pyproject.toml`); each file starts
with `pytest.importorskip("PyCrystalField")` and carries the marker
`crosscheck`, deselected by default.

```
tests/crosscheck/
  _pcf.py               the one helper: PyCrystalField's CFLevels from our
                        ion and parameters, its basis, energies and
                        constants mapped to ours, and every convention
                        difference found, numbered, with the CONV it
                        touches and PyCrystalField's definition
  test_pcf_hamiltonian.py
                        J matrices and every O_l^m both implement (ranks
                        1-4 and 6, sine type included), the Hamiltonian;
                        B00 and rank 5 named; the constants mapped
  test_pcf_levels.py    the ten ions, random sets (seed fixed): energies
                        and level projectors at zero field and in fields;
                        Kramers doublets; PyCrystalField's banded solver
                        conjugating complex eigenvectors pinned
  test_pcf_thermal.py   partition function and heat capacity; M (its sign
                        the other); χ along the field and its powder
                        average (five-point dM/dB) against the draft
                        CONV-0016; the perturbative χ at zero field
                        (CONV-0013), its failure for Kramers ions and the
                        term in ⟨J⟩ of odd ranks
  test_pcf_neutron.py   transition intensities (real Hamiltonians), the
                        powder spectrum with k_f/k_i and 2/3, the form
                        factor; its real-part intensities, the missing
                        Ce3+ form factor, the sign of its Debye-Waller
                        factor and the lack of a single-crystal cross
                        section pinned
  write_references.py   writes tests/data/ from PyCrystalField, with the
                        group; run only when the pin changes
tests/data/
  pycrystalfield_references.json
                        PyCrystalField's results for four ions (its
                        commit, constants, parameters and units inside),
                        about 100 kB
```
