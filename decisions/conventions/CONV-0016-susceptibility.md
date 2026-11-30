---
id: CONV-0016
title: Single-ion magnetic susceptibility in a field
status: draft
owner: qespace_cef
supersedes: CONV-0013
superseded_by:
---

## Statement

The single-ion susceptibility at a field B is the isothermal, differential
linear response of the moment to the field, `χ_αβ(B) = ∂<m_α>/∂B_β`,
with the moment operator `m = −gJ μB J` and the Zeeman term `−m·B` of
CONV-0006. Equivalently, `χ_αβ(B) = −∂²F/∂B_α∂B_β`, with
`F = −k_B T ln Z`. For the eigenstates |n> of `H = H_CEF + H_Z(B)`, with
energies `E_n` and populations `p_n = exp(−E_n/k_B T)/Z`:

    χ_αβ = gJ² μB² [ Σ_n Σ_m  W_nm  <n|J_α|m><m|J_β|n>  −  <J_α><J_β> / (k_B T) ]

    W_nm = p_n / (k_B T)               if E_m = E_n   (Curie)
    W_nm = (p_n − p_m) / (E_m − E_n)   if E_m ≠ E_n   (van Vleck)

    <J_α> = Σ_n p_n <n|J_α|n>

Both sums run over all 2J + 1 states, so each pair (n, m) appears in both
orders. At B = 0 with a crystal field even under time reversal (no
parameters of odd rank), `<J> = 0` and this is the susceptibility of
CONV-0013; with parameters of odd rank `<J> ≠ 0` at B = 0 and the term in
`<J>` stays.
The susceptibility along a unit vector n̂ is `χ_n̂ = n̂·χ·n̂`, and the powder
average is `Tr χ / 3`.

Two levels count as degenerate according to the rules of CONV-0015.

χ is in μB/T per ion (CONV-0003): α is the component of the moment, β that
of the field. `χ_αβ` is real and symmetric. It is dM/dB, not M/B.

## Rationale

This supersedes CONV-0013, which defined χ at B = 0 only. Nothing in the
physics needs that limit: CONV-0013 dropped the term `−<J_α><J_β>/(k_B T)`
because `<J> = 0` at zero field, `H_CEF` being invariant under time
reversal. In a field `<J> ≠ 0` and the term is needed; with it the formula
holds at any field, and at B = 0 every value of CONV-0013 stays. Parameters
of odd rank break that invariance (they are odd under time reversal) and
give `<J> ≠ 0` without a field; CONV-0013's formula misses the term there,
by `gJ² μB² |<J>|² / (3 k_B T)` in the powder average. PyCrystalField's
numerical dM/dB in a field (commit `de5abbf`) agrees with the
formula, the term in `<J>` included, to 1e-9 of χ. CONV-0013
also cited CONV-0008 for degenerate levels, which CONV-0015 has
superseded.

This is the isothermal susceptibility: the second derivative of the free
energy at fixed T, which a static measurement gives. The differential
susceptibility dM/dB and the ratio M/B agree only in the linear regime;
M/B follows from the magnetisation and is not defined here.

The formula is the derivative of `<J_α> = Tr(J_α e^{−H/k_B T})/Z` with
respect to the field. Jensen and Mackintosh give it for the susceptibility
of ⟨J⟩ to an effective field in energy units, `χ°_αβ = ∂<J_α>/∂h_β` with
the Zeeman term `−J·h`, including the term `−β <J_α><J_β>` for a state
with `<J> ≠ 0` (Eq. 2.1.18, below). With CONV-0006, `h = −gJ μB B` and
`m = −gJ μB J`, so `χ_αβ = gJ² μB² χ°_αβ`. Their states p, p′ are our
n, m, their weights `(n_p − n_p′)/(E_p′ − E_p)` and `β n_p` our `W_nm`.

In a field the eigenstates are complex, but the sum is still real and
symmetric in α and β: `W_nm` is symmetric in (n, m), and the term of
(m, n) is the complex conjugate of that of (n, m). χ is the covariance of
`J_α` and `J_β` in the thermal state, Kubo-weighted, so it is positive
semi-definite. `W_nm` is continuous as `E_m → E_n`, so the degeneracy
tolerance of CONV-0015 only picks between equal branches.

The literature often writes the van Vleck term over the pairs `E_m > E_n`
only, with a factor 2. That is the same sum; leaving out the factor halves
the van Vleck term.

Scope: one ion, the ground J multiplet, no exchange, no diamagnetic core
term, no demagnetisation. The van Vleck term of the excited J multiplets is
missing; it matters for Sm³⁺ and Eu³⁺.

References:
- J. H. Van Vleck, "On Dielectric Constants and Magnetic Susceptibilities in
  the New Quantum Mechanics Part I. A General Proof of the Langevin-Debye
  Formula", Phys. Rev. 29, 727 (1927), doi:10.1103/PhysRev.29.727.
- J. H. Van Vleck, "On Dielectric Constants and Magnetic Susceptibilities in
  the New Quantum Mechanics Part III—Application to Dia- and Paramagnetism",
  Phys. Rev. 31, 587 (1928), doi:10.1103/PhysRev.31.587.
- J. H. Van Vleck, *The Theory of Electric and Magnetic Susceptibilities*
  (Clarendon Press, Oxford, 1932).
- J. Jensen and A. R. Mackintosh, *Rare Earth Magnetism: Structures and
  Excitations* (Clarendon Press, Oxford, 1991), Section 2.1, Eq. (2.1.18),
  p. 76.

The maintainer checked the zero-field formula on 2026-11-20 against Van
Vleck's 1932 book and Eq. (2.1.18) of Jensen and Mackintosh (CONV-0013).
OPEN: the term `−<J_α><J_β>/(k_B T)` against Eq. (2.1.18), to be checked by
the maintainer before acceptance.

## Consequences

- Tests in μB/T per ion, each naming CONV-0016:
  - at B = 0, every test of CONV-0013 holds;
  - the free ion (`H_CEF = 0`) in a field B ẑ, B > 0: `χ_zz` is the derivative of
    the Brillouin magnetisation, and `χ_xx = χ_yy = <m_z>/B`, since the
    moment of an isotropic ion follows the direction of the field;
  - the formula and the central finite difference of the moment of
    CONV-0006 at B agree, which checks the term in `<J>`;
  - χ is symmetric and positive semi-definite at every field;
  - χ doesn't change under a unitary rotation inside a degenerate level;
  - in a tetragonal field, with B along the fourfold axis, `χ_xx = χ_yy`
    and `χ_xy = 0`.
- A susceptibility with exchange (mean field) or from more than one
  multiplet is a different quantity and needs its own CONV.
- How the code returns χ (shape, loop shape) belongs in an ADR.
