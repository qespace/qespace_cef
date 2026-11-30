"""Physical constants and unit conversions of qespace_cft (CONV-0003).

All values are CODATA 2022: P. J. Mohr, D. B. Newell, B. N. Taylor, and
E. Tiesinga, "CODATA recommended values of the fundamental physical
constants: 2022", Rev. Mod. Phys. 97, 025002 (2025),
doi:10.1103/RevModPhys.97.025002; companion article J. Phys. Chem. Ref.
Data 54, 033105 (2025). Values at
https://physics.nist.gov/cuu/Constants/index.html, read on 2026-11-21.

A physical constant is named after itself, a unit conversion after its units
(ADR-0013, rule 9). The SI values are private; the public names are in the
units of the package: meV, K, T, barn.
"""

__all__ = ["mu_B", "k_B", "invcm2meV", "gamma_n", "r0", "gamma_r0_sq"]

# CODATA 2022, SI units.
_e = 1.602176634e-19  # C, elementary charge, exact (SI 2019)
_h = 6.62607015e-34  # J s, Planck constant, exact (SI 2019)
_c = 299792458.0  # m/s, speed of light in vacuum, exact (SI 2019)
_k = 1.380649e-23  # J/K, Boltzmann constant, exact (SI 2019)
_mu_B = 9.2740100657e-24  # J/T, Bohr magneton, standard uncertainty 0.0000000029e-24

mu_B = 1e3 * _mu_B / _e
"""Bohr magneton in meV/T."""

k_B = 1e3 * _k / _e
"""Boltzmann constant in meV/K."""

invcm2meV = 1e3 * 100 * _h * _c / _e
"""Energy of 1 cm⁻¹ in meV, h c."""

gamma_n = 1.91304276
"""|μ_n / μ_N|, the neutron's magnetic moment in nuclear magnetons, a magnitude
(CODATA 2022: −1.913 042 76(45))."""

r0 = 2.8179403205e-15
"""Classical electron radius in m (CODATA 2022: 2.817 940 3205(13) × 10⁻¹⁵)."""

gamma_r0_sq = (gamma_n * r0) ** 2 / 1e-28
"""(γ r₀)² in barn, the prefactor of the magnetic cross section (CONV-0007), 0.2906."""
