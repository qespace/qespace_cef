"""The one config place of qespace_cft: numerical tolerances.

The functions of the package read these values when they are called, not when
they are imported, so an assignment changes every later call, e.g.
``qespace_cft.config.rtol = 1e-8``.
"""

__all__ = ["rtol", "E_floor"]

rtol = 1e-10
"""Relative tolerance of CONV-0015, dimensionless: two energies are one level
when they differ by at most ``rtol * max(max E - min E, E_floor)``. The J_z
degeneracy of CONV-0011 inside a level uses ``rtol * J``."""

E_floor = 1.0
"""Energy scale of CONV-0015 in meV: the tolerance never falls below
``rtol * E_floor``, e.g. for a Hamiltonian H = 0."""
