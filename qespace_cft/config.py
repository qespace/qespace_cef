"""The one config place of qespace_cft: numerical tolerances and the log level.

The functions of the package read these values when they are called, not when
they are imported, so an assignment changes every later call, e.g.
``qespace_cft.config.rtol = 1e-8``.
"""

__all__ = ["rtol", "E_floor", "log_level"]

rtol = 1e-10
"""Relative tolerance of CONV-0015, dimensionless: two energies are one level
when they differ by at most ``rtol * max(max E - min E, E_floor)``. The J_z
degeneracy of CONV-0011 inside a level uses ``rtol * J``."""

E_floor = 1.0
"""Energy scale of CONV-0015 in meV: the tolerance never falls below
``rtol * E_floor``, e.g. for a Hamiltonian H = 0."""

log_level = None
"""Which log messages leave the package (ADR-0009), read at every message, so a
change acts at once: ``None`` lets none out, to no handler at all; a level
name (``'DEBUG'``, ``'INFO'``, ``'WARNING'``, ``'ERROR'``, ``'CRITICAL'``) or
number lets that level and above through; any other value raises ValueError
at the next message. While logging is not configured (the root logger has no
handler) the package prints them as ``module | level | message`` on stderr;
once the user has configured logging, they go to the user's handlers alone.
Warnings (``warnings.warn``) are not affected."""
