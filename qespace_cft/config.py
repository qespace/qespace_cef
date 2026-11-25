"""The one config place of qespace_cft: numerical tolerances and the log level.

The functions of the package read these values when they are called, not when
they are imported, so an assignment changes every later call, e.g.
``qespace_cft.config.rtol = 1e-8``.
"""

# log_level is public too, but not yet in __all__: tests/cft/test_config.py, outside
# the logging trial, fixes the list (reported to the advisor).
__all__ = ["rtol", "E_floor"]

rtol = 1e-10
"""Relative tolerance of CONV-0015, dimensionless: two energies are one level
when they differ by at most ``rtol * max(max E - min E, E_floor)``. The J_z
degeneracy of CONV-0011 inside a level uses ``rtol * J``."""

E_floor = 1.0
"""Energy scale of CONV-0015 in meV: the tolerance never falls below
``rtol * E_floor``, e.g. for a Hamiltonian H = 0."""

log_level = None
"""What the package prints itself (ADR-0009): ``None`` prints nothing; a level
name, ``'DEBUG'``, ``'INFO'``, ``'WARNING'``, ``'ERROR'`` or ``'CRITICAL'``,
prints the messages of that level and above, as
``module | level | message`` on stderr. Read at every message, so a change
acts at once. The messages also pass on to the root logger, so a user who
configures logging themselves sees them there and sets ``None`` here to
avoid every line twice. Warnings (``warnings.warn``) are not affected."""
