"""qespace_cft: crystal-field theory of one rare-earth ion, version 2 of qespace_cef.

Built next to the unchanged ``qespace_cef`` (ADR-0010), used as
``import qespace_cft as cft``; ``qespace_cef`` is removed at 2.0. The
package imports nothing from ``qespace_cef``.
"""

from importlib.metadata import version as _version

from . import config, constants, operators, parameters
from .ion import Ion
from .ion_data import IonData
from .observables import (
    boltzmann_population,
    cross_section_crystal,
    cross_section_powder,
    magnetization,
    scattering_weights,
    susceptibility,
    thermodynamics,
)
from .operators import StevensOperators
from .parameters import CrystalFieldParameters

__all__ = [
    "config",
    "constants",
    "operators",
    "parameters",
    "IonData",
    "CrystalFieldParameters",
    "Ion",
    "StevensOperators",
    "boltzmann_population",
    "thermodynamics",
    "magnetization",
    "susceptibility",
    "scattering_weights",
    "cross_section_crystal",
    "cross_section_powder",
]

# The version is set in pyproject.toml only; the distribution is still qespace_cef.
__version__ = _version("qespace_cef")
del _version
