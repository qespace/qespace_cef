"""qespace_cft: crystal-field theory of one rare-earth ion, version 2 of qespace_cef.

Built next to the unchanged ``qespace_cef`` (ADR-0005), used as
``import qespace_cft as cft``; ``qespace_cef`` is removed at 2.0. The
package imports nothing from ``qespace_cef``.
"""

import logging as _logging
import sys as _sys
from importlib.metadata import version as _version

from . import config, constants, operators, parameters
from .ion import Ion
from .ion_data import IonData
from .parameters import CrystalFieldParameters

__all__ = [
    "config",
    "constants",
    "operators",
    "parameters",
    "IonData",
    "CrystalFieldParameters",
    "Ion",
]

# Logging (ADR-0009): one handler of the package on the qespace_cft logger,
# printing module | level | message on stderr, filtered by config.log_level
# at every message. The logger passes DEBUG and above on, to this handler
# and to the root logger, where tests and the user's own logging see them.


class _StderrHandler(_logging.StreamHandler):
    """A StreamHandler on the current sys.stderr, looked up at every message."""

    @property
    def stream(self):
        return _sys.stderr

    @stream.setter
    def stream(self, value):
        pass


class _ConfigLevel(_logging.Filter):
    """Passes a record if config.log_level is a level name at or below it."""

    def filter(self, record):
        if config.log_level is None:
            return False
        threshold = _logging.getLevelNamesMapping().get(str(config.log_level).upper())
        if threshold is None:
            raise ValueError(
                f"config.log_level must be None or a level name such as 'DEBUG', "
                f"got {config.log_level!r}."
            )
        return record.levelno >= threshold


_handler = _StderrHandler()
_handler.setFormatter(_logging.Formatter("%(name)s | %(levelname)s | %(message)s"))
_handler.addFilter(_ConfigLevel())
_logger = _logging.getLogger(__name__)
_logger.addHandler(_handler)
_logger.setLevel(_logging.DEBUG)

# The version is set in pyproject.toml only; the distribution is still qespace_cef.
__version__ = _version("qespace_cef")
del _version
