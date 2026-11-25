"""Private: the loggers of qespace_cft, their gate and the package's handler (ADR-0009).

Every module takes its logger from :func:`get_logger`, which attaches the gate:
a filter that reads ``config.log_level`` at every message. ``None`` lets no
message leave the package; a level name or number lets that level and above
through; any other value raises ValueError at the next message.

The package's handler on the ``qespace_cft`` logger prints the messages that
pass the gate as ``module | level | message`` on the current stderr, but only
while the root logger has no handler: once the user (or pytest's logging
plugin) has configured logging, it steps back, and the messages go to their
handlers alone, never twice.
"""

import logging
import sys

from . import config

__all__: list[str] = []

_PACKAGE = "qespace_cft"


def _threshold(level) -> int | None:
    """The numeric level of config.log_level; None for None; ValueError otherwise."""
    if level is None:
        return None
    if isinstance(level, int) and not isinstance(level, bool):
        return level
    if isinstance(level, str):
        number = logging.getLevelNamesMapping().get(level.upper())
        if number is not None:
            return number
    raise ValueError(
        f"config.log_level must be None, a level name such as 'DEBUG' or a level number, got {level!r}."
    )


class _Gate(logging.Filter):
    """Lets a record through if config.log_level is set at or below its level."""

    def filter(self, record: logging.LogRecord) -> bool:
        threshold = _threshold(config.log_level)
        return threshold is not None and record.levelno >= threshold


_GATE = _Gate()


def get_logger(name: str) -> logging.Logger:
    """The logger of a module of qespace_cft, with the gate of config.log_level attached."""
    logger = logging.getLogger(name)
    if _GATE not in logger.filters:
        logger.addFilter(_GATE)
    return logger


class _StderrHandler(logging.StreamHandler):
    """A StreamHandler on the current sys.stderr, looked up at every message."""

    @property
    def stream(self):
        return sys.stderr

    @stream.setter
    def stream(self, value):
        pass


class _StepBack(logging.Filter):
    """Lets a record through only while the root logger has no handler."""

    def filter(self, record: logging.LogRecord) -> bool:
        return not logging.getLogger().handlers


# The package logger passes every level on, so that the gate alone decides.
_handler = _StderrHandler()
_handler.addFilter(_StepBack())
_handler.setFormatter(logging.Formatter("%(name)s | %(levelname)s | %(message)s"))
_package_logger = logging.getLogger(_PACKAGE)
_package_logger.addHandler(_handler)
_package_logger.setLevel(logging.DEBUG)
