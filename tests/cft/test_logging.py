"""Tests of the logging of qespace_cft (draft ADR-0009, a trial).

The package prints through one handler on the ``qespace_cft`` logger, filtered
by ``config.log_level`` at every message; the messages also reach the root
logger, where ``caplog`` and the user's own handlers see them.
"""

import io
import logging

import pytest

import qespace_cft as cft

PROBE = logging.getLogger("qespace_cft.probe")  # a child logger, as each module has


@pytest.fixture
def log_level(monkeypatch):
    """Set config.log_level for one test; restored afterwards."""

    def set_level(value):
        monkeypatch.setattr(cft.config, "log_level", value)

    return set_level


def test_default_is_none():
    """While the package is developed, it prints nothing by default (ADR-0009)."""
    assert cft.config.log_level is None


def test_none_prints_nothing_yet_caplog_records(log_level, capsys, caplog):
    log_level(None)
    PROBE.debug("probe %d", 1)
    assert capsys.readouterr().err == ""
    assert [(r.name, r.levelname, r.getMessage()) for r in caplog.records] == [
        ("qespace_cft.probe", "DEBUG", "probe 1")
    ]


def test_debug_prints_the_line_with_its_module(log_level, capsys):
    log_level("DEBUG")
    PROBE.debug("probe %d", 2)
    assert capsys.readouterr().err == "qespace_cft.probe | DEBUG | probe 2\n"


@pytest.mark.parametrize(
    ("level", "printed"), [("INFO", ["INFO", "WARNING"]), ("warning", ["WARNING"])]
)
def test_a_level_prints_that_level_and_above(log_level, capsys, level, printed):
    log_level(level)
    PROBE.debug("d")
    PROBE.info("i")
    PROBE.warning("w")
    lines = capsys.readouterr().err.splitlines()
    assert [line.split(" | ")[1] for line in lines] == printed


def test_a_change_acts_at_the_next_message(log_level, capsys):
    """config.log_level is read at every message: no reload, no restart."""
    log_level(None)
    PROBE.debug("first")
    log_level("DEBUG")
    PROBE.debug("second")
    log_level(None)
    PROBE.debug("third")
    assert capsys.readouterr().err == "qespace_cft.probe | DEBUG | second\n"


@pytest.mark.parametrize(("level", "lines"), [(None, 1), ("DEBUG", 2)])
def test_user_root_handler_gets_every_message_once(log_level, capsys, level, lines):
    """With a root handler of the user's, None gives one line (theirs) and 'DEBUG' two:
    the documented double line."""
    stream = io.StringIO()
    handler = logging.StreamHandler(stream)
    root = logging.getLogger()
    root.addHandler(handler)
    try:
        log_level(level)
        PROBE.debug("probe")
    finally:
        root.removeHandler(handler)
    assert len(stream.getvalue().splitlines()) + len(capsys.readouterr().err.splitlines()) == lines


def test_unknown_level_name_raises(log_level):
    log_level("LOUD")
    with pytest.raises(ValueError):
        PROBE.debug("probe")
