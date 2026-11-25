"""Tests of the logging of qespace_cft (draft ADR-0009, a trial).

``config.log_level`` gates every message at its source: ``None`` lets none
leave the package, a level lets that level and above through. The messages
used here are Ion's own, all at DEBUG.
"""

import io
import logging

import numpy as np
import pytest

import qespace_cft as cft


@pytest.fixture
def log_level(monkeypatch):
    """Set config.log_level for one test; restored afterwards."""

    def set_level(value):
        monkeypatch.setattr(cft.config, "log_level", value)

    return set_level


@pytest.fixture
def user_logging(monkeypatch):
    """The user's logging.basicConfig(level='INFO'): one root handler, root at INFO.

    Replaces pytest's own root handlers for one test; returns the handler's stream.
    """
    stream = io.StringIO()
    handler = logging.StreamHandler(stream)
    monkeypatch.setattr(logging.root, "handlers", [handler])
    monkeypatch.setattr(logging.root, "level", logging.INFO)
    return stream


def _ion(shape=()):
    B20 = 0.5 * np.ones(shape)  # meV, test value
    return cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters({(2, 0): B20, (4, 4): 0.1}))


def _ion_messages(caplog):
    return [r.getMessage() for r in caplog.records if r.name == "qespace_cft.ion"]


# --- the gate: config.log_level at the source ------------------------------------


def test_default_is_none():
    """While the package is developed, it lets no message out by default (ADR-0009)."""
    assert cft.config.log_level is None


def test_none_lets_no_message_out(log_level, capsys, caplog):
    """None: nothing on stderr, and nothing reaches the root logger (caplog) either."""
    log_level(None)
    _ion().energies
    assert capsys.readouterr().err == ""
    assert _ion_messages(caplog) == []


def test_caplog_records_after_log_level_is_set(log_level, caplog):
    log_level("DEBUG")
    _ion().energies
    assert len(_ion_messages(caplog)) == 2


@pytest.mark.parametrize(
    ("level", "passes"),
    [("DEBUG", True), ("debug", True), (10, True), ("INFO", False), (30, False)],
)
def test_a_level_lets_that_level_and_above_through(log_level, caplog, level, passes):
    """A level name or number: Ion's DEBUG messages pass at DEBUG (10), not at INFO or WARNING (30)."""
    log_level(level)
    _ion()
    assert bool(_ion_messages(caplog)) == passes


def test_a_change_acts_at_the_next_message(log_level, caplog):
    """config.log_level is read at every message: no reload, no restart."""
    log_level(None)
    _ion()
    log_level("DEBUG")
    _ion()
    log_level(None)
    _ion()
    assert len(_ion_messages(caplog)) == 1


@pytest.mark.parametrize("level", ["LOUD", True, 2.5, ["DEBUG"]])
def test_invalid_level_raises_at_the_next_message(log_level, level):
    log_level(level)
    with pytest.raises(ValueError):
        _ion()


# --- with the user's own logging ---------------------------------------------------


def test_user_logging_none_prints_nothing_anywhere(log_level, user_logging, capsys):
    """basicConfig(level='INFO') and None: no DEBUG line, neither ours nor the user's (review)."""
    log_level(None)
    _ion().energies
    assert user_logging.getvalue() == "" and capsys.readouterr().err == ""


def test_user_logging_debug_reaches_the_user(log_level, user_logging, capsys):
    """basicConfig(level='INFO') and 'DEBUG': the user's handler gets each message."""
    log_level("DEBUG")
    _ion().energies
    assert len(user_logging.getvalue().splitlines()) == 2


# --- the messages of Ion (ADR-0009: DEBUG, once per first computation) -------------


def test_ion_messages_once_each(log_level, caplog):
    """Building, solving and Jxyz each log one DEBUG line from qespace_cft.ion; nothing per point."""
    log_level("DEBUG")
    ion = _ion((3, 4))
    ion.energies
    ion.Jxyz
    messages = _ion_messages(caplog)
    assert len(messages) == 3
    assert messages[0] == "built Ion of Ce: J = 2.5, 12 points of shape (3, 4)"
    assert messages[1].startswith("solved 12 Hamiltonians of size 6 in ")
    assert messages[2].startswith("built Jxyz of shape (3, 4, 3, 6, 6): ") and messages[2].endswith(
        " MB"
    )
    assert {r.levelname for r in caplog.records if r.name == "qespace_cft.ion"} == {"DEBUG"}


def test_second_access_logs_nothing(log_level, caplog):
    log_level("DEBUG")
    ion = _ion()
    ion.energies
    ion.Jxyz
    caplog.clear()
    ion.energies, ion.eigenvectors, ion.Jxyz, ion.magnetic_moment, ion.hamiltonian
    assert _ion_messages(caplog) == []


def test_reading_energies_does_not_log_jxyz(log_level, caplog):
    log_level("DEBUG")
    _ion().energies
    assert not any(m.startswith("built Jxyz") for m in _ion_messages(caplog))


def test_odd_rank_warning_still_shown_with_log_level_none(log_level, capsys):
    """Warnings are not logging: the odd-rank UserWarning shows with log_level None."""
    log_level(None)
    with pytest.warns(UserWarning, match="odd rank"):
        cft.CrystalFieldParameters({(1, 0): 0.1})
    assert capsys.readouterr().err == ""
