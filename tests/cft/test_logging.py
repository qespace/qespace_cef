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


# --- the messages of Ion (ADR-0009: DEBUG, once per first computation) -----------


def _ion(shape=()):
    import numpy as np

    B20 = 0.5 * np.ones(shape)  # meV, test value
    return cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters({(2, 0): B20, (4, 4): 0.1}))


def _ion_messages(caplog):
    return [r.getMessage() for r in caplog.records if r.name == "qespace_cft.ion"]


def test_ion_messages_once_each(caplog):
    """Building, solving and Jxyz each log one DEBUG line from qespace_cft.ion; nothing per point."""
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


def test_second_access_logs_nothing(caplog):
    ion = _ion()
    ion.energies
    ion.Jxyz
    caplog.clear()
    ion.energies, ion.eigenvectors, ion.Jxyz, ion.magnetic_moment, ion.hamiltonian
    assert _ion_messages(caplog) == []


def test_reading_energies_does_not_log_jxyz(caplog):
    ion = _ion()
    ion.energies
    assert not any(m.startswith("built Jxyz") for m in _ion_messages(caplog))


def test_ion_messages_printed_with_debug(monkeypatch, capsys):
    monkeypatch.setattr(cft.config, "log_level", "DEBUG")
    _ion().energies
    lines = capsys.readouterr().err.splitlines()
    assert [line.split(" | ")[:2] for line in lines] == [["qespace_cft.ion", "DEBUG"]] * 2


def test_odd_rank_warning_still_shown_with_log_level_none(monkeypatch, capsys):
    """Warnings are not logging: the odd-rank UserWarning shows with log_level None."""
    monkeypatch.setattr(cft.config, "log_level", None)
    with pytest.warns(UserWarning, match="odd rank"):
        cft.CrystalFieldParameters({(1, 0): 0.1})
    assert capsys.readouterr().err == ""
