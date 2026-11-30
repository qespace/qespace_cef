"""Tests of the logging of qespace_cft (draft ADR-0009, a trial).

``config.log_level`` gates every message at its source: ``None`` lets none
leave the package, a level lets that level and above through. The messages
used here are Ion's own, all at DEBUG.
"""

import contextlib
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


@contextlib.contextmanager
def _root_handlers(handlers, level=logging.WARNING):
    """The root logger with only ``handlers`` at ``level``, for the body of a test.

    pytest's logging plugin adds its own root handlers when a test's call
    begins, after the fixtures, so this must run inside the test body.
    """
    root = logging.getLogger()
    saved = root.handlers[:], root.level
    root.handlers[:] = handlers
    root.setLevel(level)
    try:
        yield
    finally:
        root.handlers[:] = saved[0]
        root.setLevel(saved[1])


def _user_logging():
    """The user's logging.basicConfig(level='INFO'): one root handler, root at INFO.

    Returns the context manager and the handler's stream.
    """
    stream = io.StringIO()
    return _root_handlers([logging.StreamHandler(stream)], logging.INFO), stream


def _ion(n_sets=None):
    """Ce3+ with B20 = 0.5, B44 = 0.1 meV (test values): one set, or n_sets equal sets."""
    values = [0.5, 0.1] if n_sets is None else np.tile([0.5, 0.1], (n_sets, 1))
    return cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0), (4, 4)], values))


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


def test_user_logging_none_prints_nothing_anywhere(log_level, capsys):
    """basicConfig(level='INFO') and None: no DEBUG line, neither ours nor the user's (review)."""
    log_level(None)
    user_logging, stream = _user_logging()
    with user_logging:
        _ion().energies
    assert stream.getvalue() == "" and capsys.readouterr().err == ""


# --- the messages of Ion (ADR-0009: DEBUG, once per first computation) -------------


def test_ion_messages_once_each(log_level, caplog):
    """Building, solving and Jxyz each log one DEBUG line from qespace_cft.ion; nothing per point."""
    log_level("DEBUG")
    ion = _ion(12)
    ion.energies
    ion.Jxyz
    messages = _ion_messages(caplog)
    assert len(messages) == 3
    assert messages[0] == "built Ion of Ce: J = 2.5, 12 parameter sets"
    assert messages[1].startswith("solved 12 Hamiltonians, size 6, in ")
    assert messages[2].startswith("built Jxyz of shape (12, 3, 6, 6): ") and messages[2].endswith(
        " MB"
    )
    assert {r.levelname for r in caplog.records if r.name == "qespace_cft.ion"} == {"DEBUG"}


@pytest.mark.parametrize(
    ("values", "Bxyz", "built", "solved"),
    [
        ([1.0], (0.0, 0.0, 1.0), "one Hamiltonian", "solved one Hamiltonian, size 6, in "),
        ([1.0], np.zeros((7, 3)), "7 fields", "solved 7 Hamiltonians, size 6, in "),
        (
            np.ones((5, 1)),
            (0.0, 0.0, 1.0),
            "5 parameter sets",
            "solved 5 Hamiltonians, size 6, in ",
        ),
    ],
)
def test_solve_message_counts_the_hamiltonians(log_level, caplog, values, Bxyz, built, solved):
    """C3: 'solved N Hamiltonians, size 2J+1, in t s', whichever input has the rows."""
    log_level("DEBUG")
    p = cft.CrystalFieldParameters([(2, 0)], values)
    cft.Ion(cft.IonData("Ce"), p, Bxyz).energies
    messages = _ion_messages(caplog)
    assert messages[0] == f"built Ion of Ce: J = 2.5, {built}"
    assert messages[1].startswith(solved) and messages[1].endswith(" s")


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
        cft.CrystalFieldParameters([(1, 0)], [0.1])
    assert capsys.readouterr().err == ""


# --- the package's handler steps back when logging is configured -------------------


def test_without_logging_configured_our_handler_prints(log_level, capsys):
    """No root handler (the user hasn't configured logging): 'DEBUG' prints our lines."""
    log_level("DEBUG")
    with _root_handlers([]):
        _ion().energies
    lines = capsys.readouterr().err.splitlines()
    assert len(lines) == 3  # the parameters, the Ion, the solution
    assert (
        lines[0]
        == "qespace_cft.parameters | DEBUG | parameters: 2 indices, one set, point group C1"
    )
    assert lines[1] == "qespace_cft.ion | DEBUG | built Ion of Ce: J = 2.5, one Hamiltonian"


def test_without_logging_configured_none_prints_nothing(log_level, capsys):
    log_level(None)
    with _root_handlers([]):
        _ion().energies
    assert capsys.readouterr().err == ""


def test_user_logging_debug_one_line_per_message(log_level, capsys):
    """basicConfig(level='INFO') and 'DEBUG': each message once, by the user's handler."""
    log_level("DEBUG")
    user_logging, stream = _user_logging()
    with user_logging:
        _ion().energies
    assert len(stream.getvalue().splitlines()) == 3  # the parameters, the Ion, the solution
    assert capsys.readouterr().err == ""


def test_under_pytest_our_handler_steps_back(log_level, capsys, caplog):
    """pytest's logging plugin installs root handlers: our handler prints nothing, caplog records."""
    assert logging.root.handlers  # the case the test is about
    log_level("DEBUG")
    _ion().energies
    assert capsys.readouterr().err == ""
    assert len(_ion_messages(caplog)) == 2


# --- the messages of the tables (ADR-0009: once per table and per call) -----------------


def _messages(caplog, module):
    return [r.getMessage() for r in caplog.records if r.name == f"qespace_cft.{module}"]


def test_parameters_message_once_per_table(log_level, caplog):
    log_level("DEBUG")
    p = cft.CrystalFieldParameters([(2, 0), (4, 4)], np.ones((5, 2)), point_group="4mm")
    p.with_values(np.ones(2))
    assert _messages(caplog, "parameters") == [
        "parameters: 2 indices, 5 sets, point group C4v",
        "parameters: 2 indices, one set, point group C4v",
    ]


@pytest.mark.parametrize(
    ("n_sets", "temperature", "message"),
    [
        (None, 10.0, "boltzmann_population: no axis N, no rows; temperature one value"),
        (12, np.ones(30), "boltzmann_population: 12 Hamiltonians, 30 rows; temperature 30 rows"),
    ],
)
def test_boltzmann_population_logs_once_per_call(log_level, caplog, n_sets, temperature, message):
    """One line per call: its axis N, its rows and how each condition was read; no time (F7)."""
    ion = _ion(n_sets)
    ion.energies
    log_level("DEBUG")
    cft.boltzmann_population(ion, temperature)
    assert _messages(caplog, "observables") == [message]
    assert _ion_messages(caplog) == []  # the Ion was solved before: nothing again


@pytest.mark.parametrize(
    "observable", ["thermodynamics", "magnetization", "susceptibility", "scattering_weights"]
)
def test_thermal_observables_log_once_per_call(log_level, caplog, observable):
    """One line per call, as boltzmann_population's (ADR-0009); no time."""
    ion = _ion(12)
    ion.Jxyz
    log_level("DEBUG")
    getattr(cft, observable)(ion, np.ones(30))
    assert _messages(caplog, "observables") == [
        f"{observable}: 12 Hamiltonians, 30 rows; temperature 30 rows"
    ]
    assert _ion_messages(caplog) == []


def test_cross_section_crystal_logs_its_conditions(log_level, caplog):
    """One line per call naming how each condition was read (ADR-0009)."""
    ion = _ion(12)
    ion.Jxyz
    log_level("DEBUG")
    cft.cross_section_crystal(ion, 10.0, np.ones((30, 3)), 50.0)
    assert _messages(caplog, "observables") == [
        "cross_section_crystal: 12 Hamiltonians, 30 rows; temperature one value, Qxyz 30 rows"
    ]
