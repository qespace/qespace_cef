"""Tests of ``qespace_cft.tables``, the private lookups: every entry equal to v1's.

v1 (``qespace_cef``) is imported only to compare (ADR-0005).
"""

import pytest

import qespace_cef as v1
from qespace_cef.cefpars import CEFpars
from qespace_cef.data_containers import point_group_synonyms
from qespace_cft import tables

IONS = ["Ce", "Pr", "Nd", "Sm", "Tb", "Dy", "Ho", "Er", "Tm", "Yb"]


def _lm(label):
    """v1's 'B4m3' -> (4, -3)."""
    return (int(label[1]), -int(label[3:]) if label[2] == "m" else int(label[2:]))


@pytest.mark.parametrize("name", IONS)
def test_ion_entries_equal_v1(name):
    """J, gJ, alpha, beta, gamma and the <j0>, <j2> coefficients equal v1's, bit for bit."""
    entry, ion = tables._ion(name), v1.Ion(name)
    assert entry["name"] == name
    assert (entry["J"], entry["gJ"]) == (ion.J, ion.gJ)
    assert (entry["alpha"], entry["beta"], entry["gamma"]) == (ion.Alpha, ion.Beta, ion.Gamma)
    assert list(entry["j0"]) == ion.mffCoefficients["j0"]
    assert list(entry["j2"]) == ion.mffCoefficients["j2"]


def test_ion_table_has_v1s_ions():
    assert list(tables._IONS) == IONS


@pytest.mark.parametrize("name", ["ce", "CE", "Ce"])
def test_ion_name_case_insensitive(name):
    assert tables._ion(name)["name"] == "Ce"


@pytest.mark.parametrize("name", ["Gd", "Eu", "", None])
def test_unknown_ion_raises(name):
    with pytest.raises(ValueError):
        tables._ion(name)


def test_point_group_rows_equal_v1():
    """The 31 rows (HM, Schoenflies, lattice, id) equal v1's, in v1's order."""
    v1_rows = [tuple(row) for i in range(11) for row in point_group_synonyms(i).tolist()]
    assert list(tables._POINT_GROUPS) == v1_rows


def _every_point_group_name():
    names = set()
    for hm, sch, lattice, pid in tables._POINT_GROUPS:
        names |= {hm, sch, lattice, pid}
    return sorted(names, key=str)


@pytest.mark.parametrize("name", _every_point_group_name())
def test_point_group_lookup_equals_v1(name):
    """Every symbol, lattice name and id gives v1's first match (CEFpars keeps the first)."""
    assert tables._point_group(name) == point_group_synonyms(name)[0]["Sch"]


@pytest.mark.parametrize("name", ["Ci", "-1", "D5", 11, True, None])
def test_unknown_point_group_raises(name):
    """Unknown names raise ValueError (Ci is missing from v1's table, AUDIT_GPT H6)."""
    with pytest.raises(ValueError):
        tables._point_group(name)


@pytest.mark.parametrize("sch", [row[1] for row in tables._POINT_GROUPS])
def test_allowed_parameters_equal_v1(sch):
    """The allowed (l, m) of every point group equal v1's allowed_Bpars, in v1's order."""
    assert list(tables._ALLOWED[sch]) == [_lm(b) for b in CEFpars.allowed_Bpars(sch)]
