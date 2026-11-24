"""Tests of the package ``qespace_cft`` itself (ADR-0005, ADR-0006 rule 10)."""

import ast
import pathlib

import qespace_cef
import qespace_cft as cft

PACKAGE = pathlib.Path(cft.__file__).parent


def test_version_is_that_of_the_distribution():
    """qespace_cft and qespace_cef are one distribution with one version (ADR-0005)."""
    assert cft.__version__ == qespace_cef.__version__


def test_public_names_are_listed():
    """The package lists its public names in __all__, and each exists (ADR-0006, rule 10)."""
    assert isinstance(cft.__all__, list)
    assert all(hasattr(cft, name) for name in cft.__all__)


def test_no_import_of_qespace_cef():
    """qespace_cft imports nothing from qespace_cef, which goes at 2.0 (ADR-0005)."""
    for path in PACKAGE.rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                names = [node.module or ""]
            else:
                continue
            assert not any(n.split(".")[0] == "qespace_cef" for n in names), path.name


def test_no_star_imports():
    """Nothing in qespace_cft uses import * (ADR-0006, rule 10)."""
    for path in PACKAGE.rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ImportFrom):
                assert all(alias.name != "*" for alias in node.names), path.name
