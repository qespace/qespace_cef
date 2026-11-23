"""Tests of ``qespace_cft.config`` (CONV-0015)."""

import qespace_cef.config as v1
from qespace_cft import config


def test_conv_0015_defaults():
    """rtol = 1e-10 and E_floor = 1 meV, the defaults of CONV-0015, as in v1."""
    assert config.rtol == 1e-10 and config.E_floor == 1.0
    assert (config.rtol, config.E_floor) == (v1.rtol, v1.E_floor)
    assert config.__all__ == ["rtol", "E_floor"]
