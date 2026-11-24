r"""The parameters of the crystal field (ADR-0005: v1's ``CEFpars``)."""

import numbers
import warnings
from types import MappingProxyType

import numpy as np
from numpy.typing import ArrayLike

from . import constants as C
from .operators import _STEVENS
from .tables import _ALLOWED, _point_group

__all__ = ["CrystalFieldParameters", "allowed"]

_UNITS = {"meV": 1.0, "K": C.k_B, "invcm": C.invcm2meV}  # meV per unit


def _key(key) -> tuple[int, int]:
    """(l, m) as two Python ints; ValueError for anything else."""
    if (
        not isinstance(key, tuple)
        or len(key) != 2
        or not all(isinstance(i, numbers.Integral) and not isinstance(i, bool) for i in key)
    ):
        raise ValueError(f"Parameter keys are (l, m) tuples of two integers, got {key!r}.")
    return int(key[0]), int(key[1])


class CrystalFieldParameters:
    r"""The parameters :math:`B_l^m` of the crystal field, in one notation.

    ``values`` maps ``(l, m)`` to the parameter of the operator
    :math:`\hat{O}_l^m` of :func:`~qespace_cft.operators.stevens_operator`
    (CONV-0001; m < 0 the sine type). A value is a number or an array; all
    values broadcast to the loop shape ``shape`` (ADR-0007), one set of
    parameters per point. The values are stored in meV (CONV-0003),
    read-only, and the object is immutable (ADR-0008).

    Parameters
    ----------
    values : mapping of (int, int) to float or array_like
        The parameters, in ``units``.
    notation : {'stevens'}, optional
        McPhase's name of the notation (CONV-0001). Only ``'stevens'``
        (ADR-0008). Default ``'stevens'``.
    units : {'meV', 'K', 'invcm'}, optional
        Unit of ``values``. Default ``'meV'``.
    point_group : str or int, optional
        Hermann-Mauguin or Schoenflies symbol, lattice name or id of the
        site's point group (the first match, as v1). Stored, not used to
        restrict the parameters; see :func:`allowed`. Default ``'C1'``.

    Attributes
    ----------
    values : mapping of (int, int) to ndarray
        The parameters in meV, read-only arrays of their own shapes.
    shape : tuple of int
        The loop shape S_p, the broadcast of the shapes of the values;
        ``()`` for numbers.
    notation : str
        ``'stevens'``.
    point_group : str
        Schoenflies symbol of the point group.

    Raises
    ------
    NotImplementedError
        If ``notation`` is not ``'stevens'``.
    ValueError
        If ``units`` or ``point_group`` is unknown, a key is not two
        integers, an (l, m) has no Stevens operator, a value is not finite,
        or the values don't broadcast to one shape.

    Warns
    -----
    UserWarning
        For a parameter of odd rank l = 1, 3, 5. It is accepted, though
        parity removes odd l from the CEF Hamiltonian within one J multiplet,
        and its operator is odd under time reversal (Q12).

    Examples
    --------
    >>> import qespace_cft as cft
    >>> p = cft.CrystalFieldParameters({(2, 0): 1.0, (4, 4): [0.1, 0.2]})
    >>> p.shape
    (2,)
    >>> p.values[(4, 4)].tolist()
    [0.1, 0.2]
    """

    __slots__ = ("values", "shape", "notation", "point_group")

    def __init__(
        self,
        values: dict[tuple[int, int], ArrayLike],
        notation: str = "stevens",
        units: str = "meV",
        point_group: str | int = "C1",
    ):
        if notation != "stevens":
            raise NotImplementedError(
                f"Only notation='stevens' is implemented (ADR-0008), got {notation!r}."
            )
        if units not in _UNITS:
            raise ValueError(f"Unknown units {units!r}; use one of {list(_UNITS)}.")
        stored = {}
        for key, value in dict(values).items():
            l, m = _key(key)  # noqa: E741
            if (l, m) not in _STEVENS:
                raise ValueError(
                    f"No Stevens operator (l, m) = {(l, m)!r}: l = 0 ... 6, m = -l ... l."
                )
            if l % 2 == 1:
                warnings.warn(
                    f"(l, m) = {(l, m)!r} has odd rank: parity removes odd-rank terms from the "
                    "CEF Hamiltonian of one J multiplet, and they are odd under time reversal.",
                    UserWarning,
                    stacklevel=2,
                )
            array = np.asarray(value, dtype=float)
            if not np.all(np.isfinite(array)):
                raise ValueError(f"The value of {(l, m)!r} is not finite.")
            array = np.array(array * _UNITS[units])  # a 0-d product is a scalar
            array.flags.writeable = False
            stored[(l, m)] = array
        shape = np.broadcast_shapes(*(a.shape for a in stored.values()))
        object.__setattr__(self, "values", MappingProxyType(stored))
        object.__setattr__(self, "shape", shape)
        object.__setattr__(self, "notation", notation)
        object.__setattr__(self, "point_group", _point_group(point_group))

    def __setattr__(self, attribute, value):
        raise AttributeError(f"CrystalFieldParameters is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"CrystalFieldParameters is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        return (
            f"CrystalFieldParameters({len(self.values)} values in meV, shape={self.shape}, "
            f"notation={self.notation!r}, point_group={self.point_group!r})"
        )


def allowed(point_group: str | int) -> list[tuple[int, int]]:
    """The (l, m) of the Stevens parameters allowed (non-zero) in a point group.

    From McPhase's table, with z along the main symmetry axis, as v1 has it;
    relations between parameters (cubic B44 = 5 B40) are not included.

    Parameters
    ----------
    point_group : str or int
        Hermann-Mauguin or Schoenflies symbol, lattice name or id (the first
        match).

    Returns
    -------
    list of (int, int)
        For C1, every implemented (l, m), odd ranks included.

    Raises
    ------
    ValueError
        If the point group is unknown.

    Warnings
    --------
    Known errors of the table (AUDIT_GPT H6): C2 allows m = ±3, which a
    twofold axis along z forbids, and Ci is missing.

    Examples
    --------
    >>> from qespace_cft.parameters import allowed
    >>> allowed("4mm")
    [(2, 0), (4, 0), (4, 4), (6, 0), (6, 4)]
    """
    return list(_ALLOWED[_point_group(point_group)])
