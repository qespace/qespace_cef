r"""The parameters of the crystal field (ADR-0005: v1's ``CEFpars``)."""

import numbers
import warnings

import numpy as np
from numpy.typing import ArrayLike

from . import constants as C
from ._logging import get_logger
from .operators import _STEVENS
from .tables import _ALLOWED, _point_group

__all__ = ["CrystalFieldParameters", "allowed"]

_UNITS = {"meV": 1.0, "K": C.k_B, "invcm": C.invcm2meV}  # meV per unit

_log = get_logger(__name__)  # ADR-0009: DEBUG once per table built


def _key(key) -> tuple[int, int]:
    """An index (l, m) as two Python ints; ValueError for anything else."""
    if (
        not isinstance(key, tuple)
        or len(key) != 2
        or not all(isinstance(i, numbers.Integral) and not isinstance(i, bool) for i in key)
    ):
        raise ValueError(f"Each index is an (l, m) pair of two integers, got {key!r}.")
    return int(key[0]), int(key[1])


class CrystalFieldParameters:
    r"""A table of crystal-field parameter sets :math:`B_l^m` in one notation (ADR-0010).

    ``indices`` lists K pairs ``(l, m)``, each naming the operator
    :math:`\hat{O}_l^m` of :class:`~qespace_cft.operators.StevensOperators`
    (CONV-0001; m < 0 the sine type). ``values`` is one set, ``(K,)``, or N
    sets as rows, ``(N, K)``: column k is the parameter of ``indices[k]``.
    The values are stored in meV (CONV-0003), read-only, and the object is
    immutable. Whether there is a set axis follows the form of ``values``,
    never its length: ``(1, K)`` gives one set on a set axis (ADR-0011).

    Parameters
    ----------
    indices : sequence of (int, int), length K
        Distinct ``(l, m)`` pairs.
    values : array_like of float, shape (K,) or (N, K)
        The parameters, in ``units``.
    notation : {'stevens'}, optional
        McPhase's name of the notation (CONV-0001). Only ``'stevens'``
        (ADR-0012). Default ``'stevens'``.
    units : {'meV', 'K', 'invcm'}, optional
        Unit of ``values`` as given; they are stored in meV (ADR-0013). Default
        ``'meV'``.
    point_group : str or int, optional
        Hermann-Mauguin or Schoenflies symbol, lattice name or id of the
        site's point group (the first match, as v1). Stored, not used to
        restrict the parameters; see :func:`allowed`. Default ``'C1'``.

    Attributes
    ----------
    indices : tuple of (int, int)
        The K pairs (l, m).
    values : ndarray of float, shape (K,) or (N, K)
        The parameters in meV, read-only.
    notation : str
        ``'stevens'``.
    point_group : str
        Schoenflies symbol of the point group.

    Raises
    ------
    NotImplementedError
        If ``notation`` is not ``'stevens'``.
    ValueError
        If ``units`` or ``point_group`` is unknown; an index is not two
        integers, has no Stevens operator or appears twice; ``values`` is
        not ``(K,)`` or ``(N, K)`` for the K indices, has no rows
        (``(0, K)``, ADR-0011 rule 5), or is not finite.

    Warns
    -----
    UserWarning
        For an index of odd rank l = 1, 3, 5. It is accepted, though parity
        removes odd l from the CEF Hamiltonian within one J multiplet, and
        its operator is odd under time reversal (Q12).

    Examples
    --------
    >>> import qespace_cft as cft
    >>> p = cft.CrystalFieldParameters([(2, 0), (4, 4)], [[1.0, 0.1], [1.0, 0.2]])
    >>> p.indices, p.values.shape
    (((2, 0), (4, 4)), (2, 2))
    >>> p.with_values([0.5, 0.05]).values.tolist()
    [0.5, 0.05]
    """

    __slots__ = ("indices", "values", "notation", "point_group")

    def __init__(
        self,
        indices,
        values: ArrayLike,
        notation: str = "stevens",
        units: str = "meV",
        point_group: str | int = "C1",
    ):
        if notation != "stevens":
            raise NotImplementedError(
                f"Only notation='stevens' is implemented (ADR-0012), got {notation!r}."
            )
        if units not in _UNITS:
            raise ValueError(f"Unknown units {units!r}; use one of {list(_UNITS)}.")
        checked = tuple(_key(index) for index in indices)
        for l, m in checked:  # noqa: E741
            if (l, m) not in _STEVENS:
                raise ValueError(
                    f"No Stevens operator (l, m) = {(l, m)!r}: l = 0 ... 6, m = -l ... l."
                )
        if len(set(checked)) != len(checked):
            raise ValueError(f"The indices must be distinct, got {checked!r}.")
        for l, m in checked:  # noqa: E741
            if l % 2 == 1:
                warnings.warn(
                    f"(l, m) = {(l, m)!r} has odd rank: parity removes odd-rank terms from the "
                    "CEF Hamiltonian of one J multiplet, and they are odd under time reversal.",
                    UserWarning,
                    stacklevel=2,
                )
        self._set(
            checked,
            _checked_values(values, len(checked)) * _UNITS[units],
            notation,
            _point_group(point_group),
        )

    def _set(self, indices, values_meV, notation, point_group):
        values_meV = np.array(values_meV, dtype=float)
        _log.debug(
            "parameters: %d indices, %s, point group %s",
            len(indices),
            "one set" if values_meV.ndim == 1 else f"{values_meV.shape[0]} sets",
            point_group,
        )
        values_meV.flags.writeable = False
        object.__setattr__(self, "indices", indices)
        object.__setattr__(self, "values", values_meV)
        object.__setattr__(self, "notation", notation)
        object.__setattr__(self, "point_group", point_group)

    def with_values(self, values: ArrayLike) -> "CrystalFieldParameters":
        """The same indices, notation and point group with new values in meV.

        The indices were checked when this object was built and are not
        checked or warned about again.

        Parameters
        ----------
        values : array_like of float, shape (K,) or (N, K)
            The new parameters in meV, column k for ``indices[k]``.

        Returns
        -------
        CrystalFieldParameters

        Raises
        ------
        ValueError
            If ``values`` is not ``(K,)`` or ``(N, K)``, has no rows
            (``(0, K)``), or is not finite.
        """
        new = object.__new__(CrystalFieldParameters)
        new._set(
            self.indices,
            _checked_values(values, len(self.indices)),
            self.notation,
            self.point_group,
        )
        return new

    def __setattr__(self, attribute, value):
        raise AttributeError(f"CrystalFieldParameters is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"CrystalFieldParameters is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        return (
            f"CrystalFieldParameters({len(self.indices)} indices, values {self.values.shape} in meV, "
            f"notation={self.notation!r}, point_group={self.point_group!r})"
        )


def _checked_values(values: ArrayLike, K: int) -> np.ndarray:
    """values as a float array of shape (K,) or (N, K), finite; ValueError otherwise."""
    array = np.asarray(values, dtype=float)
    if array.ndim not in (1, 2) or array.shape[-1] != K:
        raise ValueError(f"values must have shape (K,) or (N, K) with K = {K}, got {array.shape}.")
    if array.ndim == 2 and array.shape[0] == 0:
        raise ValueError(f"values have no rows, shape {array.shape}: give (K,) or (N, K), N >= 1.")
    if not np.all(np.isfinite(array)):
        raise ValueError("values must be finite.")
    return array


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
