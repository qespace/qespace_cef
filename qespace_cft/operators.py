r"""Angular-momentum matrices and Stevens operators of a J multiplet.

All matrices are in the basis :math:`|J\rangle, |J-1\rangle, \dots, |-J\rangle`
(the first component belongs to the highest m; for J = 3/2,
:math:`|3/2\rangle = [1, 0, 0, 0]`), in units of :math:`\hbar = 1`, with the
Condon–Shortley phases (CONV-0005). The matrices of :math:`\hat{J}_x`,
:math:`\hat{J}_y`, :math:`\hat{J}_z`, :math:`\hat{J}_\pm` built here are the
root of every matrix in the package. Each has the shape (2J+1, 2J+1).
"""

import numpy as np
from numpy.typing import NDArray

__all__ = ["J_x", "J_y", "J_z", "J_p", "J_m", "StevensOperators"]


def _check_J(J: float) -> None:
    """Raise ValueError unless J is a finite, non-negative multiple of 1/2."""
    if not (np.isfinite(J) and J >= 0 and 2 * J == round(2 * J)):
        raise ValueError(f"J must be a non-negative multiple of 1/2, got {J!r}.")


def J_z(J: float) -> NDArray[np.float64]:
    r"""Matrix of :math:`\hat{J}_z`, real and diagonal: ``diag(J, J-1, ..., -J)``.

    Parameters
    ----------
    J : float
        Total angular momentum quantum number, a non-negative multiple of 1/2.

    Returns
    -------
    ndarray of float, shape (2J+1, 2J+1)

    Raises
    ------
    ValueError
        If J is not a non-negative multiple of 1/2.

    Examples
    --------
    >>> from qespace_cft.operators import J_z
    >>> J_z(1).tolist()
    [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, -1.0]]
    """
    _check_J(J)
    return np.diag(np.linspace(J, -J, int(2 * J + 1)))


def J_p(J: float) -> NDArray[np.float64]:
    r"""Matrix of the raising operator :math:`\hat{J}_+`, real.

    The only non-zero elements are on the first superdiagonal,
    :math:`\langle m+1|\hat{J}_+|m\rangle = \sqrt{J(J+1) - m(m+1)}` for
    m = J-1, ..., -J, the m of the lower state (CONV-0005).

    Parameters
    ----------
    J : float
        Total angular momentum quantum number, a non-negative multiple of 1/2.

    Returns
    -------
    ndarray of float, shape (2J+1, 2J+1)

    Raises
    ------
    ValueError
        If J is not a non-negative multiple of 1/2.
    """
    _check_J(J)
    m = np.linspace(J - 1, -J, int(2 * J))
    return np.diag(np.sqrt(J * (J + 1) - m * (m + 1)), 1)


def J_m(J: float) -> NDArray[np.float64]:
    r"""Matrix of the lowering operator :math:`\hat{J}_- = \hat{J}_+^\dagger`, real.

    Parameters
    ----------
    J : float
        Total angular momentum quantum number, a non-negative multiple of 1/2.

    Returns
    -------
    ndarray of float, shape (2J+1, 2J+1)

    Raises
    ------
    ValueError
        If J is not a non-negative multiple of 1/2.
    """
    return J_p(J).conj().transpose()


def J_x(J: float) -> NDArray[np.float64]:
    r"""Matrix of :math:`\hat{J}_x = (\hat{J}_+ + \hat{J}_-)/2`, real.

    Parameters
    ----------
    J : float
        Total angular momentum quantum number, a non-negative multiple of 1/2.

    Returns
    -------
    ndarray of float, shape (2J+1, 2J+1)

    Raises
    ------
    ValueError
        If J is not a non-negative multiple of 1/2.
    """
    return 0.5 * (J_p(J) + J_m(J))


def J_y(J: float) -> NDArray[np.complex128]:
    r"""Matrix of :math:`\hat{J}_y = (\hat{J}_+ - \hat{J}_-)/2i`, purely imaginary.

    Parameters
    ----------
    J : float
        Total angular momentum quantum number, a non-negative multiple of 1/2.

    Returns
    -------
    ndarray of complex, shape (2J+1, 2J+1)

    Raises
    ------
    ValueError
        If J is not a non-negative multiple of 1/2.
    """
    return -0.5j * (J_p(J) - J_m(J))


# --- Stevens operators ------------------------------------------------------
# One private function per (l, m), each taking the J matrices of one multiplet.
# The expressions are those of McPhase's table (CONV-0001), as v1 wrote them.

_dot = np.dot
_mp = np.linalg.matrix_power


class _Jmatrices:
    """The J matrices of one multiplet, built once for one operator."""

    def __init__(self, J: float):
        self.JJ = J * (J + 1.0)
        self.dim = int(2 * J + 1)
        self.Jz = J_z(J)
        self.Jp = J_p(J)
        self.Jm = J_m(J)
        self.Jx = J_x(J)
        self.Jy = J_y(J)


def _JpJm(j, k):
    return _mp(j.Jp, k) + _mp(j.Jm, k)


def _JpmJm(j, k):
    return _mp(j.Jp, k) - _mp(j.Jm, k)


def _sym(A, B):
    """(A B + B A) / 2."""
    return 0.5 * (_dot(A, B) + _dot(B, A))


def _O00(j):
    return np.eye(j.dim)


def _O11(j):
    return j.Jx


def _O10(j):
    return j.Jz


def _O1m1(j):
    return j.Jy


def _O2m2(j):
    return _dot(j.Jx, j.Jy) + _dot(j.Jy, j.Jx)


def _O2m1(j):
    return 0.5 * (_dot(j.Jy, j.Jz) + _dot(j.Jz, j.Jy))


def _O20(j):
    return 3 * _dot(j.Jz, j.Jz) - j.JJ * np.eye(j.dim)


def _O21(j):
    return 0.5 * (_dot(j.Jx, j.Jz) + _dot(j.Jz, j.Jx))


def _O22(j):
    return _dot(j.Jx, j.Jx) - _dot(j.Jy, j.Jy)


def _O3m3(j):
    return -0.5j * _JpmJm(j, 3)


def _O3m2(j):
    return _sym(_O2m2(j), j.Jz)


def _O3m1(j):
    Y = 5 * _dot(j.Jz, j.Jz) - (j.JJ + 0.5) * np.eye(j.dim)
    return _sym(j.Jy, Y)


def _O30(j):
    return 5 * _mp(j.Jz, 3) - (3 * j.JJ - 1) * j.Jz


def _O31(j):
    Y = 5 * _dot(j.Jz, j.Jz) - (j.JJ + 0.5) * np.eye(j.dim)
    return _sym(j.Jx, Y)


def _O32(j):
    return _sym(_O22(j), j.Jz)


def _O33(j):
    return 0.5 * _JpJm(j, 3)


def _O4m4(j):
    return -0.5j * _JpmJm(j, 4)


def _O4m3(j):
    return _sym(_O3m3(j), j.Jz)


def _O4m2(j):
    Y = 7 * _dot(j.Jz, j.Jz) - (j.JJ + 5) * np.eye(j.dim)
    return _sym(_O2m2(j), Y)


def _O4m1(j):
    Y = 7 * _mp(j.Jz, 3) - (3 * j.JJ + 1) * j.Jz
    return _sym(j.Jy, Y)


def _O40(j):
    return (
        35 * _mp(j.Jz, 4)
        - (30 * j.JJ - 25) * _mp(j.Jz, 2)
        + (3 * j.JJ**2 - 6 * j.JJ) * np.eye(j.dim)
    )


def _O41(j):
    Y = 7 * _mp(j.Jz, 3) - (3 * j.JJ + 1) * j.Jz
    return _sym(j.Jx, Y)


def _O42(j):
    Y = 7 * _dot(j.Jz, j.Jz) - (j.JJ + 5) * np.eye(j.dim)
    return _sym(_O22(j), Y)


def _O43(j):
    return _sym(_O33(j), j.Jz)


def _O44(j):
    return 0.5 * _JpJm(j, 4)


def _O55(j):
    return 0.5 * _JpJm(j, 5)


def _O5m5(j):
    return -0.5j * _JpmJm(j, 5)


def _O54(j):
    return _sym(_O44(j), j.Jz)


def _O5m4(j):
    return _sym(_O4m4(j), j.Jz)


def _O53(j):
    Y = 9 * _dot(j.Jz, j.Jz) - (j.JJ + 33.0 / 2) * np.eye(j.dim)
    return _sym(_O33(j), Y)


def _O5m3(j):
    Y = 9 * _dot(j.Jz, j.Jz) - (j.JJ + 33.0 / 2) * np.eye(j.dim)
    return _sym(_O3m3(j), Y)


def _O52(j):
    Y = 3 * _mp(j.Jz, 3) - (j.JJ + 6) * j.Jz
    return _sym(_O22(j), Y)


def _O5m2(j):
    Y = 3 * _mp(j.Jz, 3) - (j.JJ + 6) * j.Jz
    return _sym(_O2m2(j), Y)


def _Y5(j):
    return 21 * _mp(j.Jz, 4) - 14 * j.JJ * _mp(j.Jz, 2) + (j.JJ**2 - j.JJ + 1.5) * np.eye(j.dim)


def _O51(j):
    return _sym(j.Jx, _Y5(j))


def _O5m1(j):
    return _sym(j.Jy, _Y5(j))


def _O50(j):
    return (
        63 * _mp(j.Jz, 5)
        - (70 * j.JJ - 105) * _mp(j.Jz, 3)
        + (15 * j.JJ**2 - 50 * j.JJ + 12) * j.Jz
    )


def _O66(j):
    return 0.5 * _JpJm(j, 6)


def _O6m6(j):
    return -0.5j * _JpmJm(j, 6)


def _O65(j):
    return _sym(_O55(j), j.Jz)


def _O6m5(j):
    return _sym(_O5m5(j), j.Jz)


def _Y64(j):
    return 11 * _dot(j.Jz, j.Jz) - (j.JJ + 38) * np.eye(j.dim)


def _O64(j):
    return _sym(_O44(j), _Y64(j))


def _O6m4(j):
    return _sym(_O4m4(j), _Y64(j))


def _Y63(j):
    return 11 * _mp(j.Jz, 3) - (3 * j.JJ + 59) * j.Jz


def _O63(j):
    return _sym(_O33(j), _Y63(j))


def _O6m3(j):
    return _sym(_O3m3(j), _Y63(j))


def _Y62(j):
    return (
        33 * _mp(j.Jz, 4)
        - (18 * j.JJ + 123) * _dot(j.Jz, j.Jz)
        + (j.JJ**2 + 10 * j.JJ + 102) * np.eye(j.dim)
    )


def _O62(j):
    return _sym(_O22(j), _Y62(j))


def _O6m2(j):
    return _sym(_O2m2(j), _Y62(j))


def _Y61(j):
    return (
        33 * _mp(j.Jz, 5) - (30 * j.JJ - 15) * _mp(j.Jz, 3) + (5 * j.JJ**2 - 10 * j.JJ + 12) * j.Jz
    )


def _O61(j):
    return _sym(j.Jx, _Y61(j))


def _O6m1(j):
    return _sym(j.Jy, _Y61(j))


def _O60(j):
    return (
        231 * _mp(j.Jz, 6)
        - (315 * j.JJ - 735) * _mp(j.Jz, 4)
        + (105 * j.JJ**2 - 525 * j.JJ + 294) * _dot(j.Jz, j.Jz)
        - (5 * j.JJ**3 - 40 * j.JJ**2 + 60 * j.JJ) * np.eye(j.dim)
    )


_STEVENS = {
    (int(name[2]), -int(name[4]) if name[3] == "m" else int(name[3:])): func
    for name, func in dict(globals()).items()
    if name.startswith("_O") and name[2].isdigit()
}


def _lm_key(index):
    """index as a key of _STEVENS: a tuple of two ints (no bool), else None (never in _STEVENS)."""
    if (
        isinstance(index, tuple)
        and len(index) == 2
        and all(isinstance(i, (int, np.integer)) and not isinstance(i, bool) for i in index)
    ):
        return (int(index[0]), int(index[1]))
    return None


class StevensOperators:
    r"""The Stevens operators :math:`\hat{O}_l^m` of one J multiplet (CONV-0001, ADR-0010).

    The operators of McPhase's table, for every rank l = 0 ... 6 and order
    m = -l ... l; m < 0 is the sine type (e.g. ``(4, -3)``, v1's ``O4m3``),
    built from the J matrices of this module (CONV-0005). Each operator is
    built once, on first access, and returned read-only; so is each stack of
    operators for a tuple of indices. There is one instance per J:
    ``StevensOperators(J)`` returns it, so every ``Ion`` of the same J uses
    the same operators and stacks.

    Parameters
    ----------
    J : float
        Total angular momentum quantum number, a non-negative multiple of 1/2.

    Attributes
    ----------
    J : float
        The J of the multiplet.

    Raises
    ------
    ValueError
        If J is not a non-negative multiple of 1/2.

    Examples
    --------
    >>> from qespace_cft.operators import StevensOperators
    >>> ops = StevensOperators(1)
    >>> ops[2, 0].tolist()
    [[1.0, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0, 0.0, 1.0]]
    >>> ops is StevensOperators(1.0), ops.stack([(2, 0), (2, 2)]).shape
    (True, (2, 3, 3))
    """

    __slots__ = ("J", "_operators", "_stacks", "_J_matrices")

    _instances: dict = {}

    def __new__(cls, J: float):
        _check_J(J)
        key = float(J)
        if key not in cls._instances:
            instance = super().__new__(cls)
            object.__setattr__(instance, "J", key)
            object.__setattr__(instance, "_operators", {})
            object.__setattr__(instance, "_stacks", {})
            object.__setattr__(instance, "_J_matrices", None)
            cls._instances[key] = instance
        return cls._instances[key]

    def __setattr__(self, attribute, value):
        raise AttributeError(f"StevensOperators is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"StevensOperators is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        return f"StevensOperators({self.J})"

    def __getitem__(self, index: tuple[int, int]) -> NDArray:
        """The operator ``ops[l, m]``, shape (2J+1, 2J+1), dimensionless, read-only.

        Hermitian: real for m >= 0, purely imaginary (complex dtype) for m < 0.

        Raises
        ------
        ValueError
            If the index is not a pair of integers (l, m) that is implemented:
            ``ops[[2, 0]]``, ``ops[2]``, ``ops["20"]`` and ``ops[7, 0]`` raise.
        """
        key = _lm_key(index)
        if key not in _STEVENS:
            raise ValueError(f"No Stevens operator (l, m) = {index!r}: l = 0 ... 6, m = -l ... l.")
        if key not in self._operators:
            if self._J_matrices is None:
                object.__setattr__(self, "_J_matrices", _Jmatrices(self.J))
            operator = _STEVENS[key](self._J_matrices)
            operator.flags.writeable = False
            self._operators[key] = operator
        return self._operators[key]

    def stack(self, indices) -> NDArray[np.complex128]:
        """The operators of ``indices`` stacked, shape (K, 2J+1, 2J+1), complex, read-only.

        Built once per tuple of indices; ``stack(indices)[k]`` is ``self[indices[k]]``.

        Parameters
        ----------
        indices : sequence of (int, int)
            K pairs (l, m).

        Raises
        ------
        ValueError
            If an (l, m) is not implemented.
        """
        indices = [tuple(i) if isinstance(i, (list, tuple)) else i for i in indices]
        key = tuple(_lm_key(index) for index in indices)
        if key not in self._stacks:
            dim = int(2 * self.J + 1)
            stack = np.zeros((len(key), dim, dim), dtype=complex)
            for k, index in enumerate(indices):
                stack[k] = self[index]
            stack.flags.writeable = False
            self._stacks[key] = stack
        return self._stacks[key]
