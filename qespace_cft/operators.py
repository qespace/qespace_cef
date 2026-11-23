r"""Angular-momentum matrices of a J multiplet.

All matrices are in the basis :math:`|J\rangle, |J-1\rangle, \dots, |-J\rangle`
(the first component belongs to the highest m; for J = 3/2,
:math:`|3/2\rangle = [1, 0, 0, 0]`), in units of :math:`\hbar = 1`, with the
Condon–Shortley phases (CONV-0005). The matrices of :math:`\hat{J}_x`,
:math:`\hat{J}_y`, :math:`\hat{J}_z`, :math:`\hat{J}_\pm` built here are the
root of every matrix in the package. Each has the shape (2J+1, 2J+1).
"""

import numpy as np
from numpy.typing import NDArray

__all__ = ["J_x", "J_y", "J_z", "J_p", "J_m"]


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
