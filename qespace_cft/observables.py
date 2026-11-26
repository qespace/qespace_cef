r"""Observables of qespace_cft: functions of an ``Ion`` and the conditions of a data point.

Every observable takes the ``Ion`` first, then its conditions (temperature,
field, Q), then its settings (ADR-0011, ADR-0012). A condition is one value
or rows, ``(M,)`` or ``(M, 3)``; all rows of one call have the same M, row k
of each belonging to data point k. The result is ``[N] + [M] + core``: the set
axis N if the parameter values were ``(N, K)``, the row axis M if any
condition was given as rows, then the core axes.
"""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import constants as C
from ._logging import get_logger
from .ion import Ion
from .operators import J_x, J_y, J_z

__all__ = ["energies_in_field"]

_log = get_logger(__name__)  # ADR-0009: DEBUG once per call


def _read_conditions(**conditions) -> tuple[dict, int | None, dict]:
    """Read conditions by the rule of ADR-0011.

    Each keyword is ``name=(value, core)``, ``core`` the shape of one value:
    ``()`` for a number, ``(3,)`` for a vector. A condition is one value (its
    core shape) or rows (one more axis, first). All rows have the same M.

    Returns
    -------
    arrays : dict of str to ndarray of float
        Each condition as given, one value or rows.
    M : int or None
        The number of rows, None if every condition was one value.
    read : dict of str to str
        How each condition was read, ``'one value'`` or ``'M rows'``, for the
        log message (ADR-0009).

    Raises
    ------
    ValueError
        For a condition of more than one row axis, a vector whose last axis
        isn't 3, non-finite values, or rows of different lengths.
    """
    arrays, lengths = {}, {}
    for name, (value, core) in conditions.items():
        array = np.asarray(value, dtype=float)
        if array.shape == core:
            pass
        elif array.ndim == len(core) + 1 and array.shape[1:] == core:
            lengths[name] = array.shape[0]
        else:
            what = "a number" if core == () else f"a vector of {core[-1]} components"
            raise ValueError(
                f"{name} must be one value ({what}) or rows of them, shape {core} or (M,) + {core}; "
                f"got {array.shape}."
            )
        if not np.all(np.isfinite(array)):
            raise ValueError(f"{name} must be finite.")
        arrays[name] = array
    if len(set(lengths.values())) > 1:
        rows = ", ".join(f"{name}: {m}" for name, m in lengths.items())
        raise ValueError(f"The conditions given as rows must have the same length, got {rows}.")
    read = {name: f"{lengths[name]} rows" if name in lengths else "one value" for name in arrays}
    return arrays, next(iter(lengths.values()), None), read


def energies_in_field(ion: Ion, Bxyz: ArrayLike) -> NDArray[np.float64]:
    r"""The energies of the ion in a magnetic field, in meV.

    The eigenvalues, ascending, of
    :math:`\mathcal{H} = \sum_{lm} B_l^m \hat{O}_l^m + g_J \mu_B \hat{\vec{J}} \cdot \vec{B}`,
    the Zeeman term of CONV-0006 (moment :math:`-g_J \mu_B \vec{J}`; v1 has
    the opposite sign, AUDIT P21), with the zero of CONV-0014: not shifted.

    Parameters
    ----------
    ion : Ion
        The ion, one set or N sets.
    Bxyz : array_like of float, shape (3,) or (M, 3)
        Condition: the field in T, its xyz components in the local frame of
        the J operators (CONV-0004); one vector or M rows.

    Returns
    -------
    ndarray of float, shape [N] + [M] + (2J+1,)
        The energies of each set in each field, ascending.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If ``Bxyz`` is not ``(3,)`` or ``(M, 3)``, or not finite.

    Examples
    --------
    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [1.0]))
    >>> cft.energies_in_field(ion, [[0, 0, 0], [0, 0, 1]]).shape
    (2, 6)
    """
    if not isinstance(ion, Ion):
        raise TypeError(f"ion must be an Ion, got {type(ion).__name__}.")
    arrays, M, read = _read_conditions(Bxyz=(Bxyz, (3,)))
    B = arrays["Bxyz"]
    J = ion.ion_data.J
    n = int(2 * J + 1)
    J_free = np.array([J_x(J), J_y(J), J_z(J)])
    zeeman = ion.ion_data.gJ * C.mu_B * np.einsum("...a,aij->...ij", B, J_free)  # [M] + (n, n)
    H0 = ion.hamiltonian  # [N] + (n, n)
    mean = np.trace(H0, axis1=-2, axis2=-1).real / n  # [N]; the Zeeman term is traceless
    if M is not None:
        H0 = H0[..., np.newaxis, :, :]
        mean = mean[..., np.newaxis]
    # Solve H minus its mean and add it back, as the Ion does (CONV-0015).
    values = np.linalg.eigvalsh(H0 + zeeman - mean[..., np.newaxis, np.newaxis] * np.eye(n))
    _log.debug(
        "energies_in_field: %s, %s; Bxyz %s",
        "one set" if ion.parameters.values.ndim == 1 else f"{ion.parameters.values.shape[0]} sets",
        "no rows" if M is None else f"{M} rows",
        read["Bxyz"],
    )
    return values + mean[..., np.newaxis]
