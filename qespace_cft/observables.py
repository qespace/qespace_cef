r"""Observables of qespace_cft: functions of an ``Ion`` and the conditions of a data point.

Every observable takes the ``Ion`` first, then its conditions (temperature,
Q), then its settings (ADR-0011, ADR-0012); the field is the Ion's
(ADR-0010). A condition is one value or rows, ``(M,)`` or ``(M, 3)``; all
rows of one call have the same M, row k of each belonging to data point k.
The result is ``[N] + [M] + core``: the Ion's axis N if it has one, the row
axis M if any condition was given as rows, then the core axes. N and M are
never paired, so a result holds N x M cores: its memory grows with both.
"""

from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import constants as C
from ._logging import get_logger
from .ion import Ion

__all__ = ["boltzmann_population", "thermodynamics", "magnetization"]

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
        isn't 3, no rows (length 0), non-finite values, or rows of different
        lengths (ADR-0011, rule 5).
    """
    arrays, lengths = {}, {}
    for name, (value, core) in conditions.items():
        array = np.asarray(value, dtype=float)
        if array.shape == core:
            pass
        elif array.ndim == len(core) + 1 and array.shape[1:] == core:
            if array.shape[0] == 0:
                raise ValueError(f"{name} has no rows, shape {array.shape}: give at least one.")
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


def boltzmann_population(ion: Ion, temperature: ArrayLike) -> NDArray[np.float64]:
    r"""The thermal population of each eigenstate of the ion.

    .. math:: p_n = \frac{1}{Z} e^{-(E_n - E_0)/k_B T}, \qquad Z = \sum_n e^{-(E_n - E_0)/k_B T},

    the sum over all 2J+1 states, each degenerate state separately; the
    energies :math:`E_n` are the Ion's (CONV-0014), :math:`E_0` the lowest,
    which leaves :math:`p_n` unchanged and keeps the exponentials finite.

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive; one value or
        M rows.

    Returns
    -------
    ndarray of float, shape [N] + [M] + (2J+1,)
        The population of each state, in the order of ``ion.energies``;
        it sums to 1 along the last axis. N x M x (2J+1) floats: 10^4
        Hamiltonians at 10^3 temperatures of Ho3+ take 1.4 GB.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If ``temperature`` is not one value or ``(M,)``, has no rows
        (``(0,)``), is not finite, or not positive (ADR-0011, rule 5).

    Examples
    --------
    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [1.0]))
    >>> p = cft.boltzmann_population(ion, [2.0, 300.0])
    >>> p.shape, p.sum(axis=-1).round(12).tolist()
    ((2, 6), [1.0, 1.0])
    """
    thermal = _thermal(ion, temperature, "boltzmann_population")
    return thermal.p


class _Thermal(NamedTuple):
    """What every thermal observable needs, for one call (private)."""

    E: np.ndarray  # [N] + [1] + (n,), meV, ascending, the Ion's (CONV-0014)
    dE: np.ndarray  # [N] + [1] + (n,), E - E_0 >= 0, meV
    kT: np.ndarray  # [M] + (1,), meV, so that it broadcasts against the states
    z: np.ndarray  # [N] + [M], sum of exp(-dE/kT) >= 1
    p: np.ndarray  # [N] + [M] + (n,), the populations
    M: int | None  # the rows of temperature, None for one value


def _thermal(ion: Ion, temperature: ArrayLike, name: str) -> _Thermal:
    """Check ion and temperature, compute the populations, log the call once (ADR-0009)."""
    if not isinstance(ion, Ion):
        raise TypeError(f"ion must be an Ion, got {type(ion).__name__}.")
    arrays, M, read = _read_conditions(temperature=(temperature, ()))
    T = arrays["temperature"]
    if np.any(T <= 0):
        raise ValueError(f"temperature must be positive, in K; got {temperature!r}.")
    E = ion.energies  # [N] + (n,), ascending
    if M is not None:
        E = E[..., np.newaxis, :]  # [N] + (1, n)
    kT = C.k_B * T[..., np.newaxis]  # [M] + (1,), meV
    dE = E - E[..., :1]  # >= 0: no exponential overflows, the ground state gives 1
    weights = np.exp(-dE / kT)  # [N] + [M] + (n,)
    z = weights.sum(axis=-1)
    _log.debug(
        "%s: %s, %s; temperature %s",
        name,
        _axis_text(ion),
        "no rows" if M is None else f"{M} rows",
        read["temperature"],
    )
    return _Thermal(E, dE, kT, z, weights / z[..., np.newaxis], M)


class _Thermodynamics(NamedTuple):
    """The result of ``thermodynamics``: five arrays of shape [N] + [M], per ion."""

    partition_function: np.ndarray
    internal_energy: np.ndarray
    free_energy: np.ndarray
    entropy: np.ndarray
    heat_capacity: np.ndarray


_Thermodynamics.__name__ = _Thermodynamics.__qualname__ = "Thermodynamics"


def thermodynamics(ion: Ion, temperature: ArrayLike) -> _Thermodynamics:
    r"""The thermodynamics of one ion at the Ion's field, as a named tuple (ADR-0012).

    With the energies :math:`E_n` of the Ion (CONV-0014), :math:`E_0` the
    lowest, and :math:`k_B T` in meV:

    .. math::

        Z = \sum_n e^{-E_n/k_B T}, \quad
        U = \sum_n p_n E_n, \quad
        F = -k_B T \ln Z, \quad
        S = \frac{U - F}{k_B T}, \quad
        C = \frac{\sum_n p_n (E_n - U)^2}{(k_B T)^2},

    :math:`p_n` the populations of :func:`boltzmann_population`. They are
    computed from the energies above the ground state,
    :math:`z = \sum_n e^{-(E_n - E_0)/k_B T} \ge 1`, as
    :math:`\ln Z = -E_0/k_B T + \ln z`, so U, F, S and C stay finite at
    any temperature. U and F are measured from the zero of CONV-0014 and
    move with ``B00``; S and C do not depend on it. C is the magnetic heat
    capacity at constant field.

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive; one value or
        M rows.

    Returns
    -------
    Thermodynamics
        A named tuple of five arrays of shape [N] + [M] (core ``()``), per
        ion, in the units of CONV-0003:

        - ``partition_function``: Z, dimensionless. ``exp(-E_0/k_B T) z``
          leaves the float range for a large spread at low T, ``inf`` (or 0,
          for ``E_0 > 0``); the other four never do.
        - ``internal_energy``: U in meV.
        - ``free_energy``: F in meV.
        - ``entropy``: S in k_B.
        - ``heat_capacity``: C in k_B.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If ``temperature`` is not one value or ``(M,)``, has no rows, is not
        finite, or not positive (ADR-0011, rule 5).

    Examples
    --------
    The free Ce3+ ion, six states at zero field: S = ln 6.

    >>> import numpy as np
    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([], []))
    >>> t = cft.thermodynamics(ion, [2.0, 300.0])
    >>> t.entropy.shape, bool(np.allclose(t.entropy, np.log(6)))
    ((2,), True)
    """
    thermal = _thermal(ion, temperature, "thermodynamics")
    E0, dE, kT, z, p = thermal.E[..., 0], thermal.dE, thermal.kT, thermal.z, thermal.p
    kT = kT[..., 0]  # [M]
    mean = np.sum(p * dE, axis=-1)  # U - E_0, [N] + [M]
    variance = np.sum(p * (dE - mean[..., np.newaxis]) ** 2, axis=-1)  # about the mean
    ln_z = np.log(z)
    with np.errstate(over="ignore", under="ignore"):
        Z = z * np.exp(-E0 / kT)  # may leave the float range; U, F, S and C don't use it
    return _Thermodynamics(
        partition_function=Z,
        internal_energy=E0 + mean,
        free_energy=E0 - kT * ln_z,
        entropy=mean / kT + ln_z,
        heat_capacity=variance / kT**2,
    )


def magnetization(ion: Ion, temperature: ArrayLike) -> NDArray[np.float64]:
    r"""The thermal moment of one ion at the Ion's field, in μB (CONV-0006).

    .. math:: \vec{M} = \sum_n p_n \vec{\mu}_n = -g_J \sum_n p_n \langle n|\hat{\vec{J}}|n\rangle,

    the moments of ``ion.magnetic_moment`` weighted by the populations of
    :func:`boltzmann_population`. States of one level have one population,
    so the sum doesn't depend on the basis inside a level. Along the field
    for a free ion; xyz in the local frame of the J operators (CONV-0004).
    The thermodynamic identity :math:`\mu_B \vec{M} = -\partial F/\partial \vec{B}`
    holds, F of :func:`thermodynamics` in meV.

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive; one value or
        M rows.

    Returns
    -------
    ndarray of float, shape [N] + [M] + (3,)
        :math:`(M_x, M_y, M_z)` in μB per ion.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If ``temperature`` is not one value or ``(M,)``, has no rows, is not
        finite, or not positive (ADR-0011, rule 5).

    Examples
    --------
    The free Ce3+ ion in a large field along z, at 1 K: the moment along
    the field, close to gJ J = 15/7 μB.

    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([], []), (0, 0, 50))
    >>> cft.magnetization(ion, 1.0).round(6).tolist()
    [0.0, 0.0, 2.142857]
    """
    thermal = _thermal(ion, temperature, "magnetization")
    moment = ion.magnetic_moment  # [N] + (n, 3)
    if thermal.M is not None:
        moment = moment[..., np.newaxis, :, :]  # [N] + (1, n, 3)
    return np.einsum("...n,...na->...a", thermal.p, moment)


def _axis_text(ion: Ion) -> str:
    """For log messages: 'no axis N' or 'N Hamiltonians'."""
    E = ion.energies
    return "no axis N" if E.ndim == 1 else f"{E.shape[0]} Hamiltonians"
