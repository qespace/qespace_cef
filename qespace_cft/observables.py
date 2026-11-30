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
from .ion import Ion, _level_index

__all__ = [
    "boltzmann_population",
    "thermodynamics",
    "magnetization",
    "susceptibility",
    "scattering_weights",
    "cross_section_crystal",
    "cross_section_powder",
]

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

    E: np.ndarray  # [N] + [1] + (2J+1,), meV, ascending, the Ion's (CONV-0014)
    dE: np.ndarray  # [N] + [1] + (2J+1,), E - E_0 >= 0, meV
    kT: np.ndarray  # [M] + (1,), meV, so that it broadcasts against the states
    z: np.ndarray  # [N] + [M], sum of exp(-dE/kT) >= 1
    p: np.ndarray  # [N] + [M] + (2J+1,), the populations
    M: int | None  # the rows of the conditions, None if each is one value
    conditions: dict | None = None  # the other conditions, one value or M rows each

    def rows(self, x: np.ndarray, core: int) -> np.ndarray:
        """An Ion array ``[N] + core`` as ``[N] + [1] + core`` if the call has rows M.

        ``core`` is the number of core axes; the new axis of length 1 goes before
        them, so the array broadcasts against ``[N] + [M] + ...`` (ADR-0011, rule 4).
        """
        return _with_rows(x, self.M, core)


def _with_rows(x: np.ndarray, M: int | None, core: int) -> np.ndarray:
    """x ``[N] + core`` (``core`` axes) as ``[N] + [1] + core`` if M is not None, else x."""
    return x if M is None else np.expand_dims(x, axis=-core - 1)


def _thermal(ion: Ion, temperature: ArrayLike, name: str, **conditions) -> _Thermal:
    """Check ion and conditions, compute the populations, log the call once (ADR-0009).

    ``conditions`` are further conditions ``name=(value, core)`` of the call,
    read with the temperature by the rule of ADR-0011 (one value or rows,
    all rows of one length M). A temperature of one value in a call with
    rows is repeated M times, so the populations have the axis M.
    """
    if not isinstance(ion, Ion):
        raise TypeError(f"ion must be an Ion, got {type(ion).__name__}.")
    arrays, M, read = _read_conditions(temperature=(temperature, ()), **conditions)
    T = arrays.pop("temperature")
    if np.any(T <= 0):
        raise ValueError(f"temperature must be positive, in K; got {temperature!r}.")
    if M is not None:
        T = np.broadcast_to(T, (M,))
    E = _with_rows(ion.energies, M, core=1)  # [N] + [1] + (2J+1,), ascending
    kT = C.k_B * T[..., np.newaxis]  # [M] + (1,), meV
    dE = E - E[..., :1]  # >= 0: no exponential overflows, the ground state gives 1
    weights = np.exp(-dE / kT)  # [N] + [M] + (2J+1,)
    z = weights.sum(axis=-1)
    _log.debug(
        "%s: %s, %s; %s",
        name,
        _axis_text(ion),
        "no rows" if M is None else f"{M} rows",
        ", ".join(f"{condition} {how}" for condition, how in read.items()),
    )
    return _Thermal(E, dE, kT, z, weights / z[..., np.newaxis], M, arrays)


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
    moment = thermal.rows(ion.magnetic_moment, core=2)  # [N] + [1] + (2J+1, 3)
    return np.einsum("...n,...na->...a", thermal.p, moment)


def susceptibility(ion: Ion, temperature: ArrayLike) -> NDArray[np.float64]:
    r"""The single-ion susceptibility at the Ion's field, in μB/T (draft CONV-0016).

    The isothermal, differential response :math:`\chi_{\alpha\beta} =
    \partial M_\alpha / \partial B_\beta` at the field of each Hamiltonian:

    .. math::

        \chi_{\alpha\beta} = g_J^2 \mu_B^2 \Big[ \sum_{n,m} W_{nm}\,
            \mathrm{Re}\,\langle n|\hat{J}_\alpha|m\rangle\langle m|\hat{J}_\beta|n\rangle
            - \frac{\langle J_\alpha\rangle \langle J_\beta\rangle}{k_B T} \Big],
        \qquad
        W_{nm} = \begin{cases}
            p_n / k_B T & E_m = E_n \\
            (p_n - p_m) / (E_m - E_n) & E_m \ne E_n
        \end{cases}

    with :math:`\langle J_\alpha\rangle = \sum_n p_n \langle n|\hat{J}_\alpha|n\rangle`,
    the populations of :func:`boltzmann_population`, both sums over all
    2J+1 states, and :math:`E_m = E_n` for two states of one level of
    CONV-0015. The van Vleck weight is evaluated as
    :math:`p_n (1 - e^{-(E_m - E_n)/k_B T}) / (E_m - E_n)` on the pairs
    :math:`E_m > E_n`, with ``expm1``, and mirrored. The Curie terms of
    n = m and the term in :math:`\langle J\rangle` are summed together, as
    the same sum :math:`\sum_n p_n (J_{\alpha,nn} - \langle J_\alpha\rangle)
    (J_{\beta,nn} - \langle J_\beta\rangle) / k_B T` (the populations sum to
    1), so they don't cancel at low T in a field. At B = 0,
    :math:`\langle J\rangle = 0` and this is CONV-0013's. It is dM/dB,
    not M/B. CONV-0016 is a draft: its term in :math:`\langle J\rangle` is
    still to be checked against Jensen and Mackintosh, Eq. (2.1.18).

    Along a unit vector n, ``n @ chi @ n``; the powder average
    ``np.trace(chi, axis1=-2, axis2=-1) / 3``.

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive; one value or
        M rows.

    Returns
    -------
    ndarray of float, shape [N] + [M] + (3, 3)
        :math:`\chi_{\alpha\beta}` in μB/T per ion, α the component of the
        moment and β that of the field, in the local frame (CONV-0004);
        real and symmetric. Its weights take N x M x (2J+1)^2 floats: 10^4
        Hamiltonians of Ho3+ at 10^2 temperatures, 230 MB.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If ``temperature`` is not one value or ``(M,)``, has no rows, is not
        finite, or not positive (ADR-0011, rule 5).

    Examples
    --------
    The free Ce3+ ion at zero field obeys Curie's law,
    :math:`\chi = g_J^2 \mu_B J(J+1) / 3 k_B T`, 0.1439 μB/T at 10 K:

    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([], []))
    >>> chi = cft.susceptibility(ion, 10.0)
    >>> chi.shape, round(float(chi[2, 2]), 4), float(chi[0, 1])
    ((3, 3), 0.1439, 0.0)
    """
    thermal = _thermal(ion, temperature, "susceptibility")
    W = _pair_weights(ion, thermal)  # [N] + [M] + (2J+1, 2J+1)
    products = _pair_products(ion)  # [N] + (2J+1, 2J+1, 3, 3)
    # optimize=True contracts by BLAS: 5x faster than einsum's own loop, 1.5x slower than matmul.
    chi = np.einsum("...nm,...nmab->...ab", W, thermal.rows(products, core=4), optimize=True)
    chi += _fluctuation(ion, thermal)  # [N] + [M] + (3, 3)
    return ion.ion_data.gJ**2 * C.mu_B * chi


def _pair_weights(ion: Ion, thermal: _Thermal) -> np.ndarray:
    r"""The weights :math:`W_{nm}` of CONV-0016, shape [N] + [M] + (2J+1, 2J+1), in 1/meV.

    Curie :math:`p_n / k_B T` for two states n != m of one level (CONV-0015,
    :func:`~qespace_cft.ion._level_index`); van Vleck
    :math:`(p_n - p_m) / (E_m - E_n)` for states of different levels, as
    :math:`p_n (1 - e^{-(E_m - E_n)/k_B T}) / (E_m - E_n)` on the pairs
    :math:`E_m > E_n` with ``expm1`` and mirrored, so it neither cancels near
    a degeneracy nor overflows. Zero for n = m: those Curie terms are in
    :func:`_fluctuation`.
    """
    level = _level_index(ion.energies)  # [N] + (2J+1,)
    same = level[..., :, np.newaxis] == level[..., np.newaxis, :]  # [N] + (2J+1, 2J+1)
    jumps = ion.excitation_energies  # [N] + (2J+1, 2J+1), [n, m] = E_m - E_n
    up = (jumps > 0) & ~same  # the van Vleck pairs E_m > E_n; their mirrors are E_m < E_n
    curie = same & ~np.eye(same.shape[-1], dtype=bool)
    curie, jumps, up = (thermal.rows(a, core=2) for a in (curie, jumps, up))
    kT = thermal.kT[..., np.newaxis]  # [M] + (1, 1), meV
    p_n = thermal.p[..., :, np.newaxis]  # [N] + [M] + (2J+1, 1)
    jumps_up = np.where(up, jumps, 1.0)  # > 0 where used: expm1 of a negative number
    w_up = np.where(up, p_n * -np.expm1(-jumps_up / kT) / jumps_up, 0.0)
    return np.where(curie, p_n / kT, 0.0) + w_up + np.swapaxes(w_up, -1, -2)


def _pair_products(ion: Ion) -> np.ndarray:
    r""":math:`\mathrm{Re}\,\langle n|J_\alpha|m\rangle\langle m|J_\beta|n\rangle` of CONV-0016.

    The real part of :func:`_matrix_element_products`, shape
    [N] + (2J+1, 2J+1, 3, 3).
    """
    return _matrix_element_products(ion).real


def _matrix_element_products(ion: Ion) -> np.ndarray:
    r""":math:`\langle n|J_\alpha|m\rangle\langle m|J_\beta|n\rangle`, complex.

    Shape [N] + (2J+1, 2J+1, 3, 3), the pair (n, m) first and the 3x3 matrix
    last (ADR-0011, rule 6), from ``ion.Jxyz``: for Hermitian J_β,
    :math:`\langle m|J_\beta|n\rangle = \langle n|J_\beta|m\rangle^*`. Hermitian
    in (α, β). The one product behind the scattering weights and, as its
    real part, the susceptibility.
    """
    J = ion.Jxyz  # [N] + (3, 2J+1, 2J+1), <n|J_a|m>
    return np.einsum("...anm,...bnm->...nmab", J, J.conj())


def scattering_weights(ion: Ion, temperature: ArrayLike) -> NDArray[np.complex128]:
    r"""The scattering weights of each excitation i -> f at the Ion's field (CONV-0007).

    .. math::

        S^{\alpha\beta}(\hbar\omega) = \sum_{i,f} W_{if}^{\alpha\beta}\,
            \delta(\hbar\omega - \varepsilon_{if}), \qquad
        W_{if}^{\alpha\beta} = p_i \langle i|\hat{J}_\alpha|f\rangle
            \langle f|\hat{J}_\beta|i\rangle,

    the populations :math:`p_i` of :func:`boltzmann_population`, one entry
    per ordered pair of eigenstates (i, f), elastic ones included. The
    energies are the Ion's: ``ion.excitation_energies[..., i, f]`` =
    :math:`\varepsilon_{if} = E_f - E_i` (CONV-0014), positive for neutron
    energy loss; spectra return their weights only (ADR-0012). No neutron
    factor: see :func:`cross_section_crystal` and
    :func:`cross_section_powder`. Inside a degenerate level single entries
    depend on the basis; only sums over the entries at one energy are
    meaningful (CONV-0014).

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive; one value or
        M rows.

    Returns
    -------
    ndarray of complex, shape [N] + [M] + (2J+1, 2J+1, 3, 3)
        :math:`W_{if}^{\alpha\beta}` at ``[..., i, f, α, β]``, dimensionless,
        α and β in the local frame (CONV-0004). Hermitian and positive
        semi-definite in (α, β); :math:`\sum_{i,f} \sum_\alpha
        W_{if}^{\alpha\alpha} = J(J+1)`. 18 (2J+1)^2 floats per Hamiltonian
        and temperature: 1000 of Ho3+ take 42 MB.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If ``temperature`` is not one value or ``(M,)``, has no rows, is not
        finite, or not positive (ADR-0011, rule 5).

    Examples
    --------
    The free Ce3+ ion at zero field: the sum rule J(J+1) = 35/4.

    >>> import numpy as np
    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([], []))
    >>> W = cft.scattering_weights(ion, 10.0)
    >>> W.shape, round(float(np.einsum("ifaa->", W).real), 12)
    ((6, 6, 3, 3), 8.75)
    """
    thermal = _thermal(ion, temperature, "scattering_weights")
    products = thermal.rows(_matrix_element_products(ion), core=4)
    p_i = thermal.p[..., :, np.newaxis, np.newaxis, np.newaxis]  # [N] + [M] + (2J+1, 1, 1, 1)
    return p_i * products


def _fluctuation(ion: Ion, thermal: _Thermal) -> np.ndarray:
    r"""The Curie terms n = m of CONV-0016 and its term in :math:`\langle J\rangle`, as one sum.

    .. math:: \sum_n p_n (J_{\alpha,nn} - \langle J_\alpha\rangle)
              (J_{\beta,nn} - \langle J_\beta\rangle) / k_B T
              = \sum_n p_n J_{\alpha,nn} J_{\beta,nn} / k_B T
              - \langle J_\alpha\rangle \langle J_\beta\rangle / k_B T,

    equal because the populations sum to 1; summed this way the two terms
    don't cancel deep in the ground state in a field. Shape [N] + [M] + (3, 3),
    in 1/meV; :math:`\langle J\rangle = 0` at B = 0.
    """
    diagonal = np.diagonal(ion.Jxyz, axis1=-2, axis2=-1).real  # [N] + (3, 2J+1)
    diagonal = thermal.rows(diagonal, core=2)
    mean_J = np.einsum("...n,...an->...a", thermal.p, diagonal)  # [N] + [M] + (3,)
    deviation = diagonal - mean_J[..., np.newaxis]  # [N] + [M] + (3, 2J+1)
    kT = thermal.kT[..., np.newaxis]  # [M] + (1, 1), meV
    return np.einsum("...n,...an,...bn->...ab", thermal.p, deviation, deviation) / kT


def cross_section_crystal(
    ion: Ion,
    temperature: ArrayLike,
    Qxyz: ArrayLike,
    E_incident: float,
    u2: float = 0.0,
) -> NDArray[np.float64]:
    r"""The magnetic neutron cross section of one ion in a single crystal (CONV-0007).

    As excitations, :math:`d^2\sigma/d\Omega dE = \sum_{i,f} w_{if}\,
    \delta(\hbar\omega - \varepsilon_{if})`, with the scattering weights
    :math:`W_{if}` of :func:`scattering_weights` and

    .. math::

        w_{if} = (\gamma r_0)^2 \, \sqrt{1 - \varepsilon_{if}/E_i}\,
              [\tfrac{1}{2} g_J F(|Q|)]^2 e^{-|Q|^2 \langle u^2 \rangle / 3}
              \sum_{\alpha\beta} (\delta_{\alpha\beta} - \hat{Q}_\alpha \hat{Q}_\beta)
              W_{if}^{\alpha\beta},

    :math:`k_f/k_i = \sqrt{1 - \varepsilon_{if}/E_i}` at fixed incident
    energy, F the dipole form factor (``ion.ion_data.form_factor``) and
    :math:`(\gamma r_0)^2` = ``constants.gamma_r0_sq``. The energies are the
    Ion's, ``ion.excitation_energies[..., i, f]`` (CONV-0014, ADR-0012);
    the sum of the weights in an energy window is dσ/dΩ of that window.

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive.
    Qxyz : array_like of float, shape (3,) or (M, 3)
        Condition: the momentum transfer in Å⁻¹ in the local frame of the J
        operators (CONV-0004), not zero. Rows of temperature and Qxyz are
        paired: row k of each is data point k (ADR-0011, rule 3).
    E_incident : float
        Setting: the incident neutron energy in meV, one positive value.
    u2 : float, optional
        Setting: the mean-square displacement :math:`\langle u^2 \rangle` in
        Å², one value >= 0, in the Debye-Waller factor. Default 0.

    Returns
    -------
    ndarray of float, shape [N] + [M] + (2J+1, 2J+1)
        :math:`w_{if}` at ``[..., i, f]``, in barn sr⁻¹ per ion. NaN, without
        a warning, where :math:`\varepsilon_{if} > E_i` (as v1).
        To sum the weights of an energy window, use ``np.nansum`` or a mask
        on ``ion.excitation_energies``: the NaN entries are excitations the
        neutron can't make.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        If a condition is not one value or rows, rows have different lengths
        or none, a value is not finite, a temperature not positive or a Q
        zero (ADR-0011, rule 5); if ``E_incident`` or ``u2`` is not one
        finite value, ``E_incident`` not positive or ``u2`` negative.

    Examples
    --------
    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [0.5]))
    >>> cft.cross_section_crystal(ion, [2.0, 5.0], [[1, 0, 0], [0, 0, 2]], 50.0).shape
    (2, 6, 6)
    """
    E_incident, u2 = _setting("E_incident", E_incident, "meV"), _setting("u2", u2, "A^2")
    if E_incident <= 0:
        raise ValueError(f"E_incident must be positive, in meV; got {E_incident!r}.")
    if u2 < 0:
        raise ValueError(f"u2 must be >= 0, in A^2; got {u2!r}.")
    thermal = _thermal(ion, temperature, "cross_section_crystal", Qxyz=(Qxyz, (3,)))
    Q = thermal.conditions["Qxyz"]  # (3,) or (M, 3), 1/A
    Qnorm = np.linalg.norm(Q, axis=-1)
    if np.any(Qnorm == 0):
        raise ValueError("Qxyz must not be zero: its direction sets the projector.")
    Q_hat = Q / Qnorm[..., np.newaxis]
    projector = np.eye(3) - Q_hat[..., :, np.newaxis] * Q_hat[..., np.newaxis, :]  # [M] + (3, 3)
    return _cross_section(ion, thermal, Qnorm, projector, E_incident, u2)


def cross_section_powder(
    ion: Ion,
    temperature: ArrayLike,
    Qnorm: ArrayLike,
    E_incident: float,
    u2: float = 0.0,
) -> NDArray[np.float64]:
    r"""The magnetic neutron cross section of one ion in a powder (CONV-0007).

    As :func:`cross_section_crystal`, with the projector averaged over the
    directions of Q, :math:`\langle \delta_{\alpha\beta} - \hat{Q}_\alpha
    \hat{Q}_\beta \rangle = \tfrac{2}{3} \delta_{\alpha\beta}`:

    .. math::

        w_{if} = (\gamma r_0)^2 \, \sqrt{1 - \varepsilon_{if}/E_i}\,
              [\tfrac{1}{2} g_J F(|Q|)]^2 e^{-|Q|^2 \langle u^2 \rangle / 3}
              \tfrac{2}{3} \sum_\alpha W_{if}^{\alpha\alpha}.

    Parameters
    ----------
    ion : Ion
        The ion, in its crystal field and field, with or without the axis N.
    temperature : float or array_like of float, shape (M,)
        Condition: the temperature in K, finite and positive.
    Qnorm : float or array_like of float, shape (M,)
        Condition: the length of the momentum transfer in Å⁻¹, finite and
        >= 0. Rows of temperature and Qnorm are paired (ADR-0011, rule 3).
    E_incident : float
        Setting: the incident neutron energy in meV, one positive value.
    u2 : float, optional
        Setting: the mean-square displacement in Å², one value >= 0.
        Default 0.

    Returns
    -------
    ndarray of float, shape [N] + [M] + (2J+1, 2J+1)
        :math:`w_{if}` at ``[..., i, f]``, in barn sr⁻¹ per ion, the energies
        ``ion.excitation_energies``. NaN, without a warning, where
        :math:`\varepsilon_{if} > E_i` (as v1).
        To sum the weights of an energy window, use ``np.nansum`` or a mask
        on ``ion.excitation_energies``: the NaN entries are excitations the
        neutron can't make.

    Raises
    ------
    TypeError
        If ``ion`` is not an Ion.
    ValueError
        As :func:`cross_section_crystal`, with ``Qnorm`` negative in place of
        a Q of zero.

    Examples
    --------
    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [0.5]))
    >>> cft.cross_section_powder(ion, 5.0, [0.5, 1.0, 2.0], 50.0).shape
    (3, 6, 6)
    """
    E_incident, u2 = _setting("E_incident", E_incident, "meV"), _setting("u2", u2, "A^2")
    if E_incident <= 0:
        raise ValueError(f"E_incident must be positive, in meV; got {E_incident!r}.")
    if u2 < 0:
        raise ValueError(f"u2 must be >= 0, in A^2; got {u2!r}.")
    thermal = _thermal(ion, temperature, "cross_section_powder", Qnorm=(Qnorm, ()))
    Qnorm = thermal.conditions["Qnorm"]  # () or (M,), 1/A
    if np.any(Qnorm < 0):
        raise ValueError("Qnorm must be >= 0, in 1/A.")
    return _cross_section(ion, thermal, Qnorm, 2 / 3 * np.eye(3), E_incident, u2)


def _setting(name: str, value, unit: str) -> float:
    """A setting as one finite float (ADR-0011, rule 1); ValueError for rows or non-finite."""
    array = np.asarray(value, dtype=float)
    if array.ndim != 0:
        raise ValueError(f"{name} is a setting: one value in {unit}, not rows; got {array.shape}.")
    if not np.isfinite(array):
        raise ValueError(f"{name} must be finite, in {unit}.")
    return float(array)


def _cross_section(
    ion: Ion,
    thermal: _Thermal,
    Qnorm: np.ndarray,
    projector: np.ndarray,
    E_incident: float,
    u2: float,
) -> np.ndarray:
    r"""The cross-section weights of CONV-0007 for a projector, [N] + [M] + (2J+1, 2J+1).

    ``Qnorm`` is ``()`` or ``(M,)`` in Å⁻¹, ``projector`` ``(3, 3)`` or
    ``(M, 3, 3)``, real and symmetric: contracted with the real part of the
    products of matrix elements, as the imaginary part is antisymmetric in
    (α, β). NaN where :math:`\varepsilon_{if} > E_i`.
    """
    products = thermal.rows(_pair_products(ion), core=4)  # [N] + [1] + (2J+1, 2J+1, 3, 3)
    # The leading axes broadcast: [N] + [1] of the products against [M] of the projector.
    projected = np.einsum("...ifab,...ab->...if", products, projector)  # [N] + [M] + (2J+1, 2J+1)
    p_i = thermal.p[..., :, np.newaxis]  # [N] + [M] + (2J+1, 1)
    ratio = 1 - thermal.rows(ion.excitation_energies, core=2) / E_incident
    kf_ki = np.sqrt(np.where(ratio >= 0, ratio, np.nan))  # NaN where the neutron can't lose it
    form = (ion.ion_data.gJ / 2) ** 2 * np.asarray(ion.ion_data.form_factor(Qnorm)) ** 2
    prefactor = C.gamma_r0_sq * form * np.exp(-(Qnorm**2) * u2 / 3)  # [M], barn
    return prefactor[..., np.newaxis, np.newaxis] * kf_ki * p_i * projected


def _axis_text(ion: Ion) -> str:
    """For log messages: 'no axis N' or 'N Hamiltonians'."""
    E = ion.energies
    return "no axis N" if E.ndim == 1 else f"{E.shape[0]} Hamiltonians"
