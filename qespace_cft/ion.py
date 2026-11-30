r"""The ion in its crystal field and a magnetic field (ADR-0005: v1's ``CEFion``)."""

import time

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import config
from . import constants as C
from ._logging import get_logger
from .ion_data import IonData
from .operators import J_x, J_y, J_z, StevensOperators
from .parameters import CrystalFieldParameters

__all__ = ["Ion"]

_log = get_logger(__name__)  # ADR-0009: DEBUG once per first computation


def _read_only(array: np.ndarray) -> np.ndarray:
    array.flags.writeable = False
    return array


def _checked_field(Bxyz: ArrayLike, values: np.ndarray) -> np.ndarray:
    """The field as a read-only float copy, (3,) or (N, 3), checked against the values.

    ValueError if it is not (3,) or (N, 3), has no rows, is not finite, or has
    rows while the values ``(K,)`` or ``(N, K)`` have rows too (ADR-0010).
    """
    B = np.array(Bxyz, dtype=float)
    if B.shape != (3,) and (B.ndim != 2 or B.shape[1] != 3):
        raise ValueError(f"Bxyz must be (3,) or (N, 3), in T; got shape {B.shape}.")
    if B.shape[0] == 0:
        raise ValueError("Bxyz has no rows, shape (0, 3): give (3,) or (N, 3), N >= 1.")
    if not np.all(np.isfinite(B)):
        raise ValueError("Bxyz must be finite.")
    if values.ndim == 2 and B.ndim == 2:
        raise ValueError(
            "At most one of the parameter values and the field may have rows: "
            f"values {values.shape}, Bxyz {B.shape}. Build one Ion per field."
        )
    B.flags.writeable = False
    return B


class Ion:
    r"""A rare-earth ion in its crystal field and a magnetic field (ADR-0010).

    The Hamiltonian of the ground J multiplet is

    .. math:: \mathcal{H} = \sum_{lm} B_l^m \hat{O}_l^m + g_J \mu_B \hat{\vec{J}} \cdot \vec{B},

    with the Stevens operators of CONV-0001 and the Zeeman term of
    CONV-0006 (the moment :math:`-g_J \mu_B \vec{J}`; v1 has the opposite
    sign, AUDIT P21), in the basis :math:`|J\rangle, \dots, |-J\rangle`
    of CONV-0005, in meV.

    At most one of the parameter values and the field has rows, ``(N, K)``
    or ``(N, 3)``; the rows of that one are the ``Ion``'s N Hamiltonians.
    Every array then has the axis N first, and none if neither has rows
    (ADR-0011): ``[N] + core``. Whether the axis is there follows the form
    of the input, never its length: ``(1, K)`` or ``(1, 3)`` give N = 1. A
    calculation over both several sets and several fields is one ``Ion``
    per field. The crystal-field part is built once, the Zeeman term added
    for each field.

    With the axis N the ``Ion`` gives the values and the field of every
    row, the one given once repeated, so a row reads the same whichever
    input had the rows: ``values[k]`` and ``Bxyz[k]`` are the inputs of
    row k. ``repr`` says which input had the rows.

    An ``Ion`` is immutable (ADR-0010): its inputs are checked when it is
    built; what is derived from them is computed on first access, cached
    and returned read-only.

    Parameters
    ----------
    ion_data : IonData
        The free ion.
    parameters : CrystalFieldParameters
        The crystal-field parameters, one set ``(K,)`` or N sets ``(N, K)``.
    Bxyz : array_like of float, shape (3,) or (N, 3), optional
        The field B in T, its xyz components in the local frame of the J
        operators (CONV-0004); one vector or N rows. Default ``(0, 0, 0)``.

    Attributes
    ----------
    ion_data : IonData
    parameters : CrystalFieldParameters
        As given.
    values : ndarray of float, shape (K,) or (N, K)
        The parameter values in meV of each row, read-only; ``(K,)`` without
        the axis N. If the field has the rows, the one set repeated N times,
        a view of ``parameters.values`` (no copy).
    Bxyz : ndarray of float, shape (3,) or (N, 3)
        The field in T of each row, read-only; ``(3,)`` without the axis N.
        If the values have the rows, the one field repeated N times, a view
        (no copy).
    hamiltonian : ndarray of complex, shape [N] + (2J+1, 2J+1)
        The Hamiltonians in meV, in the free-ion basis (CONV-0005).

    Raises
    ------
    TypeError
        If ``ion_data`` or ``parameters`` has the wrong type.
    ValueError
        If ``Bxyz`` is not ``(3,)`` or ``(N, 3)``, has no rows (``(0, 3)``,
        ADR-0011 rule 5), or is not finite; or if both
        the parameter values and the field have rows, also of equal length.

    Examples
    --------
    Ce3+ with ``B20`` alone has three Kramers doublets; a field splits them:

    >>> import qespace_cft as cft
    >>> p = cft.CrystalFieldParameters([(2, 0)], [1.0])
    >>> cft.Ion(cft.IonData("Ce"), p).get_degeneracies()
    [[-8.0, 2], [-2.0, 2], [10.0, 2]]
    >>> cft.Ion(cft.IonData("Ce"), p, [[0, 0, 0], [0, 0, 1]]).energies.shape
    (2, 6)
    """

    __slots__ = ("ion_data", "parameters", "values", "Bxyz", "_field", "_rows", "_axis", "_cache")

    def __init__(
        self,
        ion_data: IonData,
        parameters: CrystalFieldParameters,
        Bxyz: ArrayLike = (0.0, 0.0, 0.0),
    ):
        if not isinstance(ion_data, IonData):
            raise TypeError(f"ion_data must be an IonData, got {type(ion_data).__name__}.")
        if not isinstance(parameters, CrystalFieldParameters):
            raise TypeError(
                f"parameters must be a CrystalFieldParameters, got {type(parameters).__name__}."
            )
        B = _checked_field(Bxyz, parameters.values)
        value_rows, field_rows = parameters.values.ndim == 2, B.ndim == 2
        axis = parameters.values.shape[:1] if value_rows else B.shape[:1] if field_rows else ()
        values = parameters.values
        rows = "parameter sets" if value_rows else "fields" if field_rows else None
        # The input given once repeated along N, as a read-only view (no copy).
        Bxyz_rows = np.broadcast_to(B, axis + (3,)) if value_rows else B
        if field_rows:
            values = np.broadcast_to(values, axis + values.shape[-1:])
        object.__setattr__(self, "ion_data", ion_data)
        object.__setattr__(self, "parameters", parameters)
        object.__setattr__(self, "values", values)
        object.__setattr__(self, "Bxyz", Bxyz_rows)
        object.__setattr__(self, "_field", B)  # as given, for the Hamiltonian
        object.__setattr__(self, "_rows", rows)
        object.__setattr__(self, "_axis", axis)
        object.__setattr__(self, "_cache", {})
        _log.debug("built Ion of %s: J = %s, %s", ion_data.name, ion_data.J, _axis_text(axis, rows))

    def __setattr__(self, attribute, value):
        raise AttributeError(f"Ion is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"Ion is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        if self._axis:
            return f"Ion({self.ion_data!r}, {self._axis[0]} {self._rows})"
        return f"Ion({self.ion_data!r}, {self.parameters!r}, Bxyz={_floats(self.Bxyz)})"

    def with_field(self, Bxyz: ArrayLike) -> "Ion":
        """A new ``Ion`` of the same ``ion_data`` and ``parameters`` in the field ``Bxyz``.

        The field is checked as the constructor's (ADR-0010): ``(3,)`` or
        ``(N, 3)`` in T, finite, with rows only if the parameter values have
        none. This ``Ion`` is unchanged; the new one shares its inputs and
        the operators of ``StevensOperators``, and computes its own
        eigensystem on first access.

        Parameters
        ----------
        Bxyz : array_like of float, shape (3,) or (N, 3)
            The field B in T, in the local frame of the J operators
            (CONV-0004).

        Returns
        -------
        Ion
            Equal to ``Ion(self.ion_data, self.parameters, Bxyz)``.

        Raises
        ------
        ValueError
            As the constructor, for a bad field or rows of both values and
            field.

        Examples
        --------
        >>> import qespace_cft as cft
        >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [1.0]))
        >>> ion.with_field([[0, 0, 1], [0, 0, 2]])
        Ion(IonData('Ce'), 2 fields)
        """
        return Ion(self.ion_data, self.parameters, Bxyz)

    def _cached(self, name, build):
        if name not in self._cache:
            self._cache[name] = build()
        return self._cache[name]

    def _J_free(self) -> NDArray[np.complex128]:
        """J_x, J_y, J_z in the free-ion basis, shape (3, 2J+1, 2J+1)."""
        J = self.ion_data.J
        return self._cached("J_free", lambda: _read_only(np.array([J_x(J), J_y(J), J_z(J)])))

    @property
    def hamiltonian(self) -> NDArray[np.complex128]:
        """The Hamiltonian in meV, shape [N] + (2J+1, 2J+1), read-only (see the class)."""
        return self._cached("hamiltonian", self._build_hamiltonian)

    def _build_hamiltonian(self) -> NDArray[np.complex128]:
        J = self.ion_data.J
        dim = int(2 * J + 1)
        # The crystal-field part, once: one BLAS product of the values (K,) or (N, K)
        # with the operators of the indices, stacked once per J (StevensOperators).
        stack = (
            StevensOperators(J).stack(self.parameters.indices).reshape(-1, dim * dim)
        )  # (K, (2J+1)^2)
        values = self.parameters.values
        H_cef = values @ stack.real + 1j * (values @ stack.imag)
        H_cef = H_cef.reshape(values.shape[:-1] + (dim, dim))
        # The Zeeman term +gJ muB J.B (CONV-0006), for each field; one of the two has rows.
        zeeman = (
            self.ion_data.gJ * C.mu_B * np.einsum("...a,aij->...ij", self._field, self._J_free())
        )
        return _read_only(H_cef + zeeman)

    # --- the eigensystem, computed on first access -----------------------------

    def _eigensystem(self) -> tuple[np.ndarray, np.ndarray]:
        """(energies, eigenvectors), one batched eigh, cached."""
        return self._cached("eigensystem", self._solve)

    def _solve(self) -> tuple[np.ndarray, np.ndarray]:
        H = self.hamiltonian
        dim = H.shape[-1]
        # Solve H minus its mean and add the mean back: the eigensolver's error
        # scales with the spread of the energies, not with a shift (CONV-0015).
        start = time.perf_counter()
        mean = np.trace(H, axis1=-2, axis2=-1).real / dim
        values, vectors = np.linalg.eigh(H - mean[..., np.newaxis, np.newaxis] * np.eye(dim))
        _log.debug(
            "solved %s, size %d, in %.3g s",
            _axis_text(self._axis, "Hamiltonians"),
            dim,
            time.perf_counter() - start,
        )
        return _read_only(values + mean[..., np.newaxis]), _read_only(vectors)

    @property
    def energies(self) -> NDArray[np.float64]:
        """The eigenvalues of ``hamiltonian`` in meV, ascending, shape [N] + (2J+1,), read-only.

        Not shifted (CONV-0014): with ``B00 = 0`` they average to zero, the
        centre of gravity of the J multiplet, in every field.
        """
        return self._eigensystem()[0]

    @property
    def eigenvectors(self) -> NDArray[np.complex128]:
        """The eigenvectors as columns, shape [N] + (2J+1, 2J+1), read-only.

        ``eigenvectors[..., m, n] = <m|n>`` (CONV-0002, ADR-0007): m the
        free-ion basis of CONV-0005, n the eigenstate of ``energies[..., n]``;
        ``H U = U D``. Inside a degenerate level the basis is whatever the
        eigensolver returns.
        """
        return self._eigensystem()[1]

    @property
    def excitation_energies(self) -> NDArray[np.float64]:
        """The excitation energies in meV, shape [N] + (2J+1, 2J+1), read-only.

        ``excitation_energies[..., i, f] = E_f - E_i`` (CONV-0014), from
        eigenstate i to eigenstate f; positive is neutron energy loss.
        """

        def build():
            E = self.energies
            return _read_only(E[..., np.newaxis, :] - E[..., :, np.newaxis])

        return self._cached("excitation_energies", build)

    @property
    def Jxyz(self) -> NDArray[np.complex128]:
        r"""J in the eigenbasis, shape [N] + (3, 2J+1, 2J+1), read-only.

        ``Jxyz[..., a, i, f] = <i|J_a|f>``, :math:`U^\dagger J_a U` (CONV-0002),
        a = x, y, z in the local frame. Built only when read.
        """

        def build():
            U = self.eigenvectors[..., np.newaxis, :, :]  # [N] + (1, 2J+1, 2J+1)
            U_dagger = np.conj(np.swapaxes(U, -1, -2))
            Jxyz = _read_only(U_dagger @ (self._J_free() @ U))  # [N] + (3, 2J+1, 2J+1)
            _log.debug("built Jxyz of shape %s: %.3g MB", Jxyz.shape, Jxyz.nbytes / 1e6)
            return Jxyz

        return self._cached("Jxyz", build)

    # --- moments and levels --------------------------------------------------

    @property
    def magnetic_moment(self) -> NDArray[np.float64]:
        r"""The magnetic moment of each eigenstate in μB, shape [N] + (2J+1, 3), read-only.

        :math:`\vec{\mu}_n = -g_J \langle n|\hat{\vec{J}}|n\rangle` (CONV-0006),
        xyz in the local frame. Inside a degenerate level the moments of
        single states depend on the basis; their sum over the level does not.
        """

        def build():
            diagonal = np.diagonal(self.Jxyz, axis1=-2, axis2=-1).real  # [N] + (3, 2J+1)
            return _read_only(-self.ion_data.gJ * np.swapaxes(diagonal, -1, -2))

        return self._cached("magnetic_moment", build)

    @property
    def basis_labels(self) -> tuple[str, ...]:
        """The kets of the free-ion basis of CONV-0005, e.g. ``('|5/2>', ..., '|-5/2>')``."""
        J = self.ion_data.J
        m_values = [J - i for i in range(int(2 * J + 1))]
        if J % 1 == 0:
            return tuple(f"|{int(m)}>" for m in m_values)
        return tuple(f"|{int(2 * m)}/2>" for m in m_values)

    def _one(self, index) -> tuple:
        """The position along the axis N: () without the axis, (index,) with it (ADR-0011, rule 4)."""
        if self._axis == ():
            if index is not None:
                raise ValueError(
                    "The Ion has no axis N (no rows of values or field): index must be None."
                )
            return ()
        n = self._axis[0]
        if (
            index is None
            or isinstance(index, bool)
            or not isinstance(index, (int, np.integer))
            or not 0 <= index < n
        ):
            raise ValueError(
                f"The Ion has an axis N of {n}: index must be an integer 0 ... {n - 1}, got {index!r}."
            )
        return (int(index),)

    def get_degeneracies(self, index: int | None = None) -> list[list]:
        """The levels of CONV-0015 of one Hamiltonian and their degeneracies.

        The ``energies`` are grouped into levels with the tolerance
        ``rtol * max(max E - min E, E_floor)`` from :mod:`qespace_cft.config`,
        read at call time.

        Parameters
        ----------
        index : int, optional
            The position along the axis N, 0 ... N-1, required whenever the
            Ion has that axis, also for N = 1; ``None`` (default) without it
            (ADR-0011, rule 4; ADR-0013).

        Returns
        -------
        list of [float, int]
            ``[energy, degeneracy]`` for each level, ascending: the mean of the
            level's energies in meV (CONV-0014) and the number of its states.

        Raises
        ------
        ValueError
            If ``index`` is missing with the axis N, given without it, or out
            of range.
        """
        E = self.energies[self._one(index)]
        return [[float(np.mean(E[s])), s.stop - s.start] for s in _levels(E)]

    # --- the level scheme as text ---------------------------------------------

    def summary(
        self, index: int | None = None, show_eigenvectors: bool = True, precision: int = 3
    ) -> str:
        """The level scheme of one Hamiltonian as text: its inputs, levels, degeneracies, states.

        First the values of the row, with their indices, and its field: the
        same text whichever input had the rows (``repr`` says which). The
        levels are measured from the ground state, whose energy
        ``energies[0]`` is in the first line (CONV-0014), and grouped by
        CONV-0015. Under each level its states are printed in the canonical
        basis of CONV-0011, in the free-ion kets, leaving out coefficients
        smaller than ``10**-precision`` (one at the cutoff is kept):

        1. J_z is diagonalised inside the level, states ordered by <J_z>
           ascending; where J_z is degenerate there (within
           ``config.rtol * J``), J_x and then J_y inside that subspace.
        2. Half-integer J, zero field and no parameter of odd rank (a
           Hamiltonian even under time reversal): each state with <J_z> < 0
           gets the phase that makes its largest component real and positive,
           and its partner is its time reverse, Θ|m> = (-1)^(J-m) |-m>
           followed by complex conjugation.
        3. Otherwise each state gets that phase on its own.

        Every printed state lies inside its level; ``eigenvectors`` are not
        changed.

        Parameters
        ----------
        index : int, optional
            The position along the axis N, 0 ... N-1, required whenever the
            Ion has that axis; ``None`` (default) without it.
        show_eigenvectors : bool, optional
            If True (default), list the states under each level.
        precision : int, optional
            Decimals of the energies (meV) and of the coefficients. Default 3.

        Returns
        -------
        str
            One block per level, e.g. ``'E(1) =\\t6.000 meV\\t 2-fold
            degenerate'`` followed by its states.

        Raises
        ------
        ValueError
            If ``index`` is missing with the axis N, given without it, or out
            of range.

        Warnings
        --------
        Where J_z, J_x and J_y are all degenerate inside a level (no J matrix
        element splits it, e.g. the non-magnetic doublet of a cubic field),
        rule 1 does not fix the basis, and the printed states there remain
        an arbitrary basis of the level.
        """
        point = self._one(index)
        J = self.ion_data.J
        values, field = self.values[point], self.Bxyz[point]
        odd_rank = any(
            rank % 2 == 1 and values[k] != 0 for k, (rank, _) in enumerate(self.parameters.indices)
        )
        kramers = J % 1 == 0.5 and not np.any(field) and not odd_rank
        cutoff = 10.0**-precision * (1 - config.rtol)
        E = self.energies[point]
        U = self.eigenvectors[point]
        inputs = ", ".join(
            f"{index}: {float(v)!r}" for index, v in zip(self.parameters.indices, values)
        )
        lines = [
            f"Parameter values in meV: {inputs or 'none'}\n"
            f"Field in T: {_floats(field)}\n"
            f"Energy levels{' and eigenvectors' if show_eigenvectors else ''}, energies above the "
            f"ground state (E_0 = {E[0]:.{precision}f} meV):"
        ]
        for level, states in enumerate(_levels(E)):
            degeneracy = states.stop - states.start
            block = [
                f"E({level:d}) =\t{E[states.start] - E[0]:.{precision}f} meV\t"
                f"{degeneracy:2d}-fold degenerate"
            ]
            if show_eigenvectors:
                rows = U[:, states].T  # the level's kets as rows
                for ket in _canonical_basis(rows, J, kramers):
                    components = [
                        f"({_rounded(c, precision):.{precision}f}){label}"
                        for c, label in zip(ket, self.basis_labels)
                        if np.abs(c) >= cutoff
                    ]
                    block.append(f"ev_{level}: " + " + ".join(components))
            lines.append("\n".join(block))
        return "\n\n".join(lines) + "\n"


def _time_reversal(v: np.ndarray) -> np.ndarray:
    """Θ|m> = (-1)^(J-m) |-m>, then complex conjugation (CONV-0011); v in |J>, ..., |-J>."""
    return ((-1.0) ** np.arange(len(v)) * v.conj())[::-1]


def _fix_phase(v: np.ndarray) -> np.ndarray:
    """v times the phase that makes its largest component real and positive.

    Components equal to the largest within ``config.rtol`` count as largest,
    and the first in basis order is used, so rounding cannot switch them.
    """
    size = np.abs(v)
    k = int(np.flatnonzero(size >= size.max() * (1 - config.rtol))[0])
    return v * (size[k] / v[k])


def _diagonalise_inside(states: np.ndarray, operators: list, tolerance: float) -> np.ndarray:
    """Diagonalise operators[0] in the span of the rows of states, ascending; recurse
    with the next operator where its eigenvalues agree within tolerance (CONV-0011, rule 1)."""
    if len(states) == 1 or not operators:
        return states
    values, U = np.linalg.eigh(states.conj() @ operators[0] @ states.T)
    states = U.T @ states  # row mu = sum_k U[k, mu] states[k]
    bounds = [0, *(np.flatnonzero(np.diff(values) > tolerance) + 1).tolist(), len(values)]
    return np.vstack(
        [
            _diagonalise_inside(states[start:stop], operators[1:], tolerance)
            for start, stop in zip(bounds[:-1], bounds[1:])
        ]
    )


def _canonical_basis(states: np.ndarray, J: float, kramers: bool) -> np.ndarray:
    """The basis of CONV-0011 for one level, rows in the free-ion basis, from any
    orthonormal basis of it; Kramers pairs by time reversal if ``kramers``."""
    states = _diagonalise_inside(states, [J_z(J), J_x(J), J_y(J)], config.rtol * J)
    if not kramers:
        return np.array([_fix_phase(v) for v in states])
    # The order is antisymmetric under time reversal, which flips J: the
    # partner of state i (<J_z> < 0) is state d - 1 - i.
    d = len(states)
    for i in range(d // 2):
        states[i] = _fix_phase(states[i])
        states[d - 1 - i] = _time_reversal(states[i])
    return states


def _rounded(c: complex, precision: int) -> complex:
    """c rounded to its printed decimals, without -0: equal states print the same text."""
    return complex(round(c.real, precision) + 0.0, round(c.imag, precision) + 0.0)


def _floats(array) -> str:
    """(x, y, z) of plain float reprs, no numpy scalar reprs (CLAUDE.md 5.7.3)."""
    return "(" + ", ".join(repr(float(x)) for x in array) + ")"


def _axis_text(axis: tuple, what: str = "Hamiltonians") -> str:
    """For log messages: 'one Hamiltonian' without the axis N, else 'N <what>'."""
    return "one Hamiltonian" if axis == () else f"{axis[0]} {what}"


def _level_index(energies: np.ndarray) -> np.ndarray:
    """The level of each state by CONV-0015, ints 0, 1, ... of shape [N] + (2J+1,).

    For ascending energies ``[N] + (2J+1,)`` of each Hamiltonian, a new level
    starts where the gap to the state below exceeds
    ``config.rtol * max(E_max - E_min, config.E_floor)``, read at call time.
    """
    E = np.asarray(energies, dtype=float)
    tolerance = config.rtol * np.maximum(E[..., -1] - E[..., 0], config.E_floor)  # [N]
    starts = np.diff(E, axis=-1) > tolerance[..., np.newaxis]  # [N] + (2J,)
    first = np.zeros(starts.shape[:-1] + (1,), dtype=np.int64)
    return np.concatenate([first, np.cumsum(starts, axis=-1, dtype=np.int64)], axis=-1)


def _levels(energies: np.ndarray) -> list[slice]:
    """The levels of CONV-0015 as slices of the ascending energies of one Hamiltonian."""
    level = _level_index(energies)
    bounds = [0, *(np.flatnonzero(np.diff(level)) + 1).tolist(), level.size]
    return [slice(start, stop) for start, stop in zip(bounds[:-1], bounds[1:])]
