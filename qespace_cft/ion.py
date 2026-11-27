r"""The ion in its crystal field and a magnetic field (ADR-0005: v1's ``CEFion``)."""

import time

import numpy as np
from numpy.typing import NDArray

from . import config
from ._logging import get_logger
from .ion_data import IonData
from .operators import J_x, J_y, J_z, StevensOperators
from .parameters import CrystalFieldParameters

__all__ = ["Ion"]

_log = get_logger(__name__)  # ADR-0009: DEBUG once per first computation


def _read_only(array: np.ndarray) -> np.ndarray:
    array.flags.writeable = False
    return array


class Ion:
    r"""A rare-earth ion in its crystal field, at zero field, for one or N parameter sets.

    The Hamiltonian of the ground J multiplet is

    .. math:: \mathcal{H} = \sum_{lm} B_l^m \hat{O}_l^m,

    with the Stevens operators of CONV-0001, in the basis
    :math:`|J\rangle, \dots, |-J\rangle` of CONV-0005, in meV. The field
    is not part of the ``Ion``: it is a condition of the observables that
    depend on it (ADR-0010, ADR-0012).

    Every array has the set axis N first if the parameter values were
    ``(N, K)``, and none if they were ``(K,)``, then its core axes
    (ADR-0011): ``[N] + core``.

    An ``Ion`` is immutable (ADR-0010): its inputs are checked when it is
    built; what is derived from them is computed on first access, cached
    and returned read-only.

    Parameters
    ----------
    ion_data : IonData
        The free ion.
    parameters : CrystalFieldParameters
        The crystal-field parameters, one set or N sets.

    Attributes
    ----------
    ion_data : IonData
    parameters : CrystalFieldParameters
    hamiltonian : ndarray of complex, shape [N] + (2J+1, 2J+1)
        The Hamiltonian in meV, in the free-ion basis (CONV-0005).

    Raises
    ------
    TypeError
        If ``ion_data`` or ``parameters`` has the wrong type.

    Examples
    --------
    Ce3+ with ``B20`` alone has three Kramers doublets:

    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [1.0]))
    >>> ion.hamiltonian.shape, ion.get_degeneracies()
    ((6, 6), [[-8.0, 2], [-2.0, 2], [10.0, 2]])
    """

    __slots__ = ("ion_data", "parameters", "_cache")

    def __init__(self, ion_data: IonData, parameters: CrystalFieldParameters):
        if not isinstance(ion_data, IonData):
            raise TypeError(f"ion_data must be an IonData, got {type(ion_data).__name__}.")
        if not isinstance(parameters, CrystalFieldParameters):
            raise TypeError(
                f"parameters must be a CrystalFieldParameters, got {type(parameters).__name__}."
            )
        object.__setattr__(self, "ion_data", ion_data)
        object.__setattr__(self, "parameters", parameters)
        object.__setattr__(self, "_cache", {})
        _log.debug("built Ion of %s: J = %s, %s", ion_data.name, ion_data.J, _sets_text(self._sets))

    @property
    def _sets(self) -> tuple[int, ...]:
        """The set axis: (N,) for values (N, K), () for values (K,)."""
        return self.parameters.values.shape[:-1]

    def __setattr__(self, attribute, value):
        raise AttributeError(f"Ion is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"Ion is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        return f"Ion({self.ion_data!r}, {self.parameters!r})"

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
        n = int(2 * J + 1)
        # One product for all sets: H[..., i, j] = sum_k values[..., k] O_k[i, j], the
        # operators cached per J and (l, m) and stacked per indices.
        stack = StevensOperators(J).stack(self.parameters.indices).reshape(-1, n * n)  # (K, n^2)
        values = self.parameters.values
        # einsum without BLAS sums over k in order, as the loop over indices did, so the
        # result is the same to the last bit; a BLAS product is not (its sums are reordered).
        real = np.einsum("...k,kx->...x", values, stack.real)
        imag = np.einsum("...k,kx->...x", values, stack.imag)
        H = real + 1j * imag  # [N] + (n^2,)
        return _read_only(np.ascontiguousarray(H).reshape(self._sets + (n, n)))

    # --- the eigensystem, computed on first access -----------------------------

    def _eigensystem(self) -> tuple[np.ndarray, np.ndarray]:
        """(energies, eigenvectors), one batched eigh, cached."""
        return self._cached("eigensystem", self._solve)

    def _solve(self) -> tuple[np.ndarray, np.ndarray]:
        H = self.hamiltonian
        n = H.shape[-1]
        # Solve H minus its mean and add the mean back: the eigensolver's error
        # scales with the spread of the energies, not with a shift (CONV-0015).
        start = time.perf_counter()
        mean = np.trace(H, axis1=-2, axis2=-1).real / n
        values, vectors = np.linalg.eigh(H - mean[..., np.newaxis, np.newaxis] * np.eye(n))
        _log.debug(
            "solved the Hamiltonians of %s, size %d, in %.3g s",
            _sets_text(self._sets),
            n,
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

    def _one_set(self, set_index) -> tuple:
        """The index of one set into the arrays: () without a set axis, (set_index,) with one."""
        if self._sets == ():
            if set_index is not None:
                raise ValueError(
                    "The parameters are one set (values (K,)): set_index must be None."
                )
            return ()
        n = self._sets[0]
        if (
            set_index is None
            or isinstance(set_index, bool)
            or not isinstance(set_index, (int, np.integer))
            or not 0 <= set_index < n
        ):
            raise ValueError(
                f"With {n} parameter sets, set_index must be an integer 0 ... {n - 1}, got {set_index!r}."
            )
        return (int(set_index),)

    def get_degeneracies(self, set_index: int | None = None) -> list[list]:
        """The levels of CONV-0015 of one set and their degeneracies.

        The ``energies`` are grouped into levels with the tolerance
        ``rtol * max(max E - min E, E_floor)`` from :mod:`qespace_cft.config`,
        read at call time.

        Parameters
        ----------
        set_index : int, optional
            The set, 0 ... N-1, when the parameters hold N sets; ``None``
            (default) when they hold one, without a set axis (ADR-0012).

        Returns
        -------
        list of [float, int]
            ``[energy, degeneracy]`` for each level, ascending: the mean of the
            level's energies in meV (CONV-0014) and the number of its states.

        Raises
        ------
        ValueError
            If ``set_index`` is missing with N sets, given without a set
            axis, or out of range.
        """
        E = self.energies[self._one_set(set_index)]
        return [[float(np.mean(E[s])), s.stop - s.start] for s in _levels(E)]

    # --- the level scheme as text ---------------------------------------------

    def summary(
        self, set_index: int | None = None, show_eigenvectors: bool = True, precision: int = 3
    ) -> str:
        """The level scheme of one set as text: levels, degeneracies, states.

        The levels are measured from the ground state, whose energy
        ``energies[0]`` is in the first line (CONV-0014), and grouped by
        CONV-0015. Under each level its states are printed in the canonical
        basis of CONV-0011, in the free-ion kets, leaving out coefficients
        smaller than ``10**-precision`` (one at the cutoff is kept):

        1. J_z is diagonalised inside the level, states ordered by <J_z>
           ascending; where J_z is degenerate there (within
           ``config.rtol * J``), J_x and then J_y inside that subspace.
        2. Half-integer J and no parameter of odd rank (a Hamiltonian even
           under time reversal; the Ion is at zero field): each state with <J_z> < 0
           gets the phase that makes its largest component real and positive,
           and its partner is its time reverse, Θ|m> = (-1)^(J-m) |-m>
           followed by complex conjugation.
        3. Otherwise each state gets that phase on its own.

        Every printed state lies inside its level; ``eigenvectors`` are not
        changed.

        Parameters
        ----------
        set_index : int, optional
            The set, 0 ... N-1, when the parameters hold N sets; ``None``
            (default) when they hold one (ADR-0012).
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
            If ``set_index`` is missing with N sets, given without a set
            axis, or out of range.

        Warnings
        --------
        Where J_z, J_x and J_y are all degenerate inside a level (no J matrix
        element splits it, e.g. the non-magnetic doublet of a cubic field),
        rule 1 does not fix the basis, and the printed states there remain
        an arbitrary basis of the level.
        """
        point = self._one_set(set_index)
        J = self.ion_data.J
        values = self.parameters.values[point]  # (K,), this set
        odd_rank = any(
            rank % 2 == 1 and values[k] != 0 for k, (rank, _) in enumerate(self.parameters.indices)
        )
        kramers = J % 1 == 0.5 and not odd_rank
        cutoff = 10.0**-precision * (1 - config.rtol)
        E = self.energies[point]
        U = self.eigenvectors[point]
        lines = [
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
                        f"({c:.{precision}f}){label}"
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


def _sets_text(sets: tuple) -> str:
    """'one set' for no set axis, 'N sets' for a set axis of N (for log messages)."""
    return "one set" if sets == () else f"{sets[0]} sets"


def _levels(energies: np.ndarray) -> list[slice]:
    """The levels of CONV-0015 as slices of the ascending energies of one point."""
    E = np.asarray(energies, dtype=float)
    tolerance = config.rtol * max(float(E[-1] - E[0]), config.E_floor)
    bounds = [0, *(np.flatnonzero(np.diff(E) > tolerance) + 1).tolist(), E.size]
    return [slice(start, stop) for start, stop in zip(bounds[:-1], bounds[1:])]
