r"""The ion in its crystal field and a magnetic field (ADR-0005: v1's ``CEFion``)."""

import time

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import config
from . import constants as C
from ._logging import get_logger
from .ion_data import IonData
from .operators import J_x, J_y, J_z, stevens_operator
from .parameters import CrystalFieldParameters

__all__ = ["Ion"]

_log = get_logger(__name__)  # ADR-0009: DEBUG once per first computation


def _read_only(array: np.ndarray) -> np.ndarray:
    array.flags.writeable = False
    return array


class Ion:
    r"""A rare-earth ion in its crystal field and a magnetic field, for any loop shape.

    The Hamiltonian of the ground J multiplet is

    .. math:: \mathcal{H} = \sum_{lm} B_l^m \hat{O}_l^m + g_J \mu_B \hat{\vec{J}} \cdot \vec{B},

    with the Stevens operators of CONV-0001 and the Zeeman term of
    CONV-0006 (the moment :math:`-g_J \mu_B \vec{J}`; v1 has the opposite
    sign, AUDIT P21), in the basis :math:`|J\rangle, \dots, |-J\rangle` of
    CONV-0005, in meV. The parameters and the field broadcast to the loop
    shape ``shape`` (ADR-0007): one Hamiltonian per point.

    An ``Ion`` is immutable (ADR-0005): its inputs are checked when it is
    built; what is derived from them is computed on first access, cached
    and returned read-only.

    Parameters
    ----------
    ion_data : IonData
        The free ion.
    parameters : CrystalFieldParameters
        The crystal-field parameters, of loop shape S_p.
    Bxyz : array_like of float, shape S_f + (3,), optional
        The field B in T, its xyz components in the local frame of the J
        operators (CONV-0004). Default ``(0, 0, 0)``.

    Attributes
    ----------
    ion_data : IonData
    parameters : CrystalFieldParameters
    Bxyz : ndarray, shape S_f + (3,)
        Read-only copy of the field, in T.
    shape : tuple of int
        The loop shape S, the broadcast of S_p and S_f.
    hamiltonian : ndarray of complex, shape S + (2J+1, 2J+1)
        The Hamiltonian in meV, in the free-ion basis (CONV-0005).

    Raises
    ------
    TypeError
        If ``ion_data`` or ``parameters`` has the wrong type.
    ValueError
        If ``Bxyz`` is not finite with 3 components on its last axis, or
        its loop shape doesn't broadcast with the parameters'.

    Examples
    --------
    Ce3+ with ``B20`` alone has three Kramers doublets:

    >>> import qespace_cft as cft
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters([(2, 0)], [1.0]))
    >>> ion.shape, ion.hamiltonian.shape
    ((), (6, 6))
    """

    __slots__ = ("ion_data", "parameters", "Bxyz", "shape", "_cache")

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
        B = np.array(Bxyz, dtype=float)
        if B.ndim == 0 or B.shape[-1] != 3 or not np.all(np.isfinite(B)):
            raise ValueError(
                f"Bxyz must be finite with 3 components on its last axis, in T; got shape {B.shape}."
            )
        shape = np.broadcast_shapes(parameters.values.shape[:-1], B.shape[:-1])
        object.__setattr__(self, "ion_data", ion_data)
        object.__setattr__(self, "parameters", parameters)
        object.__setattr__(self, "Bxyz", _read_only(B))
        object.__setattr__(self, "shape", shape)
        object.__setattr__(self, "_cache", {})
        _log.debug(
            "built Ion of %s: J = %s, %d points of shape %s",
            ion_data.name,
            ion_data.J,
            int(np.prod(shape, dtype=np.int64)),
            shape,
        )

    def __setattr__(self, attribute, value):
        raise AttributeError(f"Ion is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"Ion is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        return f"Ion({self.ion_data!r}, {self.parameters!r}, shape={self.shape})"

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
        """The Hamiltonian in meV, shape S + (2J+1, 2J+1), read-only (see the class)."""
        return self._cached("hamiltonian", self._build_hamiltonian)

    def _build_hamiltonian(self) -> NDArray[np.complex128]:
        J = self.ion_data.J
        n = int(2 * J + 1)
        H = np.zeros(self.shape + (n, n), dtype=complex)
        values = self.parameters.values
        for k, (l, m) in enumerate(self.parameters.indices):  # noqa: E741
            H += values[..., k, np.newaxis, np.newaxis] * stevens_operator(J, l, m)
        # Zeeman term +gJ muB J.B (CONV-0006), B in T and muB in meV/T.
        H += self.ion_data.gJ * C.mu_B * np.einsum("...a,aij->...ij", self.Bxyz, self._J_free())
        return _read_only(H)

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
            "solved %d Hamiltonians of size %d in %.3g s",
            int(np.prod(self.shape, dtype=np.int64)),
            n,
            time.perf_counter() - start,
        )
        return _read_only(values + mean[..., np.newaxis]), _read_only(vectors)

    @property
    def energies(self) -> NDArray[np.float64]:
        """The eigenvalues of ``hamiltonian`` in meV, ascending, shape S + (2J+1,), read-only.

        Not shifted (CONV-0014): with ``B00 = 0`` they average to zero, the
        centre of gravity of the J multiplet, in every field.
        """
        return self._eigensystem()[0]

    @property
    def eigenvectors(self) -> NDArray[np.complex128]:
        """The eigenvectors as columns, shape S + (2J+1, 2J+1), read-only.

        ``eigenvectors[..., m, n] = <m|n>`` (CONV-0002, ADR-0007): m the
        free-ion basis of CONV-0005, n the eigenstate of ``energies[..., n]``;
        ``H U = U D``. Inside a degenerate level the basis is whatever the
        eigensolver returns.
        """
        return self._eigensystem()[1]

    @property
    def excitation_energies(self) -> NDArray[np.float64]:
        """The excitation energies in meV, shape S + (2J+1, 2J+1), read-only.

        ``excitation_energies[..., i, f] = E_f - E_i`` (CONV-0014), from
        eigenstate i to eigenstate f; positive is neutron energy loss.
        """

        def build():
            E = self.energies
            return _read_only(E[..., np.newaxis, :] - E[..., :, np.newaxis])

        return self._cached("excitation_energies", build)

    @property
    def Jxyz(self) -> NDArray[np.complex128]:
        r"""J in the eigenbasis, shape S + (3, 2J+1, 2J+1), read-only.

        ``Jxyz[..., a, i, f] = <i|J_a|f>``, :math:`U^\dagger J_a U` (CONV-0002),
        a = x, y, z in the local frame. Built only when read.
        """

        def build():
            U = self.eigenvectors[..., np.newaxis, :, :]  # S + (1, 2J+1, 2J+1)
            U_dagger = np.conj(np.swapaxes(U, -1, -2))
            Jxyz = _read_only(U_dagger @ (self._J_free() @ U))  # S + (3, 2J+1, 2J+1)
            _log.debug("built Jxyz of shape %s: %.3g MB", Jxyz.shape, Jxyz.nbytes / 1e6)
            return Jxyz

        return self._cached("Jxyz", build)

    # --- moments and levels --------------------------------------------------

    @property
    def magnetic_moment(self) -> NDArray[np.float64]:
        r"""The magnetic moment of each eigenstate in μB, shape S + (2J+1, 3), read-only.

        :math:`\vec{\mu}_n = -g_J \langle n|\hat{\vec{J}}|n\rangle` (CONV-0006),
        xyz in the local frame. Inside a degenerate level the moments of
        single states depend on the basis; their sum over the level does not.
        """

        def build():
            diagonal = np.diagonal(self.Jxyz, axis1=-2, axis2=-1).real  # S + (3, 2J+1)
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

    def get_degeneracies(self) -> list[list]:
        """The levels of CONV-0015 and their degeneracies, for a single point.

        The ``energies`` are grouped into levels with the tolerance
        ``rtol * max(max E - min E, E_floor)`` from :mod:`qespace_cft.config`,
        read at call time.

        Returns
        -------
        list of [float, int]
            ``[energy, degeneracy]`` for each level, ascending: the mean of the
            level's energies in meV (CONV-0014) and the number of its states.

        Raises
        ------
        ValueError
            On a grid (``shape != ()``): the levels differ from point to point
            (ADR-0008).
        """
        if self.shape != ():
            raise ValueError(
                f"get_degeneracies is defined for a single point, not shape {self.shape}."
            )
        E = self.energies
        return [[float(np.mean(E[s])), s.stop - s.start] for s in _levels(E)]

    # --- the level scheme as text ---------------------------------------------

    def summary(self, show_eigenvectors: bool = True, precision: int = 3) -> str:
        """The level scheme of a single point as text: levels, degeneracies, states.

        The levels are measured from the ground state, whose energy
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
            On a grid (``shape != ()``).

        Warnings
        --------
        Where J_z, J_x and J_y are all degenerate inside a level (no J matrix
        element splits it, e.g. the non-magnetic doublet of a cubic field),
        rule 1 does not fix the basis, and the printed states there remain
        an arbitrary basis of the level.
        """
        if self.shape != ():
            raise ValueError(f"summary is defined for a single point, not shape {self.shape}.")
        J = self.ion_data.J
        odd_rank = any(
            rank % 2 == 1 and np.any(self.parameters.values[..., k] != 0)
            for k, (rank, _) in enumerate(self.parameters.indices)
        )
        kramers = J % 1 == 0.5 and not np.any(self.Bxyz) and not odd_rank
        cutoff = 10.0**-precision * (1 - config.rtol)
        E = self.energies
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
                rows = self.eigenvectors[:, states].T  # the level's kets as rows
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


def _levels(energies: np.ndarray) -> list[slice]:
    """The levels of CONV-0015 as slices of the ascending energies of one point."""
    E = np.asarray(energies, dtype=float)
    tolerance = config.rtol * max(float(E[-1] - E[0]), config.E_floor)
    bounds = [0, *(np.flatnonzero(np.diff(E) > tolerance) + 1).tolist(), E.size]
    return [slice(start, stop) for start, stop in zip(bounds[:-1], bounds[1:])]
