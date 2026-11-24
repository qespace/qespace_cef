r"""The ion in its crystal field and a magnetic field (ADR-0005: v1's ``CEFion``)."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import constants as C
from .ion_data import IonData
from .operators import J_x, J_y, J_z, stevens_operator
from .parameters import CrystalFieldParameters

__all__ = ["Ion"]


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
    >>> ion = cft.Ion(cft.IonData("Ce"), cft.CrystalFieldParameters({(2, 0): 1.0}))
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
        shape = np.broadcast_shapes(parameters.shape, B.shape[:-1])
        object.__setattr__(self, "ion_data", ion_data)
        object.__setattr__(self, "parameters", parameters)
        object.__setattr__(self, "Bxyz", _read_only(B))
        object.__setattr__(self, "shape", shape)
        object.__setattr__(self, "_cache", {})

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
        for (l, m), value in self.parameters.values.items():  # noqa: E741
            H += value[..., np.newaxis, np.newaxis] * stevens_operator(J, l, m)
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
        mean = np.trace(H, axis1=-2, axis2=-1).real / n
        values, vectors = np.linalg.eigh(H - mean[..., np.newaxis, np.newaxis] * np.eye(n))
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
            return _read_only(U_dagger @ (self._J_free() @ U))  # S + (3, 2J+1, 2J+1)

        return self._cached("Jxyz", build)
