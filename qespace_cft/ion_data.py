r"""The data of a free rare-earth ion (ADR-0010: v1's ``Ion``)."""

from types import MappingProxyType

import numpy as np
from numpy.typing import ArrayLike

from .tables import _ion

__all__ = ["IonData"]


def _read_only(values) -> np.ndarray:
    array = np.array(values, dtype=float)
    array.flags.writeable = False
    return array


class IonData:
    r"""The free trivalent rare-earth ion: its ground J multiplet and form factor.

    Immutable (ADR-0008): the attributes cannot be assigned, and the arrays
    are read-only.

    Parameters
    ----------
    name : str
        Element symbol, case-insensitive: Ce, Pr, Nd, Sm, Tb, Dy, Ho, Er, Tm
        or Yb.

    Attributes
    ----------
    name : str
        Element symbol, e.g. ``'Ce'``.
    J : float
        Total angular momentum of the ground multiplet (Hund's rules).
    gJ : float
        Landé factor, dimensionless.
    alpha, beta, gamma : float
        Stevens factors :math:`\alpha_J, \beta_J, \gamma_J` of the rank 2, 4
        and 6 operators, dimensionless.
    form_factor_coefficients : mapping of str to ndarray, shape (7,)
        ``{'j0': [A, a, B, b, C, c, D], 'j2': [A, a, B, b, C, c, D]}``, the
        coefficients of :math:`\langle j_0 \rangle` and
        :math:`\langle j_2 \rangle` (a, b, c in Å²) used by
        :meth:`form_factor`; read-only.

    Raises
    ------
    ValueError
        If the ion is not in the table.

    Warnings
    --------
    Known problems (AUDIT.md):

    - P13: the form-factor coefficients for Ce are those of Ce2+, the only
      Ce entry in the ILL table; the other ions use 3+ values.
    - P14: the values in the table (J, gJ, Stevens factors, form-factor
      coefficients) have no source next to them.

    Examples
    --------
    >>> import qespace_cft as cft
    >>> ce = cft.IonData("Ce")
    >>> ce.J, round(ce.gJ, 4)
    (2.5, 0.8571)
    """

    __slots__ = ("name", "J", "gJ", "alpha", "beta", "gamma", "form_factor_coefficients")

    def __init__(self, name: str):
        entry = _ion(name)
        values = {
            "name": entry["name"],
            "J": entry["J"],
            "gJ": entry["gJ"],
            "alpha": entry["alpha"],
            "beta": entry["beta"],
            "gamma": entry["gamma"],
            "form_factor_coefficients": MappingProxyType(
                {"j0": _read_only(entry["j0"]), "j2": _read_only(entry["j2"])}
            ),
        }
        for attribute, value in values.items():
            object.__setattr__(self, attribute, value)

    def __setattr__(self, attribute, value):
        raise AttributeError(f"IonData is immutable; cannot set {attribute!r}.")

    def __delattr__(self, attribute):
        raise AttributeError(f"IonData is immutable; cannot delete {attribute!r}.")

    def __repr__(self) -> str:
        return f"IonData({self.name!r})"

    def form_factor(self, Qnorm: ArrayLike) -> float | np.ndarray:
        r"""Magnetic form factor in the dipole approximation.

        .. math::

            F(Q) = \langle j_0 \rangle + \frac{2 - g_J}{g_J} \langle j_2 \rangle,

        with :math:`s = |Q| / 4\pi` and the coefficients in
        ``form_factor_coefficients``:

        .. math::

            \langle j_0 \rangle = A e^{-a s^2} + B e^{-b s^2} + C e^{-c s^2} + D, \qquad
            \langle j_2 \rangle = s^2 \left( A e^{-a s^2} + B e^{-b s^2} + C e^{-c s^2} + D \right).

        The dipole approximation holds at small Q.

        Parameters
        ----------
        Qnorm : float or array_like of float
            Length of the momentum transfer in Å⁻¹, any shape.

        Returns
        -------
        float or ndarray
            The form factor, dimensionless, with the shape of ``Qnorm``;
            :math:`F(0) \approx 1`.

        Raises
        ------
        ValueError
            If any ``Qnorm`` is negative or not finite.

        Warnings
        --------
        P13 (AUDIT.md): for Ce the coefficients are those of Ce2+.
        """
        if not np.all(np.isfinite(Qnorm)) or np.any(np.asarray(Qnorm) < 0):
            raise ValueError("Qnorm must be finite and not negative.")
        s = np.divide(Qnorm, 4 * np.pi)
        c0 = [float(c) for c in self.form_factor_coefficients["j0"]]
        c2 = [float(c) for c in self.form_factor_coefficients["j2"]]

        j0 = (
            c0[0] * np.exp(-c0[1] * s**2)
            + c0[2] * np.exp(-c0[3] * s**2)
            + c0[4] * np.exp(-c0[5] * s**2)
            + c0[6]
        )
        j2 = s**2 * (
            c2[0] * np.exp(-c2[1] * s**2)
            + c2[2] * np.exp(-c2[3] * s**2)
            + c2[4] * np.exp(-c2[5] * s**2)
            + c2[6]
        )
        return j0 + j2 * (2 - self.gJ) / self.gJ
