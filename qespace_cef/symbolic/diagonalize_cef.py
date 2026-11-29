"""Exact SymPy diagonalization of the zero-field Stevens Hamiltonian in the CEF examples.

The terms in these experiments change m by 0, 2 or 4 in magnitude. Even and odd
basis indices therefore decouple. At J=3/2 only B20 and B22 survive, giving two
equivalent 2-by-2 blocks. At J=5/2 time reversal gives two copies of one cubic.

Run from the repository root with the symbolic dependency group:

    uv run --group symbolic python qespace_cef/symbolic/diagonalize_cef.py --vectors
    uv run --group symbolic python qespace_cef/symbolic/diagonalize_cef.py --j 5/2
    uv run --group symbolic python qespace_cef/symbolic/diagonalize_cef.py --j 5/2 B22=0 B42=0

The coefficients are independent real symbols in meV. Set a coefficient to zero
to omit its operator. To study a special parameter value, substitute it into H
before solving: a generic cubic eigenvector can have a vanishing denominator
at that point. For example, in an interactive session in this directory:

    >>> import sympy as sp
    >>> from diagonalize_cef import B20, B22, diagonalize, hamiltonian
    >>> H = hamiltonian().subs({B20: 1, B22: 3})  # illustrative coefficients in meV
    >>> U, D = diagonalize(H)
    >>> tuple(D.diagonal())
    (-6, -6, 6, 6)
    >>> H * U == U * D and U.H * U == sp.eye(4)
    True
"""

import argparse
from collections import Counter

import sympy as sp
from sympy.matrices.exceptions import MatrixError
from sympy.physics.quantum import hbar, represent
from sympy.physics.quantum.spin import Jplus, Jz

__all__ = ["B20", "B22", "B40", "B42", "B44", "B60", "diagonalize", "hamiltonian"]

B20, B22, B40, B42, B44, B60 = sp.symbols("B20 B22 B40 B42 B44 B60", real=True)


def hamiltonian(J=sp.Rational(3, 2)):
    """Build the example's Stevens Hamiltonian from exact spin matrices.

    Parameters
    ----------
    J : integer or half-integer
        Nonnegative total angular momentum in units of hbar.

    Returns
    -------
    sympy.Matrix
        (2J+1, 2J+1) Hamiltonian in meV, in descending magnetic quantum number
        (CONV-0005). The six Stevens operators follow CONV-0001. Operators of
        rank greater than 2J vanish within this multiplet.
    """
    J = sp.Rational(J)
    if not J.is_finite or J < 0 or not (2 * J).is_integer:
        raise ValueError("J must be a nonnegative integer or half-integer.")
    z = represent(Jz, basis=Jz, j=J) / hbar
    plus = represent(Jplus, basis=Jz, j=J) / hbar
    identity = sp.eye(z.rows)
    X = J * (J + 1)
    z2 = z**2
    step2 = plus**2 + plus.T**2
    p42 = 7 * z2 - (X + 5) * identity

    O20 = 3 * z2 - X * identity
    O22 = step2 / 2
    O40 = 35 * z2**2 + (25 - 30 * X) * z2 + (3 * X**2 - 6 * X) * identity
    O42 = (p42 * step2 + step2 * p42) / 4
    O44 = (plus**4 + plus.T**4) / 2
    O60 = (
        231 * z2**3
        + (735 - 315 * X) * z2**2
        + (105 * X**2 - 525 * X + 294) * z2
        + (-5 * X**3 + 40 * X**2 - 60 * X) * identity
    )
    return B20 * O20 + B22 * O22 + B40 * O40 + B42 * O42 + B44 * O44 + B60 * O60


def _block_eigenpairs(block, indices, size):
    if block.rows == 1:
        return [(block[0, 0], sp.ones(1, 1))]
    if block.rows == 2:
        mean = block.trace() / 2
        delta = (block[0, 0] - block[1, 1]) / 2
        coupling = block[0, 1]
        radius = sp.sqrt(delta**2 + coupling**2)
        # atan2 selects the quadrant for either sign of either Stevens coefficient.
        angle = sp.Piecewise((0, sp.Eq(radius, 0)), (sp.atan2(coupling, delta) / 2, True))
        c, s = sp.cos(angle), sp.sin(angle)
        return [(mean - radius, sp.Matrix([-s, c])), (mean + radius, sp.Matrix([c, s]))]

    # Scaling |J,m> by sqrt(binomial(2J, J-m)) makes the ladder entries integers.
    # SymPy can then solve over rational functions of the B_lm. Undo the scaling
    # before normalizing, since this intermediate basis is not orthonormal.
    scale = sp.diag(*(sp.sqrt(sp.binomial(size - 1, i)) for i in indices))
    scaled = (scale.inv() * block * scale).applyfunc(sp.expand)
    pairs = []
    for energy, _, basis in scaled.eigenvects(simplify=False):
        vectors = [scale * v for v in basis]
        if len(vectors) > 1:
            vectors = sp.Matrix.orthogonalize(*vectors)
        # Each vector is real: its entries are real rational functions of a
        # real eigenvalue, even when SymPy writes a cubic root in complex radicals.
        pairs.extend((energy, v / sp.sqrt(v.dot(v))) for v in vectors)
    return pairs


def diagonalize(H):
    """Diagonalize a real symmetric CEF Hamiltonian in independent blocks.

    Parameters
    ----------
    H : sympy.Matrix
        Hamiltonian in meV from ``hamiltonian``, optionally with exact substitutions.

    Returns
    -------
    U, D : sympy.Matrix
        Two matrices with the shape of H. The dimensionless columns of U are an
        orthonormal eigenbasis and the diagonal of D holds their unshifted energies
        in meV, so H U = U D (CONV-0002, CONV-0014). Equal energies are adjacent.
        The order follows the algebraic solution. For a numerical level scheme,
        sort the energies and the corresponding columns together.
        The symbolic columns give one choice of basis in each degenerate space.
        To compare a level across solvers, take its columns V and compare V V†.
        A fully symbolic block of degree five or higher can lack roots in radicals.
    """
    if not H.rows or H.rows != H.cols or H != H.T or any(x.is_real is not True for x in H):
        raise ValueError("Expected a nonempty real symmetric CEF matrix with real coefficients.")
    solved = {}
    eigenspaces = {}
    for indices in H.connected_components():
        block = H.extract(indices, indices).as_immutable()
        # Time reversal relates the two parity blocks at half-integer J. Matching
        # the reversed block also works when substitutions split a block further.
        reflected = block[::-1, ::-1]
        if reflected in solved:
            indices = indices[::-1]
            block = reflected
        if block not in solved:
            solved[block] = _block_eigenpairs(block, indices, H.rows)
        for energy, vector in solved[block]:
            column = sp.zeros(H.rows, 1)
            for i, component in zip(indices, vector, strict=True):
                column[i] = component
            eigenspaces.setdefault(energy, []).append(column)

    columns = [v for basis in eigenspaces.values() for v in basis]
    energies = [energy for energy, basis in eigenspaces.items() for _ in basis]
    return sp.Matrix.hstack(*columns), sp.diag(*energies)


def _main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--j", default="3/2", help="total angular momentum (default 3/2)")
    parser.add_argument(
        "--vectors", action="store_true", help="also print the eigenvector matrix U"
    )
    parser.add_argument("values", nargs="*", metavar="BNAME=VALUE", help="exact values in meV")
    args = parser.parse_args()
    coefficients = {str(b): b for b in (B20, B22, B40, B42, B44, B60)}
    substitutions = {}
    try:
        H = hamiltonian(args.j)
        for assignment in args.values:
            name, _, value = assignment.partition("=")
            if name not in coefficients or not value:
                raise ValueError(f"Expected one of {', '.join(coefficients)} followed by =VALUE.")
            number = sp.Rational(value)
            if not number.is_finite:
                raise ValueError(f"{name} must be finite.")
            substitutions[coefficients[name]] = number
    except (ValueError, TypeError, ZeroDivisionError) as error:
        parser.error(str(error))
    H = H.subs(substitutions)
    try:
        U, D = diagonalize(H)
    except (MatrixError, NotImplementedError) as error:
        parser.exit(1, f"SymPy could not resolve the full spectrum. Set more B values.\n{error}\n")

    print(f"J = {args.j}, Hamiltonian (meV) in descending m")
    sp.pprint(H, use_unicode=False, wrap_line=False)
    multiplicities = Counter(D.diagonal())
    expressions = list(multiplicities) + ([U] if args.vectors else [])
    definitions, reduced = sp.cse(expressions, symbols=sp.numbered_symbols("t"))
    for name, expression in definitions:
        print(f"{name} = {expression}")
    print("\nEnergy (meV)    Multiplicity")
    for energy, multiplicity in zip(reduced[: len(multiplicities)], multiplicities.values()):
        print(f"{energy}    {multiplicity}")
    if args.vectors:
        print("\nU (columns follow the energies above, repeated by multiplicity)")
        sp.pprint(reduced[-1], use_unicode=False, wrap_line=False)


if __name__ == "__main__":
    _main()
