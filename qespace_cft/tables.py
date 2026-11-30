"""Private lookup tables of qespace_cft: the free ions and the point groups.

Ported from v1 (``qespace_cef.ion``, ``qespace_cef.data_containers``,
``CEFpars.allowed_Bpars``) with the same values (ADR-0010). Not API: the
public classes read them (ADR-0013, ``tables``: private lookups).

Known problems (AUDIT.md): P14, the values of the ion table have no source
next to them; P13, the form-factor coefficients of Ce are those of Ce2+, the
only Ce entry in the ILL table (J. Brown); H6, the point-group table allows
m = ±3 for C2 and has no Ci.
"""

__all__: list[str] = []

# Free trivalent ions: J, gJ, the Stevens factors alpha, beta, gamma
# (dimensionless), and the coefficients (A, a, B, b, C, c, D) of <j0> and <j2>
# of the dipole form factor, with a, b, c in Å². AUDIT P14: no source.
_IONS = {
    "Ce": {  # AUDIT P13: the form-factor coefficients are Ce2+, not Ce3+.
        "J": 2.5,
        "gJ": 0.8571428571428571,
        "alpha": -0.057142857143,
        "beta": 0.0063492063492,
        "gamma": 0.0,
        "j0": (0.2953, 17.6846, 0.2923, 6.7329, 0.4313, 5.3827, -0.0194),
        "j2": (0.9809, 18.063, 1.8413, 7.7688, 0.9905, 2.8452, 0.012),
    },
    "Pr": {
        "J": 4.0,
        "gJ": 0.8,
        "alpha": -0.02101010101,
        "beta": -0.00073461891644,
        "gamma": 6.0994000388e-05,
        "j0": (0.0504, 24.9989, 0.2572, 12.0377, 0.7142, 5.0039, -0.0219),
        "j2": (0.8734, 18.9876, 1.5594, 6.0872, 0.8142, 2.415, 0.0111),
    },
    "Nd": {
        "J": 4.5,
        "gJ": 0.7272727272727273,
        "alpha": 0.0064279155188,
        "beta": -0.00029110772912,
        "gamma": -3.7987959158e-05,
        "j0": (0.054, 25.0293, 0.3101, 12.102, 0.6575, 4.7223, -0.0216),
        "j2": (0.6751, 18.3421, 1.6272, 7.26, 0.9644, 2.6016, 0.015),
    },
    "Sm": {
        "J": 2.5,
        "gJ": 0.2857142857142857,
        "alpha": 0.04126984127,
        "beta": 0.0025012025012,
        "gamma": 0.0,
        "j0": (0.0288, 25.2068, 0.2973, 11.8311, 0.6954, 4.2117, -0.0213),
        "j2": (0.4707, 18.4301, 1.4261, 7.0336, 0.9574, 2.4387, 0.0182),
    },
    "Tb": {
        "J": 6.0,
        "gJ": 1.5,
        "alpha": -0.010101010101,
        "beta": 0.00012243648607,
        "gamma": 1.1212132424e-06,
        "j0": (0.0177, 25.5095, 0.2921, 10.5769, 0.7133, 3.5122, -0.0231),
        "j2": (0.2892, 18.4973, 1.1678, 6.7972, 0.9437, 2.2573, 0.0232),
    },
    "Dy": {
        "J": 7.5,
        "gJ": 1.3333333333333333,
        "alpha": -0.0063492063492,
        "beta": -5.92000592e-05,
        "gamma": 1.0349660699e-06,
        "j0": (0.1157, 15.0732, 0.327, 6.7991, 0.5821, 3.0202, -0.0249),
        "j2": (0.2523, 18.5172, 1.0914, 6.7362, 0.9345, 2.2082, 0.025),
    },
    "Ho": {
        "J": 8.0,
        "gJ": 1.25,
        "alpha": -0.0022222222222,
        "beta": -3.33000333e-05,
        "gamma": -9.9515968263e-08,
        "j0": (0.0566, 18.3176, 0.3365, 7.688, 0.6317, 2.9427, -0.0248),
        "j2": (0.2188, 18.5157, 1.024, 6.707, 0.9251, 2.1614, 0.0268),
    },
    "Er": {
        "J": 7.5,
        "gJ": 1.2,
        "alpha": 0.0025396825397,
        "beta": 4.44000444e-05,
        "gamma": 2.6909117818e-05,
        "j0": (0.0586, 17.9802, 0.354, 7.0964, 0.6126, 2.7482, -0.0251),
        "j2": (0.171, 18.5337, 0.9879, 6.6246, 0.9044, 2.1004, 0.0278),
    },
    "Tm": {
        "J": 6.0,
        "gJ": 1.1666666666666667,
        "alpha": 0.010101010101,
        "beta": 0.0001632486481,
        "gamma": -5.6060662121e-06,
        "j0": (0.0581, 15.0922, 0.2787, 7.8015, 0.6854, 2.7931, -0.0224),
        "j2": (0.176, 18.5417, 0.9105, 6.5787, 0.897, 2.0622, 0.0294),
    },
    "Yb": {
        "J": 3.5,
        "gJ": 1.1428571428571428,
        "alpha": 0.031746031746,
        "beta": -0.0017316017316,
        "gamma": 0.000148000148,
        "j0": (0.0416, 16.0949, 0.2849, 7.8341, 0.6961, 2.6725, -0.0229),
        "j2": (0.157, 18.5553, 0.8484, 6.5403, 0.888, 2.0367, 0.0318),
    },
}

# The 32 crystallographic point groups as v1 lists them (31 rows; Ci is
# missing, AUDIT_GPT H6): Hermann-Mauguin and Schoenflies symbols, a lattice
# name and an id shared by the groups of one lattice name.
_POINT_GROUPS = (
    ("1", "C1", "triclinic", 0),
    ("2", "C2", "monoclinic", 1),
    ("m", "Cs", "monoclinic", 1),
    ("2/m", "C2h", "monoclinic", 1),
    ("mm2", "C2v", "orthorhombic", 2),
    ("222", "D2", "orthorhombic", 2),
    ("mmm", "D2h", "orthorhombic", 2),
    ("4", "C4", "tetragonal_1", 3),
    ("-4", "S4", "tetragonal_1", 3),
    ("4/m", "C4h", "tetragonal_1", 3),
    ("422", "D4", "tetragonal_2", 4),
    ("4mm", "C4v", "tetragonal_2", 4),
    ("-42m", "D2d", "tetragonal_2", 4),
    ("4/mmm", "D4h", "tetragonal_2", 4),
    ("3", "C3", "trigonal_1", 5),
    ("-3", "S6", "trigonal_1", 5),
    ("32", "D3", "trigonal_2", 6),
    ("3m", "C3v", "trigonal_2", 6),
    ("-3m", "D3d", "trigonal_2", 6),
    ("6", "C6", "hexagonal_1", 7),
    ("-6", "C3h", "hexagonal_1", 7),
    ("6/m", "C6h", "hexagonal_1", 7),
    ("622", "D6", "hexagonal_2", 8),
    ("6mm", "C6v", "hexagonal_2", 8),
    ("-6m2", "D3h", "hexagonal_2", 8),
    ("6/mmm", "D6h", "hexagonal_2", 8),
    ("23", "T", "cubic_1", 9),
    ("m-3", "Th", "cubic_1", 9),
    ("-43m", "Td", "cubic_2", 10),
    ("432", "O", "cubic_2", 10),
    ("m-3m", "Oh", "cubic_2", 10),
)

# Allowed (non-zero) Stevens parameters (l, m) per Schoenflies symbol, z along
# the main symmetry axis, from the McPhase manual,
# https://www2.cpfs.mpg.de/~rotter/homepage_mcphase/manual/node133.html.
# Relations between parameters (cubic B44 = 5 B40) are not included. C1 lists
# every implemented operator. AUDIT_GPT H6: C2 should not allow m = ±3.
_ALLOWED = {
    "C1": (
        (0, 0),
        (1, 1),
        (1, 0),
        (1, -1),
        (2, -2),
        (2, -1),
        (2, 0),
        (2, 1),
        (2, 2),
        (3, -3),
        (3, -2),
        (3, -1),
        (3, 0),
        (3, 1),
        (3, 2),
        (3, 3),
        (4, -4),
        (4, -3),
        (4, -2),
        (4, -1),
        (4, 0),
        (4, 1),
        (4, 2),
        (4, 3),
        (4, 4),
        (5, 5),
        (5, -5),
        (5, 4),
        (5, -4),
        (5, 3),
        (5, -3),
        (5, 2),
        (5, -2),
        (5, 1),
        (5, -1),
        (5, 0),
        (6, 6),
        (6, -6),
        (6, 5),
        (6, -5),
        (6, 4),
        (6, -4),
        (6, 3),
        (6, -3),
        (6, 2),
        (6, -2),
        (6, 1),
        (6, -1),
        (6, 0),
    ),
    "C2": (
        (2, 0),
        (2, 2),
        (2, -2),
        (4, 0),
        (4, 2),
        (4, -2),
        (4, 3),
        (4, -3),
        (4, 4),
        (4, -4),
        (6, 0),
        (6, 2),
        (6, -2),
        (6, 3),
        (6, -3),
        (6, 4),
        (6, -4),
        (6, 6),
        (6, -6),
    ),
    "Cs": (
        (2, 0),
        (2, 2),
        (2, -2),
        (4, 0),
        (4, 2),
        (4, -2),
        (4, 3),
        (4, -3),
        (4, 4),
        (4, -4),
        (6, 0),
        (6, 2),
        (6, -2),
        (6, 3),
        (6, -3),
        (6, 4),
        (6, -4),
        (6, 6),
        (6, -6),
    ),
    "C2h": (
        (2, 0),
        (2, 2),
        (2, -2),
        (4, 0),
        (4, 2),
        (4, -2),
        (4, 3),
        (4, -3),
        (4, 4),
        (4, -4),
        (6, 0),
        (6, 2),
        (6, -2),
        (6, 3),
        (6, -3),
        (6, 4),
        (6, -4),
        (6, 6),
        (6, -6),
    ),
    "C2v": ((2, 0), (2, 2), (4, 0), (4, 2), (4, 4), (6, 0), (6, 2), (6, 4), (6, 6)),
    "D2": ((2, 0), (2, 2), (4, 0), (4, 2), (4, 4), (6, 0), (6, 2), (6, 4), (6, 6)),
    "D2h": ((2, 0), (2, 2), (4, 0), (4, 2), (4, 4), (6, 0), (6, 2), (6, 4), (6, 6)),
    "C4": ((2, 0), (4, 0), (4, 4), (4, -4), (6, 0), (6, 4), (6, -4)),
    "S4": ((2, 0), (4, 0), (4, 4), (4, -4), (6, 0), (6, 4), (6, -4)),
    "C4h": ((2, 0), (4, 0), (4, 4), (4, -4), (6, 0), (6, 4), (6, -4)),
    "D4": ((2, 0), (4, 0), (4, 4), (6, 0), (6, 4)),
    "C4v": ((2, 0), (4, 0), (4, 4), (6, 0), (6, 4)),
    "D2d": ((2, 0), (4, 0), (4, 4), (6, 0), (6, 4)),
    "D4h": ((2, 0), (4, 0), (4, 4), (6, 0), (6, 4)),
    "C3": ((2, 0), (4, 0), (4, 3), (4, -3), (6, 0), (6, 3), (6, -3), (6, 6), (6, -6)),
    "S6": ((2, 0), (4, 0), (4, 3), (4, -3), (6, 0), (6, 3), (6, -3), (6, 6), (6, -6)),
    "D3": ((2, 0), (4, 0), (4, 3), (6, 0), (6, 3), (6, 6)),
    "C3v": ((2, 0), (4, 0), (4, 3), (6, 0), (6, 3), (6, 6)),
    "D3d": ((2, 0), (4, 0), (4, 3), (6, 0), (6, 3), (6, 6)),
    "C6": ((2, 0), (4, 0), (6, 0), (6, 6), (6, -6)),
    "C3h": ((2, 0), (4, 0), (6, 0), (6, 6), (6, -6)),
    "C6h": ((2, 0), (4, 0), (6, 0), (6, 6), (6, -6)),
    "D6": ((2, 0), (4, 0), (6, 0), (6, 6)),
    "C6v": ((2, 0), (4, 0), (6, 0), (6, 6)),
    "D3h": ((2, 0), (4, 0), (6, 0), (6, 6)),
    "D6h": ((2, 0), (4, 0), (6, 0), (6, 6)),
    "T": ((4, 0), (4, 4), (6, 0), (6, 2), (6, 4), (6, 6)),
    "Th": ((4, 0), (4, 4), (6, 0), (6, 2), (6, 4), (6, 6)),
    "Td": ((4, 0), (4, 4), (6, 0), (6, 4)),
    "O": ((4, 0), (4, 4), (6, 0), (6, 4)),
    "Oh": ((4, 0), (4, 4), (6, 0), (6, 4)),
}


def _ion(name: str) -> dict:
    """The table entry of an ion, by element symbol (case-insensitive); ValueError if unknown."""
    for symbol, entry in _IONS.items():
        if isinstance(name, str) and name.lower() == symbol.lower():
            return {"name": symbol, **entry}
    raise ValueError(f"Unknown ion {name!r}; known: {', '.join(_IONS)}.")


def _point_group(name: str | int) -> str:
    """The Schoenflies symbol of a point group given by its Hermann-Mauguin or
    Schoenflies symbol, a lattice name or an id (the first match, as v1);
    ValueError if unknown."""
    for hm, sch, lattice, pid in _POINT_GROUPS:
        if isinstance(name, str) and name in (hm, sch, lattice):
            return sch
        if isinstance(name, int) and not isinstance(name, bool) and name == pid:
            return sch
    raise ValueError(f"Unknown point group {name!r}.")
