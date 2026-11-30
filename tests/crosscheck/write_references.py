"""Write the frozen references of PyCrystalField to tests/data/ (CLAUDE.md 6.7).

Run with the dependency group, from the repository's root, only when the pin
of PyCrystalField in pyproject.toml changes:

    uv run --group crosscheck python tests/crosscheck/write_references.py

The file holds, in PyCrystalField's own definitions and units (``_pcf``):
the parameters, fields and temperatures; the energies (unshifted); the level
projectors of the smaller ions; the magnetisation (+gJ <J>); the
susceptibility along the field (five-point dM/dB); the perturbative powder
susceptibility at zero field; the transition intensities of the real
Hamiltonians. ``tests/cft/test_pycrystalfield_references.py`` checks
``qespace_cft`` against it without PyCrystalField.
"""

import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))  # tests/, for crosscheck._pcf

from crosscheck import _pcf  # noqa: E402

from qespace_cft.ion import _levels  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "data" / "pycrystalfield_references.json"
T_PCF = [2.0, 10.0, 50.0, 300.0]  # K, PyCrystalField's
COSINE_EVEN = [(l, m) for l, m in _pcf.EVEN_LM if m >= 0]  # noqa: E741

# (ion, indices, field rows, projectors?, a real Hamiltonian?) with values from _pcf.random_sets.
CASES = [
    ("Ce", COSINE_EVEN, [(0.0, 0.0, 0.0), (0.0, 0.0, 2.0)], True, True),
    ("Pr", _pcf.EVEN_LM, [(0.0, 0.0, 0.0), (0.3, -0.5, 2.0)], True, False),
    ("Yb", COSINE_EVEN, [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0)], True, True),
    ("Ho", _pcf.EVEN_LM, [(0.0, 0.0, 0.0), (0.0, 4.0, 0.0)], False, False),
]


def _floats(a):
    return np.asarray(a, dtype=float).tolist()


def _case(name, indices, fields, projectors, real):
    values = _pcf.random_sets(1, indices, seed=20261202)[name][0]
    cf = _pcf.levels(name, indices, values)
    cf.diagonalize()
    ion = _pcf.IONS[name]
    out = {
        "ion": name,
        "indices": [list(lm) for lm in indices],
        "values_meV": _floats(values),
        "fields_T": [list(B) for B in fields],
        "temperatures_K": T_PCF,
        "energies_meV": [],
        "magnetization_muB": [],
        "susceptibility_along_field_muB_per_T": [],
    }
    if projectors:
        out["level_projectors"] = []
    if real:
        out["transition_intensities"] = []
    for B in fields:
        E, U = _pcf.solve_in_field(cf, name, B)
        out["energies_meV"].append(_floats(E))
        out["magnetization_muB"].append(_floats(cf.magnetization(ion, np.array(T_PCF), list(B))))
        if any(B):
            chi = cf.susceptibility(ion, np.array(T_PCF), np.array(B), 1e-3)
            out["susceptibility_along_field_muB_per_T"].append(_floats(chi))
        else:
            out["susceptibility_along_field_muB_per_T"].append(None)
        if projectors:
            levels = []
            for s in _levels(E):
                P = (U[:, s] @ U[:, s].conj().T)[::-1, ::-1]  # back to its basis, m ascending
                levels.append(
                    {"states": [s.start, s.stop], "real": _floats(P.real), "imag": _floats(P.imag)}
                )
            out["level_projectors"].append(levels)
        if real:
            field = _pcf.pcf.CFLevels.Hamiltonian(_pcf.hamiltonian_in_field(cf, name, B))
            field.diagonalize()
            dim = len(E)
            T = T_PCF[1]
            intensity = [
                [field.transitionIntensity(i, f, T) for f in range(dim)] for i in range(dim)
            ]
            out["transition_intensities"].append(
                {"temperature_K": T, "intensity": _floats(intensity)}
            )
    if name not in _pcf.KRAMERS:
        out["susceptibility_pert_powder_muB_per_T"] = _floats(
            cf.susceptibilityPert(ion, np.array(T_PCF))
        )
    return out


def main():
    data = {
        "source": "PyCrystalField, github.com/asche1/PyCrystalField",
        "commit": _pcf.PCF_COMMIT,
        "written_by": "tests/crosscheck/write_references.py",
        "definitions": (
            "PyCrystalField's own (tests/crosscheck/_pcf.py): the projectors of the levels of "
            "CONV-0015 (states in ascending energy) in its basis m = -J ... J; energies unshifted (eigenvaluesNoNorm); "
            "magnetization +gJ<J> in muB; susceptibility a five-point dM/dB along the field "
            "(dB = 1e-3 T) in muB/T; susceptibilityPert the powder at zero field in muB/T; "
            "transitionIntensity p_i sum_a |<i|J_a|f>|^2, dimensionless."
        ),
        "units": {"parameters": "meV, Stevens (CONV-0001)", "field": "T", "temperature": "K"},
        "constants": {
            "mu_B_meV_per_T": _pcf.MU_B_PCF,
            "k_B_meV_per_K": _pcf.K_B_PCF,
            "k_B_spectra_meV_per_K": _pcf.K_B_PCF_SPECTRA,
        },
        "cases": [_case(*case) for case in CASES],
    }
    OUT.parent.mkdir(exist_ok=True)
    text = json.dumps(data, separators=(",", ":"))  # compact: the file stays below 200 kB
    OUT.write_text(text + "\n", encoding="utf-8")
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e3:.1f} kB)")


if __name__ == "__main__":
    main()
