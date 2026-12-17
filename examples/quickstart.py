"""Quickstart for explicit bases and matching problems.

A toy electroweak theory: gauge group SU(2) x U(1), Higgs-like doublet H,
left-handed lepton doublet l and right-handed lepton e (2 flavors each),
field strengths W and B, and a heavy real scalar singlet Phi.

    python examples/quickstart.py OUTPUT_DIRECTORY [D]

writes to OUTPUT_DIRECTORY:

- `basis.txt`, `basis.tex`, `basis.json`: the Green's basis (off shell,
  modulo total derivatives, statistics imposed, evanescent structures
  kept) of the light fields up to dimension D (default 6), as an operator
  document (`docs/operator_format/README.md`) and its text and LaTeX;
- `problem.json`: the matching problem of the theory with Phi heavy onto
  that basis, for tools that write their model files from it;
- `SingletUV.fr`: the UV theory as a plain FeynRules model.
"""

import json
import pathlib
import sys
from fractions import Fraction

from basisgen import EFT, Field, L_spinor, R_spinor, algebra, boson, fermion, irrep, scalar
from basisgen.explicit import Gamma5Scheme, Scheme
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.matching import feynrules_files, matching_problem
from basisgen.serialization import from_document

# Gauge group: the simple factors; U(1) factors are given by the charges of
# the fields (one entry per U(1)).
group = algebra("SU2")

# Field(name, Lorentz type, gauge irrep (Dynkin labels), U(1) charges,
#       statistics, mass dimension, number_of_flavors=...)
H = Field("H", scalar, irrep("SU2", "1"), [Fraction(1, 2)], boson, 1)
l = Field("l", L_spinor, irrep("SU2", "1"), [Fraction(-1, 2)], fermion, Fraction(3, 2),
          number_of_flavors=2)
e = Field("e", R_spinor, irrep("SU2", "0"), [-1], fermion, Fraction(3, 2), number_of_flavors=2)
# One field F_{mu nu} per gauge factor (in the adjoint; U(1): singlet).
W = Field.strength_tensor("W", irrep("SU2", "2"), [0])
B = Field.strength_tensor("B", irrep("SU2", "0"), [0])
# A real field is listed without its conjugate; complex ones with it.
Phi = Field("Phi", scalar, irrep("SU2", "0"), [0], boson, 1)

light = [H, H.conjugate, l, l.conjugate, e, e.conjugate, W, B]


def green_basis(max_dimension):
    """The explicit basis of the light fields, with the default choices
    spelled out."""
    return EFT(group, light).explicit_operators(
        max_dimension,
        scheme=Scheme(gamma5=Gamma5Scheme.NDR, eta=-1, epsilon=-1),
        epsilon_policy=EpsilonPolicy.BOSONIC_ONLY,
        reduce_statistics=True,  # impose the statistics of identical fields
        ibp=True,                # reduce modulo total derivatives
    )


def problem(max_dimension):
    """UV: all d <= 4 operators of light + heavy fields, canonical kinetic
    terms, masses MPhi and mH, a free coupling `lam...` for every other
    operator. EFT: the Green's basis of the light fields with MatchmakerEFT's
    Levi-Civita policy, one free `alpha...` per operator."""
    return matching_problem(
        group, light + [Phi], heavy={"Phi"}, masses={"Phi": "MPhi", "H": "mH"},
        uv_dimension=4, eft_dimension=max_dimension,
        uv_name="SingletUV", eft_name="LightEFTd{}".format(max_dimension),
    )


def write(files, directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, text in files.items():
        (directory / name).write_text(text)


def main(output, max_dimension=6):
    output = pathlib.Path(output)
    output.mkdir(parents=True, exist_ok=True)

    basis = green_basis(max_dimension)
    print("basis: {} operators, {} flavor components".format(basis.count(), basis.count_parameters()))
    document = basis.to_document(hermiticity=True)
    (output / "basis.json").write_text(json.dumps(document, indent=1, ensure_ascii=False))
    # the operators of the document (hermitian combinations, "+ h.c."),
    # not the reduction's representatives (basis.to_text())
    (output / "basis.txt").write_text(from_document(document).to_text())
    (output / "basis.tex").write_text(from_document(document).to_latex())

    matching = problem(max_dimension)
    (output / "problem.json").write_text(json.dumps(matching, indent=1, ensure_ascii=False))
    write(feynrules_files(matching), output)
    print("wrote", ", ".join(sorted(str(path.relative_to(output)) for path in output.iterdir())))


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit("usage: python examples/quickstart.py OUTPUT_DIRECTORY [D]")
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 6)
