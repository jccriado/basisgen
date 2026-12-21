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
- `SingletUV.fr` and `SingletUV_operators.json`: the UV theory as a plain
  FeynRules model, and the operator behind each of its coefficients.
"""

import pathlib
import sys
from fractions import Fraction

import basisgen as bg

# Gauge group: the simple factors; U(1) factors are given by the charges of
# the fields (one entry per U(1)).
group = bg.algebra("SU2")

# Field(name, Lorentz type, gauge irrep (Dynkin labels), U(1) charges,
#       number_of_flavors=...)
H = bg.Field("H", bg.scalar, bg.irrep(group, "1"), [Fraction(1, 2)])
l = bg.Field("l", bg.L_spinor, bg.irrep(group, "1"), [Fraction(-1, 2)], number_of_flavors=2)
e = bg.Field("e", bg.R_spinor, bg.irrep(group, "0"), [-1], number_of_flavors=2)
# One field F_{mu nu} per gauge factor (in the adjoint; U(1): singlet).
W = bg.Field("W", bg.field_strength, bg.irrep(group, "2"))
B = bg.Field("B", bg.field_strength, bg.irrep(group, "0"))
# A real field is listed without its conjugate; complex ones with it.
Phi = bg.Field("Phi", bg.scalar, bg.irrep(group, "0"))

light = [H, H.conjugate, l, l.conjugate, e, e.conjugate, W, B]


def green_basis(max_dimension):
    """The Green's basis of the light fields in d dimensions, with the
    default choices spelled out."""
    return bg.EFT(group, light).green_basis(
        max_dimension,
        scheme=bg.Scheme("NDR", eta=-1, epsilon=-1),
        epsilon_policy="matchmaker",  # where Levi-Civita tensors may appear
    )


def problem(max_dimension):
    """UV: all d <= 4 operators of light + heavy fields, canonical kinetic
    terms, masses MPhi and mH, a free coupling `lam...` for every other
    operator. EFT: the Green's basis of the light fields, one free
    `alpha...` per operator."""
    uv = bg.EFT(group, light + [Phi])
    return uv.matching_problem(
        heavy=[Phi], masses={Phi: "MPhi", H: "mH"},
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
    print("basis: {} operators, {} flavor components".format(basis.count(), basis.count(flavors=True)))
    basis.save(output / "basis.json", indent=1)
    (output / "basis.txt").write_text(basis.to_text())
    (output / "basis.tex").write_text(basis.to_latex())

    matching = problem(max_dimension)
    matching.save(output / "problem.json", indent=1)
    write(matching.feynrules_files(), output)
    print("wrote", ", ".join(sorted(str(path.relative_to(output)) for path in output.iterdir())))


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit("usage: python examples/quickstart.py OUTPUT_DIRECTORY [D]")
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 6)
