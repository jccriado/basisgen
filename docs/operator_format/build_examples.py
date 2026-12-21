"""Build examples.json for the operator format from BasisGen output.

Classes of SMEFT with 3 flavors: the Weinberg operator, W^3, the
four-fermion operators of u u* d d* (with C pairings; a self-conjugate
class with hermitian and non-hermitian operators) and Q^3 l (mixed flavor
shapes, complete and incomplete coefficients). G and B are among the
fields so that no gauge factor is read as a global symmetry. The document is written by
`basisgen.serialization.to_document` with the hermiticity analysis and
validated against the package schema
(`basisgen/schema/operators.schema.json`) and the semantic checks.

Run from the project root:
    python docs/operator_format/build_examples.py
"""

import json
import pathlib
import sys

from basisgen import EFT
from basisgen.serialization import (
    invariance_errors,
    select_classes,
    to_document,
    validate,
)
from basisgen.standard_model import (
    B, G, L, Lc, Q, Qc, W, d, dc, phi, phic, sm_gauge_algebra, u, uc,
)

HERE = pathlib.Path(__file__).parent
CONTENTS = [
    {("phi", False, 2), ("l", False, 2)},
    {("W", False, 3)},
    {("u", False, 1), ("u", True, 1), ("d", False, 1), ("d", True, 1)},
    {("Q", False, 3), ("l", False, 1)},
]


def main():
    eft = EFT(sm_gauge_algebra, [
        phi, phic, B, W, G, Q(3), Qc(3), u(3), uc(3), d(3), dc(3), L(3), Lc(3),
    ])
    basis = eft.explicit_operators(6, ibp=True)
    doc = select_classes(
        to_document(basis, hermiticity=True),
        lambda cls: {
            (item["field"], item["conjugate"], item["multiplicity"]) for item in cls["content"]
        } in CONTENTS,
    )
    doc["generator"].pop("commit", None)  # the example does not depend on a checkout
    errors = validate(doc) + invariance_errors(doc)
    if errors:
        print("\n".join(errors))
        sys.exit(1)
    (HERE / "examples.json").write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
    print("examples.json written: {} classes, {} operators; checks pass".format(
        len(doc["classes"]), sum(len(cls["operators"]) for cls in doc["classes"])))


if __name__ == "__main__":
    main()
