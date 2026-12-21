"""BasisGen: operator bases of effective field theories, and the group
theory behind them.

Use it as `import basisgen as bg`. It does two things.

**Group theory.** Irreps of semisimple Lie algebras, the decomposition of
their products, and their invariant tensors:

```python
import basisgen as bg

octet = bg.irrep("SU3", "1 1")
print(octet * octet)                             # the decomposition
print((octet * octet * octet).count_singlets())  # 2 invariants
print(bg.singlets([octet, octet, octet]))        # f^ABC and d^ABC
```

**Effective field theories.** Define the symmetries and the fields, make
an `EFT`, and ask it for a basis of operators:

```python
G = bg.algebra("SU2")
H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [1/2])
l = bg.Field("l", bg.L_spinor, bg.irrep(G, "1"), [-1/2], number_of_flavors=3)
W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
eft = bg.EFT(G, [H, H.conjugate, l, l.conjugate, W])

basis = eft.green_basis(6)        # in d dimensions, in a choice of scheme
basis = eft.counterterm_basis(4)  # the BMHV counterterms
basis = eft.green_basis_4D(6)     # in 4D, off shell
basis = eft.on_shell_basis(6)     # in 4D, on shell

print(basis)                      # the operators
print(basis.count(), basis.count(flavors=True))
```

Every basis prints its operators and has `count()` (the number of
operators; `count(flavors=True)`: that of their flavor components;
`count(by_class=True)`: the numbers of each class of operators),
`to_text()`, `to_latex()`, `to_document()` and `save()`.
`eft.invariants(6)` gives the counts of the 4D bases without building the
operators, and `eft.matching_problem(heavy, masses)` the matching problem
of the theory onto the EFT of its light fields. The document of a basis
(`to_document()`, a `Document`) is the data that other tools read, and
makes the Lagrangians on its operators and their FeynRules models.

The names below are all a script needs for this. The values of options
are given by name (`scheme="BMHV"`, `epsilon_policy="never"`). The
results are objects of these classes:

- `basisgen.group_theory.Irrep`, `basisgen.group_theory.IrrepCounter` and
  `basisgen.group_theory.Singlets`: irreps, their products and their
  singlets.
- `basisgen.explicit_basis.ExplicitBasis`: the bases in $d$ dimensions.
- `basisgen.four_dimensions.FourDimensionalBasis`: the bases in 4D and
  their relations.
- `basisgen.matching.MatchingProblem`: matching problems.

`basisgen.standard_model` has the SM fields and the SMEFT
(`bg.standard_model.smeft()`).
"""

from basisgen.coefficients import singlet_coefficients
from basisgen.eft import EFT, Field, FieldContent, Operator
from basisgen.explicit import Gamma5Scheme, Scheme
from basisgen.group_theory import singlets
from basisgen.lorentz import (
    Dirac_spinor,
    L_spinor,
    L_tensor,
    R_spinor,
    R_tensor,
    field_strength,
    lorentz_algebra,
    scalar,
    vector
)
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.matching import matching_problem
from basisgen.serialization import Document
from basisgen.standard_model import smeft
from basisgen.shortcuts import (
    algebra,
    boson,
    conjugate,
    dual,
    fermion,
    irrep,
    standard
)

# the modules of the public API, so that `bg.<module>.<name>` works
from basisgen import (  # noqa: E402
    counterterms,
    eft,
    explicit,
    explicit_basis,
    feynrules,
    four_dimensions,
    group_theory,
    lorentz,
    lorentz_structures,
    matching,
    models,
    serialization,
    standard_model,
    theory,
)

# The top level is what a script types by name. The other names imported
# above can still be imported from here, as before, but are not part of it:
# - the values of options, which are given by name: `boson`, `fermion`
#   (`"boson"`, ...), `standard`, `dual` (= `conjugate`), `Gamma5Scheme`,
#   `EpsilonPolicy`;
# - `FieldContent` (made by multiplying fields) and `Operator`, its name in
#   BasisGen 1;
# - `smeft` (`standard_model.smeft`) and `matching_problem` (the function
#   behind `EFT.matching_problem`);
# - `L_tensor`, `R_tensor`, `lorentz_algebra` and `singlet_coefficients`
#   (the singlets in BasisGen's weight bases), of BasisGen 1.
__all__ = [
    # groups and irreps
    "algebra",
    "irrep",
    "singlets",
    # fields
    "Field",
    "scalar",
    "L_spinor",
    "R_spinor",
    "Dirac_spinor",
    "vector",
    "field_strength",
    # theories and their bases
    "EFT",
    "Scheme",
    # reading operator documents
    "Document",
]
