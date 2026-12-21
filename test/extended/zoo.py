"""A zoo of models for the end-to-end tests: every family of simple
algebras, products, abelian factors, real, pseudoreal and complex irreps,
and every type of field.

A model is (gauge group, fields, maximal dimension). Fields are

    (name, kind, Dynkin labels, charges, flavors, real)

with kind 'S' (scalar), 'L', 'R' (chiral fermions), 'D' (Dirac fermion),
'V' (vector) or 'X' (field strength); the last three entries are optional
(no charges, one flavor, complex). `quick` models are in the default test
set; the others need `--extended`.
"""

import functools
import warnings
from fractions import Fraction

from basisgen import algebra
from basisgen.serialization import simple_factors

from test.extended.common import case
from test.extended.fields import model as build_model

half, third, sixth = Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)


class Model:
    def __init__(self, name, group, specs, dimension, quick=False, note=""):
        self.name, self.group, self.specs = name, group, specs
        self.dimension, self.quick, self.note = dimension, quick, note

    def __repr__(self):
        return self.name

    @functools.cached_property
    def built(self):
        return build_model(self.group, self.specs)

    @property
    def eft(self):
        return self.built[0]

    @property
    def fields(self):
        return self.built[1]

    @property
    def algebra(self):
        return algebra(self.group) if self.group else None

    @functools.lru_cache(maxsize=None)
    def basis(self, dimension=None, **options):
        """The Green's basis (cached), with the options of `EFT.green_basis`."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.eft.green_basis(dimension or self.dimension, **options)

    @functools.lru_cache(maxsize=None)
    def document(self, dimension=None, hermiticity=True):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.basis(dimension).to_document(hermiticity=hermiticity)

    def contents(self, dimension=None):
        """The neutral field contents [(FieldContent, number of derivatives)]
        up to the dimension."""
        dimension = dimension or self.dimension
        out = []
        for operator in self.eft.operators(dimension):
            if not operator.content or not operator.is_neutral:
                continue
            for n in range(int(dimension - operator.dimension + 1e-9) + 1):
                out.append((operator, n))
        return out


MODELS = [
    # no gauge group, abelian factors
    Model("real scalar", "", [("a", "S", "", (), 1, True)], 6, quick=True),
    Model("two real scalars", "", [("a", "S", "", (), 1, True), ("b", "S", "", (), 1, True)], 4, quick=True),
    Model("complex scalar, no charge", "", [("a", "S", "")], 4, quick=True,
          note="a complex field without any charge: nothing forbids a a, a a a, ..."),
    Model("real scalar and neutral fermions", "",
          [("a", "S", "", (), 1, True), ("Nu", "L", "", (), 2)], 5, quick=True),
    Model("scalar QED", "", [("phi", "S", "", (1,)), ("B", "X", "", (0,))], 6, quick=True),
    Model("QED", "", [("e", "D", "", (-1,)), ("B", "X", "", (0,))], 5, quick=True),
    Model("QED, three flavors", "", [("e", "D", "", (-1,), 3), ("B", "X", "", (0,))], 6),
    Model("chiral U(1)", "", [("l", "L", "", (1,), 2), ("r", "R", "", (2,)), ("phi", "S", "", (1,)),
                             ("B", "X", "", (0,))], 5, quick=True),
    Model("U(1) x U(1)", "", [("a", "S", "", (1, 0)), ("b", "S", "", (0, 1)), ("c", "L", "", (1, -1), 2),
                             ("B", "X", "", (0, 0))], 4, quick=True),
    Model("U(1)^3", "", [("a", "S", "", (1, 0, -1)), ("b", "S", "", (0, 1, 1)), ("c", "S", "", (1, 1, 0)),
                         ("f", "L", "", (half, -third, 0), 2)], 4),
    Model("fractional charges", "", [("a", "S", "", (third,)), ("b", "S", "", (-2 * third,)),
                                    ("f", "R", "", (sixth,))], 5),
    Model("abelian vectors", "", [("Vec", "V", "", (1,)), ("Zp", "V", "", (0,), 1, True), ("phi", "S", "", (1,))], 4,
          quick=True),
    Model("Proca", "", [("Zp", "V", "", (), 1, True)], 6),
    Model("Dirac and Majorana-like", "", [("psi", "D", "", (1,)), ("Nu", "R", "", (0,)), ("phi", "S", "", (1,))], 5),
    # SU(2)
    Model("SU(2) doublet", "SU2", [("H", "S", "1"), ("W", "X", "2")], 6, quick=True),
    Model("SU(2) real triplet", "SU2", [("Tri", "S", "2", (), 1, True), ("W", "X", "2")], 6, quick=True),
    Model("SU(2) complex triplet and doublet", "SU2", [("Tri", "S", "2", (1,)), ("H", "S", "1", (half,))], 4,
          quick=True),
    Model("SU(2) quartet", "SU2", [("Qua", "S", "3", (1,)), ("H", "S", "1", (third,))], 4, quick=True),
    Model("two real triplets", "SU2", [("Tri", "S", "2", (), 2, True), ("W", "X", "2")], 4, quick=True,
          note="a real field with flavors"),
    Model("two neutral doublets", "SU2", [("H", "S", "1", (), 2)], 4, quick=True,
          note="pseudoreal and neutral: H H is antisymmetric in flavor"),
    Model("complex neutral triplet", "SU2", [("Tri", "S", "2")], 4, quick=True,
          note="complex, in a real irrep and without charges: Tri Tri, Tri Tri*, Tri* Tri* are all allowed"),
    Model("SU(2) real 5-plet", "SU2", [("Fiv", "S", "4", (), 1, True), ("W", "X", "2")], 5),
    Model("SU(2) 6-plet and 7-plet", "SU2", [("S6", "S", "5", (1,)), ("S7", "S", "6", (), 1, True)], 4),
    Model("SU(2) fermions", "SU2", [("l", "L", "1", (-half,), 2), ("e", "R", "0", (-1,)), ("H", "S", "1", (half,)),
                                    ("W", "X", "2")], 5),
    Model("SU(2) adjoint fermion", "SU2", [("lam", "L", "2"), ("W", "X", "2")], 6),
    Model("SU(2) Dirac doublet and triplet", "SU2", [("psi", "D", "1", (1,), 2), ("chi", "D", "2", (0,)),
                                                    ("H", "S", "1", (1,))], 5),
    Model("SU(2) vector triplet", "SU2", [("Vec", "V", "2", (), 1, True), ("H", "S", "1")], 4, quick=True),
    Model("SU(2) vector doublet", "SU2", [("Vec", "V", "1", (half,)), ("H", "S", "1", (half,)), ("W", "X", "2")], 4),
    # SU(3)
    Model("QCD", "SU3", [("q", "D", "1 0"), ("G", "X", "1 1")], 5, quick=True),
    Model("QCD, dimension 6", "SU3", [("q", "D", "1 0", (), 2), ("G", "X", "1 1")], 6),
    Model("SU(3) triplet scalar", "SU3", [("phi", "S", "1 0"), ("G", "X", "1 1")], 6, quick=True),
    Model("SU(3) sextet", "SU3", [("phi", "S", "2 0"), ("t", "S", "1 0"), ("G", "X", "1 1")], 4),
    Model("SU(3) real octet", "SU3", [("phi", "S", "1 1", (), 1, True), ("G", "X", "1 1")], 4, quick=True),
    Model("SU(3) octets", "SU3", [("phi", "S", "1 1", (), 1, True), ("chi", "S", "1 1", (1,)),
                                 ("lam", "L", "1 1")], 4),
    Model("SU(3) decuplet", "SU3", [("phi", "S", "3 0"), ("t", "S", "1 0")], 4),
    Model("SU(3) 15 and 15'", "SU3", [("a", "S", "2 1"), ("t", "S", "1 0")], 4),
    Model("gluinos and two real octets", "SU3", [("lam", "L", "1 1", (), 2), ("phi", "S", "1 1", (), 2, True)], 4,
          note="fermions and flavored real scalars in a real irrep"),
    Model("SU(3) real 27", "SU3", [("phi", "S", "2 2", (), 1, True)], 3),
    Model("SU(3) chiral", "SU3", [("q", "L", "1 0", (third,), 2), ("u", "R", "1 0", (third,)),
                                 ("s", "S", "2 0", (2 * third,)), ("G", "X", "1 1")], 5),
    Model("SU(3) baryons", "SU3", [("q", "L", "1 0", (), 3)], 6, note="q q q l-like operators need another field"),
    Model("SU(3) vector octet", "SU3", [("Vec", "V", "1 1", (), 1, True), ("t", "S", "1 0")], 4),
    # higher SU(N)
    Model("SU(4) fundamental", "SU4", [("phi", "S", "1 0 0"), ("G", "X", "1 0 1")], 4, quick=True),
    Model("SU(4) real sextet", "SU4", [("phi", "S", "0 1 0", (), 1, True), ("f", "S", "1 0 0")], 4),
    Model("SU(4) complex sextet", "SU4", [("phi", "S", "0 1 0", (1,)), ("G", "X", "1 0 1")], 4),
    Model("SU(4) fermions", "SU4", [("f", "L", "1 0 0"), ("a", "L", "0 1 0"), ("phi", "S", "1 0 0")], 4),
    Model("SU(4) symmetric and adjoint", "SU4", [("s", "S", "2 0 0"), ("Adj", "S", "1 0 1", (), 1, True)], 4),
    Model("SU(5) GUT", "SU5", [("H", "S", "1 0 0 0"), ("Ten", "L", "0 1 0 0", (), 2), ("Fb", "L", "0 0 0 1", (), 2),
                               ("G", "X", "1 0 0 1")], 4),
    Model("SU(5) adjoint", "SU5", [("Sig", "S", "1 0 0 1", (), 1, True), ("H", "S", "1 0 0 0")], 4),
    Model("SU(6) pseudoreal 20", "SU6", [("phi", "S", "0 0 1 0 0", (), 2), ("f", "S", "1 0 0 0 0")], 3,
          note="phi phi is antisymmetric: it needs two flavors"),
    # orthogonal
    Model("SO(5) vector", "SO5", [("phi", "S", "1 0", (), 1, True), ("AA", "X", "0 2")], 4, quick=True),
    Model("SO(5) spinor", "SO5", [("phi", "S", "0 1"), ("v", "S", "1 0", (), 1, True)], 4, quick=True),
    Model("SO(5) fermions", "SO5", [("psi", "L", "0 1"), ("v", "S", "1 0", (), 1, True), ("AA", "X", "0 2")], 5),
    Model("SO(7)", "SO7", [("v", "S", "1 0 0", (), 1, True), ("s", "S", "0 0 1", (), 1, True)], 4),
    Model("SO(7) fermions", "SO7", [("psi", "L", "0 0 1"), ("v", "S", "1 0 0", (), 1, True)], 4),
    Model("SO(8) triality", "SO8", [("v", "S", "1 0 0 0", (), 1, True), ("s", "S", "0 0 1 0", (), 1, True),
                                    ("c", "S", "0 0 0 1", (), 1, True)], 4),
    Model("SO(9)", "SO9", [("v", "S", "1 0 0 0", (), 1, True), ("s", "S", "0 0 0 1", (), 1, True)], 3),
    Model("SO(10) GUT", "SO10", [("psi", "L", "0 0 0 0 1", (), 2), ("H", "S", "1 0 0 0 0", (), 1, True)], 4),
    Model("SO(10) complex 10", "SO10", [("H", "S", "1 0 0 0 0", (1,))], 4),
    # symplectic
    Model("Sp(4) fundamental", "Sp4", [("phi", "S", "1 0"), ("AA", "X", "2 0")], 4, quick=True),
    Model("Sp(4) real 5", "Sp4", [("phi", "S", "0 1", (), 1, True), ("f", "S", "1 0")], 4),
    Model("Sp(4) real 14", "Sp4", [("phi", "S", "0 2", (), 1, True)], 4),
    Model("Sp(6)", "Sp6", [("f", "S", "1 0 0"), ("a", "S", "0 1 0", (), 1, True)], 4),
    Model("Sp(6) pseudoreal 14", "Sp6", [("phi", "S", "0 0 1")], 4),
    Model("Sp(8)", "Sp8", [("f", "S", "1 0 0 0")], 4),
    # exceptional
    Model("G2", "G2", [("phi", "S", "0 1", (), 1, True), ("AA", "X", "1 0")], 4, quick=True),
    Model("G2 fermions", "G2", [("psi", "L", "0 1"), ("phi", "S", "0 1", (), 1, True)], 4),
    Model("G2 complex 7", "G2", [("phi", "S", "0 1", (1,))], 4),
    Model("F4", "F4", [("phi", "S", "0 0 0 1", (), 1, True)], 3),
    Model("E6", "E6", [("phi", "S", "1 0 0 0 0 0")], 3),
    Model("E7", "E7", [("phi", "S", "0 0 0 0 0 1 0")], 2),
    # products
    Model("bidoublet", "SU2 x SU2", [("Phi", "S", "1 1", (), 1, True), ("WL", "X", "2 0"), ("WR", "X", "0 2")], 4,
          quick=True),
    Model("real bi-triplet", "SU2 x SU2", [("Phi", "S", "2 2", (), 1, True), ("h", "S", "1 1", (), 1, True)], 4,
          note="real x real and pseudoreal x pseudoreal real fields"),
    Model("SU(3) x SU(2) real (8, 3)", "SU3 x SU2", [("Phi", "S", "1 1 2", (), 1, True), ("H", "S", "0 0 1", (half,))], 4),
    Model("complex bidoublet", "SU2 x SU2", [("Phi", "S", "1 1", (1,)), ("l", "L", "1 0", (-1,)),
                                            ("r", "R", "0 1", (-1,))], 4),
    Model("left-right", "SU2 x SU2", [("lL", "L", "1 0", (-half,), 2), ("lR", "R", "0 1", (-half,), 2),
                                     ("Phi", "S", "1 1", (), 1, True), ("Del", "S", "0 2", (1,))], 4),
    Model("leptoquark", "SU3 x SU2", [("S1", "S", "1 0 2", (third,)), ("q", "L", "1 0 1", (sixth,)),
                                     ("l", "L", "0 0 1", (-half,))], 4, quick=True),
    Model("standard model, one flavor", "SU3 x SU2",
          [("q", "L", "1 0 1", (sixth,)), ("u", "R", "1 0 0", (2 * third,)), ("d", "R", "1 0 0", (-third,)),
           ("l", "L", "0 0 1", (-half,)), ("e", "R", "0 0 0", (-1,)), ("H", "S", "0 0 1", (half,)),
           ("G", "X", "1 1 0", (0,)), ("W", "X", "0 0 2", (0,)), ("B", "X", "0 0 0", (0,))], 5),
    Model("Pati-Salam", "SU4 x SU2 x SU2", [("FL", "L", "1 0 0 1 0"), ("FR", "R", "1 0 0 0 1"),
                                           ("Phi", "S", "0 0 0 1 1", (), 1, True)], 4),
    Model("trinification", "SU3 x SU3 x SU3", [("a", "S", "1 0 0 1 0 0"), ("b", "S", "0 0 1 0 0 1"),
                                              ("c", "S", "0 1 0 0 1 0")], 3),
    Model("SU(3) x SO(5)", "SU3 x SO5", [("a", "S", "1 0 1 0"), ("b", "S", "0 0 0 1"), ("c", "S", "1 0 0 1")], 4),
    Model("SU(2) x Sp(4)", "SU2 x Sp4", [("Phi", "S", "1 1 0", (), 1, True), ("h", "S", "1 0 0")], 4),
    Model("SU(2)^3", "SU2 x SU2 x SU2", [("a", "S", "1 1 0", (), 1, True), ("b", "S", "0 1 1", (), 1, True),
                                         ("c", "S", "1 0 1", (), 1, True)], 4),
    Model("G2 x SU(2)", "G2 + A1", [("a", "S", "0 1 1"), ("b", "S", "0 0 1")], 4,
          note="exceptional algebras in products need the Cartan names"),
]

BY_NAME = {model.name: model for model in MODELS}
assert len(BY_NAME) == len(MODELS)


def gauged(model):
    """The model with a field strength for each factor that has none: the
    gauge theory of its group, as the counterterms need (a factor with no
    field strength is a global symmetry, with no counterterms). The added
    field strengths are `Fg<n>` (the n-th simple factor) and `Fa<n>`
    (abelian: the n-th abelian field strength is that of the n-th U(1))."""
    factors = simple_factors(model.algebra)
    ranks = [factor.rank for factor in factors]
    n_charges = max((len(spec[3]) for spec in model.specs if len(spec) > 3), default=0)

    def per_factor(labels):
        values = [int(value) for value in labels.split()]
        out, start = [], 0
        for rank in ranks:
            out.append(values[start:start + rank])
            start += rank
        return out

    gauged_simple, n_abelian = set(), 0
    for spec in model.specs:
        if spec[1] == "X":
            charged = [k for k, labels in enumerate(per_factor(spec[2])) if any(labels)]
            gauged_simple.update(charged)
            n_abelian += not charged
    zero = [[0] * rank for rank in ranks]
    added = []
    for index, factor in enumerate(factors):
        if index not in gauged_simple:
            labels = [list(factor.highest_root.components) if k == index else row for k, row in enumerate(zero)]
            added.append(("Fg%d" % (index + 1), "X", " ".join(str(v) for row in labels for v in row),
                          (0,) * n_charges))
    for k in range(n_abelian, n_charges):
        added.append(("Fa%d" % (k + 1), "X", " ".join("0" for row in zero for _ in row), (0,) * n_charges))
    if not added:
        return model
    return Model(model.name, model.group, list(model.specs) + added, model.dimension, model.quick, model.note)


def model_cases(select=lambda model: True, quick=None):
    """pytest parameters, one per model. `quick`: names in the default set
    (default: the models marked quick)."""
    return [
        case(model, ext=not (model.quick if quick is None else model.name in quick), id=model.name)
        for model in MODELS if select(model)
    ]
