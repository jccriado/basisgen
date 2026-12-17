"""One coefficient per Lorentz x gauge invariant (format 0.2, `invariants`)."""

import unittest
import warnings

from basisgen import EFT, Field, algebra, boson, irrep, scalar
from basisgen.ibp import ContentReduction
from basisgen.invariants import Echelon, character, symmetry_text
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS
from basisgen.serialization import to_document
from basisgen.smeft import smeft

QUARKS = {"Q", "u", "d"}


def baryon_number(operator):
    return sum(
        (-1 if field.is_conjugate else 1) * n
        for field, n in operator.content.items() if field.name.rstrip("*") in QUARKS
    )


def smeft_basis(n_flavors, dimension, content_filter=None, max_gamma_rank=3):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return smeft(n_flavors).explicit_operators(
            dimension, ibp=True, epsilon_policy=EpsilonPolicy.MATCHMAKER,
            max_gamma_rank=max_gamma_rank, content_filter=content_filter,
        )


def invariants_of(basis):
    return [
        (key, invariant)
        for key, items in basis.items() for item in items for invariant in item.invariants
    ]


def scalar_reduction(n_fields, n_derivatives):
    phi = Field("phi", scalar, irrep("SU2", "0"), [0], boson, 1, number_of_flavors=2)
    (operator,) = [
        op for op in EFT(algebra("SU2"), [phi]).operators(8)
        if op.content and sum(op.content.values()) == n_fields
    ]
    return ContentReduction(operator, n_derivatives)


class TestJointChoice(unittest.TestCase):
    def test_parameters_unchanged(self):
        """Grouping by invariants keeps the parameters (count_parameters,
        from the sectors, is the sum over the invariants), and each shape
        keeps its multiplicity (asserted by the joint choice)."""
        basis = smeft_basis(3, 6)
        self.assertEqual(basis.count_parameters(), 21835)
        self.assertEqual(
            sum(invariant.n_flavor_components for _, invariant in invariants_of(basis)), 21835
        )
        self.assertEqual(basis.count(), 500)

    def test_smeft_b_conserving(self):
        """The B-conserving d = 6 SMEFT (3 flavors), contents with
        identical fields: 172 operators of the per-shape reduction (one per
        invariant and flavor shape), 106 invariants, all complete, kept in the shapes of the per-shape reduction (the same
        representatives)."""
        basis = smeft_basis(
            3, 6, lambda op: baryon_number(op) == 0 and any(n > 1 for n in op.content.values())
        )
        items = [item for items in basis.values() for item in items]
        self.assertEqual(sum(s.multiplicity for item in items for s in item.sectors), 172)
        invariants = [invariant for item in items for invariant in item.invariants]
        self.assertEqual(len(invariants), 106)
        self.assertTrue(all(invariant.complete for invariant in invariants))
        for item in items:
            by_shape = {}
            for invariant in item.invariants:
                for shapes in invariant.shapes:
                    by_shape.setdefault(shapes, []).append(invariant.representative)
            self.assertEqual(
                by_shape, {s.shapes: sorted(s.representatives) for s in item.sectors}
            )

    def test_mixed_shapes(self):
        """Three or more identical fields with flavors: mixed shapes, and
        invariants that need the projection. The B-violating Q^3 l: 12
        per-shape operators, 7 invariants, 2 complete; phi^3 D^4 and
        phi^4 D^4 (a real scalar, 2 flavors): none complete."""
        basis = smeft_basis(
            3, 6, lambda op: sorted((f.name, n) for f, n in op.content.items()) == [("Q", 3), ("l", 1)]
        )
        for key, items in basis.items():
            (item,) = items
            self.assertEqual(sum(s.multiplicity for s in item.sectors), 12)
            self.assertEqual(len(item.invariants), 7)
            self.assertEqual(sum(invariant.complete for invariant in item.invariants), 2)
        for n_fields, n_operators, n_invariants in ((3, 4, 3), (4, 9, 4)):
            reduction = scalar_reduction(n_fields, 4)
            sectors = reduction.sectors()
            invariants = reduction.invariants(sectors=sectors)
            self.assertEqual(sum(s.multiplicity for s in sectors), n_operators)
            self.assertEqual(len(invariants), n_invariants)
            self.assertFalse(any(invariant.complete for invariant in invariants))
            self.assertEqual(
                sum(i.n_flavor_components for i in invariants),
                sum(s.multiplicity * s.n_flavor_components for s in sectors),
            )

    def test_rank_4(self):
        """With Dirac products up to rank 4 (the default): the B-conserving
        contents with identical fields have 218 per-shape operators and
        130 invariants, all complete; Q^3 l has 20 operators and 13
        invariants, 2 complete."""
        basis = smeft_basis(
            3, 6, lambda op: baryon_number(op) == 0 and any(n > 1 for n in op.content.values()),
            max_gamma_rank=4,
        )
        items = [item for items in basis.values() for item in items]
        self.assertEqual(sum(s.multiplicity for item in items for s in item.sectors), 218)
        invariants = [invariant for item in items for invariant in item.invariants]
        self.assertEqual(len(invariants), 130)
        self.assertTrue(all(invariant.complete for invariant in invariants))
        basis = smeft_basis(
            3, 6, lambda op: sorted((f.name, n) for f, n in op.content.items()) == [("Q", 3), ("l", 1)],
            max_gamma_rank=4,
        )
        for key, items in basis.items():
            (item,) = items
            self.assertEqual(sum(s.multiplicity for s in item.sectors), 20)
            self.assertEqual(len(item.invariants), 13)
            self.assertEqual(sum(invariant.complete for invariant in item.invariants), 2)

    def test_without_ibp(self):
        """The statistics reduction without IBP (relations R = 0)."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            basis = smeft(3).explicit_operators(6)
        for (operator, n), items in basis.items():
            for item in items:
                self.assertEqual(
                    sum(invariant.n_flavor_components for invariant in item.invariants),
                    item.count_parameters(),
                )


class TestHermiticity(unittest.TestCase):
    def real_parameters(self, doc):
        out = 0
        for cls in doc["classes"]:
            for op in cls["operators"]:
                h, n = op["hermiticity"], op["coefficient"]["n_components"]
                out += n if h["kind"] == "self" else 2 * n * h["keep"]
        return out

    def test_real_parameters(self):
        """Hermitian Lagrangians have the basis's real parameters, also
        with mixed shapes."""
        basis = smeft_basis(3, 6)
        self.assertEqual(self.real_parameters(to_document(basis, hermiticity=True)), 21835)
        phi = Field("phi", scalar, irrep("SU2", "0"), [0], boson, 1, number_of_flavors=2)
        basis = EFT(algebra("SU2"), [phi]).explicit_operators(8, ibp=True)
        doc = to_document(basis, hermiticity=True)
        self.assertEqual(self.real_parameters(doc), basis.count_parameters())
        self.assertEqual(basis.count_parameters(), 134)


class TestHelpers(unittest.TestCase):
    def test_characters(self):
        """Murnaghan-Nakayama: the character table of S_4."""
        classes = [(1, 1, 1, 1), (2, 1, 1), (2, 2), (3, 1), (4,)]
        table = {
            (4,): [1, 1, 1, 1, 1],
            (3, 1): [3, 1, -1, 0, -1],
            (2, 2): [2, 0, 2, -1, 0],
            (2, 1, 1): [3, -1, -1, 0, 1],
            (1, 1, 1, 1): [1, -1, 1, 1, -1],
        }
        for shape, row in table.items():
            self.assertEqual([character(shape, c) for c in classes], row)

    def test_symmetry_text(self):
        self.assertEqual(symmetry_text([], [[]]), "")
        self.assertEqual(symmetry_text([["p", "r"]], [[(2,)]]), "p r: sym")
        self.assertEqual(
            symmetry_text([["p", "r", "s"]], [[(3,)], [(2, 1)]], False),
            "p r s: sym + Young[2, 1], incomplete",
        )
        self.assertEqual(
            symmetry_text([["p", "r"], ["s", "t"]], [[(2,), (2,)], [(1, 1), (1, 1)]]),
            "(p r: sym, s t: sym) + (p r: antisym, s t: antisym)",
        )

    def test_echelon(self):
        """Rows with 1 at their pivot and 0 at the other pivots; `reduce`
        leaves nothing at the pivots, and nothing of a vector of the
        span."""
        import random

        for domain, units in [
            (sp.QQ, [1]),
            (sp.QQ_I, [1, sp.I]),
            (RADICALS, [1, sp.I, sp.sqrt(2), sp.sqrt(3)]),
        ]:
            generator = random.Random(7)

            def vector(size=8):
                out = {}
                for index in generator.sample(range(size), generator.randint(1, 4)):
                    value = sp.Rational(generator.randint(-3, 3), generator.randint(1, 3))
                    value = domain.from_sympy(value * generator.choice(units))
                    if value:
                        out[index] = value
                return out

            def combination(vectors):
                out = {}
                for item in vectors:
                    factor = domain.from_sympy(sp.Integer(generator.randint(-2, 2)) * generator.choice(units))
                    for index, value in item.items():
                        out[index] = out.get(index, domain.zero) + factor * value
                return {index: value for index, value in out.items() if value}

            with self.subTest(domain=str(domain)):
                echelon = Echelon(domain)
                vectors = [vector() for _ in range(5)]
                independent = [echelon.add(item) for item in vectors]
                self.assertEqual(len(echelon), sum(independent))
                for pivot, row in echelon.rows.items():
                    self.assertEqual(row[pivot], domain.one)
                    self.assertEqual(min(row), pivot)
                    self.assertFalse(set(row) & (set(echelon.rows) - {pivot}))
                for _ in range(20):
                    self.assertEqual(echelon.reduce(combination(vectors)), {})
                    self.assertFalse(echelon.add(combination(vectors)))
                    other = vector()
                    reduced = echelon.reduce(other)
                    self.assertFalse(set(reduced) & set(echelon.rows))
                    # the difference is in the span
                    difference = {
                        index: other.get(index, domain.zero) - reduced.get(index, domain.zero)
                        for index in set(other) | set(reduced)
                    }
                    self.assertEqual(echelon.reduce({i: v for i, v in difference.items() if v}), {})
                    self.assertEqual(echelon.reduce(reduced), reduced)
                copy = echelon.copy()
                self.assertEqual(copy.rows, echelon.rows)
                while copy.add(vector()) is False:
                    pass
                self.assertEqual(len(copy), len(echelon) + 1)


if __name__ == "__main__":
    unittest.main()
