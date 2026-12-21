import json
import unittest
import warnings
from unittest import mock

from basisgen import EFT, Field, algebra, boson, irrep, scalar, serialization
from basisgen.printers import LatexPrinter, TextPrinter
from basisgen.serialization import (
    exact,
    exact_inverse,
    Document,
    gell_mann_chevalley,
    intertwiner,
    invariance_errors,
    parse_exact,
    schema_errors,
    select_classes,
    to_document,
    validate,
)
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS, CoercionFailed
from basisgen.standard_model import smeft


def expressions(basis, printer):
    return [
        expression
        for items in basis.values()
        for item in items
        for expression in item.expressions(printer)
    ]


class TestExactNumbers(unittest.TestCase):
    def test_round_trip(self):
        for value in [0, 1, -sp.Rational(1, 2), sp.sqrt(3) / 6, sp.I / 2,
                      1 - sp.sqrt(2) * sp.I / 2, -sp.sqrt(6) / 3 + sp.Rational(2, 3)]:
            with self.subTest(value=value):
                text = exact(value)
                self.assertEqual(sp.simplify(parse_exact(text) - value), 0)

    def test_format(self):
        self.assertEqual(exact(sp.sqrt(3) / 6), "1/6*sqrt(3)")
        self.assertEqual(exact(-sp.I / 2), "-1/2*I")
        with self.assertRaises(ValueError):
            parse_exact("1/2 x")

    def test_order_of_terms(self):
        """Real terms before imaginary ones, by the number under the root."""
        cases = [
            (sp.sqrt(6) * sp.I / 3 - sp.sqrt(2) + sp.Rational(1, 2) - sp.I + sp.sqrt(3) / 2,
             "1/2 - 1*sqrt(2) + 1/2*sqrt(3) - 1*I + 1/3*sqrt(6)*I"),
            (sp.sqrt(8) / sp.sqrt(3), "2/3*sqrt(6)"),
            (sp.sqrt(2) * sp.sqrt(3) - sp.sqrt(6), "0"),
            (sp.Rational(-3, 4), "-3/4"),
            (-sp.sqrt(15) * sp.I / 4 - sp.sqrt(5) / 10, "-1/10*sqrt(5) - 1/4*sqrt(15)*I"),
        ]
        for value, text in cases:
            self.assertEqual(exact(value), text)
        # the same text for the numbers that are not written as sums of
        # square roots (floats), which take the slow way
        with mock.patch.object(type(RADICALS), "from_sympy", side_effect=CoercionFailed("")):
            for value, text in cases:
                self.assertEqual(exact(value), text)
        self.assertEqual(exact(0.5), "1/2")
        self.assertEqual(exact(sp.sqrt(2).evalf() * sp.sqrt(2)), "2")


class TestExactMatrices(unittest.TestCase):
    def test_inverse(self):
        for matrix in [
            sp.Matrix([[2, 1], [1, 1]]),
            sp.Matrix([[1, sp.I], [sp.I / 2, 3]]),
            sp.Matrix([[sp.sqrt(2), 1, 0], [1, sp.sqrt(3) * sp.I, 0], [0, sp.sqrt(6) / 2, 1 / sp.sqrt(2)]]),
            sp.eye(4) * sp.sqrt(5) / 3,
        ]:
            with self.subTest(matrix=matrix):
                inverse = exact_inverse(matrix)
                self.assertEqual((inverse * matrix).applyfunc(sp.expand), sp.eye(matrix.rows))
                self.assertEqual((inverse - matrix.inv()).applyfunc(sp.simplify), sp.zeros(*matrix.shape))

    def test_intertwiner(self):
        """U s = t U, with 1 at its last non-zero entry."""
        change = sp.Matrix([[0, sp.sqrt(2), 0], [1, 0, sp.I], [0, 0, sp.sqrt(3) / 2]])
        source = [m for triple in gell_mann_chevalley(3, "F") for m in triple]
        target = [(change * m * change.inv()).applyfunc(sp.expand) for m in source]
        u = intertwiner(source, target)
        for s, t in zip(source, target):
            self.assertEqual((u * s - t * u).applyfunc(sp.expand), sp.zeros(3, 3))
        self.assertEqual((u - change / change[2, 2]).applyfunc(sp.expand), sp.zeros(3, 3))
        self.assertEqual([entry for entry in u if entry != 0][-1], 1)
        with self.assertRaisesRegex(ValueError, "no unique intertwiner"):
            intertwiner(source[:1], target[:1])
        fundamental = [m for triple in gell_mann_chevalley(3, "F") for m in triple]
        conjugate = [m for triple in gell_mann_chevalley(3, "Fbar") for m in triple]
        with self.assertRaisesRegex(ValueError, "0 solutions"):
            intertwiner(fundamental, conjugate)


class TestSMEFTDocuments(unittest.TestCase):
    """Validation and round trip (printing from the document equals printing
    from the basis) on SMEFT d <= 6, with the operators as the reduction
    chose them (`hermiticity=False`)."""

    @classmethod
    def setUpClass(cls):
        cls.cases = {}
        for flavors, ibp in [(1, False), (1, True), (3, True)]:
            basis = smeft(flavors).explicit_operators(6, ibp=ibp)
            cls.cases[(flavors, ibp)] = (basis, to_document(basis, hermiticity=False))

    def test_valid(self):
        for key, (_, doc) in self.cases.items():
            with self.subTest(case=key):
                self.assertEqual(schema_errors(doc), [])
                self.assertEqual(validate(doc), [])
                self.assertEqual(invariance_errors(doc), [])

    def test_round_trip(self):
        for key, (basis, doc) in self.cases.items():
            with self.subTest(case=key):
                loaded = Document.load(json.dumps(doc))
                self.assertEqual(loaded.count(), basis.count())
                self.assertEqual(loaded.count(flavors=True), basis.count(flavors=True))
                for printer in (TextPrinter(), LatexPrinter()):
                    self.assertEqual(loaded.expressions(printer), expressions(basis, printer))

    def test_hermitian_counts(self):
        """The document with hermitian operators (the default modulo IBP)
        writes a pair of a self-conjugate class once, and has the counts of
        the basis."""
        for key, (basis, doc) in self.cases.items():
            if not key[1]:
                continue
            with self.subTest(case=key):
                hermitian = Document.load(to_document(basis))
                self.assertTrue(hermitian.doc["options"]["hermiticity"])
                self.assertLess(
                    len(list(hermitian.operators())), len(list(Document.load(doc).operators()))
                )
                self.assertEqual(hermitian.count(), basis.count())
                self.assertEqual(hermitian.count(flavors=True), basis.count(flavors=True))
                self.assertEqual(hermitian.count(by_class=True), Document.load(doc).count(by_class=True))
                self.assertEqual(
                    hermitian.count(flavors=True, by_class=True), Document.load(doc).count(flavors=True, by_class=True)
                )

    def test_regenerable(self):
        basis, doc = self.cases[(3, True)]
        self.assertEqual(to_document(basis, hermiticity=False)["classes"], doc["classes"])
        self.assertTrue(doc["options"]["ibp"])
        self.assertEqual(doc["options"]["max_dimension"], "6")

    def test_named_tensors(self):
        _, doc = self.cases[(3, True)]
        self.assertEqual(
            sorted(doc["tensors"]),
            ["T_SU3", "eps_SU2", "eps_SU3", "epsbar_SU2", "epsbar_SU3",
             "f_SU2", "f_SU3", "sigma_SU2"],
        )
        reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        self.assertEqual(reps["SU2_2"]["generators"], {"tensor": "sigma_SU2", "scale": "1/2"})
        self.assertEqual(reps["SU3_8"]["basis"], "adjoint")

    def test_coefficients(self):
        _, doc = self.cases[(3, True)]
        loaded = Document.load(doc)
        weinberg = [
            op for cls, op in loaded.operators()
            if {(c["field"], c["conjugate"], c["multiplicity"]) for c in cls["content"]}
            == {("phi", False, 2), ("l", False, 2)}
            and cls["n_derivatives"] == 0
        ]
        self.assertEqual(len(weinberg), 1)
        coefficient = weinberg[0]["coefficient"]
        self.assertEqual(coefficient["indices"], ["s", "t"])
        self.assertEqual(
            coefficient["symmetry"], {"groups": [["s", "t"]], "shapes": [[[2]]], "complete": True}
        )
        self.assertEqual(coefficient["n_components"], 6)
        names = [op["coefficient"]["name"] for _, op in loaded.operators()]
        self.assertEqual(len(names), len(set(names)))
        self.assertIn("phi2l2_1", names)

    def test_symmetry_checked(self):
        """The shapes partition the groups, and n_components is their
        sum."""
        _, doc = self.cases[(3, True)]
        broken = json.loads(json.dumps(doc))
        for cls in broken["classes"]:
            for op in cls["operators"]:
                if op["coefficient"]["symmetry"]["groups"]:
                    op["coefficient"]["n_components"] += 1
                    break
            else:
                continue
            break
        self.assertTrue(any("n_components" in e for e in validate(broken)))

    def test_broken_documents(self):
        _, doc = self.cases[(1, False)]
        broken = json.loads(json.dumps(doc))
        monomial = broken["classes"][0]["operators"][0]["terms"][0]["monomial"]
        monomial["slots"][0]["gauge"] = {"SU2": "zz"}
        self.assertTrue(validate(broken))
        broken = json.loads(json.dumps(doc))
        broken["tensors"]["eps_SU2"]["components"][0][1] = "5"
        self.assertTrue(invariance_errors(broken))

    def test_variation(self):
        """The variation of a tensor under a generator, with the numbers
        of `RADICALS` and with any others."""
        half = sp.Rational(1, 2)
        sigma_3 = sp.Matrix([[half, 0], [0, -half]])
        sigma_1 = sp.Matrix([[0, half], [half, 0]])
        for scale in (1, sp.sqrt(2) * sp.I / 3, sp.cbrt(2)):
            epsilon = {(0, 1): scale, (1, 0): -scale}
            symmetric = {(0, 1): scale, (1, 0): scale}
            with self.subTest(scale=scale):
                for generator in (sigma_3, sigma_1):
                    acting = [(0, generator), (1, generator)]
                    self.assertFalse(serialization._varies(epsilon, acting))
                self.assertFalse(serialization._varies(symmetric, [(0, sigma_3), (1, sigma_3)]))
                self.assertTrue(serialization._varies(symmetric, [(0, sigma_1), (1, sigma_1)]))
                self.assertTrue(serialization._varies(epsilon, [(0, sigma_1)]))
        numbers, vanishes = serialization._exact_numbers([sp.sqrt(2), sp.cbrt(2)])
        self.assertEqual(numbers, [sp.sqrt(2), sp.cbrt(2)])
        self.assertTrue(vanishes(sp.cbrt(2) * sp.cbrt(4) - 2))
        numbers, vanishes = serialization._exact_numbers([sp.sqrt(2), half])
        self.assertTrue(all(RADICALS.of_type(number) for number in numbers))
        self.assertTrue(vanishes(numbers[0] * numbers[0] - 4 * numbers[1]))


class TestComponentTensors(unittest.TestCase):
    """Irreps without named tensors are given in the weight basis; su(N)
    fundamental indices of their tensors are converted to the Gell-Mann
    realisation, so every representation has one basis."""

    def test_quartet(self):
        H = Field(name="H", lorentz_irrep=scalar, internal_irrep=irrep("SU2", "1"),
                  charges=[1], statistics=boson, dimension=1)
        S = Field(name="S4", lorentz_irrep=scalar, internal_irrep=irrep("SU2", "3"),
                  charges=[3], statistics=boson, dimension=1)
        eft = EFT(algebra("SU2"), [H, H.conjugate, S, S.conjugate])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            basis = eft.explicit_operators(4, ibp=True)
        doc = to_document(basis, hermiticity=False)
        self.assertEqual(validate(doc), [])
        self.assertEqual(invariance_errors(doc), [])
        reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        self.assertEqual(reps["SU2_4"]["provenance"], "weight")
        self.assertEqual(reps["SU2_2"]["provenance"], "gell-mann")
        mixed = [
            tensor["indices"] for tensor in doc["tensors"].values()
            if tensor["kind"] == "components" and "SU2_2" in tensor["indices"]
        ]
        self.assertIn(["SU2_2", "SU2_2", "SU2_2", "SU2_4*"], mixed)
        self.assertIn(["SU2_2", "SU2_2*", "SU2_4", "SU2_4*"], mixed)
        # the document numbers its tensors in components c1, c2, ... and
        # writes an identity as a contracted index: the basis prints
        # `S4[a] S4*[b] c1[a,b]`, with the symbols of each class
        printed = Document.load(doc).expressions()
        self.assertEqual(len(printed), len(expressions(basis, TextPrinter())))
        self.assertIn(("S4[a] S4*[a]", ""), printed)
        symbols = [t["symbol"] for t in doc["tensors"].values() if t["kind"] == "components"]
        self.assertEqual(sorted(symbols, key=lambda s: int(s[1:])),
                         ["c%d" % k for k in range(1, len(symbols) + 1)])

    def test_many_factors(self):
        """The gauge labels of a fourth simple factor are not those of the
        first one."""
        group = "SU2 x SU2 x SU2 x SU2"
        X = Field("X", scalar, irrep(group, "1 0 0 1"), [1], boson, 1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            basis = EFT(algebra(group), [X, X.conjugate]).explicit_operators(4, ibp=True)
        doc = to_document(basis)
        self.assertEqual(validate(doc), [])
        slots = doc["classes"][0]["operators"][0]["terms"][0]["monomial"]["slots"]
        self.assertEqual(slots[0]["gauge"], {"SU2": "a", "SU24": "a1"})

    def test_select_classes(self):
        basis = smeft(1).explicit_operators(6, ignore_lower_dimension=True)
        doc = select_classes(
            to_document(basis),
            lambda cls: [(c["field"], c["multiplicity"]) for c in cls["content"]] == [("W", 3)],
        )
        self.assertEqual(len(doc["classes"]), 1)
        self.assertEqual(sorted(doc["tensors"]), ["T_SU3", "f_SU2", "f_SU3", "sigma_SU2"])
        self.assertEqual(validate(doc), [])


if __name__ == "__main__":
    unittest.main()
