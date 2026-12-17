import pathlib
import shutil
import subprocess
import tempfile
import unittest
import warnings

from basisgen import EFT, Field, algebra, boson, fermion, irrep, scalar
from basisgen.explicit_basis import green_basis
from basisgen.feynrules import (
    Conventions,
    ModelWriter,
    TermWriter,
    _Symbols,
    check_export_options,
    mathematica_number,
    write_feynrules_model,
)
from basisgen.optional_sympy_import import sp
from basisgen.lorentz import Chirality, spinor_type
from basisgen.serialization import to_document, validate
from basisgen.smeft import smeft
from basisgen.theory import free_theory

from test.feynrules_eval import (
    FeynRulesEvaluator,
    FieldStore,
    evaluate_operator,
    gauge_arrays,
)


def round_trip_errors(doc, conventions, seed=0, writer=ModelWriter, **options):
    """Exported operators whose FeynRules text and document value differ.
    `writer`: the `ModelWriter` (sub)class, with `options`."""
    model = writer(doc, "test", conventions, **options)
    store = FieldStore(doc, seed)
    evaluator = FeynRulesEvaluator(doc, conventions, gauge_arrays(model), store)
    terms = TermWriter(doc, conventions)
    errors = []
    for cls, ops in model.classes:
        for op, _ in ops:
            text = terms.operator(op, _Symbols())
            expected_orders, expected = evaluate_operator(op, doc, store)
            actual_orders, actual = evaluator.evaluate(text, op["coefficient"]["indices"])
            if any(order != expected_orders[0] for order in expected_orders + actual_orders):
                errors.append((op["coefficient"]["name"], "fermion order", text))
            elif abs(actual - expected) > 1e-8 * max(1, abs(expected)):
                errors.append((op["coefficient"]["name"], expected, actual, text))
    return errors


def dirac_document():
    """Dirac fermions (explicit projectors) and Clebsch-Gordan tensors."""
    psi = Field(name="psi", lorentz_irrep=None, internal_irrep=irrep("SU2", "1"),
                charges=[1], statistics=fermion, dimension=1.5, number_of_flavors=2,
                lorentz=spinor_type(Chirality.DIRAC))
    H = Field(name="H", lorentz_irrep=scalar, internal_irrep=irrep("SU2", "1"),
              charges=[1], statistics=boson, dimension=1)
    S = Field(name="S4", lorentz_irrep=scalar, internal_irrep=irrep("SU2", "3"),
              charges=[3], statistics=boson, dimension=1)
    eft = EFT(algebra("SU2"), [psi, psi.conjugate, H, H.conjugate, S, S.conjugate])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        basis = eft.explicit_operators(5, ibp=True)
    return to_document(basis, hermiticity=True)


def split_document():
    """H^3 H*^3 of a doublet with two flavors: ([3], [3]) and ([2, 1],
    [2, 1]) kept in one invariant."""
    H = Field("H", scalar, irrep("SU2", "1"), [1], boson, 1, number_of_flavors=2)
    basis = EFT(algebra("SU2"), [H, H.conjugate]).explicit_operators(
        6, ibp=True, content_filter=lambda op: sum(op.content.values()) == 6
    )
    return to_document(basis, hermiticity=True)


class TestNumbers(unittest.TestCase):
    def test_mathematica_number(self):
        """The text of a number is kept; numbers that are equal but of
        different types are different numbers there."""
        half = sp.Rational(1, 2)
        cases = [
            (1, "1"), (sp.Integer(1), "1"), (-half, "-1/2"), (0.5, "1/2"), (half, "1/2"),
            (sp.sqrt(2) / 2, "Sqrt[2]/2"), (sp.I * sp.sqrt(3) / 6, "Sqrt[3]*I/6"),
            (half - sp.I / 3, "1/2 - I/3"), (2 * half, "1"), (0, "0"),
        ]
        for _ in range(2):
            for value, text in cases:
                with self.subTest(value=value):
                    self.assertEqual(mathematica_number(value), text)
                    self.assertEqual(mathematica_number(value), mathematica_number.__wrapped__(value))
        self.assertEqual(mathematica_number(sp.sqrt(2) ** 3), "2*Sqrt[2]")


class TestRoundTrip(unittest.TestCase):
    """The FeynRules text of every operator equals the document's
    operator, evaluated numerically in 4D (signs, CC, DSym, GaAS, gauge
    data)."""

    @classmethod
    def setUpClass(cls):
        basis = smeft(3).explicit_operators(6, ibp=True)
        cls.doc = to_document(basis, hermiticity=True)

    def test_smeft_generic(self):
        conventions = Conventions.generic(self.doc)
        errors = round_trip_errors(self.doc, conventions, seed=1)
        self.assertEqual(errors[:3], [])

    def test_dirac_and_components(self):
        doc = dirac_document()
        self.assertEqual(validate(doc), [])
        conventions = Conventions.generic(doc)
        fr = ModelWriter(doc, "test", conventions).files()["test.fr"]
        self.assertIn("ProjM", fr)
        self.assertIn("CG", fr)
        errors = round_trip_errors(doc, conventions)
        self.assertEqual(errors[:3], [])


class TestSplitCoefficients(unittest.TestCase):
    """A plain model takes a flavored coefficient whole only if a general
    coefficient is exact (`complete`): otherwise it is split into one
    parameter per kept shape tuple."""

    def test_split(self):
        doc = split_document()
        (op,) = doc["classes"][0]["operators"]
        self.assertEqual(op["coefficient"]["symmetry"]["shapes"], [[[3], [3]], [[2, 1], [2, 1]]])
        writer = ModelWriter(doc, "T")
        self.assertEqual(len(writer.split), 2)
        self.assertEqual(sorted(p["name"] for p in writer.theory.data["parameters"]),
                         ["alphaH3Hc3x1s1", "alphaH3Hc3x1s2"])
        self.assertEqual(
            sum(p["n_components"] for p in (o["coefficient"] for _, ops in writer.classes for o, _ in ops)),
            op["coefficient"]["n_components"],
        )


class TestEpsilonPolicy(unittest.TestCase):
    """Levi-Civita tensors with fermions, at most two indices per
    bilinear (`EpsilonPolicy.MATCHMAKER`). Counts against
    SMEFT_Green_Bpreserving (App. D of arXiv:2112.10787)."""

    def count(self, content, n_derivatives, policy):
        from basisgen.eft import Operator
        from basisgen.ibp import ContentReduction

        reduction = ContentReduction(Operator(content), n_derivatives, epsilon_policy=policy)
        return sum(sector.multiplicity for sector in reduction.sectors())

    def test_counts(self):
        from basisgen.lorentz_structures import EpsilonPolicy
        from basisgen.smeft import G, Q, Qc, phi, phic, u

        cases = [
            # content, n_D, MatchmakerEFT, ours (bosonic_only, matchmaker, everywhere)
            ({Qc(1): 1, u(1): 1, phic: 1}, 2, 5, (4, 5, 12)),  # R_uHD1-4, E_uH
            ({Qc(1): 1, u(1): 1, phic: 1, G: 1}, 0, 2, (1, 2, 3)),  # O_uG, E_uG
            ({Qc(1): 1, Q(1): 1, phi: 1, phic: 1}, 1, 6, (6, 6, 12)),
            ({Qc(1): 1, Q(1): 1}, 3, 1, (1, 1, 2)),
            ({Qc(1): 1, Q(1): 1, G: 1}, 1, 6, (3, 7, 9)),  # a superset: 7 >= 6
        ]
        policies = [EpsilonPolicy.BOSONIC_ONLY, EpsilonPolicy.MATCHMAKER, EpsilonPolicy.EVERYWHERE]
        for content, n, matchmaker, expected in cases:
            with self.subTest(content=content, n=n):
                counts = tuple(self.count(content, n, policy) for policy in policies)
                self.assertEqual(counts, expected)
                self.assertGreaterEqual(counts[1], matchmaker)

    def test_round_trip(self):
        doc = to_document(green_basis(smeft(3), 6), hermiticity=True)
        self.assertEqual(validate(doc), [])
        errors = round_trip_errors(doc, Conventions.generic(doc), seed=2)
        self.assertEqual(errors[:3], [])


class TestModelFiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = smeft(1).explicit_operators(6, ibp=True).to_document(hermiticity=True)
        cls.doc["theory"] = free_theory(cls.doc)
        cls.directory = pathlib.Path(tempfile.mkdtemp())
        cls.paths = write_feynrules_model(cls.doc, cls.directory, "BGSMEFT")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.directory)

    def test_files(self):
        self.assertEqual(sorted(self.paths), ["BGSMEFT.fr", "BGSMEFT_operators.json"])
        fr = self.paths["BGSMEFT.fr"].read_text()
        self.assertIn("M$ClassesDescription", fr)
        self.assertIn("left[fQL[sp, i0, i1]]", fr)
        self.assertIn("Ltot :=", fr)
        self.assertIn("HC[lagpair]", fr)
        self.assertIn("CC[", fr)   # the Weinberg operator
        self.assertNotIn("FeynmanGauge", fr)
        # theta terms are dropped
        operators = ModelWriter(self.doc, "BGSMEFT").operator_map()
        self.assertFalse([k for k, v in operators.items() if v["content"] == "B^2" and "ε" in v["text"]])
        self.assertTrue(operators["alphaeecD1x1"]["real"])

    def test_theory_required(self):
        bare = {key: value for key, value in self.doc.items() if key != "theory"}
        with self.assertRaisesRegex(ValueError, "needs a theory section"):
            write_feynrules_model(bare, self.directory / "bare", "bare")

    def test_options_checked(self):
        basis = smeft(1).explicit_operators(5, ignore_lower_dimension=True)
        problems = check_export_options(to_document(basis))
        self.assertTrue(any("ibp" in p for p in problems))

    @unittest.skipUnless(shutil.which("wolframscript"), "needs wolframscript")
    def test_mathematica_syntax(self):
        """Mathematica reads the model file."""
        files = [str(p) for name, p in sorted(self.paths.items()) if not name.endswith(".json")]
        code = 'Print[Table[Check[Get[f]; "ok", "FAILED"], {f, %s}]]' % (
            "{" + ", ".join('"%s"' % f for f in files) + "}"
        )
        result = subprocess.run(
            ["wolframscript", "-code", code], capture_output=True, text=True, timeout=600
        )
        self.assertEqual(
            result.stdout.strip().splitlines()[0], "{" + ", ".join(["ok"] * len(files)) + "}"
        )

    @unittest.skipUnless(shutil.which("wolframscript"), "needs wolframscript")
    def test_dsym_repeated_indices(self):
        """DSym averages over the orderings of the index slots, also with
        repeated (contracted) indices: Permutations of the list itself
        would drop the repeated orderings and halve D_mu D^mu."""
        from basisgen.feynrules import HELPERS

        code = HELPERS + (
            'DC[f_, m_] := dc[f, m]; '
            'Print[{DSym[x, {a, a}] - dc[dc[x, a], a], '
            'Expand[DSym[x, {a, a, b}] - (dc[dc[dc[x, a], a], b] + dc[dc[dc[x, a], b], a] '
            '+ dc[dc[dc[x, b], a], a])/3]}]'
        )
        result = subprocess.run(
            ["wolframscript", "-code", code], capture_output=True, text=True, timeout=600
        )
        self.assertEqual(result.stdout.strip().splitlines()[0], "{0, 0}")


if __name__ == "__main__":
    unittest.main()
