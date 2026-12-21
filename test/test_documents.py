"""Documents, theories, FeynRules models and matching problems: parameter
names, coefficient parsing, counts, counterterms, the FeynRules export,
loading and validation, copies and printing."""

import copy
import gzip
import json
import pathlib
import tempfile
import unittest
import warnings
from fractions import Fraction
from unittest import mock

import basisgen as bg
from basisgen import serialization
from basisgen.feynrules import ModelWriter
from basisgen.matching import MatchingProblem
from basisgen.serialization import Document, check_semantics, validate
from basisgen.theory import check_parameter_name, edited_theory, parse_coefficient

G = bg.algebra("SU2")
H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [Fraction(1, 2)])


def scalar_qed():
    phi = bg.Field("phi", bg.scalar, charges=[1])
    A = bg.Field("A", bg.field_strength)
    return phi, A, bg.EFT(None, [phi, phi.conjugate, A]).green_basis(4).to_document()


def quiet(function, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(*args, **kwargs)


class TestParameterNames(unittest.TestCase):
    def test_injective_coefficient_names(self):
        Hc = bg.Field("Hc", bg.scalar, bg.irrep(G, "1"), [Fraction(-1, 2)])
        doc = bg.EFT(G, [H, H.conjugate, Hc, Hc.conjugate]).green_basis(4).to_document()
        for theory in (doc.free_theory(), doc.canonical_theory()):
            names = theory.parameters()
            self.assertEqual(len(names), len(set(names)))
        names = doc.free_theory().parameters()
        # the first keeps its name, the other gets a suffix
        self.assertIn("alphaHHcx1", names)
        self.assertIn("alphaHHcx1v2", names)

    def test_existing_names_kept(self):
        phi, A, doc = scalar_qed()
        self.assertEqual(doc.canonical_theory(masses={phi: "m"}).parameters(), ["m", "lamphi2phic2x1"])

    def test_bad_names(self):
        """The theories refuse the names that the documents cannot have."""
        phi, A, doc = scalar_qed()
        for name in ("I", "lambda", "in", "is", "del", "phi", "A", "_M", "M-s", "1m", ""):
            with self.subTest(name=name):
                with self.assertRaises(ValueError):
                    doc.canonical_theory(masses={phi: name})
        with self.assertRaisesRegex(TypeError, "a string"):
            doc.canonical_theory(masses={phi: 1.5})
        with self.assertRaisesRegex(ValueError, "twice"):  # a mass named as a coupling
            doc.canonical_theory(masses={phi: "lamphi2phic2x1"})
        with self.assertRaisesRegex(ValueError, "mass of the field phi is given twice"):
            doc.canonical_theory(masses={phi: "m", phi.conjugate: "m2"})
        with self.assertRaisesRegex(ValueError, "massless"):
            doc.free_theory(masses={A: "m"})
        with self.assertRaisesRegex(ValueError, "unknown"):
            doc.free_theory(masses={"chi": "m"})
        theory = doc.canonical_theory(masses={phi: "m"})
        for name in ("I", "lambda", "phi"):
            with self.subTest(rename=name):
                with self.assertRaises(ValueError):
                    theory.edit(names={"m": name})

    # the names that FeynRules, Mathematica or the FeynRules model reserve
    FEYNRULES_NAMES = ("E", "Pi", "N", "D", "Sqrt", "Ga", "DC", "HC", "Eps", "FS", "mu1", "sp2", "ff1",
                       "Ltot", "LBasis1", "lagself", "Generation", "gU1", "YU1", "phibar")

    def test_feynrules_names(self):
        """The names that only the FeynRules model reserves are names of
        the theories; its writer refuses them."""
        phi, A, doc = scalar_qed()
        for name in self.FEYNRULES_NAMES:
            with self.subTest(name=name):
                theory = doc.canonical_theory(masses={phi: name})
                self.assertIn(name, theory.parameters())
                with self.assertRaisesRegex(ValueError, "parameter %s" % name):
                    theory.feynrules_files("SQED")
        theory = doc.canonical_theory(masses={phi: "m"})
        for name in ("gU1", "mu1"):
            with self.subTest(rename=name):
                with self.assertRaisesRegex(ValueError, "parameter %s" % name):
                    theory.edit(names={"m": name}).feynrules_files("SQED")

    def test_one_mass_for_two_fields(self):
        S = bg.Field("S1", bg.scalar)
        T = bg.Field("S2", bg.scalar)
        doc = bg.EFT(None, [S, T]).green_basis(4).to_document()
        with self.assertRaisesRegex(ValueError, "several fields"):
            doc.canonical_theory(masses={S: "M", T: "M"})

    def test_check_parameter_name(self):
        for name in ("MSigma", "Eee_cS", "Ell_cS1", "a_b_2"):
            check_parameter_name(name)
        for name in ("_a", "1a", "a-b", "a'", "mé", "a b", "", "lambda", "I"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                check_parameter_name(name)
        with self.assertRaises(TypeError):
            check_parameter_name(3)

    def test_parameter_names_with_underscores(self):
        """Names with _ are names of the theories and of the documents;
        the FeynRules writer refuses them (not Mathematica symbols)."""
        phi, A, doc = scalar_qed()
        theory = doc.canonical_theory(masses={phi: "m_phi"})
        self.assertEqual(theory["theory"]["masses"], {"phi": "m_phi"})
        self.assertEqual(theory.validate(), [])
        renamed = theory.edit(names={"m_phi": "m"})
        coupling = next(name for name in renamed.parameters() if name != "m")
        renamed = renamed.edit(names={coupling: "Eee_cS"})
        self.assertIn("Eee_cS", renamed.parameters())
        self.assertEqual(renamed.validate(), [])
        for edited, name in ((theory, "m_phi"), (renamed, "Eee_cS")):
            with self.subTest(name=name), self.assertRaisesRegex(
                    ValueError, "parameter %s: not a Mathematica symbol" % name):
                edited.feynrules_files("SQED")

    def test_matching_masses(self):
        phi = bg.Field("phi", bg.scalar, charges=[1])
        S = bg.Field("S1", bg.scalar)
        uv = bg.EFT(None, [phi, phi.conjugate, S])
        with self.assertRaisesRegex(TypeError, "a string"):
            uv.matching_problem(heavy=[S], masses={S: 2})
        with self.assertRaisesRegex(ValueError, "imaginary unit"):
            uv.matching_problem(heavy=[S], masses={S: "I"})
        # a name that FeynRules reserves: the problem is made, its FeynRules
        # model is refused
        problem = uv.matching_problem(heavy=[S], masses={S: "Pi"})
        self.assertEqual(problem["uv"]["document"]["theory"]["masses"], {"S1": "Pi"})
        with self.assertRaisesRegex(ValueError, "parameter Pi"):
            problem.feynrules_files()

    def test_lookup_by_display_name(self):
        X = bg.Field("X'", bg.scalar)
        doc = bg.EFT(None, [X]).green_basis(4).to_document()
        self.assertEqual([f["name"] for f in doc["model"]["fields"]], ["X"])
        for key in (X, "X'", "X"):
            self.assertEqual(doc.canonical_theory(masses={key: "M"})["theory"]["masses"], {"X": "M"})


class TestCoefficients(unittest.TestCase):
    def test_restricted_parser(self):
        import sympy as sp

        a, b = sp.symbols("a b")
        symbols = {"a": a, "b": b}
        self.assertEqual(parse_coefficient("-a**2 + 1/2*b - I*a", symbols),
                         -a ** 2 + b / 2 - sp.I * a)
        self.assertEqual(parse_coefficient("(a + b)**-1", symbols), 1 / (a + b))
        for text in ("__import__('os').system('true')", "a.real", "a[0]", "a**b", "a**(1/2)",
                     "lambda: 1", "1.5*a", "1/0", "a if b else 1", "f(a)", ""):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    parse_coefficient(text, symbols)

    def test_exploit_does_not_run(self):
        phi, A, doc = scalar_qed()
        theory = json.loads(json.dumps(doc.canonical_theory(masses={phi: "m"})))
        theory["theory"]["terms"][0]["coefficient"] = "__import__('builtins').print('!') or 1"
        loaded = Document.load(theory)
        with mock.patch("builtins.print") as printed:
            self.assertTrue(any("theory term 0" in e for e in loaded.validate()))
            with self.assertRaises(ValueError):
                loaded.feynrules_files("X")
            with self.assertRaises(ValueError):
                loaded.edit(zero=["m"])
        printed.assert_not_called()

    def test_round_trip_of_generated_coefficients(self):
        from basisgen.models import standalone_document

        S = bg.Field("S1", bg.scalar)
        psi = bg.Field("psi", bg.Dirac_spinor, charges=[1])
        A = bg.Field("A", bg.field_strength)
        doc = standalone_document(None, [S, psi, psi.conjugate, A], {"S1": "MS", "psi": "Me"})
        self.assertEqual(validate(doc), [])
        for term in doc["theory"]["terms"]:
            parse_coefficient(term["coefficient"])

    def test_edit_once(self):
        phi, A, doc = scalar_qed()
        theory = doc.canonical_theory(masses={phi: "m"})
        edited = theory.edit(zero=["lamphi2phic2x1"], names={"m": "M2"})
        self.assertEqual(edited.parameters(), ["M2"])
        self.assertEqual(theory.edit(zero="m").parameters(), ["lamphi2phic2x1"])
        with self.assertRaises(TypeError):
            theory.edit(zero=5)
        with self.assertRaises(TypeError):
            theory.edit(names=["m"])
        # composed renames are simultaneous: a -> b, then c -> a
        renamed = edited_theory(dict(theory), names={"m": "mm", "lamphi2phic2x1": "m"})
        self.assertEqual({p["name"] for p in renamed["parameters"]}, {"mm", "m"})
        self.assertIn("m", {t["coefficient"] for t in renamed["terms"]})

    def test_baryon_numbers(self):
        phi, A, doc = scalar_qed()
        theory = doc.canonical_theory(masses={phi: "m"})
        for number in (1 / 3, Fraction(1, 3), "1/3", 1):
            with self.subTest(number=number):
                self.assertEqual(theory.edit(baryon={phi: number}).parameters(), theory.parameters())
        with self.assertRaises(TypeError):
            theory.edit(baryon={phi: None})


class TestCounts(unittest.TestCase):
    def test_repeated_headers_add_up(self):
        phi, A, doc = scalar_qed()
        doubled = Document(dict(doc, classes=doc["classes"] + doc["classes"]))
        self.assertEqual(sum(doubled.count(by_class=True).values()), doubled.count())


class TestCounterterms(unittest.TestCase):
    def test_canonical_theory_keeps_quadratic_counterterms(self):
        q = bg.Field("q", bg.L_spinor, bg.irrep(G, "1"), [Fraction(1, 6)])
        W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
        doc = bg.EFT(G, [q, q.conjugate, W]).counterterm_basis(4).to_document()
        terms = {t["operator"] for t in doc.canonical_theory()["theory"]["terms"]}
        free = {t["operator"] for t in doc.free_theory()["theory"]["terms"]}
        self.assertEqual(terms, free)


class TestFeynRules(unittest.TestCase):
    def test_flavor_index_per_number_of_flavors(self):
        S = bg.Field("S1", bg.scalar, bg.irrep(G, "1"), [Fraction(1, 2)], number_of_flavors=2)
        l = bg.Field("l", bg.L_spinor, bg.irrep(G, "1"), [Fraction(-1, 2)], number_of_flavors=3)
        e = bg.Field("e", bg.R_spinor, bg.irrep(G, "0"), [-1], number_of_flavors=3)
        doc = bg.EFT(G, [S, S.conjugate, l, l.conjugate, e, e.conjugate]).green_basis(4).to_document()
        text = quiet(doc.canonical_theory().feynrules_files, "Mixed")["Mixed.fr"]
        self.assertIn("IndexRange[Index[Generation]] = Range[3];", text)
        self.assertIn("IndexRange[Index[Generation2]] = Range[2];", text)
        self.assertIn("Indices -> {Index[SU22I], Index[Generation2]}", text)
        # the Yukawa S l* e: 2 x 3 x 3 components
        self.assertIn("lamS1lcex1 == {\n    ParameterType -> Internal,\n    Indices -> {Index[Generation2], "
                      "Index[Generation], Index[Generation]}", text)

    def test_one_number_of_flavors_unchanged(self):
        l = bg.Field("l", bg.L_spinor, bg.irrep(G, "1"), [Fraction(-1, 2)], number_of_flavors=3)
        doc = bg.EFT(G, [l, l.conjugate]).green_basis(4).to_document()
        text = quiet(doc.free_theory().feynrules_files, "L")["L.fr"]
        self.assertIn("IndexRange[Index[Generation]] = Range[3];", text)
        self.assertIn("IndexStyle[Generation, fl];", text)
        self.assertNotIn("Generation3", text)

    def test_global_factors(self):
        """A factor with no field strength is a global symmetry: marked in
        the document, and not a FeynRules gauge group (no boson, no
        coupling), its generators a tensor parameter."""
        B = bg.Field("B", bg.field_strength, bg.irrep(G, "0"))
        doc = bg.EFT(G, [H, H.conjugate, B]).green_basis(6).to_document()
        self.assertEqual(doc["model"]["gauge"], {
            "factors": [{"id": "SU2", "algebra": "A1", "global": True}], "abelian": [{"id": "U1"}],
        })
        self.assertEqual(doc.validate(), [])
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            text = doc.free_theory().feynrules_files("Toy")["Toy.fr"]
        groups = text[text.index("M$GaugeGroups"):text.index("IndexRange")]
        self.assertIn("GaugeBoson -> B,", groups)
        self.assertNotIn("SU2", groups)
        self.assertNotIn("gSU2", text)
        self.assertNotIn("VSU2", text)
        self.assertIn("TSU22 == {\n    ParameterType -> Internal,\n    Indices -> {Index[SU2A], "
                      "Index[SU22I], Index[SU22I]},\n    ComplexParameter -> True,\n    Value -> {", text)
        self.assertIn("2*TSU22[ga5, ga3, ga1]", text)  # the generators of the global SU(2), in an operator
        # a flag that does not match the fields
        wrong = doc.copy()
        del wrong["model"]["gauge"]["factors"][0]["global"]
        self.assertEqual(check_semantics(wrong), [
            "gauge factor SU2: not global, but it has no field strength or gauge field among the fields"])
        # with no gauge factor: no gauge group
        alone = bg.EFT(G, [H, H.conjugate]).green_basis(4).to_document()
        self.assertIn("M$GaugeGroups = {};", alone.free_theory().feynrules_files("Alone")["Alone.fr"])
        phi, A, qed = scalar_qed()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            qed.canonical_theory(masses={phi: "m"}).feynrules_files("SQED")

    def test_charge_conjugation_convention(self):
        psi = bg.Field("psi", bg.L_spinor)
        basis = bg.EFT(None, [psi, psi.conjugate]).green_basis(6, scheme=bg.Scheme(epsilon=1))
        theory = basis.to_document().free_theory()
        with self.assertRaisesRegex(ValueError, "eta = epsilon = -1"):
            quiet(theory.feynrules_files, "X")
        # a document without C pairings is written
        phi, A, qed = scalar_qed()
        doc = json.loads(json.dumps(qed.canonical_theory(masses={phi: "m"})))
        doc["conventions"]["charge_conjugation"] = {"eta": 1, "epsilon": 1}
        Document(doc).feynrules_files("SQED")

    def test_bmhv_documents_written(self):
        psi = bg.Field("psi", bg.L_spinor, charges=[1])
        A = bg.Field("A", bg.field_strength)
        doc = bg.EFT(None, [psi, psi.conjugate, A]).green_basis(4, scheme="BMHV").to_document()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            doc.free_theory().feynrules_files("Chiral")

    def test_other_groups(self):
        for algebra, irrep in (("G2", "1 0"), ("SO10", "1 0 0 0 0")):
            with self.subTest(algebra=algebra):
                X = bg.Field("X", bg.scalar, bg.irrep(algebra, irrep))
                doc = bg.EFT(algebra, [X]).green_basis(2).to_document().free_theory()
                with self.assertRaisesRegex(NotImplementedError, "SU\\(N\\)"):
                    doc.feynrules_files("X")

    def test_two_field_strengths_of_one_factor(self):
        W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
        V = bg.Field("V2", bg.field_strength, bg.irrep(G, "2"))
        doc = bg.EFT(G, [W, V]).green_basis(4).to_document().free_theory()
        with self.assertRaisesRegex(ValueError, "one gauge factor"):
            doc.feynrules_files("X")

    def test_reserved_field_names(self):
        for name in ("Pi", "Eps", "Ga", "ProjP", "HC", "CC", "FS", "DC", "Index", "Generation",
                     "Generation2", "left", "GaAS", "DSym", "mu1", "Ltot", "LBasis1", "lagself",
                     "gU1", "VU1", "YU1", "U1G"):
            with self.subTest(name=name):
                X = bg.Field(name, bg.scalar, charges=[1])
                doc = bg.EFT(None, [X, X.conjugate]).green_basis(4).to_document().free_theory()
                with self.assertRaisesRegex(ValueError, "reserved|FeynRules name"):
                    quiet(doc.feynrules_files, "X")
        # an antiparticle named as another field
        X = bg.Field("X", bg.scalar, charges=[1])
        Xbar = bg.Field("Xbar", bg.scalar, charges=[2])
        doc = bg.EFT(None, [X, X.conjugate, Xbar, Xbar.conjugate]).green_basis(2).to_document()
        with self.assertRaisesRegex(ValueError, "FeynRules name Xbar"):
            quiet(doc.free_theory().feynrules_files, "X")


class TestPhotonOnly(unittest.TestCase):
    def test_euler_heisenberg(self):
        B = bg.Field("B", bg.field_strength)
        doc = bg.EFT(None, [B]).green_basis(8).to_document()
        self.assertEqual(doc["model"]["gauge"]["abelian"], [{"id": "U1"}])
        text = doc.free_theory().feynrules_files("EH")["EH.fr"]
        self.assertIn("GaugeBoson -> B", text)

    def test_heavy_electron(self):
        psi = bg.Field("psi", bg.Dirac_spinor, charges=[1])
        B = bg.Field("B", bg.field_strength)
        problem = bg.EFT(None, [psi, psi.conjugate, B]).matching_problem(
            heavy=[psi], masses={psi: "Me"}, eft_dimension=6)
        self.assertEqual(problem.eft.count(), 3)


class TestLoading(unittest.TestCase):
    def setUp(self):
        phi, A, self.doc = scalar_qed()
        self.directory = pathlib.Path(tempfile.mkdtemp())

    def test_files(self):
        for name in ("doc.json", "doc.json.gz"):
            path = self.directory / name
            self.doc.save(path)
            self.assertEqual(Document.load(path), self.doc)
            self.assertEqual(Document.load(str(path)), self.doc)
        self.assertEqual(gzip.decompress((self.directory / "doc.json.gz").read_bytes()).decode(),
                         self.doc.to_json())
        bom = self.directory / "bom.json"
        bom.write_bytes(b"\xef\xbb\xbf" + self.doc.to_json().encode())
        self.assertEqual(Document.load(bom), self.doc)
        self.assertEqual(Document.load("﻿" + self.doc.to_json()), self.doc)
        self.assertEqual(Document.load(pathlib.PurePath(bom)), self.doc)

    def test_errors(self):
        with self.assertRaisesRegex(FileNotFoundError, "missing.json"):
            Document.load(self.directory / "missing.json")
        with self.assertRaisesRegex(ValueError, "empty"):
            Document.load("")
        with self.assertRaisesRegex(ValueError, "not a JSON"):
            Document.load("{nope")
        with self.assertRaisesRegex(ValueError, "no conventions, model, tensors, classes"):
            Document({"format": "basisgen.operators", "version": "0.2.3"})
        with self.assertRaisesRegex(ValueError, "string"):
            Document(dict(self.doc, version=0.2))
        with self.assertRaisesRegex(ValueError, "matching problem: use MatchingProblem.load"):
            Document.load({"format": "basisgen.matching", "version": "0.1"})
        with self.assertRaisesRegex(ValueError, "no heavy, uv, eft"):
            MatchingProblem({"format": "basisgen.matching", "version": "0.1"})

    def test_matching_problem(self):
        phi = bg.Field("phi", bg.scalar, charges=[1])
        S = bg.Field("S1", bg.scalar)
        A = bg.Field("A", bg.field_strength)
        problem = bg.EFT(None, [phi, phi.conjugate, S, A]).matching_problem(
            heavy=[S], masses={S: "MS"}, eft_dimension=4)
        path = self.directory / "problem.json.gz"
        problem.save(path)
        loaded = MatchingProblem.load(path)
        self.assertIsInstance(loaded, MatchingProblem)
        self.assertEqual(loaded, problem)
        self.assertEqual(MatchingProblem.load(problem.to_json()), problem)
        self.assertIsInstance(problem.copy(), MatchingProblem)
        with self.assertRaisesRegex(ValueError, "MatchingProblem.load"):
            Document.load(path)
        edited = problem.edit(names={"MS": "M"})
        edited["uv"]["document"]["classes"][0]["operators"].clear()
        self.assertTrue(problem["uv"]["document"]["classes"][0]["operators"])


class TestValidation(unittest.TestCase):
    def setUp(self):
        phi, A, doc = scalar_qed()
        self.doc = json.loads(json.dumps(doc.canonical_theory(masses={phi: "m"})))

    def test_theory_errors(self):
        doc = copy.deepcopy(self.doc)
        doc["theory"]["terms"].append({"operator": "nope", "coefficient": "1"})
        doc["theory"]["terms"].append({"operator": doc["theory"]["terms"][0]["operator"],
                                       "coefficient": "x + 1"})
        doc["theory"]["terms"].append({"operator": doc["theory"]["terms"][0]["operator"],
                                       "coefficient": "1/0"})
        doc["theory"]["parameters"].append(dict(doc["theory"]["parameters"][0]))
        doc["theory"]["masses"]["chi"] = "m"
        errors = "\n".join(validate(doc))
        for expected in ("unknown operator nope", "undeclared parameters x", "division by zero",
                         "declared twice: m", "unknown field chi"):
            self.assertIn(expected, errors)

    def test_never_raises(self):
        psi = bg.Field("psi", bg.L_spinor)
        doc = json.loads(json.dumps(bg.EFT(None, [psi, psi.conjugate]).green_basis(6).to_document()))
        bad = copy.deepcopy(doc)
        for cls in bad["classes"]:
            for op in cls["operators"]:
                for term in op["terms"]:
                    for bilinear in term["monomial"]["bilinears"]:
                        bilinear["left"] = 17
        self.assertTrue(any("out of range" in e for e in validate(bad)))
        broken = copy.deepcopy(doc)
        del broken["classes"][0]["operators"][0]["id"]
        with mock.patch.object(serialization, "schema_errors", return_value=[]):
            self.assertTrue(validate(broken))
        self.assertTrue(validate([]))

    def test_schema_skipped_warning(self):
        import builtins

        real_import = builtins.__import__

        def no_jsonschema(name, *args, **kwargs):
            if name == "jsonschema":
                raise ImportError(name)
            return real_import(name, *args, **kwargs)

        with mock.patch.object(serialization, "_schema_warned", False), \
                mock.patch("builtins.__import__", no_jsonschema):
            with self.assertWarnsRegex(serialization.SchemaSkippedWarning, "pip install jsonschema"):
                validate(self.doc)
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                validate(self.doc)  # once


class TestCopies(unittest.TestCase):
    def test_results_are_independent(self):
        phi, A, doc = scalar_qed()
        original = json.dumps(doc, sort_keys=True)
        for result in (doc.free_theory(), doc.canonical_theory(masses={phi: "m"}), doc.copy()):
            self.assertIsInstance(result, Document)
            result["classes"][0]["operators"][0]["coefficient"]["name"] = "changed"
            result["model"]["fields"].clear()
        theory = doc.canonical_theory(masses={phi: "m"})
        edited = theory.edit(names={"m": "M"})
        edited["theory"]["terms"][0]["coefficient"] = "changed"
        self.assertNotEqual(theory["theory"]["terms"][0]["coefficient"], "changed")
        self.assertEqual(json.dumps(doc, sort_keys=True), original)


class TestPrinting(unittest.TestCase):
    def test_component_symbols(self):
        X = bg.Field("X", bg.scalar, bg.irrep(G, "3"), [1])
        doc = bg.EFT(G, [X, X.conjugate]).green_basis(4).to_document()
        text = doc.to_text()
        self.assertIn("X[a] X*[a]", text)  # the identity: a contracted index
        self.assertIn("c2[a,b,c,d]", text)
        self.assertIn("c3[a,b,c,d]", text)
        symbols = sorted(t["symbol"] for t in doc.tensors.values() if t["kind"] == "components")
        self.assertEqual(symbols, ["c1", "c2", "c3"])
        fr = quiet(doc.canonical_theory(masses={X: "MX"}).feynrules_files, "Q")["Q.fr"]
        self.assertIn("IndexDelta[ga1, ga2]", fr)
        self.assertEqual(fr.count(" == {\n    ParameterType -> Internal,\n    Indices -> {Index[SU24I]"), 2)

    def test_latex_one_environment(self):
        phi, A, doc = scalar_qed()
        latex = doc.to_latex()
        self.assertNotIn("\n\n", latex)
        self.assertIn("\n%\n% == ", latex)

    def test_generator(self):
        serialization._commit.cache_clear()
        with mock.patch("subprocess.run") as run:
            run.return_value.stdout = ""
            serialization._generator()
            serialization._generator()
        self.assertLessEqual(run.call_count, 1)
        self.assertEqual(serialization._generator()["name"], "BasisGen")


if __name__ == "__main__":
    unittest.main()
