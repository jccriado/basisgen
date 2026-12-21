import json
import unittest
from fractions import Fraction

from basisgen import EFT, Field, R_spinor, boson, fermion, irrep, scalar
from basisgen.algebras import SemisimpleAlgebra
from basisgen.lorentz import Chirality, L_spinor, spinor_type
from basisgen.matching import (
    check,
    check_choices,
    edit,
    feynrules_files,
    matching_problem,
)
from basisgen.representations import Irrep
from basisgen.shortcuts import algebra
from basisgen.weights import Weight

U1 = SemisimpleAlgebra([])
SINGLET = Irrep(U1, Weight([]))


class TestMatchingProblem(unittest.TestCase):
    """Matching problem documents: a heavy complex scalar sigma coupled to
    a light one, phi, with a U(1) gauge field A."""

    @classmethod
    def setUpClass(cls):
        phi = Field("phi", scalar, SINGLET, [Fraction(1, 2)], boson, 1)
        sigma = Field("sigma", scalar, SINGLET, [Fraction(1)], boson, 1)
        A = Field.strength_tensor("A", SINGLET, [0])
        cls.uv_fields = [phi, phi.conjugate, sigma, sigma.conjugate, A]
        cls.light_fields = [phi, phi.conjugate, A]
        cls.masses = {"phi": "mphi", "sigma": "Msigma"}
        cls.stages = []
        cls.problem = matching_problem(
            U1, cls.uv_fields, {"sigma"}, cls.masses, 4, 6, "HeavyScalarU1", "LightU1d6",
            progress=lambda stage, done, total: cls.stages.append(stage),
        )

    def test_document(self):
        problem = json.loads(json.dumps(self.problem))
        check(problem)
        self.assertEqual(problem["heavy"], ["sigma"])
        self.assertEqual(problem["eft"]["document"]["theory"]["masses"], {"phi": "mphi"})
        self.assertEqual(self.stages[0], "uv")
        self.assertEqual(self.stages[-1], "eft")
        with self.assertRaises(ValueError):
            check(dict(problem, format="basisgen.operators"))
        with self.assertRaises(ValueError):
            check(dict(problem, version="2.0"))
        with self.assertRaisesRegex(ValueError, "no EFT model"):
            check(dict(problem, eft={"name": "SMEFT", "max_dimension": "6", "shipped": "SMEFT_MM"}))

    def test_uv_above_dimension_four(self):
        problem = matching_problem(U1, self.uv_fields, {"sigma"}, self.masses, 6, 6)
        couplings = problem["uv"]["document"]["theory"]["parameters"]
        self.assertIn("lamphiphicA2x1", [p["name"] for p in couplings])

    def test_choices(self):
        fields = self.uv_fields
        masses = self.masses
        for heavy, bad_masses, names in [
            (set(), masses, ("UV", "EFT")),  # no heavy field
            ({"A"}, masses, ("UV", "EFT")),  # gauge fields are light
            ({"sigma"}, {"phi": "mphi"}, ("UV", "EFT")),  # heavy without mass
            ({"sigma"}, {"sigma": "phi"}, ("UV", "EFT")),  # mass named as a field
            ({"sigma"}, {"sigma": "_M"}, ("UV", "EFT")),  # not an identifier
            ({"sigma"}, masses, ("UV", "UV")),
            ({"sigma"}, masses, ("UV", "")),
            ({"nope"}, masses, ("UV", "EFT")),
        ]:
            with self.subTest(heavy=heavy, masses=bad_masses, names=names):
                with self.assertRaises(ValueError):
                    check_choices(fields, heavy, bad_masses, *names)
        check_choices(fields, {"sigma"}, {"sigma": "Msigma"})  # phi massless
        check_choices(fields, {"phi", "sigma"}, masses)  # only A light: the EFT of the photon
        # what only FeynRules refuses: its writer checks it (`feynrules_files`)
        check_choices(fields, {"sigma"}, {"sigma": "Pi"}, "UV", "my model")

    def test_fields_with_one_name(self):
        """Two different fields named sigma: the heavy fields and the masses
        would be given for both, and the document would rename the second."""
        for other in (
            Field("sigma", scalar, SINGLET, [0], boson, 1),
            Field("sigma", scalar, SINGLET, [Fraction(2)], boson, 1),
            Field("sigma", scalar, SINGLET, [Fraction(1)], boson, 1, number_of_flavors=2),
        ):
            with self.assertRaisesRegex(ValueError, "two different fields are named sigma"):
                matching_problem(U1, self.uv_fields + [other, other.conjugate], {"sigma"}, self.masses)

    def test_chiral_fermions_are_light(self):
        psi = Field("psi", L_spinor, SINGLET, [1], fermion, 1.5)
        fields = self.uv_fields + [psi, psi.conjugate]
        for heavy, masses in (({"psi"}, {"psi": "Mpsi"}), ({"sigma"}, {"sigma": "Msigma", "psi": "m"})):
            with self.subTest(heavy=heavy), self.assertRaisesRegex(ValueError, "chiral"):
                check_choices(fields, heavy, masses)

    def test_edit(self):
        edited = edit(self.problem, dict(
            zero=["lamphi2sigmacx1", "mphi"],
            names={"lamphiphicsigmasigmacx1": "lamHS", "Msigma": "M", "lamphi2phic2x1": ""},
        ))
        uv = edited["uv"]["document"]["theory"]
        self.assertEqual(
            [p["name"] for p in uv["parameters"]], ["M", "lamsigma2sigmac2x1", "lamHS", "lamphi2phic2x1"]
        )
        self.assertEqual(uv["masses"], {"sigma": "M"})
        # the light mass is gone from the EFT particle classes too
        self.assertEqual(edited["eft"]["document"]["theory"]["masses"], {})
        plain = feynrules_files(edited)["HeavyScalarU1.fr"]
        self.assertIn("Mass -> M,", plain)
        self.assertIn("lamHS", plain)
        # saved and loaded, and edited again from the generated theory
        loaded = json.loads(json.dumps(edited))
        check(loaded)
        self.assertEqual(loaded["edits"]["zero"], ["lamphi2sigmacx1", "mphi"])
        again = edit(loaded, dict(names={"Msigma": "Ms"}))
        self.assertEqual(again["uv"]["document"]["theory"]["masses"], {"phi": "mphi", "sigma": "Ms"})
        self.assertEqual(edit(loaded, {}), self.problem)

    def test_edit_errors(self):
        for edits, message in [
            (dict(zero=["Msigma"]), "heavy"),
            (dict(zero=["nope"]), "unknown"),
            (dict(names={"lamphi2sigmacx1": "lamphi2phic2x1"}), "already"),
        ]:
            with self.subTest(edits=edits), self.assertRaisesRegex(ValueError, message):
                edit(self.problem, edits)

    def test_eft_is_the_light_basis(self):
        self.assertEqual(
            self.problem["eft"]["document"]["classes"],
            EFT(U1, self.light_fields).green_basis(6).to_document(hermiticity=True)["classes"],
        )


class TestNonAbelian(unittest.TestCase):
    """The bosonic SM with a charged singlet: a non-abelian plain model."""

    @classmethod
    def setUpClass(cls):
        H = Field("H", scalar, irrep("SU2", "1"), [Fraction(1, 2)], boson, 1)
        sigma = Field("sigma", scalar, irrep("SU2", "0"), [Fraction(1)], boson, 1)
        B = Field.strength_tensor("B", irrep("SU2", "0"), [0])
        W = Field.strength_tensor("W", irrep("SU2", "2"), [0])
        cls.problem = matching_problem(
            algebra("SU2"), [H, H.conjugate, sigma, sigma.conjugate, B, W], {"sigma"},
            {"H": "mH", "sigma": "Msigma"}, 4, 6, uv_name="HeavySingletSM", eft_name="BosonicSMd6",
        )

    def test_plain_model(self):
        plain = feynrules_files(self.problem)["HeavySingletSM.fr"]
        self.assertIn("TSU22Values = SparseArray[{{1, 1, 2} -> 1/2, ", plain)
        self.assertIn("fSU2Values = SparseArray[{{1, 2, 3} -> 1, ", plain)
        self.assertIn("Definitions -> {TSU22[Index[_, i0_Integer] | i0_Integer, ", plain)
        self.assertNotIn("WQuantum", plain)
        self.assertNotIn("LGhost", plain)
        # FeynRules names dummy indices L1, L2, ...
        self.assertNotIn("\nL1 :=", plain)
        self.assertIn("Ltot := LBasis1 + ", plain)

    def test_light_fields(self):
        eft = self.problem["eft"]["document"]
        self.assertEqual(sorted(f["name"] for f in eft["model"]["fields"]), ["B", "H", "W"])
        self.assertEqual(eft["theory"]["masses"], {"H": "mH"})


class TestFermions(unittest.TestCase):
    """A heavy Dirac lepton, a light chiral lepton with two flavors and a
    light real scalar."""

    @classmethod
    def setUpClass(cls):
        psi = Field("psi", None, SINGLET, [-1], fermion, 1.5, lorentz=spinor_type(Chirality.DIRAC))
        e = Field("e", R_spinor, SINGLET, [-1], fermion, 1.5, number_of_flavors=2)
        phi = Field("phi", scalar, SINGLET, [0], boson, 1)
        A = Field.strength_tensor("A", SINGLET, [0])
        cls.problem = matching_problem(
            U1, [psi, psi.conjugate, e, e.conjugate, phi, A], {"psi"}, {"psi": "Mpsi", "phi": "mphi"},
            4, 6, uv_name="HeavyLeptonU1", eft_name="LightLeptonU1d6",
        )

    def test_uv_model(self):
        uv = feynrules_files(self.problem)["HeavyLeptonU1.fr"]
        self.assertIn("ClassName -> psi", uv)
        self.assertIn("Mass -> Mpsi", uv)
        self.assertIn("SelfConjugate -> True", uv)
        # the Dirac mass: -M psibar P_L psi + h.c. (one complex coupling, 18.2)
        self.assertIn("(-Mpsi)*ProjM[sp1, sp2]*(psibar[sp1].psi[sp2])", uv)
        self.assertIn("(-1/2*mphi^2)*phi*phi", uv)

    def test_light_fields(self):
        eft = self.problem["eft"]["document"]
        self.assertEqual(sorted(f["name"] for f in eft["model"]["fields"]), ["A", "e", "phi"])
        self.assertEqual(eft["theory"]["masses"], {"phi": "mphi"})


if __name__ == "__main__":
    unittest.main()


class TestIndependentOfFeynRules(unittest.TestCase):
    """A matching problem takes what its documents take; what FeynRules
    cannot write stops only `feynrules_files`."""

    def test_what_feynrules_cannot_write(self):
        import warnings

        from basisgen.matching import MatchingProblem, feynrules_files

        SU3 = algebra("SU3")
        q = Field("q", L_spinor, irrep(SU3, "0 1"), [1])  # a fermion in the antitriplet
        E = Field("E", scalar, irrep(SU3, "0 0"), [0])  # a name of Mathematica
        cases = [
            (SU3, [q, q.conjugate, E], {"E": "Pi"}, "conjugate representations"),
            (algebra("SO5"), [Field("v", scalar, irrep("SO5", "1 0"))], {"v": "Mv"}, "SU\\(N\\)"),
        ]
        for group, fields, masses, message in cases:
            with self.subTest(message=message), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                problem = matching_problem(group, fields, set(masses), masses, eft_dimension=5)
                self.assertEqual(MatchingProblem.load(json.dumps(problem)), problem)
                with self.assertRaisesRegex(NotImplementedError, message):
                    feynrules_files(problem)

    def test_field_names_of_the_documents(self):
        """A field whose name is not an identifier is named as in its
        documents (`H'` -> `H`) in the heavy fields and the masses."""
        import warnings

        H = Field("H'", scalar, SINGLET, [0], boson, 1)
        phi = Field("phi+", scalar, SINGLET, [1], boson, 1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            problem = matching_problem(U1, [H, phi, phi.conjugate], {"H'"}, {"H'": "MH", "phi+": "m"},
                                       eft_dimension=4)
        check(problem)
        self.assertEqual(problem["heavy"], ["H"])
        self.assertEqual(problem["uv"]["document"]["theory"]["masses"], {"H": "MH", "phi": "m"})
        self.assertEqual(problem["eft"]["document"]["theory"]["masses"], {"phi": "m"})

    def test_check(self):
        problem = matching_problem(U1, [Field("S", scalar, SINGLET, [0], boson, 1)], {"S"}, {"S": "MS"},
                                   eft_dimension=4)
        for heavy, message in ([], "non-empty"), (["T"], "not a field"), ("S", "list"):
            with self.subTest(heavy=heavy):
                with self.assertRaisesRegex(ValueError, message):
                    check(dict(problem, heavy=heavy))
