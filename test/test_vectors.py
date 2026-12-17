"""Vector fields V_mu (e.g. massive Proca fields), in v1 and v2."""

import copy
import unittest
import warnings
from fractions import Fraction

from basisgen import EFT, Field, L_spinor, algebra, fermion, irrep, scalar, vector
from basisgen import matching, smeft
from basisgen.feynrules import Conventions, ModelWriter
from basisgen.lorentz import lorentz_algebra, vector_type
from basisgen.representations import Irrep
from basisgen.serialization import check_semantics, to_document, validate
from basisgen.theory import canonical_theory
from basisgen.weights import Weight

from test.lorentz4d import (
    count_4d_with_ibp,
    momentum_count_with_statistics,
    on_shell_count,
    v1_count_with_ibp,
    v1_on_shell_count,
)
from test.test_feynrules import round_trip_errors

phi, phic, B, W = smeft.phi, smeft.phic, smeft.B, smeft.W
l, lc, e, ec = smeft.L(), smeft.Lc(), smeft.e(), smeft.ec()

# a real singlet, a complex doublet and a complex antitriplet
X = Field("X", vector, smeft.sm_irrep("0 0 0"), charges=[0])
Vd = Field("Vd", vector, smeft.sm_irrep("0 0 1"), charges=[Fraction(1, 2)])
Vdc = Vd.conjugate
Uq = Field("Uq", vector, smeft.sm_irrep("0 1 0"), charges=[Fraction(-2, 3)])


def lorentz_irrep(dynkin_labels):
    return Irrep(lorentz_algebra, Weight(dynkin_labels))


class TestV1(unittest.TestCase):
    def test_lorentz_type(self):
        self.assertEqual(X.lorentz, vector_type)
        self.assertEqual(Vdc.lorentz, vector_type)

    def test_on_shell_derivatives(self):
        """D^n V on shell: the top irrep (D^(n+1) of a Goldstone) and those
        of D^(n-1) V_mu nu; D.V and D^2 V are removed by the EOM."""
        self.assertEqual(
            [f.lorentz_irrep for f in X.differentiate(0)], [lorentz_irrep([1, 1])]
        )
        self.assertEqual(
            [f.lorentz_irrep for f in X.differentiate(2)],
            [lorentz_irrep(labels) for labels in ([3, 3], [3, 1], [1, 3])],
        )
        # off shell, all of V x Sym^2(vector), where (1/2, 1/2) appears
        # twice (D_mu D.V and D^2 V_mu): one field with twice the flavors
        off_shell = {
            tuple(f.lorentz_irrep.highest_weight): f.number_of_flavors
            for f in X.differentiate(2, use_eom=False)
        }
        self.assertEqual(off_shell, {(3, 3): 1, (3, 1): 1, (1, 3): 1, (1, 1): 2})

    def test_counts(self):
        eft = EFT(algebra("SU3 x SU2"), [X])
        # on shell, V_mu nu V^mu nu reduces to M^2 V^2 and V V~ is a total
        # derivative
        self.assertEqual(
            {str(op): count for op, count in eft.invariants(4).invariants.items() if count},
            {"(X)^2": {0: 1}, "(X)^4": {0: 1}},
        )
        # off shell, (D.X)^2, (D_mu X_nu)^2 and X^2 D.X
        self.assertEqual(eft.invariants(4, use_eom=False).count(), 5)

    def test_against_on_shell_amplitudes(self):
        """v1 counts with the EOM equal the rank of the operators on
        on-shell kinematics (massless limit: p.eps = 0 includes eps ~ p)."""
        for operator, n in [
            (X**2, 2),
            (X**4, 2),
            (X**3 * phi * phic, 1),
            (X * phi * phic, 1),
            (X**2 * phi * phic, 2),
            (X * B * phi * phic, 1),
            (Vd * Vdc * W, 0),
            (Vd * Vdc * B, 2),
            (X * l * lc, 0),
            # fields other than vectors
            (phi**2 * phic**2, 2),
            (l * lc * phi * phic, 1),
        ]:
            with self.subTest(operator=str(operator), n=n):
                self.assertEqual(on_shell_count(operator, n), v1_on_shell_count(operator, n))


class TestOffShell(unittest.TestCase):
    """4D counts modulo IBP of the explicit basis: with our relations,
    without them (momentum space) and from v1."""

    def test_contents(self):
        for operator, n in [
            (X**2, 2),
            (X**3, 1),
            (X**4, 2),
            (X**2, 6),  # D^2 D.X D^2 D.X needs the repeated irreps
            (Vd * Vdc, 2),
            (Vd * phic, 1),
            (X * phi * phic, 1),
            (X * l * lc, 2),
            (X * B * phi * phic, 1),
            (Vd * Vdc * B, 2),
        ]:
            with self.subTest(operator=str(operator), n=n):
                ours = count_4d_with_ibp(operator, n)
                self.assertEqual(ours, momentum_count_with_statistics(operator, n))
                self.assertEqual(ours, v1_count_with_ibp(operator, n))


class TestExplicit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        eft = EFT(smeft.sm_gauge_algebra, [X, Vd, Vdc, phi, phic, B])
        cls.basis = eft.explicit_operators(4, ibp=True)
        cls.doc = to_document(cls.basis, hermiticity=True)

    def test_text(self):
        text = self.basis.to_text()
        self.assertIn("D^μ X_μ D^ν X_ν", text)
        self.assertIn("D_ν X_μ D^ν X^μ", text)
        self.assertIn("V*[i]_μ D^μ phi[i]", text.replace("Vd", "V"))

    def test_document(self):
        self.assertEqual(validate(self.doc), [])
        (field,) = [f for f in self.doc["model"]["fields"] if f["name"] == "X"]
        self.assertEqual(field["lorentz"], "vector")
        self.assertTrue(field["self_conjugate"])
        # a vector slot has exactly one index
        doc = to_document(self.basis, hermiticity=True)
        for cls in doc["classes"]:
            for op in cls["operators"]:
                for slot in op["terms"][0]["monomial"]["slots"]:
                    if slot["field"] == "X":
                        slot["indices"].append("zz")
                        self.assertTrue(check_semantics(doc))
                        return

    def test_magnetic_moment(self):
        """I V_mu V*_nu B^mu nu is hermitian."""
        (cls,) = [
            c for c in self.doc["classes"]
            if sorted(item["field"] for item in c["content"]) == ["B", "Vd", "Vd"]
            and c["n_derivatives"] == 0
        ]
        terms = [op["terms"] for op in cls["operators"] if not op["terms"][0]["monomial"]["epsilons"]]
        (terms,) = terms
        self.assertEqual(terms[0]["factor"], "1*I")
        self.assertEqual(
            [op["hermiticity"]["kind"] for op in cls["operators"]], ["self"] * len(cls["operators"])
        )


class TestTheory(unittest.TestCase):
    def quadratic(self, doc, name):
        theory = canonical_theory(doc, {name: "M" + name})
        ids = {
            op["id"]: cls
            for cls in doc["classes"]
            for op in cls["operators"]
            if {item["field"] for item in cls["content"]} == {name}
        }
        return sorted(
            (ids[term["operator"]]["n_derivatives"], term["coefficient"])
            for term in theory["terms"]
            if term["operator"] in ids and ids[term["operator"]]["dimension"] in ("2", "4")
            and sum(item["multiplicity"] for item in ids[term["operator"]]["content"]) == 2
        )

    def test_proca(self):
        """-1/4 V_mu nu V^mu nu + 1/2 M^2 V^2 (real), -1/2 |V_mu nu|^2 +
        M^2 |V|^2 (complex), as -/+ (D_nu V_mu)^2 and (D.V)^2."""
        eft = EFT(smeft.sm_gauge_algebra, [X, Vd, Vdc])
        doc = to_document(eft.explicit_operators(4, ibp=True), hermiticity=True)
        self.assertEqual(
            self.quadratic(doc, "X"), [(0, "1/2*MX**2"), (2, "-1/2"), (2, "1/2")]
        )
        self.assertEqual(self.quadratic(doc, "Vd"), [(0, "MVd**2"), (2, "-1"), (2, "1")])


class TestExport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fields = [X, Vd, Vdc, Uq, Uq.conjugate, phi, phic, l, lc, e, ec, smeft.d(), smeft.dc(), B, W]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            basis = EFT(smeft.sm_gauge_algebra, fields).explicit_operators(5, ibp=True)
        cls.doc = to_document(basis, hermiticity=True)

    def test_feynrules_round_trip(self):
        """The FeynRules text of every operator equals the document's (also
        for the antitriplet, written as the antiparticle of its class)."""
        conventions = Conventions.generic(self.doc)
        self.assertIn("Uq", conventions.conjugated)
        errors = round_trip_errors(self.doc, conventions)
        self.assertEqual(errors[:3], [])

    def test_feynrules_classes(self):
        doc = dict(self.doc, theory=canonical_theory(self.doc, {"X": "MX"}, renormalizable=False))
        text = ModelWriter(doc, "test").files()["test.fr"]
        self.assertIn("ClassName -> X,\n    SelfConjugate -> True,", text)
        self.assertIn("Mass -> MX", text)
        self.assertIn("ClassName -> Vd,\n    SelfConjugate -> False,", text)
        self.assertIn("((1/2)*MX^2)*X[mu1]*X[mu1]", text)


class TestMatching(unittest.TestCase):
    # SU(2) x U(1): a heavy singlet Z' coupled to a Higgs and a lepton doublet
    H = Field("H", scalar, irrep("SU2", "1"), charges=[Fraction(1, 2)])
    L = Field("L", L_spinor, irrep("SU2", "1"), charges=[Fraction(-1, 2)],
              statistics=fermion, dimension=1.5)
    fields = [
        Field("Zp", vector, irrep("SU2", "0"), charges=[0]), H, H.conjugate, L, L.conjugate,
        Field.strength_tensor("B", irrep("SU2", "0"), [0]),
        Field.strength_tensor("W", irrep("SU2", "2"), [0]),
    ]

    def test_heavy_vector(self):
        problem = matching.matching_problem(algebra("SU2"), self.fields, {"Zp"}, {"Zp": "MZp"}, eft_dimension=6)
        self.assertIn("UV.fr", matching.feynrules_files(problem))
        beyond = copy.deepcopy(problem)
        beyond["eft"]["max_dimension"] = "8"
        beyond["eft"]["document"]["options"]["max_dimension"] = "8"
        matching.check(beyond)  # valid: a matching problem and FeynRules input


if __name__ == "__main__":
    unittest.main()
