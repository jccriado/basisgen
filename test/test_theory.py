import copy
import unittest

from fractions import Fraction

from basisgen import EFT, Field, L_spinor, algebra, boson, fermion, irrep, scalar
from basisgen.algebras import SemisimpleAlgebra
from basisgen.feynrules import ModelWriter
from basisgen.lorentz import Chirality, spinor_type
from basisgen.optional_sympy_import import sp
from basisgen.representations import Irrep
from basisgen.serialization import validate
from basisgen.theory import (
    Theory,
    baryon_number_assignment,
    baryon_violating_operators,
    canonical_theory,
    drop_operators,
    free_theory,
    rename_parameter,
    set_to_zero,
)

from basisgen.weights import Weight

U1 = SemisimpleAlgebra([])
SINGLET = Irrep(U1, Weight([]))
PHI = Field("phi", scalar, SINGLET, [Fraction(1, 2)], boson, 1)
SIGMA = Field("sigma", scalar, SINGLET, [Fraction(1)], boson, 1)
A = Field.strength_tensor("A", SINGLET, [0])


def uv_document():
    """A heavy complex scalar sigma and a light one, phi, with a U(1)
    gauge field A: the general renormalizable theory (canonical kinetic
    terms, masses mphi and Msigma, a free coupling `lam...` for every other
    operator)."""
    basis = EFT(U1, [PHI, PHI.conjugate, SIGMA, SIGMA.conjugate, A]).green_basis(4)
    doc = basis.to_document(hermiticity=True)
    doc["theory"] = canonical_theory(doc, {"phi": "mphi", "sigma": "Msigma"})
    return doc


def eft_document(max_dimension):
    """The Green's basis of phi and A."""
    return EFT(U1, [PHI, PHI.conjugate, A]).green_basis(max_dimension).to_document(hermiticity=True)


def canonical_fields_document():
    """`TestCanonicalFields`'s document, with its canonical theory."""
    su2 = algebra("SU2")
    singlet, doublet = irrep("SU2", "0"), irrep("SU2", "1")
    psi = Field("psi", None, singlet, [1], fermion, 1.5, number_of_flavors=2,
                lorentz=spinor_type(Chirality.DIRAC))
    l = Field("l", L_spinor, doublet, [Fraction(-1, 2)], fermion, 1.5, number_of_flavors=2)
    phi = Field("phi", scalar, singlet, [0], boson, 1)
    H = Field("H", scalar, doublet, [Fraction(1, 2)], boson, 1)
    B = Field.strength_tensor("B", singlet, [0])
    fields = [psi, psi.conjugate, l, l.conjugate, phi, H, H.conjugate, B]
    doc = EFT(su2, fields).green_basis(4).to_document(hermiticity=True)
    doc["theory"] = canonical_theory(doc, {"psi": "Mpsi", "phi": "Mphi", "H": "mH"})
    return doc


class TestTheory(unittest.TestCase):
    """The theory section and the plain FeynRules target."""

    @classmethod
    def setUpClass(cls):
        cls.uv = uv_document()
        cls.eft = eft_document(6)

    def coefficients(self, doc):
        theory = Theory(doc)
        return {op["coefficient"]["name"]: text for _, op, _, text in theory.terms}

    def test_canonical_theory(self):
        # the theta term A A~ is left out
        self.assertEqual(self.coefficients(self.uv), {
            "A2_1": "-1/4",
            "sigmasigmabar_1": "-Msigma**2",
            "sigmasigmabarD2_1": "1",
            "sigma2sigmabar2_1": "lamsigma2sigmac2x1",
            "phiphibar_1": "-mphi**2",
            "phiphibarD2_1": "1",
            "phiphibarsigmasigmabar_1": "lamphiphicsigmasigmacx1",
            "phi2sigmabar_1": "lamphi2sigmacx1",
            "phi2phibar2_1": "lamphi2phic2x1",
        })
        parameters = {p["name"]: p for p in self.uv["theory"]["parameters"]}
        self.assertTrue(parameters["lamphiphicsigmasigmacx1"]["real"])
        self.assertFalse(parameters["lamphi2sigmacx1"]["real"])

    def test_schema(self):
        self.assertEqual(validate(self.uv), [])

    def test_canonical_theory_is_renormalizable(self):
        with self.assertRaises(ValueError):
            canonical_theory(self.eft)

    def test_free_theory(self):
        theory = free_theory(self.eft, masses={"phi": "mphi"})
        names = [p["name"] for p in theory["parameters"]]
        self.assertEqual(names[0], "mphi")
        self.assertTrue(all(name.startswith("alpha") for name in names[1:]))
        self.assertIn("alphaphiphicA2x1", names)

    def test_undeclared_parameter(self):
        doc = dict(self.uv, theory=dict(self.uv["theory"], terms=[
            dict(self.uv["theory"]["terms"][0], coefficient="2*unknown")
        ]))
        with self.assertRaises(ValueError):
            Theory(doc)

    def test_rename_parameter(self):
        doc = dict(self.uv, theory=rename_parameter(self.uv, "lamphi2sigmacx1", "kappa"))
        coefficients = self.coefficients(doc)
        self.assertEqual(coefficients["phi2sigmabar_1"], "kappa")
        parameters = {p["name"]: p for p in doc["theory"]["parameters"]}
        self.assertNotIn("lamphi2sigmacx1", parameters)
        self.assertFalse(parameters["kappa"]["real"])
        doc = dict(doc, theory=rename_parameter(doc, "Msigma", "M"))
        self.assertEqual(self.coefficients(doc)["sigmasigmabar_1"], "-M**2")
        self.assertEqual(doc["theory"]["masses"], {"phi": "mphi", "sigma": "M"})
        self.assertEqual(self.uv["theory"]["masses"]["sigma"], "Msigma")  # not modified
        for old, new in [
            ("nope", "x"),  # unknown
            ("kappa", "lamphi2phic2x1"),  # taken
            ("kappa", "phi"),  # a field
            ("kappa", "_k"),  # not an identifier of the documents
            ("kappa", "k-1"),
            ("kappa", "kbar"),  # complex, read by MatchmakerEFT as a conjugate
        ]:
            with self.subTest(old=old, new=new), self.assertRaises(ValueError):
                rename_parameter(doc, old, new)
        self.assertEqual(rename_parameter(doc, "kappa", "kappa"), doc["theory"])
        # names with _ (as MatchmakerEFT's evanescent coefficients, Eee_cS)
        renamed = rename_parameter(doc, "kappa", "k_1")
        self.assertIn("k_1", [p["name"] for p in renamed["parameters"]])

    def test_set_to_zero(self):
        doc = dict(self.uv, theory=set_to_zero(self.uv, "lamphi2sigmacx1"))
        self.assertNotIn("phi2sigmabar_1", self.coefficients(doc))
        self.assertNotIn("lamphi2sigmacx1", [p["name"] for p in doc["theory"]["parameters"]])
        doc = dict(doc, theory=set_to_zero(doc, "mphi"))  # phi becomes massless
        self.assertNotIn("phiphibar_1", self.coefficients(doc))
        self.assertEqual(doc["theory"]["masses"], {"sigma": "Msigma"})
        self.assertNotIn("mphi", [p["name"] for p in doc["theory"]["parameters"]])
        self.assertEqual(validate(doc), [])
        with self.assertRaises(ValueError):
            set_to_zero(doc, "mphi")

    def test_set_to_zero_in_expressions(self):
        doc = copy.deepcopy(self.uv)
        doc["theory"]["terms"][1]["coefficient"] = "lamphi2phic2x1 - Msigma**2"
        doc = dict(doc, theory=set_to_zero(doc, "lamphi2phic2x1"))
        self.assertEqual(doc["theory"]["terms"][1]["coefficient"], "-Msigma**2")

    def test_baryon_violating_operators(self):
        # with B(phi) = 1/3 and B(sigma) = 0, only phi^2 sigma* violates B
        ids = baryon_violating_operators(self.uv, {"phi": "1/3"})
        names = [op["coefficient"]["name"] for cls in self.uv["classes"] for op in cls["operators"]
                 if op["id"] in ids]
        self.assertEqual(names, ["phi2sigmabar_1"])
        doc = dict(self.uv, theory=drop_operators(self.uv, ids))
        self.assertNotIn("phi2sigmabar_1", self.coefficients(doc))
        self.assertNotIn("lamphi2sigmacx1", [p["name"] for p in doc["theory"]["parameters"]])
        self.assertEqual(baryon_violating_operators(self.uv, {"phi": "1/3", "sigma": "2/3"}), [])
        with self.assertRaises(ValueError):
            baryon_violating_operators(self.uv, {"nope": 1})

    def test_baryon_number_assignment(self):
        # phi^2 sigma* fixes B(sigma) = 2 B(phi); A is free (set to 0)
        self.assertEqual(baryon_number_assignment(self.uv, {"phi": "1/3"}),
                         {"sigma": Fraction(2, 3), "A": 0})
        self.assertIsNone(baryon_number_assignment(self.uv, {"phi": "1/3", "sigma": "0"}))
        doc = dict(self.uv, theory=set_to_zero(self.uv, "lamphi2sigmacx1"))
        self.assertEqual(baryon_number_assignment(doc, {"phi": "1/3", "sigma": "0"}), {"A": 0})

    def test_plain_model(self):
        fr = ModelWriter(self.uv, "Plain").fr_file()
        for absent in ("AQuantum", "ghA", "FullName", "gotoBFM", "alpha"):
            self.assertNotIn(absent, fr)
        self.assertIn("Mass -> Msigma", fr)
        self.assertIn("(-Msigma^2)*sigma*sigmabar", fr)
        self.assertIn("(-1/4)*FS[A, mu1, mu2]*FS[A, mu1, mu2]", fr)
        self.assertIn("DC[sigma, mu1]*DC[sigmabar, mu1]\n", fr)


class TestConjugateRepresentations(unittest.TestCase):
    """A scalar in the antitriplet of SU(3) is written as the antiparticle
    of a triplet class with the opposite charge, so that FeynRules' covariant
    derivative uses the right generators (S1-like leptoquark coupling to
    a quark triplet q and a singlet lepton e)."""

    @classmethod
    def setUpClass(cls):
        su3 = algebra("SU3")
        q = Field("q", None, irrep("SU3", "1 0"), [Fraction(2, 3)], fermion, 1.5,
                  lorentz=spinor_type(Chirality.DIRAC))
        e = Field("e", None, irrep("SU3", "0 0"), [-1], fermion, 1.5,
                  lorentz=spinor_type(Chirality.DIRAC))
        S = Field("Sx", scalar, irrep("SU3", "0 1"), [Fraction(1, 3)], boson, 1)
        fields = [q, q.conjugate, e, e.conjugate, S, S.conjugate]
        cls.doc = EFT(su3, fields).green_basis(4).to_document(hermiticity=True)
        cls.doc["theory"] = canonical_theory(cls.doc, {"Sx": "MS", "q": "Mq", "e": "Me"})

    def test_class_is_the_conjugate(self):
        fr = ModelWriter(self.doc, "UV").fr_file()
        declaration = fr[fr.index("ClassName -> Sx,"):]
        declaration = declaration[:declaration.index("Mass ->")]
        self.assertIn("QuantumNumbers -> {YU1 -> -1/3}", declaration)
        self.assertIn("(-MS^2)*Sxbar[ga1]*Sx[ga1]", fr)
        # q e Sx: Sx is the antitriplet, i.e. the antiparticle of the class
        lines = [line for line in fr.splitlines() if "CC[" in line and "Sx" in line]
        self.assertTrue(lines)
        self.assertTrue(all("Sxbar[" in line for line in lines if "qbar" in line or "CC[q" in line))

    def test_fermions_are_not_supported(self):
        su3 = algebra("SU3")
        psi = Field("psi", None, irrep("SU3", "0 1"), [0], fermion, 1.5,
                    lorentz=spinor_type(Chirality.DIRAC))
        doc = EFT(su3, [psi, psi.conjugate]).green_basis(4).to_document(hermiticity=True)
        doc["theory"] = canonical_theory(doc, {"psi": "Mpsi"})
        with self.assertRaisesRegex(NotImplementedError, "fermions in conjugate"):
            ModelWriter(doc, "Plain")


class TestCanonicalFields(unittest.TestCase):
    """Canonical terms of fermions, real scalars and fields with flavors:
    a Dirac fermion psi and a left-handed doublet l with two flavors, a
    real scalar phi and a doublet H."""

    @classmethod
    def setUpClass(cls):
        cls.doc = canonical_fields_document()

    def terms(self):
        names = {op["id"]: op["coefficient"]["name"] for cls in self.doc["classes"] for op in cls["operators"]}
        return {
            names[term["operator"]]: (term["coefficient"], term.get("flavor"))
            for term in self.doc["theory"]["terms"]
        }

    def test_canonical_terms(self):
        terms = self.terms()
        # psibar i Dslash P psi = -(the BasisGen operator), modulo IBP
        self.assertEqual(terms["psipsibarD1_1"], ("-1", "diagonal"))
        self.assertEqual(terms["psipsibarD1_2"], ("-1", "diagonal"))
        self.assertEqual(terms["llbarD1_1"], ("-1", "diagonal"))
        # the Dirac mass: c psibar P_L psi + h.c. with c = -M (18.2)
        self.assertEqual(terms["psipsibar_1"], ("-Mpsi", "diagonal"))
        self.assertEqual(terms["phi2D2_1"], ("1/2", None))
        self.assertEqual(terms["phi2_1"], ("-1/2*Mphi**2", None))
        # tadpole left out, flavored Yukawas free (one complex coupling,
        # c psibar P_L psi phi + h.c.)
        self.assertNotIn("psipsibar_2", terms)
        self.assertNotIn("phi_1", terms)
        self.assertEqual(terms["psipsibarphi_1"], ("lampsipsicphix1", None))
        parameters = {p["name"]: p for p in self.doc["theory"]["parameters"]}
        self.assertEqual(parameters["lampsipsicphix1"], dict(
            name="lampsipsicphix1", real=False, indices=2, wilson_coefficient=False))
        roles = {op["coefficient"]["name"]: op["hermiticity"]["kind"]
                 for cls in self.doc["classes"] for op in cls["operators"]}
        self.assertEqual((roles["psipsibar_1"], roles["psipsibarphi_1"]), ("pair", "pair"))
        self.assertEqual((self.doc["theory"]["majorana"], self.doc["theory"]["base_fields"]), ([], []))

    def test_free_theory_canonical(self):
        """`free_theory(..., canonical=True)` (19.2): the kinetic and mass
        operators carry their canonical factors, so that a coefficient 1
        (delta_ij with flavors) is canonical and a mass coefficient is M^2
        or m; the coefficients stay free Wilson coefficients."""
        names = {op["id"]: op["coefficient"]["name"] for cls in self.doc["classes"] for op in cls["operators"]}
        plain = free_theory(self.doc)
        self.assertFalse(any("factor" in t for t in plain["terms"]))
        doc = dict(self.doc, theory=free_theory(self.doc, canonical=True))
        factors = {names[t["operator"]]: t.get("factor") for t in doc["theory"]["terms"]}
        self.assertEqual(
            {name: f for name, f in factors.items() if f is not None},
            {"B2_1": "-1/4", "psipsibarD1_1": "-1", "psipsibarD1_2": "-1", "llbarD1_1": "-1",
             "psipsibar_1": "-1", "phi2D2_1": "1/2", "phi2_1": "-1/2", "HHbar_1": "-1"},
        )
        self.assertEqual([t["coefficient"] for t in doc["theory"]["terms"]],
                         [t["coefficient"] for t in plain["terms"]])
        self.assertEqual(validate(doc), [])
        theory = Theory(doc)
        ops = {op["coefficient"]["name"]: op for cls in doc["classes"] for op in cls["operators"]}
        self.assertEqual(theory.factor(ops["B2_1"]), sp.Rational(-1, 4))
        self.assertEqual(theory.factor(ops["HHbarD2_1"]), 1)
        text = ModelWriter(doc, "Canon").files()["Canon.fr"]
        self.assertIn("(-1/4)*alphaB2x1*", text)
        self.assertIn("(-1)*alphapsipsicD1x1[", text)

    def test_complete_dirac_mass(self):
        """The complete theory: the gamma5 mass of a Dirac field without
        flavors is the imaginary part of its mass operator's coefficient."""
        su2 = algebra("SU2")
        chi = Field("chi", None, irrep("SU2", "0"), [1], fermion, 1.5,
                    lorentz=spinor_type(Chirality.DIRAC))
        doc = EFT(su2, [chi, chi.conjugate]).green_basis(4).to_document(hermiticity=True)
        names = {op["id"]: op["coefficient"]["name"] for cls in doc["classes"] for op in cls["operators"]}
        for complete, expected in ((False, "-Mchi"), (True, "-Mchi + I*lamchichicx1")):
            theory = canonical_theory(doc, {"chi": "Mchi"}, complete=complete)
            terms = {names[t["operator"]]: t["coefficient"] for t in theory["terms"]}
            self.assertEqual(terms["chichibar_1"], expected)
        self.assertEqual(validate(self.doc), [])

    def test_chiral_fields_are_massless(self):
        with self.assertRaisesRegex(ValueError, "chiral"):
            canonical_theory(self.doc, {"l": "Ml"})

    def test_flavored_coefficients(self):
        doc = copy.deepcopy(self.doc)
        for term in doc["theory"]["terms"]:
            term.pop("flavor", None)
        with self.assertRaisesRegex(ValueError, "diagonal"):
            Theory(doc)

    def test_writers(self):
        fr = ModelWriter(self.doc, "Plain").fr_file()
        # the delta: one flavor symbol
        self.assertIn("(-Mpsi)*ProjM[sp1, sp2]*(psibar[sp1, ff1].psi[sp2, ff1])", fr)
        # non-hermitian operator, complex flavored coupling: C O + h.c.
        self.assertIn("lampsipsicphix1[ff1, ff2]*ProjM[sp1, sp2]*(psibar[sp1, ff2].psi[sp2, ff1])*phi", fr)
        self.assertIn("lagpair + HC[lagpair]", fr)


if __name__ == "__main__":
    unittest.main()
