"""Model documents (`basisgen.models`): the SM and its extensions, light
theories and their EFTs, standalone models."""

import unittest
from fractions import Fraction

from basisgen import Field, L_spinor, boson, fermion, irrep, scalar
from basisgen.algebras import SemisimpleAlgebra
from basisgen.lorentz import Chirality, spinor_type
from basisgen.models import (
    basis_document,
    extension_document,
    light_theory_documents,
    sm_algebra,
    sm_eft_document,
    sm_extension_document,
    sm_fields,
    standalone_document,
)
from basisgen.representations import Irrep
from basisgen.serialization import validate
from basisgen.weights import Weight

SM_NAMES = ["B", "G", "Q", "W", "d", "e", "l", "phi", "u"]


def parameters(doc):
    return {p["name"]: p for p in doc["theory"]["parameters"]}


def terms(doc):
    names = {op["id"]: op["coefficient"]["name"] for cls in doc["classes"] for op in cls["operators"]}
    return {names[t["operator"]]: t["coefficient"] for t in doc["theory"]["terms"]}


def singlet_field(name, **options):
    return Field(name, scalar, irrep("SU3 x SU2", "0 0 0"), [0], boson, 1, **options)


class TestSMExtensions(unittest.TestCase):
    def test_singlet(self):
        doc = sm_extension_document([singlet_field("S")], {"S": "MS"})
        self.assertEqual(validate(doc), [])
        self.assertEqual(doc["theory"]["base_fields"], SM_NAMES)
        self.assertEqual(doc["theory"]["majorana"], [])
        self.assertEqual(doc["theory"]["masses"], {"S": "MS"})
        self.assertTrue({"MS", "lamS3x1", "lamS4x1", "lamphiphicSx1", "lamphiphicS2x1"} <= set(parameters(doc)))
        self.assertFalse(any(p.get("wilson_coefficient") for p in parameters(doc).values()))
        self.assertNotIn("lamSx1", parameters(doc))
        complete = sm_extension_document([singlet_field("S")], {"S": "MS"}, complete=True)
        self.assertIn("lamSx1", parameters(complete))   # the tadpole

    def test_couplings_above_dimension_four_are_wilson_coefficients(self):
        doc = sm_extension_document([singlet_field("sa")], {"sa": "ms"}, complete=True, dimension=5)
        p = parameters(doc)
        self.assertTrue(p["lamsa5x1"]["wilson_coefficient"])
        self.assertTrue(p["lamG2sax1"]["wilson_coefficient"])
        self.assertFalse(p["lamsa4x1"]["wilson_coefficient"])

    def test_seesaw(self):
        N = Field("N", None, irrep("SU3 x SU2", "0 0 0"), [0], fermion, 1.5, lorentz=spinor_type(Chirality.R))
        doc = sm_extension_document([N, N.conjugate], {"N": "MN"}, majorana={"N"})
        self.assertEqual(doc["theory"]["majorana"], ["N"])
        self.assertIn("-1/2*MN", terms(doc).values())
        with self.assertRaises(ValueError):   # a chiral field's mass needs it Majorana
            sm_extension_document([N, N.conjugate], {"N": "MN"})

    def test_a_field_given_no_mass_gets_a_mass_coupling_when_complete(self):
        X = Field("X", scalar, irrep("SU3 x SU2", "0 0 0"), [1], boson, 1, number_of_flavors=2)
        plain = sm_extension_document([X, X.conjugate], {})
        complete = sm_extension_document([X, X.conjugate], {}, complete=True)
        self.assertNotIn("lamXXcx1", parameters(plain))
        self.assertEqual(parameters(complete)["lamXXcx1"]["indices"], 2)
        self.assertNotIn("lamphiphicx1", parameters(complete))   # the Higgs mass is the base's

    def test_new_gauge_groups(self):
        singlet = Irrep(sm_algebra(), Weight([0, 0, 0]))
        X = Field.strength_tensor("X", singlet, [0, 0])
        S = Field("Sd", scalar, singlet, [0, 1], boson, 1)
        doc = sm_extension_document([X, S, S.conjugate], {"Sd": "MSd"}, complete=True, extra_charges=1)
        self.assertEqual(len(doc["model"]["gauge"]["abelian"]), 2)
        self.assertIn("lamBXx1", parameters(doc))   # the kinetic mixing
        algebra_ = sm_algebra("SU2")
        WD = Field.strength_tensor("WD", Irrep(algebra_, Weight([0, 0, 0, 2])), [0])
        chi = Field("chi", scalar, Irrep(algebra_, Weight([0, 0, 0, 1])), [0], boson, 1)
        doc = sm_extension_document([WD, chi, chi.conjugate], {"chi": "Mchi"}, extra_algebra="SU2")
        self.assertEqual(len(doc["model"]["gauge"]["factors"]), 3)
        self.assertEqual(validate(doc), [])

    def test_eft(self):
        """The SMEFT (1 flavor, d = 6) and its extension by a light ALP-like
        singlet: every coefficient a Wilson coefficient."""
        smeft = sm_eft_document(n_flavors=1)
        self.assertEqual(smeft["theory"]["base_fields"], SM_NAMES)
        self.assertTrue(all(p["wilson_coefficient"] for p in smeft["theory"]["parameters"]))
        alp = sm_eft_document([singlet_field("a")], dimension=5, n_flavors=1, masses={"a": "ma"})
        p = parameters(alp)
        self.assertFalse(p["ma"].get("wilson_coefficient"))
        self.assertTrue(p["alphaG2ax1"]["wilson_coefficient"])
        self.assertEqual(validate(alp), [])


class TestLightTheories(unittest.TestCase):
    """A U(1) theory with a light scalar phi, extended by a heavy scalar
    sigma; a standalone model."""

    @classmethod
    def setUpClass(cls):
        cls.u1 = SemisimpleAlgebra([])
        singlet = Irrep(cls.u1, Weight([]))
        phi = Field("phi", scalar, singlet, [Fraction(1, 2)], boson, 1)
        cls.sigma = Field("sigma", scalar, singlet, [Fraction(1)], boson, 1)
        cls.S = Field("S", scalar, singlet, [0], boson, 1)
        cls.light = [phi, phi.conjugate, Field.strength_tensor("A", singlet, [0])]

    def test_light_theory_and_extension(self):
        base, eft = light_theory_documents(self.u1, self.light, {"phi": "mphi"})
        self.assertEqual(base["theory"]["masses"], {"phi": "mphi"})
        self.assertIn("lamphi2phic2x1", parameters(base))
        self.assertTrue(all(p["wilson_coefficient"] for p in eft["theory"]["parameters"]))
        uv = extension_document(self.u1, self.light, [self.sigma, self.sigma.conjugate], {"sigma": "Msigma"})
        self.assertEqual(uv["theory"]["base_fields"], ["A", "phi"])
        self.assertTrue({"lamsigma2sigmac2x1", "lamphiphicsigmasigmacx1", "lamphi2sigmacx1"}
                        <= set(parameters(uv)))

    def test_standalone_is_complete_by_default(self):
        fields = self.light[:2] + [self.S, self.light[2]]
        complete = standalone_document(self.u1, fields, {"S": "MS"})
        plain = standalone_document(self.u1, fields, {"S": "MS"}, complete=False)
        self.assertEqual(set(parameters(complete)) - set(parameters(plain)), {"lamSx1", "lamphiphicx1"})
        self.assertEqual(complete["theory"]["base_fields"], [])


class TestFieldNames(unittest.TestCase):
    """Two fields cannot share a name: the document would rename the second
    one (a new `phi` would be `phi2`, with the mass given for it on the
    Higgs), or merge them if they differ only in the charges."""

    def test_new_field_named_like_an_sm_field(self):
        for name in SM_NAMES:
            for builder in (
                lambda field: sm_extension_document([field], {name: "M"}),
                lambda field: sm_extension_document([field], {}),
                lambda field: sm_eft_document([field], dimension=4),
            ):
                with self.assertRaisesRegex(ValueError, "name of a base field: %s " % name):
                    builder(singlet_field(name))
        # embedded in a larger algebra, and given by its conjugate alone
        phi = Field("phi", scalar, Irrep(sm_algebra("SU2"), Weight([0, 0, 0, 1])), [0], boson, 1)
        with self.assertRaisesRegex(ValueError, "name of a base field: phi "):
            sm_extension_document([phi.conjugate], {}, extra_algebra="SU2")

    def test_differing_only_in_the_charges(self):
        """Equal fields for `Field.__eq__`: a doublet of hypercharge 3/2, or
        the Higgs itself, is not taken for the SM's."""
        for charge in (Fraction(3, 2), Fraction(1, 2)):
            phi = Field("phi", scalar, irrep("SU3 x SU2", "0 0 1"), [charge], boson, 1)
            with self.assertRaisesRegex(ValueError, "name of a base field: phi "):
                sm_extension_document([phi, phi.conjugate], {})

    def test_other_names_are_allowed(self):
        phi2 = Field("phi2", scalar, irrep("SU3 x SU2", "0 0 1"), [Fraction(1, 2)], boson, 1)
        doc = sm_extension_document([phi2, phi2.conjugate], {"phi2": "M"}, n_flavors=1)
        self.assertEqual(sorted(field["name"] for field in doc["model"]["fields"]), sorted(SM_NAMES + ["phi2"]))
        self.assertEqual(doc["theory"]["masses"], {"phi2": "M"})

    def test_no_sm(self):
        u1 = SemisimpleAlgebra([])
        singlet = Irrep(u1, Weight([]))

        def field(name, charge, **options):
            return Field(name, scalar, singlet, [charge], boson, 1, **options)

        phi, A = field("phi", 1), Field.strength_tensor("A", singlet, [0])
        light = [phi, phi.conjugate, A]
        with self.assertRaisesRegex(ValueError, "name of a base field: phi "):
            extension_document(u1, light, [field("phi", 0)], {"phi": "M"})
        X = field("X", 1)
        for other in (field("X", 2), field("X", 1, number_of_flavors=2),
                      Field("X", L_spinor, singlet, [1], fermion, Fraction(3, 2))):
            fields = [X, X.conjugate, other, other.conjugate]
            for builder in (
                lambda: basis_document(u1, fields, 4),
                lambda: standalone_document(u1, fields, {"X": "M"}),
                lambda: light_theory_documents(u1, fields),
                lambda: extension_document(u1, light, fields, {"X": "M"}),
            ):
                with self.assertRaisesRegex(ValueError, "two different fields are named X"):
                    builder()
        # a missing charge is zero: one field, listed twice (refused by EFT)
        S = [Field("S", scalar, singlet, charges, boson, 1) for charges in ([], [0])]
        with self.assertRaisesRegex(ValueError, "listed twice"):
            basis_document(u1, light + S, 2)


class TestNoGaugeGroup(unittest.TestCase):
    """A model of singlets with no gauge group (19.1): the algebra None
    (or "") and fields with no internal irrep."""

    def fields(self, irrep_, charges):
        S = Field("S", scalar, irrep_, list(charges), boson, 1)
        psi = Field("psi", L_spinor, irrep_, list(charges), fermion, Fraction(3, 2), number_of_flavors=2)
        return [S, psi, psi.conjugate]

    def test_no_gauge_group(self):
        from basisgen import algebra

        none = basis_document(None, self.fields(None, []), 5)
        self.assertEqual(none["model"]["gauge"], {"factors": [], "abelian": []})
        self.assertEqual(algebra(""), SemisimpleAlgebra([]))
        su2 = basis_document("SU2", self.fields(irrep("SU2", "0"), []), 5)
        self.assertEqual(
            [[op["coefficient"]["name"] for op in cls["operators"]] for cls in none["classes"]],
            [[op["coefficient"]["name"] for op in cls["operators"]] for cls in su2["classes"]],
        )
        doc = standalone_document(None, self.fields(None, []), {"S": "MS"})
        self.assertEqual(doc["theory"]["masses"], {"S": "MS"})
        self.assertEqual(validate(doc), [])


class TestStableNames(unittest.TestCase):
    """Names and ids of a class depend on the class (its fields, in the
    model's relative order) and the options, not on the other fields
    (19.4): the SM plus S, and plus S, a vector-like lepton E and a triplet
    T, at d = 6."""

    def test_other_fields_do_not_rename(self):
        S = singlet_field("S")
        E = Field("E", None, irrep("SU3 x SU2", "0 0 0"), [Fraction(-1)], fermion, Fraction(3, 2),
                  lorentz=spinor_type(Chirality.DIRAC))
        T = Field("T", scalar, irrep("SU3 x SU2", "0 0 2"), [0], boson, 1)

        def table(doc):
            return {
                (tuple(sorted((c["field"], c["conjugate"], c["multiplicity"]) for c in cls["content"])),
                 cls["n_derivatives"]): [(op["coefficient"]["name"], op["id"]) for op in cls["operators"]]
                for cls in doc["classes"]
            }

        small = table(basis_document(sm_algebra(), sm_fields(1) + [S], 6))
        large = table(basis_document(sm_algebra(), sm_fields(1) + [S, E, E.conjugate, T], 6))
        self.assertGreater(len(large), len(small))
        self.assertEqual({k: large[k] for k in small}, small)


if __name__ == "__main__":
    unittest.main()
