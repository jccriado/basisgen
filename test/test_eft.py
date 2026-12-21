"""Fields and EFTs: the counting of field strengths, the validation of
fields and of the options of the EFT methods, and the comparisons."""

import unittest
import warnings

from fractions import Fraction

import basisgen as bg
from basisgen.eft import Field, FieldContent


def nonzero(counts):
    return {key: count for key, count in counts.items() if count}


class TestFieldStrengthCounting(unittest.TestCase):
    """The counting fields of a field strength carry its flavors, dimension
    and statistics."""

    def test_flavors(self):
        B = bg.Field("B", bg.field_strength, number_of_flavors=2)
        eft = bg.EFT(None, [B])
        self.assertEqual(eft.invariants(4).count(flavors=True), 6)
        self.assertEqual(eft.on_shell_basis(4).count(flavors=True), 6)

    def test_flavors_non_abelian(self):
        W = bg.Field("W", bg.field_strength, bg.irrep("SU2", "2"), number_of_flavors=2)
        eft = bg.EFT("SU2", [W])
        self.assertEqual(
            eft.invariants(6, on_shell=False).count(flavors=True, by_class=True),
            nonzero(eft.green_basis_4D(6).count(flavors=True, by_class=True)),
        )

    def test_dimension(self):
        F = bg.Field("F", bg.field_strength, dimension=3)
        eft = bg.EFT(None, [F])
        self.assertEqual(
            eft.invariants(6, on_shell=False).count(by_class=True),
            nonzero(eft.green_basis_4D(6).count(by_class=True)),
        )

    def test_parts(self):
        F = bg.Field("F", bg.field_strength, number_of_flavors=3, dimension=3)
        for part in F.counting_fields():
            self.assertEqual(
                (part.number_of_flavors, part.dimension, part.statistics),
                (3, 3, bg.boson),
            )
        # the old signature
        FL, FR = Field.strength_tensors("F", None, [0])
        self.assertEqual((FL.dimension, FR.number_of_flavors), (2, 1))

    def test_conjugate_keeps_bianchi(self):
        FL, FR = Field.strength_tensors("F", None, [0])
        self.assertTrue(FR.conjugate._force_use_eom)
        self.assertFalse(FL.conjugate._force_use_eom)


def doublet(name="H", charge=0.5):
    return bg.Field(name, bg.scalar, bg.irrep("SU2", "1"), [charge])


class TestComparisons(unittest.TestCase):
    def test_other_types(self):
        H = doublet()
        self.assertFalse(H == None)  # noqa: E711
        self.assertTrue(H != "H")
        self.assertIn(H, ["H", H])
        self.assertFalse(H**2 == None)  # noqa: E711
        eft = bg.EFT("SU2", [H, H.conjugate])
        self.assertFalse(eft.invariants(4) == None)  # noqa: E711
        self.assertFalse(eft.covariants(2) == "x")
        self.assertEqual(eft.invariants(4), eft.invariants(4))
        with self.assertRaises(TypeError):
            hash(eft.invariants(4))

    def test_charges_statistics_dimension(self):
        t = bg.irrep("SU3", "1 0")
        u = bg.Field("q", bg.R_spinor, t, [2/3])
        d = bg.Field("q", bg.R_spinor, t, [-1/3])
        self.assertNotEqual(u, d)
        self.assertEqual(bg.Field("a", bg.scalar, None, [0]), bg.Field("a", bg.scalar))
        self.assertNotEqual(bg.Field("a", bg.scalar), bg.Field("a", bg.scalar, dimension=2))
        # the flavors are not compared: the classes of EFTs with different
        # numbers of flavors are the same
        self.assertEqual(
            bg.Field("a", bg.scalar), bg.Field("a", bg.scalar, number_of_flavors=2)
        )


class TestEFTFields(unittest.TestCase):
    def assertRefused(self, error, fields, algebra=None, message=None):
        with self.assertRaises(error) as context:
            bg.EFT(algebra, fields)
        if message:
            self.assertIn(message, str(context.exception))

    def test_duplicates(self):
        phi = bg.Field("phi", bg.scalar)
        self.assertRefused(ValueError, [phi, phi], message="listed twice")
        self.assertRefused(ValueError, [phi, bg.Field("phi", bg.scalar)], message="listed twice")
        self.assertRefused(
            ValueError, [phi, bg.Field("phi", bg.scalar, dimension=2)],
            message="two different fields are named phi",
        )
        t = bg.irrep("SU3", "1 0")
        u = bg.Field("q", bg.R_spinor, t, [2/3])
        d = bg.Field("q", bg.R_spinor, t, [-1/3])
        self.assertRefused(ValueError, [u, u.conjugate, d, d.conjugate], "SU3")

    def test_names_of_the_counting(self):
        psi = bg.Field("psi", bg.Dirac_spinor)
        chi = bg.Field("psiL", bg.L_spinor)
        for fields in ([psi, psi.conjugate, chi, chi.conjugate], [chi, chi.conjugate, psi, psi.conjugate]):
            self.assertRefused(ValueError, fields, message="field psiL has the name of a part of field psi")
        W = bg.Field("W", bg.field_strength)
        self.assertRefused(ValueError, [bg.Field("WR", bg.scalar), W], message="WR")
        with self.assertRaises(ValueError):
            bg.Field("phi#1", bg.scalar)

    def test_not_fields(self):
        phi = bg.Field("phi", bg.scalar)
        self.assertRefused(TypeError, phi)
        self.assertRefused(TypeError, ["phi"])
        self.assertRefused(TypeError, "phi")

    def test_algebra_message(self):
        self.assertRefused(
            ValueError, [doublet()], message="but the gauge algebra is trivial (no gauge group)"
        )
        self.assertRefused(
            ValueError, [bg.Field("a", bg.scalar)], "SU2",
            message="field a is in an irrep of trivial (no gauge group)",
        )

    def test_counterterms_keep_their_gauge_fields(self):
        # a formal gauge field has the name of its field strength
        W = bg.Field("W", bg.field_strength, bg.irrep("SU2", "2"))
        A = Field.gauge_field("W", bg.irrep("SU2", "2"), [])
        self.assertEqual([field.name for field in bg.EFT("SU2", [W, A]).fields], ["W", "W"])


class TestFieldValidation(unittest.TestCase):
    def test_names(self):
        for name in ["", None, "a b", "a#b", 3]:
            with self.assertRaises((TypeError, ValueError)):
                bg.Field(name, bg.scalar)
        with self.assertRaises(ValueError) as context:
            bg.Field("H*", bg.scalar)
        self.assertIn("conjugate", str(context.exception))
        H = bg.Field("H", bg.scalar, None, [1])
        self.assertEqual(H.conjugate.name, "H*")
        self.assertEqual(H.conjugate.conjugate, H)

    def test_lorentz(self):
        for lorentz in [bg.irrep("SU2", "1"), "scalar", None]:
            with self.assertRaises(TypeError) as context:
                bg.Field("a", lorentz)
            self.assertIn("Lorentz", str(context.exception))
        bg.Field("a", bg.irrep("SU2 x SU2", "2 0"))  # an irrep of the Lorentz algebra

    def test_internal_irrep(self):
        with self.assertRaises(TypeError) as context:
            bg.Field("a", bg.scalar, [1])
        self.assertIn("fourth argument", str(context.exception))
        with self.assertRaises(TypeError):
            bg.Field("a", bg.scalar, "1")

    def test_dimension(self):
        for dimension in ["1", 1j, True]:
            with self.assertRaises(TypeError):
                bg.Field("a", bg.scalar, dimension=dimension)
        for dimension in [float("inf"), float("nan"), 0, -1]:
            with self.assertRaises(ValueError):
                bg.Field("a", bg.scalar, dimension=dimension)

    def test_flavors(self):
        for flavors in [True, 0, 1.0, "2"]:
            with self.assertRaises(ValueError):
                bg.Field("a", bg.scalar, number_of_flavors=flavors)

    def test_keyword_only(self):
        # the seventh argument was number_of_derivatives
        with self.assertRaises(TypeError):
            bg.Field("l", bg.L_spinor, None, [1], "fermion", 1.5, 3)
        l = bg.Field("l", bg.L_spinor, None, [1], "fermion", 1.5, number_of_flavors=3)
        self.assertEqual((l.number_of_flavors, l.number_of_derivatives), (3, 0))

    def test_charges_are_copied(self):
        charges = [1]
        field = bg.Field("a", bg.scalar, None, charges)
        charges.append(2)
        self.assertEqual(field.charges, [1])


class TestOptions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        H = doublet()
        cls.eft = bg.EFT("SU2", [H, H.conjugate])

    def test_max_dimension(self):
        methods = [
            self.eft.invariants, self.eft.covariants, self.eft.green_basis,
            self.eft.green_basis_4D, self.eft.on_shell_basis, self.eft.counterterm_basis,
        ]
        for method in methods:
            for value in ["4", None, True]:
                with self.assertRaises(TypeError) as context:
                    method(value)
                self.assertIn("EFT.{}: max_dimension".format(method.__name__), str(context.exception))
            for value in [float("nan"), float("inf")]:
                with self.assertRaises(ValueError):
                    method(value)
        self.assertEqual(self.eft.invariants(4.0).count(), self.eft.invariants(4).count())

    def test_keyword_only(self):
        for method, arguments in [
            (self.eft.green_basis, (4, "NDR")),
            (self.eft.green_basis_4D, (4, 1)),
            (self.eft.on_shell_basis, (4, 1)),
            (self.eft.counterterm_basis, (4, True)),
            (self.eft.matching_problem, (["H"], {"H": "M"}, 6)),
        ]:
            with self.assertRaises(TypeError):
                method(*arguments)

    def test_options_of_the_4D_bases(self):
        count = self.eft.green_basis_4D(4).count()
        for scheme in ["NDR", "ndr", bg.Scheme()]:
            self.assertEqual(self.eft.green_basis_4D(4, scheme=scheme).count(), count)
        self.assertEqual(
            self.eft.on_shell_basis(4, reduce_statistics=True, ibp=True).count(),
            self.eft.on_shell_basis(4).count(),
        )
        for option in [dict(scheme="BMHV"), dict(ibp=False), dict(reduce_statistics=False)]:
            with self.assertRaises(TypeError) as context:
                self.eft.on_shell_basis(4, **option)
            self.assertIn("EFT.on_shell_basis", str(context.exception))
        with self.assertRaises(TypeError) as context:
            self.eft.green_basis_4D(4, unknown=1)
        self.assertIn("green_basis_4D", str(context.exception))
        with self.assertRaises(TypeError) as context:
            self.eft.counterterm_basis(4, unknown=1)
        self.assertIn("counterterm_basis", str(context.exception))
        self.assertEqual(
            self.eft.green_basis_4D(4, ignore_lower_dimension=True).count(),
            self.eft.invariants(4, on_shell=False, ignore_lower_dimension=True).count(),
        )

    def test_booleans(self):
        for options in [
            dict(on_shell="False"), dict(use_eom=1), dict(ignore_lower_dimension="no"),
            dict(verbose="yes"),
        ]:
            with self.assertRaises(TypeError):
                self.eft.invariants(4, **options)
            with self.assertRaises(TypeError):
                self.eft.covariants(2, **options)
        with self.assertRaises(TypeError):
            self.eft.green_basis(4, ignore_lower_dimension="True")
        # BasisGen 1: positional
        self.assertEqual(self.eft.invariants(4, False, True, False).count(), 2)

    def test_verbose_prints_once(self):
        import contextlib
        import io

        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.eft.invariants(4, verbose=True)
        self.assertEqual(out.getvalue().count("Computing invariants...\r"), 1)


class TestMatchingMasses(unittest.TestCase):
    def test_masses(self):
        phi = bg.Field("phi", bg.scalar, None, [1])
        s = bg.Field("s", bg.scalar)
        eft = bg.EFT(None, [phi, phi.conjugate, s])
        with self.assertRaisesRegex(ValueError, "the mass of the field phi is given twice"):
            eft.matching_problem([phi], {phi: "m", phi.conjugate: "m2"})
        with self.assertRaisesRegex(ValueError, "heavy fields need a mass"):
            eft.matching_problem([phi], None)
        # the same mass for a field and its conjugate, or by name
        eft.matching_problem([phi], {phi: "m", phi.conjugate: "m"})
        eft.matching_problem(["phi"], {"phi": "m"})


class TestReality(unittest.TestCase):
    def warnings_of(self, eft, method="invariants"):
        from basisgen.reality import RealFieldWarning

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            getattr(eft, method)(2)
        return [str(w.message) for w in caught if issubclass(w.category, RealFieldWarning)]

    def test_complex_field_alone(self):
        for method in ["invariants", "covariants"]:
            (message,) = self.warnings_of(bg.EFT("SU2", [doublet()]), method)
            self.assertIn("field H is listed without its conjugate", message)

    def test_field_strength_with_conjugate(self):
        W = bg.Field("W", bg.field_strength, bg.irrep("SU2", "2"))
        (message,) = self.warnings_of(bg.EFT("SU2", [W, W.conjugate]))
        self.assertIn("field strength W", message)

    def test_legitimate(self):
        s = bg.Field("s", bg.scalar, bg.irrep("SU2", "2"))
        self.assertEqual(self.warnings_of(bg.EFT("SU2", [s, s.conjugate])), [])
        self.assertEqual(self.warnings_of(bg.EFT("SU2", [s])), [])
        H = doublet()
        self.assertEqual(self.warnings_of(bg.EFT("SU2", [H, H.conjugate])), [])


class TestFloatDimensions(unittest.TestCase):
    def test_exact(self):
        s = bg.Field("s", bg.scalar, dimension=1.1)
        eft = bg.EFT(None, [s])
        self.assertIn((s**3, 0), eft.invariants(3.3).count(by_class=True))
        self.assertEqual(
            eft.invariants(3.3, ignore_lower_dimension=True).count(by_class=True), {(s**3, 0): 1}
        )
        self.assertEqual(
            eft.green_basis(3.3, ignore_lower_dimension=True).count(by_class=True), {(s**3, 0): 1}
        )
        self.assertEqual(s.dimension, Fraction(11, 10))
        self.assertEqual(bg.Field("q", bg.L_spinor, dimension=1.5).dimension, Fraction(3, 2))


class TestFieldContents(unittest.TestCase):
    def test_powers(self):
        H = doublet()
        Hc = H.conjugate
        self.assertEqual((H * Hc)**2, H**2 * Hc**2)
        self.assertEqual(H**0, FieldContent([]))
        self.assertEqual(hash(H**0), hash(FieldContent([])))
        self.assertEqual((H * Hc)**1, H * Hc)
        for wrong in [lambda: H * 2, lambda: 2 * H, lambda: H**1.5, lambda: H**"2", lambda: H * None]:
            with self.assertRaises(TypeError):
                wrong()
        with self.assertRaises(ValueError):
            H**-1


class TestCovariants(unittest.TestCase):
    def test_text(self):
        H = doublet()
        covariants = bg.EFT("SU2", [H, H.conjugate]).covariants(2)
        self.assertTrue(repr(covariants).startswith("<Covariants: "))
        for line in str(covariants).splitlines():
            self.assertTrue(line.startswith("[lorentz="))
            self.assertIn(", internal=", line)


class TestStandardModel(unittest.TestCase):
    def test_classes(self):
        from basisgen import standard_model as sm

        self.assertEqual(len(sm.sm_fermions()), 10)
        self.assertEqual(sm.sm_fermions()[0].number_of_flavors, 3)
        for n in (1, 3):
            classes = sm.sm_field_classes(n)
            self.assertEqual(classes[sm.Q(n)], "psi")
            text = sm.smeft(n).invariants(5).show_by_classes(classes)
            self.assertIn("psi^2", text)
        self.assertEqual(sm.Q().dimension, Fraction(3, 2))


if __name__ == "__main__":
    unittest.main()
