import pickle
import unittest

import basisgen as bg
from basisgen.coefficients import IrrepBasisLabel, simplified, sparse_rows
from basisgen.optional_sympy_import import sp
from basisgen.weights import Weight


class TestSimplified(unittest.TestCase):
    def test_as_nsimplify(self):
        """The same as nsimplify of the expanded number, also for the
        numbers that are returned without calling it."""
        half = sp.Rational(1, 2)
        values = [
            0, 1, -3, half, -sp.Rational(7, 12), sp.I, -sp.I / 3, half + sp.I / 4,
            (1 + sp.I) * (1 - 2 * sp.I) / 6, sp.Rational(999, 1000), sp.Rational(1000, 999),
            sp.Rational(997, 991) - sp.Rational(1000, 997) * sp.I,
            sp.Rational(1001, 3), sp.Rational(1, 1009), sp.Rational(12345, 6789) * sp.I,
            sp.sqrt(2) / 2, sp.sqrt(3) * sp.I / 6, half + sp.sqrt(6) / 3,
            sp.sqrt(2) * (sp.sqrt(2) + sp.I) / 4, 1 / sp.sqrt(2),
        ]
        for value in values:
            with self.subTest(value=value):
                expected = sp.nsimplify(sp.expand(value))
                result = simplified(value)
                self.assertEqual(result, expected)
                self.assertEqual(str(result), str(expected))
                self.assertEqual(sp.srepr(result), sp.srepr(expected))

    def test_small_fractions(self):
        """nsimplify does not change the fractions with numerators and
        denominators up to 1000: the ones that are not passed to it."""
        for p, q in [(1, 2), (1, 1000), (1000, 1), (999, 1000), (1000, 999),
                     (997, 991), (-983, 977), (1, 997), (500, 999), (-1000, 1)]:
            value = sp.Rational(p, q)
            with self.subTest(value=value):
                self.assertEqual(sp.nsimplify(value), value)
                self.assertEqual(sp.nsimplify(value * sp.I), value * sp.I)
                self.assertEqual(sp.nsimplify(1 - value * sp.I), 1 - value * sp.I)


class TestSparseRows(unittest.TestCase):
    def test_rows(self):
        matrix = sp.Matrix([[0, 2, 0], [0, 0, 0], [sp.I, 0, sp.sqrt(2)]])
        self.assertEqual(
            sparse_rows(matrix), {0: [(1, 2)], 2: [(0, sp.I), (2, sp.sqrt(2))]}
        )
        self.assertEqual(sparse_rows(sp.zeros(2, 3)), {})
        product = matrix * matrix  # entries that cancel are not kept
        product[0, 0] = sp.sqrt(2) - sp.sqrt(2)
        self.assertNotIn(0, [column for column, _ in sparse_rows(product).get(0, [])])
        for row, entries in sparse_rows(product).items():
            self.assertEqual(entries, sorted(entries, key=lambda entry: entry[0]))
            for column, entry in entries:
                self.assertEqual(entry, product[row, column])


class TestIrrepBasisLabel(unittest.TestCase):
    def test_hash(self):
        """The hash is kept, but not when the label is saved: the hashes
        of text change from one run to another."""
        label = IrrepBasisLabel(Weight([1, -1]), 0, bg.standard)
        same = IrrepBasisLabel(Weight([1, -1]), 0, bg.standard)
        self.assertEqual(hash(label), hash(same))
        self.assertEqual({label: 1}[same], 1)
        self.assertNotEqual(label, IrrepBasisLabel(Weight([1, -1]), 0, bg.dual))
        self.assertNotEqual(label, IrrepBasisLabel(Weight([1, -1]), 1, bg.standard))
        saved = pickle.loads(pickle.dumps(label))
        self.assertNotIn("_hash", vars(saved))
        self.assertEqual(saved, label)
        self.assertEqual({label: 1}[saved], 1)


class TestCoefficientArguments(unittest.TestCase):
    """Bases by name, the checks of the arguments and the trivial irrep."""

    def test_bases_by_name(self):
        for irrep in [bg.irrep("SU3", "1 0"), bg.irrep("SU2", "1"), bg.irrep("SU3", "1 1")]:
            with self.subTest(str(irrep)):
                by_member = bg.singlet_coefficients([irrep, irrep], [bg.standard, bg.dual])
                self.assertTrue(by_member)
                for names in [["standard", "dual"], ["standard", "conjugate"]]:
                    self.assertEqual(bg.singlet_coefficients([irrep, irrep], names), by_member)

    def test_arguments_are_checked(self):
        doublet, triplet = bg.irrep("SU2", "1"), bg.irrep("SU3", "1 0")
        with self.assertRaisesRegex(ValueError, "one 'standard' or 'dual' per irrep"):
            bg.singlet_coefficients([doublet, doublet], ["standard"])
        with self.assertRaisesRegex(ValueError, "one 'standard' or 'dual' per irrep"):
            bg.singlet_coefficients([doublet, doublet], "dual")
        with self.assertRaisesRegex(ValueError, "unknown basis 'foo'"):
            bg.singlet_coefficients([doublet, doublet], ["standard", "foo"])
        with self.assertRaisesRegex(ValueError, "of one algebra"):
            bg.singlet_coefficients([doublet, triplet])
        with self.assertRaisesRegex(TypeError, "irreps"):
            bg.singlet_coefficients([doublet, "x"])
        with self.assertRaisesRegex(TypeError, "a list of irreps"):
            bg.singlet_coefficients(doublet)

    def test_matrices_of_the_trivial_irrep(self):
        self.assertEqual(bg.irrep("", "").matrices(), [])


if __name__ == "__main__":
    unittest.main()
