import basisgen as bg
from basisgen.algebras import Series, SimpleAlgebra, SemisimpleAlgebra
from basisgen.lorentz import lorentz_algebra
from basisgen.parsing import parse_weight, parse_algebra
from basisgen.weights import Weight

import unittest


class TestParsing(unittest.TestCase):
    def test_weights(self):
        self.assertEqual(
            parse_weight('3'),
            Weight([3])
        )

        self.assertEqual(
            parse_weight('1 2'),
            Weight([1, 2])
        )

        self.assertEqual(
            parse_weight('8 -9 1'),
            Weight([8, -9, 1])
        )

        self.assertEqual(
            parse_weight('  1  8 -5   -11  4 2 '),
            Weight([1, 8, -5, -11, 4, 2])
        )

    def test_algebras(self):
        self.assertEqual(
            parse_algebra('A1'),
            SimpleAlgebra(Series.A, 1)
        )

        self.assertEqual(
            parse_algebra('E7'),
            SimpleAlgebra(Series.E, 7)
        )

        self.assertEqual(
            parse_algebra('D123'),
            SimpleAlgebra(Series.D, 123)
        )

        self.assertEqual(
            parse_algebra('Sp8'),
            SimpleAlgebra(Series.C, 4)
        )

        self.assertEqual(
            parse_algebra('SO4 x SU3 x SU2'),
            SemisimpleAlgebra([
                SimpleAlgebra(Series.A, 1),
                SimpleAlgebra(Series.A, 1),
                SimpleAlgebra(Series.A, 2),
                SimpleAlgebra(Series.A, 1)
            ])
        )

        self.assertEqual(
            parse_algebra(' A3+ F4+B23 +  A3  '),
            SemisimpleAlgebra([
                SimpleAlgebra(Series.A, 3),
                SimpleAlgebra(Series.F, 4),
                SimpleAlgebra(Series.B, 23),
                SimpleAlgebra(Series.A, 3)
            ])
        )


class TestLabels(unittest.TestCase):
    """The labels of irreps: wrong ones are refused and named."""

    def test_bad_labels_are_refused(self):
        for labels in [[1.7, 0], "1/2 0", "1,0", "1_0 0", [True, 0], "a b"]:
            with self.subTest(labels=labels):
                with self.assertRaisesRegex(ValueError, "is not a Dynkin label"):
                    bg.irrep("SU3", labels)

    def test_the_bad_label_is_named(self):
        with self.assertRaisesRegex(ValueError, "^'1/2' is not a Dynkin label"):
            parse_weight("1/2")
        with self.assertRaisesRegex(ValueError, r"^1.7 in \[1.7, 0\] is not"):
            parse_weight([1.7, 0])
        with self.assertRaisesRegex(TypeError, "Dynkin labels"):
            bg.irrep("SU2", None)

    def test_good_labels(self):
        triplet = bg.irrep("SU3", "1 0")
        self.assertEqual(bg.irrep("SU3", [1.0, 0]), triplet)
        self.assertEqual(bg.irrep("SU3", (1, 0)), triplet)
        self.assertEqual(bg.irrep("SU2", 1), bg.irrep("SU2", "1"))
        with self.assertRaisesRegex(ValueError, "has rank 2"):
            bg.irrep("SU3", 1)
        with self.assertRaisesRegex(ValueError, "non-negative"):
            bg.irrep("SU3", "-1 0")


class TestAlgebraNames(unittest.TestCase):
    """The names of algebras: wrong ones are refused and named."""

    def test_bad_names(self):
        hints = {
            "SU0": r"there is no SU\(0\)",
            "SU1": r"there is no SU\(1\)",
            "D2": r"use 'A1 \+ A1', or 'SU2 x SU2'",
            "D3": "use A3, or SU4",
            "B1": "use A1, or SU2",
            "C1": "use A1, or SU2",
            "E5": "E5 = D5",
            "E9": "6 <= n <= 8",
            "G3": "n = 2",
            "SO1": r"there is no SO\(1\)",
            "SO3": "use SU2",
            "SO6": "use SU4",
        }
        for name, hint in hints.items():
            with self.subTest(name):
                pattern = r"^'{}' is not a simple Lie algebra \(.*{}".format(name, hint)
                with self.assertRaisesRegex(ValueError, pattern):
                    parse_algebra(name)

    def test_the_bad_text_is_named(self):
        with self.assertRaisesRegex(ValueError, "^'xyz' is not"):
            parse_algebra("xyz")
        with self.assertRaisesRegex(ValueError, "^'SU3 x' is not"):
            parse_algebra("SU3 x")
        with self.assertRaisesRegex(ValueError, "mixes the separators"):
            parse_algebra("SU3 + SU2 x SU2")
        self.assertEqual(parse_algebra("E6 x A2"), parse_algebra("E6 + SU3"))

    def test_so4_is_not_the_shared_lorentz_algebra(self):
        so4 = parse_algebra("SO4")
        self.assertEqual(so4, lorentz_algebra)
        self.assertIsNot(so4, lorentz_algebra)
        so4.simple_algebras.append(SimpleAlgebra(Series.A, 2))
        self.assertEqual(len(lorentz_algebra.simple_algebras), 2)


if __name__ == '__main__':
    unittest.main()
