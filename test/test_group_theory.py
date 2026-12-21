import re
import unittest

import basisgen as bg
from basisgen.coefficients import singlet_coefficients
from basisgen.optional_sympy_import import sp
from basisgen.serialization import _generator_matrices, _varies

su2 = bg.irrep("SU2", "1")
su2_3 = bg.irrep("SU2", "2")
triplet = bg.irrep("SU3", "1 0")
antitriplet = bg.irrep("SU3", "0 1")
octet = bg.irrep("SU3", "1 1")
sextet = bg.irrep("SU3", "2 0")

CASES = [
    ([su2, su2], None),
    ([su2, su2], [bg.dual, bg.standard]),
    ([su2] * 4, None),
    ([su2_3, su2, su2], None),
    ([su2_3] * 3, None),
    ([triplet] * 3, None),
    ([triplet, antitriplet, triplet, antitriplet], None),
    ([triplet] * 4, [bg.standard, bg.dual, bg.dual, bg.standard]),
    ([octet] * 3, None),
    ([octet, triplet, antitriplet], None),
    ([sextet, bg.irrep("SU3", "0 2")], None),
    ([sextet, triplet, triplet], [bg.standard, bg.dual, bg.dual]),
    ([bg.irrep("SU2 x SU3", "1 1 0"), bg.irrep("SU2 x SU3", "1 0 1")], None),
    ([bg.irrep("SU2 x SU3", "1 1 0")] * 2, [bg.dual, bg.standard]),
    ([bg.irrep("SO10", "0 0 0 0 1")] * 2 + [bg.irrep("SO10", "1 0 0 0 0")], None),
    ([triplet], None),
]


def factor_of(document, index_type):
    reps = {rep["id"]: rep for rep in document.doc["model"]["representations"]}
    return reps[index_type.rstrip("*")]["factor"]


class TestIrrep(unittest.TestCase):
    def test_dimension(self):
        self.assertEqual(
            [bg.irrep("SU3", labels).dimension for labels in ["0 0", "1 0", "1 1", "2 0", "3 0"]],
            [1, 3, 8, 6, 10],
        )
        self.assertEqual(bg.irrep("SU3 x SU2", "1 0 1").dimension, 6)
        self.assertEqual(bg.irrep("SO10", "0 0 0 0 1").dimension, 16)
        self.assertEqual(bg.irrep("E6", "1 0 0 0 0 0").dimension, 27)

    def test_operations(self):
        self.assertEqual(str(triplet * antitriplet), "[1 1] + [0 0]")
        self.assertEqual(triplet + su2, bg.irrep("SU3 x SU2", "1 0 1"))
        self.assertEqual(bg.irrep("SU3 x SU2", "1 0 1")[1], su2)
        self.assertEqual(list(bg.irrep("SU3 x SU2", "1 0 1").split()), [triplet, su2])
        self.assertEqual(triplet.conjugate, antitriplet)
        self.assertEqual(str(triplet.power(2, bg.boson)), "[2 0]")
        self.assertEqual(str(triplet.power(2, bg.fermion)), "[0 1]")


class TestSinglets(unittest.TestCase):
    def test_exports(self):
        self.assertIn("singlets", bg.__all__)
        self.assertIs(bg.singlets, bg.group_theory.singlets)

    def test_bases_by_name(self):
        """The bases are given by name; `bg.standard` and `bg.dual` are
        the same values."""
        doublet = bg.irrep("SU2", "1")
        named = bg.singlets([doublet, doublet], ["dual", "standard"])
        self.assertEqual(named.bases, [bg.dual, bg.standard])
        self.assertEqual(
            named[0].components(),
            bg.singlets([doublet, doublet], [bg.dual, bg.standard])[0].components(),
        )
        for bases in ["dual", ["dual"], ["dual", "other"]]:
            with self.assertRaises(ValueError):
                bg.singlets([doublet, doublet], bases)

    def test_counts_match_singlet_coefficients(self):
        for irreps, bases in CASES:
            with self.subTest(irreps=irreps, bases=bases):
                self.assertEqual(
                    len(bg.singlets(irreps, bases)), len(singlet_coefficients(irreps, bases))
                )

    def test_components_are_independent_invariants(self):
        for irreps, bases in CASES:
            with self.subTest(irreps=irreps, bases=bases):
                singlets = bg.singlets(irreps, bases)
                document = singlets.document
                types = singlets.index_types
                generators = [_generator_matrices(document.doc, t) for t in types]
                vectors = []
                for singlet in singlets:
                    components = singlet.components()
                    self.assertTrue(components)
                    for key in components:
                        self.assertEqual(len(key), len(types))
                    vectors.append(components)
                    if any(g is None for g in generators):
                        continue  # weight-basis indices: checked by the document
                    for factor in dict.fromkeys(factor_of(document, t) for t in types):
                        acting = [
                            (k, g[factor]) for k, g in enumerate(generators) if factor in g
                        ]
                        for a in range(len(acting[0][1])):
                            self.assertFalse(
                                _varies(components, [(k, m[a]) for k, m in acting])
                            )
                keys = sorted({key for vector in vectors for key in vector})
                matrix = sp.Matrix([[vector.get(key, 0) for key in keys] for vector in vectors])
                self.assertEqual(matrix.rank(), len(vectors))
                self.assertEqual(bg.serialization.invariance_errors(document.doc), [])

    def test_text(self):
        self.assertEqual(
            str(bg.singlets([octet] * 3)),
            "[1 1] x [1 1] x [1 1] of SU3: 2 singlets\n"
            "  x1[A] x2[B] x3[C] f^ABC\n"
            "  x1[A] x2[B] x3[C] d^ABC",
        )
        self.assertEqual(
            str(bg.singlets([triplet] * 4, [bg.standard, bg.dual, bg.dual, bg.standard])),
            "[1 0] x [1 0]* x [1 0]* x [1 0] of SU3: 2 singlets\n"
            "  x1[a] x2*[a] x3*[b] x4[b]\n"
            "  x1[a] x2*[b] x3*[c] x4[d] (T^A)_ba (T^A)_cd",
        )
        self.assertEqual(str(bg.singlets([triplet])), "[1 0] of SU3: 0 singlets")
        self.assertEqual(
            bg.singlets([su2, su2]).to_latex(), r"x^{a}_{1} x^{b}_{2} \epsilon_{ab} \\"
        )

    def test_components_text(self):
        text = str(bg.singlets([sextet, bg.irrep("SU3", "0 2")]))
        self.assertIn("x1[a] x2[b] c1[a,b]", text)
        self.assertIn("c1[0,5] = 1", text)

    def test_components(self):
        singlets = bg.singlets([su2, su2], [bg.dual, bg.standard])
        self.assertEqual(singlets.index_types, ["SU2_2*", "SU2_2"])
        self.assertEqual(singlets[0].components(), {(0, 0): 1, (1, 1): 1})
        epsilon = bg.singlets([su2, su2])[0].components()
        self.assertEqual(epsilon, {(0, 1): 1, (1, 0): -1})

    def test_errors(self):
        with self.assertRaises(ValueError):
            bg.singlets([triplet, su2])
        with self.assertRaises(ValueError):
            bg.singlets([triplet, triplet], [bg.dual])
        with self.assertRaises(ValueError):
            bg.singlets([])
        with self.assertRaises(TypeError):
            bg.singlets(["1 0"])


def _slot_labels(text):
    """[(slot number, [labels])] of a singlet's text."""
    return [
        (int(number), labels.split(","))
        for number, labels in re.findall(r"x(\d+)\*?\[([^\]]*)\]", text)
    ]


class TestSingletEdgeCases(unittest.TestCase):
    """Wrong input, index letters and product algebras in `singlets`."""

    def setUp(self):
        self.triplet = bg.irrep("SU3", "1 0")
        self.antitriplet = bg.irrep("SU3", "0 1")
        self.octet = bg.irrep("SU3", "1 1")
        self.doublet = bg.irrep("SU2", "1")
        self.su2_triplet = bg.irrep("SU2", "2")

    def test_one_irrep_is_refused(self):
        with self.assertRaisesRegex(TypeError, "a list of irreps"):
            bg.singlets(bg.irrep("SU2 x SU2", "1 1"))

    def test_the_bad_basis_is_named(self):
        doublet = self.doublet
        with self.assertRaisesRegex(ValueError, "unknown basis 'foo'"):
            bg.singlets([doublet, doublet], ["standard", "foo"])
        self.assertEqual(len(bg.singlets([doublet, doublet], ["standard", "conjugate"])), 1)

    def test_letters_keep_their_class(self):
        t, a, o = self.triplet, self.antitriplet, self.octet
        cases = [
            ([t, a, o], {3}),
            ([t, a, o, o], {3, 4}),
            ([o, t, a], {1}),
            ([self.doublet, self.doublet, self.su2_triplet], {3}),
        ]
        for irreps, adjoint in cases:
            singlets = bg.singlets(irreps)
            self.assertGreaterEqual(len(singlets), 1)
            for singlet in singlets:
                text = singlet.to_text()
                with self.subTest(text):
                    labels = _slot_labels(text)
                    self.assertEqual([n for n, _ in labels], list(range(1, len(irreps) + 1)))
                    for number, (label,) in labels:
                        self.assertEqual(label.isupper(), number in adjoint)
                    # each class alphabetical, in the order of the irreps
                    for upper in (False, True):
                        letters = list(dict.fromkeys(
                            label for _, (label,) in labels if label.isupper() == upper
                        ))
                        self.assertEqual(letters, sorted(letters))
                        self.assertTrue(not letters or letters[0] in "aA")
                    latex = singlet.to_latex()
                    for number, (label,) in labels:
                        self.assertIn("x^{%s}_{%d}" % (label, number), latex)

    def test_text_of_triplet_antitriplet_octet(self):
        (singlet,) = bg.singlets([self.triplet, self.antitriplet, self.octet])
        self.assertEqual(singlet.to_text(), "x1[a] x2[b] x3[A] (T^A)_ba")

    def test_letters_of_a_product_algebra(self):
        irreps = [
            self.triplet + self.doublet,
            self.antitriplet + self.doublet,
            self.octet + self.su2_triplet,
        ]
        (singlet,) = bg.singlets(irreps)
        self.assertEqual(
            _slot_labels(singlet.to_text()), [(1, ["a", "i"]), (2, ["b", "j"]), (3, ["A", "I"])]
        )

    def test_one_factor_slice(self):
        sliced = bg.irrep("SU2 x SU2 x SU3", "1 0 1 0")[2:]
        self.assertEqual(len(bg.singlets([sliced, self.antitriplet])), 1)


if __name__ == "__main__":
    unittest.main()
