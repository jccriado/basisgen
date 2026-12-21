from basisgen.algebras import Series, SimpleAlgebra
from basisgen.representations import Irrep, IrrepCounter
from basisgen.weights import Weight

import unittest
import collections
import math
import itertools

import basisgen as bg


class TestIrrep(unittest.TestCase):
    def test_representation(self):
        known_weights = {
            Irrep(
                SimpleAlgebra(Series.D, 5),
                Weight([0, 0, 0, 0, 1])
            ):
            collections.Counter([
                Weight([0, 0, 0, 0, 1]),
                Weight([0, 0, 1, 0, -1]),
                Weight([0, 1, -1, 1, 0]),
                Weight([1, -1, 0, 1, 0]), Weight([0, 1, 0, -1, 0]),
                Weight([-1, 0, 0, 1, 0]), Weight([1, -1, 1, -1, 0]),
                Weight([-1, 0, 1, -1, 0]), Weight([1, 0, -1, 0, 1]),
                Weight([-1, 1, -1, 0, 1]), Weight([1, 0, 0, 0, -1]),
                Weight([0, -1, 0, 0, 1]), Weight([-1, 1, 0, 0, -1]),
                Weight([0, -1, 1, 0, -1]),
                Weight([0, 0, -1, 1, 0]),
                Weight([0, 0, 0, -1, 0])
            ]),

            Irrep(
                SimpleAlgebra(Series.E, 6),
                Weight([1, 0, 0, 0, 0, 0])
            ):
            collections.Counter([
                Weight([1, 0, 0, 0, 0, 0]),
                Weight([-1, 1, 0, 0, 0, 0]),
                Weight([0, -1, 1, 0, 0, 0]),
                Weight([0, 0, -1, 1, 0, 1]),
                Weight([0, 0, 0, -1, 1, 1]), Weight([0, 0, 0, 1, 0, -1]),
                Weight([0, 0, 0, 0, -1, 1]), Weight([0, 0, 1, -1, 1, -1]),
                Weight([0, 0, 1, 0, -1, -1]), Weight([0, 1, -1, 0, 1, 0]),
                Weight([0, 1, -1, 1, -1, 0]), Weight([1, -1, 0, 0, 1, 0]),

                Weight([0, 1, 0, -1, 0, 0]), Weight([1, -1, 0, 1, -1, 0]),
                Weight([-1, 0, 0, 0, 1, 0]),

                Weight([1, -1, 1, -1, 0, 0]), Weight([-1, 0, 0, 1, -1, 0]),
                Weight([1, 0, -1, 0, 0, 1]), Weight([-1, 0, 1, -1, 0, 0]),
                Weight([1, 0, 0, 0, 0, -1]), Weight([-1, 1, -1, 0, 0, 1]),
                Weight([-1, 1, 0, 0, 0, -1]), Weight([0, -1, 0, 0, 0, 1]),
                Weight([0, -1, 1, 0, 0, -1]),
                Weight([0, 0, -1, 1, 0, 0]),
                Weight([0, 0, 0, -1, 1, 0]),
                Weight([0, 0, 0, 0, -1, 0])
            ])
        }

        for irrep, weights in known_weights.items():
            self.assertEqual(irrep.weight_system.weights, weights)

    def test_su3_tensor_products(self):
        SU3_algebra = SimpleAlgebra(Series.A, 2)

        name_irrep_table = {
            '1': Irrep(SU3_algebra, Weight([0, 0])),
            '3': Irrep(SU3_algebra, Weight([1, 0])),
            '6': Irrep(SU3_algebra, Weight([2, 0])),
            '8': Irrep(SU3_algebra, Weight([1, 1])),
            '10': Irrep(SU3_algebra, Weight([3, 0])),
            '15': Irrep(SU3_algebra, Weight([2, 1])),
            "15'": Irrep(SU3_algebra, Weight([4, 0])),
            '21': Irrep(SU3_algebra, Weight([0, 5])),
            '24': Irrep(SU3_algebra, Weight([1, 3])),
            '27': Irrep(SU3_algebra, Weight([2, 2]))
        }

        def SU3_irrep(name):
            if name in name_irrep_table:
                return name_irrep_table[name]
            else:
                return name_irrep_table[name[:-1]].conjugate

        known_decompositions = [
            (
                SU3_irrep('3*') * SU3_irrep('3*'),
                [SU3_irrep('3'), SU3_irrep('6*')]
            ),
            (
                SU3_irrep('3') * SU3_irrep('3*'),
                [SU3_irrep('1'), SU3_irrep('8')]
            ),
            (
                SU3_irrep('6') * SU3_irrep('3'),
                [SU3_irrep('8'), SU3_irrep('10')]
            ),
            (
                SU3_irrep('6') * SU3_irrep('3*'),
                [SU3_irrep('3'), SU3_irrep('15')]
            ),
            (
                SU3_irrep('6') * SU3_irrep('6'),
                [SU3_irrep('6*'), SU3_irrep('15'), SU3_irrep("15'")]
            ),
            (
                SU3_irrep('6') * SU3_irrep('6*'),
                [SU3_irrep('1'), SU3_irrep('8'), SU3_irrep('27')]
            ),
            (
                SU3_irrep('8') * SU3_irrep('3'),
                [SU3_irrep('3'), SU3_irrep('6*'), SU3_irrep('15')],
            ),
            (
                SU3_irrep('8') * SU3_irrep('6*'),
                [SU3_irrep('3'), SU3_irrep('6*'),
                 SU3_irrep('15'), SU3_irrep('24')]
            ),
            (
                SU3_irrep('8') * SU3_irrep('8'),
                [SU3_irrep('1'), SU3_irrep('8'), SU3_irrep('8'),
                 SU3_irrep('10'), SU3_irrep('10*'), SU3_irrep('27')]
            )
        ]

        for product, decomposition in known_decompositions:
            self.assertEqual(product, collections.Counter(decomposition))

    def test_positive_roots(self):
        known_positive_roots = {
            SimpleAlgebra(Series.A, 2): {
                Weight([1, 1]),
                Weight([2, -1]), Weight([-1, 2])
            },

            SimpleAlgebra(Series.C, 2): {
                Weight([2, 0]),
                Weight([0, 1]),
                Weight([2, -1]), Weight([-2, 2])
            },

            SimpleAlgebra(Series.G, 2): {
                Weight([1, 0]),
                Weight([-1, 3]),
                Weight([0, 1]),
                Weight([1, -1]),
                Weight([2, -3]), Weight([-1, 2])
            },

            SimpleAlgebra(Series.A, 3): {
                Weight([1, 0, 1]),
                Weight([1, 1, -1]), Weight([-1, 1, 1]),
                Weight([2, -1, 0]), Weight([-1, 2, -1]), Weight([0, -1, 2])
            },

            SimpleAlgebra(Series.B, 3): {
                Weight([0, 1, 0]),
                Weight([1, -1, 2]),
                Weight([1, 0, 0]), Weight([-1, 0, 2]),
                Weight([1, 1, -2]), Weight([-1, 1, 0]),
                Weight([2, -1, 0]), Weight([-1, 2, -2]), Weight([0, -1, 2])
            },

            SimpleAlgebra(Series.C, 3): {
                Weight([2, 0, 0]),
                Weight([0, 1, 0]),
                Weight([1, -1, 1]), Weight([-2, 2, 0]),
                Weight([1, 1, -1]), Weight([-1, 0, 1]),
                Weight([2, -1, 0]), Weight([-1, 2, -1]), Weight([0, -2, 2])
            },

            SimpleAlgebra(Series.A, 4): {
                Weight([1, 0, 0, 1]),

                Weight([1, 0, 1, -1]), Weight([-1, 1, 0, 1]),

                Weight([1, 1, -1, 0]), Weight([-1, 1, 1, -1]),
                Weight([0, -1, 1, 1]),

                Weight([2, -1, 0, 0]), Weight([-1, 2, -1, 0]),
                Weight([0, -1, 2, -1]), Weight([0, 0, -1, 2])
            },

            SimpleAlgebra(Series.D, 5): {
                Weight([0, 1, 0, 0, 0]),

                Weight([1, -1, 1, 0, 0]),

                Weight([-1, 0, 1, 0, 0]), Weight([1, 0, -1, 1, 1]),

                Weight([-1, 1, -1, 1, 1]), Weight([1, 0, 0, -1, 1]),
                Weight([1, 0, 0, 1, -1]),

                Weight([0, -1, 0, 1, 1]), Weight([-1, 1, 0, -1, 1]),
                Weight([-1, 1, 0, 1, -1]), Weight([1, 0, 1, -1, -1]),

                Weight([0, -1, 1, -1, 1]), Weight([0, -1, 1, 1, -1]),
                Weight([-1, 1, 1, -1, -1]), Weight([1, 1, -1, 0, 0]),

                Weight([0, 0, -1, 0, 2]), Weight([0, 0, -1, 2, 0]),
                Weight([0, -1, 2, -1, -1]), Weight([-1, 2, -1, 0, 0]),
                Weight([2, -1, 0, 0, 0])
            }
        }

        for algebra, roots in known_positive_roots.items():
            self.assertEqual(set(Irrep.positive_roots(algebra)), roots)

    def test_weight_multiplicities(self):
        """Freudenthal's formula, where weights repeat: the zero weight of
        an adjoint has the multiplicity of the rank, and the 27 of SU(3)
        has rings of weights of multiplicities 1, 2 and 3."""
        for series, rank, highest_root, dimension in [
            (Series.A, 2, [1, 1], 8), (Series.C, 2, [2, 0], 10), (Series.G, 2, [1, 0], 14),
            (Series.B, 3, [0, 1, 0], 21), (Series.D, 5, [0, 1, 0, 0, 0], 45),
        ]:
            algebra = SimpleAlgebra(series, rank)
            weights = dict(Irrep(algebra, Weight(highest_root)).weight_system)
            self.assertEqual(weights[Weight([0] * rank)], rank)
            self.assertEqual(sum(weights.values()), dimension)
            self.assertEqual(len(weights), dimension - rank + 1)
        weights = dict(Irrep(SimpleAlgebra(Series.A, 2), Weight([2, 2])).weight_system)
        self.assertEqual(collections.Counter(weights.values()), {1: 12, 2: 6, 3: 1})
        self.assertEqual(weights[Weight([0, 0])], 3)
        self.assertEqual(weights[Weight([1, 1])], 2)

    def test_conjugate(self):
        su3 = SimpleAlgebra(Series.A, 2)
        for labels, conjugate in [([1, 0], [0, 1]), ([2, 1], [1, 2]), ([1, 1], [1, 1])]:
            irrep = Irrep(su3, Weight(labels))
            self.assertEqual(irrep.conjugate, Irrep(su3, Weight(conjugate)))
            self.assertEqual(irrep.conjugate.conjugate, irrep)
        spinor = Irrep(SimpleAlgebra(Series.D, 5), Weight([0, 0, 0, 0, 1]))
        self.assertEqual(spinor.conjugate, Irrep(SimpleAlgebra(Series.D, 5), Weight([0, 0, 0, 1, 0])))
        # the weights of an irrep are computed once, and are not changed
        # by what is done with them
        before = dict(spinor.weight_system)
        product = spinor * spinor.conjugate
        self.assertEqual(sum(product.values()), 3)
        self.assertEqual(dict(spinor.weight_system), before)
        self.assertEqual(sum(before.values()), 16)


class TestIrrepCounter(unittest.TestCase):
    def test_sum(self):
        """The sum of counters, as adding them one by one."""
        su3 = SimpleAlgebra(Series.A, 2)
        three, octet = Irrep(su3, Weight([1, 0])), Irrep(su3, Weight([1, 1]))
        counters = [three * three, three * three.conjugate, octet * octet, IrrepCounter()]
        total = IrrepCounter.sum(counters)
        self.assertIsInstance(total, IrrepCounter)
        self.assertEqual(total, sum(counters, IrrepCounter()))
        self.assertEqual(total[octet], 3)
        self.assertEqual(IrrepCounter.sum([]), IrrepCounter())
        self.assertEqual(IrrepCounter.sum(iter(counters[:1])), counters[0])
        # as with +, only positive counts are kept
        self.assertEqual(IrrepCounter.sum([IrrepCounter({three: 1, octet: -1})]), IrrepCounter({three: 1}))
        for counter in counters[:3]:
            self.assertEqual(sum(counter.values()) > 0, True)
        self.assertEqual(counters[0], three * three)



class TestCountingFields(unittest.TestCase):
    def setUp(self):
        from fractions import Fraction
        from basisgen import Field, boson, fermion, irrep, scalar
        from basisgen.lorentz import Chirality, spinor_type

        self.doublet, self.triplet = irrep("SU2", "1"), irrep("SU2", "2")
        self.H = Field("H", scalar, self.doublet, [Fraction(1, 2)], boson, 1)
        self.psi = Field(
            "psi", None, self.doublet, [Fraction(1, 3)], fermion, Fraction(3, 2),
            number_of_flavors=2, lorentz=spinor_type(Chirality.DIRAC),
        )
        self.W = Field.strength_tensor("W", self.triplet, [0])

    def test_parts(self):
        from basisgen import Field, L_spinor, R_spinor, scalar
        from basisgen.lorentz import Chirality, scalar_type, spinor_type

        self.assertEqual(self.H.counting_fields(), [self.H])
        self.assertEqual(
            self.W.counting_fields(),
            list(Field.strength_tensors("W", self.triplet, [0])),
        )
        left, right = self.psi.counting_fields()
        self.assertEqual((left.name, left.lorentz_irrep), ("psiL", L_spinor))
        self.assertEqual((right.name, right.lorentz_irrep), ("psiR", R_spinor))
        for part in (left, right):
            self.assertEqual(part.charges, self.psi.charges)
            self.assertEqual(part.number_of_flavors, 2)
            self.assertEqual(part.statistics, self.psi.statistics)
            self.assertEqual(part.dimension, self.psi.dimension)
        self.assertEqual(
            self.psi.conjugate.counting_fields(), [left.conjugate, right.conjugate]
        )
        # one irrep: the name stays
        q = Field("q", None, self.doublet, [0], lorentz=spinor_type(Chirality.L))
        (part,) = q.conjugate.counting_fields()
        self.assertEqual((part.name, part.lorentz_irrep), ("q*", R_spinor))
        s = Field("s", None, self.doublet, [0], lorentz=scalar_type)
        self.assertEqual(s.counting_fields()[0].lorentz_irrep, scalar)

    def test_dirac_spinor(self):
        """`Dirac_spinor` in the place of the Lorentz irrep gives the same
        field as `lorentz=spinor_type(Chirality.DIRAC)`, with the defaults
        of a fermion."""
        from basisgen import Dirac_spinor, Field, fermion
        from basisgen.lorentz import Chirality, scalar_type, spinor_type

        psi = Field("psi", Dirac_spinor, self.doublet, [0])
        self.assertEqual(psi.lorentz, spinor_type(Chirality.DIRAC))
        self.assertIsNone(psi.lorentz_irrep)
        self.assertEqual((psi.statistics, psi.dimension), (fermion, 1.5))
        self.assertEqual(
            psi, Field("psi", None, self.doublet, [0], lorentz=spinor_type(Chirality.DIRAC))
        )
        self.assertEqual([part.name for part in psi.counting_fields()], ["psiL", "psiR"])
        with self.assertRaises(ValueError):
            Field("psi", Dirac_spinor, self.doublet, [0], lorentz=scalar_type)

    def test_counting(self):
        """The counting with a Dirac fermion and a field strength is that
        of their parts."""
        from basisgen import EFT, Field, algebra

        H, psi, W = self.H, self.psi, self.W
        one = EFT(algebra("SU2"), [H, H.conjugate, psi, psi.conjugate, W])
        parts = EFT(algebra("SU2"), [
            H, H.conjugate, *psi.counting_fields(), *psi.conjugate.counting_fields(),
            *Field.strength_tensors("W", self.triplet, [0]),
        ])
        for use_eom, count in ((True, 151), (False, 237)):
            invariants = one.invariants(6, use_eom=use_eom)
            self.assertEqual(invariants, parts.invariants(6, use_eom=use_eom))
            self.assertEqual(invariants.count(flavors=True), count)
        covariants = one.covariants(4)
        self.assertEqual(covariants, parts.covariants(4))
        self.assertIn("psiL", str(parts.covariants(4)))
        for part in ("psiL", "psiR", "WL", "WR"):
            self.assertNotIn(part, str(covariants))
            self.assertNotIn(part, str(one.invariants(6)))
        self.assertEqual(len(one.explicit_operators(4)), 6)
        with self.assertRaises(ValueError):
            W.irrep

    def test_formal_gauge_fields(self):
        from basisgen import EFT, Field, algebra

        A = Field.gauge_field("A", self.triplet, [0])
        with self.assertRaises(ValueError):
            A.counting_fields()
        with self.assertRaises(ValueError):
            EFT(algebra("SU2"), [self.H, self.H.conjugate, A]).invariants(4)


class TestFieldContents(unittest.TestCase):
    def test_combinations(self):
        """The field contents, as the sums of counters they were first
        defined by: in the same order, with the fields in the same order."""
        from basisgen.eft import EFT
        from basisgen.standard_model import smeft

        def reference(fields, max_dimension):
            if not fields:
                return [collections.Counter()]
            max_exponent = math.floor(max_dimension / fields[0].dimension)
            return [
                collections.Counter({fields[0]: exponent}) + combination
                for exponent in range(max_exponent + 1)
                for combination in reference(
                    fields[1:], max_dimension - exponent * fields[0].dimension
                )
            ]

        model = smeft(1)
        counting_fields = [
            part for field in model.fields for part in field.counting_fields()
        ]
        for fields in (model.fields, counting_fields):
            for dimension in (0, 2.5, 4, 5):
                contents = list(EFT._combinations(fields, dimension))
                expected = reference(fields, dimension)
                self.assertEqual(contents, expected)
                self.assertEqual(
                    [list(content.items()) for content in contents],
                    [list(content.items()) for content in expected],
                )
                self.assertIsInstance(contents[0], collections.Counter)
        self.assertEqual(list(EFT._combinations([], 4)), [collections.Counter()])


class TestProducts(unittest.TestCase):
    """Products, sums and factors of irreps."""

    def setUp(self):
        self.triplet = bg.irrep("SU3", "1 0")
        self.antitriplet = bg.irrep("SU3", "0 1")
        self.octet = bg.irrep("SU3", "1 1")
        self.doublet = bg.irrep("SU2", "1")

    def test_modifying_a_product_leaves_the_cache(self):
        octet, triplet = self.octet, self.triplet
        total = octet * octet
        total += triplet * triplet.conjugate
        self.assertEqual((octet * octet * octet).count_singlets(), 2)
        self.assertEqual(str(octet * octet), "[2 2] + [0 3] + [3 0] + 2 [1 1] + [0 0]")

    def test_modifying_a_power_leaves_the_cache(self):
        square = self.triplet.power(2, "boson")
        square += self.triplet
        square[self.octet] = 5
        self.assertEqual(str(self.triplet.power(2, "boson")), "[2 0]")

    def test_modifying_a_semisimple_product_leaves_the_cache(self):
        irrep = bg.irrep("SU3 x SU2", "1 0 1")
        (irrep * irrep.conjugate).clear()
        self.assertEqual((irrep * irrep.conjugate).count_singlets(), 1)

    def test_wrong_operands_raise_type_error(self):
        octet = self.octet
        operations = {
            "irrep * 2": lambda: octet * 2,
            "2 * irrep": lambda: 2 * octet,
            "irrep * None": lambda: octet * None,
            "counter * 2": lambda: (octet * octet) * 2,
            "2 * counter": lambda: 2 * (octet * octet),
            "irrep + None": lambda: octet + None,
            "counter + None": lambda: (octet * octet) + None,
            "counter - 1": lambda: (octet * octet) - 1,
            "counter & 1": lambda: (octet * octet) & 1,
            "counter | 1": lambda: (octet * octet) | 1,
            "-counter": lambda: -(octet * octet),
        }
        for name, operation in operations.items():
            with self.subTest(name), self.assertRaises(TypeError):
                operation()

    def test_counter_plus_irrep_adds_it(self):
        octet = self.octet
        expected = "[2 2] + [0 3] + [3 0] + 3 [1 1] + [0 0]"
        self.assertEqual(str(octet * octet + octet), expected)
        self.assertEqual(str(octet + octet * octet), expected)
        total = octet * octet
        total += octet
        self.assertEqual(str(total), expected)
        # Irrep + Irrep is still the irrep of the direct sum
        self.assertEqual(octet + self.doublet, bg.irrep("SU3 x SU2", "1 1 1"))

    def test_sum_of_counters(self):
        octet = self.octet
        total = sum([octet * octet, octet * octet])
        self.assertIsInstance(total, IrrepCounter)
        self.assertEqual(total, (octet * octet) + (octet * octet))
        self.assertEqual(total.count_singlets(), 2)

    def test_counter_operations_give_counters(self):
        product = self.octet * self.octet
        other = self.triplet * self.antitriplet
        for result in [product - other, product & other, product | other, +product,
                       product - self.octet]:
            self.assertIsInstance(result, IrrepCounter)
        self.assertEqual(product - other, IrrepCounter({
            bg.irrep("SU3", "2 2"): 1, bg.irrep("SU3", "0 3"): 1,
            bg.irrep("SU3", "3 0"): 1, self.octet: 1,
        }))
        self.assertEqual(product & other, IrrepCounter({self.octet: 1, bg.irrep("SU3", "0 0"): 1}))

    def test_empty_counter_prints_zero(self):
        self.assertEqual(str(IrrepCounter()), "0")
        self.assertEqual(str(self.octet * self.octet - self.octet * self.octet), "0")

    def test_factor_and_split_of_a_simple_irrep(self):
        octet = self.octet
        self.assertEqual(octet[0], octet)
        self.assertEqual(octet[-1], octet)
        self.assertEqual(octet[0:1], octet)
        self.assertEqual(list(octet.split()), [octet])

    def test_one_factor_slice_is_the_simple_irrep(self):
        sliced = bg.irrep("SU2 x SU2 x SU3", "1 0 1 0")[2:]
        triplet, antitriplet = self.triplet, self.antitriplet
        self.assertEqual(sliced, triplet)
        self.assertEqual(hash(sliced), hash(triplet))
        self.assertEqual({sliced: 1}, {triplet: 1})
        self.assertEqual((sliced * antitriplet).count_singlets(), 1)
        self.assertEqual((antitriplet * sliced).count_singlets(), 1)
        self.assertEqual(sliced * antitriplet, triplet * antitriplet)

    def test_trivial_irrep_plus_irrep(self):
        trivial = bg.irrep("", "")
        self.assertEqual(trivial + self.triplet, self.triplet)
        self.assertEqual(self.triplet + trivial, self.triplet)

    def test_reprs(self):
        self.assertEqual(repr(bg.irrep("", "")), "Irrep(SemisimpleAlgebra([]), ())")
        self.assertEqual(repr(self.triplet), "Irrep(A2, (1 0))")


def _weight_system_dimension(irrep):
    return sum(multiplicity for _, multiplicity in irrep.weight_system)


def _weight_system_conjugate(irrep):
    lowest = next(iter(irrep.weight_system.sorted_weights(irrep.algebra)))
    return Irrep(irrep.algebra, -lowest)


class TestDimensionAndConjugate(unittest.TestCase):
    """The Weyl dimension formula and the conjugate irrep (-w0)."""

    def test_agree_with_the_weight_system(self):
        algebras = [
            SimpleAlgebra(series, rank)
            for series, ranks in [
                (Series.A, range(1, 5)), (Series.B, range(2, 4)), (Series.C, range(2, 4)),
                (Series.D, range(4, 6)), (Series.E, [6]), (Series.F, [4]), (Series.G, [2]),
            ]
            for rank in ranks
        ]
        for algebra in algebras:
            for labels in itertools.product(range(2), repeat=algebra.rank):
                irrep = Irrep(algebra, Weight(labels))
                if irrep.dimension > 1000:
                    continue
                with self.subTest(algebra=str(algebra), labels=labels):
                    self.assertEqual(irrep.dimension, _weight_system_dimension(irrep))
                    self.assertEqual(irrep.conjugate, _weight_system_conjugate(irrep))

    def test_large_irreps(self):
        self.assertEqual(bg.irrep("SU2", "300").dimension, 301)
        self.assertEqual(bg.irrep("SU3", "40 40").dimension, 68921)
        self.assertEqual(bg.irrep("SU3", "40 1").conjugate, bg.irrep("SU3", "1 40"))
        e6 = bg.irrep("E6", "1 1 0 0 2 1")
        self.assertEqual(e6.conjugate, bg.irrep("E6", "2 0 0 1 1 1"))
        self.assertEqual(e6.dimension, 37459422)
        self.assertEqual(bg.irrep("E8", "0 0 0 0 0 0 1 0").dimension, 248)
        spinor = bg.irrep("SO10", "0 0 0 0 1")
        self.assertEqual(spinor.conjugate, bg.irrep("SO10", "0 0 0 1 0"))
        self.assertEqual(spinor.dimension, 16)
        self.assertEqual(bg.irrep("SO8", "0 0 0 1").conjugate, bg.irrep("SO8", "0 0 0 1"))
        product = bg.irrep("SU3 x SU2", "1 0 1")
        self.assertEqual(product.conjugate, bg.irrep("SU3 x SU2", "0 1 1"))
        self.assertEqual(product.dimension, 6)
        trivial = bg.irrep("", "")
        self.assertEqual(trivial.dimension, 1)
        self.assertEqual(trivial.conjugate, trivial)

    def test_weights_by_level_are_ordered_and_unique(self):
        irrep = bg.irrep("SU3", "3 2")
        levels = irrep.weights_by_level
        self.assertEqual(list(levels), sorted(levels))
        weights = [weight for level in levels.values() for weight in level]
        self.assertEqual(len(weights), len(set(weights)))
        self.assertEqual(_weight_system_dimension(irrep), irrep.dimension)


if __name__ == '__main__':
    unittest.main()
