import random
import unittest
from fractions import Fraction

import basisgen as bg
from basisgen import smeft
from basisgen.coefficients import irrep_basis_labels
from basisgen.explicit import Scheme, SlotList, slot_lists
from basisgen.explicit_basis import slot_list_operators
from basisgen import gauge_structures as gs
from basisgen.gauge_structures import GaugeSpace, gauge_structures
from basisgen.optional_sympy_import import sp
from basisgen.smeft import B, G, W
from basisgen.statistics_reduction import (
    StatisticsReduction,
    gl_dimension,
    integer_partitions,
    young_symmetrizer,
)

from test.lorentz4d import count_4d_with_statistics, v1_count_with_statistics

l, l3, phi = smeft.L(), smeft.L(3), smeft.phi


class TestSingletCoefficients(unittest.TestCase):
    def test_counts(self):
        su2_4 = bg.irrep("SU2", "3")
        adjoint = bg.irrep("SU3", "1 1")
        fundamental = bg.irrep("SU3", "1 0")
        self.assertEqual(len(bg.singlet_coefficients([su2_4] * 4)), 4)
        self.assertEqual(len(bg.singlet_coefficients([adjoint] * 3)), 2)
        self.assertEqual(len(bg.singlet_coefficients([fundamental] * 3)), 1)
        self.assertEqual(len(bg.singlet_coefficients([fundamental] * 2)), 0)
        self.assertEqual(
            len(
                bg.singlet_coefficients(
                    [adjoint, fundamental, fundamental], [bg.standard, bg.standard, bg.dual]
                )
            ),
            1,
        )

    def test_semisimple_labels_follow_matrices(self):
        irrep = bg.irrep("SU3 x SU2", "1 1 1")  # weight multiplicities in SU3
        matrices = irrep.matrices()
        for state, label in enumerate(irrep_basis_labels(irrep, bg.standard)):
            weight = [matrices[i][2][state, state] for i in range(3)]
            self.assertEqual(list(label.weight.components), weight)

    def test_doublet(self):
        (coefficients,) = bg.singlet_coefficients(
            [bg.irrep("SU2", "1")] * 2, [bg.dual, bg.standard]
        )
        self.assertEqual(sorted(coefficients.values()), [1, 1])


class TestGaugeStructures(unittest.TestCase):
    def test_conjugate_slots_use_dual_basis(self):
        (structure,) = gauge_structures(
            SlotList([(phi, 0), (phi.conjugate, 0)]), named=False
        )
        (tensor,) = structure.factors
        self.assertEqual(
            {label.basis for key in tensor.components for label in key},
            {bg.standard, bg.dual},
        )

    def test_permutation_matrix(self):
        structures = gauge_structures(SlotList([(l, 0), (l, 0), (phi, 0), (phi, 0)]))
        space = GaugeSpace(structures)
        swap = space.permutation_matrix({0: 1, 1: 0, 2: 2, 3: 3})
        self.assertEqual(swap * swap, swap.eye(2))
        self.assertEqual(sorted(swap.eigenvals().items()), [(-1, 1), (1, 1)])

    def test_rational_rank(self):
        """The integer elimination keeps the vectors that sympy's rank
        says are independent."""
        generator = random.Random(1)
        for _ in range(20):
            vectors = [
                [Fraction(generator.randint(-3, 3), generator.randint(1, 4)) for _ in range(5)]
                for _ in range(4)
            ]
            vectors.insert(2, [2 * a - b / 3 for a, b in zip(*vectors[:2])])
            vectors.append([Fraction(0)] * 5)
            rank = gs._RationalRank()
            kept = []
            for vector in vectors:
                sparse = {n: sp.QQ(v.numerator, v.denominator) for n, v in enumerate(vector) if v}
                independent = sp.Matrix(kept + [vector]).rank() > len(kept)
                self.assertEqual(rank.add(sparse), independent)
                if independent:
                    kept.append(vector)

    def gluon_space(self):
        structures = gauge_structures(SlotList([(G, 0)] * 4))
        return GaugeSpace(structures).factor_spaces[0]

    def test_rational_coordinates(self):
        """Coordinates with integer arithmetic, as over a larger field."""
        factor_space = self.gluon_space()
        space = factor_space.space
        self.assertEqual(space.domain, sp.QQ)
        generator = random.Random(2)
        vectors = []
        for _ in range(5):
            vector = {}
            for tensor in space.vectors:
                c = sp.QQ(generator.randint(-5, 5), generator.randint(1, 7))
                for key, value in tensor.items():
                    vector[key] = vector.get(key, sp.QQ.zero) + c * value
            vectors.append({key: value for key, value in vector.items() if value})
        vectors.append({})
        rational = space._solve(vectors)
        convert = sp.QQ_I.convert
        general = space._solve(
            [{key: convert(value) for key, value in vector.items()} for vector in vectors],
            sp.QQ_I,
        )
        self.assertEqual(rational.to_Matrix(), general.to_Matrix())
        self.assertEqual(rational.shape, (len(space.vectors), 6))
        # rebuilt from the coordinates
        coordinates = rational.to_Matrix()
        for column, vector in enumerate(vectors):
            rebuilt = {}
            for row, tensor in enumerate(space.vectors):
                for key, value in tensor.items():
                    rebuilt[key] = rebuilt.get(key, 0) + sp.QQ.convert(coordinates[row, column]) * value
            self.assertEqual({k: v for k, v in rebuilt.items() if v}, vector)

    def test_coordinates_outside_the_span(self):
        space = self.gluon_space().space
        key = space.keys[0]
        pivot = space.keys[space.pivot_rows[0]]
        other = next(k for k in space.keys if space.row_of[k] not in space.pivot_rows)
        for bad in ({pivot: sp.QQ(1)}, {other: sp.QQ(1, 3)}, {key + key: sp.QQ(1)}):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    space._solve([bad])
                with self.assertRaises(ValueError):
                    space._solve([{k: sp.QQ_I.convert(v) for k, v in bad.items()}], sp.QQ_I)

    def test_shared_tensor_spaces(self):
        """Slot lists with the same fields share the spaces of their
        tensors, and the matrices of the permutations of their slots."""
        first = GaugeSpace(gauge_structures(SlotList([(G, 0)] * 4)))
        second = GaugeSpace(gauge_structures(SlotList([(G, 1), (G, 0), (G, 2), (G, 0)])))
        shifted = GaugeSpace(gauge_structures(SlotList([(phi, 0)] + [(G, 0)] * 4 + [(phi.conjugate, 0)])))
        color = shifted.factor_spaces[0]
        self.assertEqual(color.positions, (1, 2, 3, 4))
        self.assertIs(first.factor_spaces[0].space, second.factor_spaces[0].space)
        self.assertIs(first.factor_spaces[0].space, color.space)
        swap = first.factor_spaces[0].permutation_matrix({0: 1, 1: 0, 2: 2, 3: 3})
        self.assertEqual(
            color.permutation_matrix({0: 0, 1: 2, 2: 1, 3: 3, 4: 4, 5: 5}), swap
        )
        self.assertEqual(swap * swap, sp.eye(len(first)))
        self.assertNotEqual(swap, sp.eye(len(first)))
        # the matrix returned is a copy of the one that is kept
        swap[0, 0] += 1
        self.assertNotEqual(
            first.factor_spaces[0].permutation_matrix({0: 1, 1: 0, 2: 2, 3: 3}), swap
        )
        cycle = first.factor_spaces[0].permutation_matrix({0: 1, 1: 2, 2: 0, 3: 3})
        self.assertEqual(cycle ** 3, sp.eye(len(first)))


class TestYoung(unittest.TestCase):
    def test_partitions(self):
        self.assertEqual(list(integer_partitions(3)), [(3,), (2, 1), (1, 1, 1)])
        self.assertEqual(list(integer_partitions(3, max_parts=1)), [(3,)])

    def test_gl_dimension(self):
        self.assertEqual(gl_dimension((2,), 3), 6)
        self.assertEqual(gl_dimension((1, 1), 3), 3)
        self.assertEqual(gl_dimension((2, 1), 3), 8)
        self.assertEqual(gl_dimension((1, 1, 1), 2), 0)

    def test_symmetrizer(self):
        self.assertEqual(young_symmetrizer((2,)), {(0, 1): 1, (1, 0): 1})
        self.assertEqual(young_symmetrizer((1, 1)), {(0, 1): 1, (1, 0): -1})
        self.assertEqual(len(young_symmetrizer((2, 1))), 4)


def reduce(slot_list, scheme=Scheme.NDR_4D):
    item = slot_list_operators(slot_list, scheme=scheme)
    reduction = StatisticsReduction(slot_list, item.lorentz, item.gauge, scheme)
    return {sector.shapes: sector.multiplicity for sector in reduction.sectors()}


class TestStatistics(unittest.TestCase):
    def test_weinberg(self):
        slot_list = SlotList([(l, 0), (l, 0), (phi, 0), (phi, 0)])
        self.assertEqual(reduce(slot_list), {((2,), (2,)): 1})
        slot_list = SlotList([(l3, 0), (l3, 0), (phi, 0), (phi, 0)])
        self.assertEqual(reduce(slot_list), {((2,), (2,)): 1})

    def test_weinberg_with_other_c_signs(self):
        # With (C Gamma^(0))^T = +C, the l^T C l pairing is antisymmetric
        # and the lepton pair must be a gauge singlet: no operator for n_f = 1.
        scheme = Scheme(eta=1, epsilon=1)
        self.assertEqual(scheme.c_transpose_sign(0), 1)
        slot_list = SlotList([(l, 0), (l, 0), (phi, 0), (phi, 0)])
        self.assertEqual(reduce(slot_list, scheme), {})
        slot_list = SlotList([(l3, 0), (l3, 0), (phi, 0), (phi, 0)])
        self.assertEqual(reduce(slot_list, scheme), {((1, 1), (2,)): 1})

    def test_field_strengths_cubed(self):
        self.assertEqual(reduce(SlotList([(W, 0)] * 3)), {((3,),): 2})
        self.assertEqual(reduce(SlotList([(G, 0)] * 3)), {((3,),): 2})
        self.assertEqual(reduce(SlotList([(B, 0)] * 3)), {})
        # B W W~ + B W~ W: vanishes only in 4D (Schouten), so it is kept
        self.assertEqual(reduce(SlotList([(B, 0), (W, 0), (W, 0)])), {((2,),): 1})


class TestAgainstV1(unittest.TestCase):
    """4D rank with statistics imposed equals the v1 count, per field
    content and number of derivatives (off-shell, before IBP)."""

    def check(self, eft, max_dimension):
        for operator in eft.operators(max_dimension):
            if not operator.content or not operator.is_neutral:
                continue
            max_derivatives = max_dimension - operator.dimension
            for n in range(int(max_derivatives + 1e-9) + 1):
                ours = sum(
                    count_4d_with_statistics(slot_list)
                    for slot_list in slot_lists(operator, n)
                )
                with self.subTest(operator=str(operator), n_derivatives=n):
                    self.assertEqual(ours, v1_count_with_statistics(operator, n))

    def test_smeft_dimension_6(self):
        self.check(smeft.smeft(1), 6)

    def test_smeft_dimension_6_three_flavors(self):
        self.check(smeft.smeft(3), 6)


class TestExplicitBasis(unittest.TestCase):
    def test_dimension_5(self):
        basis = smeft.smeft(1).explicit_operators(5, ignore_lower_dimension=True)
        self.assertEqual(basis.count(), 2)  # Weinberg and its conjugate
        basis = smeft.smeft(3).explicit_operators(5, ignore_lower_dimension=True)
        self.assertEqual(basis.count_parameters(), 12)

    def test_without_statistics(self):
        basis = smeft.smeft(1).explicit_operators(
            5, ignore_lower_dimension=True, reduce_statistics=False
        )
        self.assertEqual(basis.count(), 4)

    def test_flavor_indices(self):
        """Once statistics are imposed, fields with one flavor are printed
        without flavor index (and without flavor symmetry)."""

        def weinberg(number_of_flavors, **options):
            basis = smeft.smeft(number_of_flavors).explicit_operators(
                5, ignore_lower_dimension=True, **options
            )
            return basis.to_text() + "\n" + basis.to_latex()

        text = weinberg(1)
        self.assertIn("(l[k]^T C P_L l[l]) phi[i] phi[j] ε_ik ε_jl\n", text)
        self.assertIn(r"\left({l^{k}}^{T} C P_{L} {l^{l}}\right) {phi^{i}}", text)

        text = weinberg(1, reduce_statistics=False)  # slots told apart by flavor
        self.assertIn("(l[s,k]^T C P_L l[t,l]) phi[p,i] phi[r,j] ε_ik ε_jl", text)

        text = weinberg(3)
        self.assertIn(
            "(l[s,k]^T C P_L l[t,l]) phi[i] phi[j] ε_ik ε_jl   [s t: sym]", text
        )


if __name__ == "__main__":
    unittest.main()
