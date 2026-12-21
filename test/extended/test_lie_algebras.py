"""Simple and semisimple Lie algebras (v1 core, shared by v2): every family,
several ranks, against the independent oracles of `liealg`."""

import math

import pytest

from basisgen import algebra, lorentz_algebra
from basisgen.algebras import SemisimpleAlgebra, Series, SimpleAlgebra
from basisgen.representations import Irrep
from basisgen.weights import Weight

from test.extended import liealg
from test.extended.common import ALL_ALGEBRAS, cartan, group_name, simple


@pytest.mark.parametrize("name", ALL_ALGEBRAS)
class TestSimpleAlgebra:
    def test_cartan_matrix_is_of_its_type(self, name):
        """The number of positive roots, the determinant and the number of
        long simple roots fix the type of a Cartan matrix."""
        matrix = cartan(name)
        rank = len(matrix)
        assert all(matrix[i][i] == 2 for i in range(rank))
        assert all(
            matrix[i][j] <= 0 and (matrix[i][j] == 0) == (matrix[j][i] == 0)
            for i in range(rank) for j in range(rank) if i != j
        )
        lengths = liealg.root_lengths(matrix)
        invariants = (
            len(liealg.positive_roots(matrix)),
            liealg.determinant(matrix),
            sum(1 for length in lengths if length == max(lengths)),
        )
        assert invariants == liealg.expected_invariants(name[0], rank)

    def test_simple_roots(self, name):
        assert simple(name).simple_roots == list(map(Weight, cartan(name)))

    def test_highest_root(self, name):
        assert tuple(simple(name).highest_root) == liealg.highest_root(cartan(name))

    def test_level_of_simple_roots(self, name):
        """The simple roots are h - 2 levels below the highest root."""
        assert simple(name).level_of_simple_roots == liealg.coxeter_number(cartan(name)) - 2

    def test_level_vector(self, name):
        assert list(simple(name).level_vector) == liealg.level_vector(cartan(name))

    def test_metric(self, name):
        expected = liealg.weight_metric(cartan(name))
        actual = simple(name).metric
        rank = len(expected)
        assert len(actual) == rank
        for i in range(rank):
            for j in range(rank):
                assert math.isclose(actual[i][j], expected[i][j], abs_tol=1e-12), (i, j)

    def test_scalar_products_of_roots(self, name):
        """With the metric, the simple roots have the Cartan matrix's
        products, and the long roots squared length 2."""
        algebra_ = simple(name)
        roots = algebra_.simple_roots
        matrix = cartan(name)
        for i, first in enumerate(roots):
            for j, second in enumerate(roots):
                expected = matrix[i][j] * algebra_.norm_squared(second) / 2
                assert math.isclose(algebra_.scalar_product(first, second), expected, abs_tol=1e-9)
        assert math.isclose(algebra_.norm_squared(algebra_.highest_root), 2, abs_tol=1e-9)

    def test_positive_roots(self, name):
        matrix = cartan(name)
        expected = {liealg.root_in_dynkin_basis(matrix, root) for root in liealg.positive_roots(matrix)}
        actual = Irrep.positive_roots(simple(name))
        assert len(actual) == len(expected)
        assert {tuple(root) for root in actual} == expected

    def test_sum_of_positive_roots(self, name):
        """`sum_of_positive_roots` is the Weyl vector rho = (1, ..., 1),
        half the sum of the positive roots."""
        matrix = cartan(name)
        total = [0] * len(matrix)
        for root in liealg.positive_roots(matrix):
            total = [t + x for t, x in zip(total, liealg.root_in_dynkin_basis(matrix, root))]
        assert [2 * x for x in simple(name).sum_of_positive_roots] == total

    def test_height(self, name):
        algebra_ = simple(name)
        weight = Weight(range(1, algebra_.rank + 1))
        assert algebra_.height(weight) == sum(
            a * level for a, level in zip(weight, liealg.level_vector(cartan(name)))
        )

    def test_names(self, name):
        algebra_ = simple(name)
        assert str(algebra_) == name == repr(algebra_)
        assert algebra(name) == algebra_ == algebra(group_name(name))
        assert hash(algebra(name)) == hash(algebra(group_name(name)))
        assert algebra(" %s " % name) == algebra_


class TestRankBounds:
    @pytest.mark.parametrize("series, rank", [
        (Series.A, 0), (Series.A, -1), (Series.B, 1), (Series.C, 1), (Series.D, 3),
        (Series.D, 2), (Series.E, 5), (Series.E, 9), (Series.F, 3), (Series.F, 5),
        (Series.G, 1), (Series.G, 3),
    ])
    def test_refused(self, series, rank):
        with pytest.raises(SimpleAlgebra.IncorrectRank):
            SimpleAlgebra(series, rank)

    @pytest.mark.parametrize("series, rank", [
        (Series.A, 1), (Series.B, 2), (Series.C, 2), (Series.D, 4), (Series.E, 6),
        (Series.E, 7), (Series.E, 8), (Series.F, 4), (Series.G, 2),
    ])
    def test_lowest_ranks(self, series, rank):
        algebra_ = SimpleAlgebra(series, rank)
        assert (algebra_.series, algebra_.rank) == (series, rank)
        assert len(algebra_.cartan_matrix) == rank


class TestEquality:
    def test_simple(self):
        assert simple("A2") == SimpleAlgebra(Series.A, 2)
        assert simple("A2") != simple("A3")
        assert simple("B2") != simple("C2")  # isomorphic, but different labellings
        assert simple("A2") != "A2"
        assert len({simple("A2"), SimpleAlgebra(Series.A, 2), simple("G2")}) == 2

    def test_semisimple(self):
        assert algebra("SU3 x SU2") == algebra("A2 + A1")
        assert hash(algebra("SU3 x SU2")) == hash(algebra("A2 + A1"))
        assert algebra("SU3 x SU2") != algebra("SU2 x SU3")
        assert algebra("SU3 x SU2") != algebra("SU3 x SU3")

    def test_semisimple_with_more_factors(self):
        assert algebra("SU3 x SU2") != algebra("SU3 x SU2 x SU2")
        assert SemisimpleAlgebra([]) != algebra("SU3 x SU2")

    def test_simple_equals_its_one_factor_semisimple_algebra(self):
        """A simple algebra and the semisimple algebra of that one factor
        are different types, but equal (with the same hash): a one-factor
        slice of a semisimple algebra is the simple algebra."""
        assert simple("A2") == SemisimpleAlgebra([simple("A2")])
        assert hash(simple("A2")) == hash(SemisimpleAlgebra([simple("A2")]))
        assert isinstance(algebra("SU3"), SimpleAlgebra)
        assert isinstance(algebra("SU3 x SU2"), SemisimpleAlgebra)


class TestSemisimpleAlgebra:
    NAMES = ["A2 + A1", "A1 + A1", "A2 + A1 + A1", "G2 + A1", "B2 + C2 + D4", "E6 + A1",
             "A1 + A1 + A1 + A1 + A1", "F4 + G2"]

    @pytest.mark.parametrize("name", NAMES)
    def test_structure(self, name):
        algebra_ = algebra(name)
        factors = [simple(factor) for factor in name.split(" + ")]
        assert list(algebra_) == factors
        assert algebra_.rank == sum(factor.rank for factor in factors)
        assert str(algebra_) == name
        assert list(algebra_.level_vector) == [
            level for factor in factors for level in factor.level_vector
        ]
        assert algebra_[0] == factors[0]
        assert algebra_[1:] == SemisimpleAlgebra(factors[1:])
        assert len(algebra_[1:].simple_algebras) == len(factors) - 1

    @pytest.mark.parametrize("name", NAMES)
    def test_split_and_join(self, name):
        algebra_ = algebra(name)
        weight = Weight(range(algebra_.rank))
        parts = algebra_.split_weight(weight)
        assert [len(part) for part in parts] == [factor.rank for factor in algebra_]
        assert algebra_.join_weights(parts) == weight

    def test_sums(self):
        a2, a1, g2 = simple("A2"), simple("A1"), simple("G2")
        assert list(a2 + a1) == [a2, a1]
        assert list(a2 + a1 + g2) == [a2, a1, g2]
        assert list((a2 + a1) + (g2 + a1)) == [a2, a1, g2, a1]
        assert list(a2 + (a1 + g2)) == [a2, a1, g2]

    def test_trivial_algebra(self):
        trivial = algebra("")
        assert isinstance(trivial, SemisimpleAlgebra)
        assert trivial.rank == 0 and list(trivial) == []
        assert list(trivial.level_vector) == []
        assert trivial.split_weight(Weight([])) == []
        assert algebra("   ") == trivial

    def test_lorentz_algebra(self):
        assert list(lorentz_algebra) == [simple("A1"), simple("A1")]
        assert algebra("SO4") == lorentz_algebra

    def test_from_strings(self):
        assert SemisimpleAlgebra.from_strings("A2", "A1") == algebra("A2 + A1")


class TestParsing:
    @pytest.mark.parametrize("text, expected", [
        ("SU2", "A1"), ("SU3", "A2"), ("SU10", "A9"), ("SO5", "B2"), ("SO7", "B3"),
        ("SO11", "B5"), ("Sp4", "C2"), ("Sp6", "C3"), ("Sp10", "C5"), ("SO8", "D4"),
        ("SO10", "D5"), ("SO12", "D6"), ("E6", "E6"), ("E7", "E7"), ("E8", "E8"),
        ("F4", "F4"), ("G2", "G2"), ("A12", "A12"), ("D10", "D10"),
    ])
    def test_simple(self, text, expected):
        series, rank = expected[0], int(expected[1:])
        assert algebra(text) == SimpleAlgebra(Series[series], rank)

    @pytest.mark.parametrize("text, expected", [
        ("SU3 x SU2", ["A2", "A1"]), ("SU3xSU2", ["A2", "A1"]), ("A2 + A1", ["A2", "A1"]),
        ("A2+A1", ["A2", "A1"]), ("SU2 x SU2 x SU2", ["A1", "A1", "A1"]),
        ("SO10 x SU5 x Sp4", ["D5", "A4", "C2"]), ("E6 + G2 + F4", ["E6", "G2", "F4"]),
        ("SU2 x SO4", ["A1", "A1", "A1"]),
    ])
    def test_semisimple(self, text, expected):
        assert list(algebra(text)) == [simple(name) for name in expected]

    def test_mixed_notation_is_refused(self):
        with pytest.raises(ValueError, match="mixes the separators"):
            algebra("SU3 x SU2 + A1")

    @pytest.mark.parametrize("text", [
        "SO3", "SO6", "Sp2", "SU1", "SO2", "D3", "B1", "C1", "E5", "E9", "F3", "G3",
        "U1", "SU3 x U1", "su3", "SU(3)", "SU3 x", "x SU3", "SU", "A", "3",
    ])
    def test_not_an_algebra(self, text):
        """Low-rank isomorphisms (SO(3), SO(6), Sp(2)) and U(1) factors are
        not algebras here: U(1)s are charges of the fields."""
        with pytest.raises(Exception):
            algebra(text)

    @pytest.mark.parametrize("text", ["U1", "su3", "SU(3)", "SU3 x U1"])
    def test_errors_are_readable(self, text):
        with pytest.raises(Exception) as error:
            algebra(text)
        assert not isinstance(error.value, AttributeError)

    @pytest.mark.parametrize("text, expected", [
        ("G2 x SU2", ["G2", "A1"]), ("E6 x SU3", ["E6", "A2"]), ("SU3 x F4", ["A2", "F4"]),
    ])
    def test_exceptional_factors_in_group_notation(self, text, expected):
        assert list(algebra(text)) == [simple(name) for name in expected]

    def test_odd_symplectic(self):
        with pytest.raises(Exception):
            algebra("Sp3")

    @pytest.mark.parametrize("text", ["SU3 X SU2", "SU3SU2", "SU3, SU2", "SU3 * SU2", "SO10abc"])
    def test_trailing_text(self, text):
        with pytest.raises(Exception):
            algebra(text)
