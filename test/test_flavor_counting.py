"""Flavors in the counting of invariants: the weights and the Young
diagrams of the flavor groups (`basisgen.flavor_counting`), and the numbers
of operators and of flavor components that `EFT.invariants` gets from
them."""

import math
from collections import Counter
from fractions import Fraction

import pytest

import basisgen as bg
from basisgen.eft import _CountingClasses
from basisgen.flavor_counting import (
    kostka,
    n_arrangements,
    n_operators,
    n_weights,
    shape_multiplicities,
    vector_partitions,
    weight,
)
from basisgen.statistics_reduction import gl_dimension, integer_partitions


def partitions(n, max_parts=None):
    return list(integer_partitions(n, max_parts=max_parts))


class TestPartitions:
    @pytest.mark.parametrize("n", range(7))
    @pytest.mark.parametrize("max_parts", range(1, 5))
    def test_one_component(self, n, max_parts):
        """With one component, the partitions of a number."""
        found = [
            tuple(vector[0] for vector in vectors)
            for vectors in vector_partitions((n,), max_parts)
        ]
        assert found == partitions(n, max_parts)

    def test_two_components(self):
        found = list(vector_partitions((1, 1), 2))
        assert found == [((1, 1),), ((1, 0), (0, 1))]
        assert list(vector_partitions((1, 1), 1)) == [((1, 1),)]
        assert list(vector_partitions((), 3)) == [()]
        assert list(vector_partitions((0, 0), 0)) == [()]
        assert list(vector_partitions((2, 0), 0)) == []

    @pytest.mark.parametrize("total", [(2, 1), (2, 2), (3, 1), (1, 1, 1)])
    @pytest.mark.parametrize("n_flavors", [1, 2, 3])
    def test_every_way_of_giving_flavors(self, total, n_flavors):
        """The multisets of vectors, with the flavors they can be given
        to, are the ways of giving a flavor to each field of each part."""
        expected = math.prod(math.comb(n + n_flavors - 1, n) for n in total)
        found = 0
        for vectors in vector_partitions(total, n_flavors):
            assert list(vectors) == sorted(vectors, reverse=True)
            assert tuple(map(sum, zip(*vectors))) == total
            found += n_arrangements(vectors) * n_weights(weight(vectors), n_flavors)
        assert found == expected

    def test_weights(self):
        assert weight(((1, 0), (0, 2), (1, 1))) == (2, 2, 1)
        assert n_arrangements(((2, 0), (1, 1), (0, 1))) == 2
        assert n_arrangements(((1, 1), (1, 1))) == 1
        assert n_weights((2, 1), 3) == 6 and n_weights((1, 1), 3) == 3
        assert n_weights((1, 1, 1), 2) == 0 and n_weights((), 3) == 1


class TestKostka:
    def test_values(self):
        assert kostka((), ()) == 1
        assert kostka((3,), (1, 1, 1)) == kostka((1, 1, 1), (1, 1, 1)) == 1
        assert kostka((2, 1), (1, 1, 1)) == 2
        assert kostka((2, 1), (2, 1)) == 1 and kostka((2, 1), (3,)) == 0
        assert kostka((2, 2), (2, 1, 1)) == 1 and kostka((3, 1), (2, 1, 1)) == 2
        assert kostka((1, 1), (2,)) == 0

    @pytest.mark.parametrize("n", range(1, 7))
    def test_standard_tableaux(self, n):
        """The squares of the numbers of standard tableaux add up to n!."""
        ones = (1,) * n
        assert sum(kostka(shape, ones) ** 2 for shape in partitions(n)) == math.factorial(n)

    @pytest.mark.parametrize("n", range(1, 7))
    @pytest.mark.parametrize("n_flavors", [1, 2, 3, 4])
    def test_dimensions(self, n, n_flavors):
        """The weights of an irrep add up to its dimension."""
        for shape in partitions(n):
            dimension = sum(
                kostka(shape, partition) * n_weights(partition, n_flavors)
                for partition in partitions(n, n_flavors)
            )
            assert dimension == gl_dimension(shape, n_flavors), shape

    @pytest.mark.parametrize("n", range(1, 7))
    def test_triangular(self, n):
        """Non-zero only for a shape at or before the weight, in the order
        in which `shape_multiplicities` solves."""
        for shape in partitions(n):
            assert kostka(shape, shape) == 1
            for partition in partitions(n):
                if kostka(shape, partition):
                    assert shape >= partition


class TestShapes:
    @staticmethod
    def weights(multiplicities, n_flavors):
        """The dimensions of the spaces of each weight of a representation
        with these multiplicities of its irreps."""
        result = Counter()
        for shapes, multiplicity in multiplicities.items():
            choices = [
                [(partition, kostka(shape, partition)) for partition in partitions(sum(shape), flavors)]
                for shape, flavors in zip(shapes, n_flavors)
            ]

            def products(index):
                if index == len(choices):
                    yield (), 1
                    return
                for partition, number in choices[index]:
                    for rest, others in products(index + 1):
                        yield (partition,) + rest, number * others

            for key, number in products(0):
                result[key] += multiplicity * number
        return result

    @pytest.mark.parametrize("multiplicities, n_flavors", [
        ({((2, 1),): 3, ((3,),): 1}, (3,)),
        ({((2, 1),): 3, ((3,),): 1, ((1, 1, 1),): 2}, (3,)),
        ({((2,), (2, 2)): 2, ((1, 1), (3, 1)): 5, ((2,), (4,)): 1, ((1, 1), (2, 2)): 4}, (2, 3)),
        ({((2, 2), (), (1,)): 1, ((3, 1), (), (1,)): 2, ((4,), (), (1,)): 7}, (2, 3, 1)),
        ({((4,), (2, 1, 1)): 1, ((2, 2), (2, 1, 1)): 2, ((2, 2), (2, 2)): 3}, (4, 4)),
    ])
    def test_inverse(self, multiplicities, n_flavors):
        weights = self.weights(multiplicities, n_flavors)
        assert shape_multiplicities(weights) == multiplicities
        assert n_operators(multiplicities) == max(multiplicities.values())

    def test_fewer_flavors_than_rows(self):
        """The shapes with more rows than flavors are not there."""
        multiplicities = {((2, 1),): 3, ((3,),): 1, ((1, 1, 1),): 2}
        weights = self.weights(multiplicities, (2,))
        assert shape_multiplicities(weights) == {((2, 1),): 3, ((3,),): 1}

    def test_empty(self):
        assert shape_multiplicities({}) == {} and n_operators({}) == 0
        assert shape_multiplicities({((2,),): 0}) == {}


def toy(number_of_flavors):
    """An SU(2) theory with a doublet scalar, a chiral doublet and a Dirac
    singlet with flavors, and the field strength."""
    G = bg.algebra("SU2")
    H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [Fraction(1, 2)])
    l = bg.Field(
        "l", bg.L_spinor, bg.irrep(G, "1"), [Fraction(-1, 2)],
        number_of_flavors=number_of_flavors,
    )
    psi = bg.Field("psi", bg.Dirac_spinor, bg.irrep(G, "0"), [0], number_of_flavors=number_of_flavors)
    W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
    return bg.EFT(G, [H, H.conjugate, l, l.conjugate, psi, psi.conjugate, W])


def vectors(number_of_flavors):
    V = bg.Field("V", bg.vector, None, [0], number_of_flavors=number_of_flavors)
    phi = bg.Field("phi", bg.scalar, None, [1], number_of_flavors=number_of_flavors)
    return bg.EFT(None, [V, phi, phi.conjugate])


class TestCounting:
    @pytest.mark.parametrize("make, n_flavors, dimension", [
        (toy, 2, 6), (toy, 3, 6), (vectors, 2, 5), (vectors, 3, 4),
    ])
    @pytest.mark.parametrize("on_shell", [True, False])
    def test_flavor_components(self, make, n_flavors, dimension, on_shell):
        """The flavor components, counted by weights, are those of every
        way of giving flavors to the fields (the counting of a field
        content with its flavors, as BasisGen 1 does it)."""
        eft = make(n_flavors)
        result = eft.invariants(dimension, on_shell=on_shell)
        assert result.count(flavors=True) > result.count() > 0
        for content, counts in result.invariants.items():
            assert counts == content.invariants(dimension, False, on_shell), content

    @pytest.mark.parametrize("make, n_flavors, dimension", [
        (toy, 2, 6), (toy, 3, 6), (toy, 4, 6), (vectors, 2, 5),
    ])
    def test_flavor_symmetries(self, make, n_flavors, dimension):
        """The irreps of the flavor groups have the flavor components of
        each class, and no shape has more rows than flavors."""
        eft = make(n_flavors)
        result = eft.invariants(dimension)
        flavors = [
            max(part.number_of_flavors for part in field.counting_fields())
            for field in eft.fields
        ]
        components = result.count(flavors=True, by_class=True)
        operators = result.count(by_class=True)
        assert len(result._multiplicities) == len(components)
        for (powers, n_derivatives), multiplicities in result._multiplicities.items():
            key = result._counting.content(powers), n_derivatives
            assert all(multiplicity > 0 for multiplicity in multiplicities.values())
            for shapes in multiplicities:
                assert tuple(map(sum, shapes)) == powers
                assert all(len(shape) <= number for shape, number in zip(shapes, flavors))
            assert components[key] == sum(
                multiplicity * math.prod(
                    gl_dimension(shape, number) for shape, number in zip(shapes, flavors)
                )
                for shapes, multiplicity in multiplicities.items()
            )
            assert operators[key] == max(multiplicities.values())

    def test_one_flavor(self):
        """Without flavors, every operator is one flavor component."""
        result = toy(1).invariants(6)
        assert result.count(by_class=True) == result.count(flavors=True, by_class=True)
        assert all(len(multiplicities) == 1 for multiplicities in result._multiplicities.values())

    def test_operators_do_not_grow_with_the_flavors(self):
        """From as many flavors as fields a class can have, the operators
        are the same; the flavor components keep growing."""
        counts = [toy(n_flavors).invariants(6) for n_flavors in (4, 5)]
        assert counts[0].count(by_class=True) == counts[1].count(by_class=True)
        assert counts[0].count(flavors=True) < counts[1].count(flavors=True)
        assert toy(2).invariants(6).count() <= toy(3).invariants(6).count() <= counts[0].count()

    def test_smeft(self):
        """The operators of the literature, with their conjugates: 84 at
        dimension 6 and 36 at dimension 7 with 3 flavors (30 with one,
        which has no room for the antisymmetric ones)."""
        for n_flavors, expected in [(1, (84, 30)), (2, (84, 36)), (3, (84, 36))]:
            eft = bg.smeft(n_flavors)
            found = tuple(
                eft.invariants(dimension, ignore_lower_dimension=True).count()
                for dimension in (6, 7)
            )
            assert found == expected
        components = bg.smeft(3).invariants(6, ignore_lower_dimension=True).count(flavors=True)
        assert components == 3045

    @pytest.mark.parametrize("on_shell", [True, False])
    def test_as_the_bases(self, on_shell):
        """The symmetries of the operators of the 4D bases, class by
        class, and as many operators."""
        eft = toy(3)
        counted = eft.invariants(6, on_shell=on_shell)
        basis = eft.on_shell_basis(6) if on_shell else eft.green_basis_4D(6)
        classes = _CountingClasses(eft.fields)
        operators = basis.count(by_class=True)
        for key, relations in basis._counted.items():
            explicit = sorted(
                sector.multiplicity for sector in relations.sectors() if sector.multiplicity
            )
            found = counted._multiplicities.get((classes.powers(key[0]), key[1]), {})
            assert sorted(found.values()) == explicit, key
            assert operators.get(key, 0) == max(explicit, default=0), key  # (no zero classes)
        assert counted.count() == basis.count()
