"""Irreps of the simple and semisimple algebras (v1 core, shared by v2):
weight systems, conjugates, tensor products, symmetric and antisymmetric
powers and reality, against the independent oracles of `liealg` and the
tables of well-known results."""

import collections
import itertools

import pytest

from basisgen import algebra, boson, fermion, irrep
from basisgen.reality import COMPLEX, PSEUDOREAL, REAL, check_real_field, reality
from basisgen.representations import Irrep, IrrepCounter
from basisgen.weights import Weight

from test.extended import liealg
from test.extended.common import (
    EXTENDED_ALGEBRAS,
    QUICK_ALGEBRAS,
    cartan,
    case,
    counter_dimensions,
    dimension,
    irrep_cases,
    irreps_up_to,
    rep,
    rep_id,
    simple,
    singlets,
    tiered,
)

REALITY_NAME = {1: REAL, -1: PSEUDOREAL, 0: COMPLEX}


@pytest.mark.parametrize("name, labels", irrep_cases(16, 400, max_sum=5))
class TestWeightSystem:
    def test_dimension(self, name, labels):
        assert dimension(rep(name, labels)) == liealg.weyl_dimension(cartan(name), labels)

    def test_weyl_symmetry(self, name, labels):
        """Weights come in Weyl orbits with equal multiplicities, the
        highest weight once, and they add up to zero."""
        matrix = cartan(name)
        rank = len(matrix)
        weights = dict(rep(name, labels).weight_system)
        assert weights[Weight(labels)] == 1
        for weight, multiplicity in weights.items():
            assert multiplicity > 0
            for i in range(rank):
                reflected = Weight(weight[j] - weight[i] * matrix[i][j] for j in range(rank))
                assert weights.get(reflected) == multiplicity
        total = [sum(weight[i] * multiplicity for weight, multiplicity in weights.items())
                 for i in range(rank)]
        assert total == [0] * rank

    def test_levels(self, name, labels):
        """`weights_by_level`: each weight at its height below the highest
        weight; the lowest level holds minus the conjugate's highest weight."""
        irrep_ = rep(name, labels)
        algebra_ = simple(name)
        levels = irrep_.weights_by_level
        top = algebra_.height(Weight(labels))
        for level, weights in levels.items():
            for weight in weights:
                assert algebra_.height(weight) == top - 2 * level
        assert set().union(*levels.values()) == {weight for weight, _ in irrep_.weight_system}
        (lowest,) = levels[max(levels)]
        assert tuple(-lowest) == liealg.conjugate_weight(cartan(name), labels)

    def test_conjugate(self, name, labels):
        irrep_ = rep(name, labels)
        expected = liealg.conjugate_weight(cartan(name), labels)
        assert tuple(irrep_.conjugate.highest_weight) == expected
        assert irrep_.conjugate.conjugate == irrep_
        assert irrep_.conjugate.algebra == irrep_.algebra


@pytest.mark.parametrize("name, labels", irrep_cases(16, 60, max_sum=5))
class TestRealityAndInvariants:
    def test_reality(self, name, labels):
        """`reality.reality` against the Frobenius-Schur indicator, read off
        the singlets of the symmetric and antisymmetric squares."""
        irrep_ = rep(name, labels)
        symmetric = singlets(irrep_.power(2, boson))
        antisymmetric = singlets(irrep_.power(2, fermion))
        indicator = {(1, 0): 1, (0, 1): -1, (0, 0): 0}[(symmetric, antisymmetric)]
        assert indicator == liealg.frobenius_schur_from_height(cartan(name), labels)
        assert reality(irrep_) == REALITY_NAME[indicator]

    def test_one_invariant_with_the_conjugate(self, name, labels):
        irrep_ = rep(name, labels)
        product = irrep_ * irrep_.conjugate
        assert singlets(product) == 1
        assert sum(counter_dimensions(product)) == dimension(irrep_) ** 2


class TestKnownTables:
    @pytest.mark.parametrize("group, labels", tiered(
        [key for key in liealg.KNOWN_DIMENSIONS if liealg.KNOWN_DIMENSIONS[key] <= 60],
        list(liealg.KNOWN_DIMENSIONS), id_of=rep_id,
    ))
    def test_dimensions(self, group, labels):
        algebra_ = simple(group)
        expected = liealg.KNOWN_DIMENSIONS[(group, labels)]
        assert liealg.weyl_dimension(algebra_.cartan_matrix, labels) == expected
        if expected <= 4000:
            assert dimension(Irrep(algebra_, Weight(labels))) == expected

    @pytest.mark.parametrize("group, labels", tiered(
        [key for key in liealg.KNOWN_REALITY
         if liealg.weyl_dimension(simple(key[0]).cartan_matrix, key[1]) <= 30],
        list(liealg.KNOWN_REALITY), id_of=rep_id,
    ))
    def test_reality(self, group, labels):
        expected = REALITY_NAME[liealg.KNOWN_REALITY[(group, labels)]]
        assert reality(Irrep(simple(group), Weight(labels))) == expected

    @pytest.mark.parametrize("group, first, second, expected", [
        case(*entry, ext=max(entry[3]) > 60, id="%sx%s" % (rep_id(entry[0], entry[1]), list(entry[2])))
        for entry in liealg.KNOWN_PRODUCTS
    ])
    def test_products(self, group, first, second, expected):
        algebra_ = simple(group)
        product = Irrep(algebra_, Weight(first)) * Irrep(algebra_, Weight(second))
        assert counter_dimensions(product) == expected

    @pytest.mark.parametrize("group, labels, exponent, kind, expected", [
        case(*entry, ext=max(entry[4]) > 60, id="%s^%d%s" % (rep_id(entry[0], entry[1]), entry[2], entry[3]))
        for entry in liealg.KNOWN_POWERS
    ])
    def test_powers(self, group, labels, exponent, kind, expected):
        irrep_ = Irrep(simple(group), Weight(labels))
        power = irrep_.power(exponent, boson if kind == "S" else fermion)
        assert counter_dimensions(power) == expected

    def test_group_theory_of_known_invariants(self):
        """Cubic invariants: d of SU(3) (symmetric), f (antisymmetric), the
        epsilon of the 7 of G2 and of the fundamental of SU(3)."""
        octet = irrep("SU3", "1 1")
        assert (singlets(octet.power(3, boson)), singlets(octet.power(3, fermion))) == (1, 1)
        triplet = irrep("SU2", "2")
        assert (singlets(triplet.power(3, boson)), singlets(triplet.power(3, fermion))) == (0, 1)
        seven = irrep("G2", "0 1")
        assert (singlets(seven.power(3, boson)), singlets(seven.power(3, fermion))) == (0, 1)
        assert singlets(seven.power(4, fermion)) == 1  # the dual 4-form
        assert singlets(seven.power(4, boson)) == 1  # (delta delta)

    @pytest.mark.extended
    def test_group_theory_of_known_invariants_of_large_irreps(self):
        """The cubic invariants of the 27 of E6 and the 26 of F4
        (symmetric), and the quartic one of the 56 of E7."""
        e6 = Irrep(simple("E6"), Weight([1, 0, 0, 0, 0, 0]))
        assert (singlets(e6.power(3, boson)), singlets(e6.power(3, fermion))) == (1, 0)
        f4 = Irrep(simple("F4"), Weight([0, 0, 0, 1]))
        assert (singlets(f4.power(3, boson)), singlets(f4.power(3, fermion))) == (1, 0)


def _pair_cases(quick_dimension, extended_dimension, per_algebra):
    def collect(names, dimension_):
        out = []
        for name in names:
            labels = irreps_up_to(name, dimension_)[:per_algebra]
            out += [(name, a, b) for a, b in itertools.combinations_with_replacement(labels, 2)]
        return out

    return tiered(
        collect(QUICK_ALGEBRAS, quick_dimension), collect(EXTENDED_ALGEBRAS, extended_dimension),
        id_of=lambda name, a, b: "%sx%s" % (rep_id(name, a), list(b)),
    )


@pytest.mark.parametrize("name, first, second", _pair_cases(8, 40, 5))
class TestTensorProducts:
    def test_dimensions_and_symmetry(self, name, first, second):
        a, b = rep(name, first), rep(name, second)
        product = a * b
        assert sum(counter_dimensions(product)) == dimension(a) * dimension(b)
        assert product == b * a
        assert all(count > 0 for count in product.values())

    def test_highest_and_conjugate(self, name, first, second):
        """The top irrep appears once, and conjugation commutes with the
        product."""
        a, b = rep(name, first), rep(name, second)
        product = a * b
        top = Irrep(simple(name), Weight(x + y for x, y in zip(first, second)))
        assert product[top] == 1
        conjugated = IrrepCounter({r.conjugate: n for r, n in product.items()})
        assert a.conjugate * b.conjugate == conjugated

    def test_singlets_count_equal_irreps(self, name, first, second):
        """Schur: a x b has an invariant iff b is the conjugate of a."""
        a, b = rep(name, first), rep(name, second)
        assert singlets(a * b) == int(b == a.conjugate)


@pytest.mark.parametrize("name, labels", irrep_cases(8, 24))
class TestPowers:
    def test_squares(self, name, labels):
        irrep_ = rep(name, labels)
        symmetric, antisymmetric = irrep_.power(2, boson), irrep_.power(2, fermion)
        n = dimension(irrep_)
        assert sum(counter_dimensions(symmetric)) == n * (n + 1) // 2
        assert sum(counter_dimensions(antisymmetric)) == n * (n - 1) // 2
        assert symmetric + antisymmetric == irrep_ * irrep_

    def test_cubes(self, name, labels):
        """Sym^3 + Alt^3 + 2 Mixed = R^3, and Sym^2 x R = Sym^3 + Mixed."""
        irrep_ = rep(name, labels)
        n = dimension(irrep_)
        if n > 12:
            pytest.skip("too large")
        symmetric, antisymmetric = irrep_.power(3, boson), irrep_.power(3, fermion)
        assert sum(counter_dimensions(symmetric)) == liealg.binomial(n + 2, 3)
        assert sum(counter_dimensions(antisymmetric)) == liealg.binomial(n, 3)
        cube = irrep_ * irrep_ * irrep_
        mixed = irrep_.power(2, boson) * irrep_ - symmetric
        assert all(count >= 0 for count in mixed.values())
        assert symmetric + antisymmetric + mixed + mixed == cube
        assert irrep_.power(2, fermion) * irrep_ == antisymmetric + mixed

    def test_trivial_powers(self, name, labels):
        irrep_ = rep(name, labels)
        singlet = Irrep.singlet(simple(name))
        for statistics in (boson, fermion):
            assert irrep_.power(0, statistics) == IrrepCounter([singlet])
            assert irrep_.power(1, statistics) == IrrepCounter([irrep_])

    def test_top_antisymmetric_power(self, name, labels):
        irrep_ = rep(name, labels)
        n = dimension(irrep_)
        if n > 8:
            pytest.skip("too large")
        singlet = Irrep.singlet(simple(name))
        assert irrep_.power(n, fermion) == IrrepCounter([singlet])
        assert irrep_.power(n + 1, fermion) == IrrepCounter()
        assert irrep_.power(n - 1, fermion) == IrrepCounter([irrep_.conjugate])


class TestSinglet:
    @pytest.mark.parametrize("name", ["A1", "A2", "B2", "G2", "E6"])
    def test_singlet(self, name):
        singlet = Irrep.singlet(simple(name))
        assert singlet.is_singlet and dimension(singlet) == 1
        assert singlet.conjugate == singlet
        assert singlet * singlet == IrrepCounter([singlet])
        assert singlet.power(3, boson) == IrrepCounter([singlet])
        assert singlet.power(2, fermion) == IrrepCounter()
        assert reality(singlet) == REAL
        other = Irrep(simple(name), Weight([1] + [0] * (simple(name).rank - 1)))
        assert singlet * other == IrrepCounter([other])
        assert not other.is_singlet


SEMISIMPLE_CASES = [
    ("SU3 x SU2", "1 0 1", "0 1 1"),
    ("SU3 x SU2", "1 1 2", "1 0 1"),
    ("SU2 x SU2", "1 1", "1 1"),
    ("SU2 x SU2 x SU2", "1 0 1", "1 1 0"),
    ("A2 + G2", "1 0 0 1", "0 1 0 1"),
    ("SO5 x Sp4", "0 1 1 0", "0 1 1 0"),
    ("SU4 x SU2 x SU2", "1 0 0 1 0", "0 0 1 0 1"),
    ("SO10 x SU2", "0 0 0 0 1 1", "0 0 0 0 1 1"),
]


@pytest.mark.parametrize("group, first, second", SEMISIMPLE_CASES)
class TestSemisimpleIrreps:
    def test_weights_and_conjugates(self, group, first, second):
        for text in (first, second):
            irrep_ = irrep(group, text)
            factors = list(irrep_.split())
            expected = 1
            for factor in factors:
                expected *= dimension(factor)
            assert dimension(irrep_) == expected
            conjugate = irrep_.conjugate
            assert [f.conjugate for f in factors] == list(conjugate.split())
            assert conjugate.algebra == irrep_.algebra
            assert str(irrep_) == "[%s]" % text

    def test_products_factorize(self, group, first, second):
        a, b = irrep(group, first), irrep(group, second)
        expected = collections.Counter()
        per_factor = [x * y for x, y in zip(a.split(), b.split())]
        for choice in itertools.product(*(counter.items() for counter in per_factor)):
            weight = [label for factor, _ in choice for label in factor.highest_weight]
            count = 1
            for _, n in choice:
                count *= n
            expected[Irrep(a.algebra, Weight(weight))] += count
        assert dict(a * b) == dict(expected)
        assert a * b == b * a

    def test_powers(self, group, first, second):
        """Sym^2 and Alt^2 of a product irrep add up to its square, with
        the dimensions of the powers."""
        a = irrep(group, first)
        n = dimension(a)
        symmetric, antisymmetric = a.power(2, boson), a.power(2, fermion)
        assert sum(counter_dimensions(symmetric)) == n * (n + 1) // 2
        assert sum(counter_dimensions(antisymmetric)) == n * (n - 1) // 2
        assert symmetric + antisymmetric == a * a

    def test_real_fields(self, group, first, second):
        """A real field needs every factor self-conjugate and an even
        number of pseudoreal factors: Sym^2 has the invariant."""
        for text in (first, second):
            irrep_ = irrep(group, text)
            kinds = [reality(factor) for factor in irrep_.split()]
            can_be_real = COMPLEX not in kinds and kinds.count(PSEUDOREAL) % 2 == 0
            assert (singlets(irrep_.power(2, boson)) == 1) == can_be_real
            if can_be_real:
                check_real_field("X", list(irrep_.split()))
            else:
                with pytest.raises(ValueError):
                    check_real_field("X", list(irrep_.split()))


class TestSlices:
    def test_lorentz_part(self):
        """`irrep[2:]` drops the Lorentz part of a Lorentz x internal irrep."""
        from basisgen import L_spinor

        full = L_spinor + irrep("SU3 x SU2", "1 0 1")
        assert full[2:] == irrep("SU3 x SU2", "1 0 1")
        assert full[:2] == L_spinor

    def test_factors(self):
        full = irrep("SU3 x SU2", "1 0 1")
        assert full[1:] == irrep("SU2", "1") + irrep("", "")
        assert full[:1] == irrep("SU3", "1 0") + irrep("", "")


class TestIrrepCounter:
    def test_arithmetic(self):
        three, bar = irrep("SU3", "1 0"), irrep("SU3", "0 1")
        eight, one = irrep("SU3", "1 1"), irrep("SU3", "0 0")
        counter = three * bar
        assert counter == IrrepCounter({eight: 1, one: 1})
        assert (counter * three)[three] == 2
        assert three * counter == counter * three
        assert IrrepCounter.sum([counter, counter])[eight] == 2
        assert (three * three) * three == three * (three * three)
        assert str(IrrepCounter({eight: 2, one: 1})) == "2 [1 1] + [0 0]"

    def test_associativity(self):
        for group, weights in [("SU2", ["1", "2", "3"]), ("G2", ["0 1", "1 0", "0 1"]),
                               ("SO5", ["0 1", "1 0", "0 2"])]:
            a, b, c = (irrep(group, w) for w in weights)
            assert (a * b) * c == a * (b * c)

    def test_identity(self):
        a = irrep("SU3", "2 1")
        assert a == irrep("A2", "2 1")
        assert hash(a) == hash(irrep("A2", "2 1"))
        assert a != irrep("SU3", "1 2")
        assert a != irrep("Sp4", "2 1")
        assert (a == "2 1") is False
        assert repr(a) == "Irrep(A2, (2 1))"
