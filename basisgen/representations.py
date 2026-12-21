from __future__ import annotations

import collections
import functools
import itertools
from collections.abc import Iterator
from typing import TYPE_CHECKING

from basisgen.algebras import SemisimpleAlgebra
from basisgen.coefficients import irrep_matrices
from basisgen.containers import MultivaluedMap, OrderedCounter
from basisgen.irrep_bases import IrrepBasis
from basisgen.statistics import Statistics
from basisgen.weights import Weight

if TYPE_CHECKING:
    from basisgen.optional_sympy_import import sp


class WeightSystem(object):
    def __init__(self, weights):
        self.weights = collections.Counter(weights)

    def __str__(self):
        return str(self.weights.elements())

    __repr__ = __str__

    def __iter__(self):
        return iter(self.weights.items())

    def __add__(self, other):
        return WeightSystem(self.weights + other.weights)

    def __mul__(self, other):
        return WeightSystem(
            first_weight + second_weight
            for first_weight in self.weights.elements()
            for second_weight in other.weights.elements()
        )

    def highest_weight(self, algebra):
        return max(self.weights, key=algebra.height)

    def sorted_weights(self, algebra):
        def height_of_first(pair):
            return algebra.height(pair[0])

        return OrderedCounter.sort(self, height_of_first)

    def decompose(self, algebra):
        # not cached: a weight system is compared by identity, and every
        # caller (the products and powers of irreps, which are cached)
        # makes a new one, so a cache here would keep them all and never
        # be used
        remaining_weights = self.sorted_weights(algebra)
        irreps = IrrepCounter()

        while remaining_weights:
            highest_weight, multiplicity = remaining_weights.popitem()

            current_irrep = Irrep(algebra, highest_weight)
            irreps[current_irrep] += multiplicity

            current_rep = current_irrep.weight_system
            remaining_weights[highest_weight] = multiplicity
            remaining_weights -= collections.Counter(
                {weight: count * multiplicity for weight, count in current_rep}
            )

        return irreps


class Irrep(object):
    """An irreducible representation of a semisimple Lie algebra, given by
    its highest weight. Make one with `basisgen.irrep`:

    ```python
    triplet = bg.irrep("SU3", "1 0")
    ```

    Its text is its Dynkin labels, `[1 0]`. Irreps combine with operators:

    - `r * s`: the decomposition of the tensor product into irreps, an
      `IrrepCounter` (`[1 1] + [0 0]` for a triplet and an antitriplet);
    - `r + s`: the irrep of the direct sum of the algebras of `r` and `s`
      (`bg.irrep("SU3", "1 0") + bg.irrep("SU2", "1")` is
      `bg.irrep("SU3 x SU2", "1 0 1")`; but an `IrrepCounter` plus an irrep
      is the sum with one more irrep: `octet * octet + octet`);
    - `r[k]`: the irrep of the `k`-th simple factor (a slice gives the irrep
      of several factors).

    The rest are the properties and methods below.
    """

    class WeightsView(object):
        """@private"""

        def __init__(self, weights):
            self.weights = weights

        def __str__(self):
            lines = [" ".join(map(str, weights)) for weights in self.weights]
            max_length = max(map(len, lines))

            return "\n".join(
                " " * ((max_length - len(line)) // 2) + line for line in lines
            )

        __repr__ = __str__

    def __init__(self, algebra, highest_weight):
        """@private"""
        self.algebra = algebra
        """The algebra (simple or semisimple)."""
        self.highest_weight = highest_weight
        """The highest weight: its components are the Dynkin labels."""
        self._hash = hash((self.algebra, self.highest_weight))

    def __str__(self):
        return "[{}]".format(" ".join(map(str, self.highest_weight.components)))

    def __repr__(self):
        return "Irrep({algebra!r}, {weight})".format(
            algebra=self.algebra, weight=self.highest_weight
        )

    def __add__(self, other):
        if not isinstance(other, Irrep):
            # an IrrepCounter adds the irrep to its sum (IrrepCounter.__radd__)
            return NotImplemented
        return Irrep(
            self.algebra + other.algebra,
            self.highest_weight.concat(other.highest_weight),
        )

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        if not isinstance(other, Irrep):
            return NotImplemented
        return (
            self.algebra == other.algebra
            and self.highest_weight == other.highest_weight
        )

    @staticmethod
    @functools.lru_cache(maxsize=None)
    def positive_roots(algebra):
        """@private"""
        all_roots = Irrep(algebra, algebra.highest_root).weights_by_level

        return [
            root
            for level in range(algebra.level_of_simple_roots + 1)
            for root in all_roots[level]
        ]

    def split(self) -> Iterator[Irrep]:
        """The irreps of the simple factors of the algebra, one per factor
        (an iterator)."""
        algebra = self.algebra._to_semisimple()
        return map(
            Irrep,
            algebra.simple_algebras,
            algebra.split_weight(self.highest_weight),
        )

    @property
    def conjugate(self) -> Irrep:
        """The conjugate irrep (the antitriplet `[0 1]` of the triplet
        `[1 0]`)."""
        return Irrep(self.algebra, self.algebra.conjugate_weight(self.highest_weight))

    @property
    def dimension(self) -> int:
        """The dimension of the irrep (8 for the octet `[1 1]` of SU3)."""
        return self.algebra.dimension(self.highest_weight)

    @functools.lru_cache(maxsize=None)
    def _mul_semisimple_irreps(self, other):
        out = IrrepCounter()

        if not self.algebra.simple_algebras:  # the trivial algebra
            return IrrepCounter({self: 1})

        zipped_with_product = (
            first_irrep._product(second_irrep).items()
            for first_irrep, second_irrep in zip(self.split(), other.split())
        )

        for combination in itertools.product(*zipped_with_product):
            irrep, count = combination[0]
            for inner_irrep, inner_count in combination[1:]:
                irrep += inner_irrep
                count *= inner_count

            out += IrrepCounter({irrep: count})

        return out

    @functools.lru_cache(maxsize=None)
    def _mul_simple_irreps(self, other):
        product_weight_system = self.weight_system * other.weight_system
        return product_weight_system.decompose(self.algebra)

    def _product(self, other):
        """The decomposition of the product with another irrep (cached and
        shared: not to be modified)."""
        if self.algebra != other.algebra:
            raise ValueError(
                "product of irreps of different algebras: {} and {}".format(
                    self.algebra, other.algebra
                )
            )
        if isinstance(self.algebra, SemisimpleAlgebra):
            return self._mul_semisimple_irreps(other)
        else:
            return self._mul_simple_irreps(other)

    def __mul__(self, other):
        if isinstance(other, Irrep):
            # a copy: the cached decomposition is shared
            return IrrepCounter(self._product(other))
        if isinstance(other, collections.Counter):
            return IrrepCounter([self]) * other
        return NotImplemented

    __rmul__ = __mul__

    def __getitem__(self, index):
        """The irrep of the simple factor(s) `index` of a semisimple
        algebra (`irrep[2:]`: without the two factors of the Lorentz
        algebra). A simple algebra is its only factor: `irrep[0]` is
        `irrep`, and a slice of one factor equals the irrep of the simple
        algebra."""
        semisimple = self.algebra._to_semisimple()
        algebra = semisimple[index]
        weights = semisimple.split_weight(self.highest_weight)[index]
        if isinstance(index, slice):
            return Irrep(algebra, algebra.join_weights(weights))
        return Irrep(algebra, weights)

    @property
    def is_singlet(self) -> bool:
        """Whether the irrep is the trivial one (all Dynkin labels 0)."""
        return all(component == 0 for component in self.highest_weight)

    @staticmethod
    @functools.lru_cache(maxsize=None)
    def singlet(algebra):
        """@private"""
        return Irrep(algebra, Weight([0] * algebra.rank))

    def _child_weights(self, weight, level):
        return MultivaluedMap.from_pairs(
            (level + k, weight - k * root)
            for root, component in zip(self.algebra.simple_roots, weight)
            for k in range(1, component + 1)
        )

    @property
    def weights_by_level(self):
        """@private"""
        # a weight has one level (its depth below the highest weight), so
        # each one is expanded once
        all_weights = MultivaluedMap({0: {self.highest_weight}})
        seen = {self.highest_weight}
        current_weights = [(0, self.highest_weight)]

        while current_weights:
            previous_weights = current_weights
            current_weights = []

            for level, weight in previous_weights:
                for child_level, children in self._child_weights(weight, level).items():
                    for child in children:
                        if child not in seen:
                            seen.add(child)
                            all_weights[child_level].add(child)
                            current_weights.append((child_level, child))

        # by increasing level: the multiplicities of the weights are
        # computed from those of the higher ones
        return MultivaluedMap(sorted(all_weights.items()))

    def _weight_multiplicity(self, level, weight, previous_multiplicities):
        if level == 0:
            return 1

        delta = self.algebra.sum_of_positive_roots

        # the weights weight + k alpha of the irrep are an unbroken string
        total = 0
        for alpha in Irrep.positive_roots(self.algebra):
            shifted = weight + alpha
            multiplicity = previous_multiplicities.get(shifted, 0)
            while multiplicity:
                total += multiplicity * self.algebra.scalar_product(shifted, alpha)
                shifted = shifted + alpha
                multiplicity = previous_multiplicities.get(shifted, 0)
        numerator = 2 * total

        denominator = self.algebra.norm_squared(
            self.highest_weight + delta
        ) - self.algebra.norm_squared(weight + delta)

        return round(numerator / denominator)

    @property
    def weights_with_multiplicities(self):
        """@private"""
        multiplicities = collections.Counter()

        for level, weights in self.weights_by_level.items():
            for weight in weights:
                multiplicities[weight] = self._weight_multiplicity(
                    level, weight, multiplicities
                )

        return multiplicities

    @property
    def _semisimple_weight_system(self):
        algebras = self.algebra.simple_algebras
        split_highest_weight = self.algebra.split_weight(self.highest_weight)

        split_weights = (
            Irrep(algebra, weight).weight_system.weights.elements()
            for algebra, weight in zip(algebras, split_highest_weight)
        )

        return WeightSystem(
            Weight(list(itertools.chain.from_iterable(weights)))
            for weights in itertools.product(*split_weights)
        )

    @property
    def weight_system(self):
        """@private"""
        return _weight_system(self)

    def weights_view(self) -> Irrep.WeightsView:
        """The weights with their multiplicities, printed by levels (rows of
        equal height), from the highest weight at the top to the lowest at
        the bottom."""
        groups = itertools.groupby(
            reversed(list(self.weight_system.sorted_weights(self.algebra).elements())),
            key=self.algebra.height,
        )

        return Irrep.WeightsView([list(weights) for _, weights in groups])

    def power(self, exponent, statistics) -> IrrepCounter:
        """The decomposition of the symmetric (`statistics` `"symmetric"`,
        or `"boson"`) or antisymmetric (`"antisymmetric"`, or `"fermion"`)
        `exponent`-th power of the irrep, an `IrrepCounter`: `[2 0]` and
        `[0 1]` for the square of the triplet of SU3."""
        # a copy: the cached decomposition is shared
        return IrrepCounter(self._power(exponent, Statistics.of(statistics)))

    @functools.lru_cache(maxsize=None)
    def _power(self, exponent, statistics):
        combinations_function = {
            Statistics.BOSON: itertools.combinations_with_replacement,
            Statistics.FERMION: itertools.combinations,
        }[statistics]

        weights = self.weight_system.weights.elements()

        power_weights = (
            sum(combination, Irrep.singlet(self.algebra).highest_weight)
            for combination in combinations_function(weights, exponent)
        )

        return WeightSystem(power_weights).decompose(self.algebra)

    def matrices(self, basis=IrrepBasis.STANDARD) -> list[tuple[sp.Matrix, sp.Matrix, sp.Matrix]]:
        """The Chevalley generators: for each simple root (of all the simple
        factors), the sympy matrices $(E_i, F_i, H_i)$ acting on the irrep,
        in BasisGen's orthonormal weight basis (`basis` `"standard"`)
        or on its dual (`"dual"`). Operator documents use other bases
        for some irreps (see `basisgen.group_theory.singlets`)."""
        return irrep_matrices(self, IrrepBasis.of(basis))


@functools.lru_cache(maxsize=None)
def _weight_system(irrep):
    """The weight system of an irrep (shared: not to be modified)."""
    if isinstance(irrep.algebra, SemisimpleAlgebra):
        return irrep._semisimple_weight_system
    return WeightSystem(irrep.weights_with_multiplicities)


class IrrepCounter(collections.Counter):
    """A sum of irreps: a `collections.Counter` of `Irrep`s with their
    multiplicities, printed as `[1 1] + 2 [0 0]` (and `0` if empty). Sums
    multiply (the products of their irreps), and add: `octet * octet +
    octet` is the sum with one more octet (while `Irrep + Irrep` is the
    irrep of the direct sum of the algebras). `-`, `&` and `|` are those of
    `collections.Counter`, and give `IrrepCounter`s."""

    def __str__(self):
        def term_str(irrep, counter):
            if counter == 1:
                return str(irrep)
            else:
                return "{} {}".format(counter, irrep)

        if not self:
            return "0"
        return " + ".join(term_str(irrep, counter) for irrep, counter in self.items())

    __repr__ = __str__

    def count_singlets(self) -> int:
        """The number of singlets in the sum: the number of independent
        invariants of a product of irreps, `(a * b * c).count_singlets()`
        (`basisgen.singlets` gives their tensors)."""
        return sum(count for irrep, count in self.items() if irrep.is_singlet)

    @staticmethod
    def _operand(other):
        """An operand of `+` and `-` as a counter (an irrep counts once),
        or None if it is neither."""
        if isinstance(other, collections.Counter):
            return other
        if isinstance(other, Irrep):
            return IrrepCounter([other])
        return None

    def __add__(self, other):
        other = IrrepCounter._operand(other)
        if other is None:
            return NotImplemented
        return IrrepCounter(super().__add__(other))

    def __radd__(self, other):
        if isinstance(other, int) and not isinstance(other, bool) and other == 0:
            # sum([a * b, c * d]) starts at 0
            return +self
        return self.__add__(other)

    def __iadd__(self, other):
        other = IrrepCounter._operand(other)
        if other is None:
            return NotImplemented
        return super().__iadd__(other)

    def __sub__(self, other):
        other = IrrepCounter._operand(other)
        if other is None:
            return NotImplemented
        return IrrepCounter(super().__sub__(other))

    def __isub__(self, other):
        other = IrrepCounter._operand(other)
        if other is None:
            return NotImplemented
        return super().__isub__(other)

    def __and__(self, other):
        if not isinstance(other, collections.Counter):
            return NotImplemented
        return IrrepCounter(super().__and__(other))

    def __iand__(self, other):
        if not isinstance(other, collections.Counter):
            return NotImplemented
        return super().__iand__(other)

    def __or__(self, other):
        if not isinstance(other, collections.Counter):
            return NotImplemented
        return IrrepCounter(super().__or__(other))

    def __ior__(self, other):
        if not isinstance(other, collections.Counter):
            return NotImplemented
        return super().__ior__(other)

    def __pos__(self):
        return IrrepCounter(super().__pos__())

    def __neg__(self):
        raise TypeError(
            "an IrrepCounter has no negative: its multiplicities are positive"
        )

    def __mul__(self, other):
        if isinstance(other, Irrep):
            other = IrrepCounter([other])
        elif not isinstance(other, collections.Counter):
            return NotImplemented

        return IrrepCounter.sum(
            IrrepCounter(
                {
                    irrep: count * first_count * second_count
                    for irrep, count in first_irrep._product(second_irrep).items()
                }
            )
            for first_irrep, first_count in self.items()
            for second_irrep, second_count in other.items()
        )

    __rmul__ = __mul__

    @staticmethod
    def sum(irrep_counters):
        """@private The sum of counters with positive counts (in one pass: adding
        them one by one copies the partial sums)."""
        out = IrrepCounter()
        for counter in irrep_counters:
            for irrep, count in counter.items():
                out[irrep] += count
        return IrrepCounter({irrep: count for irrep, count in out.items() if count > 0})
