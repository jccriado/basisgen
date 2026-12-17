import collections
import functools
import itertools

from basisgen.algebras import SemisimpleAlgebra
from basisgen.coefficients import irrep_matrices
from basisgen.containers import MultivaluedMap, OrderedCounter
from basisgen.irrep_bases import IrrepBasis
from basisgen.statistics import Statistics
from basisgen.weights import Weight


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
    class WeightsView(object):
        def __init__(self, weights):
            self.weights = weights

        def __str__(self):
            lines = [" ".join(map(str, weights)) for weights in self.weights]
            max_length = max(map(len, lines))

            return "\n".join(
                " " * ((max_length - len(line)) // 2) + line for line in lines
            )

        __repr__ = __str__

    def __init__(self, algebra, highest_weight, is_dual=False):
        self.algebra = algebra
        self.highest_weight = highest_weight
        self._hash = hash((self.algebra, self.highest_weight))

    def __str__(self):
        return "[{}]".format(" ".join(map(str, self.highest_weight.components)))

    def __repr__(self):
        return "Irrep({algebra}, {weight})".format(
            algebra=self.algebra, weight=self.highest_weight
        )

    def __add__(self, other):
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
        all_roots = Irrep(algebra, algebra.highest_root).weights_by_level

        return [
            root
            for level in range(algebra.level_of_simple_roots + 1)
            for root in all_roots[level]
        ]

    def split(self):
        return map(
            Irrep,
            self.algebra.simple_algebras,
            self.algebra.split_weight(self.highest_weight),
        )

    @property
    def conjugate(self):
        return _conjugate(self)

    @functools.lru_cache(maxsize=None)
    def _mul_semisimple_irreps(self, other):
        out = IrrepCounter()

        if not self.algebra.simple_algebras:  # the trivial algebra
            return IrrepCounter({self: 1})

        zipped_with_product = (
            (first_irrep * second_irrep).items()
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

    def __mul__(self, other):
        if isinstance(other, Irrep):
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

        else:
            return IrrepCounter([self]) * other

    __rmul__ = __mul__

    def __getitem__(self, index):
        """The irrep of the simple factor(s) `index` of a semisimple
        algebra (`irrep[2:]`: without the two factors of the Lorentz
        algebra)."""
        algebra = self.algebra[index]
        weights = self.algebra.split_weight(self.highest_weight)[index]
        if isinstance(index, slice):
            return Irrep(algebra, algebra.join_weights(weights))
        return Irrep(algebra, weights)

    @property
    def is_singlet(self):
        return all(component == 0 for component in self.highest_weight)

    @staticmethod
    @functools.lru_cache(maxsize=None)
    def singlet(algebra):
        return Irrep(algebra, Weight([0] * algebra.rank))

    def _child_weights(self, weight, level):
        return MultivaluedMap.from_pairs(
            (level + k, weight - k * root)
            for root, component in zip(self.algebra.simple_roots, weight)
            for k in range(1, component + 1)
        )

    @property
    def weights_by_level(self):
        current_weights = self._child_weights(self.highest_weight, 0)
        all_weights = MultivaluedMap({0: {self.highest_weight}})

        while current_weights:
            previous_weights = current_weights
            current_weights = MultivaluedMap()

            for level in previous_weights:
                for weight in previous_weights[level]:
                    current_weights.update(self._child_weights(weight, level))

            all_weights.update(previous_weights)

        return all_weights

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
        return _weight_system(self)

    def weights_view(self):
        groups = itertools.groupby(
            reversed(list(self.weight_system.sorted_weights(self.algebra).elements())),
            key=self.algebra.height,
        )

        return Irrep.WeightsView([list(weights) for _, weights in groups])

    @functools.lru_cache(maxsize=None)
    def power(self, exponent, statistics):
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

    def matrices(self, basis=IrrepBasis.STANDARD):
        return irrep_matrices(self, basis)


@functools.lru_cache(maxsize=None)
def _weight_system(irrep):
    """The weight system of an irrep (shared: not to be modified)."""
    if isinstance(irrep.algebra, SemisimpleAlgebra):
        return irrep._semisimple_weight_system
    return WeightSystem(irrep.weights_with_multiplicities)


@functools.lru_cache(maxsize=None)
def _conjugate(irrep):
    lowest_weight = next(iter(irrep.weight_system.sorted_weights(irrep.algebra)))
    return Irrep(irrep.algebra, -lowest_weight)


class IrrepCounter(collections.Counter):
    def __str__(self):
        def term_str(irrep, counter):
            if counter == 1:
                return str(irrep)
            else:
                return "{} {}".format(counter, irrep)

        return " + ".join(term_str(irrep, counter) for irrep, counter in self.items())

    __repr__ = __str__

    def __add__(self, other):
        return IrrepCounter(super().__add__(other))

    def __mul__(self, other):
        if not isinstance(other, collections.Counter):
            other = IrrepCounter([other])

        return IrrepCounter.sum(
            IrrepCounter(
                {
                    irrep: count * first_count * second_count
                    for irrep, count in (first_irrep * second_irrep).items()
                }
            )
            for first_irrep, first_count in self.items()
            for second_irrep, second_count in other.items()
        )

    @staticmethod
    def sum(irrep_counters):
        """The sum of counters with positive counts (in one pass: adding
        them one by one copies the partial sums)."""
        out = IrrepCounter()
        for counter in irrep_counters:
            for irrep, count in counter.items():
                out[irrep] += count
        return IrrepCounter({irrep: count for irrep, count in out.items() if count > 0})
