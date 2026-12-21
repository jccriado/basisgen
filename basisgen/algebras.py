import abc
import collections.abc
import enum
import fractions
import functools
import itertools
import operator

from basisgen.weights import Weight


class Series(enum.Enum):
    A = 1
    B = 2
    C = 3
    D = 4
    E = 5
    F = 6
    G = 7

    def __str__(self):
        return {
            Series.A: "A",
            Series.B: "B",
            Series.C: "C",
            Series.D: "D",
            Series.E: "E",
            Series.F: "F",
            Series.G: "G",
        }[self]


class Algebra(metaclass=abc.ABCMeta):
    def _to_semisimple(self):
        pass

    @property
    def level_vector(self):
        pass

    def height(self, weight):
        return sum(map(operator.mul, self.level_vector, weight))


class SimpleAlgebra(Algebra):
    class IncorrectRank(ValueError):
        def __init__(self, series, rank, rank_bounds):
            self.series = series
            self.rank = rank
            self.rank_bounds = rank_bounds
            template_msg = (
                "Unexpected rank {rank} for algebra series {series}. "
                "The rank n must satisfy: {rank_bounds}"
            )
            super().__init__(
                template_msg.format(rank=rank, series=series, rank_bounds=rank_bounds)
            )

    def __init__(self, series, rank):
        SimpleAlgebra._check_rank_bounds(series, rank)

        self.series = series
        self.rank = rank
        self._hash = hash((self.series, self.rank))

    @staticmethod
    def _check_rank_bounds(series, rank):
        if series == Series.A and rank < 1:
            raise SimpleAlgebra.IncorrectRank(series, rank, "n >= 1")
        if series == Series.B and rank < 2:
            raise SimpleAlgebra.IncorrectRank(series, rank, "n >= 2")
        if series == Series.C and rank < 2:
            raise SimpleAlgebra.IncorrectRank(series, rank, "n >= 2")
        if series == Series.D and rank < 4:
            raise SimpleAlgebra.IncorrectRank(series, rank, "n >= 4")
        if series == Series.E and (rank < 6 or rank > 8):
            raise SimpleAlgebra.IncorrectRank(series, rank, "6 <= n <= 8")
        if series == Series.F and rank != 4:
            raise SimpleAlgebra.IncorrectRank(series, rank, "n = 4")
        if series == Series.G and rank != 2:
            raise SimpleAlgebra.IncorrectRank(series, rank, "n = 2")

    def __str__(self):
        return "{series}{rank}".format(series=self.series, rank=self.rank)

    __repr__ = __str__

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        # (type before isinstance, which is slow for these ABCs: equality
        # is in the inner loops of the counting)
        if type(other) is SimpleAlgebra:
            return self.series == other.series and self.rank == other.rank
        if isinstance(other, SemisimpleAlgebra):
            # a semisimple algebra of one factor is that factor
            return other == self
        if not isinstance(other, SimpleAlgebra):
            return False
        else:
            return self.series == other.series and self.rank == other.rank

    def __add__(self, other):
        return self._to_semisimple() + other._to_semisimple()

    def _to_semisimple(self):
        return SemisimpleAlgebra([self])

    @functools.lru_cache(maxsize=None)
    def _positive_roots_and_symmetrizer(self):
        """The positive roots, as their coefficients in the simple roots,
        and the symmetrizer d of the Cartan matrix (`d_i = (α_i, α_i) / 2`
        up to a common factor), in exact arithmetic."""
        cartan = self.cartan_matrix
        n = self.rank

        # the alpha_i-string through a root beta goes from beta - p alpha_i
        # to beta + q alpha_i, with p - q = <beta, alpha_i^vee>
        simple = [tuple(int(i == j) for j in range(n)) for i in range(n)]
        roots = list(simple)
        known = set(simple)
        layer = simple
        while layer:
            next_layer = []
            for root in layer:
                for i in range(n):
                    p = 0
                    lower = list(root)
                    lower[i] -= 1
                    while tuple(lower) in known:
                        p += 1
                        lower[i] -= 1
                    pairing = sum(root[j] * cartan[j][i] for j in range(n))
                    if p - pairing > 0:
                        higher = list(root)
                        higher[i] += 1
                        higher = tuple(higher)
                        if higher not in known:
                            known.add(higher)
                            next_layer.append(higher)
                            roots.append(higher)
            layer = next_layer

        symmetrizer = [None] * n
        symmetrizer[0] = fractions.Fraction(1)
        pending = [0]
        while pending:
            j = pending.pop()
            for i in range(n):
                if i != j and cartan[i][j] and symmetrizer[i] is None:
                    symmetrizer[i] = symmetrizer[j] * cartan[i][j] / cartan[j][i]
                    pending.append(i)

        return roots, symmetrizer

    def dimension(self, highest_weight):
        """The dimension of the irrep of a highest weight, by the Weyl
        formula: the product over the positive roots α of
        (λ + ρ, α) / (ρ, α), exactly."""
        roots, symmetrizer = self._positive_roots_and_symmetrizer()
        numerator = denominator = 1
        for root in roots:
            numerator *= sum(
                k * d * (label + 1)
                for k, d, label in zip(root, symmetrizer, highest_weight)
            )
            denominator *= sum(k * d for k, d in zip(root, symmetrizer))
        return int(fractions.Fraction(numerator) / denominator)

    def conjugate_weight(self, highest_weight):
        """The highest weight of the conjugate irrep, -w0(λ): the labels
        permuted by the automorphism of the Dynkin diagram that -w0 is
        (the identity but for A_n, D_n with n odd, and E6)."""
        labels = list(highest_weight)
        if self.series == Series.A:
            labels.reverse()
        elif self.series == Series.D and self.rank % 2:
            labels[-2], labels[-1] = labels[-1], labels[-2]
        elif self.series == Series.E and self.rank == 6:
            # the chain 0-1-2-3-4 reversed, with 5 (attached to 2) fixed
            labels = labels[4::-1] + labels[5:]
        return Weight(labels)

    @property
    def cartan_matrix(self):
        def default_element(i, j):
            return {0: 2, 1: -1}.get(abs(i - j), 0)

        def generic_cartan_matrix(exceptional_elements):
            return [
                [
                    exceptional_elements.get((i, j), default_element(i, j))
                    for j in range(self.rank)
                ]
                for i in range(self.rank)
            ]

        exceptional_elements = {
            Series.A: {},
            Series.B: {(self.rank - 2, self.rank - 1): -2},
            Series.C: {(self.rank - 1, self.rank - 2): -2},
            Series.D: {
                (self.rank - 3, self.rank - 1): -1,
                (self.rank - 1, self.rank - 3): -1,
                (self.rank - 2, self.rank - 1): 0,
                (self.rank - 1, self.rank - 2): 0,
            },
            Series.E: {
                (2, self.rank - 1): -1,
                (self.rank - 1, 2): -1,
                (self.rank - 1, self.rank - 2): 0,
                (self.rank - 2, self.rank - 1): 0,
            },
            Series.F: {(1, 2): -2},
            Series.G: {(0, 1): -3},
        }[self.series]

        return generic_cartan_matrix(exceptional_elements)

    @property
    def simple_roots(self):
        return list(map(Weight, self.cartan_matrix))

    @property
    @functools.lru_cache(maxsize=None)
    def highest_root(self):
        if self.series == Series.A:
            return Weight([1] + [0] * (self.rank - 2) + [1] if self.rank > 1 else [2])

        if self.series == Series.B:
            return Weight([0, 1] + [0] * (self.rank - 2) if self.rank > 2 else [0, 2])

        if self.series == Series.C:
            return Weight([2] + [0] * (self.rank - 1))

        if self.series == Series.D:
            return Weight([0, 1] + [0] * (self.rank - 2))

        if self.series == Series.E:
            if self.rank == 6:
                return Weight([0, 0, 0, 0, 0, 1])
            elif self.rank == 7:
                return Weight([1, 0, 0, 0, 0, 0, 0])
            elif self.rank == 8:
                return Weight([0, 0, 0, 0, 0, 0, 1, 0])

        if self.series == Series.F:
            return Weight([1, 0, 0, 0])

        if self.series == Series.G:
            return Weight([1, 0])

    @property
    @functools.lru_cache(maxsize=None)
    def level_of_simple_roots(self):
        return {
            Series.A: self.rank - 1,
            Series.B: 2 * self.rank - 2,
            Series.C: 2 * self.rank - 2,
            Series.D: 2 * self.rank - 4,
            Series.E: {6: 10, 7: 16, 8: 28}.get(self.rank, None),
            Series.F: 10,
            Series.G: 4,
        }[self.series]

    @property
    @functools.lru_cache(maxsize=None)
    def sum_of_positive_roots(self):
        return Weight([1] * self.rank)

    @property
    @functools.lru_cache(maxsize=None)
    def metric(self):
        if self.series == Series.E and self.rank == 6:
            return [
                [4 / 3, 5 / 3, 6 / 3, 4 / 3, 2 / 3, 3 / 3],
                [5 / 3, 10 / 3, 12 / 3, 8 / 3, 4 / 3, 6 / 3],
                [6 / 3, 12 / 3, 18 / 3, 12 / 3, 6 / 3, 9 / 3],
                [4 / 3, 8 / 3, 12 / 3, 10 / 3, 5 / 3, 6 / 3],
                [2 / 3, 4 / 3, 6 / 3, 5 / 3, 4 / 3, 3 / 3],
                [3 / 3, 6 / 3, 9 / 3, 6 / 3, 3 / 3, 6 / 3],
            ]

        if self.series == Series.E and self.rank == 7:
            return [
                [4 / 2, 6 / 2, 8 / 2, 6 / 2, 4 / 2, 2 / 2, 4 / 2],
                [6 / 2, 12 / 2, 16 / 2, 12 / 2, 8 / 2, 4 / 2, 8 / 2],
                [8 / 2, 16 / 2, 24 / 2, 18 / 2, 12 / 2, 6 / 2, 12 / 2],
                [6 / 2, 12 / 2, 18 / 2, 15 / 2, 10 / 2, 5 / 2, 9 / 2],
                [4 / 2, 8 / 2, 12 / 2, 10 / 2, 8 / 2, 4 / 2, 6 / 2],
                [2 / 2, 4 / 2, 6 / 2, 5 / 2, 4 / 2, 3 / 2, 3 / 2],
                [4 / 2, 8 / 2, 12 / 2, 9 / 2, 6 / 2, 3 / 2, 7 / 2],
            ]

        if self.series == Series.E and self.rank == 8:
            return [
                [4, 7, 10, 8, 6, 4, 2, 5],
                [7, 14, 20, 16, 12, 8, 4, 10],
                [10, 20, 30, 24, 18, 12, 6, 15],
                [8, 16, 24, 20, 15, 10, 5, 12],
                [6, 12, 18, 15, 12, 8, 4, 9],
                [4, 8, 12, 10, 8, 6, 3, 6],
                [2, 4, 6, 5, 4, 3, 2, 3],
                [5, 10, 15, 12, 9, 6, 3, 8],
            ]

        if self.series == Series.F:
            return [[2, 3, 2, 1], [3, 6, 4, 2], [2, 4, 3, 3 / 2], [1, 2, 3 / 2, 1]]

        if self.series == Series.G:
            return [[2, 1], [1, 2 / 3]]

        def build_matrix(element, size):
            return [[element(i, j) for j in range(size)] for i in range(size)]

        n = self.rank

        def element_A(i, j):
            return min(i + 1, j + 1) * (n - max(i, j)) / (n + 1)

        def element_B(i, j):
            if i + 1 == n and j + 1 == n:
                return n / 4
            elif i + 1 == n:
                return (j + 1) / 2
            elif j + 1 == n:
                return (i + 1) / 2
            else:
                return min(i + 1, j + 1)

        def element_C(i, j):
            return min(i + 1, j + 1) / 2

        def element_D(i, j):
            if i + 1 > n - 2 and j + 1 > n - 2:
                return n / 4 if i == j else (n - 2) / 4
            elif i + 1 > n - 2:
                return (j + 1) / 2
            elif j + 1 > n - 2:
                return (i + 1) / 2
            else:
                return min(i + 1, j + 1)

        element = {
            Series.A: element_A,
            Series.B: element_B,
            Series.C: element_C,
            Series.D: element_D,
        }[self.series]

        return build_matrix(element, n)

    @functools.lru_cache(maxsize=None)
    def scalar_product(self, first_weight, second_weight):
        return sum(
            first_component * metric_element * second_component
            for first_component, row in zip(first_weight, self.metric)
            for metric_element, second_component in zip(row, second_weight)
        )

    @functools.lru_cache(maxsize=None)
    def norm_squared(self, weight):
        return self.scalar_product(weight, weight)

    @property
    @functools.lru_cache(maxsize=None)
    def level_vector(self):
        if self.series == Series.A:
            return [(self.rank - i) * (i + 1) for i in range(self.rank)]

        if self.series == Series.B:
            return [(2 * self.rank - i) * (i + 1) for i in range(self.rank - 1)] + [
                int(self.rank * (self.rank + 1) / 2)
            ]

        if self.series == Series.C:
            return [(2 * self.rank - i - 1) * (i + 1) for i in range(self.rank)]

        if self.series == Series.D:
            return [(2 * self.rank - i - 2) * (i + 1) for i in range(self.rank - 2)] + [
                int(self.rank * (self.rank - 1) / 2)
            ] * 2

        if self.series == Series.E:
            return {
                6: [16, 30, 42, 30, 16, 22],
                7: [34, 66, 96, 75, 52, 27, 49],
                8: [92, 182, 270, 220, 168, 114, 58, 136],
            }[self.rank]

        if self.series == Series.F:
            return [22, 42, 30, 16]

        if self.series == Series.G:
            return [10, 6]


class SemisimpleAlgebra(collections.abc.Iterable, Algebra):
    def __init__(self, simple_algebras):
        self.simple_algebras = simple_algebras
        self.rank = sum(simple_algebra.rank for simple_algebra in simple_algebras)
        # a semisimple algebra of one factor is equal to that factor, and
        # hashes like it
        self._hash = (
            hash(self.simple_algebras[0])
            if len(self.simple_algebras) == 1
            else hash(tuple(self.simple_algebras))
        )

    def __str__(self):
        return " + ".join(map(str, self.simple_algebras))

    def __repr__(self):
        if not self.simple_algebras:
            return "SemisimpleAlgebra([])"
        return str(self)

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        if self is other:
            return True
        if type(other) is not SemisimpleAlgebra:
            if isinstance(other, SimpleAlgebra):
                # a semisimple algebra of one factor is that factor
                return len(self.simple_algebras) == 1 and self.simple_algebras[0] == other
            if not isinstance(other, SemisimpleAlgebra):
                return False
        return list(self.simple_algebras) == list(other.simple_algebras)

    def __add__(self, other):
        return SemisimpleAlgebra(
            self.simple_algebras + other._to_semisimple().simple_algebras
        )

    def __iter__(self):
        return iter(self.simple_algebras)

    def __getitem__(self, key):
        if isinstance(key, slice):
            return SemisimpleAlgebra(self.simple_algebras[key])
        else:
            return self.simple_algebras[key]

    @staticmethod
    def from_strings(*strings):
        from basisgen.parsing import parse_simple_factor

        return sum(map(parse_simple_factor, strings), SemisimpleAlgebra([]))

    def _to_semisimple(self):
        return self

    def split_weight(self, weight):
        ranks = [simple_algebra.rank for simple_algebra in self]

        split_weight = []
        for rank in ranks:
            split_weight.append(weight[:rank])
            weight = weight[rank:]

        return split_weight

    def join_weights(self, weights):
        return Weight(itertools.chain.from_iterable(weights))

    def dimension(self, highest_weight):
        """The dimension of the irrep of a highest weight: the product of
        those of its simple factors."""
        out = 1
        for simple_algebra, weight in zip(self, self.split_weight(highest_weight)):
            out *= simple_algebra.dimension(weight)
        return out

    def conjugate_weight(self, highest_weight):
        """The highest weight of the conjugate irrep, factor by factor."""
        return self.join_weights(
            simple_algebra.conjugate_weight(weight)
            for simple_algebra, weight in zip(self, self.split_weight(highest_weight))
        )

    @property
    @functools.lru_cache(maxsize=None)
    def level_vector(self):
        return Weight(
            itertools.chain.from_iterable(
                simple_algebra.level_vector for simple_algebra in self
            )
        )
