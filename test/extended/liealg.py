"""Independent Lie-algebra oracles for the extended tests.

Nothing here uses BasisGen's weight systems, Freudenthal recursion, tensor
products or explicit matrices: only a Cartan matrix (a list of lists) goes
in. The tests compare BasisGen's results with these.

Conventions (BasisGen's): row i of the Cartan matrix is the simple root
alpha_i in the Dynkin basis, A[i][j] = <alpha_i, alpha_j^vee>.
"""

import functools
import itertools
import math
from fractions import Fraction


def _key(cartan):
    return tuple(map(tuple, cartan))


def root_lengths(cartan):
    """Squared lengths of the simple roots, up to a common factor:
    A[i][j] |alpha_j|^2 = A[j][i] |alpha_i|^2."""
    rank = len(cartan)
    lengths = [None] * rank
    lengths[0] = Fraction(1)
    changed = True
    while changed:
        changed = False
        for i in range(rank):
            for j in range(rank):
                if lengths[i] is not None and lengths[j] is None and cartan[i][j] != 0:
                    lengths[j] = lengths[i] * Fraction(cartan[j][i], cartan[i][j])
                    changed = True
    if None in lengths:
        raise ValueError("the Dynkin diagram is not connected")
    return lengths


@functools.lru_cache(maxsize=None)
def _positive_roots(cartan):
    rank = len(cartan)
    simple = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
    roots = set(simple)
    frontier = list(simple)
    while frontier:
        new = []
        for root in frontier:
            for i in range(rank):
                # the alpha_i string through `root`: root - p alpha_i, ...,
                # root + q alpha_i, with p - q = <root, alpha_i^vee>
                p = 0
                lower = list(root)
                while True:
                    lower[i] -= 1
                    if tuple(lower) in roots:
                        p += 1
                    else:
                        break
                pairing = sum(root[j] * cartan[j][i] for j in range(rank))
                if p - pairing > 0:
                    candidate = list(root)
                    candidate[i] += 1
                    candidate = tuple(candidate)
                    if candidate not in roots:
                        roots.add(candidate)
                        new.append(candidate)
        frontier = new
    return frozenset(roots)


def positive_roots(cartan):
    """The positive roots, as tuples of coefficients of the simple roots."""
    return _positive_roots(_key(cartan))


def root_in_dynkin_basis(cartan, root):
    rank = len(cartan)
    return tuple(sum(root[j] * cartan[j][i] for j in range(rank)) for i in range(rank))


def weyl_dimension(cartan, highest_weight):
    """Dimension of the irrep with the given Dynkin labels (Weyl's formula)."""
    lengths = root_lengths(cartan)
    numerator = denominator = Fraction(1)
    for root in positive_roots(cartan):
        numerator *= sum(k * l * (a + 1) for k, l, a in zip(root, lengths, highest_weight))
        denominator *= sum(k * l for k, l in zip(root, lengths))
    out = numerator / denominator
    assert out.denominator == 1
    return int(out)


def highest_root(cartan):
    """The highest root, in the Dynkin basis."""
    top = max(positive_roots(cartan), key=sum)
    return root_in_dynkin_basis(cartan, top)


def coxeter_number(cartan):
    return sum(max(positive_roots(cartan), key=sum)) + 1


def level_vector(cartan):
    """2 <fundamental weight_i, rho^vee>: the number of lowering steps
    from a highest weight a to its lowest weight is sum_i a_i level_i."""
    inverse = inverse_matrix(cartan)
    return [2 * sum(inverse[i][j] for j in range(len(cartan))) for i in range(len(cartan))]


def inverse_matrix(matrix):
    n = len(matrix)
    work = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)]
            for i, row in enumerate(matrix)]
    for column in range(n):
        pivot = next(r for r in range(column, n) if work[r][column] != 0)
        work[column], work[pivot] = work[pivot], work[column]
        scale = work[column][column]
        work[column] = [x / scale for x in work[column]]
        for r in range(n):
            if r != column and work[r][column] != 0:
                factor = work[r][column]
                work[r] = [x - factor * y for x, y in zip(work[r], work[column])]
    return [row[n:] for row in work]


def determinant(matrix):
    n = len(matrix)
    work = [[Fraction(x) for x in row] for row in matrix]
    out = Fraction(1)
    for column in range(n):
        pivot = next((r for r in range(column, n) if work[r][column] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            out = -out
        out *= work[column][column]
        for r in range(column + 1, n):
            factor = work[r][column] / work[column][column]
            work[r] = [x - factor * y for x, y in zip(work[r], work[column])]
    return out


def weight_metric(cartan):
    """The scalar product of fundamental weights, with the long roots of
    squared length 2: G = A^-1 D, D = diag(|alpha_i|^2 / 2)."""
    lengths = root_lengths(cartan)
    scale = 2 / max(lengths)
    inverse = inverse_matrix(cartan)
    rank = len(cartan)
    return [[inverse[i][j] * lengths[j] * scale / 2 for j in range(rank)] for i in range(rank)]


def is_conjugate_pair(cartan, first, second):
    """Whether `second` is the conjugate of the irrep `first`, by the
    diagram automorphism -w_0 (found as the permutation of the nodes that
    maps the level-by-level lowest weight: here simply by the Cartan
    matrix symmetry that -w_0 induces)."""
    return tuple(second) == conjugate_weight(cartan, first)


def conjugate_weight(cartan, weight):
    """Dynkin labels of the conjugate irrep: minus the lowest weight, found
    by reflecting the highest weight to the antidominant chamber."""
    rank = len(cartan)
    current = list(weight)
    while True:
        for i in range(rank):
            if current[i] > 0:
                # simple reflection s_i: w -> w - w_i alpha_i
                k = current[i]
                current = [current[j] - k * cartan[i][j] for j in range(rank)]
                break
        else:
            return tuple(-x for x in current)


def frobenius_schur_from_height(cartan, weight):
    """+1 (real), -1 (pseudoreal) or 0 (complex), from the conjugate weight
    and the parity of <weight, 2 rho^vee>."""
    if conjugate_weight(cartan, weight) != tuple(weight):
        return 0
    height = sum(a * level for a, level in zip(weight, level_vector(cartan)))
    assert height.denominator == 1
    return -1 if int(height) % 2 else 1


def binomial(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def dominant_weights(rank, max_sum):
    """All Dynkin label tuples with sum <= max_sum."""
    for labels in itertools.product(range(max_sum + 1), repeat=rank):
        if sum(labels) <= max_sum:
            yield labels


# Facts about the simple algebras that fix their type, given a valid Cartan
# matrix: (number of positive roots, determinant of the Cartan matrix,
# number of long simple roots).
def expected_invariants(series, rank):
    n = rank
    return {
        "A": (n * (n + 1) // 2, n + 1, n),
        "B": (n * n, 2, n - 1),
        "C": (n * n, 2, 1),
        "D": (n * (n - 1), 4, n),
        "E": ({6: 36, 7: 63, 8: 120}.get(n), {6: 3, 7: 2, 8: 1}.get(n), n),
        "F": (24, 1, 2),
        "G": (6, 1, 1),
    }[series]


# Dimensions of well-known irreps, in BasisGen's labelling of the nodes
# (Slansky's tables): a check of the labelling conventions.
KNOWN_DIMENSIONS = {
    ("SU2", (1,)): 2, ("SU2", (2,)): 3, ("SU2", (7,)): 8,
    ("SU3", (1, 0)): 3, ("SU3", (0, 1)): 3, ("SU3", (2, 0)): 6, ("SU3", (1, 1)): 8,
    ("SU3", (3, 0)): 10, ("SU3", (2, 1)): 15, ("SU3", (4, 0)): 15, ("SU3", (2, 2)): 27,
    ("SU4", (1, 0, 0)): 4, ("SU4", (0, 1, 0)): 6, ("SU4", (2, 0, 0)): 10,
    ("SU4", (1, 0, 1)): 15, ("SU4", (0, 2, 0)): 20, ("SU4", (1, 1, 0)): 20,
    ("SU5", (1, 0, 0, 0)): 5, ("SU5", (0, 1, 0, 0)): 10, ("SU5", (2, 0, 0, 0)): 15,
    ("SU5", (1, 0, 0, 1)): 24, ("SU5", (0, 1, 0, 1)): 45, ("SU5", (0, 0, 2, 0)): 50,
    ("SU5", (0, 1, 1, 0)): 75,
    ("SU6", (0, 0, 1, 0, 0)): 20, ("SU6", (1, 0, 0, 0, 1)): 35,
    ("SO5", (1, 0)): 5, ("SO5", (0, 1)): 4, ("SO5", (0, 2)): 10, ("SO5", (2, 0)): 14,
    ("SO5", (1, 1)): 16,
    ("SO7", (1, 0, 0)): 7, ("SO7", (0, 0, 1)): 8, ("SO7", (0, 1, 0)): 21,
    ("SO7", (2, 0, 0)): 27, ("SO7", (0, 0, 2)): 35, ("SO7", (1, 0, 1)): 48,
    ("SO9", (1, 0, 0, 0)): 9, ("SO9", (0, 0, 0, 1)): 16, ("SO9", (0, 1, 0, 0)): 36,
    ("SO9", (0, 0, 1, 0)): 84,
    ("Sp4", (1, 0)): 4, ("Sp4", (0, 1)): 5, ("Sp4", (2, 0)): 10, ("Sp4", (0, 2)): 14,
    ("Sp4", (1, 1)): 16, ("Sp4", (3, 0)): 20,
    ("Sp6", (1, 0, 0)): 6, ("Sp6", (0, 1, 0)): 14, ("Sp6", (0, 0, 1)): 14,
    ("Sp6", (2, 0, 0)): 21,
    ("Sp8", (1, 0, 0, 0)): 8, ("Sp8", (0, 1, 0, 0)): 27, ("Sp8", (2, 0, 0, 0)): 36,
    ("Sp8", (0, 0, 0, 1)): 42, ("Sp8", (0, 0, 1, 0)): 48,
    ("SO8", (1, 0, 0, 0)): 8, ("SO8", (0, 0, 1, 0)): 8, ("SO8", (0, 0, 0, 1)): 8,
    ("SO8", (0, 1, 0, 0)): 28, ("SO8", (2, 0, 0, 0)): 35, ("SO8", (0, 0, 2, 0)): 35,
    ("SO8", (1, 0, 1, 0)): 56,
    ("SO10", (1, 0, 0, 0, 0)): 10, ("SO10", (0, 0, 0, 0, 1)): 16,
    ("SO10", (0, 0, 0, 1, 0)): 16, ("SO10", (0, 1, 0, 0, 0)): 45,
    ("SO10", (2, 0, 0, 0, 0)): 54, ("SO10", (0, 0, 1, 0, 0)): 120,
    ("SO10", (0, 0, 0, 0, 2)): 126, ("SO10", (1, 0, 0, 0, 1)): 144,
    ("SO10", (0, 0, 0, 1, 1)): 210,
    ("SO12", (1, 0, 0, 0, 0, 0)): 12, ("SO12", (0, 0, 0, 0, 0, 1)): 32,
    ("SO12", (0, 1, 0, 0, 0, 0)): 66,
    ("G2", (0, 1)): 7, ("G2", (1, 0)): 14, ("G2", (0, 2)): 27, ("G2", (1, 1)): 64,
    ("G2", (0, 3)): 77, ("G2", (2, 0)): 77,
    ("F4", (0, 0, 0, 1)): 26, ("F4", (1, 0, 0, 0)): 52, ("F4", (0, 0, 1, 0)): 273,
    ("F4", (0, 0, 0, 2)): 324, ("F4", (0, 1, 0, 0)): 1274,
    ("E6", (1, 0, 0, 0, 0, 0)): 27, ("E6", (0, 0, 0, 0, 1, 0)): 27,
    ("E6", (0, 0, 0, 0, 0, 1)): 78, ("E6", (0, 1, 0, 0, 0, 0)): 351,
    ("E6", (2, 0, 0, 0, 0, 0)): 351, ("E6", (1, 0, 0, 0, 1, 0)): 650,
    ("E7", (0, 0, 0, 0, 0, 1, 0)): 56, ("E7", (1, 0, 0, 0, 0, 0, 0)): 133,
    ("E7", (0, 0, 0, 0, 0, 0, 1)): 912, ("E7", (0, 0, 0, 0, 0, 2, 0)): 1463,
    ("E7", (0, 0, 0, 0, 1, 0, 0)): 1539,
    ("E8", (0, 0, 0, 0, 0, 0, 1, 0)): 248, ("E8", (1, 0, 0, 0, 0, 0, 0, 0)): 3875,
}

# Tensor products, as sorted dimensions of the irreps of the decomposition
# (Slansky; conjugates are not distinguished).
KNOWN_PRODUCTS = [
    ("SU2", (1,), (1,), [1, 3]),
    ("SU2", (2,), (2,), [1, 3, 5]),
    ("SU2", (3,), (2,), [2, 4, 6]),
    ("SU3", (1, 0), (1, 0), [3, 6]),
    ("SU3", (1, 0), (0, 1), [1, 8]),
    ("SU3", (2, 0), (1, 0), [8, 10]),
    ("SU3", (1, 1), (1, 1), [1, 8, 8, 10, 10, 27]),
    ("SU3", (1, 1), (1, 0), [3, 6, 15]),
    ("SU3", (2, 0), (0, 2), [1, 8, 27]),
    ("SU3", (3, 0), (1, 1), [8, 10, 27, 35]),
    ("SU4", (1, 0, 0), (1, 0, 0), [6, 10]),
    ("SU4", (1, 0, 0), (0, 0, 1), [1, 15]),
    ("SU4", (0, 1, 0), (0, 1, 0), [1, 15, 20]),
    ("SU4", (1, 0, 0), (0, 1, 0), [4, 20]),
    ("SU4", (1, 0, 1), (1, 0, 1), [1, 15, 15, 20, 45, 45, 84]),
    ("SU5", (1, 0, 0, 0), (1, 0, 0, 0), [10, 15]),
    ("SU5", (1, 0, 0, 0), (0, 0, 0, 1), [1, 24]),
    ("SU5", (0, 1, 0, 0), (0, 1, 0, 0), [5, 45, 50]),
    ("SU5", (0, 1, 0, 0), (0, 0, 0, 1), [5, 45]),
    ("SU5", (0, 1, 0, 0), (1, 0, 0, 0), [10, 40]),
    ("SU5", (0, 1, 0, 0), (0, 0, 1, 0), [1, 24, 75]),
    ("SU6", (0, 0, 1, 0, 0), (0, 0, 1, 0, 0), [1, 35, 175, 189]),
    ("SO5", (0, 1), (0, 1), [1, 5, 10]),
    ("SO5", (1, 0), (1, 0), [1, 10, 14]),
    ("SO5", (1, 0), (0, 1), [4, 16]),
    ("Sp4", (1, 0), (1, 0), [1, 5, 10]),
    ("Sp4", (0, 1), (0, 1), [1, 10, 14]),
    ("Sp6", (1, 0, 0), (1, 0, 0), [1, 14, 21]),
    ("Sp6", (1, 0, 0), (0, 1, 0), [6, 14, 64]),
    ("SO7", (0, 0, 1), (0, 0, 1), [1, 7, 21, 35]),
    ("SO7", (1, 0, 0), (0, 0, 1), [8, 48]),
    ("SO7", (1, 0, 0), (1, 0, 0), [1, 21, 27]),
    ("SO8", (1, 0, 0, 0), (0, 0, 1, 0), [8, 56]),
    ("SO8", (1, 0, 0, 0), (1, 0, 0, 0), [1, 28, 35]),
    ("SO8", (0, 0, 1, 0), (0, 0, 1, 0), [1, 28, 35]),
    ("SO10", (0, 0, 0, 0, 1), (0, 0, 0, 0, 1), [10, 120, 126]),
    ("SO10", (0, 0, 0, 0, 1), (0, 0, 0, 1, 0), [1, 45, 210]),
    ("SO10", (1, 0, 0, 0, 0), (1, 0, 0, 0, 0), [1, 45, 54]),
    ("SO10", (1, 0, 0, 0, 0), (0, 0, 0, 0, 1), [16, 144]),
    ("G2", (0, 1), (0, 1), [1, 7, 14, 27]),
    ("G2", (0, 1), (1, 0), [7, 27, 64]),
    ("G2", (1, 0), (1, 0), [1, 14, 27, 77, 77]),
    ("F4", (0, 0, 0, 1), (0, 0, 0, 1), [1, 26, 52, 273, 324]),
    ("E6", (1, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), [27, 351, 351]),
    ("E6", (1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0), [1, 78, 650]),
    ("E7", (0, 0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1, 0), [1, 133, 1463, 1539]),
]

# Symmetric and antisymmetric powers: (group, weight, power, 'S' or 'A',
# sorted dimensions).
KNOWN_POWERS = [
    ("SU2", (1,), 2, "S", [3]), ("SU2", (1,), 2, "A", [1]),
    ("SU2", (1,), 5, "S", [6]), ("SU2", (2,), 2, "S", [1, 5]), ("SU2", (2,), 2, "A", [3]),
    ("SU2", (2,), 3, "S", [3, 7]), ("SU2", (2,), 3, "A", [1]),
    ("SU3", (1, 0), 2, "S", [6]), ("SU3", (1, 0), 2, "A", [3]),
    ("SU3", (1, 0), 3, "S", [10]), ("SU3", (1, 0), 3, "A", [1]),
    ("SU3", (1, 1), 2, "S", [1, 8, 27]), ("SU3", (1, 1), 2, "A", [8, 10, 10]),
    ("SU4", (0, 1, 0), 2, "S", [1, 20]), ("SU4", (0, 1, 0), 2, "A", [15]),
    ("SU4", (1, 0, 0), 4, "A", [1]),
    ("SU5", (0, 1, 0, 0), 2, "S", [5, 50]), ("SU5", (0, 1, 0, 0), 2, "A", [45]),
    ("SO5", (0, 1), 2, "A", [1, 5]), ("SO5", (0, 1), 2, "S", [10]),
    ("Sp4", (1, 0), 2, "A", [1, 5]), ("Sp4", (1, 0), 2, "S", [10]),
    ("Sp6", (1, 0, 0), 2, "A", [1, 14]), ("Sp6", (1, 0, 0), 3, "A", [6, 14]),
    ("SO7", (0, 0, 1), 2, "S", [1, 35]), ("SO7", (0, 0, 1), 2, "A", [7, 21]),
    ("SO10", (0, 0, 0, 0, 1), 2, "S", [10, 126]), ("SO10", (0, 0, 0, 0, 1), 2, "A", [120]),
    ("G2", (0, 1), 2, "S", [1, 27]), ("G2", (0, 1), 2, "A", [7, 14]),
    ("G2", (0, 1), 3, "A", [1, 7, 27]), ("G2", (0, 1), 3, "S", [7, 77]),
    ("F4", (0, 0, 0, 1), 2, "S", [1, 26, 324]), ("F4", (0, 0, 0, 1), 2, "A", [52, 273]),
    ("E6", (1, 0, 0, 0, 0, 0), 2, "S", [27, 351]), ("E6", (1, 0, 0, 0, 0, 0), 2, "A", [351]),
]

# Reality of well-known irreps: +1 real, -1 pseudoreal, 0 complex.
KNOWN_REALITY = {
    ("SU2", (1,)): -1, ("SU2", (2,)): 1, ("SU2", (3,)): -1, ("SU2", (4,)): 1,
    ("SU3", (1, 0)): 0, ("SU3", (1, 1)): 1, ("SU3", (2, 0)): 0, ("SU3", (2, 2)): 1,
    ("SU3", (3, 0)): 0,
    ("SU4", (1, 0, 0)): 0, ("SU4", (0, 1, 0)): 1, ("SU4", (1, 0, 1)): 1, ("SU4", (0, 2, 0)): 1,
    ("SU5", (0, 1, 0, 0)): 0, ("SU5", (1, 0, 0, 1)): 1,
    ("SU6", (0, 0, 1, 0, 0)): -1,
    # spinors of SO(N): real for N = 0, 1, 7 mod 8, pseudoreal for
    # N = 3, 4, 5 mod 8, complex for N = 2, 6 mod 8
    ("SO5", (0, 1)): -1, ("SO5", (1, 0)): 1, ("SO5", (0, 2)): 1,
    ("SO7", (0, 0, 1)): 1, ("SO7", (1, 0, 0)): 1,
    ("SO9", (0, 0, 0, 1)): 1,
    ("SO11", (0, 0, 0, 0, 1)): -1,
    ("SO13", (0, 0, 0, 0, 0, 1)): -1,
    ("SO8", (0, 0, 1, 0)): 1, ("SO8", (0, 0, 0, 1)): 1, ("SO8", (1, 0, 0, 0)): 1,
    ("SO10", (0, 0, 0, 0, 1)): 0, ("SO10", (0, 0, 0, 1, 0)): 0, ("SO10", (1, 0, 0, 0, 0)): 1,
    ("SO12", (0, 0, 0, 0, 0, 1)): -1, ("SO12", (0, 0, 0, 0, 1, 0)): -1,
    ("SO14", (0, 0, 0, 0, 0, 0, 1)): 0,
    ("Sp4", (1, 0)): -1, ("Sp4", (0, 1)): 1, ("Sp4", (2, 0)): 1,
    ("Sp6", (1, 0, 0)): -1, ("Sp6", (0, 1, 0)): 1, ("Sp6", (0, 0, 1)): -1,
    ("Sp8", (0, 0, 0, 1)): 1,
    ("G2", (0, 1)): 1, ("G2", (1, 0)): 1,
    ("F4", (0, 0, 0, 1)): 1, ("F4", (1, 0, 0, 0)): 1,
    ("E6", (1, 0, 0, 0, 0, 0)): 0, ("E6", (0, 0, 0, 0, 0, 1)): 1,
    ("E7", (0, 0, 0, 0, 0, 1, 0)): -1, ("E7", (1, 0, 0, 0, 0, 0, 0)): 1,
    ("E8", (0, 0, 0, 0, 0, 0, 1, 0)): 1,
}
