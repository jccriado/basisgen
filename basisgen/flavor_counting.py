"""Flavors in the counting of invariants (`EFT.invariants`).

The operators of a class with a field of $n_f$ flavors are a representation
of the flavor group $GL(n_f)$ of that field. The counting gets it from its
weights: the operators in which the first flavor appears $\\kappa_1$ times,
the second $\\kappa_2$ times, ... are those of a theory in which the
flavors are different fields, in the powers $\\kappa_1, \\kappa_2, \\ldots$
Their number $N_\\kappa$ depends only on the partition that the powers make,
so there is one counting for each partition $\\kappa$ of the power of the
field, with at most $n_f$ parts (`vector_partitions`), and not one for each
way of giving flavors to the fields.

The irrep of the Young diagram $\\nu$ has $K_{\\nu\\kappa}$ weights
$\\kappa$ (the Kostka number, `kostka`), so the multiplicities $m_\\nu$ of
the irreps follow from $N_\\kappa = \\sum_\\nu m_\\nu K_{\\nu\\kappa}$
(`shape_multiplicities`). They are the multiplicities that the explicit
operators have for each flavor symmetry (`basisgen.invariants`):

- the number of independent flavor components is
  $\\sum_\\nu m_\\nu \\dim GL(n_f)[\\nu]$, which is also
  $\\sum_\\kappa N_\\kappa$ times the number of weights that are
  reorderings of $\\kappa$ (`n_weights`);
- the number of operators, each with a flavor tensor that holds one
  structure of every symmetry, is at least $\\max_\\nu m_\\nu$
  (`n_operators`).

With several fields with flavors, all of this holds for each of them: the
weights and the shapes are tuples with one partition per field.
"""

import functools
import itertools
import math
from collections import Counter


def vector_partitions(total, max_parts, bound=None):
    """The multisets of non-zero vectors of non-negative integers that add
    up to the vector `total`, with at most `max_parts` vectors: each one a
    tuple of vectors in decreasing order. With one component, the partitions
    of a number; with more, the ways of sharing the powers of the parts of a
    field (the two chiralities of a Dirac fermion) among its flavors."""
    if not any(total):
        yield ()
        return
    if max_parts == 0:
        return
    for vector in itertools.product(*(range(top, -1, -1) for top in total)):
        if not any(vector) or (bound is not None and vector > bound):
            continue
        rest = tuple(top - component for top, component in zip(total, vector))
        for tail in vector_partitions(rest, max_parts - 1, vector):
            yield (vector,) + tail


def weight(vectors):
    """The partition that the sums of the vectors make."""
    return tuple(sorted(map(sum, vectors), reverse=True))


def n_arrangements(vectors):
    """The number of ways of giving the vectors to the flavors 1, 2, ...
    in which the sums of the vectors stay in decreasing order."""
    result = 1
    for size in Counter(map(sum, vectors)).values():
        result *= math.factorial(size)
    for repeated in Counter(vectors).values():
        result //= math.factorial(repeated)
    return result


def n_weights(partition, n_flavors):
    """The number of weights of `n_flavors` flavors that are reorderings of
    the partition."""
    result = math.perm(n_flavors, len(partition))
    for repeated in Counter(partition).values():
        result //= math.factorial(repeated)
    return result


def _without_strip(shape, size):
    """The Young diagrams that `shape` leaves when a horizontal strip of
    `size` boxes is removed from it."""

    def rows(index, left):
        if index == len(shape):
            if not left:
                yield ()
            return
        below = shape[index + 1] if index + 1 < len(shape) else 0
        for removed in range(min(left, shape[index] - below) + 1):
            for tail in rows(index + 1, left - removed):
                yield (shape[index] - removed,) + tail

    for smaller in rows(0, size):
        yield tuple(length for length in smaller if length)


@functools.lru_cache(maxsize=None)
def kostka(shape, content):
    """The Kostka number: how many semistandard tableaux of the Young
    diagram `shape` have `content[i]` entries equal to i, which is the
    dimension of the space of weight `content` in the irrep of the diagram.
    (The entries equal to the largest number make a horizontal strip.)"""
    if not content:
        return int(not shape)
    return sum(
        kostka(smaller, content[:-1]) for smaller in _without_strip(shape, content[-1])
    )


def _invert(counts, axis):
    """`shape_multiplicities` for one of the fields: the partitions in
    position `axis` of the keys go from weights to Young diagrams."""
    by_rest = {}
    for key, count in counts.items():
        rest = key[:axis] + key[axis + 1:]
        by_rest.setdefault(rest, {})[key[axis]] = count
    result = {}
    for rest, weights in by_rest.items():
        multiplicities = {}
        # K is zero unless the shape dominates the weight, so the shapes
        # that count for a weight are before it in this order
        for partition in sorted(weights, reverse=True):
            multiplicity = weights[partition] - sum(
                multiplicities[shape] * kostka(shape, partition)
                for shape in multiplicities
            )
            if multiplicity:
                multiplicities[partition] = multiplicity
                result[rest[:axis] + (partition,) + rest[axis:]] = multiplicity
    return result


def shape_multiplicities(weights):
    """{tuple of Young diagrams: multiplicity of the irrep} of a
    representation of a product of flavor groups, from {tuple of partitions:
    dimension of the space of that weight}. Each tuple has one partition per
    group."""
    result = {key: count for key, count in weights.items() if count}
    for axis in range(len(next(iter(result), ()))):
        result = _invert(result, axis)
    return result


def n_operators(multiplicities):
    """The fewest operators of a class with these multiplicities of the
    flavor symmetries, {tuple of Young diagrams: multiplicity}."""
    return max(multiplicities.values(), default=0)
