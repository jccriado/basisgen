"""Full contractions of groups of vector indices with the metric.

Each index group is totally symmetric or totally antisymmetric. A full
contraction is a perfect matching of all indices. Under permutations
within the groups, two matchings are equivalent iff they have the same
*contraction counts*: the number of metrics joining each pair of groups
(including a group with itself). So a contraction is identified by its
counts, and one fixed matching per counts is its canonical representative.

A contraction vanishes iff its stabilizer contains an odd permutation,
which happens iff it contracts two indices of the same antisymmetric group,
or contracts two indices of an antisymmetric group with two indices of a
symmetric group. Both are identities in any number of dimensions.
"""

import dataclasses
import functools


@dataclasses.dataclass(frozen=True)
class IndexGroup:
    key: tuple
    size: int
    antisymmetric: bool


def is_vanishing(groups, counts):
    for (i, j), count in counts.items():
        if i == j and groups[i].antisymmetric and count > 0:
            return True
        if groups[i].antisymmetric != groups[j].antisymmetric and count > 1:
            return True
    return False


def contraction_counts(groups):
    """All non-vanishing counts {(i, j): n} (i <= j, n > 0) for `groups`."""
    signature = tuple((group.size, group.antisymmetric) for group in groups)
    return [dict(counts) for counts in _contraction_counts(signature)]


@functools.lru_cache(maxsize=None)
def _contraction_counts(signature):
    """The counts for groups of these (size, antisymmetric), as tuples of
    ((i, j), n): they depend on nothing else."""
    groups = [IndexGroup(None, size, antisymmetric) for size, antisymmetric in signature]
    n_groups = len(groups)
    pairs = [(i, j) for i in range(n_groups) for j in range(i, n_groups)]
    remaining = [group.size for group in groups]
    if sum(remaining) % 2:
        return []

    out = []
    current = {}

    def max_count(i, j):
        if i == j:
            return 0 if groups[i].antisymmetric else remaining[i] // 2
        bound = min(remaining[i], remaining[j])
        if groups[i].antisymmetric != groups[j].antisymmetric:
            bound = min(bound, 1)
        return bound

    def recurse(pair_index):
        if pair_index == len(pairs):
            if not any(remaining):
                out.append(tuple(current.items()))
            return

        i, j = pairs[pair_index]
        # Before leaving row i, all its indices must have been used.
        is_last_of_row = j == n_groups - 1
        degree = 2 if i == j else 1

        for count in range(max_count(i, j), -1, -1):
            if is_last_of_row and remaining[i] - degree * count != 0:
                continue
            remaining[i] -= count
            remaining[j] -= count
            if count:
                current[(i, j)] = count
            recurse(pair_index + 1)
            current.pop((i, j), None)
            remaining[i] += count
            remaining[j] += count

    recurse(0)
    return tuple(out)


def _regions(counts):
    """Start of the block of indices of group i assigned to partner j.

    Indices of each group are laid out by increasing partner group, the
    group itself included (two ends per self-contraction). Only for the
    pairs of groups that are contracted.
    """
    partners = {}
    for (i, j), count in counts.items():
        if i == j:
            partners.setdefault(i, []).append((i, 2 * count))
        else:
            partners.setdefault(i, []).append((j, count))
            partners.setdefault(j, []).append((i, count))
    starts = {}
    for i, blocks in partners.items():
        position = 0
        for j, size in sorted(blocks):
            starts[(i, j)] = position
            position += size
    return starts


def canonical_matching(groups, counts):
    """Matching of the canonical representative: pairs ((i, a), (j, b))."""
    return list(sorted_matching(tuple(sorted(counts.items()))))


@functools.lru_cache(maxsize=None)
def sorted_matching(counts):
    """The canonical matching, as a tuple, for the sorted items of the
    counts (it depends on nothing else)."""
    starts = _regions(dict(counts))
    out = []
    for (i, j), count in counts:
        for k in range(count):
            if i == j:
                start = starts[(i, i)]
                out.append(((i, start + 2 * k), (i, start + 2 * k + 1)))
            else:
                out.append(((i, starts[(i, j)] + k), (j, starts[(j, i)] + k)))
    return tuple(out)


def permutation_sign(permutation):
    """Sign of a permutation given as a list of images of 0, 1, ..."""
    sign = 1
    seen = [False] * len(permutation)
    for start in range(len(permutation)):
        if seen[start]:
            continue
        length = 0
        current = start
        while not seen[current]:
            seen[current] = True
            current = permutation[current]
            length += 1
        if length % 2 == 0:
            sign = -sign
    return sign


def canonicalize(groups, matching):
    """Counts of `matching` and its sign relative to the canonical one.

    The sign is 0 if the contraction vanishes by (anti)symmetry.
    """
    counts = {}
    for (i, _), (j, _) in matching:
        pair = (min(i, j), max(i, j))
        counts[pair] = counts.get(pair, 0) + 1

    if is_vanishing(groups, counts):
        return counts, 0

    starts = _regions(counts)
    images = [[None] * group.size for group in groups]
    edges = {}
    for (i, a), (j, b) in matching:
        if (i, a) > (j, b):
            (i, a), (j, b) = (j, b), (i, a)
        edges.setdefault((i, j), []).append((a, b))

    for (i, j), pair_edges in edges.items():
        for k, (a, b) in enumerate(sorted(pair_edges)):
            if i == j:
                images[i][a] = starts[(i, i)] + 2 * k
                images[i][b] = starts[(i, i)] + 2 * k + 1
            else:
                images[i][a] = starts[(i, j)] + k
                images[j][b] = starts[(j, i)] + k

    sign = 1
    for group, permutation in zip(groups, images):
        if group.antisymmetric:
            sign *= permutation_sign(permutation)

    return counts, sign
