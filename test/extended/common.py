"""Shared helpers of the extended suite: tiers and the lists of algebras
and irreps the tests run over."""

import functools
import itertools

import pytest

from basisgen import algebra as parse_algebra
from basisgen.algebras import Series, SimpleAlgebra
from basisgen.representations import Irrep
from basisgen.weights import Weight

from test.extended import liealg

EXTENDED = pytest.mark.extended


def case(*values, ext=True, id=None, marks=()):
    """A parametrized case: in the default set with `ext=False`, else only
    with --extended."""
    marks = list(marks) + ([EXTENDED] if ext else [])
    return pytest.param(*values, id=id, marks=marks)


def tiered(quick, extended, id_of=str):
    """Cases of the default set followed by the extended ones."""
    seen = set()
    out = []
    for values, ext in [(v, False) for v in quick] + [(v, True) for v in extended]:
        values = values if isinstance(values, tuple) else (values,)
        identifier = id_of(*values)
        if identifier in seen:
            continue
        seen.add(identifier)
        out.append(case(*values, ext=ext, id=identifier))
    return out


# Simple algebras, by their algebra-style names

QUICK_ALGEBRAS = ["A1", "A2", "A3", "B2", "B3", "C2", "C3", "D4", "G2"]
EXTENDED_ALGEBRAS = QUICK_ALGEBRAS + [
    "A4", "A5", "A6", "A7", "A8",
    "B4", "B5", "B6", "B7",
    "C4", "C5", "C6", "C7",
    "D5", "D6", "D7", "D8",
    "E6", "E7", "E8", "F4",
]
ALGEBRAS = tiered(QUICK_ALGEBRAS, EXTENDED_ALGEBRAS)
ALL_ALGEBRAS = tiered(EXTENDED_ALGEBRAS, [])  # for tests cheap enough for the default set

GROUP_NAMES = {
    "A": lambda n: "SU%d" % (n + 1),
    "B": lambda n: "SO%d" % (2 * n + 1),
    "C": lambda n: "Sp%d" % (2 * n),
    "D": lambda n: "SO%d" % (2 * n),
}


@functools.lru_cache(maxsize=None)
def simple(name):
    """SimpleAlgebra of an algebra-style name ('A2') or group name ('SU3')."""
    out = parse_algebra(name)
    assert isinstance(out, SimpleAlgebra), name
    return out


def group_name(name):
    """The group-style name of an algebra-style one ('A2' -> 'SU3'; the
    exceptional algebras keep theirs)."""
    series, rank = name[0], int(name[1:])
    return GROUP_NAMES.get(series, lambda n: name)(rank)


def cartan(name):
    return simple(name).cartan_matrix


def rep(name, labels):
    return Irrep(simple(name), Weight(labels))


def rep_id(name, labels):
    return "%s[%s]" % (name, ",".join(map(str, labels)))


@functools.lru_cache(maxsize=None)
def irreps_up_to(name, max_dimension, max_sum=4):
    """Dynkin labels of the non-trivial irreps of dimension <= max_dimension
    (label sum <= max_sum), sorted by dimension. The dimension grows with
    every label, so the search stops at the first irrep that is too large."""
    matrix = cartan(name)
    rank = len(matrix)
    found = {}
    frontier = [(0,) * rank]
    while frontier:
        new = []
        for labels in frontier:
            for i in range(rank):
                child = labels[:i] + (labels[i] + 1,) + labels[i + 1:]
                if child in found or sum(child) > max_sum:
                    continue
                dimension = liealg.weyl_dimension(matrix, child)
                if dimension <= max_dimension:
                    found[child] = dimension
                    new.append(child)
        frontier = new
    return [labels for _, labels in sorted((d, labels) for labels, d in found.items())]


def irrep_cases(quick_dimension, extended_dimension, quick_algebras=QUICK_ALGEBRAS,
                extended_algebras=EXTENDED_ALGEBRAS, max_sum=4, per_algebra=None):
    """(name, labels) cases: irreps up to `quick_dimension` of the quick
    algebras by default, up to `extended_dimension` of all with --extended.
    `per_algebra` bounds the number of irreps taken from each algebra."""
    def collect(names, dimension):
        out = []
        for name in names:
            labels = irreps_up_to(name, dimension, max_sum)
            if per_algebra is not None:
                labels = labels[:per_algebra]
            out += [(name, labels_) for labels_ in labels]
        return out

    return tiered(
        collect(quick_algebras, quick_dimension),
        collect(extended_algebras, extended_dimension),
        id_of=rep_id,
    )


def dimension(irrep):
    """Dimension of a BasisGen irrep, from its weight system."""
    return sum(count for _, count in irrep.weight_system)


def counter_dimensions(counter):
    """Sorted dimensions of the irreps of an IrrepCounter."""
    return sorted(
        dimension(irrep) for irrep, count in counter.items() for _ in range(count)
    )


def singlets(counter):
    return sum(count for irrep, count in counter.items() if irrep.is_singlet)


def pairs(items):
    return list(itertools.combinations_with_replacement(items, 2))
