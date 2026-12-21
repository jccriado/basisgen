"""Named invariant tensors of SU(N) (delta, epsilon, generators, f, d).

Slot indices are realised concretely: a fundamental index runs over the
standard basis of C^N, an antifundamental one over its dual and an adjoint
one over the generators T^A (generalized Gell-Mann matrices T = lambda/2;
Pauli matrices sigma^I for SU(2)).

Every invariant of fundamental, antifundamental and adjoint indices is a
sum of products of
- lines (T^A1 ... T^Ak)_ij from an antifundamental end i to a fundamental
  end j, with ends at slots or at Levi-Civita tensors,
- Levi-Civita tensors (of one kind only: eps eps-bar = det(delta)), and
- closed loops of adjoint indices, written with delta^AB, f^ABC, d^ABC,
  f/d-pairs X^ABE Y^CDE and, for five or more indices, traces.
Candidates are generated in order of preference and the independent ones
are kept, so a structure is always written in the simplest available form.
Two adjoints on a line are written with a definite symmetry,
f^ABE (T^E)_ij and d^ABE (T^E)_ij ([T^A, T^B] = i f^ABE T^E and the
anticommutator, with delta_ij delta^AB), before the products
(T^A T^B)_ij, which then never get kept: an operator with two identical
adjoint fields on one line then has a flavor symmetry of its own.

For linear algebra, components are also given on matrix units: an adjoint
index takes the values (i, j), standing for the traceless part of E_ij,
sum_A (T^A)_ji T^A / tr(T^A T^A). These components are rational (times i
for an odd number of f's) and sparse, unlike those on the T^A. The value
(N - 1, N - 1) is left out (the traceless parts of the E_ii add up to 0),
so that the remaining values span the adjoint, which is all that rank and
coordinate computations need.
"""

from __future__ import annotations

import dataclasses
import functools
import itertools
import math
from fractions import Fraction

from basisgen.algebras import Series, SimpleAlgebra
from basisgen.irrep_bases import IrrepBasis
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS

FUNDAMENTAL = "F"
ANTIFUNDAMENTAL = "Fbar"
ADJOINT = "A"


def factor_irreps(irrep):
    """Irreps of the simple factors of `irrep`."""
    if isinstance(irrep.algebra, SimpleAlgebra):
        return [irrep]
    return list(irrep.split())


def special_unitary_rank(algebra):
    """N if `algebra` is su(N), else None."""
    if isinstance(algebra, SimpleAlgebra) and algebra.series == Series.A:
        return algebra.rank + 1
    return None


def index_type(irrep, basis):
    """Type of the index of an su(N) irrep in a basis, or None."""
    n = special_unitary_rank(irrep.algebra)
    if n is None:
        return None
    weight = tuple(irrep.highest_weight.components)
    fundamental = (1,) + (0,) * (n - 2)
    antifundamental = (0,) * (n - 2) + (1,)
    adjoint = (2,) if n == 2 else (1,) + (0,) * (n - 3) + (1,)
    dual = basis == IrrepBasis.DUAL
    if weight == adjoint:
        return ADJOINT
    if weight == fundamental:
        return ANTIFUNDAMENTAL if dual else FUNDAMENTAL
    if weight == antifundamental:
        return FUNDAMENTAL if dual else ANTIFUNDAMENTAL
    return None


class SpecialUnitary:
    """Generators and invariant tensors of su(N), as sparse dicts."""

    def __init__(self, n):
        self.n = n
        self.generators = _generators(n)
        self.dimension = len(self.generators)
        self.norm = (self.generators[0] ** 2).trace()

    # Matrix-unit components (see the module docstring)

    @functools.lru_cache(maxsize=None)
    def matrix_units(self):
        """{(i, j): the traceless part of E_ij, as {(x, y): Fraction}}"""
        out = {}
        for i, j in itertools.product(range(self.n), repeat=2):
            out[(i, j)] = {(i, j): Fraction(1)} if i != j else {
                (x, x): int(x == i) - Fraction(1, self.n) for x in range(self.n)
            }
        return out

    @functools.lru_cache(maxsize=None)
    def unit_line(self, k):
        """line(k) on matrix units: {(i, (a, b), ..., j): Fraction}"""
        units = self.matrix_units()
        partial = {(x, x): Fraction(1) for x in range(self.n)}  # (i, ..., y)
        for _ in range(k):
            new = {}
            for key, value in partial.items():
                y = key[-1]
                for unit, matrix in units.items():
                    for z in range(self.n):
                        entry = matrix.get((y, z))
                        if entry:
                            new_key = key[:-1] + (unit, z)
                            new[new_key] = new.get(new_key, 0) + value * entry
            partial = {key: value for key, value in new.items() if value}
        return partial

    @functools.lru_cache(maxsize=None)
    def unit_trace(self, k):
        out = {}
        for key, value in self.unit_line(k).items():
            if key[0] == key[-1]:
                out[key[1:-1]] = out.get(key[1:-1], 0) + value
        return {key: value for key, value in out.items() if value}

    @functools.lru_cache(maxsize=None)
    def _unit_coordinates(self):
        """{A: {(i, j): (T^A)_ji / tr(T^A T^A)}}"""
        return {
            a: {
                (i, j): generator[j, i] / self.norm
                for i, j in itertools.product(range(self.n), repeat=2)
                if generator[j, i] != 0
            }
            for a, generator in enumerate(self.generators)
        }

    def on_matrix_units(self, tensor):
        """An adjoint tensor (all indices adjoint) on matrix units."""
        coordinates = self._unit_coordinates()
        for leg in range(len(next(iter(tensor)))):
            new = {}
            for key, value in tensor.items():
                for unit, entry in coordinates[key[leg]].items():
                    new_key = key[:leg] + (unit,) + key[leg + 1:]
                    new[new_key] = new.get(new_key, 0) + value * entry
            tensor = new
        tensor = {key: sp.expand(value) for key, value in tensor.items()}
        return {key: value for key, value in tensor.items() if value != 0}

    def raise_index(self, tensor, leg):
        """Contracting an adjoint index on matrix units takes the metric
        tr(T^A T^A) delta_{(i, j), (j, i)}: applied to `tensor` at `leg`."""
        norm = _fraction(self.norm)
        return {
            key[:leg] + (key[leg][::-1],) + key[leg + 1:]: norm * value
            for key, value in tensor.items()
        }

    @functools.lru_cache(maxsize=None)
    def line(self, k):
        """{(i, A1, ..., Ak, j): (T^A1 ... T^Ak)_ij}"""
        out = {}
        for adjoints in itertools.product(range(self.dimension), repeat=k):
            matrix = sp.eye(self.n)
            for a in adjoints:
                matrix = matrix * self.generators[a]
            for i, j in itertools.product(range(self.n), repeat=2):
                value = sp.expand(matrix[i, j])
                if value != 0:
                    out[(i,) + adjoints + (j,)] = value
        return out

    @functools.lru_cache(maxsize=None)
    def epsilon(self):
        return levi_civita(self.n)

    @functools.lru_cache(maxsize=None)
    def delta(self):
        return {(a, a): sp.S.One for a in range(self.dimension)}

    @functools.lru_cache(maxsize=None)
    def structure_constants(self):
        """f^ABC, with [T^A, T^B] = i f^ABC T^C (eps^IJK for SU(2))."""
        if self.n == 2:
            return levi_civita(3)
        return self._trace_coefficients((1, -1, -sp.I))

    @functools.lru_cache(maxsize=None)
    def symmetric_constants(self):
        """d^ABC, with {T^A, T^B} = delta^AB / N + d^ABC T^C."""
        return self._trace_coefficients((1, 1, 1))

    def _trace_coefficients(self, product):
        """{(a, b, c): tr(product(T^a, T^b) T^c) / tr(T^a T^a)}, with
        `product` given as (x y coefficient, y x coefficient, factor)."""
        direct, reverse, factor = product
        field = RADICALS
        sparse = [
            {key: field.from_sympy(value) for key, value in generator.todok().items() if value != 0}
            for generator in self.generators
        ]
        by_row = []
        for entries in sparse:
            rows = {}
            for (i, j), value in entries.items():
                rows.setdefault(i, []).append((j, value))
            by_row.append(rows)
        scale = field.from_sympy(sp.sympify(factor)) / field.from_sympy(self.norm)

        def multiply(a, b, coefficient, out):
            for (i, k), x in sparse[a].items():
                for j, y in by_row[b].get(k, ()):
                    out[(i, j)] = out.get((i, j), field.zero) + coefficient * x * y

        out = {}
        for a in range(self.dimension):
            for b in range(self.dimension):
                matrix = {}
                multiply(a, b, direct, matrix)
                multiply(b, a, reverse, matrix)
                matrix = {key: value for key, value in matrix.items() if value}
                for c in range(self.dimension):
                    value = field.zero
                    for (j, i), entry in sparse[c].items():
                        other = matrix.get((i, j))
                        if other is not None:
                            value = value + other * entry
                    if value:
                        out[(a, b, c)] = field.to_sympy(value * scale)
        return out

    @functools.lru_cache(maxsize=None)
    def trace(self, k):
        out = {}
        for adjoints in itertools.product(range(self.dimension), repeat=k):
            matrix = sp.eye(self.n)
            for a in adjoints:
                matrix = matrix * self.generators[a]
            value = sp.expand(matrix.trace())
            if value != 0:
                out[adjoints] = value
        return out


@functools.lru_cache(maxsize=None)
def special_unitary(n):
    return SpecialUnitary(n)


def _generators(n):
    """Generalized Gell-Mann matrices / 2 (Pauli matrices for N = 2)."""

    def unit(i, j):
        matrix = sp.zeros(n, n)
        matrix[i, j] = 1
        return matrix

    out = []
    for k in range(1, n):
        for j in range(k):
            out.append(unit(j, k) + unit(k, j))
            out.append(-sp.I * unit(j, k) + sp.I * unit(k, j))
        diagonal = sum((unit(j, j) for j in range(k)), sp.zeros(n, n)) - k * unit(k, k)
        out.append(sp.sqrt(sp.Rational(2, k * (k + 1))) * diagonal)
    scale = 1 if n == 2 else sp.Rational(1, 2)
    return [scale * matrix for matrix in out]


def levi_civita(n):
    out = {}
    for permutation in itertools.permutations(range(n)):
        inversions = sum(
            1 for i, j in itertools.combinations(range(n), 2)
            if permutation[i] > permutation[j]
        )
        out[permutation] = sp.S.NegativeOne ** inversions
    return out


# Named tensors


@dataclasses.dataclass(frozen=True)
class Primitive:
    """A primitive invariant tensor with labelled indices.

    Labels are ("s", position) for slot indices, ("i", n) for internal ones.
    Kinds: "line" (indices: antifundamental end, adjoints..., fundamental
    end), "eps" (lower, contracting fundamentals), "epsbar", "delta"
    (adjoint), "f", "d", "trace".
    """

    kind: str
    indices: tuple


@dataclasses.dataclass(frozen=True)
class NamedTensor:
    n: int
    primitives: tuple

    def components(self, slot_kinds, matrix_units=False):
        """{tuple of slot indices (by position order): value}, with the
        adjoint indices on the T^A or, with `matrix_units`, on matrix
        units."""
        group = special_unitary(self.n)
        positions = sorted(slot_kinds)
        open_labels = [("s", position) for position in positions]
        if not matrix_units:
            tensors = [(_primitive_tensor(group, p), p.indices) for p in self.primitives]
            return contract(tensors, open_labels)

        return sympy_components(*self.unit_components(slot_kinds))

    def unit_components(self, slot_kinds):
        """Components on matrix units, as (phase, {key: Fraction}): the
        phase is 1 or i (from the f's)."""
        group = special_unitary(self.n)
        positions = sorted(slot_kinds)
        tensors = []
        contracted = set()
        phase = sp.S.One
        scale = Fraction(1)
        for primitive in self.primitives:
            factor, tensor = _unit_primitive_tensor(group, primitive)
            phase *= factor
            for leg in _adjoint_legs(primitive):
                label = primitive.indices[leg]
                if label in contracted:
                    tensor = group.raise_index(tensor, leg)
                elif label[0] == "i":
                    contracted.add(label)
            # integers over a common denominator: much faster to contract
            denominator = math.lcm(*(value.denominator for value in tensor.values()))
            scale /= denominator
            tensor = {
                key: value.numerator * (denominator // value.denominator)
                for key, value in tensor.items()
            }
            tensors.append((tensor, primitive.indices))
        components = _contract(tensors, [("s", position) for position in positions], 1)
        dropped = (self.n - 1, self.n - 1)
        adjoints = [k for k, p in enumerate(positions) if slot_kinds[p] == ADJOINT]
        components = {
            key: value * scale for key, value in components.items()
            if value and all(key[k] != dropped for k in adjoints)
        }
        if phase in (-1, -sp.I):
            phase = -phase
            components = {key: -value for key, value in components.items()}
        return phase, components


def sympy_components(phase, components):
    """The components (phase, {key: Fraction}) as {key: sympy number}."""
    return {
        key: phase * sp.Rational(value.numerator, value.denominator)
        for key, value in components.items()
    }


def zero_weight_keys(n, slot_kinds):
    """The keys of components on matrix units (by position order) with
    zero total weight, which contain those of every invariant."""
    def weight(*terms):
        out = [0] * n
        for x, sign in terms:
            out[x] += sign
        return tuple(out)

    values = {
        FUNDAMENTAL: [(x, weight((x, 1))) for x in range(n)],
        ANTIFUNDAMENTAL: [(x, weight((x, -1))) for x in range(n)],
        ADJOINT: [
            ((i, j), weight((i, 1), (j, -1)))
            for i in range(n) for j in range(n) if (i, j) != (n - 1, n - 1)
        ],
    }
    partial = {(): weight()}
    for position in sorted(slot_kinds):
        partial = {
            key + (value,): tuple(a + b for a, b in zip(total, w))
            for key, total in partial.items()
            for value, w in values[slot_kinds[position]]
        }
    return [key for key, total in partial.items() if len(set(total)) == 1]


def _adjoint_legs(primitive):
    if primitive.kind == "line":
        return range(1, len(primitive.indices) - 1)
    if primitive.kind in ("eps", "epsbar"):
        return range(0)
    return range(len(primitive.indices))


def _unit_primitive_tensor(group, primitive):
    """(phase, {key: Fraction}) of a primitive on matrix units."""
    kind = primitive.kind
    if kind == "line":
        return sp.S.One, group.unit_line(len(primitive.indices) - 2)
    if kind == "trace":
        return sp.S.One, group.unit_trace(len(primitive.indices))
    return _unit_tensor(group.n, "eps" if kind == "epsbar" else kind)


@functools.lru_cache(maxsize=None)
def _unit_tensor(n, kind):
    group = special_unitary(n)
    tensor = _primitive_tensor(group, Primitive(kind, ()))
    if kind != "eps":
        tensor = group.on_matrix_units(tensor)
    phase = sp.I if any(sp.im(value) != 0 for value in tensor.values()) else sp.S.One
    return phase, {key: _fraction(value / phase) for key, value in tensor.items()}


def _fraction(value):
    value = sp.Rational(value)
    return Fraction(int(value.p), int(value.q))


def _primitive_tensor(group, primitive):
    kind = primitive.kind
    if kind == "line":
        return group.line(len(primitive.indices) - 2)
    if kind in ("eps", "epsbar"):
        return group.epsilon()
    if kind == "delta":
        return group.delta()
    if kind == "f":
        return group.structure_constants()
    if kind == "d":
        return group.symmetric_constants()
    if kind == "trace":
        return group.trace(len(primitive.indices))
    raise ValueError(kind)


def contract(tensors, open_labels):
    """Sparse contraction of [(tensor dict, labels)] over repeated labels."""
    out = _contract(tensors, open_labels, sp.S.One)
    out = {key: sp.expand(value) for key, value in out.items()}
    return {key: value for key, value in out.items() if value != 0}


def _contract(tensors, open_labels, one):
    """`contract`, for any numbers, without simplification."""
    partial = {(): one}
    assigned = []
    for step, (tensor, labels) in enumerate(tensors):
        positions = {label: n for n, label in enumerate(assigned)}
        known = [(leg, positions[label]) for leg, label in enumerate(labels) if label in positions]
        new_labels = [label for label in dict.fromkeys(labels) if label not in positions]
        first = {label: labels.index(label) for label in new_labels}
        repeated = [
            (leg, first[label]) for leg, label in enumerate(labels)
            if label in first and first[label] != leg
        ]
        # entries by the values of their already assigned labels
        entries = {}
        for indices, entry in tensor.items():
            if any(indices[leg] != indices[other] for leg, other in repeated):
                continue
            entries.setdefault(tuple(indices[leg] for leg, _ in known), []).append(
                (tuple(indices[first[label]] for label in new_labels), entry)
            )
        new_partial = {}
        for key, value in partial.items():
            for new, entry in entries.get(tuple(key[n] for _, n in known), ()):
                new_key = key + new
                new_partial[new_key] = new_partial.get(new_key, 0) + value * entry
        assigned += new_labels
        partial = new_partial
        # the labels that are in no later tensor are summed over now (the
        # keys stay in the order of their first appearance, and those with
        # a vanishing sum are kept, so that the order of the result does
        # not depend on when the sums are done)
        needed = set(open_labels).union(*(later for _, later in tensors[step + 1:]))
        kept = [n for n, label in enumerate(assigned) if label in needed]
        if len(kept) < len(assigned):
            summed = {}
            for key, value in partial.items():
                short = tuple(key[n] for n in kept)
                summed[short] = summed.get(short, 0) + value
            partial = summed
            assigned = [assigned[n] for n in kept]

    out = {}
    order = [assigned.index(label) for label in open_labels]
    for key, value in partial.items():
        open_key = tuple(key[n] for n in order)
        out[open_key] = out.get(open_key, 0) + value
    return out


# Candidate generation


def _internal_labels():
    return (("i", n) for n in itertools.count())


def _distributions(elements, n_lines):
    """All ways to place `elements` as ordered sequences on `n_lines` lines."""
    if n_lines == 0:
        if not elements:
            yield ()
        return
    out = [((),) * n_lines]
    for element in elements:
        out = [
            lines[:line] + (lines[line][:at] + (element,) + lines[line][at:],) + lines[line + 1:]
            for lines in out
            for line in range(n_lines)
            for at in reversed(range(len(lines[line]) + 1))
        ]
    yield from out


def _set_partitions(elements):
    if not elements:
        yield []
        return
    first, rest = elements[0], elements[1:]
    for partition in _set_partitions(rest):
        yield [[first]] + partition
        for n in range(len(partition)):
            yield partition[:n] + [[first] + partition[n]] + partition[n + 1:]


def _adjoint_blocks(labels, n, internal):
    """Lists of (primitives, cost) writing an invariant of adjoint labels."""
    has_d = n > 2
    out = []
    partitions = sorted(
        _set_partitions(list(labels)), key=lambda p: sorted(map(sorted, p))
    )
    for partition in partitions:
        if any(len(block) < 2 for block in partition):
            continue
        options = []
        for block in partition:
            block_options = []
            if len(block) == 2:
                block_options.append(([Primitive("delta", tuple(block))], 0))
            elif len(block) == 3:
                block_options.append(([Primitive("f", tuple(block))], 1))
                if has_d:
                    block_options.append(([Primitive("d", tuple(block))], 2))
            elif len(block) == 4:
                a, b, c, d = block
                for left, right in [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]:
                    for x, y in itertools.product("fd" if has_d else "f", repeat=2):
                        e = next(internal)
                        cost = 3 + (x == "d") + (y == "d")
                        block_options.append(
                            ([Primitive(x, left + (e,)), Primitive(y, right + (e,))], cost)
                        )
            else:
                first, rest = block[0], block[1:]
                for order in itertools.permutations(rest):
                    block_options.append(
                        ([Primitive("trace", (first,) + order)], 10 + len(block))
                    )
            options.append(block_options)
        for choice in itertools.product(*options):
            primitives = [p for prims, _ in choice for p in prims]
            out.append((primitives, sum(cost for _, cost in choice)))
    return out


def candidates(n, slot_kinds):
    """Candidate named tensors for slots {position: index type}, in order
    of preference (the list of `iter_candidates`)."""
    return list(iter_candidates(n, slot_kinds))


def iter_candidates(n, slot_kinds):
    """The candidate named tensors of `candidates`, in the same order,
    made as they are needed: the candidates whose fundamental ends cross k
    times come before those that cross more, so they are made k by k (all
    the orders of m ends, m! of them, are made only if the candidates of
    fewer crossings are not enough)."""
    positions = sorted(slot_kinds)
    fundamentals = [p for p in positions if slot_kinds[p] == FUNDAMENTAL]
    antifundamentals = [p for p in positions if slot_kinds[p] == ANTIFUNDAMENTAL]
    adjoints = [("s", p) for p in positions if slot_kinds[p] == ADJOINT]

    difference = len(fundamentals) - len(antifundamentals)
    if difference % n:
        return

    internal = _internal_labels()
    epsilons = []
    f_ends = [("s", p) for p in fundamentals]
    fbar_ends = [("s", p) for p in antifundamentals]
    for _ in range(abs(difference) // n):
        legs = tuple(next(internal) for _ in range(n))
        if difference > 0:
            epsilons.append(Primitive("eps", legs))
            fbar_ends += legs
        else:
            epsilons.append(Primitive("epsbar", legs))
            f_ends += legs

    choices = []
    for size in range(len(adjoints) + 1):
        for on_lines in itertools.combinations(adjoints, size):
            in_loops = [a for a in adjoints if a not in on_lines]
            choices.append((size, on_lines, in_loops, _adjoint_blocks(in_loops, n, internal)))

    for crossing, orders in _orders_by_crossing(f_ends):
        out = []
        for size, on_lines, in_loops, loop_options in choices:
            for f_order in orders:
                for distribution in _distributions(list(on_lines), len(fbar_ends)):
                    lines = [
                        Primitive("line", (start,) + inserted + (end,))
                        for start, inserted, end in zip(fbar_ends, distribution, f_order)
                    ]
                    for loops, loop_cost in loop_options:
                        out.append(
                            ((crossing, size, loop_cost), epsilons + lines + loops)
                        )
                    if not on_lines and not in_loops:
                        # T^E x T^E between two lines joining slots (octet
                        # currents)
                        slot_lines = [
                            k for k, line in enumerate(lines)
                            if line.indices[0][0] == "s" and line.indices[-1][0] == "s"
                        ]
                        for first, second in itertools.combinations(slot_lines, 2):
                            e = next(internal)
                            paired = list(lines)
                            for line, (start, end) in [
                                (first, (fbar_ends[first], f_order[first])),
                                (second, (fbar_ends[second], f_order[second])),
                            ]:
                                paired[line] = Primitive("line", (start, e, end))
                            out.append(((crossing, 1, 0), epsilons + paired))

        # (the commutators of a candidate have its crossings)
        out += _commutator_lines(out, n, internal)
        out.sort(key=lambda item: item[0])
        for _, primitives in out:
            yield NamedTensor(n, tuple(primitives))


def _commutator_lines(out, n, internal):
    """The candidates of `out` with a line (T^A T^B)_ij of two slot
    adjoints written as f^ABE (T^E)_ij or d^ABE (T^E)_ij instead: one
    adjoint fewer on lines, a loop cost of 1 (f) or 2 (d). Both orders of
    A, B give the same tensors (up to sign), listed once."""
    extra, seen = [], set()
    for (crossing, size, loop_cost), primitives in out:
        for k, line in enumerate(primitives):
            if line.kind != "line" or len(line.indices) != 4:
                continue
            start, a, b, end = line.indices
            if a[0] != "s" or b[0] != "s":
                continue
            pair = tuple(sorted((a, b)))
            rest = tuple(primitives[:k]) + tuple(primitives[k + 1:])
            for kind, cost in (("f", 1), ("d", 2)) if n > 2 else (("f", 1),):
                key = (kind, start, end, pair, rest)
                if key in seen:
                    continue
                seen.add(key)
                e = next(internal)
                replaced = list(primitives)
                replaced[k] = Primitive("line", (start, e, end))
                extra.append((
                    (crossing, size - 1, loop_cost + cost),
                    replaced + [Primitive(kind, pair + (e,))],
                ))
    return extra


def _orders_by_crossing(f_ends):
    """(k, the orders of the fundamental ends that move exactly k of them
    from their reference (position) order), for k = 0, 1, ...; each list in
    the order of `itertools.permutations`."""
    count = len(f_ends)
    for k in range(count + 1):
        level = []
        for moved in itertools.combinations(range(count), k):
            for image in itertools.permutations(moved):
                if any(a == b for a, b in zip(moved, image)):
                    continue
                order = list(range(count))
                for a, b in zip(moved, image):
                    order[a] = b
                level.append(tuple(order))
        level.sort()
        yield k, [tuple(f_ends[i] for i in order) for order in level]
