"""One coefficient per Lorentz x gauge invariant (format 0.2).

The statistics reduction (`statistics_reduction`, `ibp`) gives, for each
Young shape lambda of the flavor indices of identical fields (one shape per
group of identical positions), the space W_lambda = e_lambda V / e_lambda R
(V: Lorentz x gauge structures with distinguishable positions, R: the
relations, total derivatives and Bianchi identities, or none). Its
dimension m_lambda is the number of operators with flavor symmetry lambda.

An *invariant* is a basis vector v of V (a structure: one column) kept in a
set of shapes S_v: the operator

    C . O_v = sum_flavors C_f O_v[f],   C = P_S C,  P_S = sum_{lambda in S_v} P_lambda,

with P_lambda = e_lambda / (product of hook lengths) the Young projector of
the row-reading tableau, acting on flavor tensors by the place action
(g.C)_{j_1...j_k} = C_{j_g(1)...j_g(k)}. Its parameters are those of the
(v, lambda) operators for lambda in S_v, so grouping by invariants keeps
the parameter count (`n_flavor_components` = sum of the dimensions of the
GL(n_f) irreps).

(On structures, P_lambda acts through `structure_symmetrizer`, the inverse
permutations: (P_lambda C) . O_v = C . O_{P^_lambda v}.)

`complete`: a general flavor tensor X gives the same operator as its
projection, X . O_v = (P_S X) . O_v modulo the relations, so a reader may
write X . O_v. In terms of V/R: the vector (1 - P^_S) v has no component in
any shape with flavors, i.e. Pi (1 - P^_S) v lies in R, Pi the sum of the
central idempotents of the shapes with at most n_f rows (`is_complete`).
When every shape is one row or one column (two identical
fields, or one flavor), P_lambda is the isotypic projector and this is
S_v = N_v, the shapes in which e_lambda v is not in e_lambda R. With mixed
shapes it is stronger: [2, 1] appears twice in the regular representation
of S_3, and a vector may be non-zero in both copies (two parameters per
flavor component with a general X) or in a copy other than the one
P_[2,1] projects on.

The joint choice (`joint_choice`) goes through the columns in the
reduction's preference order, twice: first it takes the invariants that are
complete and independent, in every shape where they are non-zero, of the
ones taken before (kept in all those shapes); then it fills the remaining
dimensions of each W_lambda with incomplete ones (kept in the shapes where
they are independent). When every invariant is complete in the first pass,
the kept columns of each shape are those of the per-shape reduction.

**The fewest operators.** An invariant fills one dimension of each W_lambda
it is kept in, so a class has at least max_lambda m_lambda operators
(`lower_bound`), and the two passes may take more: a structure that
vanishes in a shape, taken first, leaves that shape to another one (in
`Q^3 l` of the SMEFT, the structure with the two quarks of a bilinear
contracted in SU(2) has no antisymmetric part, and the next one is kept
only in it; one structure with the three symmetries does, as in the Warsaw
basis). When the two passes give more than the bound, they are made again
with the structures that are non-zero in more shapes first
(`most_shapes_first`), and that choice replaces the first one if it has
fewer operators. With one shape (one flavor, or no identical fields with
flavors) nothing changes.

The bound is not always reached: the structures are the columns of V, and
there may be too few that are non-zero in several shapes (in d dimensions,
`u^2 d e` at dimension six has 10 operators, and no 9 structures span its
shapes, of multiplicities 7 and 8).

The operators of a class are listed with those kept in more shapes first,
and in the preference order among them (`in_order`). The 4D bases take the
operators in their order, each in the shapes where it is independent of
those before it (`four_dimensions`), so that the operators that carry
several flavor symmetries are the ones that stay: on shell, the SMEFT has
as many operators as the bases of the literature, also with flavors (84 at
dimension six, the Warsaw basis with the conjugates, and 36 at dimension
seven).
"""

import dataclasses
import functools
import itertools
import math

from basisgen.coefficients import sparse_columns
from basisgen.statistics_reduction import (
    group_permutation,
    is_factored,
    structure_symmetrizer,
    symmetrizer_factors,
)


def hook_product(shape):
    """Product of the hook lengths of a Young diagram (e e = hooks e)."""
    if not shape:
        return 1
    conjugate = [sum(1 for length in shape if length > j) for j in range(shape[0])]
    return math.prod(
        (shape[i] - j - 1) + (conjugate[j] - i - 1) + 1
        for i in range(len(shape)) for j in range(shape[i])
    )


def is_row_or_column(shape):
    return len(shape) <= 1 or all(length == 1 for length in shape)


def shape_text(shape):
    shape = list(shape)
    if len(shape) == 1:
        return "sym"
    if all(length == 1 for length in shape):
        return "antisym"
    return "Young{}".format(shape)


def symmetry_text(labels, shapes, complete=True):
    """Text of a coefficient's flavor symmetry: `labels`, the flavor labels
    of each group of identical slots (with flavors); `shapes`, the kept
    shape tuples (one shape per group). E.g. "p r s: sym + Young[2, 1]",
    "(p r: sym, s t: sym) + (p r: antisym, s t: antisym)"; ", incomplete"
    when a general coefficient is not exact (`Invariant.complete`)."""
    if not labels:
        return ""
    if len(labels) == 1:
        text = "{}: {}".format(
            " ".join(labels[0]), " + ".join(shape_text(kept[0]) for kept in shapes)
        )
    else:
        parts = [
            ", ".join(
                "{}: {}".format(" ".join(group), shape_text(shape))
                for group, shape in zip(labels, kept)
            )
            for kept in shapes
        ]
        text = parts[0] if len(parts) == 1 else " + ".join("(" + p + ")" for p in parts)
    return text + ("" if complete else ", incomplete")


def _eliminate(target, row, factor, domain):
    """target -= factor * row, for sparse vectors {index: value}."""
    if not factor:
        return
    for i, value in row.items():
        new = target.get(i, domain.zero) - factor * value
        if new:
            target[i] = new
        else:
            target.pop(i, None)


class Echelon:
    """The span of sparse vectors {index: domain element}, in reduced row
    echelon form (each row 1 at its pivot, 0 at the other pivots), built
    incrementally."""

    def __init__(self, domain, rows=None):
        self.domain = domain
        self.rows = rows or {}

    def __len__(self):
        return len(self.rows)

    def copy(self):
        return Echelon(self.domain, {p: dict(row) for p, row in self.rows.items()})

    def reduce(self, vector):
        """The vector minus its component in the span (a new dict)."""
        out = dict(vector)
        rows = self.rows
        # the rows are reduced: eliminating one pivot changes no other
        for pivot in [index for index in vector if index in rows]:
            _eliminate(out, rows[pivot], out[pivot], self.domain)
        return out

    def add(self, vector):
        """Add `vector` (reduced or not); True if it was independent."""
        vector = self.reduce(vector)
        if not vector:
            return False
        pivot = min(vector)
        inverse = self.domain.one / vector[pivot]
        new = {i: value * inverse for i, value in vector.items()}
        for row in self.rows.values():
            _eliminate(row, new, row.get(pivot), self.domain)
        self.rows[pivot] = new
        return True


@dataclasses.dataclass
class Invariant:
    """An operator: the structure `representative` (a, b) (Lorentz or basis
    index, gauge index), kept in the flavor shapes `shapes` (shape tuples,
    in the order of the sectors).

    With the hermiticity analysis (`hermiticity.ContentHermiticity`),
    `kind` is 'self' (written as the exact hermitian combination
    `combination`, [(sympy factor, (a, b))], with the coefficient's flavor
    map `flavor_map`) or 'pair' (c O + h.c.; `keep` as for conjugate
    classes). A 'pair' of a self-conjugate class also has `conjugate`,
    the terms of O^dagger [(sympy factor, (a, b))] with the flavor labels
    at the positions of the conjugate fields, and `flavor_map`."""

    representative: tuple
    shapes: tuple
    complete: bool
    n_flavor_components: int
    kind: str = None
    keep: bool = True
    combination: list = None
    flavor_map: list = None
    conjugate: list = None

    def terms(self):
        """[(sympy factor, (a, b))] of the written operator."""
        if self.combination is not None:
            return self.combination
        return [(1, self.representative)]


class StructureSpace:
    """V = V_L x V_G (column a * n_gauge + b) with the permutations of
    identical positions, and the spaces W_lambda of the sectors.

    `lorentz_images(permutation)`: [(image index, sign)] of each Lorentz
    basis vector; `gauge_matrix(permutation)`: the sympy matrix of the
    gauge structures; `residuals[shape](vector)`: the coordinates of
    e_lambda vector in W_lambda (empty if it is in e_lambda R)."""

    def __init__(self, n_positions, groups, n_lorentz, n_gauge, lorentz_images, gauge_matrix,
                 sectors, residuals, domain, max_rows=None, relation_residual=None):
        self.n_positions = n_positions
        # the number of flavors of each group (shapes with more rows vanish)
        self.max_rows = list(max_rows) if max_rows is not None else [len(g) for g in groups]
        # the coordinates of a vector modulo the relations R (none: itself)
        self.relation_residual = relation_residual or (lambda vector: vector)
        self.groups = [tuple(group) for group in groups]
        self.n_lorentz = n_lorentz
        self.n_gauge = n_gauge
        self.lorentz_images = lorentz_images
        self.gauge_matrix = gauge_matrix
        self.sectors = sectors
        self.shapes = [sector.shapes for sector in sectors]
        self.multiplicity = {sector.shapes: sector.multiplicity for sector in sectors}
        self.components = {sector.shapes: sector.n_flavor_components for sector in sectors}
        self.residuals = residuals
        self.domain = domain
        self.mixed = any(not is_row_or_column(shape) for shapes in self.shapes for shape in shapes)
        self._actions = {}
        self._group_elements = None
        self._flavored_weights = {}
        self._flavored_images = {}

    @property
    def size(self):
        return self.n_lorentz * self.n_gauge

    def residual(self, shapes, vector):
        return self.residuals[shapes](vector)

    def _action(self, permutation):
        key = tuple(permutation)
        if key not in self._actions:
            gauge = self.gauge_matrix(dict(enumerate(key)))
            entries = sparse_columns(gauge)
            columns = [
                [(b_image, self.domain.from_sympy(value)) for b_image, value in entries.get(b, ())]
                for b in range(self.n_gauge)
            ]
            signed = {1: columns, -1: [[(b, -entry) for b, entry in column] for column in columns]}
            lorentz = [
                (a_image * self.n_gauge, signed[sign])
                for a_image, sign in self.lorentz_images(dict(enumerate(key)))
            ]
            self._actions[key] = lorentz
        return self._actions[key]

    def permute(self, permutation, vector):
        """T(permutation) vector."""
        lorentz = self._action(permutation)
        out = {}
        zero = self.domain.zero
        n_gauge = self.n_gauge
        for column, value in vector.items():
            a, b = divmod(column, n_gauge)
            offset, columns = lorentz[a]
            for b_image, entry in columns[b]:
                target = offset + b_image
                new = out.get(target, zero) + value * entry
                if new:
                    out[target] = new
                else:
                    del out[target]
        return out

    def symmetrize(self, shapes, vector):
        """e_lambda vector (the product of the groups' Young symmetrizers,
        as they act on structures: `statistics_reduction.structure_symmetrizer`)."""
        for group, shape in zip(self.groups, shapes):
            if is_factored(shape):
                for factor in reversed(symmetrizer_factors(shape)):
                    vector = self._apply(group, factor, vector)
            else:
                vector = self._apply(group, structure_symmetrizer(shape).items(), vector)
        return vector

    def _apply(self, group, terms, vector):
        """sum c T(g) vector, for the (permutation of the group's places g,
        coefficient c) of `terms`."""
        out = {}
        zero = self.domain.zero
        for permutation, coefficient in terms:
            full = group_permutation(self.n_positions, group, permutation)
            c = self.domain.convert(coefficient)
            for column, value in self.permute(full, vector).items():
                new = out.get(column, zero) + c * value
                if new:
                    out[column] = new
                else:
                    out.pop(column, None)
        return out

    def group_elements(self):
        """The permutations of identical positions (the product group)."""
        if self._group_elements is None:
            elements = [tuple(range(self.n_positions))]
            for group in self.groups:
                elements = [
                    tuple(group_permutation(self.n_positions, group, permutation)[e] for e in element)
                    for element in elements
                    for permutation in itertools.permutations(range(len(group)))
                ]
            self._group_elements = elements
        return self._group_elements

    def nonzero_shapes(self, vector):
        return [shapes for shapes in self.shapes if self.residual(shapes, vector)]

    def is_complete(self, vector, kept):
        """Whether a general flavor tensor X gives X . O = (P_S X) . O,
        S = `kept`, for the operator `vector` (modulo the relations)."""
        if not self.mixed:
            return set(kept) == set(self.nonzero_shapes(vector))
        rest = dict(vector)
        for shapes in kept:
            scale = self.domain.convert(math.prod(hook_product(shape) for shape in shapes))
            _axpy(rest, self.symmetrize(shapes, vector), -self.domain.one / scale, self.domain)
        if not rest:
            return True
        # the components of (1 - P_S) v in the shapes with flavors, by the
        # central idempotents: Pi v = prod over the groups of
        # sum_g q(g) T(g) v, q(g) = 1/k! sum_{mu: rows <= n_f} d_mu chi_mu(g)
        for n, (group, rows) in enumerate(zip(self.groups, self.max_rows)):
            if _flavored_class_function(len(group), rows) is None:
                continue  # every shape has flavors: Pi = 1
            out = {}
            for column, value in rest.items():
                _axpy(out, self._flavored_image(n, column), value, self.domain)
            rest = out
        return not self.relation_residual(rest)

    def _flavored_image(self, n, column):
        """Pi e_column for the group `n`, with Pi = sum_g q(g) T(g) the sum
        of its central idempotents of the shapes with flavors (memoized:
        the sum is over all the permutations of the group)."""
        key = (n, column)
        if key not in self._flavored_images:
            if n not in self._flavored_weights:
                group, rows = self.groups[n], self.max_rows[n]
                weights = _flavored_class_function(len(group), rows)
                self._flavored_weights[n] = [
                    (group_permutation(self.n_positions, group, permutation), self.domain.convert(weight))
                    for permutation in itertools.permutations(range(len(group)))
                    for weight in [weights[_cycle_type(permutation)]]
                    if weight
                ]
            out = {}
            vector = {column: self.domain.one}
            for full, weight in self._flavored_weights[n]:
                _axpy(out, self.permute(full, vector), weight, self.domain)
            self._flavored_images[key] = out
        return self._flavored_images[key]


def _axpy(target, vector, factor, domain):
    """target += factor * vector (sparse)."""
    zero = domain.zero
    for column, value in vector.items():
        new = target.get(column, zero) + factor * value
        if new:
            target[column] = new
        else:
            target.pop(column, None)


def _cycle_type(permutation):
    seen = set()
    out = []
    for start in range(len(permutation)):
        if start in seen:
            continue
        length = 0
        i = start
        while i not in seen:
            seen.add(i)
            i = permutation[i]
            length += 1
        out.append(length)
    return tuple(sorted(out, reverse=True))


@functools.lru_cache(maxsize=None)
def character(shape, cycle_type):
    """chi_shape(cycle type) of S_n, by the Murnaghan-Nakayama rule (on
    beta-numbers)."""
    shape = tuple(shape)
    if not cycle_type:
        return 1 if sum(shape) == 0 else 0
    r, rest = cycle_type[0], cycle_type[1:]
    n_parts = len(shape)
    beta = [shape[i] + n_parts - 1 - i for i in range(n_parts)]
    total = 0
    for i, b in enumerate(beta):
        if b - r < 0 or (b - r) in beta:
            continue
        sign = (-1) ** sum(1 for c in beta if b - r < c < b)
        new = sorted([c for c in beta if c != b] + [b - r], reverse=True)
        k = len(new)
        new_shape = tuple(x for x in (new[j] - (k - 1 - j) for j in range(k)) if x > 0)
        total += sign * character(new_shape, rest)
    return total


@functools.lru_cache(maxsize=None)
def _flavored_class_function(k, rows):
    """{cycle type: q} with sum_g q(g) g the sum of the central idempotents
    of the shapes of k boxes with at most `rows` rows (None if that is all
    of them, the identity)."""
    from fractions import Fraction

    from basisgen.statistics_reduction import integer_partitions

    if rows >= k:
        return None
    shapes = list(integer_partitions(k, max_parts=rows))
    identity = (1,) * k
    out = {}
    for cycle in integer_partitions(k):
        out[cycle] = sum(
            Fraction(character(shape, identity) * character(shape, cycle), math.factorial(k))
            for shape in shapes
        )
    return out


class Selection:
    """The spans chosen so far in each W_lambda."""

    def __init__(self, space):
        self.space = space
        self.spans = {shapes: Echelon(space.domain) for shapes in space.shapes}

    def full(self, shapes):
        return len(self.spans[shapes]) == self.space.multiplicity[shapes]

    def done(self):
        return all(self.full(shapes) for shapes in self.space.shapes)

    def independent(self, shapes, vector):
        """The part of e_lambda vector outside the chosen span (empty if
        dependent)."""
        if self.full(shapes):
            return {}
        return self.spans[shapes].reduce(self.space.residual(shapes, vector))

    def check(self):
        for shapes in self.space.shapes:
            if not self.full(shapes):
                raise AssertionError(
                    "the invariants fill %d of the %d operators of the shapes %s"
                    % (len(self.spans[shapes]), self.space.multiplicity[shapes], shapes)
                )


def lower_bound(space):
    """The fewest operators a class can have: each fills one dimension of
    the W_lambda it is kept in."""
    return max(space.multiplicity.values(), default=0)


def most_shapes_first(space):
    """The columns of `space`, those that are non-zero in more shapes
    first (in their order among those of as many)."""
    one = space.domain.one
    shapes = [len(space.nonzero_shapes({column: one})) for column in range(space.size)]
    return sorted(range(space.size), key=lambda column: -shapes[column])


def in_order(invariants):
    """The operators kept in more shapes first (in their order among those
    kept in as many): the order of the operators of a class."""
    return sorted(invariants, key=lambda invariant: -len(invariant.shapes))


def joint_choice(space):
    """[Invariant] of a `StructureSpace` (see the module docstring)."""
    chosen = two_passes(space, range(space.size))
    if len(space.shapes) > 1 and len(chosen) > lower_bound(space):
        fewer = two_passes(space, most_shapes_first(space))
        if len(fewer) < len(chosen):
            chosen = fewer
    return in_order(chosen)


def two_passes(space, columns):
    """[Invariant]: the choice of the two passes through `columns`."""
    selection = Selection(space)
    chosen = {}
    one = space.domain.one
    for first_pass in (True, False):
        for column in columns:
            if selection.done():
                break
            if column in chosen:
                continue
            vector = {column: one}
            nonzero = space.nonzero_shapes(vector)
            if not nonzero:
                continue
            parts = {shapes: selection.independent(shapes, vector) for shapes in nonzero}
            if first_pass:
                if not all(parts.values()) or not space.is_complete(vector, nonzero):
                    continue
                kept = nonzero
                complete = True
            else:
                kept = [shapes for shapes in nonzero if parts[shapes]]
                if not kept:
                    continue
                complete = space.is_complete(vector, kept)
            for shapes in kept:
                selection.spans[shapes].add(parts[shapes])
            chosen[column] = Invariant(
                divmod(column, space.n_gauge), tuple(kept), complete,
                sum(space.components[shapes] for shapes in kept),
            )
    selection.check()
    return [chosen[column] for column in sorted(chosen)]
