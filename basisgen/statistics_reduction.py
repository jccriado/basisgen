"""Imposing the statistics of identical fields on explicit operators.

Slots with the same field and number of derivatives are identical up to
their flavor indices. Renaming identical slots by a permutation sigma acts
linearly on V = span(Lorentz structures) x span(gauge structures):

    O[x](flavors o sigma) = O[T(sigma) x](flavors),

where T(sigma) = T_L(sigma) x T_G(sigma). T_L is a signed permutation (the
sign comes from C pairings, so it depends on the scheme) and T_G permutes
the indices of the invariant tensors. Fermi signs from reordering
bilinears never arise: bilinears are Grassmann even.

Decomposing V under the symmetric group S_m of each set of m identical
slots, the operators whose flavor indices have Young symmetry lambda are
counted by the multiplicity m_lambda of the irrep lambda in V, which is the
rank of T(e_lambda) for a Young symmetrizer e_lambda. Each operator of the
image is a structure with Young-symmetrized flavor indices, and it has
dim GL(n_f)[lambda] independent flavor components.
"""

import dataclasses
import functools
import itertools
import math

from basisgen.explicit import Scheme
from basisgen.coefficients import DomainMatrix, number_field, sparse_columns
from basisgen.gauge_structures import GaugeSpace
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS


def integer_partitions(n, max_parts=None, max_part=None):
    """Partitions of n as non-increasing tuples."""
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    if max_parts == 0:
        return
    for first in range(min(n, max_part), 0, -1):
        for rest in integer_partitions(
            n - first, None if max_parts is None else max_parts - 1, first
        ):
            yield (first,) + rest


def row_reading_tableau(shape):
    numbers = iter(itertools.count())
    return [[next(numbers) for _ in range(length)] for length in shape]


def _row_group_elements(blocks, size):
    """All permutations of range(size) preserving each block (as tuples)."""
    out = []
    for choices in itertools.product(*(itertools.permutations(b) for b in blocks)):
        permutation = list(range(size))
        for block, image in zip(blocks, choices):
            for source, target in zip(block, image):
                permutation[source] = target
        out.append(tuple(permutation))
    return out


def _sign(permutation):
    sign = 1
    for i, j in itertools.combinations(range(len(permutation)), 2):
        if permutation[i] > permutation[j]:
            sign = -sign
    return sign


@functools.lru_cache(maxsize=None)
def young_symmetrizer(shape):
    """e = sum_{p in rows} sum_{q in columns} sign(q) p o q as {perm: coeff}."""
    tableau = row_reading_tableau(shape)
    size = sum(shape)
    columns = [
        [row[j] for row in tableau if j < len(row)] for j in range(len(tableau[0]))
    ]
    out = {}
    for p in _row_group_elements(tableau, size):
        for q in _row_group_elements(columns, size):
            composed = tuple(p[q[i]] for i in range(size))
            out[composed] = out.get(composed, 0) + _sign(q)
    return out


def inverse_permutation(permutation):
    out = [0] * len(permutation)
    for i, image in enumerate(permutation):
        out[image] = i
    return tuple(out)


@functools.lru_cache(maxsize=None)
def structure_symmetrizer(shape):
    """The Young symmetrizer as it acts on structures (on V, through T):
    sum_g c_g g^-1 for e = sum_g c_g g (`young_symmetrizer`).

    A permutation g acts on a flavor tensor by places, (g.C)_{j_1...j_k} =
    C_{j_g(1)...j_g(k)}, and O_v[f o g] = O_{T(g) v}[f], so that
    (g.C) . O_v = C . O_{T(g^-1) v}: the operator of a coefficient
    C = e Y / hooks is Y . O_{e^ v / hooks}, e^ = sum_g c_g g^-1. With
    e^ the operators of a sector are non-zero exactly when they should
    be (`test/test_flavor_action.py`)."""
    return {
        inverse_permutation(permutation): coefficient
        for permutation, coefficient in young_symmetrizer(shape).items()
    }


# Above this number of terms, the symmetrizers act as products of factors
# (`symmetrizer_factors`) instead of as sums over their permutations
FACTORED_SYMMETRIZER_TERMS = 24


def symmetrizer_terms(shape):
    """The number of terms of `structure_symmetrizer(shape)`: the order of
    its row group times that of its column group."""
    columns = [sum(1 for length in shape if length > j) for j in range(shape[0])] if shape else []
    return math.prod(math.factorial(length) for length in list(shape) + columns)


def is_factored(shape):
    """Whether the symmetrizer of `shape` acts through its factors."""
    return symmetrizer_terms(shape) > FACTORED_SYMMETRIZER_TERMS


@functools.lru_cache(maxsize=None)
def symmetrizer_factors(shape):
    """`structure_symmetrizer(shape)` as a product f_1 f_2 ... f_m in the
    group algebra (f_m acts first), with each factor the identity plus or
    minus transpositions, [[(permutation, coefficient)]]: the
    antisymmetrizer of the columns times the symmetrizer of the rows
    (e^ = sum sign(q) q^-1 p^-1 = (sum sign(q) q) (sum p)). The
    (anti)symmetrizer of the places b_1 ... b_k is the product over m of
    1 +- sum_{j < m} (b_j b_m), one factor per coset of the permutations of
    b_1 ... b_m modulo those of b_1 ... b_{m-1}. There are O(n^2) terms
    instead of the O(n!) of the sum."""
    tableau = row_reading_tableau(shape)
    size = sum(shape)
    columns = [
        [row[j] for row in tableau if j < len(row)] for j in range(len(tableau[0]))
    ] if tableau else []

    def factors(blocks, sign):
        out = []
        for block in blocks:
            for m in range(1, len(block)):
                factor = [(tuple(range(size)), 1)]
                for j in range(m):
                    transposition = list(range(size))
                    transposition[block[j]], transposition[block[m]] = block[m], block[j]
                    factor.append((tuple(transposition), sign))
                out.append(factor)
        return out

    return tuple(factors(columns, -1) + factors(tableau, 1))


def gl_dimension(shape, n):
    """Dimension of the GL(n) irrep with Young diagram `shape`."""
    numerator, denominator = 1, 1
    conjugate = [sum(1 for length in shape if length > j) for j in range(shape[0])] if shape else []
    for i, length in enumerate(shape):
        for j in range(length):
            numerator *= n + j - i
            denominator *= (length - j - 1) + (conjugate[j] - i - 1) + 1
    return numerator // denominator


@dataclasses.dataclass
class FlavorSector:
    """Operators of a slot list whose identical slots have Young symmetry
    `shapes` (one shape per group of identical slots)."""

    shapes: tuple
    representatives: list  # (lorentz index, gauge index) pairs
    n_flavor_components: int

    @property
    def multiplicity(self):
        return len(self.representatives)


def number_of_flavors_of(field, number_of_flavors=None):
    if number_of_flavors is not None:
        return number_of_flavors
    return field.number_of_flavors


def shape_choices(fields, groups, number_of_flavors=None):
    """Young shapes, one per group of identical positions, with at most as
    many rows as flavors. `fields` gives the field at each position."""
    return itertools.product(
        *(
            integer_partitions(
                len(group),
                max_parts=number_of_flavors_of(fields[group[0]], number_of_flavors),
            )
            for group in groups
        )
    )


def flavor_components(fields, groups, shapes, number_of_flavors=None):
    """Number of independent flavor components of an operator with Young
    symmetry `shapes` on the groups of identical positions."""
    grouped = {position for group in groups for position in group}
    out = 1
    for position, field in enumerate(fields):
        if position not in grouped:
            out *= number_of_flavors_of(field, number_of_flavors)
    for group, shape in zip(groups, shapes):
        out *= gl_dimension(shape, number_of_flavors_of(fields[group[0]], number_of_flavors))
    return out


def group_permutation(size, positions, permutation):
    """Permutation of range(size) acting as `permutation` on `positions`."""
    out = list(range(size))
    for k, position in enumerate(positions):
        out[position] = positions[permutation[k]]
    return out


class YoungProjectors:
    """Young symmetrizers of the groups of identical positions, acting on
    V_L x V_G as exact sparse matrices.

    `lorentz_images(permutation)` gives, for each basis vector of V_L, the
    pair (index, sign) of its image; `gauge_space` acts on V_G.
    """

    def __init__(self, n_positions, groups, n_lorentz, lorentz_images, gauge_space):
        self.n_positions = n_positions
        self.groups = groups
        self.n_lorentz = n_lorentz
        self.n_gauge = len(gauge_space)
        self.lorentz_images = lorentz_images
        self.gauge_space = gauge_space
        self._gauge_matrices = {}
        self._all_permutations = False
        for group in groups:
            for k in range(len(group) - 1):
                transposition = list(range(len(group)))
                transposition[k], transposition[k + 1] = k + 1, k
                self._gauge_matrix(group_permutation(n_positions, group, transposition))
        self.domain = self.number_field()

    def number_field(self, values=()):
        """A field with the entries of the gauge action and the sympy
        numbers `values`. The adjacent transpositions generate the action,
        and Q, Q(i) and the radicals have the products of their entries;
        for another field, the entries of every permutation are added (as
        the field depends on the square roots that appear)."""
        values = list(values) + [1]
        domain = number_field(self._gauge_entries() + values)
        if domain in (sp.QQ, sp.QQ_I, RADICALS) or self._all_permutations:
            return domain
        for group in self.groups:
            for permutation in itertools.permutations(range(len(group))):
                self._gauge_matrix(group_permutation(self.n_positions, group, permutation))
        self._all_permutations = True
        return number_field(self._gauge_entries() + values)

    def _gauge_entries(self):
        return [entry for matrix in self._gauge_matrices.values() for entry in matrix]

    @property
    def size(self):
        return self.n_lorentz * self.n_gauge

    def _gauge_matrix(self, permutation):
        key = tuple(permutation)
        if key not in self._gauge_matrices:
            self._gauge_matrices[key] = self.gauge_space.permutation_matrix(
                dict(enumerate(permutation))
            )
        return self._gauge_matrices[key]

    def _symmetrizer(self, group, shape):
        if not is_factored(shape):
            return self._matrix(group, structure_symmetrizer(shape).items())
        out = None
        for factor in symmetrizer_factors(shape):
            matrix = self._matrix(group, factor)
            out = matrix if out is None else out * matrix
        return out

    def _matrix(self, group, terms):
        """The matrix of sum c g, for the (permutation of the group's
        places g, coefficient c) of `terms`."""
        domain = self.domain
        rows = {}
        for permutation, coeff in terms:
            full = group_permutation(self.n_positions, group, permutation)
            gauge = self._gauge_matrix(full)
            columns = sparse_columns(gauge)
            gauge_entries = [
                (b_image, b, domain.from_sympy(coeff * value))
                for b in range(self.n_gauge)
                for b_image, value in columns.get(b, ())
            ]
            for a, (a_image, sign) in enumerate(self.lorentz_images(dict(enumerate(full)))):
                for b_image, b, value in gauge_entries:
                    row = rows.setdefault(a_image * self.n_gauge + b_image, {})
                    column = a * self.n_gauge + b
                    entry = row.get(column, domain.zero) + sign * value
                    if entry:
                        row[column] = entry
                    else:
                        row.pop(column, None)
        return DomainMatrix(rows, (self.size, self.size), domain)

    def projector(self, shapes):
        """Product of the Young symmetrizers (a sparse DomainMatrix)."""
        out = DomainMatrix.eye(self.size, self.domain).to_sparse()
        for group, shape in zip(self.groups, shapes):
            out = out * self._symmetrizer(group, shape)
        return out


class StatisticsReduction:
    """The action of permutations of identical slots on Lorentz x gauge."""

    def __init__(self, slot_list, lorentz, gauge, scheme=Scheme.NDR_4D):
        self.slot_list = slot_list
        self.lorentz = lorentz
        self.gauge = gauge
        self.scheme = scheme
        self.fields = [slot.field for slot in slot_list]
        self.identical_groups = slot_list.identical_slot_groups()
        self._lorentz_index = {structure: n for n, structure in enumerate(lorentz)}
        if self.identical_groups:
            self._projectors = YoungProjectors(
                len(slot_list),
                self.identical_groups,
                len(lorentz),
                self.lorentz_images,
                GaugeSpace(gauge),
            )

    def lorentz_images(self, permutation):
        out = []
        for structure in self.lorentz:
            sign, image = structure.relabel(permutation, self.scheme)
            out.append((self._lorentz_index[image], sign))
        return out

    def shape_choices(self, number_of_flavors=None):
        return shape_choices(self.fields, self.identical_groups, number_of_flavors)

    def projector(self, shapes):
        return self._projectors.projector(shapes)

    def flavor_components(self, shapes, number_of_flavors=None):
        return flavor_components(
            self.fields, self.identical_groups, shapes, number_of_flavors
        )

    def structure_space(self, sectors, values=(), number_of_flavors=None):
        """The `invariants.StructureSpace` of V (no relations) with the
        given sectors, over a domain that contains the sympy numbers
        `values` too."""
        from basisgen.invariants import StructureSpace

        if self.identical_groups:
            domain = self._projectors.number_field(values)
            gauge_space = self._projectors.gauge_space
        else:
            domain = number_field(list(values) + [1])
            gauge_space = GaugeSpace(self.gauge)
        space = StructureSpace(
            len(self.slot_list), self.identical_groups, len(self.lorentz), len(self.gauge),
            self.lorentz_images, gauge_space.permutation_matrix, sectors, {}, domain,
            max_rows=[
                number_of_flavors_of(self.fields[group[0]], number_of_flavors)
                for group in self.identical_groups
            ],
        )
        for sector in sectors:
            space.residuals[sector.shapes] = functools.partial(space.symmetrize, sector.shapes)
        return space

    def invariants(self, sectors=None, number_of_flavors=None):
        """[invariants.Invariant] (see `invariants`)."""
        from basisgen.invariants import joint_choice

        if sectors is None:
            sectors = self.sectors(number_of_flavors)
        if not sectors:
            return []
        return joint_choice(self.structure_space(sectors, number_of_flavors=number_of_flavors))

    def sectors(self, number_of_flavors=None):
        """FlavorSectors with non-zero multiplicity.

        With `number_of_flavors=None`, the number of flavors of each field is
        used; shapes with more rows than flavors are dropped.
        """
        if not self.identical_groups:
            pairs = [
                (a, b) for a in range(len(self.lorentz)) for b in range(len(self.gauge))
            ]
            return [FlavorSector((), pairs, self.flavor_components((), number_of_flavors))]

        out = []
        for shapes in self.shape_choices(number_of_flavors):
            _, pivots = self.projector(shapes).rref()
            if pivots:
                out.append(
                    FlavorSector(
                        shapes,
                        [divmod(pivot, len(self.gauge)) for pivot in pivots],
                        self.flavor_components(shapes, number_of_flavors),
                    )
                )
        return out
