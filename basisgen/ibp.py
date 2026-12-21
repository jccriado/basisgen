"""Reduction by integration by parts (IBP), together with statistics.

IBP moves derivatives between fields, also between identical ones, so it
is done for a whole field content with `n` derivatives: the space is

    V = (sum over all distributions d of the derivatives over the fields of
         span(Lorentz structures of d)) x span(gauge structures)

with every field occurrence (position) distinguishable. Total derivatives
D_mu J^mu, for every current J^mu (a Lorentz structure with one free index
and n - 1 derivatives) times any gauge structure, span R = R_L x V_G. The
covariant derivative commutes with the invariant tensors, and commutators
[D, D] ~ F and Bianchi terms are dropped: they belong to field contents
with more field strengths and fewer derivatives, which are reduced
independently, so no elimination is circular.

The cyclic Bianchi identities D_[rho F_mu nu] = 0 (only partly used when
generating structures) are also included in R.

Permutations of identical fields map distributions into each other and
act on V as in `statistics_reduction`; R is invariant. The operators of
flavor symmetry lambda are a basis of e_lambda V / e_lambda R.

When every shape is one row or one column (always, for fields with one
flavor), e_lambda is a multiple of the projector onto the (sign-twisted)
invariants, whose kernel is spanned by x - chi(s) s x for the adjacent
transpositions s. Then e_lambda V / e_lambda R = V / (R + ker e_lambda), a
quotient by sparse relations (`Quotient`), which needs the gauge
permutation matrices of the transpositions only, not of the whole group.
Both ways keep the same representatives.
"""

from __future__ import annotations

import copy
import copyreg

from basisgen.coefficients import DomainMatrix, converter, number_field, sparse_columns
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS
from basisgen.explicit import Scheme, SlotList
from basisgen.gauge_structures import GaugeSpace, gauge_structures
from basisgen.invariants import Echelon, StructureSpace, is_row_or_column, joint_choice
from basisgen.lorentz_structures import lorentz_structures
from basisgen.partitions import partitions
from basisgen.statistics_reduction import (
    FlavorSector,
    YoungProjectors,
    flavor_components,
    group_permutation,
    number_of_flavors_of,
    shape_choices,
)


def _reduce_gaussian(element):
    return type(element), (element.x, element.y)


def _register_gaussian_pickling():
    """Make SymPy's Gaussian rationals and integers (in the relations of a
    reduction) picklable and deep-copyable, so that bases are: their
    `__new__` needs the real and imaginary parts, which the default
    reduction does not pass."""
    try:
        from sympy.polys.domains.gaussiandomains import GaussianInteger, GaussianRational
    except ImportError:
        return
    for cls in (GaussianInteger, GaussianRational):
        copyreg.pickle(cls, _reduce_gaussian)


_register_gaussian_pickling()


def _preference(distribution, fields):
    """Sort key of derivative distributions: preferred (kept) first.

    Derivatives spread over many fields first, then on bosons first.
    """
    on_fermions = sum(
        n for n, field in zip(distribution, fields) if field.statistics.name == "FERMION"
    )
    return (max(distribution, default=0), on_fermions, distribution)


def _character(shape):
    """chi(transposition) for the Young symmetrizer of a one-row (1) or
    one-column (-1) shape, else None."""
    if len(shape) == 1:
        return 1
    if all(length == 1 for length in shape):
        return -1
    return None


def _contains(domain, subdomain):
    """Whether the elements of `subdomain` can be converted to `domain`
    (for the fields of `coefficients.number_field`)."""
    if subdomain == domain or subdomain == sp.QQ:
        return True
    return subdomain == sp.QQ_I and domain == RADICALS


def _gauss_jordan(matrix):
    """(reduced row echelon form, pivots) by Gauss-Jordan elimination with
    fractions: for large sparse matrices, the method that sympy may choose
    over Q, without fractions, can be far slower."""
    try:
        return matrix.rref(method="GJ")
    except TypeError:  # sympy < 1.13: the only method
        return matrix.rref()


def _column_phases(relations):
    """{column: 0 or 1} such that each relation, a sparse vector over
    Q(i), is a number times sum_c q_c i^phase[c] e_c with rational q_c; or
    None. Each relation fixes the phases of its columns relative to each
    other (the same, when their entries are both real or both imaginary)."""
    parent, offset = {}, {}  # a column is at phase `offset` from its parent

    def find(column):
        path = []
        while parent[column] != column:
            path.append(column)
            column = parent[column]
        total = 0
        for node in reversed(path):
            total ^= offset[node]
            parent[node], offset[node] = column, total
        return column

    for relation in relations:
        first = None
        for column, value in relation.items():
            if not value:
                continue
            if value.x and value.y:
                return None
            kind = int(bool(value.y))
            if column not in parent:
                parent[column], offset[column] = column, 0
            if first is None:
                first, first_kind = column, kind
                continue
            root, other = find(first), find(column)
            difference = offset[first] ^ offset[column] ^ first_kind ^ kind
            if root != other:
                parent[other], offset[other] = root, difference
            elif difference:
                return None
    for column in parent:
        find(column)
    return offset


class Quotient:
    """V / span(relations), for relations {column: domain element} of a
    space with `size` basis vectors. A basis vector is kept (`kept`) when
    it is independent of the relations and of the earlier ones; `reduce`
    writes vectors in terms of the kept basis vectors."""

    def __init__(self, relations, size, domain):
        self.domain = domain
        self.rows = {}  # eliminated column -> its value in kept columns
        phases = _column_phases(relations) if relations and domain == sp.QQ_I else None
        if phases is not None:
            self._reduce_rational(relations, size, phases)
        elif relations:
            # reversed columns: the pivots of the rref are the last columns
            last = size - 1
            matrix = DomainMatrix(
                {
                    n: {last - column: value for column, value in relation.items()}
                    for n, relation in enumerate(relations)
                },
                (len(relations), size),
                domain,
            )
            reduced, pivots = _gauss_jordan(matrix)
            rows = reduced.to_sparse().rep
            for n, pivot in enumerate(pivots):
                self.rows[last - pivot] = {
                    last - column: -value
                    for column, value in rows[n].items() if column != pivot
                }
        self.kept = [column for column in range(size) if column not in self.rows]

    def _reduce_rational(self, relations, size, phases):
        """The rows, for relations over Q(i) that are rational up to
        phases: relation r = (a number) sum_c q_rc i^phases[c] e_c, with
        rational q. The reduced form of q, over Q (much faster), is that of
        the relations with the phases taken out of the columns: a row
        with pivot p has the entries of that of q times i^(phases[c] -
        phases[p])."""
        last = size - 1
        matrix = {}
        for n, relation in enumerate(relations):
            first = None
            row = matrix[n] = {}
            for column, value in relation.items():
                if not value:
                    continue
                # value = i^k x, and k - phases[column] is the same mod 2 in the relation
                k, x = (0, value.x) if not value.y else (1, value.y)
                k -= phases[column]
                if first is None:
                    first = k
                row[last - column] = -x if (k - first) % 4 else x
        reduced, pivots = _gauss_jordan(DomainMatrix(matrix, (len(relations), size), sp.QQ))
        rows = reduced.to_sparse().rep
        unit = {0: lambda x: sp.QQ_I(x, 0), 1: lambda x: sp.QQ_I(0, x), -1: lambda x: sp.QQ_I(0, -x)}
        for n, pivot in enumerate(pivots):
            pivot_phase = phases[last - pivot]
            self.rows[last - pivot] = {
                last - column: unit[phases[last - column] - pivot_phase](-value)
                for column, value in rows[n].items() if column != pivot
            }

    def converted(self, domain):
        """The same quotient over a larger field."""
        if domain == self.domain:
            return self
        out = Quotient([], 0, domain)
        old = self.domain
        cache = {}

        def convert(value):
            if value not in cache:
                cache[value] = domain.convert_from(value, old)
            return cache[value]

        out.rows = {
            column: {target: convert(value) for target, value in row.items()}
            for column, row in self.rows.items()
        }
        out.kept = self.kept
        return out

    def reduce(self, vector):
        """{kept column: value} equal to `vector` modulo the relations."""
        out = {}
        for column, value in vector.items():
            row = self.rows.get(column, {column: self.domain.one})
            for target, entry in row.items():
                out[target] = out.get(target, self.domain.zero) + value * entry
        return {column: value for column, value in out.items() if value}


class _RelationResidual:
    """The coordinates of a vector of V modulo R (a `Quotient`, built on
    first use)."""

    def __init__(self, reduction, domain):
        self.reduction = reduction
        self.domain = domain
        self.quotient = None

    def __call__(self, vector):
        if self.quotient is None:
            n_gauge = len(self.reduction.gauge)
            relations = [
                {a * n_gauge + b: value for a, value in relation.items()}
                for relation in self.reduction._lorentz_relations(self.domain)
                for b in range(n_gauge)
            ]
            self.quotient = Quotient(relations, len(self.reduction.basis) * n_gauge, self.domain)
        return self.quotient.reduce(vector)


class _projected_residual:
    """The coordinates of e_lambda v modulo e_lambda R (rows of
    `echelon`), with the Young symmetrizers of a `StructureSpace`."""

    def __init__(self, shapes, echelon):
        self.shapes = shapes
        self.echelon = echelon
        self.space = None

    def __call__(self, vector):
        return self.echelon.reduce(self.space.symmetrize(self.shapes, vector))


class ContentReduction:
    """Operators of a field content with `n_derivatives`, modulo total
    derivatives and with the statistics of identical fields imposed."""

    def __init__(
        self,
        operator,
        n_derivatives,
        scheme=Scheme.NDR_4D,
        reduce_statistics=True,
        **lorentz_options,
    ):
        self.scheme = scheme
        self.reduce_statistics = reduce_statistics
        options = dict(lorentz_options, scheme=scheme)
        self.fields = [
            field for field in operator.content for _ in range(operator.content[field])
        ]
        n_fields = len(self.fields)

        distributions = sorted(
            partitions(n_derivatives, n_fields),
            key=lambda d: _preference(d, self.fields),
        )
        self.slot_lists = {
            d: SlotList(zip(self.fields, d)) for d in distributions
        }
        self.basis = []  # (distribution, LorentzStructure)
        self.index = {}
        for d in distributions:
            for structure in lorentz_structures(self.slot_lists[d], **options):
                self.index[(d, structure)] = len(self.basis)
                self.basis.append((d, structure))

        self.gauge = (
            gauge_structures(self.slot_lists[distributions[0]]) if self.basis else []
        )

        self.groups = []
        if reduce_statistics:
            positions = {}
            for position, field in enumerate(self.fields):
                positions.setdefault(field, []).append(position)
            self.groups = [group for group in positions.values() if len(group) > 1]

        self.relations = self._bianchi_identities()
        if n_derivatives:
            self.relations += self._total_derivatives(n_derivatives, options)
        # numbers in the relations other than rationals (`with_relations`)
        self.relation_numbers = ()
        self._gauge_space = None
        self._quotients = {}
        self._gauge_entries = {}  # shapes -> (entries of their gauge matrices, their field)
        self._reduced_relations = None

    def with_relations(self, relations, numbers=()):
        """A copy with more Lorentz relations, {basis index: number}, whose
        numbers are rationals and `numbers` (e.g. the Gaussian rationals of
        the 4D relations, `numbers` = [I]). The relations must span a
        subspace invariant under the permutations of identical fields."""
        out = copy.copy(self)
        out.relations = self.relations + list(relations)
        out.relation_numbers = tuple(self.relation_numbers) + tuple(numbers)
        out._quotients = {}
        out._gauge_entries = {}
        out._reduced_relations = None
        return out

    def _differentiated(self, distribution):
        def slot_list(position):
            d = list(distribution)
            d[position] += 1
            return self.slot_lists[tuple(d)]

        return slot_list

    def _total_derivatives(self, n_derivatives, options):
        """D_mu J^mu for all currents J^mu, as {basis index: coefficient}."""
        out = []
        for d in partitions(n_derivatives - 1, len(self.fields)):
            slot_list = SlotList(zip(self.fields, d))
            for current in lorentz_structures(slot_list, free_index=True, **options):
                relation = {}
                for sign, term in current.divergence(self._differentiated(d)):
                    key = self.index[(tuple(s.n_derivatives for s in term.slot_list), term)]
                    relation[key] = relation.get(key, 0) + sign
                relation = {k: v for k, v in relation.items() if v}
                if relation:
                    out.append(relation)
        return out

    def _bianchi_identities(self):
        """Cyclic Bianchi identities, as {basis index: coefficient}."""
        out = []
        for d, structure in self.basis:
            for relation in structure.bianchi_relations():
                out.append({self.index[(d, term)]: sign for sign, term in relation})
        return out

    def lorentz_images(self, permutation):
        out = []
        for d, structure in self.basis:
            image = [None] * len(d)
            for position, n in enumerate(d):
                image[permutation[position]] = n
            image = tuple(image)
            sign, renamed = structure.relabel(
                permutation, self.scheme, slot_list=self.slot_lists[image]
            )
            out.append((self.index[(image, renamed)], sign))
        return out

    def _lorentz_relations(self, domain):
        """A basis of R_L, as {basis index: domain element}."""
        if not self.relations:
            return []
        base = self._relations_domain()
        if self._reduced_relations is None:
            # the relations are integer (or in `base`): reduced once, with
            # the columns reversed as in `Quotient` (pivots on the last
            # structures, which the relations give in terms of the
            # preferred ones: much less fill-in, and the same span)
            last = len(self.basis) - 1
            rows = {
                r: {last - column: base.convert(value) for column, value in relation.items()}
                for r, relation in enumerate(self.relations)
            }
            reduced, pivots = _gauss_jordan(
                DomainMatrix(rows, (len(self.relations), len(self.basis)), base)
            )
            reduced = reduced.to_sparse().rep
            self._reduced_relations = [
                {last - column: value for column, value in reduced[r].items()}
                for r in range(len(pivots))
            ]
        if domain == base:
            return self._reduced_relations
        cache = {}

        def convert(value):
            if value not in cache:
                cache[value] = domain.convert_from(value, base)
            return cache[value]

        return [
            {column: convert(value) for column, value in relation.items()}
            for relation in self._reduced_relations
        ]

    def _relations_domain(self):
        """The field of the numbers of the relations (Q without
        `relation_numbers`)."""
        return number_field(list(self.relation_numbers) + [1])

    def _relations_matrix(self, domain):
        """Basis of R = R_L x V_G as the columns of a sparse matrix."""
        n_lorentz, n_gauge = len(self.basis), len(self.gauge)
        relations = self._lorentz_relations(domain)
        columns = {}
        for r, relation in enumerate(relations):
            for a, value in relation.items():
                for b in range(n_gauge):
                    columns.setdefault(a * n_gauge + b, {})[r * n_gauge + b] = value
        return DomainMatrix(
            columns, (n_lorentz * n_gauge, len(relations) * n_gauge), domain
        )

    def gauge_space(self):
        if self._gauge_space is None:
            self._gauge_space = GaugeSpace(self.gauge)
        return self._gauge_space

    def _transpositions(self, shapes):
        """[(chi, transposition)] for the adjacent transpositions of each
        group of identical positions, or None if some shape is neither a
        row nor a column."""
        characters = [_character(shape) for shape in shapes]
        if None in characters:
            return None
        return [
            (character, group_permutation(len(self.fields), group, swap))
            for group, character in zip(self.groups, characters)
            for swap in (
                tuple(range(k)) + (k + 1, k) + tuple(range(k + 2, len(group)))
                for k in range(len(group) - 1)
            )
        ]

    def _gauge_transpositions(self, transpositions):
        return [
            (character, permutation,
             self.gauge_space().permutation_matrix(dict(enumerate(permutation))))
            for character, permutation in transpositions
        ]

    def quotient_domain(self, shapes, values=()):
        """The default domain of `quotient(shapes)`, extended to contain
        the sympy numbers `values` (None if `quotient` is)."""
        transpositions = self._transpositions(shapes)
        if transpositions is None:
            return None
        key = tuple(shapes)
        if key not in self._gauge_entries:
            gauge = self._gauge_transpositions(transpositions)
            entries = {entry for _, _, matrix in gauge for entry in matrix.todok().values()}
            entries.update(self.relation_numbers)
            self._gauge_entries[key] = entries, number_field(list(entries) + [1])
        entries, domain = self._gauge_entries[key]
        if not values:
            return domain
        return number_field(list(entries) + list(values) + [1])

    def quotient(self, shapes, domain=None):
        """The `Quotient` of V by R and the kernel of the Young symmetrizers
        of `shapes` (one-row or one-column shapes only, else None)."""
        transpositions = self._transpositions(shapes)
        if transpositions is None:
            return None
        smallest = self.quotient_domain(shapes)
        if domain is None:
            domain = smallest
        key = (tuple(shapes), domain)
        if key in self._quotients:
            return self._quotients[key]
        gauge = self._gauge_transpositions(transpositions)
        if domain != smallest and _contains(domain, smallest):
            # the reduction is the same over a larger field
            out = self.quotient(shapes, smallest).converted(domain)
            self._quotients[key] = out
            return out

        n_gauge = len(self.gauge)
        relations = [
            {a * n_gauge + b: value for a, value in relation.items()}
            for relation in self._lorentz_relations(domain)
            for b in range(n_gauge)
        ]
        convert = converter(domain)
        for character, permutation, matrix in gauge:
            columns = sparse_columns(matrix)
            # the entries of 1 - (character) (permutation), by the sign of
            # the image of the Lorentz structure
            signed = {
                sign: [
                    [(b_image, convert(-sign * character * value))
                     for b_image, value in columns.get(b, ())]
                    for b in range(n_gauge)
                ]
                for sign in (1, -1)
            }
            images = self.lorentz_images(dict(enumerate(permutation)))
            for a, (a_image, sign) in enumerate(images):
                first = a_image * n_gauge
                for b, terms in enumerate(signed[sign]):
                    relation = {a * n_gauge + b: domain.one}
                    for b_image, value in terms:
                        column = first + b_image
                        entry = relation.get(column)
                        entry = value if entry is None else entry + value
                        if entry:
                            relation[column] = entry
                        else:
                            relation.pop(column, None)
                    if relation:
                        relations.append(relation)

        out = Quotient(relations, len(self.basis) * n_gauge, domain)
        self._quotients[key] = out
        return out

    def flavor_components(self, shapes, number_of_flavors=None):
        return flavor_components(self.fields, self.groups, shapes, number_of_flavors)

    def shape_choices(self, number_of_flavors=None):
        return shape_choices(self.fields, self.groups, number_of_flavors)

    def projectors(self):
        """YoungProjectors on V (None without identical fields)."""
        if not self.groups:
            return None
        out = YoungProjectors(
            len(self.fields),
            self.groups,
            len(self.basis),
            self.lorentz_images,
            self.gauge_space(),
        )
        if self.relation_numbers:
            out.domain = out.number_field(self.relation_numbers)
        return out

    def _projected_kept(self, shapes, projectors):
        """The representatives of `shapes`, with the Young projectors."""
        domain = projectors.domain
        projector = projectors.projector(shapes)
        projected_relations = projector * self._relations_matrix(domain)
        n_relations = projected_relations.shape[1]
        _, pivots = projected_relations.hstack(projector).rref()
        return [pivot - n_relations for pivot in pivots if pivot >= n_relations]

    def structure_space(self, sectors, values=(), number_of_flavors=None):
        """The `invariants.StructureSpace` of V/R with the given sectors,
        over a domain that contains the sympy numbers `values` too."""
        mixed = any(
            not is_row_or_column(shape) for sector in sectors for shape in sector.shapes
        )
        projectors = None
        if mixed:
            projectors = self.projectors()
            domain = projectors.number_field(list(values) + list(self.relation_numbers))
            projectors.domain = domain
            relations = self._relations_matrix(domain)
        else:
            domain = self.quotient_domain(sectors[0].shapes, values)

        residuals = {}
        for sector in sectors:
            shapes = sector.shapes
            quotient = self.quotient(shapes, domain)
            if quotient is not None:
                residuals[shapes] = quotient.reduce
                continue
            projected = projectors.projector(shapes) * relations
            echelon = Echelon(domain)
            if projected.shape[1]:
                reduced, pivots = projected.transpose().rref()
                rows = reduced.to_sparse().rep
                echelon.rows = {pivot: dict(rows[r]) for r, pivot in enumerate(pivots)}
            residuals[shapes] = _projected_residual(shapes, echelon)

        space = StructureSpace(
            len(self.fields), self.groups, len(self.basis), len(self.gauge),
            self.lorentz_images,
            lambda permutation: self.gauge_space().permutation_matrix(permutation),
            sectors, residuals, domain,
            max_rows=[
                number_of_flavors_of(self.fields[group[0]], number_of_flavors)
                for group in self.groups
            ],
            relation_residual=_RelationResidual(self, domain),
        )
        for shapes, residual in residuals.items():
            if isinstance(residual, _projected_residual):
                residual.space = space
        return space

    def invariants(self, number_of_flavors=None, sectors=None):
        """[invariants.Invariant]: one operator per Lorentz x gauge
        invariant, with the shapes it is kept in (`invariants`)."""
        if sectors is None:
            sectors = self.sectors(number_of_flavors)
        if not sectors:
            return []
        return joint_choice(self.structure_space(sectors, number_of_flavors=number_of_flavors))

    def sectors(self, number_of_flavors=None, use_projectors=False):
        """FlavorSectors; representatives are (basis index, gauge index).
        `use_projectors`: always use the Young projectors (to check the
        quotients)."""
        if not self.basis or not self.gauge:
            return []
        choices = list(self.shape_choices(number_of_flavors)) if self.groups else [()]
        projectors = None
        out = []
        for shapes in choices:
            quotient = None if use_projectors and self.groups else self.quotient(shapes)
            if quotient is not None:
                kept = quotient.kept
            else:
                projectors = projectors or self.projectors()
                kept = self._projected_kept(shapes, projectors)
            if kept:
                out.append(
                    FlavorSector(
                        shapes,
                        [divmod(column, len(self.gauge)) for column in kept],
                        self.flavor_components(shapes, number_of_flavors),
                    )
                )
        return out
