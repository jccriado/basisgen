"""Gauge (internal) structures: invariant tensors for the slots of a slot list.

Invariants of a semisimple algebra are products of invariants of its simple
factors, so a gauge structure is a product of `FactorTensor`s, one per
simple factor under which some slot is charged.

For su(N) factors with fundamental, antifundamental and adjoint slots, the
factor tensors are named (delta, epsilon, generators, f, d; see
`invariant_tensors`). Otherwise they are given in components in the
orthonormal weight bases of `coefficients`, where a conjugate slot carries
the irrep of the unconjugated field in the dual basis.
"""

from __future__ import annotations

import dataclasses
import functools
import itertools
import math
import random
import warnings

from basisgen.coefficients import (
    DomainMatrix,
    converter,
    number_field,
    singlet_coefficients,
)
from basisgen.invariant_tensors import (
    NamedTensor,
    Primitive,
    iter_candidates,
    factor_irreps,
    index_type,
    special_unitary_rank,
    sympy_components,
    zero_weight_keys,
)
from basisgen.irrep_bases import IrrepBasis
from basisgen.optional_sympy_import import sp
from basisgen.representations import IrrepCounter


def slot_irrep_and_basis(slot):
    field = slot.field
    if field.is_conjugate:
        return field.conjugate.internal_irrep, IrrepBasis.DUAL
    return field.internal_irrep, IrrepBasis.STANDARD


@dataclasses.dataclass(frozen=True)
class FactorTensor:
    """The `index`-th invariant tensor of a simple factor, acting on the
    slots at `positions`.

    `components` maps tuples of basis indices (one per position) to values.
    `named` is a `NamedTensor`, whose components are on matrix units (see
    `invariant_tensors`), or None for the component form, whose basis
    indices are weight labels.
    """

    factor: int
    positions: tuple
    index: int
    components: dict = dataclasses.field(compare=False, repr=False)
    named: object = dataclasses.field(default=None, compare=False, repr=False)
    kinds: dict = dataclasses.field(default=None, compare=False, repr=False)


@dataclasses.dataclass(frozen=True)
class GaugeStructure:
    """Product of factor tensors (an empty product is the trivial tensor)."""

    factors: tuple

    def __str__(self):
        from basisgen.printers import TextPrinter, gauge_expression

        return gauge_expression(self, TextPrinter()) or "1"


def _singlet_count(irreps, bases):
    return _count_singlets(tuple(
        irrep if basis == IrrepBasis.STANDARD else irrep.conjugate
        for irrep, basis in zip(irreps, bases)
    ))


@functools.lru_cache(maxsize=None)
def _count_singlets(irreps):
    """The number of invariants of a product of irreps: the multiplicity
    of the conjugate of the last one in the product of the others."""
    if len(irreps) == 1:
        return int(irreps[0].is_singlet)
    product = IrrepCounter([irreps[0]])
    for irrep in irreps[1:-1]:
        product = product * irrep
    return product.get(irreps[-1].conjugate, 0)


class _IncrementalRank:
    """Exact Gaussian elimination, adding one vector at a time."""

    def __init__(self, domain):
        self.domain = domain
        self.convert = converter(domain)
        self.basis = []  # (pivot key, {key: value})

    def add(self, vector):
        """Add `vector` ({key: sympy value}) if independent; return whether
        it was."""
        return self.add_converted(
            {key: self.convert(value) for key, value in vector.items() if value != 0}
        )

    def add_converted(self, v):
        """`add`, for a vector {key: non-zero domain element} (modified)."""
        domain = self.domain
        for pivot, basis_vector in self.basis:
            coeff = v.get(pivot)
            if coeff:
                for key, value in basis_vector.items():
                    new = v.get(key, domain.zero) - coeff * value
                    if new:
                        v[key] = new
                    else:
                        v.pop(key, None)
        if not v:
            return False
        pivot = min(v, key=str)
        inverse = domain.one / v[pivot]
        self.basis.append((pivot, {key: value * inverse for key, value in v.items()}))
        return True


class _RationalRank:
    """The rank of rational vectors, adding one at a time, with integer
    arithmetic (several times faster than `_IncrementalRank` over Q)."""

    def __init__(self):
        self.basis = []  # (pivot key, {key: integer}), with coprime integers

    def add(self, vector):
        """Add `vector` ({key: non-zero rational}, with keys that can be
        ordered) if independent; return whether it was."""
        denominator = math.lcm(*(value.denominator for value in vector.values()))
        v = {
            key: int(value.numerator) * (denominator // int(value.denominator))
            for key, value in vector.items()
        }
        for pivot, basis_vector in self.basis:
            coeff = v.get(pivot)
            if coeff:
                # v -> (pivot value) v - coeff (basis vector), without their common factor
                divisor = math.gcd(basis_vector[pivot], coeff)
                factor, coeff = basis_vector[pivot] // divisor, coeff // divisor
                if factor != 1:
                    v = {key: factor * value for key, value in v.items()}
                for key, value in basis_vector.items():
                    new = v.get(key, 0) - coeff * value
                    if new:
                        v[key] = new
                    else:
                        v.pop(key, None)
        if not v:
            return False
        divisor = math.gcd(*v.values())
        if divisor != 1:
            v = {key: value // divisor for key, value in v.items()}
        self.basis.append((min(v), v))
        return True


@functools.lru_cache(maxsize=None)
def _named_tensors(n, kinds, count):
    """[(NamedTensor, components on matrix units)] spanning the invariants
    of slots 0, 1, ... of `kinds` (a tuple), or None.

    The first `count` independent candidates are kept. Independence is
    decided exactly, on a sample of the components (those of zero weight,
    at random): sampled vectors that are independent are independent, and
    a dependence among the full vectors holds for the sampled ones, so if
    the sample keeps `count` candidates they are the ones the full vectors
    would keep. Otherwise the sample is enlarged (it starts just above
    `count`: the time grows faster than its size).
    """
    kinds = dict(enumerate(kinds))
    keys = zero_weight_keys(n, kinds)
    found = _Candidates(iter_candidates(n, kinds))
    computed = {}
    size = count + 16
    while True:
        sample = keys if len(keys) <= size else random.Random(0).sample(keys, size)
        rank = _RationalRank()
        kept = []
        for index, candidate in found.enumerate():
            if index not in computed:
                computed[index] = candidate.unit_components(kinds)
            components = computed[index][1]
            vector = {
                column: value
                for column, key in enumerate(sample) for value in [components.get(key)] if value
            }
            if vector and rank.add(vector):
                kept.append(index)
                if len(kept) == count:
                    return [(found[i], sympy_components(*computed[i])) for i in kept]
        if len(sample) == len(keys):
            return None
        size *= 2


class _Candidates:
    """The candidates of an iterator, made as they are needed and kept."""

    def __init__(self, iterable):
        self.iterator = iter(iterable)
        self.made = []

    def enumerate(self):
        index = 0
        while True:
            if index == len(self.made):
                candidate = next(self.iterator, None)
                if candidate is None:
                    return
                self.made.append(candidate)
            yield index, self.made[index]
            index += 1

    def __getitem__(self, index):
        return self.made[index]


def _named_factor_tensors(factor, n, kinds, count):
    """FactorTensors given by named tensors (components on matrix units,
    see `invariant_tensors`), or None."""
    positions = tuple(sorted(kinds))
    tensors = _named_tensors(n, tuple(kinds[p] for p in positions), count)
    if tensors is None:
        return None
    return [
        FactorTensor(
            factor, positions, index, components,
            _relabelled(candidate, positions), kinds,
        )
        for index, (candidate, components) in enumerate(tensors)
    ]


def _relabelled(tensor, positions):
    """`tensor` with slot labels ("s", k) moved to ("s", positions[k])."""

    def label(index):
        return ("s", positions[index[1]]) if index[0] == "s" else index

    return NamedTensor(tensor.n, tuple(
        Primitive(primitive.kind, tuple(map(label, primitive.indices)))
        for primitive in tensor.primitives
    ))


@functools.lru_cache(maxsize=None)
def _component_tensors(irreps, bases):
    """The invariant tensors of a product of irreps, as dicts that are
    shared by the factor tensors of every slot list (not to be modified)."""
    return tuple(dict(coefficients) for coefficients in singlet_coefficients(irreps, bases))


def _component_factor_tensors(factor, positions, irreps, bases):
    return [
        FactorTensor(factor, tuple(positions), index, components)
        for index, components in enumerate(_component_tensors(tuple(irreps), tuple(bases)))
    ]


def factor_tensors(slot_list, named=True):
    """Lists of FactorTensors, one list per simple factor with charged
    slots, or None if some factor has no invariants."""
    per_slot = []
    for slot in slot_list:
        irrep, basis = slot_irrep_and_basis(slot)
        per_slot.append([(factor, basis) for factor in factor_irreps(irrep)])

    factors = []
    for factor in range(len(per_slot[0])):
        charged = [
            (position, irreps[factor])
            for position, irreps in enumerate(per_slot)
            if not irreps[factor][0].is_singlet
        ]
        if not charged:
            continue
        positions = [position for position, _ in charged]
        irreps = [irrep for _, (irrep, _) in charged]
        bases = [basis for _, (_, basis) in charged]
        count = _singlet_count(irreps, bases)
        if count == 0:
            return None
        factors.append((factor, positions, irreps, bases, count))

    out = []
    for factor, positions, irreps, bases, count in factors:
        tensors = None
        n = special_unitary_rank(irreps[0].algebra)
        kinds = {p: index_type(i, b) for p, i, b in zip(positions, irreps, bases)}
        if named and n is not None and None not in kinds.values():
            tensors = _named_factor_tensors(factor, n, kinds, count)
            if tensors is None:
                warnings.warn(
                    "named tensors do not span the invariants of {}; using "
                    "components".format(slot_list)
                )
        if tensors is None:
            tensors = _component_factor_tensors(factor, positions, irreps, bases)
        out.append(tensors)
    return out


def gauge_structures(slot_list, named=True):
    if not slot_list:
        return []
    per_factor = factor_tensors(slot_list, named)
    if per_factor is None:
        return []
    return [GaugeStructure(tuple(choice)) for choice in itertools.product(*per_factor)]


def permute_key(key, positions, permutation):
    """Move the index of the slot at `position` to `permutation[position]`."""
    where = {position: n for n, position in enumerate(positions)}
    out = [None] * len(key)
    for position, index in zip(positions, key):
        out[where[permutation[position]]] = index
    return tuple(out)


def _phase_split(components):
    """(phase, {key: QQ element}) with the components equal to the phase
    (1 or i) times rational values, or None."""
    phase, out = None, {}
    for key, value in components.items():
        coefficient, unit = sp.sympify(value).as_coeff_Mul()
        if unit not in (sp.S.One, sp.I) or not coefficient.is_Rational:
            return None
        if phase is None:
            phase = unit
        elif unit != phase:
            return None
        out[key] = sp.QQ(int(coefficient.p), int(coefficient.q))
    return (phase or sp.S.One), out


class _TensorSpace:
    """Span of tensors {key: sympy value} with the same slots, with
    coordinates.

    When each tensor is a phase (1 or i) times a rational tensor, as named
    tensors on matrix units are, the linear algebra is done over Q with the
    rational tensors."""

    def __init__(self, components):
        self.components = components
        self._permutation_matrices = {}
        self.keys = sorted({key for tensor in components for key in tensor}, key=str)
        self.row_of = {key: row for row, key in enumerate(self.keys)}
        split = [_phase_split(tensor) for tensor in components]
        if None not in split:
            self.domain = sp.QQ
            self.phases = [phase for phase, _ in split]
            self.vectors = [vector for _, vector in split]
        else:
            self.domain = number_field(
                {value for tensor in components for value in tensor.values()}
            )
            self.phases = None
            convert = converter(self.domain)
            self.vectors = [
                {key: convert(value) for key, value in tensor.items()}
                for tensor in components
            ]
        self.matrix = self._columns(self.vectors)
        self.pivot_rows = self._independent_rows()
        self._pivot_index = {row: n for n, row in enumerate(self.pivot_rows)}
        self._inverse = self._rows(self.matrix, self.pivot_rows).to_dense().inv().to_sparse()
        # random combinations of the rows, to check coordinates (Freivalds)
        generator = random.Random(0)
        self._checks = [
            [generator.randint(1, 2**30) for _ in self.keys] for _ in range(2)
        ]
        self._solvers = {}

    def _independent_rows(self):
        """The first linearly independent rows of `matrix` (the pivots of
        the rref of its transpose), enough to determine coordinates."""
        rows = self.matrix.to_sparse().rep
        if self.domain == sp.QQ:
            add = _RationalRank().add
        else:
            rank = _IncrementalRank(self.domain)

            def add(vector):
                return rank.add_converted(dict(vector))

        out = []
        for row in range(len(self.keys)):
            if len(out) == len(self.components):
                break
            if row in rows and add(rows[row]):
                out.append(row)
        return out

    def _columns(self, vectors, domain=None):
        rows = {}
        for column, vector in enumerate(vectors):
            for key, value in vector.items():
                if key not in self.row_of:
                    raise ValueError("tensor not in the span of the gauge structures")
                rows.setdefault(self.row_of[key], {})[column] = value
        return DomainMatrix(rows, (len(self.keys), len(vectors)), domain or self.domain)

    def _rows(self, matrix, rows):
        rep = matrix.to_sparse().rep
        return DomainMatrix(
            {n: rep[row] for n, row in enumerate(rows) if row in rep},
            (len(rows), matrix.shape[1]),
            matrix.domain,
        )

    def _solver(self, domain):
        """(inverse of the pivot rows, check rows, their products with the
        matrix) over `domain`."""
        if domain not in self._solvers:
            checks = [[domain.convert(value) for value in row] for row in self._checks]
            matrix = self.matrix.convert_to(domain).to_sparse().rep
            checked = [[domain.zero] * len(self.components) for _ in checks]
            for row, entries in matrix.items():
                for column, value in entries.items():
                    for sums, check in zip(checked, checks):
                        sums[column] += check[row] * value
            self._solvers[domain] = (
                self._inverse.convert_to(domain),
                checks,
                DomainMatrix(checked, (len(checks), len(self.components)), domain),
            )
        return self._solvers[domain]

    def _solve(self, vectors, domain=None):
        """Coordinates (a DomainMatrix of columns) of vectors {key: element
        of `domain`, by default `self.domain`} in terms of `self.vectors`:
        from their components at the pivot rows, with all the components
        checked on two random combinations of the rows."""
        domain = domain or self.domain
        if domain == self.domain == sp.QQ:
            return self._solve_rational(vectors)
        inverse, checks, checked = self._solver(domain)
        row_of, pivot_index = self.row_of, self._pivot_index
        first, second = checks
        pivot_rows = {}
        sums = [[domain.zero] * len(vectors) for _ in checks]
        for column, vector in enumerate(vectors):
            first_sum = second_sum = domain.zero
            for key, value in vector.items():
                row = row_of.get(key)
                if row is None:
                    raise ValueError("tensor not in the span of the gauge structures")
                first_sum += first[row] * value
                second_sum += second[row] * value
                if row in pivot_index and value:
                    pivot_rows.setdefault(pivot_index[row], {})[column] = value
            sums[0][column], sums[1][column] = first_sum, second_sum
        shape = (len(self.pivot_rows), len(vectors))
        coordinates = (inverse * DomainMatrix(pivot_rows, shape, domain)).to_dense()
        if checked * coordinates != DomainMatrix(sums, (len(checks), len(vectors)), domain):
            raise ValueError("tensor not in the span of the gauge structures")
        return coordinates

    def _rational_solver(self):
        """`_solver` over Q, in integers: (columns of the inverse times
        its common denominator, that denominator, the products of the
        check rows with the matrix times their common denominator, that
        denominator)."""
        if None not in self._solvers:
            inverse = self._inverse.to_sparse().rep
            denominator = math.lcm(*(
                int(value.denominator) for row in inverse.values() for value in row.values()
            ))
            columns = [{} for _ in self.pivot_rows]
            for i, row in inverse.items():
                for j, value in row.items():
                    columns[j][i] = int(value.numerator) * (denominator // int(value.denominator))
            checked = [[sp.QQ.zero] * len(self.components) for _ in self._checks]
            for row, entries in self.matrix.to_sparse().rep.items():
                for column, value in entries.items():
                    for sums, check in zip(checked, self._checks):
                        sums[column] += check[row] * value
            common = math.lcm(*(int(value.denominator) for sums in checked for value in sums))
            checked = [
                [int(value.numerator) * (common // int(value.denominator)) for value in sums]
                for sums in checked
            ]
            self._solvers[None] = columns, denominator, checked, common
        return self._solvers[None]

    def _solve_rational(self, vectors):
        """`_solve` over Q, with integer arithmetic."""
        columns, denominator, checked, common = self._rational_solver()
        row_of, pivot_index = self.row_of, self._pivot_index
        first, second = self._checks
        rows = {}
        for column, vector in enumerate(vectors):
            if not vector:
                continue
            scale = math.lcm(*(int(value.denominator) for value in vector.values()))
            first_sum = second_sum = 0
            numerators = {}  # of the coordinates, over denominator * scale
            for key, value in vector.items():
                row = row_of.get(key)
                if row is None:
                    raise ValueError("tensor not in the span of the gauge structures")
                number = int(value.numerator) * (scale // int(value.denominator))
                first_sum += first[row] * number
                second_sum += second[row] * number
                if row in pivot_index:
                    for i, entry in columns[pivot_index[row]].items():
                        numerators[i] = numerators.get(i, 0) + entry * number
            for sums, expected in zip(checked, (first_sum, second_sum)):
                if sum(sums[i] * value for i, value in numerators.items()) != expected * common * denominator:
                    raise ValueError("tensor not in the span of the gauge structures")
            for i, value in numerators.items():
                if value:
                    rows.setdefault(i, {})[column] = sp.QQ(value, denominator * scale)
        return DomainMatrix(rows, (len(self.pivot_rows), len(vectors)), sp.QQ).to_dense()

    def _with_phases(self, coordinates, phases):
        """Coordinates of phases[k] * (vector k) in terms of the tensors,
        from the coordinates of the vectors in terms of `self.vectors`."""
        matrix = coordinates.to_Matrix()
        if self.phases is None:
            return matrix
        return sp.Matrix(
            matrix.rows, matrix.cols,
            lambda j, k: sp.expand(matrix[j, k] * phases[k] / self.phases[j]),
        )

    def coordinates(self, vectors):
        """Coordinates (as columns) of vectors {key: sympy value}."""
        if self.phases is None:
            convert = converter(self.domain)
            return self._solve([
                {key: convert(value) for key, value in vector.items()}
                for vector in vectors
            ]).to_Matrix()
        split = [_phase_split(vector) for vector in vectors]
        if None in split:
            domain = number_field(
                {value for vector in vectors for value in vector.values()} | {sp.I}
            )
            convert = converter(domain)
            return self._with_phases(self._solve(
                [{key: convert(value) for key, value in vector.items()} for vector in vectors],
                domain,
            ), [sp.S.One] * len(vectors))
        return self._with_phases(
            self._solve([vector for _, vector in split]), [phase for phase, _ in split]
        )

    def mapped(self, key_map, conjugate=False, key_sign=lambda key: 1):
        """Coordinates (as columns) of the tensors with their keys mapped by
        `key_map` (the components multiplied by the `key_sign` of the old
        key) and, with `conjugate`, their components conjugated."""
        if conjugate and self.phases is None:
            return self.coordinates([
                {key_map(key): key_sign(key) * sp.conjugate(value)
                 for key, value in tensor.items()}
                for tensor in self.components
            ])
        images = {}
        for key in self.keys:
            sign = key_sign(key)
            images[key] = (key_map(key), None if sign == 1 else self.domain.convert(sign))
        coordinates = self._solve([
            {
                image: value if sign is None else sign * value
                for key, value in vector.items() for image, sign in [images[key]]
            }
            for vector in self.vectors
        ])
        if self.phases is None:
            return coordinates.to_Matrix()
        phases = [sp.conjugate(p) if conjugate else p for p in self.phases]
        return self._with_phases(coordinates, phases)

    def permutation_matrix(self, images):
        """Coordinates (as columns) of the tensors with the index at place
        n of their keys moved to place images[n]."""
        if images not in self._permutation_matrices:
            order = [images.index(n) for n in range(len(images))]
            self._permutation_matrices[images] = self.mapped(
                lambda key: tuple(key[n] for n in order)
            )
        return self._permutation_matrices[images].copy()


# _TensorSpaces by the ids of the tensors they are made of (which they
# keep): the factor tensors of slot lists with the same fields, with any
# derivatives, share theirs
_TENSOR_SPACES = {}


class _FactorSpace:
    """The `_TensorSpace` of the tensors of one factor, at the positions of
    their slots."""

    def __init__(self, tensors):
        self.tensors = tensors
        self.positions = tensors[0].positions
        key = tuple(id(tensor.components) for tensor in tensors)
        if key not in _TENSOR_SPACES:
            _TENSOR_SPACES[key] = _TensorSpace([tensor.components for tensor in tensors])
        self.space = _TENSOR_SPACES[key]

    def coordinates(self, vectors):
        return self.space.coordinates(vectors)

    def mapped(self, key_map, conjugate=False, key_sign=lambda key: 1):
        return self.space.mapped(key_map, conjugate, key_sign)

    def permutation_matrix(self, permutation):
        """M with (the tensors with the slot at position p moved to
        permutation[p]) = sum_k M[k, j] (tensor k)."""
        where = {position: n for n, position in enumerate(self.positions)}
        return self.space.permutation_matrix(
            tuple(where[permutation[position]] for position in self.positions)
        )


class GaugeSpace:
    """The span of the gauge structures of a slot list: the tensor product
    of the spans of the factor tensors."""

    def __init__(self, structures):
        self.structures = structures
        self._permutation_matrices = {}
        self.factor_spaces = []
        for factor in range(len(structures[0].factors)):
            tensors = {st.factors[factor].index: st.factors[factor] for st in structures}
            self.factor_spaces.append(
                _FactorSpace([tensors[index] for index in sorted(tensors)])
            )

    def __len__(self):
        return len(self.structures)

    def transfer_matrix(self, target, permutation):
        """M with (g_j with the slot at position p moved to
        permutation[p]) = sum_k M[k, j] h_k, for the structures h_k of
        `target`, a GaugeSpace of a slot list with the same irreps at the
        moved positions (e.g. after renaming fields)."""
        out = sp.Matrix([[1]])
        if len(target.factor_spaces) != len(self.factor_spaces):
            raise ValueError("the gauge spaces have different factors")
        for space, target_space in zip(self.factor_spaces, target.factor_spaces):
            where = {position: n for n, position in enumerate(target_space.positions)}
            if sorted(where) != sorted(permutation[p] for p in space.positions):
                raise ValueError("the gauge spaces have different charged positions")

            def moved(key, space=space, where=where):
                out = [None] * len(key)
                for position, index in zip(space.positions, key):
                    out[where[permutation[position]]] = index
                return tuple(out)

            matrix = target_space.coordinates([
                {moved(key): value for key, value in tensor.components.items()}
                for tensor in space.tensors
            ])
            out = sp.kronecker_product(out, matrix)
        return out

    def permutation_matrix(self, permutation):
        """M with (permuted g_j) = sum_k M[k, j] g_k."""
        key = tuple(sorted(permutation.items()))
        if key not in self._permutation_matrices:
            out = sp.Matrix([[1]])
            for space in self.factor_spaces:
                out = sp.kronecker_product(out, space.permutation_matrix(permutation))
            self._permutation_matrices[key] = out
        return self._permutation_matrices[key]
