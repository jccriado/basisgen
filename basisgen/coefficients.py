from __future__ import annotations

import functools
from fractions import Fraction
from functools import reduce
from itertools import product
from operator import add, mul

from basisgen.algebras import SimpleAlgebra
from basisgen.irrep_bases import IrrepBasis
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS, CoercionFailed, exact_number

try:
    from sympy.polys.matrices import DomainMatrix
except ImportError:
    DomainMatrix = None


def _ldl(matrix):
    """L, D with matrix = L D L^T, for a positive semidefinite matrix of
    Fractions (list of lists); the columns of L with D = 0 are zero."""
    n = len(matrix)
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for i in range(n):
        L[i][i] = Fraction(1)
        for j in range(i):
            if D[j] == 0:
                continue
            s = sum(L[i][k] * L[j][k] * D[k] for k in range(j))
            L[i][j] = (matrix[i][j] - s) / D[j]
        D[i] = matrix[i][i] - sum(L[i][k] ** 2 * D[k] for k in range(i))
    return L, D


@functools.lru_cache(maxsize=None)
def rational_ladder(irrep):
    """The raising operators of an irrep of a simple algebra in a rational
    basis, and its relation to the orthonormal weight basis.

    Returns (e, scales): e[i] = {column: {row: Fraction}} for the simple
    root i, and positive Fractions scales[k], with the matrices in the
    orthonormal basis given by

        X[m, a] = X'[m, a] sqrt(scales[a] / scales[m]).

    The basis is built top-down from the highest weight: at each weight,
    M = E E^T for the transitions E to the weights above, with M known
    from [e_i, f_j] = delta_ij h_i. E is the Cholesky factor of M,
    L sqrt(D) in terms of its decomposition M = L D L^T, which is
    rational: L gives the rational basis, and D the scales of its states
    (their squared norms are 1 / scales[k]). The numbers of the invariant
    tensors are then rational up to one square root in each component
    (`_singlet_coefficients`).
    """
    roots = irrep.algebra.simple_roots
    spans = {}
    total = 0
    for weight, dim in irrep.weight_system:
        spans[weight] = range(total, total + dim)
        total += dim
    e = [dict() for _ in roots]
    scales = [None] * total
    scales[0] = Fraction(1)
    for weight in list(spans)[1:]:
        parents = [
            (i, weight + root, state)
            for i, root in enumerate(roots)
            for state in spans.get(weight + root, ())
        ]
        size = len(parents)
        M = [[Fraction(0)] * size for _ in range(size)]
        for x, (p, p_weight, a) in enumerate(parents):
            for y, (q, _, b) in enumerate(parents):
                first, second = e[q].get(a), e[p].get(b)
                if first and second:
                    if len(second) < len(first):
                        first, second = second, first
                    M[x][y] = sum(
                        (value * second[m] / scales[m] for m, value in first.items() if m in second),
                        Fraction(0),
                    )
            M[x][x] += Fraction(p_weight[p]) / scales[a]
        L, D = _ldl(M)
        columns = [k for k in range(size) if D[k] != 0]
        for state, k in zip(spans[weight], columns):
            scales[state] = D[k]
            for x, (p, _, a) in enumerate(parents):
                if L[x][k]:
                    e[p].setdefault(state, {})[a] = L[x][k] * scales[a]
    return e, scales


def _sqrt(value):
    return sp.sqrt(sp.Rational(value.numerator, value.denominator))


@functools.lru_cache(maxsize=None)
def _standard_matrices(irrep):
    e_rational, scales = rational_ladder(irrep)
    size = len(scales)
    weights = [weight for weight, dim in irrep.weight_system for _ in range(dim)]
    out = []
    for root_index, columns in enumerate(e_rational):
        entries = {
            (m, a): sp.Rational(value.numerator, value.denominator) * _sqrt(scales[a] / scales[m])
            for a, column in columns.items()
            for m, value in column.items()
        }
        e = sp.ImmutableSparseMatrix(size, size, entries)
        h = sp.ImmutableSparseMatrix(
            size, size, {(k, k): weight[root_index] for k, weight in enumerate(weights)}
        )
        out.append((e, e.T, h))
    return out


def _simple_irrep_matrices(self, basis):
    out = [tuple(sp.Matrix(m) for m in triple) for triple in _standard_matrices(self)]

    if basis == IrrepBasis.DUAL:
        out = [(-e.T, -f.T, -h.T) for e, f, h in out]

    return out


def irrep_matrices(irrep, basis):
    if isinstance(irrep.algebra, SimpleAlgebra):
        return _simple_irrep_matrices(irrep, basis)

    def pad(matrix, left, right):
        return sp.diag(sp.zeros(left, left), matrix, sp.zeros(right, right))

    out = []
    split_matrices = [_simple_irrep_matrices(irrep, basis) for irrep in irrep.split()]
    if not split_matrices:  # the trivial algebra: no simple roots
        return out
    total = reduce(mul, (m[0][0].shape[0] for m in split_matrices))
    left = 1

    for simple_matrices in split_matrices:
        increment = simple_matrices[0][0].shape[0]
        right = total // left // increment

        for e_block, f_block, h_block in simple_matrices:
            e = sp.kronecker_product(sp.eye(left), e_block, sp.eye(right))
            f = sp.kronecker_product(sp.eye(left), f_block, sp.eye(right))
            h = sp.kronecker_product(sp.eye(left), h_block, sp.eye(right))
            out.append((e, f, h))

        left *= increment

    return out


class IrrepBasisLabel:
    def __init__(self, weight, index, basis):
        self.weight = weight
        self.index = index
        self.basis = basis

    def __eq__(self, other):
        return (
            self.weight == other.weight
            and self.index == other.index
            and self.basis == other.basis
        )

    def __hash__(self):
        # labels are the keys of every tensor: hash them once
        try:
            return self._hash
        except AttributeError:
            self._hash = hash((self.weight, self.index, self.basis))
            return self._hash

    def __getstate__(self):  # hashes of text change from one run to another
        return {k: v for k, v in self.__dict__.items() if k != "_hash"}

    def __str__(self):
        out = str(self.weight)

        if self.index is not None:
            out += f"_{self.index}"

        if self.basis == IrrepBasis.DUAL:
            out += "*"

        return out

    __repr__ = __str__

    def signed_weight(self):
        return (-1) ** (self.basis == IrrepBasis.DUAL) * self.weight


def remove_zero_cols(matrix: sp.Matrix) -> sp.Matrix:
    n = matrix.shape[0]
    cols = [j for j in range(n) if any(matrix[i, j] != 0 for i in range(n))]
    return matrix[:, cols]


def cholesky(A: sp.Matrix) -> sp.Matrix:
    n = A.shape[0]
    L = sp.eye(n)
    D = sp.zeros(n, n)

    for i in range(n):
        for j in range(i):
            if D[j, j] == 0:
                L[i, j] = 0
                continue

            s = sum(L[i, k] * L[j, k] * D[k, k] for k in range(j))
            L[i, j] = (A[i, j] - s) / D[j, j]

        s = sum(L[i, k] * L[i, k] * D[k, k] for k in range(i))
        D[i, i] = A[i, i] - s

    return remove_zero_cols(L @ sp.sqrt(D))


def simplified(value):
    """The canonical form of an exact number
    (`basisgen.radicals.exact_number`)."""
    return exact_number(value)


def sparse_rows(matrix):
    """{row: [(column, entry)]} with the non-zero entries of a sympy
    matrix, by increasing column (reading its entries one by one is slow)."""
    rows = {}
    for (row, column), entry in sorted(matrix.todok().items()):
        if entry != 0:
            rows.setdefault(row, []).append((column, entry))
    return rows


def sparse_columns(matrix):
    """{column: [(row, entry)]} with the non-zero entries of a sympy
    matrix, by increasing row."""
    columns = {}
    for (row, column), entry in sorted(matrix.todok().items()):
        if entry != 0:
            columns.setdefault(column, []).append((row, entry))
    return columns


def kronecker_sum(matrices):
    if not matrices:
        return sp.Matrix([[0]])

    rest = kronecker_sum(matrices[1:])
    left = sp.kronecker_product(matrices[0], sp.eye(rest.shape[0]))
    right = sp.kronecker_product(sp.eye(matrices[0].shape[0]), rest)

    return left + right


def irrep_basis_labels(irrep, basis):
    """Labels of the basis states, in the order of `irrep_matrices`."""
    if not isinstance(irrep.algebra, SimpleAlgebra):
        # Kronecker product of the simple factors' bases
        out = []
        for labels in product(
            *(irrep_basis_labels(factor, basis) for factor in irrep.split())
        ):
            weight = reduce(lambda w, label: w.concat(label.weight), labels[1:], labels[0].weight)
            indices = tuple(label.index for label in labels)
            index = None if all(i is None for i in indices) else indices
            out.append(IrrepBasisLabel(weight, index, basis))
        return out

    out = []

    for weight, dim in irrep.weight_system:
        if dim == 1:
            out.append(IrrepBasisLabel(weight, None, basis))
            continue

        for index in range(dim):
            out.append(IrrepBasisLabel(weight, index, basis))

    return out


def zero_weight_labels(irreps, bases):
    out_indices = []
    out_labels = []
    individual_labels = map(irrep_basis_labels, irreps, bases)

    for index, labels in enumerate(product(*individual_labels)):
        total_weight = reduce(add, map(IrrepBasisLabel.signed_weight, labels))

        if all(component == 0 for component in total_weight.components):
            out_indices.append(index)
            out_labels.append(labels)

    return out_indices, out_labels


class SingletCoefficients(dict):
    @staticmethod
    def _show_item(label, coeff):
        label_str = " ".join(str(sublabel) for sublabel in label)
        return f"{coeff} {label_str}"

    def __str__(self):
        return "\n".join(
            SingletCoefficients._show_item(label, coeff)
            for label, coeff in self.items()
            if coeff != 0
        )

    __repr__ = __str__

    def as_vector(self):
        return sp.Matrix(list(self.values()))

    @property
    def individual_labels(self):
        pass


@functools.lru_cache(maxsize=None)
def _rational_raising(irrep, basis):
    """(raising operators, scales) of an irrep in a basis, over Q: per
    simple root, {column: [(row, Fraction)]} in the rational basis of
    `rational_ladder` (of the simple factors); a tensor c' annihilated by
    them gives the invariant c = c' sqrt(product of the scales of its
    indices) of the orthonormal bases."""
    if not isinstance(irrep.algebra, SimpleAlgebra):
        factors = [_rational_raising(factor, basis) for factor in irrep.split()]
        sizes = [len(scales) for _, scales in factors]
        total = reduce(mul, sizes)
        scales = [reduce(mul, choice) for choice in product(*(scales for _, scales in factors))]
        operators = []
        left = 1
        for (factor_operators, _), size in zip(factors, sizes):
            right = total // left // size
            for columns in factor_operators:
                operator = {}
                for before in range(left):
                    for after in range(right):
                        for column, entries in columns.items():
                            operator[(before * size + column) * right + after] = [
                                ((before * size + row) * right + after, value)
                                for row, value in entries
                            ]
                operators.append(operator)
            left *= size
        return operators, scales

    e, scales = rational_ladder(irrep)
    if basis == IrrepBasis.STANDARD:
        return (
            [{a: list(column.items()) for a, column in columns.items()} for columns in e],
            [1 / scale for scale in scales],
        )
    # dual basis: X -> -X^T
    operators = []
    for columns in e:
        transposed = {}
        for a, column in columns.items():
            for m, value in column.items():
                transposed.setdefault(m, []).append((a, -value))
        operators.append(transposed)
    return operators, list(scales)


def zero_weight_states(irreps, bases):
    """Index tuples (and labels) of the product states with zero weight."""
    labels = [irrep_basis_labels(irrep, basis) for irrep, basis in zip(irreps, bases)]
    weights = [
        [label.signed_weight().components for label in irrep_labels]
        for irrep_labels in labels
    ]
    rank = len(weights[0][0])

    out = []

    def recurse(k, indices, total):
        if k == len(irreps):
            if not any(total):
                out.append(tuple(indices))
            return
        for index, weight in enumerate(weights[k]):
            indices.append(index)
            recurse(k + 1, indices, [t + w for t, w in zip(total, weight)])
            indices.pop()

    recurse(0, [], [0] * rank)
    return out, [tuple(labels[k][i] for k, i in enumerate(state)) for state in out]


@functools.lru_cache(maxsize=None)
def _singlet_coefficients(irreps, bases):
    states, labels = zero_weight_states(irreps, bases)
    if not states:
        return []
    column_of = {state: column for column, state in enumerate(states)}
    data = [_rational_raising(irrep, basis) for irrep, basis in zip(irreps, bases)]

    # Invariance: e_i c = 0 for every simple root i (a zero-weight vector
    # annihilated by the raising operators is a highest-weight vector of
    # weight 0: a singlet). Rows are labelled by the image states. The
    # linear algebra is done over Q, in the rational bases.
    rows = {}
    for root_index in range(irreps[0].algebra.rank):
        for state, column in column_of.items():
            for k, index in enumerate(state):
                for image, value in data[k][0][root_index].get(index, ()):
                    row = rows.setdefault((root_index, state[:k] + (image,) + state[k + 1:]), {})
                    row[column] = row.get(column, 0) + value

    scales = []
    for state in states:
        scale = Fraction(1)
        for k, index in enumerate(state):
            scale *= data[k][1][index]
        scales.append(scale)

    out = []
    for free, vector in rational_nullspace(list(rows.values()), len(states)):
        coefficients = {free: sp.S.One}
        for pivot, value in vector.items():
            coefficients[pivot] = (
                sp.Rational(int(value.numerator), int(value.denominator))
                * _sqrt(scales[pivot] / scales[free])
            )
        out.append(SingletCoefficients({
            labels[column]: coefficients[column] for column in sorted(coefficients)
        }))
    return out


def rational_nullspace(rows, n_columns):
    """Basis of the null space of a rational matrix with rows {column:
    Fraction}: [(free column, {pivot column: value})], each vector with 1
    at its free column and 0 at the other free columns."""
    QQ = sp.QQ
    matrix = DomainMatrix(
        {
            n: {column: QQ(value.numerator, value.denominator) for column, value in row.items() if value}
            for n, row in enumerate(rows)
        },
        (len(rows), n_columns),
        QQ,
    )
    reduced, pivots = matrix.rref()
    reduced = reduced.to_sparse().rep
    pivot_columns = set(pivots)
    vectors = {free: {} for free in range(n_columns) if free not in pivot_columns}
    for row, pivot in enumerate(pivots):
        for column, value in reduced.get(row, {}).items():
            if column != pivot:
                vectors[column][pivot] = -value
    return sorted(vectors.items())


def number_field(entries):
    """A field with all the given entries: Q, Q(i) (the Gaussian
    rationals), or `radicals.RADICALS` for sums of square roots of
    rationals (any other number: an algebraic field of sympy, slow)."""
    entries = [sp.sympify(entry) for entry in entries]
    radical = False
    imaginary = False
    for entry in entries:
        if entry.is_Rational:
            continue
        if entry.has(sp.Pow):
            radical = True
        elif entry.has(sp.I):
            imaginary = True
    if not radical:
        return sp.QQ_I if imaginary else sp.QQ
    try:
        for entry in entries:
            RADICALS.from_sympy(entry)
        return RADICALS
    except CoercionFailed:
        pass
    roots = set()
    for entry in entries:
        roots.update(
            atom for atom in entry.atoms(sp.Pow) if atom.exp == sp.Rational(1, 2)
        )
        if entry.has(sp.I):
            roots.add(sp.I)
    return sp.QQ.algebraic_field(*sorted(roots, key=str))


def converter(domain):
    """Memoized conversion of sympy numbers into elements of `domain`
    (slow for algebraic fields)."""
    if domain == RADICALS:
        def convert(value):
            return domain.from_sympy(sp.sympify(value))

        return convert

    cache = {}

    def convert(value):
        value = sp.sympify(value)
        if value not in cache:
            cache[value] = domain.from_sympy(sp.expand(value))
        return cache[value]

    return convert


def singlet_coefficients(irreps, bases=None):
    """Basis of invariant tensors of the product of `irreps` (of one
    algebra) in `bases`: one `"standard"` or `"dual"` (or `IrrepBasis`) per
    irrep, all standard by default."""
    from basisgen.representations import Irrep

    if isinstance(irreps, Irrep):
        raise TypeError(
            "singlet_coefficients needs a list of irreps ([a, b, ...]), not one "
            "irrep: {}".format(irreps)
        )
    irreps = list(irreps)
    if not all(isinstance(irrep, Irrep) for irrep in irreps):
        raise TypeError("singlet_coefficients needs irreps (made with basisgen.irrep)")
    if irreps and any(irrep.algebra != irreps[0].algebra for irrep in irreps):
        raise ValueError(
            "the irreps must be of one algebra: {}".format(
                ", ".join(sorted({str(irrep.algebra) for irrep in irreps}))
            )
        )
    if bases is None:
        bases = [IrrepBasis.STANDARD for _ in irreps]
    if isinstance(bases, (str, IrrepBasis)):
        raise ValueError("bases needs one 'standard' or 'dual' per irrep")
    bases = [IrrepBasis.of(basis) for basis in bases]
    if len(bases) != len(irreps):
        raise ValueError(
            "bases needs one 'standard' or 'dual' per irrep: {} for {} irreps".format(
                len(bases), len(irreps)
            )
        )
    if not irreps or any(irrep.algebra.rank == 0 for irrep in irreps):
        # no fields, or no gauge group: the only invariant is the number 1
        return [SingletCoefficients({(): sp.S.One})]
    return [
        SingletCoefficients(coefficients)
        for coefficients in _singlet_coefficients(tuple(irreps), tuple(bases))
    ]
