"""Explicit representation matrices (Chevalley basis) and invariant tensors
(generalized Clebsch-Gordan coefficients) of `basisgen.coefficients`, for
every family of simple algebras and for semisimple ones."""

import itertools
from fractions import Fraction

import numpy as np
import pytest
import sympy as sp

from basisgen import algebra, dual, irrep, singlet_coefficients, standard
from basisgen.coefficients import (
    cholesky,
    irrep_basis_labels,
    kronecker_sum,
    number_field,
    rational_ladder,
    rational_nullspace,
    zero_weight_labels,
    zero_weight_states,
)
from basisgen.radicals import RADICALS
from basisgen.representations import Irrep, IrrepCounter
from basisgen.weights import Weight

from test.extended import liealg
from test.extended.common import (
    cartan,
    case,
    dimension,
    irrep_cases,
    irreps_up_to,
    rep,
    simple,
    singlets,
    tiered,
)


def numeric(matrix):
    return np.array(sp.matrix2numpy(matrix, dtype=complex))


def numeric_matrices(irrep_, basis=standard):
    return [tuple(numeric(m) for m in triple) for triple in irrep_.matrices(basis)]


def chevalley_serre_errors(matrices, cartan_matrix, tolerance=1e-9):
    """Violations of [h_i, h_j] = 0, [e_i, f_j] = delta_ij h_i,
    [h_i, e_j] = A_ji e_j, [h_i, f_j] = -A_ji f_j and the Serre relations
    ad(e_i)^(1 - A_ji) e_j = 0 (and the same for f), A_ji = <alpha_j, alpha_i^vee>."""
    def commutator(x, y):
        return x @ y - y @ x

    def zero(x):
        return np.abs(x).max(initial=0) < tolerance

    errors = []
    for i, (e, f, h) in enumerate(matrices):
        for j, (e2, f2, h2) in enumerate(matrices):
            a = cartan_matrix[j][i]
            if not zero(commutator(h, h2)):
                errors.append(("hh", i, j))
            if not zero(commutator(e, f2) - (h if i == j else 0 * h)):
                errors.append(("ef", i, j))
            if not zero(commutator(h, e2) - a * e2):
                errors.append(("he", i, j))
            if not zero(commutator(h, f2) + a * f2):
                errors.append(("hf", i, j))
            if i != j:
                x, y = e2, f2
                for _ in range(1 - a):
                    x, y = commutator(e, x), commutator(f, y)
                if not zero(x) or not zero(y):
                    errors.append(("serre", i, j))
    return errors


@pytest.mark.parametrize("name, labels", irrep_cases(10, 80))
class TestIrrepMatrices:
    def test_chevalley_serre_relations(self, name, labels):
        irrep_ = rep(name, labels)
        matrices = numeric_matrices(irrep_)
        assert len(matrices) == simple(name).rank
        assert matrices[0][0].shape == (dimension(irrep_),) * 2
        assert chevalley_serre_errors(matrices, cartan(name)) == []

    def test_orthonormal_weight_basis(self, name, labels):
        """f = e^T (the basis is orthonormal, the representation unitary),
        h is diagonal with the weights of the basis labels, and the
        entries are real."""
        irrep_ = rep(name, labels)
        basis_labels = irrep_basis_labels(irrep_, standard)
        weights = [weight for weight, count in irrep_.weight_system for _ in range(count)]
        assert [label.weight for label in basis_labels] == weights
        assert len(set(basis_labels)) == len(basis_labels)
        for i, (e, f, h) in enumerate(irrep_.matrices(standard)):
            assert f == e.T
            assert h == sp.diag(*[weight[i] for weight in weights])
            assert all(entry.is_real for entry in e if entry != 0)

    def test_rational_basis(self, name, labels):
        """The matrices are rational in the basis |k>' = |k> / sqrt(s_k):
        e = e' sqrt(s_a / s_m) entry by entry and, with f' the adjoint of
        e' for the norms 1 / s_k, [e'_i, f'_j] = delta_ij h_i exactly."""
        irrep_ = rep(name, labels)
        raising, scales = rational_ladder(irrep_)
        size = dimension(irrep_)
        assert len(scales) == size and len(raising) == simple(name).rank
        assert all(isinstance(scale, Fraction) and scale > 0 for scale in scales)
        weights = [weight for weight, count in irrep_.weight_system for _ in range(count)]

        def product(first, second):
            """first second, for matrices {column: {row: value}}."""
            out = {}
            for column, entries in second.items():
                for middle, value in entries.items():
                    for row, other in first.get(middle, {}).items():
                        out[row, column] = out.get((row, column), 0) + other * value
            return out

        lowering = []
        for columns in raising:
            transposed = {}
            for a, column in columns.items():
                for m, value in column.items():
                    assert isinstance(value, Fraction) and value != 0
                    transposed.setdefault(m, {})[a] = value * scales[a] / scales[m]
            lowering.append(transposed)
        for i, e in enumerate(raising):
            for j, f in enumerate(lowering):
                commutator = product(e, f)
                for key, value in product(f, e).items():
                    commutator[key] = commutator.get(key, 0) - value
                commutator = {key: value for key, value in commutator.items() if value}
                expected = {(k, k): weights[k][i] for k in range(size) if weights[k][i]} if i == j else {}
                assert commutator == expected
        if size > 30:
            return
        for (e, _, _), columns in zip(irrep_.matrices(standard), raising):
            entries = {
                (m, a): sp.Rational(value.numerator, value.denominator)
                * sp.sqrt(sp.Rational(scales[a].numerator, scales[a].denominator)
                          / sp.Rational(scales[m].numerator, scales[m].denominator))
                for a, column in columns.items() for m, value in column.items()
            }
            assert e == sp.Matrix(size, size, lambda m, a: entries.get((m, a), 0))

    def test_dual_basis(self, name, labels):
        """The dual basis is minus the transpose: the same relations, with
        opposite weights."""
        irrep_ = rep(name, labels)
        standard_matrices = irrep_.matrices(standard)
        dual_matrices = irrep_.matrices(dual)
        for (e, f, h), (e2, f2, h2) in zip(standard_matrices, dual_matrices):
            assert (e2, f2, h2) == (-e.T, -f.T, -h.T)
        numeric_dual = [tuple(numeric(m) for m in triple) for triple in dual_matrices]
        # e and f exchange roles: (e*, f*, h*) = (-f, -e, -h) in the same basis
        swapped = [(-f, -e, -h) for e, f, h in numeric_dual]
        assert chevalley_serre_errors(swapped, cartan(name)) == []
        labels_ = irrep_basis_labels(irrep_, dual)
        assert all(label.signed_weight() == -label.weight for label in labels_)

    def test_exact_relations(self, name, labels):
        """[e_i, f_i] = h_i exactly (not only numerically), for small irreps."""
        irrep_ = rep(name, labels)
        if dimension(irrep_) > 16:
            pytest.skip("checked numerically")
        for e, f, h in irrep_.matrices(standard):
            assert (e * f - f * e - h).applyfunc(sp.expand) == sp.zeros(*h.shape)

    def test_irreducible(self, name, labels):
        """The only invariant of R x R^dual is delta (Schur's lemma), with
        the same value on every basis state."""
        irrep_ = rep(name, labels)
        (invariant,) = singlet_coefficients([irrep_, irrep_], [standard, dual])
        values = set()
        for (first, second), value in invariant.items():
            assert (first.weight, first.index) == (second.weight, second.index)
            values.add(sp.nsimplify(value))
        assert len(invariant) == dimension(irrep_)
        assert len(values) == 1 and values != {0}


SEMISIMPLE = [
    ("SU2 x SU2", "1 1"), ("SU3 x SU2", "1 0 1"), ("SU3 x SU2", "1 1 2"),
    ("SU2 x SU2 x SU2", "1 2 1"), ("A2 + G2", "1 0 0 1"), ("SO5 x Sp4", "0 1 1 0"),
    ("SU2 x SU3", "0 1 1"),
]


@pytest.mark.parametrize("group, weight", SEMISIMPLE)
class TestSemisimpleMatrices:
    def test_relations_and_commuting_factors(self, group, weight):
        irrep_ = irrep(group, weight)
        matrices = numeric_matrices(irrep_)
        offset = 0
        blocks = []
        for factor in irrep_.algebra:
            blocks.append((factor, matrices[offset:offset + factor.rank]))
            offset += factor.rank
        assert offset == len(matrices)
        for factor, block in blocks:
            assert chevalley_serre_errors(block, factor.cartan_matrix) == []
        for (_, first), (_, second) in itertools.combinations(blocks, 2):
            for x in itertools.chain.from_iterable(first):
                for y in itertools.chain.from_iterable(second):
                    assert np.abs(x @ y - y @ x).max() < 1e-12

    def test_labels_follow_matrices(self, group, weight):
        irrep_ = irrep(group, weight)
        for basis in (standard, dual):
            labels = irrep_basis_labels(irrep_, basis)
            assert len(labels) == dimension(irrep_) == len(set(labels))
            sign = 1 if basis == standard else -1
            for i, (_, _, h) in enumerate(irrep_.matrices(basis)):
                assert [h[n, n] for n in range(h.rows)] == [sign * label.weight[i] for label in labels]


# Invariant tensors


def tensor_of(irreps, bases, coefficients):
    """Dense array of an invariant tensor {labels: value}."""
    labels = [irrep_basis_labels(r, b) for r, b in zip(irreps, bases)]
    index = [{label: n for n, label in enumerate(slot)} for slot in labels]
    out = np.zeros([len(slot) for slot in labels], dtype=complex)
    for key, value in coefficients.items():
        out[tuple(index[k][label] for k, label in enumerate(key))] = complex(sp.N(value))
    return out


def variation(irreps, bases, tensor):
    """The largest component of X . tensor over the generators X."""
    worst = 0.0
    per_slot = [numeric_matrices(r, b) for r, b in zip(irreps, bases)]
    for root in range(len(per_slot[0])):
        for kind in range(3):
            total = np.zeros_like(tensor)
            for slot, matrices in enumerate(per_slot):
                total = total + np.moveaxis(
                    np.tensordot(matrices[root][kind], tensor, axes=([1], [slot])), 0, slot
                )
            worst = max(worst, np.abs(total).max(initial=0))
    return worst


def expected_count(irreps, bases):
    product = IrrepCounter([Irrep.singlet(irreps[0].algebra)])
    for irrep_, basis in zip(irreps, bases):
        product = product * (irrep_ if basis == standard else irrep_.conjugate)
    return singlets(product)


def check_invariants(irreps, bases=None):
    bases = bases or [standard] * len(irreps)
    invariants = singlet_coefficients(irreps, bases)
    assert len(invariants) == expected_count(irreps, bases)
    tensors = [tensor_of(irreps, bases, invariant) for invariant in invariants]
    for tensor in tensors:
        assert np.abs(tensor).max() > 1e-12
        assert variation(irreps, bases, tensor) < 1e-9 * max(1, np.abs(tensor).max())
    if tensors:
        stacked = np.array([tensor.ravel() for tensor in tensors])
        assert np.linalg.matrix_rank(stacked, tol=1e-9) == len(tensors)
    return invariants


@pytest.mark.parametrize("name, labels", irrep_cases(10, 40))
class TestQuadraticInvariants:
    def test_with_the_conjugate(self, name, labels):
        irrep_ = rep(name, labels)
        check_invariants([irrep_, irrep_.conjugate])
        check_invariants([irrep_.conjugate, irrep_])

    def test_with_the_dual_basis(self, name, labels):
        irrep_ = rep(name, labels)
        check_invariants([irrep_, irrep_], [standard, dual])
        check_invariants([irrep_, irrep_], [dual, standard])
        check_invariants([irrep_.conjugate, irrep_], [dual, dual])

    def test_form_symmetry(self, name, labels):
        """The invariant of R x R is symmetric for a real irrep and
        antisymmetric for a pseudoreal one; a complex irrep has none."""
        irrep_ = rep(name, labels)
        indicator = liealg.frobenius_schur_from_height(cartan(name), labels)
        invariants = check_invariants([irrep_, irrep_])
        if indicator == 0:
            assert invariants == []
            return
        (invariant,) = invariants
        form = tensor_of([irrep_, irrep_], [standard, standard], invariant)
        assert np.allclose(form.T, indicator * form)


CUBIC = [
    # default set
    ("SU2", ["2", "2", "2"], False), ("SU2", ["1", "1", "2"], False),
    ("SU2", ["3", "2", "1"], False), ("SU2", ["4", "2", "2"], False),
    ("SU3", ["1 0", "1 0", "1 0"], False), ("SU3", ["1 0", "0 1", "1 1"], False),
    ("SU3", ["2 0", "0 1", "0 1"], False), ("SO5", ["0 1", "0 1", "1 0"], False),
    ("Sp4", ["1 0", "1 0", "0 1"], False), ("G2", ["0 1", "0 1", "0 1"], False),
    ("SU4", ["1 0 0", "1 0 0", "0 1 0"], False),
    # extended
    ("SU3", ["1 1", "1 1", "1 1"], True), ("SU3", ["3 0", "1 1", "0 3"], True),
    ("SU3", ["2 0", "2 0", "2 0"], True), ("SU3", ["2 1", "1 1", "1 2"], True),
    ("SU4", ["0 1 0", "0 1 0", "1 0 1"], True), ("SU4", ["1 0 1", "1 0 1", "1 0 1"], True),
    ("SU5", ["0 1 0 0", "0 1 0 0", "1 0 0 0"], True), ("SU5", ["0 1 0 0", "0 0 0 1", "0 0 0 1"], True),
    ("SU5", ["1 0 0 1", "1 0 0 0", "0 0 0 1"], True),
    ("SO5", ["0 2", "0 2", "0 2"], True), ("SO5", ["1 0", "1 0", "0 2"], True),
    ("Sp4", ["2 0", "2 0", "2 0"], True), ("Sp6", ["1 0 0", "1 0 0", "0 1 0"], True),
    ("Sp6", ["0 0 1", "1 0 0", "0 1 0"], True),
    ("SO7", ["0 0 1", "0 0 1", "1 0 0"], True), ("SO7", ["1 0 0", "1 0 0", "0 1 0"], True),
    ("SO8", ["1 0 0 0", "0 0 1 0", "0 0 0 1"], True),
    ("SO9", ["0 0 0 1", "0 0 0 1", "1 0 0 0"], True),
    ("SO10", ["0 0 0 0 1", "0 0 0 0 1", "1 0 0 0 0"], True),
    ("SO10", ["0 0 0 0 1", "0 0 0 1 0", "0 1 0 0 0"], True),
    ("G2", ["0 1", "0 1", "1 0"], True), ("G2", ["1 0", "1 0", "1 0"], True),
    ("G2", ["0 2", "0 1", "0 1"], True),
    ("F4", ["0 0 0 1", "0 0 0 1", "0 0 0 1"], True),
    ("E6", ["1 0 0 0 0 0", "1 0 0 0 0 0", "1 0 0 0 0 0"], True),
    ("SU3 x SU2", ["1 0 1", "0 1 1", "1 1 2"], True),
    ("SU2 x SU2", ["1 1", "1 1", "2 2"], True),
    ("A2 + G2", ["1 0 0 1", "0 1 0 1", "1 1 1 0"], True),
]

QUARTIC = [
    ("SU2", ["1", "1", "1", "1"], False), ("SU2", ["2", "2", "2", "2"], False),
    ("SU2", ["1", "1", "2", "2"], False), ("SU3", ["1 0", "1 0", "0 1", "0 1"], False),
    ("SU3", ["1 0", "0 1", "1 1", "1 1"], True), ("SU3", ["1 1", "1 1", "1 1", "1 1"], True),
    ("SU3", ["1 0", "1 0", "1 0", "1 1"], True), ("SU2", ["3", "3", "3", "3"], True),
    ("SU2", ["4", "4", "2", "2"], True), ("SU4", ["1 0 0", "1 0 0", "1 0 0", "1 0 0"], True),
    ("SU4", ["0 1 0", "0 1 0", "0 1 0", "0 1 0"], True),
    ("SO5", ["0 1", "0 1", "0 1", "0 1"], True), ("SO5", ["1 0", "1 0", "1 0", "1 0"], True),
    ("Sp4", ["1 0", "1 0", "1 0", "1 0"], True), ("G2", ["0 1", "0 1", "0 1", "0 1"], True),
    ("SO7", ["0 0 1", "0 0 1", "0 0 1", "0 0 1"], True),
    ("SU5", ["0 1 0 0", "0 1 0 0", "0 1 0 0", "0 0 0 1"], True),
    ("SO10", ["0 0 0 0 1", "0 0 0 0 1", "0 0 0 0 1", "0 0 0 0 1"], True),
    ("SU3 x SU2", ["1 0 1", "1 0 1", "1 0 1", "0 0 1"], True),
    ("SU2 x SU2", ["1 1", "1 1", "1 1", "1 1"], True),
]


def _id(group, weights, *_):
    return "%s:%s" % (group, "x".join("[%s]" % w.replace(" ", ",") for w in weights))


@pytest.mark.parametrize("group, weights", [
    case(group, weights, ext=ext, id=_id(group, weights)) for group, weights, ext in CUBIC + QUARTIC
])
class TestHigherInvariants:
    def test_invariants(self, group, weights):
        irreps = [irrep(group, weight) for weight in weights]
        check_invariants(irreps)

    def test_mixed_bases(self, group, weights):
        """A slot in the dual basis of the conjugate irrep carries the same
        representation: the same number of invariants."""
        irreps = [irrep(group, weight) for weight in weights]
        flipped = [irreps[0].conjugate] + irreps[1:]
        bases = [dual] + [standard] * (len(irreps) - 1)
        check_invariants(flipped, bases)

    def test_zero_weight_states(self, group, weights):
        irreps = [irrep(group, weight) for weight in weights]
        bases = [standard] * len(irreps)
        states, labels = zero_weight_states(irreps, bases)
        indices, old_labels = zero_weight_labels(irreps, bases)
        assert [tuple(label) for label in old_labels] == labels
        sizes = [dimension(r) for r in irreps]
        flat = [int(np.ravel_multi_index(state, sizes)) for state in states]
        assert flat == indices
        for invariant in singlet_coefficients(irreps, bases):
            assert set(invariant) <= set(labels)


class TestNoInvariants:
    @pytest.mark.parametrize("group, weights", [
        ("SU2", ["1"]), ("SU2", ["1", "2"]), ("SU3", ["1 0", "1 0"]), ("SU3", ["1 0", "1 1"]),
        ("SU2", ["1", "1", "1"]), ("G2", ["0 1", "1 0"]), ("SU3 x SU2", ["1 0 1", "0 1 0"]),
    ])
    def test_empty(self, group, weights):
        irreps = [irrep(group, weight) for weight in weights]
        assert singlet_coefficients(irreps) == []
        assert expected_count(irreps, [standard] * len(irreps)) == 0

    def test_singlets(self):
        one = irrep("SU3", "0 0")
        (invariant,) = singlet_coefficients([one])
        assert list(invariant.values()) == [1]
        (invariant,) = singlet_coefficients([one, one, one])
        assert list(invariant.values()) == [1]
        three = irrep("SU3", "1 0")
        assert len(singlet_coefficients([one, three, three.conjugate])) == 1

    def test_default_bases(self):
        two = irrep("SU2", "1")
        assert singlet_coefficients([two, two]) == singlet_coefficients([two, two], [standard, standard])

    def test_doublet_epsilon(self):
        two = irrep("SU2", "1")
        (invariant,) = singlet_coefficients([two, two])
        values = {tuple(tuple(label.weight) for label in key): value for key, value in invariant.items()}
        assert values[((1,), (-1,))] == -values[((-1,), (1,))] != 0
        assert len(values) == 2

    @pytest.mark.parametrize("irreps", [[], ["trivial", "trivial"]])
    def test_degenerate_inputs(self, irreps):
        irreps = [irrep("", "") for _ in irreps]
        assert len(singlet_coefficients(irreps)) == 1


class TestLinearAlgebra:
    def test_cholesky(self):
        for matrix in [
            sp.Matrix([[4, 2], [2, 3]]),
            sp.Matrix([[2, 1, 0], [1, 2, 1], [0, 1, 2]]),
            sp.Matrix([[1, 1], [1, 1]]),  # rank 1: the zero column is removed
            sp.Matrix([[0, 0], [0, 5]]),
            sp.Matrix([[3]]),
        ]:
            factor = cholesky(matrix)
            assert (factor * factor.T - matrix).applyfunc(sp.simplify) == sp.zeros(*matrix.shape)
            assert factor.cols == matrix.rank()

    def test_kronecker_sum(self):
        a, b = sp.Matrix([[1, 2], [3, 4]]), sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
        expected = sp.kronecker_product(a, sp.eye(3)) + sp.kronecker_product(sp.eye(2), b)
        assert kronecker_sum([a, b]).extract(range(6), range(6)) == expected
        assert kronecker_sum([a]).shape == (2, 2)

    def test_number_field(self):
        assert number_field([1, sp.Rational(1, 2)]) == sp.QQ
        assert number_field([sp.I, 2]) == sp.QQ_I
        field = number_field([sp.sqrt(2), sp.sqrt(3) / 2, 1])
        for value in (sp.sqrt(2), sp.sqrt(3), sp.sqrt(6)):
            assert field.to_sympy(field.from_sympy(value)) == value
        mixed = number_field([sp.sqrt(2) * sp.I])
        assert mixed.to_sympy(mixed.from_sympy(sp.I * sp.sqrt(2))) == sp.I * sp.sqrt(2)
        assert field == mixed == RADICALS

    def test_rational_nullspace(self):
        """Vectors with 1 at their free column and 0 at the others, as
        (free column, {pivot column: value})."""
        half = Fraction(1, 2)
        rows = [{0: Fraction(1), 1: half}, {1: Fraction(1), 2: Fraction(-1)}, {0: Fraction(2), 2: Fraction(1)}]
        assert rational_nullspace(rows, 3) == [(2, {0: -half, 1: 1})]
        assert rational_nullspace(rows, 5) == [(2, {0: -half, 1: 1}), (3, {}), (4, {})]
        assert rational_nullspace([], 2) == [(0, {}), (1, {})]
        assert rational_nullspace([{0: Fraction(1)}, {1: Fraction(3)}], 2) == []
        assert rational_nullspace([{1: Fraction(2), 2: Fraction(3)}], 3) == [(0, {}), (2, {1: Fraction(-3, 2)})]
