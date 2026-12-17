"""Invariant forms, real bases and gauge structures, for every family of
simple algebras."""

import itertools

import numpy as np
import pytest
import sympy as sp

from basisgen import irrep
from basisgen.explicit import SlotList
from basisgen.gauge_structures import gauge_structures
from basisgen.irrep_bases import IrrepBasis
from basisgen.reality import (
    COMPLEX,
    PSEUDOREAL,
    REAL,
    check_real_field,
    invariant_form,
    product_real_basis,
    real_basis,
    reality,
)

from test.extended import pipeline
from test.extended.common import case, rep
from test.extended.fields import make_field

# (group, Dynkin labels, dimension, extended)
REAL_IRREPS = [
    ("SU2", "2", 3, False), ("SU2", "4", 5, False), ("SU2", "6", 7, True), ("SU3", "1 1", 8, False),
    ("SU3", "2 2", 27, True), ("SU4", "0 1 0", 6, False), ("SU4", "1 0 1", 15, True), ("SU4", "0 2 0", 20, True),
    ("SU5", "1 0 0 1", 24, True), ("SO5", "1 0", 5, False), ("SO5", "0 2", 10, False), ("SO5", "2 0", 14, True),
    ("SO7", "1 0 0", 7, False), ("SO7", "0 0 1", 8, False), ("SO7", "0 1 0", 21, True),
    ("SO8", "1 0 0 0", 8, False), ("SO8", "0 0 1 0", 8, True), ("SO8", "0 0 0 1", 8, True),
    ("SO8", "0 1 0 0", 28, True), ("SO9", "1 0 0 0", 9, True), ("SO9", "0 0 0 1", 16, True),
    ("SO10", "1 0 0 0 0", 10, True), ("Sp4", "0 1", 5, False), ("Sp4", "2 0", 10, True),
    ("Sp6", "0 1 0", 14, True), ("Sp6", "2 0 0", 21, True), ("G2", "0 1", 7, False), ("G2", "1 0", 14, True),
    ("F4", "0 0 0 1", 26, True),
]
PSEUDOREAL_IRREPS = [
    ("SU2", "1", 2, False), ("SU2", "3", 4, False), ("SU2", "5", 6, True), ("Sp4", "1 0", 4, False),
    ("Sp4", "1 1", 16, True), ("SO5", "0 1", 4, False), ("Sp6", "1 0 0", 6, False), ("Sp6", "0 0 1", 14, True),
    ("SU6", "0 0 1 0 0", 20, True), ("Sp8", "1 0 0 0", 8, True), ("SO11", "0 0 0 0 1", 32, True),
]
COMPLEX_IRREPS = [
    ("SU3", "1 0"), ("SU3", "2 0"), ("SU3", "2 1"), ("SU4", "1 0 0"), ("SU5", "0 1 0 0"), ("SO10", "0 0 0 0 1"),
    ("E6", "1 0 0 0 0 0"), ("SO6", None),
]


def cases(table):
    return [case(group, labels, dim, ext=ext, id="%s %d" % (group, dim)) for group, labels, dim, ext in table]


def numeric(matrix):
    return np.array(sp.matrix2numpy(sp.Matrix(matrix), dtype=complex))


def generators(irrep_):
    return [tuple(numeric(m) for m in triple) for triple in irrep_.matrices(IrrepBasis.STANDARD)]


class TestInvariantForms:
    @pytest.mark.parametrize("group, labels, dim", cases(REAL_IRREPS) + cases(PSEUDOREAL_IRREPS))
    def test_form(self, group, labels, dim):
        """J is orthogonal, symmetric (real irreps) or antisymmetric
        (pseudoreal), and invariant: M J + J M^T = 0."""
        irrep_ = irrep(group, labels)
        kind = reality(irrep_)
        assert kind == (REAL if (group, labels, dim) in [c[:3] for c in REAL_IRREPS] else PSEUDOREAL)
        form = numeric(invariant_form(irrep_))
        assert form.shape == (dim, dim)
        assert np.allclose(form @ form.T, np.eye(dim))
        assert np.allclose(form.T, form if kind == REAL else -form)
        for triple in generators(irrep_):
            for m in triple:
                assert np.allclose(m @ form + form @ m.T, 0)

    @pytest.mark.parametrize("group, labels, dim", cases(REAL_IRREPS))
    def test_real_basis(self, group, labels, dim):
        """U is unitary, U^T U = J, and in the real basis the generators of
        the compact form (e - f, i (e + f), i h) are real antisymmetric
        matrices."""
        irrep_ = irrep(group, labels)
        u = numeric(real_basis(irrep_))
        assert np.allclose(u @ u.conj().T, np.eye(dim))
        assert np.allclose(u.T @ u, numeric(invariant_form(irrep_)))
        for e, f, h in generators(irrep_):
            assert np.allclose(f, e.conj().T)  # orthonormal weight basis
            for generator in (e - f, 1j * (e + f), 1j * h):
                rotated = u @ generator @ u.conj().T
                assert np.allclose(rotated.imag, 0, atol=1e-9)
                assert np.allclose(rotated, -rotated.T, atol=1e-9)

    @pytest.mark.parametrize("group, labels, dim", cases(PSEUDOREAL_IRREPS))
    def test_no_real_basis(self, group, labels, dim):
        with pytest.raises(ValueError, match="pseudoreal"):
            real_basis(irrep(group, labels))
        with pytest.raises(ValueError, match="pseudoreal"):
            check_real_field("X", [irrep(group, labels)])

    @pytest.mark.parametrize("group, labels", [c for c in COMPLEX_IRREPS if c[1]])
    def test_complex(self, group, labels):
        irrep_ = irrep(group, labels)
        assert reality(irrep_) == COMPLEX
        for function in (invariant_form, real_basis):
            with pytest.raises(ValueError, match="complex"):
                function(irrep_)
        with pytest.raises(ValueError, match="complex"):
            check_real_field("X", [irrep_])

    def test_real_fields_of_products(self):
        doublet, triplet, quartet = irrep("SU2", "1"), irrep("SU2", "2"), irrep("SU2", "3")
        check_real_field("X", [])
        check_real_field("X", [triplet])
        check_real_field("X", [doublet, quartet])
        check_real_field("X", [doublet, triplet, doublet])
        check_real_field("X", [doublet] * 4)
        for irreps in ([doublet], [doublet, triplet], [doublet] * 3, [triplet, irrep("SU3", "1 0")]):
            with pytest.raises(ValueError):
                check_real_field("X", irreps)


PRODUCTS = [
    ([("SU2", "1"), ("SU2", "1")], False), ([("SU2", "3"), ("SU2", "1")], False),
    ([("SU2", "1"), ("Sp4", "1 0")], False), ([("SU2", "2"), ("SU2", "2")], False),
    ([("SU2", "1"), ("SU2", "2"), ("SU2", "1")], True), ([("SU2", "1")] * 4, True),
    ([("Sp4", "1 0"), ("SO5", "0 1")], True), ([("SU2", "3"), ("SU2", "3")], True),
    ([("Sp6", "1 0 0"), ("SU2", "1")], True), ([("SU2", "4"), ("SO5", "1 0")], True),
]


class TestProductRealBases:
    @pytest.mark.parametrize("irreps", [
        case(irreps, ext=ext, id=" x ".join("%s[%s]" % i for i in irreps)) for irreps, ext in PRODUCTS
    ])
    def test_product(self, irreps):
        forms = tuple(sp.ImmutableMatrix(invariant_form(irrep(*i))) for i in irreps)
        u = numeric(product_real_basis(forms))
        form = np.array([[1]])
        for factor in forms:
            form = np.kron(form, numeric(factor))
        assert np.allclose(u @ u.conj().T, np.eye(len(form)))
        assert np.allclose(u.T @ u, form)
        # a real field: X^* = J X; its components in the real basis are real
        rng = np.random.default_rng(0)
        x = rng.normal(size=len(form)) + 1j * rng.normal(size=len(form))
        x = x + form @ x.conj()
        assert np.allclose(x.conj(), form @ x)
        assert np.allclose((u @ x).imag, 0)

    def test_odd_number_of_pseudoreal_forms(self):
        epsilon = sp.ImmutableMatrix(invariant_form(irrep("SU2", "1")))
        delta = sp.ImmutableMatrix(invariant_form(irrep("SU2", "2")))
        for forms in ((epsilon,), (epsilon, delta), (epsilon,) * 3):
            with pytest.raises(ValueError):
                product_real_basis(forms)


# Gauge structures: named tensors of SU(N) against components

F, FB, ADJ = "fundamental", "antifundamental", "adjoint"


def su_irrep(n, kind):
    labels = {F: [1] + [0] * (n - 2), FB: [0] * (n - 2) + [1], ADJ: [1] + [0] * (n - 3) + [1]}[kind]
    if n == 2:
        labels = {F: [1], FB: [1], ADJ: [2]}[kind]
    return irrep("SU%d" % n, " ".join(map(str, labels)))


def su_slots(n, kinds):
    fields = {}
    slots = []
    for kind in kinds:
        if kind not in fields:
            fields[kind] = make_field("f%d" % len(fields), "S", su_irrep(n, F if kind == FB else kind))
        slots.append((fields[kind].conjugate if kind == FB else fields[kind], 0))
    return SlotList(slots)


def kind_cases():
    out = []
    for n in (2, 3, 4, 5):
        for size in (2, 3, 4, 5, 6):
            for kinds in itertools.combinations_with_replacement((F, FB, ADJ), size):
                if n == 2 and FB in kinds:
                    continue
                cost = (n * n - 1) ** kinds.count(ADJ) * n ** (size - kinds.count(ADJ))
                if cost > 5000:
                    continue
                quick = cost <= 600 and n <= 3
                out.append(case(n, kinds, ext=not quick, id="SU%d %s" % (n, " ".join(k[:3] for k in kinds))))
    return out


def component_rank(structures):
    keys = sorted({key for s in structures for factor in s.factors for key in factor.components}, key=str)
    index = {key: i for i, key in enumerate(keys)}
    matrix = np.zeros((len(structures), len(keys)), dtype=complex)
    for row, structure in enumerate(structures):
        (factor,) = structure.factors
        for key, value in factor.components.items():
            matrix[row, index[key]] = complex(value)
    return np.linalg.matrix_rank(matrix) if matrix.size else 0


@pytest.mark.parametrize("n, kinds", kind_cases())
class TestSpecialUnitaryTensors:
    def test_named_and_component_tensors(self, n, kinds):
        """As many named tensors (deltas, epsilons, generators, f, d) as
        invariants, linearly independent, and as many as the generic
        construction by components gives."""
        slots = su_slots(n, kinds)
        expected = pipeline.gauge_singlets(slots)
        named = gauge_structures(slots)
        components = gauge_structures(slots, named=False)
        assert len(named) == len(components) == expected
        if expected:
            assert component_rank(named) == expected
            assert component_rank(components) == expected
