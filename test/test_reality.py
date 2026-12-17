"""Real fields in irreps other than the adjoint: invariant forms, real
bases, joint indices, hermiticity and the documents' conventions."""

import functools
import json
import os
import pathlib
import shutil
import subprocess
import tempfile
import unittest
from fractions import Fraction
from unittest import mock

import numpy as np
import sympy as sp

from basisgen import EFT, Field, algebra, boson, irrep, scalar
from basisgen import serialization
from basisgen.explicit_basis import green_basis
from basisgen.feynrules import Conventions, ModelWriter, write_feynrules_model
from basisgen.irrep_bases import IrrepBasis
from basisgen.reality import (
    COMPLEX,
    PSEUDOREAL,
    REAL,
    RealFieldWarning,
    check_real_field,
    has_real_basis,
    invariant_form,
    product_real_basis,
    real_basis,
    reality,
)
from basisgen.serialization import (
    check_semantics,
    contract,
    from_document,
    invariance_errors,
    parse_exact,
    validate,
    weight_basis_generators,
)
from basisgen.theory import canonical_theory, free_theory

from test.feynrules_eval import evaluate_operator
from test.test_feynrules import round_trip_errors
from test.test_hermiticity import RealStore

ADJOINTS = {"SU2": "2", "SU3": "1 1", "SU4": "1 0 1", "SO5": "0 2"}
SINGLETS = {"SU2": "0", "SU3": "0 0", "SU4": "0 0 0", "SO5": "0 0"}
EPSILON = np.array([[0, 1], [-1, 0]])
SLOW = os.environ.get("BASISGEN_SLOW") == "1"
FEYNRULES = pathlib.Path(os.environ.get("BASISGEN_FEYNRULES", "feynrules-not-set")).expanduser()


def document(group, weight, dimension=4, strengths=True, scalars=(), name="Phi"):
    """The hermitian basis of a real scalar, the field strengths of the
    group and complex scalars [(name, irrep, charge)]."""
    factors = group.split(" x ")
    fields = [Field(name, scalar, irrep(group, weight), [0], boson, 1)]
    if strengths:
        for k in range(len(factors)):
            adjoint = " ".join((ADJOINTS if i == k else SINGLETS)[f] for i, f in enumerate(factors))
            fields.append(Field.strength_tensor("W%d" % k, irrep(group, adjoint), [0]))
    for other, rep, charge in scalars:
        field = Field(other, scalar, irrep(group, rep), [charge], boson, 1)
        fields += [field, field.conjugate]
    basis = green_basis(EFT(algebra(group), fields), dimension)
    return basis, basis.to_document(hermiticity=True)


class FormStore(RealStore):
    """RealStore with real fields in complex bases: X^* = J X, with J the
    product of `forms[field]`, one per charged simple factor."""

    def __init__(self, doc, seed=0, forms=None):
        super().__init__(doc, seed)
        self.forms = forms or {}

    def value(self, field, conjugate, flavor, n_derivatives, ordinal=None):
        if field not in self.forms:
            return super().value(field, conjugate, flavor, n_derivatives, ordinal)
        key = (field, flavor, n_derivatives, "form")
        if key not in self.cache:
            form = np.array([[1]])
            for factor in self.forms[field]:
                form = np.kron(form, factor)
            value = super(RealStore, self).value(field, False, flavor, n_derivatives)
            flat = value.reshape(value.shape[:value.ndim - len(self.forms[field])] + (-1,))
            flat = flat + np.conj(flat @ form.T)
            assert np.allclose(np.conj(flat), flat @ form.T)
            self.cache[key] = flat.reshape(value.shape)
        return self.cache[key]


class TestForms(unittest.TestCase):
    def test_reality(self):
        for group, weight, expected in [
            ("SU2", "1", PSEUDOREAL), ("SU2", "2", REAL), ("SU2", "3", PSEUDOREAL), ("SU2", "4", REAL),
            ("SU3", "1 0", COMPLEX), ("SU3", "1 1", REAL), ("SU3", "2 0", COMPLEX), ("SU3", "2 2", REAL),
            ("SU4", "0 1 0", REAL), ("SU6", "0 0 1 0 0", PSEUDOREAL),
            ("SO5", "1 0", REAL), ("SO5", "0 1", PSEUDOREAL), ("SO7", "0 0 1", REAL),
            ("Sp4", "1 0", PSEUDOREAL), ("Sp4", "0 1", REAL),
            ("SO10", "1 0 0 0 0", REAL), ("SO10", "0 0 0 0 1", COMPLEX), ("G2", "0 1", REAL),
        ]:
            with self.subTest(group=group, weight=weight):
                rep = irrep(group, weight)
                self.assertEqual(reality(rep), expected)
                if expected == COMPLEX:
                    self.assertRaises(ValueError, invariant_form, rep)
                    continue
                form = invariant_form(rep)
                self.assertEqual(form.T, form if expected == REAL else -form)

    def test_real_basis(self):
        """U^T U = J, U unitary; the generators are imaginary and
        antisymmetric (also with degenerate weights: the 27 of SU(3))."""
        for group, weight in [("SU2", "4"), ("SU2", "6"), ("SU4", "0 1 0"), ("SU3", "2 2"),
                              ("SO5", "1 0"), ("G2", "0 1")]:
            with self.subTest(group=group, weight=weight):
                rep = irrep(group, weight)
                u = real_basis(rep)
                zero = sp.zeros(*u.shape)
                self.assertEqual((u.T * u - invariant_form(rep)).applyfunc(sp.expand), zero)
                self.assertEqual((u.H * u - sp.eye(u.rows)).applyfunc(sp.expand), zero)
                if not group.startswith("SU"):
                    continue
                for matrix in weight_basis_generators(rep, IrrepBasis.STANDARD):
                    matrix = (u * matrix * u.H).applyfunc(sp.expand)
                    self.assertEqual((matrix + matrix.T).applyfunc(sp.expand), zero)
                    self.assertEqual((matrix + matrix.conjugate()).applyfunc(sp.expand), zero)
        self.assertRaises(ValueError, real_basis, irrep("SU2", "3"))


class HermiticityChecks(unittest.TestCase):
    def check(self, basis, doc, forms=None):
        """The document is valid, its hermitian operators are real on real
        configurations, they count the parameters of the basis, and the
        quadratic operators of Phi are sum |Phi_i|^2."""
        self.assertEqual(validate(doc), [])
        self.assertEqual(invariance_errors(doc), [])
        parameters = 0
        for seed in range(2):
            store = FormStore(doc, seed, forms)
            for cls in doc["classes"]:
                for op in cls["operators"]:
                    kind = op["hermiticity"]
                    if not seed:
                        parameters += op["coefficient"]["n_components"] * (
                            1 if kind["kind"] == "self" else 2 * kind["keep"])
                    if kind["kind"] != "self":
                        continue
                    _, value = evaluate_operator(op, doc, store)
                    name = op["coefficient"]["name"]
                    self.assertGreater(abs(value), 1e-9, name)
                    self.assertLess(abs(value.imag), 1e-9 * max(1, abs(value)), name)
                    if name == "Phi2_1":
                        norm = np.sum(np.abs(store.value("Phi", False, None, 0)) ** 2)
                        self.assertAlmostEqual(value, norm)
        self.assertEqual(parameters, basis.count_parameters())


class TestRealIrreps(HermiticityChecks):
    """Real irreps: real components in the documents."""

    def test_operators(self):
        for group, weight, options in [
            ("SU2", "4", dict(dimension=5)),
            ("SU2", "4", dict(strengths=False, scalars=[("X", "3", 1), ("h", "1", Fraction(1, 2))])),
            ("SU2", "6", dict(strengths=False)),
            ("SU4", "0 1 0", {}),
            ("SU2 x SU2", "4 0", dict(dimension=5)),
            ("SU2 x SU2", "4 2", dict(dimension=3)),
            ("SO5", "1 0", {}),
            ("SU3", "2 2", dict(dimension=2)),  # degenerate weights
        ]:
            with self.subTest(group=group, weight=weight, **options):
                basis, doc = document(group, weight, **options)
                (entry,) = [f for f in doc["model"]["fields"] if f["name"] == "Phi"]
                reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
                self.assertTrue(entry["self_conjugate"])
                self.assertTrue(all(has_real_basis(reps[r]) for r in entry["gauge"]))
                self.check(basis, doc)

    def test_quadratic_form(self):
        """Phi^2 is contracted with the identity."""
        _, doc = document("SU2", "4", dimension=2, strengths=False)
        (cls,) = [c for c in doc["classes"] if c["n_derivatives"] == 0]
        ((entry,),) = [t["monomial"]["gauge"] for t in cls["operators"][0]["terms"]]
        self.assertEqual(
            {tuple(key): parse_exact(v) for key, v in doc["tensors"][entry["tensor"]]["components"]},
            {(i, i): 1 for i in range(5)},
        )

    def test_complex_fields(self):
        """The basis of an irrep does not depend on the fields: the
        operators of a complex 5-plet are the same with and without a real
        one."""
        def ids(fields):
            doc = green_basis(EFT(algebra("SU2"), fields), 4).to_document(hermiticity=True)
            self.assertEqual(validate(doc), [])
            self.assertEqual(invariance_errors(doc), [])
            return {
                op["coefficient"]["name"]: op["id"] for cls in doc["classes"]
                if {c["field"] for c in cls["content"]} == {"X"} for op in cls["operators"]
            }

        X = Field("X", scalar, irrep("SU2", "4"), [1], boson, 1)
        Phi = Field("Phi", scalar, irrep("SU2", "4"), [0], boson, 1)
        alone = ids([X, X.conjugate])
        self.assertTrue(alone)
        self.assertEqual(ids([X, X.conjugate, Phi]), alone)

    def test_theory_and_feynrules(self):
        _, doc = document("SU2", "4", scalars=[("h", "1", Fraction(1, 2))])
        theory = canonical_theory(doc, masses={"Phi": "M"})
        names = {op["id"]: op["coefficient"]["name"] for c in doc["classes"] for op in c["operators"]}
        values = {names[t["operator"]]: t["coefficient"] for t in theory["terms"]}
        self.assertEqual((values["Phi2_1"], values["Phi2D2_1"]), ("-1/2*M**2", "1/2"))
        doc["theory"] = free_theory(doc)
        self.assertIn("SelfConjugate -> True", ModelWriter(doc, "Real").fr_file())
        self.assertEqual(round_trip_errors(doc, Conventions.generic(doc))[:3], [])


def per_factor_document(basis):
    """The document of a basis with one index per factor for the real
    fields in products of pseudoreal irreps (complex components), in place
    of their joint index."""
    builder = functools.partial(serialization.ModelBuilder, joint_indices=False)
    with mock.patch.object(serialization, "ModelBuilder", builder):
        return basis.to_document(hermiticity=True)


def tensor_array(doc, tensor_id):
    reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
    tensor = doc["tensors"][tensor_id]
    out = np.zeros([reps[t.rstrip("*")]["dimension"] for t in tensor["indices"]], dtype=complex)
    for key, value in tensor["components"]:
        out[tuple(key)] = complex(parse_exact(value))
    return out


class FactorStore(RealStore):
    """The configurations of a per-factor document that a RealStore of
    the document with joint indices gives: X_ia = sum_m V_iam X_m."""

    def __init__(self, doc, joint, store):
        super().__init__(doc)
        self.joint, self.store = joint, store
        self.reps = {rep["id"]: rep for rep in joint["model"]["representations"]}
        self.joint_fields = {field["name"]: field for field in joint["model"]["fields"]}
        self.order = [factor["id"] for factor in joint["model"]["gauge"]["factors"]]

    def value(self, field, conjugate, flavor, n_derivatives, ordinal=None):
        value = self.store.value(field, conjugate, flavor, n_derivatives, ordinal)
        types = self.joint_fields[field]["gauge"]
        lead = value.ndim - len(types)
        factors = []  # the factor of each gauge axis
        for index_type in types:
            rep = self.reps[index_type.rstrip("*")]
            if "factors" not in rep:
                factors.append(rep["factor"])
                continue
            v = tensor_array(self.joint, rep["intertwiner"])
            axis, parts = lead + len(factors), v.ndim - 1
            value = np.moveaxis(
                np.tensordot(value, v, axes=([axis], [parts])),
                list(range(value.ndim - 1, value.ndim - 1 + parts)), list(range(axis, axis + parts)),
            )
            factors += rep["factors"]
        permutation = sorted(range(len(factors)), key=lambda k: self.order.index(factors[k]))
        return np.transpose(value, list(range(lead)) + [lead + k for k in permutation])


class TestJointIndices(HermiticityChecks):
    """Real fields in a product of pseudoreal irreps: one joint index in a
    real basis."""

    CASES = [
        ("SU2 x SU2", "1 1", dict(dimension=6)),
        # bare deltas with other fields
        ("SU2 x SU2", "1 1", dict(scalars=[("h", "1 0", 1), ("k", "0 1", 1)])),
        # component tensors, in the weight basis of the quartet
        ("SU2 x SU2", "3 1", {}),
        ("SU2 x SU2", "1 1", dict(strengths=False, scalars=[("X", "3 1", 1)])),
        # a real factor between the pseudoreal ones
        ("SU2 x SU2 x SU2", "1 2 1", dict(strengths=False, scalars=[("h", "1 0 0", 1), ("k", "0 0 1", 1)])),
        # four pseudoreal factors: one index of dimension 16
        ("SU2 x SU2 x SU2 x SU2", "1 1 1 1", dict(strengths=False)),
        # a factor without generators in the documents
        ("SU2 x Sp4", "1 1 0", dict(strengths=False)),
    ]

    def test_product_real_basis(self):
        epsilon = sp.ImmutableMatrix(EPSILON)
        quartet = sp.ImmutableMatrix(invariant_form(irrep("SU2", "3")))
        for forms in [(epsilon, epsilon), (quartet, epsilon), (epsilon,) * 4]:
            u = product_real_basis(forms)
            form = functools.reduce(sp.kronecker_product, forms)
            zero = sp.zeros(*u.shape)
            self.assertEqual((u.T * u - form).applyfunc(sp.expand), zero)
            self.assertEqual((u.H * u - sp.eye(u.rows)).applyfunc(sp.expand), zero)
        # X = ((x0 + i x1, x2 + i x3), (-x2 + i x3, x0 - i x1)) / sqrt(2)
        x = sp.Matrix(sp.symbols("x0:4", real=True))
        components = (product_real_basis((epsilon, epsilon)).H * x).applyfunc(sp.expand)
        self.assertEqual(list((components * sp.sqrt(2)).applyfunc(sp.expand)), [
            x[0] + sp.I * x[1], x[2] + sp.I * x[3], -x[2] + sp.I * x[3], x[0] - sp.I * x[1]])
        self.assertRaises(ValueError, product_real_basis, (epsilon,))
        self.assertRaises(ValueError, product_real_basis, (epsilon, sp.ImmutableMatrix(sp.eye(3))))

    def test_contract(self):
        delta = {(0, 0): 1, (1, 1): 1}
        epsilon = {(0, 1): 1, (1, 0): -1}
        self.assertEqual(contract([(["a", "b"], epsilon), (["b", "c"], epsilon)]),
                         (["a", "c"], {(0, 0): -1, (1, 1): -1}))
        self.assertEqual(contract([(["a", "a"], delta)]), ([], {(): 2}))
        self.assertEqual(contract([(["a", "b"], epsilon), (["c", "b", "a"], {(5, 1, 0): 3})]),
                         (["c"], {(5,): 3}))
        self.assertRaises(ValueError, contract, [(["a"], {(0,): 1}), (["b"], {(0,): 1})])

    def test_representation(self):
        """The entry of the (2, 2): generators of both factors on the joint
        index, imaginary and antisymmetric, and the intertwiner."""
        _, doc = document("SU2 x SU2", "1 1")
        reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        (phi,) = [field for field in doc["model"]["fields"] if field["name"] == "Phi"]
        self.assertEqual(phi["gauge"], ["SU2_2xSU22_2"])
        rep = reps["SU2_2xSU22_2"]
        self.assertEqual(
            {key: value for key, value in rep.items() if key != "generators"},
            {"id": "SU2_2xSU22_2", "factors": ["SU2", "SU22"], "product": ["SU2_2", "SU22_2"],
             "dimension": 4, "basis": "generators", "provenance": "real",
             "intertwiner": "V_SU2_2xSU22_2"},
        )
        self.assertTrue(has_real_basis(rep))
        generators = {}
        for factor, part in zip(rep["factors"], rep["product"]):
            entry = rep["generators"][factor]
            self.assertEqual(doc["tensors"][entry["tensor"]]["indices"],
                             [factor + "_3", "SU2_2xSU22_2*", "SU2_2xSU22_2"])
            t = generators[factor] = tensor_array(doc, entry["tensor"]) * float(Fraction(entry["scale"]))
            f = tensor_array(doc, reps[factor + "_3"]["structure_constants"])
            self.assertTrue(np.allclose(t, -np.swapaxes(t, 1, 2)))
            self.assertTrue(np.allclose(t.real, 0))
            commutator = np.einsum("aij,bjk->abik", t, t) - np.einsum("bij,ajk->abik", t, t)
            self.assertTrue(np.allclose(commutator, 1j * np.einsum("abc,cik->abik", f, t)))
        left, right = generators["SU2"], generators["SU22"]
        self.assertTrue(np.allclose(np.einsum("aij,bjk->abik", left, right),
                                    np.einsum("bij,ajk->abik", right, left)))
        # X = V x obeys X^* = (epsilon x epsilon) X, and V is unitary
        self.assertEqual(doc["tensors"][rep["intertwiner"]]["indices"],
                         ["SU2_2*", "SU22_2*", "SU2_2xSU22_2"])
        v = tensor_array(doc, rep["intertwiner"]).reshape(4, 4)
        self.assertTrue(np.allclose(v.conj().T @ v, np.eye(4)))
        self.assertTrue(np.allclose(v.conj(), np.kron(EPSILON, EPSILON) @ v))
        # the generators are those of the factors, on X
        pauli = tensor_array(doc, reps["SU2_2"]["generators"]["tensor"]) / 2
        for a in range(3):
            self.assertTrue(np.allclose(v @ left[a] @ v.conj().T, np.kron(pauli[a], np.eye(2))))
            self.assertTrue(np.allclose(v @ right[a] @ v.conj().T, np.kron(np.eye(2), pauli[a])))

    def test_operators(self):
        """The documents are valid and invariant under every factor, the
        hermitian operators are real on real configurations, and all are
        those of the per-factor document on X_ia = V_iam X_m."""
        for group, weight, options in self.CASES:
            with self.subTest(group=group, weight=weight, **options):
                basis, doc = document(group, weight, **options)
                reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
                (phi,) = [field for field in doc["model"]["fields"] if field["name"] == "Phi"]
                self.assertEqual(sum("factors" in reps[t] for t in phi["gauge"]), 1)
                self.assertTrue(all(has_real_basis(reps[t]) for t in phi["gauge"]))
                self.check(basis, doc)
                self.assertEqual(set(doc["tensors"]), serialization.used_tensors(doc))
                separate = per_factor_document(basis)
                self.assertEqual(validate(separate), [])
                for seed in range(2):
                    store = RealStore(doc, seed)
                    lifted = FactorStore(separate, doc, store)
                    for cls, other_cls in zip(doc["classes"], separate["classes"], strict=True):
                        for op, other in zip(cls["operators"], other_cls["operators"], strict=True):
                            name = op["coefficient"]["name"]
                            self.assertEqual(name, other["coefficient"]["name"])
                            value = evaluate_operator(op, doc, store)[1]
                            expected = evaluate_operator(other, separate, lifted)[1]
                            self.assertAlmostEqual(value, expected, delta=1e-9 * max(1, abs(value)), msg=name)

    def test_per_factor_forms(self):
        """Without joint indices: complex components with X^* = J X."""
        basis, _ = document("SU2 x SU2", "1 1")
        separate = per_factor_document(basis)
        (phi,) = [field for field in separate["model"]["fields"] if field["name"] == "Phi"]
        self.assertEqual(phi["gauge"], ["SU2_2", "SU22_2"])
        self.check(basis, separate, {"Phi": [EPSILON, EPSILON]})

    def test_quadratic_form(self):
        _, doc = document("SU2 x SU2", "1 1", dimension=2, strengths=False)
        (cls,) = [c for c in doc["classes"] if c["n_derivatives"] == 0]
        (monomial,) = [t["monomial"] for t in cls["operators"][0]["terms"]]
        self.assertEqual([slot["gauge"] for slot in monomial["slots"]],
                         [{"SU2_2xSU22_2": "a"}, {"SU2_2xSU22_2": "b"}])
        ((entry,),) = [monomial["gauge"]]
        self.assertEqual(entry["indices"], ["a", "b"])
        self.assertEqual(
            {tuple(key): parse_exact(v) for key, v in doc["tensors"][entry["tensor"]]["components"]},
            {(i, i): 1 for i in range(4)},
        )
        self.assertIn("Phi[a] Phi[b] cj1[a,b]", from_document(doc).to_text())

    def test_two_real_fields(self):
        """X real in (2, 2, 2, 2) and Y real in (2, 1, 2, 1): each has its
        own joint index, whatever the other fields."""
        group = "SU2 x SU2 x SU2 x SU2"
        x = Field("X", scalar, irrep(group, "1 1 1 1"), [0], boson, 1)
        y = Field("Y", scalar, irrep(group, "1 0 1 0"), [0], boson, 1)
        basis = green_basis(EFT(algebra(group), [x, y]), 4)
        doc = basis.to_document(hermiticity=True)
        fields = {field["name"]: field for field in doc["model"]["fields"]}
        self.assertEqual(fields["X"]["gauge"], ["SU2_2xSU22_2xSU23_2xSU24_2"])
        self.assertEqual(fields["Y"]["gauge"], ["SU2_2xSU23_2"])
        self.assertEqual(validate(doc), [])
        self.assertEqual(invariance_errors(doc), [])
        mixed = [cls for cls in doc["classes"] if len(cls["content"]) == 2]
        self.assertTrue(mixed)
        store = RealStore(doc)
        for cls in doc["classes"]:
            for op in cls["operators"]:
                self.assertEqual(op["hermiticity"]["kind"], "self")
                value = evaluate_operator(op, doc, store)[1]
                self.assertLess(abs(value.imag), 1e-9 * max(1, abs(value)))

    def test_other_fields(self):
        """Only real fields have joint indices: a complex (2, 2) keeps one
        index per factor, and its operators do not change with a real
        bidoublet in the model."""
        def ids(fields):
            doc = green_basis(EFT(algebra("SU2 x SU2"), fields), 4).to_document(hermiticity=True)
            self.assertEqual(validate(doc), [])
            entries = {field["name"]: field["gauge"] for field in doc["model"]["fields"]}
            return entries, {
                op["coefficient"]["name"]: op["id"] for cls in doc["classes"]
                if {c["field"] for c in cls["content"]} == {"X"} for op in cls["operators"]
            }

        x = Field("X", scalar, irrep("SU2 x SU2", "1 1"), [1], boson, 1)
        phi = Field("Phi", scalar, irrep("SU2 x SU2", "1 1"), [0], boson, 1)
        entries, alone = ids([x, x.conjugate])
        self.assertEqual(entries["X"], ["SU2_2", "SU22_2"])
        self.assertTrue(alone)
        entries, together = ids([x, x.conjugate, phi])
        self.assertEqual(entries, {"X": ["SU2_2", "SU22_2"], "Phi": ["SU2_2xSU22_2"]})
        self.assertEqual(together, alone)

    def test_semantics(self):
        _, doc = document("SU2 x SU2", "1 1", dimension=2, strengths=False)
        self.assertEqual(check_semantics(doc), [])

        def broken(change):
            copy = json.loads(json.dumps(doc))
            (rep,) = [r for r in copy["model"]["representations"] if "factors" in r]
            change(copy, rep)
            return validate(copy)

        self.assertRegex(broken(lambda d, r: r.update(factors=["SU22", "SU2"]))[0], "factors are not those")
        self.assertRegex(broken(lambda d, r: r.update(dimension=5))[0], "wrong dimension")
        self.assertRegex(broken(lambda d, r: r.update(product=["SU2_2", "nope"]))[0], "unknown representations")
        self.assertRegex(broken(lambda d, r: r.update(intertwiner="T_SU2_SU2_2xSU22_2"))[0], "intertwiner")
        self.assertRegex(broken(lambda d, r: r.pop("intertwiner"))[0], "intertwiner")
        self.assertRegex(
            broken(lambda d, r: d["model"]["fields"][0]["gauge"].append("SU2_2"))[0], "several indices")
        self.assertTrue(broken(
            lambda d, r: d["classes"][0]["operators"][0]["terms"][0]["monomial"]["slots"][0].update(
                gauge={"SU2": "a"})))

    def test_theory_and_feynrules(self):
        """The joint index is an index of both gauge groups in FeynRules."""
        _, doc = document("SU2 x SU2", "1 1", scalars=[("h", "1 0", 1), ("k", "0 1", 1)])
        theory = canonical_theory(doc, masses={"Phi": "M"})
        names = {op["id"]: op["coefficient"]["name"] for c in doc["classes"] for op in c["operators"]}
        values = {names[t["operator"]]: t["coefficient"] for t in theory["terms"]}
        self.assertEqual((values["Phi2_1"], values["Phi2D2_1"]), ("-1/2*M**2", "1/2"))
        doc["theory"] = free_theory(doc)
        text = ModelWriter(doc, "Real").fr_file()
        self.assertRegex(text, r"ClassName -> Phi,\n    SelfConjugate -> True,\n"
                               r"    Indices -> \{Index\[SU22xSU222I\]\}")
        self.assertIn("Representations -> {{TSU22, SU22I}, {TSU2SU22xSU222, SU22xSU222I}}", text)
        self.assertIn("Representations -> {{TSU222, SU222I}, {TSU22SU22xSU222, SU22xSU222I}}", text)
        self.assertEqual(round_trip_errors(doc, Conventions.generic(doc))[:3], [])
        with self.assertRaisesRegex(NotImplementedError, "real field Phi in pseudoreal"):
            separate = per_factor_document(document("SU2 x SU2", "1 1", strengths=False)[0])
            ModelWriter(dict(separate, theory=free_theory(separate)), "Bidoublet")

    @unittest.skipUnless(
        SLOW and shutil.which("wolframscript") and FEYNRULES.is_dir(),
        "needs BASISGEN_SLOW=1, wolframscript and BASISGEN_FEYNRULES",
    )
    def test_feynrules_loads(self):
        """FeynRules loads the model of a real bidoublet: its covariant
        derivative has the bosons of both groups, and the vertices of
        L - L^dagger vanish with the values of the tensors (FeynRules'
        own check does not use them)."""
        _, doc = document("SU2 x SU2", "1 1", scalars=[("h", "1 0", 1), ("k", "0 1", 1)])
        doc["theory"] = canonical_theory(doc, masses={"Phi": "M"})
        code = r"""
$FeynRulesPath = "%s"; SetDirectory[$FeynRulesPath]; << FeynRules`;
SetDirectory["%s"]; LoadModel["Bidoublet.fr"];
Print["BOSONS ", FreeQ[ExpandIndices[DC[Phi[m], mu]], #] & /@ {W0, W1}];
res = CheckHermiticity[Ltot];
values = Flatten[Cases[M$Parameters, (Value -> v_List) :> v, Infinity]];
generators = Table[With[{h = Symbol[StringDrop[n, -6]], v = Symbol[n]}, h[i__Integer] :> v[[i]]],
  {n, Names["Global`*Values"]}];
numbers = {FV[k_, _] :> 0.37 + 0.81 k, _ME -> 1, g_Symbol /; StringStartsQ[SymbolName[g], "gSU2" | "lam"] -> 0.9};
numeric[expr_] := Module[{types, ext, int, e},
  types = DeleteDuplicates[Cases[expr,
    Index[t_, x_] /; t =!= Lorentz :> (x -> Length[IndexRange[Index[t]]]), Infinity]];
  ext = Select[types, MatchQ[#[[1]], _Ext] &];
  int = Select[types, ! MatchQ[#[[1]], _Ext] &];
  e = expr /. Index[t_, x_] /; t =!= Lorentz :> x;
  Table[Total[Table[
    e /. Thread[ext[[All, 1]] -> et] /. Thread[int[[All, 1]] -> it] /. generators /. values /. numbers,
    {it, Tuples[Range /@ int[[All, 2]]]}]], {et, Tuples[Range /@ ext[[All, 2]]]}]];
Print["RESIDUAL ", Max[Abs[Flatten[{0, numeric /@ res[[All, 2]]}]]] < 10^-9];
Print["VERTEX ", Max[Abs[Flatten[numeric /@
  (FeynmanRules[Ltot, SelectParticles -> {Phi, Phi, W1}][[All, 2]])]]] > 0.01];
"""
        with tempfile.TemporaryDirectory() as directory:
            write_feynrules_model(doc, directory, "Bidoublet")
            script = pathlib.Path(directory) / "check.wl"
            script.write_text(code % (FEYNRULES, directory))
            result = subprocess.run(
                ["wolframscript", "-file", str(script)], capture_output=True, text=True, timeout=900
            )
        self.assertIn("BOSONS {False, False}", result.stdout)
        self.assertIn("RESIDUAL True", result.stdout)
        self.assertIn("VERTEX True", result.stdout)

    def test_not_real(self):
        """A doublet or a triplet cannot be real: the basis warns, the
        hermitian document refuses."""
        with self.assertWarnsRegex(RealFieldWarning, "Phi is listed without its conjugate.*pseudoreal"):
            with self.assertRaisesRegex(ValueError, "Phi is listed without its conjugate.*pseudoreal"):
                document("SU2", "1", dimension=6)
        with self.assertRaisesRegex(ValueError, "Phi is listed without its conjugate.*complex"):
            check_real_field("Phi", [irrep("SU3", "1 0")])


class TestSO5(unittest.TestCase):
    def test_vector_and_spinor(self):
        """v1 counts: a real vector has Phi^2, (D Phi)^2 and (Phi^2)^2."""
        for weight, dimension in [("1 0", 5), ("0 1", 4), ("0 2", 10), ("2 0", 14)]:
            self.assertEqual(sum(n for _, n in irrep("SO5", weight).weight_system), dimension)
        phi = Field("Phi", scalar, irrep("SO5", "1 0"), [0], boson, 1)
        counts = EFT(algebra("SO5"), [phi]).invariants(4, use_eom=False)
        self.assertEqual(str(counts).splitlines(),
                         ["(Phi)^2: 1", "(Phi)^2 D^2: 1", "(Phi)^4: 1"])


if __name__ == "__main__":
    unittest.main()
