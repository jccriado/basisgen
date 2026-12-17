import unittest
from fractions import Fraction

import numpy as np

from basisgen import EFT, Field, L_spinor, algebra, boson, fermion, irrep, scalar
from basisgen.explicit_basis import green_basis
from basisgen.feynrules import ModelWriter
from basisgen.serialization import to_document, validate
from basisgen.smeft import smeft
from basisgen.theory import free_theory

from test.feynrules_eval import GAMMA_UP, FieldStore, evaluate_monomial, evaluate_operator
from basisgen.serialization import parse_exact


class RealStore(FieldStore):
    """Field configurations of a hermitian theory (bosons): phi* is the
    complex conjugate of phi (also for derivatives), and field strengths
    and real fields are real."""

    def value(self, field, conjugate, flavor, n_derivatives, ordinal=None):
        info = self.fields[field]
        if info["lorentz"] == "field_strength" or info.get("self_conjugate"):
            key = (field, flavor, n_derivatives, "real")
            if key not in self.cache:
                self.cache[key] = super().value(field, False, flavor, n_derivatives).real + 0j
            return self.cache[key]
        if conjugate:
            return np.conj(super().value(field, False, flavor, n_derivatives))
        return super().value(field, False, flavor, n_derivatives)


class HermitianStore(RealStore):
    """RealStore with psibar = psi^dagger gamma^0, as commuting values:
    enough for operators with one fermion bilinear, whose h.c. keeps the
    order psibar ... psi."""

    def value(self, field, conjugate, flavor, n_derivatives, ordinal=None):
        if self.fields[field]["statistics"] == "fermion" and conjugate:
            key = (field, flavor, n_derivatives, "bar")
            if key not in self.cache:
                psi = super().value(field, False, flavor, n_derivatives)
                self.cache[key] = np.moveaxis(
                    np.tensordot(np.conj(psi), GAMMA_UP[0], axes=([n_derivatives], [0])),
                    -1, n_derivatives,
                )
            return self.cache[key]
        return super().value(field, conjugate, flavor, n_derivatives)


def _commuting_value(terms, doc, store):
    """The terms on commuting field values (no Grassmann sign)."""
    return sum(
        complex(parse_exact(term["factor"])) * evaluate_monomial(term["monomial"], doc, store)[1]
        for term in terms
    )


def _relabelled(terms, flavor_map):
    return [
        dict(term, monomial=dict(term["monomial"], slots=[
            dict(slot, flavor=flavor_map.get(slot["flavor"], slot["flavor"]))
            if "flavor" in slot else slot
            for slot in term["monomial"]["slots"]
        ]))
        for term in terms
    ]


class TestPairConjugates(unittest.TestCase):
    """A pair operator of a self-conjugate class carries the terms X of its
    h.c. (`conjugate`), with each flavor label at the position of its
    field's conjugate: O^dagger is X relabelled by `flavor_map`. Checked
    pointwise on hermitian configurations, for the bosonic operators and
    those with one fermion bilinear (all the SMEFT's: (psibar gamma psi)
    (phi D phi*) and phi phi D phi* D phi*)."""

    @classmethod
    def setUpClass(cls):
        cls.doc = to_document(smeft(3).explicit_operators(6, ibp=True), hermiticity=True)
        cls.real = {f["name"] for f in cls.doc["model"]["fields"] if f.get("self_conjugate")}

    def test_valid(self):
        self.assertEqual(validate(self.doc), [])

    def test_conjugates(self):
        pairs = []
        for cls in self.doc["classes"]:
            content = {(c["field"], c["conjugate"]): c["multiplicity"] for c in cls["content"]}
            self_conjugate = content == {
                (f, c if f in self.real else not c): n for (f, c), n in content.items()
            }
            for op in cls["operators"]:
                h = op["hermiticity"]
                if h["kind"] != "pair":
                    self.assertNotIn("conjugate", h)
                    continue
                self.assertEqual("conjugate" in h, self_conjugate, op["coefficient"]["name"])
                if self_conjugate:
                    pairs.append(op)
        self.assertEqual(len(pairs), 8)
        maps = [op["hermiticity"]["flavor_map"] for op in pairs]
        self.assertEqual(maps.count({}), 1)  # phi phi D phi* D phi*
        self.assertEqual(maps.count({"s": "t", "t": "s"}), 7)
        for seed in range(2):
            store = HermitianStore(self.doc, seed)
            for op in pairs:
                h = op["hermiticity"]
                self.assertLessEqual(
                    {len(term["monomial"]["bilinears"]) for term in op["terms"]}, {0, 1}
                )
                value = _commuting_value(op["terms"], self.doc, store)
                conjugate = _commuting_value(
                    _relabelled(h["conjugate"], h["flavor_map"]), self.doc, store
                )
                self.assertAlmostEqual(abs(np.conj(value) - conjugate), 0,
                                       delta=1e-9 * max(1, abs(value)),
                                       msg=op["coefficient"]["name"])
                # O is not hermitian, and the labels matter
                self.assertGreater(abs(np.conj(value) - value), 1e-6)
                if h["flavor_map"]:
                    unlabelled = _commuting_value(h["conjugate"], self.doc, store)
                    self.assertGreater(abs(np.conj(value) - unlabelled), 1e-6)

    def test_store(self):
        """The store makes the hermitian operators with one fermion
        bilinear real: (O_f)^dagger = O relabelled by flavor_map."""
        checked = 0
        store = HermitianStore(self.doc, 0)
        for cls in self.doc["classes"]:
            for op in cls["operators"]:
                h = op["hermiticity"]
                if h["kind"] != "self" or {
                    len(term["monomial"]["bilinears"]) for term in op["terms"]
                } != {1}:
                    continue
                value = _commuting_value(op["terms"], self.doc, store)
                image = _commuting_value(_relabelled(op["terms"], h["flavor_map"]), self.doc, store)
                self.assertAlmostEqual(abs(np.conj(value) - image), 0,
                                       delta=1e-9 * max(1, abs(value)))
                checked += 1
        self.assertGreater(checked, 40)


class TestSMEFTHermiticity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.basis = smeft(1).explicit_operators(6, ibp=True)
        cls.doc = to_document(cls.basis, hermiticity=True)

    def operators(self):
        for cls in self.doc["classes"]:
            for op in cls["operators"]:
                yield cls, op

    def test_valid(self):
        self.assertEqual(validate(self.doc), [])

    def test_counts(self):
        """The real parameters of the hermitian Lagrangian are those of the
        basis: a hermitian operator has real coefficients (one per flavor
        component), a kept non-hermitian one complex ones (c O + h.c.);
        conjugate classes pair up operator by operator, and in a
        self-conjugate class the conjugate of a non-hermitian operator is
        not listed (18.2)."""
        real = 0
        for cls, op in self.operators():
            h, n = op["hermiticity"], op["coefficient"]["n_components"]
            real += n if h["kind"] == "self" else 2 * n * h["keep"]
        self.assertEqual(real, self.basis.count_parameters())
        conjugate = [
            op["hermiticity"]["keep"] for cls, op in self.operators()
            if op["hermiticity"]["kind"] == "pair" and not self.self_conjugate(cls)
        ]
        self.assertEqual(conjugate.count(True), conjugate.count(False))
        within = [
            op["hermiticity"] for cls, op in self.operators()
            if op["hermiticity"]["kind"] == "pair" and self.self_conjugate(cls)
        ]
        self.assertTrue(within)
        self.assertTrue(all(h["keep"] for h in within))

    def self_conjugate(self, cls):
        real = {f["name"] for f in self.doc["model"]["fields"] if f.get("self_conjugate")}
        content = {(c["field"], c["conjugate"]): c["multiplicity"] for c in cls["content"]}
        conjugate = {
            (f, c if f in real else not c): n for (f, c), n in content.items()
        }
        return content == conjugate

    def test_bosonic_operators_are_real(self):
        """O^dagger = O for bosonic operators: real on hermitian
        configurations. The hermitian combinations are exact (O + O^dagger
        written out), so this holds pointwise, also with derivatives that do
        not commute."""
        fields = {f["name"]: f for f in self.doc["model"]["fields"]}
        checked = 0
        for seed in range(2):
            store = RealStore(self.doc, seed)
            for cls, op in self.operators():
                if any(fields[c["field"]]["statistics"] == "fermion" for c in cls["content"]):
                    continue
                if op["hermiticity"]["kind"] != "self":
                    continue
                _, value = evaluate_operator(op, self.doc, store)
                self.assertAlmostEqual(value.imag, 0, delta=1e-9 * max(1, abs(value)),
                                       msg=op["coefficient"]["name"])
                checked += 1
        self.assertGreater(checked, 60)

    def test_kinetic_terms(self):
        """i psibar gamma^mu D_mu psi (an i), real coefficients, and the
        flavor map p <-> r of currents."""
        doc = to_document(smeft(3).explicit_operators(4, ibp=True), hermiticity=True)
        kinetic = [
            op for cls in doc["classes"] for op in cls["operators"]
            if [(c["field"], c["conjugate"]) for c in cls["content"]] == [("e", False), ("e", True)]
            and cls["n_derivatives"] == 1
        ]
        self.assertEqual(len(kinetic), 1)
        (op,) = kinetic
        self.assertEqual([t["factor"] for t in op["terms"]], ["1/2*I", "-1/2*I"])
        self.assertEqual(op["hermiticity"], {"kind": "self", "sign": 1, "flavor_map": {"p": "r", "r": "p"}})
        self.assertEqual(op["coefficient"]["reality"], "complex")
        phi2 = [
            op for cls in doc["classes"] for op in cls["operators"]
            if [c["field"] for c in cls["content"]] == ["phi", "phi"] and cls["n_derivatives"] == 2
        ]
        self.assertTrue(all(op["coefficient"]["reality"] == "real" for op in phi2))

    def test_text(self):
        """The text of the document: one line per operator, '+ h.c.' on
        the kept pair operators, a note on their conjugates; the basis
        prints it with hermiticity=True."""
        from basisgen.serialization import from_document

        text = from_document(self.doc).to_text()
        self.assertEqual(self.basis.to_text(hermiticity=True), text)
        pairs = [op["hermiticity"]["keep"] for _, op in self.operators()
                 if op["hermiticity"]["kind"] == "pair"]
        self.assertEqual(text.count(" + h.c."), pairs.count(True))
        self.assertEqual(text.count("(the h.c. of a kept operator)"), pairs.count(False))
        latex = self.basis.to_latex(hermiticity=True)
        self.assertEqual(latex.count(r"\mathrm{h.c.}"), pairs.count(True))

    def test_needs_ibp(self):
        basis = smeft(1).explicit_operators(5)
        with self.assertRaises(ValueError):
            to_document(basis, hermiticity=True)


class TestRealFlavoredCoefficients(unittest.TestCase):
    """A real SU(2) triplet Xi with 2 flavors, a doublet H and a lepton
    doublet l with 2 flavors: a hermitian operator whose flavor map is the
    identity (only real flavored fields) has a real coefficient, one that
    exchanges flavors of conjugate fields (l l*) a complex one."""

    @classmethod
    def setUpClass(cls):
        H = Field("H", scalar, irrep("SU2", "1"), [Fraction(1, 2)], boson, 1)
        l = Field("l", L_spinor, irrep("SU2", "1"), [Fraction(-1, 2)], fermion, Fraction(3, 2),
                  number_of_flavors=2)
        Xi = Field("Xi", scalar, irrep("SU2", "2"), [0], boson, 1, number_of_flavors=2)
        fields = [H, H.conjugate, l, l.conjugate, Xi]
        cls.doc = green_basis(EFT(algebra("SU2"), fields), 4).to_document(hermiticity=True)
        cls.ops = {op["coefficient"]["name"]: op for c in cls.doc["classes"] for op in c["operators"]}

    def test_reality(self):
        self.assertEqual(validate(self.doc), [])
        for name in ("Xi2_1", "Xi2D2_1", "Xi4_1", "HHbarXi_1", "HHbarXi2_1", "HHbar_1"):
            op = self.ops[name]
            self.assertEqual(op["hermiticity"]["kind"], "self", name)
            self.assertTrue(all(p == q for p, q in op["hermiticity"]["flavor_map"].items()), name)
            self.assertEqual(op["coefficient"]["reality"], "real", name)
        kinetic = self.ops["llbarD1_1"]
        self.assertEqual(kinetic["hermiticity"]["flavor_map"], {"p": "r", "r": "p"})
        self.assertEqual(kinetic["coefficient"]["reality"], "complex")

    def test_theory_and_writer(self):
        doc = dict(self.doc, theory=free_theory(self.doc))
        real = {p["name"]: p["real"] for p in doc["theory"]["parameters"]}
        self.assertTrue(real["alphaXi2x1"])
        self.assertTrue(real["alphaHHcXix1"])
        self.assertFalse(real["alphallcD1x1"])
        fr = ModelWriter(doc, "RealXi").fr_file()
        declaration = fr[fr.index("alphaXi2x1 == {"):]
        declaration = declaration[:declaration.index("}")]
        self.assertNotIn("ComplexParameter", declaration)


def _without_commutator_lines(candidates):
    """`invariant_tensors.candidates` without the lines T^E contracted with
    f^ABE or d^ABE, which would otherwise write (T^A T^B)_ij of identical
    adjoints with a definite symmetry and never reach the case tested."""
    def wrapped(n, slot_kinds):
        out = []
        for tensor in candidates(n, slot_kinds):
            internal_on_lines = {
                label for p in tensor.primitives if p.kind == "line"
                for label in p.indices[1:-1] if label[0] == "i"
            }
            if any(p.kind in ("f", "d") and internal_on_lines & set(p.indices)
                   for p in tensor.primitives):
                continue
            out.append(tensor)
        return out
    return wrapped


class TestMixedPhases(unittest.TestCase):
    """A structure kept in shapes where H has different phases: (T^A T^B)_ij
    between an SU(3) triplet S and two flavors of a real octet O is mapped
    by H to (T^B T^A)_ij, +1 times itself in the symmetric flavor shape and
    -1 times in the antisymmetric one. It is neither 'self' nor 'pair', and
    gives one hermitian operator per phase."""

    @classmethod
    def setUpClass(cls):
        from unittest import mock

        import basisgen.gauge_structures as gauge_structures

        S = Field("S", scalar, irrep("SU3", "1 0"), [1], boson, 1)
        O = Field("O", scalar, irrep("SU3", "1 1"), [0], boson, 1, number_of_flavors=2)
        eft = EFT(algebra("SU3"), [S, S.conjugate, O])
        # the named tensors are cached: computed under the patch, and not
        # left for other tests
        gauge_structures._named_tensors.cache_clear()
        try:
            with mock.patch.object(
                gauge_structures, "candidates", _without_commutator_lines(gauge_structures.candidates)
            ):
                cls.basis = green_basis(
                    eft, 4, content_filter=lambda op: sorted(f.name for f in op.content) == ["O", "S", "S*"]
                )
                cls.doc = to_document(cls.basis, hermiticity=True)
        finally:
            gauge_structures._named_tensors.cache_clear()

    def test_operators(self):
        self.assertEqual(validate(self.doc), [])
        (cls,) = [c for c in self.doc["classes"]
                  if [(i["field"], i["multiplicity"]) for i in c["content"]] == [("S", 1), ("S", 1), ("O", 2)]]
        ops = cls["operators"]
        self.assertEqual([op["hermiticity"]["kind"] for op in ops], ["self"] * 3)
        self.assertEqual([op["coefficient"]["symmetry"]["shapes"] for op in ops],
                         [[[[2]]], [[[2]]], [[[1, 1]]]])
        self.assertTrue(all(op["coefficient"]["reality"] == "real" for op in ops))
        # the real parameters of the class: 3 + 3 + 1
        self.assertEqual([op["coefficient"]["n_components"] for op in ops], [3, 3, 1])
        self.assertEqual(sum(op["coefficient"]["n_components"] for op in ops),
                         sum(item.count_parameters() for key, items in self.basis.items()
                             if key[0].dimension == 4 for item in items))
        for seed in range(2):
            store = RealStore(self.doc, seed)
            for op in ops:
                _, value = evaluate_operator(op, self.doc, store)
                self.assertGreater(abs(value), 1e-6)
                self.assertAlmostEqual(value.imag, 0, delta=1e-9 * abs(value))

if __name__ == "__main__":
    unittest.main()
