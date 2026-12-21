"""BMHV symmetry-restoring counterterms."""

import itertools
import os
import pathlib
import re
import tempfile
import unittest
from fractions import Fraction
from unittest import mock

from basisgen import EFT, Field, algebra, fermion, irrep
from basisgen import standard_model as sm
from basisgen import feynrules
from basisgen.algebras import SemisimpleAlgebra
from basisgen.counterterms import (
    add_counterterms,
    counterterm_basis,
    formal_gauge_fields,
    gauged_factors,
    has_gauge_field,
)
from basisgen.explicit import Scheme
from basisgen.feynrules import Conventions, TermWriter, _Symbols
from basisgen.ibp import ContentReduction
from basisgen.lorentz import scalar_type, spinor_type
from basisgen.optional_sympy_import import sp
from basisgen.serialization import (
    RenderContext,
    check_semantics,
    render_terms,
    to_document,
    validate,
)
from basisgen.printers import TextPrinter
from basisgen.representations import Irrep
from basisgen.weights import Weight
from basisgen.theory import canonical_theory

from test import supplemental_contents
from test.lorentz4d import count_4d_with_ibp, momentum_count_with_statistics
from test.test_feynrules import round_trip_errors

half = Fraction(1, 2)
SLOW = os.environ.get("BASISGEN_SLOW") == "1"


def toy_eft(charges=True):
    """SU(2) x U(1) with a left-handed doublet, a scalar doublet and the
    field strengths."""
    y = [half] if charges else []
    zero = [0] if charges else []
    psi = Field("psi", None, irrep("SU2", "1"), y, fermion, Fraction(3, 2), lorentz=spinor_type("L"))
    H = Field("H", None, irrep("SU2", "1"), y, lorentz=scalar_type)
    W = Field.strength_tensor("W", irrep("SU2", "2"), zero)
    fields = [psi, psi.conjugate, H, H.conjugate, W]
    if charges:
        fields.append(Field.strength_tensor("B", irrep("SU2", "0"), zero))
    return EFT(algebra("SU2"), fields)


def abelian_eft():
    """U(1) with a left-handed fermion and a scalar (charge 1) and B."""
    psi = Field("psi", None, irrep("SU2", "0"), [1], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
    H = Field("H", None, irrep("SU2", "0"), [1], lorentz=scalar_type)
    B = Field.strength_tensor("B", irrep("SU2", "0"), [0])
    return EFT(algebra("SU2"), [psi, psi.conjugate, H, H.conjugate, B])


def model_with_counterterms(eft, max_dimension):
    """(physical document with its canonical theory, counterterm document,
    the two merged)."""
    doc = to_document(eft.explicit_operators(4, ibp=True), hermiticity=True)
    doc["theory"] = canonical_theory(doc, masses={"H": "MH"})
    counterterms = counterterm_basis(eft, max_dimension).to_document()
    return doc, counterterms, add_counterterms(doc, counterterms)


def counts(basis):
    return {
        (str(operator), n): sum(item.count() for item in items)
        for (operator, n), items in basis.items()
    }


class TestFormalGaugeFields(unittest.TestCase):
    def test_toy(self):
        fields, record = formal_gauge_fields(toy_eft())
        self.assertEqual([field.name for field in fields], ["W", "B"])
        self.assertTrue(all(field.lorentz.is_gauge_field for field in fields))
        self.assertEqual(record, [{"name": "W", "factor": "SU2"}, {"name": "B", "factor": "U1"}])
        self.assertEqual(fields[0].internal_irrep, irrep("SU2", "2"))

    def test_standard_model(self):
        fields, record = formal_gauge_fields(sm.smeft(1))
        self.assertEqual([field.name for field in fields], ["G", "W", "B"])
        self.assertEqual([entry["factor"] for entry in record], ["SU3", "SU2", "U1"])

    def test_spurions_restrict_the_gauge_fields(self):
        """A hypercharge-neutral spurion field gives no B."""
        eft = toy_eft()
        chi = Field("chi", None, irrep("SU2", "1"), [0], fermion, Fraction(3, 2), lorentz=spinor_type("R"))
        eft = EFT(algebra("SU2"), eft.fields + [chi, chi.conjugate])
        fields, _ = formal_gauge_fields(eft, [chi])
        self.assertEqual([field.name for field in fields], ["W"])
        basis = counterterm_basis(eft, 2, spurion_fields=[chi])
        self.assertEqual(counts(basis), {("W_μ^2", 0): 1})

    def test_no_simple_factor(self):
        """A U(1) gauge group alone (trivial semisimple part)."""
        trivial = SemisimpleAlgebra([])
        singlet = Irrep(trivial, Weight([]))
        psi = Field("psi", None, singlet, [1], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        A = Field.strength_tensor("A", singlet, [0])
        eft = EFT(trivial, [psi, psi.conjugate, A])
        fields, record = formal_gauge_fields(eft)
        self.assertEqual(record, [{"name": "A", "factor": "U1"}])
        self.assertEqual(counts(counterterm_basis(eft, 2)), {("A_μ^2", 0): 1})

    def test_global_factors(self):
        """A factor with no field strength is a global symmetry: no formal
        gauge field; with no gauge factor, no counterterms."""
        trivial = SemisimpleAlgebra([])
        singlet = Irrep(trivial, Weight([]))
        psi = Field("psi", None, singlet, [1], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        eft = EFT(trivial, [psi, psi.conjugate])
        self.assertEqual(gauged_factors(eft), (set(), set()))
        self.assertEqual(formal_gauge_fields(eft), ([], []))
        self.assertEqual(counterterm_basis(eft, 4).count(), 0)
        # SU(2)_L global, SU(2)_R x U(1) gauged: the counterterms of WR and B only
        G = algebra("SU2 x SU2")
        l = Field("l", None, irrep(G, "1 0"), [-half], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        q = Field("q", None, irrep(G, "0 1"), [Fraction(1, 6)], fermion, Fraction(3, 2), lorentz=spinor_type("R"))
        WL = Field.strength_tensor("WL", irrep(G, "2 0"), [0])
        WR = Field.strength_tensor("WR", irrep(G, "0 2"), [0])
        B = Field.strength_tensor("B", irrep(G, "0 0"), [0])
        light = [l, l.conjugate, q, q.conjugate]
        mixed, full = EFT(G, light + [WR, B]), EFT(G, light + [WL, WR, B])
        self.assertEqual(gauged_factors(mixed), ({1}, {0}))
        self.assertEqual([field.name for field in formal_gauge_fields(mixed)[0]], ["WR", "B"])
        self.assertEqual([field.name for field in formal_gauge_fields(full)[0]], ["WL", "WR", "B"])
        without = {key: n for key, n in counts(counterterm_basis(full, 4)).items() if "WL" not in key[0]}
        self.assertEqual(counts(counterterm_basis(mixed, 4)), without)
        self.assertEqual(counterterm_basis(mixed, 4).to_document()["model"]["gauge"]["factors"][0],
                         {"id": "SU2", "algebra": "A1", "global": True})

    def test_abelian_combinations(self):
        """Two U(1)s and spurion fields with charges (1, 1) only: one
        formal field, for the combination B_1 + B_2."""
        su2 = algebra("SU2")
        psi = Field("psi", None, irrep("SU2", "1"), [1, 1], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        chi = Field("chi", None, irrep("SU2", "0"), [2, 2], fermion, Fraction(3, 2), lorentz=spinor_type("R"))
        strengths = [Field.strength_tensor(name, irrep("SU2", labels), [0, 0])
                     for name, labels in [("W", "2"), ("B1", "0"), ("B2", "0")]]
        eft = EFT(su2, [psi, psi.conjugate, chi, chi.conjugate] + strengths)
        fields, record = formal_gauge_fields(eft)
        self.assertEqual([field.name for field in fields], ["W", "U1c1"])
        self.assertEqual(
            record[1], {"name": "U1c1", "factor": None, "abelian_combination": {"U1_1": "1", "U1_2": "1"}}
        )
        # independent charges: one field per U(1), named after its field strength
        psi2 = Field("psi2", None, irrep("SU2", "0"), [1, 0], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        eft = EFT(su2, eft.fields + [psi2, psi2.conjugate])
        self.assertEqual([field.name for field in formal_gauge_fields(eft)[0]], ["W", "B1", "B2"])
        # the second U(1) global (one abelian field strength): the charges under the first only
        eft = EFT(su2, [psi, psi.conjugate, chi, chi.conjugate] + strengths[:2])
        self.assertEqual(formal_gauge_fields(eft)[1], [{"name": "W", "factor": "SU2"},
                                                       {"name": "B1", "factor": "U1_1"}])


class TestCounts(unittest.TestCase):
    def test_dimensions_two_and_three(self):
        """d = 2: one A^a_mu A^a mu per gauge factor; d = 3: nothing new."""
        for charges, expected in [(True, 2), (False, 1)]:
            eft = toy_eft(charges)
            for d in (2, 3):
                with self.subTest(charges=charges, d=d):
                    basis = counterterm_basis(eft, d)
                    self.assertEqual(basis.count(), expected)
                    self.assertTrue(all(n == 0 and len(op.content) == 1 for op, n in basis))

    def test_dimension_four(self):
        """The chiral Yang-Mills counterterms of the toy model, modulo total
        derivatives and gauge-invariant operators (F^2, (d_(mu A_nu))^2 =
        (d.A)^2 - F^2/4 + ...)."""
        basis = counterterm_basis(toy_eft(), 4)
        self.assertEqual(
            counts(basis),
            {
                ("B_μ^2", 0): 1, ("B_μ^2", 2): 1, ("B_μ^3", 1): 1, ("B_μ^4", 0): 1,
                ("W_μ^2", 0): 1, ("W_μ^2", 2): 1, ("W_μ^2 B_μ", 1): 2, ("W_μ^2 B_μ^2", 0): 2,
                ("W_μ^3 B_μ", 0): 1, ("W_μ^4", 0): 2,
                # with the field strength W: W^I_mu nu W^I mu B^nu, and with epsilon
                ("W W_μ B_μ", 0): 2,
                # eps^IJK W^I_mu nu W^J mu W^K nu; with epsilon^mu nu rho sigma it is
                # a total derivative (`counterterms.chern_simons_relations`)
                ("W W_μ^2", 0): 1,
                ("H H* B_μ", 1): 2, ("H H* B_μ^2", 0): 1, ("H H* W_μ", 1): 2,
                ("H H* W_μ B_μ", 0): 1, ("H H* W_μ^2", 0): 1,
                ("psi psi* B_μ", 0): 1, ("psi psi* W_μ", 0): 1,
            },
        )
        texts = basis.to_text()
        for expected in [
            "W[A]_μ W[A]^μ",
            "D^μ W[A]_μ D^ν W[A]_ν",
            "W[A]_μ W[A]^μ W[B]_ν W[B]^ν",
            "W[A]_μ W[B]^μ W[A]_ν W[B]^ν",
            "H[a] D_μ H*[b] W[A]^μ (σ^A)_ba",
            "(p\u0304s\u0304i\u0304[b] γ^μ P_L psi[a]) W[A]_μ (σ^A)_ba",
        ]:
            self.assertIn(expected, texts)

    def test_standard_model_dimension_four(self):
        """53 operators, but for the total derivatives eps f F A A of SU(3)
        and SU(2) (`counterterms.chern_simons_relations`)."""
        basis = counterterm_basis(sm.smeft(1), 4)
        self.assertEqual(basis.count(), 51)


class TestDocument(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = counterterm_basis(toy_eft(), 4).to_document()

    def test_valid(self):
        self.assertEqual(validate(self.doc), [])
        self.assertEqual(check_semantics(self.doc), [])

    def test_model_and_options(self):
        gauge_fields = {
            field["name"]: field for field in self.doc["model"]["fields"]
            if field["lorentz"] == "gauge_field"
        }
        self.assertEqual(sorted(gauge_fields), ["B_mu", "W_mu"])
        self.assertEqual(gauge_fields["W_mu"]["display"], "W")
        self.assertEqual(gauge_fields["W_mu"]["gauge_factor"], "SU2")
        self.assertTrue(gauge_fields["B_mu"]["self_conjugate"])
        options = self.doc["options"]
        self.assertTrue(options["hermiticity"])
        self.assertEqual(
            options["counterterms"],
            {
                "kind": "bmhv_counterterms",
                "spurions": ["psi"],
                "gauge_fields": [
                    {"name": "W_mu", "factor": "SU2"}, {"name": "B_mu", "factor": "U1"},
                ],
            },
        )

    def test_hermitian_operators(self):
        context = RenderContext.of_document(self.doc)
        texts = {
            render_terms(op["terms"], TextPrinter(), context): op["hermiticity"]["kind"]
            for cls in self.doc["classes"]
            for op in cls["operators"]
        }
        self.assertEqual(set(texts.values()), {"self"})
        self.assertIn("i H[a] D_μ H*[a] B^μ - i D_μ H[a] H*[a] B^μ", texts)
        self.assertIn("D^μ B_μ D^ν B_ν", texts)

    def test_slots(self):
        """A gauge-field slot: one index and the derivatives, all symmetric."""
        (cls,) = [
            c for c in self.doc["classes"]
            if [item["field"] for item in c["content"]] == ["B_mu"] and c["n_derivatives"] == 2
        ]
        (op,) = cls["operators"]
        slots = op["terms"][0]["monomial"]["slots"]
        self.assertEqual([len(slot["indices"]) for slot in slots], [1, 1])
        self.assertEqual([len(slot["derivatives"]) for slot in slots], [1, 1])


def wrong_jets(text):
    """Only the first term of a symmetrized jet: d_mu A_nu instead of
    d_(mu A_nu)."""
    match = re.match(r"\(1/\d+\)\*\((.*?) \+ ", text)
    return match.group(1) if match else text


class TestWriters(unittest.TestCase):
    """The counterterms added to a theory and written for FeynRules, with
    the gauge fields as gauge bosons."""

    @classmethod
    def setUpClass(cls):
        cls.toy = model_with_counterterms(toy_eft(), 4)
        # d = 6: symmetrized jets contracted with non-symmetric tensors
        cls.abelian = model_with_counterterms(abelian_eft(), 6)

    def test_add_counterterms(self):
        doc, counterterms, merged = self.toy
        self.assertEqual(validate(merged), [])
        names = [field["name"] for field in merged["model"]["fields"]]
        self.assertEqual(names[-2:], ["W_mu", "B_mu"])
        self.assertEqual(len(merged["classes"]), len(doc["classes"]) + len(counterterms["classes"]))
        self.assertEqual(merged["options"]["counterterms"]["gamma5"], "BMHV")
        self.assertEqual(merged["conventions"]["gamma5"], "NDR")
        parameters = {p["name"] for p in merged["theory"]["parameters"]}
        self.assertTrue({"MH", "ctWxmu2x1", "ctpsipsicWxmux1"} <= parameters)
        # BMHV conjugation keeps the projector of chiral fields:
        # (D_mu psibar) gamma^mu nu P_L psi B_nu - psibar gamma^mu nu P_L D_mu psi B_nu
        context = RenderContext.of_document(self.abelian[1])
        texts = [
            render_terms(op["terms"], TextPrinter(), context)
            for cls in self.abelian[1]["classes"] for op in cls["operators"]
            if op["coefficient"]["name"] == "psipsibarB_muD1_1"
        ]
        self.assertEqual(texts, [
            "1/2 ((D_μ p\u0304s\u0304i\u0304) γ^μν P_L psi) B_ν - 1/2 (p\u0304s\u0304i\u0304 γ^μν P_L D_μ psi) B_ν"
        ])
        with self.assertRaises(ValueError):  # twice
            add_counterterms(merged, counterterms)
        with self.assertRaises(ValueError):  # another model
            add_counterterms(self.abelian[0], counterterms)

    def test_conventions(self):
        merged = self.toy[2]
        conventions = Conventions.generic(merged)
        self.assertEqual(conventions.gauge_fields, {"W_mu": [("SU2", None)], "B_mu": [("U1", None)]})
        self.assertNotIn("W_mu", conventions.fields)
        writer = TermWriter(merged, conventions)
        texts = {
            op["coefficient"]["name"]: writer.operator(op, _Symbols())
            for cls in merged["classes"] for op in cls["operators"]
        }
        self.assertEqual(texts["W_mu2_1"], "alphaWxmu2x1*W[mu1, ga1]*W[mu1, ga1]")
        # the trace d.B is one term
        self.assertEqual(texts["B_mu2D2_1"], "alphaBxmu2D2x1*del[B[mu1], mu1]*del[B[mu2], mu2]")
        # covariant jets of a non-abelian field: DC in the adjoint
        self.assertEqual(texts["W_mu2D2_1"], "alphaWxmu2D2x1*DC[W[mu1, ga1], mu1]*DC[W[mu2, ga1], mu2]")
        self.assertEqual(
            texts["W_mu2B_muD1_2"],
            "alphaWxmu2BxmuD1x2*W[mu1, ga1]*W[mu2, ga1]*(1/2)*(del[B[mu1], mu2] + del[B[mu2], mu1])",
        )

    def test_feynrules_round_trip(self):
        for doc in (self.toy[2], self.abelian[2]):
            conventions = Conventions.generic(doc)
            self.assertEqual(round_trip_errors(doc, conventions)[:3], [])
        # sensitivity: unsymmetrized jets differ
        doc = self.abelian[2]
        original = TermWriter.gauge_field
        with mock.patch.object(
            TermWriter, "gauge_field",
            lambda self, slot, symbols: wrong_jets(original(self, slot, symbols)),
        ):
            errors = round_trip_errors(doc, Conventions.generic(doc))
        self.assertGreater(len(errors), 5)

    def test_feynrules_files(self):
        doc, counterterms, _ = self.toy
        with tempfile.TemporaryDirectory() as directory:
            paths = feynrules.write_feynrules_model(doc, directory, "Toy", counterterms=counterterms)
            text = pathlib.Path(paths["Toy.fr"]).read_text()
        classes = text[text.index("M$ClassesDescription"):text.index("M$Parameters")]
        self.assertNotIn("W_mu", classes)
        self.assertEqual(classes.count("ClassName -> W"), 1)
        self.assertIn("ctWxmu2x1", text)
        self.assertIn("del[B[mu1], mu1]", text)

    def test_matching_problem(self):
        """`matching_problem(..., counterterms=True)`: the UV theory gets
        the counterterms, and the FeynRules writer takes it."""
        from basisgen.matching import feynrules_files, matching_problem

        sigma = Field("sigma", None, irrep("SU2", "0"), [0], lorentz=scalar_type)
        eft = toy_eft()
        problem = matching_problem(
            algebra("SU2"), list(eft.fields) + [sigma], {"sigma"}, {"sigma": "Msigma"}, 4, 4, counterterms=True,
        )
        uv = problem["uv"]["document"]
        self.assertEqual(uv["options"]["counterterms"]["spurions"], ["psi"])
        self.assertIn("ctWxmu2x1", {p["name"] for p in uv["theory"]["parameters"]})
        plain = feynrules_files(problem)["UV.fr"]
        self.assertIn("ctWxmu2x1*W[mu1, ga1]*W[mu1, ga1]", plain)
        self.assertIn("del[B[mu1], mu1]", plain)

    def test_abelian_combination(self):
        """B_1 + B_2 (charges (1, 1)): g_1 B_1 + g_2 B_2."""
        psi = Field("psi", None, irrep("SU2", "0"), [1, 1], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        B1, B2 = (Field.strength_tensor(name, irrep("SU2", "0"), [0, 0]) for name in ("B1", "B2"))
        eft = EFT(algebra("SU2"), [psi, psi.conjugate, B1, B2])
        doc = counterterm_basis(eft, 2).to_document()
        conventions = Conventions.generic(doc)
        self.assertEqual(conventions.gauge_fields, {"U1c1_mu": [("U1_1", "1"), ("U1_2", "1")]})
        (op,) = [op for cls in doc["classes"] for op in cls["operators"]]
        self.assertEqual(
            TermWriter(doc, conventions).operator(op, _Symbols(), factor=""),
            "(gU11*B1[mu1] + gU12*B2[mu1])*(gU11*B1[mu1] + gU12*B2[mu1])",
        )


# Formal gauge fields of the SM
Ga, Wa, Ba = formal_gauge_fields(sm.smeft(1))[0]
phi, phic, W = sm.phi, sm.phic, sm.W
l, lc, ec = sm.L(1), sm.Lc(1), sm.ec(1)


class TestOracle(unittest.TestCase):
    """Per content: our count, the 4D rank of our operators modulo our
    total derivatives, and the 4D count modulo total derivatives in
    momentum space (gauge fields pure gauge). Nothing is missing
    (ours >= 4D, 4D == momentum); the excess is evanescent or a relation
    the IBP reduction does not see (it drops terms of other contents).
    With gauge fields the momentum count is only a lower bound (see
    TestSupplemental), so 4D > momentum needs a check by hand."""

    CASES = [
        # (content, derivatives, ours, 4D with our IBP, momentum space)
        (Wa**2, 2, 1, 1, 1),
        (Wa**2, 4, 1, 1, 1),
        (Wa**3, 1, 0, 0, 0),
        (Ga**3, 1, 1, 1, 1),  # d^ABC G^A_mu G^B mu d.G^C
        (Wa**4, 0, 2, 2, 2),
        (Ba**4, 0, 1, 1, 1),
        (Wa**2 * phi * phic, 0, 1, 1, 1),
        (Wa * phi * phic, 1, 2, 2, 2),
        (Ba * phi * phic, 1, 2, 2, 2),
        (Ba * phi * phic, 3, 5, 5, 5),
        (l * lc * Wa, 0, 1, 1, 1),
        # evanescent in BMHV: (D_mu lbar) gamma^mu nu P_L l W_nu
        (l * lc * Wa, 1, 1, 0, 0),
        (l * lc * Ba * phi * phic, 0, 2, 2, 2),
        # complete, so it contains (H^dagger H)(lbar gamma^mu sigma^I l) W^I_mu,
        # eq. (4.6) of arXiv:2507.19589
        (l * lc * Wa * phi * phic, 0, 3, 3, 3),
        # evanescent: a vector index between opposite chiralities
        (l * ec * phic * Ba, 0, 1, 0, 0),
        # C pairs of identical chiral fields (BMHV transposition):
        # (lbar P_R gamma^mu C lbar^T) phi D_mu phi is evanescent
        (lc**2 * phi**2, 1, 2, 0, 0),
        (lc**2 * phi**2, 0, 1, 1, 1),
        # eps^mu nu rho sigma eps^IJK W^I_mu nu W^J_rho W^K_sigma is the
        # divergence of the Chern-Simons-like current eps W W W, which the
        # IBP of the content does not see (its divergence is in W, another
        # content): `counterterm_basis` removes it
        # (`counterterms.chern_simons_relations`; ("W W_μ^2", 0): 1 above)
        (W * Wa**2, 0, 2, 2, 1),
        # D_mu W^mu nu W_nu = -W^2/2 + total derivative: gauge invariant
        (W * Wa, 1, 0, 0, 0),
    ]

    def test_contents(self):
        for operator, n, ours, ibp, momentum in self.CASES:
            with self.subTest(operator=str(operator), n=n):
                reduction = ContentReduction(operator, n, scheme=Scheme.BMHV_4D)
                count = sum(len(s.representatives) for s in reduction.sectors())
                self.assertEqual(
                    (count, count_4d_with_ibp(operator, n, scheme=Scheme.BMHV_4D),
                     momentum_count_with_statistics(operator, n, scheme=Scheme.BMHV_4D)),
                    (ours, ibp, momentum),
                )


# The field contents of the counterterms in the identity limit of the
# supplemental material of arXiv:2507.19589 (v2, Sec. 2: d = 4, Weinberg^2
# and d = 6), extracted from its LaTeX source with
# `test.supplemental_contents` (2844 terms; names as there)
SUPPLEMENTAL = [
    'AB AG AW q qc', 'AB AG FG H Hc', 'AB AG H d qc', 'AB AG H q uc', 'AB AG Hc dc q',
    'AB AG Hc qc u', 'AB AG^2 AW H Hc', 'AB AG^2 D H Hc', 'AB AG^2 d dc', 'AB AG^2 e ec',
    'AB AG^2 l lc', 'AB AG^2 q qc', 'AB AG^2 u uc', 'AB AG^3', 'AB AG^3 H Hc', 'AB AW D l lc',
    'AB AW D q qc', 'AB AW D^2 H Hc', 'AB AW FB H Hc', 'AB AW FW H Hc', 'AB AW H Hc',
    'AB AW H d qc', 'AB AW H e lc', 'AB AW H q uc', 'AB AW H^2 Hc^2', 'AB AW Hc dc q',
    'AB AW Hc ec l', 'AB AW Hc qc u', 'AB AW^2 D H Hc', 'AB AW^2 d dc', 'AB AW^2 e ec',
    'AB AW^2 l lc', 'AB AW^2 q qc', 'AB AW^2 u uc', 'AB AW^3 H Hc', 'AB D FB H Hc', 'AB D FW H Hc',
    'AB D H Hc', 'AB D H d qc', 'AB D H e lc', 'AB D H q uc', 'AB D H^2 Hc^2', 'AB D Hc dc q',
    'AB D Hc ec l', 'AB D Hc qc u', 'AB D^2 d dc', 'AB D^2 e ec', 'AB D^2 l lc', 'AB D^2 q qc',
    'AB D^2 u uc', 'AB D^3 H Hc', 'AB FB d dc', 'AB FB e ec', 'AB FB l lc', 'AB FB q qc',
    'AB FB u uc', 'AB FG d dc', 'AB FG q qc', 'AB FG u uc', 'AB FW l lc', 'AB FW q qc',
    'AB H Hc d dc', 'AB H Hc e ec', 'AB H Hc l lc', 'AB H Hc q qc', 'AB H Hc u uc', 'AB d dc',
    'AB e ec', 'AB l lc', 'AB q qc', 'AB u uc', 'AB^2 AG d dc', 'AB^2 AG q qc', 'AB^2 AG u uc',
    'AB^2 AG^2', 'AB^2 AG^2 H Hc', 'AB^2 AW D H Hc', 'AB^2 AW l lc', 'AB^2 AW q qc', 'AB^2 AW^2',
    'AB^2 AW^2 H Hc', 'AB^2 D^2', 'AB^2 D^2 H Hc', 'AB^2 H Hc', 'AB^2 H d qc', 'AB^2 H e lc',
    'AB^2 H q uc', 'AB^2 H^2 Hc^2', 'AB^2 Hc dc q', 'AB^2 Hc ec l', 'AB^2 Hc qc u', 'AB^3 AW H Hc',
    'AB^3 D H Hc', 'AB^3 d dc', 'AB^3 e ec', 'AB^3 l lc', 'AB^3 q qc', 'AB^3 u uc', 'AB^4',
    'AB^4 H Hc', 'AG AW D q qc', 'AG AW FG H Hc', 'AG AW H d qc', 'AG AW H q uc', 'AG AW Hc dc q',
    'AG AW Hc qc u', 'AG AW^2 d dc', 'AG AW^2 q qc', 'AG AW^2 u uc', 'AG D FG H Hc', 'AG D H d qc',
    'AG D H q uc', 'AG D Hc dc q', 'AG D Hc qc u', 'AG D^2 d dc', 'AG D^2 q qc', 'AG D^2 u uc',
    'AG FB d dc', 'AG FB q qc', 'AG FB u uc', 'AG FG d dc', 'AG FG e ec', 'AG FG l lc',
    'AG FG q qc', 'AG FG u uc', 'AG FW q qc', 'AG H Hc d dc', 'AG H Hc q qc', 'AG H Hc u uc',
    'AG d dc', 'AG q qc', 'AG u uc', 'AG^2 AW D H Hc', 'AG^2 AW l lc', 'AG^2 AW q qc', 'AG^2 AW^2',
    'AG^2 AW^2 H Hc', 'AG^2 D d dc', 'AG^2 D q qc', 'AG^2 D u uc', 'AG^2 D^2', 'AG^2 D^2 H Hc',
    'AG^2 FG H Hc', 'AG^2 H Hc', 'AG^2 H d qc', 'AG^2 H e lc', 'AG^2 H q uc', 'AG^2 H^2 Hc^2',
    'AG^2 Hc dc q', 'AG^2 Hc ec l', 'AG^2 Hc qc u', 'AG^3 AW H Hc', 'AG^3 D H Hc', 'AG^3 d dc',
    'AG^3 e ec', 'AG^3 l lc', 'AG^3 q qc', 'AG^3 u uc', 'AG^4', 'AW D FB H Hc', 'AW D FW H Hc',
    'AW D H Hc', 'AW D H d qc', 'AW D H e lc', 'AW D H q uc', 'AW D H^2 Hc^2', 'AW D Hc dc q',
    'AW D Hc ec l', 'AW D Hc qc u', 'AW D^2 l lc', 'AW D^2 q qc', 'AW D^3 H Hc', 'AW FB l lc',
    'AW FB q qc', 'AW FG q qc', 'AW FW d dc', 'AW FW e ec', 'AW FW l lc', 'AW FW q qc',
    'AW FW u uc', 'AW H Hc d dc', 'AW H Hc e ec', 'AW H Hc l lc', 'AW H Hc q qc', 'AW H Hc u uc',
    'AW H^2 d uc', 'AW Hc^2 dc u', 'AW l lc', 'AW q qc', 'AW^2 D l lc', 'AW^2 D q qc', 'AW^2 D^2',
    'AW^2 D^2 H Hc', 'AW^2 FB H Hc', 'AW^2 FW H Hc', 'AW^2 H Hc', 'AW^2 H d qc', 'AW^2 H e lc',
    'AW^2 H q uc', 'AW^2 H^2 Hc^2', 'AW^2 Hc dc q', 'AW^2 Hc ec l', 'AW^2 Hc qc u', 'AW^3 D H Hc',
    'AW^3 d dc', 'AW^3 e ec', 'AW^3 l lc', 'AW^3 q qc', 'AW^3 u uc', 'AW^4', 'AW^4 H Hc',
]

SUPPLEMENTAL_FIELDS = {
    "q": sm.Q(1), "qc": sm.Qc(1), "u": sm.u(1), "uc": sm.uc(1),
    "d": sm.d(1), "dc": sm.dc(1), "l": l, "lc": lc, "e": sm.e(1), "ec": ec,
    "H": phi, "Hc": phic, "AB": Ba, "AW": Wa, "AG": Ga,
    "FB": sm.B, "FW": W, "FG": sm.G,
}


def supplemental_content(text):
    """(operator, number of derivatives) of an entry of SUPPLEMENTAL."""
    operator, n = None, 0
    for token in text.split():
        name, _, power = token.partition("^")
        power = int(power or 1)
        if name == "D":
            n = power
        else:
            factor = SUPPLEMENTAL_FIELDS[name] ** power
            operator = factor if operator is None else operator * factor
    return operator, n


class TestSupplemental(unittest.TestCase):
    """Every term of the identity-limit counterterms of the SMEFT
    (arXiv:2507.19589, supplemental material) is in the span of our
    counterterms of its content, as the content is complete: ours >= the
    4D rank of ours modulo our total derivatives = the momentum-space count
    >= 1. One flavor is enough: no content has identical fermions.

    The exception is B G^3 (d = 4): the momentum count misses
    eps^mu nu rho sigma f^ABC B_mu G^A_nu G^B_rho G^C_sigma, which vanishes
    for pure-gauge fields with momentum conservation (eps of four momenta
    of sum 0) but is not a total derivative plus gauge-invariant terms:
    no relation has p-degree 0. (The pure-gauge momentum count is a lower
    bound: the ideal of total derivatives plus field-strength terms is not
    radical.) Its term in the paper is the d^ABC one.

    By default every fourth content is checked, but those with three or
    four gluons (slow); BASISGEN_SLOW=1 checks them all (about a minute)."""

    EXCEPTIONS = {"AB AG^3": (2, 2, 1)}

    def test_contents(self):
        if SLOW:
            cases = SUPPLEMENTAL
        else:
            cases = [text for text in SUPPLEMENTAL[::4] if not re.search(r"AG\^[34]", text)]
            cases += list(self.EXCEPTIONS)
        for text in cases:
            operator, n = supplemental_content(text)
            with self.subTest(content=text):
                self.assertLessEqual(operator.dimension + n, 6)
                reduction = ContentReduction(operator, n, scheme=Scheme.BMHV_4D)
                ours = sum(len(s.representatives) for s in reduction.sectors())
                ibp = count_4d_with_ibp(operator, n, scheme=Scheme.BMHV_4D)
                momentum = momentum_count_with_statistics(operator, n, scheme=Scheme.BMHV_4D)
                if text in self.EXCEPTIONS:
                    self.assertEqual((ours, ibp, momentum), self.EXCEPTIONS[text])
                else:
                    self.assertGreaterEqual(ours, ibp)
                    self.assertEqual(ibp, momentum)
                    self.assertGreaterEqual(momentum, 1)

    def test_contents_are_counterterms(self):
        """All contents are of the d <= 6 counterterm basis: they have a
        formal gauge field."""
        for text in SUPPLEMENTAL:
            operator, n = supplemental_content(text)
            self.assertTrue(has_gauge_field(operator), text)
            self.assertLessEqual(operator.dimension + n, 6, text)

    def test_extraction(self):
        """`test.supplemental_contents` on a sample of the LaTeX source."""
        text = "\n".join([
            supplemental_contents.SECTION,
            r"\begin{align}",
            r"\Delta  &S_{\mathcal{O}_{eB}}  =  \frac{1}{4} g_L g_Y \bar{y}_e^{rs} "
            r"\mathcal{C}_{eB}^{ts} (H^{\dagger}t^{I}H) (\overline{\ell}_{t} "
            r"\slashed{\overline{W}}^{I} \ell_{r}) - \frac{i}{3} g_L \Big[ \bar{y}_e^{rs} "
            r"\mathcal{C}_{eB}^{rs} - y_e^{rs} \bar{\mathcal{C}}_{eB}^{rs} \Big] \Big[ "
            r"(H^{\dagger}\partial_{\bar{\mu }}H) W_{\bar{\mu }}^{I} + (\partial_{\bar{\mu }}"
            r"H^{\dagger}H) W_{\bar{\mu }}^{I} \Big] (H^{\dagger}H)^{ 2} "
            r"+ g_s ^{ 2} G_{\bar\mu}^{A\,2} B_{\bar{\mu }} D_{\bar{\nu }} B^{\bar{\mu }\bar{\nu }}"
            r" + 2 B_{\bar{\mu }} (\overline{u}_{s} \partial^{\bar{\mu }}\widetilde{H} q_{r}), \\[3.0 ex]",
            r"\Delta  &S_{\mathcal{O}_{H}}  = 0, \\[3.0 ex]",
            r"\end{align}",
            supplemental_contents.NEXT_SECTION,
        ])
        self.assertEqual(
            [(label, dict(content)) for label, content in supplemental_contents.term_contents(text)],
            [
                ("{\\mathcal{O}_{eB}}", {"Hc": 1, "H": 1, "lc": 1, "AW": 1, "l": 1}),
                ("{\\mathcal{O}_{eB}}", {"Hc": 3, "D": 1, "H": 3, "AW": 1}),
                ("{\\mathcal{O}_{eB}}", {"D": 1, "Hc": 3, "H": 3, "AW": 1}),
                ("{\\mathcal{O}_{eB}}", {"AG": 2, "AB": 1, "D": 1, "FB": 1}),
                ("{\\mathcal{O}_{eB}}", {"AB": 1, "uc": 1, "D": 1, "H": 1, "q": 1}),
            ],
        )


class TestJetDecomposition(unittest.TestCase):
    """At Omega = 1, C_mu = (D_mu Omega) Omega^dagger = -i g A_mu and its
    covariant derivatives are the symmetrized partial jets of A plus field
    strengths plus products, for SU(2)."""

    @classmethod
    def setUpClass(cls):
        x = sp.symbols("x0:4")
        cls.g, cls.t = sp.symbols("g t")
        generators = [
            sp.Matrix([[0, 1], [1, 0]]) / 2,
            sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2,
            sp.Matrix([[1, 0], [0, -1]]) / 2,
        ]
        # t counts the powers of A
        cls.A = [
            cls.t * sum(
                (sp.Function("A{}{}".format(a, mu))(*x) * generators[a] for a in range(3)),
                sp.zeros(2),
            )
            for mu in range(4)
        ]
        cls.x = x

    def covariant(self, M, nu):
        """D_nu of an adjoint-valued matrix (R x R^* part of C)."""
        A, g = self.A, self.g
        return M.diff(self.x[nu]) - sp.I * g * (A[nu] * M - M * A[nu])

    def linear(self, M):
        return M.applyfunc(lambda e: sp.expand(e).coeff(self.t, 1))

    def test_jets(self):
        A, g, x = self.A, self.g, self.x
        C = [-sp.I * g * A[mu] for mu in range(4)]
        for nu, mu in [(0, 1), (2, 2)]:
            DC = self.covariant(C[mu], nu)
            DC_swapped = self.covariant(C[nu], mu)
            # symmetric part: exactly -i g d_(nu A_mu)
            symmetric = (DC + DC_swapped) / 2
            jet = -sp.I * g * (A[mu].diff(x[nu]) + A[nu].diff(x[mu])) / 2
            self.assertEqual((symmetric - jet).applyfunc(sp.expand), sp.zeros(2))
            # antisymmetric part: -i g F_nu mu / 2 plus a product of A's
            F = A[mu].diff(x[nu]) - A[nu].diff(x[mu]) - sp.I * g * (A[nu] * A[mu] - A[mu] * A[nu])
            difference = (DC - DC_swapped) / 2 + sp.I * g * F / 2
            self.assertEqual(self.linear(difference), sp.zeros(2))

        # D_rho D_nu C_mu: the symmetrized part is -i g d_(rho d_nu A_mu)
        # plus products of A's
        indices = (0, 1, 1)
        total = sp.zeros(2)
        for rho, nu, mu in itertools.permutations(indices):
            total += self.covariant(self.covariant(C[mu], nu), rho)
        jet = sp.zeros(2)
        for rho, nu, mu in itertools.permutations(indices):
            jet += -sp.I * g * A[mu].diff(x[nu], x[rho])
        self.assertEqual(self.linear(total - jet), sp.zeros(2))
        self.assertNotEqual(self.linear(jet), sp.zeros(2))


if __name__ == "__main__":
    unittest.main()
