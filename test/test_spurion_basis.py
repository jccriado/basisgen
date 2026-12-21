"""BMHV spurion basis: counterterms at generic Omega."""

import itertools
import os
import pathlib
import shutil
import subprocess
import tempfile
import unittest
from collections import defaultdict
from fractions import Fraction
from unittest import mock

from basisgen import EFT, Field, algebra, fermion, irrep
from basisgen import standard_model as sm
from basisgen import feynrules
from basisgen.counterterms import (
    add_counterterms,
    counterterm_basis,
    identity_limit,
    spurion_basis,
    spurion_gauge_fields,
)
from basisgen.explicit import Scheme
from basisgen.feynrules import Conventions, ModelWriter, TermWriter, _Symbols
from basisgen.ibp import ContentReduction
from basisgen.lorentz import spinor_type
from basisgen.optional_sympy_import import sp
from basisgen.serialization import Document, check_semantics, parse_exact, to_document, validate
from basisgen.theory import canonical_theory

from test.feynrules_eval import FieldStore, evaluate_monomial
from test.lorentz4d import count_4d_with_ibp, momentum_count_with_statistics
from test.test_counterterms import abelian_eft, counts, toy_eft, wrong_jets
from test.test_feynrules import round_trip_errors

SLOW = os.environ.get("BASISGEN_SLOW") == "1"
FEYNRULES = pathlib.Path(os.environ.get("BASISGEN_FEYNRULES", "feynrules-not-set")).expanduser()  # FeynRules directory


def run_wolfram(directory, code, timeout):
    """Run Wolfram Language `code` as a script file (with -code, the
    symbols of the whole input are created before FeynRules is loaded,
    in Global`, and shadow its own)."""
    script = pathlib.Path(directory) / "check.wl"
    script.write_text(code.replace("; ", ";\n"))
    return subprocess.run(
        ["wolframscript", "-file", str(script)], capture_output=True, text=True, timeout=timeout
    )


def renamed_counts(basis, suffix):
    """The counts by class, with the spurion gauge fields (`W_psi`) named as
    the gauge fields at Omega = 1 are in the headers (`W_μ`)."""
    return {(name.replace(suffix, "_μ"), n): count for (name, n), count in counts(basis).items()}


def renamed_text(text, suffix):
    """The text of a spurion basis with its gauge fields (`W_psi`) named as
    those at Omega = 1: `W`, and `W_μ` in the headers of the classes."""
    return "\n".join(
        line.replace(suffix, "_μ" if line.startswith("==") else "")
        for line in text.split("\n")
    )


def model_with_spurions(eft, max_dimension, masses):
    """(physical document with its canonical theory, spurion document,
    the two merged)."""
    doc = to_document(eft.explicit_operators(4, ibp=True), hermiticity=True)
    doc["theory"] = canonical_theory(doc, masses=masses)
    spurions = spurion_basis(eft, max_dimension).to_document()
    return doc, spurions, add_counterterms(doc, spurions)


class TestSpurionGaugeFields(unittest.TestCase):
    def test_toy(self):
        fields, record = spurion_gauge_fields(toy_eft())
        self.assertEqual([field.name for field in fields], ["W_psi", "B_psi"])
        self.assertTrue(all(field.lorentz.is_gauge_field for field in fields))
        self.assertEqual([field.spurion for field in fields], ["psi", "psi"])
        self.assertEqual(fields[0].internal_irrep, irrep("SU2", "2"))
        self.assertEqual(record, [
            {"name": "W_psi", "spurion": "psi", "factor": "SU2"},
            {"name": "B_psi", "spurion": "psi", "factor": None, "abelian_charges": {"U1": "1/2"}},
        ])
        # the abelian field of a single charge is normalized to B
        self.assertEqual(fields[1].gauge_factor, "U1")

    def test_standard_model(self):
        """Ten spurion gauge fields: one per factor under which each
        fermion is charged."""
        fields, _ = spurion_gauge_fields(sm.smeft(1))
        self.assertEqual(
            [field.name for field in fields],
            ["G_Q", "W_Q", "B_Q", "G_u", "B_u", "G_d", "B_d", "W_l", "B_l", "B_e"],
        )

    def test_several_charges(self):
        """Two non-zero charges: one combination, sum_j g_j q_j B_j."""
        psi = Field("psi", None, irrep("SU2", "0"), [1, 2], fermion, Fraction(3, 2), lorentz=spinor_type("L"))
        chi = Field("chi", None, irrep("SU2", "1"), [0, 0], fermion, Fraction(3, 2), lorentz=spinor_type("R"))
        strengths = [Field.strength_tensor(name, irrep("SU2", labels), [0, 0])
                     for name, labels in [("W", "2"), ("B1", "0"), ("B2", "0")]]
        eft = EFT(algebra("SU2"), [psi, psi.conjugate, chi, chi.conjugate] + strengths)
        fields, record = spurion_gauge_fields(eft)
        self.assertEqual([field.name for field in fields], ["U1_psi", "W_chi"])
        self.assertEqual(record[0]["abelian_charges"], {"U1_1": "1", "U1_2": "2"})
        self.assertIsNone(fields[0].gauge_factor)
        doc = spurion_basis(eft, 2, spurion_fields=[psi]).to_document()
        conventions = Conventions.generic(doc, "identity")
        self.assertEqual(conventions.gauge_fields, {"U1_psi_mu": [("U1_1", "1"), ("U1_2", "2")]})
        (op,) = [op for cls in doc["classes"] for op in cls["operators"]]
        self.assertEqual(
            TermWriter(doc, conventions).operator(op, _Symbols(), factor=""),
            "(gU11*B1[mu1] + (2)*gU12*B2[mu1])*(gU11*B1[mu1] + (2)*gU12*B2[mu1])",
        )

    def test_spurion_fields(self):
        """Spurions of the chosen fields only; a field given conjugated."""
        eft = sm.smeft(1)
        fields, _ = spurion_gauge_fields(eft, [sm.ec(1)])
        self.assertEqual([field.name for field in fields], ["B_e"])
        basis = spurion_basis(eft, 2, spurion_fields=[sm.e(1)])
        self.assertEqual(counts(basis), {("B_e^2", 0): 1})


class TestToy(unittest.TestCase):
    """With one spurion, the spurion basis is the Omega = 1 basis with
    renamed gauge fields."""

    def test_counts(self):
        for d, expected in [(2, 2), (3, 2), (4, 25)]:
            with self.subTest(d=d):
                spurions, reference = spurion_basis(toy_eft(), d), counterterm_basis(toy_eft(), d)
                self.assertEqual(spurions.count(), expected)
                self.assertEqual(renamed_counts(spurions, "_psi"), counts(reference))

    def test_documents(self):
        spurions = spurion_basis(toy_eft(), 4).to_document()
        reference = counterterm_basis(toy_eft(), 4).to_document()
        self.assertEqual(validate(spurions), [])
        self.assertEqual(check_semantics(spurions), [])
        self.assertEqual(
            renamed_text(spurion_basis(toy_eft(), 4).to_text(), "_psi"),
            counterterm_basis(toy_eft(), 4).to_text(),
        )
        renamed = [
            [
                [[slot["field"].replace("_psi", "") for slot in term["monomial"]["slots"]]
                 for term in op["terms"]]
                for op in cls["operators"]
            ]
            for cls in spurions["classes"]
        ]
        expected = [
            [
                [[slot["field"] for slot in term["monomial"]["slots"]] for term in op["terms"]]
                for op in cls["operators"]
            ]
            for cls in reference["classes"]
        ]
        self.assertEqual(renamed, expected)


# Spurion gauge fields of the SM
SM_SPURIONS = {field.name: field for field in spurion_gauge_fields(sm.smeft(1))[0]}


class TestOracle(unittest.TestCase):
    """Mixed-species contents. Columns as in
    `test_counterterms.TestOracle`: ours, the 4D rank of ours modulo our
    total derivatives, the momentum-space count (pure-gauge fields). The
    excesses of the momentum count are the eps^mu nu rho sigma of four
    pure-gauge vectors (eps of four momenta of sum 0; not a total
    derivative, as for B G^3 in `test_counterterms.TestSupplemental`)."""

    def cases(self):
        f = SM_SPURIONS
        phi, phic, Q, Qc = sm.phi, sm.phic, sm.Q(1), sm.Qc(1)
        return [
            (f["W_Q"] * f["W_l"], 0, 1, 1, 1),
            (f["W_Q"] * f["W_l"], 2, 1, 1, 1),
            (f["W_Q"] * f["W_l"] * f["B_e"], 1, 3, 3, 3),
            (f["G_Q"] * f["G_u"] * f["W_l"], 0, 0, 0, 0),
            (f["G_Q"] * f["G_u"] * f["B_l"], 1, 3, 3, 3),
            (f["G_Q"] * f["G_u"] * f["G_d"], 1, 6, 6, 6),
            (Q * Qc * f["W_l"], 0, 1, 1, 1),  # the spurion of another field
            (Q * Qc * f["W_l"], 1, 1, 0, 0),  # evanescent, as for l l* W
            (phi * phic * f["W_l"], 1, 2, 2, 2),
            (phi * phic * f["W_Q"] * f["W_l"], 0, 2, 2, 2),
            (f["W_Q"] ** 2 * f["W_l"], 1, 1, 1, 1),
            # eps W_Q W_Q W_l W_l, eps W W_Q W_l and eps B_Q B_u B_d B_e
            (f["W_Q"] ** 2 * f["W_l"] ** 2, 0, 6, 6, 5),
            (sm.W * f["W_Q"] * f["W_l"], 0, 2, 2, 1),
            (f["B_Q"] * f["B_u"] * f["B_d"] * f["B_e"], 0, 4, 4, 3),
        ]

    def test_contents(self):
        for operator, n, ours, ibp, momentum in self.cases():
            with self.subTest(operator=str(operator), n=n):
                reduction = ContentReduction(operator, n, scheme=Scheme.BMHV_4D)
                count = sum(len(s.representatives) for s in reduction.sectors())
                self.assertEqual(
                    (count, count_4d_with_ibp(operator, n, scheme=Scheme.BMHV_4D),
                     momentum_count_with_statistics(operator, n, scheme=Scheme.BMHV_4D)),
                    (ours, ibp, momentum),
                )


class TestConstruction(unittest.TestCase):
    """For SU(2), Omega = R(g) with g = exp(i t X) (to order t^2) and
    R the doublet and the triplet, the spurion gauge field
    A^a = (i/(g T(R))) tr(T^a (D Omega) Omega^dagger) does not depend on
    R, is A at X = 0, its antisymmetric covariant jets are
    F - i g [A^(Omega), A^(Omega)], and its symmetric covariant jets up to
    n = 2 are free (the Taylor coefficients of X are in triangular
    bijection with them)."""

    ORDER = 2

    @classmethod
    def setUpClass(cls):
        cls.x = sp.symbols("x0:2")  # two coordinates are enough
        cls.g, cls.t = sp.symbols("g t")
        half = [sp.Matrix([[0, 1], [1, 0]]) / 2, sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2,
                sp.Matrix([[1, 0], [0, -1]]) / 2]
        adjoint = [
            sp.Matrix(3, 3, lambda b, c: -sp.I * sp.LeviCivita(a, b, c)) for a in range(3)
        ]
        cls.reps = {"doublet": (half, sp.Rational(1, 2)), "triplet": (adjoint, 2)}
        cls.A = [[sp.Function("A{}{}".format(a, mu))(*cls.x) for a in range(3)] for mu in range(2)]
        cls.X = [sp.Function("X{}".format(a))(*cls.x) for a in range(3)]

    def truncate(self, expression):
        expression = sp.expand(expression)
        return sum(expression.coeff(self.t, k) * self.t ** k for k in range(self.ORDER + 1))

    def omega(self, generators, X, order):
        """R(exp(i t X)) to order t^order, and its inverse."""
        M = sum((X[a] * generators[a] for a in range(3)), sp.zeros(generators[0].rows))

        def series(sign):
            out, power = sp.eye(M.rows), sp.eye(M.rows)
            for k in range(1, order + 1):
                power = power * (sign * sp.I * self.t * M)
                out += power / sp.factorial(k)
            return out

        return series(1), series(-1)

    def spurion_field(self, rep, X, gauge=True, order=None):
        """[mu][a] components of the spurion gauge field (at A = 0 without
        `gauge`)."""
        generators, index = self.reps[rep]
        omega, inverse = self.omega(generators, X, order or self.ORDER)
        out = []
        for mu in range(2):
            A = sum((self.A[mu][a] * generators[a] for a in range(3)), sp.zeros(omega.rows))
            A = A if gauge else sp.zeros(omega.rows)
            M = (omega.diff(self.x[mu]) - sp.I * self.g * A * omega) * inverse
            out.append([
                self.truncate(sp.I / (self.g * index) * (generators[a] * M).trace())
                for a in range(3)
            ])
        return out

    def test_representation_independence(self):
        doublet, triplet = self.spurion_field("doublet", self.X), self.spurion_field("triplet", self.X)
        for mu in range(2):
            for a in range(3):
                self.assertEqual(sp.expand(doublet[mu][a] - triplet[mu][a]), 0)
                self.assertEqual(sp.expand(doublet[mu][a].subs(self.t, 0) - self.A[mu][a]), 0)
        # and it depends on X
        self.assertNotEqual(sp.expand(doublet[0][0].coeff(self.t, 1)), 0)

    def covariant(self, V, A, nu):
        """D_nu of adjoint components V[a] (structure constants eps)."""
        return [
            V[a].diff(self.x[nu]) + self.g * sum(
                sp.LeviCivita(a, b, c) * A[nu][b] * V[c] for b in range(3) for c in range(3)
            )
            for a in range(3)
        ]

    def test_antisymmetric_jets(self):
        S = self.spurion_field("doublet", self.X)
        A, g = self.A, self.g
        mu, nu = 0, 1
        D_mu_S_nu = self.covariant(S[nu], A, mu)
        D_nu_S_mu = self.covariant(S[mu], A, nu)
        for a in range(3):
            F = A[nu][a].diff(self.x[mu]) - A[mu][a].diff(self.x[nu]) + g * sum(
                sp.LeviCivita(a, b, c) * A[mu][b] * A[nu][c] for b in range(3) for c in range(3)
            )
            # -i g [S_mu, S_nu]^a = g eps^abc S_mu^b S_nu^c
            commutator = g * sum(
                sp.LeviCivita(a, b, c) * S[mu][b] * S[nu][c] for b in range(3) for c in range(3)
            )
            difference = D_mu_S_nu[a] - D_nu_S_mu[a] - F - commutator
            self.assertEqual(self.truncate(difference), 0)

    def test_symmetric_jets_are_free(self):
        """At A = 0 and to first order in t, D_(mu_1 ... D_mu_n S_nu)(0) =
        -(1/g) partial_(mu_1 ... mu_n nu) X(0): every symmetric tensor of
        rank n + 1, n <= 2, is reached by the Taylor coefficients of X."""
        coefficients = []
        X = []
        for a in range(3):
            terms = 0
            for degree in range(1, 4):
                for powers in itertools.combinations_with_replacement(range(2), degree):
                    c = sp.Symbol("c{}_{}".format(a, "".join(map(str, powers))))
                    coefficients.append(c)
                    terms += c * sp.Mul(*(self.x[p] for p in powers))
            X.append(terms)
        S = self.spurion_field("doublet", X, gauge=False, order=1)
        S = [[sp.expand(component).coeff(self.t, 1) for component in row] for row in S]
        for n in range(3):
            jets = []
            for indices in itertools.combinations_with_replacement(range(2), n + 1):
                for a in range(3):
                    value = 0
                    for order in set(itertools.permutations(indices)):
                        *derivatives, nu = order
                        term = S[nu][a]
                        for mu in derivatives:
                            term = term.diff(self.x[mu])
                        value += term
                    jets.append(sp.expand(value.subs({x: 0 for x in self.x})))
            jacobian = sp.Matrix([[sp.diff(jet, c) for c in coefficients] for jet in jets])
            with self.subTest(n=n):
                self.assertEqual(jacobian.rank(), len(jets))


class TestIdentityLimit(unittest.TestCase):
    """The identity limit Omega -> 1 of the spurion basis."""

    @classmethod
    def setUpClass(cls):
        eft = sm.smeft(1)
        cls.spurions = spurion_basis(eft, 4)
        cls.reference = counterterm_basis(eft, 4)
        cls.limit = identity_limit(cls.spurions, cls.reference)

    def test_toy_is_a_renaming(self):
        limit = identity_limit(spurion_basis(toy_eft(), 4), counterterm_basis(toy_eft(), 4))
        self.assertEqual(len(limit), 25)
        for (operator, n, shapes, representative), image in limit.items():
            ((target, value),) = image.items()
            self.assertEqual(str(target[0]), str(operator).replace("_psi", "_μ"))
            self.assertEqual((target[1], target[2], target[3], value), (n, shapes, representative, 1))

    def test_span(self):
        """The images of the 1320 spurion operators span the 51 (3 at d = 2)
        operators of the Omega = 1 basis, content by content."""
        self.assertEqual((self.spurions.count(), self.reference.count()), (1320, 51))
        self.assertEqual(len(self.limit), 1320)
        images = defaultdict(list)
        for image in self.limit.values():
            for target in {key[:3] for key in image}:
                images[target].append({key[3]: value for key, value in image.items() if key[:3] == target})
        total = d2 = 0
        for (operator, n), (item,) in self.reference.items():
            for sector in item.sectors:
                rows = [
                    [image.get(representative, 0) for representative in sector.representatives]
                    for image in images[(operator, n, sector.shapes)]
                ]
                with self.subTest(content=str(operator), n=n):
                    self.assertEqual(sp.Matrix(rows).rank(), len(sector.representatives))
                total += len(sector.representatives)
                if operator.dimension + n == 2:
                    d2 += len(sector.representatives)
        self.assertEqual((total, d2), (51, 3))

    def test_values(self):
        """4D check of the map on the bosonic contents without derivatives
        (no IBP): each spurion operator, evaluated with every spurion gauge
        field of a factor set to its Omega = 1 field, equals its image."""
        spurions = to_document(self.spurions, hermiticity=False)
        reference = to_document(self.reference, hermiticity=False)
        store = FieldStore(reference, seed=3)
        target_of = {
            field["gauge_factor"]: field["name"] for field in reference["model"]["fields"]
            if field["lorentz"] == "gauge_field"
        }
        renamed = {
            field["name"]: target_of[field["gauge_factor"]] for field in spurions["model"]["fields"]
            if field["lorentz"] == "gauge_field"
        }

        def operators(basis, doc):
            out = {}
            for ((operator, n), (item,)), cls in zip(basis.items(), doc["classes"]):
                keys = [
                    (operator, n, sector.shapes, representative)
                    for sector in item.sectors for representative in sector.representatives
                ]
                self.assertEqual(len(keys), len(cls["operators"]))
                out.update(zip(keys, cls["operators"]))
            return out

        def value(op, doc, rename):
            total = 0
            for term in op["terms"]:
                monomial = dict(term["monomial"], slots=[
                    dict(slot, field=rename.get(slot["field"], slot["field"]))
                    for slot in term["monomial"]["slots"]
                ])
                total += complex(parse_exact(term["factor"])) * evaluate_monomial(monomial, doc, store)[1]
            return total

        def chern_simons(operator):
            """F A^(i) A^(j): its image is modulo the total derivative
            eps f F A A (`chern_simons_relations`), not zero pointwise."""
            kinds = [field.lorentz for field in operator.content.elements()]
            return (
                sum(kind.is_field_strength for kind in kinds) == 1
                and sum(kind.is_gauge_field for kind in kinds) == 2 == len(kinds) - 1
            )

        sources, targets = operators(self.spurions, spurions), operators(self.reference, reference)
        checked = 0
        for key, image in self.limit.items():
            operator, n = key[:2]
            if n or any(field.statistics.name == "FERMION" for field in operator.content):
                continue
            if chern_simons(operator):
                continue
            expected = sum(complex(v) * value(targets[k], reference, {}) for k, v in image.items())
            actual = value(sources[key], spurions, renamed)
            with self.subTest(operator=str(operator), representative=key[3]):
                self.assertAlmostEqual(abs(actual - expected), 0, delta=1e-8 * max(1, abs(actual)))
            checked += 1
        self.assertGreater(checked, 100)

    def test_options_must_agree(self):
        with self.assertRaises(ValueError):
            identity_limit(spurion_basis(toy_eft(), 2, ibp=False), counterterm_basis(toy_eft(), 2, ibp=False))
        with self.assertRaises(ValueError):
            identity_limit(spurion_basis(toy_eft(), 2), counterterm_basis(toy_eft(), 2, scheme=Scheme.NDR_4D))


class TestDocument(unittest.TestCase):
    def test_entries(self):
        doc = spurion_basis(toy_eft(), 4).to_document()
        fields = {f["name"]: f for f in doc["model"]["fields"] if f["lorentz"] == "gauge_field"}
        self.assertEqual(sorted(fields), ["B_psi_mu", "W_psi_mu"])
        self.assertEqual(fields["W_psi_mu"]["spurion"], "psi")
        self.assertEqual(fields["W_psi_mu"]["display"], "W_psi")
        self.assertEqual(fields["B_psi_mu"]["abelian_charges"], {"U1": "1/2"})
        record = doc["options"]["counterterms"]
        self.assertEqual(record["kind"], "bmhv_spurion_counterterms")
        self.assertEqual(record["gauge_fields"][0], {"name": "W_psi_mu", "spurion": "psi", "factor": "SU2"})
        self.assertIn("(D_mu g_i) g_i^-1", record["definition"])

    def test_standard_model(self):
        doc = spurion_basis(sm.smeft(1), 4).to_document()
        self.assertEqual((validate(doc), check_semantics(doc)), ([], []))
        self.assertEqual(sum(len(cls["operators"]) for cls in doc["classes"]), 1320)


class TestWriters(unittest.TestCase):
    """Documents and model writers of the spurion basis."""

    @classmethod
    def setUpClass(cls):
        cls.toy = model_with_spurions(toy_eft(), 4, {"H": "MH"})
        cls.abelian = model_with_spurions(abelian_eft(), 6, {"H": "MH"})

    def test_modes(self):
        merged = self.toy[2]
        fields = Conventions.generic(merged)
        self.assertEqual(fields.backgrounds, {"W_psi_mu": "Wpsi", "B_psi_mu": "Bpsi"})
        self.assertEqual(fields.gauge_fields, {})
        identity = Conventions.generic(merged, "identity")
        self.assertEqual(identity.backgrounds, {})
        self.assertEqual(identity.gauge_fields, {"W_psi_mu": [("SU2", None)], "B_psi_mu": [("U1", None)]})
        # an Omega = 1 document is always in the identity mode
        self.assertEqual(Conventions.generic(counterterm_basis(toy_eft(), 2).to_document()).backgrounds, {})
        texts = {}
        for mode, conventions in (("fields", fields), ("identity", identity)):
            writer = TermWriter(merged, conventions)
            texts[mode] = {
                op["coefficient"]["name"]: writer.operator(op, _Symbols())
                for cls in merged["classes"] for op in cls["operators"]
            }
        self.assertEqual(
            texts["fields"]["W_psi_mu2D2_1"],
            "alphaWxpsixmu2D2x1*DC[Wpsi[mu1, ga1], mu1]*DC[Wpsi[mu2, ga1], mu2]",
        )
        self.assertEqual(
            texts["identity"]["W_psi_mu2D2_1"],
            "alphaWxpsixmu2D2x1*DC[W[mu1, ga1], mu1]*DC[W[mu2, ga1], mu2]",
        )
        self.assertEqual(
            texts["fields"]["B_psi_mu2D2_1"], "alphaBxpsixmu2D2x1*del[Bpsi[mu1], mu1]*del[Bpsi[mu2], mu2]"
        )

    def test_feynrules_round_trip(self):
        for doc in (self.toy[2], self.abelian[2]):
            for mode in ("fields", "identity"):
                with self.subTest(mode=mode):
                    conventions = Conventions.generic(doc, mode)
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

    def test_standard_model_round_trips(self):
        """Ten spurion gauge fields as background classes (in the identity
        mode the spurions of a factor are one field: no round trip)."""
        merged = model_with_spurions(sm.smeft(1), 4, {"phi": "MH"})[2]
        conventions = Conventions.generic(merged)
        self.assertEqual(len(conventions.backgrounds), 10)
        self.assertEqual(round_trip_errors(merged, conventions)[:3], [])

    def test_feynrules_file(self):
        doc, spurions, _ = self.toy
        with tempfile.TemporaryDirectory() as directory:
            paths = feynrules.write_feynrules_model(doc, directory, "Toy", counterterms=spurions)
            text = pathlib.Path(paths["Toy.fr"]).read_text()
        classes = text[text.index("M$ClassesDescription"):text.index("M$Parameters")]
        self.assertIn("ClassName -> Wpsi", classes)
        self.assertIn("ClassName -> Bpsi", classes)
        self.assertIn("(D_mu g_i) g_i^-1", text)
        self.assertIn("DC[Wpsi[mu1, ga1], mu1]", text)

    def test_matching_problem(self):
        from basisgen.lorentz import scalar_type
        from basisgen.matching import feynrules_files, matching_problem

        sigma = Field("sigma", None, irrep("SU2", "0"), [0], lorentz=scalar_type)
        eft = toy_eft()
        problem = matching_problem(
            algebra("SU2"), list(eft.fields) + [sigma], {"sigma"}, {"sigma": "Msigma"}, 4, 4,
            counterterms="spurion",
        )
        uv = problem["uv"]["document"]
        self.assertEqual(uv["options"]["counterterms"]["kind"], "bmhv_spurion_counterterms")
        self.assertIn("ctWxpsixmu2x1", {p["name"] for p in uv["theory"]["parameters"]})
        self.assertIn("ClassName -> Wpsi", feynrules_files(problem)["UV.fr"])
        with self.assertRaises(ValueError):
            matching_problem(algebra("SU2"), list(eft.fields) + [sigma], {"sigma"},
                             {"sigma": "Msigma"}, 4, 4, counterterms="other")

    @unittest.skipUnless(
        SLOW and shutil.which("wolframscript") and FEYNRULES.is_dir(),
        "needs BASISGEN_SLOW=1, wolframscript and BASISGEN_FEYNRULES",
    )
    def test_feynrules_loads(self):
        """FeynRules loads the toy model with its d = 4 spurion
        counterterms (fields mode): hermitian, and D_nu Wpsi_mu is
        covariant in the adjoint (a Wpsi Wpsi W vertex)."""
        doc, spurions, _ = self.toy
        with tempfile.TemporaryDirectory() as directory:
            feynrules.write_feynrules_model(doc, directory, "Toy", counterterms=spurions)
            code = (
                '$FeynRulesPath = "{0}"; SetDirectory[$FeynRulesPath]; << FeynRules`; '
                'SetDirectory["{1}"]; LoadModel["Toy.fr"]; '
                'Print["HERMITIAN ", CheckHermiticity[Ltot] === {{}}]; '
                'Print["VERTICES ", Length[FeynmanRules[Ltot, SelectParticles -> {{Wpsi, Wpsi, W}}]]];'
            ).format(FEYNRULES, directory)
            result = run_wolfram(directory, code, timeout=900)
        self.assertIn("HERMITIAN True", result.stdout)
        self.assertIn("VERTICES 1", result.stdout)


if __name__ == "__main__":
    unittest.main()


class TestOmega(unittest.TestCase):
    """The spurion basis written with the spurions Omega (`omega_document`)."""

    @classmethod
    def setUpClass(cls):
        from basisgen.omega import omega_document

        cls.omega_document = staticmethod(omega_document)
        cls.spurions = spurion_basis(toy_eft(), 4).to_document()
        cls.doc = omega_document(cls.spurions)
        cls.generic = omega_document(cls.spurions, unitary=False)

    def test_document(self):
        doc = self.doc
        self.assertEqual(validate(doc), [])
        fields = {field["name"]: field for field in doc["model"]["fields"]}
        self.assertNotIn("W_psi_mu", fields)
        omega = fields["Omegapsi"]
        self.assertEqual(
            (omega["lorentz"], omega["dimension"], omega["gauge"], omega["global"], omega["spurion"]),
            ("scalar", "0", ["SU2_2"], ["H_psi"], "psi"),
        )
        self.assertEqual(doc["model"]["global_indices"][0]["dimension"], 2)
        record = doc["options"]["counterterms"]
        self.assertEqual(record["form"], "omega")
        self.assertIs(record["unitary"], True)
        self.assertIs(self.generic["options"]["counterterms"]["unitary"], False)
        self.assertEqual(validate(self.generic), [])
        self.assertEqual(record["omegas"], [{"field": "Omegapsi", "spurion": "psi", "global_index": "H_psi"}])
        # the same operators: ids and coefficients; the classes of the same
        # content in Omega are merged, with their operators in order
        self.assertEqual(
            sorted(op["id"] for cls in doc["classes"] for op in cls["operators"]),
            sorted(op["id"] for cls in self.spurions["classes"] for op in cls["operators"]),
        )
        for form in (doc, self.generic):
            document = Document(form)
            headers = [document.class_header(cls) for cls in form["classes"]]
            self.assertEqual(len(headers), len(set(headers)))
            self.assertEqual(sum(document.count(by_class=True).values()), document.count())
            self.assertEqual(document.count(), Document(self.spurions).count())
        positions = {
            op["id"]: n for n, op in enumerate(op for cls in self.spurions["classes"] for op in cls["operators"])
        }
        for cls in doc["classes"]:
            numbers = [positions[op["id"]] for op in cls["operators"]]
            self.assertEqual(numbers, sorted(numbers))
        couplings = {
            op["coefficient"]["name"]: op.get("couplings")
            for cls in doc["classes"] for op in cls["operators"]
        }
        self.assertEqual(couplings["W_psi_mu2B_psi_muD1_1"], {"SU2": -2, "U1": -1})
        self.assertEqual(couplings["HHbarW_psi_muD1_1"], {"SU2": -1})
        with self.assertRaises(ValueError):
            self.omega_document(doc)  # twice
        with self.assertRaises(ValueError):
            self.omega_document(counterterm_basis(toy_eft(), 2).to_document())

    def test_text(self):
        """B_psi_mu B_psi^mu = (i tr M)^2 / g'^2 with M = (D Omega) Omega^dagger
        (unitary), or with its anti-hermitian part K (generic)."""
        texts = Document.load(self.doc).to_text()
        self.assertIn(
            "g_U1^-2 (-D_μ Omega_psi[o1,k1] Omega_psi*[o1,k1] D^μ Omega_psi[o2,k2] Omega_psi*[o2,k2])",
            texts,
        )
        self.assertIn(
            "g_U1^-2 (-1/4 Omega_psi[o1,k1] D_μ Omega_psi*[o1,k1] Omega_psi[o2,k2] D^μ Omega_psi*[o2,k2] "
            "+ 1/4 Omega_psi[o1,k1] D_μ Omega_psi*[o1,k1] D^μ Omega_psi[o2,k2] Omega_psi*[o2,k2] "
            "+ 1/4 D_μ Omega_psi[o1,k1] Omega_psi*[o1,k1] Omega_psi[o2,k2] D^μ Omega_psi*[o2,k2] "
            "- 1/4 D_μ Omega_psi[o1,k1] Omega_psi*[o1,k1] D^μ Omega_psi[o2,k2] Omega_psi*[o2,k2])",
            Document.load(self.generic).to_text(),
        )
        latex = Document.load(self.doc).to_latex()
        self.assertIn(r"g_{\mathrm{U1}}^{-2}", latex)

    def test_unitary_form(self):
        """In the unitary form every Omega is derived (no relation of
        D_(S) (Omega Omega^dagger) = 0 applies), with far fewer terms."""
        def terms(doc):
            return [term for cls in doc["classes"] for op in cls["operators"] for term in op["terms"]]

        underived = [
            slot for term in terms(self.doc) for slot in term["monomial"]["slots"]
            if slot["field"] == "Omegapsi" and not slot["conjugate"] and not slot.get("derivatives")
        ]
        self.assertEqual(underived, [])
        self.assertEqual((len(terms(self.doc)), len(terms(self.generic))), (39, 176))

    def test_values(self):
        """With a concrete unitary Omega(x) and backgrounds (`omega_eval`),
        every operator equals its spurion-gauge-field form, the A^(psi)
        computed from Omega: the substitution is exact, in both forms."""
        from test.omega_eval import ToyConfiguration

        configuration = ToyConfiguration()
        self.assertEqual(self.errors(self.doc, configuration), [])
        self.assertEqual(self.errors(self.generic, configuration), [])

        # sensitivity: without the M^dagger terms of K = (M - M^dagger)/2,
        # the weights are wrong
        from basisgen import omega

        original = omega._slot_terms

        def unweighted(slot, spurion, projection, labels, unitary=True):
            return [
                term for term in original(slot, spurion, projection, labels, unitary)
                if term[1][0].get("derivatives")
            ]

        with mock.patch.object(omega, "_slot_terms", unweighted):
            wrong = self.omega_document(self.spurions, unitary=False)
        self.assertGreater(len(self.errors(wrong, configuration)), 3)
        # and the weights |S|/(n + 1) of the unitary jets
        with mock.patch.object(omega, "_jet_weight", lambda size, n, unitary: sp.Rational(int(size > 0), n)):
            wrong = self.omega_document(self.spurions)
        self.assertGreater(len(self.errors(wrong, configuration)), 3)

    def errors(self, doc, configuration):
        from test.feynrules_eval import evaluate_operator

        store_a, store_omega = FieldStore(self.spurions, 5), FieldStore(doc, 5)
        store_omega.cache, store_omega.rng = store_a.cache, store_a.rng  # the other fields
        for n in range(3):
            W, B = configuration.gauge_field_jets(n)
            store_a.cache[("W_psi_mu", False, None, n, None)] = W
            store_a.cache[("B_psi_mu", False, None, n, None)] = B
        for n in range(4):
            jets = configuration.omega_jets(n)
            store_omega.cache[("Omegapsi", False, None, n, None)] = jets
            store_omega.cache[("Omegapsi", True, None, n, None)] = jets.conj()
        g = {"SU2": configuration.g, "U1": configuration.gp}
        errors = []
        omega_operators = {op["id"]: op for cls in doc["classes"] for op in cls["operators"]}
        for cls_a in self.spurions["classes"]:
            for op_a in cls_a["operators"]:
                op_omega = omega_operators[op_a["id"]]
                _, expected = evaluate_operator(op_a, self.spurions, store_a)
                _, actual = evaluate_operator(op_omega, doc, store_omega)
                for name, power in op_omega.get("couplings", {}).items():
                    actual *= g[name] ** power
                if abs(actual - expected) > 1e-8 * max(1, abs(expected)):
                    errors.append((op_a["coefficient"]["name"], expected, actual))
        return errors

    def test_standard_model(self):
        doc = self.omega_document(spurion_basis(sm.smeft(1), 4).to_document())
        self.assertEqual(check_semantics(doc), [])  # (the schema is checked on the toy: slow)
        omegas = {field["name"]: field for field in doc["model"]["fields"] if "spurion" in field}
        self.assertEqual(sorted(omegas), ["OmegaQ", "Omegad", "Omegae", "Omegal", "Omegau"])
        self.assertEqual(omegas["OmegaQ"]["global"], ["H_Q"])
        self.assertNotIn("global", omegas["Omegae"])  # a phase
        self.assertEqual(
            {entry["id"]: entry["dimension"] for entry in doc["model"]["global_indices"]},
            {"H_Q": 6, "H_u": 3, "H_d": 3, "H_l": 2},
        )

    def test_writers(self):
        """Round trips; for the SM, of the classes with at most two spurion
        gauge fields (the others have up to 2^4 terms: slow)."""
        from basisgen.serialization import select_classes

        def small(cls):
            return sum(item["multiplicity"] for item in cls["content"] if item["field"].startswith("Omega")) <= 4

        for eft, masses in [(toy_eft(), {"H": "MH"}), (sm.smeft(1), {"phi": "MH"})]:
            doc = to_document(eft.explicit_operators(4, ibp=True), hermiticity=True)
            doc["theory"] = canonical_theory(doc, masses=masses)
            counterterms = self.omega_document(spurion_basis(eft, 4).to_document())
            standard_model = eft is not toy_eft and len(doc["model"]["fields"]) > 6
            if standard_model:
                counterterms = select_classes(counterterms, small)
            merged = add_counterterms(doc, counterterms)
            with self.subTest(fields=len(merged["model"]["fields"])):
                self.assertEqual(check_semantics(merged) if standard_model else validate(merged), [])
                conventions = Conventions.generic(merged)
                self.assertEqual(round_trip_errors(merged, conventions)[:3], [])
        text = ModelWriter(merged, "SM", conventions).fr_file()
        self.assertIn("for a unitary Omega", text)
        self.assertIn("ClassName -> OmegaQ", text)
        self.assertIn("IndexRange[Index[HQ]] = Range[6];", text)
        self.assertIn("gSU2^(-2)", text)

    def test_matching_problem(self):
        from basisgen.lorentz import scalar_type
        from basisgen.matching import feynrules_files, matching_problem

        sigma = Field("sigma", None, irrep("SU2", "0"), [0], lorentz=scalar_type)
        eft = toy_eft()
        problem = matching_problem(
            algebra("SU2"), list(eft.fields) + [sigma], {"sigma"}, {"sigma": "Msigma"}, 4, 4,
            counterterms="omega",
        )
        uv = problem["uv"]["document"]
        self.assertEqual(uv["options"]["counterterms"]["form"], "omega")
        self.assertIn("ClassName -> Omegapsi", feynrules_files(problem)["UV.fr"])

    @unittest.skipUnless(
        SLOW and shutil.which("wolframscript") and FEYNRULES.is_dir(),
        "needs BASISGEN_SLOW=1, wolframscript and BASISGEN_FEYNRULES",
    )
    def test_feynrules_loads(self):
        """FeynRules loads the toy model with its d = 4 counterterms written
        with Omega, an unconstrained complex field, and the blocks with at
        most four Omegas are hermitian (the whole Lagrangian takes too
        long). Hermiticity off the unitary manifold needs the
        anti-hermitian part K of (D Omega) Omega^dagger: the generic form."""
        import re

        doc = to_document(toy_eft().explicit_operators(4, ibp=True), hermiticity=True)
        doc["theory"] = canonical_theory(doc, masses={"H": "MH"})
        with tempfile.TemporaryDirectory() as directory:
            paths = feynrules.write_feynrules_model(doc, directory, "Toy", counterterms=self.generic)
            text = pathlib.Path(paths["Toy.fr"]).read_text()
            blocks = [
                name for header, name in re.findall(r"\(\* (.*) \*\)\n(LBasis\d+) :=", text)
                if "Omega" in header and "^3" not in header and "^4" not in header
                and "D^4" not in header
            ]
            self.assertGreaterEqual(len(blocks), 5)
            code = (
                '$FeynRulesPath = "{0}"; SetDirectory[$FeynRulesPath]; << FeynRules`; '
                'SetDirectory["{1}"]; LoadModel["Toy.fr"]; '
                'Print["HERMITIAN ", And @@ (CheckHermiticity[#] === {{}} & /@ {{{2}}})];'
            ).format(FEYNRULES, directory, ", ".join(blocks))
            result = run_wolfram(directory, code, timeout=1800)
        self.assertIn("HERMITIAN True", result.stdout)
