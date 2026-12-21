"""The 4D relations of Green's bases (`basisgen.four_dimensions`)."""

import copy
import unittest
import warnings

import numpy as np

import basisgen as bg
from basisgen import standard_model as sm
from basisgen.explicit import slot_lists
from basisgen.four_dimensions import exact_kernel, lorentz_singlets, slot_list_relations
from basisgen.lorentz_structures import EpsilonPolicy, lorentz_structures
from basisgen.optional_sympy_import import sp
from basisgen.serialization import check_semantics

from test.lorentz4d import (
    _massless_momenta,
    _random,
    evaluate,
    evaluation_matrix,
    momentum_slot_tensors,
    on_shell_count,
    on_shell_polarizations,
    to_numpy,
    v1_count_with_ibp,
    v1_on_shell_count,
)

phi, phic, B, W, G = sm.phi, sm.phic, sm.B, sm.W, sm.G
l, lc, e, ec = sm.L(1), sm.Lc(1), sm.e(1), sm.ec(1)
Q, Qc, u, uc, d, dc = sm.Q(1), sm.Qc(1), sm.u(1), sm.uc(1), sm.d(1), sm.dc(1)

# (field content, maximum number of derivatives)
CONTENTS = [
    (l * lc * e * ec, 1),
    (Q * uc * l * ec, 0),
    (Q * Q * Q * l, 0),
    (e * e * ec * ec, 0),
    (W * W * W, 1),
    (B * B * phi * phic, 2),
    (l * lc * phi * phic, 2),
    (Q * uc * B * phic, 1),
    (l * lc * W, 2),
    (phi * phic, 4),
]


def ids(cls):
    return {op["id"]: op["coefficient"]["name"] for op in cls["operators"]}


def relations(doc, cls_header):
    """{operator name: [(shapes, {(name, conjugate): factor})]} of a class."""
    document = bg.Document(doc)
    for cls in doc["classes"]:
        if document.class_header(cls) == cls_header:
            names = ids(cls)
            return {
                op["coefficient"]["name"]: [
                    (
                        relation["shapes"],
                        {
                            (names[term["operator"]], term["conjugate"]): term["factor"]
                            for term in relation["terms"]
                        },
                    )
                    for relation in op["annotations"]["four_dimensional"]["relations"]
                ]
                for op in cls["operators"]
            }
    raise KeyError(cls_header)


def contact_amplitudes(reduction, seed=0, off_shell=False):
    """[sample, structure x gauge index] values of the operators of a class
    on massless on-shell kinematics with momentum conservation (or, with
    `off_shell`, random momenta and polarizations of the same size)."""
    rng = np.random.default_rng(seed)
    fields = reduction.fields
    momenta = _massless_momenta(len(fields), 2 * len(reduction.basis) + 8, rng)
    momenta = {k: momenta[:, k] for k in range(len(fields))}
    polarizations = on_shell_polarizations(fields, momenta, rng)
    if off_shell:
        momenta = {k: _random(p.shape, rng) for k, p in momenta.items()}
        polarizations = {k: _random(v.shape, rng) for k, v in polarizations.items()}
    tensors, columns = {}, []
    for distribution, structure in reduction.basis:
        if distribution not in tensors:
            tensors[distribution] = momentum_slot_tensors(
                reduction.slot_lists[distribution], momenta, polarizations
            )
        columns.append(evaluate(structure, tensors[distribution]))
    return np.kron(np.array(columns).T, np.eye(len(reduction.gauge)))


def on_shell_relations(doc, cls_header):
    """{operator name: (on-shell relations, on-shell conjugate relations)}
    of a class, each [(shapes, {(name, conjugate): factor})]."""
    document = bg.Document(doc)
    for cls in doc["classes"]:
        if document.class_header(cls) == cls_header:
            names = ids(cls)

            def entries(relations):
                return [
                    (
                        relation["shapes"],
                        {
                            (names[term["operator"]], term["conjugate"]): term["factor"]
                            for term in relation["terms"]
                        },
                    )
                    for relation in relations
                ]

            return {
                op["coefficient"]["name"]: tuple(
                    entries(op["annotations"]["four_dimensional"].get(key, []))
                    for key in ("on_shell_relations", "on_shell_conjugate_relations")
                )
                for op in cls["operators"]
            }
    raise KeyError(cls_header)


class TestExactKernel(unittest.TestCase):
    def test_reconstruction(self):
        """Columns that are Gaussian-rational combinations of earlier ones,
        with large denominators: reconstructed exactly."""
        rng = np.random.default_rng(1)
        rows, independent = 12, 5
        real = rng.integers(-50, 50, (rows, independent))
        imaginary = rng.integers(-50, 50, (rows, independent))
        combinations = [
            {0: sp.QQ_I(sp.QQ(3, 7), sp.QQ(-1, 2)), 3: sp.QQ_I(5, 0)},
            {1: sp.QQ_I(0, sp.QQ(1, 1001))},
            {0: sp.QQ_I(sp.QQ(123457, 99), 0), 2: sp.QQ_I(1, 1), 4: sp.QQ_I(-2, 3)},
        ]
        scale = 7 * 2 * 1001 * 99
        columns = [(scale * real[:, n], scale * imaginary[:, n]) for n in range(independent)]
        for combination in combinations:
            re = sum(
                int(v.x * scale) * real[:, c] - int(v.y * scale) * imaginary[:, c]
                for c, v in combination.items()
            )
            im = sum(
                int(v.x * scale) * imaginary[:, c] + int(v.y * scale) * real[:, c]
                for c, v in combination.items()
            )
            columns.append((re, im))
        re = np.array([c[0] for c in columns]).T.astype(np.int64)
        im = np.array([c[1] for c in columns]).T.astype(np.int64)
        rank, found = exact_kernel(re, im)
        self.assertEqual(rank, independent)
        self.assertEqual(found, [(independent + n, c) for n, c in enumerate(combinations)])


class TestSlotListRelations(unittest.TestCase):
    def test_relations_hold_and_are_complete(self):
        """One relation per structure beyond the 4D singlets, each zero on
        the (floating-point) values of the test oracle."""
        for content, max_derivatives in CONTENTS:
            for n in range(max_derivatives + 1):
                for slot_list in slot_lists(content, n):
                    structures = lorentz_structures(
                        slot_list, epsilon_policy=EpsilonPolicy.MATCHMAKER
                    )
                    if not structures:
                        continue
                    with self.subTest(slot_list=str(slot_list)):
                        found = slot_list_relations(structures, slot_list)
                        self.assertEqual(
                            len(structures) - len(found), lorentz_singlets(slot_list)
                        )
                        values = evaluation_matrix(structures, seed=5)
                        scale = np.abs(values).max()
                        for index, combination in found:
                            self.assertTrue(all(other < index for other in combination))
                            vector = np.zeros(len(structures), dtype=complex)
                            vector[index] = 1
                            for other, value in combination.items():
                                vector[other] = -complex(sp.QQ_I.to_sympy(value))
                            self.assertLess(np.abs(values @ vector).max(), 1e-9 * scale)

    def test_structures_that_do_not_span(self):
        slot_list = next(iter(slot_lists(W * W * W, 0)))
        structures = lorentz_structures(slot_list, epsilon_policy=EpsilonPolicy.NEVER)
        with self.assertRaisesRegex(ValueError, "span 1 of its 2"):
            slot_list_relations(structures, slot_list)

    def test_classes_without_structures(self):
        """A class whose slot lists have no structures is not in the
        Green's basis; the 4D bases still certify it, also on shell."""
        eft = bg.smeft(1)
        dipoles = [l * ec * phic * B, lc * e * phi * B]
        for on_shell in (False, True):
            with self.subTest(on_shell=on_shell):
                basis = eft.green_basis(6, content_filter=dipoles).in_4D(on_shell=on_shell)
                self.assertEqual(basis.count(), 2)
                # without sigma^{mu nu} = Gamma^(2), the dipoles have no structures
                green = eft.green_basis(6, content_filter=dipoles, max_gamma_rank=1)
                self.assertEqual((len(green), len(green.empty)), (0, 2))
                with self.assertRaisesRegex(ValueError, "span 0 of its 1"):
                    green.in_4D(on_shell=on_shell)


class TestCounts(unittest.TestCase):
    def test_smeft(self):
        """The 4D parameters are the counting's, without the EOM."""
        for flavors, expected in [(1, 187), (3, 3830)]:
            eft = bg.smeft(flavors)
            four = eft.green_basis(6).in_4D()
            self.assertEqual(eft.invariants(6, use_eom=False).count(flavors=True), expected)
            self.assertEqual(four.count(flavors=True), expected)
            # with flavors, as many operators as with one
            self.assertEqual(four.count(), 187)

    def test_smeft_on_shell_as_the_literature(self):
        """With 3 flavors, the on-shell bases have the operators of the
        bases of the literature, with their conjugates: 84 at dimension 6
        (the Warsaw basis and its 4 baryon-number-violating operators) and
        36 at dimension 7 (18 and their conjugates), each operator with
        the flavor symmetries of its class that it can carry."""
        eft = bg.smeft(3)
        counts = {}
        for dimension in (6, 7):
            on_shell = eft.on_shell_basis(dimension)
            counts[dimension] = on_shell.count()
            self.assertEqual(
                on_shell.count(flavors=True), eft.invariants(dimension).count(flavors=True)
            )
            for key, count in on_shell.count(by_class=True).items():
                multiplicities = [
                    sector.multiplicity for sector in on_shell._counted[key].sectors()
                ]
                self.assertEqual(count, max(multiplicities, default=0), key)
            # which are the operators of the counting
            counted = eft.invariants(dimension).count(by_class=True)
            self.assertEqual(
                counted, {key: count for key, count in on_shell.count(by_class=True).items() if count}
            )
        low = eft.on_shell_basis(5).count()
        self.assertEqual(counts[6] - low, 84)
        self.assertEqual(counts[7] - counts[6], 36)
        one_flavor = bg.smeft(1)
        self.assertEqual(one_flavor.on_shell_basis(6).count() - one_flavor.on_shell_basis(5).count(), 84)

    def test_classes(self):
        eft = bg.EFT(
            sm.sm_gauge_algebra,
            [phi, phic, B, W, G, l, lc, e, ec, Q, Qc, u, uc, d, dc],
        )
        basis = eft.green_basis(
            8, content_filter=lambda content: any(
                content == other for other, _ in CONTENTS
            ),
        )
        for (content, n), count in basis.in_4D().count(flavors=True, by_class=True).items():
            with self.subTest(content=str(content), n=n):
                self.assertEqual(count, v1_count_with_ibp(content, n))


class TestDocuments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.basis = bg.smeft(1).green_basis(6)
        cls.four = cls.basis.in_4D()
        cls.doc = cls.four.to_document(hermiticity=True)

    def test_valid(self):
        self.assertEqual(bg.Document(self.doc).validate(), [])
        self.assertEqual(self.doc["options"]["four_dimensional"], {"epsilon_0123": 1})
        self.assertTrue(bg.Document(self.doc).four_dimensional)
        self.assertFalse(bg.Document(self.basis.to_document()).four_dimensional)

    def test_same_operators(self):
        """The annotations are the only difference with the plain document."""
        plain = self.basis.to_document(hermiticity=True)
        annotated = copy.deepcopy(self.doc)
        del annotated["options"]["four_dimensional"]
        for cls in annotated["classes"]:
            for op in cls["operators"]:
                del op["annotations"]
        self.assertEqual(annotated, plain)

    def test_fierz(self):
        found = relations(self.doc, "l l* e e*")
        self.assertEqual(found["llbareebar_1"], [])
        self.assertEqual(found["llbareebar_3"], [([], {})])
        self.assertEqual(found["llbareebar_7"], [([], {("llbareebar_1", False): "-1/2"})])
        self.assertEqual(found["llbareebar_8"], [([], {})])

    def test_levi_civita_sign(self):
        """sigma^{mu nu} gamma5 = (i/2) epsilon^{mu nu rho sigma}
        sigma_{rho sigma} for epsilon^{0123} = 1."""
        found = relations(self.doc, "Q u* l e*")
        self.assertEqual(found["Qubarlebar_3"], [([], {("Qubarlebar_2", False): "2*I"})])
        flipped = self.basis.in_4D(epsilon_0123=-1).to_document(hermiticity=True)
        self.assertEqual(flipped["options"]["four_dimensional"], {"epsilon_0123": -1})
        found = relations(flipped, "Q u* l e*")
        self.assertEqual(found["Qubarlebar_3"], [([], {("Qubarlebar_2", False): "-2*I"})])

    def test_text(self):
        text = self.four.to_text(hermiticity=True)
        self.assertIn(
            "   llbareebar_7: (l̄[i] P_R e) (ē P_L l[i])\n"
            "      4D: llbareebar_7 = -1/2 llbareebar_1\n", text
        )
        self.assertIn("      4D: Qubarlebar_3 = 2i Qubarlebar_2\n", text)
        self.assertIn("      4D: llbareebar_8 = 0\n", text)
        self.assertIn("%   4D: llbareebar_8 = 0", self.four.to_latex(hermiticity=True))

    def test_conjugate_relation_text(self):
        from basisgen.serialization import _relation_texts

        op = {
            "coefficient": {"name": "x_2", "symmetry": {"groups": [], "shapes": [[]]}},
            "annotations": {"four_dimensional": {
                "relations": [],
                "conjugate_relations": [{"shapes": [], "terms": [
                    {"factor": "1/2*I", "operator": "op:a", "conjugate": True},
                    {"factor": "-1", "operator": "op:b", "conjugate": False},
                ]}],
            }},
        }
        self.assertEqual(
            _relation_texts(op, {"op:a": "x_1", "op:b": "x_2"}),
            ["4D: x_2† = i/2 x_1† - x_2"],
        )

    def test_flavor_shapes(self):
        """With flavors, a relation holds in some shapes only."""
        doc = bg.smeft(3).green_basis(
            6, content_filter=lambda content: content == sm.e(3) ** 2 * sm.ec(3) ** 2
        ).in_4D().to_document(hermiticity=True)
        found = relations(doc, "e^2 e*^2")
        # the operators with the two symmetries come first: the first one,
        # (e-bar gamma_mu e)(e-bar gamma^mu e), is that of the Warsaw basis
        self.assertEqual(found["e2ebar2_1"], [([[1, 1], [1, 1]], {})])
        self.assertEqual(found["e2ebar2_3"], [([[2], [2]], {}), ([[1, 1], [1, 1]], {})])
        self.assertEqual(found["e2ebar2_8"], [([[2], [2]], {})])
        text = bg.Document(doc).to_text()
        self.assertIn("4D [p r: antisym, s t: antisym]: e2ebar2_6 = 0", text)
        self.assertIn("4D [p r: sym, s t: sym]: e2ebar2_4 = 1/2 e2ebar2_1", text)

    def test_semantic_errors(self):
        doc = copy.deepcopy(self.doc)
        cls = next(c for c in doc["classes"] if bg.Document(doc).class_header(c) == "l l* e e*")
        first, later = cls["operators"][0], cls["operators"][6]
        first["annotations"]["four_dimensional"]["relations"] = [
            {"shapes": [], "terms": [{"factor": "1", "operator": later["id"], "conjugate": False}]}
        ]
        later["annotations"]["four_dimensional"]["relations"][0]["shapes"] = [[2]]
        errors = check_semantics(doc)
        self.assertIn("llbareebar_1: a 4D relation with an operator that is not before it", errors)
        self.assertIn("llbareebar_7: a 4D relation in shapes of other coefficients", errors)


class TestChoice(unittest.TestCase):
    def test_conjugate_relations(self):
        """A 'pair' operator whose conjugate depends on it in 4D: the
        hermitian (l l*)(e e*) taken as a pair, O^dagger = O."""
        from basisgen.four_dimensions import ClassRelations, Written
        from basisgen.hermiticity import ContentHermiticity

        basis = bg.smeft(1).green_basis(
            6, content_filter=lambda content: content == l * lc * e * ec
        )
        (item,), = basis.values()
        reduction = item.reduction
        hermiticity = ContentHermiticity(reduction, item.sectors, basis.eft.fields)
        invariant = item.invariants[0]
        a, b = invariant.representative
        written = [Written(
            [(1, (a, b))], invariant.shapes,
            hermiticity.conjugate_terms(a * len(reduction.gauge) + b),
        )]
        (choice,) = ClassRelations(reduction).choose(written)
        self.assertEqual(choice.kept, list(invariant.shapes))
        self.assertEqual(choice.relations, {})
        self.assertEqual(choice.conjugate_relations, {invariant.shapes[0]: {(0, False): 1}})
        self.assertFalse(choice.independent)


class TestOnShell(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.basis = bg.smeft(1).green_basis(6)
        cls.four = cls.basis.in_4D()
        cls.on_shell = cls.basis.in_4D(on_shell=True)
        cls.doc = cls.on_shell.to_document(hermiticity=True)

    def test_relations_hold_on_shell(self):
        """One relation per structure beyond the on-shell 4D singlets, each
        zero on the oracle's on-shell values (with momentum conservation)."""
        rng = np.random.default_rng(3)
        for content, max_derivatives in CONTENTS:
            for n in range(max_derivatives + 1):
                for slot_list in slot_lists(content, n):
                    structures = lorentz_structures(
                        slot_list, epsilon_policy=EpsilonPolicy.MATCHMAKER
                    )
                    if not structures:
                        continue
                    with self.subTest(slot_list=str(slot_list)):
                        found = slot_list_relations(structures, slot_list, on_shell=True)
                        self.assertEqual(
                            len(structures) - len(found),
                            lorentz_singlets(slot_list, on_shell=True),
                        )
                        fields = [slot.field for slot in slot_list]
                        momenta = _massless_momenta(len(fields), 12, rng)
                        momenta = {k: momenta[:, k] for k in range(len(fields))}
                        tensors = momentum_slot_tensors(
                            slot_list, momenta, on_shell_polarizations(fields, momenta, rng)
                        )
                        values = np.array([evaluate(s, tensors) for s in structures]).T
                        scale = np.abs(evaluation_matrix(structures, seed=5)).max()
                        for index, combination in found:
                            vector = np.zeros(len(structures), dtype=complex)
                            vector[index] = 1
                            for other, value in combination.items():
                                vector[other] = -complex(sp.QQ_I.to_sympy(value))
                            self.assertLess(np.abs(values @ vector).max(), 1e-9 * scale)

    def test_smeft(self):
        """The on-shell parameters are the counting's, with the EOM (at
        dimension 6, those of the Warsaw basis)."""
        for flavors, warsaw in [(1, 84), (3, 3045)]:
            eft = bg.smeft(flavors)
            four = self.on_shell if flavors == 1 else eft.green_basis(6).in_4D(on_shell=True)
            self.assertEqual(four.count(flavors=True), eft.invariants(6).count(flavors=True))
            dimension_6 = sum(
                count for (content, n), count in four.count(flavors=True, by_class=True).items()
                if content.dimension + n == 6
            )
            self.assertEqual(dimension_6, warsaw)

    def test_classes(self):
        """Against the counting with the EOM and, up to dimension 6, the
        rank on on-shell amplitudes (which also vanish for the two-field
        classes, the mass and kinetic terms)."""
        eft = bg.EFT(
            sm.sm_gauge_algebra,
            [phi, phic, B, W, G, l, lc, e, ec, Q, Qc, u, uc, d, dc],
        )
        basis = eft.green_basis(
            8, content_filter=lambda content: any(
                content == other for other, _ in CONTENTS
            ),
        )
        for (content, n), count in basis.in_4D(on_shell=True).count(flavors=True, by_class=True).items():
            with self.subTest(content=str(content), n=n):
                self.assertEqual(count, v1_on_shell_count(content, n))
                if sum(content.content.values()) > 2 and content.dimension + n <= 6:
                    self.assertEqual(
                        count, on_shell_count(content, n, epsilon_policy=EpsilonPolicy.EVERYWHERE)
                    )

    def test_subset_of_the_4d_basis(self):
        """An operator in the on-shell basis is in the 4D basis, in the
        same shapes."""
        for key, choices in self.on_shell.choices().items():
            for on_shell, four in zip(choices, self.four.choices()[key]):
                self.assertTrue(set(on_shell.kept) <= set(four.kept))
        self.assertEqual(self.on_shell.count(), 100)
        self.assertEqual(self.four.count(), 187)

    def test_classes_of_both(self):
        """On shell, `classes` are still the 4D relations (of the
        documents); without it, there are no on-shell classes."""
        self.assertIsNone(self.four.on_shell_classes)
        self.assertTrue(self.on_shell.on_shell)
        self.assertEqual(
            sum(relations.n_flavor_components() for relations in self.on_shell.classes.values()),
            self.four.count(flavors=True),
        )

    def test_document(self):
        self.assertEqual(bg.Document(self.doc).validate(), [])
        self.assertEqual(
            self.doc["options"]["four_dimensional"], {"epsilon_0123": 1, "on_shell": True}
        )
        plain = self.four.to_document(hermiticity=True)
        annotated = copy.deepcopy(self.doc)
        annotated["options"]["four_dimensional"].pop("on_shell")
        for cls in annotated["classes"]:
            for op in cls["operators"]:
                op["annotations"]["four_dimensional"].pop("on_shell_relations")
                op["annotations"]["four_dimensional"].pop("on_shell_conjugate_relations", None)
        self.assertEqual(annotated, plain)

    def test_relations(self):
        """(H^dagger D H)(l-bar gamma l): O + O^dagger is a total
        derivative of the lepton current, which the EOM conserve, so the
        coefficient of O + h.c. is imaginary (Warsaw's O_Hl, with
        D-arrow); a 4D relation is also an on-shell one."""
        found = on_shell_relations(self.doc, "phi phi* l l* D")
        self.assertEqual(found["phiphibarllbarD1_1"], ([], [([], {("phiphibarllbarD1_1", False): "-1"})]))
        self.assertEqual(found["phiphibarllbarD1_3"], ([([], {})], []))
        found = on_shell_relations(self.doc, "l l* e e*")
        self.assertEqual(found["llbareebar_7"], ([([], {("llbareebar_1", False): "-1/2"})], []))
        self.assertEqual(found["llbareebar_1"], ([], []))

    def test_relations_against_amplitudes(self):
        """Both sides of every on-shell relation (classes of three or more
        fields) have the same contact amplitudes: the oracle's on-shell
        values, with momentum conservation and without the IBP relations,
        projected on the shapes of the relation."""
        from basisgen.four_dimensions import written_operators

        checked = 0
        for key, choices in self.on_shell.choices().items():
            if sum(key[0].content.values()) < 3:
                continue  # no two-point contact amplitudes
            (item,) = self.basis[key]
            reduction = item.reduction
            written = written_operators(item.invariants)
            values = contact_amplitudes(reduction)
            scale = np.abs(contact_amplitudes(reduction, off_shell=True)).max()
            projectors = reduction.projectors()
            n_gauge = len(reduction.gauge)

            def vector(terms):
                out = np.zeros(values.shape[1], dtype=complex)
                for factor, (a, b) in terms:
                    out[a * n_gauge + b] += complex(sp.sympify(factor))
                return out

            for number, choice in enumerate(choices):
                for shapes, combination in choice.relations.items():
                    difference = vector(written[number].terms)
                    for (other, conjugate), value in combination.items():
                        self.assertFalse(conjugate)
                        difference -= complex(value) * vector(written[other].terms)
                    if projectors is not None:
                        difference = to_numpy(projectors.projector(shapes)) @ difference
                    self.assertLess(np.abs(values @ difference).max(), 1e-9 * scale)
                    checked += 1
        self.assertGreater(checked, 400)

    def test_text(self):
        """|H|^4 D^2: two operators on shell (as O_HBox and O_HD), the
        pair operator with a real coefficient; on-shell relations that are
        4D relations are not repeated."""
        text = bg.Document(self.doc).to_text()
        self.assertIn(
            "   phi2phibar2D2_1: phi[i] phi[j] D_μ phi*[i] D^μ phi*[j] + h.c.\n"
            "      on-shell: phi2phibar2D2_1† = phi2phibar2D2_1 + EOM\n"
            "   phi2phibar2D2_2: phi[i] D_μ phi[j] phi*[i] D^μ phi*[j]\n"
            "   phi2phibar2D2_3: phi[i] D_μ phi[j] phi*[k] D^μ phi*[l] (σ^I)_ki (σ^I)_lj\n"
            "      on-shell: phi2phibar2D2_3 = -2 phi2phibar2D2_1 - 3 phi2phibar2D2_2 + EOM\n",
            text,
        )
        self.assertIn("      on-shell: phiphibarllbarD1_3 = EOM\n", text)
        self.assertIn(
            "      4D: llbareebar_7 = -1/2 llbareebar_1\n   llbareebar_8:", text
        )
        self.assertNotIn("on-shell", self.four.to_text(hermiticity=True))

    def test_semantic_errors(self):
        doc = copy.deepcopy(self.doc)
        cls = next(c for c in doc["classes"] if bg.Document(doc).class_header(c) == "l l* e e*")
        first, later = cls["operators"][0], cls["operators"][6]
        later["annotations"]["four_dimensional"]["on_shell_relations"] = []
        first["annotations"]["four_dimensional"]["on_shell_relations"] = [
            {"shapes": [[2]], "terms": [{"factor": "1", "operator": later["id"], "conjugate": False}]}
        ]
        errors = check_semantics(doc)
        self.assertIn("llbareebar_7: a 4D relation in shapes of the on-shell basis", errors)
        self.assertIn(
            "llbareebar_1: an on-shell relation in shapes of other coefficients", errors
        )
        self.assertIn(
            "llbareebar_1: an on-shell relation with an operator that is not before it", errors
        )


class TestOptions(unittest.TestCase):
    def setUp(self):
        self.eft = bg.EFT(sm.sm_gauge_algebra, [W])

    def test_bmhv(self):
        basis = self.eft.green_basis(6, scheme=bg.Scheme(gamma5=bg.Gamma5Scheme.BMHV))
        with self.assertRaisesRegex(ValueError, "NDR"):
            basis.in_4D()

    def test_c_signs(self):
        basis = self.eft.green_basis(6, scheme=bg.Scheme(eta=1))
        with self.assertRaisesRegex(ValueError, "NDR"):
            basis.in_4D()

    def test_needs_a_green_basis(self):
        for options in [dict(ibp=False), dict(reduce_statistics=False)]:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                basis = self.eft.green_basis(6, **options)
            with self.assertRaisesRegex(ValueError, "Green's basis"):
                basis.in_4D()

    def test_epsilon_policy(self):
        basis = self.eft.green_basis(6, epsilon_policy=EpsilonPolicy.NEVER)
        with self.assertRaisesRegex(ValueError, "span"):
            basis.in_4D()

    def test_epsilon_sign(self):
        with self.assertRaisesRegex(ValueError, "epsilon_0123"):
            self.eft.green_basis(6).in_4D(epsilon_0123=2)
