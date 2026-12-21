import dataclasses
import unittest
from unittest import mock

import numpy as np

import basisgen.lorentz_structures as ls
from basisgen import fermion
from basisgen import standard_model as sm
from basisgen.clifford import PairingKind, allowed_projectors
from basisgen.eft import Field
from basisgen.explicit import Scheme, SlotList, slot_lists
from basisgen.index_contractions import (
    IndexGroup,
    canonical_matching,
    canonicalize,
    contraction_counts,
)
from basisgen.lorentz import Chirality, scalar_type, spinor_type
from basisgen.lorentz_structures import EpsilonPolicy, lorentz_structures

from test.lorentz4d import evaluate, random_slot_tensor, rank_4d, v1_count

L, R, DIRAC = Chirality.L, Chirality.R, Chirality.DIRAC

singlet = sm.sm_irrep("0 0 0")
phi, phic = sm.phi, sm.phic
B = Field.strength_tensor("B", singlet, [0])
W = Field.strength_tensor("W", sm.sm_irrep("0 0 2"), [0])
l, lc, e, ec = sm.L(1), sm.Lc(1), sm.e(1), sm.ec(1)
q, qc, u, uc = sm.Q(1), sm.Qc(1), sm.u(1), sm.uc(1)
psi = Field("psi", None, singlet, [1], fermion, 1.5, lorentz=spinor_type("Dirac"))
chi = Field("chi", None, singlet, [2], fermion, 1.5, lorentz=spinor_type("Dirac"))
s = Field("s", None, singlet, [0], lorentz=scalar_type)
# formal gauge fields (BMHV counterterms)
Wa = Field.gauge_field("W", sm.sm_irrep("0 0 2"), [0])
Ba = Field.gauge_field("B", singlet, [0])


class TestIndexContractions(unittest.TestCase):
    def test_counts_and_matchings_are_not_shared(self):
        """They are computed once for each kind of groups, and what is
        returned can be changed."""
        groups = [IndexGroup(("a",), 2, False), IndexGroup(("b",), 2, True),
                  IndexGroup(("c",), 2, False)]
        first = contraction_counts(groups)
        expected = [dict(counts) for counts in first]
        first[0][(0, 0)] = 7
        first.pop()
        self.assertEqual(contraction_counts(groups), expected)
        # the keys of the groups do not matter
        renamed = [IndexGroup(("x", n), g.size, g.antisymmetric) for n, g in enumerate(groups)]
        self.assertEqual(contraction_counts(renamed), expected)
        matching = canonical_matching(groups, expected[0])
        again = list(matching)
        matching.reverse()
        self.assertEqual(canonical_matching(groups, expected[0]), again)

    def test_canonical_matching_layout(self):
        """The indices of each group go by increasing partner group, the
        group itself included, with two ends per self-contraction."""
        groups = [IndexGroup(("a",), 5, False), IndexGroup(("b",), 3, False),
                  IndexGroup(("c",), 2, False)]
        counts = {(0, 0): 1, (0, 1): 1, (0, 2): 2, (1, 1): 1}
        self.assertEqual(
            canonical_matching(groups, counts),
            [((0, 0), (0, 1)), ((0, 2), (1, 0)), ((0, 3), (2, 0)), ((0, 4), (2, 1)),
             ((1, 1), (1, 2))],
        )
        self.assertEqual(
            canonicalize(groups, canonical_matching(groups, counts)), (counts, 1)
        )

    def test_counts(self):
        sym = [IndexGroup(("a",), 2, False), IndexGroup(("b",), 2, False)]
        # a.a b.b, a.b a.b
        self.assertEqual(len(contraction_counts(sym)), 2)

        antisym = [IndexGroup(("a",), 2, True), IndexGroup(("b",), 2, True)]
        self.assertEqual(contraction_counts(antisym), [{(0, 1): 2}])

        mixed = [IndexGroup(("a",), 2, True), IndexGroup(("b",), 2, False)]
        self.assertEqual(contraction_counts(mixed), [])

        self.assertEqual(contraction_counts([]), [{}])
        self.assertEqual(contraction_counts([IndexGroup(("a",), 3, False)]), [])

    def test_canonicalize_signs(self):
        groups = [IndexGroup(("F",), 2, True), IndexGroup(("G",), 2, True)]
        canonical = canonical_matching(groups, {(0, 1): 2})
        self.assertEqual(canonicalize(groups, canonical), ({(0, 1): 2}, 1))
        swapped = [((0, 0), (1, 1)), ((0, 1), (1, 0))]  # F_mn G^nm
        self.assertEqual(canonicalize(groups, swapped)[1], -1)

        loop = [((0, 0), (0, 1)), ((1, 0), (1, 1))]  # F_m^m G_n^n
        self.assertEqual(canonicalize(groups, loop)[1], 0)

        sym = [IndexGroup(("F",), 2, True), IndexGroup(("D",), 2, False)]
        self.assertEqual(canonicalize(sym, [((0, 0), (1, 0)), ((0, 1), (1, 1))])[1], 0)

    def test_canonicalize_is_consistent(self):
        groups = [
            IndexGroup(("a",), 3, True),
            IndexGroup(("b",), 2, False),
            IndexGroup(("c",), 3, True),
        ]
        for counts in contraction_counts(groups):
            matching = canonical_matching(groups, counts)
            self.assertEqual(canonicalize(groups, matching), (counts, 1))


class TestClifford(unittest.TestCase):
    def test_c_transpose_sign_4d(self):
        # C, C gamma5 antisymmetric; C gamma^mu, C sigma^{mu nu} symmetric
        signs = [Scheme.NDR_4D.c_transpose_sign(k) for k in range(5)]
        self.assertEqual(signs, [-1, 1, 1, -1, -1])

    def test_ndr_projectors(self):
        scheme = Scheme.NDR_4D
        bar, c, cbar = PairingKind.BAR, PairingKind.C, PairingKind.CBAR
        self.assertEqual(allowed_projectors(bar, L, L, 1, scheme), [L])
        self.assertEqual(allowed_projectors(bar, L, L, 0, scheme), [])
        self.assertEqual(allowed_projectors(bar, L, R, 0, scheme), [R])
        self.assertEqual(allowed_projectors(bar, L, R, 2, scheme), [R])
        self.assertEqual(allowed_projectors(c, L, L, 0, scheme), [L])
        self.assertEqual(allowed_projectors(c, L, L, 1, scheme), [])
        self.assertEqual(allowed_projectors(c, L, R, 1, scheme), [R])
        self.assertEqual(allowed_projectors(cbar, L, L, 0, scheme), [R])
        self.assertEqual(allowed_projectors(cbar, L, R, 1, scheme), [R])
        self.assertEqual(allowed_projectors(bar, DIRAC, L, 1, scheme), [L])
        self.assertEqual(allowed_projectors(bar, L, DIRAC, 1, scheme), [L])
        self.assertEqual(allowed_projectors(bar, DIRAC, DIRAC, 3, scheme), [L, R])


class TestFieldsAndSlots(unittest.TestCase):
    def test_lorentz_types(self):
        self.assertEqual(phi.lorentz, scalar_type)
        self.assertEqual(l.lorentz, spinor_type(L))
        self.assertEqual(lc.lorentz, spinor_type(L))
        self.assertTrue(lc.is_conjugate)
        self.assertEqual(u.lorentz, spinor_type(R))
        self.assertTrue(B.lorentz.is_field_strength)
        self.assertEqual(lc.conjugate, l)
        self.assertEqual(lc.base_name, "l")

    def test_slot_lists(self):
        lists = slot_lists(phi**2 * phic**2, 2)
        self.assertEqual(len(lists), 5)
        self.assertTrue(all(sl.n_derivatives == 2 for sl in lists))
        self.assertTrue(all(len(sl) == 4 for sl in lists))
        sl = SlotList([(phi, 1), (phi, 1), (phic, 0)])
        self.assertEqual(sl.identical_slot_groups(), [[0, 1]])
        self.assertEqual([slot.flavor_index for slot in sl], ["p", "r", "s"])


ORACLE_CASES = [
    (phi**2 * phic**2, 4),
    (B**3, 2),
    (B**4, 0),
    (B**2 * phi * phic, 2),
    (W**2 * s, 3),
    (l**2 * phi**2, 2),
    (l * lc * phi * phic, 3),
    (q * qc * l * lc, 2),
    (q * uc * B * phic, 1),
    (q * uc * l * ec, 1),
    (l**2 * phi**2 * B, 0),
    (u * uc * B * B, 1),
    (q * q * q * l, 1),
    (psi * psi.conjugate * s, 2),
    (psi * psi.conjugate * chi * chi.conjugate, 0),
    (psi * psi * B, 1),
]

GAUGE_FIELD_ORACLE_CASES = [
    (Wa**2, 4),
    (Wa**3, 3),
    (Wa**4, 2),
    (Wa**2 * phi * phic, 2),
    (Ba * phi * phic, 3),
    (Wa * B, 3),
    (Wa**2 * W, 2),
    (l * lc * Wa, 2),
    (q * uc * Ba * phic, 1),
]


class TestLorentz4DOracle(unittest.TestCase):
    """The 4D rank of the structures equals the v1 count of singlets."""

    def check(self, operator, max_derivatives, **options):
        for n in range(max_derivatives + 1):
            for slot_list in slot_lists(operator, n):
                structures = lorentz_structures(slot_list, **options)
                with self.subTest(slot_list=str(slot_list), **options):
                    self.assertGreaterEqual(len(structures), v1_count(slot_list))
                    self.assertEqual(rank_4d(structures), v1_count(slot_list))

    def test_ndr(self):
        for operator, max_derivatives in ORACLE_CASES:
            self.check(operator, max_derivatives)

    def test_bmhv(self):
        for operator, max_derivatives in ORACLE_CASES[5:10]:
            self.check(operator, max_derivatives, scheme=Scheme.BMHV_4D)

    def test_epsilon_everywhere(self):
        for operator, max_derivatives in ORACLE_CASES[5:10]:
            self.check(
                operator, max_derivatives, epsilon_policy=EpsilonPolicy.EVERYWHERE
            )

    def test_gauge_fields(self):
        """A gauge field with n derivatives is Sym^(n+1)(vector)."""
        for operator, max_derivatives in GAUGE_FIELD_ORACLE_CASES:
            self.check(operator, max_derivatives, scheme=Scheme.BMHV_4D)

    def test_oracle_detects_missing_structures(self):
        slot_list = SlotList([(B, 1), (B, 1), (phi, 0), (phic, 0)])
        structures = lorentz_structures(slot_list)
        self.assertLess(rank_4d(structures[1:]), v1_count(slot_list))


class TestGaugeFields(unittest.TestCase):
    """Formal gauge fields: one symmetric group for A and its derivatives."""

    def test_lorentz_type(self):
        self.assertTrue(Wa.lorentz.is_gauge_field)
        self.assertEqual(Wa.lorentz.n_indices, 1)
        self.assertEqual(Wa.dimension, 1)
        self.assertNotEqual(Wa, W)

    def test_index_groups(self):
        sl = SlotList([(Wa, 0), (Wa, 1), (Wa, 2), (phi, 1)])
        self.assertEqual(
            ls.slot_index_groups(sl),
            [
                IndexGroup(("A", 0), 1, False),
                IndexGroup(("A", 1), 2, False),
                IndexGroup(("A", 2), 3, False),
                IndexGroup(("D", 3), 1, False),
            ],
        )
        self.assertEqual(
            ls.slot_axes(sl[2]), ([(("A", 2), 0)], [(("A", 2), 1), (("A", 2), 2)])
        )

    def test_quadratic_structures(self):
        """d(A_nu) d(A_mu) in d dimensions: the symmetrized jets only, so
        (d_(mu A_nu))^2, (d.A)^2 and d_(mu d_mu A_nu) A_nu."""
        counts = {
            d: len(lorentz_structures(SlotList([(Wa, d[0]), (Wa, d[1])])))
            for d in [(0, 0), (1, 0), (2, 0), (1, 1), (3, 1), (2, 2)]
        }
        self.assertEqual(counts, {(0, 0): 1, (1, 0): 0, (2, 0): 1, (1, 1): 2, (3, 1): 2, (2, 2): 2})

    def test_relabel(self):
        (structure,) = lorentz_structures(SlotList([(Wa, 2), (Wa, 0)]))
        swapped = SlotList([(Wa, 0), (Wa, 2)])
        sign, image = structure.relabel([1, 0], slot_list=swapped)
        self.assertEqual(sign, 1)
        self.assertEqual(lorentz_structures(swapped), [image])

    def test_divergence(self):
        """d_mu of a current: the new index joins the symmetric group of
        the gauge field (field strength terms are dropped)."""

        def differentiated(position):
            return SlotList([(Wa, 1 + (position == 0)), (Wa, int(position == 1)), (phi, int(position == 2))])

        currents = lorentz_structures(SlotList([(Wa, 1), (Wa, 0), (phi, 0)]), free_index=True)
        self.assertEqual(len(currents), 2)
        terms = [term for current in currents for term in current.divergence(differentiated)]
        self.assertEqual(len(terms), 6)
        self.assertTrue(all(sign == 1 for sign, _ in terms))
        groups = {term.slot_list[0].n_derivatives for _, term in terms}
        self.assertEqual(groups, {1, 2})
        # both currents have the same d_(mu d_nu W_rho) term
        self.assertEqual(terms[0][1], terms[3][1])


class TestLorentzStructures(unittest.TestCase):
    def test_hash(self):
        """The hash is computed once, and is that of the fields that are
        compared."""
        structures = lorentz_structures(SlotList([(W, 1), (W, 1)]))
        again = lorentz_structures(SlotList([(W, 1), (W, 1)]))
        self.assertGreater(len(structures), 1)
        self.assertEqual(len(set(structures)), len(structures))
        self.assertEqual(set(structures), set(again))
        self.assertEqual([hash(st) for st in structures], [hash(st) for st in again])
        self.assertIn("_hash", vars(structures[0]))
        # a structure made from another one does not take its hash
        other = dataclasses.replace(structures[0], counts=structures[1].counts)
        self.assertNotIn("_hash", vars(other))
        self.assertEqual(other, structures[1])
        self.assertEqual(hash(other), hash(structures[1]))
        self.assertEqual(hash(other), hash((other.bilinears, other.groups, other.counts)))

    def test_weinberg(self):
        (structure,) = lorentz_structures(SlotList([(l, 0), (l, 0), (phi, 0), (phi, 0)]))
        self.assertEqual(str(structure), "(l[p]^T C P_L l[r]) phi[s] phi[t]")

    def test_four_fermion_evanescent(self):
        slot_list = SlotList([(q, 0), (qc, 0), (l, 0), (lc, 0)])
        texts = [str(st) for st in lorentz_structures(slot_list)]
        self.assertIn("(Q̄[r] γ_μνρ P_L Q[p]) (l̄[t] γ^μνρ P_L l[s])", texts)
        self.assertIn("(Q[p]^T C γ_μνρσ P_L l[s]) (Q̄[r] P_R γ^μνρσ C l̄[t]^T)", texts)

        structures = lorentz_structures(slot_list, max_gamma_rank=5)
        rank_5 = [
            st for st in structures if any(b.rank == 5 for b in st.bilinears)
        ]
        self.assertEqual(len(rank_5), 2)  # (Qbar Q)(lbar l), (Qbar l)(lbar Q)
        rng = np.random.default_rng(1)
        tensors = {slot.position: random_slot_tensor(slot, rng, 3) for slot in slot_list}
        for structure in rank_5:
            self.assertTrue(np.allclose(evaluate(structure, tensors), 0))

    def test_bianchi_dropped_structures_vanish_in_4d(self):
        slot_list = SlotList([(B, 1), (B, 0), (phi, 1)])
        kept = lorentz_structures(slot_list)
        with mock.patch.object(ls, "_violates_bianchi", lambda groups, counts: False):
            everything = lorentz_structures(slot_list)
        dropped = [st for st in everything if st not in kept]
        self.assertTrue(dropped)
        rng = np.random.default_rng(2)
        tensors = {slot.position: random_slot_tensor(slot, rng, 3) for slot in slot_list}
        for structure in dropped:
            self.assertTrue(np.allclose(evaluate(structure, tensors), 0))

    def test_no_epsilon_with_fermions_by_default(self):
        slot_list = SlotList([(q, 0), (uc, 0), (B, 0), (phic, 0)])
        self.assertTrue(all(st.n_epsilons == 0 for st in lorentz_structures(slot_list)))
        everywhere = lorentz_structures(
            slot_list, epsilon_policy=EpsilonPolicy.EVERYWHERE
        )
        self.assertTrue(any(st.n_epsilons == 1 for st in everywhere))

    def test_field_strength_cubed(self):
        texts = [str(st) for st in lorentz_structures(SlotList([(W, 0)] * 3))]
        self.assertEqual(texts[0], "W[p]_μν W[r]^μ_ρ W[s]^νρ")
        self.assertEqual(len(texts), 4)


if __name__ == "__main__":
    unittest.main()
