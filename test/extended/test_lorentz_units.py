"""Unit tests of the Lorentz building blocks: index contractions (against
a brute-force enumeration), fermion pairings and their projectors (against
explicit gamma matrices in d = 4, 6, 8), charge-conjugation signs in
d = 2, ..., 10, slots and derivative distributions."""

import itertools
import math
import random

import numpy as np
import pytest

from basisgen import FieldContent
from basisgen.clifford import (
    Bilinear,
    PairingKind,
    allowed_projectors,
    chiral_projector,
    ordered_pair,
    pairing_kind,
    spinor_pairings,
)
from basisgen.explicit import (
    Gamma5Scheme,
    Scheme,
    Slot,
    SlotList,
    flavor_index_name,
    slot_lists,
)
from basisgen.index_contractions import (
    IndexGroup,
    canonical_matching,
    canonicalize,
    contraction_counts,
    is_vanishing,
    permutation_sign,
)
from basisgen.lorentz import (
    Chirality,
    LorentzKind,
    LorentzType,
    L_spinor,
    R_spinor,
    field_strength_type,
    gauge_field_type,
    scalar,
    scalar_type,
    spinor_type,
    vector,
    vector_type,
)
from basisgen.partitions import partitions, sorted_partitions

from test.extended.common import case
from test.extended.fields import lorentz_field
from test.extended.lorentz_d import space

L, R, DIRAC = Chirality.L, Chirality.R, Chirality.DIRAC


# Index contractions


def perfect_matchings(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for k, partner in enumerate(rest):
        for matching in perfect_matchings(rest[:k] + rest[k + 1:]):
            yield [(first, partner)] + matching


def group_elements(groups):
    """All permutations within the groups, with their signs (the product
    of the signs on the antisymmetric groups)."""
    per_group = [
        [(p, permutation_sign(list(p)) if group.antisymmetric else 1)
         for p in itertools.permutations(range(group.size))]
        for group in groups
    ]
    for choice in itertools.product(*per_group):
        sign = 1
        for _, s in choice:
            sign *= s
        yield [p for p, _ in choice], sign


def act(element, matching):
    return frozenset(
        frozenset(((i, element[i][a]), (j, element[j][b]))) for (i, a), (j, b) in matching
    )


def brute_force(groups):
    """{orbit representative: vanishes} of the perfect matchings of all
    indices under the permutations within the groups."""
    indices = [(i, a) for i, group in enumerate(groups) for a in range(group.size)]
    elements = list(group_elements(groups))
    seen, orbits = set(), {}
    for matching in perfect_matchings(indices):
        key = frozenset(frozenset(pair) for pair in matching)
        if key in seen:
            continue
        vanishes = False
        for element, sign in elements:
            image = act(element, matching)
            seen.add(image)
            if image == key and sign == -1:
                vanishes = True
        orbits[key] = vanishes
    return orbits


def counts_of(key):
    counts = {}
    for pair in key:
        (i, _), (j, _) = sorted(pair)
        counts[(i, j)] = counts.get((i, j), 0) + 1
    return counts


def make_groups(spec):
    return [IndexGroup(("g", n), size, antisymmetric) for n, (size, antisymmetric) in enumerate(spec)]


S, A = False, True
GROUP_SPECS = [
    # (size, antisymmetric) per group; quick ones first
    ([(2, S)], False), ([(2, A)], False), ([(1, S), (1, S)], False), ([(2, S), (2, S)], False),
    ([(2, A), (2, A)], False), ([(2, A), (2, S)], False), ([(4, S)], False),
    ([(2, A), (1, S), (1, S)], False), ([(2, A), (2, A), (2, A)], False),
    ([(3, A), (2, A), (1, S)], False), ([(1, S)] * 4, False), ([(4, A), (2, A), (2, A)], False),
    ([(3, S), (1, S)], False), ([(2, S), (1, S), (1, S)], False), ([(3, S)], False),
    ([(1, A), (1, A)], False), ([(3, A), (3, A)], False),
    ([(2, A), (2, A), (2, S)], True), ([(2, A), (2, A), (1, S), (1, S)], True),
    ([(4, A), (4, A)], True), ([(4, A), (2, A), (1, S), (1, S)], True),
    ([(4, A), (1, S), (1, S), (1, S), (1, S)], True), ([(3, S), (3, S)], True),
    ([(3, S), (2, A), (1, S)], True), ([(2, S), (2, S), (2, S)], True),
    ([(2, A), (2, A), (2, A), (2, A)], True), ([(4, A), (3, A), (1, S)], True),
    ([(4, A), (2, S), (2, S)], True), ([(3, A), (3, A), (2, A)], True),
    ([(4, A), (2, A), (2, A), (2, S)], True), ([(2, A), (3, S), (3, S)], True),
    ([(3, A), (2, A), (2, S), (1, S)], True), ([(4, S), (2, A), (2, A)], True),
    ([(2, S), (2, S), (1, S), (1, S)], True), ([(5, S), (1, S)], True), ([(6, S)], True),
    ([(4, A), (4, A), (2, A)], True), ([(4, A), (3, A), (3, A)], True),
]


@pytest.mark.parametrize("spec", [
    case(spec, ext=ext, id="-".join("%d%s" % (n, "a" if a else "s") for n, a in spec))
    for spec, ext in GROUP_SPECS
])
class TestIndexContractions:
    def test_counts_are_the_orbits(self, spec):
        """One contraction per orbit of matchings that does not vanish by
        (anti)symmetry; the counts identify the orbit."""
        groups = make_groups(spec)
        orbits = brute_force(groups)
        by_counts = {}
        for key, vanishes in orbits.items():
            counts = tuple(sorted(counts_of(key).items()))
            assert counts not in by_counts, "two orbits with the same counts"
            by_counts[counts] = vanishes
            assert is_vanishing(groups, dict(counts)) == vanishes
        expected = sorted(counts for counts, vanishes in by_counts.items() if not vanishes)
        actual = sorted(tuple(sorted(counts.items())) for counts in contraction_counts(groups))
        assert actual == expected

    def test_canonical_matching(self, spec):
        groups = make_groups(spec)
        for counts in contraction_counts(groups):
            matching = canonical_matching(groups, counts)
            used = sorted(end for pair in matching for end in pair)
            assert used == [(i, a) for i, group in enumerate(groups) for a in range(group.size)]
            assert canonicalize(groups, matching) == (counts, 1)

    def test_canonicalize_signs(self, spec):
        """A permutation within the groups changes the contraction by its
        sign on the antisymmetric groups."""
        groups = make_groups(spec)
        elements = list(group_elements(groups))
        generator = random.Random(0)
        if len(elements) > 60:
            elements = generator.sample(elements, 60)
        for counts in contraction_counts(groups):
            canonical = canonical_matching(groups, counts)
            for element, sign in elements:
                moved = [((i, element[i][a]), (j, element[j][b])) for (i, a), (j, b) in canonical]
                generator.shuffle(moved)
                moved = [pair if generator.random() < 0.5 else pair[::-1] for pair in moved]
                assert canonicalize(groups, moved) == (counts, sign)

    def test_vanishing_matchings(self, spec):
        groups = make_groups(spec)
        for key, vanishes in brute_force(groups).items():
            matching = [tuple(sorted(pair)) for pair in key]
            counts, sign = canonicalize(groups, matching)
            assert (sign == 0) == vanishes
            assert counts == counts_of(key)


class TestContractionEdgeCases:
    def test_odd_number_of_indices(self):
        assert contraction_counts(make_groups([(3, S)])) == []
        assert contraction_counts(make_groups([(2, A), (1, S)])) == []

    def test_no_indices(self):
        assert contraction_counts([]) == [{}]
        assert canonical_matching([], {}) == []

    def test_permutation_sign(self):
        for permutation in itertools.permutations(range(5)):
            inversions = sum(
                1 for i, j in itertools.combinations(range(5), 2) if permutation[i] > permutation[j]
            )
            assert permutation_sign(list(permutation)) == (-1) ** inversions


# Clifford


def _bilinear_matrix(d, kind, left, right, rank, projector, eta):
    """The matrix between the two random spinors of a bilinear, with the
    projectors of the chiral fields on both sides."""
    space_ = space(d)
    gamma = space_.antisymmetrized_gamma(rank)
    p = space_.projector
    if kind == PairingKind.BAR:  # psibar_a = psi_a^dagger gamma^0 P_(-a)
        return p[left.opposite] @ gamma @ p[projector] @ p[right]
    c, _ = space_.charge_conjugation(eta)
    if kind == PairingKind.C:  # psi_a^T C Gamma P_X psi_b
        return p[left].T @ c @ gamma @ p[projector] @ p[right]
    # psibar_a P_X Gamma C psibar_b^T
    return p[left.opposite] @ p[projector] @ gamma @ c @ p[right.opposite].T


class TestProjectors:
    """NDR: the projectors `allowed_projectors` keeps are exactly those for
    which the bilinear does not vanish, with the anticommuting chirality
    matrix of d = 4, 6 and 8 (for C pairings, d = 4 and 8, where
    P_X^T C = C P_X as in 4D)."""

    @pytest.mark.parametrize("d", [4, case(6), case(8)])
    @pytest.mark.parametrize("kind", list(PairingKind))
    def test_ndr(self, d, kind):
        if kind != PairingKind.BAR and d % 4:
            pytest.skip("P_X^T C = C P_-X in d = 2 mod 4")
        for left, right in itertools.product((L, R, DIRAC), repeat=2):
            for rank in range(0, 5 if d > 4 else 6):
                if rank > d:
                    continue
                allowed = allowed_projectors(kind, left, right, rank, Scheme.NDR_4D)
                for projector in (L, R):
                    for eta in (1, -1):
                        matrix = _bilinear_matrix(d, kind, left, right, rank, projector, eta)
                        nonzero = np.abs(matrix).max() > 1e-12
                        assert nonzero == (projector in allowed), (left, right, rank, projector)

    def test_ndr_is_a_subset_of_bmhv(self):
        for kind in PairingKind:
            for left, right in itertools.product((L, R, DIRAC), repeat=2):
                for rank in range(7):
                    ndr = allowed_projectors(kind, left, right, rank, Scheme.NDR_4D)
                    bmhv = allowed_projectors(kind, left, right, rank, Scheme.BMHV_4D)
                    assert set(ndr) <= set(bmhv)
                    assert len(set(bmhv)) == len(bmhv) and len(set(ndr)) == len(ndr)
                    if rank == 0:
                        assert ndr == bmhv
                    assert set(bmhv) <= {L, R}

    def test_bmhv_projector_is_the_chiral_field(self):
        """In BMHV the projector next to a chiral field is the field's own."""
        for kind in PairingKind:
            for left, right in itertools.product((L, R, DIRAC), repeat=2):
                forced = chiral_projector(kind, left, right)
                allowed = allowed_projectors(kind, left, right, 1, Scheme.BMHV_4D)
                if forced is None:
                    assert set(allowed) == {L, R}
                else:
                    assert allowed == [forced]

    def test_dirac_fields_have_both_projectors(self):
        for kind in PairingKind:
            for rank in range(5):
                assert set(allowed_projectors(kind, DIRAC, DIRAC, rank, Scheme.NDR_4D)) == {L, R}


class TestChargeConjugation:
    EXPECTED_EPSILON = {
        # d: {eta: epsilon}, from the classification of C matrices by d mod 8
        2: {1: 1, -1: -1}, 4: {1: -1, -1: -1}, 6: {1: -1, -1: 1}, 8: {1: 1, -1: 1},
        10: {1: 1, -1: -1},
    }

    @pytest.mark.parametrize("d", [2, 4, 6, case(8), case(10)])
    def test_signs_by_dimension(self, d):
        for eta in (1, -1):
            assert space(d).epsilon_sign(eta) == self.EXPECTED_EPSILON[d][eta]

    @pytest.mark.parametrize("d", [2, 4, 6, case(8), case(10)])
    def test_transpose_sign(self, d):
        """(C Gamma^(k))^T = epsilon eta^k (-1)^(k(k-1)/2) C Gamma^(k), with
        the signs (eta, epsilon) that exist in d dimensions."""
        space_ = space(d)
        for eta in (1, -1):
            c, epsilon = space_.charge_conjugation(eta)
            scheme = Scheme(eta=eta, epsilon=epsilon)
            for rank in range(min(d, 4 if d > 6 else 6) + 1):
                gamma = space_.antisymmetrized_gamma(rank)
                product = c @ gamma
                assert np.abs(product).max() > 0
                transposed = np.swapaxes(product, -1, -2)
                assert np.allclose(transposed, scheme.c_transpose_sign(rank) * product), rank

    def test_four_dimensional_values(self):
        scheme = Scheme.NDR_4D
        assert (scheme.eta, scheme.epsilon, scheme.gamma5) == (-1, -1, Gamma5Scheme.NDR)
        assert Scheme.BMHV_4D.gamma5 == Gamma5Scheme.BMHV
        # C, C gamma5, C gamma^mu gamma5 antisymmetric; C gamma^mu, C sigma^munu symmetric
        assert [scheme.c_transpose_sign(k) for k in range(5)] == [-1, 1, 1, -1, -1]

    def test_all_sign_choices(self):
        for eta, epsilon in itertools.product((1, -1), repeat=2):
            scheme = Scheme(eta=eta, epsilon=epsilon)
            for rank in range(9):
                assert scheme.c_transpose_sign(rank) == epsilon * eta ** rank * (-1) ** (rank * (rank - 1) // 2)
                assert scheme.c_transpose_sign(rank + 4) == scheme.c_transpose_sign(rank)

    @pytest.mark.parametrize("eta, epsilon", [(0, 1), (1, 0), (2, 1), (1, -2), (1.5, 1), (None, 1)])
    def test_invalid_signs(self, eta, epsilon):
        with pytest.raises(ValueError):
            Scheme(eta=eta, epsilon=epsilon)

    def test_schemes_are_values(self):
        assert Scheme() == Scheme.NDR_4D == Scheme(Gamma5Scheme.NDR, -1, -1)
        assert Scheme(gamma5=Gamma5Scheme.BMHV) == Scheme.BMHV_4D != Scheme.NDR_4D
        assert len({Scheme(), Scheme.NDR_4D, Scheme.BMHV_4D, Scheme(eta=1)}) == 3


class TestPairings:
    def slots(self, kinds):
        """Slots of fermion fields: 'L', 'R', 'D' and their conjugates
        ('L*', ...), all different fields."""
        fields = []
        for number, kind in enumerate(kinds):
            field = lorentz_field(kind[0], number)
            fields.append((field.conjugate if kind.endswith("*") else field, 0))
        return SlotList(fields)

    def test_number_of_pairings(self):
        for n in range(0, 9, 2):
            slots = list(self.slots(["L"] * n))
            pairings = list(spinor_pairings(slots))
            assert len(pairings) == math.prod(range(1, n, 2))
            assert len({frozenset(frozenset(s.position for s in pair) for pair in p) for p in pairings}) == len(pairings)
            for pairing in pairings:
                assert sorted(s.position for pair in pairing for s in pair) == list(range(n))

    def test_odd_number_has_no_pairing(self):
        assert list(spinor_pairings(list(self.slots(["L"] * 3)))) == []
        assert list(spinor_pairings([])) == [[]]

    def test_kinds_and_order(self):
        a, b, abar, bbar = self.slots(["L", "R", "L*", "R*"])
        assert pairing_kind(abar, a) == PairingKind.BAR
        assert pairing_kind(a, b) == PairingKind.C
        assert pairing_kind(abar, bbar) == PairingKind.CBAR
        assert pairing_kind(a, abar) is None  # psi ... psibar is not written
        # the conjugate slot is on the left; otherwise the lower position
        assert ordered_pair(a, abar) == (abar, a) == ordered_pair(abar, a)
        assert ordered_pair(b, a) == (a, b) == ordered_pair(a, b)
        assert ordered_pair(bbar, abar) == (abar, bbar)
        for first, second in itertools.permutations([a, b, abar, bbar], 2):
            assert pairing_kind(*ordered_pair(first, second)) is not None

    def test_bilinear_is_a_value(self):
        first = Bilinear(0, 1, PairingKind.BAR, 2, L)
        assert first == Bilinear(0, 1, PairingKind.BAR, 2, L)
        assert first != Bilinear(0, 1, PairingKind.BAR, 2, R)
        assert len({first, Bilinear(0, 1, PairingKind.BAR, 2, L)}) == 1


# Lorentz types, fields and slots


class TestLorentzTypes:
    def test_from_irrep(self):
        assert LorentzType.from_irrep(scalar) == scalar_type
        assert LorentzType.from_irrep(vector) == vector_type
        assert LorentzType.from_irrep(L_spinor) == spinor_type(L)
        assert LorentzType.from_irrep(R_spinor) == spinor_type("R")
        from basisgen import L_tensor, R_tensor

        assert LorentzType.from_irrep(L_tensor) is None  # v1 only
        assert LorentzType.from_irrep(R_tensor) is None

    def test_properties(self):
        table = {
            scalar_type: (0, False, False, False, False),
            vector_type: (1, False, True, False, False),
            field_strength_type: (2, False, False, True, False),
            gauge_field_type: (1, False, False, False, True),
            spinor_type(L): (0, True, False, False, False),
            spinor_type(DIRAC): (0, True, False, False, False),
        }
        for lorentz, expected in table.items():
            assert (lorentz.n_indices, lorentz.is_spinor, lorentz.is_vector,
                    lorentz.is_field_strength, lorentz.is_gauge_field) == expected
        assert str(spinor_type(R)) == "spinor(R)" and str(vector_type) == "vector"
        assert L.opposite == R and R.opposite == L and DIRAC.opposite == DIRAC

    def test_counting_irreps(self):
        from basisgen import L_tensor, R_tensor

        assert spinor_type(DIRAC).counting_irreps == [L_spinor, R_spinor]
        assert field_strength_type.counting_irreps == [L_tensor, R_tensor]
        assert scalar_type.counting_irreps == [scalar]
        assert vector_type.counting_irreps == [vector]

    def test_fields(self):
        for kind, lorentz in [("S", scalar_type), ("V", vector_type), ("L", spinor_type(L)),
                              ("R", spinor_type(R)), ("D", spinor_type(DIRAC)),
                              ("X", field_strength_type), ("A", gauge_field_type)]:
            field = lorentz_field(kind)
            assert field.lorentz == lorentz
            # the conjugate keeps the Lorentz type of the unconjugated field
            assert field.conjugate.lorentz == lorentz
            assert field.conjugate.is_conjugate and not field.is_conjugate
            assert field.conjugate.conjugate == field
            assert field.conjugate.name == field.name + "*"
            assert field.conjugate.base_name == field.name == field.base_name

    def test_conjugate_spinor_irreps(self):
        left = lorentz_field("L")
        assert left.lorentz_irrep == L_spinor and left.conjugate.lorentz_irrep == R_spinor
        assert lorentz_field("D").lorentz_irrep is None
        assert lorentz_field("X").lorentz_irrep is None and lorentz_field("X").dimension == 2
        assert lorentz_field("A").dimension == 1


class TestSlots:
    def test_flavor_index_names(self):
        names = [flavor_index_name(n) for n in range(40)]
        assert names[:10] == list("prstuvwxyz")
        assert len(set(names)) == 40
        assert names[10] == "p1" and names[25] == "v2"

    def test_slot_list(self):
        s, l = lorentz_field("S"), lorentz_field("L")
        slots = SlotList([(s, 2), (s, 0), (l.conjugate, 1), (l, 0), (s, 2)])
        assert [slot.position for slot in slots] == list(range(5))
        assert slots.n_derivatives == 5
        assert slots.dimension == 3 + 3 + 5
        assert slots.fermion_positions == [2, 3]
        assert slots.identical_slot_groups() == [[0, 4]]
        assert str(slots) == "D^2 s0[p] s0[r] D l0*[s] l0[t] D^2 s0[u]"
        assert slots[2].is_conjugate and slots[2].is_fermion and not slots[0].is_fermion
        assert slots[0] == Slot(s, 2, 0) != slots[4]

    @pytest.mark.parametrize("exponents, n", [
        ((1,), 0), ((1,), 3), ((2,), 2), ((3,), 4), ((1, 1), 3), ((2, 1), 3), ((2, 2), 4),
        ((3, 2, 1), 3), ((4,), 6), ((1, 1, 1, 1), 2),
    ])
    def test_slot_lists(self, exponents, n):
        """Derivatives are distributed over different fields in all ways,
        and over the copies of a field as multisets."""
        fields = [lorentz_field("S", k) for k in range(len(exponents))]
        operator = FieldContent({field: e for field, e in zip(fields, exponents)})
        lists = slot_lists(operator, n)
        expected = set()
        for distribution in itertools.product(range(n + 1), repeat=sum(exponents)):
            if sum(distribution) != n:
                continue
            key, start = [], 0
            for e in exponents:
                key.append(tuple(sorted(distribution[start:start + e])))
                start += e
            expected.add(tuple(key))
        actual = []
        for slots in lists:
            assert slots.n_derivatives == n
            assert [slot.field for slot in slots] == [f for f, e in zip(fields, exponents) for _ in range(e)]
            key, start = [], 0
            for e in exponents:
                key.append(tuple(slot.n_derivatives for slot in slots[start:start + e]))
                start += e
            actual.append(tuple(key))
        assert len(actual) == len(set(actual))
        assert set(actual) == expected

    def test_partitions(self):
        for n, k in itertools.product(range(6), range(1, 5)):
            found = partitions(n, k)
            assert len(found) == math.comb(n + k - 1, k - 1) == len(set(found))
            assert all(sum(p) == n and len(p) == k and min(p) >= 0 for p in found)
            assert sorted_partitions(n, k) == {tuple(sorted(p)) for p in found}
