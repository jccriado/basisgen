"""Statistics of identical fields, piece by piece:

- the Young machinery (symmetrizers, hook lengths, characters, GL(n)
  dimensions) against the algebra of the symmetric group;
- the exchange signs of Lorentz structures (`LorentzStructure.relabel`)
  against explicit gamma matrices, with every sign choice (eta, epsilon)
  in a dimension where it exists: d = 4 (epsilon = -1) and d = 8
  (epsilon = +1);
- the permutation matrices of gauge structures, component by component;
- the operators of one flavor against the explicitly (anti)symmetrized
  multilinear forms, in d = 4 and d = 8.
"""

import itertools
import math
from fractions import Fraction

import numpy as np
import pytest
import sympy as sp

from basisgen import FieldContent, irrep
from basisgen.explicit import Gamma5Scheme, Scheme, SlotList, slot_lists
from basisgen.gauge_structures import GaugeSpace, gauge_structures, permute_key
from basisgen.invariants import (
    _cycle_type,
    _flavored_class_function,
    character,
    hook_product,
    is_row_or_column,
    shape_text,
    symmetry_text,
)
from basisgen.lorentz_structures import EpsilonPolicy, lorentz_structures
from basisgen.statistics_reduction import (
    StatisticsReduction,
    flavor_components,
    gl_dimension,
    group_permutation,
    integer_partitions,
    inverse_permutation,
    row_reading_tableau,
    shape_choices,
    structure_symmetrizer,
    young_symmetrizer,
)

from test.extended.common import case
from test.extended.fields import make_field, typed_operator, typed_slot_list
from test.extended.lorentz_d import BMHVSpace, bmhv_space, numerical_rank, permutation_sign, space
from test.lorentz4d import count_4d_with_statistics


# The symmetric group


def multiply(first, second):
    """Product in the group algebra: (first . second), acting as
    `first` after `second` (permutations as tuples of images)."""
    out = {}
    for p, a in first.items():
        for q, b in second.items():
            composed = tuple(p[q[i]] for i in range(len(p)))
            out[composed] = out.get(composed, 0) + a * b
    return {key: value for key, value in out.items() if value}


def shapes_of(n):
    return list(integer_partitions(n))


class TestYoung:
    def test_integer_partitions(self):
        assert [len(shapes_of(n)) for n in range(9)] == [1, 1, 2, 3, 5, 7, 11, 15, 22]
        for n in range(8):
            for shape in shapes_of(n):
                assert sum(shape) == n and list(shape) == sorted(shape, reverse=True)
                assert all(part > 0 for part in shape)
        assert list(integer_partitions(4, max_parts=2)) == [(4,), (3, 1), (2, 2)]
        assert list(integer_partitions(3, max_parts=0)) == []
        assert list(integer_partitions(0, max_parts=0)) == [()]

    def test_tableau(self):
        assert row_reading_tableau((3, 2)) == [[0, 1, 2], [3, 4]]
        assert row_reading_tableau(()) == []

    @pytest.mark.parametrize("n", [1, 2, 3, 4, case(5)])
    def test_symmetrizers_are_idempotents(self, n):
        """e_lambda^2 = hooks e_lambda and e_lambda e_mu = 0 for different
        shapes (in a fixed order of the shapes); the hook formula gives
        the dimensions of the irreps of S_n."""
        shapes = shapes_of(n)
        total = 0
        for shape in shapes:
            e = young_symmetrizer(shape)
            hooks = hook_product(shape)
            assert multiply(e, e) == {key: hooks * value for key, value in e.items()}
            assert e[tuple(range(n))] == 1
            dimension = Fraction(math.factorial(n), hooks)
            assert dimension.denominator == 1
            assert character(shape, (1,) * n) == dimension
            total += dimension ** 2
        assert total == math.factorial(n)
        for first, second in itertools.combinations(shapes, 2):
            products = (multiply(young_symmetrizer(first), young_symmetrizer(second)),
                        multiply(young_symmetrizer(second), young_symmetrizer(first)))
            assert {} in products

    @pytest.mark.parametrize("n", [1, 2, 3, 4, case(5)])
    def test_symmetrizer_trace_is_the_character(self, n):
        """The character of the irrep: chi(g) = (dim / n!) sum_h e(h g h^-1),
        compared with the Murnaghan-Nakayama rule of `character`."""
        group = list(itertools.permutations(range(n)))
        for shape in shapes_of(n):
            e = young_symmetrizer(shape)
            dimension = Fraction(math.factorial(n), hook_product(shape))
            classes = {}
            for g in group:
                classes.setdefault(_cycle_type(g), g)
            for cycle_type, g in classes.items():
                total = 0
                for h in group:
                    inverse = inverse_permutation(h)
                    conjugated = tuple(h[g[inverse[i]]] for i in range(n))
                    total += e.get(conjugated, 0)
                expected = Fraction(total, hook_product(shape))
                assert character(shape, cycle_type) == expected, (shape, cycle_type)
                assert expected * 1 == expected and dimension >= abs(expected)

    @pytest.mark.parametrize("n", range(1, 8))
    def test_character_orthogonality(self, n):
        shapes = shapes_of(n)
        sizes = {}
        if n <= 6:
            for g in itertools.permutations(range(n)):
                sizes[_cycle_type(g)] = sizes.get(_cycle_type(g), 0) + 1
        else:
            for cycle in shapes:  # n! / prod(k^m_k m_k!)
                size = math.factorial(n)
                for k in set(cycle):
                    m = cycle.count(k)
                    size //= k ** m * math.factorial(m)
                sizes[cycle] = size
        assert sum(sizes.values()) == math.factorial(n)
        for first in shapes:
            for second in shapes:
                total = sum(size * character(first, c) * character(second, c) for c, size in sizes.items())
                assert total == (math.factorial(n) if first == second else 0)
        for cycle in sizes:
            sign = (-1) ** (n - len(cycle))
            assert character((n,), cycle) == 1
            assert character((1,) * n, cycle) == sign

    def test_structure_symmetrizer(self):
        for shape in [(2,), (1, 1), (2, 1), (3, 1), (2, 2), (2, 1, 1)]:
            e, hat = young_symmetrizer(shape), structure_symmetrizer(shape)
            assert hat == {inverse_permutation(p): c for p, c in e.items()}
            assert multiply(hat, hat) == {key: hook_product(shape) * v for key, v in hat.items()}

    def test_inverse_permutation(self):
        for permutation in itertools.permutations(range(4)):
            inverse = inverse_permutation(permutation)
            assert tuple(permutation[inverse[i]] for i in range(4)) == (0, 1, 2, 3)

    @pytest.mark.parametrize("k", range(0, 7))
    def test_gl_dimensions(self, k):
        """sum over shapes of dim GL(n) x dim S_k = n^k (Schur-Weyl), and
        the dimensions of the one-row and one-column shapes."""
        for n in range(0, 6):
            total = 0
            for shape in shapes_of(k):
                dimension = gl_dimension(shape, n)
                assert dimension >= 0
                assert (dimension == 0) == (len(shape) > n)
                total += dimension * Fraction(math.factorial(k), hook_product(shape))
            assert total == n ** k
            if k:
                assert gl_dimension((k,), n) == math.comb(n + k - 1, k)
                assert gl_dimension((1,) * k, n) == math.comb(n, k)

    def test_flavored_class_function(self):
        """The sum of the central idempotents of the shapes with at most
        `rows` rows: 1 on the identity summed over all shapes."""
        for k in range(1, 6):
            assert _flavored_class_function(k, k) is None
            assert _flavored_class_function(k, k + 3) is None
            for rows in range(1, k):
                weights = _flavored_class_function(k, rows)
                kept = [s for s in shapes_of(k) if len(s) <= rows]
                identity = (1,) * k
                assert weights[identity] == Fraction(
                    sum(character(s, identity) ** 2 for s in kept), math.factorial(k))
            one_row = _flavored_class_function(k, 1) if k > 1 else None
            if one_row:  # the symmetrizer: 1/k! on every permutation
                assert set(one_row.values()) == {Fraction(1, math.factorial(k))}

    def test_texts(self):
        assert shape_text((3,)) == "sym" and shape_text((1, 1)) == "antisym"
        assert shape_text((2, 1)) == "Young[2, 1]"
        assert is_row_or_column(()) and is_row_or_column((4,)) and is_row_or_column((1, 1, 1))
        assert not is_row_or_column((2, 1))
        assert symmetry_text([], []) == ""
        assert symmetry_text([["p", "r"]], [[(2,)]]) == "p r: sym"
        assert symmetry_text([["p", "r"]], [[(2,)], [(1, 1)]]) == "p r: sym + antisym"
        assert symmetry_text([["p", "r"]], [[(2,)]], complete=False) == "p r: sym, incomplete"
        assert symmetry_text([["p", "r"], ["s", "t"]], [[(2,), (1, 1)]]) == "p r: sym, s t: antisym"

    def test_flavor_components(self):
        a = make_field("a", "S", flavors=3)
        b = make_field("b", "S", flavors=2)
        fields = [a, a, a, b]
        groups = [[0, 1, 2]]
        assert flavor_components(fields, groups, [(3,)]) == 10 * 2
        assert flavor_components(fields, groups, [(2, 1)]) == 8 * 2
        assert flavor_components(fields, groups, [(1, 1, 1)]) == 1 * 2
        assert flavor_components(fields, groups, [(3,)], number_of_flavors=1) == 1
        assert list(shape_choices(fields, groups)) == [((3,),), ((2, 1),), ((1, 1, 1),)]
        assert list(shape_choices(fields, groups, number_of_flavors=1)) == [((3,),)]
        assert group_permutation(5, [1, 3, 4], (2, 0, 1)) == [0, 4, 2, 1, 3]


# Exchange signs of Lorentz structures


def identical_permutations(slots):
    """The products of permutations of the positions of equal fields (the
    numbers of derivatives may differ: `relabel` takes the new slot list)."""
    groups = {}
    for slot in slots:
        groups.setdefault(slot.field, []).append(slot.position)
    per_group = [list(itertools.permutations(g)) for g in groups.values() if len(g) > 1]
    keys = [g for g in groups.values() if len(g) > 1]
    for choice in itertools.product(*per_group):
        permutation = list(range(len(slots)))
        for positions, images in zip(keys, choice):
            for source, target in zip(positions, images):
                permutation[source] = target
        if permutation != list(range(len(slots))):
            yield permutation


def relabel_errors(d, slots, scheme, seed=1, space_=None):
    """Structures whose `relabel` disagrees with the value of the
    structure on exchanged (anticommuting) fields."""
    space_ = space_ or space(d)
    structures = lorentz_structures(slots, scheme=scheme, epsilon_policy=EpsilonPolicy.NEVER)
    known = set(structures)
    if d > 4:  # gamma^(5), gamma^(6) of d = 8 are too large to tabulate
        structures = [s for s in structures if all(b.rank <= (4 if d <= 8 else 3) for b in s.bilinears)]
        structures = structures[::len(structures) // 16 + 1]
    errors = []
    for permutation in identical_permutations(slots):
        moved = [None] * len(slots)
        for slot in slots:
            moved[permutation[slot.position]] = (slot.field, slot.n_derivatives)
        target = SlotList(moved)
        target_structures = set(lorentz_structures(
            target, scheme=scheme, epsilon_policy=EpsilonPolicy.NEVER))
        values = space_.random_tensors(target, seed=seed, samples=2)
        renamed = {p: values[permutation[p]] for p in range(len(slots))}
        fermions = slots.fermion_positions
        fermi = permutation_sign([permutation[p] for p in fermions]) if fermions else 1
        for structure in structures:
            sign, image = structure.relabel(permutation, scheme, slot_list=target)
            if image not in target_structures or sign not in (1, -1):
                errors.append(("not a structure", str(structure), permutation))
                continue
            left = fermi * space_.evaluate(structure, renamed, eta=scheme.eta)
            right = sign * space_.evaluate(image, values, eta=scheme.eta)
            if not np.allclose(left, right, atol=1e-9 * max(1, np.abs(left).max())):
                errors.append((str(structure), permutation, sign, str(image)))
    return len(known), errors


RELABEL_CASES = [
    # bosons
    ([("S1", 0), ("S1", 2)], False), ([("S1", 1), ("S1", 1), ("S1", 0), ("S1", 0)], False),
    ([("X1", 0), ("X1", 0), ("X1", 0)], False), ([("X1", 1), ("X1", 1)], False),
    ([("V1", 0), ("V1", 0), ("V1", 1), ("V1", 1)], False), ([("X1", 0), ("X1", 1), ("V2", 0), ("V2", 1)], True),
    ([("A1", 0), ("A1", 0), ("A1", 1), ("A1", 1)], True), ([("S1", 2), ("S1", 1), ("S1", 1)], True),
    ([("X1", 0), ("X1", 0), ("X1", 0), ("X1", 0)], True),
    # psibar psi pairs
    ([("L1*", 0), ("L1", 1)], False), ([("L1*", 0), ("L1*", 0), ("L1", 0), ("L1", 0)], False),
    ([("D1*", 0), ("D1*", 0), ("D1", 0), ("D1", 0)], True),
    ([("L1*", 0), ("L1*", 1), ("R2", 0), ("R2", 1)], True),
    ([("L1*", 0), ("L1", 1), ("X2", 0), ("X2", 0)], False),
    ([("D1*", 1), ("D1", 0), ("V2", 0), ("V2", 0)], True),
    # C pairs
    ([("L1", 0), ("L1", 0)], False), ([("L1", 0), ("L1", 0), ("S2", 0)], False),
    ([("L1", 0), ("L1", 1), ("V2", 0)], False), ([("D1", 0), ("D1", 0), ("X2", 0)], False),
    ([("L1", 0), ("L1", 0), ("L1", 0), ("L1", 0)], False),
    ([("R1*", 0), ("R1*", 0), ("S2", 1), ("S2", 1)], False),
    ([("D1", 0), ("D1", 0), ("D1", 0), ("D1", 0)], True),
    ([("D1", 0), ("D1", 0), ("D1", 1), ("D1", 1)], True),
    ([("L1", 0), ("L1", 0), ("R2", 0), ("R2", 0)], True),
    ([("L1", 0), ("L1", 0), ("R1", 0), ("R1", 0)], True),
    ([("L1", 0), ("L1", 0), ("L2*", 0), ("L2*", 0)], True),
    ([("D1", 0), ("D1", 0), ("D1*", 0), ("D1*", 0)], True),
    ([("L1*", 0), ("L1*", 0), ("L1*", 1), ("L1*", 1)], True),
    ([("L1", 0), ("L1", 0), ("X2", 0), ("X2", 0)], True),
    ([("D1", 0), ("D1", 2)], True), ([("D1", 1), ("D1", 1), ("X2", 0)], True),
    ([("L1", 0), ("L1", 0), ("L1", 1), ("R2", 0)], True),
    # formal gauge fields (BMHV counterterms)
    ([("L1*", 0), ("L1", 1), ("A2", 0), ("A2", 0)], True),
    ([("L1", 0), ("L1", 0), ("A2", 0), ("A2", 0)], True),
    ([("L1", 0), ("L1", 0), ("L1", 0), ("L1", 0), ("L1*", 0), ("L1*", 0)], True),
]


def _spec_id(spec):
    return " ".join(("D%d" % n if n else "") + name for name, n in spec)


def _has_c_pairing(spec):
    plain = sum(1 for name, _ in spec if name[0] in "LRD" and not name.endswith("*"))
    conjugate = sum(1 for name, _ in spec if name[0] in "LRD" and name.endswith("*"))
    return plain != conjugate or plain > 1


# (d, eta) of the spaces with the gamma5 of BMHV; epsilon is that of the C
# matrix: (6, +1) and (10, -1) have epsilon = -1, as in 4D
BMHV_SPACES = [(6, 1), case(6, -1), case(10, -1)]


def bmhv_slots(spec, d):
    """The slot list, or a skip: no fermions, or too large for the gamma
    matrices."""
    slots = typed_slot_list(spec)
    if not slots.fermion_positions:
        pytest.skip("no fermions")
    heavy = len(slots.fermion_positions) > 4 or (
        d > 8 and len(slots.fermion_positions) > 2 and any(n for _, n in spec))
    if heavy:
        pytest.skip("too large for the gamma matrices of d = %d" % d)
    return slots


@pytest.mark.parametrize("spec", [case(spec, ext=ext, id=_spec_id(spec)) for spec, ext in RELABEL_CASES])
class TestExchangeSigns:
    @pytest.mark.parametrize("d, eta", [(4, -1), (4, 1), case(8, -1), case(8, 1)])
    def test_ndr(self, spec, d, eta):
        """The sign of `relabel` is that of exchanging anticommuting
        fields, with the (eta, epsilon) of a C matrix of d dimensions."""
        slots = typed_slot_list(spec)
        if d > 4 and len(slots.fermion_positions) > 4:
            pytest.skip("too large for the gamma matrices of d = 8")
        scheme = Scheme(eta=eta, epsilon=space(d).epsilon_sign(eta))
        count, errors = relabel_errors(d, slots, scheme)
        assert errors[:3] == []
        assert count > 0

    @pytest.mark.parametrize("eta", [-1, 1])
    def test_bmhv(self, spec, eta):
        """BMHV keeps more projectors; in 4D, with the true gamma5, its
        exchange rules must hold too."""
        slots = typed_slot_list(spec)
        scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=eta, epsilon=-1)
        count, errors = relabel_errors(4, slots, scheme)
        assert errors[:3] == []

    @pytest.mark.parametrize("d, eta", BMHV_SPACES)
    def test_bmhv_gamma5(self, spec, d, eta):
        """With the gamma5 of BMHV (it commutes with the evanescent gamma
        matrices), for chiral fields: the projector of a transposed C
        pairing is that of its field, with no move through the gamma
        matrices. d = 10 has the signs eta = epsilon = -1 of 4D."""
        slots = bmhv_slots(spec, d)
        space_ = bmhv_space(d)
        scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=eta, epsilon=space_.epsilon_sign(eta))
        count, errors = relabel_errors(d, slots, scheme, space_=space_)
        assert errors[:3] == []
        assert count > 0

    def test_wrong_epsilon_is_detected(self, spec):
        """With the epsilon that no C matrix of d = 4 has, the signs of the
        C pairings are wrong: the check above is sensitive to them."""
        if not _has_c_pairing(spec) or not any(name[0] in "LRD" for name, _ in spec):
            pytest.skip("no C pairing")
        slots = typed_slot_list(spec)
        _, errors = relabel_errors(4, slots, Scheme(eta=-1, epsilon=1))
        assert errors

    def test_relabel_is_a_group_action(self, spec):
        slots = typed_slot_list(spec)
        if any(a.n_derivatives != b.n_derivatives for a in slots for b in slots if a.field == b.field):
            pytest.skip("different numbers of derivatives")
        structures = lorentz_structures(slots)
        index = {s: n for n, s in enumerate(structures)}
        permutations = list(identical_permutations(slots))
        for first in permutations[:6]:
            for second in permutations[:6]:
                composed = [second[first[p]] for p in range(len(slots))]
                for structure in structures[:20]:
                    s1, image1 = structure.relabel(first)
                    s2, image2 = image1.relabel(second)
                    s12, image12 = structure.relabel(composed)
                    assert (s1 * s2, index[image2]) == (s12, index[image12])


# Contents without structures in NDR (by chirality), with some in BMHV
BMHV_ONLY_CASES = [
    [("L1*", 0), ("L1", 0), ("A2", 0), ("A2", 0)],
    [("L1", 0), ("L1", 1), ("S2", 0)],
    [("L1*", 0), ("L1*", 0), ("L1", 0), ("L1", 0), ("A2", 0)],
    [("L1", 0), ("L1", 0), ("R2", 1), ("R2", 0)],
]


@pytest.mark.parametrize("spec", BMHV_ONLY_CASES, ids=_spec_id)
@pytest.mark.parametrize("d, eta", BMHV_SPACES)
def test_bmhv_only_contents(spec, d, eta):
    """Exchange signs of the structures that only BMHV has (evanescent:
    psibar_L gamma^mu nu P_L psi_L A_mu A_nu, psi_L^T C gamma^mu P_L D_mu
    psi_L, ...), with the gamma5 of BMHV."""
    slots = bmhv_slots(spec, d)
    assert lorentz_structures(slots, epsilon_policy=EpsilonPolicy.NEVER) == []
    space_ = bmhv_space(d)
    scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=eta, epsilon=space_.epsilon_sign(eta))
    count, errors = relabel_errors(d, slots, scheme, space_=space_)
    assert errors[:3] == []
    assert count > 0


class TestBMHVDiracFields:
    """In BMHV a projector does not go through the evanescent gamma
    matrices. For chiral fields BasisGen needs no such move (above); the
    bilinears of Dirac fields carry both projectors, which the
    transposition of C pairings exchanges."""

    SPECS = [
        [("D1", 0), ("D1", 0), ("X2", 0)],
        [("D1*", 0), ("D1*", 0), ("D1", 0), ("D1", 0)],
        [("D1", 1), ("D1", 1), ("X2", 0)],
    ]

    @pytest.mark.parametrize("spec", SPECS, ids=_spec_id)
    def test_exchange(self, spec):
        space_ = bmhv_space(6)
        scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=1, epsilon=space_.epsilon_sign(1))
        count, errors = relabel_errors(6, typed_slot_list(spec), scheme, space_=space_)
        assert count > 0
        assert errors == []

    @pytest.mark.parametrize("spec", SPECS, ids=_spec_id)
    def test_exchange_in_ndr(self, spec):
        """The same contents in NDR (the chirality matrix of d = 8)."""
        scheme = Scheme(eta=1, epsilon=space(8).epsilon_sign(1))
        count, errors = relabel_errors(8, typed_slot_list(spec), scheme)
        assert count > 0
        assert errors == []


# Permutations of gauge structures

GAUGE_PERMUTATION_CASES = [
    ("SU2", [("1", False)] * 2 + [("1", True)] * 2, False),
    ("SU2", [("2", False)] * 4, False),
    ("SU2", [("1", False)] * 4, False),
    ("SU3", [("1 0", False)] * 3, False),
    ("SU3", [("1 1", False)] * 3, False),
    ("SU3", [("1 0", False)] * 2 + [("1 0", True)] * 2, False),
    ("SU2", [("3", False)] * 2 + [("3", True)] * 2, False),
    ("SU2", [("4", False)] * 4, True),
    ("SU3", [("1 1", False)] * 4, True),
    ("SU3", [("2 0", False)] * 2 + [("2 0", True)] * 2, True),
    ("SU3", [("1 0", False)] * 3 + [("1 1", False)], True),
    ("SU4", [("1 0 0", False)] * 4, True),
    ("SU4", [("0 1 0", False)] * 4, True),
    ("SO5", [("1 0", False)] * 4, True),
    ("SO5", [("0 1", False)] * 4, True),
    ("Sp4", [("1 0", False)] * 4, True),
    ("G2", [("0 1", False)] * 3, True),
    ("G2", [("0 1", False)] * 4, True),
    ("SO7", [("0 0 1", False)] * 4, True),
    ("SU3 x SU2", [("1 0 1", False)] * 3 + [("0 0 1", False)], True),
    ("SU2 x SU2", [("1 1", False)] * 4, True),
    ("SU5", [("0 1 0 0", False)] * 3 + [("0 0 0 1", True)] * 0 + [("0 0 0 1", False)], True),
]


def _gauge_id(group, slots):
    return "%s:%s" % (group, " ".join("[%s]%s" % (w.replace(" ", ","), "*" if c else "") for w, c in slots))


@pytest.mark.parametrize("group, slots", [
    case(group, slots, ext=ext, id=_gauge_id(group, slots)) for group, slots, ext in GAUGE_PERMUTATION_CASES
])
class TestGaugePermutations:
    def structures(self, group, slots):
        fields = {}
        entries = []
        for weight, conjugate in slots:
            if weight not in fields:
                fields[weight] = make_field("f%d" % len(fields), "S", irrep(group, weight))
            entries.append((fields[weight].conjugate if conjugate else fields[weight], 0))
        slot_list = SlotList(entries)
        return slot_list, gauge_structures(slot_list)

    def test_permutation_matrices(self, group, slots):
        """(g_j with the slot at p moved to perm[p]) = sum_k M[k, j] g_k,
        on every component, and M is a representation of the group."""
        slot_list, structures = self.structures(group, slots)
        assert structures
        gauge_space = GaugeSpace(structures)
        assert len(gauge_space) == len(structures)
        permutations = list(identical_permutations(slot_list))[:8]
        matrices = {}
        for permutation in permutations:
            matrix = gauge_space.permutation_matrix(dict(enumerate(permutation)))
            matrices[tuple(permutation)] = matrix
            assert matrix.shape == (len(structures),) * 2
            for factor_space in gauge_space.factor_spaces:
                local = factor_space.permutation_matrix(dict(enumerate(permutation)))
                tensors = factor_space.tensors
                for j, tensor in enumerate(tensors):
                    moved = {
                        permute_key(key, factor_space.positions, dict(enumerate(permutation))): value
                        for key, value in tensor.components.items()
                    }
                    combination = {}
                    for k, other in enumerate(tensors):
                        if local[k, j] == 0:
                            continue
                        for key, value in other.components.items():
                            combination[key] = combination.get(key, 0) + local[k, j] * value
                    keys = set(moved) | set(combination)
                    assert all(
                        sp.simplify(moved.get(key, 0) - combination.get(key, 0)) == 0 for key in keys
                    )
        size = len(slot_list)
        for first, second in itertools.product(permutations[:4], repeat=2):
            composed = tuple(second[first[p]] for p in range(size))
            if composed == tuple(range(size)):
                expected = sp.eye(len(structures))
            elif composed in matrices:
                expected = matrices[composed]
            else:
                continue
            product = (matrices[tuple(second)] * matrices[tuple(first)]).applyfunc(sp.simplify)
            assert product == expected.applyfunc(sp.simplify)


# One flavor: the operators against explicitly (anti)symmetrized forms

PHYSICAL_CASES = [
    # ({kind name: multiplicity}, derivatives)
    ({"S1": 2}, 2, False), ({"S1": 4}, 2, False), ({"S1": 3}, 2, False), ({"S1": 4}, 4, True),
    ({"X1": 2}, 0, False), ({"X1": 3}, 0, False), ({"X1": 2}, 2, False), ({"X1": 4}, 0, True),
    ({"V1": 2}, 0, False), ({"V1": 4}, 0, False), ({"V1": 2}, 2, True), ({"V1": 3}, 1, True),
    ({"L1": 2}, 0, False), ({"L1": 2}, 2, False), ({"L1": 2, "S2": 2}, 0, False),
    ({"L1": 2, "S2": 2}, 1, True), ({"L1": 4}, 0, True), ({"D1": 2}, 0, False),
    ({"D1": 2}, 1, False), ({"D1": 4}, 0, True), ({"L1": 2, "L1*": 2}, 0, False),
    ({"D1": 2, "D1*": 2}, 0, True), ({"L1": 2, "R2": 2}, 0, True),
    ({"L1*": 1, "L1": 1, "X2": 2}, 1, True), ({"L1": 2, "X2": 1}, 0, False),
    ({"L1": 2, "X2": 2}, 0, True), ({"L1": 2, "V2": 2}, 0, True),
    ({"S1": 2, "X2": 2}, 0, False), ({"S1": 2, "S2": 2}, 2, True), ({"S1": 2, "V2": 2}, 1, True),
    ({"L1": 2, "L1*": 2}, 1, True), ({"R1": 4}, 1, True),
]


def physical_rank(d, slots, structures, scheme, seed=0):
    """Rank of the structures as forms on actual fields: (anti)symmetrized
    over the slots with the same field and derivatives."""
    space_ = space(d)
    groups = slots.identical_slot_groups()
    elements = [list(range(len(slots)))]
    for group in groups:
        elements = [
            [dict(zip(group, images)).get(e, e) for e in element]
            for element in elements for images in itertools.permutations(group)
        ]
    values = space_.random_tensors(slots, seed=seed, samples=len(structures) + 6)
    fermions = slots.fermion_positions
    columns, scale = [], 0
    for structure in structures:
        total = 0
        for element in elements:
            fermi = permutation_sign([element[p] for p in fermions]) if fermions else 1
            renamed = {p: values[element[p]] for p in range(len(slots))}
            total = total + fermi * space_.evaluate(structure, renamed, eta=scheme.eta)
        columns.append(total / len(elements))
        scale = max(scale, np.linalg.norm(space_.evaluate(structure, values, eta=scheme.eta)))
    return numerical_rank(np.array(columns).T, scale=scale)


@pytest.mark.parametrize("content, n_derivatives", [
    case(content, n, ext=ext, id="%s D%d" % (" ".join("%s^%d" % kv for kv in content.items()), n))
    for content, n, ext in PHYSICAL_CASES
])
class TestOneFlavor:
    def test_four_dimensions(self, content, n_derivatives):
        """The operators of one flavor (the one-row shapes) are as many as
        the independent explicitly (anti)symmetrized forms in 4D, with
        redundant structures removed."""
        operator = typed_operator(content)
        for slots in slot_lists(operator, n_derivatives):
            structures = lorentz_structures(slots)
            if not structures:
                continue
            expected = physical_rank(4, slots, structures, Scheme.NDR_4D)
            assert count_4d_with_statistics(slots, reduce_statistics=False) == expected

    @pytest.mark.parametrize("eta", [-1, 1])
    def test_eight_dimensions(self, content, n_derivatives, eta):
        """In d = 8, with a C matrix of d = 8 (epsilon = +1): the number of
        operators that the reduction keeps is the rank of the
        (anti)symmetrized forms whenever the structures are independent."""
        operator = typed_operator(content)
        space_ = space(8)
        scheme = Scheme(eta=eta, epsilon=space_.epsilon_sign(eta))
        for slots in slot_lists(operator, n_derivatives):
            structures = lorentz_structures(slots, scheme=scheme, epsilon_policy=EpsilonPolicy.NEVER)
            if not structures:
                continue
            if any(b.rank > 4 for s in structures for b in s.bilinears):
                pytest.skip("gamma^(5), gamma^(6) of d = 8 are too large to tabulate")
            gauge = gauge_structures(slots)
            reduction = StatisticsReduction(slots, structures, gauge, scheme)
            kept = sum(sector.multiplicity for sector in reduction.sectors())
            rank = physical_rank(8, slots, structures, scheme)
            assert rank <= kept
            if space_.rank(structures, eta=eta) == len(structures):
                assert rank == kept
