"""Relations between Lorentz structures, checked numerically in several
dimensions (d = 4, 5, 6, 8) with explicit gamma matrices:

- the cyclic Bianchi identities;
- the total derivatives (IBP relations), on plane waves with momentum
  conservation;
- the number of operators modulo total derivatives in d = 8, where the
  4D-only redundancies are absent, with and without the statistics of
  identical fields;
- hermitian conjugation of structures.

d = 5 is used without fermions, d = 6 with psibar-psi pairings only (the
4D rule P_X^T C = C P_X needs d = 0 mod 4) and d = 8 with gamma^(n), n <= 4
(the tables of the higher ones do not fit in memory).
"""

import itertools
from unittest import mock

import numpy as np
import pytest
import sympy as sp

from basisgen.clifford import PairingKind
from basisgen.explicit import Gamma5Scheme, Scheme, SlotList
from basisgen.hermiticity import conjugate_structure, position_map
from basisgen.ibp import ContentReduction
from basisgen.lorentz_structures import EpsilonPolicy, lorentz_structures

from test.extended.common import case
from test.extended.fields import content_id, typed_operator, typed_slot_list
from test.extended.lorentz_d import BMHVSpace, bmhv_space, numerical_rank, permutation_sign, space


def scheme_for(d, eta, gamma5=Gamma5Scheme.NDR):
    """A scheme whose signs are those of a C matrix of d dimensions."""
    return Scheme(gamma5=gamma5, eta=eta, epsilon=space(d).epsilon_sign(eta) if d % 2 == 0 else -1)


def is_bar_only(structure):
    return all(b.kind is PairingKind.BAR for b in structure.bilinears)


def evaluable(d, structure, bmhv=False):
    """Whether the structure can be evaluated with the gamma matrices of d
    dimensions (module docstring). `bmhv`: with the gamma5 of BMHV, whose
    projectors go through C in every dimension."""
    if structure.n_epsilons and d != 4:
        return False
    if not structure.bilinears:
        return True
    if d % 2:
        return False
    if d % 4 and not bmhv and not is_bar_only(structure):
        return False
    return d == 4 or all(b.rank <= (4 if d <= 8 else 3) for b in structure.bilinears)


def dimensions_for(structures, candidates=(4, 5, 6, 8)):
    return [d for d in candidates if all(evaluable(d, s) for s in structures)]


# Bianchi identities

BIANCHI_CASES = [
    ([("X1", 1), ("X2", 1)], False), ([("X1", 1), ("X2", 0), ("V3", 0)], False),
    ([("X1", 2), ("X2", 0)], False), ([("X1", 1), ("X1", 1)], False),
    ([("X1", 1), ("V2", 0), ("S3", 0), ("S4", 2)], False),
    ([("X1", 2), ("V2", 0), ("S3", 1)], True), ([("X1", 1), ("X2", 1), ("X3", 0)], True),
    ([("X1", 2), ("X2", 2)], True), ([("X1", 3), ("X2", 1)], True),
    ([("X1", 1), ("X2", 0), ("X3", 0), ("V4", 0)], True),
    ([("L1*", 0), ("L1", 0), ("X2", 1)], False), ([("D1*", 0), ("D1", 1), ("X2", 1)], False),
    ([("L1", 0), ("L1", 0), ("X2", 2)], False), ([("D1*", 0), ("D1", 0), ("X2", 1), ("S3", 1)], True),
    ([("D1", 0), ("D1", 1), ("X2", 1)], True), ([("L1*", 0), ("R2", 0), ("X3", 1), ("V4", 0)], True),
    ([("D1*", 0), ("D1", 0), ("X2", 1), ("X3", 0)], True),
    ([("L1*", 1), ("L1", 0), ("X2", 2)], True),
]


def spec_id(spec):
    return " ".join(("D%d" % n if n else "") + name for name, n in spec)


def bianchi_check(spec, eta):
    """(relations checked, whether some relation fails on generic
    antisymmetric tensors)."""
    slots = typed_slot_list(spec)
    relations = []
    for policy in (EpsilonPolicy.NEVER, EpsilonPolicy.EVERYWHERE):
        for structure in lorentz_structures(slots, epsilon_policy=policy):
            relations += structure.bianchi_relations()
    checked, sensitive = 0, False
    for relation in relations:
        for d in dimensions_for([s for _, s in relation]):
            space_ = space(d)
            for bianchi in (True, False):
                tensors = space_.random_tensors(slots, seed=d, samples=3, bianchi=bianchi)
                values = [space_.evaluate(s, tensors, eta=eta) for _, s in relation]
                total = sum(sign * value for (sign, _), value in zip(relation, values))
                scale = max(1, max(np.abs(value).max() for value in values))
                if bianchi:
                    assert np.abs(total).max() < 1e-9 * scale, (d, relation)
                    checked += 1
                elif np.abs(total).max() > 1e-6 * scale:
                    sensitive = True
    return checked, sensitive


@pytest.mark.parametrize("spec", [case(spec, ext=ext, id=spec_id(spec)) for spec, ext in BIANCHI_CASES])
class TestBianchi:
    @pytest.mark.parametrize("eta", [-1, 1])
    def test_identities(self, spec, eta):
        """Every relation of `bianchi_relations` vanishes on field
        strengths that are curls, in every dimension."""
        checked, _ = bianchi_check(spec, eta)
        if not checked:
            pytest.skip("no Bianchi relation between the structures")

    def test_relations_are_within_the_structures(self, spec):
        slots = typed_slot_list(spec)
        structures = lorentz_structures(slots, epsilon_policy=EpsilonPolicy.EVERYWHERE)
        known = set(structures)
        for structure in structures:
            for relation in structure.bianchi_relations():
                assert {s for _, s in relation} <= known
                assert len({s for _, s in relation}) == len(relation)


def test_bianchi_identities_need_curls():
    """They are not identities of generic antisymmetric tensors: the
    check above is sensitive to them."""
    for spec in ([("X1", 1), ("X2", 1)], [("X1", 2), ("X2", 0)], [("D1*", 0), ("D1", 1), ("X2", 1)]):
        assert bianchi_check(spec, -1)[1], spec


# Total derivatives

REDUCTION_CASES = [
    # bosons
    ({"S1": 2}, 2, False), ({"S1": 4}, 2, False), ({"S1": 2, "S2": 2}, 2, False),
    ({"S1": 3}, 2, False), ({"S1": 1, "S2": 1, "S3": 1}, 2, False), ({"S1": 3}, 4, True),
    ({"S1": 4}, 4, True), ({"S1": 2, "S2": 1}, 4, True), ({"S1": 6}, 2, True),
    ({"X1": 2}, 2, False), ({"X1": 1, "X2": 1}, 2, False), ({"X1": 3}, 2, True),
    ({"X1": 2, "S2": 1}, 2, False), ({"X1": 1, "S2": 1, "S3": 1}, 2, False),
    ({"X1": 1, "S2": 2}, 2, True), ({"X1": 2, "S2": 2}, 2, True), ({"X1": 2}, 4, True),
    ({"V1": 2}, 2, False), ({"V1": 1, "S2": 2}, 1, False), ({"V1": 2, "S2": 2}, 2, True),
    ({"X1": 1, "V2": 2}, 2, True), ({"V1": 4}, 2, True), ({"V1": 3}, 1, False),
    ({"X1": 1, "V2": 1, "S3": 1}, 1, False), ({"V1": 2, "V2": 2}, 2, True),
    # psibar psi
    ({"L1*": 1, "L1": 1}, 1, False), ({"L1*": 1, "L1": 1}, 3, False),
    ({"D1*": 1, "D1": 1}, 1, False), ({"D1*": 1, "D1": 1}, 2, False), ({"D1*": 1, "D1": 1}, 3, True),
    ({"L1*": 1, "R2": 1, "S3": 1}, 2, False), ({"L1*": 1, "L1": 1, "S2": 2}, 1, False),
    ({"D1*": 1, "D1": 1, "S2": 1}, 2, True), ({"D1*": 1, "D1": 1, "X2": 1}, 1, False),
    ({"D1*": 1, "D1": 1, "V2": 1}, 1, False), ({"L1*": 1, "L1": 1, "X2": 1}, 1, False),
    ({"D1*": 1, "D1": 1, "V2": 1}, 2, True), ({"D1*": 1, "D1": 1, "S2": 2}, 2, True),
    ({"L1*": 2, "L1": 2}, 2, True), ({"D1*": 2, "D1": 2}, 1, True),
    ({"L1*": 1, "L1": 1, "R2*": 1, "R2": 1}, 2, True), ({"D1*": 1, "D1": 1, "X2": 1}, 2, True),
    # charge-conjugated pairings
    ({"L1": 2}, 2, False), ({"D1": 2}, 1, False), ({"L1": 2, "S2": 1}, 2, False),
    ({"L1": 1, "L2": 1, "V3": 1}, 1, False), ({"D1": 2, "X2": 1}, 1, True),
    ({"D1": 2}, 3, True), ({"L1": 2, "S2": 2}, 2, True), ({"L1": 4}, 2, True),
    ({"L1": 2, "R2*": 2}, 2, True), ({"D1": 2, "V2": 2}, 1, True),
    ({"D1": 2, "D1*": 2}, 1, True), ({"L1": 1, "R1": 1, "S2": 1}, 1, True),
]


def reduction_values(d, reduction, configuration, eta, columns=None):
    """Values [sample, basis element] of the structures of a reduction on
    a momentum configuration."""
    space_ = space(d)
    tensors, out = {}, []
    for index, (distribution, structure) in enumerate(reduction.basis):
        if columns is not None and index not in columns:
            out.append(np.zeros(configuration.samples, dtype=complex))
            continue
        if distribution not in tensors:
            tensors[distribution] = configuration.tensors(reduction.slot_lists[distribution])
        out.append(space_.evaluate(structure, tensors[distribution], eta=eta))
    return np.array(out).T


def vanishes_by_duality(d, reduction, eta):
    """Whether some structure with a gamma^(d/2) vanishes identically in d
    dimensions: gamma^(d/2) P_L is self-dual, and its contraction with an
    anti-self-dual one is zero (sigma P_L x sigma P_R in 4D). This is a
    relation of that dimension only, which the reduction does not use."""
    generic = space(d).momentum_configuration(len(reduction.fields), seed=6, samples=3, conserve=False)
    size = np.abs(reduction_values(d, reduction, generic, eta)).max(axis=0)
    return any(
        size[column] < 1e-9 * size.max() and any(2 * b.rank == d for b in structure.bilinears)
        for column, (_, structure) in enumerate(reduction.basis)
    )


def dimensions(content, n_derivatives, candidates=(4, 5, 6, 8), ranks=False):
    """The dimensions to evaluate a content in: four fermions with
    derivatives are too slow with the 16 x 16 gamma matrices of d = 8
    (with one derivative, only for `ranks`, which need many samples)."""
    fermions = sum(m for name, m in content.items() if name[0] in "LRD")
    if fermions >= 4 and n_derivatives >= (1 if ranks else 2):
        return tuple(d for d in candidates if d <= 4)
    return candidates


def relation_rank(reduction):
    relations = reduction.relations
    if not relations:
        return 0
    matrix = sp.zeros(len(relations), len(reduction.basis))
    for row, relation in enumerate(relations):
        for column, value in relation.items():
            matrix[row, column] = value
    return matrix.rank()


@pytest.mark.parametrize("content, n_derivatives", [
    case(content, n, ext=ext, id=content_id(content, n)) for content, n, ext in REDUCTION_CASES
])
class TestTotalDerivatives:
    def reduction(self, content, n_derivatives, d, eta, **options):
        options.setdefault("epsilon_policy", EpsilonPolicy.NEVER)
        return ContentReduction(
            typed_operator(content), n_derivatives, scheme=scheme_for(d, eta), **options)

    @pytest.mark.parametrize("eta", [-1, 1])
    def test_relations_vanish_with_momentum_conservation(self, content, n_derivatives, eta):
        checked = 0
        for d in dimensions(content, n_derivatives):
            reduction = self.reduction(content, n_derivatives, d, eta, reduce_statistics=False)
            assert reduction.basis and reduction.relations
            n_bianchi = len(reduction._bianchi_identities())
            n_fields = len(reduction.fields)
            for conserve in (True, False):
                configuration = space(d).momentum_configuration(n_fields, seed=d, samples=3, conserve=conserve)
                violated = 0
                for number, relation in enumerate(reduction.relations):
                    structures = [reduction.basis[index][1] for index in relation]
                    if not all(evaluable(d, s) for s in structures):
                        continue
                    values = reduction_values(d, reduction, configuration, eta, columns=set(relation))
                    total = sum(value * values[:, index] for index, value in relation.items())
                    scale = max(1, max(np.abs(values[:, index]).max() for index in relation))
                    if conserve or number < n_bianchi:
                        assert np.abs(total).max() < 1e-9 * scale, (d, number)
                        checked += 1
                    elif np.abs(total).max() > 1e-6 * scale:
                        violated += 1
                if not conserve and d == 4:
                    assert violated  # the total derivatives are not relations off-shell
        assert checked

    def test_relations_with_epsilon(self, content, n_derivatives):
        """In 4D, with the epsilon tensor in every structure."""
        reduction = self.reduction(
            content, n_derivatives, 4, -1, reduce_statistics=False,
            epsilon_policy=EpsilonPolicy.EVERYWHERE)
        configuration = space(4).momentum_configuration(len(reduction.fields), seed=1, samples=3)
        values = reduction_values(4, reduction, configuration, -1)
        scale = np.abs(values).max()
        for relation in reduction.relations:
            total = sum(value * values[:, index] for index, value in relation.items())
            assert np.abs(total).max() < 1e-9 * scale

    @pytest.mark.parametrize("eta", [-1, 1])
    def test_count_in_eight_dimensions(self, content, n_derivatives, eta):
        """In d = 8 the Bianchi identities and the total derivatives are
        all the relations: the structures span, on plane waves with
        momentum conservation, a space of dimension (structures) -
        (independent relations). In d = 4 the dimension is smaller or equal
        (the difference is what is evanescent)."""
        ranks = {}
        if 8 not in dimensions(content, n_derivatives, ranks=True):
            pytest.skip("too slow in d = 8")
        for d in (4, 8):
            reduction = self.reduction(content, n_derivatives, d, eta, reduce_statistics=False)
            structures = [s for _, s in reduction.basis]
            if not all(evaluable(d, s) for s in structures):
                pytest.skip("gamma matrices of d = 8 too large")
            configuration = space(d).momentum_configuration(
                len(reduction.fields), seed=5, samples=len(structures) + 8)
            values = reduction_values(d, reduction, configuration, eta)
            ranks[d] = numerical_rank(values)
            expected = len(structures) - relation_rank(reduction)
            if d == 8 and not vanishes_by_duality(d, reduction, eta):
                assert ranks[d] == expected
            assert ranks[d] <= expected
        assert ranks[4] <= ranks[8]

    @pytest.mark.parametrize("d", [4, 8])
    def test_one_flavor_count(self, content, n_derivatives, d):
        """With one flavor of each field: the operators that the reduction
        keeps against the rank of the explicitly (anti)symmetrized
        structures on plane waves with momentum conservation (equal in
        d = 8, larger or equal in d = 4)."""
        eta = -1
        if d not in dimensions(content, n_derivatives, ranks=True):
            pytest.skip("too slow in d = 8")
        reduction = self.reduction(content, n_derivatives, d, eta)
        structures = [s for _, s in reduction.basis]
        if not all(evaluable(d, s) for s in structures):
            pytest.skip("gamma matrices of d = 8 too large")
        kept = sum(sector.multiplicity for sector in reduction.sectors(number_of_flavors=1))
        n_fields = len(reduction.fields)
        elements = [list(range(n_fields))]
        for group in reduction.groups:
            elements = [
                [dict(zip(group, images)).get(e, e) for e in element]
                for element in elements for images in itertools.permutations(group)
            ]
        if len(elements) * len(structures) > 6000:
            pytest.skip("too many terms")
        configuration = space(d).momentum_configuration(
            n_fields, seed=7, samples=len(structures) + 8)
        fermions = [p for p, field in enumerate(reduction.fields) if field.lorentz.is_spinor]
        total = 0
        for element in elements:
            fermi = permutation_sign([element[p] for p in fermions]) if fermions else 1
            total = total + fermi * reduction_values(d, reduction, configuration.permuted(element), eta)
        plain = reduction_values(d, reduction, configuration, eta)
        rank = numerical_rank(total / len(elements), scale=np.linalg.norm(plain, 2))
        assert rank <= kept
        if d == 8 and not vanishes_by_duality(d, reduction, eta):
            assert rank == kept

    def test_statistics_do_not_change_the_relations(self, content, n_derivatives):
        first = self.reduction(content, n_derivatives, 4, -1, reduce_statistics=False)
        second = self.reduction(content, n_derivatives, 4, -1, reduce_statistics=True)
        assert first.basis == second.basis and first.relations == second.relations
        assert first.groups == []


# Hermitian conjugation

CONJUGATION_CASES = [
    ([("S1", 0), ("S1*", 2)], False), ([("S1", 1), ("S2*", 1), ("X3", 0)], False),
    ([("X1", 0), ("X1", 0), ("X2", 0)], False), ([("V1", 0), ("V1*", 1), ("S2", 1)], False),
    ([("L1*", 0), ("L1", 1)], False), ([("L1*", 0), ("R2", 0), ("S3", 0)], False),
    ([("D1*", 0), ("D1", 0), ("X2", 0)], False), ([("D1*", 1), ("D2", 1), ("V3", 0)], False),
    ([("L1*", 0), ("L1", 0), ("R2*", 0), ("R2", 0)], False),
    ([("D1*", 0), ("D2", 0), ("D3*", 0), ("D4", 0)], True),
    ([("L1*", 0), ("L2", 0), ("X3", 0), ("S4", 1)], True),
    ([("D1*", 0), ("D2", 1), ("X3", 1)], True),
    ([("D1*", 0), ("D2", 0), ("X3", 0), ("X4", 0)], True),
    ([("D1*", 2), ("D2", 1)], True),
    # charge-conjugated pairings
    ([("L1", 0), ("L2", 0)], False), ([("L1", 0), ("L1", 0), ("S2", 0)], False),
    ([("R1*", 0), ("R2*", 0), ("S3", 1), ("S4", 1)], False),
    ([("L1", 0), ("L2", 1), ("V3", 0)], False), ([("D1", 0), ("D2", 0), ("X3", 0)], False),
    ([("D1", 1), ("D2", 0), ("V3", 0)], False),
    ([("L1", 0), ("L2", 0), ("L3*", 0), ("L4*", 0)], False),
    ([("D1", 0), ("D2", 0), ("D3", 0), ("D4", 0)], True),
    ([("D1", 0), ("D2", 0), ("D3*", 0), ("D4*", 0)], True),
    ([("L1", 0), ("L2", 0), ("R3", 0), ("R4", 0)], True),
    ([("L1", 0), ("R2", 0), ("L3*", 0), ("R4*", 0)], True),
    ([("D1", 0), ("D2", 1), ("X3", 1)], True), ([("D1*", 0), ("D2*", 2)], True),
    ([("L1", 0), ("L2", 0), ("X3", 0), ("X4", 0)], True),
    # formal gauge fields (BMHV counterterms)
    ([("L1*", 0), ("L2", 0), ("A3", 0)], False), ([("L1*", 0), ("L2", 1), ("A3", 0), ("A4", 0)], True),
    ([("L1", 0), ("L2", 0), ("A3", 0), ("A3", 0)], True),
    ([("D1", 0), ("D2", 0), ("D3", 1), ("D4*", 0)], True),
]


class _SlotLists(dict):
    def __init__(self, fields):
        super().__init__()
        self.fields = fields

    def __missing__(self, distribution):
        self[distribution] = SlotList(zip(self.fields, distribution))
        return self[distribution]


def conjugation_errors(d, slots, scheme, sigma=None, seed=2, space_=None):
    """Structures whose `conjugate_structure` is not their complex
    conjugate. `sigma` gives the position of the conjugate of each field
    (default: the same position, in the list of the conjugate fields)."""
    space_ = space_ or space(d)
    n = len(slots)
    sigma = list(range(n)) if sigma is None else sigma
    inverse = [sigma.index(q) for q in range(n)]
    source_lists = _SlotLists([slot.field for slot in slots])
    image_lists = _SlotLists([slots[inverse[q]].field.conjugate for q in range(n)])
    structures = [
        s for s in lorentz_structures(slots, scheme=scheme, epsilon_policy=EpsilonPolicy.NEVER)
        if evaluable(d, s, bmhv=isinstance(space_, BMHVSpace))
    ]
    tensors = space_.random_tensors(slots, seed=seed, samples=2)
    conjugated = {
        sigma[slot.position]: space_.conjugate_tensor(slot, tensors[slot.position]) for slot in slots
    }
    # (theta_1 ... theta_n)^dagger = theta_n^dagger ... theta_1^dagger,
    # brought to the order of the positions of the conjugates
    fermi = permutation_sign([sigma[p] for p in reversed(slots.fermion_positions)])
    errors, images = [], set()
    for structure in structures:
        sign, distribution, image = conjugate_structure(structure, sigma, scheme, image_lists)
        target = image_lists[distribution]
        known = lorentz_structures(target, scheme=scheme, epsilon_policy=EpsilonPolicy.NEVER)
        if image not in known or sign not in (1, -1) or image in images:
            errors.append(("not a structure", str(structure)))
            continue
        images.add(image)
        left = space_.evaluate(structure, tensors, eta=scheme.eta).conj()
        right = fermi * sign * space_.evaluate(image, conjugated, eta=scheme.eta)
        if not np.allclose(left, right, atol=1e-9 * max(1, np.abs(left).max())):
            errors.append((str(structure), sign, str(image)))
        back_sign, _, back = conjugate_structure(image, inverse, scheme, source_lists)
        if (back_sign * sign, back) != (1, structure):
            errors.append(("not an involution", str(structure)))
    return len(structures), errors


SELF_CONJUGATE_CASES = [
    ([("S1", 0), ("S1*", 2)], False), ([("S1*", 1), ("S1", 1), ("S1", 0), ("S1*", 0)], False),
    ([("L1*", 0), ("L1", 1)], False), ([("L1", 0), ("L1*", 1)], False),
    ([("L1", 0), ("L1", 0), ("L1*", 0), ("L1*", 0)], False),
    ([("D1", 0), ("D1", 0), ("D1*", 0), ("D1*", 0)], True),
    ([("L1", 0), ("R2", 0), ("L1*", 0), ("R2*", 0)], False),
    ([("L1", 0), ("R2*", 1), ("L1*", 0), ("R2", 1)], True),
    ([("D1*", 0), ("D1", 0), ("X2", 0), ("X2", 1)], True),
    ([("D1", 1), ("D2", 0), ("D1*", 0), ("D2*", 0)], True),
    ([("L1", 0), ("L1", 0), ("L1*", 0), ("L1*", 0), ("S2", 1), ("S2*", 1)], True),
    ([("L1", 0), ("L2", 0), ("S3", 0), ("L1*", 0), ("L2*", 0), ("S3*", 0)], True),
]


@pytest.mark.parametrize("spec", [
    case(spec, ext=ext, id=spec_id(spec)) for spec, ext in SELF_CONJUGATE_CASES
])
class TestSelfConjugateContents:
    """With the positions of `position_map`: the conjugate content is the
    content itself, as in the hermitian bases."""

    @pytest.mark.parametrize("d, eta", [(4, -1), (4, 1), case(8, -1), case(8, 1)])
    def test_ndr(self, spec, d, eta):
        slots = typed_slot_list(spec)
        sigma = position_map([slot.field for slot in slots])
        count, errors = conjugation_errors(d, slots, scheme_for(d, eta), sigma)
        assert errors[:3] == []
        assert count


@pytest.mark.parametrize("spec", [case(spec, ext=ext, id=spec_id(spec)) for spec, ext in CONJUGATION_CASES])
class TestConjugation:
    @pytest.mark.parametrize("d, eta", [(4, -1), (4, 1), case(6, -1), case(8, -1), case(8, 1)])
    def test_ndr(self, spec, d, eta):
        """conj(S(fields)) = sign S'(conjugate fields), with anticommuting
        fermions, psibar = psi^dagger gamma^0 and the C matrix of d
        dimensions."""
        slots = typed_slot_list(spec)
        if d % 4 and not all(is_bar_only(s) for s in lorentz_structures(slots)):
            pytest.skip("charge-conjugated pairings need d = 0 mod 4")
        count, errors = conjugation_errors(d, slots, scheme_for(d, eta))
        assert errors[:3] == []
        assert count

    @pytest.mark.parametrize("eta", [-1, 1])
    def test_bmhv(self, spec, eta):
        slots = typed_slot_list(spec)
        count, errors = conjugation_errors(4, slots, scheme_for(4, eta, Gamma5Scheme.BMHV))
        assert errors[:3] == []
        assert count

    @pytest.mark.parametrize("d, eta", [(6, 1), case(6, -1), case(10, -1)])
    def test_bmhv_gamma5(self, spec, d, eta):
        """With the gamma5 of BMHV (it commutes with the evanescent gamma
        matrices), for chiral fields: the projector of a conjugate
        bilinear is that of its field. d = 10 has the signs eta = epsilon
        = -1 of 4D."""
        slots = typed_slot_list(spec)
        if not slots.fermion_positions:
            pytest.skip("no fermions")
        if d > 8 and len(slots.fermion_positions) > 2 and any(n for _, n in spec):
            pytest.skip("too large for the gamma matrices of d = %d" % d)
        space_ = bmhv_space(d)
        scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=eta, epsilon=space_.epsilon_sign(eta))
        count, errors = conjugation_errors(d, slots, scheme, space_=space_)
        assert errors[:3] == []
        assert count

    def test_transposition_signs_are_detected(self, spec):
        """With the opposite sign for the transposition of C Gamma, the
        conjugates of the charge-conjugated pairings are wrong."""
        slots = typed_slot_list(spec)
        odd = [
            s for s in lorentz_structures(slots)
            if sum(b.kind is not PairingKind.BAR for b in s.bilinears) % 2
        ]
        if not odd:
            pytest.skip("the sign cancels between two charge-conjugated pairings")
        original = Scheme.c_transpose_sign
        with mock.patch.object(Scheme, "c_transpose_sign", lambda self, rank: -original(self, rank)):
            _, errors = conjugation_errors(4, slots, Scheme.NDR_4D)
        assert errors


# Contents without structures in NDR (by chirality), with some in BMHV
BMHV_ONLY_CASES = [
    [("L1*", 0), ("R2", 0), ("A3", 0)], [("L1*", 0), ("L2", 0), ("A3", 0), ("A4", 0)],
    [("L1*", 0), ("R2", 1)], [("L1", 0), ("L2", 1), ("S3", 0)], [("L1*", 0), ("L2", 0), ("X3", 0)],
    [("L1*", 0), ("R2", 0), ("L3*", 0), ("L4", 0), ("S5", 0)],
]


@pytest.mark.parametrize("spec", BMHV_ONLY_CASES, ids=spec_id)
@pytest.mark.parametrize("d, eta", [(6, 1), case(6, -1), case(10, -1)])
def test_bmhv_only_contents(spec, d, eta):
    """Hermitian conjugates of the structures that only BMHV has
    (evanescent: psibar_L gamma^mu P_R psi_R A_mu, the kinetic mixing
    psibar_L gamma^mu P_R D_mu psi_R, ...), with the gamma5 of BMHV."""
    slots = typed_slot_list(spec)
    assert lorentz_structures(slots, epsilon_policy=EpsilonPolicy.NEVER) == []
    space_ = bmhv_space(d)
    scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=eta, epsilon=space_.epsilon_sign(eta))
    count, errors = conjugation_errors(d, slots, scheme, space_=space_)
    assert errors[:3] == []
    assert count


def _chiral_halves(spec):
    """The contents with each Dirac field replaced by a left-handed or a
    right-handed field, in every way."""
    names = sorted({name.rstrip("*") for name, _ in spec if name[0] == "D"})
    for choice in itertools.product("LR", repeat=len(names)):
        chirality = dict(zip(names, choice))
        yield [
            (chirality[name.rstrip("*")] + name[1:] if name[0] == "D" else name, n)
            for name, n in spec
        ]


def _n_structures(spec, scheme):
    return len(lorentz_structures(typed_slot_list(spec), scheme=scheme, epsilon_policy=EpsilonPolicy.NEVER))


class TestBMHVDiracFields:
    """A Dirac field is the sum of its chiral halves. In BMHV the
    structures have the projectors of both fields of a bilinear (psibar
    P_Y Gamma P_X psi: no parity filter): implicit for chiral fields,
    written (`Bilinear.other_projector`) for Dirac fields."""

    SPECS = [
        [("D1*", 0), ("D2", 1)], [("D1*", 0), ("D2", 0), ("X3", 0)], [("D1*", 0), ("D2", 0), ("V3", 0)],
        [("D1", 0), ("D2", 0), ("V3", 0)], [("D1*", 0), ("D2", 0), ("D3*", 0), ("D4", 0)],
    ]

    @pytest.mark.parametrize("spec", SPECS + [[("D1*", 0), ("D2", 0), ("S3", 0)]], ids=spec_id)
    def test_halves_in_ndr(self, spec):
        assert _n_structures(spec, Scheme.NDR_4D) == sum(
            _n_structures(half, Scheme.NDR_4D) for half in _chiral_halves(spec))

    @pytest.mark.parametrize("spec", SPECS, ids=spec_id)
    def test_halves_in_bmhv(self, spec):
        assert _n_structures(spec, Scheme.BMHV_4D) == sum(
            _n_structures(half, Scheme.BMHV_4D) for half in _chiral_halves(spec))

    CONJUGATES = [
        [("D1*", 2), ("D2", 1)], [("D1*", 0), ("D1", 0), ("X2", 0)], [("D1", 0), ("D2", 0), ("X3", 0)],
    ]

    @pytest.mark.parametrize("spec", CONJUGATES, ids=spec_id)
    def test_conjugation(self, spec):
        space_ = bmhv_space(6)
        scheme = Scheme(gamma5=Gamma5Scheme.BMHV, eta=1, epsilon=space_.epsilon_sign(1))
        count, errors = conjugation_errors(6, typed_slot_list(spec), scheme, space_=space_)
        assert count
        assert errors == []

    @pytest.mark.parametrize("spec", CONJUGATES, ids=spec_id)
    def test_conjugation_in_ndr(self, spec):
        """The same contents in NDR (the chirality matrix of d = 8)."""
        count, errors = conjugation_errors(8, typed_slot_list(spec), scheme_for(8, 1))
        assert count
        assert errors == []


class TestPositionMap:
    def test_position_map(self):
        slots = typed_slot_list([("S1", 0), ("S1*", 0), ("S1*", 0), ("X2", 0), ("S1", 0)])
        fields = [slot.field for slot in slots]
        assert position_map(fields) == [1, 0, 4, 3, 2]
        with pytest.raises(ValueError):
            position_map(fields[:2] + fields[:1])
