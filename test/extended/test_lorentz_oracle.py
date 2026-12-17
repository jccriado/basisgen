"""Lorentz structures of every combination of field types, derivatives and
options, against numerical oracles:

- in d = 4 their rank is the v1 count of Lorentz singlets (nothing is
  missing), for every Levi-Civita policy and gamma5 scheme that claims
  completeness;
- in d = 8 the structures of one fermion pairing are linearly independent
  (what is redundant in 4D is kept: the evanescent structures);
- the structures that the rules drop (chirality in NDR, Bianchi) vanish in
  d = 4, 6 and 8;
- the options are nested as documented.

Slots are fields without gauge quantum numbers, all different: this file
is about the Lorentz part alone.
"""

import dataclasses
import itertools
from unittest import mock

import numpy as np
import pytest

from basisgen import lorentz_structures as lorentz_structures_module
from basisgen.explicit import Scheme, SlotList
from basisgen.clifford import PairingKind
from basisgen.lorentz_structures import (
    DEFAULT_MAX_GAMMA_RANK,
    EpsilonPolicy,
    LorentzStructure,
    lorentz_structures,
)

from test.extended.common import case
from test.extended.fields import lorentz_field
from test.extended.lorentz_d import space
from test.lorentz4d import rank_4d, v1_count

BOSONS = ("S", "V", "X", "A")
FERMIONS = ("L", "R", "D", "L*", "R*", "D*")
DIMENSION = {"S": 2, "V": 2, "A": 2, "X": 4}  # twice the mass dimension
POLICIES = list(EpsilonPolicy)


def slot_list(kinds, derivatives):
    """Slots of different fields of the given kinds ('L*': a conjugate)."""
    out = []
    for number, (kind, n) in enumerate(zip(kinds, derivatives)):
        field = lorentz_field(kind[0], number)
        out.append((field.conjugate if kind.endswith("*") else field, n))
    return SlotList(out)


def contents(max_dimension, max_slots=6):
    """(kinds, derivative distribution) of all slot lists up to a mass
    dimension. Slots of the same kind have sorted numbers of derivatives
    (they are different fields, but the other orders are relabellings)."""
    palette = BOSONS + FERMIONS
    out = []
    for size in range(1, max_slots + 1):
        for kinds in itertools.combinations_with_replacement(palette, size):
            twice = sum(DIMENSION.get(kind, 3) for kind in kinds)
            n_fermions = sum(kind in FERMIONS for kind in kinds)
            if n_fermions % 2 or twice > 2 * max_dimension:
                continue
            for total in range(max_dimension - twice // 2 + 1):
                if (twice + 2 * total) % 2:
                    continue
                for distribution in itertools.product(range(total + 1), repeat=size):
                    if sum(distribution) != total:
                        continue
                    if any(
                        kinds[i] == kinds[i + 1] and distribution[i] > distribution[i + 1]
                        for i in range(size - 1)
                    ):
                        continue
                    out.append((kinds, distribution))
    return out


def content_id(kinds, distribution):
    return " ".join(("D%d" % n if n else "") + kind for kind, n in zip(kinds, distribution))


def content_cases(quick_dimension, extended_dimension, select=lambda kinds, d: True):
    quick = {c for c in contents(quick_dimension) if select(*c)}
    return [
        case(kinds, distribution, ext=(kinds, distribution) not in quick,
             id=content_id(kinds, distribution))
        for kinds, distribution in contents(extended_dimension) if select(kinds, distribution)
    ]


def has_fermions(kinds):
    return any(kind in FERMIONS for kind in kinds)


def has_gauge_field(kinds):
    return "A" in kinds


@pytest.mark.parametrize("kinds, distribution", content_cases(4, 6))
class TestFourDimensionalRank:
    def test_rank_is_the_v1_count(self, kinds, distribution):
        """Every Levi-Civita policy but NEVER, in NDR and BMHV: complete in
        4D. NEVER is complete with fermions (the projectors give gamma5)."""
        slots = slot_list(kinds, distribution)
        expected = v1_count(slots)
        ranks = {}
        for scheme in (Scheme.NDR_4D, Scheme.BMHV_4D):
            for policy in POLICIES:
                structures = lorentz_structures(slots, scheme=scheme, epsilon_policy=policy)
                assert len(set(structures)) == len(structures)
                key = frozenset(structures)
                if key not in ranks:
                    ranks[key] = rank_4d(structures)
                if policy == EpsilonPolicy.NEVER and not has_fermions(kinds):
                    assert ranks[key] <= expected
                else:
                    assert ranks[key] == expected, (scheme.gamma5, policy)
                assert len(structures) >= ranks[key]

    def test_options_are_nested(self, kinds, distribution):
        slots = slot_list(kinds, distribution)
        for scheme in (Scheme.NDR_4D, Scheme.BMHV_4D):
            found = {
                policy: set(lorentz_structures(slots, scheme=scheme, epsilon_policy=policy))
                for policy in POLICIES
            }
            assert found[EpsilonPolicy.NEVER] <= found[EpsilonPolicy.BOSONIC_ONLY]
            assert found[EpsilonPolicy.NEVER] <= found[EpsilonPolicy.MATCHMAKER]
            assert found[EpsilonPolicy.BOSONIC_ONLY] <= found[EpsilonPolicy.EVERYWHERE]
            assert found[EpsilonPolicy.MATCHMAKER] <= found[EpsilonPolicy.EVERYWHERE]
            if has_fermions(kinds):
                assert found[EpsilonPolicy.BOSONIC_ONLY] == found[EpsilonPolicy.NEVER]
            else:
                assert found[EpsilonPolicy.BOSONIC_ONLY] == found[EpsilonPolicy.EVERYWHERE]
                assert found[EpsilonPolicy.MATCHMAKER] == found[EpsilonPolicy.EVERYWHERE]
            assert set(lorentz_structures(slots, scheme=scheme, max_epsilons=0)) == found[EpsilonPolicy.NEVER]
        for policy in POLICIES:
            ndr = set(lorentz_structures(slots, epsilon_policy=policy))
            bmhv = set(lorentz_structures(slots, scheme=Scheme.BMHV_4D, epsilon_policy=policy))
            assert ndr <= {ndr_image(structure) for structure in bmhv}
            if not has_fermions(kinds):
                assert ndr == bmhv

    def test_structure_data(self, kinds, distribution):
        """Every structure contracts every index once, and prints."""
        slots = slot_list(kinds, distribution)
        for structure in lorentz_structures(slots, epsilon_policy=EpsilonPolicy.EVERYWHERE):
            assert isinstance(structure, LorentzStructure)
            ends = sorted(end for pair in structure.matching() for end in pair)
            expected = sorted(
                (i, a) for i, group in enumerate(structure.groups) for a in range(group.size)
            )
            assert ends == expected
            assert structure.n_epsilons in (0, 1) and not structure.has_free_index
            paired = sorted(p for b in structure.bilinears for p in (b.left, b.right))
            assert paired == slots.fermion_positions
            assert all(b.rank <= DEFAULT_MAX_GAMMA_RANK for b in structure.bilinears)
            assert str(structure)


@pytest.mark.parametrize("kinds, distribution", content_cases(
    4, 6, select=lambda kinds, d: has_fermions(kinds)))
class TestGammaRank:
    def test_ranks_complete_in_4d(self, kinds, distribution):
        """1, gamma^mu and sigma^{mu nu} with the projectors span the Dirac
        algebra, given the epsilon tensor (gamma^{mu nu rho} P_L is
        epsilon^{mu nu rho sigma} gamma_sigma P_L). Without epsilon in the
        fermionic structures (the default), ranks up to 4 are needed. Higher
        ranks add evanescent structures only."""
        slots = slot_list(kinds, distribution)
        expected = v1_count(slots)
        previous = set()
        for max_rank in range(7):
            structures = lorentz_structures(slots, max_gamma_rank=max_rank)
            assert previous <= set(structures)
            assert all(b.rank <= max_rank for s in structures for b in s.bilinears)
            rank = rank_4d(structures)
            assert rank <= expected
            if max_rank >= 4:
                assert rank == expected
            if max_rank in (2, 3):
                with_epsilon = lorentz_structures(
                    slots, max_gamma_rank=max_rank, epsilon_policy=EpsilonPolicy.EVERYWHERE)
                assert rank_4d(with_epsilon) == expected
            previous = set(structures)

    def test_negative_rank_has_no_structures(self, kinds, distribution):
        assert lorentz_structures(slot_list(kinds, distribution), max_gamma_rank=-1) == []


def _pairing(structure):
    return tuple((b.left, b.right) for b in structure.bilinears)


def ndr_image(structure):
    """A structure of BMHV with an anticommuting gamma5: P_Y Gamma^(k) P_X
    (a Dirac field next to P_Y) is Gamma^(k) P_X or zero (None)."""
    bilinears = []
    for bilinear in structure.bilinears:
        other = bilinear.other_projector
        if other is not None:
            if (other if bilinear.rank % 2 == 0 else other.opposite) != bilinear.projector:
                return None
            bilinear = dataclasses.replace(bilinear, other_projector=None)
        bilinears.append(bilinear)
    return dataclasses.replace(structure, bilinears=tuple(bilinears))


def _dropped_by_chirality(slots):
    """The structures that NDR drops and BMHV keeps (no parity filter)."""
    options = dict(epsilon_policy=EpsilonPolicy.NEVER)
    ndr = set(lorentz_structures(slots, **options))
    return [
        s for s in lorentz_structures(slots, scheme=Scheme.BMHV_4D, **options)
        if ndr_image(s) not in ndr
    ]


def _without_bianchi_filter(slots, **options):
    with mock.patch.object(lorentz_structures_module, "_violates_bianchi", lambda *args: False):
        return lorentz_structures(slots, **options)


def _eta_for(d):
    """A sign eta for which the 4D rule P_X^T C = C P_X holds (d = 0 mod 4)."""
    return -1


def _is_bar_only(structure):
    return all(b.kind is PairingKind.BAR for b in structure.bilinears)


def _structures_for(d, structures):
    """The structures that make sense with the gamma matrices of d
    dimensions: the rule P_X^T C = C P_X of the charge-conjugated pairings
    holds for d = 0 mod 4 only, so that in d = 6 only the psibar psi
    pairings are evaluated."""
    if d % 4 == 0:
        return list(structures)
    return [s for s in structures if _is_bar_only(s)]


def _has_middle_rank(d, structure):
    """A bilinear with a gamma^(d/2), which is self-dual or anti-self-dual
    next to a projector: the contraction of two of them with opposite
    dualities vanishes (the 4D relation sigma P_L x sigma P_R = 0)."""
    return any(2 * b.rank == d for b in structure.bilinears)


DIMENSIONS = (4, 6, 8)


@pytest.mark.parametrize("kinds, distribution", content_cases(
    4, 6, select=lambda kinds, d: not has_gauge_field(kinds)))
class TestDimensionIndependence:
    def test_dropped_structures_vanish(self, kinds, distribution):
        """NDR's chirality rules and the Bianchi rule only drop structures
        that vanish, with an anticommuting chirality matrix in d = 4, 6, 8."""
        slots = slot_list(kinds, distribution)
        dropped = _dropped_by_chirality(slots)
        kept = set(lorentz_structures(slots, epsilon_policy=EpsilonPolicy.NEVER))
        bianchi = [
            s for s in _without_bianchi_filter(slots, epsilon_policy=EpsilonPolicy.NEVER)
            if s not in kept
        ]
        if not dropped and not bianchi:
            pytest.skip("nothing is dropped")
        for d in DIMENSIONS:
            space_ = space(d)
            tensors = space_.random_tensors(slots, seed=d, samples=3)
            scale = max(
                (np.abs(space_.evaluate(s, tensors)).max()
                 for s in itertools.islice(_structures_for(d, kept), 5)),
                default=1.0,
            ) or 1.0
            for structure in _structures_for(d, dropped + bianchi):
                value = np.abs(space_.evaluate(structure, tensors)).max()
                assert value < 1e-9 * max(scale, 1), (d, str(structure))

    def test_kept_structures_do_not_vanish(self, kinds, distribution):
        """Every structure is non-zero in d = 4 or in d = 8, and in each
        dimension the only ones that vanish have a gamma^(d/2) (they are
        evanescent, or vanish, by the duality of the middle rank)."""
        slots = slot_list(kinds, distribution)
        structures = lorentz_structures(slots, epsilon_policy=EpsilonPolicy.NEVER)
        if not structures:
            pytest.skip("no structures")
        alive = set()
        for d in DIMENSIONS:
            space_ = space(d)
            tensors = space_.random_tensors(slots, seed=d, samples=2)
            for structure in _structures_for(d, structures):
                if np.abs(space_.evaluate(structure, tensors)).max() > 1e-9:
                    alive.add(structure)
                else:
                    assert _has_middle_rank(d, structure), (d, str(structure))
        assert alive == set(structures)

    def test_independent_in_eight_dimensions(self, kinds, distribution):
        """In d = 8 the structures of one fermion pairing that do not
        vanish there are independent (for generic tensors: without the
        cyclic Bianchi identity, which is a relation in every d), while in
        d = 4 their rank is the v1 count."""
        slots = slot_list(kinds, distribution)
        structures = lorentz_structures(slots, epsilon_policy=EpsilonPolicy.NEVER)
        if not structures:
            pytest.skip("no structures")
        by_pairing = {}
        for structure in structures:
            by_pairing.setdefault(_pairing(structure), []).append(structure)
        space_ = space(8)
        tensors = space_.random_tensors(slots, seed=3, samples=2, bianchi=False)
        for group in by_pairing.values():
            vanishing = [
                s for s in group if np.abs(space_.evaluate(s, tensors)).max() < 1e-9
            ]
            assert all(_has_middle_rank(8, s) for s in vanishing)
            assert space_.rank(group, bianchi=False) == len(group) - len(vanishing)
        assert space_.rank(structures) >= rank_4d(structures)

    def test_agrees_with_the_4d_oracle(self, kinds, distribution):
        """The d-dimensional evaluator at d = 4 and `test/lorentz4d.py`
        (independent implementations) give the same rank."""
        slots = slot_list(kinds, distribution)
        structures = lorentz_structures(slots, epsilon_policy=EpsilonPolicy.EVERYWHERE)
        assert space(4).rank(structures) == rank_4d(structures)


class TestOptions:
    def test_max_epsilons(self):
        slots = slot_list(("X", "X"), (0, 0))
        assert len(lorentz_structures(slots, max_epsilons=1)) == 2  # F F and F F~
        assert len(lorentz_structures(slots, max_epsilons=0)) == 1
        for bad in (2, -1, 3):
            with pytest.raises(ValueError):
                lorentz_structures(slots, max_epsilons=bad)

    def test_policies_by_value(self):
        slots = slot_list(("X", "X"), (0, 0))
        for policy in EpsilonPolicy:
            assert lorentz_structures(slots, epsilon_policy=policy.value) == lorentz_structures(
                slots, epsilon_policy=policy)
        with pytest.raises(ValueError):
            lorentz_structures(slots, epsilon_policy="sometimes")

    def test_matchmaker_policy(self):
        """With MATCHMAKER a Levi-Civita tensor shares at most two indices
        with a bilinear."""
        slots = slot_list(("X", "L", "L*"), (0, 0, 1))
        everywhere = lorentz_structures(slots, epsilon_policy=EpsilonPolicy.EVERYWHERE)
        matchmaker = lorentz_structures(slots, epsilon_policy=EpsilonPolicy.MATCHMAKER)
        assert set(matchmaker) < set(everywhere)

        def shared(structure):
            epsilon = [i for i, g in enumerate(structure.groups) if g.key == ("eps",)]
            bilinears = [i for i, g in enumerate(structure.groups) if g.key[0] == "G"]
            return max(
                (count for (i, j), count in structure.counts
                 if (i in epsilon and j in bilinears) or (j in epsilon and i in bilinears)),
                default=0,
            )

        assert max(shared(s) for s in matchmaker) <= 2
        assert all(shared(s) >= 3 for s in set(everywhere) - set(matchmaker))

    def test_free_index(self):
        """Currents: one uncontracted vector index."""
        slots = slot_list(("S", "S"), (1, 0))
        (current,) = lorentz_structures(slots, free_index=True)
        assert current.has_free_index
        assert lorentz_structures(slots) == []  # an odd number of indices
        assert lorentz_structures(slot_list(("S", "S"), (0, 0)), free_index=True) == []

    def test_no_slots_and_no_structures(self):
        assert len(lorentz_structures(SlotList([]))) == 1  # the identity
        assert lorentz_structures(slot_list(("L",), (0,))) == []  # one fermion
        assert lorentz_structures(slot_list(("V",), (0,))) == []
        assert lorentz_structures(slot_list(("L", "L", "L"), (0, 0, 0))) == []

    def test_field_strength_identities(self):
        """F^mu_mu = 0, D_mu D_nu F^{mu nu} is dropped (a commutator, of
        another field content) and D^mu F_{mu nu} is kept (no EOM)."""
        assert lorentz_structures(slot_list(("X",), (0,))) == []
        assert lorentz_structures(slot_list(("X",), (2,))) == []
        assert len(lorentz_structures(slot_list(("X", "V"), (1, 0)))) == 1
        # (D F)(D F): D^mu F_{mu nu} D_rho F^{rho nu} and D_rho F_{mu nu} D^rho F^{mu nu}, ...
        both = lorentz_structures(slot_list(("X", "X"), (1, 1)), epsilon_policy=EpsilonPolicy.NEVER)
        assert len(both) >= 2
