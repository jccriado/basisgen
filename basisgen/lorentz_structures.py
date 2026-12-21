"""Lorentz structures of explicit operators in d dimensions.

For a slot list, a Lorentz structure is
- a pairing of the fermion slots into bilinears `Gamma^(k) P_X` (see
  `clifford`), and
- a full contraction, with metrics, of the vector indices of the slots
  (vector fields, field strengths, symmetrized derivatives), of the
  bilinears and of at most one Levi-Civita tensor.

A formal gauge field A_mu (BMHV counterterms) with n derivatives, the
covariant jet D_(mu_1 ... D_mu_n A_nu), is one totally symmetric group of
n + 1 indices: label 0 is the field's own index, labels 1..n the
derivatives.

Only dimension-independent identities are used to discard structures:
(anti)symmetry of index groups and the Bianchi identity in the form
`D_[mu F_nu rho] = 0`. Fierz, Schouten and Gamma^(k > 4) = 0 are not used,
so evanescent structures are kept.
"""

import dataclasses
import enum
import functools
import itertools

from basisgen.clifford import (
    Bilinear,
    PairingKind,
    allowed_projectors,
    other_projectors,
    pairing_kind,
    spinor_pairings,
    transposed_projectors,
)
from basisgen.explicit import Scheme
from basisgen.index_contractions import (
    IndexGroup,
    canonicalize,
    contraction_counts,
    sorted_matching,
)


class EpsilonPolicy(enum.Enum):
    r"""Where Levi-Civita tensors may appear (the option `epsilon_policy`
    of the bases, which also takes the names in lower case:
    `"bosonic_only"`, `"everywhere"`, `"matchmaker"`, `"never"`).

    - BOSONIC_ONLY: only in operators without fermions.
    - EVERYWHERE: in any operator.
    - MATCHMAKER: in any operator, but a Levi-Civita tensor may share at most
      two indices with each bilinear. Sharing three or four indices with a
      $\Gamma^{(k)}$ amounts, in 4D, to a $\gamma_5$ insertion, which the
      chiral projectors already provide. The structures include those of
      MatchmakerEFT's SMEFT Green's basis (e.g. $E_{uH}$,
      $\sigma^{\mu\nu} \cdots \epsilon_{\mu\nu\rho\sigma}$), and more
      Levi-Civita structures, which are independent in $d$ dimensions and so
      belong in the Green's basis (111 in the $d = 6$ SMEFT with 3 flavors,
      $B$-conserving): any $\epsilon$ in a four-fermion operator; in
      $\psi \bar\psi X D$, the $\epsilon$ sharing exactly one index with $X$
      while the derivative acts on a fermion; $\epsilon X_1 X_2 X_2$ with two
      different gauge groups ($BGG$, $BWW$). A consumer that wants
      MatchmakerEFT's set exactly filters them out.
    - NEVER.
    """

    BOSONIC_ONLY = "bosonic_only"
    EVERYWHERE = "everywhere"
    MATCHMAKER = "matchmaker"
    NEVER = "never"

    @staticmethod
    def of(value):
        """@private The policy that `value` names: a member, or its name
        (`"matchmaker"`, ...)."""
        if isinstance(value, EpsilonPolicy):
            return value
        if isinstance(value, str):
            for member in EpsilonPolicy:
                if member.value == value.strip().lower():
                    return member
        raise ValueError(
            "unknown epsilon_policy {!r}: use {}".format(
                value, ", ".join(repr(member.value) for member in EpsilonPolicy)
            )
        )


DEFAULT_MAX_GAMMA_RANK = 4

EPSILON_KEY = ("eps",)
FREE_KEY = ("free",)


def field_indices_key(position):
    """Key of the indices of the field itself (vector or field strength)."""
    return ("F", position)


def derivatives_key(position):
    return ("D", position)


def gauge_field_key(position):
    """Key of the symmetric group of a gauge field and its derivatives."""
    return ("A", position)


def slot_axes(slot):
    """(field index axes, derivative axes) of a slot, as (key, label)."""
    if slot.lorentz.is_gauge_field:
        key = gauge_field_key(slot.position)
        return [(key, 0)], [(key, a) for a in range(1, slot.n_derivatives + 1)]
    return (
        [(field_indices_key(slot.position), a) for a in range(slot.lorentz.n_indices)],
        [(derivatives_key(slot.position), a) for a in range(slot.n_derivatives)],
    )


def bilinear_key(index):
    return ("G", index)


def slot_index_groups(slot_list):
    groups = []
    for slot in slot_list:
        if slot.lorentz.is_gauge_field:
            groups.append(
                IndexGroup(gauge_field_key(slot.position), slot.n_derivatives + 1, False)
            )
            continue
        if slot.lorentz.n_indices:
            groups.append(
                IndexGroup(
                    field_indices_key(slot.position),
                    slot.lorentz.n_indices,
                    slot.lorentz.is_field_strength,
                )
            )
        if slot.n_derivatives:
            groups.append(
                IndexGroup(derivatives_key(slot.position), slot.n_derivatives, False)
            )
    return groups


@functools.lru_cache(maxsize=4096)
def structure_groups(slot_list, bilinears, n_epsilons, free_index=False):
    """Index groups: slots (in order), bilinears (a tuple), Levi-Civita
    tensors and, optionally, one free vector index. Memoized: the
    divergences and relabelings of the structures ask for the same ones
    many times."""
    return tuple(
        slot_index_groups(slot_list)
        + [
            IndexGroup(bilinear_key(index), bilinear.rank, True)
            for index, bilinear in enumerate(bilinears)
            if bilinear.rank
        ]
        + [IndexGroup(EPSILON_KEY, 4, True)] * n_epsilons
        + [IndexGroup(FREE_KEY, 1, False)] * free_index
    )


@dataclasses.dataclass(frozen=True)
class LorentzStructure:
    """A canonical Lorentz structure for the slots of `slot_list`.

    `counts` holds the contraction counts between the index `groups` (see
    `index_contractions`); the structure is the product of the bilinears,
    in the order of `bilinears`, times the bosonic factors.
    """

    slot_list: object = dataclasses.field(compare=False, repr=False)
    bilinears: tuple
    groups: tuple
    counts: tuple  # sorted ((i, j), count) pairs

    @property
    def n_epsilons(self):
        return sum(group.key == EPSILON_KEY for group in self.groups)

    @property
    def has_free_index(self):
        return any(group.key == FREE_KEY for group in self.groups)

    @property
    def counts_dict(self):
        return dict(self.counts)

    def matching(self):
        return list(sorted_matching(self.counts))

    def __hash__(self):
        # structures are keys of every relation: hash them once
        try:
            return self._hash
        except AttributeError:
            value = hash((self.bilinears, self.groups, self.counts))
            object.__setattr__(self, "_hash", value)
            return value

    def relabel(self, permutation, scheme=Scheme.NDR_4D, slot_list=None):
        """Rename slot positions p -> permutation[p] (identical fields only).

        `slot_list` is the slot list after renaming (by default, the same:
        slots with the same field and number of derivatives are permuted).
        Returns (sign, structure) with `structure` canonical, such that this
        structure with renamed slots equals `sign * structure`. The sign
        comes from swapping the two fields of a C pairing:
        psi_a^T C Gamma P_X psi_b = -s_k psi_b^T C Gamma P_X' psi_a, with
        (C Gamma^(k))^T = s_k C Gamma^(k) and X' = X (-X) for k even (odd)
        in NDR; in BMHV, X' is the projector of the chiral field psi_a.
        """
        if slot_list is None:
            slot_list = self.slot_list
        sign = 1
        renamed = []
        for bilinear in self.bilinears:
            left, right = permutation[bilinear.left], permutation[bilinear.right]
            projector, other = bilinear.projector, bilinear.other_projector
            if bilinear.kind != PairingKind.BAR and left > right:
                left, right = right, left
                sign *= -scheme.c_transpose_sign(bilinear.rank)
                near, far = (left, right) if bilinear.kind == PairingKind.CBAR else (right, left)
                projector, other = transposed_projectors(
                    bilinear, bilinear.kind,
                    slot_list[near].lorentz.chirality, slot_list[far].lorentz.chirality,
                    scheme,
                )
            renamed.append(
                Bilinear(left, right, bilinear.kind, bilinear.rank, projector, other)
            )

        order = sorted(
            range(len(renamed)), key=lambda i: (renamed[i].left, renamed[i].right)
        )
        new_index = {old: new for new, old in enumerate(order)}
        bilinears = tuple(renamed[i] for i in order)

        groups = structure_groups(
            slot_list, bilinears, self.n_epsilons, self.has_free_index
        )
        position_of = {group.key: index for index, group in enumerate(groups)}

        def rename(key):
            if key[0] in ("F", "D", "A"):
                return (key[0], permutation[key[1]])
            if key[0] == "G":
                return bilinear_key(new_index[key[1]])
            return key

        matching = [
            tuple(
                (position_of[rename(self.groups[group].key)], index)
                for group, index in pair
            )
            for pair in self.matching()
        ]
        counts, matching_sign = canonicalize(groups, matching)
        if matching_sign == 0:
            raise ValueError("relabelling produced a vanishing structure")

        structure = LorentzStructure(
            slot_list=slot_list,
            bilinears=bilinears,
            groups=groups,
            counts=tuple(sorted(counts.items())),
        )
        return sign * matching_sign, structure

    def bianchi_relations(self):
        """Cyclic Bianchi identities D_rho F_mu nu + D_mu F_nu rho +
        D_nu F_rho mu = 0, one per differentiated field strength, as lists
        [(sign, structure)] (modulo other field contents, like everything
        involving the symmetrized derivatives)."""
        position_of = {group.key: index for index, group in enumerate(self.groups)}
        matching = self.matching()
        out = []
        for slot in self.slot_list:
            if not (slot.lorentz.is_field_strength and slot.n_derivatives):
                continue
            d = (position_of[derivatives_key(slot.position)], 0)
            f0 = (position_of[field_indices_key(slot.position)], 0)
            f1 = (f0[0], 1)
            relation = {}
            for cycle in ({}, {d: f1, f0: d, f1: f0}, {d: f0, f0: f1, f1: d}):
                term = [tuple(cycle.get(end, end) for end in pair) for pair in matching]
                counts, sign = canonicalize(self.groups, term)
                if sign == 0 or _violates_bianchi(self.groups, counts):
                    continue
                structure = dataclasses.replace(
                    self, counts=tuple(sorted(counts.items()))
                )
                relation[structure] = relation.get(structure, 0) + sign
            relation = [(sign, st) for st, sign in relation.items() if sign]
            if relation:
                out.append(relation)
        return out

    def divergence(self, differentiated_slot_list):
        """D_mu of this structure, whose free index is mu, by Leibniz' rule.

        `differentiated_slot_list(position)` is the slot list with one more
        derivative at `position`. Returns [(sign, structure)], omitting terms
        that vanish by symmetry or by the Bianchi identity (and commutators
        of derivatives, which belong to other field contents).
        """
        free = next(i for i, group in enumerate(self.groups) if group.key == FREE_KEY)
        matching = self.matching()
        (partner,) = [
            pair[1] if pair[0][0] == free else pair[0]
            for pair in matching
            if free in (pair[0][0], pair[1][0])
        ]
        others = [pair for pair in matching if free not in (pair[0][0], pair[1][0])]

        out = []
        for slot in self.slot_list:
            slot_list = differentiated_slot_list(slot.position)
            groups = structure_groups(slot_list, self.bilinears, self.n_epsilons)
            position_of = {group.key: index for index, group in enumerate(groups)}
            # the new derivative index
            if slot.lorentz.is_gauge_field:
                new_index = (
                    position_of[gauge_field_key(slot.position)],
                    slot.n_derivatives + 1,
                )
            else:
                new_index = (
                    position_of[derivatives_key(slot.position)],
                    slot.n_derivatives,
                )
            new_matching = [
                tuple(
                    (position_of[self.groups[group].key], index)
                    for group, index in pair
                )
                for pair in others
            ]
            new_matching.append(
                ((position_of[self.groups[partner[0]].key], partner[1]), new_index)
            )
            counts, sign = canonicalize(groups, new_matching)
            if sign == 0 or _violates_bianchi(groups, counts):
                continue
            out.append(
                (
                    sign,
                    LorentzStructure(
                        slot_list=slot_list,
                        bilinears=self.bilinears,
                        groups=groups,
                        counts=tuple(sorted(counts.items())),
                    ),
                )
            )
        return out

    def __str__(self):
        from basisgen.printers import TextPrinter, lorentz_expression

        return lorentz_expression(self, TextPrinter())

    __repr__ = __str__


def _violates_bianchi(groups, counts):
    """Whether D_[mu F_nu rho] appears: drop such structures (they vanish).

    This happens when the two indices of a field strength and one of the
    derivatives acting on it are contracted with the same antisymmetric
    group (a Levi-Civita tensor or a Gamma^(k >= 3)).
    """
    position_of = {group.key: index for index, group in enumerate(groups)}

    def count(i, j):
        return counts.get((min(i, j), max(i, j)), 0)

    for group in groups:
        if group.key[0] != "F":
            continue
        f = position_of[group.key]
        d = position_of.get(derivatives_key(group.key[1]))
        if d is None:
            continue
        for g, other in enumerate(groups):
            if g != f and other.antisymmetric and other.size >= 3:
                if count(f, g) == 2 and count(d, g) >= 1:
                    return True
    return False


def _epsilon_in_bilinear(groups, counts):
    """Whether a Levi-Civita tensor shares three or more indices with one
    bilinear."""
    for e, group in enumerate(groups):
        if group.key != EPSILON_KEY:
            continue
        for g, other in enumerate(groups):
            if other.key[0] == "G":
                if counts.get((min(e, g), max(e, g)), 0) >= 3:
                    return True
    return False


def _epsilon_counts(slot_list, epsilon_policy, max_epsilons):
    if max_epsilons not in (0, 1):
        raise ValueError("max_epsilons must be 0 or 1")
    has_fermions = bool(slot_list.fermion_positions)
    allowed = {
        EpsilonPolicy.NEVER: False,
        EpsilonPolicy.EVERYWHERE: True,
        EpsilonPolicy.MATCHMAKER: True,
        EpsilonPolicy.BOSONIC_ONLY: not has_fermions,
    }[EpsilonPolicy(epsilon_policy)]
    return range(max_epsilons + 1) if allowed else range(1)


def _bilinear_choices(slot_list, pairing, scheme, max_gamma_rank):
    """All lists of `Bilinear`s for a fermion pairing."""
    per_pair = []
    for left, right in pairing:
        kind = pairing_kind(left, right)
        chiralities = (left.lorentz.chirality, right.lorentz.chirality)
        options = [
            Bilinear(left.position, right.position, kind, rank, projector, other)
            for rank in range(max_gamma_rank + 1)
            for projector in allowed_projectors(kind, *chiralities, rank, scheme)
            for other in other_projectors(kind, *chiralities, rank, scheme)
        ]
        per_pair.append(options)
    return itertools.product(*per_pair)


def lorentz_structures(
    slot_list,
    scheme=Scheme.NDR_4D,
    epsilon_policy=EpsilonPolicy.BOSONIC_ONLY,
    max_epsilons=1,
    max_gamma_rank=DEFAULT_MAX_GAMMA_RANK,
    free_index=False,
):
    """All Lorentz structures for the slots of `slot_list`.

    `max_gamma_rank` bounds k in Gamma^(k): contractions between bilinears
    (e.g. Gamma^(k) x Gamma_(k) in four-fermion operators) are otherwise
    unbounded in d dimensions. With `free_index`, the structures have one
    uncontracted vector index (for currents J^mu).
    """
    fermions = [slot_list[position] for position in slot_list.fermion_positions]
    out = []

    for pairing in spinor_pairings(fermions):
        pairing = sorted(pairing, key=lambda pair: (pair[0].position, pair[1].position))
        for bilinears in _bilinear_choices(
            slot_list, pairing, scheme, max_gamma_rank
        ):
            for n_epsilons in _epsilon_counts(
                slot_list, epsilon_policy, max_epsilons
            ):
                groups = structure_groups(
                    slot_list, tuple(bilinears), n_epsilons, free_index
                )
                for counts in contraction_counts(groups):
                    if _violates_bianchi(groups, counts):
                        continue
                    if (
                        EpsilonPolicy(epsilon_policy) == EpsilonPolicy.MATCHMAKER
                        and _epsilon_in_bilinear(groups, counts)
                    ):
                        continue
                    out.append(
                        LorentzStructure(
                            slot_list=slot_list,
                            bilinears=tuple(bilinears),
                            groups=groups,
                            counts=tuple(sorted(counts.items())),
                        )
                    )

    return out
