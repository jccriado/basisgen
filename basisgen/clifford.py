"""Spinor bilinears: pairings of fermion slots and their gamma structures.

Each pair of fermion slots (a, b) forms one bilinear, written as

- `BAR`:  psibar_a [P_Y] Gamma^(k) P_X psi_b      (a conjugate, b not)
- `C`:    psi_a^T C [P_Y] Gamma^(k) P_X psi_b     (neither conjugate, a < b)
- `CBAR`: psibar_a P_X Gamma^(k) [P_Y] C psibar_b^T  (both conjugate, a < b)

`P_X` is next to one field of the pair (the near one: b, or a in `CBAR`).
`P_Y` (`Bilinear.other_projector`), next to the other field (the far one),
is written only where it is not fixed by the rest: in BMHV, for k > 0 and
a far field that is a Dirac field. (In NDR it moves through Gamma^(k) onto
P_X; for a chiral far field it is the field's own projector.)

where `Gamma^(k)` is the antisymmetrized product of k gamma matrices. The
opposite ordering of a `C`/`CBAR` pair is not generated: it is related by
`(C Gamma^(k))^T = Scheme.c_transpose_sign(k) C Gamma^(k)`.

Chirality rules use `P_X^T C = C P_X` and, in NDR, the anticommuting gamma5.
A field with chirality L satisfies `P_L psi = psi`, `psibar P_R = psibar`.
"""

import dataclasses
import enum

from basisgen.explicit import Gamma5Scheme
from basisgen.lorentz import Chirality

CHIRAL = (Chirality.L, Chirality.R)


class PairingKind(enum.Enum):
    BAR = "bar"
    C = "C"
    CBAR = "Cbar"


@dataclasses.dataclass(frozen=True)
class Bilinear:
    left: int  # position of the left slot
    right: int  # position of the right slot
    kind: PairingKind
    rank: int  # number of antisymmetrized gamma matrices
    projector: Chirality  # X in P_X
    other_projector: Chirality = None  # Y in P_Y, if written

    @property
    def near(self):
        """Position of the field next to P_X."""
        return self.left if self.kind == PairingKind.CBAR else self.right

    @property
    def far(self):
        return self.right if self.kind == PairingKind.CBAR else self.left


def pairing_kind(left_slot, right_slot):
    if left_slot.is_conjugate and not right_slot.is_conjugate:
        return PairingKind.BAR
    if not left_slot.is_conjugate and not right_slot.is_conjugate:
        return PairingKind.C
    if left_slot.is_conjugate and right_slot.is_conjugate:
        return PairingKind.CBAR
    return None


def ordered_pair(slot_a, slot_b):
    """The two slots in the order used to write their bilinear."""
    if slot_a.is_conjugate != slot_b.is_conjugate:
        return (slot_a, slot_b) if slot_a.is_conjugate else (slot_b, slot_a)
    return (slot_a, slot_b) if slot_a.position < slot_b.position else (slot_b, slot_a)


def spinor_pairings(slots):
    """All perfect matchings of `slots` into ordered pairs (left, right)."""
    if not slots:
        yield []
        return
    if len(slots) % 2:
        return

    first, rest = slots[0], slots[1:]
    for index, partner in enumerate(rest):
        remaining = rest[:index] + rest[index + 1:]
        for pairing in spinor_pairings(remaining):
            yield [ordered_pair(first, partner)] + pairing


def _projections(chirality):
    """Chiralities X such that `P_X psi` can be nonzero for this field."""
    return CHIRAL if chirality == Chirality.DIRAC else (chirality,)


def chiral_projector(kind, left_chirality, right_chirality):
    """The projector of a bilinear of the given kind fixed by the chiral
    field next to it (`P_L psi = psi`, `psibar P_R = psibar` for psi
    left-handed), or None if that field is a Dirac field. In BMHV, where
    projectors cannot be moved through gamma matrices, this is the
    projector of a bilinear of chiral fields after a transposition or a
    conjugation."""
    if kind == PairingKind.CBAR:
        return left_chirality.opposite if left_chirality in CHIRAL else None
    return right_chirality if right_chirality in CHIRAL else None


def other_projectors(kind, left_chirality, right_chirality, rank, scheme):
    """The choices of P_Y: [None] (not written), or both projectors for a
    Dirac far field in BMHV (k > 0), where P_Y Gamma^(k) P_X has two
    independent parts: Gamma^(k) with an even and with an odd number of
    four-dimensional indices."""
    far = right_chirality if kind == PairingKind.CBAR else left_chirality
    if scheme.gamma5 == Gamma5Scheme.BMHV and rank > 0 and far == Chirality.DIRAC:
        return list(CHIRAL)
    return [None]


def transposed_projectors(bilinear, kind, near_chirality, far_chirality, scheme):
    """(P_X, P_Y) of a `C` or `CBAR` bilinear (of the given kind, the
    bilinear's or its conjugate's) after exchanging its two fields, whose
    chiralities, near and far after the exchange, are given:
    psi_a^T C P_Y Gamma P_X psi_b = -s_k psi_b^T C P_X Gamma P_Y psi_a."""
    bmhv = scheme.gamma5 == Gamma5Scheme.BMHV and bilinear.rank > 0
    if not bmhv:
        projector = bilinear.projector
        if bilinear.rank % 2:  # through Gamma^(k), with the anticommuting gamma5
            projector = projector.opposite
        return projector, None
    projector = bilinear.other_projector
    if near_chirality in CHIRAL:
        projector = near_chirality.opposite if kind == PairingKind.CBAR else near_chirality
    other = bilinear.projector if far_chirality == Chirality.DIRAC else None
    return projector, other


def _parity_partner(chirality, rank):
    """X with `P_chirality Gamma^(rank) P_X` possibly nonzero (NDR)."""
    return chirality if rank % 2 == 0 else chirality.opposite


def allowed_projectors(kind, left_chirality, right_chirality, rank, scheme):
    """Chiralities X allowed in the bilinear of the given kind and rank.

    `left_chirality`, `right_chirality` are those of the (unconjugated)
    fields in the left and right slots.
    """
    if kind == PairingKind.CBAR:
        # psibar_a P_X: X is fixed by field a; parity links it to field b
        candidates = _projections(left_chirality.opposite)
        other = right_chirality.opposite
    else:
        # P_X psi_b: X fixed by field b; parity links it to field a
        candidates = _projections(right_chirality)
        other = (
            left_chirality.opposite if kind == PairingKind.BAR else left_chirality
        )

    if other == Chirality.DIRAC:
        return list(candidates)

    if scheme.gamma5 == Gamma5Scheme.BMHV and rank > 0:
        return list(candidates)

    # NDR: P_Y Gamma^(k) P_X = Gamma^(k) P_Y' P_X, Y' = Y (k even), Y' = -Y (k odd)
    return [x for x in candidates if x == _parity_partner(other, rank)]
