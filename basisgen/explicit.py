"""Data model for explicit operators.

A *slot list* is one term of a field content with its derivatives
distributed: an ordered list of field occurrences (slots), each with a
number of derivatives and a free flavor index. Slots are always treated as
distinguishable; the statistics of identical fields is imposed afterwards.
"""

from __future__ import annotations

import dataclasses
import enum
import itertools
import numbers

from basisgen.partitions import partitions, sorted_partitions
from basisgen.statistics import Statistics

FLAVOR_INDEX_NAMES = "prstuvwxyz"


def flavor_index_name(position):
    letters = len(FLAVOR_INDEX_NAMES)
    if position < letters:
        return FLAVOR_INDEX_NAMES[position]
    return "{}{}".format(
        FLAVOR_INDEX_NAMES[position % letters], position // letters
    )


@dataclasses.dataclass(frozen=True)
class Slot:
    """One occurrence of a field, with `n_derivatives` (symmetrized) D's."""

    field: object
    n_derivatives: int
    position: int

    @property
    def flavor_index(self):
        return flavor_index_name(self.position)

    @property
    def lorentz(self):
        return self.field.lorentz

    @property
    def is_conjugate(self):
        return self.field.is_conjugate

    @property
    def is_fermion(self):
        return self.field.statistics == Statistics.FERMION

    @property
    def dimension(self):
        return self.field.dimension + self.n_derivatives

    def __str__(self):
        derivatives = {0: "", 1: "D "}.get(
            self.n_derivatives, "D^{} ".format(self.n_derivatives)
        )
        return "{}{}[{}]".format(derivatives, self.field.header_name, self.flavor_index)

    __repr__ = __str__


class SlotList(tuple):
    """Ordered tuple of `Slot`s, with positions 0, 1, 2, ..."""

    def __new__(cls, fields_and_derivatives):
        return super().__new__(
            cls,
            (
                Slot(field, n_derivatives, position)
                for position, (field, n_derivatives) in enumerate(
                    fields_and_derivatives
                )
            ),
        )

    def __getnewargs__(self):
        # For pickle and copy, which would pass the slots to `__new__`.
        return ([(slot.field, slot.n_derivatives) for slot in self],)

    def __str__(self):
        return " ".join(map(str, self))

    __repr__ = __str__

    @property
    def n_derivatives(self):
        return sum(slot.n_derivatives for slot in self)

    @property
    def dimension(self):
        return sum(slot.dimension for slot in self)

    @property
    def fermion_positions(self):
        return [slot.position for slot in self if slot.is_fermion]

    def identical_slot_groups(self):
        """Lists of positions of slots with the same field and derivatives."""
        groups = {}
        for slot in self:
            groups.setdefault((slot.field, slot.n_derivatives), []).append(
                slot.position
            )
        return [positions for positions in groups.values() if len(positions) > 1]


def slot_lists(operator, n_derivatives):
    """Slot lists of a field content (`FieldContent`) with `n_derivatives` D's.

    Derivatives are distributed over the different fields in all possible
    ways, and over repeated fields as multisets (sorted partitions): since
    flavor indices are free, distributions related by a permutation of
    identical fields give the same operators.
    """
    fields = list(operator.content)
    exponents = [operator.content[field] for field in fields]
    out = []

    for per_field in partitions(n_derivatives, len(fields)):
        distributions = (
            sorted(sorted_partitions(total, exponent))
            for total, exponent in zip(per_field, exponents)
        )
        for choice in itertools.product(*distributions):
            out.append(
                SlotList(
                    (field, derivatives)
                    for field, field_derivatives in zip(fields, choice)
                    for derivatives in field_derivatives
                )
            )

    return out


class Gamma5Scheme(enum.Enum):
    r"""The treatment of $\gamma_5$ in $d$ dimensions.

    - NDR: anticommuting $\gamma_5$. The chiral projectors then filter the
      bilinears ($P_R \Gamma^{(k)} P_L = 0$ for even $k$, ...).
    - BMHV: $\gamma_5$ anticommutes only with the 4D gamma matrices, so there
      is no such filter (experimental).
    """

    NDR = "NDR"
    BMHV = "BMHV"


@dataclasses.dataclass(frozen=True)
class Scheme:
    r"""Scheme choices for the Lorentz part of operators in $d$ dimensions.

    - `gamma5`: `"NDR"` (anticommuting $\gamma_5$: the chiral projectors
      filter the bilinears, $P_R \Gamma^{(k)} P_L = 0$ for even $k$, ...) or
      `"BMHV"` ($\gamma_5$ anticommutes only with the 4D gamma matrices, so
      there is no such filter; experimental).
    - `eta`, `epsilon`: signs in $C \gamma^\mu C^{-1} = \eta\, (\gamma^\mu)^T$
      and $C^T = \epsilon\, C$. The 4D values are $\eta = \epsilon = -1$.

    `Scheme()` is NDR with the 4D signs, and `Scheme("BMHV")` BMHV with
    them. Where a scheme is asked for, the name of its `gamma5` alone
    (`"NDR"`, `"BMHV"`) stands for the scheme with the 4D signs.
    """

    gamma5: Gamma5Scheme = Gamma5Scheme.NDR
    eta: int = -1
    epsilon: int = -1

    def __post_init__(self):
        if not isinstance(self.gamma5, Gamma5Scheme):
            object.__setattr__(self, "gamma5", _gamma5_scheme(self.gamma5))
        for name in ("eta", "epsilon"):
            value = getattr(self, name)
            if (
                isinstance(value, bool) or not isinstance(value, numbers.Integral)
                or value not in (1, -1)
            ):
                raise ValueError(
                    "eta and epsilon must be +1 or -1: {} is {!r}".format(name, value)
                )

    @staticmethod
    def of(scheme) -> Scheme:
        """@private The `Scheme` that `scheme` stands for: a `Scheme`, or
        the name of its `gamma5` (with the 4D signs)."""
        if isinstance(scheme, Scheme):
            return scheme
        return Scheme(gamma5=scheme)

    def c_transpose_sign(self, rank) -> int:
        r"""Sign $s$ in $(C\, \Gamma^{(r)})^T = s\, C\, \Gamma^{(r)}$, with $r$
        the `rank`."""
        return self.epsilon * self.eta**rank * (-1) ** (rank * (rank - 1) // 2)


def _gamma5_scheme(value):
    if isinstance(value, str):
        for member in Gamma5Scheme:
            if member.value.lower() == value.strip().lower():
                return member
    raise ValueError(
        "unknown gamma5 scheme {!r}: use 'NDR' or 'BMHV'".format(value)
    )


Scheme.NDR_4D = Scheme()
Scheme.BMHV_4D = Scheme(gamma5=Gamma5Scheme.BMHV)
