from __future__ import annotations

import collections.abc
import copy
import functools
import itertools
import math
import numbers
import os
import sys
import warnings
from collections import Counter
from collections.abc import Iterator
from fractions import Fraction
from operator import mul
from typing import TYPE_CHECKING

from basisgen import flavor_counting
from basisgen.algebras import SemisimpleAlgebra
from basisgen.lorentz import (
    L_tensor,
    LorentzType,
    R_tensor,
    field_strength_type,
    gauge_field_type,
    lorentz_algebra,
    vector,
)
from basisgen.partitions import partitions, sorted_partitions
from basisgen.representations import Irrep, IrrepCounter
from basisgen.statistics import Statistics
from basisgen.weights import Weight

if TYPE_CHECKING:
    from basisgen.explicit_basis import ExplicitBasis
    from basisgen.four_dimensions import FourDimensionalBasis
    from basisgen.matching import MatchingProblem


def _is_spinor(lorentz_irrep, lorentz):
    if lorentz is not None:
        return lorentz.is_spinor
    return lorentz_irrep is not None and sum(lorentz_irrep.highest_weight) % 2 == 1


def _default_statistics(lorentz_irrep, lorentz):
    if _is_spinor(lorentz_irrep, lorentz):
        return Statistics.FERMION
    return Statistics.BOSON


def _default_dimension(lorentz_irrep, lorentz):
    if _is_spinor(lorentz_irrep, lorentz):
        return Fraction(3, 2)
    if lorentz_irrep in (L_tensor, R_tensor) or (
        lorentz is not None and lorentz.is_field_strength
    ):
        return 2
    return 1


def _exact(number):
    """A float as the exact number that it stands for (`1.1` as 11/10), so
    that sums of dimensions are exact; other numbers as they are."""
    if isinstance(number, float):
        number = Fraction(number).limit_denominator(10**9)
        return int(number) if number.denominator == 1 else number
    return number


def _amount(count, what, classes):
    """'1 operator in 1 class', '2 operators in 3 classes'."""
    return "{} {}{} in {} class{}".format(
        count, what, "" if count == 1 else "s", classes, "" if classes == 1 else "es")


def _max_dimension(value, method, name="max_dimension"):
    """`value` checked as the maximum dimension of `EFT.<method>` (a real
    number), exact (`_exact`)."""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise TypeError(
            "EFT.{}: {} must be a number, not {!r}".format(method, name, value)
        )
    if not math.isfinite(value):
        raise ValueError(
            "EFT.{}: {} must be a finite number, not {}".format(method, name, value)
        )
    return _exact(value)


def _check_bools(method, **options):
    """Raise TypeError unless the `options` of `EFT.<method>` are True or
    False (a string "False" would be true)."""
    for name, value in options.items():
        if not isinstance(value, bool):
            raise TypeError(
                "EFT.{}: {} must be True or False, not {!r}".format(method, name, value)
            )


class _GivenByTheMethod:
    """The default of the options of `green_basis` that the 4D bases fix."""

    def __repr__(self):
        return "<given by the method>"


_GIVEN_BY_THE_METHOD = _GivenByTheMethod()


def _caller_stacklevel():
    """The `stacklevel` (for `warnings.warn` in the calling function) of
    the first frame outside this package: the user's call."""
    package = os.path.dirname(os.path.abspath(__file__)) + os.sep
    frame, level = sys._getframe(1), 1
    while frame.f_back is not None and os.path.abspath(
        frame.f_code.co_filename
    ).startswith(package):
        frame, level = frame.f_back, level + 1
    return level


def _check_name(name, is_conjugate=False):
    if not isinstance(name, str) or not name:
        raise TypeError("the name of a field must be a non-empty string, not {!r}".format(name))
    if any(character.isspace() for character in name) or "#" in name:
        raise ValueError(
            "field name {!r}: names have no spaces and no # (the counting names "
            "the flavors of a field with #)".format(name)
        )
    if name.endswith("*") and not is_conjugate:
        raise ValueError(
            "field name {!r}: names ending in * are those of the conjugate fields: "
            "use the conjugate of field {} (Field.conjugate)".format(name, name[:-1])
        )


def _is_lorentz_irrep(irrep):
    return (
        isinstance(irrep, Irrep)
        and irrep.algebra._to_semisimple() == lorentz_algebra._to_semisimple()
    )


def _nonzero_charges(charges):
    """The charges without the trailing zeros (missing charges are zero)."""
    charges = list(charges)
    while charges and charges[-1] == 0:
        charges.pop()
    return charges


class Field(object):
    r"""A field: its name, Lorentz type, gauge irrep, U(1) charges and
    number of flavors.

    ```python
    H = bg.Field("H", bg.scalar, bg.irrep("SU2", "1"), [1/2])
    l = bg.Field("l", bg.L_spinor, bg.irrep("SU2", "1"), [-1/2], number_of_flavors=3)
    W = bg.Field("W", bg.field_strength, bg.irrep("SU2", "2"))
    ```

    Complex fields enter an `EFT` together with their `conjugate`; real
    ones (real scalars, field strengths, real vectors) alone. Fields
    multiply into field contents, which name classes of operators:
    `H**2 * H.conjugate**2`.

    A `basisgen.vector` is a massive (Proca) vector field $V_\mu$, not a
    gauge field (gauge fields enter through their field strengths): on
    shell, its equations of motion remove $D_\mu V^\mu$ and $D^2 V_\mu$,
    but not $D_{[\mu} V_{\nu]}$.
    """

    def __init__(
        self,
        name,
        lorentz_irrep,
        internal_irrep=None,
        charges=None,
        statistics=None,
        dimension=None,
        *,
        number_of_flavors=1,
        number_of_derivatives=0,
        is_conjugate=False,
        lorentz=None,
    ):
        r"""`name`: a non-empty string without spaces and without `#`, not
        ending in `*` (the names of the conjugates).
        `lorentz_irrep`: the Lorentz type, one of `basisgen.scalar`,
        `basisgen.L_spinor`, `basisgen.R_spinor`, `basisgen.Dirac_spinor`,
        `basisgen.vector` (a massive vector) and `basisgen.field_strength`;
        for the counting (`EFT.invariants`) only, any irrep of the Lorentz
        algebra $\mathfrak{su}(2) \oplus \mathfrak{su}(2)$.
        `internal_irrep`: the irrep of the gauge algebra (`basisgen.irrep`);
        None without one.
        `charges`: one per U(1) factor (missing ones are zero).
        `number_of_flavors` (given by name): every field has a flavor index,
        with this range.
        `statistics` (`"boson"` or `"fermion"`) and `dimension` default to
        those of a canonical field of that spin: boson of dimension 1
        (scalar, vector), fermion of dimension 3/2 (spinor), boson of
        dimension 2 (field strength); explicit operators need these
        statistics. The other arguments are set by BasisGen (in the
        conjugates and derivatives of fields)."""
        if not number_of_derivatives:  # the derivatives are made by BasisGen
            _check_name(name, is_conjugate)
        if not isinstance(lorentz_irrep, LorentzType) and not (
            lorentz_irrep is None and lorentz is not None
        ) and not _is_lorentz_irrep(lorentz_irrep):
            raise TypeError(
                "field {}: the Lorentz type must be one of basisgen.scalar, "
                "basisgen.L_spinor, basisgen.R_spinor, basisgen.Dirac_spinor, "
                "basisgen.vector and basisgen.field_strength (or an irrep of the "
                "Lorentz algebra SU2 x SU2), not {!r}".format(name, lorentz_irrep)
            )
        if internal_irrep is not None and not isinstance(internal_irrep, Irrep):
            raise TypeError(
                "field {}: the gauge irrep must be an irrep (basisgen.irrep) or "
                "None, not {!r}{}".format(
                    name, internal_irrep,
                    " (the charges are the fourth argument)"
                    if isinstance(internal_irrep, (list, tuple)) else "",
                )
            )
        if isinstance(lorentz_irrep, LorentzType):
            if lorentz is not None and lorentz != lorentz_irrep:
                raise ValueError(
                    "field {}: two Lorentz types, {} and {}".format(
                        name, lorentz_irrep, lorentz
                    )
                )
            lorentz, lorentz_irrep = lorentz_irrep, None
        if charges is None:
            charges = []
        if isinstance(charges, (str, bytes)) or not isinstance(charges, (list, tuple)):
            raise TypeError(
                "the charges of field {} must be a list with one number per U(1) "
                "factor, not {!r}".format(name, charges)
            )
        if not all(isinstance(charge, numbers.Real) for charge in charges):
            raise TypeError(
                "the charges of field {} must be numbers: {!r}".format(name, charges)
            )
        charges = list(charges)
        if statistics is None:
            statistics = _default_statistics(lorentz_irrep, lorentz)
        else:
            statistics = Statistics.of(statistics)
        if dimension is None:
            dimension = _default_dimension(lorentz_irrep, lorentz)
        if isinstance(dimension, bool) or not isinstance(dimension, numbers.Real):
            raise TypeError(
                "field {}: the dimension must be a number, not {!r}".format(name, dimension)
            )
        if not math.isfinite(dimension):
            raise ValueError(
                "field {}: the dimension must be finite, not {}".format(name, dimension)
            )
        dimension = _exact(dimension)
        if not dimension > 0:
            raise ValueError(
                "field {}: the dimension must be positive, not {}".format(name, dimension)
            )
        if isinstance(number_of_flavors, bool) or not (
            isinstance(number_of_flavors, numbers.Integral) and number_of_flavors >= 1
        ):
            raise ValueError(
                "field {}: number_of_flavors must be a positive integer, not {!r}".format(
                    name, number_of_flavors
                )
            )
        if internal_irrep is None:  # no gauge group: the trivial algebra's singlet
            internal_irrep = Irrep(SemisimpleAlgebra([]), Weight([]))

        if lorentz is None and lorentz_irrep is not None:
            unconjugated_irrep = lorentz_irrep
            if is_conjugate:
                unconjugated_irrep = Irrep(
                    lorentz_algebra, Weight(reversed(lorentz_irrep.highest_weight))
                )
            lorentz = LorentzType.from_irrep(unconjugated_irrep)

        self.name = name
        """The name; that of a conjugate field ends in `*`."""
        self.lorentz_irrep = lorentz_irrep
        """The irrep of the Lorentz algebra, for the counting (None for a
        Dirac spinor or a field strength, which are sums of two: see
        `counting_fields`)."""
        self.internal_irrep = internal_irrep
        """The irrep of the gauge algebra."""
        self.charges = charges
        """The U(1) charges."""
        self.statistics = statistics
        """The statistics: boson or fermion."""
        self.dimension = dimension
        """The mass dimension."""
        self.number_of_derivatives = number_of_derivatives
        """@private"""
        self.number_of_flavors = number_of_flavors
        """The number of flavors."""
        self._force_use_eom = False
        self.is_conjugate = is_conjugate
        """Whether it is the conjugate of a field."""
        self.lorentz = lorentz
        """The Lorentz type of the (unconjugated) field, for the explicit
        operators: `basisgen.scalar`, a spinor (`basisgen.L_spinor`,
        `basisgen.R_spinor`, `basisgen.Dirac_spinor`), `basisgen.vector` or
        `basisgen.field_strength`."""
        self._hash = hash((self.name, self.number_of_derivatives))

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        if not isinstance(other, Field):
            return NotImplemented
        return (
            self.name == other.name
            and self.number_of_derivatives == other.number_of_derivatives
            and self.lorentz_irrep == other.lorentz_irrep
            and self.internal_irrep == other.internal_irrep
            and self.lorentz == other.lorentz
            and self.is_conjugate == other.is_conjugate
            and _nonzero_charges(self.charges) == _nonzero_charges(other.charges)
            and self.statistics == other.statistics
            and self.dimension == other.dimension
        )

    @property
    def header_name(self) -> str:
        """@private Its name where it has no indices (the headers of the
        classes): a formal gauge field at $\\Omega = 1$, which has the name
        of its field strength, is written with its vector index, `W_μ`."""
        from basisgen.printers import header_name

        return header_name(
            self.name,
            self.lorentz is not None and self.lorentz.is_gauge_field,
            getattr(self, "spurion", None),
        )

    def __str__(self):
        if self.number_of_derivatives == 0:
            return self.header_name

        elif self.number_of_derivatives == 1:
            return "D{name}".format(name=self.name)

        else:
            return "D^{number_of_derivatives}({name})".format(
                name=self.name, number_of_derivatives=self.number_of_derivatives
            )

    __repr__ = __str__

    def __mul__(self, other):
        return self._to_content() * other

    def __pow__(self, exponent):
        return self._to_content() ** exponent

    def _to_content(self):
        return FieldContent([self])

    def power_irreps(self, exponent) -> Iterator[list[IrrepCounter]]:
        """@private"""
        return (
            [
                self.irrep.power(inner_exponent, self.statistics)
                for inner_exponent in partition
            ]
            for partition in partitions(exponent, self.number_of_flavors)
        )

    @property
    def irrep(self) -> Irrep:
        """@private The irrep of the Lorentz algebra plus the gauge algebra."""
        if self.lorentz_irrep is None:
            raise ValueError(
                "field {} has no Lorentz irrep: in the counting of invariants and "
                "covariants, its place is taken by the fields of "
                "Field.counting_fields".format(self.name)
            )
        return self.lorentz_irrep + self.internal_irrep

    def counting_fields(self) -> list[Field]:
        """The fields that take the place of this one in the counting of
        invariants and covariants, each in one irrep of the Lorentz algebra:
        the field itself if it has a `lorentz_irrep`, the pair of
        `Field.strength_tensors` for a field strength, and the left-handed
        and right-handed parts (named with L and R) for a Dirac fermion."""
        if self.lorentz_irrep is not None:
            return [self]
        if self.lorentz is None or self.lorentz.is_gauge_field:
            raise ValueError(
                "field {} cannot be used in the counting of invariants and "
                "covariants: {}".format(
                    self.name,
                    "it has no Lorentz irrep"
                    if self.lorentz is None
                    else "formal gauge fields are for explicit operators only",
                )
            )
        if self.lorentz.is_field_strength:
            return list(
                Field.strength_tensors(
                    self.name, self.internal_irrep, self.charges,
                    number_of_flavors=self.number_of_flavors,
                    dimension=self.dimension, statistics=self.statistics,
                )
            )
        base = self.conjugate if self.is_conjugate else self
        lorentz_irreps = self.lorentz.counting_irreps
        suffixes = [""] if len(lorentz_irreps) == 1 else ["L", "R"]
        parts = [
            Field(
                name=base.name + suffix,
                lorentz_irrep=lorentz_irrep,
                internal_irrep=base.internal_irrep,
                charges=base.charges,
                statistics=base.statistics,
                dimension=base.dimension,
                number_of_flavors=base.number_of_flavors,
            )
            for suffix, lorentz_irrep in zip(suffixes, lorentz_irreps)
        ]
        if self.is_conjugate:
            parts = [part.conjugate for part in parts]
        return parts

    def differentiate(self, times, use_eom=True) -> Iterator[Field]:
        """@private"""
        self.irrep  # fields of explicit operators only are refused
        if not times:
            return iter([self])
        if use_eom or self._force_use_eom:
            highest_weight = Weight([times, times]) + self.lorentz_irrep.highest_weight
            lorentz_irreps = [Irrep(lorentz_algebra, highest_weight)]
            if self.lorentz_irrep == vector and times:
                # Massive vector (Proca): the EOM remove D^2 V and D.V, but
                # not the field strength D_[mu V_nu], so D^n V keeps the
                # irreps of D^(n-1) of its self-dual and anti-self-dual parts
                lorentz_irreps += [
                    Irrep(lorentz_algebra, Weight([times + 1, times - 1])),
                    Irrep(lorentz_algebra, Weight([times - 1, times + 1])),
                ]

        else:
            lorentz_irreps = (
                self.lorentz_irrep * vector.power(times, statistics=Statistics.BOSON)
            ).elements()

        # An irrep appearing k times (off shell, for vectors: the traces of
        # D^n V_mu and D^(n-2) D^2 V_mu, ...) is one field with k times
        # the flavors, so that identical copies of it get the symmetry of
        # Sym^m(irrep x C^k) and not that of k^m copies of Sym^m(irrep)
        return (
            Field(
                name=self.name,
                lorentz_irrep=lorentz_irrep,
                internal_irrep=self.internal_irrep,
                charges=self.charges,
                statistics=self.statistics,
                dimension=self.dimension + times,
                number_of_derivatives=self.number_of_derivatives + times,
                number_of_flavors=self.number_of_flavors * multiplicity,
                is_conjugate=self.is_conjugate,
                lorentz=self.lorentz,
            )
            for lorentz_irrep, multiplicity in Counter(lorentz_irreps).items()
        )

    @property
    def base_name(self) -> str:
        """Name of the unconjugated field."""
        if self.is_conjugate and self.name.endswith("*"):
            return self.name[:-1]
        return self.name

    @property
    def conjugate(self) -> Field:
        """The conjugate field, named with a `*` (`H*` for `H`), in the
        conjugate representations and with opposite charges."""
        if self.lorentz_irrep is None:
            lorentz_irrep = None
        else:
            lorentz_irrep = Irrep(
                lorentz_algebra, Weight(reversed(self.lorentz_irrep.highest_weight))
            )

        conjugate = Field(
            name=self.base_name if self.is_conjugate else self.name + "*",
            lorentz_irrep=lorentz_irrep,
            internal_irrep=self.internal_irrep.conjugate,
            charges=[-charge for charge in self.charges],
            statistics=self.statistics,
            dimension=self.dimension,
            number_of_derivatives=self.number_of_derivatives,
            number_of_flavors=self.number_of_flavors,
            is_conjugate=(not self.is_conjugate),
            lorentz=self.lorentz,
        )
        # the Bianchi identity of the FR of `strength_tensors`
        conjugate._force_use_eom = self._force_use_eom
        return conjugate

    @staticmethod
    def strength_tensor(name, internal_irrep, charges=None) -> Field:
        r"""@private Field strength $F_{\mu\nu}$ as a single field: the same
        as `Field(name, basisgen.field_strength, internal_irrep, charges)`.
        In the counting of invariants and covariants, the pair of
        `strength_tensors` takes its place (see `counting_fields`)."""
        return Field(
            name=name,
            lorentz_irrep=None,
            internal_irrep=internal_irrep,
            charges=charges,
            statistics=Statistics.BOSON,
            dimension=2,
            lorentz=field_strength_type,
        )

    @staticmethod
    def gauge_field(name, internal_irrep, charges=None, gauge_factor=None, spurion=None,
                    abelian_charges=None) -> Field:
        r"""Formal gauge field $A_\mu$ (explicit operators only): a real boson
        of dimension 1, used for the BMHV symmetry-restoring counterterms
        (`EFT.counterterm_basis`). Its derivatives are covariant (in the
        adjoint) and totally symmetrized together with its own index: the jets
        $D_{(\mu_1} \cdots D_{\mu_n} A_{\nu)}$. `gauge_factor` is the id of its
        gauge factor (e.g. 'SU2', 'U1'), if any. `spurion` is the name of the
        field whose spurion it comes from (a spurion gauge field of the
        counterterm basis at a generic spurion; None at $\Omega = 1$) and
        `abelian_charges`, for an abelian spurion gauge field, the U(1) charges
        of that field ({U(1) id: charge})."""
        field = Field(
            name=name,
            lorentz_irrep=None,
            internal_irrep=internal_irrep,
            charges=charges,
            statistics=Statistics.BOSON,
            dimension=1,
            lorentz=gauge_field_type,
        )
        field.gauge_factor = gauge_factor
        field.spurion = spurion
        field.abelian_charges = abelian_charges
        return field

    @staticmethod
    def strength_tensors(
        name, internal_irrep, charges=None, number_of_flavors=1, dimension=2,
        statistics=Statistics.BOSON,
    ) -> tuple[Field, Field]:
        """@private The pair (FL, FR) of a field strength in the $(1, 0)$ and
        $(0, 1)$ irreps of the Lorentz algebra, for the counting of invariants
        and covariants, with the Bianchi identity imposed through the EOM of
        FR. A field `Field(name, basisgen.field_strength, ...)` works for
        the counting and for explicit operators: its `counting_fields` are
        this pair, with its flavors, dimension and statistics."""
        FL = Field(
            name="{name}L".format(name=name),
            lorentz_irrep=L_tensor,
            internal_irrep=internal_irrep,
            charges=charges,
            statistics=statistics,
            dimension=dimension,
            number_of_flavors=number_of_flavors,
        )

        FR = Field(
            name="{name}R".format(name=name),
            lorentz_irrep=R_tensor,
            internal_irrep=internal_irrep,
            charges=charges,
            statistics=statistics,
            dimension=dimension,
            number_of_flavors=number_of_flavors,
        )
        FR._force_use_eom = True

        return FL, FR


def _class_text(content, n_derivatives):
    """The text of a class of operators, `H^2 H*^2 D^2`: that of its field
    content and its number of derivatives."""
    return str(content) + {0: "", 1: " D"}.get(n_derivatives, " D^{}".format(n_derivatives))


class FieldContent(object):
    """A field content: a multiset of fields, {field: multiplicity}, made
    by multiplying fields (`phi**2 * phi.conjugate**2`) and printed as
    `phi^2 phi*^2`. It names a class of operators: the keys of the bases
    and of their counts by class are pairs (field content, number of
    derivatives), and the `content_filter` of the bases selects field
    contents."""

    def __init__(self, content):
        """@private"""
        self.content = +Counter(content)  # without zero powers
        """{field: multiplicity}."""
        self._hash = hash(frozenset(self.content.items()))

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        if not isinstance(other, FieldContent):
            return NotImplemented
        return self.content == other.content

    def __str__(self):
        # as the documents write their classes (`Document.class_header`)
        if not self.content:
            return "1"

        def power_str(field, exponent):
            if exponent == 1:
                return str(field)
            if field.number_of_derivatives:
                return "({})^{}".format(field, exponent)
            return "{}^{}".format(field, exponent)

        return " ".join(map(power_str, *zip(*self.content.items())))

    __repr__ = __str__

    def class_text(self, n_derivatives=0) -> str:
        """@private The text of the class of operators with this field
        content and `n_derivatives` derivatives: `H^2 H*^2 D^2`."""
        return _class_text(self, n_derivatives)

    def __mul__(self, other):
        if not isinstance(other, (Field, FieldContent)):
            raise TypeError(
                "a field content is a product of fields: {} cannot multiply {!r}".format(
                    self, other
                )
            )
        return FieldContent(self.content + other._to_content().content)

    def __pow__(self, exponent):
        if isinstance(exponent, bool) or not isinstance(exponent, numbers.Integral):
            raise TypeError(
                "the power of a field or field content must be a non-negative "
                "integer, not {!r}".format(exponent)
            )
        if exponent < 0:
            raise ValueError(
                "the power of a field or field content must be a non-negative "
                "integer, not {}".format(exponent)
            )
        return FieldContent({
            field: multiplicity * exponent for field, multiplicity in self.content.items()
        })

    def _to_content(self):
        return self

    @property
    def dimension(self) -> float:
        """The sum of the dimensions of the fields."""
        return sum(
            field.dimension * exponent for field, exponent in self.content.items()
        )

    @property
    def charges(self) -> list[Fraction]:
        """The sums of the U(1) charges of the fields."""
        # fields with fewer charges than others are neutral under the rest
        transposed_charges = itertools.zip_longest(
            *(
                [charge * exponent for charge in field.charges]
                for field, exponent in self.content.items()
            ),
            fillvalue=0,
        )

        return [sum(charges) for charges in transposed_charges]

    @property
    def is_neutral(self) -> bool:
        """Whether all its charges are zero."""
        return all(math.isclose(charge, 0, abs_tol=1e-10) for charge in self.charges)

    def differentiate_fields(self, times, use_eom) -> Iterator[FieldContent]:
        """@private The contents with `times` derivatives on the fields, for
        the counting."""
        def differentiate_field_by_partition(field, partition):
            # Copies of a field with the same number of derivatives are
            # identical: take multisets of their Lorentz irreps (ordered
            # products would count mixed choices more than once).
            chains = itertools.product(
                *(
                    itertools.combinations_with_replacement(
                        list(field.differentiate(number_of_derivatives, use_eom=use_eom)),
                        multiplicity,
                    )
                    for number_of_derivatives, multiplicity in Counter(partition).items()
                )
            )

            return (
                FieldContent(itertools.chain.from_iterable(chain)) for chain in chains
            )

        def chain_products(iterable_of_iterables):
            return itertools.chain.from_iterable(
                itertools.product(*inner_iterable)
                for inner_iterable in iterable_of_iterables
            )

        partitions_for_differentiation = chain_products(
            (
                sorted_partitions(number_of_derivatives, exponent)
                for exponent, number_of_derivatives in zip(
                    self.content.values(), content_partition
                )
            )
            for content_partition in partitions(times, len(self.content))
        )

        operators_by_partition = chain_products(
            (
                differentiate_field_by_partition(field, partition)
                for partition, field in zip(content_partition, self.content)
            )
            for content_partition in set(partitions_for_differentiation)
        )

        return (
            functools.reduce(mul, operators) for operators in operators_by_partition
        )

    @staticmethod
    def total_derivatives(initial_irrep, max_derivatives, initial_derivatives) -> dict[int, IrrepCounter]:
        """@private The irreps of the total derivatives of an irrep, by
        number of derivatives."""
        def possible_irreps(lorentz_irrep):
            return initial_irrep * (
                lorentz_irrep + Irrep.singlet(initial_irrep.algebra[2:])
            )

        def vector_power(number_of_derivatives):
            return vector.power(number_of_derivatives, Statistics.BOSON)

        return {
            initial_derivatives + number_of_derivatives: IrrepCounter(
                irrep
                for lorentz_irrep in vector_power(number_of_derivatives)
                for irrep in possible_irreps(lorentz_irrep)
            )
            for number_of_derivatives in range(1, max_derivatives + 1)
        }

    @property
    def irreps(self) -> IrrepCounter:
        """@private The irreps of the product of the fields, with their
        statistics."""
        possibilities = itertools.product(
            *(field.power_irreps(exponent) for field, exponent in self.content.items())
        )

        chains = map(itertools.chain.from_iterable, possibilities)

        return IrrepCounter.sum(functools.reduce(mul, chain) for chain in chains)

    def irreps_with_derivatives(self, max_dimension, filter_internal_singlets, use_eom) -> dict[int, IrrepCounter]:
        """@private The irreps of the operators of this content, by number
        of derivatives."""
        max_derivatives = int(max_dimension - self.dimension)

        return {
            n_derivatives: IrrepCounter.sum(
                IrrepCounter(
                    {
                        irrep: count
                        for irrep, count in operator.irreps.items()
                        if not filter_internal_singlets
                        or not any(irrep.highest_weight.components[2:])
                    }
                )
                for operator in self.differentiate_fields(n_derivatives, use_eom)
            )
            for n_derivatives in range(max_derivatives + 1)
        }

    def irreps_without_total_derivatives(self, max_dimension, use_eom) -> dict[int, IrrepCounter]:
        """@private `irreps_with_derivatives` modulo total derivatives."""
        def total_derivatives(initial_irrep, derivative_count):
            return FieldContent.total_derivatives(
                initial_irrep,
                int(max_dimension - self.dimension - derivative_count),
                derivative_count,
            )

        def remove_tower(irreps_by_derivatives, tower, initial_count):
            for n_derivatives, counter in tower.items():
                irreps_by_derivatives[n_derivatives] -= IrrepCounter(
                    {irrep: count * initial_count for irrep, count in counter.items()}
                )

        out_irreps = self.irreps_with_derivatives(max_dimension, True, use_eom)

        for derivative_count in range(int(max_dimension - self.dimension)):
            current_irreps = out_irreps[derivative_count].items()

            for initial_irrep, initial_count in current_irreps:
                tower = total_derivatives(initial_irrep, derivative_count)
                remove_tower(out_irreps, tower, initial_count)

        return out_irreps

    def invariants(
        self, max_dimension, ignore_lower_dimension=False, use_eom=True,
        ignore_lower_dimensions=None,
    ) -> dict[int, int]:
        """@private {number of derivatives: number of invariants} of this
        content (the counting of `EFT.invariants`)."""
        # `ignore_lower_dimensions`: the old name of the argument
        if ignore_lower_dimensions is not None:
            ignore_lower_dimension = ignore_lower_dimensions
        ignore_lower_dimensions = ignore_lower_dimension

        def correct_dimension(number_of_derivatives):
            return (
                not ignore_lower_dimensions
                or number_of_derivatives == max_dimension - self.dimension
            )

        def sum_singlets(irrep_counter):
            return sum(
                count for irrep, count in irrep_counter.items() if irrep.is_singlet
            )

        irreps = self.irreps_without_total_derivatives(max_dimension, use_eom)

        return {
            number_of_derivatives: sum_singlets(irrep_counter)
            for number_of_derivatives, irrep_counter in irreps.items()
            if correct_dimension(number_of_derivatives)
            if sum_singlets(irrep_counter)
        }

    def covariants(
        self, max_dimension, ignore_lower_dimension=False, use_eom=True,
        ignore_lower_dimensions=None,
    ) -> dict[int, IrrepCounter]:
        """@private {number of derivatives: irreps} of this content (the
        counting of `EFT.covariants`)."""
        if ignore_lower_dimensions is not None:
            ignore_lower_dimension = ignore_lower_dimensions
        ignore_lower_dimensions = ignore_lower_dimension
        irreps = self.irreps_with_derivatives(max_dimension, False, use_eom)
        max_derivatives = max_dimension - self.dimension

        return {
            n_derivatives: current_irreps
            for n_derivatives, current_irreps in irreps.items()
            if not ignore_lower_dimensions or n_derivatives == max_derivatives
            if current_irreps
        }


Operator = FieldContent  # the name in v1 (deprecated)


class _CountingClasses(object):
    """The classes of the results of the counting: those of the bases, with
    the parts in which the counting splits a field
    (`Field.counting_fields`) put together. `fields`: the fields of the
    EFT; None to keep the classes as counted."""

    def __init__(self, fields):
        self.fields = None if fields is None else list(fields)
        self._sources = {
            part: field
            for field in self.fields or ()
            for part in field.counting_fields()
        }

    def source(self, part):
        """The field of the EFT of a field of the counting."""
        return self._sources.get(part, part)

    def powers(self, operator):
        """Powers of the fields of the EFT in a content of the counting,
        in the order of the fields."""
        powers = Counter()
        for part, exponent in operator.content.items():
            powers[self.source(part)] += exponent
        return tuple(powers[field] for field in self.fields)

    def content(self, powers):
        return FieldContent({
            field: exponent for field, exponent in zip(self.fields, powers) if exponent
        })

    def flavor_contents(self, operator):
        """The contents that count the invariants of a content of the
        counting by their flavors (`basisgen.flavor_counting`): in each, the
        flavors of the fields of the EFT are different fields. Tuples
        (content, weight, arrangements, weights): the weight is the tuple of
        the partitions that the powers of the flavors of each field of the
        EFT make; the content counts the invariants of that weight once for
        each of the `arrangements`; `weights` is the number of weights that
        are reorderings of this one."""
        parts = {field: [] for field in self.fields}
        for part in operator.content:
            parts[self.source(part)].append(part)
        choices = []
        for field in self.fields:
            exponents = tuple(operator.content[part] for part in parts[field])
            n_flavors = max((part.number_of_flavors for part in parts[field]), default=1)
            if n_flavors > 1:
                shares = flavor_counting.vector_partitions(exponents, n_flavors)
            else:  # one flavor with all the fields
                shares = [(exponents,) if exponents else ()]
            choices.append([(parts[field], n_flavors, vectors) for vectors in shares])
        for choice in itertools.product(*choices):
            content, arrangements, weights = {}, 1, 1
            for field_parts, n_flavors, vectors in choice:
                for flavor, vector in enumerate(vectors, start=1):
                    for part, exponent in zip(field_parts, vector):
                        if exponent:
                            copy_ = part if n_flavors == 1 else _flavor(part, flavor)
                            content[copy_] = exponent
                arrangements *= flavor_counting.n_arrangements(vectors)
                weights *= flavor_counting.n_weights(
                    flavor_counting.weight(vectors), n_flavors
                )
            weight = tuple(flavor_counting.weight(vectors) for _, _, vectors in choice)
            yield FieldContent(content), weight, arrangements, weights


def _algebra_text(algebra):
    return str(algebra) or "trivial (no gauge group)"


def _counting_names(field):
    """The names of the fields of the counting of `field`
    (`Field.counting_fields`) other than its own."""
    try:
        parts = field.counting_fields()
    except ValueError:  # formal gauge fields: explicit operators only
        return []
    return [part.name for part in parts if part.name != field.name]


def _is_gauge_field_of(field, other):
    """Whether one of the two fields is the formal gauge field of the other,
    a field strength, with its name (the BMHV counterterms)."""
    def kind(field):
        return field.lorentz is not None and (
            field.lorentz.is_gauge_field, field.lorentz.is_field_strength
        )
    return {kind(field), kind(other)} == {(True, False), (False, True)}


def _check_names(fields):
    """Raise ValueError for a field listed twice, two fields with one name,
    or a field with the name of a field of the counting of another
    (`Field.counting_fields`: `psiL` and `psiR` of a Dirac `psi`, `WL` and
    `WR` of a field strength `W`)."""
    owners, seen = {}, set()
    for field in fields:
        for name in [field.name] + _counting_names(field):
            other = owners.setdefault(name, field)
            if other is field and name not in seen:
                seen.add(name)
                continue
            if other is field or other == field:
                raise ValueError("field {} is listed twice".format(field.name))
            if name == field.name == other.name:
                if _is_gauge_field_of(field, other):
                    continue
                raise ValueError(
                    "two different fields are named {}: rename one of them".format(name)
                )
            user, split = (field, other) if name == field.name else (other, field)
            raise ValueError(
                "field {} has the name of a part of field {} in the counting of "
                "invariants (Field.counting_fields): rename one of them".format(
                    user.name, split.name
                )
            )


def _flavor(field, flavor):
    """One flavor of a field of the counting, as a field."""
    result = copy.copy(field)
    result.name = "{}#{}".format(field.name, flavor)
    result.number_of_flavors = 1
    result._hash = hash((result.name, result.number_of_derivatives))
    return result


class EFT(object):
    """A theory: a gauge algebra (simple factors; the U(1)s are given by the
    charges of the fields) and a list of fields.

    ```python
    eft = bg.EFT("SU2", [H, H.conjugate, l, l.conjugate, W])
    ```

    Its methods build its operator bases, each up to a maximum dimension:

    - `green_basis`: the Green's basis in $d$ dimensions (off shell, with
      the evanescent operators), in a choice of scheme;
    - `counterterm_basis`: the BMHV symmetry-restoring counterterms;
    - `green_basis_4D`: the Green's basis in 4D;
    - `on_shell_basis`: the on-shell basis in 4D.

    Every basis prints its operators and has `count()` (the number of
    operators; `count(flavors=True)`: that of their independent flavor
    components; `count(by_class=True)`: the numbers of each class of
    operators), `to_text()`, `to_latex()` and `to_document()`.

    `invariants` counts the operators in 4D without building them, and
    `matching_problem` builds the matching problem of the theory onto the
    EFT of its light fields.
    """

    class Invariants(object):
        """The result of `EFT.invariants`: the numbers of operators and of
        their independent flavor components (`count`), with the classes of
        the bases and in their order. Printed, the number of flavor
        components of each class."""

        def __init__(self, invariants, fields=None, weights=None):
            """@private"""
            self._counting = _CountingClasses(fields)
            self.invariants = invariants
            """{field content: {number of derivatives: number of flavor
            components}}, as counted: the field contents have the field
            strengths and the Dirac fermions split into their chiral parts
            (`Field.counting_fields`), which `count` puts together."""
            # {(powers of the fields, number of derivatives):
            #  {tuple of flavor symmetries, one per field: multiplicity}}
            self._multiplicities = None if weights is None else {
                key: flavor_counting.shape_multiplicities(of_class)
                for key, of_class in weights.items()
            }

        def __eq__(self, other):
            if not isinstance(other, EFT.Invariants):
                return NotImplemented
            return self.invariants == other.invariants

        @staticmethod
        def _show_item(count, operator, n_derivatives):
            return "{}: {}".format(_class_text(operator, n_derivatives), count)

        def __str__(self):
            return "\n".join(
                EFT.Invariants._show_item(count, operator, n_derivatives)
                for (operator, n_derivatives), count in self._components().items()
            )

        def __repr__(self):
            components = self._components()
            if self._multiplicities is None:
                return "<Invariants: {}>".format(_amount(
                    sum(components.values()), "flavor component", len(components)))
            return "<Invariants: {}>".format(_amount(self.count(), "operator", len(components)))

        def show_by_classes(self, classes) -> str:
            """The text of the counts with the fields grouped into classes:
            `classes` is {field: name of its class}, with the fields of
            the EFT or those of the counting (as
            `basisgen.standard_model.sm_field_classes`)."""
            def class_of(field):
                return classes[field] if field in classes else classes[self._counting.source(field)]

            contents = {}
            for operator, ders in self.invariants.items():
                content = Counter()
                for field, exponent in operator.content.items():
                    content[class_of(field)] += exponent
                content_str = " ".join(
                    name if exponent == 1 else "{}^{}".format(name, exponent)
                    for name, exponent in content.items()
                )
                contents.setdefault(content_str, Counter())
                contents[content_str] += ders

            return "\n".join(
                EFT.Invariants._show_item(count, op, n_derivatives)
                for op, current_invariants in contents.items()
                for n_derivatives, count in current_invariants.items()
            )

        def count(self, flavors=False, by_class=False):
            """The number of operators, as the `count` of the 4D bases: an
            operator and its hermitian conjugate count as two. `flavors`:
            the number of independent flavor components of the operators
            instead (the same number when no field has flavors).
            `by_class`: the numbers of each class that has operators,
            {(field content, number of derivatives): number}, with the
            field contents of the bases (of the fields of the EFT) and in
            the same order.

            The flavor components are those of `on_shell_basis` or
            `green_basis_4D`. With flavors, the number of operators is the
            fewest that a basis can have: an operator has a flavor tensor
            with one structure of each flavor symmetry, so a class has as
            many as the structures of its most repeated symmetry
            (`basisgen.flavor_counting`). The bases have this number in
            most classes and a few more in others (see
            `basisgen.four_dimensions`)."""
            counts = self._components() if flavors else self._operators()
            return counts if by_class else sum(counts.values())

        def _by_class(self, counts):
            """{(field content, number of derivatives): count} from the
            counts by the powers of the fields of the EFT, in order."""
            return {
                (self._counting.content(powers), n_derivatives): counts[powers, n_derivatives]
                for powers, n_derivatives in sorted(counts)
            }

        def _components(self):
            if self._counting.fields is None:
                return {
                    (operator, n_derivatives): count
                    for operator, counter in self.invariants.items()
                    for n_derivatives, count in counter.items()
                }
            counts = Counter()
            for operator, counter in self.invariants.items():
                powers = self._counting.powers(operator)
                for n_derivatives, count in counter.items():
                    counts[powers, n_derivatives] += count
            return self._by_class(counts)

        def _operators(self):
            if self._multiplicities is not None:
                return self._by_class({
                    key: flavor_counting.n_operators(multiplicities)
                    for key, multiplicities in self._multiplicities.items()
                    if multiplicities
                })
            if any(
                field.number_of_flavors > 1
                for operator in self.invariants
                for field in operator.content
            ):
                raise ValueError(
                    "these counts are of flavor components only "
                    "(count(flavors=True)): the numbers of operators with "
                    "flavors are in the result of EFT.invariants"
                )
            return self._components()

        def count_parameters(self) -> int:
            """@private The old name of `count(flavors=True)`."""
            return self.count(flavors=True)

        def parameter_counts(self) -> dict[tuple[FieldContent, int], int]:
            """@private The old name of `count(flavors=True, by_class=True)`."""
            return self.count(flavors=True, by_class=True)

    class Covariants(object):
        """The result of `EFT.covariants`: printed, for each irrep and
        charges, the number of operators of each class in it, with the
        classes of the bases."""

        def __init__(self, covariants, fields=None):
            """@private"""
            self._counting = _CountingClasses(fields)
            self.covariants = covariants
            """{(Lorentz weight, gauge weight, charges):
            {(field content, number of derivatives): count}}, as counted:
            the field contents have the field strengths and the Dirac
            fermions split into their chiral parts
            (`Field.counting_fields`)."""

        def __eq__(self, other):
            if not isinstance(other, EFT.Covariants):
                return NotImplemented
            return self.covariants == other.covariants

        @staticmethod
        def _show_item(count, operator, n_derivatives):
            return EFT.Invariants._show_item(count, operator, n_derivatives)

        @staticmethod
        def _show_irrep_charges(lorentz_irrep, internal_irrep, charges):
            if len(charges) == 1:
                return "[lorentz={}, internal={}, charge={}]".format(
                    lorentz_irrep, internal_irrep, charges[0]
                )
            else:
                return "[lorentz={}, internal={}, charges={}]".format(
                    lorentz_irrep, internal_irrep, charges
                )

        def _classes(self, operator_counter):
            """The counts of an irrep, by the classes of the bases."""
            if self._counting.fields is None:
                return operator_counter
            counts = {}
            for (operator, n_derivatives), count in operator_counter.items():
                key = self._counting.content(self._counting.powers(operator)), n_derivatives
                counts[key] = counts.get(key, 0) + count
            return counts

        def _show_irrep_operators(self, irrep_charges, operator_counter):
            return "{irrep}: {operators}".format(
                irrep=EFT.Covariants._show_irrep_charges(*irrep_charges),
                operators=" + ".join(
                    EFT.Covariants._show_item(count, op, n_derivatives)
                    for (op, n_derivatives), count in self._classes(operator_counter).items()
                ),
            )

        def __str__(self):
            return "\n".join(
                self._show_irrep_operators(key, operator_counter)
                for key, operator_counter in self.covariants.items()
            )

        def __repr__(self):
            return "<Covariants: {} irreps with charges>".format(len(self.covariants))

        def __getitem__(self, key):
            return self.covariants[key]

    def __init__(self, internal_algebra, fields, use_eom=True):
        """`internal_algebra`: the gauge algebra (`basisgen.algebra`) or its
        name (`"SU3 x SU2"`); None without simple factors. `fields`: the
        `Field`s, complex ones with their conjugates. (`use_eom`: the
        default `on_shell` of `invariants` and `covariants`.)"""
        from basisgen.parsing import parse_algebra

        internal_algebra = parse_algebra(internal_algebra)  # None: no gauge group
        if isinstance(fields, (Field, str, bytes)) or not isinstance(
            fields, collections.abc.Iterable
        ):
            raise TypeError(
                "the fields of an EFT must be a list of Fields, not {!r}".format(fields)
            )
        fields = list(fields)
        for field in fields:
            if not isinstance(field, Field):
                raise TypeError(
                    "the fields of an EFT must be Fields (basisgen.Field), not "
                    "{!r}".format(field)
                )
            if (
                field.internal_irrep.algebra._to_semisimple()
                != internal_algebra._to_semisimple()
            ):
                raise ValueError(
                    "field {} is in an irrep of {}, but the gauge algebra is {}".format(
                        field.name,
                        _algebra_text(field.internal_irrep.algebra),
                        _algebra_text(internal_algebra),
                    )
                )
        _check_names(fields)
        self.internal_algebra = internal_algebra
        """The gauge algebra."""
        self.algebra = lorentz_algebra + internal_algebra
        """The Lorentz algebra plus the gauge algebra."""
        self.fields = fields
        """The fields."""
        self.use_eom = use_eom
        """@private"""

    def __repr__(self):
        from basisgen.serialization import algebra_id, simple_factors

        factors = [algebra_id(factor) for factor in simple_factors(self.internal_algebra)]
        return "EFT({}; {})".format(
            " x ".join(factors) or "no gauge algebra",
            ", ".join(field.name for field in self.fields),
        )

    @staticmethod
    def _combinations(fields, max_dimension):
        """Counters of the powers (positive, in the order of `fields`) of
        the products of fields of dimension up to `max_dimension`."""
        # in units of the common denominator of the dimensions: exact, and
        # faster than fractions
        numbers_ = [Fraction(field.dimension) for field in fields]
        numbers_.append(Fraction(max_dimension))
        unit = math.lcm(*(number.denominator for number in numbers_))
        dimensions = [int(number * unit) for number in numbers_[:-1]]

        def powers(index, max_dimension):
            if index == len(fields):
                yield ()
                return
            field, dimension = fields[index], dimensions[index]
            for exponent in range(max_dimension // dimension + 1):
                head = ((field, exponent),) if exponent else ()
                for tail in powers(index + 1, max_dimension - exponent * dimension):
                    yield head + tail

        return (
            Counter(dict(combination))
            for combination in powers(0, math.floor(numbers_[-1] * unit))
        )

    def operators(self, max_dimension) -> Iterator[FieldContent]:
        """@private The field contents (`FieldContent`) of dimension up to
        `max_dimension`, neutral or not."""
        return map(FieldContent, EFT._combinations(self.fields, max_dimension))

    def _counting_operators(self, max_dimension):
        """Field contents for `invariants` and `covariants`."""
        fields = [part for field in self.fields for part in field.counting_fields()]
        return map(FieldContent, EFT._combinations(fields, max_dimension))

    def invariants(
        self, max_dimension, verbose=False, ignore_lower_dimension=False, use_eom=None,
        on_shell=None,
    ) -> EFT.Invariants:
        """The counts of the 4D bases, without building their operators
        (from the characters of the representations, as BasisGen 1): the
        numbers of invariant operators and of their independent flavor
        components, for each field content and number of derivatives up to
        `max_dimension`, modulo total derivatives.

        With `on_shell` (the default), also modulo the equations of motion:
        the counts of `on_shell_basis`; without it, those of
        `green_basis_4D`. The result has the `count` of the bases
        (`EFT.Invariants.count`: `count()`, `count(flavors=True)`,
        `count(by_class=True)`); printed, it is a line for each class of
        the bases that has operators, with its number of flavor
        components. `ignore_lower_dimension`: only the operators of
        dimension `max_dimension`. (`use_eom`: the name of `on_shell` in
        BasisGen 1.)

        The flavors do not make the counting longer: it is done once for
        each way in which the fields of a class can share flavors, not for
        each choice of flavors (`basisgen.flavor_counting`)."""
        max_dimension = _max_dimension(max_dimension, "invariants")
        _check_bools("invariants", verbose=verbose, ignore_lower_dimension=ignore_lower_dimension)
        use_eom = self._on_shell(on_shell, use_eom, "invariants")
        self._warn_reality()
        result = {}

        printing_function = print if verbose else None
        operators_printer = ProgressPrinter(
            "Computing field content combinations...", "done.",
            printing_function=printing_function,
        )
        invariants_printer = ProgressPrinter(
            "Computing invariants...", "done.", "({progress}/{total})",
            printing_function=printing_function,
        )

        operators_printer.start()
        operators = self._counting_operators(max_dimension)
        total = None
        if verbose:
            operators = list(operators)
            total = len(operators)
        operators_printer.end()

        classes = _CountingClasses(self.fields)
        weights = {}
        invariants_printer.start()
        for progress, operator in enumerate(operators):
            invariants_printer.update(progress=progress, total=total)

            if operator.content and operator.is_neutral:
                # the flavors as different fields (`basisgen.flavor_counting`)
                counts = Counter()
                powers = classes.powers(operator)
                for content, weight, arrangements, n_weights in classes.flavor_contents(operator):
                    for n_derivatives, count in content.invariants(
                        max_dimension, ignore_lower_dimension, use_eom
                    ).items():
                        counts[n_derivatives] += n_weights * arrangements * count
                        of_class = weights.setdefault((powers, n_derivatives), Counter())
                        of_class[weight] += arrangements * count
                result[operator] = {
                    n_derivatives: counts[n_derivatives] for n_derivatives in sorted(counts)
                }
        invariants_printer.end()

        return EFT.Invariants(result, self.fields, weights)

    def _on_shell(self, on_shell, use_eom, method="invariants"):
        for name, value in (("on_shell", on_shell), ("use_eom", use_eom)):
            if value is not None:
                _check_bools(method, **{name: value})
        if on_shell is not None and use_eom is not None and on_shell != use_eom:
            raise ValueError("on_shell and use_eom (its old name) disagree")
        if on_shell is None:
            on_shell = use_eom
        return self.use_eom if on_shell is None else on_shell

    def _warn_reality(self):
        """Warn (`basisgen.reality.RealFieldWarning`) about the fields that
        are taken as real (listed without their conjugates) but cannot be,
        as the explicit bases do, and about field strengths listed with
        their conjugates (a field strength is real: its conjugate is
        another field). For the counting, whose fields need not be those of
        the explicit operators."""
        from basisgen.reality import RealFieldWarning, real_field_problems

        level = _caller_stacklevel()
        for problem in real_field_problems(self.fields):
            warnings.warn(problem, RealFieldWarning, stacklevel=level)
        for field in self.fields:
            if (
                field.lorentz is not None and field.lorentz.is_field_strength
                and not field.is_conjugate and field.conjugate in self.fields
            ):
                warnings.warn(
                    "field strength {} is listed with its conjugate {}, another "
                    "field: a field strength is real, list it alone".format(
                        field.name, field.conjugate.name
                    ),
                    RealFieldWarning, stacklevel=level,
                )

    def explicit_operators(self, max_dimension, **options) -> ExplicitBasis:
        """@private `basisgen.explicit_basis.explicit_operators`: the
        operators of `green_basis`, by default before the reduction modulo
        total derivatives."""
        from basisgen.explicit_basis import explicit_operators

        return explicit_operators(
            self, _max_dimension(max_dimension, "explicit_operators"), **options
        )

    def green_basis(
        self,
        max_dimension,
        *,
        scheme="NDR",
        epsilon_policy="matchmaker",
        ignore_lower_dimension=False,
        content_filter=None,
        max_epsilons=1,
        max_gamma_rank=4,
        progress=None,
        reduce_statistics=True,
        ibp=True,
    ) -> ExplicitBasis:
        r"""The Green's basis in $d$ dimensions up to `max_dimension`: the
        independent operators off shell, modulo total derivatives and the
        statistics of identical fields, with no identity of 4D (Fierz,
        Schouten, $\Gamma^{(k > 4)} = 0$): it keeps the evanescent operators.
        An `basisgen.explicit_basis.ExplicitBasis`.

        - `scheme`: a `basisgen.Scheme`, or `"NDR"` or `"BMHV"` (those
          schemes with the 4D signs of charge conjugation).
        - `epsilon_policy`: where Levi-Civita tensors may appear:
          `"matchmaker"` (in any operator, sharing at most two indices with
          each fermion bilinear: sharing more amounts, in 4D, to a
          $\gamma_5$, which the chiral projectors already give; the
          structures include those of MatchmakerEFT's SMEFT Green's basis),
          `"bosonic_only"` (only in operators without fermions),
          `"everywhere"` or `"never"`.
        - `ignore_lower_dimension`: only the operators of dimension
          `max_dimension`.
        - `content_filter`: only the operators of some field contents: a
          field content (`H**2 * H.conjugate**2`), a list of them, or a
          function of the field content that is true for those to keep.
        - `max_epsilons`: Levi-Civita tensors per operator (two reduce to
          metrics only in 4D).
        - `max_gamma_rank`: the largest $k$ of the $\Gamma^{(k)}$ in fermion
          bilinears; raise it to keep higher evanescent structures.
        - `progress`: called as `progress(done, total)` before each field
          content and once at the end.
        - `reduce_statistics`, `ibp`: without them, the operators before
          imposing the statistics of identical fields or reducing modulo
          total derivatives (not a basis; without hermitian operators or 4D
          relations).
        """
        from basisgen.explicit_basis import green_basis

        max_dimension = _max_dimension(max_dimension, "green_basis")
        _check_bools(
            "green_basis", ignore_lower_dimension=ignore_lower_dimension,
            reduce_statistics=reduce_statistics, ibp=ibp,
        )
        return green_basis(
            self, max_dimension, scheme=scheme, epsilon_policy=epsilon_policy,
            ignore_lower_dimension=ignore_lower_dimension, content_filter=content_filter,
            max_epsilons=max_epsilons, max_gamma_rank=max_gamma_rank, progress=progress,
            reduce_statistics=reduce_statistics, ibp=ibp,
        )

    def _four_dimensional(self, method, max_dimension, on_shell, epsilon_0123, fixed, options):
        """The 4D basis of `method`: `fixed` has the options of
        `green_basis` that the 4D bases do not have, which are accepted with
        the only values they can have."""
        from basisgen.explicit import Scheme

        def is_ndr(scheme):
            try:
                return Scheme.of(scheme) == Scheme.NDR_4D
            except (ValueError, TypeError):
                return False

        valid = {"scheme": is_ndr, "reduce_statistics": lambda value: value is True,
                 "ibp": lambda value: value is True}
        wrong = sorted(
            name for name, value in fixed.items()
            if value is not _GIVEN_BY_THE_METHOD and not valid[name](value)
        )
        if wrong:
            raise TypeError(
                "EFT.{}: the 4D bases are those of the Green's basis in NDR, modulo total "
                "derivatives and statistics: they have no option {}".format(
                    method, ", ".join(wrong)
                )
            )
        max_dimension = _max_dimension(max_dimension, method)
        _check_bools(method, ignore_lower_dimension=options["ignore_lower_dimension"])
        return self.green_basis(max_dimension, **options).in_4D(epsilon_0123, on_shell)

    def green_basis_4D(
        self,
        max_dimension,
        *,
        epsilon_0123=1,
        epsilon_policy="matchmaker",
        ignore_lower_dimension=False,
        content_filter=None,
        max_epsilons=1,
        max_gamma_rank=4,
        progress=None,
        scheme=_GIVEN_BY_THE_METHOD,
        reduce_statistics=_GIVEN_BY_THE_METHOD,
        ibp=_GIVEN_BY_THE_METHOD,
    ) -> FourDimensionalBasis:
        r"""The Green's basis in 4D up to `max_dimension`: the operators of
        `green_basis` (in NDR) that stay independent in 4D, and the exact
        relations that give the others in terms of them (the evanescent
        operators are 0). A `basisgen.four_dimensions.FourDimensionalBasis`.

        `epsilon_0123`: the sign of $\epsilon^{0123}$, with
        $\gamma_5 = i \gamma^0 \gamma^1 \gamma^2 \gamma^3$. The other
        options are those of `green_basis`, with the same defaults; the
        scheme is NDR, and the statistics and the total derivatives are
        always reduced (`scheme`, `reduce_statistics` and `ibp` are
        accepted only with these values). Needs numpy."""
        return self._four_dimensional(
            "green_basis_4D", max_dimension, False, epsilon_0123,
            dict(scheme=scheme, reduce_statistics=reduce_statistics, ibp=ibp),
            dict(
                epsilon_policy=epsilon_policy, ignore_lower_dimension=ignore_lower_dimension,
                content_filter=content_filter, max_epsilons=max_epsilons,
                max_gamma_rank=max_gamma_rank, progress=progress,
            ),
        )

    def on_shell_basis(
        self,
        max_dimension,
        *,
        epsilon_0123=1,
        epsilon_policy="matchmaker",
        ignore_lower_dimension=False,
        content_filter=None,
        max_epsilons=1,
        max_gamma_rank=4,
        progress=None,
        scheme=_GIVEN_BY_THE_METHOD,
        reduce_statistics=_GIVEN_BY_THE_METHOD,
        ibp=_GIVEN_BY_THE_METHOD,
    ) -> FourDimensionalBasis:
        """The on-shell basis in 4D up to `max_dimension`: the operators of
        `green_basis` (in NDR) that stay independent in 4D modulo the
        operators that vanish by the free equations of motion, and the
        relations that give the others in terms of them. A
        `basisgen.four_dimensions.FourDimensionalBasis`.

        The options are those of `green_basis_4D`."""
        return self._four_dimensional(
            "on_shell_basis", max_dimension, True, epsilon_0123,
            dict(scheme=scheme, reduce_statistics=reduce_statistics, ibp=ibp),
            dict(
                epsilon_policy=epsilon_policy, ignore_lower_dimension=ignore_lower_dimension,
                content_filter=content_filter, max_epsilons=max_epsilons,
                max_gamma_rank=max_gamma_rank, progress=progress,
            ),
        )

    def counterterm_basis(
        self,
        max_dimension,
        *,
        spurions=False,
        spurion_fields=None,
        content_filter=None,
        scheme="BMHV",
        epsilon_policy="matchmaker",
        ignore_lower_dimension=False,
        max_epsilons=1,
        max_gamma_rank=4,
        progress=None,
        reduce_statistics=True,
        ibp=True,
    ) -> ExplicitBasis:
        r"""The basis of BMHV symmetry-restoring counterterms up to
        `max_dimension` (experimental): the operators of the fields and
        the gauge fields themselves that are not gauge invariant, in $d$
        dimensions and in the BMHV scheme. An
        `basisgen.explicit_basis.ExplicitBasis`.

        - `spurions`: with True, the basis at a generic spurion $\Omega$
          (written with the spurion gauge fields of each chiral fermion),
          instead of the one at $\Omega = 1$.
        - `spurion_fields`: the fields that carry a spurion, `Field`s or
          names of chiral fermions (L or R spinors). By default, all the
          chiral fermions: a fermion declared as one `Dirac_spinor` is
          vector-like and gets no spurion (no counterterms come from it),
          while the same content declared as an L and an R spinor is two
          chiral fields, each with its spurion.
        - `content_filter`: as in `green_basis`; the contents must have a
          gauge field.
        - The other options are those of `green_basis`, with the same
          defaults but for the scheme (`"BMHV"`)."""
        from basisgen.counterterms import counterterm_basis

        max_dimension = _max_dimension(max_dimension, "counterterm_basis")
        _check_bools(
            "counterterm_basis", spurions=spurions,
            ignore_lower_dimension=ignore_lower_dimension,
            reduce_statistics=reduce_statistics, ibp=ibp,
        )
        return counterterm_basis(
            self, max_dimension, spurions=spurions, spurion_fields=spurion_fields,
            content_filter=content_filter, scheme=scheme, epsilon_policy=epsilon_policy,
            ignore_lower_dimension=ignore_lower_dimension, max_epsilons=max_epsilons,
            max_gamma_rank=max_gamma_rank, progress=progress,
            reduce_statistics=reduce_statistics, ibp=ibp,
        )

    def matching_problem(
        self,
        heavy,
        masses,
        *,
        eft_dimension=6,
        uv_dimension=4,
        uv_name="UV",
        eft_name="EFT",
        counterterms=False,
        progress=None,
    ) -> MatchingProblem:
        r"""The matching problem of this theory, as the UV theory, onto the
        EFT of its light fields: a `basisgen.matching.MatchingProblem`.

        - `heavy`: the heavy fields (or their names).
        - `masses`: {field (or its name): name of its mass parameter}. The
          heavy fields need one; light fields without one are massless.
        - `eft_dimension`: the EFT is the Green's basis of the light fields
          up to this dimension, with a free coefficient for every operator.
        - `uv_dimension`: the UV theory is the general theory of the fields
          up to this dimension: canonical kinetic terms, the masses, and a
          free coupling for every other operator.
        - `uv_name`, `eft_name`: the names of the two models.
        - `counterterms`: add the BMHV counterterms to the UV theory, each
          with a free coupling: True for those of `counterterm_basis`,
          `"spurion"` for those at a generic spurion (`spurions=True`,
          their spurion gauge fields written as background vector fields)
          or `"omega"` for the latter written with the spurions $\Omega$.
        - `progress`: called as `progress(stage, done, total)`, with stage
          `"uv"`, `"eft"` or `"counterterms"`.
        """
        from basisgen.matching import MatchingProblem, matching_problem
        from basisgen.serialization import _by_name

        def name(field):
            return field if isinstance(field, str) else field.base_name

        eft_dimension = _max_dimension(eft_dimension, "matching_problem", "eft_dimension")
        uv_dimension = _max_dimension(uv_dimension, "matching_problem", "uv_dimension")
        if isinstance(heavy, (str, Field)):
            heavy = [heavy]
        return MatchingProblem(matching_problem(
            self.internal_algebra, self.fields,
            heavy={name(field) for field in heavy},
            masses=_by_name(masses, what="mass"),  # a field and its conjugate: one
            uv_dimension=uv_dimension, eft_dimension=eft_dimension,
            uv_name=uv_name, eft_name=eft_name, progress=progress,
            counterterms=counterterms,
        ))

    def covariants(
        self, max_dimension, verbose=False, ignore_lower_dimension=False, use_eom=None,
        on_shell=None,
    ) -> EFT.Covariants:
        """The irreps of the Lorentz and gauge algebras (in 4D) of the
        operators of each field content and number of derivatives, up to
        `max_dimension`, as `invariants` but without removing total
        derivatives."""
        max_dimension = _max_dimension(max_dimension, "covariants")
        _check_bools("covariants", verbose=verbose, ignore_lower_dimension=ignore_lower_dimension)
        use_eom = self._on_shell(on_shell, use_eom, "covariants")
        self._warn_reality()
        result = {}

        printing_function = print if verbose else None
        operators_printer = ProgressPrinter(
            "Computing field content combinations...", "done.",
            printing_function=printing_function,
        )
        covariants_printer = ProgressPrinter(
            "Computing covariant operators...", "done.", "({progress}/{total})",
            printing_function=printing_function,
        )

        operators_printer.start()
        operators = list(self._counting_operators(max_dimension))
        total = len(operators)
        operators_printer.end()

        covariants_printer.start()
        for progress, operator in enumerate(operators):
            covariants_printer.update(progress=progress, total=total)

            if operator.content:
                covariants = operator.covariants(
                    max_dimension, ignore_lower_dimension, use_eom
                )
                for number_of_derivatives, irreps in covariants.items():
                    for irrep, count in irreps.items():
                        irrep_with_charges = (
                            irrep.highest_weight[:2],
                            irrep.highest_weight[2:],
                            tuple(operator.charges),
                        )
                        result.setdefault(irrep_with_charges, Counter())
                        result[irrep_with_charges] += Counter(
                            {(operator, number_of_derivatives): count}
                        )
        covariants_printer.end()

        return EFT.Covariants(result, self.fields)


class ProgressPrinter(object):
    def __init__(
        self,
        starting_message,
        ending_message,
        progress_template=None,
        printing_function=print,
    ):
        self.starting_message = starting_message
        self.ending_message = ending_message
        self.progress_template = progress_template
        self.max_message_length = len(self.starting_message)

        if printing_function is None:

            def do_nothing(*args, **kwargs):
                return

            self.printing_function = do_nothing

        else:
            self.printing_function = printing_function

    def start(self):
        self.printing_function(self.starting_message, end="\r", flush=True)

    def end(self):
        self.clear()
        self.printing_function(
            self.starting_message + " " + self.ending_message, end="\n", flush=True
        )

    def update(self, **kwargs):
        message = self.starting_message + " " + self.progress_template.format(**kwargs)

        self.max_message_length = len(message)
        self.printing_function(message, end="\r", flush=True)

    def clear(self):
        self.printing_function(" " * self.max_message_length, end="\r", flush=True)
