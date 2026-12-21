r"""Explicit bases: `ExplicitBasis`, the result of
`basisgen.EFT.green_basis` and `basisgen.EFT.counterterm_basis`, and the
functions that build it from the Lorentz $\times$ gauge structures of each
class of operators."""

from __future__ import annotations

import dataclasses
import functools
import numbers
import os
import sys
import warnings
from collections import Counter
from fractions import Fraction
from typing import TYPE_CHECKING

from basisgen.explicit import Scheme, flavor_index_name, slot_lists
from basisgen.gauge_structures import gauge_structures
from basisgen.ibp import ContentReduction
from basisgen.invariants import symmetry_text
from basisgen.printers import LatexPrinter, TextPrinter, number_text, operator_expression
from basisgen.statistics_reduction import StatisticsReduction
from basisgen.lorentz_structures import (
    DEFAULT_MAX_GAMMA_RANK,
    EpsilonPolicy,
    lorentz_structures,
)

if TYPE_CHECKING:
    from basisgen.eft import FieldContent
    from basisgen.four_dimensions import FourDimensionalBasis
    from basisgen.serialization import Document
    from basisgen.gauge_structures import GaugeStructure
    from basisgen.lorentz_structures import LorentzStructure


class _Operators:
    """Printing and counting, given `operators()`, `sectors` and
    `statistics_imposed`."""

    sectors = None

    def count(self, flavors=False):
        """The number of operators (with free flavor indices): one per
        invariant once statistics are imposed. `flavors`: the number of
        independent flavor components of the operators instead."""
        if not flavors:
            return len(self.operators())
        if self.sectors is None:
            raise ValueError("needs the statistics reduction")
        return sum(
            sector.multiplicity * sector.n_flavor_components
            for sector in self.sectors
        )

    def count_parameters(self):
        """@private The old name of `count(flavors=True)`."""
        return self.count(flavors=True)

    def component_tensors(self):
        """Factor tensors given in components, used by the operators."""
        out = {}
        for _, gauge, _ in self.operators():
            for tensor in gauge.factors:
                if tensor.named is None:
                    out[(tensor.factor, tensor.index)] = tensor
        return [out[key] for key in sorted(out)]

    def expressions(self, printer):
        """[(operator text, flavor symmetry text)]. Once statistics are
        imposed, fields with one flavor have no flavor index: only the
        symmetric flavor shape survives for them."""
        return [
            (
                operator_expression(
                    lorentz, gauge, printer,
                    single_flavor_indices=not self.statistics_imposed,
                ),
                symmetry,
            )
            for lorentz, gauge, symmetry in self.operators()
        ]

    def to_text(self, printer=None):
        printer = printer or TextPrinter()
        lines = ["-- {}".format(self.header())]
        for expression, symmetry in self.expressions(printer):
            line = "   " + expression
            if symmetry:
                line += "   [{}]".format(symmetry)
            lines.append(line)
        for tensor in self.component_tensors():
            lines.append(
                "   c{} (factor {}) = {}".format(
                    tensor.index + 1, tensor.factor, _components_text(tensor)
                )
            )
        return "\n".join(lines)

    def to_latex(self):
        lines = ["% {}".format(self.header())]
        for expression, symmetry in self.expressions(LatexPrinter()):
            line = expression + r" \\"
            if symmetry:
                line += "  % flavor symmetry: " + symmetry
            lines.append(line)
        return "\n".join(lines)

    def __str__(self):
        return self.to_text()


def _symmetry_text(groups, invariant, fields):
    """Flavor symmetries of the groups of identical slots, except those of
    fields with one flavor (always symmetric, printed without index): the
    shapes an invariant is kept in (`invariants.symmetry_text`)."""
    flavored = [
        n for n, positions in enumerate(groups) if fields[positions[0]].number_of_flavors > 1
    ]
    return symmetry_text(
        [[flavor_index_name(position) for position in groups[n]] for n in flavored],
        [[shapes[n] for n in flavored] for shapes in invariant.shapes],
        invariant.complete,
    )


@dataclasses.dataclass
class SlotListOperators(_Operators):
    r"""Operators of one slot list.

    Without statistics (`sectors is None`), all products of its Lorentz and
    gauge structures. Otherwise, the representatives in each `FlavorSector`:
    products $L \times G$ with Young-symmetrized flavor indices of identical
    slots.
    """

    slot_list: object
    lorentz: list
    gauge: list
    sectors: list = None
    reduction: object = None  # the StatisticsReduction of the sectors

    @property
    def statistics_imposed(self) -> bool:
        return self.sectors is not None

    @functools.cached_property
    def invariants(self):
        """[invariants.Invariant] (None without statistics)."""
        if self.sectors is None:
            return None
        reduction = self.reduction or StatisticsReduction(
            self.slot_list, self.lorentz, self.gauge
        )
        return reduction.invariants(self.sectors)

    def header(self) -> str:
        return str(self.slot_list)

    def operators(self) -> list[tuple[LorentzStructure, GaugeStructure, str]]:
        """[(LorentzStructure, GaugeStructure, flavor symmetry text)]"""
        if self.sectors is None:
            return [(l, g, "") for l in self.lorentz for g in self.gauge]
        groups = self.slot_list.identical_slot_groups()
        fields = [slot.field for slot in self.slot_list]
        return [
            (
                self.lorentz[a],
                self.gauge[b],
                _symmetry_text(groups, invariant, fields),
            )
            for invariant in self.invariants
            for a, b in [invariant.representative]
        ]


@dataclasses.dataclass
class ContentOperators(_Operators):
    """Operators of a field content with some derivatives, modulo total
    derivatives (see `ibp`)."""

    reduction: object
    sectors: list

    @property
    def statistics_imposed(self) -> bool:
        return self.reduction.reduce_statistics

    @functools.cached_property
    def invariants(self):
        """[invariants.Invariant]: one operator per Lorentz x gauge
        invariant (`invariants`)."""
        return self.reduction.invariants(sectors=self.sectors)

    def header(self) -> str:
        return "all derivative distributions, modulo total derivatives"

    def operators(self) -> list[tuple[LorentzStructure, GaugeStructure, str]]:
        return [
            (
                self.reduction.basis[a][1],
                self.reduction.gauge[b],
                _symmetry_text(self.reduction.groups, invariant, self.reduction.fields),
            )
            for invariant in self.invariants
            for a, b in [invariant.representative]
        ]


def _components_text(tensor):
    def number(value):
        text = number_text(value)
        return text if text.startswith("(") else "(" + text + ")"

    return " + ".join(
        "{} {}".format(number(value), " ".join(map(str, key)))
        for key, value in tensor.components.items()
    )


class ExplicitBasis(dict):
    """A basis of explicit operators in $d$ dimensions, made by
    `basisgen.EFT.green_basis` or `basisgen.EFT.counterterm_basis`.

    Printed, it shows its operators, class by class (`to_text`). A class
    is a field content with a number of derivatives; the basis is a dict
    {(field content, number of derivatives): [the operators of the
    class]}. So `basis[H**2 * H.conjugate**2, 2]` is a list with the
    operators of that class as the reduction chose them, before they are
    combined into hermitian ones: a `ContentOperators` (with `ibp=False`,
    a `SlotListOperators` for each distribution of the derivatives). The
    operators that the basis prints for the class are those of
    `to_text()`; `len(basis)` is the number of classes, and `count()` the
    number of operators.

    A basis modulo total derivatives and statistics (any Green's basis) is
    shown with hermitian operators: in every class that is its own
    conjugate, the operators are combined into hermitian ones and pairs
    `O + h.c.`; `hermiticity=False` in `to_text`, `to_latex` and
    `to_document` gives the operators as the reduction chose them. The
    counts are the same in both forms: they count an operator and its
    conjugate separately.

    `eft` and `options` record how the basis was generated. `empty`: the
    classes with gauge invariants that it has no operators of, modulo
    total derivatives, {(field content, number of derivatives):
    `basisgen.ibp.ContentReduction`} (with which `in_4D` certifies that
    they have none in 4D either).
    """

    eft = None
    options = None
    empty = None

    def _hermitian(self, hermiticity):
        """Whether to show the hermitian operators: `hermiticity`, or by
        default whether the basis has them."""
        if hermiticity is not None:
            return bool(hermiticity)
        from basisgen.serialization import basis_fields, default_hermiticity

        return default_hermiticity(self.options or {}, basis_fields(self, self.eft))

    def to_document(self, hermiticity=None, **kwargs) -> Document:
        """The basis as an operator document, a `basisgen.Document`: the
        JSON-serializable dict of the document format, for other tools,
        with its printers, its counts and the Lagrangians on its operators
        (`save` writes it and `basisgen.Document.load` reads it back).
        `hermiticity`: with hermitian operators (the default when the
        basis has them)."""
        from basisgen.serialization import Document, to_document

        return Document(to_document(self, hermiticity=hermiticity, **kwargs))

    def save(self, path, hermiticity=None, indent=None) -> None:
        """Write the operator document of the basis (`to_document`) to a
        JSON file, which `basisgen.Document.load` reads."""
        from basisgen.serialization import Document

        Document(self.to_document(hermiticity=hermiticity)).save(path, indent)

    def in_4D(self, epsilon_0123=1, on_shell=False) -> FourDimensionalBasis:
        r"""The basis in 4D (`basisgen.EFT.green_basis_4D` and, with
        `on_shell`, `basisgen.EFT.on_shell_basis`, which call this):
        which operators stay independent in 4D, and
        the others as combinations of them (see `basisgen.four_dimensions`).
        With `on_shell`, its counts are those of an on-shell basis, chosen
        modulo the operators that vanish by the free equations of motion,
        and its documents also have the relations of the others modulo
        operators proportional to those equations. For
        Green's bases in NDR; needs numpy. `epsilon_0123`: the sign of
        $\epsilon^{0123}$, with $\gamma_5 = i \gamma^0 \gamma^1 \gamma^2 \gamma^3$."""
        from basisgen.four_dimensions import FourDimensionalBasis

        return FourDimensionalBasis(self, epsilon_0123, on_shell)

    def count(self, flavors=False, by_class=False):
        """The number of operators, each with free flavor indices; an
        operator and its hermitian conjugate count as two. `flavors`: the
        number of independent flavor components of the operators instead,
        which is the number of real parameters of the Lagrangian.
        `by_class`: the numbers of each class,
        {(field content, number of derivatives): number}."""
        counts = {
            key: sum(item.count(flavors) for item in items) for key, items in self.items()
        }
        return counts if by_class else sum(counts.values())

    def count_parameters(self) -> int:
        """@private The old name of `count(flavors=True)`."""
        return self.count(flavors=True)

    def counts(self) -> dict[tuple[FieldContent, int], int]:
        """@private The old name of `count(by_class=True)`."""
        return self.count(by_class=True)

    def parameter_counts(self) -> dict[tuple[FieldContent, int], int]:
        """@private The old name of `count(flavors=True, by_class=True)`."""
        return self.count(flavors=True, by_class=True)

    @staticmethod
    def _header(operator, n_derivatives):
        return operator.class_text(n_derivatives)

    def to_text(self, hermiticity=None) -> str:
        """The operators of each class, as text. `hermiticity`: the
        hermitian operators (the default when the basis has them, see
        `ExplicitBasis`): hermitian combinations and pairs, written
        `+ h.c.`. Otherwise the operators as the reduction chose them."""
        if self._hermitian(hermiticity):
            return self._document_view().to_text()
        return "\n\n".join(
            "\n".join(
                ["== {} ==".format(self._header(*key))] + [item.to_text() for item in items]
            )
            for key, items in self.items()
        )

    def _document_view(self):
        from basisgen.serialization import Document

        return Document(self.to_document(hermiticity=True))

    def to_latex(self, hermiticity=None) -> str:
        """As `to_text`, in LaTeX."""
        if self._hermitian(hermiticity):
            return self._document_view().to_latex()
        return "\n\n".join(
            "\n".join(
                ["% == {} ==".format(self._header(*key))]
                + [item.to_latex() for item in items]
            )
            for key, items in self.items()
        )

    def __str__(self):
        return self.to_text()

    def __repr__(self):
        count = self.count()
        return "<ExplicitBasis: {} operator{} in {} class{}>".format(
            count, "" if count == 1 else "s", len(self), "" if len(self) == 1 else "es"
        )


def slot_list_operators(slot_list, reduce_statistics=False, **lorentz_options):
    lorentz = lorentz_structures(slot_list, **lorentz_options)
    if not lorentz:
        return None
    gauge = gauge_structures(slot_list)
    if not gauge:
        return None
    if not reduce_statistics:
        return SlotListOperators(slot_list, lorentz, gauge)

    scheme = lorentz_options.get("scheme", Scheme.NDR_4D)
    reduction = StatisticsReduction(slot_list, lorentz, gauge, scheme)
    sectors = reduction.sectors()
    if not sectors:
        return None
    return SlotListOperators(slot_list, lorentz, gauge, sectors, reduction)


def _caller_stacklevel():
    """The `stacklevel` (for `warnings.warn` in the calling function) of
    the first frame outside this package: the user's call, through any of
    the entry points (`green_basis`, `EFT.explicit_operators`,
    `counterterm_basis`, ...)."""
    package = os.path.dirname(os.path.abspath(__file__)) + os.sep
    frame, level = sys._getframe(1), 1
    while frame.f_back is not None and os.path.abspath(frame.f_code.co_filename).startswith(package):
        frame, level = frame.f_back, level + 1
    return level


def check_fields(eft):
    """Refuse the fields that explicit operators cannot have, and warn
    (`reality.RealFieldWarning`) about those that are taken as real
    (listed without their conjugates) but cannot be."""
    from basisgen.reality import RealFieldWarning, real_field_problems
    from basisgen.statistics import Statistics

    for field in eft.fields:
        if field.lorentz is None:
            raise ValueError(
                "field {} has a Lorentz irrep {} that explicit operators do not have: "
                "they are built from scalars, spinors, vectors and field strengths "
                "(basisgen.field_strength; not the pair of Field.strength_tensors, "
                "which is for the counting of invariants)".format(
                    field.name, field.lorentz_irrep
                )
            )
        fermion = field.statistics == Statistics.FERMION
        if field.lorentz.is_spinor != fermion:
            raise ValueError(
                "field {} is a {} with {} statistics: explicit operators need "
                "fermionic spinors and bosonic scalars, vectors and field "
                "strengths".format(
                    field.name, field.lorentz, "fermion" if fermion else "boson"
                )
            )
    for problem in real_field_problems(eft.fields):
        warnings.warn(problem, RealFieldWarning, stacklevel=_caller_stacklevel())


def _content_predicate(content_filter):
    """`content_filter` as a function of the field content, or as the list
    of the field contents it gives (it may be a function, a field content
    or a field, or a list of field contents and fields)."""
    if content_filter is None or callable(content_filter):
        return content_filter
    if hasattr(content_filter, "_to_content"):
        content_filter = [content_filter]
    try:
        return [content._to_content() for content in content_filter]
    except (TypeError, AttributeError):
        raise TypeError(
            "content_filter is a field content (as H**2 * H.conjugate**2), a list "
            "of them or a function of the field content"
        ) from None


def _contents(eft, max_dimension, content_filter):
    """The neutral field contents of `eft` up to `max_dimension` that
    `content_filter` keeps (`_content_predicate`), in the order of
    `EFT.operators`. Given the contents, only they are made, so that the
    cost does not depend on the rest of the EFT; a content above
    `max_dimension` has no operators (scripts loop over dimensions), and
    one with fields not in `eft` or not neutral is refused."""
    from basisgen.eft import FieldContent

    if content_filter is None or callable(content_filter):
        return [
            operator
            for operator in eft.operators(max_dimension)
            if operator.content and operator.is_neutral
            and (content_filter is None or content_filter(operator))
        ]
    fields = list(eft.fields)
    exponents = set()
    for content in content_filter:
        missing = [field for field in content.content if field not in fields]
        if missing:
            raise ValueError(
                "content_filter: {} has fields that are not in the EFT: {}".format(
                    content, ", ".join(map(str, missing))
                )
            )
        if not content.is_neutral:
            raise ValueError(
                "content_filter: {} is not neutral (its charges are {}), so it has "
                "no operators".format(content, ", ".join(map(str, content.charges)))
            )
        dimension = sum(
            Fraction(field.dimension) * exponent for field, exponent in content.content.items()
        )
        if content.content and dimension <= Fraction(max_dimension):
            exponents.add(tuple(content.content.get(field, 0) for field in fields))
    # as `EFT.operators` makes them: in this order, with the EFT's fields
    return [
        FieldContent(
            Counter({field: exponent for field, exponent in zip(fields, powers) if exponent})
        )
        for powers in sorted(exponents)
    ]


def _check_options(max_epsilons, max_gamma_rank, **flags):
    """Refuse the values of options that would be taken for others."""
    for name, value in flags.items():
        if not isinstance(value, bool):
            raise TypeError("{} must be True or False, not {!r}".format(name, value))
    if isinstance(max_gamma_rank, bool) or not isinstance(max_gamma_rank, numbers.Integral):
        raise TypeError(
            "max_gamma_rank must be a non-negative integer, not {!r}".format(max_gamma_rank)
        )
    if max_gamma_rank < 0:
        raise ValueError(
            "max_gamma_rank must be a non-negative integer, not {}".format(max_gamma_rank)
        )
    if isinstance(max_epsilons, bool) or not isinstance(max_epsilons, numbers.Integral):
        raise TypeError("max_epsilons must be 0 or 1, not {!r}".format(max_epsilons))
    if max_epsilons not in (0, 1):
        raise ValueError(
            "max_epsilons must be 0 or 1, not {} (two Levi-Civita tensors are a "
            "product of metrics only in 4D)".format(max_epsilons)
        )


def explicit_operators(
    eft,
    max_dimension,
    scheme=Scheme.NDR_4D,
    epsilon_policy=EpsilonPolicy.BOSONIC_ONLY,
    max_epsilons=1,
    max_gamma_rank=DEFAULT_MAX_GAMMA_RANK,
    reduce_statistics=True,
    ibp=False,
    ignore_lower_dimension=False,
    progress=None,
    content_filter=None,
) -> ExplicitBasis:
    """The explicit operators of `eft` up to `max_dimension`, off shell and
    in $d$ dimensions: the function behind `basisgen.EFT.green_basis`
    (which has `ibp` and other Levi-Civita tensors by default) and
    `basisgen.EFT.counterterm_basis`.

    Operators are generated with all field slots distinguishable. With
    `reduce_statistics`, the statistics of identical fields is imposed
    afterwards (see `statistics_reduction`). With `ibp`, operators are
    reduced modulo total derivatives (a Green's basis, up to the
    dimension-dependent structures; see `ibp`). No EOM or 4D identities are
    used. The other options are those of `basisgen.EFT.green_basis`.
    """
    _check_options(
        max_epsilons, max_gamma_rank, reduce_statistics=reduce_statistics, ibp=ibp,
        ignore_lower_dimension=ignore_lower_dimension,
    )
    check_fields(eft)
    scheme = Scheme.of(scheme)
    epsilon_policy = EpsilonPolicy.of(epsilon_policy)
    content_filter = _content_predicate(content_filter)
    lorentz_options = dict(
        scheme=scheme,
        epsilon_policy=epsilon_policy,
        max_epsilons=max_epsilons,
        max_gamma_rank=max_gamma_rank,
    )
    basis = ExplicitBasis()
    basis.eft = eft
    basis.empty = {}
    basis.options = dict(
        lorentz_options,
        max_dimension=max_dimension,
        reduce_statistics=reduce_statistics,
        ibp=ibp,
        ignore_lower_dimension=ignore_lower_dimension,
    )

    contents = _contents(eft, max_dimension, content_filter)

    for done, operator in enumerate(contents):
        if progress is not None:
            progress(done, len(contents))
        max_derivatives = max_dimension - operator.dimension
        for n_derivatives in range(int(max_derivatives + 1e-9) + 1):
            if ignore_lower_dimension and n_derivatives != max_derivatives:
                continue
            if ibp:
                reduction = ContentReduction(
                    operator, n_derivatives, reduce_statistics=reduce_statistics,
                    **lorentz_options
                )
                sectors = reduction.sectors()
                if sectors:
                    basis[(operator, n_derivatives)] = [
                        ContentOperators(reduction, sectors)
                    ]
                elif _gauge_invariant(reduction):
                    basis.empty[(operator, n_derivatives)] = reduction
                continue
            items = [
                item
                for slot_list in slot_lists(operator, n_derivatives)
                for item in [
                    slot_list_operators(
                        slot_list, reduce_statistics, **lorentz_options
                    )
                ]
                if item is not None
            ]
            if items:
                basis[(operator, n_derivatives)] = items

    if progress is not None:
        progress(len(contents), len(contents))

    return basis


def _gauge_invariant(reduction) -> bool:
    """Whether the fields of a `ContentReduction` have gauge invariants (it
    finds them only when they have Lorentz structures)."""
    if reduction.basis:
        return bool(reduction.gauge)
    return bool(gauge_structures(next(iter(reduction.slot_lists.values()))))


def green_basis(eft, max_dimension, **options) -> ExplicitBasis:
    """`basisgen.EFT.green_basis` as a function: the Green's basis of `eft`
    up to `max_dimension`, `explicit_operators` with the settings of
    BasisGen's documents (`basisgen.models`, matching problems): NDR with 4D
    `C` signs, statistics imposed, modulo IBP, all dimensions up to
    `max_dimension`, and Levi-Civita tensors as in MatchmakerEFT's SMEFT
    Green's basis and more (`"matchmaker"`). `options` override them."""
    settings = dict(
        scheme=Scheme.NDR_4D,
        epsilon_policy=EpsilonPolicy.MATCHMAKER,
        reduce_statistics=True,
        ibp=True,
        ignore_lower_dimension=False,
    )
    settings.update(options)
    return explicit_operators(eft, max_dimension, **settings)


__all__ = [
    "ExplicitBasis", "green_basis", "explicit_operators", "ContentOperators",
    "SlotListOperators",
]
