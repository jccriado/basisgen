"""Assembly of explicit operators: Lorentz x gauge structures per slot list."""

import dataclasses
import functools
import os
import sys
import warnings

from basisgen.explicit import Scheme, flavor_index_name, slot_lists
from basisgen.gauge_structures import gauge_structures
from basisgen.ibp import ContentReduction
from basisgen.invariants import symmetry_text
from basisgen.printers import LatexPrinter, TextPrinter, operator_expression
from basisgen.statistics_reduction import StatisticsReduction
from basisgen.lorentz_structures import (
    DEFAULT_MAX_GAMMA_RANK,
    EpsilonPolicy,
    lorentz_structures,
)


class _Operators:
    """Printing and counting, given `operators()`, `sectors` and
    `statistics_imposed`."""

    sectors = None

    def count(self):
        """Number of operators (with free flavor indices): one per
        invariant once statistics are imposed."""
        return len(self.operators())

    def count_parameters(self):
        """Number of independent flavor components of all operators."""
        if self.sectors is None:
            raise ValueError("needs the statistics reduction")
        return sum(
            sector.multiplicity * sector.n_flavor_components
            for sector in self.sectors
        )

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
    """Operators of one slot list.

    Without statistics (`sectors is None`), all products of its Lorentz and
    gauge structures. Otherwise, the representatives in each `FlavorSector`:
    products L x G with Young-symmetrized flavor indices of identical slots.
    """

    slot_list: object
    lorentz: list
    gauge: list
    sectors: list = None
    reduction: object = None  # the StatisticsReduction of the sectors

    @property
    def statistics_imposed(self):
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

    def header(self):
        return str(self.slot_list)

    def operators(self):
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
    def statistics_imposed(self):
        return self.reduction.reduce_statistics

    @functools.cached_property
    def invariants(self):
        """[invariants.Invariant]: one operator per Lorentz x gauge
        invariant (`invariants`)."""
        return self.reduction.invariants(sectors=self.sectors)

    def header(self):
        return "all derivative distributions, modulo total derivatives"

    def operators(self):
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
    return " + ".join(
        "({}) {}".format(value, " ".join(map(str, key)))
        for key, value in tensor.components.items()
    )


class ExplicitBasis(dict):
    """{(field content, number of derivatives): [SlotListOperators]}

    `eft` and `options` record how the basis was generated (set by
    `explicit_operators`).
    """

    eft = None
    options = None

    def to_document(self, **kwargs):
        """The basis in the BasisGen operator format (see `serialization`)."""
        from basisgen.serialization import to_document

        return to_document(self, **kwargs)

    def count(self):
        return sum(item.count() for items in self.values() for item in items)

    def count_parameters(self):
        return sum(
            item.count_parameters() for items in self.values() for item in items
        )

    def counts(self):
        return {
            key: sum(item.count() for item in items) for key, items in self.items()
        }

    @staticmethod
    def _header(operator, n_derivatives):
        derivatives = {0: "", 1: " D"}.get(n_derivatives, " D^{}".format(n_derivatives))
        return "{}{}".format(operator, derivatives)

    def to_text(self, hermiticity=False):
        """The operators of each class. With `hermiticity`, those of the
        document (`to_document(hermiticity=True)`): hermitian combinations
        and 'pair' operators (+ h.c.), as the writers see them.
        Otherwise the reduction's representatives."""
        if hermiticity:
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

    def to_latex(self, hermiticity=False):
        """See `to_text`."""
        if hermiticity:
            return self._document_view().to_latex()
        return "\n\n".join(
            "\n".join(
                ["%% == {} ==".format(self._header(*key))]
                + [item.to_latex() for item in items]
            )
            for key, items in self.items()
        )

    __str__ = to_text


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
                "they are built from scalars, spinors, vectors and "
                "Field.strength_tensor (not the pair of Field.strength_tensors, "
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
):
    """Over-complete off-shell basis of operators up to `max_dimension`.

    Operators are generated with all field slots distinguishable. With
    `reduce_statistics`, the statistics of identical fields is imposed
    afterwards (see `statistics_reduction`). With `ibp`, operators are
    reduced modulo total derivatives (a Green's basis, up to the
    dimension-dependent structures; see `ibp`). No EOM or 4D identities are
    used. `progress`, if given, is called as `progress(done, total)` before
    each neutral field content and once at the end. `content_filter`, if
    given, is a predicate on field contents (`Operator`): the contents for
    which it is false are skipped.
    """
    check_fields(eft)
    lorentz_options = dict(
        scheme=scheme,
        epsilon_policy=epsilon_policy,
        max_epsilons=max_epsilons,
        max_gamma_rank=max_gamma_rank,
    )
    basis = ExplicitBasis()
    basis.eft = eft
    basis.options = dict(
        lorentz_options,
        max_dimension=max_dimension,
        reduce_statistics=reduce_statistics,
        ibp=ibp,
        ignore_lower_dimension=ignore_lower_dimension,
    )

    contents = [
        operator
        for operator in eft.operators(max_dimension)
        if operator.content and operator.is_neutral
        and (content_filter is None or content_filter(operator))
    ]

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


def green_basis(eft, max_dimension, **options):
    """The Green's basis of `eft` up to `max_dimension` with the settings of
    BasisGen's documents (`basisgen.models`, matching problems): NDR with 4D
    `C` signs, statistics imposed, modulo IBP, all dimensions up to
    `max_dimension`, and Levi-Civita tensors as in MatchmakerEFT's SMEFT
    Green's basis and more (`EpsilonPolicy.MATCHMAKER`). `options` override
    them (see `explicit_operators`)."""
    settings = dict(
        scheme=Scheme.NDR_4D,
        epsilon_policy=EpsilonPolicy.MATCHMAKER,
        reduce_statistics=True,
        ibp=True,
        ignore_lower_dimension=False,
    )
    settings.update(options)
    return eft.explicit_operators(max_dimension, **settings)
