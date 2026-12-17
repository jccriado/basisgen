import functools
import itertools
import math
import numbers
from collections import Counter
from fractions import Fraction
from operator import mul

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


class Field(object):
    def __init__(
        self,
        name,
        lorentz_irrep,
        internal_irrep,
        charges=None,
        statistics=None,
        dimension=None,
        number_of_derivatives=0,
        number_of_flavors=1,
        is_conjugate=False,
        lorentz=None,
    ):
        """`charges`: one per U(1) factor (missing ones are zero).
        `statistics` and `dimension` default to those of a canonical field
        of that spin: boson of dimension 1 (scalar, vector), fermion of
        dimension 3/2 (spinor), boson of dimension 2 (field strength)."""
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
        if statistics is None:
            statistics = _default_statistics(lorentz_irrep, lorentz)
        if dimension is None:
            dimension = _default_dimension(lorentz_irrep, lorentz)
        if not dimension > 0:
            raise ValueError(
                "field {}: the dimension must be positive, not {}".format(name, dimension)
            )
        if not (isinstance(number_of_flavors, numbers.Integral) and number_of_flavors >= 1):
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
        self.lorentz_irrep = lorentz_irrep
        self.internal_irrep = internal_irrep
        self.charges = charges
        self.statistics = statistics
        self.dimension = dimension
        self.number_of_derivatives = number_of_derivatives
        self.number_of_flavors = number_of_flavors
        self._force_use_eom = False
        self.is_conjugate = is_conjugate
        self.lorentz = lorentz
        self._hash = hash((self.name, self.number_of_derivatives))

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        return (
            self.name == other.name
            and self.number_of_derivatives == other.number_of_derivatives
            and self.lorentz_irrep == other.lorentz_irrep
            and self.internal_irrep == other.internal_irrep
            and self.lorentz == other.lorentz
            and self.is_conjugate == other.is_conjugate
        )

    def __str__(self):
        if self.number_of_derivatives == 0:
            return self.name

        elif self.number_of_derivatives == 1:
            return "D{name}".format(name=self.name)

        else:
            return "D^{number_of_derivatives}({name})".format(
                name=self.name, number_of_derivatives=self.number_of_derivatives
            )

    __repr__ = __str__

    def __mul__(self, other):
        return self._to_operator() * other._to_operator()

    def __pow__(self, exponent):
        return Operator({self: exponent})

    def _to_operator(self):
        return Operator([self])

    def power_irreps(self, exponent):
        return (
            [
                self.irrep.power(inner_exponent, self.statistics)
                for inner_exponent in partition
            ]
            for partition in partitions(exponent, self.number_of_flavors)
        )

    @property
    def irrep(self):
        if self.lorentz_irrep is None:
            raise ValueError(
                "field {} has no Lorentz irrep: in the counting of invariants and "
                "covariants, its place is taken by the fields of "
                "Field.counting_fields".format(self.name)
            )
        return self.lorentz_irrep + self.internal_irrep

    def counting_fields(self):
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
                Field.strength_tensors(self.name, self.internal_irrep, self.charges)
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

    def differentiate(self, times, use_eom=True):
        self.irrep  # fields of explicit operators only are refused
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
    def base_name(self):
        """Name of the unconjugated field."""
        if self.is_conjugate and self.name.endswith("*"):
            return self.name[:-1]
        return self.name

    @property
    def conjugate(self):
        if self.lorentz_irrep is None:
            lorentz_irrep = None
        else:
            lorentz_irrep = Irrep(
                lorentz_algebra, Weight(reversed(self.lorentz_irrep.highest_weight))
            )

        return Field(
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

    @staticmethod
    def strength_tensor(name, internal_irrep, charges=None):
        """Field strength F_{mu nu} as a single field. In the counting of
        invariants and covariants, the pair of `strength_tensors` takes its
        place (see `counting_fields`)."""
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
                    abelian_charges=None):
        """Formal gauge field A_mu (explicit operators only): a real boson of
        dimension 1, used for the BMHV symmetry-restoring counterterms (see
        `basisgen.counterterms`). Its derivatives are covariant (in the
        adjoint) and totally symmetrized together with its own index: the
        jets D_(mu_1 ... D_mu_n A_nu). `gauge_factor` is the id of its gauge
        factor (e.g. 'SU2', 'U1'), if any. `spurion` is the name of the
        field whose spurion it comes from (a spurion gauge field of
        `counterterms.spurion_basis`; None at Omega = 1) and
        `abelian_charges`, for an abelian spurion gauge field, the U(1)
        charges of that field ({U(1) id: charge})."""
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
    def strength_tensors(name, internal_irrep, charges=None):
        FL = Field(
            name="{name}L".format(name=name),
            lorentz_irrep=L_tensor,
            internal_irrep=internal_irrep,
            charges=charges,
            statistics=Statistics.BOSON,
            dimension=2,
            is_conjugate=False,
        )

        FR = Field(
            name="{name}R".format(name=name),
            lorentz_irrep=R_tensor,
            internal_irrep=internal_irrep,
            charges=charges,
            statistics=Statistics.BOSON,
            dimension=2,
            is_conjugate=False,
        )
        FR._force_use_eom = True

        return FL, FR


class Operator(object):
    def __init__(self, content):
        self.content = Counter(content)
        self._hash = hash(frozenset(self.content.items()))

    def __hash__(self):
        return self._hash

    def __eq__(self, other):
        return self.content == other.content

    def __str__(self):
        if not self.content:
            return "1"

        def power_str(field, exponent):
            if exponent == 1:
                return str(field)
            else:
                return "({})^{}".format(field, exponent)

        return " ".join(map(power_str, *zip(*self.content.items())))

    __repr__ = __str__

    def __mul__(self, other):
        return Operator(self.content + other._to_operator().content)

    def _to_operator(self):
        return self

    @property
    def dimension(self):
        return sum(
            field.dimension * exponent for field, exponent in self.content.items()
        )

    @property
    def charges(self):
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
    def is_neutral(self):
        return all(math.isclose(charge, 0, abs_tol=1e-10) for charge in self.charges)

    def differentiate_fields(self, times, use_eom):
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
                Operator(itertools.chain.from_iterable(chain)) for chain in chains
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
    def total_derivatives(initial_irrep, max_derivatives, initial_derivatives):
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
    def irreps(self):
        possibilities = itertools.product(
            *(field.power_irreps(exponent) for field, exponent in self.content.items())
        )

        chains = map(itertools.chain.from_iterable, possibilities)

        return IrrepCounter.sum(functools.reduce(mul, chain) for chain in chains)

    def irreps_with_derivatives(self, max_dimension, filter_internal_singlets, use_eom):
        max_derivatives = int(max_dimension - self.dimension)

        return {
            n_derivatives: IrrepCounter.sum(
                IrrepCounter(
                    {
                        irrep: count
                        for irrep, count in operator.irreps.items()
                        if not filter_internal_singlets or irrep[2:].is_singlet
                    }
                )
                for operator in self.differentiate_fields(n_derivatives, use_eom)
            )
            for n_derivatives in range(max_derivatives + 1)
        }

    def irreps_without_total_derivatives(self, max_dimension, use_eom):
        def total_derivatives(initial_irrep, derivative_count):
            return Operator.total_derivatives(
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
    ):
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
    ):
        if ignore_lower_dimensions is not None:
            ignore_lower_dimension = ignore_lower_dimensions
        ignore_lower_dimensions = ignore_lower_dimension
        irreps = self.irreps_with_derivatives(max_dimension, False, use_eom)
        max_derivatives = max_dimension - self.dimension

        return {
            n_derivatives: current_irreps
            for n_derivatives, current_irreps in irreps.items()
            if not ignore_lower_dimensions or n_derivatives == max_derivatives
            if irreps
        }


class EFT(object):
    class Invariants(object):
        def __init__(self, invariants):
            self.invariants = invariants

        def __eq__(self, other):
            return self.invariants == other.invariants

        @staticmethod
        def _show_derivatives(n_derivatives):
            if n_derivatives == 0:
                return ""
            elif n_derivatives == 1:
                return " D"
            else:
                return " D^" + str(n_derivatives)

        @staticmethod
        def _show_item(count, operator, n_derivatives):
            return "{operator}{derivatives}: {count}".format(
                count=count,
                operator=operator,
                derivatives=EFT.Invariants._show_derivatives(n_derivatives),
            )

        def __str__(self):
            return ("\n").join(
                EFT.Invariants._show_item(count, op, n_derivatives)
                for op, current_invariants in self.invariants.items()
                for n_derivatives, count in current_invariants.items()
            )

        def show_by_classes(self, classes):
            def power_str(field, exponent):
                if exponent == 1:
                    return str(field)
                else:
                    return "({})^{}".format(field, exponent)

            contents = {}
            for operator, ders in self.invariants.items():
                content_chain = (
                    Counter({classes[field]: exponent})
                    for field, exponent in operator.content.items()
                )

                content = sum(content_chain, Counter()).items()

                content_str = " ".join(
                    power_str(field, exponent) for field, exponent in content
                )

                contents.setdefault(content_str, Counter())
                contents[content_str] += ders

            return "\n".join(
                EFT.Invariants._show_item(count, op, n_derivatives)
                for op, current_invariants in contents.items()
                for n_derivatives, count in current_invariants.items()
            )

        def count(self):
            return sum(
                count
                for counter in self.invariants.values()
                for count in counter.values()
            )

    class Covariants(object):
        def __init__(self, covariants):
            self.covariants = covariants

        def __eq__(self, other):
            return self.covariants == other.covariants

        @staticmethod
        def _show_item(count, operator, n_derivatives):
            return EFT.Invariants._show_item(count, operator, n_derivatives)

        @staticmethod
        def _show_irrep_charges(lorentz_irrep, internal_irrep, charges):
            if len(charges) == 1:
                return "[lorentz={}  internal={}, charge={}]".format(
                    lorentz_irrep, internal_irrep, charges[0]
                )
            else:
                return "[lorentz={}, internal={}, charges={}]".format(
                    lorentz_irrep, internal_irrep, charges
                )

        @staticmethod
        def _show_irrep_operators(irrep_charges, operator_counter):
            return "{irrep}: {operators}".format(
                irrep=EFT.Covariants._show_irrep_charges(*irrep_charges),
                operators=" + ".join(
                    EFT.Covariants._show_item(count, op, n_derivatives)
                    for (op, n_derivatives), count in operator_counter.items()
                ),
            )

        def __str__(self):
            return "\n".join(
                EFT.Covariants._show_irrep_operators(key, operator_counter)
                for key, operator_counter in self.covariants.items()
            )

        def __getitem__(self, key):
            return self.covariants[key]

    def __init__(self, internal_algebra, fields, use_eom=True):
        """`use_eom`: the default of `invariants` and `covariants` (the
        counting; the explicit operators are always off shell)."""
        if internal_algebra is None:  # no gauge group
            internal_algebra = SemisimpleAlgebra([])
        fields = list(fields)
        for field in fields:
            if (
                field.internal_irrep.algebra._to_semisimple()
                != internal_algebra._to_semisimple()
            ):
                raise ValueError(
                    "field {} is in an irrep of {}, but the gauge algebra is {}".format(
                        field.name,
                        field.internal_irrep.algebra or "no algebra",
                        internal_algebra or "trivial (no gauge group)",
                    )
                )
        self.algebra = lorentz_algebra + internal_algebra
        self.fields = fields
        self.use_eom = use_eom
        self.cached_results = {}

    @staticmethod
    def _combinations(fields, max_dimension):
        """Counters of the powers (positive, in the order of `fields`) of
        the products of fields of dimension up to `max_dimension`."""

        def powers(index, max_dimension):
            if index == len(fields):
                yield ()
                return
            field = fields[index]
            for exponent in range(math.floor(max_dimension / field.dimension) + 1):
                head = ((field, exponent),) if exponent else ()
                for tail in powers(index + 1, max_dimension - exponent * field.dimension):
                    yield head + tail

        return (Counter(dict(combination)) for combination in powers(0, max_dimension))

    def operators(self, max_dimension):
        return map(Operator, EFT._combinations(self.fields, max_dimension))

    def _counting_operators(self, max_dimension):
        """Field contents for `invariants` and `covariants`."""
        fields = [part for field in self.fields for part in field.counting_fields()]
        return map(Operator, EFT._combinations(fields, max_dimension))

    def invariants(
        self, max_dimension, verbose=False, ignore_lower_dimension=False, use_eom=None
    ):
        if use_eom is None:
            use_eom = self.use_eom
        result = {}

        operators_printer = ProgressPrinter(
            "Computing field content combinations...",
            "done.",
            printing_function=print if verbose else None,
        )
        invariants_printer = ProgressPrinter(
            "Computing invariants...",
            "done.",
            "({progress}/{total})",
            printing_function=print if verbose else None,
        )

        operators_printer.start()
        operators = self._counting_operators(max_dimension)
        total = None
        if verbose:
            operators = list(operators)
            total = len(operators)
        operators_printer.end()

        invariants_printer.start()
        for progress, operator in enumerate(operators):
            invariants_printer.update(progress=progress, total=total)

            if operator.content and operator.is_neutral:
                result[operator] = operator.invariants(
                    max_dimension, ignore_lower_dimension, use_eom
                )
        invariants_printer.end()

        return EFT.Invariants(result)

    def explicit_operators(self, max_dimension, **options):
        """Explicit over-complete off-shell basis, see
        `basisgen.explicit_basis.explicit_operators` for the options."""
        from basisgen.explicit_basis import explicit_operators

        return explicit_operators(self, max_dimension, **options)

    def covariants(
        self, max_dimension, verbose=False, ignore_lower_dimension=False, use_eom=None
    ):
        if use_eom is None:
            use_eom = self.use_eom
        result = {}

        operators_printer = ProgressPrinter(
            "Computing field content combinations...",
            "done.",
            printing_function=print if verbose else None,
        )
        covariants_printer = ProgressPrinter(
            "Computing covariant operators...",
            "done.",
            "({progress}/{total})",
            printing_function=print if verbose else None,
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

        return EFT.Covariants(result)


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

        self.start()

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
