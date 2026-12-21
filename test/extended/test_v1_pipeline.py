"""v1 end to end: `EFT.invariants` and `EFT.covariants` for the models of
the zoo, their options and their printed output.

The counts themselves are checked against independent oracles elsewhere
(off shell against 4D numerical ranks in `test_pipeline_counts`, on shell
against amplitudes there too, the SMEFT against the literature in
`test_v1_literature`); here the checks are the relations between the
outputs of the v1 functions.
"""

import itertools
from collections import Counter

import pytest

from basisgen import EFT, FieldContent

from . import pipeline
from .common import EXTENDED
from .zoo import BY_NAME, model_cases


def _has_v1_counterpart(model):
    return not any(spec[1] == "A" for spec in model.specs)


def v1_eft(model):
    fields = []
    for field in model.eft.fields:
        for part in pipeline.v1_fields(field):
            if part not in fields:
                fields.append(part)
    return EFT(model.algebra, fields)


def _is_singlet_key(key):
    lorentz, internal, charges = key
    return not any(lorentz) and not any(internal) and not any(charges)


CASES = model_cases(_has_v1_counterpart)


@pytest.mark.parametrize("model", CASES)
class TestInvariants:
    def test_totals(self, model):
        """`EFT.invariants` is the sum over the neutral contents of
        `FieldContent.invariants`, and only has non-zero counts."""
        theory = v1_eft(model)
        invariants = theory.invariants(model.dimension)
        total = 0
        for operator in theory.operators(model.dimension):
            if not operator.content or not operator.is_neutral:
                assert operator not in invariants.invariants
                continue
            expected = operator.invariants(model.dimension)
            assert invariants.invariants[operator] == expected
            assert all(count > 0 for count in expected.values())
            assert all(
                operator.dimension + n <= model.dimension for n in expected
            )
            total += sum(expected.values())
        assert invariants.count(flavors=True) == total

    def test_equations_of_motion_remove_operators(self, model):
        theory = v1_eft(model)
        on_shell = theory.invariants(model.dimension)
        off_shell = theory.invariants(model.dimension, use_eom=False)
        for operator, counts in on_shell.invariants.items():
            for n, count in counts.items():
                assert off_shell.invariants[operator].get(n, 0) >= count
        # without derivatives the equations of motion change nothing
        for operator, counts in off_shell.invariants.items():
            assert counts.get(0, 0) == on_shell.invariants[operator].get(0, 0)

    def test_lower_dimensions(self, model):
        """`ignore_lower_dimension` keeps the operators of the highest
        dimension only, and what it drops is the result for the previous
        dimension."""
        theory = v1_eft(model)
        everything = theory.invariants(model.dimension)
        highest = theory.invariants(model.dimension, ignore_lower_dimension=True)
        lower = theory.invariants(model.dimension - 1)
        for operator, counts in highest.invariants.items():
            for n, count in counts.items():
                assert operator.dimension + n == model.dimension
                assert everything.invariants[operator][n] == count
        assert highest.count(flavors=True) + lower.count(flavors=True) == everything.count(flavors=True)

    def test_conjugate_contents(self, model):
        """A content and its conjugate have the same counts."""
        theory = v1_eft(model)
        invariants = theory.invariants(model.dimension, use_eom=False).invariants
        by_content = {
            frozenset(operator.content.items()): counts
            for operator, counts in invariants.items()
        }
        for operator, counts in invariants.items():
            conjugate = frozenset(
                (field.conjugate, exponent)
                for field, exponent in operator.content.items()
            )
            if conjugate in by_content:
                assert by_content[conjugate] == counts, str(operator)
            else:
                # FL and FR are not each other's `conjugate` attribute
                assert any(
                    field.conjugate not in theory.fields
                    for field in operator.content
                ), str(operator)

    def test_text(self, model):
        theory = v1_eft(model)
        invariants = theory.invariants(model.dimension)
        lines = str(invariants).splitlines() if invariants.count(flavors=True) else []
        entries = [
            (operator, n, count)
            for operator, counts in invariants.invariants.items()
            for n, count in counts.items()
        ]
        assert len(lines) == len(entries)
        for line, (operator, n, count) in zip(lines, entries):
            assert line.endswith(": %d" % count)
            assert line.startswith(str(operator))
            assert (" D" in line[len(str(operator)):]) == (n > 0)

    def test_classes(self, model):
        """`show_by_classes` merges the contents of fields of one class
        and keeps the total."""
        theory = v1_eft(model)
        invariants = theory.invariants(model.dimension)
        classes = {
            field: ("psi" if field.statistics.name == "FERMION" else "phi")
            for field in theory.fields
        }
        text = invariants.show_by_classes(classes)
        lines = text.splitlines() if text else []
        assert sum(int(line.rsplit(": ", 1)[1]) for line in lines) == invariants.count(flavors=True)
        assert len(lines) <= len(str(invariants).splitlines())

    @EXTENDED
    def test_covariants(self, model):
        """The singlets among the covariants are the invariants before
        total derivatives are removed: at least as many, and the same
        without derivatives."""
        theory = v1_eft(model)
        dimension = min(model.dimension, 4)
        covariants = theory.covariants(dimension)
        invariants = theory.invariants(dimension).invariants
        singlets = Counter()
        for key, operators in covariants.covariants.items():
            if _is_singlet_key(key):
                singlets += operators
        for operator, counts in invariants.items():
            for n, count in counts.items():
                assert singlets[(operator, n)] >= count, (str(operator), n)
                if n == 0:
                    assert singlets[(operator, n)] == count
        assert str(covariants)


class TestFlavors:
    """n flavors of a field count as n different fields."""

    NAMES = ["scalar QED", "chiral U(1)", "SU(2) doublet", "QCD"]

    @pytest.mark.parametrize("name", NAMES)
    @pytest.mark.parametrize("flavors", [2, pytest.param(3, marks=pytest.mark.extended)])
    def test_flavors_are_copies(self, name, flavors):
        from basisgen import Field

        model = BY_NAME[name]
        base = v1_eft(model)
        dimension = min(model.dimension, 5)

        def copy(field, suffix, n):
            return Field(
                field.name.replace("*", "") + suffix, field.lorentz_irrep,
                field.internal_irrep, field.charges, field.statistics,
                field.dimension, number_of_flavors=n,
            )

        originals = [field for field in base.fields if not field.is_conjugate]
        with_flavors, copies = [], []
        for field in originals:
            flavored = copy(field, "", flavors)
            with_flavors.append(flavored)
            if field.conjugate in base.fields and field.conjugate != field:
                with_flavors.append(flavored.conjugate)
            for index in range(flavors):
                one = copy(field, str(index), 1)
                copies.append(one)
                if field.conjugate in base.fields and field.conjugate != field:
                    copies.append(one.conjugate)
        first = EFT(model.algebra, with_flavors).invariants(dimension, use_eom=False)
        second = EFT(model.algebra, copies).invariants(dimension, use_eom=False)
        assert first.count(flavors=True) == second.count(flavors=True) > 0


class TestOperators:
    @staticmethod
    def theory():
        return v1_eft(BY_NAME["scalar QED"])

    def test_products_and_powers(self):
        phi = next(field for field in self.theory().fields if field.name == "phi")
        conjugate = phi.conjugate
        product = phi * conjugate
        assert isinstance(product, FieldContent)
        assert product == FieldContent(Counter({phi: 1, conjugate: 1}))
        assert (phi ** 2) * (conjugate ** 2) == FieldContent(Counter({phi: 2, conjugate: 2}))
        assert product.is_neutral and not (phi ** 2).is_neutral
        assert product.dimension == 2

    def test_contents_are_enumerated_once(self):
        """phi, phi* of dimension 1 and BL, BR of dimension 2."""
        operators = list(self.theory().operators(6))
        assert len(operators) == len(set(operators))
        expected = sum(
            1
            for a, b, c, d in itertools.product(range(7), repeat=4)
            if a + b + 2 * c + 2 * d <= 6
        )
        assert len(operators) == expected
