"""End to end, over the zoo of models: the operators that v2 builds
against the v1 counts.

For every neutral field content of a model (also those for which v2
builds nothing) and number of derivatives:

- the gauge structures are as many as the invariants of the product of
  the irreps, and they are linearly independent;
- the operators, evaluated in 4D with explicit gamma matrices (an
  over-complete basis in d dimensions has 4D-redundant operators), have
  the rank that v1 counts, with the statistics of identical fields and
  modulo total derivatives;
- the basis has at least that many parameters, and exactly that many
  when nothing in the content can be evanescent.
"""

import numpy as np
from collections import Counter
from fractions import Fraction

import pytest

from basisgen.explicit import Scheme, slot_lists
from basisgen.gauge_structures import gauge_structures
from basisgen.lorentz_structures import EpsilonPolicy

from test.extended import pipeline
from test.extended.common import EXTENDED
from test.extended.zoo import BY_NAME, model_cases
from test.lorentz4d import count_4d_with_ibp, count_4d_with_statistics, on_shell_count


def parameters(basis):
    return {key: sum(item.count(flavors=True) for item in items) for key, items in basis.items()}


@pytest.mark.parametrize("model", model_cases())
class TestCounts:
    def test_gauge_structures(self, model):
        checked = 0
        for operator, _ in model.contents():
            for slots in slot_lists(operator, 0):
                structures = gauge_structures(slots)
                assert len(structures) == pipeline.gauge_singlets(slots), str(operator)
                checked += 1
        assert checked

    def test_rank_against_v1(self, model):
        """4D rank of the operators modulo total derivatives, with
        statistics, against v1 (with the epsilon tensor in every
        structure: the 4D-complete set)."""
        for operator, n in model.contents():
            expected = pipeline.v1_count_with_ibp(operator, n)
            actual = count_4d_with_ibp(operator, n, epsilon_policy=EpsilonPolicy.EVERYWHERE)
            assert actual == expected, (str(operator), n)

    def test_basis_against_v1(self, model):
        """The Green's basis (default options) has every class that v1
        counts, with at least as many parameters."""
        counts = parameters(model.basis())
        total = 0
        for operator, n in model.contents():
            expected = pipeline.v1_count_with_ibp(operator, n)
            actual = counts.get((operator, n), 0)
            assert actual >= expected, (str(operator), n)
            total += actual
            if not pipeline.has_fermions(operator) and pipeline.n_fields(operator) + n <= 4:
                # bosons with few indices: no evanescent structures; the
                # MATCHMAKER policy keeps every epsilon here
                assert actual == expected, (str(operator), n)
        assert total == model.basis().count(flavors=True)

    @EXTENDED
    @pytest.mark.parametrize("policy", [EpsilonPolicy.BOSONIC_ONLY, EpsilonPolicy.MATCHMAKER])
    def test_rank_of_other_policies(self, model, policy):
        """Without epsilon tensors in the fermionic operators (gamma^(3),
        gamma^(4) take their place) the operators are still complete in
        4D."""
        for operator, n in model.contents():
            if not pipeline.has_fermions(operator):
                continue
            expected = pipeline.v1_count_with_ibp(operator, n)
            assert count_4d_with_ibp(operator, n, epsilon_policy=policy) == expected, (str(operator), n)

    @EXTENDED
    def test_rank_bmhv(self, model):
        """BMHV keeps more structures; in 4D, where gamma5 is a matrix,
        they add nothing."""
        for operator, n in model.contents():
            if not pipeline.has_fermions(operator):
                continue
            expected = pipeline.v1_count_with_ibp(operator, n)
            actual = count_4d_with_ibp(
                operator, n, scheme=Scheme.BMHV_4D, epsilon_policy=EpsilonPolicy.EVERYWHERE)
            assert actual == expected, (str(operator), n)

    @EXTENDED
    def test_rank_without_ibp(self, model):
        """Statistics only: 4D rank of the operators of each distribution
        of the derivatives, against v1 with total derivatives."""
        for operator, n in model.contents():
            expected = pipeline.v1_count_with_statistics(operator, n)
            actual = sum(
                count_4d_with_statistics(slots, epsilon_policy=EpsilonPolicy.EVERYWHERE)
                for slots in slot_lists(operator, n)
            )
            assert actual == expected, (str(operator), n)

    def test_on_shell_against_v1(self, model):
        """v1's default counts use the equations of motion. The explicit
        operators, evaluated on massless on-shell kinematics in 4D
        (amplitudes), have that rank."""
        for operator, n in model.contents():
            if pipeline.n_fields(operator) < 3:
                continue  # no two-point amplitudes: v1 counts the quadratic terms
            expected = pipeline.v1_on_shell_count(operator, n)
            actual = on_shell_count(operator, n, epsilon_policy=EpsilonPolicy.EVERYWHERE)
            assert actual == expected, (str(operator), n)

    def test_in_4D_against_v1(self, model):
        """The Green's basis in 4D (`ExplicitBasis.in_4D`) has v1's count
        without the equations of motion, and on shell v1's count with
        them."""
        off_shell = model.basis().in_4D().count(flavors=True, by_class=True)
        on_shell = model.basis().in_4D(on_shell=True).count(flavors=True, by_class=True)
        for operator, n in model.contents():
            key = (operator, n)
            assert off_shell.get(key, 0) == pipeline.v1_count_with_ibp(operator, n), key
            assert on_shell.get(key, 0) == pipeline.v1_on_shell_count(operator, n), key

    def test_flavor_numbers(self, model):
        """count() does not depend on the number of flavors beyond 'one or
        more'; count(flavors=True) grows with it and is count() for one
        flavor of everything."""
        basis = model.basis()
        assert basis.count() <= basis.count(flavors=True)
        if all(field.number_of_flavors == 1 for field in model.eft.fields):
            for items in basis.values():
                for item in items:
                    assert item.count() == item.count(flavors=True)

    def test_field_order_and_names(self, model):
        """The basis does not depend on the order in which the fields are
        given or on their names (which fix the internal ordering): the
        same classes with the same numbers of operators and parameters,
        and a valid hermitian document."""
        from test.extended.fields import model as build

        names = sorted(spec[0] for spec in model.specs)
        new_name = {name: "N" + chr(ord("z") - index) for index, name in enumerate(names)}
        old_name = {new: old for old, new in new_name.items()}
        specs = [(new_name[spec[0]],) + tuple(spec[1:]) for spec in reversed(model.specs)]
        renamed, _ = build(model.group, specs)
        other = pipeline.quiet(renamed.green_basis, model.dimension)

        def signature(basis, rename):
            out = {}
            for (operator, n), items in basis.items():
                key = (frozenset(
                    ((rename(field.base_name), field.is_conjugate), exponent)
                    for field, exponent in operator.content.items()
                ), n)
                out[key] = (sum(item.count() for item in items),
                            sum(item.count(flavors=True) for item in items))
            return out

        assert signature(model.basis(), lambda name: name) == signature(other, old_name.get)

        def kinds(doc, rename):
            real = {field["name"] for field in doc["model"]["fields"] if field.get("self_conjugate")}
            out = Counter()
            for cls in doc["classes"]:
                key = frozenset(
                    (rename(entry["field"]), entry["conjugate"], entry["multiplicity"])
                    for entry in cls["content"]
                )
                conjugate = frozenset(
                    (rename(entry["field"]), entry["conjugate"] == (entry["field"] in real),
                     entry["multiplicity"])
                    for entry in cls["content"]
                )
                for op in cls["operators"]:
                    out[frozenset({key, conjugate})] += pipeline.operator_parameters(op)
            return out

        # the real parameters of each class together with its conjugate
        # class. Which of the two classes carries them, and how they are
        # split into hermitian operators and pairs O, O^dagger, can depend
        # on the order (H* T D H V: one pair, or two hermitian operators)
        other_doc = pipeline.quiet(other.to_document, hermiticity=True)
        assert kinds(model.document(), lambda name: name) == kinds(other_doc, old_name.get)
        assert pipeline.document_errors(other, other_doc) == []


# Flavors: n flavors of a field against n fields with the same quantum numbers

FLAVOR_CASES = [
    # (group, kind, Dynkin labels, charges, real, other fields, dimension, flavors, extended)
    ("", "S", "", (), True, [], 4, 2, False),
    ("", "S", "", (1,), False, [], 4, 2, False),
    ("SU2", "S", "1", (half := __import__("fractions").Fraction(1, 2),), False, [], 4, 2, False),
    ("", "L", "", (1,), False, [("phi", "S", "", (2,))], 5, 2, False),
    ("", "D", "", (1,), False, [], 6, 2, True),
    ("SU2", "L", "1", (half,), False, [("H", "S", "1", (half,))], 5, 2, True),
    ("SU2", "S", "2", (), True, [], 4, 3, True),
    ("SU3", "L", "1 0", (), False, [], 6, 3, True),
    ("SU3", "S", "1 0", (), False, [], 4, 3, True),
    ("", "V", "", (), True, [], 4, 2, True),
    ("SU2", "S", "1", (half,), False, [], 6, 2, True),
    ("SO5", "S", "1 0", (), True, [], 4, 2, True),
    ("", "L", "", (), False, [], 6, 2, True),
]


@pytest.mark.parametrize("group, kind, labels, charges, real, others, dimension, flavors", [
    pytest.param(*entry[:8], marks=[EXTENDED] if entry[8] else [],
                 id="%s %s[%s] x%d d%d" % (entry[0] or "U1", entry[1], entry[2], entry[7], entry[6]))
    for entry in FLAVOR_CASES
])
def test_flavors_are_copies(group, kind, labels, charges, real, others, dimension, flavors):
    """The parameters of a basis with n flavors of a field are those of
    the basis with n distinct fields of the same quantum numbers."""
    from test.extended.fields import model as build

    flavored, _ = build(group, [("f", kind, labels, charges, flavors, real)] + others)
    copies, _ = build(group, [("f%d" % i, kind, labels, charges, 1, real) for i in range(flavors)] + others)
    first = pipeline.quiet(flavored.green_basis, dimension)
    second = pipeline.quiet(copies.green_basis, dimension)
    assert first.count(flavors=True) == second.count(flavors=True)
    assert first.count() <= second.count()


# The same theory declared in two ways

def _totals(group, specs, dimension):
    """(operators, parameters) per (number of fields, derivatives)."""
    from test.extended.fields import model as build

    eft, _ = build(group, specs)
    basis = pipeline.quiet(eft.green_basis, dimension)
    out = Counter()
    for (operator, n), items in basis.items():
        key = (sum(operator.content.values()), n)
        out[key] += sum(item.count(flavors=True) for item in items)
    return dict(out)


class TestEquivalentDeclarations:
    @pytest.mark.parametrize("group, labels", [
        ("", ""), ("SU2", "2"), pytest.param("SU3", "1 1", marks=pytest.mark.extended),
    ])
    def test_complex_field_is_two_real_fields(self, group, labels):
        """A complex field without charges in a real irrep is two real
        fields: phi = (a + i b) / sqrt(2)."""
        complex_ = _totals(group, [("phi", "S", labels)], 4)
        real = _totals(group, [("a", "S", labels, (), 2, True)], 4)
        assert complex_ == real

    @pytest.mark.parametrize("factor", [3, Fraction(1, 7), -1, 0.5])
    @pytest.mark.parametrize("name", ["scalar QED", "chiral U(1)", "U(1) x U(1)",
                                      pytest.param("fractional charges", marks=pytest.mark.extended),
                                      pytest.param("standard model, one flavor", marks=pytest.mark.extended)])
    def test_charge_normalization(self, name, factor):
        """Only the ratios of the U(1) charges matter (as integers,
        fractions or floats)."""
        model = BY_NAME[name]
        scaled = [
            spec[:3] + (tuple(factor * charge for charge in spec[3]),) + tuple(spec[4:]) if len(spec) > 3 else spec
            for spec in model.specs
        ]
        assert _totals(model.group, scaled, model.dimension) == _totals(model.group, model.specs, model.dimension)

    def test_dirac_field_is_its_chiral_halves(self):
        """In NDR (`test_pitfalls.TestVectorLikeFermions` for BMHV)."""
        others = [("phi", "S", "", (1,)), ("B", "X", "", (0,))]
        dirac = _totals("", [("psi", "D", "", (1,))] + others, 5)
        halves = _totals("", [("psiL", "L", "", (1,)), ("psiR", "R", "", (1,))] + others, 5)
        assert dirac == halves

    @pytest.mark.parametrize("sp4, so5, dimension", [
        ([("phi", "S", "1 0"), ("AA", "X", "2 0")], [("phi", "S", "0 1"), ("AA", "X", "0 2")], 4),
        pytest.param([("phi", "S", "0 1", (), 1, True), ("f", "S", "1 0"), ("psi", "L", "1 0", (), 2)],
                     [("phi", "S", "1 0", (), 1, True), ("f", "S", "0 1"), ("psi", "L", "0 1", (), 2)], 4,
                     marks=pytest.mark.extended),
        pytest.param([("phi", "S", "2 0", (), 1, True), ("f", "S", "1 0")],
                     [("phi", "S", "0 2", (), 1, True), ("f", "S", "0 1")], 4,
                     marks=pytest.mark.extended),
    ])
    def test_sp4_is_so5(self, sp4, so5, dimension):
        """Sp(4) and SO(5) are the same algebra with the two Dynkin labels
        exchanged."""
        assert _totals("Sp4", sp4, dimension) == _totals("SO5", so5, dimension)
