"""Every option of `EFT.explicit_operators`, in all combinations, on small
models: the bases can be generated, printed and serialized; their 4D rank
is the v1 count whenever the options keep a 4D-complete set; and the
options are nested as documented (more epsilon tensors, higher gamma
ranks, BMHV: more operators; IBP: fewer)."""

import itertools
import warnings

import pytest

from basisgen.explicit import Gamma5Scheme, Scheme, slot_lists
from basisgen.explicit_basis import ExplicitBasis
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.serialization import invariance_errors, validate

from test.extended import pipeline
from test.extended.common import case
from test.extended.zoo import BY_NAME
from test.lorentz4d import count_4d_with_ibp, count_4d_with_statistics

MODELS = [
    ("chiral U(1)", 5, False), ("SU(2) fermions", 5, False), ("QED", 6, True), ("scalar QED", 6, True),
    ("abelian vectors", 4, True), ("SU(2) doublet", 6, True), ("QCD", 5, True),
    ("real scalar and neutral fermions", 5, True), ("leptoquark", 4, True), ("SU(2) vector triplet", 4, True),
    ("SU(2) Dirac doublet and triplet", 5, True), ("SU(3) chiral", 5, True),
]
POLICIES = list(EpsilonPolicy)
SCHEMES = {
    "NDR": Scheme.NDR_4D,
    "BMHV": Scheme.BMHV_4D,
    "NDR eta=+1": Scheme(eta=1, epsilon=-1),
    "BMHV eta=+1": Scheme(gamma5=Gamma5Scheme.BMHV, eta=1, epsilon=-1),
}


def generate(name, dimension, **options):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return BY_NAME[name].eft.explicit_operators(dimension, **options)


def parameters(basis):
    """{(content, derivatives): number of parameters}; without statistics
    and IBP (slots distinguishable, no flavor symmetry to count the
    components with), the number of operators."""
    if not basis.options["reduce_statistics"] and not basis.options["ibp"]:
        with pytest.raises(ValueError, match="statistics"):
            basis.count(flavors=True)
        return {(str(operator), n): count for (operator, n), count in basis.count(by_class=True).items()}
    return {
        (str(operator), n): sum(item.count(flavors=True) for item in items)
        for (operator, n), items in basis.items()
    }


def at_most(first, second):
    return all(count <= second.get(key, 0) for key, count in first.items())


@pytest.mark.parametrize("name, dimension", [case(name, dim, ext=ext, id=name) for name, dim, ext in MODELS])
class TestOptions:
    @pytest.mark.parametrize("ibp", [True, False])
    @pytest.mark.parametrize("reduce_statistics", [True, False])
    def test_all_combinations(self, name, dimension, ibp, reduce_statistics):
        """Every scheme, policy and number of epsilons: generation, text,
        LaTeX, documents; the nesting of the options."""
        results = {}
        for (label, scheme), policy, max_epsilons in itertools.product(SCHEMES.items(), POLICIES, (0, 1)):
            basis = generate(name, dimension, scheme=scheme, epsilon_policy=policy, max_epsilons=max_epsilons,
                             ibp=ibp, reduce_statistics=reduce_statistics)
            assert isinstance(basis, ExplicitBasis) and basis.count() > 0
            assert basis.options["scheme"] == scheme and basis.options["ibp"] == ibp
            assert sum(basis.count(by_class=True).values()) == basis.count() <= sum(parameters(basis).values())
            assert basis.to_text() and basis.to_latex()
            results[label, policy, max_epsilons] = parameters(basis)
            if (policy, max_epsilons) in ((EpsilonPolicy.MATCHMAKER, 1), (EpsilonPolicy.NEVER, 0)):
                doc = basis.to_document()
                assert validate(doc) == []
                assert invariance_errors(doc) == []
                assert doc["conventions"]["gamma5"] == label.split()[0]
                if ibp and reduce_statistics:
                    hermitian = basis.to_document(hermiticity=True)
                    assert pipeline.document_errors(basis, hermitian, reality=label == "NDR") == []
                else:
                    with pytest.raises(ValueError):
                        basis.to_document(hermiticity=True)
        for label in SCHEMES:
            never = results[label, EpsilonPolicy.NEVER, 1]
            for policy in POLICIES:
                # no epsilon allowed: the policy does not matter
                assert results[label, policy, 0] == never
            bosonic = results[label, EpsilonPolicy.BOSONIC_ONLY, 1]
            matchmaker = results[label, EpsilonPolicy.MATCHMAKER, 1]
            everywhere = results[label, EpsilonPolicy.EVERYWHERE, 1]
            assert at_most(never, bosonic) and at_most(bosonic, matchmaker) and at_most(matchmaker, everywhere)
        for policy, max_epsilons in itertools.product(POLICIES, (0, 1)):
            ndr, bmhv = results["NDR", policy, max_epsilons], results["BMHV", policy, max_epsilons]
            assert at_most(ndr, bmhv)
            # both signs eta are those of a C matrix in 4D: the same counts
            # in NDR. Not in BMHV: psi^T C gamma^mu P_L D_mu psi, which is
            # evanescent, is symmetric in flavor for eta = -1 and
            # antisymmetric for eta = +1 (`test_pitfalls`); only the
            # classes without two fermions of one field must agree
            assert results["NDR eta=+1", policy, max_epsilons] == ndr
            other = results["BMHV eta=+1", policy, max_epsilons]
            assert set(other) == set(bmhv)
            assert {key: n for key, n in other.items() if "^" not in key[0]} == {
                key: n for key, n in bmhv.items() if "^" not in key[0]}

    def test_ibp_and_statistics_reduce(self, name, dimension):
        plain = parameters(generate(name, dimension, ibp=False, reduce_statistics=False))
        statistics = parameters(generate(name, dimension, ibp=False, reduce_statistics=True))
        ibp = parameters(generate(name, dimension, ibp=True, reduce_statistics=False))
        both = parameters(generate(name, dimension, ibp=True, reduce_statistics=True))
        # (`plain` counts the monomials, one per distribution of the
        # derivatives among identical fields, the others parameters:
        # comparable for one flavor only. `ibp` without statistics takes
        # the slots of identical fields as distinguishable, and can have
        # more than `plain`: `test_pitfalls`)
        one_flavor = all(field.number_of_flavors == 1 for field in BY_NAME[name].eft.fields)
        if one_flavor:
            assert at_most(statistics, plain)
        assert at_most(both, statistics) and at_most(both, ibp)
        for (content, n), count in both.items():
            if n == 0:  # no total derivatives without derivatives
                assert count == statistics[content, n]

    def test_gamma_ranks(self, name, dimension):
        previous = {}
        for max_rank in (0, 1, 2, 3, 4, 5, 6):
            current = parameters(generate(name, dimension, ibp=True, max_gamma_rank=max_rank))
            assert at_most(previous, current)
            previous = current
        default = parameters(generate(name, dimension, ibp=True))
        assert default == parameters(generate(name, dimension, ibp=True, max_gamma_rank=4))

    def test_ignore_lower_dimension(self, name, dimension):
        for ibp in (True, False):
            full = generate(name, dimension, ibp=ibp)
            top = generate(name, dimension, ibp=ibp, ignore_lower_dimension=True)
            expected = {
                key: count for key, count in parameters(full).items()
                if any(str(op) == key[0] and n == key[1] and op.dimension + n == dimension for op, n in full)
            }
            assert parameters(top) == expected
            assert all(op.dimension + n == dimension for op, n in top)

    def test_lower_dimensions_are_contained(self, name, dimension):
        full = parameters(generate(name, dimension, ibp=True))
        lower = parameters(generate(name, dimension - 1, ibp=True))
        assert lower.items() <= full.items()
        half = parameters(generate(name, dimension - 0.5, ibp=True))
        assert lower.items() <= half.items() <= full.items()

    def test_content_filter_and_progress(self, name, dimension):
        full = generate(name, dimension, ibp=True)
        calls = []
        two = generate(name, dimension, ibp=True, content_filter=lambda op: sum(op.content.values()) == 2,
                       progress=lambda done, total: calls.append((done, total)))
        assert two and all(sum(op.content.values()) == 2 for op, _ in two)
        assert parameters(two).items() <= parameters(full).items()
        total = calls[-1][1]
        assert calls == [(done, total) for done in range(total + 1)]
        assert generate(name, dimension, content_filter=lambda op: False) == {}

    def test_green_basis_defaults(self, name, dimension):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            green = BY_NAME[name].eft.green_basis(dimension)
        explicit = generate(name, dimension, ibp=True, epsilon_policy=EpsilonPolicy.MATCHMAKER)
        assert parameters(green) == parameters(explicit)
        assert green.options["epsilon_policy"] == EpsilonPolicy.MATCHMAKER
        assert green.options["ibp"] and green.options["reduce_statistics"]

    @pytest.mark.parametrize("policy", [EpsilonPolicy.EVERYWHERE, EpsilonPolicy.MATCHMAKER,
                                        EpsilonPolicy.BOSONIC_ONLY])
    @pytest.mark.parametrize("scheme", ["NDR", "BMHV"])
    def test_rank_in_four_dimensions(self, name, dimension, scheme, policy):
        """With any epsilon policy but NEVER, in both schemes, with and
        without IBP: the 4D rank is the v1 count."""
        model = BY_NAME[name]
        options = dict(scheme=SCHEMES[scheme], epsilon_policy=policy)
        for operator, n in model.contents(dimension):
            if policy != EpsilonPolicy.EVERYWHERE and not pipeline.has_fermions(operator):
                # bosonic operators: the three policies are the same
                continue
            assert count_4d_with_ibp(operator, n, **options) == pipeline.v1_count_with_ibp(operator, n), (
                str(operator), n)
            actual = sum(count_4d_with_statistics(slots, **options) for slots in slot_lists(operator, n))
            assert actual == pipeline.v1_count_with_statistics(operator, n), (str(operator), n)

    def test_without_epsilon_the_parity_odd_operators_are_missing(self, name, dimension):
        """NEVER is not complete in 4D: its rank is at most the v1 count,
        and smaller for some content of the models with field strengths."""
        model = BY_NAME[name]
        missing = 0
        for operator, n in model.contents(dimension):
            expected = pipeline.v1_count_with_ibp(operator, n)
            actual = count_4d_with_ibp(operator, n, epsilon_policy=EpsilonPolicy.NEVER)
            assert actual <= expected
            missing += expected - actual
        strengths = any(field.lorentz.is_field_strength for field in model.eft.fields)
        if strengths and not any(field.lorentz.is_spinor for field in model.eft.fields):
            assert missing


class TestBadOptions:
    def test_values(self):
        eft = BY_NAME["QED"].eft
        for options in (dict(epsilon_policy="sometimes"), dict(max_epsilons=2), dict(max_epsilons=-1),
                        dict(no_such_option=1)):
            with pytest.raises((ValueError, TypeError)):
                eft.explicit_operators(4, **options)
        with pytest.raises(ValueError):
            Scheme(eta=0)
        with pytest.raises(ValueError):
            Scheme(epsilon=2)

    def test_policy_names(self):
        eft = BY_NAME["QED"].eft
        for policy in EpsilonPolicy:
            assert parameters(eft.explicit_operators(5, epsilon_policy=policy.value)) == parameters(
                eft.explicit_operators(5, epsilon_policy=policy))

    def test_nothing_below_the_lowest_dimension(self):
        eft = BY_NAME["QED"].eft
        for dimension in (0, 1, 2.5, -3):
            assert eft.explicit_operators(dimension, ibp=True) == {}
