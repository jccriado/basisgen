"""Explicit bases: copies, options and filters."""

import copy
import pickle

import pytest

import basisgen as bg
from basisgen import standard_model as sm
from basisgen.explicit import SlotList


def scalar_eft():
    s = bg.Field("s", bg.scalar, number_of_flavors=2)
    return bg.EFT(None, [s])


@pytest.mark.parametrize("copier", [lambda x: pickle.loads(pickle.dumps(x)), copy.deepcopy])
def test_copies_of_a_basis(copier):
    """Pickle and deepcopy round trips give the same basis, before and
    after its text is made."""
    for basis in [scalar_eft().green_basis(6), sm.smeft(1).green_basis(5)]:
        fresh = copier(basis)
        text = str(basis)
        assert str(fresh) == text
        assert str(copier(basis)) == text
        assert fresh.count(flavors=True) == basis.count(flavors=True)
        assert fresh.options == basis.options


def test_copies_of_a_slot_list():
    s = scalar_eft().fields[0]
    slot_list = SlotList([(s, 1), (s, 0)])
    for copied in [pickle.loads(pickle.dumps(slot_list)), copy.deepcopy(slot_list)]:
        assert copied == slot_list and type(copied) is SlotList


def multiply(first, second):
    """Product in the group algebra (first after second)."""
    out = {}
    for p, a in first.items():
        for q, b in second.items():
            composed = tuple(p[q[i]] for i in range(len(p)))
            out[composed] = out.get(composed, 0) + a * b
    return {key: value for key, value in out.items() if value}


@pytest.mark.parametrize("n", range(1, 7))
def test_symmetrizer_factors(n):
    """The factors of a symmetrizer multiply to it."""
    from basisgen.statistics_reduction import (
        integer_partitions, structure_symmetrizer, symmetrizer_factors, symmetrizer_terms,
    )

    for shape in integer_partitions(n):
        product = {tuple(range(n)): 1}
        for factor in symmetrizer_factors(shape):
            terms = {}
            for permutation, coefficient in factor:
                terms[permutation] = terms.get(permutation, 0) + coefficient
            product = multiply(product, terms)
        assert product == structure_symmetrizer(shape)
        assert symmetrizer_terms(shape) == len(structure_symmetrizer(shape))


def test_factored_symmetrizers_give_the_same_basis(monkeypatch):
    """The symmetrizers as products of factors and as sums give the same
    bases (mixed shapes, gauge structures, IBP and without it)."""
    from basisgen import statistics_reduction

    G = bg.algebra("SU2")
    W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"), number_of_flavors=3)
    H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [1/2], number_of_flavors=3)
    eft = bg.EFT(G, [W, H, H.conjugate])
    scalars = [H**3 * H.conjugate**3, H**2 * H.conjugate**2]

    def bases():
        return [
            eft.green_basis(8, content_filter=[W**4, W**3]).to_text(),
            eft.green_basis(6, content_filter=scalars).to_text(),
            eft.green_basis(6, content_filter=[W**3] + scalars, ibp=False).to_text(),
        ]

    monkeypatch.setattr(statistics_reduction, "FACTORED_SYMMETRIZER_TERMS", 10**9)
    direct = bases()
    monkeypatch.setattr(statistics_reduction, "FACTORED_SYMMETRIZER_TERMS", 0)
    assert bases() == direct


@pytest.mark.parametrize("n", [8, 10])
def test_many_identical_flavored_fields(n):
    """s^n with two flavors (factorial in n before the factored
    symmetrizers): one operator, symmetric, with n + 1 components."""
    s = bg.Field("s", bg.scalar, number_of_flavors=2)
    basis = bg.EFT(None, [s]).green_basis(n, content_filter=s**n)
    assert basis.count() == 1
    assert basis.count(flavors=True) == n + 1


def smeft_fields():
    eft = sm.smeft(1)
    return eft, {field.name: field for field in eft.fields}


def test_content_filter_builds_only_the_contents():
    """A content filter of contents gives the same basis as the function,
    in the order of the EFT's contents, without the other contents."""
    eft, f = smeft_fields()
    phi, phic, W = f["phi"], f["phi*"], f["W"]
    contents = [W**2 * phi * phic, phic**2 * phi**2, phi * phic, phi * phic]
    wanted = [content._to_content() for content in contents]
    by_function = eft.green_basis(8, content_filter=lambda content: content in wanted)
    by_list = eft.green_basis(8, content_filter=contents)
    assert list(by_list) == list(by_function)
    assert str(by_list) == str(by_function)
    # in the order of the EFT, whatever the order of the list
    assert [str(key[0]) for key in by_list][:1] == ["phi phi*"]
    # a content above the maximum dimension has no operators
    assert eft.green_basis(4, content_filter=phi**3 * phic**3).count() == 0
    assert eft.green_basis(6, content_filter=phi**3 * phic**3).count() == 1


def test_content_filter_is_fast():
    """The cost does not depend on the rest of the EFT (it enumerated
    all the contents of the SMEFT before)."""
    import time

    eft, f = smeft_fields()
    start = time.time()
    basis = eft.green_basis(12, content_filter=f["phi"] * f["phi*"])
    assert basis.count() == 6
    assert time.time() - start < 5


def test_content_filter_refuses_foreign_and_charged_contents():
    eft, f = smeft_fields()
    X = bg.Field("X", bg.scalar)
    with pytest.raises(ValueError, match="not in the EFT: X"):
        eft.green_basis(6, content_filter=X**2)
    with pytest.raises(ValueError, match="not in the EFT"):
        eft.green_basis(6, content_filter=[f["phi"] * f["phi*"], X**2])
    with pytest.raises(ValueError, match="not neutral"):
        eft.green_basis(6, content_filter=f["phi"]**2)
    with pytest.raises(ValueError, match="not neutral"):
        eft.green_basis(6, content_filter=f["phi"])
    with pytest.raises(TypeError, match="content_filter"):
        eft.green_basis(6, content_filter=3)


@pytest.mark.parametrize("options, error, message", [
    (dict(max_gamma_rank=-1), ValueError, "max_gamma_rank"),
    (dict(max_gamma_rank=1.5), TypeError, "max_gamma_rank"),
    (dict(max_gamma_rank=True), TypeError, "max_gamma_rank"),
    (dict(max_epsilons=2), ValueError, "max_epsilons"),
    (dict(max_epsilons=True), TypeError, "max_epsilons"),
    (dict(ignore_lower_dimension="False"), TypeError, "ignore_lower_dimension"),
    (dict(reduce_statistics="yes"), TypeError, "reduce_statistics"),
    (dict(ibp=1), TypeError, "ibp"),
])
def test_options_are_validated_eagerly(options, error, message):
    """Also in a theory without fermions, and at a dimension without
    operators."""
    s = bg.Field("s", bg.scalar)
    eft = bg.EFT(None, [s])
    from basisgen.explicit_basis import explicit_operators, green_basis

    for build in (green_basis, explicit_operators):
        with pytest.raises(error, match=message):
            build(eft, 1, **options)


@pytest.mark.parametrize("value", [True, 1.0, 2, 0, "1"])
def test_scheme_signs_are_plus_or_minus_one(value):
    with pytest.raises(ValueError, match="eta"):
        bg.Scheme(eta=value)
    with pytest.raises(ValueError, match="epsilon"):
        bg.Scheme(epsilon=value)
    assert bg.Scheme(eta=1, epsilon=1).eta == 1


def test_repr_grammar():
    s = bg.Field("s", bg.scalar)
    eft = bg.EFT(None, [s])
    assert repr(eft.green_basis(2, content_filter=s**2)) == "<ExplicitBasis: 1 operator in 1 class>"
    assert repr(eft.green_basis(4)) == "<ExplicitBasis: 5 operators in 5 classes>"


def test_a_class_is_a_list_of_its_operators():
    """`basis[key]` (as the docstring says) is a list with the operators of
    the class before the hermitian combinations."""
    from basisgen.explicit_basis import ContentOperators

    eft, f = smeft_fields()
    phi, phic = f["phi"], f["phi*"]
    basis = eft.green_basis(6, content_filter=phi**2 * phic**2)
    (item,) = basis[phi**2 * phic**2, 2]
    assert isinstance(item, ContentOperators)
    assert item.count() == basis.count(by_class=True)[phi**2 * phic**2, 2] == 4
    assert "+ h.c." in str(basis) and "+ h.c." not in item.to_text()
