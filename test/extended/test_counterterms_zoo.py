"""BMHV counterterms over the zoo of models with chiral fermions: the
Omega = 1 basis (formal gauge fields), the spurion basis, its identity
limit, the Omega form, and the models written with them."""

import copy
from collections import defaultdict

import pytest
import sympy as sp

from basisgen.counterterms import (
    add_counterterms,
    chern_simons_relations,
    counterterm_basis,
    default_spurion_fields,
    has_gauge_field,
    identity_limit,
    spurion_basis,
)
from basisgen.explicit import Scheme
from basisgen.feynrules import Conventions
from basisgen.ibp import ContentReduction
from basisgen.omega import omega_document
from basisgen.serialization import invariance_errors, validate
from basisgen.theory import free_theory

from test.extended import pipeline
from test.extended.common import EXTENDED, case
from test.extended.zoo import BY_NAME, gauged
from test.lorentz4d import count_4d_with_ibp, momentum_count_with_statistics
from test.test_feynrules import round_trip_errors

# (model, quick)
CHIRAL = [
    ("chiral U(1)", True), ("SU(2) fermions", True), ("U(1) x U(1)", False), ("leptoquark", False),
    ("SU(3) chiral", False), ("SU(2) adjoint fermion", False), ("SU(3) octets", False),
    ("SO(5) fermions", False), ("G2 fermions", False), ("SU(4) fermions", False),
    ("left-right", False), ("complex bidoublet", False), ("SU(5) GUT", False),
    ("Pati-Salam", False), ("standard model, one flavor", False), ("fractional charges", False),
    ("SO(7) fermions", False), ("SO(10) GUT", False),
]
NOT_CHIRAL = ["QED", "QCD", "SU(2) doublet", "real scalar and neutral fermions", "bidoublet"]


def chiral_cases():
    return [case(gauged(BY_NAME[name]), ext=not quick, id=name) for name, quick in CHIRAL]


def bases(model, dimension=4):
    key = (model.name, dimension)
    if key not in bases.cache:
        bases.cache[key] = pipeline.quiet(counterterm_basis, model.eft, dimension), pipeline.quiet(
            spurion_basis, model.eft, dimension)
    return bases.cache[key]


bases.cache = {}


@pytest.mark.parametrize("model", chiral_cases())
class TestCounterterms:
    def test_formal_gauge_fields(self, model):
        counterterms, _ = bases(model)
        record = counterterms.options["counterterms"]
        spurions = default_spurion_fields(model.eft)
        assert record["kind"] == "bmhv_counterterms"
        assert record["spurions"] == [field.name for field in spurions]
        assert {field.lorentz.is_spinor and field.lorentz.chirality.name in "LR" for field in spurions} == {True}
        assert counterterms.options["scheme"] == Scheme.BMHV_4D
        assert counterterms and all(has_gauge_field(operator) for operator, _ in counterterms)
        # at most one formal gauge field per simple factor, and one if some
        # chiral fermion is charged under one
        n_factors = len(model.group.replace("+", "x").split("x")) if model.group else 0
        simple = [entry for entry in record["gauge_fields"] if entry["factor"] not in (None, "U1")]
        charged = any(any(field.internal_irrep.highest_weight.components) for field in spurions)
        assert bool(simple) == charged and len(simple) <= n_factors
        assert len({entry["name"] for entry in record["gauge_fields"]}) == len(record["gauge_fields"])
        assert len({entry["factor"] for entry in simple}) == len(simple)

    def test_documents(self, model):
        for basis in bases(model):
            doc = pipeline.quiet(basis.to_document)
            assert validate(doc) == []
            assert invariance_errors(doc) == []
            assert doc["conventions"]["gamma5"] == "BMHV"
            assert doc["options"]["hermiticity"] is True
            operators = [op for cls in doc["classes"] for op in cls["operators"]]
            assert sum(pipeline.operator_parameters(op) for op in operators) == basis.count(flavors=True)
            gauge = {f["name"] for f in doc["model"]["fields"] if f["lorentz"] == "gauge_field"}
            assert gauge
            for cls in doc["classes"]:
                assert gauge & {item["field"] for item in cls["content"]}

    def test_oracle(self, model):
        """Per content: at least as many operators as their 4D rank
        modulo our total derivatives, which is at least the 4D count in
        momentum space with pure-gauge gauge fields (a lower bound). The
        total derivatives epsilon f F A A, which the reduction of a class
        does not see, are removed as the basis does: those contents are
        compared with the momentum count only."""
        counterterms, _ = bases(model)
        for operator, n in counterterms:
            reduction = ContentReduction(operator, n, scheme=Scheme.BMHV_4D)
            relations = chern_simons_relations(counterterms.eft, reduction)
            if relations:
                reduction = reduction.with_relations(relations)
            ours = sum(sector.multiplicity * sector.n_flavor_components for sector in reduction.sectors())
            assert ours == sum(item.count(flavors=True) for item in counterterms[operator, n])
            rank = count_4d_with_ibp(operator, n, scheme=Scheme.BMHV_4D)
            momentum = momentum_count_with_statistics(operator, n, scheme=Scheme.BMHV_4D)
            if relations:
                assert ours >= momentum, (str(operator), n)
                continue
            assert ours >= rank, (str(operator), n)
            if all(field.number_of_flavors == 1 for field in operator.content):
                assert rank >= momentum, (str(operator), n)

    def test_identity_limit(self, model):
        """The images of the spurion operators at Omega = 1 span the
        Omega = 1 basis, content by content."""
        counterterms, spurions = bases(model)
        try:
            limit = identity_limit(spurions, counterterms)
        except NotImplementedError as error:
            assert "several U(1) charges" in str(error)
            pytest.skip(str(error))
        assert len(limit) == spurions.count()
        images = defaultdict(list)
        for image in limit.values():
            for target in {key[:3] for key in image}:
                images[target].append({key[3]: value for key, value in image.items() if key[:3] == target})
        for (operator, n), (item,) in counterterms.items():
            for sector in item.sectors:
                rows = [
                    [image.get(representative, 0) for representative in sector.representatives]
                    for image in images[(operator, n, sector.shapes)]
                ]
                rank = sp.Matrix(rows).rank() if rows else 0
                assert rank == len(sector.representatives), (str(operator), n)

    def test_omega_documents(self, model):
        _, spurions = bases(model)
        doc = pipeline.quiet(spurions.to_document)
        ids = [op["id"] for cls in doc["classes"] for op in cls["operators"]]
        for unitary in (True, False):
            try:
                omega = omega_document(doc, unitary=unitary)
            except NotImplementedError as error:
                # the Omega form needs the generators of the fermions'
                # representations, which the documents have for the
                # (anti)fundamental of SU(N) only
                assert "has no generators" in str(error)
                pytest.skip(str(error))
            assert validate(omega) == []
            record = omega["options"]["counterterms"]
            assert (record["form"], record["unitary"]) == ("omega", unitary)
            # the classes with one content in Omega are merged: the same
            # operators, in another order
            assert sorted(op["id"] for cls in omega["classes"] for op in cls["operators"]) == sorted(ids)
            with pytest.raises(ValueError, match="already"):
                omega_document(omega)
        counterterms, _ = bases(model)
        with pytest.raises(ValueError, match="not a spurion basis"):
            omega_document(pipeline.quiet(counterterms.to_document))

    def test_models_with_counterterms(self, model):
        """The counterterms added to the theory of the model, and the
        FeynRules text of every operator of the result."""
        base = copy.deepcopy(model.document(4))
        base["theory"] = free_theory(base)
        for basis in bases(model):
            doc = pipeline.quiet(basis.to_document)
            merged = add_counterterms(base, doc)
            assert validate(merged) == []
            added = {op["id"] for cls in doc["classes"] for op in cls["operators"]}
            terms = {term["operator"] for term in merged["theory"]["terms"]}
            assert terms - {term["operator"] for term in base["theory"]["terms"]} <= added
            conventions = Conventions.generic(merged)
            if any(len(terms) > 1 for terms in conventions.gauge_fields.values()):
                continue  # combinations of U(1)s: not evaluated by test/feynrules_eval.py
            try:
                errors = round_trip_errors(merged, conventions)
            except NotImplementedError as error:
                assert "conjugate" in str(error)
                pytest.skip("FeynRules output: %s" % error)
            assert errors[:3] == []

    @EXTENDED
    @pytest.mark.parametrize("dimension", [2, 3])
    def test_lower_dimensions(self, model, dimension):
        full, _ = bases(model)
        lower, lower_spurions = bases(model, dimension)
        for key, items in lower.items():
            assert sum(i.count() for i in items) == sum(i.count() for i in full[key])
        assert all(operator.dimension + n <= dimension for operator, n in lower_spurions)


class TestRepeatedFactors:
    """A group with two equal simple factors: SU(2)_L x SU(2)_R."""

    @staticmethod
    def bases():
        from test.extended.fields import model as build

        eft, _ = build("SU2 x SU2", [
            ("lL", "L", "1 0", (-1,)), ("lR", "R", "0 1", (-1,)), ("WL", "X", "2 0"), ("WR", "X", "0 2"),
        ])
        return pipeline.quiet(counterterm_basis, eft, 4), pipeline.quiet(spurion_basis, eft, 4)

    def test_gauge_fields(self):
        counterterms, _ = self.bases()
        record = counterterms.options["counterterms"]["gauge_fields"]
        assert [entry["name"] for entry in record][:2] == ["WL", "WR"]

    def test_gauge_factors(self):
        counterterms, _ = self.bases()
        doc = pipeline.quiet(counterterms.to_document)
        factors = [factor["id"] for factor in doc["model"]["gauge"]["factors"]]
        assert len(set(factors)) == 2
        gauge = [field for field in doc["model"]["fields"] if field["lorentz"] == "gauge_field" and field["gauge"]]
        assert len(gauge) == 2
        for field in gauge:
            (index_type,) = field["gauge"]
            assert index_type.startswith(field["gauge_factor"] + "_")
        assert sorted(field["gauge_factor"] for field in gauge) == sorted(factors)

    def test_identity_limit(self):
        counterterms, spurions = self.bases()
        assert len(identity_limit(spurions, counterterms)) == spurions.count()

    def test_feynrules(self):
        from test.extended.fields import model as build

        eft, _ = build("SU2 x SU2", [
            ("lL", "L", "1 0", (-1,)), ("lR", "R", "0 1", (-1,)), ("WL", "X", "2 0"), ("WR", "X", "0 2"),
        ])
        base = pipeline.quiet(eft.green_basis, 4).to_document(hermiticity=True)
        base["theory"] = free_theory(base)
        counterterms, _ = self.bases()
        merged = add_counterterms(base, pipeline.quiet(counterterms.to_document))
        assert validate(merged) == []
        assert round_trip_errors(merged, Conventions.generic(merged)) == []

    def test_omega_document(self):
        _, spurions = self.bases()
        assert validate(omega_document(pipeline.quiet(spurions.to_document))) == []


@pytest.mark.parametrize("name", NOT_CHIRAL)
def test_no_chiral_fermions_no_counterterms(name):
    """Without chiral fermions charged under the gauge group there is
    nothing to restore."""
    model = BY_NAME[name]
    counterterms = pipeline.quiet(counterterm_basis, model.eft, 4)
    spurions = pipeline.quiet(spurion_basis, model.eft, 4)
    assert counterterms == {} and spurions == {}
    assert counterterms.options["counterterms"]["gauge_fields"] == []


class TestOptions:
    def test_spurion_fields(self):
        """`spurion_fields` restricts the fields that carry a spurion."""
        model = gauged(BY_NAME["SU(2) fermions"])
        fields = model.fields
        only = pipeline.quiet(counterterm_basis, model.eft, 4, spurion_fields=[fields["e"]])
        both = pipeline.quiet(counterterm_basis, model.eft, 4)
        names = lambda basis: [entry["name"] for entry in basis.options["counterterms"]["gauge_fields"]]
        assert len(names(only)) == 1 and len(names(both)) == 2
        assert only.count() < both.count()

    def test_options_must_agree(self):
        model = gauged(BY_NAME["chiral U(1)"])
        counterterms = pipeline.quiet(counterterm_basis, model.eft, 4)
        spurions = pipeline.quiet(spurion_basis, model.eft, 4, max_gamma_rank=2)
        with pytest.raises(ValueError, match="differ"):
            identity_limit(spurions, counterterms)

    def test_ndr_counterterms_are_fewer(self):
        """In NDR nothing breaks the symmetry; with the scheme forced to
        NDR the 'counterterm' basis is smaller (no evanescent structures)."""
        model = gauged(BY_NAME["SU(2) fermions"])
        bmhv = pipeline.quiet(counterterm_basis, model.eft, 4)
        ndr = pipeline.quiet(counterterm_basis, model.eft, 4, scheme=Scheme.NDR_4D)
        assert 0 < ndr.count() <= bmhv.count()
