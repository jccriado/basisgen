"""Matching problems and model documents (`basisgen.matching`,
`basisgen.models`) over the zoo: every field that can be heavy (scalars,
Dirac fermions, vectors) integrated out of every kind of model, with and
without BMHV counterterms."""

import copy
import json

import pytest

from basisgen import models
from basisgen.feynrules import Conventions
from basisgen.matching import MatchingProblem, check, edit, feynrules_files, matching_problem
from basisgen.serialization import validate

from test.extended import pipeline
from test.extended.common import case
from test.extended.zoo import BY_NAME
from test.test_feynrules import round_trip_errors

# (model, heavy fields, EFT dimension, quick)
PROBLEMS = [
    ("two real scalars", ["b"], 6, True),
    ("SU(2) complex triplet and doublet", ["Tri"], 6, True),
    ("Dirac and Majorana-like", ["psi"], 5, True),
    ("abelian vectors", ["Vec"], 5, False), ("abelian vectors", ["Zp"], 5, False),
    ("SU(2) vector triplet", ["Vec"], 6, False), ("SU(2) quartet", ["Qua"], 5, False),
    ("SU(2) Dirac doublet and triplet", ["chi"], 5, False), ("SU(2) vector doublet", ["Vec"], 5, False),
    ("leptoquark", ["S1"], 6, False), ("SU(3) sextet", ["phi"], 5, False),
    ("SU(3) octets", ["phi", "chi"], 4, False), ("SU(4) real sextet", ["phi"], 5, False),
    ("SO(5) spinor", ["phi"], 5, False), ("SO(5) fermions", ["v"], 5, False),
    ("Sp(4) real 5", ["phi"], 5, False), ("G2 fermions", ["phi"], 5, False),
    ("complex bidoublet", ["Phi"], 5, False), ("left-right", ["Del"], 5, False),
    ("SU(5) adjoint", ["Sig"], 4, False), ("SU(2) x Sp(4)", ["Phi"], 5, False),
    ("chiral U(1)", ["phi"], 6, False),
]


def problem_cases():
    return [
        case(BY_NAME[name], tuple(heavy), dimension, ext=not quick, id="%s: %s" % (name, " ".join(heavy)))
        for name, heavy, dimension, quick in PROBLEMS
    ]


def build(model, heavy, dimension, **options):
    masses = {name: "M" + name for name in heavy}
    return pipeline.quiet(
        matching_problem, model.algebra, model.eft.fields, heavy, masses, eft_dimension=dimension, **options)


@pytest.mark.parametrize("model, heavy, dimension", problem_cases())
class TestMatchingProblems:
    def test_problem(self, model, heavy, dimension):
        stages = []
        problem = build(model, heavy, dimension, progress=lambda stage, done, total: stages.append(stage))
        check(problem)
        assert set(stages) == {"uv", "eft"}
        assert problem["heavy"] == sorted(heavy) or set(problem["heavy"]) == set(heavy)
        assert json.loads(json.dumps(problem)) == problem
        uv, eft = problem["uv"]["document"], problem["eft"]["document"]
        assert validate(uv) == [] and validate(eft) == []
        uv_fields = {field["name"] for field in uv["model"]["fields"]}
        eft_fields = {field["name"] for field in eft["model"]["fields"]}
        assert set(heavy) <= uv_fields and not set(heavy) & eft_fields
        assert eft_fields <= uv_fields
        assert uv["theory"]["masses"] == {name: "M" + name for name in heavy}
        # the EFT is the Green's basis of the light fields: one Wilson
        # coefficient per operator of its Lagrangian
        wilson = [p for p in eft["theory"]["parameters"] if p.get("wilson_coefficient")]
        assert len(wilson) == len(eft["theory"]["terms"])
        for side in (uv, eft):
            assert round_trip_errors(side, Conventions.generic(side))[:3] == []
        if any(not factor["algebra"].startswith("A") for factor in uv["model"]["gauge"]["factors"]):
            # the FeynRules text declares SU(N) gauge groups only
            # (`TestChoices.test_other_groups`)
            with pytest.raises(NotImplementedError, match="SU\\(N\\)"):
                feynrules_files(problem)
            return
        files = feynrules_files(problem)
        assert any(name.endswith(".fr") for name in files)

    def test_edits(self, model, heavy, dimension):
        problem = build(model, heavy, dimension)
        assert edit(problem, {}) == problem
        couplings = [
            p["name"] for p in problem["uv"]["document"]["theory"]["parameters"]
            if p["name"].startswith("lam")
        ]
        if not couplings:
            pytest.skip("no free couplings")
        first = couplings[0]
        renamed = edit(problem, {"names": {first: "gNew"}})
        check(renamed)
        names = [p["name"] for p in renamed["uv"]["document"]["theory"]["parameters"]]
        assert "gNew" in names and first not in names
        zeroed = edit(problem, {"zero": [first]})
        check(zeroed)
        assert first not in json.dumps(zeroed["uv"]["document"]["theory"]["terms"])
        assert zeroed["edits"]["zero"] == [first] and "base" in zeroed
        assert edit(zeroed, {}) == problem
        for bad in ({"names": {"nothing": "x"}}, {"zero": ["nothing"]}, {"names": {first: "1x"}}):
            with pytest.raises(ValueError):
                edit(problem, bad)

    @pytest.mark.parametrize("counterterms", [True, "spurion", "omega"])
    def test_counterterms(self, model, heavy, dimension, counterterms):
        if not any(field.lorentz.is_spinor and field.lorentz_irrep is not None for field in model.eft.fields):
            pytest.skip("no chiral fermions")
        try:
            problem = build(model, heavy, min(dimension, 5), counterterms=counterterms)
        except NotImplementedError as error:
            # the Omega form needs the generators of the fermions'
            # representations ((anti)fundamental of SU(N) only)
            assert counterterms == "omega" and "has no generators" in str(error)
            pytest.skip(str(error))
        check(problem)
        uv = problem["uv"]["document"]
        plain = build(model, heavy, min(dimension, 5))["uv"]["document"]
        added = len(uv["theory"]["terms"]) - len(plain["theory"]["terms"])
        assert added >= 0
        assert any(p["name"].startswith("ct") for p in uv["theory"]["parameters"]) == bool(added)


class TestChoices:
    def model(self):
        return BY_NAME["SU(2) fermions"]

    def test_other_groups(self):
        """A matching problem of an SO(5) model is written (for the tools
        that read its documents); only its FeynRules text, which declares
        SU(N) gauge groups only, is refused."""
        model = BY_NAME["SO(5) spinor"]
        problem = pipeline.quiet(
            matching_problem, model.algebra, model.eft.fields, ["phi"], {"phi": "Mphi"}, eft_dimension=5)
        check(problem)
        assert MatchingProblem.load(json.dumps(problem)) == problem
        with pytest.raises(NotImplementedError, match="SU\\(N\\)"):
            feynrules_files(problem)

    def test_heavy_fields_need_masses(self):
        model = BY_NAME["two real scalars"]
        with pytest.raises(ValueError):
            pipeline.quiet(matching_problem, model.algebra, model.eft.fields, ["b"], {})

    def test_only_gauge_fields_light(self):
        """A heavy quark in QCD (or a heavy electron in QED: the
        Euler-Heisenberg EFT): the EFT is the pure gauge theory."""
        model = BY_NAME["QCD"]
        problem = pipeline.quiet(
            matching_problem, model.algebra, model.eft.fields, ["q"], {"q": "Mq"}
        )
        assert [field["name"] for field in problem["eft"]["document"]["model"]["fields"]] == ["G"]

    def test_unknown_heavy_field(self):
        model = BY_NAME["two real scalars"]
        with pytest.raises(ValueError):
            pipeline.quiet(matching_problem, model.algebra, model.eft.fields, ["c"], {"c": "Mc"})

    def test_chiral_and_gauge_fields_are_light(self):
        model = self.model()
        for heavy in ("l", "e", "W"):
            with pytest.raises(ValueError):
                pipeline.quiet(matching_problem, model.algebra, model.eft.fields, [heavy], {heavy: "M"})

    def test_everything_heavy(self):
        """No light field: the EFT is empty (and still a valid problem)."""
        model = BY_NAME["two real scalars"]
        try:
            problem = pipeline.quiet(
                matching_problem, model.algebra, model.eft.fields, ["a", "b"], {"a": "Ma", "b": "Mb"})
        except ValueError:
            return
        assert problem["eft"]["document"]["classes"] == []

    def test_bad_names(self):
        model = BY_NAME["two real scalars"]
        for options in (dict(uv_name=""), dict(uv_name="X", eft_name="X")):
            with pytest.raises(ValueError):
                pipeline.quiet(matching_problem, model.algebra, model.eft.fields, ["b"], {"b": "Mb"}, **options)

    def test_names_for_the_tools(self):
        """Model names that FeynRules does not take are the tools' concern:
        the problem is made, and its FeynRules model needs another name."""
        model = BY_NAME["two real scalars"]
        problem = pipeline.quiet(matching_problem, model.algebra, model.eft.fields, ["b"], {"b": "Mb"},
                                 uv_name="1UV", eft_name="a b")
        check(problem)
        with pytest.raises(ValueError, match="model name"):
            feynrules_files(problem)
        assert any(name.endswith(".fr") for name in feynrules_files(problem, "UV"))

    def test_mass_names(self):
        model = BY_NAME["two real scalars"]
        for mass in ("M b", "1M", "M_b"):
            with pytest.raises(ValueError):
                pipeline.quiet(matching_problem, model.algebra, model.eft.fields, ["b"], {"b": mass})


MODEL_DOCUMENTS = [
    ("two real scalars", ["a"], ["b"], True), ("SU(2) complex triplet and doublet", ["H"], ["Tri"], True),
    ("Dirac and Majorana-like", ["phi", "Nu"], ["psi"], False), ("leptoquark", ["q", "l"], ["S1"], False),
    ("SO(5) fermions", ["psi", "AA"], ["v"], False), ("abelian vectors", ["phi"], ["Vec", "Zp"], False),
    ("G2 fermions", ["psi"], ["phi"], False), ("SU(2) x Sp(4)", ["h"], ["Phi"], False),
]


@pytest.mark.parametrize("model, light, new", [
    case(BY_NAME[name], tuple(light), tuple(new), ext=not quick, id=name)
    for name, light, new, quick in MODEL_DOCUMENTS
])
class TestModelDocuments:
    def fields(self, model, names):
        return [
            field for field in model.eft.fields
            if (field.conjugate if field.is_conjugate else field).name in names
        ]

    def test_standalone(self, model, light, new):
        masses = {name: "M" + name for name in new}
        for complete in (True, False):
            doc = pipeline.quiet(models.standalone_document, model.algebra, model.eft.fields, masses,
                                 complete=complete)
            assert validate(doc) == []
            assert doc["theory"]["masses"] == masses
            assert round_trip_errors(doc, Conventions.generic(doc))[:3] == []

    def test_light_theory_and_extension(self, model, light, new):
        light_fields, new_fields = self.fields(model, light), self.fields(model, new)
        base, eft = pipeline.quiet(models.light_theory_documents, model.algebra, light_fields, eft_dimension=5)
        assert validate(base) == [] and validate(eft) == []
        extension = pipeline.quiet(
            models.extension_document, model.algebra, light_fields, new_fields,
            {name: "M" + name for name in new})
        assert validate(extension) == []
        assert set(extension["theory"]["base_fields"]) == {
            field["name"] for field in base["model"]["fields"]} or set(extension["theory"]["base_fields"]) == set(light)
        # the operators of the base are operators of the extension, with the same ids
        ids = lambda doc: {op["id"] for cls in doc["classes"] for op in cls["operators"]}
        assert ids(base) <= ids(extension)
