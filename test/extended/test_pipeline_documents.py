"""End to end, over the zoo of models: the documents of the bases and
everything written from them (text, LaTeX, JSON, theories, FeynRules)."""

import copy
import json
import tempfile
from collections import Counter

import pytest

from basisgen import serialization
from basisgen.feynrules import Conventions, ModelWriter, check_export_options, write_feynrules_model
from basisgen.serialization import (
    Document,
    invariance_errors,
    select_classes,
    used_tensors,
    validate,
)
from basisgen.theory import canonical_theory, free_theory, lagrangian_operators, named_theory

from test.extended import pipeline
from test.extended.common import EXTENDED
from test.extended.zoo import BY_NAME, model_cases
from test.test_feynrules import round_trip_errors


def massive_fields(doc):
    """{field: mass parameter} for every field that can have a mass in
    `canonical_theory`."""
    return {
        field["name"]: "M" + field["name"] for field in doc["model"]["fields"]
        if field["lorentz"] in ("scalar", "vector", "spinor_Dirac")
    }


def feynrules_errors(doc, conventions):
    """`round_trip_errors`, or a skip for what the FeynRules output does
    not support and says so: fermions in conjugate representations (the
    5bar of SU(5)) and fields that mix conjugate and unconjugated complex
    representations (the (3, 3bar) of trinification); `test_pitfalls`."""
    try:
        return round_trip_errors(doc, conventions)
    except NotImplementedError as error:
        assert "conjugate" in str(error)
        pytest.skip("FeynRules output: %s" % error)


@pytest.mark.parametrize("model", model_cases())
class TestDocuments:
    def test_hermitian_document(self, model):
        assert pipeline.document_errors(model.basis(), model.document()) == []

    def test_plain_document(self, model):
        """Without hermiticity: the representatives of the reduction."""
        doc = pipeline.quiet(model.basis().to_document, hermiticity=False)
        assert validate(doc) == []
        assert invariance_errors(doc) == []
        assert set(doc["tensors"]) == used_tensors(doc)
        operators = [op for cls in doc["classes"] for op in cls["operators"]]
        assert len(operators) == model.basis().count()
        assert sum(op["coefficient"]["n_components"] for op in operators) == model.basis().count(flavors=True)

    def test_model_section(self, model):
        doc = model.document()
        fields = {field["name"]: field for field in doc["model"]["fields"]}
        declared = {}
        for spec in model.specs:
            name, kind = spec[:2]
            real = (len(spec) > 5 and spec[5]) or kind == "X"
            entry = fields.get(name)
            if entry is None:
                continue  # a field in no operator
            declared[name] = entry
            assert entry.get("self_conjugate", False) == bool(real), name
            assert entry["statistics"] == ("fermion" if kind in "LRD" else "boson")
            assert entry["flavors"] == (spec[4] if len(spec) > 4 else 1)
            assert entry["lorentz"] == {
                "S": "scalar", "V": "vector", "X": "field_strength", "L": "spinor_L", "R": "spinor_R",
                "D": "spinor_Dirac",
            }[kind]
        assert declared
        n_factors = len(model.group.replace("+", "x").split("x")) if model.group else 0
        assert len(doc["model"]["gauge"]["factors"]) == n_factors

    def test_text_and_latex(self, model):
        basis = model.basis()
        text, latex = pipeline.quiet(basis.to_text), pipeline.quiet(basis.to_latex)
        assert str(basis) == text
        assert text.count("== ") == len(basis) and latex.count("% == ") == len(basis)
        hermitian = pipeline.quiet(basis.to_text, hermiticity=True)
        assert hermitian == Document(model.document()).to_text()
        assert pipeline.quiet(basis.to_latex, hermiticity=True) == Document(model.document()).to_latex()
        for line in latex.splitlines():
            assert line.count("{") == line.count("}"), line

    def test_select_classes(self, model):
        doc = model.document()
        selected = select_classes(doc, lambda cls: cls["n_derivatives"] == 0)
        assert validate(selected) == []
        assert all(cls["n_derivatives"] == 0 for cls in selected["classes"])
        assert set(selected["tensors"]) == used_tensors(selected) <= set(doc["tensors"])
        assert select_classes(doc, lambda cls: True) == doc
        assert validate(select_classes(doc, lambda cls: False)) == []

    def test_theories(self, model):
        doc = copy.deepcopy(model.document())
        masses = massive_fields(doc)
        free = free_theory(doc, masses=masses)
        operators = [op for _, op, _ in lagrangian_operators(doc)]
        skipped = [
            op for cls in doc["classes"] for op in cls["operators"]
            if op["hermiticity"]["kind"] == "pair" and not op["hermiticity"]["keep"]
        ]
        assert len(free["terms"]) == len(operators)
        total = sum(len(cls["operators"]) for cls in doc["classes"])
        assert total - len(operators) - len(skipped) in (0, 1, 2, 3)  # theta terms
        doc["theory"] = free
        assert validate(doc) == []
        doc["theory"] = free_theory(doc, canonical=True, masses=masses)
        assert validate(doc) == []
        first = free["terms"][0]["coefficient"]
        doc["theory"] = named_theory(doc, {first: "renamed"})
        assert validate(doc) == []
        assert doc["theory"]["terms"][0]["coefficient"] == "renamed"
        for complete in (False, True):
            doc["theory"] = canonical_theory(
                doc, masses=masses, renormalizable=model.dimension <= 4, complete=complete)
            assert validate(doc) == []
            coefficients = {term["operator"]: term for term in doc["theory"]["terms"]}
            assert set(coefficients) <= {op["id"] for op in operators}
            if complete:
                assert len(coefficients) == len(operators)

    def test_feynrules(self, model):
        """The FeynRules text of every operator has the value of the
        document's operator, on random fields."""
        doc = copy.deepcopy(model.document())
        doc["theory"] = free_theory(doc, masses=massive_fields(doc))
        problems = check_export_options(doc)
        if any("conjugate" in problem for problem in problems):
            # announced by the check, refused by the writer (`test_pitfalls`)
            with pytest.raises(NotImplementedError, match="conjugate"):
                ModelWriter(doc, "Zoo", Conventions.generic(doc))
            pytest.skip("FeynRules output: %s" % problems[0])
        conventions = Conventions.generic(doc)
        assert feynrules_errors(doc, conventions)[:3] == []
        if any("SU(N)" in problem for problem in problems):
            # the terms are written, but the text declares SU(N) gauge
            # groups only: it is refused
            assert all("SU(N)" in problem for problem in problems)
            with pytest.raises(NotImplementedError, match="SU\\(N\\)"):
                ModelWriter(doc, "Zoo", conventions).fr_file()
            return
        assert problems == []
        text = ModelWriter(doc, "Zoo", conventions).fr_file()
        assert text.count("[") == text.count("]") and text.count("{") == text.count("}")
        for field in doc["model"]["fields"]:
            assert conventions.fields[field["name"]] in text
        with tempfile.TemporaryDirectory() as directory:
            files = write_feynrules_model(doc, directory, "Zoo")
            assert "Zoo.fr" in files

    @EXTENDED
    def test_canonical_feynrules(self, model):
        if model.dimension > 4:
            pytest.skip("the canonical theory of a renormalizable model")
        doc = copy.deepcopy(model.document())
        doc["theory"] = canonical_theory(doc, masses=massive_fields(doc), complete=True)
        assert feynrules_errors(doc, Conventions.generic(doc))[:3] == []

    def test_regenerable(self, model):
        """Two generations give the same document: nothing depends on
        hashes or on the order of sets."""
        again = pipeline.quiet(model.basis.__wrapped__, model).to_document(hermiticity=True) \
            if model.quick else None
        if again is None:
            pytest.skip("regenerated for the quick models only")
        strip = lambda doc: {k: v for k, v in doc.items() if k != "generator"}
        assert json.dumps(strip(again), sort_keys=True) == json.dumps(strip(model.document()), sort_keys=True)


class TestMajorana:
    """Majorana fermions: neutral chiral fields with the mass term
    -(1/2) M (N^T C N + h.c.)."""

    def document(self):
        model = BY_NAME["real scalar and neutral fermions"]
        return copy.deepcopy(model.document(4))

    def test_canonical_theory(self):
        doc = self.document()
        doc["theory"] = canonical_theory(doc, masses={"Nu": "MN", "a": "Ma"}, majorana=["Nu"])
        assert validate(doc) == []
        assert doc["theory"]["majorana"] == ["Nu"]
        assert doc["theory"]["masses"] == {"Nu": "MN", "a": "Ma"}
        names = {op["id"]: op["coefficient"]["name"] for cls in doc["classes"] for op in cls["operators"]}
        mass_terms = [t for t in doc["theory"]["terms"] if "MN" in str(t["coefficient"])]
        assert mass_terms and all("Nu" in names[t["operator"]] for t in mass_terms)
        conventions = Conventions.generic(doc)
        assert round_trip_errors(doc, conventions)[:3] == []
        assert "MN" in ModelWriter(doc, "Majorana", conventions).fr_file()

    def test_needs_the_declaration(self):
        doc = self.document()
        with pytest.raises(ValueError, match="chiral"):
            canonical_theory(doc, masses={"Nu": "MN"})
        with pytest.raises(ValueError, match="Majorana"):
            canonical_theory(doc, majorana=["a"])

    def test_free_theory(self):
        doc = self.document()
        doc["theory"] = free_theory(doc, masses={"Nu": "MN"}, majorana=["Nu"], canonical=True)
        assert validate(doc) == []
        assert round_trip_errors(doc, Conventions.generic(doc))[:3] == []


class TestHermiticityCheck:
    """The check of the hermitian conjugates (`pipeline._hermiticity_errors`,
    exact in the Grassmann signs) passes for the four-fermion operators
    and catches a wrong sign, a wrong flavor map and a pair taken as a
    hermitian operator."""

    @staticmethod
    def four_fermion_operators(doc, store):
        for cls in doc["classes"]:
            for op in cls["operators"]:
                hermiticity = op["hermiticity"]
                if pipeline.n_fermions(op, doc) != 4:
                    continue
                if hermiticity["kind"] == "pair" and "conjugate" not in hermiticity:
                    continue
                _, scale = pipeline.conjugation_mismatch(op["terms"], op["terms"], doc, store)
                if scale > 1e-9:  # not evanescent
                    yield op

    @pytest.mark.parametrize("name", ["QED, three flavors", pytest.param("QCD, dimension 6", marks=pytest.mark.extended)])
    def test_mutations_are_caught(self, name):
        doc = BY_NAME[name].document()
        store = pipeline.GrassmannStore(doc, 0)
        checked = Counter()
        for op in self.four_fermion_operators(doc, store):
            hermiticity = op["hermiticity"]
            assert pipeline._hermiticity_errors(op, doc, store) == []
            wrong = copy.deepcopy(op)
            terms = wrong["hermiticity"]["conjugate"] if hermiticity["kind"] == "pair" else wrong["terms"][:1]
            if hermiticity["kind"] == "self" and len(wrong["terms"]) == 1:
                terms = []  # a sign of the only term of a hermitian operator changes nothing
            for term in terms:
                term["factor"] = term["factor"][1:] if term["factor"].startswith("-") else "-" + term["factor"]
            if terms:
                assert pipeline._hermiticity_errors(wrong, doc, store), op["coefficient"]["name"]
                checked["sign"] += 1
            flavor_map = hermiticity.get("flavor_map", {})
            if any(p != q for p, q in flavor_map.items()):
                wrong = copy.deepcopy(op)
                wrong["hermiticity"]["flavor_map"] = {p: p for p in flavor_map}
                assert pipeline._hermiticity_errors(wrong, doc, store), op["coefficient"]["name"]
                checked["flavors"] += 1
            if hermiticity["kind"] == "pair":
                wrong = copy.deepcopy(op)
                wrong["hermiticity"] = {"kind": "self", "sign": 1, "flavor_map": flavor_map}
                assert pipeline._hermiticity_errors(wrong, doc, store), op["coefficient"]["name"]
                checked["pair"] += 1
        assert min(checked["sign"], checked["flavors"], checked["pair"]) >= 5, checked
