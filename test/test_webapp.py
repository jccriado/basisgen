"""The web app (`basisgen.webapp`): the specs of theories, the methods,
the views and exports, the calls of the page (`api`), and the site. The
page runs these modules in Pyodide; here they run in CPython."""

import base64
import importlib.metadata
import io
import json
import pathlib
import re
import subprocess
import sys
import threading
import urllib.error
import urllib.request
import zipfile
from fractions import Fraction

import pytest

import basisgen as bg
from basisgen import webapp
from basisgen.webapp import api, methods, spec as specs, views


def doublet_spec(**changes):
    spec = {
        "name": "Doublet",
        "algebra": "SU2",
        "n_u1": 1,
        "fields": [
            {"name": "H", "lorentz": "scalar", "irrep": ["1"], "charges": ["1/2"], "mass": "mH"},
        ],
    }
    spec.update(changes)
    return spec


def toy_spec():
    return next(preset["spec"] for preset in specs.presets() if preset["id"] == "toy")


# specs


def test_presets_round_trip():
    for preset in specs.presets():
        model = specs.Model(preset["spec"])
        assert specs.spec_from_eft(model.eft, preset["spec"]["name"], model.heavy(),
                                   model.masses()) == preset["spec"]


def test_spec_makes_the_eft():
    model = specs.Model(doublet_spec())
    H = bg.Field("H", bg.scalar, bg.irrep("SU2", "1"), [0.5])
    assert model.eft.fields == [H, H.conjugate]
    assert model.eft.green_basis(6).count() == bg.EFT("SU2", [H, H.conjugate]).green_basis(6).count()
    assert model.description()["fields"][0]["irrep"] == "2"


def test_spec_irreps_of_several_factors():
    spec = {"algebra": "SU3 x SU2", "n_u1": 1, "fields": [
        {"name": "Q", "lorentz": "L_spinor", "irrep": ["1 0", "1"], "charges": ["1/6"]},
        {"name": "G", "lorentz": "field_strength", "irrep": "1 1 0"},  # one string: all labels
    ]}
    model = specs.Model(spec)
    assert [summary["irrep"] for summary in model.description()["fields"]] == ["(3, 2)", "(8, 1)"]
    assert [field.name for field in model.eft.fields] == ["Q", "Q*", "G"]


def test_spec_errors_name_the_field_and_entry():
    spec = doublet_spec(fields=[
        {"name": "H", "irrep": ["1 0"], "charges": ["x"]},
        {"name": "H", "flavors": 0},
        {"name": "S", "heavy": True},
    ])
    with pytest.raises(specs.SpecError) as error:
        specs.Model(spec)
    found = {(entry["field"], entry["key"]) for entry in error.value.errors}
    assert found == {(0, "irrep"), (0, "charges"), (1, "name"), (1, "flavors"), (2, "mass")}


def test_spec_errors_of_the_algebra_and_charges():
    with pytest.raises(specs.SpecError) as error:
        specs.Model(doublet_spec(algebra="U1"))
    assert error.value.errors[0]["key"] == "algebra"
    with pytest.raises(specs.SpecError) as error:
        specs.Model(doublet_spec(n_u1=0))  # a charge without a U(1)
    assert error.value.errors[0]["key"] == "charges"


def test_load_a_theory_file():
    # what "Open…" takes: the file is checked and normalized by Python
    def load(**spec):
        return specs.load(dict({"format": specs.FORMAT}, **spec))

    def error(**spec):
        with pytest.raises(specs.SpecError) as raised:
            load(**spec)
        return raised.value

    # a one-string irrep is split by the ranks of the factors
    assert load(algebra="SU2", fields=[{"name": "H", "irrep": "1"}])["fields"][0]["irrep"] == ["1"]
    assert load(algebra="SU3 x SU2", fields=[{"name": "Q", "irrep": "1 0 1"}])["fields"][0]["irrep"] == ["1 0", "1"]
    assert "one entry per simple factor of SU3 x SU2" in str(error(
        algebra="SU3 x SU2", fields=[{"name": "Q", "irrep": "1 0"}]))
    with pytest.raises(specs.SpecError, match="not a theory"):
        specs.load({"fields": []})
    assert "version 99" in str(error(version=99, fields=[{"name": "H"}]))
    for fields, key, words in [
        ([5], "name", "field 1: a field is a JSON object, not a number"),
        ([None], "name", "not null"),
        ([{"name": "H", "charges": "12"}], "charges", "field 1 (H): 'charges' is a list"),
        ([{"name": "H", "real": "no"}], "real", "field 1 (H): 'real' is true or false, not \"no\""),
        ([{"name": "H", "heavy": 1}], "heavy", "'heavy' is true or false"),
        ([{"name": "H", "irrep": [{"a": 1}]}], "irrep", "'irrep' has one entry"),
        ([{"name": 7}], "name", "'name' is text"),
    ]:
        raised = error(fields=fields)
        assert words in str(raised) and raised.errors[0]["key"] == key and raised.errors[0]["field"] == 0
    assert "'fields' is a list" in str(error(fields={"H": {}}))
    # through the calls of the page: an error, and the check does not raise
    session = api.Session()
    assert call(session, "load", spec={"format": specs.FORMAT, "fields": [5]})["details"][0]["field"] == 0
    for spec in [[1], "x", {"format": specs.FORMAT, "fields": [5]}]:
        assert not call(session, "check", spec=spec)["result"]["ok"]


def test_algebra_entries():
    assert specs.normalized({"algebra": "SU3 X SU2"})["algebra"] == "SU3 x SU2"
    assert specs.normalized({"algebra": "SU3×SU2×U1"})["algebra"] == "SU3 x SU2 x U1"
    assert [f["id"] for f in specs.algebra_factors("SU3×SU2")] == ["SU3", "SU2"]
    answer = api.check(doublet_spec(algebra="SU999"))
    assert not answer["ok"] and answer["errors"][0]["key"] == "algebra"
    assert "up to rank" in answer["errors"][0]["message"]
    answer = api.check(doublet_spec(algebra="SU(3)"))
    assert answer["errors"][0]["key"] == "algebra" and answer["factors"] is None
    answer = api.check(dict(doublet_spec(), fields=[dict(doublet_spec()["fields"][0], irrep=["400"])]))
    assert "up to 99" in answer["errors"][0]["message"] and answer["errors"][0]["key"] == "irrep"


def test_check_says_what_later_steps_refuse():
    field = doublet_spec()["fields"][0]

    def check(**changes):
        return api.check(doublet_spec(fields=[dict(field, **changes)]))

    def error(**changes):
        answer = check(**changes)
        assert not answer["ok"]
        return answer["errors"][0]

    # names that the bases and the matching problem take, but not FeynRules
    for name in ["a_b", "H'", "S", "E", "Pi", "Generation"]:
        answer = check(name=name, heavy=True)
        assert answer["ok"], name
        notes, matching = answer["model"]["notes"], answer["model"]["matching"]
        assert notes and notes[0]["field"] == 0 and notes[0]["key"] == "name" and matching == []
        assert "the matching problem work" in notes[0]["message"]
        # the matching problem is made
        assert "error" not in call(api.Session(), "run",
                                   spec=doublet_spec(fields=[dict(field, name=name, heavy=True)]),
                                   method="matching_problem")
    assert check(name="H")["model"]["notes"] == []
    # masses: the rules of the parameters of the theories, and massless fields
    for mass in ["_m", "I", "H", "lambda'"]:
        assert error(mass=mass)["key"] == "mass", mass
    # a mass that only FeynRules reserves or cannot take (_): a note
    for mass in ["E", "m_H"]:
        answer = check(mass=mass)
        assert answer["ok"] and answer["model"]["matching"] == [], mass
        assert [(n["key"], "FeynRules exports" in n["message"])
                for n in answer["model"]["notes"]] == [("mass", True)], mass
    assert "massless" in error(lorentz="L_spinor", mass="m")["message"]
    assert "massless" in error(lorentz="field_strength", mass="m", irrep=["2"], charges=["0"])["message"]
    assert error(lorentz="R_spinor", heavy=True, mass="")["key"] == "heavy"
    two = api.check(doublet_spec(fields=[field, dict(field, name="G")]))
    assert [(e["field"], e["key"]) for e in two["errors"]] == [(0, "mass"), (1, "mass")]
    assert "also that of G" in two["errors"][0]["message"]
    meta = api.meta()
    assert {t["id"] for t in meta["lorentz"] if t["heavy"]} == {"scalar", "Dirac_spinor", "vector"}
    # theory names: ASCII model names
    assert specs.model_name("Théorie") == "Thorie" and specs.model_name("a_b") == "a_b"
    assert specs.model_name("9") == "" and specs.model_name("My theory") == "Mytheory"
    note = api.check(doublet_spec(name="Théorie"))["model"]["notes"][0]
    assert note["key"] == "theory_name" and "'Thorie'" in note["message"]
    assert views._model_base("a_b") == "a_b" and views._model_base("é") == "Model"


def test_matching_problem_of_a_theory_named_EFT():
    spec = toy_spec()
    for field in spec["fields"]:
        field["flavors"] = 1
    spec["name"] = "EFT"
    session = api.Session()
    result = call(session, "run", spec=spec, method="matching_problem", options={"eft_dimension": 4})["result"]
    assert result["view"]["sides"]["uv"]["name"] == "UV" and result["view"]["sides"]["eft"]["name"] == "EFT"
    answer = call(session, "run", spec=spec, method="matching_problem",
                  options={"eft_dimension": 4, "uv_name": "X", "eft_name": "X"})
    assert "both named X" in answer["error"]


def test_python_script_makes_the_same_eft():
    model = specs.Model(toy_spec())
    code, _ = specs.python_script(model, "basis = eft.green_basis(5)")
    namespace = {}
    exec(code, namespace)
    assert namespace["eft"].fields == model.eft.fields
    assert namespace["basis"].count() == model.eft.green_basis(5).count()


def test_python_script_without_gauge_group():
    model = specs.Model(next(p["spec"] for p in specs.presets() if p["id"] == "qed"))
    namespace = {}
    exec(specs.python_script(model)[0], namespace)
    assert namespace["eft"].fields == model.eft.fields


# methods


def test_options_defaults_and_checks():
    options = methods.resolved_options("green_basis", {"max_dimension": "5"})
    assert options["max_dimension"] == 5 and options["scheme"] == "NDR" and options["ibp"] is True
    assert methods.resolved_options("green_basis_4D", {"epsilon_0123": "-1"})["epsilon_0123"] == -1
    with pytest.raises(ValueError):
        methods.resolved_options("green_basis", {"max_dimension": 0})
    with pytest.raises(ValueError):
        methods.resolved_options("green_basis", {"scheme": "HV"})
    with pytest.raises(ValueError):
        methods.resolved_options("green_basis", {"nonsense": 1})


def test_4D_methods_use_the_default_structures():
    # the structures only need to span the 4D operators, which the defaults do
    for method in ("green_basis_4D", "on_shell_basis"):
        names = [entry["name"] for entry in methods.METHODS[method]["options"]]
        assert names == ["max_dimension", "epsilon_0123", "ignore_lower_dimension"]
    # max_epsilons only takes 0 or 1, the same as epsilon_policy "never" or not
    for entries in methods.METHODS.values():
        assert "max_epsilons" not in [entry["name"] for entry in entries["options"]]


@pytest.mark.parametrize("method, call", [
    ("green_basis", lambda eft: eft.green_basis(6)),
    ("green_basis_4D", lambda eft: eft.green_basis_4D(6)),
    ("on_shell_basis", lambda eft: eft.on_shell_basis(6)),
    ("counterterm_basis", lambda eft: eft.counterterm_basis(4)),
    ("invariants", lambda eft: eft.invariants(6)),
])
def test_methods_give_what_basisgen_gives(method, call):
    model = specs.Model(toy_spec()).light_model()
    result = methods.run(method, model, {})
    expected = call(model.eft)
    assert result.value.count() == expected.count()
    assert result.value.count(flavors=True) == expected.count(flavors=True)
    view = views.view(result)
    assert (view["count"], view["components"]) == (expected.count(), expected.count(flavors=True))
    assert sum(cls["count"] for cls in view["classes"]) == expected.count()
    assert sum(cls["components"] for cls in view["classes"]) == expected.count(flavors=True)
    namespace = {}
    exec(result.code, namespace)  # the code of the call gives the same
    value = namespace["invariants" if method == "invariants" else "basis"]
    assert value.count() == expected.count()


def test_class_headers_of_gauge_fields_in_latex():
    # the counterterms have the gauge fields: their index is a Greek letter
    model = specs.Model(toy_spec()).light_model()
    classes = views.view(methods.run("counterterm_basis", model, {}))["classes"]
    by_header = {cls["header"]: cls["latex"] for cls in classes}
    assert by_header["B_μ^2"] == r"{B_{\mu}}^{2}"
    assert not any("_{mu}" in latex for latex in by_header.values())


def test_scheme_options():
    model = specs.Model(toy_spec()).light_model()
    result = methods.run("green_basis", model, {"max_dimension": 6, "scheme": "BMHV", "eta": 1})
    expected = model.eft.green_basis(6, scheme=bg.Scheme("BMHV", eta=1, epsilon=-1))
    assert result.value.count() == expected.count()
    assert "scheme=bg.Scheme('BMHV', eta=1, epsilon=-1)" in result.code


def test_4D_status_of_the_operators():
    model = specs.Model(toy_spec()).light_model()
    result = methods.run("on_shell_basis", model, {})
    view = views.view(result)
    doc = views.basis_document(result)
    operators = [views.class_operators(doc, cls["index"], on_shell=True) for cls in view["classes"]]
    statuses = [op["status"] for ops in operators for op in ops]
    assert set(statuses) <= {"kept", "partial", "removed"} and "removed" in statuses
    for cls, ops in zip(view["classes"], operators):
        if cls["count"] == 0:
            assert all(op["status"] == "removed" for op in ops)
        else:
            assert any(op["status"] != "removed" for op in ops)
    # in 4D, off shell, fewer are related
    off_shell = sum(op["status"] == "removed" for cls in view["classes"]
                    for op in views.class_operators(doc, cls["index"], on_shell=False))
    assert off_shell < statuses.count("removed")


def test_progress_can_stop_a_method():
    def progress(stage, done, total):
        raise methods.Cancelled()

    with pytest.raises(methods.Cancelled):
        methods.run("green_basis", specs.Model(toy_spec()), {}, progress)


def test_matching_problem():
    model = specs.Model(toy_spec())
    result = methods.run("matching_problem", model, {"eft_dimension": 5})
    expected = model.eft.matching_problem(heavy=["Phi"], masses={"H": "mH", "Phi": "MPhi"},
                                          eft_dimension=5, uv_name="SingletUV")
    assert result.value.to_json() == expected.to_json()
    view = views.view(result)
    assert view["heavy"] == ["Phi"]
    assert [p["name"] for p in view["sides"]["uv"]["parameters"]] == expected.parameters()
    assert view["sides"]["eft"]["count"] == expected.eft.count()
    with pytest.raises(ValueError):
        methods.run("matching_problem", model.light_model(), {})


# exports


def test_basis_exports():
    model = specs.Model(doublet_spec())
    result = methods.run("green_basis", model, {})
    basis = model.eft.green_basis(6)
    (text,) = views.export(result, "text", base="b")
    assert text == {"name": "b.txt", "content": basis.to_text() + "\n"}
    (latex,) = views.export(result, "latex", base="b")
    assert latex["content"] == basis.to_latex() + "\n"
    (standalone,) = views.export(result, "latex", {"standalone": True}, base="b")
    assert standalone["content"].startswith(r"\documentclass") and r"\end{document}" in standalone["content"]
    (document,) = views.export(result, "json", base="b")
    assert bg.Document.load(document["content"]).count() == basis.count()
    files = views.export(result, "feynrules", base="b")
    assert [file["name"] for file in files] == ["Doublet.fr", "Doublet_operators.json"]
    expected = basis.to_document().free_theory(masses={"H": "mH"}).feynrules_files("Doublet")
    assert {file["name"]: file["content"] for file in files} == expected
    canonical = views.export(result, "feynrules", {"theory": "canonical", "model": "Toy"}, base="b")
    assert canonical[0]["name"] == "Toy.fr"


def test_basis_feynrules_renames():
    model = specs.Model(doublet_spec())
    result = methods.run("green_basis", model, {})
    parameters = views.theory_parameters(result)
    theory = model.eft.green_basis(6).to_document().free_theory(masses={"H": "mH"})
    assert [parameter["name"] for parameter in parameters] == theory.parameters()
    old = next(parameter["name"] for parameter in parameters if parameter["wilson"])
    files = views.export(result, "feynrules", {"names": {old: "cX", "mH": " ", theory.parameters()[0]:
                                                         theory.parameters()[0]}})
    expected = theory.edit(names={old: "cX"}).feynrules_files("Doublet")
    assert {file["name"]: file["content"] for file in files} == expected
    canonical = views.theory_parameters(result, "canonical")
    assert "mH" in [parameter["name"] for parameter in canonical]
    (model_file, _) = views.export(result, "feynrules", {"theory": "canonical", "names": {"mH": "MH"}})
    assert re.search(r"\bMH\b", model_file["content"]) and not re.search(r"\bmH\b", model_file["content"])
    with pytest.raises(ValueError, match="unknown parameters"):
        views.export(result, "feynrules", {"names": {"nonsense": "x"}})
    with pytest.raises(ValueError):
        views.export(result, "feynrules", {"names": {old: "2x"}})
    with pytest.raises(ValueError):
        views.theory_parameters(result, "other")


def test_invariants_and_matching_exports():
    model = specs.Model(toy_spec())
    invariants = methods.run("invariants", model.light_model(), {})
    document = json.loads(views.export(invariants, "json")[0]["content"])
    assert document["count"] == invariants.value.count()
    assert "operators" in views.export(invariants, "text")[0]["content"]
    with pytest.raises(ValueError):
        views.export(invariants, "feynrules")
    problem = methods.run("matching_problem", model, {})
    assert [file["name"] for file in views.export(problem, "feynrules")] == \
        ["SingletUV.fr", "SingletUV_operators.json"]
    assert [file["name"] for file in views.export(problem, "feynrules", {"side": "eft"})] == \
        ["EFT.fr", "EFT_operators.json"]
    assert len(views.export(problem, "latex", base="p")) == 2
    assert json.loads(views.export(problem, "json")[0]["content"])["heavy"] == ["Phi"]


def test_standalone_latex_compiles_without_trailing_breaks():
    model = specs.Model(toy_spec()).light_model()
    (file,) = views.export(methods.run("on_shell_basis", model, {"max_dimension": 5}), "latex",
                           {"standalone": True})
    for block in file["content"].split(r"\begin{gather*}")[1:]:
        lines = [line for line in block.split(r"\end{gather*}")[0].splitlines()
                 if line.strip() and not line.startswith("%")]
        assert not lines[-1].split("%")[0].rstrip().endswith("\\\\")


# the calls of the page


def call(session, name, **arguments):
    """A call as the page makes it: JSON in, JSON out."""
    return json.loads(session.call(name, json.dumps(arguments)))


def test_meta_and_check():
    session = api.Session()
    meta = call(session, "meta")["result"]
    assert [method["id"] for method in meta["methods"]] == list(methods.METHODS)
    assert {preset["id"] for preset in meta["presets"]} == set(specs.PRESETS)
    assert next(m for m in meta["methods"] if m["id"] == "on_shell_basis")["needs"] == ["numpy"]
    answer = call(session, "check", spec=doublet_spec())["result"]
    assert answer["ok"] and [(factor["id"], factor["rank"]) for factor in answer["factors"]] == [("SU2", 1)]
    assert answer["factors"][0]["irreps"][1] == {"labels": "1", "name": "2", "title": "doublet"}
    assert "bg.EFT(group, [H, H.conjugate])" in answer["python"]
    # no field strengths: both factors are global symmetries
    assert answer["model"]["global"] == ["SU2", "U(1)"]
    assert specs.Model(toy_spec()).description()["global"] == []
    answer = call(session, "check", spec=doublet_spec(algebra="SU3"))["result"]
    assert not answer["ok"] and answer["errors"][0]["field"] == 0
    assert [(factor["id"], factor["rank"]) for factor in answer["factors"]] == [("SU3", 2)]


def test_named_irreps():
    def names(algebra):
        (factor,) = specs.algebra_factors(algebra)
        return {irrep["name"]: irrep["labels"] for irrep in specs.named_irreps(factor)}

    bar = lambda name: "".join(character + "\u0305" for character in name)
    assert names("SU2") == {"1": "0", "2": "1", "3": "2", "4": "3", "5": "4"}
    assert names("SU3") == {"1": "0 0", "3": "1 0", bar("3"): "0 1", "6": "2 0", bar("6"): "0 2",
                            "8": "1 1", "10": "3 0", bar("10"): "0 3", "27": "2 2"}
    assert names("SU5") == {"1": "0 0 0 0", "5": "1 0 0 0", bar("5"): "0 0 0 1", "10": "0 1 0 0",
                            bar("10"): "0 0 1 0", "15": "2 0 0 0", bar("15"): "0 0 0 2", "24": "1 0 0 1"}
    assert names("SO10") == {"1": "0 0 0 0 0", "10": "1 0 0 0 0", "16": "0 0 0 1 0",
                             bar("16"): "0 0 0 0 1", "45": "0 1 0 0 0"}
    assert names("SO8") == {"1": "0 0 0 0", "8": "1 0 0 0", "8\u2032": "0 0 1 0", "8\u2033": "0 0 0 1",
                            "28": "0 1 0 0"}
    assert names("G2") == {"1": "0 0", "7": "0 1", "14": "1 0"}
    # the names are their dimensions
    for algebra in ("SU4", "Sp6", "SO7", "F4", "E6"):
        (factor,) = specs.algebra_factors(algebra)
        for irrep in specs.named_irreps(factor):
            dimension = bg.irrep(algebra, irrep["labels"]).dimension
            assert irrep["name"].replace("\u0305", "").rstrip("\u2032\u2033\u2034") == str(dimension)


def test_run_operators_export_delete():
    session = api.Session()
    stages = []
    result = json.loads(session.call(
        "run", json.dumps({"spec": doublet_spec(), "method": "green_basis", "options": {}}),
        lambda stage, done, total: stages.append(stage),
    ))["result"]
    expected = specs.Model(doublet_spec()).eft.green_basis(6)
    assert result["view"]["count"] == expected.count() and result["base"] == "Doublet_green_basis_d6"
    assert stages[0] == "operators" and stages[-1] == "document"
    classes = result["view"]["classes"]
    assert "operators" not in classes[0]  # they come with `operators`
    operators = [
        op for cls in classes
        for op in call(session, "operators", result_id=result["id"], side="", index=cls["index"])["result"]
    ]
    assert [op["name"] for op in operators] == [name for cls in classes for name in cls["names"]]
    assert call(session, "operators", result_id=result["id"], side="", index=99)["error"]

    files = call(session, "export", result_id=result["id"], format="feynrules", options={})["result"]
    names = [file["name"] for file in files]
    assert names == ["Doublet.fr", "Doublet_operators.json"]
    data = base64.b64decode(call(session, "archive", result_id=result["id"], format="feynrules")["result"])
    assert sorted(zipfile.ZipFile(io.BytesIO(data)).namelist()) == sorted(names)
    assert "error" in call(session, "export", result_id=result["id"], format="pdf")
    parameters = call(session, "parameters", result_id=result["id"], theory="free")["result"]
    renamed = call(session, "export", result_id=result["id"], format="feynrules",
                   options={"names": {parameters[-1]["name"]: "cLast"}})["result"]
    assert "cLast" in renamed[0]["content"]
    assert "unknown parameters" in call(session, "export", result_id=result["id"], format="feynrules",
                                        options={"names": {"nonsense": "x"}})["error"]

    assert call(session, "delete", result_id=result["id"]) == {"result": None}
    assert "error" in call(session, "export", result_id=result["id"], format="text")


def test_errors_of_the_calls():
    session = api.Session()
    answer = call(session, "run", spec=doublet_spec(algebra="SU3"), method="green_basis")
    assert answer["details"][0]["key"] == "irrep"
    assert "heavy" in call(session, "run", spec=doublet_spec(), method="matching_problem")["error"]
    assert "error" in call(session, "run", spec=doublet_spec(), method="green_basis",
                           options={"max_dimension": -1})
    assert "unknown call" in call(session, "nonsense")["error"]

    def stop(stage, done, total):
        raise methods.Cancelled()

    answer = json.loads(session.call(
        "run", json.dumps({"spec": doublet_spec(), "method": "green_basis"}), stop))
    assert answer == {"error": "cancelled"} and not session.results


def test_edit_a_matching_problem():
    session = api.Session()
    result = call(session, "run", spec=toy_spec(), method="matching_problem",
                  options={"eft_dimension": 5})["result"]
    parameters = [p["name"] for p in result["view"]["sides"]["uv"]["parameters"]]
    assert "lamPhi3x1" in parameters
    uv_classes = result["view"]["sides"]["uv"]["classes"]
    operators = call(session, "operators", result_id=result["id"], side="uv",
                     index=uv_classes[-1]["index"])["result"]
    assert any(op["coefficient"] for op in operators)
    edited = call(session, "edit", result_id=result["id"],
                  names={"lamPhi3x1": "kappa"}, zero=["lamPhi4x1"])["result"]
    assert edited["parent"] == result["id"] and edited["id"] != result["id"]
    new = [p["name"] for p in edited["view"]["sides"]["uv"]["parameters"]]
    assert "kappa" in new and "lamPhi3x1" not in new and "lamPhi4x1" not in new
    assert "problem = problem.edit(" in edited["code"]
    assert "error" in call(session, "edit", result_id=result["id"], zero=["nonsense"])

    eft = {p["name"]: p for p in result["view"]["sides"]["eft"]["parameters"]}
    assert eft["mH"]["mass"] and not eft["mH"]["wilson"]
    wilson = next(name for name, p in eft.items() if p["wilson"])
    renamed = call(session, "edit", result_id=edited["id"], eft_names={wilson: "cX"})["result"]
    names = [p["name"] for p in renamed["view"]["sides"]["eft"]["parameters"]]
    assert "cX" in names and wilson not in names
    assert renamed["view"]["edits"]["eft_names"] == {wilson: "cX"}
    assert "kappa" in [p["name"] for p in renamed["view"]["sides"]["uv"]["parameters"]]
    assert "eft_names={" in renamed["code"]
    assert "light fields" in call(session, "edit", result_id=result["id"], eft_names={"mH": "m"})["error"]
    assert "share" in call(session, "edit", result_id=result["id"], eft_names={wilson: "lamPhi3x1"})["error"]


def test_edit_baryon_numbers_are_exact():
    session = api.Session()
    spec = toy_spec()
    for field in spec["fields"]:
        field["flavors"] = 1
    result = call(session, "run", spec=spec, method="matching_problem",
                  options={"eft_dimension": 4})["result"]
    edited = call(session, "edit", result_id=result["id"], baryon={"Phi": "1/3", "H": " 0 "})["result"]
    recorded = edited["view"]["edits"]["baryon"]
    assert {name: Fraction(str(value)) for name, value in recorded.items()} == {"Phi": Fraction(1, 3), "H": 0}
    assert "problem.edit(baryon={'Phi': '1/3', 'H': 0})" in edited["code"]
    assert call(session, "edit", result_id=result["id"], baryon={"Phi": 2})["result"]
    for bad in ["1/2/3", "0x10", "1e2", "abc", "1/0", True]:
        error = call(session, "edit", result_id=result["id"], baryon={"Phi": bad})["error"]
        assert error.startswith("the baryon number of Phi:"), (bad, error)
    # an empty edit is refused, as the page refuses it
    for empty in [{}, {"baryon": {"Phi": ""}}, {"names": {}, "zero": [], "eft_names": {}}]:
        assert "nothing to edit" in call(session, "edit", result_id=result["id"], **empty)["error"]


def test_exact_numbers_of_the_spec():
    assert specs.exact_fraction("1/3") == Fraction(1, 3)
    assert specs.exact_fraction(" -1 / 2 ") == Fraction(-1, 2)
    assert specs.exact_fraction("0.5") == Fraction(1, 2)
    assert specs.exact_fraction(0.16666666666666666) == Fraction(1, 6)
    assert specs.exact_fraction(0.1) == Fraction(1, 10)
    assert specs.exact_fraction(1e-9) == Fraction(1, 10**9)
    for bad in ["1e2", "0x10", "1_000", "1/2/3", "abc", "nan", True, None, [1]]:
        with pytest.raises(ValueError):
            specs.exact_fraction(bad)
    # JSON numbers as charges: exact in the EFT and in the script
    spec = doublet_spec()
    spec["fields"][0]["charges"] = [0.16666666666666666]
    model = specs.Model(spec)
    assert model.spec["fields"][0]["charges"] == ["1/6"]
    assert model.fields["H"].charges[0] == Fraction(1, 6)
    assert "Fraction(1, 6)" in specs.python_script(model)[0]


def test_restore_results_after_a_restart():
    # the page keeps its results when Python is restarted (a cancel): a new
    # session computes them again under their ids, and its own ids are new
    first = api.Session()
    basis = call(first, "run", spec=doublet_spec(), method="green_basis", options={})["result"]
    spec = toy_spec()
    for field in spec["fields"]:
        field["flavors"] = 1
    problem = call(first, "run", spec=spec, method="matching_problem",
                   options={"eft_dimension": 4})["result"]
    edited = call(first, "edit", result_id=problem["id"], zero=["lamPhi3x1"],
                  baryon={"Phi": "1/3"})["result"]
    second = api.Session()
    new = call(second, "run", spec=doublet_spec(), method="invariants", options={})["result"]
    assert new["id"] not in {basis["id"], problem["id"], edited["id"]}
    assert "no result" in call(second, "export", result_id=basis["id"], format="text")["error"]
    for result in (basis, edited):
        assert call(second, "restore", result_id=result["id"], spec=result["spec"], method=result["method"],
                    options=result["options"], edits=result["view"].get("edits"),
                    parent=result["parent"])["result"] == {"id": result["id"]}
        for format in ("text", "json"):
            assert (call(second, "export", result_id=result["id"], format=format)["result"]
                    == call(first, "export", result_id=result["id"], format=format)["result"])
    assert second.results[edited["id"]].base() == first.results[edited["id"]].base()
    assert second.results[edited["id"]].view == edited["view"]


# the site


def test_package_zip_is_the_package(tmp_path):
    archive = zipfile.ZipFile(io.BytesIO(webapp.package_zip()))
    names = archive.namelist()
    root = pathlib.Path(bg.__file__).parent
    modules = {path.relative_to(root.parent).as_posix() for path in root.rglob("*.py")
               if "__pycache__" not in path.parts}
    assert modules <= set(names)
    assert "basisgen/schema/operators.schema.json" in names
    assert not [name for name in names if "static/" in name or name.endswith(".pyc")]
    archive.extractall(tmp_path)
    # the zip alone, without the installed package: what Pyodide gets
    code = ("import sys; sys.path.insert(0, {!r}); import basisgen, importlib.metadata; "
            "from basisgen.webapp import api; assert basisgen.__file__.startswith({!r}); "
            "print(importlib.metadata.version('basisgen'))").format(str(tmp_path), str(tmp_path))
    output = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True,
                            cwd=tmp_path)
    assert output.returncode == 0, output.stderr
    assert output.stdout.strip() == importlib.metadata.version("basisgen")


def test_build_writes_the_site(tmp_path):
    webapp.build(tmp_path)
    assert {path.name for path in tmp_path.iterdir()} == \
        {"index.html", "app.js", "worker.js", "style.css", "basisgen.zip"}
    page = (tmp_path / "index.html").read_text()
    assert 'src="app.js"' in page and "/static/" not in page  # relative: it may live in a subdirectory


def test_local_server():
    server = webapp.server(port=0)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        base = "http://127.0.0.1:{}/".format(server.server_address[1])
        with urllib.request.urlopen(base) as response:
            assert b"app.js" in response.read()
        with urllib.request.urlopen(base + "worker.js") as response:
            assert b"loadPyodide" in response.read()
        with urllib.request.urlopen(base + "basisgen.zip") as response:
            assert response.headers["Content-Type"] == "application/zip"
            assert "basisgen/eft.py" in zipfile.ZipFile(io.BytesIO(response.read())).namelist()
        with pytest.raises(urllib.error.HTTPError):
            urllib.request.urlopen(base + "../__init__.py")
    finally:
        server.shutdown()
        server.server_close()


def test_local_server_requests_and_command_line(capsys):
    import http.client
    import socket

    hosts = ["127.0.0.1"] + (["::1"] if socket.has_ipv6 else [])
    for host in hosts:
        try:
            server = webapp.server(host=host, port=0)
        except OSError:  # no IPv6 here
            assert host == "::1"
            continue
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            connection = http.client.HTTPConnection(host, server.server_address[1])
            for method in ("HEAD", "GET"):
                connection.request(method, "/basisgen.zip")
                response = connection.getresponse()
                body = response.read()
                assert response.status == 200 and response.msg.get_all("Cache-Control") == ["no-store"]
                assert int(response.getheader("Content-Length")) == len(server.RequestHandlerClass.package)
                assert len(body) == (0 if method == "HEAD" else len(server.RequestHandlerClass.package))
            connection.request("GET", "/")
            response = connection.getresponse()
            response.read()
            assert response.msg.get_all("Cache-Control") == ["no-store"]
            connection.request("GET", "/a%00b.js")  # not a traceback
            response = connection.getresponse()
            response.read()
            assert response.status == 400
            assert webapp.url(*server.server_address[:2]).startswith(
                "http://localhost:" if host == "127.0.0.1" else "http://[::1]:")
            # the port in use: one line and exit code 1
            capsys.readouterr()
            with pytest.raises(SystemExit) as raised:
                webapp.main(["--host", host, "--port", str(server.server_address[1]), "--no-browser"],
                            prog="basisgen-webapp")
            assert raised.value.code == 1
            error = capsys.readouterr().err
            assert error.count("\n") == 1 and "--port 0" in error and error.startswith("basisgen-webapp:")
        finally:
            server.shutdown()
            server.server_close()
    assert webapp.url("0.0.0.0", 8000) == "http://localhost:8000/"
    for port in ("99999", "-1", "abc"):
        with pytest.raises(SystemExit) as raised:
            webapp.main(["--port", port])
        assert raised.value.code == 2
    assert "is not a port" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        webapp.main(["--help"], prog="python -m basisgen.webapp")
    assert capsys.readouterr().out.startswith("usage: python -m basisgen.webapp")
