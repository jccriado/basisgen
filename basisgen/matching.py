"""Matching problems (experimental): a UV theory, which of its fields are
heavy, and the EFT of its light fields.

`basisgen.EFT.matching_problem` builds one, a `MatchingProblem`:

```python
uv = bg.EFT(None, [phi, phi.conjugate, Sigma, B])
problem = uv.matching_problem(heavy=[Sigma], masses={Sigma: "MSigma", phi: "m"})
problem.save("problem.json")
```

A `MatchingProblem` is the problem document, a dict that is written as one
JSON document

    {
        "format": "basisgen.matching",
        "version": "0.1",
        "generator": {"name": "BasisGen", ...},
        "heavy": [field name],
        "uv": {"name": model name, "max_dimension": "4", "document": doc},
        "eft": {"name": model name, "max_dimension": "6", "document": doc},
        "edits": {...}, "base": {"uv": theory, "eft": theory},  # if edited
    }

where each `doc` is an operator document with a theory section (the
document format). Its two theories are:

- UV: the basis of all the fields, with canonical kinetic terms, the mass
  terms of the fields with a mass parameter and a free coupling `lam...`
  for every other operator (`canonical_theory`: fields in their mass
  basis, without tadpoles or mixing);
- EFT: the Green's basis of the light fields, one `alpha...` per operator
  (`free_theory`); the light fields keep their UV masses in the particle
  classes.

With `counterterms`, the UV theory also gets the BMHV symmetry-restoring
counterterms of its fields up to its dimension
(`basisgen.EFT.counterterm_basis`, spurions on the chiral fermions), each
with a free coupling `ct...`:
they are written with the gauge bosons, like any other term.

Both bases have the default options of `basisgen.EFT.green_basis`.
`MatchingProblem.edit` renames UV parameters, sets them to zero or drops
the baryon-number violating terms, and renames the Wilson coefficients of
the EFT; the generated theories are then kept as `base`. The two theories
share only the masses of the light fields: no other parameter has the same
name on both sides. The problem document (the JSON above) is meant for matching tools
that write their model files from it; `MatchingProblem.feynrules_files`
gives the UV theory as a plain FeynRules model. (The function
`matching_problem` of this module builds the plain dict from the gauge
algebra and the fields.)

A matching problem does not depend on FeynRules or on any other tool: it
is valid when its documents are (`check`). What a tool cannot take (a
gauge group, a representation, a name it reserves) is for the tool to
refuse; `feynrules_files` refuses what the FeynRules output cannot
write.

Any field content is accepted: gauge fields of any gauge group, complex
and real scalars, Dirac and chiral fermions and complex and real (Proca)
vectors, with flavors. Heavy fields need a mass, so they are scalars,
Dirac fermions or vectors (chiral fermions are massless: Majorana masses
are not supported).
"""

from __future__ import annotations

import copy
import json

from basisgen.eft import EFT
from basisgen.explicit_basis import green_basis
from basisgen.feynrules import ModelWriter  # for feynrules_files only
from basisgen.lorentz import Chirality, LorentzKind
from basisgen.serialization import (
    Document,
    _by_name,
    check_distinct_names,
    exact,
    read_json,
    validate,
    write_text,
)
from basisgen.theory import (
    baryon_number,
    baryon_violating_operators,
    canonical_theory,
    check_parameter_name,
    drop_operators,
    edit_arguments,
    edited_theory,
    free_theory,
    rename_parameter,
    set_to_zero,
)

FORMAT = "basisgen.matching"
VERSION = "0.1"
SIDES = ("uv", "eft")

def check_choices(fields, heavy, masses, uv_name="UV", eft_name="EFT"):
    """Raise ValueError if the heavy fields, masses (see
    `matching_problem`) or model names are not valid, or if two different
    fields have one name (the heavy fields and masses are given by name).
    The rules are those of the problem and its documents, not of a tool
    (FeynRules or a matching tool) that reads them."""
    fields = list(fields)
    check_distinct_names(fields)
    names = {field.base_name for field in fields}
    for model in (uv_name, eft_name):
        if not isinstance(model, str) or not model.strip():
            raise ValueError("the model names are non-empty strings, not {!r}".format(model))
    gauge = {field.name for field in fields if field.lorentz.kind == LorentzKind.FIELD_STRENGTH}
    chiral = {
        field.base_name for field in fields
        if field.lorentz.is_spinor and field.lorentz.chirality != Chirality.DIRAC
    }
    unknown = (set(heavy) | set(masses)) - names
    if unknown:
        raise ValueError("unknown fields: {}".format(", ".join(sorted(unknown))))
    if not heavy:
        raise ValueError("choose at least one heavy field")
    if set(heavy) & gauge or set(masses) & gauge:
        raise ValueError("gauge fields are massless and cannot be heavy")
    if set(heavy) & chiral or set(masses) & chiral:
        raise ValueError("chiral fermions are massless and cannot be heavy: {}".format(
            ", ".join(sorted((set(heavy) | set(masses)) & chiral))))
    massless = sorted(set(heavy) - set(masses))
    if massless:
        raise ValueError("heavy fields need a mass parameter: {}".format(", ".join(massless)))
    for name, mass in masses.items():
        check_parameter_name(mass, "the mass parameter of {}".format(name))
    used = list(masses.values())
    clashes = {mass for mass in used if used.count(mass) > 1 or mass in names}
    if clashes:
        raise ValueError("mass parameters must differ from each other and from the fields: {}"
                         .format(", ".join(sorted(clashes))))
    if uv_name == eft_name:
        raise ValueError("the UV and EFT models need different names")


def _stage(progress, name):
    if progress is None:
        return None
    return lambda done, total: progress(name, done, total)


def uv_document(algebra, fields, masses, uv_dimension=4, counterterms=False, progress=None):
    """The UV document of a matching problem (see `matching_problem`): the
    basis of `fields` up to `uv_dimension` with `canonical_theory`, plus the
    BMHV counterterms if asked."""
    uv_basis = green_basis(EFT(algebra, fields), uv_dimension, progress=_stage(progress, "uv"))
    uv = uv_basis.to_document(hermiticity=True)
    # the fields by their names in the document (`H'` -> `H`)
    uv["theory"] = canonical_theory(uv, _by_name(masses, uv, what="mass"), renormalizable=False)
    if counterterms not in (False, True, "spurion", "omega"):
        raise ValueError("unknown counterterms choice {!r}".format(counterterms))
    if counterterms:
        from basisgen.counterterms import add_counterterms, counterterm_basis

        basis = counterterm_basis(
            EFT(algebra, fields), uv_dimension, spurions=counterterms is not True,
            progress=_stage(progress, "counterterms"),
        )
        document = basis.to_document()
        if counterterms == "omega":
            from basisgen.omega import omega_document

            document = omega_document(document)
        uv = add_counterterms(uv, document)
    return uv


def problem_document(heavy, uv, eft, generator=None):
    """The matching problem document with entries `uv` and `eft`."""
    return {
        "format": FORMAT,
        "version": VERSION,
        "generator": dict({"name": "BasisGen"}, **(generator or {})),
        "heavy": sorted(heavy),
        "uv": uv,
        "eft": eft,
    }


def matching_problem(algebra, fields, heavy, masses, uv_dimension=4, eft_dimension=6,
                     uv_name="UV", eft_name="EFT", progress=None, generator=None,
                     counterterms=False) -> dict:
    r"""The matching problem document of a UV theory with `fields` (the
    `Field`s of an `EFT`, conjugates included) onto the EFT of the fields not
    in `heavy` (names), the Green's basis of the light fields up to
    `eft_dimension`. `masses`: {field name: mass parameter}; the heavy fields
    need one, light fields without one are massless.
    `progress(stage, done, total)`, with stage "uv" or "eft", is called while
    the bases are generated. `generator`: extra entries for the document's
    `generator` (such as the web form). `counterterms`: add the BMHV
    counterterms to the UV theory (progress stage "counterterms"): True for the
    $\Omega = 1$ basis (`counterterm_basis`), "spurion" for the spurion basis
    (`spurions=True`, its spurion gauge fields written as background vector
    fields), "omega" for the spurion basis written with the spurions $\Omega$
    (`omega.omega_document`)."""
    fields = list(fields)
    heavy, masses = set(heavy), dict(masses or {})
    check_choices(fields, heavy, masses, uv_name, eft_name)
    uv = uv_document(algebra, fields, masses, uv_dimension, counterterms, progress)

    light = [field for field in fields if field.base_name not in heavy]
    eft_basis = green_basis(EFT(algebra, light), eft_dimension, progress=_stage(progress, "eft"))
    eft = eft_basis.to_document(hermiticity=True)
    light_names = {field.base_name for field in light}
    eft["theory"] = free_theory(eft, masses=_by_name({
        name: mass for name, mass in masses.items() if name in light_names
    }, eft, what="mass"))

    problem = problem_document(
        list(_by_name(dict.fromkeys(heavy), uv)),
        {"name": uv_name, "max_dimension": str(uv_dimension), "document": uv},
        {"name": eft_name, "max_dimension": str(eft_dimension), "document": eft},
        generator,
    )
    check(problem)
    return problem


class MatchingProblem(dict):
    """A matching problem, made by `basisgen.EFT.matching_problem`: the
    problem document (see the module docstring), a dict, with its
    operations. Printed, it shows a summary. `MatchingProblem.load` reads
    one from a file, JSON text or a plain dict."""

    def __init__(self, problem):
        """`problem`: the dict of a problem document (`load` also reads
        files and JSON text, and validates it)."""
        if not isinstance(problem, dict):
            raise TypeError("a matching problem is a dict, not %s" % type(problem).__name__)
        if problem.get("format") == "basisgen.operators":
            raise ValueError("this is an operator document: use Document.load")
        if problem.get("format") != FORMAT:
            raise ValueError("not a BasisGen matching problem (format %r, not %r)"
                             % (problem.get("format"), FORMAT))
        if not isinstance(problem.get("version"), str):
            raise ValueError("the problem's version must be a string like %r, not %r"
                             % (VERSION, problem.get("version")))
        missing = [key for key in ("heavy",) + SIDES if key not in problem]
        if missing:
            raise ValueError("not a complete matching problem: no %s" % ", ".join(missing))
        super().__init__(problem)

    @classmethod
    def load(cls, source) -> MatchingProblem:
        """A `MatchingProblem` from a dict, JSON text or a path (a string
        or a `pathlib` path) to a JSON file, gzipped if its name ends in
        `.gz`, validated (`check`). A `MatchingProblem` is returned as it
        is."""
        if isinstance(source, MatchingProblem):
            return source
        problem = cls(source if isinstance(source, dict) else read_json(source, "matching problem"))
        check(problem)
        return problem

    def copy(self) -> MatchingProblem:
        """An independent copy (nothing shared with this one)."""
        return type(self)(copy.deepcopy(dict(self)))

    @property
    def heavy(self) -> list[str]:
        """The names of the heavy fields."""
        return list(self["heavy"])

    @property
    def uv(self) -> Document:
        """The UV theory: the document of the basis of all the fields, with
        its theory (as `basisgen.Document.canonical_theory` gives it)."""
        return Document.load(self["uv"]["document"])

    @property
    def eft(self) -> Document:
        """The EFT: the document of the Green's basis of the light fields,
        with a free coefficient for every operator (as
        `basisgen.Document.free_theory` gives it)."""
        return Document.load(self["eft"]["document"])

    def parameters(self, side="uv") -> list[str]:
        """The names of the parameters of the UV theory (masses and
        couplings) or, with `side="eft"`, of the EFT (masses and Wilson
        coefficients): those of `uv` and `eft`."""
        if side not in SIDES:
            raise ValueError("side is 'uv' or 'eft', not {!r}".format(side))
        return getattr(self, side).parameters()

    def edit(self, names=None, zero=None, baryon=None, eft_names=None) -> MatchingProblem:
        """The problem with its UV theory edited, as
        `basisgen.Document.edit`: `names` ({parameter: new name}) renames
        parameters, `zero` (a list of parameters) sets them to zero, and
        `baryon` ({field: baryon number}, the fields given as `Field`s or
        by name; the others have 0) drops the terms that violate baryon
        number (in the UV theory only: the EFT keeps all its operators).
        They are applied in the order `baryon`, `zero`, `names`, on the
        problem as it is: the parameters are named as `parameters` gives
        them. The mass of a light field is also edited in the EFT, and the
        mass of a heavy field cannot be set to zero.

        `eft_names` ({parameter: new name}) renames the parameters of the
        EFT, as `parameters("eft")` gives them: its Wilson coefficients
        (the masses of the light fields are those of the UV theory, renamed
        with `names`). No parameter of the EFT can take the name of one of
        the UV theory, or the other way round, except those masses.

        The problem records its edits next to the theory that
        `basisgen.EFT.matching_problem` generated, and a call adds its
        edits to them (its baryon numbers too, to those of the calls
        before it)."""
        names, zero = edit_arguments(names, zero)
        eft_names, _ = edit_arguments(eft_names, None)
        unknown = (set(zero) | set(names)) - set(self.parameters())
        if unknown:
            raise ValueError("unknown parameters {}".format(", ".join(sorted(unknown))))
        unknown = set(eft_names) - set(self.parameters("eft"))
        if unknown:
            raise ValueError("unknown EFT parameters {}".format(", ".join(sorted(unknown))))
        baryon = {  # exact text, as recorded in the problem
            field if isinstance(field, str) else field.base_name: exact(baryon_number(number))
            for field, number in dict(baryon or {}).items()
        }
        recorded = _normalized(self.get("edits") or {})
        generated = self._generated_names(recorded)
        merged = dict(recorded["names"])
        for current, new in names.items():
            merged[generated.get(current, current)] = new
        generated_eft = _renamed_back(recorded["eft_names"])
        merged_eft = dict(recorded["eft_names"])
        for current, new in eft_names.items():
            merged_eft[generated_eft.get(current, current)] = new
        return MatchingProblem(copy.deepcopy(edit(self, dict(
            baryon=dict(recorded["baryon"] or {}, **baryon) or None,
            zero=recorded["zero"] + [generated.get(name, name) for name in zero],
            names=merged,
            eft_names=merged_eft,
        ))))

    def _generated_names(self, edits):
        """{name of a parameter: its name in the generated UV theory}, for
        the parameters that the recorded `edits` renamed."""
        if not edits["names"]:
            return {}
        document = dict(self["uv"]["document"], theory=self["base"]["uv"])
        theory = edited_theory(document, zero=edits["zero"], baryon=edits["baryon"])
        current = {parameter["name"] for parameter in theory["parameters"]}
        generated = {}
        for old, new in edits["names"].items():
            new = str(new).strip()
            if old in current and new and new != old:
                generated[new] = generated.pop(old, old)
                current = current - {old} | {new}
        return generated

    def feynrules_files(self, name=None) -> dict[str, str]:
        """{file name: text} of the UV theory as a plain FeynRules model
        (named `name`; by default, the name of the UV model)."""
        return feynrules_files(self, name)

    def to_document(self) -> dict:
        """The problem document, as a plain dict."""
        return dict(self)

    def to_json(self, indent=None) -> str:
        """The problem document as JSON text."""
        return json.dumps(self, indent=indent, ensure_ascii=False)

    def save(self, path, indent=None) -> None:
        """Write the problem document to a JSON file, in UTF-8, gzipped if
        its name ends in `.gz` (`load` reads it)."""
        write_text(path, self.to_json(indent))

    def to_text(self) -> str:
        """A summary: the models, the heavy fields and the numbers of
        parameters and operators."""
        uv, eft = self["uv"], self["eft"]
        return "\n".join([
            "Matching {} (dimension {}) onto {} (dimension {})".format(
                uv["name"], uv["max_dimension"], eft["name"], eft["max_dimension"]
            ),
            "  heavy fields: {}".format(", ".join(self.heavy)),
            "  {}: {} parameters".format(uv["name"], len(self.parameters("uv"))),
            "  {}: {} operators, {} parameters".format(
                eft["name"], self.eft.count(), len(self.parameters("eft"))
            ),
        ])

    def __str__(self):
        return self.to_text()

    def __repr__(self):
        return "<MatchingProblem: {} onto {}, heavy {}>".format(
            self["uv"]["name"], self["eft"]["name"], ", ".join(self.heavy)
        )


def _normalized(edits):
    return dict(baryon=edits.get("baryon") or None, zero=list(edits.get("zero") or []),
                names=dict(edits.get("names") or {}),
                eft_names=dict(edits.get("eft_names") or {}))


def _renamed_back(renames):
    """{name of a parameter: its generated name}, for the parameters that
    `renames` ({generated name: new name}, applied in order) renamed.
    For the EFT, whose renames are the only edits of its parameters."""
    generated = {}
    for old, new in renames.items():
        new = str(new).strip()
        if new and new != old:
            generated[new] = generated.pop(old, old)
    return generated


def _changed(renames):
    return any(str(new).strip() not in ("", old) for old, new in renames.items())


def edit(problem, edits) -> dict:
    """The matching problem with `edits` applied to its generated UV theory:

        {"baryon": {field: number} or null,  # drop the B-violating terms
         "zero": [parameter],                # set to 0
         "names": {parameter: new name},     # rename
         "eft_names": {parameter: new name}} # rename in the EFT

    applied in this order (`eft_names` renames the parameters of the EFT
    other than the light masses). Parameters are named as in the generated theory
    (the one built by `matching_problem`, kept in the problem as `base`
    once edited), so edits never compose: each call starts from it. Mass
    parameters of light fields are edited in the EFT too (the particle
    classes of both sides have the same masses); heavy fields keep their
    masses. The UV theory and the EFT share only the light masses: the
    edits cannot give a parameter of one the name of one of the other. The
    result records `edits`; empty edits give back the generated problem."""
    return apply_edits(problem, edits)


def apply_edits(problem, edits, sides=SIDES, check_edits=None, baryon_defaults=None, checker=None):
    """`edit` on the documents of `sides` ("uv", and "eft" if the EFT has a
    document). `check_edits(base, heavy_masses, edits)` may refuse edits,
    `baryon_defaults` gives the baryon numbers of fields the edits leave
    out, `checker` checks the result (by default `check`)."""
    edits = _normalized(edits)
    base = problem.get("base") or {side: problem[side]["document"]["theory"] for side in sides}
    uv = dict(problem["uv"]["document"], theory=base["uv"])
    eft = dict(problem["eft"]["document"], theory=base["eft"]) if "eft" in sides else None
    declared = {p["name"] for p in base["uv"]["parameters"]}
    unknown = (set(edits["zero"]) | set(edits["names"])) - declared
    if unknown:
        raise ValueError("unknown parameters {}".format(", ".join(sorted(unknown))))
    if edits["eft_names"]:
        if eft is None:
            raise ValueError("the EFT has no document to edit")
        light_masses = set(base["eft"]["masses"].values())
        unknown = set(edits["eft_names"]) - {p["name"] for p in base["eft"]["parameters"]}
        if unknown:
            raise ValueError("unknown EFT parameters {}".format(", ".join(sorted(unknown))))
        shared = sorted(light_masses & set(edits["eft_names"]))
        if shared:
            raise ValueError("the masses of the light fields are those of the UV theory: rename "
                             "them on its side: {}".format(", ".join(shared)))
    heavy_masses = {base["uv"]["masses"][name] for name in problem["heavy"]}
    fixed = sorted(heavy_masses & set(edits["zero"]))
    if fixed:
        raise ValueError("the mass of a heavy field cannot be 0: {}".format(", ".join(fixed)))
    if check_edits is not None:
        check_edits(base, heavy_masses, edits)

    def apply(change, *arguments):
        nonlocal uv, eft
        light_mass = eft is not None and arguments[0] in eft["theory"]["masses"].values()
        uv = dict(uv, theory=change(uv, *arguments))
        if light_mass:
            eft = dict(eft, theory=change(eft, *arguments))

    if edits["baryon"]:
        numbers = dict(edits["baryon"])
        for name, number in (baryon_defaults or {}).items():
            numbers.setdefault(name, number)
        uv = dict(uv, theory=drop_operators(uv, baryon_violating_operators(uv, numbers)))
    for name in edits["zero"]:
        if name in {p["name"] for p in uv["theory"]["parameters"]}:
            apply(set_to_zero, name)
    current = {p["name"] for p in uv["theory"]["parameters"]}
    for old, new in edits["names"].items():
        new = str(new).strip()
        if old in current and new and new != old:
            apply(rename_parameter, old, new)
    if eft is not None:
        current = {p["name"] for p in eft["theory"]["parameters"]}
        for old, new in edits["eft_names"].items():
            new = str(new).strip()
            if old in current and new and new != old:
                eft = dict(eft, theory=rename_parameter(eft, old, new))
                current = current - {old} | {new}
        light_masses = set(eft["theory"]["masses"].values())
        both = ({p["name"] for p in uv["theory"]["parameters"]} & current) - light_masses
        if both:
            raise ValueError("the UV theory and the EFT cannot share parameter names (only the "
                             "masses of the light fields): {}".format(", ".join(sorted(both))))

    out = {key: value for key, value in problem.items() if key not in ("base", "edits")}
    out["uv"] = dict(problem["uv"], document=uv)
    if eft is not None:
        out["eft"] = dict(problem["eft"], document=eft)
    if edits["baryon"] or edits["zero"] or _changed(edits["names"]) or _changed(edits["eft_names"]):
        out["base"] = base
        out["edits"] = {key: value for key, value in edits.items() if key != "eft_names" or value}
    (checker or check)(out)
    return out


def check_documents(problem, sides=SIDES):
    """Raise ValueError if `problem` is not a matching problem whose
    entries `sides` have valid documents with theories."""
    if not isinstance(problem, dict) or problem.get("format") != FORMAT:
        raise ValueError("not a BasisGen matching problem")
    if str(problem.get("version", "")).split(".")[0] != VERSION.split(".")[0]:
        raise ValueError("unsupported matching problem version {}".format(problem.get("version")))
    for side in sides:
        entry = problem.get(side)
        if not isinstance(entry, dict) or not isinstance(entry.get("document"), dict):
            raise ValueError("the matching problem has no {} model".format(side.upper()))
        Document.load(entry["document"])
        errors = validate(entry["document"])
        if errors:
            raise ValueError("invalid {} document: {}".format(side.upper(), "; ".join(errors[:3])))
        if "theory" not in entry["document"]:
            raise ValueError("the {} document has no theory".format(side.upper()))
    if "base" in problem:
        base = problem["base"]
        if not (isinstance(base, dict) and all(isinstance(base.get(side), dict) for side in sides)):
            raise ValueError("the matching problem has an invalid base")


def check(problem) -> None:
    """Raise ValueError if `problem` is not a valid matching problem: its
    documents are valid and have theories, and its heavy fields are fields
    of the UV theory with a mass, which the EFT does not have. Whether a
    tool can take the problem (FeynRules: `feynrules_files`) is not
    checked."""
    check_documents(problem)
    heavy = problem.get("heavy")
    if not isinstance(heavy, list) or not heavy or not all(isinstance(name, str) for name in heavy):
        raise ValueError("the heavy fields of the matching problem are a non-empty list of names")
    uv, eft = (problem[side]["document"] for side in SIDES)
    uv_fields = {field["name"] for field in uv["model"]["fields"]}
    eft_fields = {field["name"] for field in eft["model"]["fields"]}
    masses = uv["theory"].get("masses") or {}
    for name in heavy:
        if name not in uv_fields:
            raise ValueError("the heavy field {} is not a field of the UV theory".format(name))
        if name in eft_fields:
            raise ValueError("the heavy field {} is a field of the EFT".format(name))
        if name not in masses:
            raise ValueError("the heavy field {} has no mass in the UV theory".format(name))
    if not eft_fields <= uv_fields:
        raise ValueError("fields of the EFT that the UV theory does not have: {}".format(
            ", ".join(sorted(eft_fields - uv_fields))))


def feynrules_files(problem, name=None) -> dict[str, str]:
    """{file name: text} of the UV theory as a plain FeynRules model."""
    writer = ModelWriter(problem["uv"]["document"], name or problem["uv"]["name"])
    return writer.files()


__all__ = [
    "MatchingProblem", "matching_problem", "edit", "check", "feynrules_files", "FORMAT",
    "VERSION",
]
