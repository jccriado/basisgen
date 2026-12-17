"""Matching problems (experimental): a UV theory, which of its fields are
heavy, and the EFT of its light fields, as one JSON document

    {
        "format": "basisgen.matching",
        "version": "0.1",
        "generator": {"name": "BasisGen", ...},
        "heavy": [field name],
        "uv": {"name": model name, "max_dimension": "4", "document": doc},
        "eft": {"name": model name, "max_dimension": "6", "document": doc},
        "edits": {...}, "base": {"uv": theory, "eft": theory},  # if edited
    }

where each `doc` is an operator document with a theory section (see
`serialization` and `theory`). `matching_problem` builds one from the
fields of the UV theory:

- UV: the basis of all the fields, with canonical kinetic terms, the mass
  terms of the fields with a mass parameter and a free coupling `lam...`
  for every other operator (`canonical_theory`: fields in their mass
  basis, without tadpoles or mixing);
- EFT: the Green's basis of the light fields, one `alpha...` per operator
  (`free_theory`); the light fields keep their UV masses in the particle
  classes.

With `counterterms`, the UV theory also gets the BMHV symmetry-restoring
counterterms of its fields up to its dimension (`basisgen.counterterms`,
spurions on the chiral fermions), each with a free coupling `ct...`:
they are written with the gauge bosons, like any other term.

Both bases have the settings of `explicit_basis.green_basis`. `edit`
renames UV parameters, sets them to zero or drops the baryon-number
violating terms; the generated theories are then kept as `base`.
The problem document (the JSON above) is meant for matching tools that
write their model files from it; `feynrules_files` gives the UV theory as
a plain FeynRules model.

Any field content is accepted: gauge fields of any gauge group, complex
and real scalars, Dirac and chiral fermions and complex and real (Proca)
vectors, with flavors. Heavy fields need a mass, so they are scalars,
Dirac fermions or vectors (chiral fermions are massless: Majorana masses
are not supported).
"""

import re

from basisgen.eft import EFT
from basisgen.explicit_basis import green_basis
from basisgen.feynrules import ModelWriter
from basisgen.lorentz import Chirality, LorentzKind
from basisgen.serialization import check_distinct_names, from_document, validate
from basisgen.theory import (
    baryon_violating_operators,
    canonical_theory,
    drop_operators,
    free_theory,
    rename_parameter,
    set_to_zero,
)

FORMAT = "basisgen.matching"
VERSION = "0.1"
SIDES = ("uv", "eft")

_SYMBOL = re.compile(r"^[A-Za-z][A-Za-z0-9]*$")
_MODEL_NAME = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


def check_choices(fields, heavy, masses, uv_name="UV", eft_name="EFT"):
    """Raise ValueError if the heavy fields, masses (see
    `matching_problem`) or model names are not valid, or if two different
    fields have one name (the heavy fields and masses are given by name)."""
    fields = list(fields)
    check_distinct_names(fields)
    names = {field.base_name for field in fields}
    bad = sorted(name for name in names if not _SYMBOL.match(name))
    if bad:
        raise ValueError("FeynRules needs field names of letters and digits: {}".format(", ".join(bad)))
    for model in (uv_name, eft_name):
        if not _MODEL_NAME.match(model):
            raise ValueError("model name '{}': use letters, digits and _".format(model))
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
    if set(heavy) == names - gauge:
        raise ValueError("at least one field besides the gauge fields must be light")
    massless = sorted(set(heavy) - set(masses))
    if massless:
        raise ValueError("heavy fields need a mass parameter: {}".format(", ".join(massless)))
    for name, mass in masses.items():
        if not _SYMBOL.match(mass):
            raise ValueError("mass parameter of {}: '{}' must be letters and digits".format(name, mass))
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
    uv["theory"] = canonical_theory(uv, masses, renormalizable=False)
    if counterterms not in (False, True, "spurion", "omega"):
        raise ValueError("unknown counterterms choice {!r}".format(counterterms))
    if counterterms:
        from basisgen.counterterms import add_counterterms, counterterm_basis, spurion_basis
        from basisgen.lorentz_structures import EpsilonPolicy

        builder = counterterm_basis if counterterms is True else spurion_basis
        basis = builder(
            EFT(algebra, fields), uv_dimension, epsilon_policy=EpsilonPolicy.MATCHMAKER,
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
                     counterterms=False):
    """The matching problem document of a UV theory with `fields` (the
    `Field`s of an `EFT`, conjugates included) onto the EFT of the fields
    not in `heavy` (names), the Green's basis of the light fields up to
    `eft_dimension`. `masses`: {field name: mass parameter}; the heavy
    fields need one, light fields without one are massless.
    `progress(stage, done, total)`, with stage "uv" or "eft", is called
    while the bases are generated. `generator`: extra entries for the
    document's `generator` (such as the web form). `counterterms`: add the
    BMHV counterterms to the UV theory (progress stage "counterterms"):
    True for the Omega = 1 basis (`counterterm_basis`), "spurion" for the
    spurion basis (`spurion_basis`, its spurion gauge fields written as
    background vector fields), "omega" for the spurion basis written with
    the spurions Omega (`omega.omega_document`)."""
    fields = list(fields)
    heavy, masses = set(heavy), dict(masses)
    check_choices(fields, heavy, masses, uv_name, eft_name)
    uv = uv_document(algebra, fields, masses, uv_dimension, counterterms, progress)

    light = [field for field in fields if field.base_name not in heavy]
    eft_basis = green_basis(EFT(algebra, light), eft_dimension, progress=_stage(progress, "eft"))
    eft = eft_basis.to_document(hermiticity=True)
    light_names = {field.base_name for field in light}
    eft["theory"] = free_theory(eft, masses={
        name: mass for name, mass in masses.items() if name in light_names
    })

    problem = problem_document(
        heavy,
        {"name": uv_name, "max_dimension": str(uv_dimension), "document": uv},
        {"name": eft_name, "max_dimension": str(eft_dimension), "document": eft},
        generator,
    )
    check(problem)
    return problem


def _normalized(edits):
    return dict(baryon=edits.get("baryon") or None, zero=list(edits.get("zero") or []),
                names=dict(edits.get("names") or {}))


def edit(problem, edits):
    """The matching problem with `edits` applied to its generated UV theory:

        {"baryon": {field: number} or null,  # drop the B-violating terms
         "zero": [parameter],                # set to 0
         "names": {parameter: new name}}     # rename

    applied in this order. Parameters are named as in the generated theory
    (the one built by `matching_problem`, kept in the problem as `base`
    once edited), so edits never compose: each call starts from it. Mass
    parameters of light fields are edited in the EFT too (the particle
    classes of both sides have the same masses); heavy fields keep their
    masses. The result records `edits`; empty edits give back the
    generated problem."""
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

    out = {key: value for key, value in problem.items() if key not in ("base", "edits")}
    out["uv"] = dict(problem["uv"], document=uv)
    if eft is not None:
        out["eft"] = dict(problem["eft"], document=eft)
    if edits["baryon"] or edits["zero"] or any(
        str(new).strip() not in ("", old) for old, new in edits["names"].items()
    ):
        out["base"] = base
        out["edits"] = edits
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
        from_document(entry["document"])
        errors = validate(entry["document"])
        if errors:
            raise ValueError("invalid {} document: {}".format(side.upper(), "; ".join(errors[:3])))
        if "theory" not in entry["document"]:
            raise ValueError("the {} document has no theory".format(side.upper()))
    if "base" in problem:
        base = problem["base"]
        if not (isinstance(base, dict) and all(isinstance(base.get(side), dict) for side in sides)):
            raise ValueError("the matching problem has an invalid base")


def check(problem):
    """Raise ValueError if `problem` is not a valid matching problem (its
    documents are validated and their plain FeynRules models built)."""
    check_documents(problem)
    for side in SIDES:
        ModelWriter(problem[side]["document"], problem[side]["name"])


def feynrules_files(problem, name=None):
    """{file name: text} of the UV theory as a plain FeynRules model."""
    writer = ModelWriter(problem["uv"]["document"], name or problem["uv"]["name"])
    return writer.files()
