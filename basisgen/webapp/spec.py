"""The definition of an EFT in the web app: a JSON-serializable dict (the
*spec*) that the page edits, saves and loads, and its translation into a
`basisgen.EFT` and into a Python script.

```json
{
  "format": "basisgen.webapp.eft", "version": 1,
  "name": "Toy",
  "algebra": "SU2",
  "n_u1": 1,
  "fields": [
    {"name": "H", "lorentz": "scalar", "irrep": ["1"], "charges": ["1/2"],
     "flavors": 1, "real": false, "heavy": false, "mass": "mH"}
  ]
}
```

- `algebra`: the simple factors, as `basisgen.algebra` takes them
  (`"SU3 x SU2"`; `""` for none).
- `n_u1`: the number of U(1) factors; every field has that many charges
  (exact numbers as text: `"1/2"`, `"-1"`, `"0.5"`).
- `irrep`: the Dynkin labels of the field's gauge irrep, one string per
  simple factor (`["1 0", "1"]` for a triplet doublet of SU3 x SU2), or
  one string of all of them (`"1 0 1"`), which `load` splits.
- `real`: the field is listed without its conjugate.
- `heavy` and `mass`: for the matching problem; `mass` is the name of the
  mass parameter (empty: massless).
"""

from __future__ import annotations

import functools
import keyword
import re
import warnings
from fractions import Fraction

import basisgen as bg
from basisgen.representations import Irrep
from basisgen.theory import check_parameter_name
from basisgen.serialization import algebra_id, simple_factors
from basisgen.weights import Weight

FORMAT = "basisgen.webapp.eft"
VERSION = 1

# {name in the spec: (the Lorentz type of basisgen, its description)}
LORENTZ = {
    "scalar": (bg.scalar, "scalar"),
    "L_spinor": (bg.L_spinor, "left-handed spinor"),
    "R_spinor": (bg.R_spinor, "right-handed spinor"),
    "Dirac_spinor": (bg.Dirac_spinor, "Dirac spinor"),
    "vector": (bg.vector, "massive vector"),
    "field_strength": (bg.field_strength, "field strength"),
}

# the Lorentz types whose fields are listed without a conjugate by default
REAL_BY_DEFAULT = {"field_strength"}



def _massless(lorentz):
    """Whether the fields of a Lorentz type are massless, as the matching
    problems of basisgen take them (`basisgen.matching.check_choices`):
    field strengths and chiral fermions."""
    from basisgen.lorentz import Chirality, LorentzKind

    return lorentz.kind == LorentzKind.FIELD_STRENGTH or (
        lorentz.is_spinor and lorentz.chirality != Chirality.DIRAC)


# the Lorentz types whose fields may have a mass, and be heavy in a
# matching problem (chiral fermions and field strengths are massless)
MASSIVE = {key for key, (lorentz, _) in LORENTZ.items() if not _massless(bg.Field("x", lorentz).lorentz)}

_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_']*")


class SpecError(ValueError):
    """An error in the spec: `errors` is a list of {"field": index of the
    field or None, "key": the entry, "message": text}."""

    def __init__(self, errors):
        super().__init__("; ".join(error["message"] for error in errors))
        self.errors = errors


def _lorentz_name(field):
    for name, (lorentz, _) in LORENTZ.items():
        if bg.Field("x", lorentz).lorentz == field.lorentz:
            return name
    raise ValueError("field {}: a Lorentz type the web app does not have".format(field.name))


def _charge_text(value):
    if not isinstance(value, (int, float, Fraction)):
        value = str(value)  # a sympy number
    return str(exact_fraction(value))


# an exact rational as text: an integer, a decimal or a fraction of
# integers (not 1e2, 0x10 or 1_000)
_RATIONAL = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:/\d+)?")


def exact_fraction(value):
    """The exact `Fraction` of a number of the page: its text (`"1/3"`,
    `"-1"`, `"0.5"`; spaces are ignored), an integer, or a float (from a
    JSON number), which is taken as the fraction of smallest denominator
    that gives that float (`0.16666666666666666` is 1/6). Raises
    ValueError."""
    if isinstance(value, bool):
        raise ValueError("{!r} is not a number".format(value))
    if isinstance(value, (int, Fraction)):
        return Fraction(value)
    if isinstance(value, float):
        if value != value or value in (float("inf"), float("-inf")):
            raise ValueError("{!r} is not a number".format(value))
        fraction = Fraction(value).limit_denominator(10**6)
        return fraction if float(fraction) == value else Fraction(repr(value))
    if not isinstance(value, str):
        raise ValueError("{!r} is not a number".format(value))
    text = value.replace(" ", "")
    if not _RATIONAL.fullmatch(text):
        raise ValueError("{!r} is not an exact number".format(value.strip()))
    try:
        return Fraction(text)
    except ZeroDivisionError:
        raise ValueError("{!r} divides by zero".format(value.strip())) from None


def parse_charge(text):
    """An exact charge from its text (`"1/2"`, `"-1"`, `"0.5"`; empty: 0) or
    a number (see `exact_fraction`)."""
    if isinstance(text, str) and not text.strip():
        return Fraction(0)
    try:
        return exact_fraction(text)
    except ValueError as error:
        raise ValueError("{} (write charges as 1/2, -1 or 0.5)".format(error)) from None


# the largest rank of a simple factor that the page takes
MAX_RANK = 16


def algebra_text(text):
    """The name of an algebra as `basisgen.algebra` takes it: `X` and `×`
    between the factors become `x`."""
    text = str(text or "").replace("×", " x ").replace("X", " x ")
    return re.sub(r"\s+", " ", text).strip()


def algebra_factors(algebra_text_):
    """[{"id": "SU3", "rank": 2}] of the simple factors of an algebra's
    name; raises ValueError for a wrong name."""
    algebra = bg.algebra(algebra_text(algebra_text_))
    factors = [
        {"id": algebra_id(factor), "rank": factor.rank, "algebra": factor}
        for factor in simple_factors(algebra)
    ]
    for factor in factors:
        if factor["rank"] > MAX_RANK:
            raise ValueError("{} has rank {}: the web app takes simple factors up to rank {}".format(
                factor["id"], factor["rank"], MAX_RANK))
    return factors


def _labels(text):
    if isinstance(text, (list, tuple)):
        text = " ".join(map(str, text))
    text = str(text or "").replace(",", " ").strip()
    try:
        return [int(label) for label in text.split()]
    except ValueError:
        raise ValueError("{!r}: Dynkin labels are integers, as '1 0'".format(text)) from None


# the largest Dynkin label the page takes: larger irreps are far beyond what
# the bases can be computed for
MAX_LABEL = 99


def _irrep_labels(irrep, factors):
    """The Dynkin labels of each factor, from the spec's entry."""
    if isinstance(irrep, str):  # all factors in a row
        labels = _labels(irrep)
        if not labels and factors:
            labels = [0] * sum(factor["rank"] for factor in factors)
        rank = sum(factor["rank"] for factor in factors)
        if len(labels) != rank:
            raise ValueError("{} Dynkin labels for rank {}".format(len(labels), rank))
        irrep, start = [], 0
        for factor in factors:
            irrep.append(labels[start:start + factor["rank"]])
            start += factor["rank"]
    irrep = list(irrep or [])
    if len(irrep) != len(factors):
        if not any(_labels(entry) for entry in irrep):  # empty: the singlet
            return [[0] * factor["rank"] for factor in factors]
        raise ValueError("one irrep per simple factor: {} for {}".format(len(irrep), len(factors)))
    out = []
    for factor, entry in zip(factors, irrep):
        labels = _labels(entry) or [0] * factor["rank"]
        if len(labels) != factor["rank"]:
            raise ValueError(
                "{} has rank {}: its irreps have {} Dynkin label{} (as '{}'), not {!r}".format(
                    factor["id"], factor["rank"], factor["rank"],
                    "" if factor["rank"] == 1 else "s", " ".join(["1"] + ["0"] * (factor["rank"] - 1)),
                    " ".join(map(str, labels)),
                )
            )
        if any(label < 0 for label in labels):
            raise ValueError("Dynkin labels are non-negative")
        if any(label > MAX_LABEL for label in labels):
            raise ValueError("Dynkin labels up to {} here, not {}".format(
                MAX_LABEL, max(labels)))
        out.append(labels)
    return out


def _irrep_name(factors, labels):
    """The dimensions of the irrep of each factor: `(3, 2)`, `1`."""
    dimensions = [
        Irrep(factor["algebra"], Weight(entry)).dimension for factor, entry in zip(factors, labels)
    ]
    if not dimensions:
        return "1"
    if len(dimensions) == 1:
        return str(dimensions[0])
    return "({})".format(", ".join(map(str, dimensions)))


# the names of the irreps of SU(2) by dimension
_SU2_NAMES = {1: "singlet", 2: "doublet", 3: "triplet", 4: "quadruplet", 5: "quintuplet"}


def _unit(rank, *positions, scale=1):
    """The Dynkin labels with `scale` at `positions` and 0 elsewhere."""
    labels = [0] * rank
    for position in positions:
        labels[position] += scale
    return tuple(labels)


def _bar(name):
    """`name` with a bar over it (a combining overline on each character)."""
    return "".join(character + "\u0305" for character in name)


def named_irreps(factor):
    """The common irreps of a simple factor (an entry of `algebra_factors`),
    for the page to offer by name: [{"labels": "1 0", "name": "3",
    "title": "fundamental"}], by dimension.

    - SU(N): the singlet, the fundamental and the antifundamental, the
      adjoint, and the symmetric and antisymmetric products of two
      fundamentals; SU(2) up to the quintuplet, and SU(3) also the 10 and
      the 27.
    - The other algebras: the singlet, the adjoint, and the irreps of the
      fundamental weights that are not larger than the adjoint.

    An irrep is named by its dimension. Of an irrep and its conjugate, the
    one with the larger labels (read from the left) has no bar: the 3 of
    SU(3) is `1 0`, its 3̅ is `0 1`. Other irreps of the same dimension have
    primes."""
    return [dict(entry) for entry in _named_irreps(str(factor["algebra"]))]


@functools.lru_cache(maxsize=32)
def _named_irreps(code):
    """`named_irreps` of the simple algebra of `code` ("A2"), as a tuple:
    the page checks the spec at every change, and the dimensions of the
    irreps of large algebras take a while."""
    algebra = bg.algebra(code)
    series, rank = code[0], algebra.rank
    titles = {}

    def add(labels, title=""):
        titles.setdefault(labels, title)

    add(_unit(rank), "singlet")
    adjoint = tuple(algebra.highest_root)
    if series == "A" and rank == 1:
        for label in range(5):
            add((label,), _SU2_NAMES[label + 1] + (" (adjoint)" if label == 2 else ""))
    elif series == "A":
        last = rank - 1
        add(_unit(rank, 0), "fundamental")
        add(_unit(rank, last), "antifundamental")
        add(adjoint, "adjoint")
        add(_unit(rank, 0, scale=2), "symmetric")
        add(_unit(rank, last, scale=2), "symmetric")
        if rank > 2:
            add(_unit(rank, 1), "antisymmetric")
            add(_unit(rank, last - 1), "antisymmetric")
        if rank == 2:
            add((3, 0))
            add((0, 3))
            add((2, 2))
    else:
        add(adjoint, "adjoint")
        largest = Irrep(algebra, Weight(list(adjoint))).dimension
        dimensions = {}
        for position in range(rank):
            labels = _unit(rank, position)
            dimensions[labels] = Irrep(algebra, Weight(list(labels))).dimension
        smallest = min(dimensions.values())
        # SO(N), with the labels of Bourbaki: the vector is the first
        # fundamental weight, the spinors the last one (two of SO(2n))
        spinors = {"B": [rank - 1], "D": [rank - 2, rank - 1]}.get(series, [])
        for position, (labels, dimension) in enumerate(dimensions.items()):
            if dimension > largest:
                continue
            if series in "BD" and position == 0:
                add(labels, "vector")
            elif position in spinors:
                add(labels, "spinor")
            else:
                add(labels, "fundamental" if dimension == smallest else "")

    irreps = {labels: Irrep(algebra, Weight(list(labels))) for labels in titles}
    order = sorted(titles, key=lambda labels: (irreps[labels].dimension, [-label for label in labels]))
    names = {}
    for labels in order:
        irrep = irreps[labels]
        conjugate = tuple(irrep.conjugate.highest_weight)
        if conjugate != labels and conjugate in names:
            names[labels] = _bar(names[conjugate])
        else:
            # the irreps of this dimension before it, not counting the conjugates
            others = [other for other, name in names.items()
                      if irreps[other].dimension == irrep.dimension and "\u0305" not in name]
            names[labels] = str(irrep.dimension) + ["", "\u2032", "\u2033", "\u2034"][min(len(others), 3)]
    return tuple({"labels": " ".join(map(str, labels)), "name": names[labels], "title": titles[labels]}
                 for labels in order)


def _charge_entry(charge):
    """A charge of the spec as text: numbers are converted exactly (see
    `exact_fraction`), text is kept as it is typed."""
    if isinstance(charge, (int, float)) and not isinstance(charge, bool):
        try:
            return str(exact_fraction(charge))
        except ValueError:
            pass
    return str(charge)


def normalized(spec):
    """The spec with every entry present and in its canonical type (the
    defaults filled in). Does not check its values, but raises `SpecError`
    for entries of the wrong type (a field that is not an object, `real`
    that is not true or false, ...) and for another format or version."""
    errors = []

    def error(message, field=None, key=None):
        errors.append({"field": field, "key": key, "message": message})

    if spec is None:
        spec = {}
    if not isinstance(spec, dict):
        raise SpecError([{"field": None, "key": None,
                          "message": "a theory is a JSON object, not {}".format(_json_type(spec))}])
    if spec.get("format", FORMAT) != FORMAT:
        error("not a theory of the BasisGen web app (its format is {!r}, not {!r})".format(
            spec.get("format"), FORMAT), key="format")
    if spec.get("version", VERSION) != VERSION or isinstance(spec.get("version"), bool):
        error("version {!r} of the theory format: this BasisGen reads version {}".format(
            spec.get("version"), VERSION), key="version")
    for key in ("name", "algebra"):
        if not isinstance(spec.get(key) or "", str):
            error("the theory's {!r} is text, not {}".format(key, _json_type(spec[key])), key=key)
    entries = spec.get("fields") or []
    if not isinstance(entries, list):
        error("'fields' is a list of fields, not {}".format(_json_type(entries)), key="fields")
        entries = []
    fields = []
    for index, field in enumerate(entries):
        label = "field {}".format(index + 1)
        if not isinstance(field, dict):
            error("{}: a field is a JSON object, not {}".format(label, _json_type(field)), index, "name")
            continue
        if isinstance(field.get("name"), str) and field["name"].strip():
            label = "field {} ({})".format(index + 1, field["name"].strip())
        problems = len(errors)
        for key in ("name", "lorentz", "mass"):
            if not isinstance(field.get(key) or "", str):
                error("{}: {!r} is text, not {}".format(label, key, _json_type(field[key])), index, key)
        for key in ("real", "heavy"):
            if field.get(key) is not None and not isinstance(field[key], bool):
                error("{}: {!r} is true or false, not {}".format(label, key, json_text(field[key])),
                      index, key)
        irrep = field.get("irrep")
        if irrep is None:
            irrep = []
        elif isinstance(irrep, list):
            for entry in irrep:
                if not (isinstance(entry, str) or isinstance(entry, int) and not isinstance(entry, bool)
                        or isinstance(entry, list) and all(isinstance(label_, int) and not isinstance(label_, bool)
                                                           for label_ in entry)):
                    error("{}: 'irrep' has one entry of Dynkin labels per simple factor, as "
                          "[\"1 0\", \"1\"], not {}".format(label, json_text(irrep)), index, "irrep")
                    break
        elif not isinstance(irrep, str):
            error("{}: 'irrep' has one entry of Dynkin labels per simple factor, as [\"1 0\", \"1\"], "
                  "not {}".format(label, json_text(irrep)), index, "irrep")
        charges = field.get("charges")
        if charges is None:
            charges = []
        elif not isinstance(charges, list) or any(
                isinstance(charge, bool) or not isinstance(charge, (str, int, float)) for charge in charges):
            error("{}: 'charges' is a list of one charge per U(1) factor, as [\"1/2\"], not {}".format(
                label, json_text(charges)), index, "charges")
            charges = []
        if len(errors) > problems:
            continue
        lorentz = field.get("lorentz") or "scalar"
        fields.append({
            "name": str(field.get("name") or "").strip(),
            "lorentz": lorentz,
            "irrep": irrep,
            "charges": [_charge_entry(charge) for charge in charges],
            "flavors": field.get("flavors", 1),
            "real": bool(field.get("real", lorentz in REAL_BY_DEFAULT)),
            "heavy": bool(field.get("heavy", False)),
            "mass": str(field.get("mass") or "").strip(),
        })
    if errors:
        raise SpecError(errors)
    return {
        "format": FORMAT,
        "version": VERSION,
        "name": str(spec.get("name") or "").strip(),
        "algebra": algebra_text(spec.get("algebra")),
        "n_u1": spec.get("n_u1", 0),
        "fields": fields,
    }


def _json_type(value):
    if isinstance(value, bool):
        return "true or false"
    if value is None:
        return "null"
    return {dict: "an object", list: "a list", str: "text", int: "a number",
            float: "a number"}.get(type(value), type(value).__name__)


def json_text(value, limit=40):
    import json

    try:
        text = json.dumps(value, ensure_ascii=False)
    except (TypeError, ValueError):
        text = repr(value)
    return text if len(text) <= limit else text[:limit - 1] + "…"


def load(spec):
    """The spec of a theory file (what the page opens), normalized (see
    `normalized`; it raises `SpecError` for another format or version and
    for entries of the wrong type), with the irreps as one entry per
    simple factor: an irrep given as one string of all the Dynkin labels
    (`"1 0 1"` for SU3 x SU2) is split by the ranks of the factors. It
    does not check the values: the page checks them as they are edited."""
    if not isinstance(spec, dict) or spec.get("format") != FORMAT:
        raise SpecError([{"field": None, "key": "format",
                          "message": "not a theory of the BasisGen web app (a JSON object with "
                                     "\"format\": \"{}\")".format(FORMAT)}])
    spec = normalized(spec)
    try:
        factors = algebra_factors(spec["algebra"])
    except (ValueError, TypeError):
        factors = None
    errors = []
    for index, field in enumerate(spec["fields"]):
        if not isinstance(field["irrep"], str):
            continue
        labels = field["irrep"]
        if factors is None:
            errors.append({"field": index, "key": "irrep", "message": (
                "field {} ({}): the irrep {!r} cannot be split into the simple factors of the "
                "algebra {!r}".format(index + 1, field["name"], labels, spec["algebra"]))})
            continue
        try:
            field["irrep"] = [" ".join(map(str, part)) for part in _irrep_labels(labels, factors)]
        except ValueError as error:
            errors.append({"field": index, "key": "irrep", "message": (
                "field {} ({}): the irrep {!r}: {}; give one entry per simple factor of {}, as "
                "[{}]".format(index + 1, field["name"], labels, error,
                              " x ".join(factor["id"] for factor in factors) or "no simple factor",
                              ", ".join('"{}"'.format(" ".join(["1"] + ["0"] * (factor["rank"] - 1)))
                                        for factor in factors)))})
    if errors:
        raise SpecError(errors)
    return spec


class Model:
    """A checked spec: the `basisgen.EFT` (`eft`), the fields by name
    (`fields`, the unconjugated ones), and a description of each field
    for the page (`summary`)."""

    def __init__(self, spec):
        spec = normalized(spec)
        self.spec = spec
        errors = []

        def error(message, field=None, key=None):
            errors.append({"field": field, "key": key, "message": message})

        try:
            self.factors = algebra_factors(spec["algebra"])
        except Exception as exception:  # any error of the library for a wrong algebra
            error(str(exception) if isinstance(exception, ValueError)
                  else "{}: {}".format(type(exception).__name__, exception), key="algebra")
            raise SpecError(errors)
        algebra = bg.algebra(spec["algebra"])
        n_u1 = spec["n_u1"]
        if not (isinstance(n_u1, int) and not isinstance(n_u1, bool) and 0 <= n_u1 <= 8):
            error("the number of U(1) factors is an integer from 0 to 8", key="n_u1")
            raise SpecError(errors)

        self.fields = {}
        self.summary = []
        listed = []
        seen = set()
        for index, entry in enumerate(spec["fields"]):
            name = entry["name"]
            problems = len(errors)
            if not _NAME.fullmatch(name or ""):
                error("field {}: a name starts with a letter and has letters, digits, _ "
                      "and '".format(index + 1), index, "name")
            elif name in seen:
                error("two fields are named {}".format(name), index, "name")
            elif keyword.iskeyword(name):
                error("{} is a Python keyword".format(name), index, "name")
            seen.add(name)
            label = name or "{}".format(index + 1)
            if entry["lorentz"] not in LORENTZ:
                error("field {}: unknown Lorentz type {!r}".format(label, entry["lorentz"]),
                      index, "lorentz")
            try:
                labels = _irrep_labels(entry["irrep"], self.factors)
            except ValueError as exception:
                error("field {}: {}".format(label, exception), index, "irrep")
                labels = None
            charges = []
            for charge in entry["charges"][n_u1:]:
                if parse_charge_or_none(charge):
                    error("field {}: more charges than U(1) factors".format(label), index, "charges")
                    break
            for position in range(n_u1):
                text = entry["charges"][position] if position < len(entry["charges"]) else "0"
                try:
                    charges.append(parse_charge(text))
                except ValueError as exception:
                    error("field {}: {}".format(label, exception), index, "charges")
            flavors = entry["flavors"]
            if isinstance(flavors, str) and flavors.strip().isdigit():
                flavors = int(flavors)
            if not (isinstance(flavors, int) and not isinstance(flavors, bool) and flavors >= 1):
                error("field {}: the number of flavors is a positive integer".format(label),
                      index, "flavors")
            massive = entry["lorentz"] in MASSIVE
            title = LORENTZ.get(entry["lorentz"], (None, "field"))[1]
            if entry["mass"] and not massive:
                error("field {}: a {} is massless: it has no mass parameter".format(label, title),
                      index, "mass")
            elif entry["mass"]:
                try:  # the rule of the parameters of basisgen's theories
                    check_parameter_name(entry["mass"], "its mass parameter")
                except (TypeError, ValueError) as exception:
                    error("field {}: {}".format(label, exception), index, "mass")
            if entry["heavy"] and not massive:
                error("field {}: a {} is massless and cannot be heavy".format(label, title),
                      index, "heavy")
            elif entry["heavy"] and not entry["mass"]:
                error("field {}: a heavy field needs a mass".format(label), index, "mass")
            if len(errors) > problems:
                self.summary.append(None)
                continue
            irrep = Irrep(algebra, Weight([label for part in labels for label in part]))
            try:
                field = bg.Field(name, LORENTZ[entry["lorentz"]][0], irrep,
                                 charges, number_of_flavors=flavors)
            except (TypeError, ValueError) as exception:
                error("field {}: {}".format(label, exception), index, "name")
                self.summary.append(None)
                continue
            self.fields[name] = field
            listed.append(field)
            if not entry["real"]:
                listed.append(field.conjugate)
            self.summary.append({
                "name": name,
                "irrep": _irrep_name(self.factors, labels),
                "statistics": field.statistics.name.lower(),
                "dimension": str(Fraction(field.dimension).limit_denominator(100)),
                "self_conjugate_irrep": irrep.conjugate == irrep and not any(charges),
            })
        if not spec["fields"]:
            error("the EFT has no fields", key="fields")
        self._check_masses(error)
        if errors:
            raise SpecError(errors)
        self.warnings = []
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                self.eft = bg.EFT(algebra, listed)
                from basisgen.reality import real_field_problems

                for problem in real_field_problems(listed):
                    warnings.warn(problem)
        except ValueError as exception:
            raise SpecError([{"field": None, "key": None, "message": str(exception)}])
        self.warnings = [str(warning.message) for warning in caught]
        self.notes, self.matching = self._notes()

    def _check_masses(self, error):
        """Two fields with one mass, or a mass with the name of a field (the
        rule of `basisgen.matching.check_choices`)."""
        owners = {}
        for index, entry in enumerate(self.spec["fields"]):
            if entry["mass"]:
                owners.setdefault(entry["mass"], []).append(index)
        names = {entry["name"] for entry in self.spec["fields"]}
        for mass, indices in owners.items():
            if len(indices) > 1:
                for index in indices:
                    error("field {}: its mass parameter {} is also that of {} (give each field its own)"
                          .format(self.spec["fields"][index]["name"], mass, ", ".join(
                              self.spec["fields"][i]["name"] for i in indices if i != index)),
                          index, "mass")
            if mass in names:
                for index in indices:
                    error("field {}: its mass parameter {} is the name of a field".format(
                        self.spec["fields"][index]["name"], mass), index, "mass")

    def _notes(self):
        """What the bases accept but the FeynRules exports or the matching
        problem refuse: notes ({"field", "key", "message"}) and, of them,
        the problems of the matching problem. The FeynRules names do not
        block the matching problem, which does not depend on FeynRules."""
        from basisgen import feynrules, theory

        notes, matching = [], []

        def note(message, field=None, key=None, blocks_matching=True):
            entry = {"field": field, "key": key, "message": message}
            notes.append(entry)
            if blocks_matching:
                matching.append(entry)

        # the prefixes of the couplings that the theories generate
        prefixes = [_default(theory.canonical_theory, "prefix"), _default(theory.free_theory, "prefix")]
        for index, entry in enumerate(self.spec["fields"]):
            name = entry["name"]
            problem = feynrules_name_problem(name)
            if problem:
                note("field {} {}: the bases and the matching problem work, but not the FeynRules "
                     "exports".format(name, problem), index, "name", blocks_matching=False)
            mass = entry["mass"]
            if mass and "_" in mass:
                note("field {}: its mass {} has _, which Mathematica symbols cannot have: the "
                     "matching problem works, but not the FeynRules exports".format(name, mass),
                     index, "mass", blocks_matching=False)
            elif mass and feynrules.SYMBOL.match(mass) and feynrules.writer_symbol(mass):
                note("field {}: its mass {} is a name that FeynRules, Mathematica or the model's "
                     "Lagrangian use: the matching problem works, but not the FeynRules exports"
                     .format(name, mass), index, "mass", blocks_matching=False)
            for prefix in [prefix for prefix in prefixes if isinstance(prefix, str) and prefix]:
                rest = mass[len(prefix):]
                if mass.startswith(prefix) and rest[:1] and (rest[:1].isupper() or rest[:1].isdigit()):
                    note("field {}: its mass {} may be the name of a generated coupling ({}...): "
                         "choose another if a theory refuses it".format(name, mass, prefix),
                         index, "mass", blocks_matching=False)
        name = self.spec["name"]
        if name and model_name(name) != name:
            note("the theory name {!r} is not a FeynRules model name (letters, digits and _, "
                 "starting with a letter): its exports and matching problem use {!r}".format(
                     name, model_name(name) or "the default name"), key="theory_name",
                 blocks_matching=False)
        heavy = self.heavy()
        if heavy and not matching:
            from basisgen.matching import check_choices

            try:
                check_choices(list(self.eft.fields), heavy, self.masses(), "UV", "EFT")
            except (TypeError, ValueError) as exception:
                note("the matching problem: {}".format(exception))
        return notes, matching

    @property
    def factor_ids(self):
        return [factor["id"] for factor in self.factors]

    def field(self, name):
        return self.fields[name]

    def heavy(self):
        return [entry["name"] for entry in self.spec["fields"] if entry["heavy"]]

    def masses(self):
        return {entry["name"]: entry["mass"] for entry in self.spec["fields"] if entry["mass"]}

    def light_masses(self):
        heavy = set(self.heavy())
        return {name: mass for name, mass in self.masses().items() if name not in heavy}

    def light_model(self):
        """The model of the light fields (the EFT of a matching problem)."""
        spec = dict(self.spec, fields=[entry for entry in self.spec["fields"] if not entry["heavy"]])
        return Model(spec)

    def global_factors(self):
        """The names of the factors with no field strength among the fields,
        which are global symmetries (`counterterms.gauged_factors`): the
        simple factors' ids and `U(1)`, or `U(1)₁`, `U(1)₂`, ... with several."""
        from basisgen.counterterms import gauged_factors

        simple, abelian = gauged_factors(self.eft)
        n_u1 = int(self.spec["n_u1"])

        def u1(k):
            if n_u1 == 1:
                return "U(1)"
            return "U(1)" + ("₁₂₃₄₅₆₇₈₉"[k] if k < 9 else "_{}".format(k + 1))

        names = [factor["id"] for index, factor in enumerate(self.factors) if index not in simple]
        return names + [u1(k) for k in range(n_u1) if k not in abelian]

    def description(self):
        """What the page shows of the checked spec: `notes`, what the bases
        accept but the FeynRules exports or the matching problem refuse,
        `matching`, those of them that the matching problem refuses, and
        `global`, the factors that are global symmetries."""
        return {
            "factors": [{"id": factor["id"], "rank": factor["rank"]} for factor in self.factors],
            "global": self.global_factors(),
            "fields": self.summary,
            "warnings": self.warnings,
            "notes": self.notes,
            "matching": self.matching,
        }


def _default(function, name):
    import inspect

    try:
        return inspect.signature(function).parameters[name].default
    except (KeyError, TypeError, ValueError):
        return None


def feynrules_name_problem(name):
    """Why `name` cannot name a field in a FeynRules model (the rules of
    `basisgen.feynrules`), or None."""
    from basisgen import feynrules

    if not feynrules.SYMBOL.match(name):
        return "has characters other than letters and digits"
    if feynrules.writer_symbol(name):
        return "is a name that FeynRules, Mathematica or the model's Lagrangian use"
    for word in feynrules.PROTECTED:
        if word in name:
            return "contains {}, which FeynRules models reserve".format(word)
    return None


def model_name(name):
    """The name of the FeynRules model of a theory named `name`: the name
    itself if it is one (letters, digits and _, starting with a letter, as
    `basisgen.feynrules` takes them), else its ASCII letters, digits and _,
    or "" if they do not make one."""
    from basisgen import feynrules

    if feynrules.MODEL_NAME.match(name):
        return name
    name = re.sub(r"[^A-Za-z0-9_]", "", name)
    return name if feynrules.MODEL_NAME.match(name) else ""


def parse_charge_or_none(text):
    try:
        return parse_charge(text)
    except ValueError:
        return None


def spec_from_eft(eft, name="", heavy=(), masses=None):
    """The spec of a `basisgen.EFT` (the presets): `heavy`, the names of
    the heavy fields, and `masses`, {name: mass parameter}."""
    masses = dict(masses or {})
    factors = algebra_factors(eft.internal_algebra)
    names = {field.name for field in eft.fields}
    n_u1 = max((len(field.charges) for field in eft.fields), default=0)
    fields = []
    for field in eft.fields:
        if field.is_conjugate:
            continue
        labels = list(field.internal_irrep.highest_weight)
        irrep, start = [], 0
        for factor in factors:
            irrep.append(" ".join(map(str, labels[start:start + factor["rank"]])))
            start += factor["rank"]
        charges = list(field.charges) + [0] * (n_u1 - len(field.charges))
        fields.append({
            "name": field.name,
            "lorentz": _lorentz_name(field),
            "irrep": irrep,
            "charges": [_charge_text(charge) for charge in charges],
            "flavors": field.number_of_flavors,
            "real": field.name + "*" not in names,
            "heavy": field.name in heavy,
            "mass": masses.get(field.name, ""),
        })
    return normalized({
        "name": name,
        "algebra": " x ".join(factor["id"] for factor in factors),
        "n_u1": n_u1,
        "fields": fields,
    })


# The Python script of a spec


def _python_name(name, used):
    base = re.sub(r"\W", "_", name)
    if not base.isidentifier() or keyword.iskeyword(base):
        base = "f_" + base
    candidate, n = base, 1
    while candidate in used or candidate in {"bg", "eft", "group", "Fraction", "basis", "problem"}:
        n += 1
        candidate = "{}_{}".format(base, n)
    used.add(candidate)
    return candidate


def _number(fraction):
    fraction = Fraction(fraction)
    if fraction.denominator == 1:
        return str(fraction.numerator)
    return "Fraction({}, {})".format(fraction.numerator, fraction.denominator)


def python_script(model, call=None):
    """A Python script that makes the EFT of a checked spec (a `Model`)
    and, with `call` (the text of a method call on `eft`, as
    `"eft.green_basis(6)"`), calls it."""
    spec = model.spec
    used = set()
    variables = {}
    lines = ["import basisgen as bg"]
    if any(Fraction(charge).denominator != 1 for field in model.fields.values() for charge in field.charges):
        lines.append("from fractions import Fraction")
    if model.factors:
        lines += ["", "group = bg.algebra({!r})".format(spec["algebra"])]
    else:
        lines += ["", "group = None  # no gauge group"]
    listed = []
    for entry in spec["fields"]:
        field = model.fields[entry["name"]]
        variable = variables[entry["name"]] = _python_name(entry["name"], used)
        irrep = " ".join(str(label) for label in field.internal_irrep.highest_weight)
        arguments = [repr(field.name), "bg." + entry["lorentz"],
                     "bg.irrep(group, {!r})".format(irrep) if model.factors else "None"]
        if any(field.charges):
            arguments.append("[{}]".format(", ".join(_number(charge) for charge in field.charges)))
        if field.number_of_flavors != 1:
            arguments.append("number_of_flavors={}".format(field.number_of_flavors))
        lines.append("{} = bg.Field({})".format(variable, ", ".join(arguments)))
        listed.append(variable if entry["real"] else "{0}, {0}.conjugate".format(variable))
    lines.append("eft = bg.EFT(group, [{}])".format(", ".join(listed)))
    if call:
        lines += ["", call]
    return "\n".join(lines) + "\n", variables


# Presets


def _toy():
    G = bg.algebra("SU2")
    H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [Fraction(1, 2)])
    l = bg.Field("l", bg.L_spinor, bg.irrep(G, "1"), [Fraction(-1, 2)], number_of_flavors=2)
    e = bg.Field("e", bg.R_spinor, bg.irrep(G, "0"), [-1], number_of_flavors=2)
    W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
    B = bg.Field("B", bg.field_strength, bg.irrep(G, "0"))
    Phi = bg.Field("Phi", bg.scalar, bg.irrep(G, "0"))
    eft = bg.EFT(G, [H, H.conjugate, l, l.conjugate, e, e.conjugate, W, B, Phi])
    return spec_from_eft(eft, "SingletUV", heavy={"Phi"}, masses={"Phi": "MPhi", "H": "mH"})


def _doublet():
    H = bg.Field("H", bg.scalar, bg.irrep("SU2", "1"), [Fraction(1, 2)])
    return spec_from_eft(bg.EFT("SU2", [H, H.conjugate]), "Doublet", masses={"H": "mH"})


def _smeft():
    return spec_from_eft(bg.standard_model.smeft(3), "SMEFT", masses={"phi": "mphi"})


def _qed():
    psi = bg.Field("psi", bg.Dirac_spinor, None, [-1])
    A = bg.Field("A", bg.field_strength, None, [0])
    return spec_from_eft(bg.EFT(None, [psi, psi.conjugate, A]), "QED", masses={"psi": "me"})


PRESETS = {
    "doublet": ("A scalar doublet of SU(2)", _doublet),
    "toy": ("Toy electroweak theory with a heavy singlet", _toy),
    "qed": ("QED: a Dirac fermion and the photon", _qed),
    "smeft": ("The Standard Model (3 flavors)", _smeft),
}


def presets():
    """[{"id", "title", "spec"}] of the presets."""
    return [
        {"id": key, "title": title, "spec": make()} for key, (title, make) in PRESETS.items()
    ]
