"""The methods of an EFT that the web app calls: their options (which the
page turns into forms), the call itself, and the Python code of the call.

Every method takes a checked spec (`spec.Model`), its options (a dict;
the missing ones take their defaults) and a `progress(stage, done,
total)` callback, which may raise to stop the computation. It returns a
`Result`.
"""

from __future__ import annotations

import time

import basisgen as bg
from basisgen.webapp.spec import model_name, python_script

INT, BOOL, CHOICE, TEXT = "int", "bool", "choice", "text"


def option(name, label, type, default, help="", choices=None, minimum=None, maximum=None):
    entry = {"name": name, "label": label, "type": type, "default": default, "help": help}
    if choices is not None:
        entry["choices"] = [list(choice) for choice in choices]
    if minimum is not None:
        entry["min"] = minimum
    if maximum is not None:
        entry["max"] = maximum
    return entry


def _max_dimension(default):
    return option("max_dimension", "Maximum dimension", INT, default,
                  "The operators up to this mass dimension.", minimum=1, maximum=20)


_SIGNS = [(-1, "−1"), (1, "+1")]

_SCHEME = [
    option("scheme", "γ5 scheme", CHOICE, "NDR",
           "NDR: anticommuting γ5, the chiral projectors filter the bilinears. "
           "BMHV: γ5 anticommutes only with the 4D gamma matrices (experimental).",
           [("NDR", "NDR"), ("BMHV", "BMHV")]),
    option("eta", "η", CHOICE, -1, "The sign in C γ^μ C⁻¹ = η (γ^μ)ᵀ (4D: −1).", _SIGNS),
    option("epsilon", "ε", CHOICE, -1, "The sign in Cᵀ = ε C (4D: −1).", _SIGNS),
]

_LORENTZ = [
    option("epsilon_policy", "Levi-Civita tensors", CHOICE, "matchmaker",
           "Where ε^μνρσ may appear. matchmaker: in any operator, sharing at most two "
           "indices with each fermion bilinear.",
           [("matchmaker", "matchmaker"), ("bosonic_only", "bosonic operators only"),
            ("everywhere", "everywhere"), ("never", "never")]),
    option("max_gamma_rank", "Largest Γ⁽ᵏ⁾", INT, 4,
           "The largest k of the antisymmetrized gamma products in fermion bilinears; "
           "raise it to keep higher evanescent structures.", minimum=0, maximum=12),
]

_ONLY_MAX = option("ignore_lower_dimension", "Only the maximum dimension", BOOL, False,
                   "Only the operators of dimension equal to the maximum.")

_REDUCTIONS = [
    option("reduce_statistics", "Impose statistics", BOOL, True,
           "Reduce the permutations of identical fields. Without it, the result is not "
           "a basis (no hermitian operators)."),
    option("ibp", "Modulo total derivatives", BOOL, True,
           "Reduce modulo integration by parts. Without it, the result is not a basis "
           "(no hermitian operators)."),
]

_EPSILON_0123 = option("epsilon_0123", "Sign of ε^0123", CHOICE, 1,
                       "With γ5 = i γ⁰ γ¹ γ² γ³.", [(1, "+1"), (-1, "−1")])

METHODS = {
    "green_basis": {
        "title": "Green's basis",
        "call": "green_basis",
        "summary": "Off shell, in d dimensions, with the evanescent operators.",
        "options": [_max_dimension(6)] + _SCHEME + _LORENTZ + [_ONLY_MAX] + _REDUCTIONS,
    },
    "green_basis_4D": {
        "title": "Green's basis in 4D",
        "call": "green_basis_4D",
        "summary": "The Green's basis (NDR) with its exact relations in 4D.",
        "options": [_max_dimension(6), _EPSILON_0123, _ONLY_MAX],
    },
    "on_shell_basis": {
        "title": "On-shell basis",
        "call": "on_shell_basis",
        "summary": "In 4D, modulo the free equations of motion, with the relations.",
        "options": [_max_dimension(6), _EPSILON_0123, _ONLY_MAX],
    },
    "counterterm_basis": {
        "title": "BMHV counterterms",
        "call": "counterterm_basis",
        "summary": "The symmetry-restoring counterterms of BMHV (experimental).",
        "options": [
            _max_dimension(4),
            option("spurions", "At a generic spurion Ω", BOOL, False,
                   "Written with the spurion gauge fields of each chiral fermion, "
                   "instead of at Ω = 1."),
        ] + [dict(entry, default="BMHV") if entry["name"] == "scheme" else entry
             for entry in _SCHEME] + _LORENTZ + [_ONLY_MAX] + _REDUCTIONS,
    },
    "invariants": {
        "title": "Counts in 4D",
        "call": "invariants",
        "summary": "The numbers of operators in 4D, without writing them (fast).",
        "options": [
            _max_dimension(6),
            option("on_shell", "On shell", BOOL, True,
                   "Modulo the equations of motion (the counts of the on-shell basis); "
                   "without it, those of the Green's basis in 4D."),
            _ONLY_MAX,
        ],
    },
    "matching_problem": {
        "title": "Matching problem",
        "call": "matching_problem",
        "summary": "The theory (UV) onto the EFT of its light fields: mark the heavy "
                   "fields and give the masses in the field table.",
        "options": [
            option("eft_dimension", "EFT dimension", INT, 6,
                   "The EFT is the Green's basis of the light fields up to this dimension.",
                   minimum=1, maximum=12),
            option("uv_dimension", "UV dimension", INT, 4,
                   "The UV theory is the general theory of all the fields up to this "
                   "dimension.", minimum=1, maximum=8),
            option("uv_name", "UV model name", TEXT, "",
                   "Empty: the name of the theory (its letters, digits and _), or UV if it has none "
                   "or is the EFT's."),
            option("eft_name", "EFT model name", TEXT, "EFT"),
            option("counterterms", "BMHV counterterms in the UV", CHOICE, "none",
                   "Add the BMHV counterterms to the UV theory, each with a free coupling.",
                   [("none", "none"), ("true", "at Ω = 1"),
                    ("spurion", "at a generic spurion"), ("omega", "with the spurions Ω")]),
        ],
    },
}


class Cancelled(Exception):
    """Raised by a progress callback to stop a computation."""


def resolved_options(method, options):
    """The options of a method with the defaults filled in and their types
    checked; raises ValueError."""
    if method not in METHODS:
        raise ValueError("unknown method {!r}".format(method))
    options = dict(options or {})
    out = {}
    for entry in METHODS[method]["options"]:
        name = entry["name"]
        value = options.pop(name, entry["default"])
        if entry["type"] == INT:
            if isinstance(value, str) and value.strip().lstrip("-").isdigit():
                value = int(value)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError("{}: an integer, not {!r}".format(entry["label"], value))
            if "min" in entry and value < entry["min"] or "max" in entry and value > entry["max"]:
                raise ValueError("{}: from {} to {}".format(entry["label"], entry["min"], entry["max"]))
        elif entry["type"] == BOOL:
            if not isinstance(value, bool):
                raise ValueError("{}: true or false, not {!r}".format(entry["label"], value))
        elif entry["type"] == CHOICE:
            values = [choice[0] for choice in entry["choices"]]
            if value not in values:
                # numbers come as text from some forms
                match = [choice for choice in values if str(choice) == str(value)]
                if not match:
                    raise ValueError("{}: one of {}, not {!r}".format(
                        entry["label"], ", ".join(map(str, values)), value))
                value = match[0]
        else:
            value = str(value or "").strip()
        out[name] = value
    if options:
        raise ValueError("unknown options {}".format(", ".join(sorted(options))))
    return out


def _scheme(options):
    scheme = options.pop("scheme")
    eta, epsilon = options.pop("eta"), options.pop("epsilon")
    return bg.Scheme(scheme, eta=eta, epsilon=epsilon)


def _scheme_code(scheme, default):
    if scheme.eta == -1 and scheme.epsilon == -1:
        name = scheme.gamma5.value
        return None if name == default else repr(name)
    return "bg.Scheme({!r}, eta={}, epsilon={})".format(scheme.gamma5.value, scheme.eta, scheme.epsilon)


def _arguments(method, options, positional):
    """The keyword arguments of the call that differ from the defaults of
    BasisGen, as code."""
    defaults = {entry["name"]: entry["default"] for entry in METHODS[method]["options"]}
    parts = [repr(options[name]) for name in positional]
    for name, value in options.items():
        if name in positional or name == "scheme_object":
            continue
        if value != defaults.get(name):
            parts.append("{}={!r}".format(name, value))
    return parts


class Result:
    """What a method gives: `kind` ("basis", "basis4d", "invariants" or
    "matching"), the object of BasisGen (`value`), the model, the method,
    its options, the Python code of the call and the time it took."""

    def __init__(self, kind, value, model, method, options, code, seconds):
        self.kind = kind
        self.value = value
        self.model = model
        self.method = method
        self.options = options
        self.code = code
        self.seconds = seconds


def run(method, model, options, progress=None):
    """Call `method` on the EFT of `model` (a `spec.Model`) with `options`
    (resolved here). `progress(stage, done, total)` is called while it
    runs; done and total may be None."""
    options = resolved_options(method, options)
    progress = progress or (lambda stage, done, total: None)
    eft = model.eft
    start = time.perf_counter()
    kwargs = dict(options)

    def basis_progress(done, total):
        progress("operators", done, total)

    if method in ("green_basis", "counterterm_basis"):
        default = "NDR" if method == "green_basis" else "BMHV"
        scheme = _scheme(kwargs)
        arguments = _arguments(method, kwargs, ["max_dimension"])
        scheme_code = _scheme_code(scheme, default)
        if scheme_code:
            arguments.insert(1, "scheme=" + scheme_code)
        progress("operators", 0, None)
        if method == "green_basis":
            value = eft.green_basis(scheme=scheme, progress=basis_progress, **kwargs)
        else:
            value = eft.counterterm_basis(scheme=scheme, progress=basis_progress, **kwargs)
        kind, target = "basis", "basis"
    elif method in ("green_basis_4D", "on_shell_basis"):
        arguments = _arguments(method, kwargs, ["max_dimension"])
        progress("operators", 0, None)
        epsilon_0123 = kwargs.pop("epsilon_0123")
        green = eft.green_basis(progress=basis_progress, **kwargs)
        progress("4D relations", None, None)
        value = green.in_4D(epsilon_0123, on_shell=method == "on_shell_basis")
        kind, target = "basis4d", "basis"
    elif method == "invariants":
        arguments = _arguments(method, kwargs, ["max_dimension"])
        progress("counting", None, None)
        value = eft.invariants(**kwargs)
        kind, target = "invariants", "invariants"
    elif method == "matching_problem":
        heavy = model.heavy()
        if not heavy:
            raise ValueError("mark at least one field as heavy in the field table")
        masses = model.masses()
        kwargs["eft_name"] = kwargs["eft_name"] or "EFT"
        if not kwargs["uv_name"]:
            # the theory's name, unless it is the EFT's (a theory named EFT)
            kwargs["uv_name"] = model_name(model.spec["name"]) or "UV"
            if kwargs["uv_name"] == kwargs["eft_name"]:
                kwargs["uv_name"] = "UV" if kwargs["eft_name"] != "UV" else "UVtheory"
        if kwargs["uv_name"] == kwargs["eft_name"]:
            raise ValueError("the UV model and the EFT are both named {}: change the UV or the EFT "
                             "model name in the options of the matching problem".format(kwargs["eft_name"]))
        counterterms = {"none": False, "true": True}.get(kwargs["counterterms"], kwargs["counterterms"])
        kwargs["counterterms"] = counterterms

        def matching_progress(stage, done, total):
            progress({"uv": "UV theory", "eft": "EFT", "counterterms": "counterterms"}.get(stage, stage),
                     done, total)

        progress("UV theory", 0, None)
        value = eft.matching_problem(heavy=heavy, masses=masses, progress=matching_progress, **kwargs)
        defaults = {"eft_dimension": 6, "uv_dimension": 4, "uv_name": "UV", "eft_name": "EFT",
                    "counterterms": False}
        arguments = ["heavy={!r}".format(heavy), "masses={!r}".format(masses)] + [
            "{}={!r}".format(name, value_) for name, value_ in kwargs.items()
            if defaults.get(name) != value_
        ]
        kind, target = "matching", "problem"
    else:
        raise ValueError("unknown method {!r}".format(method))
    seconds = time.perf_counter() - start
    call = "{} = eft.{}({})".format(target, METHODS[method]["call"], ", ".join(arguments))
    code = python_script(model, call)[0]
    return Result(kind, value, model, method, options, code, seconds)


# the packages of Pyodide that a method needs besides SymPy
NEEDS = {"green_basis_4D": ["numpy"], "on_shell_basis": ["numpy"]}


def metadata():
    """The methods and their options, for the page."""
    return [
        {"id": key, "title": entry["title"], "summary": entry["summary"],
         "options": entry["options"], "needs": NEEDS.get(key, [])}
        for key, entry in METHODS.items()
    ]
