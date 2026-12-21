"""What the page calls: a `Session` with the results of its methods. The
page runs it in the browser, in Pyodide (`static/worker.js`); every call
takes and returns plain JSON-serializable values.

    meta()                                      methods, options, presets, formats
    load(spec)                                  a theory file's spec, normalized, or its errors
    check(spec)                                 the checked spec, or its errors
    run(spec, method, options)                  the summary and view of a new result
    operators(result_id, side, index)           the operators of a class
    parameters(result_id, theory)               the parameters of a basis's FeynRules model
    export(result_id, format, options)          [{"name", "content"}]
    archive(result_id, format, options)         a zip of the export
    edit(result_id, names, zero, baryon, eft_names)  a new, edited matching problem
    restore(result_id, spec, method, options, edits, parent)  a result again, after a restart
    delete(result_id)

The page sends them through `Session.call`, as JSON text. Errors are
`ApiError`s, with a message for the page.
"""

from __future__ import annotations

import base64
import itertools
import json
import re
import secrets
import time
import traceback

from basisgen.webapp import methods, spec as specs, views


class ApiError(Exception):
    """An error for the page: `message`, and `details` (the errors of a
    spec: see `spec.SpecError`)."""

    def __init__(self, message, details=None):
        super().__init__(message)
        self.message = message
        self.details = details


def _version():
    try:
        import importlib.metadata

        return importlib.metadata.version("basisgen")
    except Exception:
        return "unknown"


def meta():
    return {
        "version": _version(),
        "methods": methods.metadata(),
        "presets": specs.presets(),
        "lorentz": [{"id": key, "title": title, "massive": key in specs.MASSIVE, "heavy": key in specs.MASSIVE}
                    for key, (_, title) in specs.LORENTZ.items()],
        "real_by_default": sorted(specs.REAL_BY_DEFAULT),
        "formats": [{"id": key, "title": title} for key, title in views.FORMATS.items()],
    }


def load(spec):
    """The spec of a theory file that the page opens, normalized (see
    `spec.load`), or an error that names the field and entry."""
    try:
        return specs.load(spec)
    except specs.SpecError as error:
        raise ApiError(str(error), error.errors)


def check(spec):
    """The checked spec: its errors, or the description of its model and
    its Python script. `factors`, the simple factors of the algebra (with
    their common irreps, `spec.named_irreps`), is there whenever the
    algebra is right."""
    try:
        factors = [{"id": factor["id"], "rank": factor["rank"], "irreps": specs.named_irreps(factor)}
                   for factor in specs.algebra_factors(specs.normalized(spec)["algebra"])]
    except Exception:  # any error of the algebra: the model marks it
        factors = None
    try:
        model = specs.Model(spec)
    except specs.SpecError as error:
        return {"ok": False, "errors": error.errors, "factors": factors}
    return {
        "ok": True,
        "errors": [],
        "factors": factors,
        "model": model.description(),
        "python": specs.python_script(model)[0],
    }


class Stored:
    """A result of the session, with its view and the result it was edited
    from (`parent`)."""

    def __init__(self, id, result, view, parent=None):
        self.id = id
        self.result = result
        self.view = view
        self.parent = parent

    def summary(self):
        result = self.result
        options = result.options
        return {
            "id": self.id,
            "method": result.method,
            "title": methods.METHODS[result.method]["title"],
            "kind": result.kind,
            "name": result.model.spec["name"],
            "spec": result.model.spec,
            "options": options,
            "dimension": options.get("max_dimension", options.get("eft_dimension")),
            "count": self.view.get("count"),
            "components": self.view.get("components"),
            "seconds": round(result.seconds, 2),
            "code": result.code,
            "parent": self.parent,
            "base": self.base(),
        }

    def base(self):
        """The base of the names of the exported files."""
        result = self.result
        name = re.sub(r"[^A-Za-z0-9_-]+", "", result.model.spec["name"].replace(" ", "_")) or "eft"
        options = result.options
        dimension = options.get("max_dimension", options.get("eft_dimension"))
        base = "{}_{}_d{}".format(name, result.method, dimension)
        return base + "_edited" if self.parent is not None else base


def _baryon_numbers(baryon):
    """{field: baryon number} of an edit, the numbers exact (integers, or
    text as "1/3"), from the text the page sends."""
    if not baryon:
        return {}
    if not isinstance(baryon, dict):
        raise ApiError("baryon numbers are {field: number}")
    numbers = {}
    for field, value in baryon.items():
        if isinstance(value, str) and not value.strip():
            continue
        try:
            number = specs.exact_fraction(value)
        except ValueError as error:
            raise ApiError("the baryon number of {}: {} (write it as 1/3, -1 or 0.5)".format(
                field, error))
        numbers[field] = number.numerator if number.denominator == 1 else str(number)
    return numbers


class Session:
    """The results of the methods called in a page."""

    def __init__(self):
        self.results = {}
        # the ids of a session are new to the page: after a restart of
        # Python (a cancel), the page keeps the results of the session
        # before, under their ids (see `restore`)
        self._prefix = secrets.token_hex(3)
        self._ids = itertools.count(1)

    def _store(self, result, view, parent=None):
        stored = Stored("{}-{}".format(self._prefix, next(self._ids)), result, view, parent)
        self.results[stored.id] = stored
        return dict(stored.summary(), view=view)

    def _stored(self, result_id):
        stored = self.results.get(str(result_id))
        if stored is None:
            raise ApiError("no result {}".format(result_id))
        return stored

    def run(self, spec, method, options=None, progress=None):
        """Call `method` on the EFT of `spec`: the summary of the new
        result, with its view. `progress(stage, done, total)` is called
        while it runs (and may raise `methods.Cancelled` to stop it)."""
        if method not in methods.METHODS:
            raise ApiError("unknown method {!r}".format(method))
        try:
            model = specs.Model(spec)
        except specs.SpecError as error:
            raise ApiError(str(error), error.errors)
        try:
            options = methods.resolved_options(method, options)
            start = time.perf_counter()
            result = methods.run(method, model, options, progress)
            if progress is not None:
                progress("document", None, None)
            view = views.view(result)
        except ValueError as error:
            raise ApiError(str(error))
        result.seconds = time.perf_counter() - start  # with the document and the view
        return self._store(result, view)

    def restore(self, result_id, spec, method, options=None, edits=None, parent=None,
                progress=None):
        """Compute again a result of an earlier session of the page (Python
        was restarted), and keep it under its id: `edits`, the edits of an
        edited matching problem (its view's `edits`), and `parent`, the
        result it was edited from. The page keeps the view."""
        result_id = str(result_id)
        if result_id not in self.results:
            try:
                model = specs.Model(spec)
            except specs.SpecError as error:
                raise ApiError(str(error), error.errors)
            try:
                result = methods.run(method, model, options, progress)
                if edits:
                    from basisgen.matching import MatchingProblem, edit

                    result = methods.Result(result.kind, MatchingProblem(edit(result.value, edits)),
                                            model, method, result.options, result.code, result.seconds)
                view = views.view(result)
            except ValueError as error:
                raise ApiError(str(error))
            self.results[result_id] = Stored(result_id, result, view, parent)
        return {"id": result_id}

    def operators(self, result_id, side, index):
        """The operators of the class `index` of a result (`side`: "uv"
        or "eft" for a matching problem, "" otherwise)."""
        stored = self._stored(result_id)
        docs = views.documents(stored.result)
        if side not in docs or not 0 <= index < len(docs[side].classes):
            raise ApiError("no class {} {}".format(side, index))
        return views.class_operators(docs[side], index,
                                     on_shell=stored.result.method == "on_shell_basis")

    def parameters(self, result_id, theory="free"):
        """[{"name", "real", "indices", "wilson"}] of the parameters of the
        FeynRules model of a basis, with the `theory` "free" or "canonical"
        (the ones the export option `names` renames; see
        `views.theory_parameters`)."""
        stored = self._stored(result_id)
        try:
            return views.theory_parameters(stored.result, theory)
        except ValueError as error:
            raise ApiError(str(error))

    def export(self, result_id, format, options=None):
        """[{"name": file name, "content": text}] of the export of a result
        (see `views.export`)."""
        stored = self._stored(result_id)
        try:
            return views.export(stored.result, format, options, base=stored.base())
        except ValueError as error:
            raise ApiError(str(error))

    def archive(self, result_id, format, options=None):
        """The bytes of a zip file of the export."""
        return views.archive(self.export(result_id, format, options))

    def edit(self, result_id, names=None, zero=None, baryon=None, eft_names=None):
        """A new result: the matching problem `result_id` with its UV theory
        edited, or its EFT parameters renamed (`eft_names`; see
        `basisgen.matching.MatchingProblem.edit`)."""
        stored = self._stored(result_id)
        result = stored.result
        if result.kind != "matching":
            raise ApiError("only matching problems are edited")
        baryon = _baryon_numbers(baryon)
        if not (names or zero or baryon or eft_names):
            raise ApiError("nothing to edit: rename a parameter, set one to zero or give "
                           "baryon numbers")
        start = time.perf_counter()
        try:
            problem = result.value.edit(names=names or None, zero=zero or None,
                                        baryon=baryon or None, eft_names=eft_names or None)
        except ValueError as error:
            raise ApiError(str(error))
        arguments = []
        if baryon:
            arguments.append("baryon={!r}".format(baryon))
        if zero:
            arguments.append("zero={!r}".format(list(zero)))
        if names:
            arguments.append("names={!r}".format(names))
        if eft_names:
            arguments.append("eft_names={!r}".format(eft_names))
        code = result.code.rstrip("\n") + "\nproblem = problem.edit({})\n".format(", ".join(arguments))
        edited = methods.Result(result.kind, problem, result.model, result.method,
                                result.options, code, None)
        view = views.view(edited)
        edited.seconds = time.perf_counter() - start  # of the edit, with its view
        return self._store(edited, view, parent=stored.id)

    def delete(self, result_id):
        self._stored(result_id)
        del self.results[str(result_id)]

    def call(self, name, arguments="{}", progress=None):
        """A call of the page, as JSON text: `arguments` is the JSON of the
        keyword arguments of `name` (a function of this module or a method
        of the session), and the answer is the JSON of {"result": value}
        or {"error": message, "details": ...}. Bytes come as base64."""
        arguments = json.loads(arguments) if isinstance(arguments, str) else dict(arguments)
        functions = {
            "meta": meta,
            "check": check,
            "load": load,
            "run": lambda **kwargs: self.run(progress=progress, **kwargs),
            "operators": self.operators,
            "parameters": self.parameters,
            "export": self.export,
            "archive": lambda **kwargs: base64.b64encode(self.archive(**kwargs)).decode("ascii"),
            "edit": self.edit,
            "restore": lambda **kwargs: self.restore(progress=progress, **kwargs),
            "delete": self.delete,
        }
        if name not in functions:
            return json.dumps({"error": "unknown call {!r}".format(name)})
        try:
            value = functions[name](**arguments)
        except ApiError as error:
            return json.dumps({"error": error.message, "details": error.details})
        except methods.Cancelled:
            return json.dumps({"error": "cancelled"})
        except Exception as error:  # a bug: the page shows it
            traceback.print_exc()
            return json.dumps({"error": "{}: {}".format(type(error).__name__, error)})
        return json.dumps({"result": value}, ensure_ascii=False)
