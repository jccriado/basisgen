"""What the page shows of a result (`view`), and its exports (`export`):
text, LaTeX, JSON and FeynRules models."""

from __future__ import annotations

import io
import json
import zipfile
from fractions import Fraction

from basisgen.printers import LatexPrinter, TextPrinter
from basisgen.serialization import (
    Document,
    _pair_role,
    _relation_texts,
    render_operator,
    symmetry_text,
)

FORMATS = {
    "text": "Text",
    "latex": "LaTeX",
    "json": "JSON",
    "feynrules": "FeynRules",
}


# Class headers


def _latex_power(base, exponent):
    return base if exponent == 1 else "{%s}^{%d}" % (base, exponent)


def _derivatives(n, latex):
    if not n:
        return []
    if latex:
        return ["D" if n == 1 else "D^{%d}" % n]
    return ["D" if n == 1 else "D^%d" % n]


def document_header_latex(doc, cls):
    """The LaTeX of the class of a document: `H^{*}`, `{\\bar{l}}^{2} D^{2}`."""
    printer = LatexPrinter()
    lorentz = {field["name"]: field["lorentz"] for field in doc["model"]["fields"]}
    display = doc.context.display
    parts = []
    for item in cls["content"]:
        fermion = lorentz[item["field"]].startswith("spinor")
        name = display[item["field"]]
        if lorentz[item["field"]] == "gauge_field":
            symbol = printer.field(name, indices=[(False, "μ")])
        else:
            symbol = printer.field(name, barred=item["conjugate"] and fermion,
                                   conjugate=item["conjugate"] and not fermion)
        parts.append(_latex_power(symbol, item["multiplicity"]))
    parts += _derivatives(cls["n_derivatives"], True)
    return r" \, ".join(parts) or "1"


def content_header_latex(content, n_derivatives):
    """The LaTeX of a class given by a `FieldContent`."""
    printer = LatexPrinter()
    parts = []
    for field, exponent in content.content.items():
        fermion = field.statistics.name == "FERMION"
        name = field.base_name
        symbol = printer.field(name, barred=field.is_conjugate and fermion,
                               conjugate=field.is_conjugate and not fermion)
        if field.number_of_derivatives:
            symbol = "D^{%d} %s" % (field.number_of_derivatives, symbol) \
                if field.number_of_derivatives > 1 else "D " + symbol
        parts.append(_latex_power(symbol, exponent))
    parts += _derivatives(n_derivatives, True)
    return r" \, ".join(parts) or "1"


def _dimension_text(value):
    return str(Fraction(value).limit_denominator(100))


# Views


def _status(op, on_shell):
    """Whether the operator is in the 4D (or on-shell) basis: "kept",
    "partial" (in some of its flavor shapes) or "removed"; None without
    4D relations."""
    annotation = (op.get("annotations") or {}).get("four_dimensional")
    if annotation is None:
        return None
    keys = ["relations", "on_shell_relations"] if on_shell else ["relations"]
    own = {json.dumps(relation["shapes"]) for key in keys for relation in annotation.get(key, [])}
    conjugate = {
        json.dumps(relation["shapes"])
        for key in keys for relation in annotation.get(key.replace("relations", "conjugate_relations"), [])
    }
    if not own and not conjugate:
        return "kept"
    shapes = {json.dumps(shape) for shape in op["coefficient"]["symmetry"]["shapes"]}
    hermiticity = op.get("hermiticity") or {}
    paired = hermiticity.get("kind") == "pair" and "conjugate" in hermiticity
    if own >= shapes and (not paired or conjugate >= shapes):
        return "removed"
    return "partial"


def _coefficients(doc):
    """{operator id: [its coefficients in the theory of the document]}."""
    out = {}
    for term in (doc.get("theory") or {}).get("terms", []):
        out.setdefault(term["operator"], []).append(
            term["coefficient"] + (" (diagonal)" if term.get("flavor") == "diagonal" else "")
        )
    return out


def document_view(doc, counts=None):
    """The classes of a `Document` for the page, without their operators
    (`class_operators` gives them). `counts`: {class index: (operators,
    flavor components)} that replace the counts of the document (those of
    a 4D basis)."""
    classes = []
    for index, cls in enumerate(doc.classes):
        n_operators = sum(doc._multiplicity(op) for op in cls["operators"])
        n_components = sum(
            doc._multiplicity(op) * op["coefficient"]["n_components"] for op in cls["operators"]
        )
        if counts is not None and index in counts:
            n_operators, n_components = counts[index]
        classes.append({
            "index": index,
            "header": doc.class_header(cls),
            "latex": document_header_latex(doc, cls),
            "dimension": cls["dimension"],
            "n_derivatives": cls["n_derivatives"],
            "count": n_operators,
            "components": n_components,
            "names": [op["coefficient"]["name"] for op in cls["operators"]],
        })
    return classes


def class_operators(doc, index, on_shell=False):
    """The operators of the class `index` of a `Document`, for the page:
    their text and LaTeX, flavor symmetries, hermiticity, 4D relations
    (and whether they are in the 4D or, with `on_shell`, the on-shell
    basis), and their coefficients in the theory of the document."""
    text, latex = TextPrinter(), LatexPrinter()
    coefficients = _coefficients(doc)
    cls = doc.classes[index]
    names = {op["id"]: op["coefficient"]["name"] for op in cls["operators"]}
    operators = []
    for op in cls["operators"]:
        kept, conjugate = _pair_role(op)
        operators.append({
            "id": op["id"],
            "name": op["coefficient"]["name"],
            "text": render_operator(op, text, doc.context),
            "latex": render_operator(op, latex, doc.context),
            "hc": bool(kept),
            "conjugate_of_kept": bool(conjugate),
            "symmetry": symmetry_text(op["coefficient"]),
            "components": op["coefficient"]["n_components"],
            "relations": _relation_texts(op, names),
            "status": _status(op, on_shell),
            "coefficient": coefficients.get(op["id"]),
        })
    return operators


def _parameters(doc):
    theory = doc.get("theory")
    if not theory:
        return None
    masses = set(theory.get("masses", {}).values())
    return [
        {"name": parameter["name"], "real": parameter.get("real", True),
         "indices": parameter.get("indices", 0),
         "wilson": parameter.get("wilson_coefficient", False),
         "mass": parameter["name"] in masses}
        for parameter in theory["parameters"]
    ]


def _summary_by_dimension(classes):
    totals = {}
    for cls in classes:
        entry = totals.setdefault(cls["dimension"], {"dimension": cls["dimension"], "count": 0,
                                                     "components": 0, "classes": 0})
        entry["count"] += cls["count"]
        entry["components"] += cls["components"]
        entry["classes"] += 1
    return sorted(totals.values(), key=lambda entry: Fraction(entry["dimension"]))


def documents(result):
    """{side: Document} of a result, cached on it: {"": the document} of a
    basis, {"uv": ..., "eft": ...} of a matching problem, {} of the counts.
    Raises ValueError for the operators before a reduction, which have no
    document."""
    if getattr(result, "_documents", None) is None:
        if result.kind in ("basis", "basis4d"):
            result._documents = {"": Document(result.value.to_document())}
        elif result.kind == "matching":
            result._documents = {side: getattr(result.value, side) for side in ("uv", "eft")}
        else:
            result._documents = {}
    return result._documents


def basis_document(result):
    """The document of a basis result."""
    return documents(result)[""]


THEORIES = ("free", "canonical")


def basis_theory(result, theory="free"):
    """The document of a basis result with the Lagrangian of its FeynRules
    model, cached on it: `theory` "free" (`Document.free_theory`, a
    coefficient for every operator) or "canonical"
    (`Document.canonical_theory`), with the masses of the fields."""
    if theory not in THEORIES:
        raise ValueError("theory is 'free' or 'canonical', not {!r}".format(theory))
    cache = getattr(result, "_theories", None)
    if cache is None:
        cache = result._theories = {}
    if theory not in cache:
        doc, masses = basis_document(result), result.model.masses()
        cache[theory] = (doc.canonical_theory(masses=masses) if theory == "canonical"
                         else doc.free_theory(masses=masses))
    return cache[theory]


def theory_parameters(result, theory="free"):
    """[{"name", "real", "indices", "wilson"}] of the parameters of the
    FeynRules model of a basis result (see `basis_theory`), before any
    renaming."""
    if result.kind not in ("basis", "basis4d"):
        raise ValueError("only a basis takes a theory here")
    return _parameters(basis_theory(result, theory))


def view(result):
    """The view of a `methods.Result` for the page."""
    out = {"kind": result.kind}
    if result.kind in ("basis", "basis4d"):
        basis = result.value
        try:
            doc = basis_document(result)
        except ValueError as exception:  # the operators before a reduction
            out.update({
                "count": basis.count(),
                "components": None,
                "classes": None,
                "plain_text": basis.to_text(),
                "note": str(exception),
            })
            return out
        counts = None
        if result.kind == "basis4d":
            # the classes of the document by their headers: the 4D counts
            # have only the classes with operators in 4D
            by_class = basis.count(by_class=True)
            components = basis.count(flavors=True, by_class=True)
            keys = {key[0].class_text(key[1]): key for key in by_class}
            headers = [doc.class_header(cls) for cls in doc.classes]
            if len(set(headers)) == len(headers) and set(keys) <= set(headers):
                counts = {
                    index: (by_class[keys[header]], components[keys[header]]) if header in keys
                    else (0, 0)
                    for index, header in enumerate(headers)
                }
        classes = document_view(doc, counts)
        try:
            n_components = basis.count(flavors=True)
        except ValueError:
            n_components = None
        out.update({
            "count": basis.count(),
            "components": n_components,
            "classes": classes,
            "by_dimension": _summary_by_dimension(classes),
            "on_shell": result.method == "on_shell_basis",
        })
        if result.kind == "basis4d":
            out["green_count"] = doc.count()
    elif result.kind == "invariants":
        invariants = result.value
        classes = invariants_classes(invariants)
        out.update({
            "count": invariants.count(),
            "components": invariants.count(flavors=True),
            "classes": classes,
            "by_dimension": _summary_by_dimension(classes),
        })
    elif result.kind == "matching":
        problem = result.value
        sides = {}
        for side, doc in documents(result).items():
            classes = document_view(doc)
            sides[side] = {
                "name": problem[side]["name"],
                "max_dimension": problem[side]["max_dimension"],
                "count": doc.count(),
                "components": doc.count(flavors=True),
                "classes": classes,
                "by_dimension": _summary_by_dimension(classes),
                "parameters": _parameters(doc),
            }
        out.update({
            "summary": problem.to_text(),
            "heavy": problem.heavy,
            "sides": sides,
            "edits": problem.get("edits"),
            "count": sides["eft"]["count"],
            "components": sides["eft"]["components"],
        })
    return out


def invariants_classes(invariants):
    operators = invariants.count(by_class=True)
    components = invariants.count(flavors=True, by_class=True)
    out = []
    for index, (key, n_components) in enumerate(components.items()):
        content, n_derivatives = key
        out.append({
            "index": index,
            "header": content.class_text(n_derivatives),
            "latex": content_header_latex(content, n_derivatives),
            "dimension": _dimension_text(content.dimension + n_derivatives),
            "n_derivatives": n_derivatives,
            "count": operators.get(key, 0),
            "components": n_components,
            "names": [],
        })
    return out


# Exports


def _latex_standalone(fragment, title):
    """A LaTeX document of the `to_latex` of a basis: each class (`% ==
    header ==` and its lines, ending in `\\\\`) in a `gather*`."""
    blocks = []
    for block in fragment.split("\n\n"):
        lines = block.split("\n")
        header = lines[0][len("% == "):-len(" ==")] if lines and lines[0].startswith("% == ") else None
        body = lines[1:] if header is not None else lines
        if not body:
            continue
        equations = [line for line in body]
        # the last equation line has no line break
        for position in range(len(equations) - 1, -1, -1):
            line = equations[position]
            if not line.startswith("%"):
                code, _, comment = line.partition(r" \\")
                equations[position] = code + ("  " + comment.strip() if comment.strip() else "")
                break
        heading = r"\subsection*{\texttt{%s}}" % _tex_escape(header) if header else ""
        blocks.append("\n".join([heading, r"\begin{gather*}"] + equations + [r"\end{gather*}"]))
    return "\n".join([
        r"\documentclass[10pt]{article}",
        r"\usepackage[margin=2cm,landscape]{geometry}",
        r"\usepackage{amsmath,amssymb}",
        r"\allowdisplaybreaks",
        r"\begin{document}",
        r"\section*{%s}" % _tex_escape(title),
        "",
        "\n\n".join(blocks),
        "",
        r"\end{document}",
        "",
    ])


def _tex_escape(text):
    out = []
    for character in text:
        if character in "\\":
            out.append(r"\textbackslash{}")
        elif character in "&%$#_{}":
            out.append("\\" + character)
        elif character in "^~":
            out.append(r"\%s{}" % ("textasciicircum" if character == "^" else "textasciitilde"))
        elif character == "*":
            out.append(r"$^*$")
        else:
            out.append(character)
    return "".join(out)


def _invariants_text(classes):
    width = max([len(cls["header"]) for cls in classes] + [5])
    lines = ["{:<{}}  {:>9}  {:>17}".format("class", width, "operators", "flavor components")]
    for cls in classes:
        lines.append("{:<{}}  {:>9}  {:>17}".format(cls["header"], width, cls["count"], cls["components"]))
    return "\n".join(lines)


def _invariants_latex(classes):
    lines = [r"\begin{tabular}{lrr}", r"class & operators & flavor components \\ \hline"]
    for cls in classes:
        lines.append(r"$%s$ & %d & %d \\" % (cls["latex"], cls["count"], cls["components"]))
    lines.append(r"\end{tabular}")
    return "\n".join(lines)


def export(result, format, options=None, base="basis"):
    """[{"name": file name, "content": text}] of the export of a result in
    `format` (`FORMATS`). `options`: `standalone` (LaTeX: a document to
    compile, not a fragment), `theory` ("free" or "canonical": the
    Lagrangian of a basis in its FeynRules model), `names` ({parameter: new
    name}: renames in that Lagrangian, as `Document.edit`), `model` (the
    name of a FeynRules model), `side` ("uv" or "eft": the model of a
    matching problem)."""
    options = dict(options or {})
    if format not in FORMATS:
        raise ValueError("unknown format {!r}".format(format))
    value = result.value
    if result.kind in ("basis", "basis4d"):
        if format == "text":
            return [{"name": base + ".txt", "content": value.to_text() + "\n"}]
        if format == "latex":
            fragment = value.to_latex()
            if options.get("standalone"):
                return [{"name": base + ".tex", "content": _latex_standalone(fragment, base)}]
            return [{"name": base + ".tex", "content": fragment + "\n"}]
        doc = basis_document(result)
        if format == "json":
            return [{"name": base + ".json", "content": doc.to_json(indent=1) + "\n"}]
        doc = basis_theory(result, options.get("theory", "free"))
        names = {old: str(new).strip() for old, new in (options.get("names") or {}).items()
                 if str(new).strip() and str(new).strip() != old}
        if names:
            doc = doc.edit(names=names)
        return _files(doc.feynrules_files(options.get("model") or _model_base(result.model.spec["name"])))
    if result.kind == "invariants":
        classes = invariants_classes(value)
        if format == "text":
            return [{"name": base + ".txt", "content": _invariants_text(classes) + "\n"}]
        if format == "latex":
            return [{"name": base + ".tex", "content": _invariants_latex(classes) + "\n"}]
        if format == "json":
            content = {
                "count": value.count(),
                "flavor_components": value.count(flavors=True),
                "classes": [
                    {"class": cls["header"], "dimension": cls["dimension"],
                     "operators": cls["count"], "flavor_components": cls["components"]}
                    for cls in classes
                ],
            }
            return [{"name": base + ".json", "content": json.dumps(content, indent=1) + "\n"}]
        raise ValueError("the counts have no FeynRules model: build a basis")
    if result.kind == "matching":
        if format == "text":
            content = "\n\n".join([
                value.to_text(),
                "==== {} ====\n\n{}".format(value["uv"]["name"], value.uv.to_text()),
                "==== {} ====\n\n{}".format(value["eft"]["name"], value.eft.to_text()),
            ])
            return [{"name": base + ".txt", "content": content + "\n"}]
        if format == "latex":
            files = []
            for side in ("uv", "eft"):
                name = value[side]["name"]
                fragment = getattr(value, side).to_latex()
                content = _latex_standalone(fragment, name) if options.get("standalone") else fragment + "\n"
                files.append({"name": "{}_{}.tex".format(base, name), "content": content})
            return files
        if format == "json":
            return [{"name": base + ".json", "content": value.to_json(indent=1) + "\n"}]
        side = options.get("side", "uv")
        if side == "uv":
            return _files(value.feynrules_files(options.get("model") or None))
        if side == "eft":
            return _files(value.eft.feynrules_files(options.get("model") or value["eft"]["name"]))
        raise ValueError("side is 'uv' or 'eft', not {!r}".format(side))
    raise ValueError("nothing to export")


def _model_base(name):
    """The name of the FeynRules model of a theory named `name` (see
    `spec.model_name`)."""
    from basisgen.webapp.spec import model_name

    return model_name(name) or "Model"


def _files(files):
    return [{"name": name, "content": content} for name, content in files.items()]


def archive(files):
    """The bytes of a zip file with `files` ([{"name", "content"}])."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as stream:
        for entry in files:
            stream.writestr(entry["name"], entry["content"])
    return buffer.getvalue()
