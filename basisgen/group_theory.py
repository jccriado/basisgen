r"""Groups and representations: irreps, the decomposition of their products
and the singlets (invariant tensors) of their products.

Make irreps with `basisgen.irrep`; they are `Irrep`s, and their products
(`a * b`) and powers (`Irrep.power`) are `IrrepCounter`s, whose
`IrrepCounter.count_singlets` is the number of invariants.
`basisgen.singlets` gives the invariant tensors of a product of irreps
(its Clebsch-Gordan coefficients), in the bases of the operator documents:

```python
import basisgen as bg

octet = bg.irrep("SU3", "1 1")
print(octet * octet)
print((octet * octet * octet).count_singlets())
print(bg.singlets([octet, octet, octet]))
```

prints

```text
[2 2] + [0 3] + [3 0] + 2 [1 1] + [0 0]
2
[1 1] x [1 1] x [1 1] of SU3: 2 singlets
  x1[A] x2[B] x3[C] f^ABC
  x1[A] x2[B] x3[C] d^ABC
```

Each singlet is written as an invariant of placeholder fields `x1`,
`x2`, ..., one per irrep, and `Singlet.components` gives its components.
"""

from __future__ import annotations

import functools
import warnings

from basisgen.irrep_bases import IrrepBasis
from basisgen.optional_sympy_import import sp
from basisgen.radicals import exact_number
from basisgen.representations import Irrep, IrrepCounter

__all__ = ["Irrep", "IrrepCounter", "singlets", "Singlets", "Singlet"]

# Shown for the components of a tensor of `Singlets.to_text`; the rest are
# counted.
_SHOWN_COMPONENTS = 8


def singlets(irreps, bases=None) -> Singlets:
    """The singlets in the tensor product of `irreps` (of one algebra): a
    basis of the tensors with one index per irrep that are invariant under
    the algebra, as `Singlets`.

    `bases` has one `"standard"` or `"dual"` per irrep (default: all
    standard). A standard index contracts with a field in the irrep, a
    dual one with its conjugate.

    The tensors are those of the operators of a product of placeholder
    scalar fields `x1`, `x2`, ..., one per irrep (conjugated for a dual
    index), in an operator document: in the same bases and with the same
    named tensors ($\\delta$, $\\epsilon$, generators, $f$, $d$) as the
    documents of explicit bases.
    """
    from basisgen.eft import EFT, Field, FieldContent
    from basisgen.lorentz import scalar
    from basisgen.serialization import Document

    if isinstance(irreps, Irrep):
        raise TypeError(
            "singlets needs a list of irreps ([a, b, ...]), not one irrep: {}".format(irreps)
        )
    irreps = list(irreps)
    if not irreps:
        raise ValueError("singlets needs at least one irrep")
    if not all(isinstance(irrep, Irrep) for irrep in irreps):
        raise TypeError("singlets needs irreps (made with basisgen.irrep)")
    algebra = irreps[0].algebra
    if any(irrep.algebra != algebra for irrep in irreps):
        raise ValueError(
            "the irreps must be of one algebra: {}".format(
                ", ".join(sorted({str(irrep.algebra) for irrep in irreps}))
            )
        )
    if bases is None:
        bases = [IrrepBasis.STANDARD] * len(irreps)
    if isinstance(bases, (str, IrrepBasis)):
        raise ValueError("bases needs one 'standard' or 'dual' per irrep")
    bases = list(bases)
    if len(bases) != len(irreps):
        raise ValueError("bases needs one 'standard' or 'dual' per irrep")
    try:
        bases = [IrrepBasis.of(basis) for basis in bases]
    except ValueError as error:
        raise ValueError(
            "bases needs one 'standard' or 'dual' per irrep ({})".format(error)
        ) from None

    fields = [
        Field("x{}".format(k + 1), scalar, irrep) for k, irrep in enumerate(irreps)
    ]
    slots = [
        field.conjugate if basis == IrrepBasis.DUAL else field
        for field, basis in zip(fields, bases)
    ]
    content = FieldContent(slots)
    eft = EFT(algebra, fields + [field.conjugate for field in fields])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        basis = eft.green_basis(len(fields), content_filter=content)
    document = Document.load(basis.to_document(hermiticity=False))
    return Singlets(irreps, bases, document)


class Singlets:
    """The singlets of a product of irreps (made by `singlets`): a sequence
    of `Singlet`s (`len`, indexing, iteration), printed as text."""

    def __init__(self, irreps, bases, document):
        """@private"""
        self.irreps = irreps
        """The irreps of the product."""
        self.bases = bases
        """Their bases (the `IrrepBasis` of `"standard"` or `"dual"`)."""
        self.document = document
        """The operator document (`basisgen.Document`) of the
        placeholder fields, whose model and tensor table define the bases and
        the tensors."""
        operators = [_in_irrep_order(op) for _, op in document.operators()]
        self.index_types = _index_types(document, bases)
        """The type of each index of the tensors (as in the documents: a
        representation id of the document's model, with `*` for the dual
        basis), in the order of their keys in `Singlet.components`: those
        of the first irrep (one per simple factor under which it is
        charged, in the order of the factors), then the second's, ...."""
        self._singlets = [Singlet(self, op) for op in operators]

    def __len__(self):
        return len(self._singlets)

    def __getitem__(self, index):
        return self._singlets[index]

    def __iter__(self):
        return iter(self._singlets)

    def header(self) -> str:
        """The product, e.g. `[1 0]* x [1 0] of SU3`."""
        return "{} of {}".format(
            " x ".join(
                str(irrep) + ("*" if basis == IrrepBasis.DUAL else "")
                for irrep, basis in zip(self.irreps, self.bases)
            ),
            _algebra_name(self.irreps[0].algebra),
        )

    def to_text(self) -> str:
        """The header and the singlets, with the components of the tensors
        that are not named (the first few)."""
        n = len(self)
        lines = ["{}: {} singlet{}".format(self.header(), n, "" if n == 1 else "s")]
        lines += ["  " + singlet.to_text() for singlet in self]
        for name, tensor in _component_tensors(self.document):
            lines.append("  " + _components_text(name, tensor))
        return "\n".join(lines)

    def to_latex(self) -> str:
        """The singlets in LaTeX, one per line."""
        return "\n".join(singlet.to_latex() + r" \\" for singlet in self)

    def __str__(self):
        return self.to_text()

    __repr__ = __str__


class Singlet:
    """One singlet of `Singlets`: an invariant tensor."""

    def __init__(self, singlets, operator):
        """@private"""
        self._singlets = singlets
        self.operator = operator
        """Its operator in `Singlets.document` (with the slots in the order
        of the irreps)."""

    def to_text(self) -> str:
        """The singlet as an invariant of the placeholder fields, e.g.
        `x1[a] x2[b] ε_ab`."""
        from basisgen.printers import TextPrinter
        from basisgen.serialization import render_operator

        return render_operator(self.operator, TextPrinter(), self._singlets.document.context)

    def to_latex(self) -> str:
        """As `to_text`, in LaTeX."""
        from basisgen.printers import LatexPrinter
        from basisgen.serialization import render_operator

        return render_operator(self.operator, LatexPrinter(), self._singlets.document.context)

    @functools.cached_property
    def _components(self):
        return _operator_components(self._singlets.document, self.operator)

    def components(self) -> dict[tuple[int, ...], sp.Expr]:
        """The nonzero components, `{key: value}`: a key has one index
        (0-based) per entry of `Singlets.index_types`, and the values are
        exact sympy numbers."""
        return dict(self._components)

    def __str__(self):
        return self.to_text()

    __repr__ = __str__


def _algebra_name(algebra):
    """`SU3 x SU2 x SU2` (the ids of the factors in a document tell equal
    factors apart, `SU2` and `SU22`)."""
    from basisgen.serialization import algebra_id, simple_factors

    return " x ".join(map(algebra_id, simple_factors(algebra))) or "the trivial algebra"


def _slot_index_types(document, slot):
    """[(factor id, index type)] of a slot of the placeholder fields."""
    from basisgen.serialization import _dual

    reps = {rep["id"]: rep for rep in document.doc["model"]["representations"]}
    fields = {field["name"]: field for field in document.doc["model"]["fields"]}
    out = []
    for index_type in fields[slot["field"]]["gauge"]:
        rep = reps[index_type.rstrip("*")]
        out.append((rep["factor"], _dual(index_type) if slot["conjugate"] else index_type))
    return out


def _index_types(document, bases):
    slots = [
        {"field": "x{}".format(k + 1), "conjugate": basis == IrrepBasis.DUAL}
        for k, basis in enumerate(bases)
    ]
    return [
        index_type
        for slot in slots
        for _, index_type in _slot_index_types(document, slot)
    ]


def _in_irrep_order(operator):
    """A copy of an operator of placeholder fields, with the slots of its
    monomials in the order of the irreps (`x1`, `x2`, ...), and their gauge
    labels permuted to be in alphabetical order (for each factor), within
    each class of letters: lower case (the fundamental indices of SU(N), ...)
    and upper case (adjoint indices, ...) stay so."""
    def number(slot):
        return int(slot["field"][1:])

    terms = []
    for term in operator["terms"]:
        monomial = term["monomial"]
        slots = sorted(monomial["slots"], key=number)
        renamed = {}
        for factor in dict.fromkeys(f for slot in slots for f in slot.get("gauge", {})):
            labels = list(dict.fromkeys(
                slot["gauge"][factor] for slot in slots if factor in slot.get("gauge", {})
            ))
            for upper in (False, True):
                same_class = [label for label in labels if label[:1].isupper() == upper]
                renamed.update(zip(same_class, sorted(same_class)))
        slots = [
            dict(slot, gauge={f: renamed[l] for f, l in slot["gauge"].items()})
            if "gauge" in slot else slot
            for slot in slots
        ]
        gauge = [
            dict(entry, indices=[renamed.get(l, l) for l in entry["indices"]])
            for entry in monomial["gauge"]
        ]
        terms.append(dict(term, monomial=dict(monomial, slots=slots, gauge=gauge)))
    return dict(operator, terms=terms)


def _component_tensors(document):
    """(symbol, tensor) of the tensors given in components."""
    return [
        (tensor["symbol"], tensor)
        for tensor in document.tensors.values()
        if tensor["kind"] == "components"
    ]


def _components_text(symbol, tensor):
    from basisgen.printers import number_text
    from basisgen.serialization import parse_exact

    entries = [
        "{}[{}] = {}".format(symbol, ",".join(map(str, key)), number_text(parse_exact(value)))
        for key, value in tensor["components"]
    ]
    text = ", ".join(entries[:_SHOWN_COMPONENTS])
    if len(entries) > _SHOWN_COMPONENTS:
        text += ", ... ({} nonzero components)".format(len(entries))
    return text


def _operator_components(document, operator):
    """{key: value} of the tensor of an operator of placeholder fields: its
    terms' gauge tensors contracted, with a free index per slot and factor."""
    from basisgen.serialization import contract, parse_exact

    reps = {rep["id"]: rep for rep in document.doc["model"]["representations"]}
    total = {}
    for term in operator["terms"]:
        monomial = term["monomial"]
        free = []  # (slot, factor) labels, in the order of the keys
        owners = {}  # gauge label -> its free labels
        dimensions = {}
        for position, slot in enumerate(monomial["slots"]):
            for factor, index_type in _slot_index_types(document, slot):
                name = ("slot", position, factor)
                free.append(name)
                owners.setdefault(slot["gauge"][factor], []).append(name)
                dimensions[name] = reps[index_type.rstrip("*")]["dimension"]
        factors = []
        for entry in monomial["gauge"]:
            tensor = document.tensors[entry["tensor"]]
            values = {tuple(key): parse_exact(value) for key, value in tensor["components"]}
            labels = [owners[label][0] if label in owners else label for label in entry["indices"]]
            factors.append((labels, values))
        for names in owners.values():
            if len(names) == 2:  # a bare delta: a label shared by two slots
                factors.append((names, {(i, i): 1 for i in range(dimensions[names[0]])}))
        labels, values = _product(factors, contract)
        order = [labels.index(name) for name in free]
        factor = parse_exact(term["factor"])
        for key, value in values.items():
            key = tuple(key[k] for k in order)
            total[key] = total.get(key, 0) + factor * value
    expanded = {key: exact_number(value) for key, value in total.items()}
    return {key: value for key, value in sorted(expanded.items()) if value != 0}


def _product(factors, contract):
    """`contract` of each connected group of factors (sharing labels), and
    the outer product of the groups."""
    groups = []
    for factor in factors:
        linked = [g for g in groups if any(set(factor[0]) & set(f[0]) for f in g)]
        merged = [factor] + [f for g in linked for f in g]
        groups = [g for g in groups if g not in linked] + [merged]
    labels, values = [], {(): 1}
    for group in groups:
        group_labels, group_values = _connected(group, contract)
        labels += group_labels
        values = {
            key + other: value * other_value
            for key, value in values.items()
            for other, other_value in group_values.items()
        }
    return labels, values


def _connected(group, contract):
    """`contract` of factors linked by labels, ordered so that each one
    shares a label with those before it."""
    ordered = [group[0]]
    rest = list(group[1:])
    while rest:
        seen = {label for labels, _ in ordered for label in labels}
        k = next(k for k, (labels, _) in enumerate(rest) if seen & set(labels))
        ordered.append(rest.pop(k))
    return contract(ordered)
