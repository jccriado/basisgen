"""Oracles and checks for the end-to-end tests.

The independent count is v1's: characters of the Lorentz and internal
groups, with plethysms for identical fields and the total derivatives
removed by conformal characters. v2 contents are mapped to v1 ones with
field strengths split into (1, 0) + (0, 1) and Dirac fermions into their
left and right parts.
"""

import itertools
import json
import warnings
from collections import Counter

import numpy as np

from basisgen import Field, L_spinor, Operator, R_spinor, fermion
from basisgen.representations import IrrepCounter
from basisgen.serialization import (
    Document,
    from_document,
    invariance_errors,
    parse_exact,
    validate,
)

from basisgen.serialization import parse_exact
from test.feynrules_eval import GAMMA_UP, FieldStore, evaluate_monomial
from test.test_hermiticity import HermitianStore, _relabelled

_v1_parts = {}


def v1_fields(field):
    """The v1 fields a v2 field is made of (one of them per occurrence)."""
    lorentz = field.lorentz
    if lorentz.is_field_strength:
        key = ("X", field.name, field.internal_irrep, tuple(field.charges))
        if key not in _v1_parts:
            _v1_parts[key] = Field.strength_tensors(field.name, field.internal_irrep, field.charges)
        return list(_v1_parts[key])
    if lorentz.is_spinor and field.lorentz_irrep is None:  # Dirac
        base = field.conjugate if field.is_conjugate else field
        key = ("D", base.name, base.internal_irrep, tuple(base.charges), base.number_of_flavors)
        if key not in _v1_parts:
            _v1_parts[key] = [
                Field(base.name + chirality, irrep, base.internal_irrep, base.charges, fermion,
                      base.dimension, number_of_flavors=base.number_of_flavors)
                for chirality, irrep in (("L", L_spinor), ("R", R_spinor))
            ]
        parts = _v1_parts[key]
        return [part.conjugate for part in parts] if field.is_conjugate else list(parts)
    if lorentz.is_gauge_field:
        raise ValueError("formal gauge fields have no v1 counterpart")
    return [field]


def v1_operators(operator):
    per_field = []
    for field, exponent in operator.content.items():
        parts = v1_fields(field)
        if len(parts) == 1:
            per_field.append([Counter({parts[0]: exponent})])
        else:
            first, second = parts
            per_field.append([Counter({first: a, second: exponent - a}) for a in range(exponent + 1)])
    for choice in itertools.product(*per_field):
        content = sum(choice, Counter())
        yield Operator(Counter({field: n for field, n in content.items() if n}))


def v1_count_with_ibp(operator, n_derivatives):
    """Off-shell operators modulo total derivatives, flavor components
    included."""
    total = 0
    for v1_operator in v1_operators(operator):
        invariants = v1_operator.invariants(v1_operator.dimension + n_derivatives, use_eom=False)
        total += invariants.get(n_derivatives, 0)
    return total


def v1_on_shell_count(operator, n_derivatives):
    """Operators modulo total derivatives and the equations of motion."""
    total = 0
    for v1_operator in v1_operators(operator):
        invariants = v1_operator.invariants(v1_operator.dimension + n_derivatives, use_eom=True)
        total += invariants.get(n_derivatives, 0)
    return total


def v1_count_with_statistics(operator, n_derivatives):
    """Off-shell operators, total derivatives included."""
    total = 0
    for v1_operator in v1_operators(operator):
        irreps = v1_operator.irreps_with_derivatives(
            v1_operator.dimension + n_derivatives, True, use_eom=False)[n_derivatives]
        total += sum(count for irrep, count in irreps.items() if irrep.is_singlet)
    return total


def gauge_singlets(slot_list):
    """Number of invariants of the internal irreps of the slots, taken as
    distinguishable (by characters)."""
    irreps = [slot.field.internal_irrep for slot in slot_list]
    charges = [sum(c) for c in zip(*(slot.field.charges for slot in slot_list))]
    if any(charges):
        return 0
    if not len(irreps[0].highest_weight):
        return 1  # no simple factor (the product of trivial irreps is not defined in v1)
    product = IrrepCounter([irreps[0]])
    for irrep in irreps[1:]:
        product = product * IrrepCounter([irrep])
    return sum(count for irrep, count in product.items() if irrep.is_singlet)


def has_fermions(operator):
    return any(field.lorentz.is_spinor for field in operator.content)


def n_fields(operator):
    return sum(operator.content.values())


# Documents


def operator_parameters(op):
    kind = op["hermiticity"]
    return op["coefficient"]["n_components"] * (1 if kind["kind"] == "self" else 2 * kind["keep"])


def n_fermions(op, doc):
    statistics = {field["name"]: field["statistics"] for field in doc["model"]["fields"]}
    return max(
        sum(statistics[slot["field"]] == "fermion" for slot in term["monomial"]["slots"])
        for term in op["terms"]
    )


class GrassmannStore(HermitianStore):
    """HermitianStore whose fermions are assigned by their position in the
    Grassmann order of a monomial (`assignment`: ordinal -> tensor), to
    evaluate operators as alternating multilinear forms."""

    def __init__(self, doc, seed=0):
        super().__init__(doc, seed)
        self.assignment = {}

    def value(self, field, conjugate, flavor, n_derivatives, ordinal=None):
        if ordinal is not None and self.fields[field]["statistics"] == "fermion":
            return self.assignment[ordinal]
        return super().value(field, conjugate, flavor, n_derivatives)

    def base(self, symbol, copy):
        """A random psi (not psibar) for the variable `symbol`."""
        field, _, flavor, n_derivatives = symbol
        return FieldStore.value(self, field, False, flavor, n_derivatives, ordinal=("base", copy))

    @staticmethod
    def bar(psi, symbol):
        """psibar = psi^dagger gamma^0 (the spin axis follows the derivatives)."""
        axis = symbol[3]
        return np.moveaxis(np.tensordot(np.conj(psi), GAMMA_UP[0], axes=([axis], [0])), -1, axis)


def fermion_symbols(monomial):
    """The Grassmann variables (field, conjugate, flavor label, number of
    derivatives) of a monomial, in the order they are written."""
    out = []
    for bilinear in monomial["bilinears"]:
        for position in (bilinear["left"], bilinear["right"]):
            slot = monomial["slots"][position]
            out.append((slot["field"], slot["conjugate"], slot.get("flavor"),
                        len(slot.get("derivatives", []))))
    return out


def _permutation_sign(permutation):
    sign, seen = 1, set()
    for start in range(len(permutation)):
        length, i = 0, start
        while i not in seen:
            seen.add(i)
            i = permutation[i]
            length += 1
        if length and length % 2 == 0:
            sign = -sign
    return sign


def alternating_value(terms, doc, store, reference):
    """The terms whose Grassmann variables are those of `reference`
    [(symbol, tensor)], as an alternating multilinear form of the
    reference's tensors: the sum over the ways of assigning them to the
    fermions of each term, with the sign of the reordering. Two sums of
    terms are the same operator if and only if these forms agree."""
    wanted = sorted(map(repr, (symbol for symbol, _ in reference)))
    total = 0
    for term in terms:
        symbols = fermion_symbols(term["monomial"])
        if sorted(map(repr, symbols)) != wanted:
            continue
        factor = complex(parse_exact(term["factor"]))
        for permutation in itertools.permutations(range(len(symbols))):
            if any(reference[permutation[i]][0] != symbols[i] for i in range(len(symbols))):
                continue
            store.assignment = {i: reference[permutation[i]][1] for i in range(len(symbols))}
            value = evaluate_monomial(term["monomial"], doc, store)[1]
            total += _permutation_sign(permutation) * factor * value
    return total


def conjugation_mismatch(terms, conjugate_terms, doc, store):
    """max |conj(O) - X| over the types of fermion monomials of the terms
    of O and X, and the largest |O|: O^dagger = X as polynomials in
    Grassmann variables, (theta_1 ... theta_n)^dagger = theta_n^dagger ...
    theta_1^dagger, on a hermitian configuration of the bosons."""
    def conjugate_symbol(symbol):
        return (symbol[0], not symbol[1]) + symbol[2:]

    types = {}
    for term in terms:
        symbols = fermion_symbols(term["monomial"])
        types.setdefault(tuple(sorted(map(repr, symbols))), symbols)
    for term in conjugate_terms:
        symbols = [conjugate_symbol(symbol) for symbol in reversed(fermion_symbols(term["monomial"]))]
        types.setdefault(tuple(sorted(map(repr, symbols))), symbols)
    worst, scale = 0, 0
    for copy, symbols in enumerate(types.values()):
        bases = [store.base(symbol, (copy, j)) for j, symbol in enumerate(symbols)]
        reference = [
            (symbol, store.bar(base, symbol) if symbol[1] else base)
            for symbol, base in zip(symbols, bases)
        ]
        conjugate_reference = [
            (conjugate_symbol(symbol), base if symbol[1] else store.bar(base, symbol))
            for symbol, base in zip(symbols, bases)
        ][::-1]
        value = alternating_value(terms, doc, store, reference)
        image = alternating_value(conjugate_terms, doc, store, conjugate_reference)
        worst = max(worst, abs(np.conj(value) - image))
        scale = max(scale, abs(value))
    return worst, scale


def _hermiticity_errors(op, doc, store):
    """A hermitian operator is its own conjugate, with the flavor labels
    exchanged by `flavor_map`, and does not vanish. A pair operator that
    carries the terms of its h.c. (self-conjugate classes) is conjugate to
    them, and is not hermitian itself. Exact for any number of fermions
    (see `conjugation_mismatch`)."""
    hermiticity = op["hermiticity"]
    name = op["coefficient"]["name"]
    flavor_map = hermiticity.get("flavor_map", {})
    if hermiticity["kind"] == "self":
        image_terms = op["terms"]
    elif "conjugate" in hermiticity:
        image_terms = hermiticity["conjugate"]
    else:
        return []
    mismatch, scale = conjugation_mismatch(op["terms"], _relabelled(image_terms, flavor_map), doc, store)
    errors = []
    if scale < 1e-9:
        # operators with four fermions can vanish in four dimensions
        # (evanescent: sigma P_L x sigma P_R, ...), where this evaluates
        return [("vanishes", name)] if n_fermions(op, doc) <= 2 else []
    if mismatch > 1e-8 * max(1, scale):
        errors.append(("not conjugate", name, mismatch, scale))
    if hermiticity["kind"] == "pair":
        own, _ = conjugation_mismatch(op["terms"], _relabelled(op["terms"], flavor_map), doc, store)
        if own < 1e-7 * max(1, scale):
            errors.append(("a pair operator that is hermitian", name))
    return errors


def document_errors(basis, doc, reality=True):
    """Errors of a hermitian document of a basis: validity, invariance of
    its tensors, JSON round trip, printers, parameter count, and the
    hermitian conjugation of every operator (`_hermiticity_errors`) on
    hermitian configurations in four dimensions. The four-fermion
    operators that vanish there (evanescent) are not checked by this; the
    conjugation of their Lorentz structures is, in d = 6 and 8, in
    `test_dimension_relations`."""
    errors = [("validate", e) for e in validate(doc)[:3]]
    errors += [("invariance", e) for e in invariance_errors(doc)[:3]]
    if errors:
        return errors
    text = json.dumps(doc)
    loaded = json.loads(text)
    if loaded != doc:
        errors.append(("json", "the document changes in a JSON round trip"))
    view, reloaded = Document(doc), from_document(text)
    if view.to_text() != reloaded.to_text() or view.to_latex() != reloaded.to_latex():
        errors.append(("printers", "text of the reloaded document differs"))
    names = [op["coefficient"]["name"] for cls in doc["classes"] for op in cls["operators"]]
    ids = [op["id"] for cls in doc["classes"] for op in cls["operators"]]
    if len(set(names)) != len(names) or len(set(ids)) != len(ids):
        errors.append(("names", "repeated coefficient names or operator ids"))
    lines = [line for line in view.to_text().splitlines() if line.startswith("   ")]
    if len(lines) != len(names) or len(set(lines)) != len(lines):
        errors.append(("text", "not one distinct line per operator"))
    parameters = sum(operator_parameters(op) for cls in doc["classes"] for op in cls["operators"])
    if parameters != basis.count_parameters():
        errors.append(("parameters", parameters, basis.count_parameters()))
    if not reality:
        return errors
    for seed in range(2):
        store = GrassmannStore(doc, seed)
        for cls in doc["classes"]:
            for op in cls["operators"]:
                if n_fermions(op, doc) > 6:
                    continue
                errors += _hermiticity_errors(op, doc, store)
    return errors


def quiet(function, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(*args, **kwargs)
