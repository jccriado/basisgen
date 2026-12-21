"""The spurion basis written with the spurions Omega.

`counterterms.counterterm_basis` with `spurions=True` writes the BMHV
counterterms at generic Omega with spurion gauge fields A^(i) = (i/g) (D g_i) g_i^-1, Omega_i = R_i(g_i).
`omega_document` rewrites a document of it in terms of the spurions
themselves: each Omega_i is a complex scalar field of dimension 0, with
the gauge indices of the field i on the left (document id `Omega<i>`,
displayed `Omega_<i>`) (it transforms as the field
under G) and a global index H_i on the right (Omega_i -> U Omega_i V^dagger,
V global; one index of dimension dim R_i), contracted between Omega_i and
Omega_i^dagger. The operators are the same, exactly (the basis is that of
the A^(i); only how each operator is written depends on the form):

With M_nu = (D_nu Omega_i) Omega_i^dagger = -i sum_s g_s A^(i)s_nu
(on R_i), the components are traces,

    A^(i)s a = i / (g_s T(R_s) d_s) tr(T^a_s M)      simple factor s,
    A^(i)U1  = i / (g_j q_j dim R_i) tr(M)           one U(1) charge q_j,
    A^(i)U1  = i / dim R_i tr(M)                     several charges,

(d_s: the dimension of the other factors of R_i). Since the invariant
tensors commute with D, the covariant symmetrized jets are the same traces
of D_(mu_1 ... D_mu_n M_nu). Expanding by Leibniz and symmetrizing over the
n + 1 indices,

    D_(mu_1 ... D_mu_n M_nu)
        = sum over the non-empty subsets S of the n + 1 indices, S' the rest,
          |S| / (n + 1) (D_(S) Omega) (D_(S') Omega)^dagger,

with D_(S) the symmetrized covariant derivatives: the document's slots of
Omega (`derivatives` are symmetrized covariant derivatives). This is the
unitary form (the default, `unitary=True`): it uses Omega Omega^dagger = 1,
which makes M anti-hermitian, and every Omega carries at least one
derivative, so that no further relation of D_(S) (Omega Omega^dagger) = 0
applies. The operators are hermitian for a unitary Omega.

With `unitary=False`, M is replaced by its anti-hermitian part
K = (M - M^dagger)/2 (equal to M for a unitary Omega), whose jets are

    D_(mu_1 ... D_mu_n K_nu)
        = sum over subsets S of the n + 1 indices, S' the rest,
          (2 |S| - n - 1) / (2 (n + 1)) (D_(S) Omega) (D_(S') Omega)^dagger:

about twice the terms, but the components are real, and the operators
hermitian, for any Omega, so that a Lagrangian with them is hermitian with
Omega an unconstrained complex field (as in FeynRules' CheckHermiticity).

The 1/g factors are the `couplings` of each operator ({factor or U(1) id:
power}); the numbers are in the term factors.
"""
import itertools
import json
import re
from collections import Counter

from basisgen.optional_sympy_import import sp
from basisgen.serialization import exact, parse_exact


def _identifier(base, used):
    name, n = base, 1
    while name in used:
        n += 1
        name = "{}{}".format(base, n)
    used.add(name)
    return name


class _Spurion:
    """The Omega field of a spurion field, and how each of its spurion
    gauge fields is a trace of (D Omega) Omega^dagger."""

    def __init__(self, doc, field, omega_name, global_id):
        reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        self.field = field
        self.name = omega_name
        self.global_id = global_id
        self.by_factor = {}  # factor id -> representation entry (possibly '*')
        self.dimension = 1
        for index_type in field["gauge"]:
            rep = reps[index_type.rstrip("*")]
            if "factors" in rep:
                raise NotImplementedError(
                    "spurion of %s: its index of %s is a joint index of several factors"
                    % (field["name"], rep["id"])
                )
            self.by_factor[rep["factor"]] = (index_type, rep)
            self.dimension *= rep["dimension"]
        self.reps = reps
        self.tensors = doc["tensors"]

    def entry(self):
        out = {
            "name": self.name,
            "display": "Omega_" + self.field.get("display", self.field["name"]),
            "lorentz": "scalar",
            "statistics": "boson",
            "dimension": "0",
            "flavors": 1,
            "gauge": list(self.field["gauge"]),
            "charges": dict(self.field["charges"]),
        }
        if self.global_id is not None:
            out["global"] = [self.global_id]
        out["spurion"] = self.field["name"]
        return out

    def projection(self, gauge_field):
        """(coefficient, couplings, generator) of a spurion gauge field: the
        field is coefficient * couplings * tr(generator M), the generator
        (factor id, tensor id, scale, dual) or None for the identity."""
        factor = gauge_field.get("gauge_factor")
        charges = gauge_field.get("abelian_charges")
        if charges is None:  # a simple factor
            index_type, rep = self.by_factor[factor]
            if "generators" not in rep:
                raise NotImplementedError(
                    "spurion of %s: the representation %s has no generators"
                    % (self.field["name"], rep["id"])
                )
            tensor = rep["generators"]["tensor"]
            scale = parse_exact(rep["generators"]["scale"])
            values = {tuple(key): parse_exact(value) for key, value in self.tensors[tensor]["components"]}
            index = sum(
                scale ** 2 * value * values.get((0, j, i), 0)
                for (a, i, j), value in values.items() if a == 0
            )
            others = self.dimension // rep["dimension"]
            generator = (factor, tensor, scale, index_type.endswith("*"))
            return sp.I / (index * others), {factor: -1}, generator
        if len(charges) == 1:
            ((abelian, charge),) = charges.items()
            return sp.I / (parse_exact(charge) * self.dimension), {abelian: -1}, None
        return sp.I / self.dimension, {}, None


class _Labels:
    """Fresh labels, avoiding those of a monomial."""

    def __init__(self, monomial):
        used = set()
        for slot in monomial["slots"]:
            used.update(slot.get("gauge", {}).values())
            used.update(slot.get("global", {}).values())
        for entry in monomial["gauge"]:
            used.update(entry["indices"])
        self.used = used

    def new(self, prefix):
        n = 1
        while "{}{}".format(prefix, n) in self.used:
            n += 1
        label = "{}{}".format(prefix, n)
        self.used.add(label)
        return label


def _jet_weight(size, n, unitary):
    """The weight of (D_(S) Omega) (D_(S') Omega)^dagger, |S| = size, in the
    symmetrized jet of M (unitary) or K with n Lorentz indices in all."""
    if unitary:
        return sp.Rational(size, n)
    return sp.Rational(2 * size - n, 2 * n)


def _slot_terms(slot, spurion, projection, labels, unitary=True):
    """[(weight, [Omega slot, Omega^dagger slot], [gauge entries])] of a
    spurion gauge-field slot."""
    coefficient, _, generator = projection
    left, right, entries = {}, {}, []
    for factor in spurion.by_factor:
        if generator is not None and factor == generator[0]:
            i, j = labels.new("o"), labels.new("o")
            right[factor], left[factor] = i, j  # T^a_{I J} (D Omega)_{J K} conj(Omega)_{I K}
            _, tensor, scale, dual = generator
            # the tensor's indices (adjoint, R*, R): R* on the conjugate slot,
            # or for a field in R*: T_{R*} = -T^T
            indices = [slot["gauge"][factor], i, j] if not dual else [slot["gauge"][factor], j, i]
            entries.append({"tensor": tensor, "indices": indices})
            if dual:
                coefficient = -coefficient
            coefficient = coefficient * scale
        else:
            left[factor] = right[factor] = labels.new("o")
    global_label = labels.new("k") if spurion.global_id is not None else None
    lorentz = slot["indices"] + slot.get("derivatives", [])
    n = len(lorentz)
    out = []
    for size in range(n + 1):
        weight = _jet_weight(size, n, unitary)
        if weight == 0:
            continue
        for chosen in itertools.combinations(range(n), size):
            on_omega = [lorentz[p] for p in chosen]
            on_dagger = [lorentz[p] for p in range(n) if p not in chosen]
            omega = {"field": spurion.name, "conjugate": False}
            dagger = {"field": spurion.name, "conjugate": True}
            if on_omega:
                omega["derivatives"] = on_omega
            if on_dagger:
                dagger["derivatives"] = on_dagger
            if left:
                omega["gauge"], dagger["gauge"] = dict(left), dict(right)
            if global_label is not None:
                omega["global"] = {spurion.global_id: global_label}
                dagger["global"] = {spurion.global_id: global_label}
            out.append((coefficient * weight, [omega, dagger], entries))
    return out


def _exact(value):
    """`serialization.exact`, fast for Gaussian rationals."""
    value = sp.expand(value)
    parts = value.as_coefficients_dict()
    if set(parts) <= {sp.S.One, sp.I} and all(c.is_Rational for c in parts.values()):
        terms = [(parts.get(sp.S.One, 0), ""), (parts.get(sp.I, 0), "*I")]
        text = ""
        for q, unit in terms:
            if q == 0:
                continue
            magnitude = str(abs(q)) + unit
            if not text:
                text = ("-" if q < 0 else "") + magnitude
            else:
                text += (" - " if q < 0 else " + ") + magnitude
        return text or "0"
    return exact(value)


def _key(monomial):
    return json.dumps(monomial, sort_keys=True)


def _operator(op, gauge_fields, spurions, projections, unitary=True):
    couplings = Counter()

    def rewritten(term_list):
        terms = {}
        order = []
        for term in term_list:
            monomial = term["monomial"]
            labels = _Labels(monomial)
            kept, options = [], []
            for position, slot in enumerate(monomial["slots"]):
                if slot["field"] in gauge_fields:
                    spurion = spurions[gauge_fields[slot["field"]]["spurion"]]
                    projection = projections[slot["field"]]
                    options.append(_slot_terms(slot, spurion, projection, labels, unitary))
                else:
                    kept.append(position)
            new_position = {old: new for new, old in enumerate(kept)}
            base = parse_exact(term["factor"])
            for choice in itertools.product(*options):
                slots = [monomial["slots"][p] for p in kept]
                gauge = list(monomial["gauge"])
                factor = base
                for weight, new_slots, entries in choice:
                    slots += new_slots
                    gauge += entries
                    factor *= weight
                new = {
                    "slots": slots,
                    "bilinears": [
                        dict(b, left=new_position[b["left"]], right=new_position[b["right"]])
                        for b in monomial["bilinears"]
                    ],
                    "epsilons": monomial["epsilons"],
                    "gauge": gauge,
                }
                key = _key(new)
                if key not in terms:
                    terms[key] = [0, new]
                    order.append(key)
                terms[key][0] += factor
        return [
            {"factor": _exact(terms[key][0]), "monomial": terms[key][1]}
            for key in order if sp.expand(terms[key][0]) != 0
        ]

    for slot in op["terms"][0]["monomial"]["slots"]:
        if slot["field"] in gauge_fields:
            couplings.update(projections[slot["field"]][1])
    out = dict(op, terms=rewritten(op["terms"]))
    hermiticity = op.get("hermiticity") or {}
    if "conjugate" in hermiticity:
        # the h.c. of a pair, rewritten in the same way
        out["hermiticity"] = dict(hermiticity, conjugate=rewritten(hermiticity["conjugate"]))
    couplings = {name: power for name, power in sorted(couplings.items()) if power}
    if couplings:
        out["couplings"] = couplings
    return out


def _content(op):
    slots = op["terms"][0]["monomial"]["slots"]
    counts = Counter((slot["field"], slot["conjugate"]) for slot in slots)
    order = []
    for slot in slots:
        if (slot["field"], slot["conjugate"]) not in order:
            order.append((slot["field"], slot["conjugate"]))
    content = [
        {"field": field, "conjugate": conjugate, "multiplicity": counts[(field, conjugate)]}
        for field, conjugate in order
    ]
    n_derivatives = sum(len(slot.get("derivatives", [])) for slot in slots)
    return content, n_derivatives


OMEGA_DEFINITION = (
    "Omega_i is unitary (Omega_i Omega_i^dagger = 1). Each spurion gauge field is a trace of "
    "M = (D_nu Omega_i) Omega_i^dagger: A^(i)s a = i/(g_s T(R_s) d_s) tr(T^a_s M) "
    "(d_s: the dimension of the other factors of R_i), A^(i)U1 = i/(g_j q_j dim R_i) tr(M) "
    "(one charge; i/dim R_i tr(M) with several), and its symmetrized covariant jets the same "
    "traces of D_(mu_1 ... D_mu_n M_nu) = sum_S |S|/(n+1) (D_(S) Omega_i) (D_(S') Omega_i)^dagger "
    "over the non-empty subsets S of the n + 1 indices (every Omega_i is derived). Omega_i carries "
    "the gauge indices of the field i and a global index H_i; the operators are hermitian for a "
    "unitary Omega_i"
)

OMEGA_DEFINITION_GENERIC = (
    "Each spurion gauge field is a trace of K = (M - M^dagger)/2, M = (D_nu Omega_i) "
    "Omega_i^dagger (K = M for a unitary Omega_i): A^(i)s a = i/(g_s T(R_s) d_s) tr(T^a_s K) "
    "(d_s: the dimension of the other factors of R_i), A^(i)U1 = i/(g_j q_j dim R_i) tr(K) "
    "(one charge; i/dim R_i tr(K) with several), and its symmetrized covariant jets the same "
    "traces of D_(mu_1 ... D_mu_n K_nu) = sum_S (2|S| - n - 1)/(2(n+1)) (D_(S) Omega_i) "
    "(D_(S') Omega_i)^dagger over the subsets S of the n + 1 indices. Omega_i carries the gauge "
    "indices of the field i and a global index H_i; it is not assumed unitary"
)


def omega_document(doc, unitary=True):
    """The document of a spurion basis (`counterterms.counterterm_basis`
    with `spurions=True`) written with the spurions Omega_i instead of the spurion gauge fields
    (see the module docstring): the same operators, coefficients and ids,
    written for a unitary Omega_i (with M = (D Omega_i) Omega_i^dagger) or,
    with `unitary=False`, for an unconstrained one (with its anti-hermitian
    part K).
    The spurion gauge fields are replaced by the fields `Omega<field>` and
    the global index types `H_<field>`; the operators get their `couplings`
    (1/g per spurion gauge field) and the counterterm record a `form`
    "omega", `unitary` and the `omegas`. Classes of different spurion gauge
    fields with the same content in Omega are one class, with their
    operators in order."""
    record = doc.get("options", {}).get("counterterms") or {}
    if record.get("kind") != "bmhv_spurion_counterterms":
        raise ValueError("not a spurion basis document (options.counterterms.kind)")
    if record.get("form") == "omega":
        raise ValueError("the document is already written with Omega")
    fields = {field["name"]: field for field in doc["model"]["fields"]}
    gauge_fields = {
        name: field for name, field in fields.items()
        if field["lorentz"] == "gauge_field" and "spurion" in field
    }
    used = set(fields)
    used_globals = {entry["id"] for entry in doc["model"].get("global_indices", [])}
    spurions = {}
    global_indices = list(doc["model"].get("global_indices", []))
    for field in gauge_fields.values():
        name = field["spurion"]
        if name in spurions:
            continue
        spurion_field = fields[name]
        dimension = 1
        reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        for index_type in spurion_field["gauge"]:
            dimension *= reps[index_type.rstrip("*")]["dimension"]
        global_id = None
        if dimension > 1:
            global_id = _identifier("H_" + name, used_globals)
            global_indices.append({
                "id": global_id, "dimension": dimension,
                "description": "right (global) index of the spurion Omega of {}".format(name),
            })
        omega = _identifier("Omega" + re.sub(r"[^A-Za-z0-9]", "", name), used)
        spurions[name] = _Spurion(doc, spurion_field, omega, global_id)
    projections = {
        name: spurions[field["spurion"]].projection(field) for name, field in gauge_fields.items()
    }

    # several classes of spurion gauge fields (A^(i) D^k) can have the same
    # content in Omega (Omega_i^n Omega_i^dagger^n D^m): they are merged, in
    # the place of the first, with their operators in order
    classes, merged = [], {}
    for cls in doc["classes"]:
        if not any(item["field"] in gauge_fields for item in cls["content"]):
            classes.append(cls)
            continue
        operators = [
            _operator(op, gauge_fields, spurions, projections, unitary) for op in cls["operators"]
        ]
        content, n_derivatives = _content(operators[0])
        key = (
            tuple(sorted(
                (item["field"], item["conjugate"], item["multiplicity"]) for item in content
            )),
            n_derivatives,
        )
        if key in merged:
            merged[key]["operators"] += operators
            continue
        merged[key] = dict(cls, content=content, n_derivatives=n_derivatives, operators=operators)
        classes.append(merged[key])

    model = dict(
        doc["model"],
        fields=[f for f in doc["model"]["fields"] if f["name"] not in gauge_fields]
        + [spurion.entry() for spurion in spurions.values()],
        global_indices=global_indices,
    )
    options = dict(doc["options"])
    options["counterterms"] = dict(
        record,
        form="omega",
        unitary=unitary,
        omegas=[
            {"field": spurion.name, "spurion": name, "global_index": spurion.global_id}
            for name, spurion in spurions.items()
        ],
        omega_definition=OMEGA_DEFINITION if unitary else OMEGA_DEFINITION_GENERIC,
    )
    return dict(doc, model=model, classes=classes, options=options)
