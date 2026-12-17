"""BMHV symmetry-restoring counterterms.

In BMHV, each chiral fermion gets a unitary spurion Omega (Omega -> U Omega
under the gauge group G, Omega -> Omega V^dagger under a global H). The
counterterms are the G x H invariant operators at Omega = 1, modulo
gauge-invariant operators. Their basis is the set of operators built with
G-invariant tensors (G acting as a global symmetry) from the covariant jets
D^k phi, D^k psi, D^k F of the fields and the symmetrized covariant jets

    A^(n)_{mu_1 ... mu_n nu} = D_(mu_1 ... D_mu_n A_nu)

of formal gauge fields A_mu (D in the adjoint), with at least one A^(n)
block. (The symmetrized partial jets partial_(mu_1 ... A_nu) would do as
well: the two are related by a triangular map, with the same counts.) There is one
formal gauge field (`Field.gauge_field`) in the adjoint of each simple
factor under which some spurion-carrying field is charged, and one for
each vector of a basis of the span of the U(1) charge vectors of the
spurion-carrying fields.
"""

from basisgen.algebras import SemisimpleAlgebra, SimpleAlgebra
from basisgen.coefficients import converter, sparse_columns
from basisgen.eft import EFT, Field
from basisgen.explicit import Scheme
from basisgen.explicit_basis import explicit_operators
from basisgen.lorentz import Chirality
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.optional_sympy_import import sp
from basisgen.representations import Irrep
from basisgen.serialization import factor_ids, simple_factors
from basisgen.weights import Weight


def default_spurion_fields(eft):
    """The chiral fermions of the EFT (unconjugated)."""
    out = []
    for field in eft.fields:
        base = field.conjugate if field.is_conjugate else field
        lorentz = base.lorentz
        if (
            lorentz is not None
            and lorentz.is_spinor
            and lorentz.chirality in (Chirality.L, Chirality.R)
            and base not in out
        ):
            out.append(base)
    return out


def _internal_algebra(eft):
    simple = list(eft.algebra.simple_algebras)[2:]
    return simple[0] if len(simple) == 1 else SemisimpleAlgebra(simple)


def _join(algebra, weights):
    """Irrep of the internal algebra with highest weights per factor."""
    if isinstance(algebra, SimpleAlgebra):
        return Irrep(algebra, weights[0])
    return Irrep(algebra, algebra.join_weights(weights))


def _factor_weights(algebra, irrep):
    """Highest weights of `irrep` per simple factor."""
    if isinstance(algebra, SimpleAlgebra):
        return [irrep.highest_weight]
    return algebra.split_weight(irrep.highest_weight)


def _adjoint(algebra, factor):
    """The adjoint irrep of the simple factor number `factor`."""
    return _join(algebra, [
        simple.highest_root if index == factor else Weight([0] * simple.rank)
        for index, simple in enumerate(simple_factors(algebra))
    ])


def _singlet(algebra):
    return _join(algebra, [Weight([0] * simple.rank) for simple in simple_factors(algebra)])


def _abelian_ids(n_charges):
    return ["U1"] if n_charges == 1 else ["U1_{}".format(k + 1) for k in range(n_charges)]


def formal_gauge_fields(eft, spurion_fields=None):
    """The formal gauge fields of the counterterms, and their record.

    Returns (fields, record), with `record` a list (one entry per field)
    of dicts with the field `name`, its `factor` (simple factor id, or U(1)
    id) and, for a combination of U(1)s, its `abelian_combination`
    ({U(1) id: rational text}).
    """
    if spurion_fields is None:
        spurion_fields = default_spurion_fields(eft)
    algebra = _internal_algebra(eft)
    factors = simple_factors(algebra)
    n_charges = max((len(field.charges) for field in eft.fields), default=0)
    abelian_ids = _abelian_ids(n_charges)
    strengths = [
        field for field in eft.fields
        if field.lorentz is not None and field.lorentz.is_field_strength
    ]

    fields, record = [], []
    for index, simple in enumerate(factors):
        charged = any(
            any(_factor_weights(algebra, field.internal_irrep)[index].components)
            for field in spurion_fields
        )
        if not charged:
            continue
        adjoint = _adjoint(algebra, index)
        names = [field.name for field in strengths if field.internal_irrep == adjoint]
        factor_id = factor_ids(algebra)[index]
        name = names[0] if names else factor_id
        fields.append(Field.gauge_field(name, adjoint, [0] * n_charges, factor_id))
        record.append({"name": name, "factor": factor_id})

    singlet = _singlet(algebra)
    abelian_strengths = [
        field.name for field in strengths
        if field.internal_irrep == singlet
    ]
    charge_rows = [
        list(field.charges) + [0] * (n_charges - len(field.charges))
        for field in spurion_fields
    ]
    if n_charges and charge_rows:
        reduced, pivots = sp.Matrix(
            [[sp.nsimplify(charge) for charge in row] for row in charge_rows]
        ).rref()
        if len(pivots) == n_charges:
            for k, abelian_id in enumerate(abelian_ids):
                name = abelian_strengths[k] if k < len(abelian_strengths) else abelian_id
                fields.append(Field.gauge_field(name, singlet, [0] * n_charges, abelian_id))
                record.append({"name": name, "factor": abelian_id})
        else:
            for row in range(len(pivots)):
                name = "U1c{}".format(row + 1)
                combination = {
                    abelian_ids[k]: str(reduced[row, k])
                    for k in range(n_charges)
                    if reduced[row, k] != 0
                }
                fields.append(Field.gauge_field(name, singlet, [0] * n_charges))
                record.append({"name": name, "factor": None, "abelian_combination": combination})
    return fields, record


def _abelian_bosons(eft, n_charges):
    """The names of the abelian field strengths of the EFT, assigned to the
    U(1) factors in order (the U(1) id when there are fewer)."""
    algebra = _internal_algebra(eft)
    singlet = _singlet(algebra)
    names = [
        field.name for field in eft.fields
        if field.lorentz is not None and field.lorentz.is_field_strength
        and field.internal_irrep == singlet
    ]
    ids = _abelian_ids(n_charges)
    return [names[k] if k < len(names) else ids[k] for k in range(n_charges)]


def spurion_gauge_fields(eft, spurion_fields=None):
    """The spurion gauge fields of the spurion basis, and their record.

    For each spurion field psi_i (by default `default_spurion_fields`: one
    per `Field`, flavor-blind), the components of the one-form
    (i/g) (D g_i) g_i^-1, with Omega_i = R_i(g_i): one adjoint field per
    simple factor under which psi_i is non-singlet, named
    `<boson>_<psi_i>` (`W_Q`; the factor id instead of the boson if the
    EFT has no field strength of that factor), and, if psi_i has a
    non-zero U(1) charge, one singlet field `<abelian boson>_<psi_i>`
    (`B_Q`; `U1_<psi_i>` with several non-zero charges). At Omega = 1 the
    abelian field is sum_j g_j q_i^j B_j; it is normalized to B_j when a
    single charge q_i^j is non-zero (divided by g_j q_i^j, as in the
    Omega = 1 basis), and is that combination otherwise.

    Returns (fields, record), with `record` a list (one entry per field)
    of dicts {name, spurion, factor} (simple factor id) or {name, spurion,
    factor: None, abelian_charges: {U(1) id: rational text}}.
    """
    if spurion_fields is None:
        spurion_fields = default_spurion_fields(eft)
    algebra = _internal_algebra(eft)
    factors = simple_factors(algebra)
    n_charges = max((len(field.charges) for field in eft.fields), default=0)
    abelian_ids = _abelian_ids(n_charges)
    abelian_bosons = _abelian_bosons(eft, n_charges)
    strengths = [
        field for field in eft.fields
        if field.lorentz is not None and field.lorentz.is_field_strength
    ]

    fields, record = [], []
    for spurion in spurion_fields:
        spurion = spurion.conjugate if spurion.is_conjugate else spurion
        weights = _factor_weights(algebra, spurion.internal_irrep) if factors else []
        for index, simple in enumerate(factors):
            if not any(weights[index].components):
                continue
            adjoint = _adjoint(algebra, index)
            names = [field.name for field in strengths if field.internal_irrep == adjoint]
            factor_id = factor_ids(algebra)[index]
            name = "{}_{}".format(names[0] if names else factor_id, spurion.name)
            fields.append(Field.gauge_field(
                name, adjoint, [0] * n_charges, factor_id, spurion=spurion.name
            ))
            record.append({"name": name, "spurion": spurion.name, "factor": factor_id})
        charged = [k for k, charge in enumerate(spurion.charges) if charge != 0]
        if not charged:
            continue
        charges = {
            abelian_ids[k]: str(sp.nsimplify(spurion.charges[k])) for k in charged
        }
        if len(charged) == 1:
            (k,) = charged
            name, gauge_factor = abelian_bosons[k], abelian_ids[k]
        else:
            name, gauge_factor = "U1", None
        name = "{}_{}".format(name, spurion.name)
        fields.append(Field.gauge_field(
            name, _singlet(algebra), [0] * n_charges, gauge_factor,
            spurion=spurion.name, abelian_charges=charges,
        ))
        record.append({
            "name": name, "spurion": spurion.name, "factor": None, "abelian_charges": charges,
        })
    return fields, record


SPURION_DEFINITION = (
    "A^(i)_mu = (i/g) (D_mu g_i) g_i^-1, with Omega_i = R_i(g_i) the spurion of the field i "
    "(the components along each simple factor, and along the U(1)s divided by g_j q_i^j "
    "when the field has a single non-zero charge q_i^j); A^(i) = A at Omega = 1"
)


def has_gauge_field(operator):
    """Whether a field content contains a formal gauge field."""
    return any(
        field.lorentz is not None and field.lorentz.is_gauge_field
        for field in operator.content
    )


def _build(eft, max_dimension, gauge_fields, record, options):
    """The basis of the operators of `eft` plus `gauge_fields` with at least
    one gauge field, with the counterterm record `record`."""
    lorentz_options = dict(options)
    hermiticity = lorentz_options.pop("hermiticity")
    extended = EFT(_internal_algebra(eft), list(eft.fields) + list(gauge_fields))
    basis = explicit_operators(
        extended, max_dimension, content_filter=has_gauge_field, **lorentz_options
    )
    basis.options["hermiticity"] = hermiticity
    basis.options["counterterms"] = record
    return basis


def counterterm_basis(
    eft,
    max_dimension,
    spurion_fields=None,
    gauge_fields=None,
    scheme=Scheme.BMHV_4D,
    ibp=True,
    reduce_statistics=True,
    hermiticity=True,
    epsilon_policy=EpsilonPolicy.BOSONIC_ONLY,
    **lorentz_options,
):
    """The BMHV counterterm basis up to `max_dimension`: the operators of
    `eft` plus formal gauge fields with at least one gauge field (an
    `ExplicitBasis`).

    `spurion_fields`: the fields that carry a spurion (default: the chiral
    fermions). `gauge_fields`: explicit list of formal gauge fields
    (`Field.gauge_field`), overriding `formal_gauge_fields`. `hermiticity`
    is recorded in the options, for `to_document`. The other options are
    those of `explicit_operators`.
    """
    if spurion_fields is None:
        spurion_fields = default_spurion_fields(eft)
    if gauge_fields is None:
        gauge_fields, record = formal_gauge_fields(eft, spurion_fields)
    else:
        record = [{"name": field.name, "factor": None} for field in gauge_fields]
    return _build(eft, max_dimension, gauge_fields, {
        "kind": "bmhv_counterterms",
        "spurions": [field.name for field in spurion_fields],
        "gauge_fields": record,
    }, dict(
        lorentz_options, scheme=scheme, ibp=ibp, reduce_statistics=reduce_statistics,
        hermiticity=hermiticity, epsilon_policy=epsilon_policy,
    ))


def spurion_basis(
    eft,
    max_dimension,
    spurion_fields=None,
    scheme=Scheme.BMHV_4D,
    ibp=True,
    reduce_statistics=True,
    hermiticity=True,
    epsilon_policy=EpsilonPolicy.BOSONIC_ONLY,
    **lorentz_options,
):
    """The BMHV spurion counterterm basis up to `max_dimension` (an
    `ExplicitBasis`): the G x H invariant operators at generic Omega, with
    at least one spurion, modulo gauge-invariant operators, IBP and
    statistics.

    They are built with G-invariant tensors from the covariant jets of the
    fields and the symmetrized covariant jets of the spurion gauge fields
    (`spurion_gauge_fields`) of each spurion field (`spurion_fields`;
    default: the chiral fermions), with at least one spurion gauge field.
    `identity_limit` maps it to the Omega = 1 basis (`counterterm_basis`).
    The options are those of `counterterm_basis`.
    """
    if spurion_fields is None:
        spurion_fields = default_spurion_fields(eft)
    gauge_fields, record = spurion_gauge_fields(eft, spurion_fields)
    return _build(eft, max_dimension, gauge_fields, {
        "kind": "bmhv_spurion_counterterms",
        "spurions": [field.name for field in spurion_fields],
        "gauge_fields": record,
        "definition": SPURION_DEFINITION,
    }, dict(
        lorentz_options, scheme=scheme, ibp=ibp, reduce_statistics=reduce_statistics,
        hermiticity=hermiticity, epsilon_policy=epsilon_policy,
    ))


def _merge_entries(kind, merged, entries, key):
    """Add `entries` to `merged` ({key: entry}); an entry with the key of
    an existing one must equal it."""
    for entry in entries:
        name = key(entry)
        if name in merged and merged[name] != entry:
            raise ValueError("%s %s differs between the model and the counterterms" % (kind, name))
        merged.setdefault(name, entry)


def add_counterterms(doc, counterterms, prefix="ct"):
    """A copy of the document `doc` (with a theory section) with the BMHV
    counterterms of the document `counterterms` (of a `counterterm_basis`
    or a `spurion_basis` of the same model) added: their formal gauge fields, representations,
    tensors and classes, and their terms in the theory. The counterterms
    keep the theory of their document if it has one; otherwise each gets
    a free coefficient `prefix` + its name (`theory.free_theory`).

    Writers map each formal gauge field to the gauge boson of its factor
    (`feynrules.Conventions.gauge_fields`), so a model written from the
    result has the counterterms in its Lagrangian; the spurion gauge
    fields of a spurion basis are, by default, background vector fields of
    their own (`feynrules.Conventions.generic`, mode "fields"). The counterterms keep
    their BMHV Lorentz structures (`options.counterterms.gamma5`); 4D
    writers evaluate them in 4D, where the evanescent ones are linear
    combinations of the others (their coefficients are free anyway).
    """
    from basisgen.theory import free_theory

    record = counterterms.get("options", {}).get("counterterms")
    if record is None:
        raise ValueError("not a counterterm document (no options.counterterms)")
    if "theory" not in doc:
        raise ValueError("the model needs a theory section")
    if "counterterms" in doc.get("options", {}):
        raise ValueError("the model already has counterterms")
    if doc["model"]["gauge"] != counterterms["model"]["gauge"]:
        raise ValueError("the model and the counterterms have different gauge groups")
    for key, value in counterterms["conventions"].items():
        if key != "gamma5" and doc["conventions"].get(key) != value:
            raise ValueError("the model and the counterterms differ in the convention %s" % key)

    fields = {field["name"]: field for field in doc["model"]["fields"]}
    new_fields = []
    for field in counterterms["model"]["fields"]:
        if field["lorentz"] == "gauge_field" or "spurion" in field:  # or a spurion Omega
            if field["name"] in fields:
                raise ValueError("the model has a field %s" % field["name"])
            new_fields.append(field)
        elif fields.get(field["name"]) != field:
            raise ValueError("field %s of the counterterms is not a field of the model" % field["name"])

    representations = {rep["id"]: rep for rep in doc["model"]["representations"]}
    _merge_entries("representation", representations,
                   counterterms["model"]["representations"], lambda rep: rep["id"])
    tensors = dict(doc["tensors"])
    for name, tensor in counterterms["tensors"].items():
        if name in tensors and (
            tensors[name]["indices"] != tensor["indices"]
            or tensors[name].get("components") != tensor.get("components")
        ):
            raise ValueError("tensor %s differs between the model and the counterterms" % name)
        tensors.setdefault(name, tensor)

    operators = {op["id"] for cls in doc["classes"] for op in cls["operators"]}
    names = {op["coefficient"]["name"] for cls in doc["classes"] for op in cls["operators"]}
    for cls in counterterms["classes"]:
        for op in cls["operators"]:
            if op["id"] in operators or op["coefficient"]["name"] in names:
                raise ValueError("operator %s is in the model and in the counterterms"
                                 % op["coefficient"]["name"])

    theory = counterterms.get("theory") or free_theory(counterterms, prefix=prefix)
    parameters = {p["name"]: p for p in doc["theory"]["parameters"]}
    _merge_entries("parameter", parameters, theory["parameters"], lambda p: p["name"])

    model = dict(
        doc["model"],
        fields=doc["model"]["fields"] + new_fields,
        representations=list(representations.values()),
    )
    global_indices = {entry["id"]: entry for entry in doc["model"].get("global_indices", [])}
    _merge_entries("global index", global_indices,
                   counterterms["model"].get("global_indices", []), lambda entry: entry["id"])
    if global_indices:
        model["global_indices"] = list(global_indices.values())
    options = dict(doc.get("options", {}))
    options["counterterms"] = dict(record, gamma5=counterterms["conventions"]["gamma5"])
    return dict(
        doc,
        model=model,
        tensors=tensors,
        classes=doc["classes"] + counterterms["classes"],
        options=options,
        theory=dict(
            doc["theory"],
            parameters=list(parameters.values()),
            terms=doc["theory"]["terms"] + theory["terms"],
        ),
    )


def _identity_fields(spurion, counterterms):
    """{spurion gauge field: Omega = 1 gauge field} (Field objects)."""
    targets = {}
    for field in counterterms.eft.fields:
        if field.lorentz is not None and field.lorentz.is_gauge_field:
            if getattr(field, "gauge_factor", None) is not None:
                targets[field.gauge_factor] = field
    out = {}
    for field in spurion.eft.fields:
        if field.lorentz is None or not field.lorentz.is_gauge_field:
            continue
        if field.abelian_charges is not None and len(field.abelian_charges) > 1:
            raise NotImplementedError(
                "identity limit of %s: a field with several U(1) charges" % field.name
            )
        if field.gauge_factor not in targets:
            raise NotImplementedError(
                "identity limit of %s: no Omega = 1 gauge field of %s (a combination of "
                "U(1)s?)" % (field.name, field.gauge_factor)
            )
        out[field] = targets[field.gauge_factor]
    return out


class _ContentLimit:
    """The identity limit of the operators of a spurion content, in terms
    of those of its Omega = 1 content (`identity_limit`)."""

    def __init__(self, source, target, renamed):
        self.source, self.target = source, target
        # positions: source p -> target permutation[p], same fields in order
        queues = {}
        for position, field in enumerate(target.fields):
            queues.setdefault(field, []).append(position)
        self.permutation = {}
        for position, field in enumerate(source.fields):
            self.permutation[position] = queues[renamed.get(field, field)].pop(0)
        self.gauge = source.gauge_space().transfer_matrix(target.gauge_space(), self.permutation)
        self._gauge_columns = sparse_columns(self.gauge)
        self.lorentz = {}

    def lorentz_image(self, a):
        """(target basis index, sign) of the source Lorentz basis element a."""
        if a not in self.lorentz:
            distribution, structure = self.source.basis[a]
            image = [None] * len(distribution)
            for position, n in enumerate(distribution):
                image[self.permutation[position]] = n
            image = tuple(image)
            sign, renamed = structure.relabel(
                self.permutation, self.source.scheme, slot_list=self.target.slot_lists[image]
            )
            self.lorentz[a] = (self.target.index[(image, renamed)], sign)
        return self.lorentz[a]

    def target_shapes(self, shapes):
        """The shapes of the target groups of identical fields: those of the
        source groups they contain (one row for merged gauge fields)."""
        group_of = {}
        for group, shape in zip(self.source.groups, shapes):
            group_of[frozenset(self.permutation[p] for p in group)] = shape
        out = []
        for group in self.target.groups:
            group = frozenset(group)
            if group in group_of:
                out.append(group_of[group])
            elif all(
                self.target.fields[p].lorentz.is_gauge_field and self.target.fields[p].number_of_flavors == 1
                for p in group
            ):
                out.append((len(group),))
            else:
                raise ValueError("unexpected group of identical fields in the identity limit")
        return tuple(out)

    def image(self, shapes, representative):
        """{target representative (a, b): sympy coefficient}."""
        a, b = representative
        a_image, sign = self.lorentz_image(a)
        n_gauge = len(self.target.gauge)
        column = {k: sign * value for k, value in self._gauge_columns.get(b, ())}
        target_shapes = self.target_shapes(shapes)
        domain = self.target.quotient_domain(target_shapes, list(column.values()))
        if domain is None:
            raise NotImplementedError("identity limit with flavor shapes %s" % (target_shapes,))
        quotient = self.target.quotient(target_shapes, domain)
        convert = converter(domain)
        reduced = quotient.reduce({
            a_image * n_gauge + k: convert(value) for k, value in column.items()
        })
        return target_shapes, {
            divmod(index, n_gauge): domain.to_sympy(value) for index, value in reduced.items()
        }


def identity_limit(spurion, counterterms):
    """The identity limit Omega = 1 of a spurion basis (`spurion_basis`) in
    terms of the Omega = 1 counterterm basis (`counterterm_basis`) of the
    same EFT, both modulo IBP (`ibp=True`) and with the same options.

    At Omega = 1 each spurion gauge field is the Omega = 1 gauge field of
    its factor (`W_Q -> W`, `B_Q -> B`; covariant jets in both bases, so
    the identification is exact): the structures of a spurion content are
    renamed into those of its Omega = 1 content and reduced there (IBP,
    Bianchi, statistics). Operators are keys (field content, number of
    derivatives, flavor shapes, representative (a, b)), as in the
    `ContentReduction` of the content (`ContentOperators`); hermitian
    combinations (`to_document`) are not mapped.

    Returns {spurion operator: {Omega = 1 operator: coefficient}} (zero
    images give empty dicts), so that coefficients c_j computed at
    Omega != 1 give the Omega = 1 coefficients c_k = sum_j c_j M_jk.
    Abelian spurion fields with several non-zero charges are not
    supported.
    """
    from basisgen.eft import Operator

    for key in ("ibp", "reduce_statistics", "scheme", "epsilon_policy", "max_epsilons",
                "max_gamma_rank"):
        if spurion.options.get(key) != counterterms.options.get(key):
            raise ValueError("the two bases differ in the option %s" % key)
    if not spurion.options.get("ibp"):
        raise ValueError("the identity limit needs bases modulo IBP")
    if spurion.options["max_dimension"] > counterterms.options["max_dimension"]:
        raise ValueError("the Omega = 1 basis has a lower maximal dimension")
    renamed = _identity_fields(spurion, counterterms)

    out = {}
    for (operator, n), items in spurion.items():
        (item,) = items
        source = item.reduction
        target_operator = Operator([renamed.get(field, field) for field in source.fields])
        target_items = counterterms.get((target_operator, n))
        limit = None
        if target_items is not None:
            limit = _ContentLimit(source, target_items[0].reduction, renamed)
        for sector in item.sectors:
            for representative in sector.representatives:
                key = (operator, n, sector.shapes, representative)
                if limit is None:
                    out[key] = {}
                    continue
                shapes, image = limit.image(sector.shapes, representative)
                out[key] = {
                    (target_operator, n, shapes, target): value
                    for target, value in image.items()
                }
    return out
