r"""BMHV symmetry-restoring counterterms: `basisgen.EFT.counterterm_basis`
(the function `counterterm_basis`), at $\Omega = 1$ or, with
`spurions=True`, at a generic spurion (the spurion basis).

In BMHV, each chiral fermion gets a unitary spurion $\Omega$
($\Omega \to U \Omega$ under the gauge group $G$, $\Omega \to \Omega V^\dagger$
under a global $H$). The counterterms are the $G \times H$ invariant operators
at $\Omega = 1$, modulo gauge-invariant operators. Their basis is the set of
operators built with $G$-invariant tensors ($G$ acting as a global symmetry)
from the covariant jets $D^k \phi$, $D^k \psi$, $D^k F$ of the fields and the
symmetrized covariant jets

$$A^{(n)}_{\mu_1 \ldots \mu_n \nu} = D_{(\mu_1} \cdots D_{\mu_n} A_{\nu)}$$

of formal gauge fields $A_\mu$ ($D$ in the adjoint), with at least one
$A^{(n)}$ block. (The symmetrized partial jets
$\partial_{(\mu_1} \cdots A_{\nu)}$ would do as well: the two are related by a
triangular map, with the same counts.) There is one formal gauge field
(`Field.gauge_field`) in the adjoint of each simple factor under which some
spurion-carrying field is charged, and one for each vector of a basis of the
span of the U(1) charge vectors of the spurion-carrying fields.

A factor with no field strength among the fields is a global symmetry
(`gauged_factors`): it has no formal gauge field. BMHV keeps the global
symmetries (their transformations are constant), so the counterterms are
only those of the gauge factors, still invariant under the global ones; with
no gauge factor, there are none.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from basisgen.algebras import SemisimpleAlgebra, SimpleAlgebra
from basisgen.coefficients import converter, sparse_columns
from basisgen.eft import EFT, Field
from basisgen.explicit import Scheme
from basisgen.explicit_basis import explicit_operators
from basisgen.lorentz import Chirality
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.optional_sympy_import import sp
from basisgen.radicals import exact_number
from basisgen.representations import Irrep
from basisgen.serialization import factor_ids, simple_factors
from basisgen.weights import Weight

if TYPE_CHECKING:
    from basisgen.explicit_basis import ExplicitBasis


def default_spurion_fields(eft) -> list[Field]:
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


def gauged_factors(eft) -> tuple[set[int], set[int]]:
    """(positions of the simple factors, positions of the U(1)s) that are
    gauged in `eft`: those with a field strength among its fields. A field
    strength in a representation of simple factors is theirs (their adjoint,
    as a rule); the abelian field strengths (gauge singlets) are those of the
    U(1)s, the n-th of the n-th U(1). The other factors are global symmetries
    (the documents mark them `global`, `serialization.global_gauge_ids`)."""
    algebra = _internal_algebra(eft)
    factors = simple_factors(algebra)
    n_charges = max((len(field.charges) for field in eft.fields), default=0)
    simple, n_abelian = set(), 0
    for field in eft.fields:
        if field.lorentz is None or not field.lorentz.is_field_strength or field.is_conjugate:
            continue
        weights = _factor_weights(algebra, field.internal_irrep) if factors else []
        charged = [index for index, weight in enumerate(weights) if any(weight.components)]
        if charged:
            simple.update(charged)
        else:
            n_abelian += 1
    return simple, set(range(min(n_abelian, n_charges)))


def formal_gauge_fields(eft, spurion_fields=None) -> tuple[list[Field], list[dict]]:
    """The formal gauge fields of the counterterms, and their record.

    One for each gauge factor (`gauged_factors`) under which a spurion field
    is charged, named after the field strength in its adjoint, and one for
    each vector of the reduced basis of the span of the U(1) charges of the
    spurion fields under the gauge U(1)s: a vector along the n-th U(1) is
    its gauge field, named after the n-th abelian field strength of
    `eft.fields`; a combination of U(1)s is `U1c1`, `U1c2`, ... The global
    factors (no field strength) have none.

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

    gauged, gauged_abelian = gauged_factors(eft)
    gauged_abelian = sorted(gauged_abelian)

    fields, record = [], []
    for index, simple in enumerate(factors):
        if index not in gauged:
            continue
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
    abelian_bosons = _abelian_bosons(eft, n_charges)
    # the charges under the gauge U(1)s (columns: positions in gauged_abelian)
    charge_rows = [
        [(list(field.charges) + [0] * n_charges)[k] for k in gauged_abelian]
        for field in spurion_fields
    ]
    n_gauged = len(gauged_abelian)
    if n_gauged and charge_rows:
        reduced, pivots = sp.Matrix(
            [[exact_number(charge) for charge in row] for row in charge_rows]
        ).rref()
        if len(pivots) == n_gauged:
            rows = [[j] for j in range(n_gauged)]
        else:
            rows = [
                [j for j in range(n_gauged) if reduced[row, j] != 0]
                for row in range(len(pivots))
            ]
        combinations = 0
        for row, charged in enumerate(rows):
            if len(charged) == 1:
                # one U(1) (the rows of the reduced form are 1 at their pivot)
                k = gauged_abelian[charged[0]]
                name = abelian_bosons[k]
                fields.append(Field.gauge_field(name, singlet, [0] * n_charges, abelian_ids[k]))
                record.append({"name": name, "factor": abelian_ids[k]})
                continue
            combinations += 1
            name = "U1c{}".format(combinations)
            combination = {abelian_ids[gauged_abelian[j]]: str(reduced[row, j]) for j in charged}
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


def spurion_gauge_fields(eft, spurion_fields=None) -> tuple[list[Field], list[dict]]:
    r"""The spurion gauge fields of the spurion basis (`counterterm_basis`
    with `spurions=True`), and their record.

    For each spurion field $\psi_i$ (by default `default_spurion_fields`: one
    per `Field`, flavor-blind), the components of the one-form
    $(i/g) (D g_i) g_i^{-1}$, with $\Omega_i = R_i(g_i)$ ($g_i$ in the gauge
    group): one adjoint field per gauge factor (`gauged_factors`) under which
    $\psi_i$ is non-singlet, named `<boson>_<psi_i>` (`W_Q`), and, if $\psi_i$
    has a non-zero charge under a gauge U(1), one singlet field
    `<abelian boson>_<psi_i>` (`B_Q`; `U1_<psi_i>` with several non-zero
    charges). The global factors (no field strength) have none. At $\Omega = 1$ the abelian field is $\sum_j g_j q_i^j B_j$; it
    is normalized to $B_j$ when a single charge $q_i^j$ is non-zero (divided by
    $g_j q_i^j$, as in the $\Omega = 1$ basis), and is that combination
    otherwise.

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

    gauged, gauged_abelian = gauged_factors(eft)

    fields, record = [], []
    for spurion in spurion_fields:
        spurion = spurion.conjugate if spurion.is_conjugate else spurion
        weights = _factor_weights(algebra, spurion.internal_irrep) if factors else []
        for index, simple in enumerate(factors):
            if index not in gauged or not any(weights[index].components):
                continue
            adjoint = _adjoint(algebra, index)
            names = [field.name for field in strengths if field.internal_irrep == adjoint]
            factor_id = factor_ids(algebra)[index]
            name = "{}_{}".format(names[0] if names else factor_id, spurion.name)
            fields.append(Field.gauge_field(
                name, adjoint, [0] * n_charges, factor_id, spurion=spurion.name
            ))
            record.append({"name": name, "spurion": spurion.name, "factor": factor_id})
        charged = [
            k for k, charge in enumerate(spurion.charges) if charge != 0 and k in gauged_abelian
        ]
        if not charged:
            continue
        charges = {
            abelian_ids[k]: str(exact_number(spurion.charges[k])) for k in charged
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


def _content_filter(content_filter):
    """`has_gauge_field` and the `content_filter` of `counterterm_basis`
    (as in `basisgen.EFT.green_basis`): a function of the field content,
    or the list of the contents, which must have gauge fields."""
    from basisgen.explicit_basis import _content_predicate

    predicate = _content_predicate(content_filter)
    if predicate is None:
        return has_gauge_field
    if callable(predicate):
        return lambda operator: has_gauge_field(operator) and predicate(operator)
    for content in predicate:
        if not has_gauge_field(content):
            raise ValueError(
                "content_filter: {} has no gauge field, so it has no counterterms (the "
                "gauge fields are those of `formal_gauge_fields` or, with spurions=True, "
                "`spurion_gauge_fields`)".format(content)
            )
    return predicate


def _strength_of(eft, gauge_field):
    """The field strength of the non-abelian gauge field `gauge_field`: the
    first field strength of `eft` in its adjoint (the one its name comes
    from), or None."""
    if not any(gauge_field.internal_irrep.highest_weight.components):
        return None  # abelian
    for field in eft.fields:
        lorentz = field.lorentz
        if lorentz is not None and lorentz.is_field_strength and (
            field.internal_irrep == gauge_field.internal_irrep
        ):
            return field if field.number_of_flavors == 1 else None
    return None


def chern_simons_relations(eft, reduction) -> list[dict]:
    r"""The Lorentz relations that remove the total derivatives
    $\epsilon^{\mu\nu\rho\sigma} f^{ABC} F^A_{\mu\nu} A^B_\rho A^C_\sigma$
    from a `ContentReduction` of the content $F A^2$ without derivatives,
    with $F$ the field strength of the non-abelian gauge field $A$ (a
    formal gauge field, or the same spurion gauge field twice); [] for other
    contents.

    With $F_{\mu\nu} = D_\mu A_\nu - D_\nu A_\mu + c f A_\mu A_\nu$ (for a
    spurion gauge field $A^{(i)}$ too: its $D_{[\mu} A^{(i)}_{\nu]}$ is $F$
    up to such a term), the quadratic term gives
    $\epsilon f^{ABC} f^{ADE} A^D A^E A^B A^C = 0$ (Jacobi) and

    $$\epsilon^{\mu\nu\rho\sigma} f^{ABC} F^A_{\mu\nu} A^B_\rho A^C_\sigma
    = \tfrac{2}{3} \partial_\mu \left(\epsilon^{\mu\nu\rho\sigma} f^{ABC}
    A^A_\nu A^B_\rho A^C_\sigma\right),$$

    a total derivative also in $d$ dimensions (BMHV: only IBP and Jacobi).
    The reduction by IBP of each class does not find it: the divergence of
    the current, in the class $A^3 D$, is all in the antisymmetric
    $D_{[\mu} A_{\nu]}$, which the basis writes with $F$, in another class.
    (With two different spurion gauge fields of the same factor,
    $\epsilon f F A^{(i)} A^{(j)}$ is not a total derivative: it equals
    operators with four of them modulo total derivatives, and it is kept.)

    The Levi-Civita structure of the content is $\epsilon F A A$; with
    two identical $A$, its only gauge structure that survives the
    statistics is $f^{ABC}$ (a symmetric invariant, as $d^{ABC}$,
    vanishes), so the relations remove exactly this operator."""
    if not reduction.reduce_statistics or len(reduction.fields) != 3:
        return []
    if any(sum(distribution) for distribution in reduction.slot_lists):
        return []
    strengths = [field for field in reduction.fields if field.lorentz.is_field_strength]
    gauge = [field for field in reduction.fields if field.lorentz.is_gauge_field]
    if len(strengths) != 1 or len(gauge) != 2 or gauge[0] != gauge[1]:
        return []
    if _strength_of(eft, gauge[0]) != strengths[0]:
        return []
    return [
        {index: 1}
        for index, (_, structure) in enumerate(reduction.basis)
        if structure.n_epsilons
    ]


def _remove_chern_simons(eft, basis):
    """Impose `chern_simons_relations` on the classes of `basis` (modulo
    IBP and statistics)."""
    from basisgen.explicit_basis import ContentOperators

    for key, items in list(basis.items()):
        (item,) = items
        relations = chern_simons_relations(eft, item.reduction)
        if not relations:
            continue
        reduction = item.reduction.with_relations(relations)
        sectors = reduction.sectors()
        if sectors:
            basis[key] = [ContentOperators(reduction, sectors)]
        else:
            del basis[key]
            basis.empty[key] = reduction


def _build(eft, max_dimension, gauge_fields, record, options):
    """The basis of the operators of `eft` plus `gauge_fields` with at least
    one gauge field, with the counterterm record `record`."""
    lorentz_options = dict(options)
    hermiticity = lorentz_options.pop("hermiticity")
    extended = EFT(_internal_algebra(eft), list(eft.fields) + list(gauge_fields))
    basis = explicit_operators(
        extended, max_dimension,
        content_filter=_content_filter(lorentz_options.pop("content_filter", None)),
        **lorentz_options
    )
    reduced = basis.options["ibp"] and basis.options["reduce_statistics"]
    if reduced:
        _remove_chern_simons(extended, basis)
    # the hermitian operators need the reduction (as in `green_basis`)
    basis.options["hermiticity"] = bool(hermiticity) and reduced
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
    epsilon_policy=EpsilonPolicy.MATCHMAKER,
    spurions=False,
    content_filter=None,
    **lorentz_options,
) -> ExplicitBasis:
    r"""The BMHV counterterm basis up to `max_dimension`: the operators of
    `eft` plus formal gauge fields with at least one gauge field (an
    `ExplicitBasis`). Modulo total derivatives, it has no
    $\epsilon^{\mu\nu\rho\sigma} f^{ABC} F^A_{\mu\nu} A^B_\rho A^C_\sigma$,
    a total derivative that the reduction of each class does not see
    (`chern_simons_relations`).

    - `spurion_fields`: the fields that carry a spurion, `Field`s of `eft`
      or their names: chiral fermions (L or R spinors). By default, all the
      chiral fermions: a fermion declared as one `basisgen.Dirac_spinor`
      is vector-like and has no spurion (no counterterms come from it),
      while the same content declared as an L and an R spinor is two
      chiral fields, each with its spurion.
    - `spurions`: with True, the basis at a generic spurion $\Omega$, instead
      of at $\Omega = 1$: the $G \times H$ invariant operators with at least
      one spurion, modulo gauge-invariant operators, IBP and statistics.
      They are built with $G$-invariant tensors from the covariant jets of
      the fields and the symmetrized covariant jets of the spurion gauge
      fields (`spurion_gauge_fields`) of each spurion field, with at least
      one spurion gauge field. `identity_limit` maps this basis to the one
      at $\Omega = 1$.
    - `gauge_fields`: explicit list of formal gauge fields
      (`Field.gauge_field`), overriding `formal_gauge_fields` (only at
      $\Omega = 1$).
    - `hermiticity` is recorded in the options: whether the basis is printed
      and written with hermitian operators by default (only for a basis
      modulo IBP and statistics, as in `basisgen.EFT.green_basis`: with
      `ibp=False` or `reduce_statistics=False` it shows the operators as
      they are).
    - `content_filter`: as in `basisgen.EFT.green_basis`, among the
      contents with a gauge field: a function of the field content, or
      field contents, which then must have gauge fields (those of
      `formal_gauge_fields` or, with `spurions=True`,
      `spurion_gauge_fields`).
    - The other options are those of `basisgen.EFT.green_basis`, with the
      same defaults but for the scheme, `"BMHV"`.

    The gauge fields are named after the field strengths of `eft`: that
    of a simple factor after the field strength in its adjoint, and the
    $n$-th abelian field strength in the list of fields is the boson of
    the $n$-th U(1) (`B1_μ`, U(1) id `U1_1`). With several U(1)s, a
    combination of them that the spurion fields carry, and no single one,
    gets a gauge field `U1c1`, ... of its own (`formal_gauge_fields`).
    """
    spurion_fields = _spurion_fields(eft, spurion_fields)
    names = [field.name for field in spurion_fields]
    if spurions:
        if gauge_fields is not None:
            raise ValueError(
                "gauge_fields is an option of the basis at Omega = 1: with "
                "spurions=True, the gauge fields are those of spurion_fields"
            )
        gauge_fields, gauge_record = spurion_gauge_fields(eft, spurion_fields)
        record = {
            "kind": "bmhv_spurion_counterterms", "spurions": names,
            "gauge_fields": gauge_record, "definition": SPURION_DEFINITION,
        }
    else:
        if gauge_fields is None:
            gauge_fields, gauge_record = formal_gauge_fields(eft, spurion_fields)
        else:
            gauge_record = [{"name": field.name, "factor": None} for field in gauge_fields]
        record = {"kind": "bmhv_counterterms", "spurions": names, "gauge_fields": gauge_record}
    return _build(eft, max_dimension, gauge_fields, record, dict(
        lorentz_options, scheme=scheme, ibp=ibp, reduce_statistics=reduce_statistics,
        hermiticity=hermiticity, epsilon_policy=epsilon_policy, content_filter=content_filter,
    ))


def _spurion_fields(eft, spurion_fields) -> list[Field]:
    """The spurion fields as `Field`s of `eft`, unconjugated and without
    repetitions: `spurion_fields` are `Field`s or names of the chiral
    fermions of `eft` (by default all of them, `default_spurion_fields`)."""
    if spurion_fields is None:
        return default_spurion_fields(eft)
    if isinstance(spurion_fields, (str, Field)):
        spurion_fields = [spurion_fields]
    by_name = {field.name: field for field in eft.fields}
    out = []
    for given in spurion_fields:
        if isinstance(given, str):
            if given not in by_name:
                raise ValueError(
                    "spurion_fields: the EFT has no field {!r} (its fields: {})".format(
                        given, ", ".join(by_name)
                    )
                )
            field = by_name[given]
        elif isinstance(given, Field):
            if given not in eft.fields:
                raise ValueError("spurion_fields: {} is not a field of the EFT".format(given))
            field = given
        else:
            raise TypeError(
                "spurion_fields are Fields or field names, not {!r}".format(given)
            )
        field = field.conjugate if field.is_conjugate else field
        lorentz = field.lorentz
        if lorentz is None or not lorentz.is_spinor or lorentz.chirality not in (
            Chirality.L, Chirality.R
        ):
            raise ValueError(
                "spurion_fields: {} is not a chiral fermion (an L or R spinor): "
                "only chiral fermions carry a spurion".format(field)
            )
        if field not in out:
            out.append(field)
    return out


def spurion_basis(eft, max_dimension, spurion_fields=None, **options) -> ExplicitBasis:
    """@private `counterterm_basis` with `spurions=True` (its name before)."""
    return counterterm_basis(eft, max_dimension, spurion_fields, spurions=True, **options)


def _merge_entries(kind, merged, entries, key):
    """Add `entries` to `merged` ({key: entry}); an entry with the key of
    an existing one must equal it."""
    for entry in entries:
        name = key(entry)
        if name in merged and merged[name] != entry:
            raise ValueError("%s %s differs between the model and the counterterms" % (kind, name))
        merged.setdefault(name, entry)


def add_counterterms(doc, counterterms, prefix="ct") -> dict:
    """A copy of the document `doc` (with a theory section) with the BMHV
    counterterms of the document `counterterms` (of a `counterterm_basis`
    or a spurion basis of the same model) added: their formal gauge fields, representations,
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


def identity_limit(spurion, counterterms) -> dict[tuple, dict[tuple, sp.Expr]]:
    r"""The identity limit $\Omega = 1$ of a spurion basis (`counterterm_basis`
    with `spurions=True`) in terms of the $\Omega = 1$ counterterm basis of the
    same EFT, both modulo IBP (`ibp=True`) and with the same options.

    At $\Omega = 1$ each spurion gauge field is the $\Omega = 1$ gauge field of
    its factor (`W_Q -> W`, `B_Q -> B`; covariant jets in both bases, so the
    identification is exact): the structures of a spurion content are renamed
    into those of its $\Omega = 1$ content and reduced there (IBP, Bianchi,
    statistics). Operators are keys (field content, number of derivatives,
    flavor shapes, representative $(a, b)$), as in the `ContentReduction` of
    the content (`ContentOperators`); hermitian combinations (`to_document`)
    are not mapped.

    Returns {spurion operator: {$\Omega = 1$ operator: coefficient}} (zero
    images give empty dicts), so that coefficients $c_j$ computed at
    $\Omega \neq 1$ give the $\Omega = 1$ coefficients
    $c_k = \sum_j c_j M_{jk}$. Abelian spurion fields with several non-zero
    charges are not supported.
    """
    from basisgen.eft import FieldContent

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
        target_operator = FieldContent([renamed.get(field, field) for field in source.fields])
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


__all__ = [
    "counterterm_basis", "add_counterterms", "identity_limit",
    "default_spurion_fields", "gauged_factors", "formal_gauge_fields", "spurion_gauge_fields",
]
