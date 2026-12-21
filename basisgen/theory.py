r"""Theories: a Lagrangian on top of an operator document (experimental).

A basis says which operators exist; a theory says which of them enter a
Lagrangian and with which coefficients. It is stored in the document as

    doc["theory"] = {
        "masses": {field: parameter},
        "parameters": [{"name": str, "real": bool, "indices": int,
                        "wilson_coefficient": bool (optional)}],
        "terms": [{"operator": operator id, "coefficient": expression,
                   "flavor": "diagonal" (optional),
                   "factor": exact number (optional)}],
        "majorana": [field],      # optional
        "base_fields": [field],   # optional
    }

- `masses`: the mass parameters of the massive fields (the others are
  massless). Writers use them for the particle classes.
- `parameters`: the couplings and masses. `indices` is the number of
  flavor indices; such a parameter must be the whole coefficient of its
  terms, and takes the flavor indices of the operator's coefficient.
  `wilson_coefficient`: the parameter is a Wilson coefficient: every
  operator coefficient of an EFT (`free_theory`, `named_theory`), and the
  couplings of the operators above dimension four of a UV model
  (`canonical_theory`); not the masses nor the renormalizable couplings.
- `majorana`: the chiral fields that are Majorana fermions (their mass terms
  $-\frac{1}{2} M\, (N^T C N + \text{h.c.})$).
- `base_fields`: the fields of a base model the theory is written on (the
  SM's, an EFT package's light fields), whose own operators the base
  writes.
- `terms`: the operators in the Lagrangian. `expression` is text in the
  parameters (`-MS**2`, `-1/4`, `lam1`), read with a restricted grammar
  (`parse_coefficient`: integers, parameters, `I`, `+ - * /`, integer
  powers), never evaluated as Python. An operator whose hermiticity role is
  "pair" enters with its hermitian conjugate. The coefficient of an operator
  with flavor indices is either a parameter with as many indices, or
  (`"flavor": "diagonal"`, two indices) an expression times the Kronecker delta
  of its indices, as in the kinetic and mass terms of fields with flavors.
  `factor` (an exact number, default 1): an operator $O$ with coefficient $c$
  enters as $f\, c\, O$, $f$ the factor, so that the coefficient keeps its
  meaning (`free_theory(..., canonical=True)`: a coefficient 1 is the canonical
  kinetic term).

`canonical_theory` gives the general theory of a renormalizable basis
(canonical kinetic and mass terms, free couplings otherwise) and
`free_theory` one free coefficient per operator (MatchmakerEFT EFTs).
`rename_parameter`, `set_to_zero` and `drop_operators` (with
`baryon_violating_operators`) edit a theory.

A script uses the methods of `basisgen.Document` (`canonical_theory`,
`free_theory`, `edit`), which give the document with its theory; the
functions here give the theory alone, and have more options.
"""

from __future__ import annotations

import ast
import keyword
import numbers
import re
from fractions import Fraction

from basisgen.optional_sympy_import import sp
from basisgen.radicals import exact_number
from basisgen.serialization import exact, parse_exact


# Which operators can enter a Lagrangian


def hermiticity_role(op):
    """'self' (hermitian, no h.c.), 'pair' (with h.c.), 'skip' (the h.c. of
    a kept operator) or None (not analysed)."""
    hermiticity = op.get("hermiticity")
    if hermiticity is None:
        return None
    if hermiticity["kind"] == "self":
        if hermiticity.get("sign", 1) != 1:
            raise ValueError("anti-hermitian operator: multiply it by I")
        return "self"
    return "pair" if hermiticity.get("keep", True) else "skip"


def is_real_coefficient(op, role):
    """Whether the coefficient of `op` (with hermiticity role `role`) is
    real: a hermitian operator whose coefficient the document marks real
    (no flavor indices, or a flavor map that is the identity)."""
    if role != "self":
        return False
    reality = op["coefficient"].get("reality")
    return reality == "real" or (reality is None and not op["coefficient"]["indices"])


def is_theta_term(cls, op, fields):
    """F F~ at d = 4: a total derivative with no perturbative effect."""
    return (
        parse_exact(cls["dimension"]) == 4
        and all(fields[item["field"]]["lorentz"] == "field_strength" for item in cls["content"])
        and all(term["monomial"]["epsilons"] for term in op["terms"])
    )


def lagrangian_operators(doc, allow_unanalysed=False) -> list[tuple[dict, dict, str]]:
    r"""[(class, operator, role)] of the operators that can enter a
    Lagrangian: the h.c. partners and the $\theta$ terms are left out."""
    fields = {field["name"]: field for field in doc["model"]["fields"]}
    out = []
    for cls in doc["classes"]:
        for op in cls["operators"]:
            if is_theta_term(cls, op, fields):
                continue
            role = hermiticity_role(op)
            if role is None:
                if not allow_unanalysed:
                    raise ValueError(
                        "hermiticity not analysed (%s): use a document with hermitian "
                        "operators (the default of the bases, modulo total derivatives "
                        "and statistics: not to_document(hermiticity=False))"
                        % op["coefficient"]["name"]
                    )
                role = "unanalysed"
            if role != "skip":
                out.append((cls, op, role))
    return out


def sanitized(name):
    """Alphanumeric version of a document coefficient name, with the
    conjugate fields written `c` (`Hlbare_1` -> `Hlcex1`): MatchmakerEFT
    takes a complex parameter whose name contains `bar` for a complex
    conjugate."""
    return re.sub(r"[^A-Za-z0-9]", "x", name.replace("bar", "c"))


def coefficient_names(operators, prefix) -> dict[str, str]:
    """{coefficient name: `prefix` + its `sanitized` name} of `operators`,
    one to one: when coefficients of different operators have one
    sanitized name (the conjugate `Hbar` of `H` and a field `Hc`), the
    first in the order of `operators` keeps it and the others get `v2`,
    `v3`, ... after it (a name no other operator has)."""
    names = list(dict.fromkeys(op["coefficient"]["name"] for op in operators))
    taken = {prefix + sanitized(name) for name in names}
    out, owners = {}, set()
    for name in names:
        candidate = base = prefix + sanitized(name)
        k = 1
        while candidate in owners:
            k += 1
            candidate = "{}v{}".format(base, k)
            if candidate in taken:
                candidate = base
        owners.add(candidate)
        taken.add(candidate)
        out[name] = candidate
    return out


# Parameter names


def check_parameter_name(name, what="parameter", doc=None) -> None:
    """Raise TypeError if `name` is not a string, ValueError if it cannot
    name a parameter of a theory (`what`: the parameter, for the message):
    it is an identifier (ASCII letters, digits and _, starting with a
    letter, as the document format has them), not a Python keyword and not
    `I`, the imaginary unit of the coefficient text. With `doc`, nor the
    name of one of its fields.

    These are the rules of the documents. The names that a target of an
    export cannot take are checked by its writer: `basisgen.feynrules.
    ModelWriter` refuses, when it writes the model, the names with _ (not
    Mathematica symbols) and those that FeynRules reserves (`E`, `Pi`,
    `Ga`, the gauge couplings of the model, ...)."""
    if not isinstance(name, str):
        raise TypeError("{}: the name of the parameter, a string, not {!r}".format(what, name))
    if not _SYMBOL.match(name):
        raise ValueError("{} {!r}: use letters, digits and _, starting with a letter".format(what, name))
    if keyword.iskeyword(name):
        raise ValueError("{} {!r} is a Python keyword".format(what, name))
    if name == "I":
        raise ValueError("{} 'I' is the imaginary unit of the coefficients: choose another "
                         "name".format(what))
    if doc is None:
        return
    for field in doc["model"]["fields"]:
        if name in (field["name"], field.get("display")):
            raise ValueError("{} {!r} is the name of a field".format(what, name))


def check_masses(doc, masses) -> dict[str, str]:
    """`masses` ({field name: mass parameter}) checked against `doc`: known
    fields, no gauge field, valid names (`check_parameter_name`), one
    mass parameter per field. Returns it as a dict."""
    masses = dict(masses or {})
    fields = {field["name"]: field for field in doc["model"]["fields"]}
    unknown = set(masses) - set(fields)
    if unknown:
        raise ValueError("masses of unknown fields %s" % sorted(unknown))
    for name, mass in masses.items():
        if fields[name]["lorentz"] in ("field_strength", "gauge_field"):
            raise ValueError("gauge field %s is massless" % name)
        check_parameter_name(mass, "the mass parameter of %s" % name, doc)
    owners = {}
    for name, mass in masses.items():
        owners.setdefault(mass, []).append(name)
    shared = {mass: names for mass, names in owners.items() if len(names) > 1}
    if shared:
        raise ValueError("one mass parameter for several fields: {} (give each field its own; "
                         "the flavors of a field share its mass)".format("; ".join(
                             "{} of {}".format(mass, ", ".join(names)) for mass, names in shared.items())))
    return masses


def _check_distinct(parameters):
    """Raise ValueError if two parameters have one name (a mass named as a
    generated coupling)."""
    seen = set()
    repeated = []
    for parameter in parameters:
        if parameter["name"] in seen:
            repeated.append(parameter["name"])
        seen.add(parameter["name"])
    if repeated:
        raise ValueError("parameter names used twice: {} (a mass parameter with the name of a "
                         "coupling?)".format(", ".join(sorted(set(repeated)))))


# Theories


def free_theory(doc, prefix="alpha", allow_unanalysed=False, masses=None, majorana=(),
                base_fields=(), canonical=False) -> dict:
    r"""Every operator with its own free coefficient `prefix + name`, flavor
    indices included (a MatchmakerEFT EFT), declared a Wilson coefficient.
    `masses` ({field: parameter}) only gives the particle classes their
    masses: the mass operators keep their free coefficients. `majorana`,
    `base_fields`: recorded in the theory (see the module docstring).

    `canonical`: the kinetic and mass operators (quadratic in one field,
    $d \le 4$: those `canonical_theory` recognizes) carry the canonical factor
    (the term's "factor"), so that a coefficient 1 is the canonical kinetic
    term and a mass coefficient is the mass parameter: $-\frac{1}{4} F F$,
    $\lvert D X\rvert^2$ and $\frac{1}{2} (D X)^2$,
    $\bar\psi\, i \gamma^\mu D_\mu \psi$ ($-1$ when BasisGen's operator is
    minus it), $-X^\dagger X$ and $-\frac{1}{2} X^2$ (coefficient $M^2$),
    $-\bar\psi \psi$ (coefficient $m$: the Dirac mass "pair",
    $c\, \bar\psi P \psi + \text{h.c.}$, with $c = m$ real),
    $-\frac{1}{2} N^T C N$ for a Majorana field (coefficient $M$), and the
    vectors' as in `canonical_theory`. The coefficients stay free (with the
    operator's flavor indices: canonical is a coefficient $\delta_{ij}$)."""
    masses = check_masses(doc, masses)
    parameters = [dict(name=mass, real=True, indices=0) for mass in masses.values()]
    terms = []
    fields = {field["name"]: field for field in doc["model"]["fields"]}
    operators = lagrangian_operators(doc, allow_unanalysed)
    names = coefficient_names([op for _, op, _ in operators], prefix)
    for cls, op, role in operators:
        name = names[op["coefficient"]["name"]]
        n = len(op["coefficient"]["indices"])
        parameters.append(dict(
            name=name, real=is_real_coefficient(op, role), indices=n, wilson_coefficient=True
        ))
        term = dict(operator=op["id"], coefficient=name)
        factor = _canonical_factor(cls, op, fields, frozenset(majorana)) if canonical else None
        if factor is not None and factor != 1:
            term["factor"] = exact(factor)
        terms.append(term)
    _check_distinct(parameters)
    return dict(masses=masses, parameters=parameters, terms=terms,
                majorana=sorted(majorana), base_fields=sorted(base_fields))


def named_theory(doc, names, prefix="alpha", allow_unanalysed=False, masses=None) -> dict:
    """`free_theory` with chosen names: `names` maps a free coefficient's
    name (`prefix + operator name`) to its new name. Every key must be a
    free coefficient, every new name a new identifier, distinct from the
    others and from the masses."""
    theory = free_theory(doc, prefix, allow_unanalysed, masses)
    existing = {p["name"] for p in theory["parameters"]}
    unknown = sorted(set(names) - existing)
    if unknown:
        raise ValueError("no coefficient %s" % ", ".join(unknown))
    final = [names.get(p["name"], p["name"]) for p in theory["parameters"]]
    repeated = sorted({n for n in final if final.count(n) > 1})
    if repeated:
        raise ValueError("coefficient names used twice: %s" % ", ".join(repeated))
    for old, new in names.items():
        if new != old:
            check_parameter_name(new, "coefficient name", doc)
    for parameter in theory["parameters"]:
        parameter["name"] = names.get(parameter["name"], parameter["name"])
    for term in theory["terms"]:
        term["coefficient"] = names.get(term["coefficient"], term["coefficient"])
    return theory


def _single_term(op):
    if len(op["terms"]) != 1 or parse_exact(op["terms"][0]["factor"]) != 1:
        return None
    return op["terms"][0]["monomial"]


def _content(cls):
    return sorted((item["field"], item["conjugate"], item["multiplicity"]) for item in cls["content"])


def _unexpected(op, what):
    return ValueError("unexpected {} operator {}".format(what, op["coefficient"]["name"]))


def _scalar_kinetic(op):
    """The operator is D_mu X D^mu Y."""
    monomial = _single_term(op)
    derivatives = [slot.get("derivatives", []) for slot in monomial["slots"]] if monomial else []
    if not (len(derivatives) == 2 and len(derivatives[0]) == 1 and derivatives[0] == derivatives[1]):
        raise _unexpected(op, "kinetic")


def _vector_kinetic_form(op):
    """'divergence' if the operator is D.X D.Y, 'metric' if it is
    D_nu X_mu D^nu Y^mu."""
    monomial = _single_term(op)
    slots = monomial["slots"] if monomial else []
    if len(slots) == 2 and all(len(slot.get("derivatives", [])) == 1 for slot in slots):
        first, second = slots
        if all(slot["derivatives"] == slot["indices"] for slot in slots):
            return "divergence"
        if first["indices"] == second["indices"] and first["derivatives"] == second["derivatives"]:
            return "metric"
    raise _unexpected(op, "kinetic")


def _fermion_kinetic_value(op):
    """The coefficient of a kinetic operator of a fermion in psibar i
    Dslash psi: 1 if the operator is psibar i Dslash P psi modulo IBP, -1
    if it is minus that (BasisGen writes it as i/2 (D psibar) gamma P psi -
    i/2 psibar gamma P D psi). In BMHV, the evanescent part of a Dirac
    field's is a 'pair', O = psibar P_X gamma P_X D psi with O^dagger =
    -O|_(X -> -X) modulo IBP: its coefficient is i (c O + h.c.), or -i."""
    if (op.get("hermiticity") or {}).get("kind") == "pair":
        if len(op["terms"]) != 1:
            raise _unexpected(op, "kinetic")
        (term,) = op["terms"]
        (bilinear,) = term["monomial"]["bilinears"]
        if (
            bilinear["kind"] != "bar" or len(bilinear["gamma"]) != 1
            or bilinear.get("other_projector") != bilinear["projector"]
        ):
            raise _unexpected(op, "kinetic")
        derivative_on_bar = bool(term["monomial"]["slots"][bilinear["left"]].get("derivatives"))
        factor = parse_exact(term["factor"]) * (-1 if derivative_on_bar else 1)
        if factor not in (1, -1):
            raise _unexpected(op, "kinetic")
        return "I" if factor == 1 else "-I"
    return "-1" if _fermion_kinetic_sign(op) < 0 else "1"


def _fermion_kinetic_sign(op):
    signs = set()
    for term in op["terms"]:
        monomial = term["monomial"]
        (bilinear,) = monomial["bilinears"]
        if bilinear["kind"] != "bar" or len(bilinear["gamma"]) != 1:
            raise _unexpected(op, "kinetic")
        derivative_on_bar = bool(monomial["slots"][bilinear["left"]].get("derivatives"))
        factor = parse_exact(term["factor"]) * (-1 if derivative_on_bar else 1)
        if factor not in (sp.I / 2, -sp.I / 2):
            raise _unexpected(op, "kinetic")
        signs.add(1 if factor == sp.I / 2 else -1)
    if len(op["terms"]) != 2 or len(signs) != 1:
        raise _unexpected(op, "kinetic")
    return signs.pop()


def _is_dirac_mass(op):
    """The operator is psibar P_X psi entering with its h.c. (a 'pair':
    psibar psi for a real coefficient, the gamma5 mass for an imaginary
    one), or psibar psi itself (and not I psibar gamma5 psi)."""
    projectors = []
    for term in op["terms"]:
        (bilinear,) = term["monomial"]["bilinears"]
        if bilinear["kind"] != "bar" or bilinear["gamma"]:
            raise _unexpected(op, "mass")
        projectors.append((bilinear["projector"], parse_exact(term["factor"])))
    if (op.get("hermiticity") or {}).get("kind") == "pair":
        return len(projectors) == 1 and projectors[0][1] == 1
    return sorted(projectors) == [("L", 1), ("R", 1)]


def _canonical_value(cls, op, fields, masses, complete=False, majorana=frozenset(), base_fields=frozenset()):
    """The canonical coefficient of a quadratic operator of dimension
    <= 4 (SymPy text), "" for one left out (mass terms of massless
    fields, tadpoles, mixing, Majorana and gamma5 masses), or None for the
    other operators (interactions, which get free couplings). `complete`:
    tadpoles, mixing (mass and kinetic), Majorana and gamma5 masses, and
    the mass terms of fields given no mass, are not left out but get free
    couplings (None) too, but those of `base_fields` (a base's own, which
    the base writes)."""
    content = _content(cls)
    if sum(item[2] for item in content) > 2 or parse_exact(cls["dimension"]) > 4:
        return None
    names = {item[0] for item in content}
    if len(names) != 1 or sum(item[2] for item in content) != 2:
        # tadpoles (removed by a shift of the field) and mixing (the
        # fields are taken in their mass basis)
        return None if complete else ""
    (name,) = names
    field = fields[name]
    lorentz, n = field["lorentz"], cls["n_derivatives"]
    mass = masses.get(name)
    if lorentz == "gauge_field":
        # the quadratic counterterms of a formal gauge field (W_mu^2, W_mu^2 D^2): free couplings
        return None
    if lorentz == "field_strength":
        monomial = _single_term(op)
        if monomial is None or monomial["epsilons"]:
            raise _unexpected(op, "kinetic")
        first, second = (slot["indices"] for slot in monomial["slots"])
        if sorted(first) != sorted(second):
            raise _unexpected(op, "kinetic")
        return "-1/4"
    if lorentz in ("scalar", "vector"):
        real = bool(field.get("self_conjugate"))
        if content != ([(name, False, 2)] if real else [(name, False, 1), (name, True, 1)]):
            # X^2 of a complex neutral field (a mass term mixing X and X*): in the general theory, a free coupling
            return None if complete and name not in base_fields else ""
        half = "1/2*" if real else ""
        # mostly-minus metric: -M^2 |X|^2 for scalars, +M^2 |V_mu|^2 for vectors
        sign = "-" if lorentz == "scalar" else ""
        if n == 0:
            if _single_term(op) is None:
                raise _unexpected(op, "mass")
            if mass:
                return "{}{}{}**2".format(sign, half, mass)
            return None if complete and name not in base_fields else ""   # a field given no mass: a free mass coupling
        if lorentz == "scalar":
            _scalar_kinetic(op)
            return half.rstrip("*") or "1"
        # -1/4 V_mu nu V^mu nu = -1/2 D_nu V_mu D^nu V^mu + 1/2 D.V D.V,
        # modulo total derivatives and commutators [D, D] ~ F (which shift
        # the free couplings of V V F)
        sign = "" if _vector_kinetic_form(op) == "divergence" else "-"
        return sign + (half.rstrip("*") or "1")
    if content != [(name, False, 1), (name, True, 1)]:
        # Majorana masses: -(1/2) M (N^T C N + h.c.) for a Majorana field (the h.c. is the operator's pair)
        if name in majorana and n == 0 and mass:
            return "-1/2*{}".format(mass)
        return None if complete else ""
    if n == 1:
        return _fermion_kinetic_value(op)
    if lorentz != "spinor_Dirac":
        raise _unexpected(op, "mass")
    if _is_dirac_mass(op):
        if mass:
            return "-{}".format(mass)
        return None if complete and name not in base_fields else ""   # a field given no mass: a free mass coupling
    return None if complete else ""  # I psibar gamma5 psi


def canonical_theory(doc, masses=None, prefix="lam", renormalizable=True, complete=False, majorana=(),
                     base_fields=()) -> dict:
    r"""The general theory of a basis: canonical kinetic terms
    ($-\frac{1}{4} F F$, $\lvert D X\rvert^2$ and $\frac{1}{2} (D X)^2$ for
    complex and real scalars, $\bar\psi\, i \gamma^\mu D_\mu \psi$,
    $-\frac{1}{2} \lvert V_{\mu\nu}\rvert^2$ and
    $-\frac{1}{4} V_{\mu\nu} V^{\mu\nu}$ for complex and real vectors, with
    $V_{\mu\nu} = D_\mu V_\nu - D_\nu V_\mu$), mass terms
    $-M^2 \lvert X\rvert^2$, $-\frac{1}{2} M^2 X^2$, $-M \bar\psi \psi$,
    $M^2 \lvert V\rvert^2$ and $\frac{1}{2} M^2 V^2$ for the fields in `masses`
    ({field: mass parameter}; flavors share it), and a free coupling
    `prefix + name` for every other operator, with the operator's flavor
    indices. (The vector kinetic terms are written modulo commutators
    $[D, D] \sim F$: the couplings of $V V F$ are free anyway.)

    The couplings of the operators above dimension four are declared Wilson
    coefficients; `majorana` and `base_fields` are recorded in the theory.

    The fields are taken in their mass basis and the $\gamma_5$ masses rotated
    away: tadpoles of real scalars, quadratic terms mixing two fields, Majorana
    masses and $i \bar\psi \gamma_5 \psi$ are left out, and so are the mass
    terms of the fields not in `masses`. With `complete`, they are not: each
    gets a free coupling, as every other operator (the general theory, closed
    under renormalization: one loop generates them). So a light field with
    flavors given no mass gets a general mass matrix (its mass operator's
    coupling, with the operator's flavor indices); one given a mass keeps the
    universal diagonal mass (its mass basis, as for a heavy field in matching),
    which one loop does not keep diagonal. `base_fields`: the fields of a base
    the model is written on (the SM's, an EFT package's light fields), whose
    mass terms the base writes. `majorana`: chiral fields (gauge singlets) that
    are Majorana fermions, whose mass $M$ in `masses` is
    $-\frac{1}{2} M\, (N^T C N + \text{h.c.})$. The kinetic and mass terms of a
    field with flavors are diagonal ("flavor": "diagonal"). With
    `renormalizable`, the basis must stop at $d = 4$; otherwise the operators
    above it get free couplings too."""
    masses = check_masses(doc, masses)
    fields = {field["name"]: field for field in doc["model"]["fields"]}
    majorana = frozenset(majorana)
    for name in majorana:
        field = fields.get(name)
        if field is None or field["lorentz"] not in ("spinor_L", "spinor_R"):
            raise ValueError("Majorana field %s: a chiral field of the document" % name)
        if field["gauge"] or any(parse_exact(q) for q in field.get("charges", {}).values()):
            raise ValueError("Majorana field %s carries a gauge charge" % name)
    for name in masses:
        if fields[name]["lorentz"] in ("spinor_L", "spinor_R") and name not in majorana:
            raise ValueError("chiral field %s cannot have a Dirac mass" % name)
        if fields[name]["lorentz"] == "field_strength":
            raise ValueError("gauge field %s is massless" % name)
    parameters = [dict(name=mass, real=True, indices=0) for mass in masses.values()]
    terms = []
    operators = lagrangian_operators(doc)
    names = coefficient_names([op for _, op, _ in operators], prefix)
    for cls, op, role in operators:
        if renormalizable and parse_exact(cls["dimension"]) > 4:
            raise ValueError("canonical_theory is for renormalizable bases (d <= 4)")
        value = _canonical_value(cls, op, fields, masses, complete, majorana, frozenset(base_fields))
        if value == "":
            continue
        n = len(op["coefficient"]["indices"])
        term = dict(operator=op["id"])
        if value is None:
            value = names[op["coefficient"]["name"]]
            parameters.append(dict(
                name=value, real=is_real_coefficient(op, role), indices=n,
                wilson_coefficient=bool(parse_exact(cls["dimension"]) > 4),
            ))
        elif n:
            if n != 2:
                raise ValueError("canonical operator %s with %d flavor indices"
                                 % (op["coefficient"]["name"], n))
            term["flavor"] = "diagonal"
        elif complete and n == 0 and role == "pair" and _gamma5_mass_free(cls, op, fields, masses):
            # c psibar P psi + h.c. with c = -M + I lam: the Dirac mass and
            # the gamma5 mass -lam I psibar gamma5 psi
            extra = names[op["coefficient"]["name"]]
            parameters.append(dict(name=extra, real=True, indices=0, wilson_coefficient=False))
            value = "{} + I*{}".format(value, extra)
        term["coefficient"] = value
        terms.append(term)
    _check_distinct(parameters)
    return dict(masses=masses, parameters=parameters, terms=terms,
                majorana=sorted(majorana), base_fields=sorted(base_fields))


def _canonical_factor(cls, op, fields, majorana):
    """The number a kinetic or mass operator is written with in the
    canonical Lagrangian, its coefficient set to 1 (the mass parameter
    M^2, M or m): `_canonical_value` with a unit mass; None for the other
    operators."""
    content = _content(cls)
    if len({item[0] for item in content}) != 1:
        return None
    unit = sp.Symbol("_unit_mass")
    value = _canonical_value(cls, op, fields, {content[0][0]: str(unit)}, majorana=majorana)
    if not value:
        return None
    return parse_coefficient(value, {str(unit): unit}).subs(unit, 1)


def _gamma5_mass_free(cls, op, fields, masses):
    """The operator is the Dirac mass psibar P psi (+ h.c.) of a field with
    a mass: its imaginary part, the gamma5 mass, gets a free coupling in
    the complete theory (only without flavors: with flavors the mass is
    diagonal and real, the gamma5 masses rotated away)."""
    content = _content(cls)
    if len(content) != 2 or cls["n_derivatives"] or parse_exact(cls["dimension"]) > 4:
        return False
    name = content[0][0]
    return (
        {item[0] for item in content} == {name}
        and fields[name]["lorentz"] == "spinor_Dirac"
        and name in masses and _is_dirac_mass(op)
    )


# Coefficient text

# the parameter names of the documents (`check_parameter_name`); also the
# pattern of the document format's identifiers
_SYMBOL = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")

_BINARY = {
    ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b,
    ast.Mult: lambda a, b: a * b, ast.Div: lambda a, b: a / b,
}


def parse_coefficient(text, symbols=None) -> sp.Expr:
    """The SymPy expression of the coefficient text `text` (a theory
    term's "coefficient"), read with a restricted grammar, never
    evaluated as Python: integers, names (`symbols` {name: Symbol}, the
    others as new symbols; `I` is the imaginary unit unless a symbol),
    `+ - * /`, `**` with an integer exponent, unary signs and
    parentheses. Anything else: ValueError."""
    symbols = symbols or {}
    if not isinstance(text, str):
        raise ValueError("coefficient %r: not a string" % (text,))
    try:
        tree = ast.parse(text.strip(), mode="eval")
    except SyntaxError:
        raise ValueError("coefficient %r: not an expression in the parameters" % text) from None

    def integer(node):
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value = integer(node.operand)
            return None if value is None else (-value if isinstance(node.op, ast.USub) else value)
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return node.value
        return None

    def build(node):
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return sp.Integer(node.value)
        if isinstance(node, ast.Name):
            if node.id in symbols:
                return symbols[node.id]
            return sp.I if node.id == "I" else sp.Symbol(node.id)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            operand = build(node.operand)
            return -operand if isinstance(node.op, ast.USub) else operand
        if isinstance(node, ast.BinOp) and type(node.op) in _BINARY:
            left, right = build(node.left), build(node.right)
            if isinstance(node.op, ast.Div) and right == 0:
                raise ValueError("coefficient %r: division by zero" % text)
            return _BINARY[type(node.op)](left, right)
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            exponent = integer(node.right)
            if exponent is None or abs(exponent) > 64:
                raise ValueError("coefficient %r: only small integer powers" % text)
            return build(node.left) ** exponent
        raise ValueError("coefficient %r: only numbers, parameters, + - * / and integer powers"
                         % text)

    return build(tree.body)


# Editing a theory


def _parameter_symbols(theory):
    return {p["name"]: sp.Symbol(p["name"]) for p in theory["parameters"]}


def _parsed_terms(theory):
    """[(term, its coefficient's expression)] of a theory."""
    symbols = _parameter_symbols(theory)
    return [(term, parse_coefficient(term["coefficient"], symbols)) for term in theory["terms"]]


def _substitute(parsed, values):
    """`parsed` ([(term, expression)], `_parsed_terms`) with the symbols of
    `values` ({Symbol: SymPy expression}) replaced, all at once, in the
    coefficients (only the coefficients that contain one are rewritten);
    the terms whose coefficient vanishes are left out."""
    out = []
    replaced = set(values)
    for term, expr in parsed:
        if expr.free_symbols & replaced:
            expr = expr.xreplace(values)
            if expr == 0:
                continue
            term = dict(term, coefficient=str(expr))
        out.append((term, expr))
    return out


def _prune(theory, parsed=None):
    """`theory` without the parameters no term uses (masses are kept)."""
    used = set(theory.get("masses", {}).values())
    for _, expr in parsed if parsed is not None else _parsed_terms(theory):
        used |= {str(s) for s in expr.free_symbols}
    return dict(theory, parameters=[p for p in theory["parameters"] if p["name"] in used])


def _renamed_declaration(doc, theory, old, new):
    """The parameters and masses of `theory` with `old` called `new`
    (checked), its terms as they are."""
    parameters = {p["name"]: p for p in theory["parameters"]}
    if old not in parameters:
        raise ValueError("no parameter %s" % old)
    check_parameter_name(new, "parameter name", doc)
    if new in parameters:
        raise ValueError("there is already a parameter %s" % new)
    if not parameters[old]["real"] and "bar" in new:
        raise ValueError("complex parameter %s: MatchmakerEFT takes names with bar for "
                         "complex conjugates" % new)
    return dict(
        theory,
        parameters=[dict(p, name=new) if p["name"] == old else p for p in theory["parameters"]],
        masses={field: new if mass == old else mass for field, mass in theory["masses"].items()},
    )


def _with_terms(theory, parsed):
    return dict(theory, terms=[term for term, _ in parsed])


def rename_parameter(doc, old, new) -> dict:
    """The theory of `doc` with the parameter `old` called `new` (in the
    coefficients and the masses)."""
    theory = doc["theory"]
    if new == old and old in {p["name"] for p in theory["parameters"]}:
        return theory
    renamed = _renamed_declaration(doc, theory, old, new)
    parsed = _substitute(_parsed_terms(theory), {sp.Symbol(old): sp.Symbol(new)})
    return _with_terms(renamed, parsed)


def _zeroed(theory, names, parsed):
    """(theory, parsed terms) with the parameters `names` set to 0 (see
    `set_to_zero`)."""
    parsed = _substitute(parsed, {sp.Symbol(name): sp.S.Zero for name in names})
    zeroed = dict(
        theory,
        terms=[term for term, _ in parsed],
        masses={field: mass for field, mass in theory["masses"].items() if mass not in names},
        parameters=[p for p in theory["parameters"] if p["name"] not in names],
    )
    return _prune(zeroed, parsed), parsed


def set_to_zero(doc, name) -> dict:
    """The theory of `doc` with the parameter `name` set to 0: the terms
    whose coefficient vanishes are left out, and so are the parameters no
    longer used. A mass parameter set to 0 makes its fields massless."""
    theory = doc["theory"]
    if name not in {p["name"] for p in theory["parameters"]}:
        raise ValueError("no parameter %s" % name)
    return _zeroed(theory, {name}, _parsed_terms(theory))[0]


def drop_operators(doc, operator_ids) -> dict:
    """The theory of `doc` without the terms of the operators
    `operator_ids`, and without the parameters no longer used."""
    ids = set(operator_ids)
    theory = doc["theory"]
    return _prune(dict(theory, terms=[t for t in theory["terms"] if t["operator"] not in ids]))


def edited_theory(doc, names=None, zero=None, baryon=None) -> dict:
    """The theory of `doc` edited, in this order: without the terms that
    violate baryon number (`baryon`: {field name: baryon number}, see
    `baryon_violating_operators`), with the parameters `zero` set to 0
    (`set_to_zero`) and with the parameters renamed (`names`: {parameter:
    new name}, `rename_parameter`, one after the other). The parameters
    are those of the theory of `doc`; one that an earlier step removes is
    skipped. The coefficients are read once."""
    names, zero = edit_arguments(names, zero)
    declared = {p["name"] for p in doc["theory"]["parameters"]}
    unknown = (set(zero) | set(names)) - declared
    if unknown:
        raise ValueError("unknown parameters {}".format(", ".join(sorted(unknown))))
    theory = doc["theory"]

    def current():
        return {p["name"] for p in theory["parameters"]}

    if baryon:
        edited = dict(doc, theory=theory)
        theory = drop_operators(edited, baryon_violating_operators(edited, baryon))
    parsed = _parsed_terms(theory)
    zero = [name for name in dict.fromkeys(zero) if name in current()]
    if zero:
        theory, parsed = _zeroed(theory, set(zero), parsed)
    renames = {}  # {name before the renames: its name after them}
    for old, new in names.items():
        new = str(new).strip()
        if old in current() and new and new != old:
            theory = _renamed_declaration(doc, theory, old, new)
            origin = next((first for first, last in renames.items() if last == old), old)
            renames[origin] = new
    if renames:
        parsed = _substitute(parsed, {
            sp.Symbol(old): sp.Symbol(new) for old, new in renames.items() if old != new
        })
        theory = _with_terms(theory, parsed)
    return theory


def edit_arguments(names, zero) -> tuple[dict, list]:
    """(names, zero) of an edit: `names` a dict {parameter: new name} (or
    None), `zero` a list of parameters, or one parameter (a string), or
    None. Other types: TypeError."""
    if names is None:
        names = {}
    if not isinstance(names, dict):
        raise TypeError("names: a dict {parameter: new name}, not %r" % (names,))
    if zero is None:
        zero = []
    elif isinstance(zero, str):
        zero = [zero]
    elif isinstance(zero, (list, tuple, set, frozenset)):
        zero = list(zero)
    else:
        raise TypeError("zero: a list of parameter names, or one name, not %r" % (zero,))
    for name in list(names) + zero:
        if not isinstance(name, str):
            raise TypeError("parameter names are strings, not %r" % (name,))
    return dict(names), zero


def baryon_number(value) -> sp.Rational:
    """A baryon number as an exact number: an int, a Fraction, a float
    (identified as the charges of the fields are: 0.333... is 1/3) or
    exact text ("1/3")."""
    if isinstance(value, str):
        number = parse_exact(value)
    elif isinstance(value, numbers.Real) and not isinstance(value, bool):
        number = exact_number(value)
    else:
        raise TypeError("a baryon number is a number or text like '1/3', not %r" % (value,))
    if not number.is_Rational:
        raise ValueError("baryon number %r: not a rational number" % (value,))
    return number


def baryon_violating_operators(doc, baryon_numbers) -> list[str]:
    """The ids of the operators of the theory of `doc` whose field content
    has non-zero baryon number. `baryon_numbers`: {field name: number}
    (exact text or Fraction; missing fields have 0); conjugate fields have
    the opposite number."""
    numbers = {name: baryon_number(value) for name, value in baryon_numbers.items()}
    unknown = set(numbers) - {field["name"] for field in doc["model"]["fields"]}
    if unknown:
        raise ValueError("baryon numbers of unknown fields %s" % sorted(unknown))
    in_theory = {term["operator"] for term in doc["theory"]["terms"]}
    out = []
    for cls in doc["classes"]:
        total = sum(
            numbers.get(item["field"], 0) * item["multiplicity"] * (-1 if item["conjugate"] else 1)
            for item in cls["content"]
        )
        if total != 0:
            out += [op["id"] for op in cls["operators"] if op["id"] in in_theory]
    return out


def baryon_number_assignment(doc, known):
    """Baryon numbers {field: Fraction} for the fields of `doc` not in
    `known` ({field: number}) such that every term of the theory conserves
    baryon number, or None if there are none (the theory violates B). Free
    numbers (fields whose B no term fixes) are set to 0."""
    names = [field["name"] for field in doc["model"]["fields"]]
    fixed = {name: baryon_number(value) for name, value in known.items()}
    unknown = {name: sp.Symbol("B_" + name) for name in names if name not in fixed}
    in_theory = {term["operator"] for term in doc["theory"]["terms"]}
    equations = []
    for cls in doc["classes"]:
        if not any(op["id"] in in_theory for op in cls["operators"]):
            continue
        equations.append(sum(
            fixed.get(item["field"], unknown.get(item["field"], 0))
            * item["multiplicity"] * (-1 if item["conjugate"] else 1)
            for item in cls["content"]
        ))
    equations = [e for e in equations if e != 0]
    if not equations:
        return {name: Fraction(0) for name in unknown}
    solutions = sp.linsolve(equations, list(unknown.values()))
    if not solutions:
        return None
    (solution,) = solutions
    free = {s: 0 for s in unknown.values()}
    return {
        name: Fraction(str(exact_number(value.subs(free))))
        for name, value in zip(unknown, solution)
    }


# Using a theory


class Theory:
    """A theory section with its document: lookups and coefficient text."""

    def __init__(self, doc, allow_unanalysed=False):
        if "theory" not in doc:
            raise ValueError("the document has no theory section")
        self.doc = doc
        self.data = doc["theory"]
        self.parameters = {p["name"]: p for p in self.data["parameters"]}
        self.masses = self.data.get("masses", {})
        self.majorana = frozenset(self.data.get("majorana", ()))
        self.base_fields = frozenset(self.data.get("base_fields", ()))
        operators = {
            op["id"]: (cls, op, role)
            for cls, op, role in lagrangian_operators(doc, allow_unanalysed)
        }
        self.terms = []  # (class, operator, role, coefficient text)
        self.diagonal = set()  # ids of the operators with "flavor": "diagonal"
        self.factors = {}  # operator id -> its "factor" (other than 1)
        for term in self.data["terms"]:
            if term["operator"] not in operators:
                raise ValueError("unknown operator %s" % term["operator"])
            self.terms.append(operators[term["operator"]] + (term["coefficient"],))
            if parse_exact(term.get("factor", "1")) != 1:
                self.factors[term["operator"]] = parse_exact(term["factor"])
            if term.get("flavor") == "diagonal":
                self.diagonal.add(term["operator"])
            elif term.get("flavor") is not None:
                raise ValueError("unknown flavor structure %r" % term["flavor"])
        self.symbols = {name: sp.Symbol(name) for name in self.parameters}
        for _, op, _, text in self.terms:
            self.expression(text, op)
            self._check_flavors(text, op)

    def _check_flavors(self, text, op):
        n = len(op["coefficient"]["indices"])
        name = op["coefficient"]["name"]
        parameter = self.bare_parameter(text)
        if op["id"] in self.diagonal:
            if n != 2:
                raise ValueError("diagonal coefficient of %s, which has %d flavor indices" % (name, n))
            if parameter and self.parameters[parameter]["indices"]:
                raise ValueError("diagonal coefficient of %s is a flavored parameter" % name)
        elif n and (parameter is None or self.parameters[parameter]["indices"] != n):
            raise ValueError(
                "the coefficient of %s (%d flavor indices) must be a parameter with as many "
                "indices, or diagonal" % (name, n)
            )

    def is_diagonal(self, op) -> bool:
        r"""The coefficient is an expression times $\delta_{ij}$ of the flavor
        indices."""
        return op["id"] in self.diagonal

    def factor(self, op) -> sp.Expr | int:
        """The number the operator is written with besides its coefficient
        (the term's "factor": `free_theory(..., canonical=True)`), 1 by
        default."""
        return self.factors.get(op["id"], 1)

    def bare_parameter(self, text, op=None) -> str | None:
        """The parameter that is the whole coefficient, or None (also for
        the diagonal coefficient of `op`)."""
        if op is not None and op["id"] in self.diagonal:
            return None
        return text if text in self.parameters else None

    def expression(self, text, op=None) -> sp.Expr:
        """The SymPy expression of a coefficient, checked."""
        expr = parse_coefficient(text, self.symbols)
        unknown = {str(s) for s in expr.free_symbols} - set(self.parameters)
        if unknown:
            raise ValueError("coefficient %s: undeclared parameters %s" % (text, sorted(unknown)))
        indexed = [s for s in expr.free_symbols if self.parameters[str(s)]["indices"]]
        if indexed and self.bare_parameter(text) is None:
            raise ValueError("flavored parameter %s must be the whole coefficient" % indexed[0])
        if op is not None and self.bare_parameter(text):
            n = self.parameters[text]["indices"]
            if n and n != len(op["coefficient"]["indices"]):
                raise ValueError("%s has %d flavor indices" % (text, n))
        return expr

    def is_complex(self, name) -> bool:
        return not self.parameters[name]["real"]

    def wilson_coefficients(self) -> set[str]:
        """The names of the parameters declared Wilson coefficients."""
        return {name for name, p in self.parameters.items() if p.get("wilson_coefficient")}

    def classes(self) -> list[tuple[dict, list[tuple[dict, str, str]]]]:
        """[(class, [(operator, role, coefficient text)])] in document order."""
        out, index = [], {}
        for cls, op, role, text in self.terms:
            key = id(cls)
            if key not in index:
                index[key] = len(out)
                out.append((cls, []))
            out[index[key]][1].append((op, role, text))
        return out


__all__ = [
    "Theory", "free_theory", "named_theory", "canonical_theory", "lagrangian_operators",
    "rename_parameter", "set_to_zero", "drop_operators", "baryon_violating_operators",
]
