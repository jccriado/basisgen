"""The BasisGen operator format: explicit bases as JSON documents.

A document is the intermediate representation between BasisGen and its
consumers (text/LaTeX printers, the FeynRules writer, matching tools). Its
layout and the meaning of every field are described in
`docs/operator_format/README.md`; `schema/operators.schema.json` is its
JSON Schema. In short, each operator is a linear combination of
*monomials*: slots (field occurrences) with Lorentz and gauge index labels,
spinor bilinears, Levi-Civita tensors and numerical gauge tensors from a
document-wide tensor table.

- `to_document(basis)` builds a document from an `ExplicitBasis`.
- `from_document(doc)` wraps a document (dict, JSON text or path) in a
  `Document`, which renders it and validates it (`check_semantics`).
- `render_monomial` is the text/LaTeX printer of monomials, also used by
  `printers.operator_expression`.
"""

import functools
from fractions import Fraction
import hashlib
import itertools
import json
import pathlib
import re
from collections import Counter

from basisgen.algebras import Series, SimpleAlgebra
from basisgen.clifford import PairingKind
from basisgen.coefficients import (
    DomainMatrix,
    converter,
    irrep_basis_labels,
    number_field,
    sparse_rows,
)
from basisgen.gauge_structures import slot_irrep_and_basis
from basisgen.invariant_tensors import (
    ADJOINT,
    ANTIFUNDAMENTAL,
    FUNDAMENTAL,
    factor_irreps,
    index_type,
    levi_civita,
    special_unitary,
    special_unitary_rank,
)
from basisgen.invariants import symmetry_text as invariant_symmetry_text
from basisgen.irrep_bases import IrrepBasis
from basisgen.lorentz import Chirality, LorentzKind
from basisgen.lorentz_structures import (
    EPSILON_KEY,
    bilinear_key,
    slot_axes,
)
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS, CoercionFailed
from basisgen.reality import (
    PSEUDOREAL,
    REAL,
    invariant_form,
    product_real_basis,
    real_basis,
    reality,
    weight_to_real,
)
from basisgen.statistics import Statistics

FORMAT = "basisgen.operators"
VERSION = "0.2.3"
SCHEMA_PATH = pathlib.Path(__file__).parent / "schema" / "operators.schema.json"

# ASCII Lorentz labels, in the order of printers.GREEK
LORENTZ_LABELS = [
    "mu", "nu", "rho", "sigma", "alpha", "beta", "lambda", "kappa", "tau",
    "omega", "xi", "zeta", "eta", "chi", "upsilon", "pi",
]
GREEK_OF_LABEL = dict(zip(LORENTZ_LABELS, "μνρσαβλκτωξζηχυπ"))


def lorentz_label(number):
    if number < len(LORENTZ_LABELS):
        return LORENTZ_LABELS[number]
    return "mu{}".format(number)


# Exact numbers


def _real_terms(value):
    """[(rational, radicand)] with value = sum q sqrt(n)."""
    out = []
    for term in sp.Add.make_args(sp.expand(value)):
        if term == 0:
            continue
        rational, rest = term.as_coeff_Mul()
        radicand = 1
        if rest != 1:
            base, exponent = rest.as_base_exp()
            if exponent != sp.Rational(1, 2) or not base.is_Integer:
                raise ValueError("not a rational multiple of a square root: %s" % term)
            radicand = int(base)
        out.append((sp.Rational(rational), radicand))
    return sorted(out, key=lambda term: term[1])


def exact(value):
    """Text of an exact number of Q(sqrt(n), ..., i), e.g. '1/2*sqrt(3)*I'."""
    try:
        element = RADICALS.from_sympy(sp.sympify(value))
    except CoercionFailed:
        value = sp.nsimplify(sp.expand(value))
        terms = [(q, n, "") for q, n in _real_terms(sp.re(value))]
        terms += [(q, n, "*I") for q, n in _real_terms(sp.im(value))]
    else:
        terms = sorted(
            (d < 0, abs(d), Fraction(int(q.numerator), int(q.denominator)))
            for d, q in element.terms.items()
        )
        terms = [(q, n, "*I" if imaginary else "") for imaginary, n, q in terms]
    if not terms:
        return "0"
    text = ""
    for number, (q, n, imaginary) in enumerate(terms):
        magnitude = str(abs(q)) + ("*sqrt(%d)" % n if n != 1 else "") + imaginary
        if number == 0:
            text = ("-" if q < 0 else "") + magnitude
        else:
            text += (" - " if q < 0 else " + ") + magnitude
    return text


_EXACT_TERM = re.compile(
    r"\s*([+-])?\s*([0-9]+)(?:/([0-9]+))?(?:\*sqrt\(([0-9]+)\))?(\*I)?"
)


def parse_exact(text):
    """The sympy number of an `exact` string."""
    out = sp.S.Zero
    position = 0
    text = text.strip()
    while position < len(text):
        match = _EXACT_TERM.match(text, position)
        if not match or match.end() == position:
            raise ValueError("not an exact number: %r" % text)
        sign, numerator, denominator, radicand, imaginary = match.groups()
        term = sp.Rational(int(numerator), int(denominator or 1))
        if radicand:
            term *= sp.sqrt(int(radicand))
        if imaginary:
            term *= sp.I
        out += -term if sign == "-" else term
        position = match.end()
    return out


# Names


def _identifier(name, used):
    """An identifier (letters, digits, '_') for `name`, not in `used`."""
    out = re.sub(r"[^A-Za-z0-9_]", "", name)
    if not out or not out[0].isalpha():
        out = "f" + out
    candidate, n = out, 1
    while candidate in used:
        n += 1
        candidate = "{}{}".format(out, n)
    return candidate


def algebra_id(algebra):
    n = algebra.rank
    return {
        Series.A: "SU{}".format(n + 1),
        Series.B: "SO{}".format(2 * n + 1),
        Series.C: "Sp{}".format(2 * n),
        Series.D: "SO{}".format(2 * n),
    }.get(algebra.series, "{}{}".format(algebra.series.name, n))


def factor_ids(algebra):
    """The ids of the simple factors of `algebra`, different for equal
    factors: 'SU2', 'SU22' for SU(2) x SU(2)."""
    used, out = set(), []
    for factor in simple_factors(algebra):
        out.append(_identifier(algebra_id(factor), used))
        used.add(out[-1])
    return out


def simple_factors(algebra):
    if algebra is None:
        return []
    if isinstance(algebra, SimpleAlgebra):
        return [algebra]
    return list(algebra.simple_algebras)


def base_field(field):
    return field.conjugate if field.is_conjugate else field


def check_distinct_names(fields):
    """Raise ValueError if two different fields have one name (a field and
    its conjugate are one field). The document would rename one of them, or
    take them for one field if they differ only in the charges or flavors
    (`Field.__eq__` does not compare these)."""
    seen = {}
    for field in map(base_field, fields):
        charges = list(field.charges)
        while charges and charges[-1] == 0:  # missing charges are zero
            charges.pop()
        content = (field.lorentz, field.internal_irrep, charges, field.number_of_flavors)
        if seen.setdefault(field.name, content) != content:
            raise ValueError("two different fields are named {}: rename one of them".format(field.name))


def lorentz_type_name(field):
    lorentz = field.lorentz
    if lorentz.kind == LorentzKind.SCALAR:
        return "scalar"
    if lorentz.kind == LorentzKind.VECTOR:
        return "vector"
    if lorentz.kind == LorentzKind.FIELD_STRENGTH:
        return "field_strength"
    if lorentz.kind == LorentzKind.GAUGE_FIELD:
        return "gauge_field"
    return "spinor_" + lorentz.chirality.value


@functools.lru_cache(maxsize=None, typed=True)
def _rational_text(value):
    value = sp.nsimplify(value)
    return str(value)


# Group theory: Gell-Mann realisation and intertwiners


@functools.lru_cache(maxsize=None)
def _fundamental_chevalley(n):
    """(e_i, f_i, h_i) of su(n) in the standard basis of C^n."""

    def unit(i, j):
        matrix = sp.zeros(n, n)
        matrix[i, j] = 1
        return matrix

    return [
        (unit(i, i + 1), unit(i + 1, i), unit(i, i) - unit(i + 1, i + 1))
        for i in range(n - 1)
    ]


def _true_generators(n):
    """Hermitian generators T^A with [T^A, T^B] = i f^ABC T^C."""
    generators = special_unitary(n).generators
    return generators if n > 2 else [g / 2 for g in generators]


def _expand_in(matrix, basis):
    """Coefficients c with matrix = sum c_k basis_k (exact)."""
    system = sp.Matrix([list(b) for b in basis]).T
    solution, parameters = system.gauss_jordan_solve(sp.Matrix(list(matrix)))
    if parameters.shape[0]:
        raise ValueError("dependent basis")
    return [sp.nsimplify(sp.simplify(c)) for c in solution]


@functools.lru_cache(maxsize=None)
def _adjoint_chevalley(n):
    """Chevalley generators in the adjoint realisation (T^A basis)."""
    generators = _true_generators(n)
    out = []
    for triple in _fundamental_chevalley(n):
        matrices = []
        for x in triple:
            columns = [_expand_in(x * g - g * x, generators) for g in generators]
            matrices.append(sp.Matrix(columns).T)
        out.append(tuple(matrices))
    return out


def gell_mann_chevalley(n, kind):
    """Chevalley generators of su(n) acting on an index of the given kind
    (FUNDAMENTAL, ANTIFUNDAMENTAL or ADJOINT) in the Gell-Mann realisation."""
    if kind == FUNDAMENTAL:
        return _fundamental_chevalley(n)
    if kind == ANTIFUNDAMENTAL:
        return [tuple(-m.T for m in triple) for triple in _fundamental_chevalley(n)]
    return _adjoint_chevalley(n)


def intertwiner(source, target):
    """U with U s = t U for all pairs of matrices (s, t), U != 0 (with 1
    at its last non-zero entry, by rows)."""
    size = source[0].shape[0]
    domain = number_field(
        {value for matrix in list(source) + list(target) for value in matrix.todok().values()}
    )
    convert = converter(domain)
    rows = []
    for s, t in zip(source, target):
        s_columns, t_rows = {}, {}
        for (k, j), value in s.todok().items():
            if value != 0:
                s_columns.setdefault(j, []).append((k, convert(value)))
        for (i, k), value in t.todok().items():
            if value != 0:
                t_rows.setdefault(i, []).append((k, convert(value)))
        # (U s - t U)[i, j] = sum_k U[i, k] s[k, j] - sum_k t[i, k] U[k, j]
        for i in range(size):
            for j in range(size):
                row = {}
                for k, value in s_columns.get(j, ()):
                    row[i * size + k] = value
                for k, value in t_rows.get(i, ()):
                    column = k * size + j
                    entry = row.get(column, domain.zero) - value
                    if entry:
                        row[column] = entry
                    else:
                        row.pop(column, None)
                if row:
                    rows.append(row)
    reduced, pivots = DomainMatrix(
        dict(enumerate(rows)), (len(rows), size * size), domain
    ).rref()
    free = [column for column in range(size * size) if column not in set(pivots)]
    if len(free) != 1:
        raise ValueError("no unique intertwiner (%d solutions)" % len(free))
    (free,) = free
    out = sp.zeros(size, size)
    out[divmod(free, size)] = 1
    reduced = reduced.to_sparse().rep
    for row, pivot in enumerate(pivots):
        value = reduced.get(row, {}).get(free)
        if value:
            out[divmod(pivot, size)] = domain.to_sympy(-value)
    return out


def exact_inverse(matrix):
    """The inverse of a sympy matrix of exact numbers."""
    domain = number_field(set(matrix.todok().values()) | {1})
    convert = converter(domain)
    rows = {}
    for (i, j), value in matrix.todok().items():
        if value != 0:
            rows.setdefault(i, {})[j] = convert(value)
    inverse = DomainMatrix(rows, matrix.shape, domain).to_dense().inv()
    return inverse.to_Matrix()


@functools.lru_cache(maxsize=None)
def weight_to_gell_mann(irrep, basis, n, kind):
    """U^-1 for the change from the weight basis of `irrep` (in `basis`) to
    the Gell-Mann realisation of `kind`: c'_i = sum_w c_w (U^-1)_wi."""
    source = [m for triple in irrep.matrices(basis) for m in triple]
    target = [m for triple in gell_mann_chevalley(n, kind) for m in triple]
    return exact_inverse(intertwiner(source, target))


@functools.lru_cache(maxsize=None)
def weight_basis_generators(irrep, basis):
    """rho(T^A) for an su(n) irrep in its weight basis, T^A the Gell-Mann
    generators (Pauli / 2 for su(2))."""
    n = special_unitary_rank(irrep.algebra)
    words = []  # (fundamental matrix, irrep matrix)
    for (e, f, h), (e2, f2, h2) in zip(_fundamental_chevalley(n), irrep.matrices(basis)):
        words += [(e, e2), (f, f2), (h, h2)]
    basis_words = []

    def independent(candidate):
        rows = [list(m) for m, _ in basis_words] + [list(candidate)]
        return sp.Matrix(rows).rank() == len(rows)

    for word in words:
        if independent(word[0]):
            basis_words.append(word)
    while len(basis_words) < n * n - 1:
        added = False
        for (a, a2), (b, b2) in itertools.product(list(basis_words), repeat=2):
            candidate = (a * b - b * a, a2 * b2 - b2 * a2)
            if candidate[0] != sp.zeros(n, n) and independent(candidate[0]):
                basis_words.append(candidate)
                added = True
                if len(basis_words) == n * n - 1:
                    break
        if not added:
            raise ValueError("could not span su(%d)" % n)
    out = []
    for generator in _true_generators(n):
        coefficients = _expand_in(generator, [m for m, _ in basis_words])
        matrix = sp.zeros(*basis_words[0][1].shape)
        for c, (_, m2) in zip(coefficients, basis_words):
            matrix += c * m2
        out.append(matrix.applyfunc(lambda x: sp.nsimplify(sp.simplify(x))))
    return out


def _sparse_matrices(matrices):
    """{(A, i, j): value}"""
    out = {}
    for a, matrix in enumerate(matrices):
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                if matrix[i, j] != 0:
                    out[(a, i, j)] = matrix[i, j]
    return out


def sparse_components(components):
    return [[list(key), exact(value)] for key, value in sorted(components.items())]


# Representations of a document: irreps of one simple factor, and products
# of pseudoreal irreps of several factors with one (joint) index


def representation_factors(rep):
    """The ids of the simple factors a representation entry transforms
    under: one, or several for a product representation."""
    return list(rep["factors"]) if "factors" in rep else [rep["factor"]]


def slot_key(rep):
    """The key of the label of an index of this representation in a slot's
    `gauge`: its factor's id, or its own id for a product representation."""
    return rep["id"] if "factors" in rep else rep["factor"]


def representation_generators(rep):
    """{factor id: {tensor, scale}} of the generators a representation
    entry gives (empty for the adjoint and for weight-basis entries)."""
    if "generators" not in rep:
        return {}
    return dict(rep["generators"]) if "factors" in rep else {rep["factor"]: rep["generators"]}


def field_gauge_keys(field, reps):
    """[(slot key, index type)] of a field's gauge indices, in order."""
    return [(slot_key(reps[t.rstrip("*")]), t) for t in field["gauge"]]


# Sparse tensors {key: value} with labelled indices


def _traced(labels, values):
    """(labels, values) with the labels that appear twice summed."""
    repeated = [label for label in dict.fromkeys(labels) if labels.count(label) == 2]
    if not repeated:
        return list(labels), values
    pairs = [[k for k, label in enumerate(labels) if label == r] for r in repeated]
    kept = [k for k, label in enumerate(labels) if label not in repeated]
    out = {}
    for key, value in values.items():
        if all(key[a] == key[b] for a, b in pairs):
            new = tuple(key[k] for k in kept)
            out[new] = out.get(new, 0) + value
    return [labels[k] for k in kept], out


def contract(factors):
    """The product of sparse tensors [(labels, {key: value})], summed over
    the labels that appear twice: (labels, values), the labels in the order
    of their first appearance. Each factor after the first must share a
    label with those before it."""
    labels, values = _traced(*factors[0])
    for other_labels, other in factors[1:]:
        other_labels, other = _traced(other_labels, other)
        shared = [label for label in labels if label in other_labels]
        if not shared:
            raise ValueError("disconnected tensors")
        mine = [labels.index(label) for label in shared]
        theirs = [other_labels.index(label) for label in shared]
        keep_mine = [k for k in range(len(labels)) if k not in mine]
        keep_theirs = [k for k in range(len(other_labels)) if k not in theirs]
        buckets = {}
        for key, value in other.items():
            buckets.setdefault(tuple(key[k] for k in theirs), []).append(
                (tuple(key[k] for k in keep_theirs), value)
            )
        new = {}
        for key, value in values.items():
            rest = tuple(key[k] for k in keep_mine)
            for other_rest, other_value in buckets.get(tuple(key[k] for k in mine), ()):
                new_key = rest + other_rest
                new[new_key] = new.get(new_key, 0) + value * other_value
        expanded = {key: sp.expand(value) for key, value in new.items()}
        values = {key: value for key, value in expanded.items() if value != 0}
        labels = [labels[k] for k in keep_mine] + [other_labels[k] for k in keep_theirs]
    return labels, values


# Model: fields, factors, representations and the tensor table


class ModelBuilder:
    """Names and representations of a document, built from the fields.

    With `tensor_components=False`, tensors are registered without their
    components (enough for printing). With `joint_indices=False`, or
    without components, a real field in a product of pseudoreal irreps
    keeps one index per factor, in complex components (`reality`), in place
    of the joint index of the documents (`_product_representation`).
    """

    def __init__(self, fields, algebra=None, tensor_components=True, joint_indices=True):
        bases = []
        self.all_fields = list(fields)
        for field in fields:
            field = base_field(field)
            if field not in bases:
                bases.append(field)
        self.tensor_components = tensor_components
        if algebra is None:
            algebra = bases[0].internal_irrep.algebra if bases else None
        self.algebras = simple_factors(algebra)
        self.factor_ids = factor_ids(algebra)
        n_charges = max((len(field.charges) for field in bases), default=0)
        self.abelian_ids = (
            ["U1"] if n_charges == 1 else ["U1_{}".format(k + 1) for k in range(n_charges)]
        )
        self.field_ids = {}
        self._field_id = {}  # the same, for the conjugates too
        self.field_entries = []
        used_fields = set()
        for field in bases:
            name = field.name
            if field.lorentz is not None and field.lorentz.is_gauge_field:
                name += "_mu"  # the field strength keeps the bare name
            identifier = _identifier(name, used_fields)
            used_fields.add(identifier)
            self.field_ids[field] = identifier
        self.representations = {}  # (factor, irrep) -> entry
        self.tensors = {}  # id -> entry
        self._component_ids = {}
        self.joint_indices = joint_indices and tensor_components
        self.joints = {}  # field -> (product representation id, its factors)
        self._joined = {}  # contraction pattern -> (labels, values, {order: tensor id})
        self._values = {}  # tensor id -> {key: value}
        for field in bases:
            self.field_entries.append(self._field_entry(field))

    # fields

    def field_id(self, field):
        try:
            return self._field_id[field]
        except KeyError:
            identifier = self._field_id[field] = self.field_ids[base_field(field)]
            return identifier

    def _field_entry(self, field):
        identifier = self.field_ids[field]
        entry = {
            "name": identifier,
            "lorentz": lorentz_type_name(field),
            "statistics": "fermion" if field.statistics == Statistics.FERMION else "boson",
            "dimension": _rational_text(field.dimension),
            "flavors": field.number_of_flavors,
        }
        if identifier != field.name:
            entry["display"] = field.name
        if field.conjugate not in self.all_fields and field.statistics == Statistics.BOSON:
            entry["self_conjugate"] = True
        entry["gauge"] = self._field_gauge(field, entry.get("self_conjugate", False))
        charges = list(field.charges) + [0] * (len(self.abelian_ids) - len(field.charges))
        entry["charges"] = {
            name: _rational_text(charge) for name, charge in zip(self.abelian_ids, charges)
        }
        if getattr(field, "gauge_factor", None) is not None:
            entry["gauge_factor"] = field.gauge_factor
        if getattr(field, "spurion", None) is not None:
            entry["spurion"] = self.field_id_of_name(field.spurion)
        if getattr(field, "abelian_charges", None) is not None:
            entry["abelian_charges"] = dict(field.abelian_charges)
        return entry

    def _field_gauge(self, field, real):
        """The index types of a field. The pseudoreal factors of a real
        field (an even number, or the field cannot be real: left as they
        are for `reality.check_real_field`) share one joint index."""
        irreps = self.field_factor_irreps(field)
        members = ()
        if real and self.joint_indices:
            members = tuple(k for k, irrep in enumerate(irreps) if reality(irrep) == PSEUDOREAL)
            if len(members) % 2:
                members = ()
        out = []
        for factor, irrep in enumerate(irreps):
            if irrep.is_singlet:
                continue
            if factor not in members:
                out.append(self.index_type_id(factor, irrep, IrrepBasis.STANDARD))
            elif factor == members[0]:
                rep = self._product_representation(members, tuple(irreps[k] for k in members))
                self.joints[field] = (rep, members)
                out.append(rep)
        return out

    def field_id_of_name(self, name, gauge_field=False):
        """The id of the (unconjugated) field called `name`, a gauge field or
        not; `name` itself if there is none."""
        for field, identifier in self.field_ids.items():
            is_gauge_field = field.lorentz is not None and field.lorentz.is_gauge_field
            if field.name == name and is_gauge_field == gauge_field:
                return identifier
        return name

    def field_factor_irreps(self, field):
        if not self.algebras:
            return []
        return factor_irreps(base_field(field).internal_irrep)

    # representations

    def index_kind(self, factor, irrep, basis):
        """FUNDAMENTAL/ANTIFUNDAMENTAL/ADJOINT for su(N) named indices, else
        None (weight basis, or the real basis made from it)."""
        return index_type(irrep, basis)

    def index_type_id(self, factor, irrep, basis):
        """Index type of a slot index: representation id, '*' if dual."""
        kind = self.index_kind(factor, irrep, basis)
        n = special_unitary_rank(irrep.algebra)
        if kind is not None:
            if kind == ADJOINT:
                return self._named_representation(factor, n, ADJOINT)
            rep = self._named_representation(factor, n, FUNDAMENTAL)
            return rep if kind == FUNDAMENTAL else rep + "*"
        rep = self._weight_representation(factor, irrep)
        return rep if basis == IrrepBasis.STANDARD else rep + "*"

    def _representation_id(self, factor, dimension, dynkin):
        base = "{}_{}".format(self.factor_ids[factor], dimension)
        taken = {
            entry["id"]: tuple(entry["dynkin"])
            for (f, _), entry in self.representations.items()
            if f == factor  # product representations have a tuple of factors
        }
        if base not in taken or taken[base] == tuple(dynkin):
            return base
        return "{}_{}".format(base, "".join(map(str, dynkin)))

    def _named_representation(self, factor, n, kind):
        key = (factor, kind)
        if key in self.representations:
            return self.representations[key]["id"]
        if kind == ADJOINT:
            dynkin = [2] if n == 2 else [1] + [0] * (n - 3) + [1]
            dimension = n * n - 1
        else:
            dynkin = [1] + [0] * (n - 2)
            dimension = n
        entry = {
            "id": self._representation_id(factor, dimension, dynkin),
            "factor": self.factor_ids[factor],
            "dynkin": dynkin,
            "dimension": dimension,
        }
        self.representations[key] = entry
        if kind == ADJOINT:
            entry["basis"] = "adjoint"
            entry["structure_constants"] = self.named_tensor(factor, "f")
        else:
            entry["basis"] = "generators"
            entry["generators"] = {
                "tensor": self.named_tensor(factor, "generators"),
                "scale": "1/2" if n == 2 else "1",
            }
            entry["provenance"] = "gell-mann"
        return entry["id"]

    def _weight_representation(self, factor, irrep):
        key = (factor, irrep)
        if key in self.representations:
            return self.representations[key]["id"]
        dynkin = list(irrep.highest_weight.components)
        dimension = len(irrep_basis_labels(irrep, IrrepBasis.STANDARD))
        real = reality(irrep) == REAL
        entry = {
            "id": self._representation_id(factor, dimension, dynkin),
            "factor": self.factor_ids[factor],
            "dynkin": dynkin,
            "dimension": dimension,
            "basis": "generators",
            "provenance": "real" if real else "weight",
        }
        self.representations[key] = entry
        n = special_unitary_rank(irrep.algebra)
        if n is not None:
            # the adjoint index of the generators needs the factor's adjoint
            adjoint = self._named_representation(factor, n, ADJOINT)
            tensor_id = "T_" + entry["id"]

            def generators():
                matrices = weight_basis_generators(irrep, IrrepBasis.STANDARD)
                if real:
                    u = real_basis(irrep)
                    matrices = [(u * m * u.H).applyfunc(sp.expand) for m in matrices]
                return _sparse_matrices(matrices)

            self._add_tensor(
                tensor_id,
                {
                    "kind": "generators",
                    "symbol": "T",
                    "description": "Generators T^A in {} basis".format(
                        "a real" if real else "the weight"
                    ),
                    "indices": [adjoint, entry["id"] + "*", entry["id"]],
                },
                generators,
            )
            entry["generators"] = {"tensor": tensor_id, "scale": "1"}
        else:
            entry["basis"] = "weights"
        return entry["id"]

    def _entry(self, rep_id):
        return next(entry for entry in self.representations.values() if entry["id"] == rep_id)

    def _product_representation(self, factors, irreps):
        """Id of the product of pseudoreal irreps of several factors, with
        one index in the real basis `reality.product_real_basis` of the
        factors' bases in the document. Its entry gives the intertwiner V,
        X_ia = sum_m V_iam X_m, and its generators under each factor."""
        key = (factors, irreps)
        if key in self.representations:
            return self.representations[key]["id"]
        parts = [
            self.index_type_id(factor, irrep, IrrepBasis.STANDARD)
            for factor, irrep in zip(factors, irreps)
        ]
        # the invariant form of the factors in the document's bases: the
        # named epsilon for the SU(2) doublet, the weight basis otherwise
        forms = tuple(
            sp.ImmutableMatrix([[0, 1], [-1, 0]])
            if index_type(irrep, IrrepBasis.STANDARD) == FUNDAMENTAL
            else sp.ImmutableMatrix(invariant_form(irrep))
            for irrep in irreps
        )
        u = product_real_basis(forms)
        dims = [form.rows for form in forms]
        rep_id = "x".join(parts)
        entry = {
            "id": rep_id,
            "factors": [self.factor_ids[factor] for factor in factors],
            "product": parts,
            "dimension": u.rows,
            "basis": "generators",
            "provenance": "real",
        }
        self.representations[key] = entry
        keys = list(itertools.product(*map(range, dims)))
        entry["intertwiner"] = self._add_tensor(
            "V_" + rep_id,
            {
                "kind": "components",
                "symbol": "V",
                "description": "X_ia = sum_m V_iam X_m: the components of a real field on the "
                               "indices of {} from those on their joint real index".format(
                                   " and ".join(parts)),
                "indices": [part + "*" for part in parts] + [rep_id],
            },
            lambda: {
                flat + (m,): sp.conjugate(u[m, n])
                for n, flat in enumerate(keys) for m in range(u.rows) if u[m, n] != 0
            },
        )
        generators = {}
        for position, (factor, part) in enumerate(zip(factors, parts)):
            factor_rep = self._entry(part)
            if "generators" not in factor_rep:
                continue
            before = sp.eye(int(sp.prod(dims[:position])))
            after = sp.eye(int(sp.prod(dims[position + 1:])))
            source = self.tensors[factor_rep["generators"]["tensor"]]
            scale = parse_exact(factor_rep["generators"]["scale"])
            adjoint = source["indices"][0]

            def components(source=source, scale=scale, adjoint=adjoint, before=before,
                           after=after, size=dims[position]):
                matrices = [sp.zeros(size, size) for _ in range(self._entry(adjoint)["dimension"])]
                for (a, i, j), value in source["components"]:
                    matrices[a][i, j] = scale * parse_exact(value)
                return _sparse_matrices([
                    (u * sp.kronecker_product(before, matrix, after) * u.H).applyfunc(sp.expand)
                    for matrix in matrices
                ])

            generators[self.factor_ids[factor]] = {
                "tensor": self._add_tensor(
                    "T_{}_{}".format(self.factor_ids[factor], rep_id),
                    {
                        "kind": "generators",
                        "symbol": "T",
                        "description": "Generators T^A of {} on the joint real index".format(
                            self.factor_ids[factor]),
                        "indices": [adjoint, rep_id + "*", rep_id],
                    },
                    components,
                ),
                "scale": "1",
            }
        if len(generators) == len(factors):
            entry["generators"] = generators
        else:
            entry["basis"] = "weights"
        return rep_id

    # tensors

    def _add_tensor(self, tensor_id, entry, components):
        if tensor_id in self.tensors:
            return tensor_id
        self.tensors[tensor_id] = entry
        if self.tensor_components:
            entry["components"] = sparse_components(components())
        return tensor_id

    def named_tensor(self, factor, kind):
        """Id of the named tensor `kind` of an su(N) factor: 'generators',
        'f', 'd', 'eps', 'epsbar'."""
        n = special_unitary_rank(self.algebras[factor])
        factor_id = self.factor_ids[factor]
        group = special_unitary(n)
        if kind == "generators":
            fundamental = self._named_representation(factor, n, FUNDAMENTAL)
            adjoint = self._named_representation(factor, n, ADJOINT)
            return self._add_tensor(
                ("sigma_" if n == 2 else "T_") + factor_id,
                {
                    "kind": "generators",
                    "symbol": "σ" if n == 2 else "T",
                    "description": (
                        "Pauli matrices: (sigma^I)_ij" if n == 2
                        else "Generalized Gell-Mann matrices / 2: (T^A)_ij"
                    ),
                    "indices": [adjoint, fundamental + "*", fundamental],
                },
                lambda: _sparse_matrices(group.generators),
            )
        if kind in ("f", "d"):
            adjoint = self._named_representation(factor, n, ADJOINT)
            if kind == "f":
                description = (
                    "epsilon^IJK, [sigma^I/2, sigma^J/2] = i epsilon^IJK sigma^K/2"
                    if n == 2 else "[T^A, T^B] = i f^ABC T^C"
                )
                components = group.structure_constants
            else:
                description = "{T^A, T^B} = delta^AB / N + d^ABC T^C"
                components = group.symmetric_constants
            return self._add_tensor(
                "{}_{}".format(kind, factor_id),
                {
                    "kind": "structure_constants" if kind == "f" else "symmetric_constants",
                    "symbol": ("ε" if n == 2 else "f") if kind == "f" else "d",
                    "description": description,
                    "indices": [adjoint] * 3,
                },
                components,
            )
        if kind in ("eps", "epsbar"):
            fundamental = self._named_representation(factor, n, FUNDAMENTAL)
            index = fundamental + ("*" if kind == "epsbar" else "")
            return self._add_tensor(
                "{}_{}".format(kind, factor_id),
                {
                    "kind": "levi_civita",
                    "symbol": "ε",
                    "description": "Levi-Civita tensor contracting {}, value 1 at (0, 1, ...)".format(
                        "antifundamentals" if kind == "epsbar" else "fundamentals"
                    ),
                    "indices": [index] * n,
                },
                lambda: levi_civita(n),
            )
        raise ValueError(kind)

    def component_tensor(self, tensor, slot_list):
        """Id of a FactorTensor given in components (converted to the
        document's bases)."""
        key = (tensor.factor, tuple(slot_list[p].field for p in tensor.positions),
               tensor.positions, tensor.index)
        if key in self._component_ids:
            return self._component_ids[key]
        types = []
        conversions = []
        for position in tensor.positions:
            irrep, basis = slot_irrep_and_basis(slot_list[position])
            irrep = factor_irreps(irrep)[tensor.factor]
            types.append(self.index_type_id(tensor.factor, irrep, basis))
            conversions.append((irrep, basis))

        def components():
            return self._converted_components(tensor, conversions)

        if self.tensor_components:
            values = sparse_components(components())
            digest = hashlib.sha256(json.dumps([types, values]).encode()).hexdigest()[:10]
            tensor_id = "C_{}_{}".format(self.factor_ids[tensor.factor], digest)
            self.tensors.setdefault(tensor_id, {
                "kind": "components",
                "symbol": "c{}".format(tensor.index + 1),
                "description": "Invariant tensor in components",
                "indices": types,
                "components": values,
            })
        else:
            tensor_id = "C_{}_{}".format(self.factor_ids[tensor.factor], len(self._component_ids))
            self.tensors[tensor_id] = {
                "kind": "components",
                "symbol": "c{}".format(tensor.index + 1),
                "indices": types,
            }
        self._component_ids[key] = tensor_id
        return tensor_id

    def _converted_components(self, tensor, conversions):
        label_lists = [irrep_basis_labels(irrep, basis) for irrep, basis in conversions]
        index_of = [
            {label: n for n, label in enumerate(labels)} for labels in label_lists
        ]
        values = {}
        for key, value in tensor.components.items():
            values[tuple(index_of[k][label] for k, label in enumerate(key))] = value
        for k, (irrep, basis) in enumerate(conversions):
            kind = index_type(irrep, basis)
            if kind is not None:
                n = special_unitary_rank(irrep.algebra)
                inverse = weight_to_gell_mann(irrep, basis, n, kind)
            elif reality(irrep) == REAL:
                inverse = weight_to_real(irrep, basis)
            else:
                continue
            new = {}
            rows = sparse_rows(inverse)
            for key, value in values.items():
                for i, entry in rows.get(key[k], ()):
                    new_key = key[:k] + (i,) + key[k + 1:]
                    new[new_key] = new.get(new_key, 0) + value * entry
            expanded = {key: sp.expand(value) for key, value in new.items()}
            values = {key: value for key, value in expanded.items() if value != 0}
        return values

    # joint indices

    def _tensor_values(self, tensor_id):
        if tensor_id not in self._values:
            self._values[tensor_id] = {
                tuple(key): parse_exact(value)
                for key, value in self.tensors[tensor_id]["components"]
            }
        return self._values[tensor_id]

    def joined(self, slot_list, slots, entries):
        """The gauge entries of a monomial with the joint indices of its
        real fields in products of pseudoreal irreps (`self.joints`): in
        `slots`, the labels of the factors of such a field are replaced by
        one label, and the tensors that carried them are contracted with
        the intertwiners V into component tensors on the joint index. A
        label that was repeated on another slot (a bare delta) stays, as an
        index of the new tensor."""
        joint = {}
        for position, slot in enumerate(slot_list):
            if base_field(slot.field) in self.joints:
                joint[position] = self.joints[base_field(slot.field)]
        if not joint:
            return entries
        # the tensors to contract: V of each joint slot, with its joint
        # index labelled by the slot, and the entries they touch
        consumed = set()
        factors = []  # (tensor id, labels)
        for position, (rep_id, members) in joint.items():
            gauge = slots[position]["gauge"]
            labels = [gauge[self.factor_ids[k]] for k in members]
            consumed.update(labels)
            factors.append((self._entry(rep_id)["intertwiner"], labels + [("joint", position)]))
        kept = []
        for entry in entries:
            if consumed.intersection(entry["indices"]):
                factors.append((entry["tensor"], list(entry["indices"])))
            else:
                kept.append(entry)
        counts = Counter(label for _, labels in factors for label in labels)
        used = {label for slot in slots for label in slot.get("gauge", {}).values()}
        used.update(label for entry in entries for label in entry["indices"])
        used -= {label for label, count in counts.items() if count == 2}
        # the label of a joint index: one of the labels it replaces, if free
        fresh = _LinkLabels(used, "y")
        names = {}
        for position, (rep_id, members) in joint.items():
            gauge = slots[position]["gauge"]
            ids = [self.factor_ids[k] for k in members]
            name = next((gauge[f] for f in ids if gauge[f] not in used), None)
            if name is None:
                name = fresh.next()
            used.add(name)
            names[("joint", position)] = name
            slots[position]["gauge"] = {
                (rep_id if factor == ids[0] else factor): (name if factor == ids[0] else label)
                for factor, label in gauge.items() if factor == ids[0] or factor not in ids
            }
        # connected sets of tensors, each contracted into one, its indices
        # in the order of the slots (then those joining other tensors)
        rank = {}
        for position, slot in enumerate(slots):
            for label in slot.get("gauge", {}).values():
                rank.setdefault(label, len(rank))
        rank.update({token: rank[name] for token, name in names.items()})
        out = []
        while factors:
            cluster = [factors.pop(0)]
            labels = set(cluster[0][1])
            while True:
                linked = [f for f in factors if labels.intersection(f[1])]
                if not linked:
                    break
                for f in linked:
                    factors.remove(f)
                    cluster.append(f)
                    labels.update(f[1])
            tensor_id, order = self._joined_tensor(cluster, rank)
            out.append({"tensor": tensor_id, "indices": [names.get(label, label) for label in order]})
        return out + kept

    def _joined_tensor(self, cluster, rank):
        """(id of the contraction of the tensors [(tensor id, labels)],
        its labels sorted by `rank`, unranked ones last), registered as a
        component tensor."""
        numbers = {}
        for _, labels in cluster:
            for label in labels:
                numbers.setdefault(label, len(numbers))
        pattern = tuple((tensor_id, tuple(numbers[l] for l in labels)) for tensor_id, labels in cluster)
        label_of = {number: label for label, number in numbers.items()}
        if pattern not in self._joined:
            self._joined[pattern] = contract([
                ([numbers[l] for l in labels], self._tensor_values(tensor_id))
                for tensor_id, labels in cluster
            ]) + ({},)
        order, values, registered = self._joined[pattern]
        permutation = tuple(sorted(
            range(len(order)), key=lambda k: (rank.get(label_of[order[k]], len(rank)), k)
        ))
        labels = [label_of[order[k]] for k in permutation]
        if permutation in registered:
            return registered[permutation], labels
        values = {tuple(key[k] for k in permutation): value for key, value in values.items()}
        types = {}
        for tensor_id, tensor_labels in cluster:
            for label, index_type_ in zip(tensor_labels, self.tensors[tensor_id]["indices"]):
                types[label] = index_type_
        index_types = [types[label] for label in labels]
        factor_ids = {
            f for t in index_types for f in representation_factors(self._entry(t.rstrip("*")))
        }
        digest = hashlib.sha256(
            json.dumps([index_types, sparse_components(values)]).encode()
        ).hexdigest()[:10]
        tensor_id = "C_{}_{}".format("x".join(f for f in self.factor_ids if f in factor_ids), digest)
        self.tensors.setdefault(tensor_id, {
            "kind": "components",
            "symbol": "cj{}".format(1 + sum(
                1 for t in self.tensors.values() if t.get("symbol", "").startswith("cj"))),
            "description": "Invariant tensor in components, on joint indices",
            "indices": index_types,
            "components": sparse_components(values),
        })
        registered[permutation] = tensor_id
        return tensor_id, labels

    def model_entry(self):
        return {
            "gauge": {
                "factors": [
                    {"id": factor_id, "algebra": "{}{}".format(algebra.series.name, algebra.rank)}
                    for factor_id, algebra in zip(self.factor_ids, self.algebras)
                ],
                "abelian": [{"id": name} for name in self.abelian_ids],
            },
            "representations": sorted(
                self.representations.values(),
                key=lambda entry: (
                    "factors" in entry, representation_factors(entry), entry["dimension"], entry["id"]
                ),
            ),
            "fields": self.field_entries,
        }


# Monomials


def _lorentz_names(structure):
    """{(group index, index): label} from the canonical matching."""
    names = {}
    for number, (first, second) in enumerate(structure.matching()):
        names[first] = names[second] = lorentz_label(number)
    return names


def _group_labels(structure, names, key):
    for index, group in enumerate(structure.groups):
        if group.key == key:
            return [names[(index, a)] for a in range(group.size)]
    return []


def _axes_labels(structure, names, axes):
    position_of = {group.key: index for index, group in enumerate(structure.groups)}
    return [names[(position_of[key], label)] for key, label in axes]


class _LinkLabels:
    """Fresh gauge labels: for the links of generator chains (x1, ...)."""

    def __init__(self, used, prefix="x"):
        self.used = set(used)
        self.prefix = prefix
        self.counter = itertools.count(1)

    def next(self):
        while True:
            label = "{}{}".format(self.prefix, next(self.counter))
            if label not in self.used:
                self.used.add(label)
                return label


def _gauge_entries(model, gauge, slot_list, letters):
    """Gauge tensor entries [{tensor, indices}] of a GaugeStructure, with
    bare deltas written as repeated labels."""
    from basisgen.printers import _is_merged

    used = {letter for names in letters for letter in names.values()}
    links = _LinkLabels(used)
    out = []
    for tensor, names in zip(gauge.factors, letters):
        if tensor.named is None:
            out.append({
                "tensor": model.component_tensor(tensor, slot_list),
                "indices": [names[("s", p)] for p in tensor.positions],
            })
            continue
        for primitive in tensor.named.primitives:
            if _is_merged(primitive, True):
                continue
            labels = [names[label] for label in primitive.indices]
            kind = primitive.kind
            if kind == "line":
                generators = model.named_tensor(tensor.factor, "generators")
                start, adjoints, end = labels[0], labels[1:-1], labels[-1]
                ends = [start] + [links.next() for _ in adjoints[1:]] + [end]
                for k, adjoint in enumerate(adjoints):
                    out.append({"tensor": generators, "indices": [adjoint, ends[k], ends[k + 1]]})
            elif kind == "trace":
                generators = model.named_tensor(tensor.factor, "generators")
                ends = [links.next() for _ in labels]
                for k, adjoint in enumerate(labels):
                    out.append({
                        "tensor": generators,
                        "indices": [adjoint, ends[k - 1], ends[k]],
                    })
            elif kind in ("eps", "epsbar", "f", "d"):
                out.append({"tensor": model.named_tensor(tensor.factor, kind), "indices": labels})
            elif kind == "delta":
                raise ValueError("unmerged adjoint delta")
            else:
                raise ValueError(kind)
    return out


def monomial(lorentz, gauge, model, single_flavor_indices=False):
    """The document monomial of a Lorentz structure times a gauge structure.

    With `single_flavor_indices`, fields with one flavor also get a flavor
    label (needed when statistics are not imposed).
    """
    from basisgen.printers import _factor_names

    slot_list = lorentz.slot_list
    names = _lorentz_names(lorentz)
    letters = [_factor_names(tensor, True) for tensor in gauge.factors]
    slot_gauge = {}
    for tensor, tensor_names in zip(gauge.factors, letters):
        for position in tensor.positions:
            slot_gauge.setdefault(position, {})[model.factor_ids[tensor.factor]] = (
                tensor_names[("s", position)]
            )

    slots = []
    for slot in slot_list:
        entry = {"field": model.field_id(slot.field), "conjugate": slot.is_conjugate}
        if single_flavor_indices or slot.field.number_of_flavors > 1:
            entry["flavor"] = slot.flavor_index
        if slot.position in slot_gauge:
            entry["gauge"] = slot_gauge[slot.position]
        field_axes, derivative_axes = slot_axes(slot)
        if field_axes:
            entry["indices"] = _axes_labels(lorentz, names, field_axes)
        if derivative_axes:
            entry["derivatives"] = _axes_labels(lorentz, names, derivative_axes)
        slots.append(entry)

    bilinears = []
    for index, bilinear in enumerate(lorentz.bilinears):
        bilinears.append({
            "kind": bilinear.kind.value,
            "left": bilinear.left,
            "right": bilinear.right,
            "gamma": _group_labels(lorentz, names, bilinear_key(index)),
            "projector": bilinear.projector.value,
        })
        if bilinear.other_projector is not None:  # BMHV, Dirac fields
            bilinears[-1]["other_projector"] = bilinear.other_projector.value
    epsilons = []
    if lorentz.n_epsilons:
        epsilons.append(_group_labels(lorentz, names, EPSILON_KEY))
    entries = _gauge_entries(model, gauge, slot_list, letters)
    if model.joints:
        entries = model.joined(slot_list, slots, entries)
    return {
        "slots": slots,
        "bilinears": bilinears,
        "epsilons": epsilons,
        "gauge": entries,
    }


# Rendering (text and LaTeX printers of monomials)


class RenderContext:
    """What a printer needs besides the monomial: field display names, the
    order of the gauge factors and the tensor table."""

    def __init__(self, fields, factor_order, tensors):
        self.display = {
            field["name"]: field.get("display", field["name"]) for field in fields
        }
        self.gauge_fields = {
            field["name"] for field in fields if field["lorentz"] == "gauge_field"
        }
        self.globals = {field["name"]: field.get("global", []) for field in fields}
        self.factor_order = list(factor_order)
        self.tensors = tensors

    @staticmethod
    def of_document(doc):
        return RenderContext(
            doc["model"]["fields"],
            [factor["id"] for factor in doc["model"]["gauge"]["factors"]],
            doc["tensors"],
        )

    @staticmethod
    def of_model(model):
        return RenderContext(model.field_entries, model.factor_ids, model.tensors)


def _label_positions(monomial):
    """{label: (upper, letter)} for Lorentz labels: the first occurrence in
    canonical order (slots: vector or field strength, derivatives; bilinears;
    epsilons) is a lower index."""
    order = []
    for slot in monomial["slots"]:
        order += slot.get("indices", []) + slot.get("derivatives", [])
    for bilinear in monomial["bilinears"]:
        order += bilinear["gamma"]
    for epsilon in monomial["epsilons"]:
        order += epsilon
    seen = set()
    out = []
    for label in order:
        out.append(label in seen)
        seen.add(label)
    return order, out


def greek(label):
    match = re.match(r"^([a-z]+)(\d*)$", label)
    if match and match.group(1) in GREEK_OF_LABEL:
        return GREEK_OF_LABEL[match.group(1)] + match.group(2)
    return label


class _Occurrences:
    """Upper/lower marks of Lorentz labels, consumed in canonical order."""

    def __init__(self, monomial):
        order, upper = _label_positions(monomial)
        self.marks = {}
        for label, is_upper in zip(order, upper):
            self.marks.setdefault(label, []).append(is_upper)
        self.slot_marks = []
        counter = Counter()

        def take(labels):
            out = []
            for label in labels:
                out.append((self.marks[label][counter[label]], greek(label)))
                counter[label] += 1
            return out

        for slot in monomial["slots"]:
            self.slot_marks.append(
                (take(slot.get("indices", [])), take(slot.get("derivatives", [])))
            )
        self.bilinear_marks = [take(b["gamma"]) for b in monomial["bilinears"]]
        self.epsilon_marks = [take(e) for e in monomial["epsilons"]]


def _render_slot(printer, context, monomial, marks, position, barred=False):
    slot = monomial["slots"][position]
    gauge = slot.get("gauge", {})
    letters = [gauge[factor] for factor in context.factor_order if factor in gauge]
    letters += [label for key, label in gauge.items() if key not in context.factor_order]  # joint indices
    letters += [slot["global"][g] for g in context.globals.get(slot["field"], ()) if g in slot.get("global", {})]
    name = context.display[slot["field"]]
    if slot["conjugate"] and not barred:
        name += "*"
    indices, derivatives = marks.slot_marks[position]
    if slot["field"] in context.gauge_fields:
        return printer.symmetrized_jet(
            printer.field(name, barred, slot.get("flavor"), letters), indices, derivatives
        )
    token = printer.field(name, barred, slot.get("flavor"), letters) + printer.indices(indices)
    derivative_tokens = [printer.derivative(index) for index in derivatives]
    if not derivative_tokens:
        return token
    text = printer.join(derivative_tokens + [token])
    return printer.parenthesized(text) if barred else text


def _render_bilinear(printer, context, monomial, marks, index):
    bilinear = monomial["bilinears"][index]
    slots = monomial["slots"]
    gamma = printer.gamma(marks.bilinear_marks[index])
    projector = printer.projector(Chirality(bilinear["projector"]))

    def slot(position, barred=False):
        return _render_slot(printer, context, monomial, marks, position, barred)

    def transposed(position, barred=False):
        text = slot(position, barred)
        if slots[position].get("derivatives") and not barred:
            text = printer.parenthesized(text)
        return printer.transposed(text)

    left, right = bilinear["left"], bilinear["right"]
    kind = PairingKind(bilinear["kind"])
    other = []
    if "other_projector" in bilinear:
        other = [printer.projector(Chirality(bilinear["other_projector"]))]
    if kind == PairingKind.BAR:
        parts = [slot(left, True)] + other + [gamma, projector, slot(right)]
    elif kind == PairingKind.C:
        parts = (
            [transposed(left), printer.charge_conjugation()] + other
            + [gamma, projector, slot(right)]
        )
    else:
        parts = (
            [slot(left, True), projector, gamma] + other
            + [printer.charge_conjugation(), transposed(right, True)]
        )
    return printer.parenthesized(printer.join(parts))


def _generator_chains(entries, tensors):
    """Group consecutive generator entries into chains (open lines and
    closed traces). Yields ('chain', [entries], closed) or ('tensor', entry)."""
    generator_entries = [
        n for n, entry in enumerate(entries)
        if tensors[entry["tensor"]]["kind"] == "generators"
    ]
    starts = Counter(entries[n]["indices"][1] for n in generator_entries)
    ends = Counter(entries[n]["indices"][2] for n in generator_entries)
    links = {label for label in starts if label in ends}
    by_start = {entries[n]["indices"][1]: n for n in generator_entries}
    used = set()
    for n, entry in enumerate(entries):
        if n in used:
            continue
        if n not in generator_entries:
            yield "tensor", entry
            continue
        chain = [n]
        used.add(n)
        closed = False
        while entries[chain[-1]]["indices"][2] in links:
            following = by_start[entries[chain[-1]]["indices"][2]]
            if following == chain[0]:
                closed = True
                break
            chain.append(following)
            used.add(following)
        yield "chain", [entries[k] for k in chain], closed


def render_gauge(printer, context, entries):
    factors = []
    for item in _generator_chains(entries, context.tensors):
        if item[0] == "chain":
            _, chain, closed = item
            symbol = context.tensors[chain[0]["tensor"]]["symbol"]
            adjoints = [entry["indices"][0] for entry in chain]
            if closed:
                factors.append(printer.trace(symbol, adjoints))
            else:
                factors.append(printer.generators(
                    symbol, adjoints, chain[0]["indices"][1], chain[-1]["indices"][2]
                ))
            continue
        entry = item[1]
        tensor = context.tensors[entry["tensor"]]
        kind = tensor["kind"]
        if kind == "levi_civita":
            upper = tensor["indices"][0].endswith("*")
            factors.append(printer.levi_civita(entry["indices"], upper=upper))
        elif kind in ("structure_constants", "symmetric_constants"):
            factors.append(printer.adjoint_tensor(tensor["symbol"], entry["indices"]))
        elif kind == "components":
            factors.append(printer.component_tensor(tensor["symbol"][1:], entry["indices"]))
        else:
            raise ValueError(kind)
    return printer.join(factors)


def render_monomial(monomial, printer, context):
    """Text of a monomial with a printer of `printers` (TextPrinter,
    LatexPrinter)."""
    marks = _Occurrences(monomial)
    in_bilinear = {
        position
        for bilinear in monomial["bilinears"]
        for position in (bilinear["left"], bilinear["right"])
    }
    factors = [
        _render_bilinear(printer, context, monomial, marks, index)
        for index in range(len(monomial["bilinears"]))
    ]
    factors += [
        _render_slot(printer, context, monomial, marks, position)
        for position in range(len(monomial["slots"]))
        if position not in in_bilinear
    ]
    for epsilon in marks.epsilon_marks:
        factors.append(printer.epsilon(epsilon))
    lorentz = printer.join(factors) or "1"
    return printer.join([lorentz, render_gauge(printer, context, monomial["gauge"])])


def render_terms(terms, printer, context):
    """Text of a linear combination of monomials."""
    out = ""
    for term in terms:
        factor = sp.nsimplify(parse_exact(term["factor"]))
        text = render_monomial(term["monomial"], printer, context)
        negative = factor.could_extract_minus_sign()
        magnitude = -factor if negative else factor
        if out:
            out += " - " if negative else " + "
        elif negative:
            out += "-"
        if magnitude != 1:
            out += _factor_text(magnitude) + " "
        out += text
    return out


def render_operator(op, printer, context):
    """Text of an operator: its terms, times its couplings (`couplings`)."""
    text = render_terms(op["terms"], printer, context)
    couplings = op.get("couplings")
    if not couplings:
        return text
    prefix = printer.couplings(couplings)
    if len(op["terms"]) > 1 or parse_exact(op["terms"][0]["factor"]).could_extract_minus_sign():
        text = printer.parenthesized(text)
    return printer.join([prefix, text])


def _factor_text(factor):
    text = str(factor)
    return "(" + text + ")" if isinstance(factor, sp.Add) else text


# Documents


def symmetry_text(coefficient):
    """Text of a coefficient's flavor symmetry (format 0.2): the shapes
    of each kept shape tuple, see `invariants.symmetry_text`."""
    symmetry = coefficient["symmetry"]
    return invariant_symmetry_text(
        symmetry["groups"], symmetry["shapes"], symmetry["complete"]
    )


def content_name(content, model):
    parts = []
    for field, exponent in content.items():
        name = model.field_id(field) + ("bar" if field.is_conjugate else "")
        parts.append(name + (str(exponent) if exponent > 1 else ""))
    return "".join(parts)


def operator_id(terms, symmetry=None):
    """Content hash of the terms and the coefficient's flavor symmetry
    (operators with one monomial may differ only by the latter)."""
    canonical = json.dumps(
        {"terms": terms, "symmetry": symmetry}, sort_keys=True, separators=(",", ":")
    )
    return "op:" + hashlib.sha256(canonical.encode()).hexdigest()[:16]


def _coefficient(slot_list, groups, invariant, flavored, name):
    """The coefficient entry of an operator: with statistics imposed
    (`invariant` not None), C = P_S C for the shapes S of the invariant
    (`invariants`), only the groups of identical slots with flavors
    listed."""
    labels = {slot.position: slot.flavor_index for slot in slot_list}
    indices = [labels[p] for p in sorted(labels) if flavored(slot_list[p])]
    if invariant is None:
        n_components = 1
        for slot in slot_list:
            n_components *= slot.field.number_of_flavors
        symmetry = {"groups": [], "shapes": [[]], "complete": True}
    else:
        n_components = invariant.n_flavor_components
        kept = [
            n for n, group in enumerate(groups)
            if slot_list[group[0]].field.number_of_flavors > 1
        ]
        symmetry = {
            "groups": [[labels[p] for p in groups[n]] for n in kept],
            "shapes": [[list(shapes[n]) for n in kept] for shapes in invariant.shapes],
            "complete": bool(invariant.complete),
        }
    return {
        "name": name,
        "indices": indices,
        "symmetry": symmetry,
        "n_components": n_components,
        "reality": None,
    }


def _class_operators(items):
    """[(lorentz, gauge, slot_list, groups, invariant)] of a class
    (`invariant` None without statistics)."""
    from basisgen.explicit_basis import ContentOperators

    out = []
    for item in items:
        if isinstance(item, ContentOperators):
            reduction = item.reduction
            for invariant in item.invariants:
                a, b = invariant.representative
                lorentz = reduction.basis[a][1]
                out.append((
                    lorentz, reduction.gauge[b], lorentz.slot_list,
                    reduction.groups, invariant,
                ))
            continue
        groups = item.slot_list.identical_slot_groups()
        if item.sectors is None:
            for lorentz in item.lorentz:
                for gauge in item.gauge:
                    out.append((lorentz, gauge, item.slot_list, groups, None))
            continue
        for invariant in item.invariants:
            a, b = invariant.representative
            out.append((item.lorentz[a], item.gauge[b], item.slot_list, groups, invariant))
    return out


def _options_entry(options):
    out = {}
    for key, value in (options or {}).items():
        if hasattr(value, "value"):
            value = value.value
        if key == "scheme":
            continue
        if key == "max_dimension":
            value = _rational_text(value)
        out[key] = value
    return out


def _conventions(scheme):
    return {
        "gamma": "antisymmetrized",
        "derivatives": "symmetrized",
        "gamma5": scheme.gamma5.value,
        "charge_conjugation": {"eta": scheme.eta, "epsilon": scheme.epsilon},
        "levi_civita": "symbolic",
    }


def basis_fields(basis, eft=None):
    if eft is not None:
        return list(eft.fields)
    fields = []
    for operator, _ in basis:
        for field in operator.content:
            if field not in fields:
                fields.append(field)
    return fields


def to_document(basis, eft=None, options=None, generator=None, hermiticity=None):
    """The document of an `ExplicitBasis` (see the module docstring).

    `eft` and `options` default to those recorded by `explicit_operators`.
    With `hermiticity` (needs a basis modulo IBP), operators of
    self-conjugate classes are replaced by hermitian combinations and every
    operator gets its `hermiticity` entry (see `hermiticity`). By default,
    `hermiticity` is that of the options (false if they have none).
    """
    from basisgen.explicit import Scheme

    eft = eft if eft is not None else getattr(basis, "eft", None)
    options = dict(options if options is not None else getattr(basis, "options", {}) or {})
    algebra = None
    if eft is not None:
        algebra = _internal_algebra(eft)
    fields = basis_fields(basis, eft)
    model = ModelBuilder(fields, algebra)
    reduce_statistics = options.get("reduce_statistics", True)
    scheme = options.get("scheme", Scheme.NDR_4D)
    if hermiticity is None:
        hermiticity = options.get("hermiticity", False)
    if hermiticity and not (reduce_statistics and options.get("ibp")):
        raise ValueError("hermiticity needs a basis with ibp=True and reduce_statistics=True")
    if hermiticity:
        from basisgen.reality import real_field_problems

        for problem in real_field_problems(fields):
            raise ValueError(problem)
    keys = {frozenset(operator.content.items()): operator for operator, _ in basis}

    def flavored(slot):
        return not reduce_statistics or slot.field.number_of_flavors > 1

    classes = []
    prefixes = set()
    for (operator, n_derivatives), items in basis.items():
        # unique: fields `a` and `a2` give the classes a2 and (a)^2 one name
        prefix = _identifier(
            content_name(operator.content, model)
            + ("D{}".format(n_derivatives) if n_derivatives else ""),
            prefixes,
        )
        prefixes.add(prefix)
        if hermiticity:
            entries = _hermitian_entries(operator, items, fields, keys)
        else:
            entries = [
                ([(sp.S.One, lorentz, gauge)], slot_list, groups, invariant, None)
                for lorentz, gauge, slot_list, groups, invariant in _class_operators(items)
            ]
        operators = []
        for number, (combination, slot_list, groups, invariant, herm) in enumerate(entries, 1):
            terms = [
                {
                    "factor": exact(factor),
                    "monomial": monomial(lorentz, gauge, model, not reduce_statistics),
                }
                for factor, lorentz, gauge in combination
            ]
            coefficient = _coefficient(
                slot_list, groups, invariant, flavored, "{}_{}".format(prefix, number)
            )
            if herm is not None:
                herm = dict(herm)
                if "sigma" in herm:
                    labels = {slot.position: slot.flavor_index for slot in slot_list}
                    herm["flavor_map"] = {
                        labels[p]: labels[q]
                        for p, q in enumerate(herm.pop("sigma"))
                        if flavored(slot_list[p])
                    }
                if "conjugate" in herm:
                    herm["conjugate"] = [
                        {
                            "factor": exact(factor),
                            "monomial": monomial(lorentz, gauge, model, not reduce_statistics),
                        }
                        for factor, lorentz, gauge in herm["conjugate"]
                    ]
                if herm["kind"] == "self":
                    # C* = C o flavor_map: real when the map is the identity
                    # (all flavored fields real), complex otherwise
                    identity = all(p == q for p, q in herm["flavor_map"].items())
                    coefficient["reality"] = "real" if identity else "complex"
                else:
                    coefficient["reality"] = "complex"
            operators.append({
                "id": operator_id(terms, coefficient["symmetry"]),
                "coefficient": coefficient,
                "hermiticity": herm,
                "terms": terms,
            })
        classes.append({
            "content": [
                {
                    "field": model.field_id(field),
                    "conjugate": field.is_conjugate,
                    "multiplicity": exponent,
                }
                for field, exponent in operator.content.items()
            ],
            "n_derivatives": n_derivatives,
            "dimension": _rational_text(operator.dimension + n_derivatives),
            "operators": operators,
        })

    options_entry = _options_entry(options)
    options_entry["hermiticity"] = bool(hermiticity)
    if "counterterms" in options_entry:
        options_entry["counterterms"] = _counterterms_entry(options_entry["counterterms"], model)
    document = {
        "format": FORMAT,
        "version": VERSION,
        "generator": generator or _generator(),
        "conventions": _conventions(scheme),
        "model": model.model_entry(),
        "options": options_entry,
        "tensors": dict(sorted(model.tensors.items())),
        "classes": classes,
    }
    if model.joints:  # without the tensors contracted into those on joint indices
        used = used_tensors(document)
        document["tensors"] = {
            name: tensor for name, tensor in document["tensors"].items() if name in used
        }
    return document


def _counterterms_entry(record, model):
    """The counterterm record of `counterterms.counterterm_basis`, with
    document field ids."""

    field_id = model.field_id_of_name

    def gauge_field(entry):
        entry = dict(entry, name=field_id(entry["name"], True))
        if "spurion" in entry:
            entry["spurion"] = field_id(entry["spurion"])
        return entry

    out = dict(record)
    out["spurions"] = [field_id(name) for name in record["spurions"]]
    out["gauge_fields"] = [gauge_field(entry) for entry in record["gauge_fields"]]
    return out


def _kept_class(content, conjugate):
    """Which of a pair of conjugate classes a hermitian Lagrangian keeps:
    the one with fewer conjugate fields, then the first by name."""

    def key(items):
        return (
            sum(n for field, n in items if field.is_conjugate),
            sorted("{}{}".format(field.name, n) for field, n in items),
        )

    return key(content) <= key(conjugate)


def _hermitian_entries(operator, items, fields, keys):
    """[(combination [(factor, lorentz, gauge)], slot_list, groups,
    invariant, hermiticity)] of a class modulo IBP."""
    from basisgen.explicit_basis import ContentOperators
    from basisgen.hermiticity import ContentHermiticity, conjugate_content

    out = []
    for item in items:
        if not isinstance(item, ContentOperators):
            raise ValueError("hermiticity needs a basis modulo IBP")
        reduction = item.reduction
        conjugate = conjugate_content(operator.content, fields)
        if conjugate == dict(operator.content):
            invariants = ContentHermiticity(reduction, item.sectors, fields).hermitian_invariants()
            for invariant in invariants:
                terms = [
                    (factor, reduction.basis[a][1], reduction.gauge[b])
                    for factor, (a, b) in invariant.terms()
                ]
                slot_list = reduction.basis[invariant.representative[0]][1].slot_list
                if invariant.kind == "self":
                    herm = {"kind": "self", "sign": 1, "sigma": invariant.flavor_map}
                else:
                    herm = {
                        "kind": "pair", "keep": invariant.keep, "sigma": invariant.flavor_map,
                        "conjugate": [
                            (factor, reduction.basis[a][1], reduction.gauge[b])
                            for factor, (a, b) in invariant.conjugate
                        ],
                    }
                out.append((terms, slot_list, reduction.groups, invariant, herm))
            continue
        present = frozenset(conjugate.items()) in keys
        keep = not present or _kept_class(
            list(operator.content.items()), list(conjugate.items())
        )
        for lorentz, gauge, slot_list, groups, invariant in _class_operators([item]):
            out.append((
                [(sp.S.One, lorentz, gauge)], slot_list, groups, invariant,
                {"kind": "pair", "keep": keep},
            ))
    return out


def _internal_algebra(eft):
    simple = list(eft.algebra.simple_algebras)[2:]
    if not simple:
        return None
    from basisgen.algebras import SemisimpleAlgebra

    return SemisimpleAlgebra(simple) if len(simple) > 1 else simple[0]


def _generator():
    out = {"name": "basisgen", "version": "2.0.0a1"}
    try:
        import subprocess

        commit = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=pathlib.Path(__file__).parent,
            capture_output=True, text=True, timeout=5,
        ).stdout.strip()
        if commit:
            out["commit"] = commit
    except Exception:
        pass
    return out


# Validation


def load_schema():
    return json.loads(SCHEMA_PATH.read_text())


def schema_errors(doc):
    """Schema violations (empty if jsonschema is not installed)."""
    try:
        import jsonschema
    except ImportError:
        return []
    validator = jsonschema.Draft202012Validator(load_schema())
    return [
        "{}: {}".format("/".join(map(str, error.absolute_path)), error.message)
        for error in validator.iter_errors(doc)
    ]


def _dual(index_type):
    base = index_type.rstrip("*")
    return base if index_type.endswith("*") else base + "*"


def _normal(index_type, real):
    """Adjoint-basis representations are self-dual."""
    base = index_type.rstrip("*")
    return base if base in real else index_type


def check_semantics(doc):
    """Errors that the JSON Schema cannot express (index rules, tensor
    references, coefficient labels)."""
    errors = []
    reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
    real = {rep_id for rep_id, rep in reps.items() if rep["basis"] == "adjoint"}
    fields = {field["name"]: field for field in doc["model"]["fields"]}
    key_of = {rep_id: slot_key(rep) for rep_id, rep in reps.items()}
    tensors = doc["tensors"]
    reduced = doc.get("options", {}).get("reduce_statistics", True)
    factor_ids = {factor["id"] for factor in doc["model"]["gauge"]["factors"]}

    for name, tensor in tensors.items():
        for index_type in tensor["indices"]:
            if index_type.rstrip("*") not in reps:
                errors.append("%s: unknown index type %s" % (name, index_type))
        for key, _ in tensor.get("components", []):
            if len(key) != len(tensor["indices"]):
                errors.append("%s: component %s has the wrong rank" % (name, key))
    abelian_ids = {factor["id"] for factor in doc["model"]["gauge"].get("abelian", [])}
    for field in doc["model"]["fields"]:
        factor = field.get("gauge_factor")
        if factor is None:
            continue
        if factor not in factor_ids | abelian_ids:
            errors.append("field %s: unknown gauge factor %s" % (field["name"], factor))
        for index_type in field["gauge"]:
            rep = reps.get(index_type.rstrip("*"))
            if rep is not None and representation_factors(rep) != [factor]:
                errors.append(
                    "field %s: gauge field of the factor %s with an index of %s"
                    % (field["name"], factor, ", ".join(representation_factors(rep)))
                )
    for rep in reps.values():
        for tensor in _representation_tensors(rep):
            if tensor not in tensors:
                errors.append("representation %s: unknown tensor %s" % (rep["id"], tensor))
        for factor in representation_factors(rep):
            if factor not in factor_ids:
                errors.append("representation %s: unknown factor %s" % (rep["id"], factor))
        if "factors" not in rep:
            continue
        parts = [reps.get(part) for part in rep["product"]]
        if None in parts or any("factors" in part for part in parts):
            errors.append("representation %s: unknown representations in its product" % rep["id"])
            continue
        if [part["factor"] for part in parts] != rep["factors"] or len(set(rep["factors"])) < 2:
            errors.append("representation %s: its factors are not those of its product" % rep["id"])
        dimension = 1
        for part in parts:
            dimension *= part["dimension"]
        if dimension != rep["dimension"]:
            errors.append("representation %s: wrong dimension" % rep["id"])
        if set(rep.get("generators", rep["factors"])) != set(rep["factors"]):
            errors.append("representation %s: generators of other factors" % rep["id"])
        expected = [part["id"] + "*" for part in parts] + [rep["id"]]
        if tensors.get(rep["intertwiner"], {}).get("indices") != expected:
            errors.append("representation %s: the indices of its intertwiner are not %s"
                          % (rep["id"], expected))
    global_ids = {entry["id"] for entry in doc["model"].get("global_indices", [])}
    for field in fields.values():
        for index_type in field["gauge"]:
            if index_type.rstrip("*") not in reps:
                errors.append("field %s: unknown representation %s" % (field["name"], index_type))
        factors = [
            factor for index_type in field["gauge"] if index_type.rstrip("*") in reps
            for factor in representation_factors(reps[index_type.rstrip("*")])
        ]
        if len(factors) != len(set(factors)):
            errors.append("field %s: several indices of one factor" % field["name"])
        for index_type in field.get("global", []):
            if index_type not in global_ids:
                errors.append("field %s: unknown global index %s" % (field["name"], index_type))

    ids = set()
    names = set()
    for cls in doc["classes"]:
        for op in cls["operators"]:
            where = op["coefficient"]["name"]
            if op["id"] in ids:
                errors.append("%s: repeated operator id" % where)
            ids.add(op["id"])
            if where in names:
                errors.append("%s: repeated coefficient name" % where)
            names.add(where)
            conjugate = (op.get("hermiticity") or {}).get("conjugate", [])
            for term in op["terms"] + conjugate:
                errors += _monomial_errors(
                    where, term["monomial"], op, fields, tensors, key_of, real, reduced
                )
    return errors


def _monomial_errors(where, monomial, op, fields, tensors, key_of, real, reduced):
    errors = []
    slots = monomial["slots"]
    lorentz = Counter()
    for slot in slots:
        lorentz.update(slot.get("indices", []) + slot.get("derivatives", []))
    for bilinear in monomial["bilinears"]:
        lorentz.update(bilinear["gamma"])
    for epsilon in monomial["epsilons"]:
        lorentz.update(epsilon)
    for label, count in lorentz.items():
        if count != 2:
            errors.append("%s: Lorentz label %s appears %d times" % (where, label, count))

    gauge, global_labels = {}, {}
    for position, slot in enumerate(slots):
        if slot["field"] not in fields:
            errors.append("%s: unknown field %s" % (where, slot["field"]))
            continue
        field = fields[slot["field"]]
        # labels by factor, or by representation for a joint index
        by_factor = {key_of[r.rstrip("*")]: r for r in field["gauge"] if r.rstrip("*") in key_of}
        if set(slot.get("gauge", {})) != set(by_factor):
            errors.append("%s: slot %d has the wrong gauge factors" % (where, position))
        expected = {"vector": 1, "field_strength": 2, "gauge_field": 1}.get(field["lorentz"], 0)
        if len(slot.get("indices", [])) != expected or (not expected and "indices" in slot):
            errors.append("%s: slot %d field indices" % (where, position))
        if reduced and (field["flavors"] > 1) != ("flavor" in slot):
            errors.append("%s: slot %d flavor label" % (where, position))
        if set(slot.get("global", {})) != set(field.get("global", [])):
            errors.append("%s: slot %d has the wrong global indices" % (where, position))
        for index_type, label in slot.get("global", {}).items():
            global_labels.setdefault(label, []).append(index_type)
        for factor, label in slot.get("gauge", {}).items():
            if factor not in by_factor:
                continue
            index_type = by_factor[factor]
            if slot["conjugate"]:
                index_type = _dual(index_type)
            gauge.setdefault(label, []).append(("field", index_type))
    for factor in monomial["gauge"]:
        if factor["tensor"] not in tensors:
            errors.append("%s: unknown tensor %s" % (where, factor["tensor"]))
            continue
        types = tensors[factor["tensor"]]["indices"]
        if len(types) != len(factor["indices"]):
            errors.append("%s: %s has the wrong number of indices" % (where, factor["tensor"]))
        for label, index_type in zip(factor["indices"], types):
            gauge.setdefault(label, []).append(("tensor", index_type))
    for label, ends in gauge.items():
        if len(ends) != 2:
            errors.append("%s: gauge label %s appears %d times" % (where, label, len(ends)))
            continue
        # a tensor index has the type of the field index it contracts with;
        # two fields (or two tensors) contract when their types are dual
        (kind_a, type_a), (kind_b, type_b) = ends
        if kind_a == kind_b:
            type_a = _dual(type_a)
        if _normal(type_a, real) != _normal(type_b, real):
            errors.append("%s: gauge label %s joins %s and %s" % (where, label, ends[0], ends[1]))

    for label, types in global_labels.items():
        if len(types) != 2 or types[0] != types[1]:
            errors.append("%s: global label %s joins %s" % (where, label, types))

    expected = {"bar": (True, False), "C": (False, False), "Cbar": (True, True)}
    for bilinear in monomial["bilinears"]:
        left, right = slots[bilinear["left"]], slots[bilinear["right"]]
        if (left["conjugate"], right["conjugate"]) != expected[bilinear["kind"]]:
            errors.append("%s: bilinear kind does not match conjugations" % where)
        for position in (bilinear["left"], bilinear["right"]):
            if fields.get(slots[position]["field"], {}).get("statistics") != "fermion":
                errors.append("%s: bilinear of a boson" % where)

    flavors = [slot["flavor"] for slot in slots if "flavor" in slot]
    if flavors != op["coefficient"]["indices"]:
        errors.append("%s: coefficient indices %s != slot flavors %s"
                      % (where, op["coefficient"]["indices"], flavors))
    errors += _symmetry_errors(op, slots, fields, where)
    return errors


def _symmetry_errors(op, slots, fields, where):
    """The coefficient's symmetry (format 0.2): groups of labels of slots
    of one field, one shape per group partitioning it, and `n_components`
    the sum over the kept shape tuples."""
    from basisgen.statistics_reduction import gl_dimension

    coefficient = op["coefficient"]
    symmetry = coefficient["symmetry"]
    field_of = {
        slot["flavor"]: (slot["field"], slot["conjugate"]) for slot in slots if "flavor" in slot
    }
    errors = []
    grouped = set()
    for group in symmetry["groups"]:
        if any(label not in field_of for label in group) or len({field_of[l] for l in group}) != 1:
            errors.append("%s: symmetry group %s is not a set of slots of one field" % (where, group))
            return errors
        grouped.update(group)
    kept = [tuple(tuple(shape) for shape in shapes) for shapes in symmetry["shapes"]]
    if len(set(kept)) != len(kept):
        errors.append("%s: repeated shapes" % where)
    n_flavors = {name: field.get("flavors", 1) for name, field in fields.items()}
    rest = 1
    for label, (field, _) in field_of.items():
        if label not in grouped:
            rest *= n_flavors.get(field, 1)
    total = 0
    for shapes in symmetry["shapes"]:
        if len(shapes) != len(symmetry["groups"]):
            errors.append("%s: %s has not one shape per group" % (where, shapes))
            return errors
        product = rest
        for group, shape in zip(symmetry["groups"], shapes):
            if sum(shape) != len(group) or list(shape) != sorted(shape, reverse=True):
                errors.append("%s: shape %s does not partition %s" % (where, shape, group))
                return errors
            product *= gl_dimension(tuple(shape), n_flavors.get(field_of[group[0]][0], 1))
        total += product
    if total != coefficient["n_components"]:
        errors.append("%s: n_components %d != %d from the shapes" % (where, coefficient["n_components"], total))
    return errors


def validate(doc):
    """Schema and semantic errors of a document (empty list if valid)."""
    errors = schema_errors(doc)
    if errors:
        return errors
    return check_semantics(doc)


# Loading


class Document:
    """A loaded document, with printers.

    `classes` and `tensors` are those of the JSON document; `doc` is the
    whole dict.
    """

    def __init__(self, doc):
        if doc.get("format") != FORMAT:
            raise ValueError("not a BasisGen operator document")
        major_minor = doc.get("version", "").split(".")[:2]
        if major_minor != VERSION.split(".")[:2]:
            raise ValueError("unsupported version %s" % doc.get("version"))
        self.doc = doc
        self.context = RenderContext.of_document(doc)

    @property
    def classes(self):
        return self.doc["classes"]

    @property
    def tensors(self):
        return self.doc["tensors"]

    def operators(self):
        for cls in self.classes:
            for op in cls["operators"]:
                yield cls, op

    def count(self):
        return sum(len(cls["operators"]) for cls in self.classes)

    def count_parameters(self):
        return sum(op["coefficient"]["n_components"] for _, op in self.operators())

    def validate(self):
        return validate(self.doc)

    def expressions(self, printer=None):
        """[(operator text, flavor symmetry text)] of all operators."""
        from basisgen.printers import TextPrinter

        printer = printer or TextPrinter()
        return [
            (render_operator(op, printer, self.context), symmetry_text(op["coefficient"]))
            for _, op in self.operators()
        ]

    def class_header(self, cls):
        content = " ".join(
            "{}{}{}".format(
                self.context.display[item["field"]],
                "*" if item["conjugate"] else "",
                "^{}".format(item["multiplicity"]) if item["multiplicity"] > 1 else "",
            )
            for item in cls["content"]
        )
        n = cls["n_derivatives"]
        return content + {0: "", 1: " D"}.get(n, " D^{}".format(n))

    def to_text(self, printer=None):
        from basisgen.printers import TextPrinter

        printer = printer or TextPrinter()
        blocks = []
        for cls in self.classes:
            lines = ["== {} ==".format(self.class_header(cls))]
            for op in cls["operators"]:
                kept, conjugate = _pair_role(op)
                line = "   " + render_operator(op, printer, self.context)
                if kept:
                    line += " + h.c."
                symmetry = symmetry_text(op["coefficient"])
                if symmetry:
                    line += "   [{}]".format(symmetry)
                if conjugate:
                    line += "   (the h.c. of a kept operator)"
                lines.append(line)
            blocks.append("\n".join(lines))
        return "\n\n".join(blocks)

    def to_latex(self):
        from basisgen.printers import LatexPrinter

        printer = LatexPrinter()
        blocks = []
        for cls in self.classes:
            lines = ["%% == {} ==".format(self.class_header(cls))]
            for op in cls["operators"]:
                kept, conjugate = _pair_role(op)
                line = render_operator(op, printer, self.context)
                line += (r" + \mathrm{h.c.}" if kept else "") + r" \\"
                symmetry = symmetry_text(op["coefficient"])
                if symmetry:
                    line += "  % flavor symmetry: " + symmetry
                if conjugate:
                    line += "  % the h.c. of a kept operator"
                lines.append(line)
            blocks.append("\n".join(lines))
        return "\n\n".join(blocks)

    def to_json(self, indent=None):
        return json.dumps(self.doc, indent=indent, ensure_ascii=False)


def _pair_role(op):
    """(kept 'pair' operator, written C O + h.c.; 'pair' operator whose
    conjugate is the kept one) from the operator's hermiticity entry."""
    hermiticity = op.get("hermiticity") or {}
    if hermiticity.get("kind") != "pair":
        return False, False
    keep = hermiticity.get("keep", True)
    return keep, not keep


def from_document(source):
    """A `Document` from a dict, JSON text or a path to a JSON file."""
    if isinstance(source, Document):
        return source
    if isinstance(source, dict):
        return Document(source)
    if isinstance(source, pathlib.Path) or (
        isinstance(source, str) and not source.lstrip().startswith("{")
    ):
        source = pathlib.Path(source).read_text()
    return Document(json.loads(source))


# Invariance of the tensor table


def _generator_matrices(doc, index_type):
    """{factor id: [M^A]} such that a tensor index of this type is
    invariant under the factor iff sum_i c_..i.. M^A_ij = 0 (None for
    weight-basis representations)."""
    reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
    rep = reps[index_type.rstrip("*")]
    dual = index_type.endswith("*")
    tensors = doc["tensors"]
    if rep["basis"] == "adjoint":
        f = tensors[rep["structure_constants"]]
        size = rep["dimension"]
        matrices = [sp.zeros(size, size) for _ in range(size)]
        for (a, b, c), value in f["components"]:
            matrices[a][b, c] += -sp.I * parse_exact(value)
        return {rep["factor"]: matrices}
    if rep["basis"] != "generators":
        return None
    out = {}
    for factor, entry in representation_generators(rep).items():
        generators = tensors[entry["tensor"]]
        scale = parse_exact(entry["scale"])
        size = rep["dimension"]
        n_adjoint = 1 + max(key[0] for key, _ in generators["components"])
        matrices = [sp.zeros(size, size) for _ in range(n_adjoint)]
        for (a, i, j), value in generators["components"]:
            matrices[a][i, j] += scale * parse_exact(value)
        if dual:
            matrices = [-m.conjugate() for m in matrices]
        out[factor] = matrices
    return out


def _exact_numbers(values):
    """(the numbers converted, whether one of them vanishes): with the
    arithmetic of `RADICALS` if all are sums of square roots of rationals,
    else as they are, with sympy's."""
    try:
        return [RADICALS.from_sympy(sp.sympify(value)) for value in values], lambda value: not value
    except CoercionFailed:
        return list(values), lambda value: sp.simplify(value) == 0


def _varies(values, acting):
    """Whether sum_k sum_i c_..i.. (M_k)_ij != 0, with i at the place k of
    the keys of `values`, for `acting` = [(k, M_k)]."""
    entries = [
        (k, row, column, entry)
        for k, matrix in acting
        for row, columns in sparse_rows(matrix).items()
        for column, entry in columns
    ]
    numbers, vanishes = _exact_numbers(list(values.values()) + [entry[3] for entry in entries])
    rows = {}
    for (k, row, column, _), entry in zip(entries, numbers[len(values):]):
        rows.setdefault((k, row), []).append((column, entry))
    variation = {}
    for key, value in zip(values, numbers):
        for k, _ in acting:
            for j, entry in rows.get((k, key[k]), ()):
                new = key[:k] + (j,) + key[k + 1:]
                variation[new] = variation.get(new, 0) + value * entry
    return not all(vanishes(value) for value in variation.values())


def invariance_errors(doc):
    """Tensors of the table that are not invariant under the generators of
    the document's representations."""
    reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
    errors = []
    generators = {}  # by index type
    for name, tensor in doc["tensors"].items():
        if tensor["kind"] == "generators":
            continue  # invariance of T^A_ij needs the adjoint index too; skip
        values = {tuple(key): parse_exact(value) for key, value in tensor["components"]}
        for kind in tensor["indices"]:
            if kind not in generators:
                generators[kind] = _generator_matrices(doc, kind)
        per_index = [generators[t] for t in tensor["indices"]]
        if any(m is None for m in per_index):
            continue
        factors = [
            f for t in tensor["indices"] for f in representation_factors(reps[t.rstrip("*")])
        ]
        joint = any("factors" in reps[t.rstrip("*")] for t in tensor["indices"])
        if len(set(factors)) != 1 and not joint:
            errors.append("%s: indices of several factors" % name)
            continue
        for factor in dict.fromkeys(factors):
            acting = [(k, m[factor]) for k, m in enumerate(per_index) if factor in m]
            for a in range(len(acting[0][1])):
                if _varies(values, [(k, matrices[a]) for k, matrices in acting]):
                    errors.append("%s: not invariant under generator %d%s" % (
                        name, a, " of %s" % factor if joint else ""))
                    break
    return errors


def _representation_tensors(rep):
    """The ids of the tensors a representation entry refers to."""
    out = [entry["tensor"] for entry in representation_generators(rep).values()]
    out += [rep[key] for key in ("structure_constants", "intertwiner") if key in rep]
    return out


def used_tensors(doc):
    """The ids of the tensors of the document's monomials and
    representations."""
    used = set()
    for rep in doc["model"]["representations"]:
        used.update(_representation_tensors(rep))
    for cls in doc["classes"]:
        for op in cls["operators"]:
            for term in op["terms"] + (op.get("hermiticity") or {}).get("conjugate", []):
                used.update(entry["tensor"] for entry in term["monomial"]["gauge"])
    return used


def select_classes(doc, keep):
    """A copy of `doc` with the classes for which `keep(cls)` holds, and
    only the tensors they (or the representations) use."""
    out = dict(doc, classes=[cls for cls in doc["classes"] if keep(cls)])
    used = used_tensors(out)
    out["tensors"] = {name: t for name, t in doc["tensors"].items() if name in used}
    return out
