"""4D numerical evaluation of document monomials and of the FeynRules text
written for them (test-only, needs numpy).

Both are evaluated on the same random field configuration: every field
occurrence (field, conjugation, flavor label) gets a random tensor for each
number of derivatives, with general (non-symmetric) derivative indices, so
that symmetrized derivatives (document) and nested DC / DSym (FeynRules)
are compared exactly. Formal gauge fields (BMHV counterterms) are
covariant symmetrized jets D_(mu_1 ... D_mu_n A_nu): they get derivative
indices that commute, so that the `DSym`, `DC` or `del` of each term of
their FeynRules text (one term per index on the field) is the stored
symmetric jet; the field's own index is not symmetric with them, so
unsymmetrized jets are caught. Chiral fields are projected (FeynRules' chiral
classes carry their projector). Fermions are distinct occurrences
(distinct flavor labels); their Grassmann order is tracked by sorting.

The FeynRules side assumes bar(psi^c) = psi^T C, psi^c = C psibar^T.
"""

import functools
import itertools
import math
import re

import numpy as np

from basisgen.serialization import field_gauge_keys, parse_exact

METRIC = np.diag([1.0, -1.0, -1.0, -1.0]).astype(complex)
_s = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
      np.array([[1, 0], [0, -1]])]
_z = np.zeros((2, 2))
GAMMA_UP = np.array(
    [np.block([[_z, s], [sb, _z]]) for s, sb in zip(_s, [_s[0]] + [-x for x in _s[1:]])],
    dtype=complex,
)
GAMMA = np.einsum("mn,nab->mab", METRIC, GAMMA_UP)  # lower index
GAMMA5 = 1j * GAMMA_UP[0] @ GAMMA_UP[1] @ GAMMA_UP[2] @ GAMMA_UP[3]
PROJ = {"L": (np.eye(4) - GAMMA5) / 2, "R": (np.eye(4) + GAMMA5) / 2}
C_MATRIX = 1j * GAMMA_UP[2] @ GAMMA_UP[0]


def levi_civita(n):
    out = np.zeros((n,) * n)
    for p in itertools.permutations(range(n)):
        inversions = sum(p[i] > p[j] for i, j in itertools.combinations(range(n), 2))
        out[p] = (-1) ** inversions
    return out


EPS4 = levi_civita(4)


def _sign(p):
    return (-1) ** sum(p[i] > p[j] for i, j in itertools.combinations(range(len(p)), 2))


@functools.lru_cache(maxsize=None)
def gamma_product(k, antisymmetrized=True):
    """Tensor [mu1..muk, a, b] of gamma_mu1...gamma_muk (lower indices)."""
    def chain(order):
        out = np.zeros((4,) * k + (4, 4), dtype=complex)
        for mus in itertools.product(range(4), repeat=k):
            m = np.eye(4, dtype=complex)
            for mu in mus:
                m = m @ GAMMA[mu]
            out[mus] = m
        return np.transpose(out, list(order) + [k, k + 1])

    if not antisymmetrized:
        return chain(range(k))
    out = sum(_sign(p) * chain(np.argsort(p)) for p in itertools.permutations(range(k)))
    return out / math.factorial(k)


# Tensor networks: lists of (array, labels); Lorentz labels are ('L', name)


DELTA = "IndexDelta"  # the array of a Kronecker delta of two gauge labels


def contract(factors):
    """Full contraction; repeated Lorentz labels go through the metric, and
    a Kronecker delta (`DELTA`) identifies its two labels."""
    alias = {}

    def resolve(label):
        while label in alias:
            label = alias[label]
        return label

    for array, labels in factors:
        if isinstance(array, str) and array == DELTA:
            first, second = map(resolve, labels)
            if first != second:
                alias[second] = first
    factors = [
        (array, [resolve(label) for label in labels]) for array, labels in factors
        if not (isinstance(array, str) and array == DELTA)
    ]
    arrays, subscripts = [], []
    letters = iter("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
    seen = {}
    lorentz_count = {}
    for array, labels in factors:
        sub = ""
        for label in labels:
            if label[0] == "L":
                n = lorentz_count.get(label, 0)
                lorentz_count[label] = n + 1
                key = (label, n)
            else:
                key = label
            if key not in seen:
                seen[key] = next(letters)
            sub += seen[key]
        arrays.append(array)
        subscripts.append(sub)
    for label, n in lorentz_count.items():
        if n != 2:
            raise ValueError("Lorentz label %s appears %d times" % (label, n))
        arrays.append(np.linalg.inv(METRIC))
        subscripts.append(seen[(label, 0)] + seen[(label, 1)])
    counts = {}
    for sub in subscripts:
        for ch in sub:
            counts[ch] = counts.get(ch, 0) + 1
    for ch, n in counts.items():
        if n != 2:
            raise ValueError("label appears %d times" % n)
    return complex(np.einsum(",".join(subscripts) + "->", *arrays, optimize="greedy"))


class FieldStore:
    """Random tensors of field occurrences of a document's model."""

    def __init__(self, doc, seed=0):
        self.rng = np.random.default_rng(seed)
        self.fields = {f["name"]: f for f in doc["model"]["fields"]}
        reps = {r["id"]: r for r in doc["model"]["representations"]}
        self.factor_order = [f["id"] for f in doc["model"]["gauge"]["factors"]]
        self.gauge_dims = {}
        global_dims = {entry["id"]: entry["dimension"] for entry in doc["model"].get("global_indices", [])}
        self.global_dims = {
            name: [(g, global_dims[g]) for g in field.get("global", [])]
            for name, field in self.fields.items()
        }
        for name, field in self.fields.items():
            # (factor, or representation of a joint index; dimension)
            self.gauge_dims[name] = [
                (key, reps[index_type.rstrip("*")]["dimension"])
                for key, index_type in field_gauge_keys(field, reps)
            ]
        self.cache = {}

    def value(self, field, conjugate, flavor, n_derivatives, ordinal=None):
        """Array with axes: derivatives (outermost first), vector or F
        indices, spin, gauge (factor order). Fermions also depend on their `ordinal`, the
        position in the Grassmann order of the monomial: both sides write
        fermions in the same order, so this compares the multilinear forms
        (identical fermion fields do not collapse)."""
        key = (field, conjugate, flavor, n_derivatives, ordinal)
        if key in self.cache:
            return self.cache[key]
        info = self.fields[field]
        shape = [4] * n_derivatives
        strength = info["lorentz"] == "field_strength"
        if strength:
            shape += [4, 4]
        if info["lorentz"] in ("vector", "gauge_field"):
            shape += [4]
        spinor = info["statistics"] == "fermion"
        if spinor:
            shape += [4]
        shape += [d for _, d in self.gauge_dims[field]]
        shape += [d for _, d in self.global_dims[field]]
        value = self.rng.normal(size=shape) + 1j * self.rng.normal(size=shape)
        if strength:
            value = value - np.swapaxes(value, n_derivatives, n_derivatives + 1)
        if info["lorentz"] == "gauge_field":
            value = _symmetrized(value, n_derivatives)
        if spinor and info["lorentz"] in ("spinor_L", "spinor_R"):
            chirality = info["lorentz"][-1]
            axis = n_derivatives
            if conjugate:  # psibar P_-X = psibar
                projector = PROJ["R" if chirality == "L" else "L"]
                value = np.moveaxis(np.tensordot(value, projector, axes=([axis], [0])), -1, axis)
            else:
                projector = PROJ[chirality]
                value = np.moveaxis(np.tensordot(projector, value, axes=([1], [axis])), 0, axis)
        self.cache[key] = value
        return value


def _symmetrized(value, n):
    if n < 2:
        return value
    out = sum(
        np.transpose(value, list(p) + list(range(n, value.ndim)))
        for p in itertools.permutations(range(n))
    )
    return out / math.factorial(n)


def _cc_left(value, axis):
    """(psi^T C)_s from psi_t."""
    return np.moveaxis(np.tensordot(value, C_MATRIX, axes=([axis], [0])), -1, axis)


def _cc_right(value, axis):
    """(C psibar^T)_s from psibar_t."""
    return np.moveaxis(np.tensordot(C_MATRIX, value, axes=([1], [axis])), 0, axis)


def _grassmann_sign(order):
    keys = sorted(range(len(order)), key=lambda i: repr(order[i]))
    if len(set(map(repr, order))) != len(order):
        raise ValueError("repeated fermion occurrence")
    return _sign(keys)


# Documents


def evaluate_monomial(monomial, doc, store):
    tensors = doc["tensors"]
    reps = {r["id"]: r for r in doc["model"]["representations"]}
    factors = []
    order = []
    spins = {}
    ordinals = {}
    counter = itertools.count()
    for b in monomial["bilinears"]:
        ordinals[b["left"]], ordinals[b["right"]] = len(ordinals), len(ordinals) + 1
        spins[b["left"]] = ("S", "l%d" % next(counter))
        spins[b["right"]] = ("S", "r%d" % next(counter))

    for position, slot in enumerate(monomial["slots"]):
        derivatives = slot.get("derivatives", [])
        value = store.value(slot["field"], slot["conjugate"], slot.get("flavor"),
                            len(derivatives), ordinals.get(position))
        gauge_field = store.fields[slot["field"]]["lorentz"] == "gauge_field"
        # a gauge field's index is symmetrized with its derivatives
        value = _symmetrized(value, len(derivatives) + gauge_field)
        labels = [("L", d) for d in derivatives] + [("L", i) for i in slot.get("indices", [])]
        if position in spins:
            labels.append(spins[position])
        gauge = slot.get("gauge", {})
        labels += [("G", gauge[key]) for key, _ in store.gauge_dims[slot["field"]] if key in gauge]
        labels += [("H", slot["global"][g]) for g, _ in store.global_dims[slot["field"]]]
        factors.append((value, labels))

    for b in monomial["bilinears"]:
        left, right = spins[b["left"]], spins[b["right"]]
        k = len(b["gamma"])
        projector = PROJ[b["projector"]]
        gamma = gamma_product(k)
        if "other_projector" in b:  # P_Y next to the other field
            other = PROJ[b["other_projector"]]
            if b["kind"] == "Cbar":
                gamma = np.einsum("...ab,bc->...ac", gamma, other)
            else:
                gamma = np.einsum("ab,...bc->...ac", other, gamma)
        if b["kind"] == "Cbar":
            matrix = np.einsum("ab,...bc->...ac", projector, gamma)
        else:
            matrix = np.einsum("...ab,bc->...ac", gamma, projector)
        if b["kind"] == "C":  # psi_l^T C: transform the left spinor
            matrix = np.einsum("ab,...bc->...ac", C_MATRIX, matrix)
        if b["kind"] == "Cbar":
            matrix = np.einsum("...ab,bc->...ac", matrix, C_MATRIX)
        factors.append((matrix, [("L", g) for g in b["gamma"]] + [left, right]))
        for p in (b["left"], b["right"]):
            s = monomial["slots"][p]
            order.append((s["field"], s["conjugate"], s.get("flavor")))
    for epsilon in monomial["epsilons"]:
        factors.append((EPS4, [("L", l) for l in epsilon]))
    for entry in monomial["gauge"]:
        tensor = tensors[entry["tensor"]]
        dims = [reps[t.rstrip("*")]["dimension"] for t in tensor["indices"]]
        array = np.zeros(dims, dtype=complex)
        for key, value in tensor["components"]:
            array[tuple(key)] = complex(parse_exact(value))
        factors.append((array, [("G", l) for l in entry["indices"]]))
    return order, contract(factors)


def evaluate_operator(op, doc, store):
    """(fermion orders of the terms, value)."""
    orders, total = [], 0
    for term in op["terms"]:
        order, value = evaluate_monomial(term["monomial"], doc, store)
        orders.append(order)
        total += complex(parse_exact(term["factor"])) * value
    return orders, total


# FeynRules text


_TOKEN = re.compile(r"\s*(?:(\d+)|([A-Za-z][A-Za-z0-9]*)|(\S))")


def tokenize(text):
    out, position = [], 0
    while position < len(text):
        match = _TOKEN.match(text, position)
        if not match:
            break
        number, name, symbol = match.groups()
        if number:
            out.append(("num", int(number)))
        elif name:
            out.append(("name", name))
        elif symbol:
            out.append(("sym", symbol))
        position = match.end()
    return out


class Parser:
    """Mathematica subset: sums, products (*), Dot (.), powers, calls
    f[...], lists {...}, numbers, I."""

    def __init__(self, text):
        self.tokens = tokenize(text)
        self.i = 0

    def peek(self):
        return self.tokens[self.i] if self.i < len(self.tokens) else (None, None)

    def take(self, symbol=None):
        token = self.peek()
        if symbol is not None and token != ("sym", symbol):
            raise ValueError("expected %s, got %s" % (symbol, token))
        self.i += 1
        return token

    def parse(self):
        node = self.sum()
        if self.i != len(self.tokens):
            raise ValueError("trailing tokens: %s" % self.tokens[self.i:])
        return node

    def sum(self):
        terms = [self.signed()]
        while self.peek() in (("sym", "+"), ("sym", "-")):
            sign = self.take()[1]
            node = self.product()
            terms.append(node if sign == "+" else ("neg", node))
        return ("plus", terms) if len(terms) > 1 else terms[0]

    def signed(self):
        if self.peek() == ("sym", "-"):
            self.take()
            return ("neg", self.product())
        return self.product()

    def product(self):
        factors = [self.dot()]
        while self.peek() in (("sym", "*"), ("sym", "/")):
            op = self.take()[1]
            node = self.dot()
            factors.append(node if op == "*" else ("inv", node))
        return ("times", factors) if len(factors) > 1 else factors[0]

    def dot(self):
        factors = [self.atom()]
        while self.peek() == ("sym", "."):
            self.take()
            factors.append(self.atom())
        return ("dot", factors) if len(factors) > 1 else factors[0]

    def atom(self):
        kind, value = self.take()
        if kind == "num":
            node = ("num", value)
        elif kind == "name":
            if self.peek() == ("sym", "["):
                self.take("[")
                args = []
                while self.peek() != ("sym", "]"):
                    args.append(self.sum())
                    if self.peek() == ("sym", ","):
                        self.take()
                self.take("]")
                node = ("call", value, args)
            else:
                node = ("name", value)
        elif value == "(":
            node = self.sum()
            self.take(")")
        elif value == "{":
            items = []
            while self.peek() != ("sym", "}"):
                items.append(self.sum())
                if self.peek() == ("sym", ","):
                    self.take()
            self.take("}")
            node = ("list", items)
        else:
            raise ValueError("unexpected %s" % value)
        if self.peek() == ("sym", "^"):
            self.take()
            node = ("pow", node, self.atom())
        return node


def parse_gauge_file(text):
    """{name: array} from `replacegaugedata = {name -> SparseArray[...]}`."""
    out = {}
    for match in re.finditer(r"(\w+) -> SparseArray\[\{(.*?)\}, \{([\d, ]+)\}\]", text):
        name, rules, dims = match.groups()
        array = np.zeros([int(d) for d in dims.split(",")], dtype=complex)
        for key, value in re.findall(r"\{([\d, ]+)\} -> ([^,}]+)", rules):
            value = value.replace("Sqrt[", "sqrt(").replace("]", ")")
            index = tuple(int(k) - 1 for k in key.split(","))
            array[index] = complex(parse_exact_mathematica(value))
        out[name] = array
    return out


def gauge_arrays(writer):
    """{name: array} of the gauge data of a `feynrules.ModelWriter`."""
    return parse_gauge_file(",\n".join("{} -> {}".format(k, v) for k, v in writer.gauge_data().items()))


@functools.lru_cache(maxsize=None)
def parse_exact_mathematica(text):
    import sympy

    return sympy.sympify(text.replace("^", "**"), locals={"I": sympy.I})


class _Term:
    def __init__(self, coefficient=1, factors=(), fermions=()):
        self.coefficient = coefficient
        self.factors = list(factors)
        self.fermions = list(fermions)

    def times(self, other):
        return _Term(self.coefficient * other.coefficient,
                     self.factors + other.factors, self.fermions + other.fermions)


class FeynRulesEvaluator:
    """Evaluates FeynRules text written by `basisgen.feynrules` for a
    document, with its gauge data (`gauge_arrays`)."""

    def __init__(self, doc, conventions, gauge_data, store):
        self.doc = doc
        self.conventions = conventions
        self.gauge_data = gauge_data
        self.store = store
        self.class_of = {}
        for field, name in conventions.fields.items():
            self.class_of[name] = (field, False)
            self.class_of[name + "bar"] = (field, True)
        for field, (_, physical) in conventions.chiral.items():
            # physical classes appear only inside CC[], where the bilinear's
            # projector makes the chiral projection redundant
            self.class_of[physical] = (field, False)
            self.class_of[physical + "bar"] = (field, True)
        # formal gauge fields: their gauge bosons, outside FS[]
        self.gauge_class_of = {}
        for field, terms in conventions.gauge_fields.items():
            ((factor, coefficient),) = terms  # combinations of U(1)s are not evaluated
            names = conventions.groups.get(factor) or conventions.abelian[factor]
            self.gauge_class_of[names["boson"]] = field
        self.generators = {
            names["generator"] for names in conventions.representations.values()
            if names["generator"]
        }
        self.functions = set(gauge_data) | {"Eps"}
        # gauge couplings (of the `couplings` of operators): 1
        self.couplings = {
            names["coupling"] for names in list(conventions.groups.values()) + list(conventions.abelian.values())
        }
        self.flavors = {}

    def evaluate(self, text, coefficient_indices):
        """Value of `alpha[ff...]*(...)`; the coefficient is set to 1 and
        its flavor symbols mapped to the document labels."""
        node = Parser(text).parse()
        assert node[0] == "times" and node[1][0][0] in ("call", "name")
        coefficient, body = node[1][0], ("times", node[1][1:]) if len(node[1]) > 2 else node[1][1]
        args = coefficient[2] if coefficient[0] == "call" else []
        self.flavors = {arg[1]: label for arg, label in zip(args, coefficient_indices)}
        total, orders = 0, []
        for term in self.expand(body):
            factors, ordinal = [], 0
            for factor, labels in term.factors:
                if isinstance(factor, dict):  # a fermion, valued by its ordinal
                    factor = self._fermion_value(factor, ordinal)
                    ordinal += 1
                factors.append((factor, labels))
            orders.append(term.fermions)
            total += term.coefficient * contract(factors)
        return orders, total

    def _fermion_value(self, spec, ordinal):
        value = self.store.value(spec["field"], spec["conjugate"], spec["flavor"], spec["n"], ordinal)
        if spec["cc"]:
            n = spec["n"]
            value = _cc_left(value, n) if not spec["conjugate"] else _cc_right(value, n)
        return value

    # expansion into terms

    def expand(self, node):
        kind = node[0]
        if kind == "num":
            return [_Term(node[1])]
        if kind == "name":
            if node[1] == "I":
                return [_Term(1j)]
            if node[1] in self.couplings:
                return [_Term(1)]
            return [self.field_term(self.field_ref(node))]
        if kind == "neg":
            return [_Term(-t.coefficient, t.factors, t.fermions) for t in self.expand(node[1])]
        if kind == "inv":
            (value,) = self.expand(node[1])
            assert not value.factors
            return [_Term(1 / value.coefficient)]
        if kind == "pow":
            (base,) = self.expand(node[1])
            (exponent,) = self.expand(node[2])
            return [_Term(base.coefficient ** exponent.coefficient)]
        if kind == "plus":
            return [t for item in node[1] for t in self.expand(item)]
        if kind in ("times", "dot"):
            out = [_Term()]
            for item in node[1]:
                out = [a.times(b) for a in out for b in self.expand(item)]
            return out
        if kind == "call":
            return self.call(node)
        raise ValueError(node)

    def symbol(self, node):
        assert node[0] in ("name", "num"), node
        return node[1]

    def call(self, node):
        _, name, args = node
        if name == "Sqrt":
            (value,) = self.expand(args[0])
            return [_Term(np.sqrt(value.coefficient))]
        if name in ("DC", "del", "CC", "FS") or name in self.class_of or name in self.gauge_class_of:
            return [self.field_term(self.field_ref(node))]
        if name == "DSym":
            mus = [self.symbol(item) for item in args[1][1]]
            out = []
            for order in itertools.permutations(mus):
                ref = self.field_ref(args[0])
                ref["derivatives"] = ref["derivatives"] + list(order)
                term = self.field_term(ref)
                term.coefficient /= math.factorial(len(mus))
                out.append(term)
            return out
        if name == "Ga":
            mu, a, b = map(self.symbol, args)
            return [_Term(1, [(GAMMA, [("L", mu), ("S", a), ("S", b)])])]
        if name in ("GaAS", "GaChain"):
            mus = [self.symbol(item) for item in args[0][1]]
            a, b = self.symbol(args[1]), self.symbol(args[2])
            tensor = gamma_product(len(mus), antisymmetrized=(name == "GaAS"))
            return [_Term(1, [(tensor, [("L", m) for m in mus] + [("S", a), ("S", b)])])]
        if name in ("ProjM", "ProjP"):
            a, b = map(self.symbol, args)
            return [_Term(1, [(PROJ["L" if name == "ProjM" else "R"], [("S", a), ("S", b)])])]
        if name == "Eps" and len(args) == 4 and all(str(self.symbol(a)).startswith("mu") for a in args):
            return [_Term(1, [(EPS4, [("L", self.symbol(a)) for a in args])])]
        if name == "Eps":
            return [_Term(1, [(levi_civita(len(args)).astype(complex),
                               [("G", self.symbol(a)) for a in args])])]
        if name == "IndexDelta":
            return [_Term(1, [(DELTA, [("G", self.symbol(a)) for a in args])])]
        if name in self.gauge_data:
            return [_Term(1, [(self.gauge_data[name], [("G", self.symbol(a)) for a in args])])]
        raise ValueError("unknown function %s" % name)

    # fields

    def field_ref(self, node):
        if node[0] == "name":
            field, barred = self.class_of[node[1]]
            return dict(field=field, barred=barred, args=[], derivatives=[], cc=False,
                        strength=None)
        _, name, args = node
        if name in ("DC", "del"):  # the store has no gauge connection
            ref = self.field_ref(args[0])
            ref["derivatives"] = ref["derivatives"] + [self.symbol(args[1])]
            return ref
        if name == "CC":
            ref = self.field_ref(args[0])
            ref["cc"] = True
            return ref
        if name == "FS":
            names = [self.symbol(a) for a in args]
            field, _ = self.class_of[names[0]]
            return dict(field=field, barred=False, args=names[3:], derivatives=[],
                        cc=False, strength=names[1:3])
        if name in self.gauge_class_of:
            field, barred = self.gauge_class_of[name], False
        else:
            field, barred = self.class_of[name]
        return dict(field=field, barred=barred, args=[self.symbol(a) for a in args],
                    derivatives=[], cc=False, strength=None)

    def field_term(self, ref):
        field = ref["field"]
        info = self.store.fields[field]
        fermion = info["statistics"] == "fermion"
        conjugate = ref["barred"]
        if ref["cc"]:
            conjugate = not conjugate  # CC[psibar] is built from psi
        if field in self.conventions.conjugated:
            conjugate = not conjugate  # the class is the conjugate field
        args = list(ref["args"])
        spin = args.pop(0) if fermion else None
        vector = [args.pop(0)] if info["lorentz"] in ("vector", "gauge_field") else []
        flavor = None
        gauge, globals_ = {}, {}
        if ref["strength"] is None:
            for kind, arg in zip(self.conventions.field_indices[field], args):
                if kind.startswith("global:"):
                    globals_[kind[len("global:"):]] = arg
                elif kind == "flavor":
                    flavor = None if arg == 1 else self.flavors[arg]
                else:
                    gauge[kind] = arg
        else:
            (factor,) = self.conventions.field_indices[field] or [None]
            if args:
                gauge[factor] = args[0]
        n = len(ref["derivatives"])
        labels = [("L", mu) for mu in reversed(ref["derivatives"])]
        if ref["strength"]:
            labels += [("L", mu) for mu in ref["strength"]]
        labels += [("L", mu) for mu in vector]
        if fermion:
            labels.append(("S", spin))
            value = dict(field=field, conjugate=conjugate, flavor=flavor, n=n, cc=ref["cc"])
        else:
            value = self.store.value(field, conjugate, flavor, n)
        labels += [("G", gauge[key]) for key, _ in self.store.gauge_dims[field] if key in gauge]
        labels += [("H", globals_[g]) for g, _ in self.store.global_dims[field]]
        return _Term(1, [(value, labels)], [(field, conjugate, flavor)] if fermion else [])
