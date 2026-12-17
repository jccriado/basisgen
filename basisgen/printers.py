"""Text and LaTeX output of explicit operators.

An operator is printed as its Lorentz structure, with the gauge indices of
each field attached to it, times its gauge tensors. Gauge indices that a
bare delta would contract are written as one repeated index instead.
Printers get `flavor=None` for fields printed without a flavor index.
"""

import functools

from basisgen.clifford import PairingKind
from basisgen.lorentz_structures import (
    EPSILON_KEY,
    bilinear_key,
    slot_axes,
)

GREEK = "μνρσαβλκτωξζηχυπ"

# (fundamental, adjoint) index names of the simple factors, in order
GAUGE_INDEX_POOLS = [
    ("abcdefgh", "ABCDEFGH"),
    ("ijklmnop", "IJKLMNOP"),
    ("uvwxyz", "UVWXYZ"),
]


class TextPrinter:
    def field(self, name, barred, flavor, gauge_indices):
        if barred:
            name += "̄"
        indices = ([flavor] if flavor else []) + list(gauge_indices)
        return "{}[{}]".format(name, ",".join(indices)) if indices else name

    def indices(self, indices):
        """[(upper, letter)] -> '_μν^ρ'"""
        out = ""
        previous = None
        for upper, letter in indices:
            if upper != previous:
                out += "^" if upper else "_"
            out += letter
            previous = upper
        return out

    def derivative(self, index):
        return "D" + self.indices([index])

    def symmetrized_jet(self, token, indices, derivatives):
        """The covariant symmetrized jet D_(mu_1 ... D_mu_n A_nu) of a
        formal gauge field: 'D^(μ D_ν W_ρ)'."""
        if not derivatives:
            return token + self.indices(indices)
        parts = [self.derivative(index) for index in derivatives]
        parts[0] = parts[0][:2] + "(" + parts[0][2:]
        return self.join(parts + [token + self.indices(indices) + ")"])

    def join(self, parts):
        return " ".join(part for part in parts if part)

    def couplings(self, powers):
        """{factor id: power} -> 'g_SU2^-1 g_U1^-1'"""
        return " ".join(
            "g_{}{}".format(name, "" if power == 1 else "^" + str(power))
            for name, power in powers.items()
        )

    def parenthesized(self, text):
        return "(" + text + ")"

    def transposed(self, text):
        return text + "^T"

    def gamma(self, indices):
        return "γ" + self.indices(indices) if indices else ""

    def projector(self, chirality):
        return "P_" + chirality.value

    def charge_conjugation(self):
        return "C"

    def epsilon(self, indices):
        return "ε" + self.indices(indices)

    # gauge tensors

    def generators(self, name, adjoints, i, j):
        return "({})_{}{}".format(" ".join(name + "^" + a for a in adjoints), i, j)

    def delta(self, i, j):
        return "δ_{}{}".format(i, j)

    def levi_civita(self, letters, upper):
        return "ε" + ("^" if upper else "_") + "".join(letters)

    def adjoint_tensor(self, name, letters):
        return name + "^" + "".join(letters)

    def trace(self, name, letters):
        return "tr({})".format(" ".join(name + "^" + a for a in letters))

    def component_tensor(self, number, letters):
        return "c{}[{}]".format(number, ",".join(letters))


LATEX_GREEK = {
    "μ": r"\mu", "ν": r"\nu", "ρ": r"\rho", "σ": r"\sigma", "α": r"\alpha",
    "β": r"\beta", "λ": r"\lambda", "κ": r"\kappa", "τ": r"\tau",
    "ω": r"\omega", "ξ": r"\xi", "ζ": r"\zeta", "η": r"\eta", "χ": r"\chi",
    "υ": r"\upsilon", "π": r"\pi", "ε": r"\epsilon", "γ": r"\gamma",
}


def _latex(letter):
    return LATEX_GREEK.get(letter, letter)


def _latex_groups(indices):
    """[(upper, letter)] -> ['_{\\mu \\nu}', '^{\\rho}']"""
    groups = []
    for upper, letter in indices:
        if groups and groups[-1][0] == upper:
            groups[-1][1].append(letter)
        else:
            groups.append((upper, [letter]))
    return [
        "%s{%s}" % ("^" if upper else "_", " ".join(map(_latex, letters)))
        for upper, letters in groups
    ]


def _latex_attached(base, indices):
    groups = _latex_groups(indices)
    return base + "{}".join(groups)


class LatexPrinter:
    def field(self, name, barred, flavor, gauge_indices):
        name = r"\bar{%s}" % name if barred else name
        gauge = "".join(gauge_indices)
        return "{%s%s%s}" % (
            name, "^{%s}" % gauge if gauge else "", "_{%s}" % flavor if flavor else ""
        )

    def indices(self, indices):
        return "".join("{}" + group for group in _latex_groups(indices))

    def derivative(self, index):
        return _latex_attached("D", [index])

    def symmetrized_jet(self, token, indices, derivatives):
        r"""D^{(\mu} D_{\nu} W_{\rho)}"""
        if not derivatives:
            return token + self.indices(indices)
        parts = [self.derivative(index) for index in derivatives]
        brace = parts[0].index("{") + 1
        parts[0] = parts[0][:brace] + "(" + parts[0][brace:]
        last = self.indices(indices)
        return self.join(parts + [token + last[:-1] + ")}"])

    def join(self, parts):
        return " ".join(part for part in parts if part)

    def couplings(self, powers):
        return " ".join(
            r"g_{\mathrm{%s}}%s" % (name, "" if power == 1 else "^{%d}" % power)
            for name, power in powers.items()
        )

    def parenthesized(self, text):
        return r"\left(" + text + r"\right)"

    def transposed(self, text):
        return text + "^{T}"

    def gamma(self, indices):
        return _latex_attached(r"\gamma", indices) if indices else ""

    def projector(self, chirality):
        return "P_{%s}" % chirality.value

    def charge_conjugation(self):
        return "C"

    def epsilon(self, indices):
        return _latex_attached(r"\epsilon", indices)

    def generators(self, name, adjoints, i, j):
        name = _latex(name)
        return r"\left(%s\right)_{%s%s}" % (
            "".join(r"%s^{%s}" % (name, a) for a in adjoints), i, j
        )

    def delta(self, i, j):
        return r"\delta_{%s%s}" % (i, j)

    def levi_civita(self, letters, upper):
        return r"\epsilon%s{%s}" % ("^" if upper else "_", "".join(letters))

    def adjoint_tensor(self, name, letters):
        return r"%s^{%s}" % (_latex(name), "".join(letters))

    def trace(self, name, letters):
        name = _latex(name)
        return r"\mathrm{tr}\left(%s\right)" % "".join(
            r"%s^{%s}" % (name, a) for a in letters
        )

    def component_tensor(self, number, letters):
        return "c^{(%s)}_{%s}" % (number, "".join(letters))


# Lorentz part


def _index_names(structure):
    """Map (group, index) -> (upper, letter) from the canonical matching."""
    names = {}
    for number, (first, second) in enumerate(structure.matching()):
        letter = GREEK[number] if number < len(GREEK) else "μ{}".format(number)
        names[first] = (False, letter)
        names[second] = (True, letter)
    return names


def _group_indices(structure, names, key):
    for index, group in enumerate(structure.groups):
        if group.key == key:
            return [names[(index, a)] for a in range(group.size)]
    return []


def _axes_indices(structure, names, axes):
    position_of = {group.key: index for index, group in enumerate(structure.groups)}
    return [names[(position_of[key], label)] for key, label in axes]


def _flavor(slot, single_flavor_indices):
    if single_flavor_indices or slot.field.number_of_flavors > 1:
        return slot.flavor_index
    return None


def _slot(structure, names, printer, slot, gauge_indices, single_flavor_indices,
          barred=False):
    position = slot.position
    name = slot.field.base_name if barred else slot.field.name
    field_axes, derivative_axes = slot_axes(slot)
    token = printer.field(
        name,
        barred,
        _flavor(slot, single_flavor_indices),
        gauge_indices.get(position, ()),
    )
    if slot.lorentz.is_gauge_field:
        return printer.symmetrized_jet(
            token,
            _axes_indices(structure, names, field_axes),
            _axes_indices(structure, names, derivative_axes),
        )
    token += printer.indices(_axes_indices(structure, names, field_axes))
    derivatives = [
        printer.derivative(index)
        for index in _axes_indices(structure, names, derivative_axes)
    ]
    if not derivatives:
        return token
    text = printer.join(derivatives + [token])
    return printer.parenthesized(text) if barred else text


def _bilinear(structure, names, printer, index, bilinear, gauge_indices,
              single_flavor_indices):
    slots = structure.slot_list
    left, right = slots[bilinear.left], slots[bilinear.right]
    gamma = printer.gamma(_group_indices(structure, names, bilinear_key(index)))
    projector = printer.projector(bilinear.projector)

    def slot(s, barred=False):
        return _slot(
            structure, names, printer, s, gauge_indices, single_flavor_indices, barred
        )

    def transposed(s, barred=False):
        text = slot(s, barred)
        if s.n_derivatives and not barred:
            text = printer.parenthesized(text)
        return printer.transposed(text)

    other = []
    if bilinear.other_projector is not None:
        other = [printer.projector(bilinear.other_projector)]

    if bilinear.kind == PairingKind.BAR:
        parts = [slot(left, True)] + other + [gamma, projector, slot(right)]
    elif bilinear.kind == PairingKind.C:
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


def lorentz_expression(structure, printer, gauge_indices=None,
                       single_flavor_indices=True):
    """The Lorentz structure, with {position: gauge index letters}. With
    `single_flavor_indices=False`, fields with one flavor are printed
    without a flavor index (valid once statistics are imposed)."""
    gauge_indices = gauge_indices or {}
    names = _index_names(structure)
    in_bilinear = {
        position
        for bilinear in structure.bilinears
        for position in (bilinear.left, bilinear.right)
    }
    factors = [
        _bilinear(
            structure, names, printer, index, bilinear, gauge_indices,
            single_flavor_indices,
        )
        for index, bilinear in enumerate(structure.bilinears)
    ]
    factors += [
        _slot(structure, names, printer, slot, gauge_indices, single_flavor_indices)
        for slot in structure.slot_list
        if slot.position not in in_bilinear
    ]
    if structure.n_epsilons:
        factors.append(
            printer.epsilon(_group_indices(structure, names, EPSILON_KEY))
        )
    return printer.join(factors) or "1"


# Gauge part


def _label_kinds(tensor):
    """'fundamental' or 'adjoint' for every label of a named tensor."""
    out = {}
    for primitive in tensor.named.primitives:
        indices = primitive.indices
        if primitive.kind == "line":
            out[indices[0]] = out[indices[-1]] = "fundamental"
            for label in indices[1:-1]:
                out[label] = "adjoint"
        elif primitive.kind in ("eps", "epsbar"):
            for label in indices:
                out[label] = "fundamental"
        else:
            for label in indices:
                out[label] = "adjoint"
    return out


def _is_bare(primitive):
    return primitive.kind in ("line", "delta") and len(primitive.indices) == 2


def _is_merged(primitive, merge):
    """Whether a primitive is written as a repeated index. With `merge`,
    every bare delta is; otherwise only those touching an internal index."""
    if not _is_bare(primitive):
        return False
    return merge or any(label[0] == "i" for label in primitive.indices)


class _Letters:
    def __init__(self, factor):
        fundamental, adjoint = GAUGE_INDEX_POOLS[factor % len(GAUGE_INDEX_POOLS)]
        # past the last pool, the letters of the first ones with a number
        suffix = str(factor // len(GAUGE_INDEX_POOLS) or "")
        self.pools = {
            "fundamental": (letter + suffix for letter in fundamental),
            "adjoint": (letter + suffix for letter in adjoint),
        }
        self.counts = {"fundamental": 0, "adjoint": 0}

    def next(self, kind):
        self.counts[kind] += 1
        try:
            return next(self.pools[kind])
        except StopIteration:
            return "{}{}".format("a" if kind == "fundamental" else "A", self.counts[kind])


def _factor_names(tensor, merge):
    """Letters for the labels of a factor tensor; labels joined by a merged
    delta (see `_is_merged`) get the same letter."""
    letters = _Letters(tensor.factor)
    if tensor.named is None:
        return {("s", p): letters.next("fundamental") for p in tensor.positions}

    parent = {}

    def find(label):
        while parent.get(label, label) != label:
            label = parent[label]
        return label

    for primitive in tensor.named.primitives:
        if _is_merged(primitive, merge):
            a, b = map(find, primitive.indices)
            if a != b:
                first, second = sorted([a, b], key=lambda l: (l[0] != "s", l[1]))
                parent[second] = first

    kinds = _label_kinds(tensor)
    labels = sorted(kinds, key=lambda l: (l[0] != "s", l[1]))
    names = {}
    for label in labels:
        root = find(label)
        if root not in names:
            names[root] = letters.next(kinds[label])
        names[label] = names[root]
    return names


def gauge_indices(gauge_structure, merge=True):
    """{position: [letters]} and the per-factor label names."""
    per_slot = {}
    all_names = []
    for tensor in gauge_structure.factors:
        names = _factor_names(tensor, merge)
        all_names.append(names)
        for position in tensor.positions:
            per_slot.setdefault(position, []).append(names[("s", position)])
    return per_slot, all_names


def _primitive(printer, primitive, names, n):
    letters = [names[label] for label in primitive.indices]
    generator = "σ" if n == 2 else "T"
    kind = primitive.kind
    if kind == "line" and len(letters) == 2:
        return printer.delta(*letters)
    if kind == "line":
        return printer.generators(generator, letters[1:-1], letters[0], letters[-1])
    if kind in ("eps", "epsbar"):
        return printer.levi_civita(letters, upper=(kind == "epsbar"))
    if kind == "delta":
        return printer.adjoint_tensor("δ", letters)
    if kind == "f":
        return printer.adjoint_tensor("ε" if n == 2 else "f", letters)
    if kind == "d":
        return printer.adjoint_tensor("d", letters)
    if kind == "trace":
        return printer.trace(generator, letters)
    raise ValueError(kind)


def gauge_expression(gauge_structure, printer, names=None):
    """The gauge tensors. Without `names`, every tensor is shown (bare
    deltas included)."""
    merge = names is not None
    if names is None:
        _, names = gauge_indices(gauge_structure, merge=False)
    factors = []
    for tensor, tensor_names in zip(gauge_structure.factors, names):
        if tensor.named is None:
            factors.append(
                printer.component_tensor(
                    tensor.index + 1,
                    [tensor_names[("s", p)] for p in tensor.positions],
                )
            )
            continue
        for primitive in tensor.named.primitives:
            if not _is_merged(primitive, merge):
                factors.append(_primitive(printer, primitive, tensor_names, tensor.named.n))
    return printer.join(factors)


def operator_expression(lorentz, gauge, printer, single_flavor_indices=True):
    """The operator, rendered from its document monomial (see
    `serialization`)."""
    from basisgen.serialization import monomial, render_monomial

    model, context = _print_model(tuple(slot.field for slot in lorentz.slot_list))
    return render_monomial(
        monomial(lorentz, gauge, model, single_flavor_indices), printer, context
    )


@functools.lru_cache(maxsize=256)
def _print_model(fields):
    from basisgen.serialization import ModelBuilder, RenderContext

    model = ModelBuilder(fields, tensor_components=False)
    return model, RenderContext.of_model(model)
