"""Text and LaTeX output of explicit operators.

An operator is printed as its Lorentz structure, with the gauge indices of
each field attached to it, times its gauge tensors. Gauge indices that a
bare delta would contract are written as one repeated index instead.

A printer writes the pieces of an operator: `TextPrinter` in plain text
(`H*[a]`, `l̄[p,a]`, `W[A]_μν`), `LatexPrinter` in LaTeX (`H^{* a}`,
`\\bar{l}^{a}_{p}`, `W^{A}_{\\mu \\nu}`). A field is given to them as the
keyword arguments of `field`.
"""

import functools
import re

from basisgen.optional_sympy_import import sp

GREEK = "μνρσαβλκτωξζηχυπ"

# (fundamental, adjoint) index names of the simple factors, in order
GAUGE_INDEX_POOLS = [
    ("abcdefgh", "ABCDEFGH"),
    ("ijklmnop", "IJKLMNOP"),
    ("uvwxyz", "UVWXYZ"),
]

MACRON = "̄"


def header_name(name, gauge_field=False, spurion=None):
    """The name of a field where it has no indices (the headers of the
    classes). A formal gauge field at Omega = 1 has the name of its field
    strength, so it is written with its vector index: `W_μ`."""
    return name + "_μ" if gauge_field and spurion is None else name


def barred_name(name):
    """The name with a bar over the letters before its first digit or
    underscore: `ē`, `p̄s̄ī`, `c̄h̄ī_R`."""
    stem = re.match(r"[^\W\d_]*", name).group() or name[:1]
    return "".join(letter + MACRON for letter in stem) + name[len(stem):]


def number_text(value):
    """Text of an exact number: `1/2`, `i/2`, `3i`, `√3/4`, `√2 i/2`; a sum
    in parentheses."""
    text = str(value)
    text = re.sub(r"(?<=\d)\*I\b", "i", text)
    text = re.sub(r"\*I\b", " i", text)
    text = re.sub(r"\bI\b", "i", text)
    text = re.sub(r"\*?sqrt\((\d+)\)", r"√\1", text)
    return "(" + text + ")" if getattr(value, "is_Add", False) else text


def _row(letters):
    """Index letters in a row, `μν`; in braces if one of them has several
    characters, `{μ16 ν}`."""
    letters = list(letters)
    if len(letters) == 1:
        return letters[0]
    if all(len(letter) == 1 for letter in letters):
        return "".join(letters)
    return "{" + " ".join(letters) + "}"


def _groups(indices):
    """[(upper, letter)] -> [(upper, [letters])] of the runs of indices at
    the same height."""
    groups = []
    for upper, letter in indices:
        if groups and groups[-1][0] == upper:
            groups[-1][1].append(letter)
        else:
            groups.append((upper, [letter]))
    return groups


class TextPrinter:
    def field(self, name, barred=False, conjugate=False, flavor=None, gauge_indices=(),
              indices=(), species=None, closing=""):
        """A field with its indices: `H*[a]`, `l̄[p,a]`, `W[A]_μν`.

        - `barred`: with a bar (a conjugate fermion); `conjugate`: the
          conjugate field, with a `*` unless it has the bar.
        - `flavor`: its flavor index, or None; `gauge_indices`: the
          letters of its gauge indices; `indices`: its Lorentz indices,
          [(upper, letter)].
        - `species`: for a spurion gauge field, (the name of its gauge
          boson, the name of the field of its spurion); its `name` has
          both (`W_l`).
        - `closing`: text after its last Lorentz index (the parenthesis
          of a symmetrized jet).
        """
        if barred:
            name = barred_name(name)
        elif conjugate:
            name += "*"
        labels = ([flavor] if flavor else []) + list(gauge_indices)
        if labels:
            name += "[{}]".format(",".join(labels))
        return name + self.indices(indices) + closing

    def indices(self, indices):
        """[(upper, letter)] -> '_μν^ρ'"""
        return "".join(
            ("^" if upper else "_") + _row(letters) for upper, letters in _groups(indices)
        )

    def derivative(self, index):
        return "D" + self.indices([index])

    def symmetrized_jet(self, field, derivatives):
        """The covariant symmetrized jet D_(mu_1 ... D_mu_n A_nu) of a
        formal gauge field (the arguments of `field`): 'D^(μ D_ν W_ρ)'.
        One derivative contracted with the index of the field is written
        without the parentheses, 'D^μ W_μ': the symmetrization does nothing
        to it."""
        if not derivatives:
            return self.field(**field)
        if _trivially_symmetrized(field, derivatives):
            return self.join([self.derivative(derivatives[0]), self.field(**field)])
        parts = [self.derivative(index) for index in derivatives]
        parts[0] = parts[0][:2] + "(" + parts[0][2:]
        return self.join(parts + [self.field(**dict(field, closing=")"))])

    def join(self, parts):
        return " ".join(part for part in parts if part)

    def number(self, value):
        """An exact number (a sympy expression)."""
        return number_text(value)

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
        return "({})_{}".format(" ".join(name + "^" + a for a in adjoints), _row([i, j]))

    def delta(self, i, j):
        return "δ_" + _row([i, j])

    def levi_civita(self, letters, upper):
        return "ε" + ("^" if upper else "_") + _row(letters)

    def adjoint_tensor(self, name, letters):
        return name + "^" + _row(letters)

    def trace(self, name, letters):
        return "tr({})".format(" ".join(name + "^" + a for a in letters))

    def component_tensor(self, number, letters):
        return "c{}[{}]".format(number, ",".join(letters))


# the names of Greek letters that are LaTeX commands
LATEX_GREEK_NAMES = (
    "alpha beta gamma delta epsilon varepsilon zeta eta theta vartheta iota "
    "kappa lambda mu nu xi pi varpi rho varrho sigma varsigma tau upsilon phi "
    "varphi chi psi omega "
    "Gamma Delta Theta Lambda Xi Pi Sigma Upsilon Phi Psi Omega"
).split()

# Greek letters, as index letters and in names (ε and φ as the plain ones)
LATEX_GREEK = dict(
    zip("αβγδϵεζηθϑικλμνξπϖρϱσςτυϕφχψωΓΔΘΛΞΠΣΥΦΨΩ", ("\\" + name for name in LATEX_GREEK_NAMES)),
    ε=r"\epsilon", φ=r"\phi",
)


def _latex(letter):
    return LATEX_GREEK.get(letter, letter)


def _latex_index(letter):
    r"""An index letter: `\mu`, `a`, `a_{1}` (of `a1`), `u'`."""
    stem, digits, primes = re.fullmatch(r"(.*?)(\d*)('*)", letter).groups()
    if not stem:
        stem, digits = digits, ""
    return _latex(stem) + ("_{%s}" % digits if digits else "") + primes


def _latex_row(letters):
    """Index letters in a row: `ab`, `\\mu \\nu`, `a_{1} b_{1}`."""
    letters = list(map(_latex_index, letters))
    return ("" if all(len(letter) == 1 for letter in letters) else " ").join(letters)


def _latex_groups(indices):
    """[(upper, letter)] -> ['_{\\mu \\nu}', '^{\\rho}']"""
    return [
        "%s{%s}" % ("^" if upper else "_", _latex_row(letters))
        for upper, letters in _groups(indices)
    ]


def _latex_attached(base, indices):
    groups = _latex_groups(indices)
    return base + "{}".join(groups)


# the characters of names that LaTeX would read as commands, in math mode
_LATEX_SPECIAL = {
    "\\": r"\backslash{}", "{": r"\{", "}": r"\}", "^": r"\hat{}", "~": r"\sim{}",
    "_": r"\_", "#": r"\#", "$": r"\$", "%": r"\%", "&": r"\&",
}


def _latex_word(word, upright=False):
    r"""A part of a name: a Greek letter by its name (`\phi`), one
    character as it is, several in `\mathit` (`\mathrm` if `upright`)."""
    if word in LATEX_GREEK_NAMES:
        return "\\" + word
    if word in LATEX_GREEK:
        return LATEX_GREEK[word]
    word = "".join(_LATEX_SPECIAL.get(character, character) for character in word)
    if len(word) <= 1 or word.isdigit():
        return word
    return (r"\mathrm{%s}" if upright else r"\mathit{%s}") % word


def latex_name(name):
    r"""(symbol, [subscripts], number of primes) of the name of a field:
    its parts after an underscore and the digits at its end are
    subscripts. `phi` gives (`\phi`, [], 0), `chi_R` (`\chi`, [`R`], 0),
    `H2` (`H`, [`2`], 0), `QL` (`\mathit{QL}`, [], 0) and `Z'`
    (`Z`, [], 1)."""
    stem, *parts = [part for part in name.split("_") if part] or [name]
    primes = len(stem) - len(stem.rstrip("'")) if stem.strip("'") else 0
    stem = stem[:len(stem) - primes]
    match = re.fullmatch(r"(.*?\D)(\d+)", stem)
    if match:
        stem = match.group(1)
        parts.insert(0, match.group(2))
    return _latex_word(stem), [_latex_word(part, upright=True) for part in parts], primes


def _latex_full_name(name):
    symbol, subscripts, primes = latex_name(name)
    return symbol + "'" * primes + ("_{%s}" % ",".join(subscripts) if subscripts else "")


class LatexPrinter:
    def field(self, name, barred=False, conjugate=False, flavor=None, gauge_indices=(),
              indices=(), species=None, closing=""):
        r"""As `TextPrinter.field`: `H^{* a}`, `\bar{l}^{a}_{p}`,
        `W^{A}_{\mu \nu}`. The gauge indices are superscripts and the
        flavor index a subscript, after those of the name. The Lorentz
        indices follow (`V^{a}_{p}{}_{\mu}`); with no subscript, the first
        ones join the others (`W^{A \mu}{}_{\nu}`). A spurion gauge field
        has the field of its spurion as a superscript,
        `W^{(l) A}_{\mu}`."""
        label = None
        if species is not None:
            name, label = species
        symbol, subscripts, primes = latex_name(name)
        if barred:
            long = symbol.startswith(r"\math")
            symbol = (r"\overline{%s}" if long else r"\bar{%s}") % symbol
        superscripts = [r"\prime"] * primes
        if conjugate and not barred:
            superscripts.append("*")
        if label is not None:
            superscripts.append("(%s)" % _latex_full_name(label))
        superscripts += [_latex_index(letter) for letter in gauge_indices]
        if flavor:
            subscripts = subscripts + [_latex_index(flavor)]
        groups = [(upper, _latex_row(letters)) for upper, letters in _groups(indices)]
        if groups and closing:
            groups[-1] = (groups[-1][0], groups[-1][1] + closing)
            closing = ""
        superscript, subscript = " ".join(superscripts), ",".join(subscripts)
        if groups and not subscript:
            if groups[0][0]:
                superscript = " ".join(filter(None, [superscript, groups.pop(0)[1]]))
            else:
                subscript = groups.pop(0)[1]
        out = symbol
        if superscript:
            out += "^{%s}" % superscript
        if subscript:
            out += "_{%s}" % subscript
        out += "".join("{}%s{%s}" % ("^" if upper else "_", text) for upper, text in groups)
        return out + closing

    def indices(self, indices):
        return "".join("{}" + group for group in _latex_groups(indices))

    def derivative(self, index):
        return _latex_attached("D", [index])

    def symmetrized_jet(self, field, derivatives):
        r"""D^{(\mu} D_{\nu} W_{\rho)}; D^{\mu} W_{\mu} for one derivative
        contracted with the index of the field."""
        if not derivatives:
            return self.field(**field)
        if _trivially_symmetrized(field, derivatives):
            return self.join([self.derivative(derivatives[0]), self.field(**field)])
        parts = [self.derivative(index) for index in derivatives]
        brace = parts[0].index("{") + 1
        parts[0] = parts[0][:brace] + "(" + parts[0][brace:]
        return self.join(parts + [self.field(**dict(field, closing=")"))])

    def join(self, parts):
        return " ".join(part for part in parts if part)

    def number(self, value):
        text = sp.latex(value)
        return r"\left(%s\right)" % text if getattr(value, "is_Add", False) else text

    def couplings(self, powers):
        return " ".join(
            r"g_{\mathrm{%s}}%s" % (
                name.replace("_", r"\_"), "" if power == 1 else "^{%s}" % power
            )
            for name, power in powers.items()
        )

    def parenthesized(self, text):
        return r"\left(" + text + r"\right)"

    def transposed(self, text):
        # a field with indices in parentheses, not {field}^{T}: TeX opens
        # the braces of a barred field, whose superscripts then clash with
        # this one
        if text.endswith(r"\right)") or not re.search(r"[\^_]", text):
            return text + "^{T}"
        return "(" + text + ")^{T}"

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
        return r"\left(%s\right)_{%s}" % (
            " ".join(r"%s^{%s}" % (name, _latex_index(a)) for a in adjoints),
            _latex_row([i, j]),
        )

    def delta(self, i, j):
        return r"\delta_{%s}" % _latex_row([i, j])

    def levi_civita(self, letters, upper):
        return r"\epsilon%s{%s}" % ("^" if upper else "_", _latex_row(letters))

    def adjoint_tensor(self, name, letters):
        return r"%s^{%s}" % (_latex(name), _latex_row(letters))

    def trace(self, name, letters):
        name = _latex(name)
        return r"\mathrm{tr}\left(%s\right)" % " ".join(
            r"%s^{%s}" % (name, _latex_index(a)) for a in letters
        )

    def component_tensor(self, number, letters):
        return "c^{(%s)}_{%s}" % (number, _latex_row(letters))


# Lorentz part


def lorentz_expression(structure, printer, single_flavor_indices=True):
    """The Lorentz structure alone, with no gauge indices. With
    `single_flavor_indices=False`, fields with one flavor are printed
    without a flavor index (valid once statistics are imposed)."""
    from basisgen.gauge_structures import GaugeStructure

    return operator_expression(structure, GaugeStructure(()), printer, single_flavor_indices)


def _trivially_symmetrized(field, derivatives):
    """Whether the symmetrized jet D_(mu A_nu) of `field` has one derivative
    whose index is contracted with that of the field: D^(mu A_mu) =
    D^mu A_mu, which is written without the parentheses."""
    indices = field.get("indices") or []
    return len(derivatives) == 1 and len(indices) == 1 and derivatives[0][1] == indices[0][1]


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
