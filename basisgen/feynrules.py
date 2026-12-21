r"""Plain FeynRules output of operator documents.

`write_feynrules_model` writes, from a BasisGen operator document with a
theory section (see `serialization` and `basisgen.theory`), a FeynRules
model with a generated skeleton: the theory and nothing else (unbroken
phase, no gauge fixing; the gauge-group data as `Definitions` and the
invariant tensors as parameters with `Value`s), as `NAME.fr`, and
`NAME_operators.json`, the operator behind each coefficient. The writer
is `ModelWriter`; `Conventions` gives the FeynRules names.

Conventions:
- Gauge groups: the SU(N) factors and the U(1)s of the document (other
  simple algebras: NotImplementedError). The field strength of a simple
  factor (one per factor) is its gauge boson; the field strengths that are
  singlets are the bosons of the U(1)s in order: the n-th abelian field
  strength of the fields is the boson of the n-th U(1). A factor or U(1)
  with no field strength (marked `global` in the document) is a global
  symmetry: it is not a FeynRules gauge group (no boson, no coupling, and
  the covariant derivatives `DC` do not see it); its indices are declared,
  and its generators and structure constants are tensor parameters.
- Flavor indices: one per number of flavors, `Generation` for the largest
  and `Generation<n>` for the others.
- Spin indices are explicit: `Fbar[s1,...].F[s2,...] Ga[mu,s1,s2]`.
- Vector fields (not gauge bosons) are V classes with their Lorentz index
  first, `V[mu, ...]`; with a mass, FeynRules takes them as Proca fields.
- Antisymmetrized gamma products and symmetrized derivatives are written
  exactly, with the helpers `GaAS`, `GaChain` and `DSym` defined at the top
  of `NAME.fr` (derivatives of fermions are expanded in place, since
  `Dot` does not distribute over sums). `gamma_products="unsymmetrised"`
  writes MatchmakerEFT's unsymmetrised products instead.
- The formal gauge fields of BMHV counterterms (`basisgen.counterterms`) are
  the gauge bosons of their factors (`Conventions.gauge_fields`): the covariant
  jet $D_{(\mu_1} \cdots D_{\mu_n} A_{\nu)}$ is the average of the $n + 1$
  terms `DSym[W[s_k, a], {others}]` (one per index $s_k$ on the field; nested
  `del`s for a U(1) boson), and a combination of U(1)s is $\sum_j r_j g_j B_j$.
  The spurion gauge fields of a spurion basis (`counterterms.counterterm_basis`
  with `spurions=True`) are, by default, their own background vector classes instead
  (`Conventions.backgrounds`, the "fields" mode). Use
  `counterterms.add_counterterms` (or the `counterterms` option of the writers)
  to add them to a theory.
- Chiral fields carry their projector (`LL = left[lL]`); `ProjM`/`ProjP`
  appear only next to Dirac fields.
- $\psi_a^T C \Gamma \psi_b$ is `CC[psi_a bar].Gamma.psi_b` and
  $\bar\psi_a \Gamma C \bar\psi_b^T$ is `psibar_a.Gamma.CC[psi_b]`, which
  assumes FeynRules' $\overline{\psi^c} = \psi^T C$ ($\eta = \epsilon = -1$).
- FeynRules' covariant derivative acts on a class with the generators of
  the representation of its indices. A complex scalar or vector in
  conjugate representations (an antitriplet) is therefore written as the
  antiparticle of its class: the class is the conjugate field, in the
  representations BasisGen calls unconjugated, with the opposite charges
  (`Conventions.conjugated`). Fermions in conjugate representations are
  not supported (declare the conjugate field instead).
"""

from __future__ import annotations

import dataclasses
import functools
import itertools
import json
import math
import pathlib
import re

from basisgen.optional_sympy_import import sp
from basisgen.radicals import exact_number
from basisgen.reality import has_real_basis
from basisgen.theory import Theory, free_theory, sanitized
from basisgen.serialization import (
    exact,
    field_gauge_keys,
    global_gauge_ids,
    identity_tensors,
    representation_generators,
    Document,
    parse_exact,
    render_operator,
    symmetry_text,
)

PROTECTED = ("alpha", "Ltot", "Quantum", "invepsilonbar", "onelooporder", "sSS", "iCPV")

# Names that cannot be particle classes: FeynRules' class heads (S[1] ==
# {...}; checked for S, which makes LoadModel fail) and protected Mathematica
# symbols. (W works as a class name in FeynRules 2.3.)
RESERVED = frozenset("S F V U T R C D E I N O".split())

# Symbols with a meaning of their own in a model: Mathematica's and FeynRules'
# that it writes or that are protected (heads, constants, options of the
# classes and parameters), the helpers (`HELPERS`), the variables of its
# Lagrangian and the words MatchmakerEFT reserves (`PROTECTED`). A class or
# parameter of the same name would be one of them.
WRITER_SYMBOLS = RESERVED | frozenset(PROTECTED) | frozenset("""
    Pi Sqrt Exp Log Sin Cos Tan Re Im Abs Conjugate Gamma Infinity Degree Dot Plus Times
    Power Sum Range Table Module Block Function Fold Permutations Signature Length SparseArray
    Ga GaAS GaChain DSym DC HC CC FS Eps ProjP ProjM del left right IndexDelta Index IndexRange
    IndexStyle ExpandIndices Mass Width ClassName SelfConjugate Indices QuantumNumbers
    Unphysical Definitions ParameterType Internal External ComplexParameter Value Abelian
    CouplingConstant GaugeBoson Charge StructureConstant Representations FullName
    lagself lagpair lagherm lagany
""".split())
# the dummy indices of the Lagrangian blocks (`_Symbols`: mu1, sp1, ff1, ga1,
# gl1), the blocks (`LBasis1`) and the flavor indices (`Generation`,
# `Generation2`)
WRITER_PATTERN = re.compile(r"^(?:(?:mu|sp|ff|ga|gl)\d+|LBasis\d+|Generation\d*)$")

SYMBOL = re.compile(r"^[A-Za-z][A-Za-z0-9]*$")  # Mathematica symbols, without $


def writer_symbol(name) -> bool:
    """Whether `name` is a symbol that every plain FeynRules model of the
    writer uses with its own meaning (`WRITER_SYMBOLS`, `WRITER_PATTERN`),
    so that no field or parameter can have it."""
    return name in WRITER_SYMBOLS or bool(WRITER_PATTERN.match(name))


MODEL_NAME = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")

HELPERS = """\
(* BasisGen helpers: exact antisymmetrized gamma products and symmetrized
   covariant derivatives *)
GaChain[{mu_}, s1_, s2_] := Ga[mu, s1, s2];
GaChain[{mu_, rest__}, s1_, s2_] := Module[{s}, Ga[mu, s1, s] GaChain[{rest}, s, s2]];
GaAS[mus_List, s1_, s2_] := 1/Length[mus]! Sum[
  Signature[p] GaChain[mus[[p]], s1, s2], {p, Permutations[Range[Length[mus]]]}];
DSym[f_, mus_List] := 1/Length[mus]! Sum[Fold[DC, f, mus[[p]]], {p, Permutations[Range[Length[mus]]]}];
"""


# Names


@dataclasses.dataclass
class Conventions:
    """FeynRules names for a document.

    - `fields`: {field id: class name}; antiparticles get `bar`.
    - `field_indices`: {field id: [factor id or 'flavor']}, the order of the
      class indices after the spin index (for a joint index, of a real
      field in a product of pseudoreal irreps, the representation's id).
    - `always_flavor`: fields whose class has a flavor index even with one
      flavor (it is written as 1).
    - `groups`: {factor id: {group, coupling, boson, structure, eps, dsym,
      adjoint_index}}; `abelian`: {id: {group, coupling, boson, charge}}.
    - `representations`: {representation id: {generator, index}}; for a
      product representation, {generators: {factor id: generator}, index}.
    - `declared`: gauge functions that must be declared as parameters and
      given in `.gauge` (all but FeynRules' built-in `Eps`).
    - `chiral`: {field id: (unphysical class, physical class)} for the
      generated skeleton.
    - `gauge_fields`: {field id: [(factor or U(1) id, coefficient)]} of the
      formal gauge fields of BMHV counterterms (see
      `basisgen.counterterms`): the gauge boson of the factor (coefficient
      None) or, for a combination of U(1)s, the sum of coefficient times
      coupling times boson.
    """

    fields: dict
    field_indices: dict
    groups: dict
    abelian: dict
    representations: dict
    flavor_index: str = "Generation"
    # {number of flavors: flavor index name}, one index per number of
    # flavors (`flavor_index` for the largest; by default `flavor_index`
    # for all)
    flavor_indices: dict = dataclasses.field(default_factory=dict)
    always_flavor: frozenset = frozenset()
    base_model: str = None
    gamma_products: str = "antisymmetrized"
    chiral: dict = dataclasses.field(default_factory=dict)
    vectors: dict = dataclasses.field(default_factory=dict)  # field id -> factor id
    # {index name: FeynRules index style}; by default `index_style`. A UV
    # model and its EFT must use the same styles: MatchmakerEFT identifies
    # index types by them.
    index_styles: dict = dataclasses.field(default_factory=dict)
    # complex scalars in conjugate representations, written as the
    # antiparticles of their classes (see the module docstring)
    conjugated: frozenset = frozenset()
    gauge_fields: dict = dataclasses.field(default_factory=dict)
    # {field id: class name} of the spurion gauge fields written as their
    # own background vector classes (the "fields" mode)
    backgrounds: dict = dataclasses.field(default_factory=dict)
    # {global index type id: FeynRules index name} (the right index of a
    # spurion Omega, `basisgen.omega`)
    global_indices: dict = dataclasses.field(default_factory=dict)
    # the ids of the factors and U(1)s that are global symmetries (no field
    # strength among the fields): not FeynRules gauge groups
    global_factors: frozenset = frozenset()

    @staticmethod
    def generic(doc, gauge_field_mode=None) -> Conventions:
        r"""Names derived from the document's ids.

        `gauge_field_mode`: how the spurion gauge fields of a spurion basis
        (`counterterms.counterterm_basis` with `spurions=True`) are written: "fields" (the default for a
        spurion document), each as its own real background vector class in its
        gauge representation (`W_Q[mu, I]`, no kinetic term), or "identity", as
        the gauge boson of its factor (the $\Omega = 1$ limit; the formal gauge
        fields of an $\Omega = 1$ basis are always written so)."""
        model = doc["model"]
        record = doc.get("options", {}).get("counterterms", {})
        if gauge_field_mode is None:
            spurions = record.get("kind") == "bmhv_spurion_counterterms"
            gauge_field_mode = "fields" if spurions else "identity"
        if gauge_field_mode not in ("fields", "identity"):
            raise ValueError("unknown gauge-field mode %s" % gauge_field_mode)
        reps = {rep["id"]: rep for rep in model["representations"]}
        groups = {}
        for factor in model["gauge"]["factors"]:
            name = re.sub(r"[^A-Za-z0-9]", "", factor["id"])  # SU2_1 -> SU21
            groups[factor["id"]] = dict(
                group=name + "G", coupling="g" + name, boson="V" + name,
                structure="f" + name, eps="eps" + name, dsym="d" + name,
                adjoint_index=name + "A",
            )
        abelian = {}
        for entry in model["gauge"]["abelian"]:
            name = re.sub(r"[^A-Za-z0-9]", "", entry["id"])  # U1_1 -> U11
            abelian[entry["id"]] = dict(
                group=name + "G", coupling="g" + name, boson="V" + name, charge="Y" + name,
            )
        representations = {}
        for rep_id, rep in reps.items():
            if rep["basis"] == "adjoint":
                representations[rep_id] = dict(
                    generator=None, index=groups[rep["factor"]]["adjoint_index"]
                )
            elif "factors" in rep:  # a joint index: one generator per factor
                representations[rep_id] = dict(
                    generator=None, index=rep_id.replace("_", "") + "I",
                    generators={
                        factor: "T{}{}".format(
                            re.sub(r"[^A-Za-z0-9]", "", factor), rep_id.replace("_", ""))
                        for factor in rep["factors"]
                    },
                )
            else:
                representations[rep_id] = dict(
                    generator="T" + rep_id.replace("_", ""), index=rep_id.replace("_", "") + "I"
                )
        fields, field_indices, chiral, vectors = {}, {}, {}, {}
        gauge_fields, backgrounds = {}, {}
        combinations = {
            entry["name"]: entry["abelian_combination"]
            for entry in record.get("gauge_fields", [])
            if "abelian_combination" in entry
        }
        free_abelian = [entry["id"] for entry in model["gauge"]["abelian"]]
        for field in model["fields"]:
            name = field["name"]
            field_indices[name] = [key for key, _ in field_gauge_keys(field, reps)] + [
                "global:" + index_type for index_type in field.get("global", [])
            ] + (["flavor"] if field["flavors"] > 1 else [])
            if field["lorentz"] == "gauge_field":
                if gauge_field_mode == "fields" and "spurion" in field:  # a background class
                    fields[name] = backgrounds[name] = re.sub(
                        r"[^A-Za-z0-9]", "", field.get("display", name)
                    )
                    continue
                # written with the gauge bosons
                if name in combinations:
                    gauge_fields[name] = list(combinations[name].items())
                elif "gauge_factor" in field:
                    gauge_fields[name] = [(field["gauge_factor"], None)]
                elif "abelian_charges" in field:  # sum_j g_j q_j B_j
                    gauge_fields[name] = list(field["abelian_charges"].items())
                else:
                    raise ValueError("gauge field %s of no gauge factor" % name)
                continue
            if field["lorentz"] in ("spinor_L", "spinor_R"):
                chirality = field["lorentz"][-1]
                fields[name] = name + chirality
                chiral[name] = (name + chirality, "f" + name + chirality)
            else:
                fields[name] = name
            if field["lorentz"] == "field_strength":
                if field["gauge"]:
                    factor = reps[field["gauge"][0].rstrip("*")]["factor"]
                    if factor in vectors.values():
                        raise ValueError(
                            "field strengths %s and %s of one gauge factor %s: the FeynRules "
                            "output writes one gauge boson per factor" % (
                                next(f for f, g in vectors.items() if g == factor), name, factor))
                    groups[factor]["boson"] = name
                    field_indices[name] = [factor]
                elif free_abelian:
                    factor = free_abelian.pop(0)
                    abelian[factor]["boson"] = name
                else:
                    raise ValueError("field strength %s of no gauge factor" % name)
                vectors[name] = factor
        # one flavor index per number of flavors: Generation for the largest
        counts = sorted({field["flavors"] for field in model["fields"] if field["flavors"] > 1})
        flavor_indices = {
            n: "Generation" if n == counts[-1] else "Generation%d" % n for n in counts
        }
        return Conventions(
            fields=fields, field_indices=field_indices, groups=groups,
            abelian=abelian, representations=representations, chiral=chiral,
            flavor_indices=flavor_indices,
            vectors=vectors, gauge_fields=gauge_fields, backgrounds=backgrounds,
            global_factors=frozenset(global_gauge_ids(model)),
            global_indices={
                entry["id"]: re.sub(r"[^A-Za-z0-9]", "", entry["id"])
                for entry in model.get("global_indices", [])
            },
            conjugated=frozenset(
                field["name"] for field in model["fields"]
                if conjugate_representation(field, reps) == "all"
                and field["lorentz"] in ("scalar", "vector") and not field.get("self_conjugate")
            ),
        )

    def declared(self) -> set[str]:
        out = set()
        for names in self.groups.values():
            if names["eps"] != "Eps":
                out.add(names["eps"])
            out.add(names["dsym"])
        return out

    def flavor_index_of(self, n) -> str:
        """The flavor index of the fields with `n` flavors."""
        return self.flavor_indices.get(n, self.flavor_index)

    def flavor_style(self, index) -> str:
        """The FeynRules index style of a flavor index: `fl` for
        `flavor_index`, `fl` and letters for the others (MatchmakerEFT
        strips the digits of index names)."""
        if index in self.index_styles:
            return self.index_styles[index]
        if index == self.flavor_index:
            return "fl"
        return "fl" + index_style(int(index[len(self.flavor_index):]))[2:]

    def symbols(self, doc) -> dict[str, str]:
        """{symbol: what it names} of the names these conventions give in
        the model of `doc`, besides its parameters: the classes and their
        antiparticles, the gauge groups (group, coupling, boson, structure
        constants, ...), the representations (generators, indices), the
        flavor and global indices and the invariant tensors. Raises
        ValueError if two of them have one name."""
        out = {}

        def add(name, what):
            if out.setdefault(name, what) != what:
                raise ValueError("FeynRules name %s is %s and %s" % (name, out[name], what))

        for field in doc["model"]["fields"]:
            name = field["name"]
            if name not in self.fields:
                continue
            classes = [self.fields[name]] + ([self.chiral[name][1]] if name in self.chiral else [])
            for class_name in classes:
                add(class_name, "the class of the field %s" % name)
                if field["lorentz"] != "field_strength" and not field.get("self_conjugate"):
                    add(class_name + "bar", "the antiparticle of the field %s" % name)
        for kind, entries in (("gauge factor", self.groups), ("U(1)", self.abelian)):
            for factor, names in entries.items():
                for key, value in names.items():
                    if not value or (key == "boson" and value in self.vectors) or value == "Eps":
                        continue
                    add(value, "the {} of the {} {}".format(key.replace("_", " "), kind, factor))
                    if key == "structure":
                        add(value + "Values", "the values of the structure constants of %s" % factor)
        for rep_id, names in self.representations.items():
            if names["generator"] is None and "generators" not in names:
                continue  # adjoint: the adjoint index of its factor
            add(names["index"], "the index of the representation %s" % rep_id)
            for generator in ([names["generator"]] if names["generator"] else []) + list(
                names.get("generators", {}).values()
            ):
                add(generator, "a generator of the representation %s" % rep_id)
                add(generator + "Values", "the values of a generator of %s" % rep_id)
        for index_type, name in self.global_indices.items():
            add(name, "the global index %s" % index_type)
        for n, name in self.flavor_indices.items():
            add(name, "the flavor index of %d flavors" % n)
        for tensor_id, tensor in doc.get("tensors", {}).items():
            if tensor.get("kind") == "components":
                add(cg_name(tensor_id), "the invariant tensor %s" % tensor_id)
        return out


def conjugate_representation(field, reps):
    """Whether the field's complex representations are conjugated:
    "all", "some" (conjugated and unconjugated ones) or "none". Adjoint
    representations are real; BasisGen marks a conjugate with `*`."""
    conjugated = [t.endswith("*") for t in field["gauge"] if reps[t.rstrip("*")]["basis"] != "adjoint"]
    if not any(conjugated):
        return "none"
    return "all" if all(conjugated) else "some"


def index_style(n):
    """The FeynRules index style of the n-th representation: letters only
    (ixa, ixb, ..., ixz, ixba, ...), as MatchmakerEFT strips the digits of
    index names to find their type."""
    letters = ""
    while True:
        letters = "abcdefghijklmnopqrstuvwxyz"[n % 26] + letters
        n //= 26
        if not n:
            return "ix" + letters


def coefficient_name(name):
    """alpha + alphanumeric version of a document coefficient name (see
    `basisgen.theory.sanitized`)."""
    return "alpha" + sanitized(name)


@functools.lru_cache(maxsize=None, typed=True)
def mathematica_number(value):
    """Mathematica text of a sympy number of Q(sqrt(n), i) (kept: the
    components of a tensor are a few numbers, many times)."""
    text = str(exact_number(value))
    text = re.sub(r"sqrt\((\d+)\)", r"Sqrt[\1]", text)
    return text.replace("**", "^")


# Terms


def _shuffles(blocks):
    """(sign, order) for the shuffles of the blocks (orders keeping the
    order inside each block), with the sign of the permutation."""
    flat = [x for block in blocks for x in block]
    position = {x: n for n, x in enumerate(flat)}
    out = []

    def recurse(rest, order):
        if not any(rest):
            permutation = [position[x] for x in order]
            inversions = sum(
                1 for i in range(len(permutation)) for j in range(i + 1, len(permutation))
                if permutation[i] > permutation[j]
            )
            out.append(((-1) ** inversions, list(order)))
            return
        for n, block in enumerate(rest):
            if block:
                recurse(rest[:n] + [block[1:]] + rest[n + 1:], order + [block[0]])

    recurse([list(block) for block in blocks], [])
    return out


class _Symbols:
    """FeynRules index symbols of one Lagrangian block."""

    def __init__(self):
        self.used = []
        self._maps = {}
        self._counters = {}

    def _new(self, prefix):
        n = self._counters.get(prefix, 0) + 1
        self._counters[prefix] = n
        symbol = "{}{}".format(prefix, n)
        if symbol not in self.used:
            self.used.append(symbol)
        return symbol

    def get(self, prefix, label):
        key = (prefix, label)
        if key not in self._maps:
            self._maps[key] = self._new(prefix)
        return self._maps[key]

    def reset(self, keep_flavors=True):
        """New monomial: forget the label maps (but the flavor labels of
        the operator, with `keep_flavors`) and reuse the symbols."""
        self._maps = {
            key: value for key, value in self._maps.items()
            if keep_flavors and key[0] == "ff"
        }
        self._counters = {
            key: value for key, value in self._counters.items()
            if keep_flavors and key == "ff"
        }


class TermWriter:
    """FeynRules text of document operators."""

    def __init__(self, doc, conventions):
        self.doc = doc
        self.conventions = conventions
        self.fields = {field["name"]: field for field in doc["model"]["fields"]}
        self.reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        self.tensors = doc["tensors"]
        self.identities = identity_tensors(doc)  # tensors in components that are deltas
        self.generator_scale = {}  # tensor id -> (scale, FeynRules name)
        for rep in doc["model"]["representations"]:
            for factor, entry in representation_generators(rep).items():
                self.generator_scale[entry["tensor"]] = (
                    parse_exact(entry["scale"]), generator_name(conventions, rep, factor)
                )

    # fields

    def _field_indices(self, slot, symbols, spin):
        field = self.fields[slot["field"]]
        indices = [spin] if field["statistics"] == "fermion" else []
        if field["lorentz"] == "vector":
            indices = [symbols.get("mu", label) for label in slot["indices"]]
        gauge = slot.get("gauge", {})
        for kind in self.conventions.field_indices[slot["field"]]:
            if kind.startswith("global:"):
                indices.append(symbols.get("gl", slot["global"][kind[len("global:"):]]))
            elif kind == "flavor":
                if "flavor" in slot:
                    indices.append(symbols.get("ff", slot["flavor"]))
                else:
                    indices.append("1")
            elif kind in gauge:
                indices.append(symbols.get("ga", gauge[kind]))
        if (
            "flavor" in slot
            and "flavor" not in self.conventions.field_indices[slot["field"]]
        ):
            raise ValueError("field %s has no flavor index" % slot["field"])
        return indices

    def field(self, slot, symbols, barred=False, spin=None, physical=False):
        """The field without derivatives. With `physical`, a chiral field
        is written with its (Dirac) physical class: inside CC[], where
        FeynRules mishandles the unphysical chiral classes (see
        `bilinear`)."""
        field = self.fields[slot["field"]]
        name = self.conventions.fields[slot["field"]]
        if physical and slot["field"] in self.conventions.chiral:
            name = self.conventions.chiral[slot["field"]][1]
        if field["lorentz"] == "field_strength":
            mu, nu = (symbols.get("mu", label) for label in slot["indices"])
            adjoint = list(slot.get("gauge", {}).values())
            return "FS[{}]".format(", ".join(
                [name, mu, nu] + [symbols.get("ga", a) for a in adjoint]
            ))
        conjugate = slot["conjugate"] != (slot["field"] in self.conventions.conjugated)
        if barred or (conjugate and field["statistics"] == "boson"):
            name += "bar"
        indices = self._field_indices(slot, symbols, spin)
        return "{}[{}]".format(name, ", ".join(indices)) if indices else name

    def derivatives(self, slot, symbols):
        return [symbols.get("mu", label) for label in slot.get("derivatives", [])]

    @staticmethod
    def symmetrized_jet(token, mus, covariant, scale="(1/{})*({})", plus=" + ", times="{}*{}",
                        dc="DC[{}, {}]", dsym="DSym[{}, {{{}}}]", partial="del[{}, {}]"):
        """D_(mu_1 ... D_mu_n A_nu): the average, over the index k on the
        field (`token(mu_k)`), of the symmetrized covariant derivatives in
        the others (`dc`, `dsym`), or of nested partial derivatives
        (`partial`) when not `covariant` (an abelian field, for which they
        commute). The formats default to FeynRules'."""
        terms = {}  # text -> multiplicity (an index traced inside the slot repeats terms)
        for k, mu in enumerate(mus):
            text = token(mu)
            others = mus[:k] + mus[k + 1:]
            if not covariant:
                for nu in others:
                    text = partial.format(text, nu)
            elif len(others) == 1:
                text = dc.format(text, others[0])
            elif others:
                text = dsym.format(text, ", ".join(others))
            terms[text] = terms.get(text, 0) + 1
        if len(terms) == 1:
            (text,) = terms
            return text
        return scale.format(len(mus), plus.join(
            t if n == 1 else times.format(n, t) for t, n in terms.items()
        ))

    def gauge_field(self, slot, symbols):
        """The covariant symmetrized jet D_(mu_1 ... D_mu_n A_nu) of a
        formal gauge field (`symmetrized_jet`): in the "identity" mode,
        the gauge boson of its factor (`DC`/`DSym` in the adjoint; `del`
        for a U(1)) or the combination of U(1) bosons; in the "fields"
        mode, its own background vector class (`Conventions.backgrounds`)."""
        mus = [symbols.get("mu", label) for label in slot["indices"] + slot.get("derivatives", [])]
        adjoint = [symbols.get("ga", label) for label in slot.get("gauge", {}).values()]

        def token(name):
            return lambda mu: "{}[{}]".format(name, ", ".join([mu] + adjoint))

        if slot["field"] in self.conventions.backgrounds:
            name = self.conventions.backgrounds[slot["field"]]
            return self.symmetrized_jet(token(name), mus, bool(adjoint))
        out = []
        for factor, coefficient in self.conventions.gauge_fields[slot["field"]]:
            names = self.conventions.groups.get(factor) or self.conventions.abelian[factor]
            text = self.symmetrized_jet(token(names["boson"]), mus, factor in self.conventions.groups)
            if coefficient is not None:
                coefficient = parse_exact(coefficient)
                text = "{}{}*{}".format(
                    "" if coefficient == 1 else "({})*".format(mathematica_number(coefficient)),
                    names["coupling"], text,
                )
            out.append(text)
        return out[0] if len(out) == 1 else "({})".format(" + ".join(out))

    def boson(self, slot, symbols):
        if self.fields[slot["field"]]["lorentz"] == "gauge_field":
            return self.gauge_field(slot, symbols)
        token = self.field(slot, symbols)
        mus = self.derivatives(slot, symbols)
        if not mus:
            return token
        if len(mus) == 1:
            return "DC[{}, {}]".format(token, mus[0])
        return "DSym[{}, {{{}}}]".format(token, ", ".join(mus))

    def fermion_terms(self, slot, symbols, barred, spin, physical=False):
        """[(weight, token)]: the symmetrized derivatives expanded."""
        token = self.field(slot, symbols, barred, spin, physical)
        mus = self.derivatives(slot, symbols)
        if not mus:
            return [(1, token)]
        orders = list(itertools.permutations(mus))
        out = []
        for order in orders:
            text = token
            for mu in order:
                text = "DC[{}, {}]".format(text, mu)
            out.append((sp.Rational(1, len(orders)), text))
        return out

    # bilinears

    def _gamma(self, labels, symbols, left, right, blocks=None):
        """Gamma^(k) with indices `labels`. `blocks`: a partition of the
        labels into sets that are contracted with tensors already
        antisymmetric in them. With a single block, the plain product is
        exact. (With several, so is the antisymmetrization over the
        shuffles of the blocks, k!/prod |block|! terms, but a sum of
        shuffles is not closed under the reversal of h.c., and FeynRules'
        CheckHermiticity, which compares gamma strings, then fails: the
        full antisymmetrization is used instead.)"""
        mus = [symbols.get("mu", label) for label in labels]
        if len(mus) == 1:
            return "Ga[{}, {}, {}]".format(mus[0], left, right)
        if self.conventions.gamma_products != "antisymmetrized":
            return "GaChain[{{{}}}, {}, {}]".format(", ".join(mus), left, right)
        if blocks is None or len(blocks) > 1:
            return "GaAS[{{{}}}, {}, {}]".format(", ".join(mus), left, right)
        symbol = {label: mu for label, mu in zip(labels, mus)}
        terms = []
        for sign, order in _shuffles([[symbol[l] for l in block] for block in blocks]):
            terms.append("{}GaChain[{{{}}}, {}, {}]".format(
                "-" if sign < 0 else "+", ", ".join(order), left, right
            ))
        factor = sp.Rational(
            math.prod(math.factorial(len(block)) for block in blocks),
            math.factorial(len(mus)),
        )
        body = " ".join(terms).lstrip("+")
        if len(terms) == 1:
            return body if factor == 1 else "{}*{}".format(mathematica_number(factor), body)
        return "({})*({})".format(mathematica_number(factor), body)

    @staticmethod
    def antisymmetry_blocks(monomial):
        """{bilinear index: blocks} for the gamma products (see `_gamma`).
        A block is a set of indices contracted with one field strength,
        Levi-Civita tensor or already antisymmetrized gamma product. For
        Gamma^(k) x Gamma_(k) this cuts k!^2 terms to k!."""
        owners = {}
        for position, slot in enumerate(monomial["slots"]):
            # the indices of a field strength are antisymmetric
            kind = "F" if len(slot.get("indices", [])) == 2 else "V"
            for label in slot.get("indices", []):
                owners.setdefault(label, []).append((kind, position))
            for label in slot.get("derivatives", []):
                owners.setdefault(label, []).append(("D", position))
        for index, bilinear in enumerate(monomial["bilinears"]):
            for label in bilinear["gamma"]:
                owners.setdefault(label, []).append(("G", index))
        for index, epsilon in enumerate(monomial["epsilons"]):
            for label in epsilon:
                owners.setdefault(label, []).append(("E", index))
        done, out = set(), {}
        for index, bilinear in enumerate(monomial["bilinears"]):
            labels = bilinear["gamma"]
            if len(labels) < 2:
                continue
            blocks = {}
            for label in labels:
                (other,) = [o for o in owners[label] if o != ("G", index)]
                antisymmetric = other[0] in ("F", "E") or (other[0] == "G" and other[1] in done)
                key = other if antisymmetric else ("single", label)
                blocks.setdefault(key, []).append(label)
            out[index] = list(blocks.values())
            done.add(index)
        return out

    def bilinear(self, monomial, bilinear, symbols, blocks=None):
        """(c-number spin matrices, [(weight, dot product)]).

        The fields inside CC[] use their physical classes: FeynRules
        mishandles CC[] of the unphysical chiral classes when a term has two
        C pairings (CheckHermiticity fails for (LR^T C LR)(LRbar C LRbar^T)).
        In NDR this is the same operator, since the bilinear's projector
        already selects the chirality."""
        slots = monomial["slots"]
        left, right = slots[bilinear["left"]], slots[bilinear["right"]]
        kind = bilinear["kind"]
        if "other_projector" in bilinear:
            raise NotImplementedError("bilinears with two projectors (BMHV): the FeynRules output is for NDR")
        projector = "ProjM" if bilinear["projector"] == "L" else "ProjP"
        dirac = {
            position: self.fields[slots[position]["field"]]["lorentz"] == "spinor_Dirac"
            for position in (bilinear["left"], bilinear["right"])
        }
        matrices = []  # (kind, data) in spinor-chain order
        if kind == "Cbar" and dirac[bilinear["left"]]:
            matrices.append(("P", projector))
        if bilinear["gamma"]:
            matrices.append(("G", bilinear["gamma"]))
        if kind != "Cbar" and dirac[bilinear["right"]]:
            matrices.append(("P", projector))

        s_left = symbols._new("sp")
        s_right = s_left if not matrices else symbols._new("sp")
        spins = [s_left] + [symbols._new("sp") for _ in matrices[1:]] + [s_right]
        factors = []
        for (what, data), (a, b) in zip(matrices, zip(spins, spins[1:])):
            if what == "P":
                factors.append("{}[{}, {}]".format(data, a, b))
            else:
                factors.append(self._gamma(data, symbols, a, b, blocks))

        if kind == "bar":
            lefts = self.fermion_terms(left, symbols, True, s_left)
            rights = self.fermion_terms(right, symbols, False, s_right)
        elif kind == "C":
            lefts = [
                (w, "CC[{}]".format(t))
                for w, t in self.fermion_terms(left, symbols, True, s_left, physical=True)
            ]
            rights = self.fermion_terms(right, symbols, False, s_right)
        else:
            lefts = self.fermion_terms(left, symbols, True, s_left)
            rights = [
                (w, "CC[{}]".format(t))
                for w, t in self.fermion_terms(right, symbols, False, s_right, physical=True)
            ]
        products = [(wl * wr, "{}.{}".format(tl, tr)) for wl, tl in lefts for wr, tr in rights]
        return factors, products

    # gauge tensors

    def gauge(self, entry, symbols):
        tensor = self.tensors[entry["tensor"]]
        labels = [symbols.get("ga", label) for label in entry["indices"]]
        kind = tensor["kind"]
        if kind == "generators":
            scale, generator = self.generator_scale[entry["tensor"]]
            text = "{}[{}]".format(generator, ", ".join(labels))
            if scale != 1:
                text = "{}*{}".format(mathematica_number(1 / scale), text)
            return text
        if entry["tensor"] in self.identities:  # a Kronecker delta
            return "IndexDelta[{}]".format(", ".join(labels))
        if kind == "components":
            return "{}[{}]".format(cg_name(entry["tensor"]), ", ".join(labels))
        names = self.conventions.groups[self.reps[tensor["indices"][0].rstrip("*")]["factor"]]
        name = {
            "structure_constants": names["structure"],
            "symmetric_constants": names["dsym"],
            "levi_civita": names["eps"],
        }[kind]
        return "{}[{}]".format(name, ", ".join(labels))

    # monomials and operators

    def monomial(self, monomial, symbols):
        """FeynRules text of a monomial."""
        symbols.reset()
        factors = []
        in_bilinear = set()
        blocks = self.antisymmetry_blocks(monomial)
        for index, bilinear in enumerate(monomial["bilinears"]):
            in_bilinear.update((bilinear["left"], bilinear["right"]))
            matrices, products = self.bilinear(monomial, bilinear, symbols, blocks.get(index))
            factors += matrices
            if len(products) == 1:
                factors.append("({})".format(products[0][1]))
            else:
                factors.append("({})".format(" + ".join(
                    "{}*{}".format(mathematica_number(w), t) for w, t in products
                )))
        for position, slot in enumerate(monomial["slots"]):
            if position not in in_bilinear:
                factors.append(self.boson(slot, symbols))
        for epsilon in monomial["epsilons"]:
            factors.append("Eps[{}]".format(", ".join(symbols.get("mu", l) for l in epsilon)))
        for entry in monomial["gauge"]:
            factors.append(self.gauge(entry, symbols))
        return "*".join(factors) if factors else "1"

    def coefficient(self, op, symbols, parameter=None):
        """The parameter (by default `alpha` + the coefficient name) with the
        flavor indices of the operator's coefficient."""
        name = parameter or coefficient_name(op["coefficient"]["name"])
        indices = [symbols.get("ff", label) for label in op["coefficient"]["indices"]]
        return "{}[{}]".format(name, ", ".join(indices)) if indices else name

    def operator(self, op, symbols, parameter=None, factor=None, diagonal=False):
        """`coefficient * (operator)`; flavor symbols are shared by the terms.
        The coefficient is `factor` (Mathematica text without flavor
        indices; "" for 1) or else `parameter` with flavor indices (see
        `coefficient`). With `diagonal`, `factor` multiplies the Kronecker
        delta of the two flavor indices: they get the same symbol."""
        symbols.reset(keep_flavors=False)
        if diagonal:
            first, second = op["coefficient"]["indices"]
            symbols._maps[("ff", second)] = symbols.get("ff", first)
        coefficient = factor if factor is not None else self.coefficient(op, symbols, parameter)
        terms = []
        for term in op["terms"]:
            text = self.monomial(term["monomial"], symbols)
            factor = parse_exact(term["factor"])
            if factor == 1:
                terms.append(text)
            else:
                terms.append("({})*{}".format(mathematica_number(factor), text))
        body = terms[0] if len(terms) == 1 else "(" + " + ".join(terms) + ")"
        couplings = self.couplings(op)
        if couplings:
            body = "{}*{}".format(couplings, body)
        return "{}*{}".format(coefficient, body) if coefficient else body

    def couplings(self, op):
        """The coupling factor of an operator (its `couplings`), or ""."""
        out = []
        for name, power in (op.get("couplings") or {}).items():
            names = self.conventions.groups.get(name) or self.conventions.abelian[name]
            out.append(names["coupling"] if power == 1 else "{}^({})".format(names["coupling"], power))
        return "*".join(out)


def generator_name(conventions, rep, factor):
    """The FeynRules name of the generators of `factor` on a representation
    entry of a document."""
    names = conventions.representations[rep["id"]]
    return names["generators"][factor] if "factors" in rep else names["generator"]


def cg_name(tensor_id):
    return "CG" + re.sub(r"[^A-Za-z0-9]", "", tensor_id)


# Which operators enter the Lagrangian, and how


CC_CONVENTION = "the CC[] mapping assumes eta = epsilon = -1"


def check_export_options(doc, green_basis=True, conventions=None) -> list[str]:
    """Problems with a document for the FeynRules output (a list of
    messages; the first one is MatchmakerEFT's requirement), those of its
    fields included (`target_problems`; `conventions`: by default the
    generic ones). `green_basis`: the operators must form a Green's basis
    (an EFT)."""
    options = doc.get("options", {})
    problems = []
    if doc["conventions"]["gamma5"] != "NDR":
        problems.append("MatchmakerEFT uses NDR (anticommuting gamma5)")
    if doc["conventions"]["charge_conjugation"] != {"eta": -1, "epsilon": -1}:
        problems.append(CC_CONVENTION)
    if not options.get("reduce_statistics", True):
        problems.append("statistics must be imposed (reduce_statistics=True)")
    if green_basis and not options.get("ibp", False):
        problems.append("a Green's basis needs ibp=True")
    if green_basis and options.get("ignore_lower_dimension"):
        problems.append("all dimensions are needed (ignore_lower_dimension=False)")
    if conventions is None:
        conventions = Conventions.generic(doc)
    return problems + target_problems(doc, conventions)


def group_problems(doc):
    """The gauge factors of a document that the FeynRules text cannot
    declare: those that are not SU(N) (a list of messages). The rest of the
    model (its theory, names and terms) does not depend on them, so these
    stop only the writing of the text, not the documents and matching
    problems that other tools read."""
    return [
        "gauge factor %s (algebra %s): the FeynRules output writes SU(N) gauge groups "
        "only, not SO(N), Sp(N) or the exceptional algebras" % (factor["id"], factor["algebra"])
        for factor in doc["model"]["gauge"]["factors"] if not factor["algebra"].startswith("A")
    ]


def target_problems(doc, conventions):
    """The fields of a document that the FeynRules output cannot write (a
    list of messages), with its `group_problems`."""
    reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
    problems = group_problems(doc)
    for field in doc["model"]["fields"]:
        kind = conjugate_representation(field, reps)
        if kind == "all" and field["name"] not in conventions.conjugated:
            problems.append(
                "field %s: FeynRules output of %s in conjugate representations is not supported "
                "(declare its conjugate instead)" % (
                    field["name"], "fermions" if field["statistics"] == "fermion" else "fields"))
        elif kind == "some":
            problems.append(
                "field %s mixes conjugate and unconjugated complex representations: not "
                "supported by the FeynRules output" % field["name"])
        if field.get("self_conjugate") and not all(
            has_real_basis(reps[t.rstrip("*")]) for t in field["gauge"]
        ):
            problems.append(
                "real field %s in pseudoreal representations (%s) with one index for each: its "
                "components are complex, X^* = epsilon epsilon X for a (2, 2), not supported "
                "by the FeynRules output (BasisGen's documents give it a joint real index)"
                % (field["name"], ", ".join(field["gauge"])))
    return problems


def split_symmetry(doc, op):
    """The coefficients of an operator split into one per kept shape
    tuple: [(suffix, symmetry, n_components)], suffix `s1`, `s2`, ...."""
    from basisgen.statistics_reduction import gl_dimension

    fields = {field["name"]: field for field in doc["model"]["fields"]}
    coefficient = op["coefficient"]
    symmetry = coefficient["symmetry"]
    field_of = {
        slot["flavor"]: slot["field"]
        for term in op["terms"] for slot in term["monomial"]["slots"] if "flavor" in slot
    }
    grouped = {label for group in symmetry["groups"] for label in group}
    rest = math.prod(
        fields[field_of[label]]["flavors"] for label in coefficient["indices"] if label not in grouped
    )
    out = []
    for k, shapes in enumerate(symmetry["shapes"], 1):
        n = rest * math.prod(
            gl_dimension(tuple(shape), fields[field_of[group[0]]]["flavors"])
            for group, shape in zip(symmetry["groups"], shapes)
        )
        out.append(("s%d" % k, dict(symmetry, shapes=[shapes], complete=False), n))
    return out


def split_coefficients(doc, needs_split):
    """`doc` (with a theory) with the operators for which
    `needs_split(op)` holds written as one operator per kept shape tuple
    (`split_symmetry`), each with its own parameter `<parameter>s<k>`
    (same reality, indices and Wilson-coefficient flag). Only operators
    whose coefficient is a bare flavored parameter are split. Returns
    (document, {split operator id: (original operator id, parameter of
    the part whose shapes conjugation gives)})."""
    from basisgen.serialization import operator_id

    theory = doc["theory"]
    parameters = {p["name"]: p for p in theory["parameters"]}
    terms = {term["operator"]: term for term in theory["terms"]}
    split = {}
    new_classes, new_terms, new_parameters = [], [], []
    replaced = {}
    for cls in doc["classes"]:
        operators = []
        for op in cls["operators"]:
            term = terms.get(op["id"])
            parameter = term and term["coefficient"]
            if (
                term is None or parameter not in parameters or term.get("flavor")
                or not op["coefficient"]["indices"] or not needs_split(op)
            ):
                operators.append(op)
                continue
            parts = split_symmetry(doc, op)
            permuted = _conjugate_shapes(op)
            names = {_shape_key(symmetry["shapes"][0]): parameter + suffix for suffix, symmetry, _ in parts}
            replaced[parameter] = []
            for suffix, symmetry, n in parts:
                coefficient = dict(
                    op["coefficient"], name=op["coefficient"]["name"] + suffix,
                    symmetry=symmetry, n_components=n,
                )
                part = dict(op, coefficient=coefficient, id=operator_id(op["terms"], symmetry))
                operators.append(part)
                name = parameter + suffix
                key = _shape_key(symmetry["shapes"][0])
                conjugate = names.get(permuted(key)) if permuted else None
                split[part["id"]] = (op["id"], conjugate)
                new_terms.append(dict(term, operator=part["id"], coefficient=name))
                replaced[parameter].append(dict(parameters[parameter], name=name))
        new_classes.append(dict(cls, operators=operators))
    for p in theory["parameters"]:
        new_parameters += replaced.get(p["name"], [p])
    kept_terms = [t for t in theory["terms"] if t["coefficient"] not in replaced]
    new_theory = dict(theory, parameters=new_parameters, terms=kept_terms + new_terms)
    return dict(doc, classes=new_classes, theory=new_theory), split


def _shape_key(shapes):
    return tuple(tuple(shape) for shape in shapes)


def _conjugate_shapes(op):
    """The map of kept shape tuples under hermitian conjugation of a
    'self' operator (its flavor map permutes the groups), or None."""
    hermiticity = op.get("hermiticity") or {}
    if hermiticity.get("kind") != "self":
        return None
    flavor_map = hermiticity.get("flavor_map", {})
    groups = op["coefficient"]["symmetry"]["groups"]
    index_of = {frozenset(group): n for n, group in enumerate(groups)}
    image = [index_of[frozenset(flavor_map.get(l, l) for l in group)] for group in groups]

    def permuted(shapes):
        out = list(shapes)
        for n, target in enumerate(image):
            out[target] = shapes[n]
        return tuple(out)

    return permuted


# The model


class ModelWriter:
    """The plain FeynRules model of a document with a theory section (see
    `basisgen.theory`): the theory and nothing else (unbroken phase, no
    gauge fixing; the gauge-group data as `Definitions` and the invariant
    tensors as parameters with `Value`s). Without a theory section, every
    operator gets a free `alpha` coefficient.

    Subclasses for other targets change the hooks: `description`,
    `tensor_values`, `feynman_gauge`, `needs_split`, `hermitized`,
    `_check_target`, `_check_names`, `_wrap_total`, `_extra_blocks`,
    `_boson_class_names`, `_extra_boson_classes`, `_mass_extra` and
    `files`."""

    description = "a theory"  # in the header of NAME.fr
    tensor_values = True  # the values of the gauge tensors in NAME.fr
    feynman_gauge = False  # FeynmanGauge = True in NAME.fr

    def __init__(self, doc, name, conventions=None, allow_unanalysed=False):
        if "theory" not in doc:
            doc = dict(doc, theory=free_theory(doc, allow_unanalysed=allow_unanalysed))
        self.name = name
        # coefficients whose kept shapes the model cannot take as one
        # parameter: one per shape tuple
        doc, self.split = split_coefficients(doc, self.needs_split)
        self.doc = doc
        self.conventions = conventions or Conventions.generic(doc)
        self.terms = TermWriter(doc, self.conventions)
        self.fields = {field["name"]: field for field in doc["model"]["fields"]}
        self.reps = {rep["id"]: rep for rep in doc["model"]["representations"]}
        self.allow_unanalysed = allow_unanalysed
        self.theory = Theory(doc, allow_unanalysed)
        self.coefficients = {}  # operator id -> coefficient text
        self.classes = []  # (class, [(op, role)])
        for cls, entries in self.theory.classes():
            self.classes.append((cls, [(op, role) for op, role, _ in entries]))
            self.coefficients.update((op["id"], text) for op, _, text in entries)
        self.warnings = []
        self._check_target()
        self._check_names()

    def _check_target(self):
        """The problems that make the model wrong; the gauge groups that the
        text cannot declare are refused when it is written (`fr_file`)."""
        groups = set(group_problems(self.doc))
        for problem in target_problems(self.doc, self.conventions):
            if problem not in groups:
                raise NotImplementedError(problem)
        problems = check_export_options(self.doc, green_basis=False, conventions=self.conventions)
        if CC_CONVENTION in problems and self._charge_conjugation_pairings():
            raise ValueError(
                "the document's charge conjugation convention is %s: %s, which the operators with "
                "charge-conjugate pairings need" % (self.doc["conventions"]["charge_conjugation"],
                                                    CC_CONVENTION))

    def _charge_conjugation_pairings(self) -> bool:
        """Whether an operator of the theory has a pairing psi^T C psi (or
        its conjugate), written with CC[]."""
        return any(
            bilinear["kind"] in ("C", "Cbar")
            for _, ops in self.classes for op, _ in ops
            for term in op["terms"] for bilinear in term["monomial"]["bilinears"]
        )

    def _check_names(self):
        if not MODEL_NAME.match(self.name):
            raise ValueError("model name %r: use letters, digits and _" % self.name)
        names = list(self.conventions.fields.values())
        for group in self.conventions.groups.values():  # (FeynRules' Eps for a group's epsilon)
            names += [v for k, v in group.items() if v and not (k == "eps" and v == "Eps")]
        symbols = self.conventions.symbols(self.doc)  # also: no two of them with one name
        for name in names + list(symbols):
            if not SYMBOL.match(name):
                raise ValueError("%r is not a Mathematica symbol (letters and digits)" % name)
        for name in self.theory.parameters:
            if not SYMBOL.match(name):
                raise ValueError(
                    "parameter %s: not a Mathematica symbol (letters and digits; _ makes a "
                    "pattern), which a FeynRules model needs; rename it for this export "
                    "(Document.edit)" % name)
        for word in PROTECTED:
            for name in names:
                if word in name:
                    raise ValueError("FeynRules name %s contains %s" % (name, word))
        own = set(self.conventions.flavor_indices.values()) or (  # the flavor indices
            {self.conventions.flavor_index} if self._flavor_indices() else set())
        reserved = sorted(name for name in (set(names) | set(symbols)) - own if writer_symbol(name))
        if reserved:
            raise ValueError(
                "reserved FeynRules names %s (%s): FeynRules, Mathematica or the model's Lagrangian "
                "use them; rename the fields" % (reserved, "; ".join(
                    symbols.get(name, "a name of the model") for name in reserved)))
        for name in self.theory.parameters:
            if writer_symbol(name) or name in symbols:
                raise ValueError("parameter %s: %s in the FeynRules model; rename it" % (
                    name, "a symbol of FeynRules, Mathematica or the model's Lagrangian"
                    if writer_symbol(name) else "the name of " + symbols[name]))

    # coefficients

    def needs_split(self, op) -> bool:
        """Whether the coefficient of `op` is written as one parameter per
        kept shape tuple: the flavored couplings are general tensors, so
        when a general coefficient is not exact (`complete` false) and
        there are several shape tuples."""
        symmetry = op["coefficient"]["symmetry"]
        return not symmetry["complete"] and len(symmetry["shapes"]) > 1

    def parameter(self, op) -> str | None:
        """The parameter that is the whole coefficient of `op`, or None."""
        return self.theory.bare_parameter(self.coefficients[op["id"]], op)

    def is_complex(self, op, role) -> bool:
        parameter = self.parameter(op)
        if parameter is None:
            return role != "self"
        return self.theory.is_complex(parameter)

    def coefficient_declarations(self) -> list[str]:
        out = []
        flavors_of = self.parameter_flavors()
        for parameter in self.theory.data["parameters"]:
            entry = ["    ParameterType -> Internal"]
            n = parameter["indices"]
            if n:
                flavors = flavors_of.get(parameter["name"], [None] * n)
                entry.append("    Indices -> {{{}}}".format(", ".join(
                    "Index[{}]".format(self.conventions.flavor_index_of(k)) for k in flavors
                )))
            if not parameter["real"]:
                entry.append("    ComplexParameter -> True")
            out.append("  {} == {{\n{}\n  }}".format(parameter["name"], ",\n".join(entry)))
        return out

    def parameter_flavors(self) -> dict[str, list[int]]:
        """{flavored parameter: the numbers of flavors of its indices}, from
        the operators it is the coefficient of."""
        out = {}
        for _, op, _, text in self.theory.terms:
            parameter = self.theory.bare_parameter(text, op)
            if parameter is None or not op["coefficient"]["indices"]:
                continue
            field_of = {
                slot["flavor"]: slot["field"]
                for term in op["terms"] for slot in term["monomial"]["slots"] if "flavor" in slot
            }
            flavors = [self.fields[field_of[label]]["flavors"] for label in op["coefficient"]["indices"]]
            if out.setdefault(parameter, flavors) != flavors:
                raise ValueError("parameter %s is the coefficient of operators with different "
                                 "numbers of flavors" % parameter)
        return out

    def operator_text(self, op, symbols) -> str:
        text = self.coefficients[op["id"]]
        parameter = self.parameter(op)
        scale = self.theory.factor(op)  # the term's canonical factor
        if parameter is not None:
            out = self.terms.operator(op, symbols, parameter=parameter)
            return out if scale == 1 else "({})*{}".format(mathematica_number(scale), out)
        diagonal = self.theory.is_diagonal(op)
        expression = self.theory.expression(text) * scale
        if expression == 1:
            return self.terms.operator(op, symbols, factor="", diagonal=diagonal)
        factor = "({})".format(sp.mathematica_code(expression))
        return self.terms.operator(op, symbols, factor=factor, diagonal=diagonal)

    def hermitized(self, op, role) -> bool:
        r"""A hermitian operator with flavor indices and a complex coefficient
        $C$: written as $(C O + \text{h.c.})/2$."""
        return role == "self" and bool(op["coefficient"]["indices"]) and self.is_complex(op, role)

    # gauge functions

    def used_tensors(self) -> set[str]:
        used = set()
        for _, ops in self.classes:
            for op, _ in ops:
                for term in op["terms"]:
                    used.update(entry["tensor"] for entry in term["monomial"]["gauge"])
        return used

    def _index_name(self, index_type):
        return self.conventions.representations[index_type.rstrip("*")]["index"]

    def gauge_function(self, tensor_id) -> tuple[str, bool] | None:
        """(FeynRules name, needs a declaration) of a tensor, or None for
        generators and structure constants."""
        tensor = self.doc["tensors"][tensor_id]
        kind = tensor["kind"]
        if tensor_id in self.terms.identities:  # IndexDelta
            return None
        if kind == "components":
            return cg_name(tensor_id), True
        if kind not in ("levi_civita", "symmetric_constants"):
            return None
        names = self.conventions.groups[self.reps[tensor["indices"][0].rstrip("*")]["factor"]]
        if kind == "levi_civita":
            return names["eps"], names["eps"] != "Eps"
        return names["dsym"], True

    def global_group_tensors(self) -> list[tuple[str, str, object]]:
        """[(FeynRules name, tensor id, scale)] of the structure constants
        and generators of the global factors, which are not gauge groups:
        they are tensor parameters."""
        c = self.conventions
        out = []
        for rep in self.doc["model"]["representations"]:
            if rep["basis"] == "adjoint" and rep["factor"] in c.global_factors:
                out.append((c.groups[rep["factor"]]["structure"], rep["structure_constants"], 1))
            for factor, entry in representation_generators(rep).items():
                if factor in c.global_factors:
                    out.append((generator_name(c, rep, factor), entry["tensor"], parse_exact(entry["scale"])))
        return out

    def _tensor_declaration(self, name, tensor, scale=1):
        """The M$Parameters entry of a tensor parameter, with every component
        as its `Value` (as FeynRules needs for tensor parameters) if
        `tensor_values`."""
        components = {tuple(key): scale * parse_exact(v) for key, v in tensor["components"]}
        value = ""
        if self.tensor_values:
            value = ",\n    Value -> {{{}}}".format(", ".join(
                "{}[{}] -> {}".format(
                    name, ", ".join(str(i + 1) for i in key), mathematica_number(components.get(key, 0)),
                )
                for key in itertools.product(*(range(n) for n in self._dims(tensor)))
            ))
        complex_ = any(sp.im(v) != 0 for v in components.values())
        return (
            "  {} == {{\n    ParameterType -> Internal,\n    Indices -> {{{}}},\n"
            "    ComplexParameter -> {}{}\n  }}".format(
                name, ", ".join("Index[{}]".format(self._index_name(t)) for t in tensor["indices"]),
                "True" if complex_ else "False", value,
            )
        )

    def gauge_declarations(self) -> list[str]:
        out, seen = [], set()
        for name, tensor_id, scale in self.global_group_tensors():
            if name not in seen:
                seen.add(name)
                out.append(self._tensor_declaration(name, self.doc["tensors"][tensor_id], scale))
        for tensor_id in sorted(self.used_tensors()):
            function = self.gauge_function(tensor_id)
            if function is None or not function[1] or function[0] in seen:
                continue
            seen.add(function[0])
            tensor = self.doc["tensors"][tensor_id]
            value = ""
            if self.tensor_values:
                # every component, as FeynRules needs for tensor parameters
                components = {tuple(key): parse_exact(v) for key, v in tensor["components"]}
                value = ",\n    Value -> {{{}}}".format(", ".join(
                    "{}[{}] -> {}".format(
                        function[0], ", ".join(str(i + 1) for i in key),
                        mathematica_number(components.get(key, 0)),
                    )
                    for key in itertools.product(*(range(n) for n in self._dims(tensor)))
                ))
            out.append(
                "  {} == {{\n    ParameterType -> Internal,\n    Indices -> {{{}}},\n"
                "    ComplexParameter -> {}{}\n  }}".format(
                    function[0],
                    ", ".join("Index[{}]".format(self._index_name(t)) for t in tensor["indices"]),
                    "True" if any("I" in value for _, value in tensor["components"]) else "False",
                    value,
                )
            )
        return out

    def _sparse_array(self, components, dims, scale=1):
        rules = ", ".join(
            "{{{}}} -> {}".format(
                ", ".join(str(i + 1) for i in key), mathematica_number(scale * parse_exact(value))
            )
            for key, value in components
        )
        return "SparseArray[{{{}}}, {{{}}}]".format(rules, ", ".join(map(str, dims)))

    def _dims(self, tensor):
        return [self.reps[t.rstrip("*")]["dimension"] for t in tensor["indices"]]

    def group_data(self) -> list[tuple[str, str, str]]:
        """[(factor id, FeynRules name, SparseArray text)] of the generators
        and structure constants."""
        out = []
        tensors = self.doc["tensors"]
        for rep in self.doc["model"]["representations"]:
            if rep["basis"] == "adjoint":
                factor = self.conventions.groups[rep["factor"]]
                tensor = tensors[rep["structure_constants"]]
                out.append((rep["factor"], factor["structure"], self._sparse_array(
                    tensor["components"], self._dims(tensor)
                )))
            for factor, entry in representation_generators(rep).items():
                tensor = tensors[entry["tensor"]]
                out.append((
                    factor, generator_name(self.conventions, rep, factor),
                    self._sparse_array(
                        tensor["components"], self._dims(tensor), parse_exact(entry["scale"])),
                ))
        return out

    def gauge_data(self) -> dict[str, str]:
        """{FeynRules name: SparseArray text} of the generators, structure
        constants and invariant tensors of the operators (1-based indices)."""
        entries = {name: value for _, name, value in self.group_data()}
        tensors = self.doc["tensors"]
        for tensor_id in sorted(self.used_tensors()):
            function = self.gauge_function(tensor_id)
            if function is None or not function[1]:
                continue
            tensor = tensors[tensor_id]
            entries.setdefault(function[0], self._sparse_array(tensor["components"], self._dims(tensor)))
        return entries

    # Lagrangian

    def _bosons(self):
        """[(boson, adjoint index or None)] of the gauge groups."""
        c = self.conventions
        model = self.doc["model"]
        out = [
            (c.abelian[entry["id"]]["boson"], None) for entry in model["gauge"]["abelian"]
            if entry["id"] not in c.global_factors
        ]
        out += [
            (c.groups[factor["id"]]["boson"], c.groups[factor["id"]]["adjoint_index"])
            for factor in model["gauge"]["factors"] if factor["id"] not in c.global_factors
        ]
        return out

    def _wrap_total(self, total):
        """The Lagrangian of a class block, `total`, as written."""
        return total

    def _extra_blocks(self, blocks, names):
        """(blocks, names) with the target's own blocks added."""
        return blocks, names

    def lagrangian(self) -> str:
        blocks, names = [], []
        for number, (cls, ops) in enumerate(self.classes, 1):
            symbols = _Symbols()
            parts = {"self": [], "pair": [], "hermitized": [], "unanalysed": []}
            for op, role in ops:
                key = "hermitized" if self.hermitized(op, role) else role
                parts[key].append(self.operator_text(op, symbols))
            # not L<n>: FeynRules can name dummy indices L1, L2, ... (seen in
            # the vertices of W^3 with epsilon next to (D W)^2), and the value
            # of a block with that name then replaces the index
            name = "LBasis{}".format(number)
            names.append(name)
            # NAME.fr is ASCII: the index of a gauge field (W_μ) by its name
            header = Document.load(self.doc).class_header(cls).replace("μ", "mu")
            statements, result = [], []
            variables = (("self", "lagself"), ("pair", "lagpair"), ("hermitized", "lagherm"),
                         ("unanalysed", "lagany"))
            for role, variable in variables:
                if parts[role]:
                    statements.append("  {} = ExpandIndices[\n      {}\n  ];".format(
                        variable, "\n    + ".join(parts[role])
                    ))
                    if role == "hermitized":
                        result.append("(lagherm + HC[lagherm])/2")
                    else:
                        result.append(variable)
                    if role == "pair":
                        result.append("HC[lagpair]")
            locals_ = [variable for role, variable in variables if parts[role]] + symbols.used
            total = self._wrap_total(" + ".join(result))
            blocks.append(
                "(* {} *)\n{} := Block[{{{}}},\n{}\n  {}\n];".format(
                    header, name, ", ".join(locals_), "\n".join(statements), total
                )
            )
        blocks, names = self._extra_blocks(blocks, names)
        ltot = "Ltot := " + (" + ".join(names) if names else "0") + ";"
        return "\n\n".join(blocks) + "\n\n" + ltot + "\n"

    # skeleton (no base model)

    def skeleton(self) -> str:
        c = self.conventions
        model = self.doc["model"]
        # the global factors are not gauge groups (`gauge_declarations` declares their tensors)
        lines = ["M$GaugeGroups = {"]
        groups = []
        for entry in model["gauge"]["abelian"]:
            if entry["id"] in c.global_factors:
                continue
            names = c.abelian[entry["id"]]
            groups.append(
                "  {group} == {{\n    Abelian -> True,\n    CouplingConstant -> {coupling},\n"
                "    GaugeBoson -> {boson},\n    Charge -> {charge}\n  }}".format(**names)
            )
        data = [
            entry for entry in (self.group_data() if self.tensor_values else [])
            if entry[0] not in c.global_factors
        ]
        for factor in model["gauge"]["factors"]:
            if factor["id"] in c.global_factors:
                continue
            names = c.groups[factor["id"]]
            # a joint index is in the representations of each of its factors
            reps = [
                "{{{}, {}}}".format(generator_name(c, rep, factor["id"]),
                                    c.representations[rep["id"]]["index"])
                for rep in model["representations"]
                if factor["id"] in representation_generators(rep)
            ]
            # the values (without `tensor_values`, they are read from elsewhere)
            definitions = [
                "{0}[{1}] :> {0}Values[[{2}]]".format(
                    name, ", ".join("Index[_, i{0}_Integer] | i{0}_Integer".format(k) for k in range(3)),
                    ", ".join("i{}".format(k) for k in range(3)),
                )
                for factor_id, name, _ in data if factor_id == factor["id"]
            ]
            groups.append(
                "  {group} == {{\n    Abelian -> False,\n    CouplingConstant -> {coupling},\n"
                "    GaugeBoson -> {boson},\n    StructureConstant -> {structure},\n"
                "    Representations -> {{{reps}}}{definitions}\n  }}".format(
                    reps=", ".join(reps), definitions=",\n    Definitions -> {{{}}}".format(
                        ", ".join(definitions)) if definitions else "", **names
                )
            )
        if groups:
            lines.append(",\n".join(groups))
            lines.append("};\n")
        else:
            lines = ["M$GaugeGroups = {};\n"]
        if data:
            lines.insert(0, "(* Generators and structure constants, with 1-based indices *)")
            lines[1:1] = ["{}Values = {};".format(name, value) for _, name, value in data] + [""]
        for rep in model["representations"]:
            index = c.representations[rep["id"]]["index"]
            lines.append("IndexRange[Index[{}]] = Range[{}];".format(index, rep["dimension"]))
        flavors = self._flavor_indices()
        for n, index in flavors:
            lines.append("IndexRange[Index[{}]] = Range[{}];".format(index, n))
        for n, rep in enumerate(model["representations"]):
            index = c.representations[rep["id"]]["index"]
            lines.append("IndexStyle[{}, {}];".format(index, c.index_styles.get(index, index_style(n))))
        for _, index in flavors:
            lines.append("IndexStyle[{}, {}];".format(index, c.flavor_style(index)))
        for entry in model.get("global_indices", []):
            index = c.global_indices[entry["id"]]
            lines.append("IndexRange[Index[{}]] = Range[{}];".format(index, entry["dimension"]))
            lines.append("IndexStyle[{}, {}];".format(index, c.index_styles.get(index, index.lower())))
        lines.append("")
        lines.append(self._classes())
        return "\n".join(lines)

    def _flavor_indices(self):
        """[(number of flavors, flavor index)] of the fields with flavors, the
        largest number first."""
        counts = sorted({f["flavors"] for f in self.doc["model"]["fields"] if f["flavors"] > 1}, reverse=True)
        out = {}
        for n in counts:  # conventions with one index for all: its range is the largest
            out.setdefault(self.conventions.flavor_index_of(n), n)
        return [(n, index) for index, n in out.items()]

    def _class_indices(self, field):
        c = self.conventions
        out = []
        reps_of = dict(field_gauge_keys(field, self.reps))
        for kind in c.field_indices[field["name"]]:
            if kind.startswith("global:"):
                out.append("Index[{}]".format(c.global_indices[kind[len("global:"):]]))
            elif kind == "flavor":
                out.append("Index[{}]".format(c.flavor_index_of(field["flavors"])))
            else:
                out.append("Index[{}]".format(self._index_name(reps_of[kind])))
        return out

    def _mass(self, name, width=True):
        """Mass, (Width) and FullName lines of a field's class."""
        lines = ["Mass -> {}".format(self.theory.masses.get(name, 0))]
        if width:
            lines.append("Width -> 0")
        return lines + self._mass_extra(name)

    def _mass_extra(self, name):
        """More lines of a field's class, after its mass."""
        return []

    def _boson_class_names(self, boson):
        """The classes of a gauge boson."""
        return (boson,)

    def _extra_boson_classes(self, bosons):
        """[(kind, body)] of classes added after the gauge bosons'."""
        return []

    def _classes(self):
        c = self.conventions
        model = self.doc["model"]
        entries = []
        counters = {"V": 0, "U": 0, "F": 0, "S": 0}

        def add(kind, body):
            counters[kind] += 1
            entries.append("  {}[{}] == {{\n{}\n  }}".format(
                kind, counters[kind], ",\n".join("    " + line for line in body)
            ))

        bosons = self._bosons()
        for boson, index in bosons:
            for name in self._boson_class_names(boson):
                body = ["ClassName -> {}".format(name), "SelfConjugate -> True"]
                if index:
                    body.append("Indices -> {{Index[{}]}}".format(index))
                add("V", body + self._mass(name))
        for kind, body in self._extra_boson_classes(bosons):
            add(kind, body)

        for field in model["fields"]:
            name = field["name"]
            if name in c.backgrounds:  # a spurion gauge field: a background vector
                indices = self._class_indices(field)
                add("V", ["ClassName -> {}".format(c.backgrounds[name]), "SelfConjugate -> True"]
                    + (["Indices -> {{{}}}".format(", ".join(indices))] if indices else [])
                    + ["Unphysical -> False"] + self._mass(name, width=False))
                continue
            if field["lorentz"] in ("field_strength", "gauge_field"):  # the gauge bosons
                continue
            indices = self._class_indices(field)
            sign = -1 if name in c.conjugated else 1
            charges = ", ".join(
                "{} -> {}".format(c.abelian[a]["charge"], sign * parse_exact(v))
                for a, v in field["charges"].items() if parse_exact(v) != 0
            )
            common = []
            if indices:
                common.append("Indices -> {{{}}}".format(", ".join(indices)))
            if charges:
                common.append("QuantumNumbers -> {{{}}}".format(charges))
            if field["lorentz"] in ("scalar", "vector"):
                add("S" if field["lorentz"] == "scalar" else "V",
                    ["ClassName -> {}".format(c.fields[name]),
                     "SelfConjugate -> {}".format("True" if field.get("self_conjugate") else "False")]
                    + common + self._mass(name, width=name in self.theory.masses))
            elif field["lorentz"] == "spinor_Dirac":
                add("F", ["ClassName -> {}".format(c.fields[name]), "SelfConjugate -> False"]
                    + common + self._mass(name, width=name in self.theory.masses))
            else:
                unphysical, physical = c.chiral[name]
                add("F", ["ClassName -> {}".format(physical), "SelfConjugate -> False"]
                    + common + self._mass(name, width=name in self.theory.masses))
                pattern = ", ".join(["sp_"] + ["i{}_".format(k) for k in range(len(indices))])
                arguments = ", ".join(["sp"] + ["i{}".format(k) for k in range(len(indices))])
                projection = "left" if field["lorentz"] == "spinor_L" else "right"
                add("F", ["ClassName -> {}".format(unphysical), "SelfConjugate -> False"]
                    + common + ["Unphysical -> True",
                                "Definitions -> {{{}[{}] :> {}[{}[{}]]}}".format(
                                    unphysical, pattern, projection, physical, arguments)])
        return "M$ClassesDescription = {{\n{}\n}};\n".format(",\n".join(entries))

    def _couplings(self):
        c = self.conventions
        couplings = [names["coupling"] for factor, names in c.abelian.items()
                     if factor not in c.global_factors]
        couplings += [names["coupling"] for factor, names in c.groups.items()
                      if factor not in c.global_factors]
        return couplings

    def _groups_beyond_sm(self):
        """The names of the gauge groups beyond the SM's (the first SU(3), SU(2) and U(1)): those a model written
        on the SM's base model (`Conventions.base_model`) would use without declaring."""
        c, gauge = self.conventions, self.doc["model"]["gauge"]
        sm = {next((f["id"] for f in gauge["factors"] if f["algebra"] == algebra), None) for algebra in ("A2", "A1")}
        out = [c.groups[f["id"]]["group"] for f in gauge["factors"] if f["id"] not in sm]
        return out + [c.abelian[entry["id"]]["group"] for entry in gauge["abelian"][1:]]

    # files

    def fr_file(self) -> str:
        for problem in group_problems(self.doc):
            raise NotImplementedError(problem)
        c = self.conventions
        parameters = self.gauge_declarations() + self.coefficient_declarations()
        header = [
            "(* FeynRules model written by BasisGen: {}. *)".format(self.description),
            "(* Load it with: {}{}.fr *)".format(
                c.base_model + " " if c.base_model else "", self.name
            ),
            "",
            'M$ModelName = "{}";'.format(self.name),
            "",
            'M$Information = {Authors -> {"BasisGen"}, Version -> "1.0"};',
            "",
        ]
        if self.feynman_gauge:
            header += ["FeynmanGauge = True;", ""]
        if c.backgrounds:
            header += [
                "(* Spurion gauge fields (BMHV): {} are background vector fields, with no",
                "   kinetic term, A^(i)_mu = (i/g) (D_mu g_i) g_i^-1 for the spurion",
                "   Omega_i = R_i(g_i) of the field i; at Omega = 1 they are the gauge bosons. *)",
                "",
            ]
            header[-4] = header[-4].format(", ".join(sorted(c.backgrounds.values())))
            if c.base_model is not None:
                raise ValueError("spurion gauge fields as background classes need a generated skeleton")
        if c.global_indices:
            record = self.doc.get("options", {}).get("counterterms") or {}
            if record.get("unitary", False):
                unitarity = [
                    "   (basisgen.omega), for a unitary Omega: with M = (D Omega) Omega^dagger, every",
                    "   Omega derived; the Lagrangian is hermitian for Omega Omega^dagger = 1. *)",
                ]
            else:
                unitarity = ["   (basisgen.omega). Unitarity of Omega is not imposed. *)"]
            header += [
                "(* Spurions Omega (BMHV): complex scalars of dimension 0, with the gauge indices of",
                "   their field and a global index; the operators are written with them",
            ] + unitarity + [""]
            if c.base_model is not None:
                raise ValueError("the spurions Omega need a generated skeleton")
        if c.base_model is not None and c.global_factors:
            raise ValueError("global symmetries ({}) on {}: the base model declares its groups as gauge "
                             "groups; write it with a generated skeleton (base_model = None)"
                             .format(", ".join(sorted(c.global_factors)), c.base_model))
        extra = self._groups_beyond_sm() if c.base_model is not None else []
        if extra:
            # on a base model this file declares no gauge group: a group beyond the SM's would be used undeclared
            raise ValueError("gauge groups beyond the SM's ({}) on {}: a model on a base model declares only the "
                             "base's groups; write it with a generated skeleton (base_model = None)"
                             .format(", ".join(extra), c.base_model))
        body = []
        if c.base_model is None:
            body.append(self.skeleton())
            parameters = [
                "  {} == {{\n    ParameterType -> Internal\n  }}".format(g)
                for g in self._couplings()
            ] + parameters
        body.append("M$Parameters = {{\n{}\n}};\n".format(",\n".join(parameters)))
        body.append(HELPERS)
        body.append(self.lagrangian())
        return "\n".join(header + body)

    def operator_map(self) -> dict[str, dict]:
        document = Document.load(self.doc)
        out = {}
        from basisgen.printers import LatexPrinter, TextPrinter

        for cls, ops in self.classes:
            for op, role in ops:
                coefficient = self.coefficients[op["id"]]
                out[self.parameter(op) or op["id"]] = dict(
                    id=op["id"],
                    coefficient=coefficient,
                    text=render_operator(op, TextPrinter(), document.context),
                    latex=render_operator(op, LatexPrinter(), document.context),
                    content=document.class_header(cls),
                    dimension=cls["dimension"],
                    indices=op["coefficient"]["indices"],
                    flavor_symmetry=symmetry_text(op["coefficient"]),
                    lagrangian={"self": "hermitian", "pair": "plus h.c.",
                                "unanalysed": "as is"}[role],
                    real=not self.is_complex(op, role),
                )
                if self.theory.factor(op) != 1:   # written factor * coefficient * O
                    out[self.parameter(op) or op["id"]]["factor"] = exact(self.theory.factor(op))
        return out

    def files(self) -> dict[str, str]:
        """{file name: text}: NAME.fr and NAME_operators.json (the operator
        behind each coefficient)."""
        operators = json.dumps(self.operator_map(), indent=1, ensure_ascii=False) + "\n"
        return {self.name + ".fr": self.fr_file(), self.name + "_operators.json": operators}


def _document(source, hermiticity=True):
    """The document dict of a basis, a `Document` or a dict."""
    if hasattr(source, "to_document"):
        return source.to_document(hermiticity=hermiticity)
    return Document.load(source).doc


def _write(writer, directory):
    directory = pathlib.Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    out = {}
    for file_name, text in writer.files().items():
        path = directory / file_name
        path.write_text(text, encoding="utf-8")
        out[file_name] = path
    return out


def _with_counterterms(doc, counterterms):
    if counterterms is None:
        return doc
    from basisgen.counterterms import add_counterterms

    return add_counterterms(doc, _document(counterterms))


def write_feynrules_model(source, directory, name, conventions=None, counterterms=None) -> dict[str, pathlib.Path]:
    """Write the plain FeynRules model `NAME.fr` of a document with a theory
    section (see `basisgen.theory`): the theory and nothing else.
    `counterterms`: a document of BMHV counterterms of the model, added to
    the theory (`basisgen.counterterms.add_counterterms`).
    Returns {file name: path}."""
    doc = _document(source)
    if "theory" not in doc:
        raise ValueError("a plain FeynRules model needs a theory section")
    doc = _with_counterterms(doc, counterterms)
    if callable(conventions):
        conventions = conventions(doc)
    return _write(ModelWriter(doc, name, conventions), directory)


__all__ = [
    "write_feynrules_model", "ModelWriter", "Conventions", "check_export_options",
]
