# BasisGen v2: explicit operator bases in d dimensions

BasisGen v1 (`README.md`, arXiv:1901.03501) **counts** the independent
operators of an EFT using characters of Lorentz × gauge irreps in 4D.
BasisGen v2 **writes them down**: it builds explicit operators, in the
notation a HEP theorist uses, as an over-complete **off-shell (Green's)
basis that keeps the evanescent structures**, and writes them, and the
matching problems built with them, as JSON documents (the input of downstream
tools, which write their model files from them) and as plain FeynRules
models.

This file is the entry point for people who want to
generate bases and matching problems. Start with "Setup" and
"Quickstart", then use the "Recipes" and the module map.

## Contents

- [What v2 computes](#what-v2-computes)
- [Setup](#setup)
- [Quickstart](#quickstart)
- [Recipes](#recipes)
- [Options](#options)
- [Module map](#module-map)
- [Tests and validation](#tests-and-validation)
- [Limitations](#limitations)
- [Rules for contributors](#rules-for-contributors)

## What v2 computes

For a gauge group (a semisimple algebra plus U(1) factors) and a list of
fields, `EFT.explicit_operators(max_dimension, ...)` returns, for each
neutral field content and number of covariant derivatives, a list of
explicit operators. Each operator is a **Lorentz structure** times a
**gauge structure**:

- **Lorentz part (d dimensions).** Fields carry 4-vector indices and
  4-component Dirac spinors. Fermions are paired into bilinears
  `ψ̄ Γ⁽ᵏ⁾ P_X χ`, and into `ψᵀ C Γ⁽ᵏ⁾ P_X χ` / `ψ̄ P_X Γ⁽ᵏ⁾ C χ̄ᵀ` for
  fermion-number-violating operators, with `Γ⁽ᵏ⁾` the antisymmetrized
  product of k gamma matrices. All vector indices (of vectors `V_μ`, field
  strengths `F_μν`, symmetrized derivatives, bilinears and at most one
  Levi-Civita tensor) are contracted with the metric.
  The only identities used to discard structures hold in any dimension:
  (anti)symmetry of index groups, `D_[μ D_ν] ~ F_μν` (derivatives are
  symmetrized) and the Bianchi identity. **No Fierz, Schouten, EOM,
  `Γ⁽ᵏ⁾ = 0` for k > 4 or `εε = δδδδ`.** No structure contains `d`
  (no `g^μ_μ` traces can arise), so the operators are valid in d
  dimensions; their 4D-redundant combinations are the evanescent
  operators.
- **Gauge part.** Invariant tensors from BasisGen's weight/irrep
  machinery. For su(N) fundamental, antifundamental and adjoint indices
  they are written with named tensors (`δ`, `ε`, `(T^A)_ij` / `σ^I`,
  `f^ABC`, `d^ABC`, traces) in the generalized Gell-Mann realisation.
  Otherwise they are numerical components in an orthonormal weight basis
  (in documents, a real basis for real irreps, and for the product of the
  pseudoreal irreps of a real field, on one joint index).
- **Statistics.** Operators are generated with every field occurrence
  distinguishable (flavor indices free). With `reduce_statistics=True`
  (default), the statistics of identical fields is then imposed on the
  full Lorentz × gauge × flavor product, never on each part alone, and
  the operators are classified by the Young symmetry of their flavor
  indices: one operator per Lorentz × gauge invariant, whose coefficient
  carries the Young shapes it is kept in, with a flag (`complete`) saying
  whether a general, unprojected coefficient is exact (`invariants.py`,
  §4.5 of the format document). Exchange signs inside `C` pairings depend
  on the scheme `(η, ε)` (see Options).
- **IBP.** With `ibp=True`, operators are reduced modulo total
  derivatives, which gives a Green's basis. IBP holds in any dimension.

Redundancy is acceptable; missing structures are not. EOM, Fierz and
other on-shell or 4D reductions are left to downstream tools (for
example, MatchmakerEFT's `.red` step).

Example (SMEFT-like lepton sector, `examples/quickstart.py`):

```
== l l* e e* ==
-- all derivative distributions, modulo total derivatives
   (l̄[r,a] γ_μ P_L l[p,a]) (ē[t] γ^μ P_R e[s])
   (l̄[r,a] γ_μνρ P_L l[p,a]) (ē[t] γ^μνρ P_R e[s])
   (l[p,a]^T C γ_μ P_R e[s]) (l̄[r,a] P_R γ^μ C ē[t]^T)
   ...
   (l̄[r,a] γ_μνρσ P_R e[s]) (ē[t] γ^μνρσ P_L l[p,a])
```

## Setup

Requires Python ≥ 3.10 (tested with 3.11 and 3.12) and SymPy. From the repository root:

```sh
python -m venv .venv
.venv/bin/pip install -e '.[test]'      # sympy + pytest, numpy, jsonschema
.venv/bin/python -m pytest -q test      # about 2 min; opt-in tests skip
```

Always run with this venv's interpreter (`.venv/bin/python`). A
pip-installed `basisgen` 1.0.x from PyPI elsewhere on the path would shadow
this code.

Optionally, `.venv/bin/pip install -e '.[fast]'` adds gmpy2, which SymPy
then uses for its exact arithmetic: the large bases take 10 to 30% less
time, with the same results.

## Quickstart

```sh
.venv/bin/python examples/quickstart.py output/quickstart 6
```

This builds a toy electroweak theory (SU(2) × U(1), a doublet scalar, a
lepton doublet and singlet with 2 flavors, W, B and a heavy singlet
scalar) and writes, in about 10 s:

- `basis.txt`, `basis.tex`, `basis.json`: the d ≤ 6 Green's basis of the
  light fields (85 operators, 405 flavor components);
- `problem.json`: the matching problem (UV theory with the heavy singlet,
  EFT = that Green's basis), the input of downstream tools;
- `SingletUV.fr`, `SingletUV_operators.json`: the UV theory as a plain
  FeynRules model.

Read `examples/quickstart.py`: it is short and covers the whole API.

## Recipes

### Defining fields

```python
from fractions import Fraction
from basisgen import EFT, Field, algebra, irrep, scalar, vector, L_spinor, R_spinor, boson, fermion
from basisgen.lorentz import Chirality, spinor_type

group = algebra("SU3 x SU2")          # simple factors; "x" separates them
# Field(name, lorentz, gauge irrep (Dynkin labels, factors concatenated),
#       U(1) charges (one per U(1) factor), statistics, mass dimension)
H   = Field("H", scalar, irrep("SU3 x SU2", "0 0 1"), [Fraction(1, 2)], boson, 1)
q   = Field("q", L_spinor, irrep("SU3 x SU2", "1 0 1"), [Fraction(1, 6)], fermion,
            Fraction(3, 2), number_of_flavors=3)
psi = Field("psi", None, irrep("SU3 x SU2", "0 0 0"), [-1], fermion, Fraction(3, 2),
            lorentz=spinor_type(Chirality.DIRAC))          # vector-like (Dirac) fermion
G   = Field.strength_tensor("G", irrep("SU3 x SU2", "1 1 0"), [0])   # one F_μν per factor
Zp  = Field("Zp", vector, irrep("SU3 x SU2", "0 0 0"), [0], boson, 1)  # massive (Proca) vector

eft = EFT(group, [H, H.conjugate, q, q.conjugate, psi, psi.conjugate, G, Zp])
```

- Complex fields are listed with their conjugates (`H.conjugate`); real
  fields (real scalars, field strengths, real vectors) without. A real
  field can be in any real representation: a real irrep (the triplet or
  5-plet of SU(2), the 6 of SU(4), the vector of SO(N)) or a product with
  an even number of pseudoreal ones (the (2, 2) of SU(2) x SU(2)). In
  documents its components are real: the pseudoreal factors share one
  joint index, e.g. of dimension 4 for the (2, 2)
  (`docs/operator_format/README.md`, §4.2).
- Use `Field.strength_tensor` (one `F_μν` field), not the v1 pair
  `Field.strength_tensors`. The counting of v1 (`EFT.invariants`,
  `EFT.covariants`) takes both: for a single `F_μν` field it counts with
  the pair (named with `L` and `R`), and for a Dirac fermion with its two
  chiralities, so one model serves for both.
- A U(1)-only theory: `SemisimpleAlgebra([])` and
  `Irrep(algebra, Weight([]))` (see `examples/heavy_scalar_u1.py`). The
  same with no gauge group at all: `EFT(None, fields)` (or
  `algebra("")`), the fields with `internal_irrep=None` and no charges.
- Names: a class's coefficient names (`<content>_<n>`) and operator ids
  depend only on the class (its fields, in their relative order in the
  field list) and the options; adding or removing other fields renames
  nothing. The number of flavors, the Dirac rank and the ε policy can
  renumber a class; reordering the fields renames.
- The SM fields are in `basisgen.smeft` (`smeft(n_flavors)` is the SMEFT
  `EFT`).
- Field names must be valid Mathematica symbols for the writers, and some
  single letters are reserved by FeynRules (`S F V U T R C D E I N O`).

### Generating a basis

```python
basis = eft.explicit_operators(6, ibp=True)    # dimension <= 6, Green's basis
basis.count(), basis.count_parameters()        # operators, flavor components
print(basis.to_text())                         # or basis.to_latex(): the reduction's representatives
doc = basis.to_document(hermiticity=True)      # JSON-serializable operator document
print(basis.to_text(hermiticity=True))         # the document's operators (= from_document(doc).to_text())
```

`basis` is an `ExplicitBasis`: a dict from `(field content, n_derivatives)`
to the operators of that class. `hermiticity=True` (needs `ibp=True`)
gives every operator a role: hermitian (`self`, written as an exact
hermitian combination, real coefficients) or `pair` (`c O + h.c.`, complex
coefficients), also inside self-conjugate classes, whose operators are
chosen so that the set is closed under conjugation; there a `pair`
operator also carries the terms of its h.c. (`hermiticity.conjugate`,
with `flavor_map`), so that a reader can write it as `a (O + O†) +
i b (O − O†)`. The document format is described in
`docs/operator_format/README.md` and `basisgen/schema/operators.schema.json`.
`basisgen.serialization.from_document(doc)` reloads, prints and validates
a document. Print the document (`to_text(hermiticity=True)`, or
`from_document(doc).to_text()`) to see the operators that downstream tools and
the writers use: the reduction's representatives (`to_text()`) may differ
from them in self-conjugate classes (hermitian combinations, a
different representative of an invariant), and the document marks
`pair` operators `+ h.c.`.

Use `content_filter=lambda operator: ...` to restrict to some field
contents, and `progress=lambda done, total: ...` for long runs.

### The settings of the documents, and FeynRules models

```python
from basisgen.explicit_basis import green_basis
from basisgen.feynrules import write_feynrules_model
from basisgen.theory import free_theory
basis = green_basis(eft, 6)                    # the settings of the documents (`basisgen.models`)
doc = basis.to_document(hermiticity=True)
doc["theory"] = free_theory(doc)               # one free "alpha..." per operator
write_feynrules_model(doc, "out/fr", "MyEFT")  # out/fr/MyEFT.fr, MyEFT_operators.json
```

- `explicit_basis.green_basis` = NDR, 4D `C` signs, statistics, IBP, all
  dimensions up to the maximum, `EpsilonPolicy.MATCHMAKER`.
- `basisgen.feynrules.write_feynrules_model(doc, dir, name)`: a plain
  FeynRules model (unbroken phase, no gauge fixing) of a document with a
  theory section (see below).

### Theories (Lagrangians)

A theory is a Lagrangian on top of a document (`basisgen.theory`): masses,
parameters and terms.

```python
from basisgen.explicit_basis import green_basis
from basisgen.theory import canonical_theory, free_theory, named_theory
doc4 = green_basis(eft, 4).to_document(hermiticity=True)    # canonical_theory needs a renormalizable basis (d <= 4)
doc4["theory"] = canonical_theory(doc4, masses={"H": "mH"})  # canonical kinetic terms + a free "lam..." per operator
doc["theory"] = free_theory(doc)                            # a free "alpha..." per operator
doc["theory"] = free_theory(doc, canonical=True)            # ... with the kinetic and mass operators' canonical factors
names = {"alphaH2Hc2x1": "lambdaH"}                         # {free name: chosen name}
doc["theory"] = named_theory(doc, names)                    # free_theory with those names
```

`canonical_theory` leaves out tadpoles, mass and kinetic mixing, Majorana
and gamma5 masses and the mass terms of fields given no mass (the fields
in their mass basis); with `complete=True` each gets a free coupling (the
general theory, closed under renormalization). `majorana={"N"}`: chiral
gauge singlets that are Majorana fermions, their mass `M` in `masses`
giving `-(1/2) M (N^T C N + h.c.)`. `base_fields`: the fields of a base
model, whose mass terms the base writes. A Dirac mass is the coefficient
`c = -M` of `ψ̄ P_L ψ + h.c.`; with `complete=True` and no flavors it is
`-M + I lam...` (the gamma5 mass). The theory records `majorana`,
`base_fields` and, on each parameter, `wilson_coefficient`: every
coefficient of `free_theory`/`named_theory`, and the couplings of
`canonical_theory`'s operators above dimension four.

`free_theory(doc, canonical=True)` writes the kinetic and mass operators
with their canonical factors (a term's `factor`: the operator enters as
`factor × coefficient × O`), so that a coefficient 1 (δ_ij with flavors)
is the canonical kinetic term and a mass operator's coefficient is `M²`
or `m`: `-1/4 F F`, `-1` on BasisGen's fermion kinetic operator, `-1`
and `-1/2` on complex and real scalar masses, `-1` on the Dirac mass
pair, `-1/2` on a Majorana mass (`majorana=`).

`rename_parameter`, `set_to_zero`, `drop_operators` and
`baryon_violating_operators` edit theories.

### Model documents (and downstream tools)

`basisgen.models` builds the documents of the usual kinds of models, each
with its theory (masses, Wilson coefficients, Majorana and base fields):

```python
from basisgen import Field, boson, irrep, scalar
from basisgen.models import sm_extension_document
S = Field("S", scalar, irrep("SU3 x SU2", "0 0 0"), [0], boson, 1)   # a real singlet
doc = sm_extension_document([S], {"S": "MS"})                        # the SM + S, the general theory
```

- `sm_extension_document`: a UV model, the SM and new fields up to
  `dimension` (default 4); options `complete=True`, `majorana=`,
  `extra_algebra=` / `extra_charges=` (new gauge groups after the SM's;
  `sm_algebra`, `sm_fields`), `n_flavors=`. `sm_eft_document`: the EFT of
  the SM plus light new fields.
- `light_theory_documents` (a light theory and its EFT) and
  `extension_document` (a UV model on them): an EFT not on the SM.
- `standalone_document`: a model on no base; `complete=True` by default.

Masses and base fields are given by name: a new field named like a base field
(a new `phi` on the SM), or two different fields with one name (also in a
matching problem), are refused.

Downstream tools read these documents (and matching problems) and write
their model files themselves.

### Matching problems

```python
import json
from basisgen.matching import matching_problem, feynrules_files

Phi = Field("Phi", scalar, irrep("SU3 x SU2", "0 0 0"), [0], boson, 1)   # a heavy real singlet
fields = [H, H.conjugate, q, q.conjugate, G, Phi]
problem = matching_problem(
    group, fields, heavy={"Phi"}, masses={"Phi": "MPhi", "H": "mH"},
    uv_dimension=4, eft_dimension=6, uv_name="MyUV", eft_name="MyEFT",
    counterterms=False,       # True / "spurion" / "omega": add BMHV counterterms to the UV theory
)
json.dump(problem, open("problem.json", "w"))   # input of downstream tools
files = feynrules_files(problem)       # {file name: text}: the UV theory, plain FeynRules
```

- UV theory: every operator of all the fields up to `uv_dimension`, with
  canonical kinetic terms, the given masses and a free `lam...` coupling
  for every other operator. EFT: the Green's basis of the light fields up
  to `eft_dimension`, with a free `alpha...` per operator.
- Heavy fields need a mass. Fields are in their mass basis (no mixing, no
  tadpoles).
- `basisgen.matching.edit(problem, {...})` renames parameters, sets them
  to zero and drops baryon-number-violating terms.
- `basisgen.matching.check(problem)` validates a problem (e.g. one read
  back from JSON).

### BMHV counterterms (experimental)

```python
from basisgen.counterterms import counterterm_basis, spurion_basis, add_counterterms
ct = counterterm_basis(eft, 4)       # symmetry-restoring counterterm basis at Omega = 1
sp = spurion_basis(eft, 4)           # at generic spurion Omega
```

Details in the docstrings of `basisgen/counterterms.py` and
`basisgen/omega.py`.

## Options

Options of `explicit_operators` (all with defaults):

| option | default | meaning |
|---|---|---|
| `scheme` | `Scheme.NDR_4D` | `Scheme(gamma5, eta, epsilon)`, see below |
| `epsilon_policy` | `BOSONIC_ONLY` | where Levi-Civita tensors may appear: `BOSONIC_ONLY`, `EVERYWHERE`, `MATCHMAKER` (with fermions, at most two indices shared with each bilinear), `NEVER` |
| `max_epsilons` | 1 | Levi-Civita tensors per operator (two reduce to metrics only in 4D; a generation policy) |
| `max_gamma_rank` | 4 | largest k in `Γ⁽ᵏ⁾`; contractions between bilinears allow any k in d dimensions, so raise it to keep higher evanescent structures |
| `reduce_statistics` | True | impose the statistics of identical fields |
| `ibp` | False | reduce modulo total derivatives (Green's basis) |
| `ignore_lower_dimension` | False | only operators of dimension exactly `max_dimension` |

Scheme choices are explicit parameters (`basisgen.explicit.Scheme`):

- `gamma5`: `Gamma5Scheme.NDR` (anticommuting γ5; chirality filters
  `P_R Γ⁽ᵏ⁾ P_L = 0` for even k, etc.) or `Gamma5Scheme.BMHV` (no parity
  filter, experimental).
- `eta`, `epsilon`: `C γ^μ C⁻¹ = η γ^μᵀ`, `Cᵀ = ε C`, so that
  `(C Γ⁽ᵏ⁾)ᵀ = ε η^k (−1)^{k(k−1)/2} C Γ⁽ᵏ⁾`. The allowed values depend on
  d mod 8 (the 4D values η = ε = −1 are impossible in d = 6); in
  dimensional regularization they are a scheme choice. They only enter
  through exchange signs of identical fields inside `C` pairings and
  hermitian conjugation.

## Module map

All under `basisgen/`.

| module | role |
|---|---|
| `algebras.py`, `weights.py`, `representations.py`, `parsing.py`, `shortcuts.py` | Lie algebras, weights, irreps, tensor products, `algebra("SU3 x SU2")`, `irrep(...)` (v1, shared) |
| `eft.py` | `Field`, `Operator` (a field content), `EFT`: v1 counting and the v2 entry point `EFT.explicit_operators` |
| `lorentz.py` | v1 Lorentz irreps `(2jL, 2jR)` and v2 `LorentzType`s (scalar, spinor L/R/Dirac, vector, field strength, formal gauge field) |
| `explicit.py` | v2 data model: `Slot`, `SlotList` (one derivative distribution), `Scheme` |
| `index_contractions.py` | full contractions of symmetric/antisymmetric index groups |
| `clifford.py` | fermion pairings into bilinears and their `Γ⁽ᵏ⁾ P_X` |
| `lorentz_structures.py` | Lorentz structures of a slot list, `EpsilonPolicy` |
| `coefficients.py`, `irrep_bases.py` | explicit representation matrices (Chevalley basis) and invariant tensors (generalized Clebsch–Gordan coefficients) |
| `radicals.py` | the field of the square roots of the integers, for the exact linear algebra |
| `invariant_tensors.py`, `gauge_structures.py` | named SU(N) tensors and gauge structures of a slot list |
| `statistics_reduction.py` | statistics of identical fields, Young symmetrizers |
| `invariants.py` | one operator per Lorentz × gauge invariant: the joint choice over flavor shapes, `complete` |
| `ibp.py` | reduction modulo total derivatives (with statistics and Bianchi) |
| `explicit_basis.py` | assembly: `explicit_operators`, `ExplicitBasis` |
| `reality.py` | real and pseudoreal irreps: invariant forms, real bases, reality conditions of real fields |
| `hermiticity.py` | hermitian conjugation of operators, hermitian bases |
| `printers.py` | text and LaTeX |
| `serialization.py`, `schema/` | operator documents (JSON) |
| `theory.py` | Lagrangians on documents |
| `feynrules.py` | plain FeynRules writer |
| `models.py` | model documents: the SM and its extensions, light theories and their EFTs, standalone models |
| `matching.py` | matching problems |
| `counterterms.py`, `omega.py` | BMHV counterterm and spurion bases |
| `smeft.py` | Standard Model fields |

Other directories: `examples/` (scripts; v1 ones are `simple.py`,
`standard_model.py`, `SU5_GUT_scalar_potential.py`,
`field_strength_tensors.py`, `vector.py`, `coefficients.py`), `test/`,
`docs/` (operator format).

## Tests and validation

```sh
.venv/bin/python -m pytest -q test                      # the default set: needs no external tool
.venv/bin/python -m pytest -q test/test_ibp.py          # one file
.venv/bin/python -m pytest -q test --extended           # also the extended set (once in a while)
```

The tests are in two tiers. The default set is the tests of `test/` and
the fast cases of `test/extended/`. The extended set (`--extended`, or
`BASISGEN_EXTENDED=1`) adds the slow ones: every family of simple algebras
up to rank 8, large and exotic irreps, a zoo of models (real, pseudoreal
and complex irreps, products, several U(1)s, every type of field), every
combination of options, dimensions other than four and the BMHV
counterterms of chiral models in several groups. `test/extended/README.md`
lists what each module checks and against which independent oracle, and the
known problems that are pinned as strict `xfail` tests.

How completeness is checked (so that a change can be validated the same
way):

- **4D rank oracles** (`test/lorentz4d.py`, test-only, numpy): Lorentz
  structures are evaluated numerically in 4D with explicit γ matrices;
  their rank (with statistics, with or without IBP) must equal the v1
  count of the same content. Equality means nothing is missing; the
  excess of symbolic structures over the rank is evanescent or
  Fierz-redundant. A momentum-space oracle checks IBP independently.
- **Known results**: Weinberg and W³ (statistics), evanescent
  four-fermion structures, SMEFT d ≤ 6 Green's basis and MatchmakerEFT's
  SMEFT model, the BMHV SMEFT counterterms of arXiv:2507.19589.
- **Writers**: the FeynRules text of each operator is parsed and
  evaluated in 4D against the document (`test/feynrules_eval.py`).
- **Flavor symmetry**: `X·O = (P_S X)·O` for the coefficients flagged
  `complete`, and every kept shape non-zero, evaluated in 4D with Grassmann
  signs (`test/test_flavor_action.py`).

Opt-in tests (environment variables):

| variable | runs |
|---|---|
| `BASISGEN_SLOW=1` | slow counterterm checks; with `BASISGEN_FEYNRULES=/path/to/feynrules` also FeynRules loading (spurions, a real bidoublet) |
| `BASISGEN_EXTENDED=1` | the extended set (same as `--extended`) |
| `BASISGEN_TIMINGS=file` | appends the duration of each test to `file` as it finishes |

## Limitations

- **Performance.** SMEFT d ≤ 6 Green's basis: under a second (1 flavor,
  374 operators; 3 flavors, 391 operators, 17731 flavor components). At
  d = 8 (`EpsilonPolicy.MATCHMAKER`, about 26000 operators), with its text
  and its document: about 10 s (1 flavor) and 20 s (3 flavors). Contents
  with many SU(3) adjoints are the bottleneck (named tensors of 5–6
  gluons): SM BMHV counterterms at d = 6 take about 15 s, the full spurion
  basis at d = 6 (about 105000 operators) a minute and a half.
- **Levi-Civita policy.** `EpsilonPolicy.MATCHMAKER` reproduces the
  structures of MatchmakerEFT's SMEFT Green's basis but may give a
  superset (e.g. `Q̄QGD`: 7 vs 6). With it, SMEFT d ≤ 6 has 568 operators
  (1 flavor) instead of 374 with `BOSONIC_ONLY`, mostly ε in four-fermion
  operators.
- **BMHV** is experimental, as are the counterterm and spurion bases.
- **FeynRules output.** A flavored coefficient that is not `complete`
  and keeps several shape tuples is split into one parameter per shape
  tuple (`alpha<name>s<k>`, `feynrules.split_coefficients`). Derivatives
  inside `C` pairs (`CC[DC[ψbar, mu]]`) have not been checked in
  FeynRules.
- **Matching problems.** Heavy fields are scalars, vectors or Dirac
  fermions; chiral fermions are massless (no Majorana masses); fields are
  in the mass basis.
- **Operator format** is version 0.2.x: it may still change.
- Gauge structures for irreps other than su(N) fundamental,
  antifundamental and adjoint are numerical components in a weight basis
  (a real basis, in documents, for real irreps).
- A real field in a product of pseudoreal irreps (a real bidoublet) has
  one joint index for those factors (there is no real basis per gauge
  factor), so the generators of several gauge groups act on one index.
  The FeynRules writer declares it in the representations of each group,
  which FeynRules accepts (its `CheckHermiticity` does not use the values
  of the tensors, and leaves terms that vanish with them, as for any real
  irrep in a real basis). Downstream tools that allow one gauge group
  per index type refuse it.

## Rules for contributors

- Keep the basis over-complete and valid in d dimensions: never prune with
  4D-only identities (Fierz, Schouten, `Γ⁽ᵏ⁾ = 0` for k > 4, `εε`), EOM
  or field redefinitions. Every new pruning rule needs a test showing that
  it holds in d dimensions. Redundancy is fine; omissions are bugs.
- Statistics are imposed on the full Lorentz × gauge × flavor product,
  never on one factor.
- Scheme choices (γ5, `(η, ε)`, ε policy) stay explicit parameters.
- v1 counting (`EFT.invariants`, `lorentz.py` irreps) stays: it is the
  main validation oracle.
- New features come with tests in `test/`; run the suite before
  committing.
