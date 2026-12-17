# BasisGen operator format (0.2)

A serialization format for explicit operator bases. It is the intermediate
representation between BasisGen and downstream tools: the FeynRules
writer, direct integration with other tools, and saving and
loading bases.

Files:
- `basisgen/schema/operators.schema.json`: the JSON Schema (draft
  2020-12), shipped with the package. It is the normative description;
  this file explains it.
- `basisgen/serialization.py`: `to_document` (also
  `ExplicitBasis.to_document()`), `from_document` (a `Document` with
  text/LaTeX printers), `validate` (schema, if `jsonschema` is installed,
  plus `check_semantics`), `invariance_errors` (every tensor is invariant
  under the document's own generators) and `select_classes`.
- `examples.json`: the Weinberg, W³, u u* d d* and Q³ l classes of SMEFT
  with 3 flavors (IBP and hermiticity on), written by `build_examples.py`
  from BasisGen output and validated. Regenerate it with
  `python docs/operator_format/build_examples.py` (from the repository root).

The text/LaTeX printers render document monomials
(`printers.operator_expression` goes through them). Extra entries of
`generator` (e.g. a form's data, `generator.web`) are kept as they are.

Points not spelled out in the sections below (see the schema):
- tensors have a `kind` (`generators`, `structure_constants`,
  `symmetric_constants`, `levi_civita`, `components`) and a printer
  `symbol`;
- products and traces of generators are chains of `generators` entries
  linked by internal labels (`(T^A T^B)_ij` = `T[A,i,x1] T[B,x1,j]`);
- fields may have a `display` name; their `gauge` entries are index types,
  so an antitriplet field is `SU3_3*`;
- representations of non-su(N) factors may have `basis: "weights"`;
- operator ids hash the terms and the coefficient's flavor symmetry (§4.5);
- the Lorentz type `vector` (e.g. massive vector fields `V_μ`) has one
  entry in a slot's `indices`; `gauge_field` (formal gauge fields of the
  BMHV counterterms) likewise;
- spurion documents (`basisgen.omega`) use `model.global_indices`, the
  `global` entries of fields and slots, and operator `couplings`.

## 1. Scope

The format stores **operators**: what each one is, as a tensor expression,
plus the symmetry and reality properties of its coefficient. It solves the
dual problem to WCxf. WCxf stores and exchanges Wilson-coefficient values
for bases whose operators it knows only by name. A document in this format
is what such names would point to. The two are complementary, and nothing
here depends on WCxf.

## 2. Container

JSON, validated by a versioned JSON Schema, gzipped when large.

- Mathematica reads it natively (`Import[file, "RawJSON"]` gives nested
  Associations). That matters because FeynRules, MatchmakerEFT and
  Matchete are all Mathematica-based.
- Python and the browser need no dependencies.
- YAML could be accepted for hand-written input (models), with the same
  data model.
- CBOR or MessagePack can be added later as binary encodings of the same
  document, if size or speed demand it.
- Protobuf/Cap'n Proto were rejected: they are awkward in Mathematica and
  heavy tooling. HDF5 was rejected: the data isn't numeric arrays.
- SQLite remains an option to query very large bases without loading
  them.

## 3. Principles

1. **Structured, not printed.** Operators are tensor expressions with index
   labels. Text, LaTeX and FeynRules output are all printers of this
   representation. No consumer parses strings, except exact numbers (§5).
2. **Self-contained.** Conventions are explicit (§4.1). Every gauge tensor
   is given by its exact components. Consumers need no BasisGen code and
   no guesses about normalisations.
3. **Exact.** Numbers are exact algebraic numbers. The invariant tensors
   live over Q(√2, √3, …, i). Floats never appear.
4. **Operators are linear combinations of monomials.** The current
   representatives are single monomials, but hermitian combinations
   (`O ± O†`) and explicitly symmetrised operators are not.
5. **Regenerable.** `model` + `options` determine the document, so it can
   be cached, diffed against a new run, or reloaded.
6. **Stable IDs.** Each operator has a content hash, so tools and saved
   sessions can refer to operators across runs.

## 4. Document layout

```
format, version, generator     # "basisgen.operators", "0.2.x", provenance
conventions                    # meaning of the symbols (4.1)
model                          # gauge group, representations, fields (4.2)
options                        # generation options
tensors                        # {id: numerical invariant tensor} (4.3)
classes                        # [{content, n_derivatives, dimension, operators}] (4.4)
```

### 4.1 Conventions
- `gamma: "antisymmetrized"`: a bilinear's `gamma` list `[μ1…μk]` means
  `γ^{[μ1…μk]} = 1/k! Σ_σ sign(σ) γ^{μσ1}…γ^{μσk}`.
- `derivatives: "symmetrized"`: a slot's `derivatives` list `[μ1…μn]` means
  `1/n! Σ_σ D_{μσ1}…D_{μσn}` acting on the field. Plain nesting differs by
  operators of other classes. FR printers must expand explicitly.
- `gamma5`: `NDR` or `BMHV`.
- `charge_conjugation: {eta, epsilon}`, with `C γ^μ C⁻¹ = η γ^{μT}` and
  `Cᵀ = ε C`.
- `levi_civita: "symbolic"`: no sign convention is needed, since no 4D
  identity was used. A 4D consumer must choose one, e.g. MatchmakerEFT's
  `iCPV`.

Lorentz indices carry no up/down information: every repeated pair is
contracted with the metric.

### 4.2 Model
- `gauge.factors`: simple factors (`id`, Cartan type such as `A2`), in
  BasisGen order. `gauge.abelian`: U(1) factors. Both are empty for a
  model with no gauge group (every field a singlet).
- `representations`: one entry per irrep used, each in **one basis for the
  whole document**.
  - `basis: "generators"`: the matrices are `T^A = scale × tensor`, with
    tensor indices (adjoint, dual of this rep, this rep).
  - `basis: "adjoint"`: index `A` labels `T^A` of the factor's generator
    basis, and `(T^A)_BC = −i f^{ABC}`.
  - `provenance` records how the basis was built: generalized Gell-Mann
    matrices (`gell-mann`), BasisGen's weight basis (`weight`), or a real
    basis made from it (`real`), which every real irrep other than the
    adjoint of su(N) has, whether its fields are real or not. In a `real`
    or `adjoint` basis, the components of a real field are real, its
    quadratic invariant is `δ_ij`, and the generators are imaginary and
    antisymmetric.
  - A **product representation** (it has `factors` in place of `factor`)
    is the product of pseudoreal irreps of several simple factors with
    **one joint index**: the index of a real field in it, e.g. the (2, 2)
    of SU(2) × SU(2) (see the fields below). Its entry has:
    - `factors` and `product`: the simple factors and the representation
      of each (ids of entries of one factor, which are in the document);
    - `dimension`: the product of theirs;
    - `generators`: `{factor id: {tensor, scale}}`, the generators of each
      factor on the joint index, with the tensor indices (adjoint of the
      factor, dual of this rep, this rep). They are imaginary and
      antisymmetric, and those of different factors commute. With a
      factor that has no generators in the document, `basis` is
      `"weights"` and there are none;
    - `intertwiner`: the tensor `V` that gives the components on the
      factors' indices from those on the joint one,
      `X_ia = Σ_m V_iam X_m`. Its indices are (dual of each rep of
      `product`, this rep), and it is unitary as a matrix from `m` to
      `(i, a)`;
    - `provenance: "real"`.
- `fields`:
  - name, Lorentz type (`scalar`, `spinor_L/R/Dirac`, `vector`,
    `field_strength`),
    statistics, mass dimension, number of flavors;
  - `gauge`: representation ids, at most one per simple factor (a product
    representation counts for all its factors);
  - `charges`: U(1) charges.

  Conjugate fields are not separate entries: a slot says `"conjugate": true`.

  A real field (`self_conjugate`) can also be in a product of an even
  number of pseudoreal irreps, e.g. the (2, 2) of SU(2) × SU(2). These
  have no real basis factor by factor: on one index per factor, its
  components are complex, with `(X_ia)^* = ε_ij ε_ab X_jb` (in general,
  the product of the factors' invariant forms J, `basisgen/reality.py`).
  Such a field has **one joint index for all its pseudoreal factors**, of
  a product representation, in a basis where its components are real
  (`reality.product_real_basis`: with `ε_12 = 1` for the (2, 2),
  `X = ((x_0 + i x_1, x_2 + i x_3), (−x_2 + i x_3, x_0 − i x_1)) / √2`).
  Its real factors keep their own indices. Only real fields have joint
  indices: a complex (2, 2) has one index per factor, and its operators
  do not depend on the real fields of the model.

### 4.3 Tensors
`{id: {indices, components}}`.
- `indices` lists, for each tensor index, **the type of the field index it
  contracts with**: a representation id, plus `*` for the dual (conjugate)
  basis. Examples:
  - `T_SU3` has `["SU3_8", "SU3_3*", "SU3_3"]`, i.e. `(T^A)_ij` with `i`
    contracting an antitriplet (a `ū`) and `j` a triplet (a `u`).
  - `eps_SU2` has `["SU2_2", "SU2_2"]` and contracts two doublets;
    `epsbar_SU2` contracts two antidoublets.
- `components`: a sparse list of `[[i, j, …], value]`, 0-based.

An invariant with a joint index (§4.2) is one `components` tensor on it
and on the indices it is contracted with: the product of the factors'
tensors and the intertwiners `V`. E.g. `X_ia H*_i K*_a`, with doublets `H`
and `K` of each factor, is `c[m, i, a] X_m H*_i K*_a` with indices
`["SU2_2xSU22_2", "SU2_2*", "SU22_2*"]`, and `X²` is `δ_mn`.

The tensors are BasisGen's own realisation:
- SU(N≥3): generators are the generalized Gell-Mann matrices / 2.
- SU(2): the tensor is the Pauli matrices, with `scale: "1/2"` in the
  representation entry, so `T = σ/2`.
- `[T^A, T^B] = i f^{ABC} T^C`.

### 4.4 Classes and operators
A class is one field content with a fixed number of derivatives. With IBP
on, its operators may mix derivative distributions, so each monomial
carries its own derivative placement.

An operator has:
- `id`: `op:` + the first 16 hex digits of the SHA-256 of its canonical
  terms.
- A coefficient `name` (§4.5) is the class's content (its fields in the
  model's order) and derivatives, then `_<n>`, the invariant's place in
  the class's basis. A class's names and ids depend only on the class (its
  fields, in their relative order in the model's field list) and the
  options: adding or removing other fields renames nothing. Options that
  change a class's basis (number of flavors, Dirac rank, ε policy) can
  renumber it; reordering the model's fields changes the order the
  class's terms are written in, so its names and ids. The `id` is the key
  to match operators across documents.
- `coefficient` (§4.5).
- `hermiticity` (§4.5).
- `terms`: `[{factor, monomial}]`; the operator is `Σ factor × monomial`.
- optional `annotations`, for derived data such as a 4D-redundancy flag
  from the 4D rank oracle.

A **monomial** is the product of its bilinears, in the order given, times
its bosonic slots, its Levi-Civita tensors and its gauge tensors.
- `slots`: field occurrences; a slot's position is its index in the list.
  Each slot has:
  - `field`, `conjugate`;
  - `flavor` label, only for fields with more than one flavor;
  - `gauge`: `{factor id: label}`, and `{product representation id:
    label}` for a joint index;
  - `indices`: the index of a vector field, or the two antisymmetric
    indices of a field strength (absent for other fields);
  - `derivatives`: symmetrised `D`'s.
- `bilinears`: `{kind, left, right, gamma, projector}`, where `left` and
  `right` are slot positions:
  - `bar`: `ψ̄_left Γ P_X ψ_right`
  - `C`: `ψ_leftᵀ C Γ P_X ψ_right`
  - `Cbar`: `ψ̄_left P_X Γ C ψ̄_rightᵀ`

  In BMHV, where γ5 does not go through `Γ`, a bilinear with a Dirac
  field at the end away from `P_X` (and at least one gamma matrix) also
  has `other_projector`, the `P_Y` next to that field: `ψ̄_left P_Y Γ P_X
  ψ_right`, `ψ_leftᵀ C P_Y Γ P_X ψ_right`, `ψ̄_left P_X Γ P_Y C ψ̄_rightᵀ`.
  A chiral field at that end has its own projector, which is not
  written. Documents in NDR never have the key.

  Bilinears are Grassmann-even, so their order is irrelevant. The order of
  the two slots inside one bilinear is meaningful. Swapping it costs the
  scheme-dependent sign `(C Γ^(k))ᵀ = ε η^k (−1)^{k(k−1)/2} C Γ^(k)`.
- `epsilons`: lists of 4 Lorentz labels.
- `gauge`: `[{tensor, indices}]`.

Index rules (in `check_semantics`):
- Every Lorentz label appears exactly twice in a monomial. No free
  indices exist in 0.2.
- Every gauge label appears exactly twice. A field index meeting a tensor
  index must have the same type. Two field indices, or two tensor indices,
  must have dual types; adjoint-basis representations are self-dual.
  Bare deltas are therefore just repeated labels.
- Flavor labels are local to an operator. The coefficient's `indices` are
  the flavor labels of the slots, in slot order.
- Bilinear kinds must match the conjugation of their slots.

### 4.5 Coefficients and hermiticity
The Lagrangian contains `Σ_flavors C_{indices} O_{indices}` for every
operator. There is **one operator per Lorentz × gauge invariant** (a
structure of distinguishable slots, `O_v`), and its coefficient carries
every Young shape of the flavor indices in which the invariant is kept.

**Shapes.** Identical slots (the same field, conjugated or not) form
groups. A permutation g of a group acts on a flavor tensor by **places**:

    (g·C)_{j_1…j_k} = C_{j_g(1)…j_g(k)}

(the index in position m of C is in position g⁻¹(m) of g·C). For a Young
shape λ of the group, `e_λ = Σ_{p ∈ rows} Σ_{q ∈ columns} sign(q) p∘q`
over the row-reading tableau of the group's labels (the convention of
`statistics_reduction.young_symmetrizer`), and `P_λ = e_λ / hooks(λ)` is
idempotent. With the place action, `P_λ C` is **symmetric within each row
of the tableau** (the column antisymmetrizer acts first). For several
groups, a shape tuple λ = (λ_1, λ_2, …) gives the product of the groups'
projectors.

`symmetry`:
- `groups`: the flavor labels of each group of identical slots with more
  than one flavor, in slot order. Fields with one flavor contribute no
  group: only the symmetric shape survives for them.
- `shapes`: the kept shape tuples S, one shape per group (in the order of
  `groups`). With several groups the kept set is not a product of sets per
  group, so the tuples are listed. Without groups, `[[]]`.
- `complete` (see below).

The coefficient lies in the image of `P_S = Σ_{λ ∈ S} P_λ`: `C = P_S C`.
Its number of independent components is
`n_components = Σ_{λ ∈ S} Π_groups dim GL(n_f)[λ_g] × Π_other slots n_f`.

**`complete`.** True when a general flavor tensor X gives the same
operator as its projection,

    X·O = (P_S X)·O   (modulo total derivatives and the other relations),

so that a reader may declare a general coefficient X and write `X·O`
without projecting. Then X's components outside the image of `P_S` drop
out of the Lagrangian, and `P_S X` is the coefficient of this document.
When `complete` is false, the reader must project: write `(P_S X)·O`
(equivalently, `X·(P_Sᵀ O)`, the monomial summed over permuted flavor
labels), or declare `C` with its symmetry. Writing a general X on an
incomplete operator gives a redundant basis, never an incomplete or wrong
one: the extra term `((1 − P_S) X)·O` is an operator of the class, hence
a linear combination of the other operators of the document, so the
Lagrangian spans the same operators but with parameters that are not
independent (and matching conditions that no longer fix the
coefficients uniquely).

When every shape of the class is one row or one column (always with two
identical fields, or with one flavor), `complete` means that the
invariant is non-zero exactly in its kept shapes. With mixed shapes (three
or more identical fields with flavors, e.g. `Q³ l`, `φ³ D⁴` with
`n_f ≥ 2`) it is stronger: the invariant's component in a mixed shape must
also be the one `P_λ` projects on. BasisGen chooses the invariants jointly
(`basisgen/invariants.py`): first the complete ones that are independent
in every shape where they are non-zero, then incomplete ones for what
remains. In the d = 6 SMEFT, every B-conserving operator is complete; the
incomplete ones are in `Q³ l` and its conjugate.

`hermiticity`:
- `null`: not analysed.
- `self`: `O†`, with flavor labels renamed by `flavor_map`, equals
  `sign × O`. The coefficient then obeys `C* = sign × C∘flavor_map` (real
  when `flavor_map` is the identity, e.g. without flavor indices). BasisGen writes such operators as exact
  hermitian combinations `(c O_v + (c O_v)†)/s` (`sign` is always 1).
- `pair`: a non-hermitian operator, entering as `C O + h.c.` with a
  complex coefficient.
  - Between conjugate classes (`c ≠ c†`), both classes are listed, and a
    hermitian Lagrangian keeps the operators with `keep: true`, plus h.c.
  - In a self-conjugate class, only the operator is listed (`keep: true`),
    and its conjugate is not: `C O + h.c.` covers it.
    The entry also gives the h.c.'s terms, `conjugate` (a list
    of terms like the operator's), and `flavor_map`. `conjugate` is the
    operator `X` of `O†` written out (not reduced: as exact as the
    combinations of `self` operators), with each flavor label at the
    position of its field's conjugate: `O†` is `X` with its flavor labels
    renamed by `flavor_map`, `(O_f)† = X_{f∘flavor_map}`. Then
    `C O + h.c. = Σ_f [C_f O_f + C*_{f∘flavor_map} X_f]`, and, for
    `C = a + i b` with `a* = a∘flavor_map` and `b* = b∘flavor_map`
    (real without flavors), `a (O + X) + i b (O − X)`.

  (`partner` is optional.)
- `reality`: `real`, `complex` or `null` (not analysed). It describes the
  entries of C, not the number of real parameters. A `self` coefficient is
  `real` when its `flavor_map` is the identity (no flavor indices, or all
  its flavored fields real: `C* = C`), and `complex` otherwise: then
  `C* = C∘flavor_map` leaves it `n_components` real parameters (a
  hermitian matrix for `flavor_map {s: t, t: s}`). A `pair` coefficient is
  `complex`, with `2 × n_components`. A reader that writes a `self`
  operator with a `complex` coefficient once, `C O`, with a general
  complex C must impose `C* = C∘flavor_map` itself (writing
  `(C O + h.c.)/2` imposes it automatically).

Hermiticity is relative to the class's reduction: with IBP, `O† = ±O` may
hold only up to total derivatives. `to_document(basis, hermiticity=True)`
computes it (`basisgen/hermiticity.py`): in a self-conjugate class the
invariants are chosen jointly on the orbits of conjugation, so that the
chosen set is closed under it. A hermitian Lagrangian
`Σ_self C O + Σ_pair (C O + h.c.)` then has exactly the real parameters of
the class.

**Operator ids** hash the terms and the whole `symmetry` object.

## 5. Exact numbers
Strings matching the schema's `exact` pattern: sums of terms
`q`, `q*sqrt(n)`, `q*I`, `q*sqrt(n)*I`, with `q` a rational, e.g. `"-1/2"`,
`"1/6*sqrt(3)"`, `"1/2*I"`, `"1 - 1/2*sqrt(2)*I"`.
- Any language parses them with a regular expression.
- Mathematica: replace `sqrt(n)` by `Sqrt[n]`, then use `ToExpression`.
- Python: `sympy.sympify`.

This form is closed under the products that occur, since the tensors
live in Q(√n, i).

## 6. Mapping to the current code

| Format | Python object |
|---|---|
| `classes[].content`, `n_derivatives` | keys of `ExplicitBasis` (`Operator`, `n`) |
| `slots` | `SlotList` (`Slot.field`, `n_derivatives`, `flavor_index`) |
| `indices`, `derivatives`, `bilinears[].gamma`, `epsilons` | `LorentzStructure.groups` + `matching()`, with labels as in `printers._index_names` |
| `bilinears` | `LorentzStructure.bilinears` (`clifford.Bilinear`) |
| `gauge` | `GaugeStructure.factors`. Named primitives: `line` → a chain of `T` (σ for SU(2)) with internal labels, `eps`/`epsbar`, `f`, `d`, `delta` (repeated label), `trace` → a closed chain. Component form → a tensor-table entry, in the basis of each representation. |
| `coefficient.symmetry`, `n_components` | `invariants.Invariant` (`shapes`, `complete`, `n_flavor_components`) of `ContentOperators.invariants`; groups from `identical_slot_groups()` |
| terms of an operator | the representative `(a, b)`: one monomial; hermitian combinations from `hermiticity.ContentHermiticity.hermitian_invariants` |

## 7. Open points
- **One basis per representation.** Solved: su(N) fundamental,
  antifundamental and adjoint indices are always in the Gell-Mann
  realisation. When a tensor falls back to components, those indices are
  converted with the intertwiner from the weight basis
  (`serialization.weight_to_gell_mann`). Other real irreps are in the
  real basis of `reality.real_basis`, and the rest in the weight basis,
  with their generators `rho(T^A)` computed from the Chevalley matrices.
  The pseudoreal factors of a real field are one product representation,
  in the real basis of `reality.product_real_basis`
  (`ModelBuilder.joined` contracts the factors' tensors into it).
- **Canonical labels for IDs.** Labels are canonical by construction:
  Lorentz labels follow the canonical matching (`mu, nu, …` by pair),
  gauge labels the printers' letters, flavor labels the slot position.
- **Size.** SMEFT d = 8 with 3 flavors is untested. If a single document
  gets too large, split by class (JSON Lines) and gzip; CBOR later.
- **Relations.** IBP, Bianchi and statistics relations could be exported
  for a later on-shell reduction tool, as a separate optional section.
- **Free indices** (covariants, currents) are not in 0.2.
- **Versioning.** While 0.x, anything may change. From 1.0 on, minor
  versions are additive only, and consumers check the major version.
