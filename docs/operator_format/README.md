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
  `ExplicitBasis.to_document()`), `Document.load` (a `Document` with
  text/LaTeX printers), `validate` (schema, if `jsonschema` is installed,
  plus `check_semantics`), `invariance_errors` (every tensor is invariant
  under the document's own generators) and `select_classes`.
- `examples.json`: the Weinberg, $W^3$, $u\,u^\dagger d\,d^\dagger$ and
  $Q^3 l$ classes of SMEFT with 3 flavors (IBP and hermiticity on),
  written by `build_examples.py` from BasisGen output and validated.
  Regenerate it with `python docs/operator_format/build_examples.py`
  (from the repository root).

The text/LaTeX printers render document monomials
(`printers.operator_expression` goes through them). Extra entries of
`generator` (e.g. a form's data, `generator.web`) are kept as they are.

Points not spelled out in the sections below (see the schema):
- tensors have a `kind` (`generators`, `structure_constants`,
  `symmetric_constants`, `levi_civita`, `components`) and a printer
  `symbol`;
- products and traces of generators are chains of `generators` entries
  linked by internal labels ($(T^A T^B)_{ij}$ is
  `T[A,i,x1] T[B,x1,j]`);
- fields may have a `display` name; their `gauge` entries are index types,
  so an antitriplet field is `SU3_3*`;
- representations of non-$\mathfrak{su}(N)$ factors may have
  `basis: "weights"`;
- operator ids hash the terms and the coefficient's flavor symmetry (§4.5);
- the Lorentz type `vector` (e.g. massive vector fields $V_\mu$) has one
  entry in a slot's `indices`; `gauge_field` (formal gauge fields of the
  BMHV counterterms) likewise;
- spurion documents (`basisgen.omega`) use `model.global_indices`, the
  `global` entries of fields and slots, and operator `couplings`.
- since 0.2.4, `model.gauge` marks the global symmetries (§4.2).
- since 0.2.5, the names of the parameters and masses of a `theory` may
  contain `_` (§4.7).

## 1. Scope

The format stores **operators**: what each one is, as a tensor expression,
plus the symmetry and reality properties of its coefficient. It solves the
dual problem to WCxf. WCxf stores and exchanges Wilson-coefficient values
for bases whose operators it knows only by name. A document in this format
is what such names would point to. The two are complementary, and nothing
here depends on WCxf.

## 2. Container

JSON in UTF-8, validated by a versioned JSON Schema, gzipped when large
(`Document.save` and `Document.load` write and read a file gzipped when
its name ends in `.gz`; `load` accepts a byte-order mark).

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
   live over $\mathbb{Q}(\sqrt{2}, \sqrt{3}, \ldots, i)$. Floats never
   appear.
4. **Operators are linear combinations of monomials.** The current
   representatives are single monomials, but hermitian combinations
   ($O \pm O^\dagger$) and explicitly symmetrised operators are not.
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
theory                         # optional: a Lagrangian on the operators (4.7)
```

### 4.1 Conventions
- `gamma: "antisymmetrized"`: a bilinear's `gamma` list
  $[\mu_1, \ldots, \mu_k]$ means
  $\gamma^{[\mu_1 \cdots \mu_k]} = \frac{1}{k!} \sum_\sigma \operatorname{sign}(\sigma)\, \gamma^{\mu_{\sigma(1)}} \cdots \gamma^{\mu_{\sigma(k)}}$.
- `derivatives: "symmetrized"`: a slot's `derivatives` list
  $[\mu_1, \ldots, \mu_n]$ means
  $\frac{1}{n!} \sum_\sigma D_{\mu_{\sigma(1)}} \cdots D_{\mu_{\sigma(n)}}$
  acting on the field. Plain nesting differs by operators of other
  classes. FR printers must expand explicitly.
- `gamma5`: `NDR` or `BMHV`.
- `charge_conjugation: {eta, epsilon}`, with
  $C \gamma^\mu C^{-1} = \eta\, (\gamma^\mu)^T$ and $C^T = \epsilon\, C$.
  These fix $C$ up to a phase, and the relations between the $C$
  pairings ($\psi^T C \Gamma \chi$, $\bar\psi \Gamma C \bar\chi^T$) and the
  bilinears $\bar\psi \Gamma \chi$ (the 4D relations of §4.6) depend on it:
  they change sign under $C \to i C$. BasisGen's is
  $C = i \gamma^2 \gamma^0$ (for $\eta = \epsilon = -1$; the code evaluates
  it in the chiral basis, `four_dimensions.Dirac`, and it is the same
  matrix in the Dirac basis): real, with $C^T = C^{-1} = -C$.
- `levi_civita: "symbolic"`: no sign convention is needed, since no 4D
  identity was used. A 4D consumer must choose one, e.g. MatchmakerEFT's
  `iCPV`. The 4D relations of §4.6, when present, fix it:
  `options.four_dimensional.epsilon_0123` is the sign of
  $\epsilon^{0123}$, with $\gamma_5 = i \gamma^0 \gamma^1 \gamma^2 \gamma^3$.

Lorentz indices carry no up/down information: every repeated pair is
contracted with the metric.

### 4.2 Model
- `gauge.factors`: simple factors (`id`, Cartan type such as `A2`), in
  BasisGen order. `gauge.abelian`: $U(1)$ factors. Both are empty for a
  model with no gauge group (every field a singlet).
- `global: true` (absent otherwise) marks a factor or $U(1)$ that is a
  **global symmetry**: it has no field strength among the fields (nor a
  gauge field of the BMHV counterterms). A field strength in a
  representation of a simple factor is that factor's; the abelian ones
  (gauge singlets) are those of the $U(1)$s, the $n$-th of the $n$-th.
  Covariant derivatives act on the indices and charges of the gauge factors
  only: for a global one, $D_\mu$ is $\partial_\mu$. The operators are the
  same either way (derivatives are symmetrized, so commutators of
  derivatives enter only through the field strengths of the fields);
  `check_semantics` checks that the marks match the fields.
- `representations`: one entry per irrep used, each in **one basis for the
  whole document**.
  - `basis: "generators"`: the matrices $T^A$ are `tensor` times `scale`,
    with tensor indices (adjoint, dual of this rep, this rep).
  - `basis: "adjoint"`: index $A$ labels $T^A$ of the factor's generator
    basis, and $(T^A)_{BC} = -i f^{ABC}$.
  - `provenance` records how the basis was built: generalized Gell-Mann
    matrices (`gell-mann`), BasisGen's weight basis (`weight`), or a real
    basis made from it (`real`), which every real irrep other than the
    adjoint of $\mathfrak{su}(N)$ has, whether its fields are real or not.
    In a `real` or `adjoint` basis, the components of a real field are
    real, its quadratic invariant is $\delta_{ij}$, and the generators are
    imaginary and antisymmetric.
  - A **product representation** (it has `factors` in place of `factor`)
    is the product of pseudoreal irreps of several simple factors with
    **one joint index**: the index of a real field in it, e.g. the
    $(\mathbf{2}, \mathbf{2})$ of $SU(2) \times SU(2)$ (see the fields
    below). Its entry has:
    - `factors` and `product`: the simple factors and the representation
      of each (ids of entries of one factor, which are in the document);
    - `dimension`: the product of theirs;
    - `generators`: `{factor id: {tensor, scale}}`, the generators of each
      factor on the joint index, with the tensor indices (adjoint of the
      factor, dual of this rep, this rep). They are imaginary and
      antisymmetric, and those of different factors commute. With a
      factor that has no generators in the document, `basis` is
      `"weights"` and there are none;
    - `intertwiner`: the tensor $V$ that gives the components on the
      factors' indices from those on the joint one,
      $X_{ia} = \sum_m V_{iam} X_m$. Its indices are (dual of each rep of
      `product`, this rep), and it is unitary as a matrix from $m$ to
      $(i, a)$;
    - `provenance: "real"`.
- `fields`:
  - name, Lorentz type (`scalar`, `spinor_L/R/Dirac`, `vector`,
    `field_strength`),
    statistics, mass dimension, number of flavors;
  - `gauge`: representation ids, at most one per simple factor (a product
    representation counts for all its factors);
  - `charges`: $U(1)$ charges.

  Conjugate fields are not separate entries: a slot says `"conjugate": true`.

  A real field (`self_conjugate`) can also be in a product of an even
  number of pseudoreal irreps, e.g. the $(\mathbf{2}, \mathbf{2})$ of
  $SU(2) \times SU(2)$. These have no real basis factor by factor: on one
  index per factor, its components are complex, with
  $(X_{ia})^\ast = \epsilon_{ij} \epsilon_{ab} X_{jb}$ (in general, the
  product of the factors' invariant forms $J$, `basisgen/reality.py`).
  Such a field has **one joint index for all its pseudoreal factors**, of
  a product representation, in a basis where its components are real
  (`reality.product_real_basis`: with $\epsilon_{12} = 1$ for the
  $(\mathbf{2}, \mathbf{2})$,
  $X = \frac{1}{\sqrt{2}} \big((x_0 + i x_1,\ x_2 + i x_3),\ (-x_2 + i x_3,\ x_0 - i x_1)\big)$).
  Its real factors keep their own indices. Only real fields have joint
  indices: a complex $(\mathbf{2}, \mathbf{2})$ has one index per factor,
  and its operators do not depend on the real fields of the model.

### 4.3 Tensors
`{id: {indices, components}}`.
- `indices` lists, for each tensor index, **the type of the field index it
  contracts with**: a representation id, plus `*` for the dual (conjugate)
  basis. Examples:
  - `T_SU3` has `["SU3_8", "SU3_3*", "SU3_3"]`, i.e. $(T^A)_{ij}$ with $i$
    contracting an antitriplet (a $\bar u$) and $j$ a triplet (a $u$).
  - `eps_SU2` has `["SU2_2", "SU2_2"]` and contracts two doublets;
    `epsbar_SU2` contracts two antidoublets.
- `components`: a sparse list of `[[i, j, …], value]`, 0-based.
- `symbol`: the printers' symbol. The tensors in components are `c1`,
  `c2`, ... in the order of their first appearance in the operators: one
  symbol per tensor of the document. A tensor in components that is the
  identity between an index and its dual ($\delta^a_b$, as in the mass
  term $X_a X^{\ast a}$ of an $SU(2)$ quadruplet) is printed as a
  contracted index (`X[a] X*[a]`) and written as `IndexDelta` by the
  FeynRules writer.

An invariant with a joint index (§4.2) is one `components` tensor on it
and on the indices it is contracted with: the product of the factors'
tensors and the intertwiners $V$. E.g. $X_{ia} H^\ast_i K^\ast_a$, with
doublets $H$ and $K$ of each factor, is $c_{mia} X_m H^\ast_i K^\ast_a$
with indices `["SU2_2xSU22_2", "SU2_2*", "SU22_2*"]`, and $X^2$ is
$\delta_{mn}$.

The tensors are BasisGen's own realisation:
- $SU(N \geq 3)$: generators are the generalized Gell-Mann matrices
  divided by 2.
- $SU(2)$: the tensor is the Pauli matrices, with `scale: "1/2"` in the
  representation entry, so $T = \sigma/2$.
- $[T^A, T^B] = i f^{ABC} T^C$.

### 4.4 Classes and operators
A class is one field content with a fixed number of derivatives. With IBP
on, its operators may mix derivative distributions, so each monomial
carries its own derivative placement.

An operator has:
- `id`: `op:` + the first 16 hex digits of the SHA-256 of its terms and
  the flavor symmetry of its coefficient: of the UTF-8 bytes of the JSON
  text of `{"terms": terms, "symmetry": coefficient.symmetry}` with sorted
  keys, the separators `,` and `:` (no spaces) and non-ASCII characters
  escaped (Python's `json.dumps(..., sort_keys=True,
  separators=(",", ":"))`). Operators with the same terms may differ only
  by the symmetry.
- A coefficient `name` (§4.5) is the class's content (its fields in the
  model's order) and derivatives, then `_<n>`, the invariant's place in
  the class's basis. A class's names and ids depend only on the class (its
  fields, in their relative order in the model's field list) and the
  options: adding or removing other fields renames nothing. Options that
  change a class's basis (number of flavors, Dirac rank, $\epsilon$
  policy) can renumber it; reordering the model's fields changes the order
  the class's terms are written in, so its names and ids. The `id` is the
  key to match operators across documents.
- `coefficient` (§4.5).
- `hermiticity` (§4.5).
- `terms`: `[{factor, monomial}]`; the operator is
  $\sum \text{factor} \times \text{monomial}$.
- optional `annotations`, for derived data: the operator's 4D relations
  (§4.6).

A **monomial** is the product of its bilinears, in the order given, times
its bosonic slots, its Levi-Civita tensors and its gauge tensors.
- `slots`: field occurrences; a slot's position is its index in the list.
  Each slot has:
  - `field`, `conjugate`;
  - `flavor` label, only for fields with more than one flavor;
  - `gauge`: `{factor id: label}`, and
    `{product representation id: label}` for a joint index;
  - `indices`: the index of a vector field, or the two antisymmetric
    indices of a field strength (absent for other fields);
  - `derivatives`: symmetrised $D$'s.
- `bilinears`: `{kind, left, right, gamma, projector}`, where `left` and
  `right` are slot positions $l$ and $r$:
  - `bar`: $\bar\psi_l\, \Gamma P_X \psi_r$
  - `C`: $\psi_l^T C\, \Gamma P_X \psi_r$
  - `Cbar`: $\bar\psi_l P_X \Gamma C\, \bar\psi_r^T$

  In BMHV, where $\gamma_5$ does not go through $\Gamma$, a bilinear with
  a Dirac field at the end away from $P_X$ (and at least one gamma matrix)
  also has `other_projector`, the $P_Y$ next to that field:
  $\bar\psi_l P_Y \Gamma P_X \psi_r$, $\psi_l^T C P_Y \Gamma P_X \psi_r$,
  $\bar\psi_l P_X \Gamma P_Y C\, \bar\psi_r^T$. A chiral field at that end
  has its own projector, which is not written. Documents in NDR never have
  the key.

  Bilinears are Grassmann-even, so their order is irrelevant. The order of
  the two slots inside one bilinear is meaningful. Swapping it costs the
  scheme-dependent sign
  $(C\, \Gamma^{(k)})^T = \epsilon\, \eta^k (-1)^{k(k-1)/2}\, C\, \Gamma^{(k)}$.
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
The Lagrangian contains $\sum_\text{flavors} C_\text{indices} O_\text{indices}$
for every operator. There is **one operator per Lorentz $\times$ gauge
invariant** (a structure of distinguishable slots, $O_v$), and its
coefficient carries every Young shape of the flavor indices in which the
invariant is kept.

**Shapes.** Identical slots (the same field, conjugated or not) form
groups. A permutation $g$ of a group acts on a flavor tensor by **places**:

$$(g \cdot C)_{j_1 \ldots j_k} = C_{j_{g(1)} \ldots j_{g(k)}}$$

(the index in position $m$ of $C$ is in position $g^{-1}(m)$ of
$g \cdot C$). For a Young shape $\lambda$ of the group,
$e_\lambda = \sum_{p \in \text{rows}} \sum_{q \in \text{columns}} \operatorname{sign}(q)\, p \circ q$
over the row-reading tableau of the group's labels (the convention of
`statistics_reduction.young_symmetrizer`), and
$P_\lambda = e_\lambda / \operatorname{hooks}(\lambda)$ is idempotent.
With the place action, $P_\lambda C$ is **symmetric within each row of
the tableau** (the column antisymmetrizer acts first). For several
groups, a shape tuple $\lambda = (\lambda_1, \lambda_2, \ldots)$ gives the
product of the groups' projectors.

`symmetry`:
- `groups`: the flavor labels of each group of identical slots with more
  than one flavor, in slot order. Fields with one flavor contribute no
  group: only the symmetric shape survives for them.
- `shapes`: the kept shape tuples $S$, one shape per group (in the order of
  `groups`). With several groups the kept set is not a product of sets per
  group, so the tuples are listed. Without groups, `[[]]`.
- `complete` (see below).

The coefficient lies in the image of
$P_S = \sum_{\lambda \in S} P_\lambda$: $C = P_S C$. Its number of
independent components, `n_components`, is

$$\sum_{\lambda \in S}\ \prod_\text{groups} \dim \mathrm{GL}(n_f)[\lambda_g] \times \prod_\text{other slots} n_f.$$

**`complete`.** True when a general flavor tensor $X$ gives the same
operator as its projection,

$$X \cdot O = (P_S X) \cdot O \quad \text{(modulo total derivatives and the other relations)},$$

so that a reader may declare a general coefficient $X$ and write
$X \cdot O$ without projecting. Then $X$'s components outside the image of
$P_S$ drop out of the Lagrangian, and $P_S X$ is the coefficient of this
document. When `complete` is false, the reader must project: write
$(P_S X) \cdot O$ (equivalently, $X \cdot (P_S^T O)$, the monomial summed
over permuted flavor labels), or declare $C$ with its symmetry. Writing a
general $X$ on an incomplete operator gives a redundant basis, never an
incomplete or wrong one: the extra term $((1 - P_S) X) \cdot O$ is an
operator of the class, hence a linear combination of the other operators
of the document, so the Lagrangian spans the same operators but with
parameters that are not independent (and matching conditions that no
longer fix the coefficients uniquely).

When every shape of the class is one row or one column (always with two
identical fields, or with one flavor), `complete` means that the
invariant is non-zero exactly in its kept shapes. With mixed shapes (three
or more identical fields with flavors, e.g. $Q^3 l$, $\phi^3 D^4$ with
$n_f \geq 2$) it is stronger: the invariant's component in a mixed shape
must also be the one $P_\lambda$ projects on. BasisGen chooses the
invariants jointly (`basisgen/invariants.py`): first the complete ones
that are independent in every shape where they are non-zero, then
incomplete ones for what remains. In the $d = 6$ SMEFT, every
B-conserving operator is complete; the incomplete ones are in $Q^3 l$ and
its conjugate.

An operator fills one dimension of each shape it is kept in, so a class
has at least as many operators as its largest shape has. When that choice
has more, BasisGen makes it again going first through the structures that
are non-zero in more shapes, and takes it if it has fewer operators: in
$Q^3 l$, operators with the three symmetries of the quark flavors, as
$Q_{qqq}$ in the Warsaw basis. The operators of a class are listed with
those kept in more shapes first, so that these are the ones that stay in
the 4D and on-shell bases.

`hermiticity`, with $\phi$ the renaming of flavor labels given by its
`flavor_map`:
- `null`: not analysed.
- `self`: $O^\dagger$, with flavor labels renamed by $\phi$, equals
  $s\, O$, where $s$ is its `sign`. The coefficient then obeys
  $C^\ast = s\, C \circ \phi$ (real when $\phi$ is the identity, e.g.
  without flavor indices). BasisGen writes such operators as exact
  hermitian combinations $(c\, O_v + (c\, O_v)^\dagger)/s$ ($s$ is always
  1).
- `pair`: a non-hermitian operator, entering as $C\, O + \text{h.c.}$ with
  a complex coefficient.
  - Between conjugate classes ($c \neq c^\dagger$), both classes are
    listed, and a hermitian Lagrangian keeps the operators with
    `keep: true`, plus h.c.
  - In a self-conjugate class, only the operator is listed (`keep: true`),
    and its conjugate is not: $C\, O + \text{h.c.}$ covers it.
    The entry also gives the h.c.'s terms, `conjugate` (a list
    of terms like the operator's), and `flavor_map`. `conjugate` is the
    operator $X$ of $O^\dagger$ written out (not reduced: as exact as the
    combinations of `self` operators), with each flavor label at the
    position of its field's conjugate: $O^\dagger$ is $X$ with its flavor
    labels renamed by $\phi$, $(O_f)^\dagger = X_{f \circ \phi}$. Then
    $C\, O + \text{h.c.} = \sum_f \left[C_f O_f + C^\ast_{f \circ \phi} X_f\right]$,
    and, for $C = a + i b$ with $a^\ast = a \circ \phi$ and
    $b^\ast = b \circ \phi$ (real without flavors),
    $a (O + X) + i b (O - X)$.
  - `partner` is optional: an operator `id`.
- `reality`: `real`, `complex` or `null` (not analysed). It describes the
  entries of $C$, not the number of real parameters. A `self` coefficient
  is `real` when $\phi$ is the identity (no flavor indices, or all its
  flavored fields real: $C^\ast = C$), and `complex` otherwise: then
  $C^\ast = C \circ \phi$ leaves it `n_components` real parameters (a
  hermitian matrix for the `flavor_map` `{s: t, t: s}`). A `pair`
  coefficient is `complex`, with twice `n_components`. A reader that
  writes a `self` operator with a `complex` coefficient once, $C\, O$,
  with a general complex $C$ must impose $C^\ast = C \circ \phi$ itself
  (writing $(C\, O + \text{h.c.})/2$ imposes it automatically).

Hermiticity is relative to the class's reduction: with IBP,
$O^\dagger = \pm O$ may hold only up to total derivatives.
`to_document` computes it
(`basisgen/hermiticity.py`): in a self-conjugate class the invariants are
chosen jointly on the orbits of conjugation, so that the chosen set is
closed under it. A hermitian Lagrangian
$\sum_\text{self} C\, O + \sum_\text{pair} (C\, O + \text{h.c.})$ then has
exactly the real parameters of the class.

**Operator ids** hash the terms and the whole `symmetry` object.

### 4.6 Relations in four dimensions
The operators of a class are independent in $d$ dimensions. In 4D some
vanish (evanescent operators) and others are combinations of the rest
(Fierz, Schouten, $\Gamma^{(k > 4)} = 0$, ...). A document written with
them (`EFT.green_basis_4D(...).to_document()`, NDR bases only)
has `options.four_dimensional`, and each operator has
`annotations.four_dimensional`:
- `relations`: for each flavor shape tuple (in the format of the
  coefficient's `symmetry.shapes`) in which the operator is not
  independent of the operators before it in its class, the relation
  $O = \sum \text{factor} \times O'$, with `terms`
  `[{factor, operator, conjugate}]`: an exact factor, the `id` of an
  earlier operator $O'$ of the class, and whether the term is the
  conjugate $O'^\dagger$ of that operator (a `pair` operator of a
  self-conjugate class, whose conjugate is not listed). No terms: the
  operator vanishes in 4D. The relation holds for the coefficients of
  that symmetry, $C \cdot O = \sum \text{factor}\ C \cdot O'$, in 4D
  and modulo total derivatives (and commutators of covariant derivatives,
  as the reduction by IBP).
- `conjugate_relations` (only when there are some): the same for the
  conjugate $O^\dagger$ of a `pair` operator of a self-conjugate class,
  by the shapes of the conjugate. Its terms may include the operator
  itself. It is the hermitian conjugate of the relation of $O$: the
  factors complex-conjugated, each operator $O'$ replaced by its
  conjugate (`conjugate` flipped) and the shapes permuted by the
  `flavor_map`, $O^\dagger = \sum \text{factor}^\ast \times O'^\dagger$,
  written in the operators of the class.

An operator without relations is in the 4D basis; one with relations in
all its shapes is not; one with relations in some of its shapes stays
only in the others. The operators of the 4D basis are those of the
document kept in this way, chosen in the document's order.

With `options.four_dimensional.on_shell` (written by
`EFT.on_shell_basis(...).to_document()`), each annotation also
has:
- `on_shell_relations`: as `relations`, modulo also the operators
  proportional to the free equations of motion, the covariant kinetic
  operators ($D^2 \phi$, $i \not{D} \psi$, $D^\mu F_{\mu\nu}$; for a
  massive vector, $D^2 V$ and $D \cdot V$):
  $O = \sum \text{factor} \times O' + \text{EOM}$, in 4D and modulo total
  derivatives. No terms: the operator is proportional to the equations of
  motion.
- `on_shell_conjugate_relations` (only when there are some): the same for
  the conjugate of a `pair` operator, as `conjugate_relations`.

These are identities between operators, whether or not the equations of
motion are used to remove operators. The operators without them (in a
shape) are the on-shell basis, chosen like the 4D basis in the document's
order; the shapes of the `relations` are among those of the
`on_shell_relations`. Removing the other operators from a Lagrangian is a
field redefinition: to linear order in the coefficients, it shifts those
of the class by the relations,
$C' \to C' + \text{factor} \times C$; it also changes coefficients of
other classes (with the renormalizable couplings) and, at higher orders
in the coefficients, of higher dimensions, which the document does not
have.

### 4.7 Theory (experimental)
An optional entry `theory` is a Lagrangian on the operators of the
document (`basisgen.theory`; `Document.canonical_theory`,
`Document.free_theory` and `Document.edit` write it):

```
theory
  masses        # {field name: mass parameter}; the other fields are massless
  parameters    # [{name, real, indices, wilson_coefficient (optional)}]
  terms         # [{operator, coefficient, flavor (optional), factor (optional)}]
  majorana      # [field name]: chiral fields that are Majorana fermions
  base_fields   # [field name]: the fields of a base model, whose own operators it writes
```

- `parameters`: the masses and couplings. `name`: ASCII letters, digits
  and `_`, starting with a letter, not a Python keyword, not `I` (the
  imaginary unit of the coefficients), unique. The writers refuse the
  names their targets cannot take: a FeynRules model, the names with `_`
  (not Mathematica symbols) and those with a meaning of their own in
  Mathematica or FeynRules (`E`, `Pi`, `N`, ...).
  `real`: whether the parameter is real. `indices`: its number of flavor
  indices; a parameter with indices is the whole coefficient of its terms
  and takes the flavor indices of the operator's coefficient.
  `wilson_coefficient`: a Wilson coefficient (every coefficient of an EFT,
  the couplings above dimension four of a UV model).
- `terms`: the operators in the Lagrangian, each by its `id`; an operator
  whose hermiticity is `pair` enters with its hermitian conjugate, the
  conjugate partners (`keep: false`) do not enter. `coefficient`: an
  expression in the parameters, read with a restricted grammar: integers,
  parameter names, `I` (the imaginary unit), `+ - * /`, `**` with an
  integer exponent and parentheses (`-MS**2`, `-1/4`, `lam1`,
  `-M + I*lam2`). `flavor: "diagonal"`: the coefficient times the
  Kronecker delta of the operator's two flavor indices (the kinetic and
  mass terms of fields with flavors). `factor` (exact, default 1): the
  operator enters as factor $\times$ coefficient $\times O$.
- `validate` checks the entry: the operators exist, the coefficients
  parse and use declared parameters, the masses are of fields and are
  declared parameters, the parameter names are unique.

## 5. Exact numbers
Strings matching the schema's `exact` pattern: sums of terms
`q`, `q*sqrt(n)`, `q*I`, `q*sqrt(n)*I`, with `q` a rational, e.g. `"-1/2"`,
`"1/6*sqrt(3)"`, `"1/2*I"`, `"1 - 1/2*sqrt(2)*I"`.
- Any language parses them with a regular expression.
- Mathematica: replace `sqrt(n)` by `Sqrt[n]`, then use `ToExpression`.
- Python: `sympy.sympify`.

This form is closed under the products that occur, since the tensors
live in $\mathbb{Q}(\sqrt{n}, i)$.

## 6. Mapping to the current code

| Format | Python object |
|---|---|
| `classes[].content`, `n_derivatives` | keys of `ExplicitBasis` (`FieldContent`, `n`) |
| `slots` | `SlotList` (`Slot.field`, `n_derivatives`, `flavor_index`) |
| `indices`, `derivatives`, `bilinears[].gamma`, `epsilons` | `LorentzStructure.groups` + `matching()`, with labels as in `printers._index_names` |
| `bilinears` | `LorentzStructure.bilinears` (`clifford.Bilinear`) |
| `gauge` | `GaugeStructure.factors`. Named primitives: `line` → a chain of $T$ ($\sigma$ for $SU(2)$) with internal labels, `eps`/`epsbar`, `f`, `d`, `delta` (repeated label), `trace` → a closed chain. Component form → a tensor-table entry, in the basis of each representation. |
| `coefficient.symmetry`, `n_components` | `invariants.Invariant` (`shapes`, `complete`, `n_flavor_components`) of `ContentOperators.invariants`; groups from `identical_slot_groups()` |
| terms of an operator | the representative `(a, b)`: one monomial; hermitian combinations from `hermiticity.ContentHermiticity.hermitian_invariants` |

## 7. Open points
- **One basis per representation.** Solved: $\mathfrak{su}(N)$
  fundamental, antifundamental and adjoint indices are always in the
  Gell-Mann realisation. When a tensor falls back to components, those
  indices are converted with the intertwiner from the weight basis
  (`serialization.weight_to_gell_mann`). Other real irreps are in the
  real basis of `reality.real_basis`, and the rest in the weight basis,
  with their generators $\rho(T^A)$ computed from the Chevalley matrices.
  The pseudoreal factors of a real field are one product representation,
  in the real basis of `reality.product_real_basis`
  (`ModelBuilder.joined` contracts the factors' tensors into it).
- **Canonical labels for IDs.** Labels are canonical by construction:
  Lorentz labels follow the canonical matching (`mu, nu, …` by pair),
  gauge labels the printers' letters, flavor labels the slot position.
- **Size.** SMEFT $d = 8$ with 3 flavors is untested. If a single document
  gets too large, split by class (JSON Lines) and gzip; CBOR later.
- **Relations.** IBP, Bianchi and statistics relations could be exported
  for a later on-shell reduction tool, as a separate optional section.
- **Free indices** (covariants, currents) are not in 0.2.
- **Versioning.** While 0.x, anything may change. From 1.0 on, minor
  versions are additive only, and consumers check the major version.
