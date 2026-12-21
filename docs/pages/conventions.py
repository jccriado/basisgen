r"""
What the explicit bases contain, the conventions of fields, documents and
theories, the options of the bases, and the known limitations.

## Fields

- Complex fields are listed with their conjugates (`H.conjugate`); real
  fields (real scalars, field strengths, real vectors) without. A real
  field can be in any real representation: a real irrep (the triplet or
  5-plet of $SU(2)$, the 6 of $SU(4)$, the vector of $SO(N)$) or a product
  with an even number of pseudoreal ones (the $(\mathbf{2}, \mathbf{2})$
  of $SU(2) \times SU(2)$). In documents its components are real: the
  pseudoreal factors share one joint index, e.g. of dimension 4 for the
  $(\mathbf{2}, \mathbf{2})$ ([document format](document_format.html),
  §4.2).
- A field strength $F_{\mu\nu}$ is one field, of Lorentz type
  `bg.field_strength`. The counting (`basisgen.EFT.invariants`,
  `basisgen.EFT.covariants`) works with its parts in the $(1, 0)$ and
  $(0, 1)$ irreps of the Lorentz algebra, and with the two chiralities of
  a Dirac fermion, and gives its results for the field itself: one `EFT`
  serves for both, with the same classes of operators.
- A gauge group with only $U(1)$ factors: `bg.EFT(None, fields)` and
  fields with no gauge irrep, with their charges. With no gauge group at
  all, the fields have no charges either.
- A factor of the group (simple or $U(1)$) with no field strength among
  the fields is a **global symmetry**: in $SU(2) \times SU(2) \times U(1)$
  with field strengths of the second $SU(2)$ and of the $U(1)$ only, the
  first $SU(2)$ is global. The $n$-th abelian field strength of the fields
  is that of the $n$-th $U(1)$. The bases are the same as for a gauge
  factor (derivatives are symmetrized, so their commutators enter only
  through the field strengths of the fields); documents mark the factor
  `global`, the FeynRules model does not gauge it (no boson, no coupling,
  and covariant derivatives do not see it), and the BMHV counterterms have
  no formal gauge field for it.
- Names: a class's coefficient names (`<content>_<n>`) and operator ids
  depend only on the class (its fields, in their relative order in the
  field list) and the options; adding or removing other fields renames
  nothing. The number of flavors, the Dirac rank and the $\epsilon$ policy
  can renumber a class; reordering the fields renames.
- Field names must be valid Mathematica symbols for the writers, and some
  single letters are reserved by FeynRules (`S F V U T R C D E I N O`).

## The explicit bases

For each neutral field content and number of covariant derivatives (a
class), `basisgen.EFT.green_basis` gives a list of explicit operators. Each
operator is a Lorentz structure times a gauge structure:

- **Lorentz part ($d$ dimensions).** Fields carry vector indices and
  4-component Dirac spinors. Fermions are paired into bilinears
  $\bar\psi\, \Gamma^{(k)} P_X \chi$, and into $\psi^T C\, \Gamma^{(k)} P_X \chi$
  and $\bar\psi P_X \Gamma^{(k)} C\, \bar\chi^T$ for fermion-number-violating
  operators, with $\Gamma^{(k)}$ the antisymmetrized product of $k$ gamma
  matrices. All vector indices (of vectors $V_\mu$, field strengths
  $F_{\mu\nu}$, symmetrized derivatives, bilinears and at most one
  Levi-Civita tensor) are contracted with the metric. The only identities
  used to discard structures hold in any dimension: the (anti)symmetry of
  index groups, $D_{[\mu} D_{\nu]} \sim F_{\mu\nu}$ (derivatives are
  symmetrized) and the Bianchi identity. **No Fierz, Schouten, equations
  of motion, $\Gamma^{(k)} = 0$ for $k > 4$ or
  $\epsilon\epsilon = \delta\delta\delta\delta$.** No structure contains
  $d$ (no traces $g^\mu{}_\mu$ can arise), so the operators are valid in
  $d$ dimensions; their 4D-redundant combinations are the evanescent
  operators.
- **Gauge part.** Invariant tensors of the gauge group. For $SU(N)$
  fundamental, antifundamental and adjoint indices they are written with
  named tensors ($\delta$, $\epsilon$, $(T^A)_{ij}$ or $\sigma^I$,
  $f^{ABC}$, $d^{ABC}$, traces) in the generalized Gell-Mann realization.
  Otherwise they are numerical components in an orthonormal weight basis
  (in documents, a real basis for real irreps, and for the product of the
  pseudoreal irreps of a real field, on one joint index).
- **Statistics.** Operators are generated with every field occurrence
  distinguishable (flavor indices free). The statistics of identical
  fields is then imposed (`reduce_statistics`, on by default) on the
  full Lorentz $\times$ gauge $\times$ flavor product, never on each part
  alone, and the operators are classified by the Young symmetry of their
  flavor indices: one operator per Lorentz $\times$ gauge invariant, whose
  coefficient carries the Young shapes it is kept in, with a flag
  (`complete`) saying whether a general, unprojected coefficient is exact
  ([document format](document_format.html), §4.5). Exchange signs inside
  $C$ pairings depend on the scheme $(\eta, \epsilon)$ (see the options
  below).
- **Integration by parts.** The operators are reduced modulo total
  derivatives (`ibp`, on by default), which gives a Green's basis. This
  holds in any dimension.

Redundancy is acceptable; missing structures are not. The 4D relations
(Fierz identities and the other 4D identities) are computed next to the
basis, without changing it: `basisgen.EFT.green_basis_4D`
(`basisgen.four_dimensions`, NDR only) gives the operators that stay
independent in 4D and the 4D relation of each of the others, and
`basisgen.EFT.on_shell_basis` the operators that form an on-shell basis.
Both show the whole Green's basis, with the relations of the operators
that leave it. Removing those with the equations of motion (field
redefinitions, which change the coefficients of other classes) is left to
downstream tools.

**Counts.** In every basis, `count()` is the number of operators, each
with free flavor indices, and `count(flavors=True)` the number of their
independent flavor components: the real parameters of the Lagrangian. An
operator and its hermitian conjugate count as two, so with one flavor the
two numbers agree. `count(by_class=True)` gives the numbers of each
class. The result of `basisgen.EFT.invariants` has the same `count`,
for the classes of the 4D bases that have operators: its flavor components
are those of the bases, and its operators the fewest that a basis can have
(a class has as many as the structures of its most repeated flavor
symmetry), which the 4D bases have in most classes
(`basisgen.four_dimensions`).

## Hermiticity and documents

A basis is printed and written (`to_text`, `to_latex`, `to_document`) with
hermitian operators: every operator has a role, hermitian (`self`, written
as an exact hermitian combination, with a real coefficient) or `pair`
($c\, O + \text{h.c.}$, with a complex coefficient), also inside
self-conjugate classes, whose operators are chosen so that the set is
closed under conjugation. There a `pair` operator also carries the terms of
its conjugate, so that a reader can write it as
$a (O + O^\dagger) + i b (O - O^\dagger)$. These are the operators that
downstream tools and the writers use.

With `hermiticity=False`, the same methods give the representatives of
the reduction, which may differ from them in self-conjugate classes
(hermitian combinations, a different representative of an invariant).
This is also what a basis gives when it cannot have hermitian operators:
one made with `ibp=False` or `reduce_statistics=False`, or with a field
that is listed as real (without its conjugate) but cannot be.

The hermitian text and LaTeX build the document again at each call, which
takes seconds for large bases (about 2 s for the $d \le 6$ BMHV
counterterms of the 3-flavor SMEFT). There, build it once
(`doc = basis.to_document()`) and print `bg.Document.load(doc)`.

## Text and LaTeX

`to_text` (what printing a basis shows) and `to_latex` write the same
operators, class by class. A class is headed by its field content and its
number of derivatives, `== H^2 H*^2 D^2 ==` (in LaTeX, in a comment).

| | text | LaTeX |
|---|---|---|
| a field, with its flavor and gauge indices | `l[p,a]` | `l^{a}_{p}` |
| a conjugate boson | `H*[a]` | `H^{* a}` |
| a conjugate fermion | `l̄[p,a]` | `\bar{l}^{a}_{p}` |
| Lorentz indices | `W[A]_μν`, `W[A]^μ_ν` | `W^{A}_{\mu \nu}`, `W^{A \mu}{}_{\nu}` |
| derivatives | `D_μ H[a]`, `(D_μ l̄[p,a])` | `D_{\mu} H^{a}`, `\left(D_{\mu} \bar{l}^{a}_{p}\right)` |
| a transposed spinor | `l[p,a]^T` | `(l^{a}_{p})^{T}` |
| numbers | `i/2`, `√3/4` | `\frac{i}{2}`, `\frac{\sqrt{3}}{4}` |

- A field with one flavor has no flavor index (once the statistics are
  imposed). The flavor indices are `p r s t u ...`; the gauge indices are
  `a b c ...` (fundamental) and `A B C ...` (adjoint) for the first simple
  factor, `i j k ...` and `I J K ...` for the second, and `u v w ...` and
  `U V W ...` for the third. A repeated index is contracted. A gauge index
  that an operator would share with one of its flavor indices has a
  prime, `u'`.
- A derivative acts on the field right after it, and on nothing else.
- $\gamma^{\mu\nu\ldots}$ is the antisymmetrized product $\Gamma^{(k)}$,
  and `D^(μ W_ν)` the symmetrized derivatives of a gauge field (in the
  counterterms).
- The bar of a conjugate fermion is over the letters of its name
  (`p̄s̄ī`, `c̄h̄ī_R`).
- In LaTeX, a field named as a Greek letter is that letter (`phi`:
  $\phi$), the digits at the end of a name and its parts after an
  underscore are subscripts (`H2`: $H_2$, `chi_R`: $\chi_R$), and a
  longer name is in `\mathit`. Every line is one operator and ends in
  `\\`, for a `gather*` or `align*` environment of `amsmath`; the flavor
  symmetries and the 4D relations are in comments.
- The gauge field of the BMHV counterterms has the name of its field
  strength: the operators tell them apart by their indices ($W_\mu$ and
  $W_{\mu\nu}$), and the headers of the classes write the gauge field
  with its index, `W_μ` (`== W W_μ^2 ==`). A spurion gauge field is
  `W_l` (that of the field `l`), in LaTeX $W^{(l)}_\mu$.

## Theories

A theory is a Lagrangian on the operators of a document
(`basisgen.Document`): which of them enter it, and with which
coefficients. `basisgen.Document.canonical_theory` and
`basisgen.Document.free_theory` give the document with its theory, and a
matching problem has one of each (`basisgen.EFT.matching_problem`).

`canonical_theory` leaves out tadpoles, mass and kinetic mixing, Majorana
and $\gamma_5$ masses and the mass terms of the fields given no mass (the
fields are in their mass basis); with `complete=True` each gets a free
coupling (the general theory, closed under renormalization).
`majorana=[N]`: chiral gauge singlets that are Majorana fermions, their
mass $M$ in `masses` giving $-\frac{1}{2} M\, (N^T C N + \text{h.c.})$.
A Dirac mass is the coefficient $c = -M$ of
$\bar\psi P_L \psi + \text{h.c.}$; with `complete=True` and no flavors it
is `-M + I lam...` (the $\gamma_5$ mass). The kinetic and mass terms of a
field with flavors are diagonal in flavor. The theory records, on each
parameter, whether it is a Wilson coefficient: every coefficient of
`free_theory`, and the couplings of `canonical_theory`'s operators above
dimension four.

Fields are told apart by name: two different fields with one name are
refused, in a document and in a matching problem.

## Options

The options of `basisgen.EFT.green_basis`. The 4D bases
(`basisgen.EFT.green_basis_4D`, `basisgen.EFT.on_shell_basis`) take them
all but `scheme`, `reduce_statistics` and `ibp`, and
`basisgen.EFT.counterterm_basis` takes them all but `content_filter`,
with the scheme `"BMHV"` by default.

| option | default | meaning |
|---|---|---|
| `scheme` | `"NDR"` | `"NDR"`, `"BMHV"` or a `bg.Scheme(gamma5, eta, epsilon)`, see below |
| `epsilon_policy` | `"matchmaker"` | where Levi-Civita tensors may appear: `"bosonic_only"`, `"everywhere"`, `"matchmaker"` (with fermions, at most two indices shared with each bilinear), `"never"` |
| `ignore_lower_dimension` | False | only the operators of dimension `max_dimension` |
| `content_filter` | None | only the classes of some field contents: a field content (`H**2 * H.conjugate**2`), a list of them or a function of the field content |
| `max_epsilons` | 1 | Levi-Civita tensors per operator (two reduce to metrics only in 4D) |
| `max_gamma_rank` | 4 | the largest $k$ in $\Gamma^{(k)}$; contractions between bilinears allow any $k$ in $d$ dimensions, so raise it to keep higher evanescent structures |
| `reduce_statistics` | True | impose the statistics of identical fields |
| `ibp` | True | reduce modulo total derivatives (a Green's basis) |

The values of options are given by name. The scheme choices are explicit
parameters (`bg.Scheme`; the name of its `gamma5` alone stands for the
scheme with the 4D signs):

- `gamma5`: `"NDR"` (anticommuting $\gamma_5$; chirality
  filters such as $P_R \Gamma^{(k)} P_L = 0$ for even $k$) or
  `"BMHV"` (no chirality filter; experimental).
- `eta`, `epsilon`: $C \gamma^\mu C^{-1} = \eta\, (\gamma^\mu)^T$ and
  $C^T = \epsilon\, C$, so that
  $(C\, \Gamma^{(k)})^T = \epsilon\, \eta^k (-1)^{k(k-1)/2}\, C\, \Gamma^{(k)}$.
  The allowed values depend on $d$ mod 8 (the 4D values
  $\eta = \epsilon = -1$ are impossible in $d = 6$); in dimensional
  regularization they are a scheme choice. They only enter through the
  exchange signs of identical fields inside $C$ pairings and hermitian
  conjugation.

## Limitations

- **Performance.** The SMEFT Green's basis up to $d = 6$ takes under a
  second (1 flavor, 568 operators; 3 flavors, 590 operators with 28189
  flavor components). At $d = 8$
  (about 26000 operators), with its text and its document: about 10 s
  (1 flavor) and 20 s (3 flavors). Contents with many $SU(3)$ adjoints are
  the bottleneck (named tensors of 5 or 6 gluons): the SM BMHV
  counterterms at $d = 6$ take about 15 s, the full spurion basis at
  $d = 6$ (about 110000 operators) a minute and a half. The counting of
  the SMEFT operators of dimension 8 takes under a minute.
- **Levi-Civita policy.** `"matchmaker"` (the default)
  reproduces the structures of MatchmakerEFT's SMEFT Green's
  basis but may give a superset (e.g. $\bar Q Q G D$: 7 vs 6). With
  `"bosonic_only"`, the SMEFT up to $d = 6$ has 374 operators (1 flavor)
  instead of 568, the difference mostly $\epsilon$ tensors in four-fermion
  operators.
- **BMHV** is experimental, as are the counterterm and spurion bases.
- **FeynRules output.** A flavored coefficient that is not `complete` and
  keeps several shape tuples is split into one parameter per shape tuple
  (`alpha<name>s<k>`, `feynrules.split_coefficients`). Derivatives inside
  $C$ pairs (`CC[DC[psibar, mu]]`) have not been checked in FeynRules.
- **Matching problems.** Heavy fields are scalars, vectors or Dirac
  fermions; chiral fermions are massless (no Majorana masses); fields are
  in their mass basis (no mixing, no tadpoles).
- The **operator format** is version 0.2.x: it may still change.
- Gauge structures for irreps other than $SU(N)$ fundamental,
  antifundamental and adjoint are numerical components in a weight basis
  (a real basis, in documents, for real irreps).
- A real field in a product of pseudoreal irreps (a real bidoublet) has
  one joint index for those factors (there is no real basis per gauge
  factor), so the generators of several gauge groups act on one index. The
  FeynRules writer declares it in the representations of each group, which
  FeynRules accepts (its `CheckHermiticity` does not use the values of the
  tensors, and leaves terms that vanish with them, as for any real irrep
  in a real basis). Downstream tools that allow one gauge group per index
  type refuse it.
"""

# The conventions page of the documentation (docs/build_api.py): pdoc
# renders this docstring.
