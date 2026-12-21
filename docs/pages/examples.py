r"""
BasisGen does two things: group theory, and operator bases of effective
field theories. For the first, make irreps and multiply them. For the
second, define the symmetries and the fields, make an `EFT`, and ask it for
a basis, for the counts of its operators or for a matching problem. Each
example runs as it is, and the text under its code is what it prints (`...`
marks lines left out). They use `import basisgen as bg`: the top level
(`bg.irrep`, `bg.Field`, `bg.EFT`, ...) has all that they type by name,
and the rest are methods of the objects that these give.

## Groups and representations

The weight system of the representation of $A_2 = \mathfrak{su}(3)$ with
highest weight `(1 1)` (an octet):

```python-console
>>> import basisgen as bg
>>> bg.irrep('A2', '1 1').weights_view()
    (1 1)
(-1 2) (2 -1)
 (0 0) (0 0)
(1 -2) (-2 1)
   (-1 -1)
```

The decomposition of the tensor product of `(1 0)` and `(0 1)` (a triplet
and an anti-triplet):

```python-console
>>> bg.irrep('A2', '1 0') * bg.irrep('A2', '0 1')
[1 1] + [0 0]
```

Semisimple algebras are direct sums of simple ones (`A2 + A1`), and can
also be written in the group notation (`SO`, `SU` and `Sp`, with `x` for the
direct sum). For example, an $SU(3)$ triplet and $SU(2)$ doublet:

```python-console
>>> bg.irrep('SU3 x SU2', '1 0 1').weights_view()
     (1 0 1)
(-1 1 1) (1 0 -1)
(0 -1 1) (-1 1 -1)
    (0 -1 -1)
```

The dimension and the conjugate of a triplet, and the decompositions of its
symmetric and antisymmetric squares:

```python-console
>>> triplet = bg.irrep('SU3', '1 0')
>>> print(triplet.dimension, triplet.conjugate)
3 [0 1]
>>> triplet.power(2, 'symmetric'), triplet.power(2, 'antisymmetric')
([2 0], [0 1])
```

The number of invariants of a product is the number of singlets in its
decomposition. Three octets have two, one of them totally symmetric and
the other totally antisymmetric:

```python-console
>>> octet = bg.irrep('SU3', '1 1')
>>> (octet * octet * octet).count_singlets()
2
>>> octet.power(3, 'symmetric').count_singlets(), octet.power(3, 'antisymmetric').count_singlets()
(1, 1)
```

`bg.singlets` gives the invariant tensors of a product of irreps. Each is
written as an invariant of placeholder fields `x1`, `x2`, ..., one per
irrep, in the bases and with the named tensors of the operator documents.
The two singlets of three octets are $f^{ABC}$ and $d^{ABC}$:

```python-console
>>> bg.singlets([octet, octet, octet])
[1 1] x [1 1] x [1 1] of SU3: 2 singlets
  x1[A] x2[B] x3[C] f^ABC
  x1[A] x2[B] x3[C] d^ABC
```

An index in the dual basis (`"dual"`) contracts with the conjugate of a
field. The components of a tensor are a dict, with one index per entry of
`index_types`:

```python-console
>>> singlets = bg.singlets([octet, triplet, triplet], ['standard', 'dual', 'standard'])
>>> singlets
[1 1] x [1 0]* x [1 0] of SU3: 1 singlet
  x1[A] x2*[a] x3[b] (T^A)_ab
>>> singlets.index_types
['SU3_8', 'SU3_3*', 'SU3_3']
>>> doublet = bg.irrep('SU2', '1')
>>> bg.singlets([doublet, doublet])[0].components()
{(0, 1): 1, (1, 0): -1}
```

## Operator bases

An EFT is a gauge group and a list of fields. Each of its bases is a method
of the `EFT`, with the maximum dimension of the operators as its argument:

| basis | method |
|---|---|
| the Green's basis in $d$ dimensions: off shell, with the evanescent operators, in a choice of scheme | `eft.green_basis(6)` |
| the BMHV symmetry-restoring counterterms | `eft.counterterm_basis(4)` |
| the Green's basis in 4D | `eft.green_basis_4D(6)` |
| the on-shell basis in 4D | `eft.on_shell_basis(6)` |

Every basis prints its operators, and has `count()` (the number of
operators; `count(flavors=True)`: that of their independent flavor
components; `count(by_class=True)`: the numbers of each class of
operators), `to_text()`, `to_latex()`, `to_document()` and `save()`.
`eft.invariants(6)` gives the counts of the 4D bases without building the
operators.

### A toy model

Scalar QED: a complex scalar $\phi$ of charge 1 and the field strength
$B_{\mu\nu}$ of the $U(1)$. A field is given by its name, its Lorentz type
(`bg.scalar`, `bg.L_spinor`, `bg.R_spinor`, `bg.Dirac_spinor`, `bg.vector`
or `bg.field_strength`), its gauge irrep (here none: the gauge group has no
simple factor), its $U(1)$ charges and its number of flavors. Complex
fields are listed with their conjugates.

```python
import basisgen as bg

phi = bg.Field("phi", bg.scalar, charges=[1])
B = bg.Field("B", bg.field_strength)
eft = bg.EFT(None, [phi, phi.conjugate, B])

basis = eft.green_basis(6)
print(basis)
print("Total:", basis.count())
```

```text
== B^2 ==
   B_μν B^μν
   B_μν B_ρσ ε^μνρσ

== B^2 D^2 ==
   D^μ B_μν D^ρ B^ν_ρ

== phi phi* ==
   phi phi*

== phi phi* D^2 ==
   D_μ phi D^μ phi*

== phi phi* D^4 ==
   D_μ D^μ phi D_ν D^ν phi*

== phi phi* B D^2 ==
   i/2 phi D_μ phi* D^ν B^μ_ν - i/2 D_μ phi phi* D^ν B^μ_ν

== phi phi* B^2 ==
   phi phi* B_μν B^μν
   phi phi* B_μν B_ρσ ε^μνρσ

== phi^2 phi*^2 ==
   phi phi phi* phi*

== phi^2 phi*^2 D^2 ==
   phi phi D_μ phi* D^μ phi* + h.c.
   phi D_μ phi phi* D^μ phi*

== phi^3 phi*^3 ==
   phi phi phi phi* phi* phi*
Total: 14
```

This is the Green's basis up to dimension 6: the independent operators off
shell, modulo integration by parts. Each operator is either hermitian or
enters the Lagrangian with its conjugate (`+ h.c.`); the counts take an
operator and its conjugate as two. `basis.to_latex()` gives the same in
LaTeX.

The on-shell basis has the operators that stay independent in 4D modulo
the equations of motion. It is printed as the Green's basis with its
operators named, and each operator outside the on-shell basis followed by
its expression in terms of those before it (`EOM`: an operator that
vanishes by the equations of motion):

```python
on_shell = eft.on_shell_basis(6)
print(on_shell)
print("Total:", on_shell.count())
```

```text
== B^2 ==
   B2_1: B_μν B^μν
   B2_2: B_μν B_ρσ ε^μνρσ

== B^2 D^2 ==
   B2D2_1: D^μ B_μν D^ρ B^ν_ρ
      on-shell: B2D2_1 = EOM

...
== phi^2 phi*^2 D^2 ==
   phi2phibar2D2_1: phi phi D_μ phi* D^μ phi* + h.c.
      on-shell: phi2phibar2D2_1† = phi2phibar2D2_1 + EOM
   phi2phibar2D2_2: phi D_μ phi phi* D^μ phi*
      on-shell: phi2phibar2D2_2 = -1/2 phi2phibar2D2_1 + EOM

== phi^3 phi*^3 ==
   phi3phibar3_1: phi phi phi phi* phi* phi*
Total: 8
```

When only the numbers are needed, `invariants` counts the operators of the
4D bases without building them: on shell by default, and those of the
Green's basis with `on_shell=False`. Its classes are those of the bases,
and it has their `count`:

```python
invariants = eft.invariants(6)
print(invariants)
print("Total:", invariants.count())
print("Off shell:", eft.invariants(6, on_shell=False).count())
```

```text
B^2: 2
phi phi*: 1
phi phi* B^2: 2
phi^2 phi*^2: 1
phi^2 phi*^2 D^2: 1
phi^3 phi*^3: 1
Total: 8
Off shell: 14
```

### The SMEFT

The SM fields and the SMEFT are in `basisgen.standard_model`; its
`smeft(n)` is the SMEFT with `n` flavors (3 by default). Its 84 operators
of dimension 6 with one flavor:

```python
import basisgen as bg
from basisgen import standard_model as sm

eft = sm.smeft(1)
invariants = eft.invariants(6, ignore_lower_dimension=True)
print(invariants)
print("Total:", invariants.count())
```

```text
e^2 e*^2: 1
l l* e e*: 1
l^2 l*^2: 1
d d* e e*: 1
d d* l l*: 1
d^2 d*^2: 1
...
phi^2 u* d D: 1
phi^2 phi* l* e: 1
phi^2 phi* Q* d: 1
phi^2 phi* Q u*: 1
phi^2 phi*^2 D^2: 2
phi^3 phi*^3: 1
Total: 84
```

The Green's basis in $d$ dimensions up to dimension 6 is larger than the
one in 4D: in $d$ dimensions, the operators related by Fierz identities and
the 4D identities of the gamma matrices and the Levi-Civita tensor are
independent (their differences are evanescent).

```python
print(eft.green_basis(6).count())
print(eft.green_basis_4D(6).count())
print(eft.on_shell_basis(6).count())
```

```text
568
187
100
```

With three flavors (the default), an operator has several independent
flavor components, which `count(flavors=True)` counts: the 3045 parameters
of the SMEFT at dimension 6, baryon-number violating operators included.

```python
on_shell = sm.smeft().on_shell_basis(6, ignore_lower_dimension=True)
print(on_shell.count(), on_shell.count(flavors=True))
```

```text
84 3045
```

These are the operators of the Warsaw basis and the four that violate
baryon number, an operator and its conjugate counted as two: with flavors,
an operator carries every flavor symmetry of its class that its structure
can, so that there are as few operators as possible. `invariants` gives
both numbers without the operators, and the flavor components of each
class when printed:

```python
invariants = sm.smeft().invariants(6, ignore_lower_dimension=True)
print(invariants.count(), invariants.count(flavors=True))
print(str(invariants).splitlines()[0])
```

```text
84 3045
e^2 e*^2: 36
```

The operators of one class, here $l\, l^\dagger e\, e^\dagger$ with three
flavors (`content_filter` selects the field contents; fields multiply into
them):

```python
l, e = sm.L(), sm.e()
basis = sm.smeft().green_basis(6, content_filter=l * l.conjugate * e * e.conjugate)
print(basis)
```

```text
== l l* e e* ==
   (l̄[r,i] γ_μ P_L l[p,i]) (ē[t] γ^μ P_R e[s])
   (l̄[r,i] γ_μνρ P_L l[p,i]) (ē[t] γ^μνρ P_R e[s])
   (l̄[r,i] γ_μνρ P_L l[p,i]) (ē[t] γ^μ_σα P_R e[s]) ε^νρσα
   (l[p,i]^T C γ_μ P_R e[s]) (l̄[r,i] P_R γ^μ C ē[t]^T)
   (l[p,i]^T C γ_μνρ P_R e[s]) (l̄[r,i] P_R γ^μνρ C ē[t]^T)
   (l[p,i]^T C γ_μνρ P_R e[s]) (l̄[r,i] P_R γ^μ_σα C ē[t]^T) ε^νρσα
   (l̄[r,i] P_R e[s]) (ē[t] P_L l[p,i])
   (l̄[r,i] γ_μν P_R e[s]) (ē[t] γ^μν P_L l[p,i])
   (l̄[r,i] γ_μν P_R e[s]) (ē[t] γ_ρσ P_L l[p,i]) ε^μνρσ
   (l̄[r,i] γ_μνρσ P_R e[s]) (ē[t] γ^μνρσ P_L l[p,i])
   (l̄[r,i] γ_μνρσ P_R e[s]) (ē[t] γ^μν_αβ P_L l[p,i]) ε^ρσαβ
```

In 4D the class has a single independent operator, the first one;
`p`, `r`, `s` and `t` are flavor indices and `i` an $SU(2)$ index.
`green_basis_4D` finds the exact 4D relations of the operators (in
NDR, with $\gamma_5 = i \gamma^0 \gamma^1 \gamma^2 \gamma^3$ and
$\epsilon^{0123} = 1$; see `basisgen.four_dimensions`). The operators are
named by their coefficients, and each one that is not independent in 4D is
followed by its expression in terms of the operators before it, modulo
total derivatives (`0`: it is evanescent):

```python
print(sm.smeft().green_basis_4D(6, content_filter=l * l.conjugate * e * e.conjugate))
```

```text
== l l* e e* ==
   llbareebar_1: (l̄[r,i] γ_μ P_L l[p,i]) (ē[t] γ^μ P_R e[s])
   llbareebar_2: (l̄[r,i] γ_μνρ P_L l[p,i]) (ē[t] γ^μνρ P_R e[s])
      4D: llbareebar_2 = -6 llbareebar_1
   llbareebar_3: (l̄[r,i] γ_μνρ P_L l[p,i]) (ē[t] γ^μ_σα P_R e[s]) ε^νρσα
      4D: llbareebar_3 = 0
...
   llbareebar_7: (l̄[r,i] P_R e[s]) (ē[t] P_L l[p,i])
      4D: llbareebar_7 = -1/2 llbareebar_1
...
```

`to_document` writes the relations into the operators' annotations
([document format](document_format.html), §4.6). (A basis in $d$
dimensions that is already built gives its 4D bases with
`basis.in_4D()` and `basis.in_4D(on_shell=True)`.)

`on_shell_basis` chooses an on-shell basis: the operators, in
their order, that stay independent in 4D modulo total derivatives and the
operators proportional to the free equations of motion ($D^2 H$,
$i \not{D} \psi$, $D^\mu F_{\mu\nu}$). Its counts are those of the on-shell
basis, and its text and documents give each operator outside it as a
combination of the operators before it, `+ EOM` (in the text, when it is
not already its 4D relation). For the conjugate of a `pair` operator,
`O† = O + EOM` means that its coefficient is real on shell. In the class
$H^2 H^{\dagger 2} D^2$, two operators remain, as $O_{H\Box}$ and
$O_{HD}$ in the Warsaw basis:

```python
H = sm.phi
print(eft.on_shell_basis(6, content_filter=H**2 * H.conjugate**2))
```

```text
== phi^2 phi*^2 ==
   phi2phibar2_1: phi[i] phi[j] phi*[i] phi*[j]

== phi^2 phi*^2 D^2 ==
   phi2phibar2D2_1: phi[i] phi[j] D_μ phi*[i] D^μ phi*[j] + h.c.
      on-shell: phi2phibar2D2_1† = phi2phibar2D2_1 + EOM
   phi2phibar2D2_2: phi[i] D_μ phi[j] phi*[i] D^μ phi*[j]
   phi2phibar2D2_3: phi[i] D_μ phi[j] phi*[k] D^μ phi*[l] (σ^I)_ki (σ^I)_lj
      on-shell: phi2phibar2D2_3 = -2 phi2phibar2D2_1 - 3 phi2phibar2D2_2 + EOM
```

The relations are identities between operators: modulo total derivatives
and the operators proportional to the equations of motion, both sides have
the same contact amplitude. Removing an operator from a Lagrangian with
them is a field redefinition, which to linear order shifts the
coefficients of the class by the relation; it also changes coefficients of
other classes and, at higher orders in the coefficients, of higher
dimensions, which is left to matching tools. Its documents (`to_document`)
have the relations in the operators' annotations
([document format](document_format.html), §4.6).

The Lorentz part of the Green's basis in $d$ dimensions depends on the
scheme, `bg.Scheme`: the treatment of $\gamma_5$ (`"NDR"` or `"BMHV"`) and
the signs $\eta$ and $\epsilon$ of charge conjugation,
$C \gamma^\mu C^{-1} = \eta\, (\gamma^\mu)^T$ and $C^T = \epsilon\, C$.
The default, `bg.Scheme()`, is NDR with the 4D signs
$\eta = \epsilon = -1$. In BMHV (`scheme="BMHV"`, or
`bg.Scheme("BMHV")`), the chiral projectors no longer filter the
bilinears, and the class has twice as many operators:

```python
basis = sm.smeft().green_basis(
    6, scheme="BMHV", content_filter=l * l.conjugate * e * e.conjugate
)
print(basis.count())
```

```text
22
```

The signs decide the symmetry of the $C$ pairings of identical fermions.
With $\epsilon = +1$ (the value of other dimensions, see the
[conventions](conventions.html#options)), the flavor indices of the
Weinberg operator are antisymmetric, and its coefficient has 3 independent
components instead of 6:

```python
phi = sm.phi
for scheme in [bg.Scheme(), bg.Scheme(epsilon=1)]:
    basis = sm.smeft().green_basis(5, scheme=scheme, content_filter=l * l * phi * phi)
    print(basis)
    print("Flavor components:", basis.count(flavors=True))
```

```text
== phi^2 l^2 ==
   (l[s,k]^T C P_L l[t,l]) phi[i] phi[j] ε_ik ε_jl + h.c.   [s t: sym]
Flavor components: 6
== phi^2 l^2 ==
   (l[s,k]^T C P_L l[t,l]) phi[i] phi[j] ε_ik ε_jl + h.c.   [s t: antisym]
Flavor components: 3
```

### A GUT

The scalar potential of the Georgi-Glashow model: an $SU(5)$ adjoint
$\Phi$ (a real field, listed without a conjugate) and a fundamental $\phi$.

```python
import basisgen as bg

Phi = bg.Field("Phi", bg.scalar, bg.irrep("SU5", "1 0 0 1"))
phi = bg.Field("phi", bg.scalar, bg.irrep("SU5", "1 0 0 0"))
eft = bg.EFT("SU5", [Phi, phi, phi.conjugate])

print(eft.invariants(4))
```

```text
phi phi*: 1
phi^2 phi*^2: 1
Phi phi phi*: 1
Phi^2: 1
Phi^2 phi phi*: 2
Phi^3: 1
Phi^4: 2
```

The Green's basis also has the kinetic terms, which the equations of
motion remove from the counting. The $SU(5)$ structures are written with
the generators $T^A$ of the fundamental and the symmetric constants
$d^{ABC}$:

```python
print(eft.green_basis(4))
```

```text
== phi phi* ==
   phi[a] phi*[a]

== phi phi* D^2 ==
   D_μ phi[a] D^μ phi*[a]

== phi^2 phi*^2 ==
   phi[a] phi[b] phi*[a] phi*[b]

== Phi phi phi* ==
   Phi[A] phi[a] phi*[b] (T^A)_ba

== Phi^2 ==
   Phi[A] Phi[A]

== Phi^2 D^2 ==
   D_μ Phi[A] D^μ Phi[A]

== Phi^2 phi phi* ==
   Phi[A] Phi[A] phi[a] phi*[a]
   Phi[A] Phi[B] phi[a] phi*[b] (T^C)_ba d^ABC

== Phi^3 ==
   Phi[A] Phi[B] Phi[C] d^ABC

== Phi^4 ==
   Phi[A] Phi[A] Phi[B] Phi[B]
   Phi[A] Phi[B] Phi[C] Phi[D] d^ABE d^CDE
```

### BMHV counterterms

In the BMHV scheme for $\gamma_5$, the regularization breaks the gauge
symmetry of chiral theories, and the symmetry-restoring counterterms are
not gauge invariant: they are built with the gauge fields themselves.
`counterterm_basis` gives their basis (experimental). For an $SU(2)$
theory with a left-handed doublet:

```python
import basisgen as bg

psi = bg.Field("psi", bg.L_spinor, bg.irrep("SU2", "1"))
W = bg.Field("W", bg.field_strength, bg.irrep("SU2", "2"))
eft = bg.EFT("SU2", [psi, psi.conjugate, W])

print(eft.counterterm_basis(4))
```

```text
== W_μ^2 ==
   W[A]_μ W[A]^μ

== W_μ^2 D^2 ==
   D^μ W[A]_μ D^ν W[A]_ν

== W_μ^4 ==
   W[A]_μ W[A]^μ W[B]_ν W[B]^ν
   W[A]_μ W[B]^μ W[A]_ν W[B]^ν

== W W_μ^2 ==
   W[A]_μν W[B]^μ W[C]^ν ε^ABC

== psi psi* W_μ ==
   (p̄s̄ī[b] γ^μ P_L psi[a]) W[A]_μ (σ^A)_ba
```

The gauge field $W_\mu$ takes the name of its field strength
$W_{\mu\nu}$: the operators tell them apart by their indices, and the
headers of the classes write the gauge field with its index, `W_μ`.
The Levi-Civita partner $\epsilon^{\mu\nu\rho\sigma} \epsilon^{ABC}
W^A_{\mu\nu} W^B_\rho W^C_\sigma$ is a total derivative, so it is not in
the basis.
`eft.counterterm_basis(4, spurions=True)` gives the basis at a generic
spurion $\Omega$.

## Documents, Lagrangians and output

### Operator documents

A basis is written as an operator document: JSON-serializable data with
the model (gauge group and fields), the conventions and options, the gauge
tensors, and the operators of each class. Downstream tools read it; the
[document format](document_format.html) describes it. `to_document` gives
the document of a basis, a `bg.Document`: the dict itself, which also
prints its operators, counts them and validates itself. `save` writes it
to a file, and `bg.Document.load` reads it back (from a file name, JSON
text or a plain dict).

```python
import basisgen as bg

phi = bg.Field("phi", bg.scalar, charges=[1])
B = bg.Field("B", bg.field_strength)
eft = bg.EFT(None, [phi, phi.conjugate, B])

basis = eft.green_basis(6)
print(list(basis.to_document()))
basis.save("scalar_qed.json")

document = bg.Document.load("scalar_qed.json")
print(document.count(), document.validate())  # the list of errors
print(document.to_latex())
```

```text
['format', 'version', 'generator', 'conventions', 'model', 'options', 'tensors', 'classes']
14 []
% == B^2 ==
B_{\mu \nu} B^{\mu \nu} \\
B_{\mu \nu} B_{\rho \sigma} \epsilon^{\mu \nu \rho \sigma} \\
%
...
% == phi^2 phi*^2 D^2 ==
\phi \phi D_{\mu} \phi^{*} D^{\mu} \phi^{*} + \mathrm{h.c.} \\
\phi D_{\mu} \phi \phi^{*} D^{\mu} \phi^{*} \\
%
% == phi^3 phi*^3 ==
\phi \phi \phi \phi^{*} \phi^{*} \phi^{*} \\
```

### Lagrangians and FeynRules models

A basis says which operators exist; a theory says which of them enter a
Lagrangian, and with which coefficients. It is part of the document (its
entry `"theory"`), and the document makes it: `canonical_theory` gives the
document with the general theory of its operators, which has canonical
kinetic terms, the given masses and a free coupling for every other
operator. `parameters` gives the names of its parameters, and
`feynrules_files` the theory as a plain FeynRules model. With the `eft` of
the previous example:

```python
theory = eft.green_basis(4).to_document().canonical_theory(masses={phi: "m"})
print(theory.parameters())
print(theory.feynrules_files("ScalarQED")["ScalarQED.fr"])
```

```text
['m', 'lamphi2phic2x1']
(* FeynRules model written by BasisGen: a theory. *)
(* Load it with: ScalarQED.fr *)
...
M$ClassesDescription = {
  V[1] == {
    ClassName -> B,
    SelfConjugate -> True,
    Mass -> 0,
    Width -> 0
  },
  S[1] == {
    ClassName -> phi,
    SelfConjugate -> False,
    QuantumNumbers -> {YU1 -> 1},
    Mass -> m,
    Width -> 0
  }
};

...
(* B^2 *)
LBasis1 := Block[{lagself, mu1, mu2},
  lagself = ExpandIndices[
      (-1/4)*FS[B, mu1, mu2]*FS[B, mu1, mu2]
  ];
  lagself
];

(* phi phi* *)
LBasis2 := Block[{lagself},
  lagself = ExpandIndices[
      (-m^2)*phi*phibar
  ];
  lagself
];

(* phi phi* D^2 *)
LBasis3 := Block[{lagself, mu1},
  lagself = ExpandIndices[
      DC[phi, mu1]*DC[phibar, mu1]
  ];
  lagself
];

(* phi^2 phi*^2 *)
LBasis4 := Block[{lagself},
  lagself = ExpandIndices[
      lamphi2phic2x1*phi*phi*phibar*phibar
  ];
  lagself
];

Ltot := LBasis1 + LBasis2 + LBasis3 + LBasis4;

```

For an EFT, `free_theory` gives every operator a free coefficient. `edit`
changes a theory: it renames parameters (`names`), sets them to zero
(`zero`) or drops the terms that violate baryon number (`baryon`). These
methods give new documents, and leave the one they are called on as it
was.

```python
theory = eft.green_basis(6).to_document().free_theory()
theory = theory.edit(names={"alphaphi3phic3x1": "c6"}, zero=["alphaB2D2x1"])
print(theory.parameters())
```

```text
['alphaB2x1', 'alphaphiphicx1', 'alphaphiphicD2x1', 'alphaphiphicD4x1', 'alphaphiphicBD2x1', 'alphaphiphicB2x1', 'alphaphiphicB2x2', 'alphaphi2phic2x1', 'alphaphi2phic2D2x1', 'alphaphi2phic2D2x2', 'c6']
```

### Models on the Standard Model

An extension of the SM is the theory of the SM fields and the new ones.
The SM with a real scalar singlet $\Sigma$:

```python
import basisgen as bg
from basisgen import standard_model as sm

Sigma = bg.Field("Sigma", bg.scalar, bg.irrep(sm.sm_gauge_algebra, "0 0 0"))
model = bg.EFT(sm.sm_gauge_algebra, sm.smeft().fields + [Sigma])
theory = model.green_basis(4).to_document().canonical_theory(masses={Sigma: "MSigma"})
print(theory.parameters())
```

```text
['MSigma', 'lamSigma3x1', 'lamSigma4x1', 'lamphilcex1', 'lamphiQcdx1', 'lamphiQucx1', 'lamphiphicSigmax1', 'lamphiphicSigma2x1', 'lamphi2phic2x1']
```

The SMEFT, with a free Wilson coefficient for every operator, is
`sm.smeft().green_basis(6).to_document().free_theory()`.

## Matching problems

A matching problem is a UV theory, which of its fields are heavy, and the
EFT of its light fields, as one JSON document: the input of matching tools,
which write their model files from it. The UV theory is the general
renormalizable theory of its fields, with the given masses, and the EFT is
the Green's basis of the light fields, with a free coefficient for every
operator. It follows the workflow of the bases: define the fields of the
UV theory, make its `EFT`, and call `matching_problem` with the heavy
fields and the mass parameters.

### A toy model

Scalar QED with a heavy real scalar singlet $\Sigma$:

```python
import basisgen as bg

phi = bg.Field("phi", bg.scalar, charges=[1])
Sigma = bg.Field("Sigma", bg.scalar)
B = bg.Field("B", bg.field_strength)
uv = bg.EFT(None, [phi, phi.conjugate, Sigma, B])

problem = uv.matching_problem(
    heavy=[Sigma], masses={Sigma: "MSigma", phi: "m"},
    uv_dimension=4, eft_dimension=6,
)
problem.save("problem.json")

print(problem)
for side in ["uv", "eft"]:
    print(side, problem.parameters(side))
```

```text
Matching UV (dimension 4) onto EFT (dimension 6)
  heavy fields: Sigma
  UV: 7 parameters
  EFT: 14 operators, 13 parameters
uv ['MSigma', 'm', 'lamSigma3x1', 'lamSigma4x1', 'lamphiphicSigmax1', 'lamphiphicSigma2x1', 'lamphi2phic2x1']
eft ['m', 'alphaB2x1', 'alphaB2D2x1', 'alphaphiphicx1', 'alphaphiphicD2x1', 'alphaphiphicD4x1', 'alphaphiphicBD2x1', 'alphaphiphicB2x1', 'alphaphiphicB2x2', 'alphaphi2phic2x1', 'alphaphi2phic2D2x1', 'alphaphi2phic2D2x2', 'alphaphi3phic3x1']
```

`problem.uv` and `problem.eft` are the documents of the two theories
(`bg.Document`, as `canonical_theory` and `free_theory` give them above),
and the problem itself is the dict that is written to the file. As for a
document, `feynrules_files` gives the UV theory as a FeynRules model. The
problem does not depend on FeynRules: any gauge group, representation and
name that the documents take is accepted, and only `feynrules_files`
refuses what a FeynRules model cannot have (gauge groups other than
$SU(N)$, fermions in conjugate representations, names that FeynRules or
Mathematica reserve, such as `E`):

```python
print(problem.eft.count())
print(problem.feynrules_files()["UV.fr"])
```

```text
14
(* FeynRules model written by BasisGen: a theory. *)
(* Load it with: UV.fr *)
...
(* phi phi* Sigma *)
LBasis8 := Block[{lagself},
  lagself = ExpandIndices[
      lamphiphicSigmax1*phi*phibar*Sigma
  ];
  lagself
];

(* phi phi* Sigma^2 *)
LBasis9 := Block[{lagself},
  lagself = ExpandIndices[
      lamphiphicSigma2x1*phi*phibar*Sigma*Sigma
  ];
  lagself
];

...
Ltot := LBasis1 + LBasis2 + LBasis3 + LBasis4 + LBasis5 + LBasis6 + LBasis7 + LBasis8 + LBasis9 + LBasis10;

```

### The SMEFT

The SM with three flavors and a heavy real scalar singlet $\Sigma$, matched
onto the SMEFT up to dimension 6. The couplings are named after the field
content of their operators (`lamphiphicSigmax1` multiplies the first
operator of $\phi\, \phi^* \Sigma$, with $\phi$ the Higgs doublet).
`edit` renames them (`names`), sets them to zero (`zero`) or drops the
baryon-number violating terms (`baryon`), and renames the Wilson
coefficients of the EFT (`eft_names`). With `counterterms=True`,
`matching_problem` also gives the UV theory its BMHV counterterms.

```python
import basisgen as bg
from basisgen import standard_model as sm

Sigma = bg.Field("Sigma", bg.scalar, bg.irrep(sm.sm_gauge_algebra, "0 0 0"))
uv = bg.EFT(sm.sm_gauge_algebra, sm.smeft().fields + [Sigma])

problem = uv.matching_problem(heavy=[Sigma], masses={Sigma: "MSigma", sm.phi: "mH"})
problem = problem.edit(names={"lamphiphicSigmax1": "kappa"})

print(problem.parameters())
print(problem.eft.count())
```

```text
['MSigma', 'mH', 'lamSigma3x1', 'lamSigma4x1', 'lamphilcex1', 'lamphiQcdx1', 'lamphiQucx1', 'kappa', 'lamphiphicSigma2x1', 'lamphi2phic2x1']
590
```
"""

# The examples page of the documentation (docs/build_api.py): pdoc renders
# this docstring. test/extended/test_examples.py runs its code blocks, those
# of each `##` section in one namespace, and checks that each prints the
# text block under it.
