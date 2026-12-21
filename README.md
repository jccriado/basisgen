# BasisGen

**[Documentation](https://jccriado.github.io/basisgen/)**: examples and
API.

**[Web app](https://jccriado.github.io/basisgen/app/)**: BasisGen in the
browser, with nothing to install.

<!-- landing -->

BasisGen builds operator bases of effective field theories, and does the
group theory behind them.

- **Effective field theories.** Given a gauge group and a list of fields, it
  writes down the operators of the theory: the Green's basis in $d$
  dimensions (off shell, with the evanescent operators) in a choice of
  scheme, the BMHV symmetry-restoring counterterms, the Green's basis in 4D
  and the on-shell basis, with the exact relations between them. It also
  counts the operators in 4D without writing them, and builds the matching
  problem of a theory onto the EFT of its light fields. The bases are
  written as text, LaTeX and JSON operator documents for other tools.
- **Group theory.** The irreps of semisimple Lie algebras, the
  decomposition of their products, and their invariant tensors
  (Clebsch-Gordan coefficients).

## Installation

BasisGen needs Python 3.10 or later. From a clone of the
[repository](https://github.com/jccriado/basisgen):

```sh
python -m venv .venv
.venv/bin/pip install -e ".[4d]"
```

Or, without a clone, the tagged pre-release:

```sh
pip install "basisgen[4d] @ git+https://github.com/jccriado/basisgen@v2.0.0a3"
```

The extras are `4d` (NumPy, which the 4D bases, `green_basis_4D` and
`on_shell_basis`, need) and `fast` (gmpy2, for faster exact arithmetic).

`pip install basisgen` installs an older release from PyPI, without the
explicit bases.

## Quickstart

A scalar $SU(2)$ doublet `H` with hypercharge $1/2$: its Green's basis up to
dimension 6 in $d$ dimensions, and the number of independent operators of
each class on shell in 4D.

```python
import basisgen as bg

H = bg.Field("H", bg.scalar, bg.irrep("SU2", "1"), [1/2])
eft = bg.EFT("SU2", [H, H.conjugate])

print(eft.green_basis(6))
print(eft.invariants(6))
```

prints

```text
== H H* ==
   H[a] H*[a]

== H H* D^2 ==
   D_μ H[a] D^μ H*[a]

== H H* D^4 ==
   D_μ D^μ H[a] D_ν D^ν H*[a]

== H^2 H*^2 ==
   H[a] H[b] H*[a] H*[b]

== H^2 H*^2 D^2 ==
   H[a] H[b] D_μ H*[a] D^μ H*[b] + h.c.
   H[a] D_μ H[b] H*[a] D^μ H*[b]
   H[a] D_μ H[b] H*[c] D^μ H*[d] (σ^A)_ca (σ^A)_db

== H^3 H*^3 ==
   H[a] H[b] H[c] H*[a] H*[b] H*[c]
H H*: 1
H^2 H*^2: 1
H^2 H*^2 D^2: 2
H^3 H*^3: 1
```

All of BasisGen is used in this way: the symmetries and the fields make an
`EFT`, and its methods give the bases and the matching problems.

```python
import basisgen as bg

# Group theory
octet = bg.irrep("SU3", "1 1")
octet * octet                               # [2 2] + [0 3] + [3 0] + 2 [1 1] + [0 0]
(octet * octet * octet).count_singlets()    # 2
bg.singlets([octet, octet, octet])          # the invariant tensors: f^ABC and d^ABC

# EFTs: the symmetries and the fields ...
G = bg.algebra("SU2")
H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [1/2])
l = bg.Field("l", bg.L_spinor, bg.irrep(G, "1"), [-1/2], number_of_flavors=3)
W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
B = bg.Field("B", bg.field_strength, bg.irrep(G, "0"))    # the U(1) field strength
eft = bg.EFT(G, [H, H.conjugate, l, l.conjugate, W, B])

# ... then a basis of operators, up to some dimension
eft.green_basis(6)                          # d dimensions (NDR), with evanescent operators
eft.green_basis(6, scheme="BMHV")           # the same, in the BMHV scheme
eft.counterterm_basis(4)                    # BMHV counterterms
eft.green_basis_4D(6)                       # 4D, off shell
eft.on_shell_basis(6)                       # 4D, on shell
eft.invariants(6)                           # 4D, on shell: only the counts

# Every basis has the same methods
basis = eft.green_basis(6)
print(basis)                                # the operators, class by class
basis.count()                               # 61 operators
basis.count(flavors=True)                   # 731 flavor components
basis.count(by_class=True)                  # for each class: {(H^2 H*^2, 2): 4, ...}
basis.to_latex()
basis.save("basis.json")                    # for other tools
basis.to_document().free_theory().feynrules_files("Toy")    # the EFT as a FeynRules model

# Matching: the theory with a heavy singlet onto the EFT of the light fields
Sigma = bg.Field("Sigma", bg.scalar, bg.irrep(G, "0"))
uv = bg.EFT(G, eft.fields + [Sigma])
problem = uv.matching_problem(heavy=[Sigma], masses={Sigma: "MSigma", H: "mH"})
print(problem)                              # a summary: models, heavy fields, parameters
problem.parameters()                        # ['MSigma', 'mH', 'lamSigma3x1', ...]
problem = problem.edit(names={"lamHHcSigmax1": "kappa"}, zero=["lamSigma3x1"])
problem.feynrules_files()                   # the UV theory as a FeynRules model
problem.save("matching.json")               # the UV theory and the EFT, for matching tools
```

The script `examples/quickstart.py` of the repository builds the basis and
the matching problem of a toy electroweak theory, and writes them to files.

## Web app

The [web app](https://jccriado.github.io/basisgen/app/) does the same in a
browser, with nothing to install: BasisGen runs in the page itself, in
[Pyodide](https://pyodide.org). In *Define*, the gauge group and the fields
of a theory (or a preset: the SMEFT, QED, ...) and a button for each method
of the `EFT`: the bases, the counts and the matching problem, with their
options. In *Results*, the operators of each result class by class,
typeset, with their counts, flavor symmetries and 4D relations, the
parameters of a matching problem and their edits, the Python code of the
call, and the exports to text, LaTeX, JSON and FeynRules. The first visit
downloads about 11 MB (Python and SymPy), and the computations take up to
twice as long as in Python. To serve it with the BasisGen installed here:

```sh
python -m basisgen.webapp        # or: basisgen-webapp
```

The local page still downloads Pyodide, SymPy, NumPy and KaTeX from a CDN
(cdn.jsdelivr.net) on its first load, and runs BasisGen in Pyodide's
Python, not in the local interpreter.

<!-- /landing -->

The [documentation](https://jccriado.github.io/basisgen/) has more examples
(the SMEFT, a GUT, counterterms, documents, Lagrangians and matching
problems), the conventions and the API. To build it locally, or to work on
BasisGen, see [CONTRIBUTING.md](CONTRIBUTING.md).

<!-- citation -->

## Citation

If you use BasisGen, please cite
[arXiv:1901.03501](https://arxiv.org/abs/1901.03501).

<!-- /citation -->
