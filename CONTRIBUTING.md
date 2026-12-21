# Working on BasisGen

## Setup

BasisGen needs Python 3.10 or later (it is tested with 3.11 and 3.12) and
SymPy. From the repository root:

```sh
python -m venv .venv
.venv/bin/pip install -e '.[test]'      # sympy + pytest, numpy, jsonschema
.venv/bin/python -m pytest -q test      # about 2 min; opt-in tests skip
```

Always run with this venv's interpreter (`.venv/bin/python`): a
pip-installed `basisgen` 1.0.x from PyPI elsewhere on the path would shadow
this code.

Optionally, `.venv/bin/pip install -e '.[fast]'` adds gmpy2, which SymPy
then uses for its exact arithmetic: the large bases take 10 to 30% less
time, with the same results.

## Documentation

The documentation is built with pdoc:

```sh
.venv/bin/pip install -e '.[docs]'
.venv/bin/python docs/build_api.py      # writes build/api; open build/api/index.html
```

On every push to `v2-dev`, `.github/workflows/pages.yml` builds it and
publishes it, with the web app in `app/`, on GitHub Pages
(https://jccriado.github.io/basisgen/).

Its pages are in `docs/pages/`: the landing page includes the description,
installation and quickstart of `README.md`, and the examples page has the
examples. `test/extended/test_examples.py` runs the code of both and checks
that it prints the output they show (a line `...` there stands for any
number of lines): after changing what an example prints, update the page.
The rest of the documentation is the API: the docstrings of what a script
uses, which are the names of `basisgen.__all__`, the classes of the
results of its functions and methods, and the Standard Model (`MODULES`
in `docs/build_api.py` lists the names of each page; the rest of a module
is documented in its source only). They have LaTeX math between `$` signs
(docstrings with backslashes are raw strings). Their public functions and
methods have return annotations, which the docs show and link: these
modules start with `from __future__ import annotations`, and import the
types that would make a cycle under `if TYPE_CHECKING:`.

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
  structures are evaluated numerically in 4D with explicit gamma matrices
  (the evaluator of `four_dimensions.py`, on floating-point samples);
  their rank (with statistics, with or without IBP) must equal the count of
  `EFT.invariants` for the same content. Equality means nothing is
  missing; the excess of symbolic structures over the rank is evanescent or
  Fierz-redundant. A momentum-space oracle checks IBP independently.
- **Known results**: Weinberg and W³ (statistics), evanescent
  four-fermion structures, the SMEFT d ≤ 6 Green's basis and MatchmakerEFT's
  SMEFT model, the BMHV SMEFT counterterms of arXiv:2507.19589, and the
  SMEFT counts of dimensions 5 to 8 of arXiv:1512.03433.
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

## Rules

- Keep the basis over-complete and valid in d dimensions: never prune with
  4D-only identities (Fierz, Schouten, `Γ⁽ᵏ⁾ = 0` for k > 4, `εε`), EOM
  or field redefinitions. Every new pruning rule needs a test showing that
  it holds in d dimensions. Redundancy is fine; omissions are bugs. The 4D
  relations and the on-shell choice (`four_dimensions.py`) are reported
  next to the basis, never used to change it.
- Statistics are imposed on the full Lorentz × gauge × flavor product,
  never on one factor.
- Scheme choices (γ5, `(η, ε)`, ε policy) stay explicit parameters.
- The counting (`EFT.invariants`, the Lorentz irreps of `lorentz.py`)
  stays: it is the main validation oracle.
- New features come with tests in `test/`; run the suite before
  committing.
- The user interface stays uniform (`test/test_api.py`):
  - the top level (`basisgen.__all__`) has only what a script types by
    name; the rest is in the modules;
  - every kind of basis is a method of `EFT` that takes the maximum
    dimension, and its result prints its operators and has `count()`,
    `to_text()`, `to_latex()`, `to_document()` and `save()`, with the
    same meaning in all of them;
  - one `count(flavors=False, by_class=False)` in the bases, the
    documents and the counting (`EFT.invariants`): operators (an operator
    and its conjugate as two) or, with `flavors`, flavor components; one
    number or, with `by_class`, a dict with one for each class;
  - a method per kind of result: a variant with the same kind of result
    and the same options is an option (`counterterm_basis(4,
    spurions=True)`), and an option has the same default in every method
    that takes it (but the scheme of the counterterms, BMHV);
  - the values of options are given by name (`scheme="BMHV"`), fields
    as `Field`s or by name, and a concept has one name everywhere
    (`on_shell`, `number_of_flavors`);
  - a result that is a document is the dict of its format itself
    (`Document`, `MatchingProblem`), and what is done with a document is
    a method of it with the same name and arguments in both
    (`parameters()`, `edit()`, `feynrules_files()`), which gives a new
    object and leaves the document as it was;
  - a name that is replaced keeps working, out of `__all__` and of the
    documentation.

## Module map

All under `basisgen/`.

| module | role |
|---|---|
| `algebras.py`, `weights.py`, `representations.py`, `parsing.py`, `shortcuts.py` | Lie algebras, weights, irreps, tensor products, `algebra("SU3 x SU2")`, `irrep(...)` |
| `eft.py` | `Field`, `FieldContent`, `EFT`: the counting and the entry points of the explicit bases |
| `flavor_counting.py` | flavors in the counting: weights, Kostka numbers, the multiplicities of the flavor symmetries |
| `lorentz.py` | Lorentz irreps `(2jL, 2jR)` for the counting, and the `LorentzType`s of the explicit bases (scalar, spinor L/R/Dirac, vector, field strength, formal gauge field) |
| `explicit.py` | data model of the explicit bases: `Slot`, `SlotList` (one derivative distribution), `Scheme` |
| `index_contractions.py` | full contractions of symmetric/antisymmetric index groups |
| `clifford.py` | fermion pairings into bilinears and their `Γ⁽ᵏ⁾ P_X` |
| `lorentz_structures.py` | Lorentz structures of a slot list, `EpsilonPolicy` |
| `coefficients.py`, `irrep_bases.py` | explicit representation matrices (Chevalley basis) and invariant tensors (generalized Clebsch–Gordan coefficients) |
| `group_theory.py` | the public group theory API: `Irrep`, `IrrepCounter`, and `singlets` (invariant tensors in the bases of the documents, through a document of placeholder fields) |
| `radicals.py` | the field of the square roots of the integers, for the exact linear algebra; `exact_number`, the canonical form of an exact number by exact arithmetic (exact numbers are never passed through `sympy.nsimplify`, which identifies a number from its numerical value) |
| `invariant_tensors.py`, `gauge_structures.py` | named SU(N) tensors and gauge structures of a slot list |
| `statistics.py` | `Statistics`: boson or fermion |
| `statistics_reduction.py` | statistics of identical fields, Young symmetrizers |
| `invariants.py` | one operator per Lorentz × gauge invariant: the joint choice over flavor shapes, `complete` |
| `ibp.py` | reduction modulo total derivatives (with statistics and Bianchi) |
| `explicit_basis.py` | assembly: `explicit_operators` (behind `EFT.green_basis` and `EFT.counterterm_basis`), `ExplicitBasis` |
| `four_dimensions.py` | the 4D relations of a Green's basis (`EFT.green_basis_4D`, `EFT.on_shell_basis`, through `ExplicitBasis.in_4D`): exact evaluation of the structures in 4D, relations reconstructed over Q(i) and certified by the counting, the 4D quotient of each class and the choice of the operators that stay, also on shell (free massless EOM) (numpy) |
| `reality.py` | real and pseudoreal irreps: invariant forms, real bases, reality conditions of real fields |
| `hermiticity.py` | hermitian conjugation of operators, hermitian bases |
| `printers.py` | text and LaTeX |
| `serialization.py`, `schema/` | operator documents (JSON) |
| `theory.py` | Lagrangians on documents |
| `feynrules.py` | plain FeynRules writer |
| `models.py` | model documents: the SM and its extensions, light theories and their EFTs, standalone models |
| `matching.py` | matching problems |
| `counterterms.py`, `omega.py` | BMHV counterterm and spurion bases |
| `standard_model.py` | Standard Model fields and `smeft` |
| `containers.py`, `partitions.py` | helpers: a multivalued map and an ordered counter; the compositions of an integer into k parts |
| `optional_sympy_import.py` | `sp`: SymPy, or a stand-in that says SymPy is needed when it is used |
| `webapp/` | the web app, a static site that runs BasisGen in the browser, in Pyodide (`python -m basisgen.webapp` serves it, `--build DIR` writes it; `docs/build_api.py` puts it in `app/`): `api.py` (the calls of the page), `spec.py` (the theory of the page, its `EFT` and its Python script, the presets), `methods.py` (the methods and their options), `views.py` (what the page shows of a result, and its exports), `static/` (the page and its Pyodide worker: plain HTML, CSS and JavaScript, no build step) |

`test/test_webapp.py` tests the Python of the web app (in CPython) and
the site; the page itself, and Pyodide, have no tests: after changing
them, run `python -m basisgen.webapp` and try both views (with a preset,
each method, an export, a matching problem edit and a cancel). The page
loads the code of the working tree, so it shows a change after a restart
of the command and a reload of the page.

Other directories: `examples/` (`quickstart.py`), `test/`, `docs/` (the
documentation and the specification of the operator format,
`docs/operator_format/README.md`).
