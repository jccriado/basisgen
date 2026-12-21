# Extended tests

The tests of this directory cover what the tests of `test/` do not: every
family of simple Lie algebras (not only SU(2) and SU(3)), products and
abelian factors, real, pseudoreal and complex irreps, every type of field,
every option of the generators, dimensions other than four, and every
output, over a zoo of models far from the Standard Model. They are in two
tiers:

```sh
.venv/bin/python -m pytest -q test                 # default: the fast cases
.venv/bin/python -m pytest -q test --extended      # everything (or BASISGEN_EXTENDED=1)
.venv/bin/python -m pytest -q test/extended/test_pipeline_counts.py --extended -k "SO(10)"
BASISGEN_TIMINGS=timings.txt .venv/bin/python -m pytest -q test --extended   # log the time of each test
```

A case is in the default set unless it is marked `extended`
(`test/conftest.py` deselects those; `common.case(..., ext=True)` marks a
parameter, `common.EXTENDED` a test). The slow cases are slow because the
library is (see "Timings and slow cases").

## What is checked, and against what

Nothing here compares BasisGen with a stored output of BasisGen. The
oracles are independent of the code under test (v1 and v2 share the
group theory but count in unrelated ways, so each is also an oracle for
the other):

| module | subject | oracle |
|---|---|---|
| `test_lie_algebras` | Cartan matrices, roots, metrics, parsing | Coxeter numbers, numbers of roots, determinants, root strings (`liealg.py`) |
| `test_lie_irreps` | weights, dimensions, conjugates, reality, products, plethysms | Weyl's dimension formula from the Cartan matrix, Frobenius-Schur indicators, tables (Slansky), dimension sums |
| `test_lie_matrices` | representation matrices, invariant tensors (`singlet_coefficients`) | Chevalley-Serre relations, numerical invariance, counts by characters |
| `test_gauge_units` | invariant forms, real bases, named SU(N) tensors | invariance under the generators, counts by characters |
| `test_lorentz_units` | index contractions, projectors, C matrices, slots | brute-force enumeration of matchings, explicit gamma matrices in d = 2 ... 10 |
| `test_lorentz_oracle` | Lorentz structures of every content up to dimension 6 | 4D rank = v1 count; d = 6, 8 gamma matrices for what must vanish or be independent (`lorentz_d.py`) |
| `test_statistics_units` | Young symmetrizers, characters, exchange signs, gauge permutations | symmetric-group algebra, explicit (anti)symmetrization in d = 4, 8; BMHV with its own gamma5 in d = 6, 10 |
| `test_dimension_relations` | Bianchi, total derivatives, hermitian conjugation, counts in d dimensions | plane waves with momentum conservation in d = 4, 5, 6, 8; BMHV with its own gamma5 in d = 6, 10 |
| `test_pipeline_counts` | bases of the zoo (`zoo.py`) | v1 counts (off-shell, with IBP, on-shell), 4D ranks, amplitudes, flavors as copies, order and names of the fields, equivalent declarations (complex = two real fields, Dirac = two chiral fields, Sp(4) = SO(5), charge normalization) |
| `test_pipeline_options` | every combination of options | v1 counts where 4D-complete; nesting of the options |
| `test_pipeline_documents` | documents, text, LaTeX, JSON, theories, FeynRules | validation, invariance of every tensor, hermitian conjugates of every operator as Grassmann polynomials (`pipeline.conjugation_mismatch`), the FeynRules text evaluated against the document |
| `test_counterterms_zoo` | BMHV counterterms, spurion bases, identity limit, Omega form | 4D ranks, momentum-space counts, span of the identity limit |
| `test_matching_zoo` | matching problems, model documents, edits | validation, FeynRules round trips |
| `test_v1_pipeline` | v1 `invariants` and `covariants` of the zoo, their options and printed output | relations between the outputs (totals, EOM, lower dimensions, conjugate contents, flavors as copies) |
| `test_v1_literature` | v1 SMEFT counts, dimensions 5 to 8, one and three generations | the Hilbert-series numbers of arXiv:1512.03433 (the only oracle not computed here) |
| `test_examples` | `examples/quickstart.py`, the quickstart of `README.md`, the examples page of the documentation | they run as written; they print the outputs shown, and their files are valid |
| `test_pitfalls` | wrong or surprising input | see below |

`lorentz_d.py` evaluates Lorentz structures in any even dimension (gamma
matrices of size 2^(d/2), a chirality matrix, charge-conjugation matrices
for both signs eta) and shares no code with `test/lorentz4d.py`; at d = 4
the two must agree. Two facts limit its use: the rule `P_X^T C = C P_X` of
the charge-conjugated pairings holds for d = 0 mod 4 only (so d = 6 is used
with psibar-psi pairings only), and a structure with a gamma^(d/2) can
vanish in that dimension by duality (sigma P_L x sigma P_R = 0 in d = 4).

`lorentz_d.BMHVSpace` is the same with the gamma5 of BMHV (the product of
the first four gamma matrices: it commutes with the others). Its
projectors go through C in every dimension; the C matrices of d = 10
have the signs eta = epsilon = -1 of 4D (`Scheme.BMHV_4D`), those of
d = 6 have eta = +1, epsilon = -1.

The hermitian conjugates in the documents are checked in four dimensions
(`test/feynrules_eval.py`), exactly in the order of the fermions. The
four-fermion operators that vanish there (evanescent: about 40% of them)
are not reached by that check; the conjugation of their Lorentz
structures is checked in d = 6, 8 in `test_dimension_relations`.

## Known problems

Where BasisGen has a wrong result (BUG), an unhelpful error (USABILITY) or
accepts meaningless input (EDGE), a test states the right behaviour and is
marked `xfail(strict=True)` with that reason:

```sh
.venv/bin/python -m pytest -q test/extended --extended -rx | grep XFAIL
```

When one is fixed its test passes, which a strict xfail reports as a
failure: remove the mark then. There are none at present.

Tests that are skipped say why; the skips that are limits of BasisGen
(with a clear error message) are the FeynRules output of fermions in
conjugate representations and of fields that mix conjugate and
unconjugated ones, the Omega form of the counterterms for fermions
outside the (anti)fundamental of SU(N), and the identity limit for fields
with several U(1) charges.

## Timings and slow cases

Measured on a laptop busy with other work (several of these at once), so
upper bounds:

| part | default | extended |
|---|---|---|
| `test_lie_algebras`, `test_lie_matrices` | 5 s | 4 min |
| `test_lie_irreps` | 5 s | 1 min |
| `test_lorentz_units`, `test_lorentz_oracle`, `test_statistics_units`, `test_dimension_relations` | 10 s | 15 min |
| `test_pipeline_counts`, `test_pipeline_documents` | 15 s | 5 min |
| `test_counterterms_zoo`, `test_matching_zoo` | 5 s | 5 min |
| `test_v1_pipeline`, `test_v1_literature`, `test_examples` | 10 s | 3 min |
| `test_pipeline_options`, `test_gauge_units`, `test_pitfalls` | 10 s | 3 min |

The extended set is about 35 minutes in one process. The rows are
independent: run them as separate commands side by side (as these were
measured) to have it in a quarter of an hour.

`BASISGEN_TIMINGS=file` writes the time of every test. What is slow in
the extended set is, for the most part, the oracles:

- Lorentz structures with many gamma matrices: the checks of four
  fermions with derivatives against explicit gamma matrices in d = 8
  take up to a minute each (`test_statistics_units`), and
  `test_lorentz_oracle` five minutes over its contents.
- v1 counting of the SMEFT at dimension 8 with three generations: 80 s.
- Counterterms with gauge fields of large adjoints: the tests of SO(10)
  (adjoint of dimension 45) take about half of the five minutes of
  their row (the basis and its document take 7 s each; the FeynRules
  text of the model with its counterterms, which is 660 MB, half a
  minute).

Exact invariant tensors, the coordinates of gauge structures and the
check of the tensors of a document (`serialization.invariance_errors`)
are not among them: their linear algebra is done over the rationals,
with integers where it matters (`coefficients.rational_ladder`,
`basisgen/radicals.py`, `gauge_structures._TensorSpace`).

## Adding cases

- A model: one line in `zoo.MODELS`; every pipeline test runs on it. Mark
  it `quick=True` only if its basis takes well under a second.
- An irrep: `common.irrep_cases` enumerates all irreps of every algebra up
  to a dimension; raise the bounds, or add a line to the tables of
  `liealg.py`.
- A field content for the Lorentz tests: the lists at the top of
  `test_statistics_units.py` and `test_dimension_relations.py` (typed
  names: `L1`, `D2*`, `X3`, ...).
