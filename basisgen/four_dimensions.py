r"""The bases in four dimensions: `basisgen.EFT.green_basis_4D` and
`basisgen.EFT.on_shell_basis` give a `FourDimensionalBasis`, the Green's
basis in $d$ dimensions with the relations among its operators in 4D.

A Green's basis (`basisgen.EFT.green_basis`) is over-complete in
4D: it keeps the structures that only $d$-dimensional identities relate,
so in 4D some of its operators vanish (evanescent operators) and others
are combinations of the rest (Fierz, Schouten, $\Gamma^{(k > 4)} = 0$, the
duality of $\sigma^{\mu\nu}\gamma_5$, ...). The basis itself does not
change: this module finds, for each class, which of its operators stay
independent in 4D and the exact 4D relation of each of the others,

$$O_k = \sum_j c_{kj} O_j \quad \text{(in 4D, modulo total derivatives)},$$

with the $O_j$ among the independent ones and exact $c_{kj}$ in
$\mathbb{Q}(i)$.

**How.** For each slot list (one distribution of the derivatives), the
Lorentz structures are evaluated in 4D on random field values with
Gaussian-integer components, exactly. The relations among the columns of
the values are computed modulo primes and reconstructed over
$\mathbb{Q}(i)$. They are certified:

- the rank of the values equals the number of 4D Lorentz singlets of the
  slot list (group theory, `lorentz_singlets`), so the values of the
  samples have the same linear relations as the 4D structures (a sample
  can only lose rank);
- each relation is checked exactly on the samples.

These relations $K$ join the total derivatives and Bianchi identities
$R$ of the class (`basisgen.ibp`): the operators of flavor symmetry
$\lambda$ in 4D are $e_\lambda V / e_\lambda (R + K)$, and the operators of
the basis are chosen in their order, each kept if it is independent of
those kept before.

**On shell.** The same, with field values that solve the free massless
equations of motion (plane waves of null momenta, $\not{p} u = 0$,
$p \cdot \varepsilon = 0$) and the singlets of the irreps that they leave
(`lorentz_singlets(slot_list, on_shell=True)`), gives the relations
modulo also the operators proportional to those equations, the covariant
kinetic operators ($D^2 \phi$, $i \not{D} \psi$, $D^\mu F_{\mu\nu}$; for
a massive vector, $D^2 V$ and $D \cdot V$):

$$O_k = \sum_j c_{kj} O_j + \text{EOM}
\quad \text{(in 4D, modulo total derivatives)}.$$

These are identities between operators: modulo total derivatives and
those operators, an operator is determined by its contact amplitude (its
value on free on-shell states), and both sides have the same one. The
operators kept in their order are an on-shell basis
(`basisgen.EFT.on_shell_basis`; at dimension 6 in the SMEFT,
as many as in the Warsaw basis, also with flavors: the operators kept in
more flavor symmetries come first, `basisgen.invariants`). Removing the
others from a Lagrangian
is a field redefinition: to linear order in the coefficients, it shifts
those of the class by the relations, $C_j \to C_j + c_{kj} C_k$; it also
changes coefficients of other classes (with the renormalizable couplings)
and, at higher orders in the coefficients, of higher dimensions, also
in the classes of higher-dimensional relations. Those changes are not
computed. The kinetic terms of scalars, fermions and massive vectors are
not kept on shell ($D_\mu \phi D^\mu \phi$ and $\bar\psi i \not{D} \psi$
are EOM operators, `= EOM` in the relations); $F^2$, the $\theta$ term
$F \tilde{F}$ and the mass terms are kept, as in `basisgen.EFT.invariants`.
The $\theta$ term is kept although it is a total derivative: "modulo total
derivatives" means of gauge-covariant currents, and its current (the
Chern–Simons form) is not.

**Counts.** The flavor components of both bases are those of the counting
(`basisgen.EFT.invariants`), class by class. With flavors, the counting
also gives the fewest operators that a class can have, as many as the
structures of its most repeated flavor symmetry
(`basisgen.flavor_counting`), and the bases have that number in most
classes: in the SMEFT with 3 flavors, in all of them on shell up to
dimension 7 and off shell up to dimension 6. The operators kept are the
first independent ones in the order of the Green's basis, which reaches
the fewest in some classes only in another order: there the bases have
more operators (in the SMEFT, one more: on shell, in 3 classes of
dimension 8, $Q^2 u\, e\, D^2$, its conjugate and $\phi \phi^\dagger Q^2
Q^{\dagger 2}$; off shell, in $d^3 e\, D$ and its conjugate; a class can
have several more: a real vector with 2 flavors has, at dimension 6, 46
operators where the counting has 38 off shell, and 19 where it has 16 on
shell, up to 4 more in one class). Without flavors the numbers of
operators are those of the counting.

**Scope.** Bases modulo IBP with statistics imposed (Green's bases), in
NDR with the 4D signs of $C$ (`Scheme.NDR_4D`). The structures must span
the 4D operators (any `EpsilonPolicy` but `NEVER`, gamma ranks up to 4),
or the certification fails. Like the reduction by IBP, the relations hold
up to commutators of covariant derivatives, $[D, D] \sim F$ (operators of
other classes). The equations of motion are only used on shell.

**Conventions.** $\gamma_5 = i \gamma^0 \gamma^1 \gamma^2 \gamma^3$ and
$\epsilon^{0123} = \pm 1$ (`epsilon_0123`, $+1$ by default), so that
$\mathrm{tr}(\gamma_5 \gamma^\mu \gamma^\nu \gamma^\rho \gamma^\sigma) =
-4 i\, \epsilon^{0123} \epsilon^{\mu\nu\rho\sigma}$. The relations that
mix structures with and without $\epsilon$ change sign with
$\epsilon^{0123}$.

Needs numpy.
"""

from __future__ import annotations

import functools
import itertools
import math
from typing import TYPE_CHECKING

from basisgen.clifford import PairingKind
from basisgen.lorentz import Chirality, R_tensor, lorentz_algebra, vector
from basisgen.lorentz_structures import (
    EPSILON_KEY,
    bilinear_key,
    derivatives_key,
    slot_axes,
)
from basisgen.optional_sympy_import import sp
from basisgen.representations import Irrep, IrrepCounter
from basisgen.statistics import Statistics
from basisgen.weights import Weight

if TYPE_CHECKING:
    from sympy.polys.domains.gaussiandomains import GaussianRational

    from basisgen.eft import FieldContent
    from basisgen.serialization import Document
    from basisgen.statistics_reduction import FlavorSector


def _numpy():
    try:
        import numpy
    except ImportError:
        raise ImportError(
            "the 4D relations need numpy: pip install numpy (or basisgen[4d])"
        ) from None
    return numpy


# Number of 4D Lorentz singlets


def _slot_irreps(slot, on_shell=False):
    """The Lorentz irreps of a slot in 4D (a field with its symmetrized
    derivatives); `on_shell`: those that the free massless equations of
    motion leave (the top irrep of each part; for a massive vector, also
    the field strength's)."""
    n = slot.n_derivatives
    derivatives = vector.power(n, Statistics.BOSON)
    lorentz = slot.lorentz

    if lorentz.is_gauge_field:
        if on_shell:
            raise ValueError("the on-shell relations are not defined for gauge fields A_mu")
        return vector.power(n + 1, Statistics.BOSON)

    if on_shell and lorentz.is_vector:
        # D^n V with D.V = 0 and D^2 V ~ m^2 V (of lower dimension): its
        # symmetric traceless part and D^(n-1) of its field strength
        out = IrrepCounter([Irrep(lorentz_algebra, Weight([n + 1, n + 1]))])
        if n:
            out += IrrepCounter([
                Irrep(lorentz_algebra, Weight([n + 1, n - 1])),
                Irrep(lorentz_algebra, Weight([n - 1, n + 1])),
            ])
        return out

    if lorentz.is_field_strength and not on_shell:
        # FL x Sym^n(vector) + the top irrep of FR x Sym^n(vector) (Bianchi)
        top = Irrep(lorentz_algebra, R_tensor.highest_weight + Weight([n, n]))
        return lorentz.counting_irreps[0] * derivatives + IrrepCounter([top])

    out = IrrepCounter()
    for irrep in lorentz.counting_irreps:
        if slot.is_conjugate:
            irrep = Irrep(lorentz_algebra, Weight(reversed(irrep.highest_weight)))
        if on_shell:
            out += IrrepCounter([
                Irrep(lorentz_algebra, irrep.highest_weight + Weight([n, n]))
            ])
        else:
            out += irrep * derivatives
    return out


def lorentz_singlets(slot_list, on_shell=False) -> int:
    r"""The number of independent Lorentz invariants of a slot list in 4D,
    its slots taken as distinguishable: the rank of its structures in 4D.
    `on_shell`: on the solutions of the free massless equations of motion
    (the invariants modulo those with $D^2 \phi$, $\not{D} \psi$,
    $D^\mu F_{\mu\nu}$, $D^2 V$ or $D \cdot V$)."""
    product = IrrepCounter([Irrep.singlet(lorentz_algebra)])
    for slot in slot_list:
        product = product * _slot_irreps(slot, on_shell)
    return sum(count for irrep, count in product.items() if irrep.is_singlet)


# 4D values of Lorentz structures


class Dirac:
    """The 4D tensors: metric, Levi-Civita, gamma matrices (Weyl basis),
    projectors and C, all with Gaussian-integer entries. `transform` is
    applied to those that `evaluate` uses (the metric, the Levi-Civita
    tensor and the matrices of the bilinears); `bound` gives the bounds of
    `exact_values`."""

    def __init__(self, epsilon_0123=1, transform=None):
        np = _numpy()
        self.np = np
        self.transform = transform or (lambda tensor: tensor)
        sigma = [
            np.eye(2),
            np.array([[0, 1], [1, 0]]),
            np.array([[0, -1j], [1j, 0]]),
            np.array([[1, 0], [0, -1]]),
        ]
        zero = np.zeros((2, 2))
        bar = [sigma[0]] + [-s for s in sigma[1:]]
        # gamma^mu, upper index
        self.gamma = np.array(
            [np.block([[zero, s], [b, zero]]) for s, b in zip(sigma, bar)], dtype=complex
        )
        gamma5 = 1j * self.gamma[0] @ self.gamma[1] @ self.gamma[2] @ self.gamma[3]
        identity = np.eye(4, dtype=complex)
        self.projectors = {
            Chirality.L: (identity - gamma5) / 2,
            Chirality.R: (identity + gamma5) / 2,
            Chirality.DIRAC: identity,
        }
        # C gamma^mu C^-1 = -gamma^mu^T, C^T = -C (eta = epsilon = -1)
        self.c_matrix = 1j * self.gamma[2] @ self.gamma[0]
        self.metric = self.transform(np.diag([1, -1, -1, -1]).astype(complex))
        epsilon = np.zeros((4,) * 4, dtype=complex)
        for permutation in itertools.permutations(range(4)):
            epsilon[permutation] = epsilon_0123 * _sign(permutation)
        self.epsilon = self.transform(epsilon)
        self._gammas = {}
        self._matrices = {}

    def antisymmetrized_gamma(self, rank):
        """gamma^[mu_1 ... mu_rank], shape (4,) * rank + (4, 4)."""
        if rank not in self._gammas:
            np = self.np
            out = np.zeros((4,) * rank + (4, 4), dtype=complex)
            for indices in itertools.permutations(range(4), rank) if rank <= 4 else ():
                product = np.eye(4, dtype=complex)
                for mu in indices:
                    product = product @ self.gamma[mu]
                # distinct anticommuting gammas: already antisymmetric
                out[indices] = product
            self._gammas[rank] = out
        return self._gammas[rank]

    def bilinear_matrix(self, bilinear):
        """The matrix between the two spinors of a bilinear, with the
        gamma indices first (transformed)."""
        key = (bilinear.rank, bilinear.kind, bilinear.projector, bilinear.other_projector)
        if key not in self._matrices:
            np = self.np
            gamma = self.antisymmetrized_gamma(bilinear.rank)
            projector = self.projectors[bilinear.projector]
            if bilinear.other_projector is not None:  # P_Y next to the other field
                other = self.projectors[bilinear.other_projector]
                if bilinear.kind == PairingKind.CBAR:
                    gamma = np.einsum("...ab,bc->...ac", gamma, other)
                else:
                    gamma = np.einsum("ab,...bc->...ac", other, gamma)
            if bilinear.kind == PairingKind.BAR:
                matrix = np.einsum("...ab,bc->...ac", gamma, projector)
            elif bilinear.kind == PairingKind.C:
                matrix = np.einsum("ab,...bc,cd->...ad", self.c_matrix, gamma, projector)
            else:
                matrix = np.einsum("ab,...bc,cd->...ad", projector, gamma, self.c_matrix)
            self._matrices[key] = self.transform(matrix)
        return self._matrices[key]


def _sign(permutation):
    sign = 1
    for i, j in itertools.combinations(range(len(permutation)), 2):
        if permutation[i] > permutation[j]:
            sign = -sign
    return sign


def bound(tensor):
    """Entrywise |Re| + |Im|: the values of a contraction of these bound
    the real and imaginary parts of every partial sum of the original one."""
    np = _numpy()
    return (np.abs(tensor.real) + np.abs(tensor.imag)).astype(complex)


LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXY"
BATCH = "Z"

_PATHS = {}  # (expression, shapes) -> contraction path


def _einsum(expression, *tensors):
    """`numpy.einsum` with the greedy contraction path, found once for each
    expression and shapes (the structures of a slot list share a few)."""
    np = _numpy()
    key = (expression,) + tuple(tensor.shape for tensor in tensors)
    path = _PATHS.get(key)
    if path is None:
        if len(_PATHS) > 10000:
            _PATHS.clear()
        path = _PATHS[key] = np.einsum_path(expression, *tensors, optimize="greedy")[0]
    return np.einsum(expression, *tensors, optimize=path)


def symmetrized(tensor, axes):
    """The sum of `tensor` over the permutations of the given axes (n! of
    them: the samples use `symmetric_random`)."""
    np = _numpy()
    if len(axes) < 2:
        return tensor
    out = np.zeros_like(tensor)
    for permutation in itertools.permutations(axes):
        order = list(range(tensor.ndim))
        for source, target in zip(axes, permutation):
            order[source] = target
        out = out + np.transpose(tensor, order)
    return out


@functools.lru_cache(maxsize=16)
def _symmetric_components(rank):
    """The independent component of each of the 4^rank components of a
    symmetric tensor of rank `rank` in 4D: an integer array of shape
    (4,) * rank with the position of the multiset of its indices among the
    C(rank + 3, 3) of `itertools.combinations_with_replacement`."""
    np = _numpy()
    base = rank + 1
    # a multiset of indices in range(4) is given by how many of each it has
    codes = {}
    for multiset in itertools.combinations_with_replacement(range(4), rank):
        code = 0
        for index in range(4):
            code = code * base + multiset.count(index)
        codes[code] = len(codes)
    position = np.zeros(base ** 4, dtype=np.intp)
    position[list(codes)] = list(codes.values())
    grid = np.indices((4,) * rank, dtype=np.int8).reshape(rank, -1)
    code = np.zeros(grid.shape[1], dtype=np.intp)
    for index in range(4):
        code = code * base + (grid == index).sum(axis=0)
    return position[code].reshape((4,) * rank)


def symmetric_random(random, samples, rank, before=0, after=0):
    """Random tensors with axes: sample, `before` free indices, `rank`
    symmetric indices, `after` free indices; the components of the
    symmetric indices are independent random values, one for each
    multiset of them. `random(shape)` gives the random values."""
    np = _numpy()
    free = (4,) * before
    if rank == 0:
        return random((samples,) + free + (4,) * after)
    values = random((samples,) + free + (math.comb(rank + 3, 3),) + (4,) * after)
    return np.take(values, _symmetric_components(rank), axis=1 + before)


def slot_tensor(slot, random, samples, dirac):
    """Random values of a slot, with axes: sample, (vector or F indices,)
    derivative indices (, spinor). `random(shape)` gives the random
    components; those of the symmetric parts are independent
    (`symmetric_random`)."""
    np = dirac.np
    n = slot.n_derivatives
    lorentz = slot.lorentz

    if lorentz.is_field_strength:
        # D^n F from F = dA - dA: Bianchi identity built in.
        # source[sample, nu, mu1..mun, rho], symmetric in (nu, mu1..mun)
        source = symmetric_random(random, samples, n + 1, after=1)
        t = np.moveaxis(source, -1, 2)  # [sample, nu, rho, mu...]
        return t - np.swapaxes(t, 1, 2)

    if lorentz.is_gauge_field:
        # symmetrized covariant jets D_(mu1..mun A_nu)
        return symmetric_random(random, samples, n + 1)

    if lorentz.is_vector:
        # [sample, nu, mu1..mun], symmetric in the derivative indices only
        return symmetric_random(random, samples, n, before=1)

    if not lorentz.is_spinor:
        return symmetric_random(random, samples, n)

    spinor = symmetric_random(random, samples, n, after=1)
    if slot.is_conjugate:
        # row spinor psibar P_(opposite chirality)
        return spinor @ dirac.projectors[lorentz.chirality.opposite]
    return np.einsum("ij,...j->...i", dirac.projectors[lorentz.chirality], spinor)


def on_shell_slot_tensor(slot, random, samples, dirac):
    r"""Random values of a slot that solve the free massless equations of
    motion (axes as `slot_tensor`): plane waves of a null momentum
    $p = \lambda \tilde\lambda$, with $D \to p$, $\psi = \not{p} s$,
    $\bar\psi = s \not{p}$, $V = \varepsilon$ and
    $F = p \varepsilon - \varepsilon p$ ($p \cdot \varepsilon = 0$)."""
    np = dirac.np
    lorentz = slot.lorentz
    if lorentz.is_gauge_field:
        raise ValueError("the on-shell relations are not defined for gauge fields A_mu")
    spinor = random((samples, 2))
    other = random((samples, 2))
    m = np.einsum("sa,sb->sab", spinor, other)
    # 2 p_mu from p_mu sigma^mu = lambda lambda~: null
    p = np.stack([
        m[:, 0, 0] + m[:, 1, 1],
        m[:, 0, 1] + m[:, 1, 0],
        1j * (m[:, 0, 1] - m[:, 1, 0]),
        m[:, 0, 0] - m[:, 1, 1],
    ], axis=1)
    tensor = np.ones(samples, dtype=complex)
    for _ in range(slot.n_derivatives):
        tensor = np.einsum("s...,sm->s...m", tensor, p)

    def dot(a, b):
        return np.einsum("mn,sm,sn->s", dirac.metric, a, b)

    if lorentz.is_field_strength or lorentz.is_vector:
        r, t = random((samples, 4)), random((samples, 4))
        polarization = dot(p, r)[:, None] * t - dot(p, t)[:, None] * r
        if lorentz.is_vector:
            return np.einsum("sn,s...->sn...", polarization, tensor)
        f = np.einsum("sn,sr->snr", p, polarization)
        return np.einsum("snr,s...->snr...", f - np.swapaxes(f, 1, 2), tensor)

    if not lorentz.is_spinor:
        return tensor

    slash = np.einsum("mn,mab,sn->sab", dirac.metric, dirac.gamma, p)
    s = random((samples, 4))
    if slot.is_conjugate:
        # row spinor psibar P_(opposite chirality), psibar pslash = 0
        u = np.einsum("sa,sab->sb", s, slash) @ dirac.projectors[lorentz.chirality.opposite]
    else:
        u = np.einsum("ab,sbc,sc->sa", dirac.projectors[lorentz.chirality], slash, s)
    return np.einsum("s...,sa->s...a", tensor, u)


def _bilinear_tensor(bilinear, slot_tensors, slot_list, dirac):
    """Bilinear with axes: sample, gamma indices, left and right derivatives."""
    left = slot_tensors[bilinear.left]
    right = slot_tensors[bilinear.right]
    k = bilinear.rank
    matrix = dirac.bilinear_matrix(bilinear)
    nl = slot_list[bilinear.left].n_derivatives
    nr = slot_list[bilinear.right].n_derivatives
    letters = iter(LETTERS)
    g = "".join(next(letters) for _ in range(k))
    dl = "".join(next(letters) for _ in range(nl))
    dr = "".join(next(letters) for _ in range(nr))
    s0, s1 = next(letters), next(letters)
    expression = f"{BATCH}{dl}{s0},{g}{s0}{s1},{BATCH}{dr}{s1}->{BATCH}{g}{dl}{dr}"
    return _einsum(expression, left, matrix, right)


def grassmann_sign(structure):
    """Sign bringing the fermions, in the order the structure is written,
    to the order of their positions."""
    written = [
        position
        for bilinear in structure.bilinears
        for position in (bilinear.left, bilinear.right)
    ]
    return _sign(sorted(range(len(written)), key=written.__getitem__))


def evaluate(structure, slot_tensors, dirac, cache=None):
    """Values of a Lorentz structure for given (batched) slot tensors.
    `cache`: a dict for the bilinears, to share between the structures of
    the same tensors.

    Fermion fields are anticommuting: the value is that of the multilinear
    form with the fermions ordered by position."""
    cache = {} if cache is None else cache
    slot_list = structure.slot_list
    operands = []  # (tensor, batched, [(group key, index in group)])

    in_bilinear = set()
    for number, bilinear in enumerate(structure.bilinears):
        in_bilinear.update((bilinear.left, bilinear.right))
        axes = [(bilinear_key(number), a) for a in range(bilinear.rank)]
        for position in (bilinear.left, bilinear.right):
            n = slot_list[position].n_derivatives
            axes += [(derivatives_key(position), a) for a in range(n)]
        if bilinear not in cache:
            cache[bilinear] = _bilinear_tensor(bilinear, slot_tensors, slot_list, dirac)
        operands.append((cache[bilinear], True, axes))

    for slot in slot_list:
        if slot.position in in_bilinear:
            continue
        field_axes, derivative_axes = slot_axes(slot)
        operands.append((slot_tensors[slot.position], True, field_axes + derivative_axes))

    if structure.n_epsilons:
        operands.append((dirac.epsilon, False, [(EPSILON_KEY, a) for a in range(4)]))

    letters = iter(LETTERS)
    letter_of = {}
    tensors, subscripts = [], []
    for first, second in structure.matching():
        a, b = next(letters), next(letters)
        letter_of[(structure.groups[first[0]].key, first[1])] = a
        letter_of[(structure.groups[second[0]].key, second[1])] = b
        tensors.append(dirac.metric)
        subscripts.append(a + b)

    for tensor, batched, axes in operands:
        tensors.append(tensor)
        subscripts.append(BATCH * batched + "".join(letter_of[axis] for axis in axes))

    expression = ",".join(subscripts) + "->" + BATCH
    value = _einsum(expression, *tensors)
    return grassmann_sign(structure) * value


_EXACT = 2 ** 52  # integers below this are exact in float64


def exact_values(structures, slot_list, samples, seed, epsilon_0123=1, on_shell=False):
    """(real parts, imaginary parts): int64 arrays [sample, structure] of
    the exact values of the structures on random Gaussian-integer field
    values (`on_shell`: solutions of the free equations of motion,
    `on_shell_slot_tensor`). The values are computed in floating point and are exact: the
    same contractions with |Re| + |Im| of every tensor, its largest over the
    samples, bound all partial sums below 2^52."""
    np = _numpy()
    exact = Dirac(epsilon_0123)
    bounds = Dirac(epsilon_0123, transform=bound)
    size = 8
    while True:
        rng = np.random.default_rng(seed)

        def random(shape):
            return (
                rng.integers(-size, size + 1, shape) + 1j * rng.integers(-size, size + 1, shape)
            ).astype(complex)

        sampler = on_shell_slot_tensor if on_shell else slot_tensor
        tensors = {
            slot.position: sampler(slot, random, samples, exact) for slot in slot_list
        }
        # one sample that bounds them all
        bounded = {
            position: np.max(bound(tensor).real, axis=0, keepdims=True).astype(complex)
            for position, tensor in tensors.items()
        }
        largest = 0
        cache = {}
        for structure in structures:
            values = evaluate(structure, bounded, bounds, cache)
            largest = max(largest, float(np.max(np.abs(values))))
        if largest < _EXACT:
            break
        if size == 1:
            raise ValueError("the 4D values of {} are too large".format(slot_list))
        size = max(1, size // 4)
    cache = {}
    values = np.array([evaluate(structure, tensors, exact, cache) for structure in structures]).T
    real = np.rint(values.real)
    imaginary = np.rint(values.imag)
    assert np.array_equal(real, values.real) and np.array_equal(imaginary, values.imag)
    return real.astype(np.int64), imaginary.astype(np.int64)


# Exact linear algebra: modular reduction and rational reconstruction


@functools.lru_cache(maxsize=None)
def _primes(count):
    """`count` primes p = 1 mod 4 below 2^31, with a square root of -1."""
    out = []
    p = 2 ** 31
    while len(out) < count:
        p = sp.prevprime(p)
        if p % 4 == 1:
            out.append((p, int(sp.sqrt_mod(-1, p))))
    return tuple(out)


def rref_mod(matrix, p):
    """(reduced row echelon form, pivot columns) of an int64 matrix
    modulo the prime p < 2^31."""
    np = _numpy()
    a = matrix % p
    rows, columns = a.shape
    pivots = []
    r = 0
    for c in range(columns):
        if r == rows:
            break
        nonzero = np.nonzero(a[r:, c])[0]
        if not len(nonzero):
            continue
        k = r + nonzero[0]
        if k != r:
            a[[r, k]] = a[[k, r]]
        a[r] = a[r] * pow(int(a[r, c]), p - 2, p) % p
        column = a[:, c].copy()
        column[r] = 0
        others = np.nonzero(column)[0]
        if len(others):
            a[others] = (a[others] - column[others, None] * a[r] % p) % p
        pivots.append(c)
        r += 1
    return a[:r], pivots


def _rational(value, modulus):
    """The fraction n/d = value mod `modulus` with |n|, d <= sqrt(modulus /
    2), or None."""
    bound_ = math.isqrt(modulus // 2)
    r0, r1 = modulus, value % modulus
    s0, s1 = 0, 1
    while r1 > bound_:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound_ or math.gcd(r1, abs(s1)) != 1:
        return None
    if s1 < 0:
        r1, s1 = -r1, -s1
    return sp.QQ(r1, s1)


def _relations(real, imaginary, pivots, entries, modulus):
    """[(free column, {pivot column: QQ_I})], with each free column equal
    to the combination of the pivot columns, from the entries of the
    reduced row echelon form modulo `modulus` ({(row, column): (a, b)},
    a + b i the Gaussian rational); None if a value is not reconstructed or
    a relation does not hold exactly on the samples."""
    np = _numpy()
    QQ_I = sp.QQ_I
    free = [c for c in range(real.shape[1]) if c not in set(pivots)]
    by_column = {c: {} for c in free}
    for (row, column), (a, b) in entries.items():
        x, y = _rational(a, modulus), _rational(b, modulus)
        if x is None or y is None:
            return None
        by_column[column][pivots[row]] = QQ_I(x, y)
    out = []
    for column in free:
        combination = by_column[column]
        # check: the free column minus the combination is zero, exactly
        denominator = 1
        for value in combination.values():
            denominator = math.lcm(denominator, value.x.denominator, value.y.denominator)
        re = real[:, column].astype(object) * denominator
        im = imaginary[:, column].astype(object) * denominator
        for pivot, value in combination.items():
            x = int(value.x * denominator)
            y = int(value.y * denominator)
            pr = real[:, pivot].astype(object)
            pi = imaginary[:, pivot].astype(object)
            re = re - (x * pr - y * pi)
            im = im - (x * pi + y * pr)
        if np.any(re != 0) or np.any(im != 0):
            return None
        out.append((column, combination))
    return out


def exact_kernel(real, imaginary, max_primes=8):
    """(rank, relations) of the columns of the Gaussian-integer matrix
    real + i imaginary: relations [(free column, {pivot column: QQ_I})],
    each column that is not a pivot (a column independent of the earlier
    ones) as a combination of the pivots."""
    np = _numpy()
    reference = None
    residues = {}  # (row, column) -> (a, b) modulo `modulus`
    modulus = 1
    for p, root in _primes(max_primes):
        first, pivots = rref_mod(_embedded(real, imaginary, p, root), p)
        second, other = rref_mod(_embedded(real, imaginary, p, p - root), p)
        if pivots != other:
            continue  # a bad prime for one of the two embeddings
        if reference is None or len(pivots) > len(reference) or (
            len(pivots) == len(reference) and pivots < reference
        ):
            # the first prime, or a better one (a prime can only lose rank
            # or move pivots later)
            reference, residues, modulus = pivots, {}, 1
        elif pivots != reference:
            continue
        free = [c for c in range(real.shape[1]) if c not in set(pivots)]
        if not free:
            return len(pivots), []
        half = pow(2, p - 2, p)
        inverse = pow(2 * root, p - 2, p)
        a = (first[:, free] + second[:, free]) % p * half % p
        b = (first[:, free] - second[:, free]) % p * inverse % p
        rows, columns = np.nonzero((a != 0) | (b != 0))
        keys = set(residues) | {(int(r), free[int(c)]) for r, c in zip(rows, columns)}
        position = {c: n for n, c in enumerate(free)}
        updated = {}
        for row, column in keys:
            new = (int(a[row, position[column]]), int(b[row, position[column]]))
            old = residues.get((row, column), (0, 0))
            updated[(row, column)] = tuple(
                _crt(x, modulus, y, p) for x, y in zip(old, new)
            )
        residues, modulus = updated, modulus * p
        relations = _relations(real, imaginary, reference, residues, modulus)
        if relations is not None:
            return len(reference), relations
    raise ArithmeticError("the 4D relations were not reconstructed")


def _embedded(real, imaginary, p, root):
    """real + i imaginary modulo p, with i = root."""
    return (real % p + root * (imaginary % p)) % p


def _crt(x, m, y, p):
    """z mod m p with z = x mod m and z = y mod p."""
    return (x + m * ((y - x) * pow(m, -1, p) % p)) % (m * p)


def slot_list_relations(structures, slot_list, epsilon_0123=1, seed=0, attempts=4,
                        on_shell=False) -> list[tuple[int, dict[int, GaussianRational]]]:
    """The exact 4D relations among the structures of a slot list:
    [(index, {earlier index: QQ_I})], each structure that depends on the
    earlier ones as their combination; certified (see the module
    docstring). `on_shell`: the relations on the solutions of the free
    equations of motion, up to structures that vanish on them."""
    expected = lorentz_singlets(slot_list, on_shell)
    if not structures:
        if expected:
            raise _not_spanned(slot_list, 0, expected)
        return []
    rank = 0
    for attempt in range(attempts):
        # the rank is at most `expected`: a few samples more than that
        samples = min(len(structures), expected) + 8 * (attempt + 1)
        real, imaginary = exact_values(
            structures, slot_list, samples, (seed, attempt), epsilon_0123, on_shell
        )
        p, root = _primes(1)[0]
        _, pivots = rref_mod(_embedded(real, imaginary, p, root), p)
        rank = len(pivots)
        if rank > expected:
            raise AssertionError(
                "the 4D rank of {} is {}, more than its {} singlets".format(
                    slot_list, rank, expected
                )
            )
        if rank == expected:
            rank, relations = exact_kernel(real, imaginary)
            if rank == expected:
                return relations
    raise _not_spanned(slot_list, rank, expected)


def _not_spanned(slot_list, rank, expected):
    return ValueError(
        "the structures of {} span {} of its {} independent operators in 4D: "
        "the 4D relations need structures that span them (an epsilon_policy "
        "other than NEVER, gamma ranks up to 4)".format(slot_list, rank, expected)
    )


# The relations of a class


def _blocks(reduction):
    """[(start, slot list, structures)] of all the derivative distributions
    of a `ContentReduction`, also those without structures (theirs are
    contiguous in its basis, in the order of its slot lists)."""
    out = []
    start = 0
    basis = reduction.basis
    for distribution, slot_list in reduction.slot_lists.items():
        end = start
        while end < len(basis) and basis[end][0] == distribution:
            end += 1
        out.append((start, slot_list, [structure for _, structure in basis[start:end]]))
        start = end
    assert start == len(basis), "the basis is not in the order of the slot lists"
    return out


def structure_relations(reduction, epsilon_0123=1, on_shell=False) -> list[dict]:
    """The exact 4D relations of the Lorentz structures of a
    `ContentReduction`, [{basis index: value}], certified slot list by slot
    list: the structures of each must span its 4D operators (also when it
    has none), or this raises ValueError. `on_shell`: on the solutions of
    the free equations of motion."""
    one = sp.QQ_I.one
    out = []
    for start, slot_list, structures in _blocks(reduction):
        for index, combination in slot_list_relations(
            structures, slot_list, epsilon_0123, on_shell=on_shell
        ):
            relation = {start + index: one}
            for other, value in combination.items():
                relation[start + other] = -value
            out.append(relation)
    return out


class Tracked:
    """The span of vectors labelled by tags, in reduced row echelon form,
    with the combination of the tags that each row is."""

    def __init__(self, domain):
        self.domain = domain
        self.rows = {}  # pivot -> (vector, {tag: coefficient})
        self.tags = 0

    def __len__(self):
        return self.tags

    def reduce(self, vector):
        """(rest, combination): vector = rest + sum of combination[tag]
        times the vector of tag, with rest zero at the pivots."""
        rest = dict(vector)
        combination = {}
        zero = self.domain.zero
        for pivot in [index for index in vector if index in self.rows]:
            factor = rest.get(pivot)
            if not factor:
                continue
            row, row_combination = self.rows[pivot]
            _axpy(rest, row, -factor, zero)
            _axpy(combination, row_combination, factor, zero)
        return rest, combination

    def add(self, rest, combination, tag):
        """Add the vector of `tag`, reduced to (rest, combination), rest
        not zero."""
        zero = self.domain.zero
        pivot = min(rest)
        inverse = self.domain.one / rest[pivot]
        row = {index: value * inverse for index, value in rest.items()}
        row_combination = {tag: inverse}
        _axpy(row_combination, combination, -inverse, zero)
        for other, other_combination in self.rows.values():
            factor = other.get(pivot)
            if factor:
                _axpy(other, row, -factor, zero)
                _axpy(other_combination, row_combination, -factor, zero)
        self.rows[pivot] = (row, row_combination)
        self.tags += 1


def _axpy(target, vector, factor, zero):
    """target += factor * vector (sparse)."""
    for index, value in vector.items():
        new = target.get(index, zero) + factor * value
        if new:
            target[index] = new
        else:
            target.pop(index, None)


class Written:
    """An operator as it is written in a document: `terms` [(sympy factor,
    (Lorentz basis index, gauge index))], kept in the flavor shapes
    `shapes`; for a 'pair' operator of a self-conjugate class, also the
    terms of its conjugate (`conjugate`)."""

    def __init__(self, terms, shapes, conjugate=None):
        self.terms = list(terms)
        self.shapes = tuple(shapes)
        self.conjugate = conjugate


class Choice:
    """The 4D status of a written operator: `kept`, the shapes in which it
    is independent of the operators before it (and their conjugates);
    `relations`, {shapes: {(operator number, conjugate): sympy factor}} in
    the other shapes, the operator as a combination of earlier ones (empty:
    it vanishes in 4D); `conjugate_relations`, the same for the conjugate
    of a 'pair' operator, by the shapes of the conjugate, when it is not
    independent."""

    def __init__(self, kept, relations, conjugate_relations):
        self.kept = kept
        self.relations = relations
        self.conjugate_relations = conjugate_relations

    @property
    def independent(self) -> bool:
        """Whether the operator (and its conjugate) has no 4D relation."""
        return not self.relations and not self.conjugate_relations


class ClassRelations:
    """The 4D relations of a class: those of its Lorentz structures
    (`relations`, {structure index: exact value} with the indices of the
    basis of the `ContentReduction`), and the class modulo them and the
    total derivatives (`reduction`). `on_shell`: the relations on the
    solutions of the free equations of motion, which also remove the
    operators that vanish on them."""

    def __init__(self, reduction, epsilon_0123=1, on_shell=False):
        from basisgen.explicit import Scheme

        if reduction.scheme != Scheme.NDR_4D:
            raise ValueError("the 4D relations are for bases in NDR with the 4D signs of C")
        self.original = reduction
        self.on_shell = on_shell
        self.relations = structure_relations(reduction, epsilon_0123, on_shell)
        self.reduction = reduction.with_relations(self.relations, [sp.I])
        self._sectors = {}

    def sectors(self, number_of_flavors=None) -> list[FlavorSector]:
        """The `FlavorSector`s of the class in 4D."""
        if number_of_flavors not in self._sectors:
            self._sectors[number_of_flavors] = self.reduction.sectors(number_of_flavors)
        return self._sectors[number_of_flavors]

    def n_flavor_components(self, number_of_flavors=None) -> int:
        """Number of independent flavor components of the class in 4D."""
        return sum(
            sector.multiplicity * sector.n_flavor_components
            for sector in self.sectors(number_of_flavors)
        )

    def count_parameters(self, number_of_flavors=None) -> int:
        """@private The old name of `n_flavor_components`."""
        return self.n_flavor_components(number_of_flavors)

    def _partner(self, shapes):
        """The shapes of the conjugates of the operators of `shapes` (a
        self-conjugate class)."""
        from basisgen.hermiticity import position_map

        sigma = position_map(self.reduction.fields)
        groups = [tuple(group) for group in self.reduction.groups]
        index_of = {group: n for n, group in enumerate(groups)}
        out = list(shapes)
        for n, group in enumerate(groups):
            out[index_of[tuple(sorted(sigma[p] for p in group))]] = shapes[n]
        return tuple(out)

    def choose(self, written, number_of_flavors=None) -> list[Choice]:
        """[Choice] of the `Written` operators of the class, in their
        order: each is kept in the shapes where it is independent, in 4D,
        of the operators kept before it (with their conjugates)."""
        from basisgen.coefficients import number_field, simplified

        sectors = self.sectors(number_of_flavors)
        values = {sp.I}
        for operator in written:
            values.update(factor for factor, _ in operator.terms)
            values.update(factor for factor, _ in operator.conjugate or ())
        if sectors:
            space = self.reduction.structure_space(
                sectors, sorted(values, key=sp.default_sort_key), number_of_flavors
            )
            domain = space.domain
        else:
            space = None
            domain = number_field(list(values) + [1])
        present = {sector.shapes for sector in sectors}
        n_gauge = len(self.reduction.gauge)

        def vector(terms):
            out = {}
            for factor, (a, b) in terms:
                column = a * n_gauge + b
                out[column] = out.get(column, domain.zero) + domain.from_sympy(sp.sympify(factor))
            return {column: value for column, value in out.items() if value}

        def residual(shapes, vector):
            return space.residual(shapes, vector) if shapes in present else {}

        def exact(combination):
            out = {}
            for tag, value in sorted(combination.items()):
                value = simplified(domain.to_sympy(value))
                if value != 0:
                    out[tag] = value
            return out

        spans = {}
        out = []
        for number, operator in enumerate(written):
            v = vector(operator.terms)
            kept, relations, conjugate_relations = [], {}, {}
            for shapes in operator.shapes:
                span = spans.setdefault(shapes, Tracked(domain))
                rest, combination = span.reduce(residual(shapes, v))
                if rest:
                    span.add(rest, combination, (number, False))
                    kept.append(shapes)
                else:
                    relations[shapes] = exact(combination)
            if operator.conjugate is not None:
                w = vector(operator.conjugate)
                for shapes in kept:
                    image = self._partner(shapes)
                    span = spans.setdefault(image, Tracked(domain))
                    rest, combination = span.reduce(residual(image, w))
                    if rest:
                        span.add(rest, combination, (number, True))
                    else:
                        conjugate_relations[image] = exact(combination)
            out.append(Choice(kept, relations, conjugate_relations))
        for sector in sectors:
            found = len(spans.get(sector.shapes, ()))
            if found != sector.multiplicity:
                raise AssertionError(
                    "the operators span {} of the {} operators of the shapes {} in 4D".format(
                        found, sector.multiplicity, sector.shapes
                    )
                )
        return out


def written_operators(invariants):
    """[Written] of the invariants of a class (`invariants.Invariant`, also
    those of the hermiticity analysis)."""
    return [
        Written(
            invariant.terms(),
            invariant.shapes,
            invariant.conjugate if invariant.kind == "pair" else None,
        )
        for invariant in invariants
    ]


class FourDimensionalBasis:
    r"""A Green's basis in 4D, made by `basisgen.EFT.green_basis_4D` or,
    with `on_shell`, by `basisgen.EFT.on_shell_basis` (or by
    `basisgen.explicit_basis.ExplicitBasis.in_4D` from the basis in $d$ dimensions): its 4D
    relations and, with `on_shell`, an on-shell basis.

    Printed, it shows the operators of the Green's basis in $d$ dimensions,
    named, and under each one that is not in the 4D (or on-shell) basis,
    its expression in terms of those that are.

    The counts and `choices` are those of the 4D basis or, with `on_shell`,
    of the on-shell basis: the operators of the Green's basis, in their
    order, that are independent in 4D modulo total derivatives and the
    operators that vanish by the free equations of motion ($D^2 \phi$,
    $\not{D} \psi$, $D^\mu F_{\mu\nu}$, ...), each kept if it is
    independent of those kept before (see the module docstring). The
    documents have the 4D relations and, with `on_shell`, the on-shell
    relations: each operator outside the on-shell basis as a combination
    of the operators before it, modulo operators proportional to the free
    equations of motion.

    `classes`: {(field content, number of derivatives): ClassRelations} in
    4D; `on_shell_classes`: the same on shell (None without `on_shell`).
    On shell, `classes` are computed when first used (by the documents).
    """

    def __init__(self, basis, epsilon_0123=1, on_shell=False):
        from basisgen.explicit import Scheme
        from basisgen.explicit_basis import ContentOperators

        if epsilon_0123 not in (1, -1):
            raise ValueError("epsilon_0123 must be 1 or -1")
        options = basis.options or {}
        if options.get("scheme", Scheme.NDR_4D) != Scheme.NDR_4D:
            raise ValueError("the 4D relations are for bases in NDR with the 4D signs of C")
        for items in basis.values():
            if len(items) != 1 or not isinstance(items[0], ContentOperators) \
                    or not items[0].reduction.reduce_statistics:
                raise ValueError(
                    "the 4D relations need a basis modulo IBP with statistics imposed "
                    "(a Green's basis)"
                )
        self.basis = basis
        self.epsilon_0123 = epsilon_0123
        self.on_shell = bool(on_shell)
        self._classes = {}
        self._choices = None
        self._relations(self.on_shell)
        # the classes without operators in d dimensions have none in 4D
        # (the structures of their slot lists span the 4D operators)
        for reduction in (basis.empty or {}).values():
            structure_relations(reduction, epsilon_0123, self.on_shell)

    def _relations(self, on_shell):
        if on_shell not in self._classes:
            self._classes[on_shell] = {
                key: ClassRelations(items[0].reduction, self.epsilon_0123, on_shell=on_shell)
                for key, items in self.basis.items()
            }
        return self._classes[on_shell]

    @property
    def classes(self) -> dict[tuple[FieldContent, int], ClassRelations]:
        """{(field content, number of derivatives): ClassRelations} in 4D."""
        return self._relations(False)

    @property
    def on_shell_classes(self) -> dict[tuple[FieldContent, int], ClassRelations] | None:
        """{(field content, number of derivatives): ClassRelations} on
        shell, or None without `on_shell`."""
        return self._relations(True) if self.on_shell else None

    @property
    def _counted(self):
        return self._relations(self.on_shell)

    def choices(self) -> dict[tuple[FieldContent, int], list[Choice]]:
        """{class key: [Choice]} of the operators of the basis (without the
        hermiticity analysis), in their order. On shell, the relations hold
        up to operators that vanish by the equations of motion."""
        if self._choices is None:
            self._choices = {
                key: self._counted[key].choose(written_operators(items[0].invariants))
                for key, items in self.basis.items()
            }
        return self._choices

    def count(self, flavors=False, by_class=False):
        """The number of operators of the 4D (or on-shell) basis: those of
        the Green's basis that stay in it, in at least one of their flavor
        shapes. An operator and its hermitian conjugate count as two.
        `flavors`: the number of independent flavor components of the
        operators in 4D (or on shell) instead, which is the number of real
        parameters. `by_class`: the numbers of each class,
        {(field content, number of derivatives): number}, for the classes
        with operators in 4D (or on shell), as `basisgen.EFT.invariants`
        gives them. As `basisgen.explicit_basis.ExplicitBasis.count`."""
        if flavors:
            counts = {
                key: relations.n_flavor_components()
                for key, relations in self._counted.items()
            }
        else:
            counts = {
                key: sum(1 for choice in choices if choice.kept)
                for key, choices in self.choices().items()
            }
        # the classes whose operators are all evanescent (or removed on shell)
        counts = {key: count for key, count in counts.items() if count}
        return counts if by_class else sum(counts.values())

    def count_parameters(self) -> int:
        """@private The old name of `count(flavors=True)`."""
        return self.count(flavors=True)

    def counts(self) -> dict[tuple[FieldContent, int], int]:
        """@private The old name of `count(by_class=True)`."""
        return self.count(by_class=True)

    def parameter_counts(self) -> dict[tuple[FieldContent, int], int]:
        """@private The old name of `count(flavors=True, by_class=True)`."""
        return self.count(flavors=True, by_class=True)

    def to_document(self, hermiticity=None, **kwargs) -> Document:
        """The document of the Green's basis (`basisgen.explicit_basis.ExplicitBasis.to_document`),
        with the 4D relations of each operator in its annotations and, on
        shell, its on-shell relations."""
        from basisgen.serialization import Document, to_document

        return Document(to_document(
            self.basis, four_dimensional=self, hermiticity=hermiticity, **kwargs
        ))

    def save(self, path, hermiticity=None, indent=None) -> None:
        """Write the operator document of the basis (`to_document`) to a
        JSON file, which `basisgen.Document.load` reads."""
        from basisgen.serialization import Document

        Document(self.to_document(hermiticity=hermiticity)).save(path, indent)

    def to_text(self, hermiticity=None) -> str:
        """The operators of each class with their 4D relations (and, on
        shell, the on-shell relations that are not 4D relations).
        `hermiticity`: see `basisgen.explicit_basis.ExplicitBasis.to_text`."""
        from basisgen.serialization import Document

        return Document(self.to_document(hermiticity=hermiticity)).to_text()

    def to_latex(self, hermiticity=None) -> str:
        """As `to_text`, in LaTeX."""
        from basisgen.serialization import Document

        return Document(self.to_document(hermiticity=hermiticity)).to_latex()

    def __str__(self):
        return self.to_text()

    def __repr__(self):
        counts = self.count(by_class=True)
        from basisgen.eft import _amount
        return "<FourDimensionalBasis{}: {}>".format(
            " (on shell)" if self.on_shell else "",
            _amount(sum(counts.values()), "operator", len(counts)),
        )


__all__ = [
    "FourDimensionalBasis", "ClassRelations", "Choice", "slot_list_relations", "structure_relations",
    "lorentz_singlets",
]
