"""Physical check of `basisgen.omega` (test-only, numpy): a concrete
spurion Omega(x) and background gauge fields, their covariant jets at
x = 0, and the spurion gauge fields A = (i/g) (D g) g^-1 computed from
them.

For the toy model of `test_counterterms` (SU(2) x U(1), a left-handed
doublet psi of hypercharge 1/2): Omega = exp(i q theta) U0 exp(i X^a
sigma^a/2), with X(0) = theta(0) = 0 and a constant unitary U0, and
polynomial backgrounds W^a_mu, B_mu. Functions are matrix-valued
polynomials in x^0..x^3 truncated beyond degree `ORDER`, so jets at 0 are
exact up to `ORDER` derivatives.
"""

import itertools
import math

import numpy as np

ORDER = 3
MONOMIALS = [
    powers for degree in range(ORDER + 1)
    for powers in itertools.product(range(degree + 1), repeat=4) if sum(powers) == degree
]
POSITION = {powers: n for n, powers in enumerate(MONOMIALS)}
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)


def _product_table():
    table = []
    for a, pa in enumerate(MONOMIALS):
        for b, pb in enumerate(MONOMIALS):
            powers = tuple(x + y for x, y in zip(pa, pb))
            if powers in POSITION:
                table.append((a, b, POSITION[powers]))
    return table


PRODUCTS = _product_table()


class Poly:
    """A matrix-valued polynomial: coefficients [monomial, ...matrix]."""

    def __init__(self, coefficients):
        self.c = np.asarray(coefficients, dtype=complex)

    @staticmethod
    def constant(matrix):
        c = np.zeros((len(MONOMIALS),) + np.shape(matrix), dtype=complex)
        c[0] = matrix
        return Poly(c)

    def __add__(self, other):
        return Poly(self.c + other.c)

    def __sub__(self, other):
        return Poly(self.c - other.c)

    def scale(self, number):
        return Poly(self.c * number)

    def __matmul__(self, other):
        """Product (matrix product of the values, or of scalars)."""
        shape = np.shape(self.c[0] @ other.c[0]) if self.c.ndim > 1 and other.c.ndim > 1 else None
        out = np.zeros((len(MONOMIALS),) + (shape if shape is not None else np.shape(self.c[0] * other.c[0])),
                       dtype=complex)
        for a, b, c in PRODUCTS:
            out[c] += self.c[a] @ other.c[b] if shape is not None else self.c[a] * other.c[b]
        return Poly(out)

    def times_scalar(self, scalar):
        """Product by a scalar polynomial."""
        out = np.zeros_like(self.c)
        for a, b, c in PRODUCTS:
            out[c] += scalar.c[a] * self.c[b]
        return Poly(out)

    def diff(self, mu):
        out = np.zeros_like(self.c)
        for n, powers in enumerate(MONOMIALS):
            if powers[mu]:
                lower = list(powers)
                lower[mu] -= 1
                out[POSITION[tuple(lower)]] += powers[mu] * self.c[n]
        return Poly(out)

    def dagger(self):
        return Poly(np.conj(np.swapaxes(self.c, -1, -2)))

    def at_zero(self):
        return self.c[0]


def random_scalar(rng, low, high):
    c = np.zeros(len(MONOMIALS), dtype=complex)
    for n, powers in enumerate(MONOMIALS):
        if low <= sum(powers) <= high:
            c[n] = rng.integers(-3, 4) / rng.integers(1, 4)
    return Poly(c)


def exponential(generator):
    """exp(generator) of a matrix polynomial vanishing at 0."""
    out = Poly.constant(np.eye(generator.c.shape[-1]) if generator.c.ndim > 1 else 1.0)
    power = out
    for k in range(1, ORDER + 1):
        power = power @ generator
        out = out + power.scale(1 / math.factorial(k))
    return out


class ToyConfiguration:
    def __init__(self, seed=0, g=0.6, gp=0.3, charge=0.5):
        rng = np.random.default_rng(seed)
        self.g, self.gp, self.q = g, gp, charge
        W = [[random_scalar(rng, 0, ORDER - 1) for _ in range(3)] for _ in range(4)]
        self.B = [random_scalar(rng, 0, ORDER - 1) for _ in range(4)]
        self.connection = [
            sum((Poly.constant(SIGMA[a] / 2).times_scalar(W[mu][a]) for a in range(1, 3)),
                Poly.constant(SIGMA[0] / 2).times_scalar(W[mu][0]))
            for mu in range(4)
        ]
        X = [random_scalar(rng, 1, ORDER) for _ in range(3)]
        theta = random_scalar(rng, 1, ORDER)
        generator = sum((Poly.constant(1j * SIGMA[a] / 2).times_scalar(X[a]) for a in range(1, 3)),
                        Poly.constant(1j * SIGMA[0] / 2).times_scalar(X[0]))
        H = np.array([[1, 0.5 - 1j / 3], [0.5 + 1j / 3, -0.4]])
        U0 = (np.eye(2) + 1j * H) @ np.linalg.inv(np.eye(2) - 1j * H)  # Cayley: unitary
        phase = exponential(Poly(theta.c * 1j * charge))
        self.omega = (Poly.constant(U0) @ exponential(generator)).times_scalar(phase)
        self._omega_cache = {(): self.omega}
        self._current_cache = {}

    def covariant(self, matrix, mu):
        """D_mu of a matrix in R (acting from the left)."""
        return (matrix.diff(mu) - (self.connection[mu] @ matrix).scale(1j * self.g)
                - matrix.times_scalar(self.B[mu]).scale(1j * self.gp * self.q))

    def adjoint_covariant(self, matrix, mu):
        """D_mu of an adjoint-valued matrix (the U(1) part commutes)."""
        A = self.connection[mu]
        return matrix.diff(mu) - ((A @ matrix) - (matrix @ A)).scale(1j * self.g)

    def _ordered_omega(self, mus):
        """D_mu_1 ... D_mu_n Omega (the last index acts first)."""
        if mus not in self._omega_cache:
            self._omega_cache[mus] = self.covariant(self._ordered_omega(mus[1:]), mus[0])
        return self._omega_cache[mus]

    def _ordered_current(self, mus):
        """D_mu_1 ... D_mu_n [(D_nu Omega) Omega^dagger], mus = (mu_1, ..., nu)."""
        if mus not in self._current_cache:
            if len(mus) == 1:
                value = self._ordered_omega(mus) @ self.omega.dagger()
            else:
                value = self.adjoint_covariant(self._ordered_current(mus[1:]), mus[0])
            self._current_cache[mus] = value
        return self._current_cache[mus]

    @staticmethod
    def _symmetrized(ordered, n, shape):
        out = np.zeros((4,) * n + shape, dtype=complex)
        for mus in itertools.product(range(4), repeat=n):
            out[mus] = sum(ordered(p) for p in itertools.permutations(mus)) / math.factorial(n)
        return out

    def omega_jets(self, n):
        """Symmetrized covariant jets D_(mu_1 ... mu_n) Omega at 0: array
        [mu_1..mu_n, gauge, global]."""
        return self._symmetrized(lambda mus: self._ordered_omega(mus).at_zero(), n, (2, 2))

    def gauge_field_jets(self, n):
        """(W_psi, B_psi) jets D_(mu_1 ... mu_n A_nu) at 0: arrays
        [mu_1..mu_n, nu, a] and [mu_1..mu_n, nu] of the spurion gauge
        fields (i/g) (D g) g^-1, as components: i/(g T(R)) tr(T^a M) and
        i/(g' q dim R) tr(M), T(R) = 1/2, dim R = 2."""
        M = self._symmetrized(lambda mus: self._ordered_current(mus).at_zero(), n + 1, (2, 2))
        W = np.einsum("aij,...ji->...a", SIGMA / 2, M) * 1j / (self.g / 2)
        B = np.einsum("...ii->...", M) * 1j / (self.gp * self.q * 2)
        return W, B
