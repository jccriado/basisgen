"""Numerical evaluation of Lorentz structures in d dimensions (test-only).

`test/lorentz4d.py` evaluates structures in d = 4. This module does the
same in any dimension: gamma matrices of size 2^(d/2) (d even) built by
tensor products, a chirality matrix that anticommutes with them (the
"gamma5" of NDR is a true matrix in even d), charge-conjugation matrices
for both signs eta, and random or momentum-space values of the fields.
It shares no code with `lorentz4d`: at d = 4 the two must agree.

The dimension-independence of BasisGen's rules is tested with it:
structures that are dropped must vanish in every d, relations (exchange
signs, Bianchi, total derivatives, hermitian conjugation) must hold in
every d, and what is 4D-redundant must become independent for d > 4.
"""

import functools
import itertools

import numpy as np

from basisgen.clifford import PairingKind
from basisgen.lorentz import Chirality
from basisgen.lorentz_structures import EPSILON_KEY, bilinear_key, derivatives_key, slot_axes

LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXY"
BATCH = "Z"

_SIGMA = [
    np.array([[1, 0], [0, 1]], dtype=complex),
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]


def permutation_sign(permutation):
    sign = 1
    for i, j in itertools.combinations(range(len(permutation)), 2):
        if permutation[i] > permutation[j]:
            sign = -sign
    return sign


def _gamma_matrices(d):
    """gamma^mu (upper index), {gamma^mu, gamma^nu} = 2 eta^{mu nu}, mostly
    minus metric, for even d."""
    if d % 2:
        raise ValueError("gamma matrices are built for even d only")
    gammas = [_SIGMA[1], 1j * _SIGMA[2]]  # d = 2: (gamma^0)^2 = 1, (gamma^1)^2 = -1
    while len(gammas) < d:
        size = gammas[0].shape[0]
        gammas = [np.kron(g, _SIGMA[3]) for g in gammas] + [
            np.kron(np.eye(size), 1j * _SIGMA[1]),
            np.kron(np.eye(size), 1j * _SIGMA[2]),
        ]
    return np.array(gammas)


def symmetrize(tensor, axes):
    if len(axes) < 2:
        return tensor
    out = np.zeros_like(tensor)
    permutations = list(itertools.permutations(axes))
    for permutation in permutations:
        order = list(range(tensor.ndim))
        for source, target in zip(axes, permutation):
            order[source] = target
        out = out + np.transpose(tensor, order)
    return out / len(permutations)


class Space:
    """d-dimensional Minkowski space with its Clifford algebra (even d;
    odd d for structures without fermions)."""

    def __init__(self, d):
        self.d = d
        self.metric = np.diag([1.0] + [-1.0] * (d - 1)).astype(complex)
        if d % 2:
            self.gamma = None
            return
        self.gamma = _gamma_matrices(d)
        self.size = self.gamma.shape[1]
        product = np.eye(self.size, dtype=complex)
        for gamma in self.gamma:
            product = product @ gamma
        square = (product @ product)[0, 0]
        # the chirality matrix: i gamma^0 gamma^1 gamma^2 gamma^3 for d = 4
        self.chirality = product / np.sqrt(square)
        if d == 4:
            self.chirality = 1j * product
        identity = np.eye(self.size, dtype=complex)
        self.projector = {
            Chirality.L: (identity - self.chirality) / 2,
            Chirality.R: (identity + self.chirality) / 2,
            Chirality.DIRAC: identity,
        }

    # Clifford algebra

    @functools.lru_cache(maxsize=None)
    def antisymmetrized_gamma(self, rank):
        """gamma^[mu_1 ... mu_rank], with shape (d,) * rank + (size, size)."""
        out = np.zeros((self.d,) * rank + (self.size, self.size), dtype=complex)
        for indices in itertools.permutations(range(self.d), rank):
            product = np.eye(self.size, dtype=complex)
            for mu in indices:
                product = product @ self.gamma[mu]
            out[indices] = product  # distinct gammas anticommute
        return out

    @functools.lru_cache(maxsize=None)
    def charge_conjugation(self, eta):
        """(C, epsilon) with C gamma^mu C^-1 = eta gamma^mu^T and
        C^T = epsilon C, C unitary."""
        size = self.size
        rows = []
        for gamma in self.gamma:
            # C gamma - eta gamma^T C = 0, on vec(C) (row-major)
            rows.append(np.kron(np.eye(size), gamma.T) - eta * np.kron(gamma.T, np.eye(size)))
        system = np.vstack(rows)
        values, vectors = np.linalg.eigh(system.conj().T @ system)
        null = [vectors[:, n] for n in range(len(values)) if values[n] < 1e-9 * values[-1]]
        if len(null) != 1:
            raise ValueError("no unique C for eta = %d in d = %d" % (eta, self.d))
        c = null[0].reshape(size, size)
        c = c / np.sqrt(abs(np.linalg.det(c)) ** (2 / size))
        pivot = np.unravel_index(np.argmax(np.abs(c)), c.shape)
        c = c * (abs(c[pivot]) / c[pivot])
        for gamma in self.gamma:
            assert np.allclose(c @ gamma, eta * gamma.T @ c)
        epsilon = 1 if np.allclose(c.T, c) else -1
        assert np.allclose(c.T, epsilon * c)
        # The phase of C: A^-1 C^dagger A^-T = eta epsilon C, with A the
        # matrix of the Dirac conjugate (psibar = psi^dagger A). This is
        # the convention of the hermitian conjugates of BasisGen: in 4D,
        # with C = i gamma^2 gamma^0, gamma^0 C^dagger gamma^0^T = C.
        a = self.dirac_conjugation
        inverse = np.linalg.inv(a)
        kappa = np.trace(inverse @ c.conj().T @ inverse.T @ np.linalg.inv(c)) / size
        assert np.isclose(abs(kappa), 1)
        c = c * np.sqrt(kappa * eta * epsilon + 0j)
        assert np.allclose(inverse @ c.conj().T @ inverse.T, eta * epsilon * c)
        return c, epsilon

    @property
    def dirac_conjugation(self):
        """A with A gamma^mu A^-1 = gamma^mu^dagger: gamma^0."""
        return self.gamma[0]

    def conjugate_tensor(self, slot, tensor):
        """The value of the conjugate field at a slot with value `tensor`:
        complex conjugation, with psibar = psi^dagger A for spinors."""
        if not slot.lorentz.is_spinor:
            return tensor.conj()
        a = self.dirac_conjugation
        if slot.is_conjugate:  # a row psibar -> the column psi
            return np.einsum("ab,...b->...a", np.linalg.inv(a).conj().T, tensor.conj())
        return tensor.conj() @ a

    def epsilon_sign(self, eta):
        return self.charge_conjugation(eta)[1]

    def levi_civita(self):
        if self.d != 4:
            raise ValueError("the Levi-Civita tensor of the structures has four indices")
        out = np.zeros((4,) * 4)
        for permutation in itertools.permutations(range(4)):
            out[permutation] = permutation_sign(permutation)
        return out

    # Field values

    def _random(self, shape, rng):
        return rng.normal(size=shape) + 1j * rng.normal(size=shape)

    def random_slot_tensor(self, slot, rng, samples, bianchi=True):
        """Random values of a slot, with axes: sample, (vector or F
        indices,) derivative indices (, spinor). With `bianchi`, D^n F is
        the curl of a symmetrized jet, so that D_[mu F_nu rho] = 0."""
        d, n = self.d, slot.n_derivatives
        lorentz = slot.lorentz
        derivative_axes = list(range(1, n + 1))

        if lorentz.is_field_strength:
            if bianchi:
                source = symmetrize(self._random((samples,) + (d,) * (n + 2), rng),
                                    list(range(1, n + 2)))
                t = np.moveaxis(source, -1, 2)  # [sample, nu, rho, mu...]
                return t - np.swapaxes(t, 1, 2)
            t = symmetrize(self._random((samples,) + (d,) * (n + 2), rng),
                           list(range(3, n + 3)))
            return t - np.swapaxes(t, 1, 2)

        if lorentz.is_gauge_field:
            return symmetrize(self._random((samples,) + (d,) * (n + 1), rng),
                              list(range(1, n + 2)))

        if lorentz.is_vector:
            return symmetrize(self._random((samples,) + (d,) * (n + 1), rng),
                              list(range(2, n + 2)))

        if not lorentz.is_spinor:
            return symmetrize(self._random((samples,) + (d,) * n, rng), derivative_axes)

        spinor = symmetrize(self._random((samples,) + (d,) * n + (self.size,), rng),
                            derivative_axes)
        if slot.is_conjugate:
            return spinor @ self.projector[lorentz.chirality.opposite]
        return np.einsum("ij,...j->...i", self.projector[lorentz.chirality], spinor)

    def random_tensors(self, slot_list, seed=0, samples=8, bianchi=True):
        rng = np.random.default_rng(seed)
        return {
            slot.position: self.random_slot_tensor(slot, rng, samples, bianchi)
            for slot in slot_list
        }

    def momentum_configuration(self, n_slots, seed=0, samples=8, conserve=True):
        return MomentumConfiguration(self, n_slots, seed, samples, conserve)

    # Evaluation

    def _bilinear_matrix(self, bilinear, eta):
        gamma = self.antisymmetrized_gamma(bilinear.rank)
        projector = self.projector[bilinear.projector]
        if getattr(bilinear, "other_projector", None) is not None:
            other = self.projector[bilinear.other_projector]
            gamma = gamma @ other if bilinear.kind == PairingKind.CBAR else other @ gamma
        if bilinear.kind == PairingKind.BAR:
            return gamma @ projector
        c, _ = self.charge_conjugation(eta)
        if bilinear.kind == PairingKind.C:
            return c @ gamma @ projector
        return projector @ gamma @ c

    def _bilinear_tensor(self, bilinear, slot_tensors, slot_list, eta):
        left, right = slot_tensors[bilinear.left], slot_tensors[bilinear.right]
        matrix = self._bilinear_matrix(bilinear, eta)
        nl = slot_list[bilinear.left].n_derivatives
        nr = slot_list[bilinear.right].n_derivatives
        letters = iter(LETTERS)
        g = "".join(next(letters) for _ in range(bilinear.rank))
        dl = "".join(next(letters) for _ in range(nl))
        dr = "".join(next(letters) for _ in range(nr))
        s0, s1 = next(letters), next(letters)
        expression = f"{BATCH}{dl}{s0},{g}{s0}{s1},{BATCH}{dr}{s1}->{BATCH}{g}{dl}{dr}"
        return np.einsum(expression, left, matrix, right)

    def evaluate(self, structure, slot_tensors, eta=-1, grassmann=True, free=None):
        """Values (one per sample) of a structure on (batched) slot tensors.
        With `grassmann`, fermions anticommute: the value is that of the
        multilinear form with the fermions ordered by position. For a
        structure with a free index, `free` is the vector (per sample) it
        is contracted with."""
        slot_list = structure.slot_list
        operands = []
        in_bilinear = set()
        for number, bilinear in enumerate(structure.bilinears):
            in_bilinear.update((bilinear.left, bilinear.right))
            axes = [(bilinear_key(number), a) for a in range(bilinear.rank)]
            for position in (bilinear.left, bilinear.right):
                n = slot_list[position].n_derivatives
                axes += [(derivatives_key(position), a) for a in range(n)]
            operands.append((self._bilinear_tensor(bilinear, slot_tensors, slot_list, eta), True, axes))

        for slot in slot_list:
            if slot.position in in_bilinear:
                continue
            field_axes, derivative_axes = slot_axes(slot)
            operands.append((slot_tensors[slot.position], True, field_axes + derivative_axes))

        if structure.n_epsilons:
            operands.append((self.levi_civita(), False, [(EPSILON_KEY, a) for a in range(4)]))
        if structure.has_free_index:
            if free is None:
                raise ValueError("a structure with a free index needs `free`")
            operands.append((free, True, [(("free",), 0)]))

        letters = iter(LETTERS)
        letter_of = {}
        tensors, subscripts = [], []
        for first, second in structure.matching():
            a, b = next(letters), next(letters)
            letter_of[(structure.groups[first[0]].key, first[1])] = a
            letter_of[(structure.groups[second[0]].key, second[1])] = b
            tensors.append(self.metric)
            subscripts.append(a + b)
        for tensor, batched, axes in operands:
            tensors.append(tensor)
            subscripts.append(BATCH * batched + "".join(letter_of[axis] for axis in axes))
        value = np.einsum(",".join(subscripts) + "->" + BATCH, *tensors, optimize="greedy")
        if grassmann:
            value = grassmann_sign(structure) * value
        return value

    def evaluation_matrix(self, structures, seed=0, extra_samples=8, eta=-1, bianchi=True):
        """Values of the structures (columns) on random slot tensors (rows)."""
        tensors = self.random_tensors(
            structures[0].slot_list, seed, len(structures) + extra_samples, bianchi
        )
        return np.array([self.evaluate(s, tensors, eta) for s in structures]).T

    def rank(self, structures, seed=0, eta=-1, bianchi=True):
        if not structures:
            return 0
        return numerical_rank(self.evaluation_matrix(structures, seed, eta=eta, bianchi=bianchi))


class MomentumConfiguration:
    """Plane waves, one per slot position: D^n X -> p^n X (the factors of i
    are dropped: every term of a homogeneous relation has the same power),
    F_mu nu = p_mu e_nu - p_nu e_mu (so the Bianchi identity holds), and
    random polarizations and spinors. With `conserve`, the momenta of each
    sample add up to zero, so total derivatives vanish. The same
    configuration gives the values of the slots of every distribution of
    the derivatives."""

    def __init__(self, space_, n_slots, seed=0, samples=8, conserve=True):
        self.space = space_
        self.samples = samples
        rng = np.random.default_rng(seed)
        d = space_.d
        self.momenta = rng.normal(size=(samples, n_slots, d)).astype(complex)
        if conserve:
            self.momenta[:, -1, :] = -self.momenta[:, :-1, :].sum(axis=1)
        self.scalars = space_._random((n_slots, samples), rng)
        self.vectors = space_._random((n_slots, samples, d), rng)
        self.spinors = (
            space_._random((n_slots, samples, space_.size), rng) if space_.gamma is not None else None
        )

    def tensor(self, slot):
        space_ = self.space
        p = self.momenta[:, slot.position, :]
        lorentz = slot.lorentz
        if lorentz.is_gauge_field:
            raise ValueError("symmetrized jets of gauge fields are not plane waves")
        if lorentz.is_spinor:
            value = self.spinors[slot.position]
            if slot.is_conjugate:
                value = value @ space_.projector[lorentz.chirality.opposite]
            else:
                value = np.einsum("ij,zj->zi", space_.projector[lorentz.chirality], value)
            for _ in range(slot.n_derivatives):
                value = np.einsum("zm,z...->zm...", p, value)
            return value
        if lorentz.is_field_strength:
            e = self.vectors[slot.position]
            value = np.einsum("zm,zn->zmn", p, e) - np.einsum("zm,zn->znm", p, e)
        elif lorentz.is_vector:
            value = self.vectors[slot.position]
        else:
            value = self.scalars[slot.position]
        for _ in range(slot.n_derivatives):
            value = np.einsum("z...,zm->z...m", value, p)
        return value

    def tensors(self, slot_list):
        return {slot.position: self.tensor(slot) for slot in slot_list}

    def permuted(self, permutation):
        """The configuration with the values of position permutation[p] at
        position p."""
        out = object.__new__(MomentumConfiguration)
        out.space, out.samples = self.space, self.samples
        order = list(permutation)
        out.momenta = self.momenta[:, order, :]
        out.scalars = self.scalars[order]
        out.vectors = self.vectors[order]
        out.spinors = None if self.spinors is None else self.spinors[order]
        return out

    def total_momentum(self):
        return self.momenta.sum(axis=1)


def grassmann_sign(structure):
    """Sign bringing the fermions, in the order the structure is written,
    to the order of their positions."""
    written = [p for bilinear in structure.bilinears for p in (bilinear.left, bilinear.right)]
    return permutation_sign(sorted(range(len(written)), key=written.__getitem__))


def numerical_rank(matrix, scale=None, tolerance=1e-8):
    if matrix.size == 0:
        return 0
    singular_values = np.linalg.svd(matrix, compute_uv=False)
    if scale is None:
        scale = singular_values[0]
    if scale == 0:
        return 0
    return int(np.sum(singular_values > tolerance * scale))


class BMHVSpace(Space):
    """d > 4 dimensions with the gamma5 of BMHV: i gamma^0 gamma^1 gamma^2
    gamma^3, which anticommutes with the first four gamma matrices and
    commutes with the other (evanescent) d - 4. `P_X^T C = C P_X` holds in
    every dimension for this gamma5 (a product of four gamma matrices)."""

    def __init__(self, d):
        super().__init__(d)
        if d % 2 or d < 6:
            raise ValueError("BMHV: an even dimension above four")
        gamma5 = 1j * self.gamma[0] @ self.gamma[1] @ self.gamma[2] @ self.gamma[3]
        assert np.allclose(gamma5 @ gamma5, np.eye(self.size))
        assert np.allclose(gamma5.conj().T, gamma5)
        for mu, gamma in enumerate(self.gamma):
            sign = -1 if mu < 4 else 1
            assert np.allclose(gamma5 @ gamma, sign * gamma @ gamma5)
        identity = np.eye(self.size, dtype=complex)
        self.chirality = gamma5
        self.projector = {
            Chirality.L: (identity - gamma5) / 2,
            Chirality.R: (identity + gamma5) / 2,
            Chirality.DIRAC: identity,
        }


@functools.lru_cache(maxsize=None)
def space(d):
    return Space(d)


@functools.lru_cache(maxsize=None)
def bmhv_space(d):
    return BMHVSpace(d)
