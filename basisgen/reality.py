"""Real and pseudoreal irreps: invariant forms and real bases.

An irrep R of a simple algebra equivalent to its conjugate has one
invariant bilinear form J, phi^T J phi invariant, symmetric if R is real
and antisymmetric if it is pseudoreal. In an orthonormal basis J is unitary,
and the components of a field X without a conjugate (a real field) obey

    (X_i)^* = sum_j J_ij X_j,

with J the product of the forms of the simple factors. J is here the
invariant that the gauge structures give for two slots (epsilon for the
SU(2) doublet), so X^T J X = sum |X_i|^2: the quadratic operators of a
real field are positive. A real field needs J symmetric: an even number of
pseudoreal factors.

A real irrep has a basis with J = 1, where real fields have real
components and the hermitian generators are imaginary and antisymmetric:
X_real = U X_weight, with U unitary and U^T U = J (`real_basis`). Operator
documents give the components of every real irrep in it, whether its fields
are real or not, so that an irrep has the same basis in all documents (for
the adjoint of su(N) it is the Gell-Mann one, see `invariant_tensors`). A
pseudoreal irrep has none, but a product of two (or of any even number)
is real: a real field in, e.g., the (2, 2) of SU(2) x SU(2) has one joint
index for its pseudoreal factors, in the real basis of their product
(`product_real_basis`).
"""

import functools

from basisgen.coefficients import cholesky, irrep_basis_labels, singlet_coefficients
from basisgen.invariant_tensors import FUNDAMENTAL, factor_irreps, index_type
from basisgen.irrep_bases import IrrepBasis
from basisgen.optional_sympy_import import sp

REAL = "real"
PSEUDOREAL = "pseudoreal"
COMPLEX = "complex"


@functools.lru_cache(maxsize=None)
def reality(irrep):
    """REAL, PSEUDOREAL or COMPLEX, for an irrep of a simple algebra."""
    if irrep.conjugate != irrep:
        return COMPLEX
    # J is symmetric if the highest weight is an even number of simple
    # roots above the lowest one
    height = sum(
        a * level for a, level in
        zip(irrep.highest_weight.components, irrep.algebra.level_vector)
    )
    return PSEUDOREAL if height % 2 else REAL


@functools.lru_cache(maxsize=None)
def invariant_form(irrep):
    """J (see the module docstring) in the weight basis of `irrep`."""
    if reality(irrep) == COMPLEX:
        raise ValueError("%r is complex: it has no invariant form" % irrep)
    labels = irrep_basis_labels(irrep, IrrepBasis.STANDARD)
    index_of = {label: n for n, label in enumerate(labels)}
    (coefficients,) = singlet_coefficients([irrep, irrep])
    out = sp.zeros(len(labels), len(labels))
    for (first, second), value in coefficients.items():
        out[index_of[first], index_of[second]] = value
    if index_type(irrep, IrrepBasis.STANDARD) == FUNDAMENTAL:
        out = out / out[0, 1]  # SU(2): the named epsilon, epsilon_12 = 1
    if (out * out.T).applyfunc(sp.expand) != sp.eye(len(labels)):
        raise ValueError("the invariant form of %r is not orthogonal" % irrep)
    return out


@functools.lru_cache(maxsize=None)
def real_basis(irrep):
    """U with X_real = U X_weight, for a real irrep: sqrt(2) times the real
    and the imaginary part of the components of each pair of weights
    (w, -w), and the real combinations of those of zero weight."""
    if reality(irrep) != REAL:
        raise ValueError("%r is %s: it has no real basis" % (irrep, reality(irrep)))
    form = invariant_form(irrep)
    size = form.rows
    weights = [label.weight for label in irrep_basis_labels(irrep, IrrepBasis.STANDARD)]
    rows = []
    done = set()
    for n, weight in enumerate(weights):
        if weight in done or not any(weight.components):
            continue
        done.add(-weight)
        unit = sp.zeros(1, size)
        unit[n] = 1
        conjugate = form.row(n)  # (X_n)^*
        rows.append((unit + conjugate) / sp.sqrt(2))
        rows.append((unit - conjugate) * -sp.I / sp.sqrt(2))
    zero = [n for n, weight in enumerate(weights) if not any(weight.components)]
    if zero:
        # form = P - Q, with P and Q orthogonal projectors
        block = form.extract(zero, zero)
        for sign, phase in ((1, sp.S.One), (-1, sp.I)):
            projector = ((sp.eye(len(zero)) + sign * block) / 2).applyfunc(sp.expand)
            vectors = cholesky(projector)
            for k in range(vectors.cols):
                row = sp.zeros(1, size)
                for position, n in enumerate(zero):
                    row[n] = phase * vectors[position, k]
                rows.append(row)
    out = sp.Matrix.vstack(*rows).applyfunc(sp.expand)
    if (out.T * out - form).applyfunc(sp.expand) != sp.zeros(size, size):
        raise ValueError("no real basis found for %r" % irrep)
    return out


@functools.lru_cache(maxsize=None)
def weight_to_real(irrep, basis):
    """V for the change of the components of a tensor from the weight basis
    of a real irrep (in `basis`) to its real basis: c'_i = sum_w c_w V_wi."""
    u = real_basis(irrep)
    return u.H if basis == IrrepBasis.STANDARD else u.T


@functools.lru_cache(maxsize=None)
def product_real_basis(forms):
    """U with X_real = U X, for the product of irreps with the invariant
    forms `forms` (a tuple of immutable matrices, their product J real and
    symmetric): X has one index per form, flattened with the last one
    running fastest. U is unitary and U^T U = J.

    J = P - Q with P and Q orthogonal projectors: the rows of U are an
    orthonormal basis of the range of P, each followed by -i times one of
    the range of Q. For J with one entry per row, (X_n)^* = s X_p, these
    are sqrt(2) times the real and the imaginary part of X_n. For the
    (2, 2) of SU(2) x SU(2), J = epsilon x epsilon:

        X = ((x_0 + i x_1, x_2 + i x_3), (-x_2 + i x_3, x_0 - i x_1)) / sqrt(2)
    """
    form = sp.Matrix([[1]])
    for factor in forms:
        form = sp.kronecker_product(form, sp.Matrix(factor))
    size = form.rows
    identity = sp.eye(size)
    if form != form.T or form != form.conjugate() or form * form != identity:
        raise ValueError("the product of the invariant forms is not real, symmetric and orthogonal")
    plus = cholesky(((identity + form) / 2).applyfunc(sp.expand))
    minus = cholesky(((identity - form) / 2).applyfunc(sp.expand))
    rows = []
    for k in range(max(plus.cols, minus.cols)):
        if k < plus.cols:
            rows.append(plus.col(k).T)
        if k < minus.cols:
            rows.append(-sp.I * minus.col(k).T)
    out = sp.Matrix.vstack(*rows).applyfunc(sp.expand)
    if (
        out.shape != (size, size)
        or (out.T * out - form).applyfunc(sp.expand) != sp.zeros(size, size)
        or (out * out.H - identity).applyfunc(sp.expand) != sp.zeros(size, size)
    ):
        raise ValueError("no real basis found for the product of the invariant forms")
    return out


def check_real_field(name, irreps):
    """Raise unless a field with the given irreps (one per simple factor)
    can be real."""
    kinds = [reality(irrep) for irrep in irreps]
    if COMPLEX in kinds or kinds.count(PSEUDOREAL) % 2:
        raise ValueError(
            "field %s is listed without its conjugate, as a real field, but its gauge "
            "representation is %s: add its conjugate to the fields"
            % (name, COMPLEX if COMPLEX in kinds else PSEUDOREAL)
        )


class RealFieldWarning(UserWarning):
    """A field listed without its conjugate, so taken as a real field,
    that cannot be real (`real_field_problems`). To list the operators of
    such a field on purpose (without those of its conjugate):
    `warnings.simplefilter("ignore", RealFieldWarning)`."""


def real_field_problems(fields):
    """Why the fields listed without their conjugates (taken as real
    fields) cannot be real: a list of messages (empty if all can)."""
    from basisgen.statistics import Statistics

    out, seen = [], []
    for field in fields:
        if field in seen or field.conjugate in fields:
            continue
        seen.append(field)
        if field.statistics == Statistics.FERMION:
            out.append(
                "field %s is a fermion listed without its conjugate: add its conjugate to "
                "the fields (a Majorana fermion is a chiral field with its conjugate)"
                % field.name
            )
            continue
        if any(charge != 0 for charge in field.charges):
            out.append(
                "field %s is listed without its conjugate, as a real field, but it has "
                "U(1) charges %s: add its conjugate to the fields"
                % (field.name, list(field.charges))
            )
            continue
        try:
            check_real_field(field.name, factor_irreps(field.internal_irrep))
        except ValueError as error:
            out.append(str(error))
    return out


def has_real_basis(representation):
    """Whether a representation of an operator document (an irrep of one
    factor, or a product representation with a joint index) is in a basis
    where the components of real fields are real."""
    return representation["basis"] == "adjoint" or representation.get("provenance") == "real"
