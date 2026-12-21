"""4D numerical oracle for Lorentz structures (test-only, needs numpy).

Structures are evaluated in 4D (with the evaluator of
`basisgen.four_dimensions`) on random floating-point slot tensors with the
right symmetries; the rank of the evaluations is the number of independent
4D (physical) structures. It must equal the v1 count of Lorentz singlets
of the same slots, taken as distinguishable.
"""

import itertools
from collections import Counter

import numpy as np

from basisgen import four_dimensions
from basisgen.eft import Field, FieldContent
from basisgen.explicit import Scheme
from basisgen.explicit_basis import slot_list_operators
from basisgen.ibp import ContentReduction
from basisgen.optional_sympy_import import sp
from basisgen.statistics_reduction import StatisticsReduction
from basisgen.four_dimensions import Dirac, lorentz_singlets, slot_tensor, symmetrized

DIRAC = Dirac()
METRIC = DIRAC.metric
GAMMA = DIRAC.gamma
PROJECTOR = DIRAC.projectors

_sigma = [
    np.eye(2),
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.array([[1, 0], [0, -1]]),
]


def _random(shape, rng):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def random_slot_tensor(slot, rng, samples):
    """Random values of the slot, with axes: sample, (vector or F indices,)
    derivative indices (, spinor)."""
    return slot_tensor(slot, lambda shape: _random(shape, rng), samples, DIRAC)


def evaluate(structure, slot_tensors):
    """Values of a Lorentz structure for given (batched) slot tensors
    (`basisgen.four_dimensions.evaluate`)."""
    return four_dimensions.evaluate(structure, slot_tensors, DIRAC)


def evaluation_matrix(structures, seed=0, extra_samples=8):
    """Values of the structures (columns) on random slot tensors (rows)."""
    slot_list = structures[0].slot_list
    rng = np.random.default_rng(seed)
    samples = len(structures) + extra_samples
    tensors = {
        slot.position: random_slot_tensor(slot, rng, samples) for slot in slot_list
    }
    return np.array([evaluate(structure, tensors) for structure in structures]).T


def to_numpy(domain_matrix):
    """Complex numpy array of a (sparse) DomainMatrix."""
    rows, columns = domain_matrix.shape
    out = np.zeros((rows, columns), dtype=complex)
    domain = domain_matrix.domain
    for i, row in domain_matrix.to_sparse().rep.items():
        for j, value in row.items():
            out[i, j] = complex(domain.to_sympy(value).evalf())
    return out


def numerical_rank(matrix, scale=None):
    """Rank, with singular values below 1e-8 * scale taken as zero. By
    default, `scale` is the largest singular value."""
    if matrix.size == 0:
        return 0
    singular_values = np.linalg.svd(matrix, compute_uv=False)
    if scale is None:
        scale = singular_values[0]
    if scale == 0:
        return 0
    return int(np.sum(singular_values > 1e-8 * scale))


def rank_4d(structures, seed=0, extra_samples=8):
    """Number of linearly independent structures in 4D."""
    if not structures:
        return 0
    return numerical_rank(evaluation_matrix(structures, seed, extra_samples))


def count_4d_with_statistics(slot_list, number_of_flavors=None, **options):
    """Independent 4D operators (times flavor components) of a slot list,
    with the statistics of identical fields imposed."""
    item = slot_list_operators(slot_list, **options)
    if item is None:
        return 0
    scheme = options.get("scheme", Scheme.NDR_4D)
    reduction = StatisticsReduction(slot_list, item.lorentz, item.gauge, scheme)
    evaluations = np.kron(
        evaluation_matrix(item.lorentz), np.eye(len(item.gauge))
    )
    if not reduction.identical_groups:
        return numerical_rank(evaluations) * reduction.flavor_components(
            (), number_of_flavors
        )
    total = 0
    for shapes in reduction.shape_choices(number_of_flavors):
        projector = to_numpy(reduction.projector(shapes))
        multiplicity = numerical_rank(
            evaluations @ projector,
            scale=np.linalg.norm(evaluations, 2) * np.linalg.norm(projector, 2),
        )
        total += multiplicity * reduction.flavor_components(shapes, number_of_flavors)
    return total


# v1 counting of Lorentz singlets, slots taken as distinguishable

v1_count = lorentz_singlets


# v1 counting of full singlets of a field content, with statistics

_v1_strength_tensors = {}


def _v1_fields(field):
    if not field.lorentz.is_field_strength:
        return [field]
    key = (field.name, field.internal_irrep)
    if key not in _v1_strength_tensors:
        _v1_strength_tensors[key] = Field.strength_tensors(
            field.name, field.internal_irrep, field.charges
        )
    return list(_v1_strength_tensors[key])


def _v1_operators(operator):
    """v1 field contents (FL, FR splits of field strengths) of a v2 one."""
    per_field = []
    for field, exponent in operator.content.items():
        v1_fields = _v1_fields(field)
        if len(v1_fields) == 1:
            per_field.append([Counter({field: exponent})])
        else:
            fl, fr = v1_fields
            per_field.append(
                [Counter({fl: a, fr: exponent - a}) for a in range(exponent + 1)]
            )

    for choice in itertools.product(*per_field):
        content = sum(choice, Counter())
        yield FieldContent(Counter({field: n for field, n in content.items() if n}))


def v1_count_with_statistics(operator, n_derivatives):
    """v1 count of singlets of a v2 field content with `n_derivatives`
    (off-shell, before removing total derivatives)."""
    total = 0
    for v1_operator in _v1_operators(operator):
        irreps = v1_operator.irreps_with_derivatives(
            v1_operator.dimension + n_derivatives, True, use_eom=False
        )[n_derivatives]
        total += sum(count for irrep, count in irreps.items() if irrep.is_singlet)
    return total


def count_4d_with_ibp(operator, n_derivatives, number_of_flavors=None, **options):
    """Independent 4D operators (times flavor components) of a field content
    modulo total derivatives, with statistics imposed."""
    reduction = ContentReduction(operator, n_derivatives, **options)
    if not reduction.basis or not reduction.gauge:
        return 0

    blocks = []
    start = 0
    while start < len(reduction.basis):
        distribution = reduction.basis[start][0]
        end = start
        while end < len(reduction.basis) and reduction.basis[end][0] == distribution:
            end += 1
        blocks.append([structure for _, structure in reduction.basis[start:end]])
        start = end
    evaluations = [evaluation_matrix(block) for block in blocks]
    lorentz = np.zeros(
        (sum(e.shape[0] for e in evaluations), len(reduction.basis)), dtype=complex
    )
    row = column = 0
    for e in evaluations:
        lorentz[row:row + e.shape[0], column:column + e.shape[1]] = e
        row, column = row + e.shape[0], column + e.shape[1]
    evaluations = np.kron(lorentz, np.eye(len(reduction.gauge)))

    projectors = reduction.projectors()
    if projectors is None:
        domain = sp.QQ
        choices = [((), np.eye(evaluations.shape[1]))]
    else:
        domain = projectors.domain
        choices = [
            (shapes, to_numpy(projectors.projector(shapes)))
            for shapes in reduction.shape_choices(number_of_flavors)
        ]
    relations = to_numpy(reduction._relations_matrix(domain))

    total = 0
    for shapes, projector in choices:
        image = evaluations @ projector
        scale = np.linalg.norm(evaluations, 2) * np.linalg.norm(projector, 2)
        multiplicity = numerical_rank(image, scale) - numerical_rank(
            image @ relations, scale * max(1, np.linalg.norm(relations, 2))
        )
        total += multiplicity * reduction.flavor_components(shapes, number_of_flavors)
    return total


def v1_count_with_ibp(operator, n_derivatives):
    """v1 count of off-shell operators modulo total derivatives."""
    total = 0
    for v1_operator in _v1_operators(operator):
        invariants = v1_operator.invariants(
            v1_operator.dimension + n_derivatives, use_eom=False
        )
        total += invariants.get(n_derivatives, 0)
    return total


def momentum_slot_tensors(slot_list, momenta, polarizations):
    """Slot tensors in momentum space (D -> p, F = p A - A p), batched."""
    out = {}
    for slot in slot_list:
        p = momenta[slot.position]
        tensor = np.ones(p.shape[:1])
        for _ in range(slot.n_derivatives):
            tensor = np.einsum("b...,bm->b...m", tensor, p)
        lorentz = slot.lorentz
        polarization = polarizations[slot.position]
        if lorentz.is_field_strength:
            f = np.einsum("bn,br->bnr", p, polarization)
            f = f - np.swapaxes(f, 1, 2)
            tensor = np.einsum("bnr,b...->bnr...", f, tensor)
        elif lorentz.is_vector:
            tensor = np.einsum("bn,b...->bn...", polarization, tensor)
        elif lorentz.is_gauge_field:
            tensor = np.einsum("bn,b...->bn...", polarization, tensor)
            tensor = symmetrized(tensor, list(range(1, tensor.ndim)))
        elif lorentz.is_spinor:
            tensor = np.einsum("b...,bs->b...s", tensor, polarization)
        out[slot.position] = tensor
    return out


def momentum_count_with_statistics(operator, n_derivatives, seed=0, **options):
    """Independent 4D operators modulo total derivatives, without using the
    IBP relations: rank of the operators evaluated on random momenta with
    sum(p) = 0 (a total derivative is a multiple of the total momentum).

    Gauge fields (BMHV counterterms) are pure gauge, A_mu ~ p_mu: their
    symmetrized jets p^(n+1) still take arbitrary values, and the field
    strength terms that the IBP relations drop (they belong to other
    contents) vanish. With gauge fields the count is a lower bound: an
    operator can vanish on pure gauge with momentum conservation and not be
    a total derivative plus field-strength terms (eps f B G G G,
    `test_counterterms.TestSupplemental`)."""
    reduction = ContentReduction(operator, n_derivatives, **options)
    if not reduction.basis or not reduction.gauge:
        return 0
    rng = np.random.default_rng(seed)
    samples = 2 * len(reduction.basis) + 8
    fields = reduction.fields
    momenta = _random((samples, len(fields), 4), rng)
    polarizations = {}
    for position, field in enumerate(fields):
        if field.lorentz.is_spinor:
            spinor = _random((samples, 4), rng)
            chirality = field.lorentz.chirality
            if field.is_conjugate:
                spinor = spinor @ PROJECTOR[chirality.opposite]
            else:
                spinor = np.einsum("ij,bj->bi", PROJECTOR[chirality], spinor)
            polarizations[position] = spinor
        elif field.lorentz.is_gauge_field:
            polarizations[position] = None  # pure gauge, set below
        else:
            polarizations[position] = _random((samples, 4), rng)
    free_momenta = {position: momenta[:, position].copy() for position in range(len(fields))}
    momenta[:, -1] = -momenta[:, :-1].sum(axis=1)
    momenta = {position: momenta[:, position] for position in range(len(fields))}
    free_polarizations = dict(polarizations)
    for position, polarization in polarizations.items():
        if polarization is None:
            polarizations[position] = momenta[position]
            free_polarizations[position] = _random((samples, 4), rng)

    def evaluations(momenta, polarizations):
        columns = []
        tensors = {}
        for distribution, structure in reduction.basis:
            if distribution not in tensors:
                tensors[distribution] = momentum_slot_tensors(
                    reduction.slot_lists[distribution], momenta, polarizations
                )
            columns.append(evaluate(structure, tensors[distribution]))
        return np.kron(np.array(columns).T, np.eye(len(reduction.gauge)))

    conserved = evaluations(momenta, polarizations)
    # the scale of the values, without momentum conservation (the values
    # with it may all vanish)
    scale = np.linalg.norm(evaluations(free_momenta, free_polarizations), 2)

    projectors = reduction.projectors()
    if projectors is None:
        return numerical_rank(conserved, scale) * reduction.flavor_components(())
    total = 0
    for shapes in reduction.shape_choices():
        projector = to_numpy(projectors.projector(shapes))
        multiplicity = numerical_rank(
            conserved @ projector, scale=scale * np.linalg.norm(projector, 2)
        )
        total += multiplicity * reduction.flavor_components(shapes)
    return total


# On-shell counting: operators evaluated on massless on-shell kinematics


def _massless_momenta(n_fields, samples, rng):
    """Complex momenta p_i (upper index) with p_i^2 = 0 and sum(p) = 0,
    from spinors p_i = lambda_i lambdatilde_i. With three fields, the
    kinematics has two branches (all lambdatilde, or all lambda,
    proportional): half of the samples are on each."""
    lam = _random((samples, n_fields, 2), rng)
    lamt = _random((samples, n_fields, 2), rng)
    if n_fields == 2:
        lam[:, 1] = lam[:, 0]
        lamt[:, 1] = -lamt[:, 0]
    elif n_fields >= 3:
        for sample in range(samples):
            # solve for the last two lambdatilde (or lambda)
            fixed, solved = (lam, lamt) if sample % 2 else (lamt, lam)
            rest = np.einsum("ia,ib->ab", fixed[sample, :-2], solved[sample, :-2])
            basis = fixed[sample, -2:].T  # columns
            solved[sample, -2:] = -np.linalg.solve(basis, rest)
    matrices = np.einsum("bia,bic->biac", lam, lamt)
    sigma = np.array(_sigma, dtype=complex)
    return np.einsum("mca,biac->bim", sigma, matrices) / 2


def _transverse(p, rng):
    """Random vectors eps with eps.p = 0 (batched)."""
    r = _random(p.shape, rng)
    q = _random(p.shape, rng)

    def dot(a, b):
        return np.einsum("bm,mn,bn->b", a, METRIC, b)

    return r - (dot(r, p) / dot(q, p))[:, None] * q


def on_shell_polarizations(fields, momenta, rng):
    """Polarizations solving the free EOM: p.eps = 0 for vectors (massless
    limit of a Proca field: also the longitudinal eps ~ p) and field
    strengths (F = p eps - eps p), pslash u = 0 for spinors."""
    out = {}
    for position, field in enumerate(fields):
        p = momenta[position]
        samples = p.shape[0]
        lorentz = field.lorentz
        if lorentz.is_spinor:
            pslash = np.einsum("bm,mn,nac->bac", p, METRIC, GAMMA)
            spinor = _random((samples, 4), rng)
            chirality = lorentz.chirality
            if field.is_conjugate:
                out[position] = np.einsum(
                    "ba,bac,cd->bd", spinor, pslash, PROJECTOR[chirality.opposite]
                )
            else:
                out[position] = np.einsum(
                    "ac,bcd,bd->ba", PROJECTOR[chirality], pslash, spinor
                )
        elif lorentz.n_indices:
            out[position] = _transverse(p, rng)
        else:
            out[position] = np.ones(samples)
    return out


def on_shell_count(operator, n_derivatives, seed=0, **options):
    """Independent 4D operators modulo total derivatives and the EOM: rank of
    the operators evaluated on massless on-shell kinematics (for massive
    vectors, the leading term in the high-energy limit)."""
    reduction = ContentReduction(operator, n_derivatives, **options)
    if not reduction.basis or not reduction.gauge:
        return 0
    rng = np.random.default_rng(seed)
    samples = 2 * len(reduction.basis) + 8
    fields = reduction.fields
    all_momenta = _massless_momenta(len(fields), samples, rng)
    momenta = {position: all_momenta[:, position] for position in range(len(fields))}
    polarizations = on_shell_polarizations(fields, momenta, rng)

    def evaluations(momenta, polarizations):
        columns = []
        tensors = {}
        for distribution, structure in reduction.basis:
            if distribution not in tensors:
                tensors[distribution] = momentum_slot_tensors(
                    reduction.slot_lists[distribution], momenta, polarizations
                )
            columns.append(evaluate(structure, tensors[distribution]))
        return np.kron(np.array(columns).T, np.eye(len(reduction.gauge)))

    on_shell = evaluations(momenta, polarizations)
    # the scale of the values, from random momenta of the same size and
    # random polarizations (on-shell values may all vanish)
    off_shell = evaluations(
        {position: _random(p.shape, rng) * np.abs(p).mean() for position, p in momenta.items()},
        {position: _random(polarization.shape, rng) * np.abs(polarization).mean()
         for position, polarization in polarizations.items()},
    )
    scale = np.linalg.norm(off_shell, 2)

    projectors = reduction.projectors()
    if projectors is None:
        return numerical_rank(on_shell, scale) * reduction.flavor_components(())
    total = 0
    for shapes in reduction.shape_choices():
        projector = to_numpy(projectors.projector(shapes))
        multiplicity = numerical_rank(
            on_shell @ projector, scale=scale * np.linalg.norm(projector, 2)
        )
        total += multiplicity * reduction.flavor_components(shapes)
    return total


def v1_on_shell_count(operator, n_derivatives):
    """v1 count of operators modulo total derivatives and the EOM."""
    total = 0
    for v1_operator in _v1_operators(operator):
        invariants = v1_operator.invariants(
            v1_operator.dimension + n_derivatives, use_eom=True
        )
        total += invariants.get(n_derivatives, 0)
    return total
