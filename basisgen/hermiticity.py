"""Hermitian conjugation of explicit operators, modulo total derivatives.

Conjugation maps a field content c to its conjugate c†. When c ≠ c†, the
operators of c and c† are conjugate to each other, and a hermitian
Lagrangian keeps the operators of one of the two classes, plus h.c.

When c = c†, conjugation is an antilinear involution H of the operator
space of c. Field occurrences are renamed by a permutation sigma of the
positions (the k-th occurrence of a field goes to the k-th occurrence of
its conjugate), which also moves the flavor labels. On the Lorentz part:

    (psibar_a Gamma P_X psi_b)^†  = psibar_b' Gamma_rev P_X' psi_a'
    (psi_a^T C Gamma P_X psi_b)^† = eta epsilon psibar_b' P_-X Gamma_rev C psibar_a'^T
    (psibar_a P_X Gamma C psibar_b^T)^† = eta epsilon psi_b'^T C Gamma_rev P_-X psi_a'

with X' = -X for even rank and X for odd rank, Gamma_rev the product with
the indices in reverse order and primes denoting sigma (C is taken real,
C^† = C^T = epsilon C). Moving P_X through Gamma (for X' and for the
transposition of C pairs) uses the anticommuting gamma5; in BMHV the
projector of a chiral field is the field's own instead (P_L psi = psi,
psibar P_R = psibar for psi left-handed), which needs no move, and the
bilinears of Dirac fields have both projectors (`clifford`), with
(P_Y Gamma P_X)^dagger = gamma^0 P_-X Gamma_rev P_-Y gamma^0. D, F and epsilon are real. On the gauge part, the
components are complex-conjugated (conjugate slots carry the dual basis,
so a field index and the conjugate field's index have the same labels),
and those of a real field go back to itself with its reality condition,
X^* = J X (`reality`).

H commutes with the relations (total derivatives, Bianchi) and maps the
flavor sector of Young shapes lambda to the sector of the shapes permuted
by sigma. The operators of the class are Lorentz x gauge invariants with
the shapes they are kept in (`invariants`), chosen jointly on the orbits of
H (`ContentHermiticity.hermitian_invariants`), so that the chosen set is
closed under H: going through the structures in the reduction's
preference order (complete invariants first and, if there are more
operators than the class needs, again with the structures that are
non-zero in more shapes first, as in `invariants`), a structure v is

- 'self' when H v = phase v modulo the operators chosen before, in every
  shape it is kept in: it gets real (flavor-twisted) coefficients, H O = O
  with (O_f)^† = O_{f o sigma^-1}, so C*_f = C_{f o sigma^-1} (real without
  flavor indices). It is written as the exact combination
  (c O_v + (c O_v)^†) / s (O^† not reduced, c = 1 or I), because with
  symmetrized covariant derivatives the reduction holds only up to
  commutators [D, D] ~ F, i.e. up to operators of other classes;
- 'pair' when v and H v are independent of the operators chosen and of
  each other: it enters as c O + h.c. with a complex coefficient, and its
  conjugate is not listed as an operator; its terms (H v, written out)
  are given with it (`Invariant.conjugate`).

The real parameters of the hermitian Lagrangian are then those of the
class.
"""

from __future__ import annotations

import functools

from basisgen.clifford import Bilinear, PairingKind, chiral_projector, transposed_projectors
from basisgen.coefficients import converter, simplified, sparse_columns
from basisgen.explicit import Gamma5Scheme
from basisgen.lorentz import Chirality
from basisgen.gauge_structures import GaugeSpace, permute_key, slot_irrep_and_basis
from basisgen.index_contractions import canonicalize
from basisgen.invariant_tensors import ADJOINT, factor_irreps, index_type, special_unitary_rank
from basisgen.irrep_bases import IrrepBasis
from basisgen.lorentz_structures import (
    LorentzStructure,
    bilinear_key,
    structure_groups,
)
from basisgen.invariants import Invariant, Selection, in_order, lower_bound, most_shapes_first
from basisgen.optional_sympy_import import sp
from basisgen.radicals import exact_number
from basisgen.reality import check_real_field, invariant_form


def conjugate_field(field, fields):
    """The conjugate of `field`, or the field itself if it is real (its
    conjugate is not among `fields`)."""
    conjugate = field.conjugate
    return conjugate if conjugate in fields else field


def conjugate_content(content, fields):
    out = {}
    for field, exponent in content.items():
        conjugate = conjugate_field(field, fields)
        out[conjugate] = out.get(conjugate, 0) + exponent
    return out


def position_map(fields):
    """sigma: position of each occurrence -> position of the same
    occurrence (in order) of the conjugate field."""
    distinct = list(dict.fromkeys(fields))
    positions = {field: [p for p, f in enumerate(fields) if f == field] for field in distinct}
    sigma = [None] * len(fields)
    for field, ps in positions.items():
        targets = positions.get(conjugate_field(field, distinct))
        if targets is None or len(targets) != len(ps):
            raise ValueError("the content is not self-conjugate")
        for p, q in zip(ps, targets):
            sigma[p] = q
    return sigma


def conjugate_structure(structure, sigma, scheme, slot_lists):
    """(sign, distribution, structure) with H(structure) = sign * structure'.

    `slot_lists` maps distributions of derivatives to slot lists."""
    n = len(sigma)
    distribution = [None] * n
    for slot in structure.slot_list:
        distribution[sigma[slot.position]] = slot.n_derivatives
    distribution = tuple(distribution)
    slot_list = slot_lists[distribution]

    sign = 1
    renamed = []
    for bilinear in structure.bilinears:
        rank = bilinear.rank
        bmhv = scheme.gamma5 == Gamma5Scheme.BMHV and rank > 0
        left, right = sigma[bilinear.right], sigma[bilinear.left]
        chirality = {p: slot_list[p].lorentz.chirality for p in (left, right)}
        # (P_Y Gamma P_X)^dagger = gamma^0 P_-X Gamma_rev P_-Y gamma^0
        if bilinear.kind == PairingKind.BAR:
            # psibar_b P_-X Gamma_rev P_-Y psi_a: the fields exchange places
            kind, near, far = PairingKind.BAR, right, left
            if bmhv:
                projector = bilinear.other_projector
                projector = projector.opposite if projector is not None else chirality[near]
                other = bilinear.projector.opposite if chirality[far] == Chirality.DIRAC else None
            else:
                projector, other = bilinear.projector, None
                if rank % 2 == 0:
                    projector = projector.opposite
        else:
            # C <-> CBAR: the fields and the projectors keep their places
            kind = PairingKind.CBAR if bilinear.kind == PairingKind.C else PairingKind.C
            projector = bilinear.projector.opposite
            other = bilinear.other_projector
            other = other.opposite if other is not None else None
            sign *= scheme.eta * scheme.epsilon
            conjugated = Bilinear(left, right, kind, rank, projector, other)
            if left > right:
                left, right = right, left
                sign *= -scheme.c_transpose_sign(rank)
                near, far = (left, right) if kind == PairingKind.CBAR else (right, left)
                projector, other = transposed_projectors(
                    conjugated, kind, chirality[near], chirality[far], scheme
                )
        forced = chiral_projector(kind, chirality[left], chirality[right])
        if scheme.gamma5 == Gamma5Scheme.BMHV and forced is not None:
            projector = forced  # no gamma5 moves
        renamed.append(Bilinear(left, right, kind, rank, projector, other))

    order = sorted(range(len(renamed)), key=lambda i: (renamed[i].left, renamed[i].right))
    new_index = {old: new for new, old in enumerate(order)}
    bilinears = tuple(renamed[i] for i in order)
    groups = structure_groups(slot_list, bilinears, structure.n_epsilons)
    position_of = {group.key: index for index, group in enumerate(groups)}

    def rename(group, index):
        key = structure.groups[group].key
        if key[0] in ("F", "D", "A"):
            return (position_of[(key[0], sigma[key[1]])], index)
        if key[0] == "G":
            size = structure.groups[group].size
            return (position_of[bilinear_key(new_index[key[1]])], size - 1 - index)
        return (position_of[key], index)

    matching = [tuple(rename(*end) for end in pair) for pair in structure.matching()]
    counts, matching_sign = canonicalize(groups, matching)
    if matching_sign == 0:
        raise ValueError("conjugation produced a vanishing structure")
    image = LorentzStructure(
        slot_list=slot_list,
        bilinears=bilinears,
        groups=groups,
        counts=tuple(sorted(counts.items())),
    )
    return sign * matching_sign, distribution, image


def _reality_matrix(slot, factor):
    """J with (phi_w)* = sum J_ww' phi_w' for a real field in a weight
    basis."""
    irrep, basis = slot_irrep_and_basis(slot)
    irrep = factor_irreps(irrep)[factor]
    kind = index_type(irrep, basis)
    if kind != ADJOINT:
        return invariant_form(irrep)
    return _adjoint_form(irrep, basis)


@functools.lru_cache(maxsize=None)
def _adjoint_form(irrep, basis):
    """`_reality_matrix` of an su(N) adjoint: the components on the
    generators T^A are real."""
    from basisgen.serialization import weight_to_gell_mann

    inverse = weight_to_gell_mann(irrep, basis, special_unitary_rank(irrep.algebra), ADJOINT)
    return (inverse.conjugate() * inverse.inv()).applyfunc(exact_number)


def gauge_conjugation(gauge, sigma, slot_list, fields, space=None):
    """Matrix M (sympy) with H(g_b) = sum_b' M[b', b] g_b' (antilinear: the
    components are conjugated). `space`: the GaugeSpace of `gauge`."""
    space = space or GaugeSpace(gauge)
    out = sp.Matrix([[1]])
    permutation = dict(enumerate(sigma))
    real = {
        position for position, slot in enumerate(slot_list)
        if conjugate_field(slot.field, fields) == slot.field
    }
    for field in dict.fromkeys(slot_list[position].field for position in real):
        check_real_field(field.name, factor_irreps(field.internal_irrep))
    for factor_space in space.factor_spaces:
        tensor = factor_space.tensors[0]
        if tensor.named is not None:
            # on matrix units, (Phi_ij)^* = Phi_ji for the adjoint; for the
            # doublets of a real field (pseudoreal, only for SU(2)),
            # (X_i)^* = epsilon_ij X_j
            doublets = [
                k for k, position in enumerate(tensor.positions)
                if position in real and tensor.kinds[position] != ADJOINT
            ]
            adjoints = [
                k for k, position in enumerate(tensor.positions)
                if tensor.kinds[position] == ADJOINT
            ]

            def key_map(key, positions=tensor.positions, adjoints=adjoints, doublets=doublets):
                swapped = tuple(
                    label[::-1] if k in adjoints else 1 - label if k in doublets else label
                    for k, label in enumerate(key)
                )
                return permute_key(swapped, positions, permutation)

            def key_sign(key, doublets=doublets):
                return (-1) ** sum(key[k] for k in doublets)

            out = sp.kronecker_product(
                out, factor_space.mapped(key_map, conjugate=True, key_sign=key_sign)
            )
            continue
        vectors = []
        for tensor in factor_space.tensors:
            components = dict(tensor.components)
            for k, position in enumerate(tensor.positions):
                slot = slot_list[position]
                if position in real:
                    components = _apply_reality(
                        components, k, _reality_matrix(slot, tensor.factor), slot, tensor.factor
                    )
            # conjugation swaps the standard and dual bases
            components = {
                tuple(label if p in real else _flip_basis(label)
                      for label, p in zip(key, tensor.positions)): value
                for key, value in components.items()
            }
            vectors.append({
                permute_key(key, tensor.positions, permutation): sp.conjugate(value)
                for key, value in components.items()
                if sp.conjugate(value) != 0
            })
        out = sp.kronecker_product(out, factor_space.coordinates(vectors))
    return out


def _flip_basis(label):
    from basisgen.coefficients import IrrepBasisLabel

    other = IrrepBasis.DUAL if label.basis == IrrepBasis.STANDARD else IrrepBasis.STANDARD
    return IrrepBasisLabel(label.weight, label.index, other)


def _apply_reality(components, k, reality, slot, factor):
    """c'_{..j..} = sum_i conj(J_ij) c_{..i..}, so that conjugating c' gives
    the components of O^† on the real field's weight basis."""
    from basisgen.coefficients import irrep_basis_labels, sparse_rows

    irrep, basis = slot_irrep_and_basis(slot)
    labels = irrep_basis_labels(factor_irreps(irrep)[factor], basis)
    index_of = {label: n for n, label in enumerate(labels)}
    rows = {
        i: [(labels[j], sp.conjugate(entry)) for j, entry in row]
        for i, row in sparse_rows(reality).items()
    }
    out = {}
    for key, value in components.items():
        for label, entry in rows.get(index_of[key[k]], ()):
            new_key = key[:k] + (label,) + key[k + 1:]
            out[new_key] = out.get(new_key, 0) + value * entry
    expanded = {key: sp.expand(value) for key, value in out.items()}
    return {key: value for key, value in expanded.items() if value != 0}


def n_operators(invariants):
    """The number of operators of hermitian invariants: a 'pair' is an
    operator and its conjugate."""
    return sum(2 if invariant.kind == "pair" else 1 for invariant in invariants)


class ContentHermiticity:
    """Hermiticity of the sectors of a self-conjugate `ContentReduction`."""

    def __init__(self, reduction, sectors, fields):
        self.reduction = reduction
        self.sectors = sectors
        self.fields = list(fields)
        self.sigma = position_map(reduction.fields)
        n_gauge = len(reduction.gauge)
        self.n_gauge = n_gauge
        self.size = len(reduction.basis) * n_gauge

        entries = {sp.I}
        for structure in reduction.gauge:
            for tensor in structure.factors:
                entries.update(tensor.components.values())
        self._values = sorted(entries, key=sp.default_sort_key)

        self._lorentz = []
        for d, structure in reduction.basis:
            sign, image_d, image = conjugate_structure(
                structure, self.sigma, reduction.scheme, reduction.slot_lists
            )
            self._lorentz.append((sign, reduction.index[(image_d, image)]))
        slot_list = reduction.slot_lists[reduction.basis[0][0]] if reduction.basis else None
        self._gauge = (
            gauge_conjugation(reduction.gauge, self.sigma, slot_list, self.fields,
                              reduction.gauge_space())
            if reduction.gauge else sp.Matrix()
        )
        self._gauge_columns = None

    def image(self, column):
        """H(e_column) as {column: sympy value}."""
        a, b = divmod(column, self.n_gauge)
        sign, a_image = self._lorentz[a]
        if self._gauge_columns is None:
            self._gauge_columns = sparse_columns(self._gauge)
        return {
            a_image * self.n_gauge + b_image: sign * value
            for b_image, value in self._gauge_columns.get(b, ())
        }

    def _permuted_shapes(self, shapes):
        groups = [tuple(g) for g in self.reduction.groups]
        index_of = {group: n for n, group in enumerate(groups)}
        out = list(shapes)
        for n, group in enumerate(groups):
            image = tuple(sorted(self.sigma[p] for p in group))
            out[index_of[image]] = shapes[n]
        return tuple(out)

    def hermitian_invariants(self):
        """[invariants.Invariant] of the class, chosen jointly on the orbits
        of H (see the module docstring), with `kind` 'self' (written as an
        exact hermitian combination) or 'pair' (c O + h.c., the conjugate
        not listed), in the order of `invariants.in_order`."""
        space = self.reduction.structure_space(self.sectors, self._values)
        partner = {shapes: self._permuted_shapes(shapes) for shapes in space.shapes}
        for shapes, image in partner.items():
            if image not in partner:
                raise ValueError("conjugate flavor sector missing")
        chosen = self._choice(space, partner, range(space.size))
        if len(space.shapes) > 1 and n_operators(chosen) > lower_bound(space):
            fewer = self._choice(space, partner, most_shapes_first(space))
            if n_operators(fewer) < n_operators(chosen):
                chosen = fewer
        return in_order(chosen)

    def _choice(self, space, partner, columns):
        """[Invariant]: the choice of the passes of the module docstring
        through `columns`."""
        domain = space.domain
        convert = converter(domain)
        selection = Selection(space)
        chosen = {}
        one = domain.one

        def attempt(column, first_pass, split=False):
            vector = {column: one}
            nonzero = space.nonzero_shapes(vector)
            if not nonzero:
                return None
            parts = {shapes: selection.independent(shapes, vector) for shapes in nonzero}
            if first_pass:
                if not all(parts.values()):
                    return None
                kept = nonzero
            else:
                kept = [shapes for shapes in nonzero if parts[shapes]]
                if not kept:
                    return None
            image = {row: convert(value) for row, value in self.image(column).items()}
            if split:
                return self._self_invariant(
                    space, selection, column, image, kept, parts, False, split=True
                )
            return self._self_invariant(
                space, selection, column, image, kept, parts, first_pass
            ) or self._pair_invariant(
                space, selection, column, image, kept, partner, first_pass
            )

        for first_pass in (True, False):
            for column in columns:
                if selection.done():
                    break
                if column in chosen:
                    continue
                invariant = attempt(column, first_pass)
                if invariant is not None:
                    chosen[column] = [invariant]
        # Last resort: a structure whose kept shapes have different phases
        # under H (T^A T^B between identical adjoints: +1 in the symmetric
        # shape, -1 in the antisymmetric one) is neither 'self' nor 'pair';
        # it gives one 'self' operator per group of shapes of equal phase.
        # Only reached when the passes above leave the selection incomplete,
        # so that the choice of every other class is unchanged.
        for column in columns:
            while not selection.done():
                invariant = attempt(column, False, split=True)
                if invariant is None:
                    break
                chosen.setdefault(column, []).append(invariant)
        selection.check()
        return [invariant for column in sorted(chosen) for invariant in chosen[column]]

    def _self_invariant(self, space, selection, column, image, kept, parts, first_pass,
                        split=False):
        """The invariant of `column` as a hermitian operator, if H maps it
        to a multiple of itself modulo the operators chosen (whose span is
        closed under H), in every kept shape. With `split`, in the kept
        shapes where the multiple is that of the first one where there is
        one (a set closed under the permutation of shapes)."""
        ratios = {
            shapes: _proportional(selection.independent(shapes, image), parts[shapes], space.domain)
            for shapes in kept
        }
        if split:
            phase = next((r for r in ratios.values() if r is not None), None)
            if phase is None:
                return None
            kept = [shapes for shapes in kept if ratios[shapes] == phase]
            while kept:
                closed = [s for s in kept if self._permuted_shapes(s) in kept]
                if closed == kept:
                    break
                kept = closed
            if not kept:
                return None
        if set(self._permuted_shapes(shapes) for shapes in kept) != set(kept):
            return None
        phase = None
        for shapes in kept:
            ratio = ratios[shapes]
            if ratio is None or (phase is not None and ratio != phase):
                return None
            phase = ratio
        # u = (c v + conj(c) H v) / scale is fixed by H, and not zero
        # modulo the operators chosen ((c + conj(c) phase) v); scale: real,
        # making the leading coordinate of u modulo the relations (in the
        # first kept shape) 1 or I
        c = sp.I if space.domain.to_sympy(phase) == -1 else sp.S.One
        unscaled = self._exact_combination(column, c, 1)
        vector = {
            a * self.n_gauge + b: space.domain.from_sympy(value) for value, (a, b) in unscaled
        }
        residual = space.residual(kept[0], vector)
        scale = _scale([space.domain.to_sympy(residual[min(residual)])])
        combination = [(simplified(value / scale), rep) for value, rep in unscaled]
        scale = space.domain.from_sympy(scale)
        vector = {key: value / scale for key, value in vector.items()}
        complete = space.is_complete(vector, kept)
        if first_pass and not complete:
            return None
        for shapes in kept:
            selection.spans[shapes].add(parts[shapes])
        return Invariant(
            divmod(column, self.n_gauge), tuple(kept), complete,
            sum(space.components[shapes] for shapes in kept),
            kind="self", combination=combination, flavor_map=self.sigma,
        )

    def _pair_invariant(self, space, selection, column, image, kept, partner, first_pass):
        """The invariant of `column` with a complex coefficient, c O + h.c.:
        O and O^dagger independent of the chosen operators and of each
        other, in the kept shapes and their conjugates."""
        vector = {column: space.domain.one}
        spans = {}  # trial copies of the spans touched
        accepted = []
        for shapes in kept:
            touched = {key: (spans[key] if key in spans else selection.spans[key]).copy()
                       for key in (shapes, partner[shapes])}
            ok = (
                len(touched[shapes]) < space.multiplicity[shapes]
                and touched[shapes].add(space.residual(shapes, vector))
            )
            conjugate = partner[shapes]
            ok = ok and (
                len(touched[conjugate]) < space.multiplicity[conjugate]
                and touched[conjugate].add(space.residual(conjugate, image))
            )
            if ok:
                spans.update(touched)
                accepted.append(shapes)
            elif first_pass:
                return None
        if not accepted:
            return None
        complete = space.is_complete(vector, accepted)
        if first_pass and not complete:
            return None
        selection.spans.update(spans)
        return Invariant(
            divmod(column, self.n_gauge), tuple(accepted), complete,
            sum(space.components[shapes] for shapes in accepted),
            kind="pair", keep=True, flavor_map=self.sigma,
            conjugate=self.conjugate_terms(column),
        )

    def conjugate_terms(self, column):
        """[(coefficient, (a, b))] of H(e_column), the h.c. of the
        operator of `column` written out (not reduced), with each flavor
        label moved to the position of its field's conjugate: (O_f)^dagger
        = X_{f o sigma^-1} for X the operator of these terms."""
        out = []
        for row, value in sorted(self.image(column).items()):
            value = simplified(value)
            if value != 0:
                out.append((value, divmod(row, self.n_gauge)))
        return out

    def _exact_combination(self, column, phase, scale):
        """[(coefficient, (a, b))] of (c O + (c O)^†) / scale, c = phase,
        with O^† written out (not reduced): exactly hermitian, not only up
        to total derivatives and commutators of covariant derivatives."""
        vector = {column: phase}
        for row, value in self.image(column).items():
            vector[row] = vector.get(row, 0) + sp.conjugate(phase) * value
        out = []
        for row in sorted(vector):
            value = simplified(vector[row] / scale)
            if value != 0:
                out.append((value, divmod(row, self.n_gauge)))
        return out


def _proportional(target, vector, domain):
    """r with target = r vector (sparse), or None."""
    if not vector or set(target) != set(vector):
        return None
    key = min(vector)
    ratio = target[key] / vector[key]
    if any(target[k] != ratio * value for k, value in vector.items()):
        return None
    return ratio


def _scale(vector):
    """A real number to divide the vector by, so that its leading entry is
    1 or I when possible."""
    lead = next(v for v in vector if v != 0)
    real, imaginary = sp.re(lead), sp.im(lead)
    return lead if imaginary == 0 else (imaginary if real == 0 else real)
