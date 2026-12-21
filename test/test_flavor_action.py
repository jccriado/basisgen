"""The flavor symmetry of the coefficients (format 0.2), checked in 4D.

An operator C . O = sum_f C_f O[f] of a class without derivatives (no
total derivatives: the comparisons are exact) is evaluated as a polynomial
in the field components: a tensor with one (flavor, component) axis per
slot, (anti)symmetrized over the slots of identical bosons (fermions), the
fermions in slot order (Grassmann signs). Then:

- the action of a permutation g on a flavor tensor is the place action,
  (g.C)_{j_1...j_k} = C_{j_g(1)...j_g(k)} (D1): with it, every invariant
  is non-zero in each shape it is kept in, P_lambda X . O != 0, and
  `complete` says whether X . O = (P_S X) . O for a general X; with the
  inverse action the latter fails;
- (the structures' symmetrizers are e^ = sum_g c_g g^-1,
  `statistics_reduction.structure_symmetrizer`: with e itself the kept
  [2, 2] structure eps_ab eps_cd of four doublets, antisymmetric in each
  row, would vanish with the place action.)
"""

import itertools
import unittest
import warnings

import numpy as np

from basisgen import EFT, Field, algebra, boson, irrep, scalar
from basisgen.lorentz_structures import EpsilonPolicy
from basisgen.reality import RealFieldWarning
from basisgen.serialization import field_gauge_keys, parse_exact, to_document, validate
from basisgen.standard_model import smeft
from basisgen.statistics_reduction import young_symmetrizer
from basisgen.invariants import hook_product

from test.feynrules_eval import C_MATRIX, EPS4, METRIC, PROJ, gamma_product


def _sign(permutation):
    return (-1) ** sum(
        permutation[i] > permutation[j] for i, j in itertools.combinations(range(len(permutation)), 2)
    )


class OpenEvaluator:
    """Operators of a document as tensors with one open component axis per
    slot (spin, then gauge in factor order)."""

    def __init__(self, doc):
        self.doc = doc
        self.fields = {f["name"]: f for f in doc["model"]["fields"]}
        self.reps = {r["id"]: r for r in doc["model"]["representations"]}
        self.factor_order = [f["id"] for f in doc["model"]["gauge"]["factors"]]

    def gauge_keys(self, field):
        """[(factor, or representation of a joint index; dimension)]"""
        return [
            (key, self.reps[index_type.rstrip("*")]["dimension"])
            for key, index_type in field_gauge_keys(self.fields[field], self.reps)
        ]

    def gauge_dims(self, field):
        return [dimension for _, dimension in self.gauge_keys(field)]

    def component_dimension(self, field):
        fermion = self.fields[field]["statistics"] == "fermion"
        return int(np.prod([4] * fermion + self.gauge_dims(field)))

    def monomial(self, monomial):
        """The tensor of a monomial, axes: the slots' components in slot
        order (fermions reordered into slot order with their sign)."""
        slots = monomial["slots"]
        operands, subscripts = [], []
        letters = iter(itertools.chain(
            "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ",
            (chr(c) for c in range(0x3B1, 0x3C9)),
            (chr(c) for c in range(0x410, 0x44F)),
        ))
        names = {}

        def letter(key):
            if key not in names:
                names[key] = next(letters)
            return names[key]

        spins = {}
        order = []
        for n, bilinear in enumerate(monomial["bilinears"]):
            spins[bilinear["left"]] = ("S", n, "l")
            spins[bilinear["right"]] = ("S", n, "r")
            order += [bilinear["left"], bilinear["right"]]
        out = ""
        for position, slot in enumerate(slots):
            if slot.get("derivatives") or slot.get("indices"):
                raise ValueError("only classes without derivatives or vector indices")
            field = self.fields[slot["field"]]
            gauge = slot.get("gauge", {})
            axes = []
            if position in spins:
                axes.append((4, spins[position]))
            for key, dimension in self.gauge_keys(slot["field"]):
                axes.append((dimension, ("G", gauge[key])))
            # an identity per axis, chiral projectors on the spin axis
            for k, (dimension, key) in enumerate(axes):
                value = np.eye(dimension, dtype=complex)
                if key[0] == "S" and field["lorentz"] in ("spinor_L", "spinor_R"):
                    chirality = field["lorentz"][-1]
                    if slot["conjugate"]:
                        value = PROJ["R" if chirality == "L" else "L"].T.copy()
                    else:
                        value = PROJ[chirality].copy()
                open_key = ("O", position, k)
                operands.append(value)
                subscripts.append(letter(key) + letter(open_key))
                out += letter(open_key)
        for n, bilinear in enumerate(monomial["bilinears"]):
            k = len(bilinear["gamma"])
            projector = PROJ[bilinear["projector"]]
            gamma = gamma_product(k)
            if "other_projector" in bilinear:  # P_Y next to the other field
                other = PROJ[bilinear["other_projector"]]
                if bilinear["kind"] == "Cbar":
                    gamma = np.einsum("...ab,bc->...ac", gamma, other)
                else:
                    gamma = np.einsum("ab,...bc->...ac", other, gamma)
            if bilinear["kind"] == "Cbar":
                matrix = np.einsum("ab,...bc->...ac", projector, gamma)
            else:
                matrix = np.einsum("...ab,bc->...ac", gamma, projector)
            if bilinear["kind"] == "C":
                matrix = np.einsum("ab,...bc->...ac", C_MATRIX, matrix)
            if bilinear["kind"] == "Cbar":
                matrix = np.einsum("...ab,bc->...ac", matrix, C_MATRIX)
            lorentz = "".join(letter(("L", g, n, i)) for i, g in enumerate(bilinear["gamma"]))
            operands.append(matrix)
            subscripts.append(lorentz + letter(("S", n, "l")) + letter(("S", n, "r")))
        for n, epsilon in enumerate(monomial["epsilons"]):
            operands.append(EPS4)
            subscripts.append("".join(letter(("E", n, i)) for i in range(4)))
        # Lorentz labels: contract pairs with the inverse metric
        ends = {}
        for n, bilinear in enumerate(monomial["bilinears"]):
            for i, g in enumerate(bilinear["gamma"]):
                ends.setdefault(g, []).append(("L", g, n, i))
        for n, epsilon in enumerate(monomial["epsilons"]):
            for i, g in enumerate(epsilon):
                ends.setdefault(g, []).append(("E", n, i))
        for label, pair in ends.items():
            assert len(pair) == 2, label
            operands.append(np.linalg.inv(METRIC))
            subscripts.append(letter(pair[0]) + letter(pair[1]))
        tensors = self.doc["tensors"]
        for entry in monomial["gauge"]:
            tensor = tensors[entry["tensor"]]
            dims = [self.reps[t.rstrip("*")]["dimension"] for t in tensor["indices"]]
            array = np.zeros(dims, dtype=complex)
            for key, value in tensor["components"]:
                array[tuple(key)] = complex(parse_exact(value))
            operands.append(array)
            subscripts.append("".join(letter(("G", label)) for label in entry["indices"]))
        value = np.einsum(",".join(subscripts) + "->" + out, *operands, optimize="greedy")
        shape = [self.component_dimension(slot["field"]) for slot in slots]
        value = value.reshape(shape)
        # Grassmann order: the product is in bilinear order
        fermions = sorted(order)
        sign = _sign([fermions.index(p) for p in order])
        return sign * value

    def operator(self, op):
        total = 0
        for term in op["terms"]:
            total = total + complex(parse_exact(term["factor"])) * self.monomial(term["monomial"])
        return total

    def polynomial(self, op, flavor_tensor):
        """The (anti)symmetrized coefficient tensor of sum_f X_f O[f]:
        axes (flavor, component) per slot."""
        slots = op["terms"][0]["monomial"]["slots"]
        value = self.operator(op)
        indices = op["coefficient"]["indices"]
        n = len(slots)
        # X with one axis per slot (dimension 1 for slots without flavor)
        shape = []
        for slot in slots:
            shape.append(self.fields[slot["field"]]["flavors"] if "flavor" in slot else 1)
        order = [indices.index(slot["flavor"]) for slot in slots if "flavor" in slot]
        x = np.transpose(flavor_tensor, order) if order else flavor_tensor
        x = x.reshape(shape)
        full = np.einsum(
            x, list(range(n)), value, list(range(n, 2 * n)),
            [k for p in range(n) for k in (p, n + p)],
        )
        full = full.reshape([s * c for s, c in zip(shape, value.shape)])
        # (anti)symmetrize over identical slots
        groups = {}
        for position, slot in enumerate(slots):
            groups.setdefault((slot["field"], slot["conjugate"]), []).append(position)
        for (field, _), positions in groups.items():
            if len(positions) < 2:
                continue
            fermion = self.fields[field]["statistics"] == "fermion"
            total = 0
            for permutation in itertools.permutations(range(len(positions))):
                axes = list(range(n))
                for k, p in enumerate(positions):
                    axes[p] = positions[permutation[k]]
                total = total + (_sign(permutation) if fermion else 1) * np.transpose(full, axes)
            full = total
        return full


def act(flavor_tensor, labels, group, permutation, inverse=False):
    """g . C on the axes of `group` (labels of `labels`), by places:
    (g.C)_{j_1...j_k} = C_{j_g(1)...j_g(k)} (or the inverse action)."""
    if inverse:
        inverted = [0] * len(permutation)
        for i, p in enumerate(permutation):
            inverted[p] = i
        permutation = inverted
    axes = list(range(flavor_tensor.ndim))
    positions = [labels.index(label) for label in group]
    # out[j] = C[x] with x_{positions[t]} = j_{positions[g(t)]}
    inverse_permutation = [0] * len(permutation)
    for t, g in enumerate(permutation):
        inverse_permutation[g] = t
    for t, position in enumerate(positions):
        axes[position] = positions[inverse_permutation[t]]
    return np.transpose(flavor_tensor, axes)


def project(flavor_tensor, symmetry, labels, inverse=False):
    """P_S X = sum over the kept shape tuples of the products of the
    groups' e / hooks."""
    total = 0
    for shapes in symmetry["shapes"]:
        value = flavor_tensor
        for group, shape in zip(symmetry["groups"], shapes):
            shape = tuple(shape)
            value = sum(
                coefficient * act(value, labels, group, permutation, inverse)
                for permutation, coefficient in young_symmetrizer(shape).items()
            ) / hook_product(shape)
        total = total + value
    return total


def random_tensor(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def q3l_document(n_flavors):
    sm = smeft(n_flavors)

    def keep(operator):
        names = sorted((f.name, f.is_conjugate, k) for f, k in operator.content.items())
        return names == [("Q", False, 3), ("l", False, 1)]

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        basis = sm.explicit_operators(
            6, ibp=True, content_filter=keep, epsilon_policy=EpsilonPolicy.MATCHMAKER,
            max_gamma_rank=3,
        )
    return to_document(basis)


def doublet_document():
    """phi^4 of an SU(2) doublet with two flavors: a [2, 2] structure."""
    phi = Field("phi", scalar, irrep("SU2", "1"), [0], boson, 1, number_of_flavors=2)
    eft = EFT(algebra("SU2"), [phi])
    with warnings.catch_warnings():
        # phi without its conjugate, on purpose: only its flavor structure is used
        warnings.simplefilter("ignore", RealFieldWarning)
        basis = eft.explicit_operators(
            4, ibp=True, content_filter=lambda operator: sum(operator.content.values()) == 4
        )
    return to_document(basis)


class TestFlavorAction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.docs = {"Q3l": q3l_document(2), "Q3l_3": q3l_document(3), "phi4": doublet_document()}

    def operators(self, name):
        doc = self.docs[name]
        for cls in doc["classes"]:
            for op in cls["operators"]:
                yield op

    def check(self, name, seed=0):
        """[(operator, complete, X.O == (P_S X).O, every kept shape
        non-zero)], the last two with the place action and then with the
        inverse action."""
        doc = self.docs[name]
        self.assertEqual(validate(doc), [])
        evaluator = OpenEvaluator(doc)
        rng = np.random.default_rng(seed)
        out = []
        for op in self.operators(name):
            coefficient = op["coefficient"]
            labels = coefficient["indices"]
            slots = op["terms"][0]["monomial"]["slots"]
            flavors = {s["flavor"]: evaluator.fields[s["field"]]["flavors"] for s in slots if "flavor" in s}
            x = random_tensor(rng, [flavors[label] for label in labels])
            general = evaluator.polynomial(op, x)
            scale = np.abs(general).max()
            row = [coefficient["name"], coefficient["symmetry"]["complete"]]
            for inverse in (False, True):
                projected = evaluator.polynomial(
                    op, project(x, coefficient["symmetry"], labels, inverse)
                )
                values = []
                for shapes in coefficient["symmetry"]["shapes"]:
                    single = dict(coefficient["symmetry"], shapes=[shapes])
                    value = evaluator.polynomial(op, project(x, single, labels, inverse))
                    values.append(np.abs(value).max() > 1e-9 * scale)
                row += [np.allclose(general, projected, atol=1e-9 * scale), all(values)]
            out.append(tuple(row))
        return out

    def test_q3l(self):
        """Q^3 l: complete invariants are exact with a general X, incomplete
        ones are not; every kept shape is non-zero with the place action,
        and not with the inverse action."""
        for name in ("Q3l", "Q3l_3"):
            with self.subTest(name):
                results = self.check(name)
                for op, complete, equal, nonzero, _, _ in results:
                    self.assertEqual(complete, equal, op)
                    self.assertTrue(nonzero, op)
                self.assertTrue(any(complete for _, complete, *_ in results))
                self.assertTrue(any(not complete for _, complete, *_ in results))
                # the inverse action does not give the complete invariants'
                # identity
                self.assertFalse(all(
                    equal for _, complete, _, _, equal, _ in results if complete
                ))

    def test_doublets(self):
        """phi^4 of doublets (bosons): the [2, 2] structures."""
        results = self.check("phi4")
        self.assertTrue(results)
        for op, complete, equal, nonzero, _, _ in results:
            self.assertEqual(complete, equal, op)
            self.assertTrue(nonzero, op)


if __name__ == "__main__":
    unittest.main()
