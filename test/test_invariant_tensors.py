import itertools
import random
import unittest

import basisgen as bg
from basisgen import smeft
from basisgen.explicit import SlotList
from basisgen.explicit_basis import slot_list_operators
from basisgen.gauge_structures import gauge_structures
from basisgen.invariant_tensors import (
    ADJOINT,
    ANTIFUNDAMENTAL,
    FUNDAMENTAL,
    _contract,
    candidates,
    special_unitary,
)
from basisgen.optional_sympy_import import sp
from basisgen.printers import LatexPrinter, TextPrinter, operator_expression

phi, phic, B, W, G = smeft.phi, smeft.phic, smeft.B, smeft.W, smeft.G
l, lc, q, qc = smeft.L(), smeft.Lc(), smeft.Q(), smeft.Qc()
u, uc, d, e, ec = smeft.u(), smeft.uc(), smeft.d(), smeft.e(), smeft.ec()

CASES = {
    "H4": [phi, phi, phic, phic],
    "H6": [phi] * 3 + [phic] * 3,
    "Weinberg": [l, l, phi, phi],
    "W3": [W] * 3,
    "G3": [G] * 3,
    "HHWW": [phi, phic, W, W],
    "qqll": [q, qc, l, lc],
    "qquu": [q, qc, u, uc],
    "qqqq": [q, q, qc, qc],
    "qqql": [q, q, q, l],
    "duql": [d, u, q, l],
    "lequ": [l, ec, q, uc],
    "quGH": [q, uc, phic, G],
    "qqGG": [q, qc, G, G],
    "W4": [W] * 4,
    "GGW": [G, G, W],
}


def slot_list(fields):
    return SlotList([(field, 0) for field in fields])


def adjoint_matrix(group, x):
    norm = (group.generators[0] ** 2).trace()
    return sp.Matrix(
        group.dimension,
        group.dimension,
        lambda a, b: (group.generators[a] * (x * group.generators[b] - group.generators[b] * x)).trace() / norm,
    )


def variation(group, kinds, components, x):
    """Change of the invariant form under psi -> (1 + x) psi on all slots."""
    adjoint = adjoint_matrix(group, x)
    positions = sorted(kinds)
    out = {}
    for key, value in components.items():
        for k, position in enumerate(positions):
            kind = kinds[position]
            size = group.dimension if kind == ADJOINT else group.n
            for new in range(size):
                if kind == FUNDAMENTAL:
                    entry = x[key[k], new]  # c_j x_jk
                elif kind == ANTIFUNDAMENTAL:
                    entry = -x[new, key[k]]  # -c^i x_ki
                else:
                    entry = adjoint[key[k], new]
                if entry != 0:
                    image = key[:k] + (new,) + key[k + 1:]
                    out[image] = out.get(image, 0) + value * entry
    return {key: v for key, v in out.items() if sp.simplify(v) != 0}


def on_matrix_units(group, kinds, components):
    """Components on the T^A turned into components on matrix units: each
    adjoint index A becomes (i, j) with weight (T^A)_ji / tr(T^A T^A), and
    (N - 1, N - 1) is left out."""
    n = group.n
    units = [(i, j) for i in range(n) for j in range(n) if (i, j) != (n - 1, n - 1)]
    for k, position in enumerate(sorted(kinds)):
        if kinds[position] != ADJOINT:
            continue
        out = {}
        for key, value in components.items():
            generator = group.generators[key[k]]
            for i, j in units:
                if generator[j, i] != 0:
                    new = key[:k] + ((i, j),) + key[k + 1:]
                    out[new] = out.get(new, 0) + value * generator[j, i] / group.norm
        components = out
    components = {key: sp.expand(value) for key, value in components.items()}
    return {key: value for key, value in components.items() if value != 0}


class TestNamedTensors(unittest.TestCase):
    def test_invariance(self):
        for n, kinds in [
            (2, {0: FUNDAMENTAL, 1: FUNDAMENTAL, 2: ADJOINT}),
            (2, {0: ADJOINT, 1: ADJOINT, 2: ADJOINT}),
            (3, {0: FUNDAMENTAL, 1: ANTIFUNDAMENTAL, 2: ADJOINT, 3: ADJOINT}),
            (3, {0: FUNDAMENTAL, 1: FUNDAMENTAL, 2: FUNDAMENTAL}),
            (3, {0: ADJOINT, 1: ADJOINT, 2: ADJOINT}),
        ]:
            group = special_unitary(n)
            for candidate in candidates(n, kinds)[:6]:
                components = candidate.components(kinds)
                for x in group.generators:
                    with self.subTest(n=n, candidate=candidate):
                        self.assertEqual(variation(group, kinds, components, x), {})

    def test_matrix_units(self):
        for n, kinds in [
            (2, {0: ADJOINT, 1: ADJOINT, 2: ADJOINT, 3: ADJOINT}),
            (2, {0: FUNDAMENTAL, 1: ANTIFUNDAMENTAL, 2: ADJOINT, 3: ADJOINT}),
            (3, {0: ADJOINT, 1: ADJOINT, 2: ADJOINT, 3: ADJOINT}),
            (3, {0: FUNDAMENTAL, 1: FUNDAMENTAL, 2: FUNDAMENTAL, 3: ADJOINT}),
            (3, {0: FUNDAMENTAL, 1: ANTIFUNDAMENTAL, 2: FUNDAMENTAL,
                 3: ANTIFUNDAMENTAL, 4: ADJOINT}),
        ]:
            group = special_unitary(n)
            for candidate in candidates(n, kinds)[:12]:
                with self.subTest(n=n, candidate=candidate):
                    self.assertEqual(
                        candidate.components(kinds, matrix_units=True),
                        on_matrix_units(group, kinds, candidate.components(kinds)),
                    )

    def test_contraction(self):
        """The sparse contraction, with the labels that are not needed
        any more summed over as soon as possible, as the sum over all the
        values of the labels."""
        generator = random.Random(3)

        def tensor(rank):
            return {
                key: generator.randint(-3, 3)
                for key in itertools.product(range(3), repeat=rank)
                if generator.random() < 0.6
            }

        a, b, c, d = tensor(3), tensor(2), tensor(3), tensor(2)
        tensors = [(a, "xiy"), (b, "ij"), (c, "jyk"), (d, "kk")]
        for open_labels in ("x", "xj", "jx", ""):
            expected = {}
            for values in itertools.product(range(3), repeat=5):
                at = dict(zip("xiyjk", values))
                term = 1
                for components, labels in tensors:
                    term *= components.get(tuple(at[label] for label in labels), 0)
                key = tuple(at[label] for label in open_labels)
                expected[key] = expected.get(key, 0) + term
            result = _contract(tensors, list(open_labels), 1)
            with self.subTest(open_labels=open_labels):
                self.assertEqual(
                    {key: value for key, value in result.items() if value},
                    {key: value for key, value in expected.items() if value},
                )

    def test_named_tensors_span_the_invariants(self):
        for name, fields in CASES.items():
            named = gauge_structures(slot_list(fields))
            components = gauge_structures(slot_list(fields), named=False)
            with self.subTest(case=name):
                self.assertEqual(len(named), len(components))
                for structure in named:
                    for tensor in structure.factors:
                        self.assertIsNotNone(tensor.named)

    def test_names(self):
        def texts(name):
            return [str(g) for g in gauge_structures(slot_list(CASES[name]))]

        self.assertEqual(texts("H4"), ["δ_ki δ_lj", "(σ^I)_ki (σ^I)_lj"])
        self.assertEqual(texts("Weinberg"), ["ε_ij ε_kl", "ε_ik ε_jl"])
        self.assertEqual(texts("W3"), ["ε^IJK"])
        self.assertEqual(texts("G3"), ["f^ABC", "d^ABC"])
        self.assertEqual(texts("qquu"), ["δ_ba δ_dc δ_ji", "(T^A)_ba (T^A)_dc δ_ji"])
        self.assertEqual(texts("W4"), ["δ^IJ δ^KL", "δ^IK δ^JL", "δ^JK δ^IL"])
        # two adjoints on a line: f^ABC T^C, d^ABC T^C, not (T^A T^B)
        self.assertEqual(texts("HHWW"), ["δ_ji δ^IJ", "(σ^K)_ji ε^IJK"])
        self.assertEqual(texts("qqGG"), ["δ_ba δ^AB δ_ji", "(T^C)_ba f^ABC δ_ji", "(T^C)_ba d^ABC δ_ji"])
        self.assertEqual(texts("GGW"), [])

    def test_component_fallback(self):
        sextet = bg.Field(
            name="S",
            lorentz_irrep=bg.scalar,
            internal_irrep=bg.irrep("SU3", "2 0"),
            charges=[1],
        )
        (structure,) = gauge_structures(slot_list([sextet, sextet.conjugate]))
        (tensor,) = structure.factors
        self.assertIsNone(tensor.named)
        self.assertEqual(str(structure), "c1[a,b]")


class TestPrinters(unittest.TestCase):
    def operators(self, fields, printer):
        item = slot_list_operators(slot_list(fields))
        return [
            operator_expression(lorentz, gauge, printer)
            for lorentz in item.lorentz
            for gauge in item.gauge
        ]

    def test_text(self):
        texts = self.operators([q, qc, l, lc], TextPrinter())
        self.assertEqual(
            texts[:2],
            [
                "(Q̄[r,a,i] γ_μ P_L Q[p,a,i]) (l̄[t,j] γ^μ P_L l[s,j])",
                "(Q̄[r,a,j] γ_μ P_L Q[p,a,i]) (l̄[t,l] γ^μ P_L l[s,k]) "
                "(σ^I)_ji (σ^I)_lk",
            ],
        )
        (weinberg, _) = self.operators([l, l, phi, phi], TextPrinter())
        self.assertEqual(
            weinberg, "(l[p,i]^T C P_L l[r,j]) phi[s,k] phi[t,l] ε_ij ε_kl"
        )

    def test_latex(self):
        texts = self.operators([W, W, W], LatexPrinter())
        self.assertEqual(
            texts[0],
            "{W^{I}_{p}}{}_{\\mu \\nu} {W^{J}_{r}}{}^{\\mu}{}_{\\rho} "
            "{W^{K}_{s}}{}^{\\nu \\rho} \\epsilon^{IJK}",
        )


if __name__ == "__main__":
    unittest.main()
