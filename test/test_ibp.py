import random
import unittest
from unittest import mock

import numpy as np

from basisgen import ibp, smeft
from basisgen.eft import EFT
from basisgen.explicit import SlotList
from basisgen.ibp import ContentReduction, Quotient
from basisgen.lorentz_structures import EpsilonPolicy, lorentz_structures
from basisgen.optional_sympy_import import sp
from basisgen.radicals import RADICALS

from test.lorentz4d import (
    count_4d_with_ibp,
    evaluate,
    random_slot_tensor,
    momentum_count_with_statistics,
    on_shell_count,
    v1_count_with_ibp,
    v1_on_shell_count,
)

phi, phic, B, W = smeft.phi, smeft.phic, smeft.B, smeft.W
l, lc, e, ec = smeft.L(), smeft.Lc(), smeft.e(), smeft.ec()


def count(operator, n_derivatives, **options):
    reduction = ContentReduction(operator, n_derivatives, **options)
    return sum(sector.multiplicity for sector in reduction.sectors())


class TestDivergence(unittest.TestCase):
    def test_leibniz(self):
        current_slots = SlotList([(phi, 0), (phic, 1)])
        (current,) = lorentz_structures(current_slots, free_index=True)

        def differentiated(position):
            derivatives = [0, 1]
            derivatives[position] += 1
            return SlotList(zip([phi, phic], derivatives))

        terms = current.divergence(differentiated)
        self.assertEqual(
            sorted((sign, str(term)) for sign, term in terms),
            [(1, "D_μ phi[p] D^μ phi*[r]"), (1, "phi[p] D_μ D^μ phi*[r]")],
        )

    def test_bianchi_terms_dropped(self):
        # J^mu = eps^{mu nu rho sigma} F_{nu rho} D_sigma phi: D_mu J^mu has
        # no D F term (Bianchi), only the one with D_mu D_sigma phi, which
        # vanishes by symmetry.
        current_slots = SlotList([(B, 0), (phi, 1)])
        currents = [
            c for c in lorentz_structures(current_slots, free_index=True)
            if c.n_epsilons
        ]
        self.assertEqual(len(currents), 1)

        def differentiated(position):
            derivatives = [0, 1]
            derivatives[position] += 1
            return SlotList(zip([B, phi], derivatives))

        self.assertEqual(currents[0].divergence(differentiated), [])


class TestBianchi(unittest.TestCase):
    def test_relations_vanish_in_4d(self):
        slot_list = SlotList([(B, 1), (B, 1), (phi, 0)])
        rng = np.random.default_rng(0)
        tensors = {s.position: random_slot_tensor(s, rng, 4) for s in slot_list}
        relations = [
            relation
            for structure in lorentz_structures(slot_list)
            for relation in structure.bianchi_relations()
        ]
        self.assertTrue(relations)
        for relation in relations:
            value = sum(sign * evaluate(term, tensors) for sign, term in relation)
            self.assertTrue(np.allclose(value, 0))

    def test_field_strength_kinetic_terms(self):
        # (D^mu W_mu nu)^2 only: (D_rho W_mu nu)^2 and its dual reduce by
        # Bianchi and IBP in d dimensions
        self.assertEqual(count(W**2, 2), 1)
        self.assertEqual(count(B**2, 4), 1)


class TestGreensBasis(unittest.TestCase):
    def test_higgs(self):
        # O_H, O_H□, O_HD, O'_HD, O''_HD, O_DH of the d = 6 Green's basis
        self.assertEqual(count(phi**3 * phic**3, 0), 1)
        self.assertEqual(count(phi**2 * phic**2, 2), 4)
        self.assertEqual(count(phi * phic, 4), 1)
        higgs = EFT(smeft.sm_gauge_algebra, [phi, phic])
        basis = higgs.explicit_operators(6, ibp=True, ignore_lower_dimension=True)
        self.assertEqual(basis.count(), 6)

    def test_without_statistics(self):
        # Distinguishable fields: phi1 phi1* phi2 phi2* D^2 has 10 - 4 = 6
        # Lorentz structures modulo IBP (n_f = 1 gauge structures: 2)
        reduction = ContentReduction(phi**2 * phic**2, 2, reduce_statistics=False)
        (sector,) = reduction.sectors()
        self.assertEqual(sector.multiplicity, 6 * 2)


class TestQuotients(unittest.TestCase):
    def test_same_representatives_as_projectors(self):
        # one-row and one-column shapes by quotients, (2, 1) by projectors
        G, q, qc, u, uc, d = (
            smeft.G, smeft.Q(), smeft.Qc(), smeft.u(), smeft.uc(), smeft.d()
        )
        for operator, n, flavors in [
            (phi**2 * phic**2, 2, None),
            (W**3, 2, None),
            (G**3, 1, None),
            (G**2 * phi * phic, 2, None),
            (q * qc * G, 2, None),
            (l**2 * lc**2, 0, 2),
            (e * ec * phi * phic, 1, 3),
            (q**3 * l, 0, 3),
            (q**2 * qc**2, 0, 3),
            (u * uc * d * smeft.dc(), 0, 2),
        ]:
            reduction = ContentReduction(operator, n)
            with self.subTest(operator=str(operator), n=n, flavors=flavors):
                self.assertEqual(
                    [(s.shapes, s.representatives) for s in reduction.sectors(flavors)],
                    [(s.shapes, s.representatives)
                     for s in reduction.sectors(flavors, use_projectors=True)],
                )

    def test_larger_fields(self):
        """Over a field that contains the default one, the quotient is
        the default one with its numbers converted (hermitian conjugates
        need i; other tensors, square roots): the same as the reduction
        done over the larger field."""
        G, q = smeft.G, smeft.Q()
        for operator, n, flavors in [
            (phi**2 * phic**2, 2, None),
            (W**3, 2, None),
            (G**2 * phi * phic, 2, None),
            (l**2 * lc**2, 0, 2),
            (q**3 * l, 0, 3),
        ]:
            reduction = ContentReduction(operator, n)
            for sector in reduction.sectors(flavors):
                default = reduction.quotient(sector.shapes)
                if default is None:  # a shape with more than one row and column
                    continue
                self.assertEqual(default.domain, sp.QQ)
                for domain in (sp.QQ_I, RADICALS):
                    with self.subTest(operator=str(operator), shapes=sector.shapes, domain=str(domain)):
                        converted = reduction.quotient(sector.shapes, domain)
                        self.assertIs(converted, reduction.quotient(sector.shapes, domain))
                        with mock.patch("basisgen.ibp._contains", return_value=False):
                            direct = ContentReduction(operator, n).quotient(sector.shapes, domain)
                        self.assertEqual(converted.domain, domain)
                        self.assertEqual(converted.kept, direct.kept)
                        self.assertEqual(converted.kept, default.kept)
                        self.assertEqual(converted.rows, direct.rows)
                        self.assertTrue(all(
                            domain.of_type(value) for row in converted.rows.values() for value in row.values()
                        ))

    def test_converted_quotient(self):
        half = sp.QQ(1, 2)
        relations = [{0: sp.QQ(1), 1: half, 3: sp.QQ(-2)}, {1: sp.QQ(1), 2: sp.QQ(3)}]
        quotient = Quotient(relations, 4, sp.QQ)
        self.assertIs(quotient.converted(sp.QQ), quotient)
        for domain in (sp.QQ_I, RADICALS):
            other = quotient.converted(domain)
            direct = Quotient(
                [{column: domain.convert_from(value, sp.QQ) for column, value in relation.items()}
                 for relation in relations],
                4, domain,
            )
            self.assertEqual((other.domain, other.kept, other.rows), (domain, direct.kept, direct.rows))
            vector = {3: domain.from_sympy(sp.I), 2: domain.one, 0: domain.from_sympy(sp.Rational(1, 3))}
            self.assertEqual(other.reduce(vector), direct.reduce(vector))
            self.assertTrue(set(other.reduce(vector)) <= set(other.kept))


class TestRationalForm(unittest.TestCase):
    """Relations over Q(i) that are rational up to phases of the columns
    are reduced over Q: with the same result."""

    def relations(self, generator, phases, n_relations, fill=0.5):
        out = []
        units = [sp.QQ_I(1, 0), sp.QQ_I(0, 1), sp.QQ_I(-1, 0), sp.QQ_I(0, -1)]
        for _ in range(n_relations):
            unit = generator.choice(units)
            relation = {
                column: unit * units[phase] * sp.QQ_I(sp.QQ(generator.randint(-4, 4), generator.randint(1, 3)), 0)
                for column, phase in enumerate(phases) if generator.random() < fill
            }
            out.append({column: value for column, value in relation.items() if value})
        return out

    def general(self, relations, size):
        with mock.patch.object(ibp, "_column_phases", return_value=None) as phases:
            out = Quotient(relations, size, sp.QQ_I)
        phases.assert_called_once()
        return out

    def test_as_over_the_gaussian_rationals(self):
        generator = random.Random(4)
        for case in range(30):
            size = generator.randint(1, 9)
            phases = [generator.randint(0, 1) for _ in range(size)]
            relations = self.relations(generator, phases, generator.randint(1, 7))
            relations = [relation for relation in relations if relation]
            if not relations:
                continue
            with self.subTest(case=case):
                found = ibp._column_phases(relations)
                self.assertIsNotNone(found)
                with mock.patch.object(
                    Quotient, "_reduce_rational", autospec=True,
                    side_effect=Quotient._reduce_rational,
                ) as reduce:
                    quotient = Quotient(relations, size, sp.QQ_I)
                reduce.assert_called_once()
                expected = self.general(relations, size)
                self.assertEqual(quotient.rows, expected.rows)
                self.assertEqual(quotient.kept, expected.kept)
                for row in quotient.rows.values():
                    for value in row.values():
                        self.assertEqual(sp.QQ_I.of_type(value), True)
                # the relations vanish in the quotient
                for relation in relations:
                    self.assertEqual(quotient.reduce(relation), {})

    def test_phases(self):
        i, one = sp.QQ_I(0, 1), sp.QQ_I(1, 0)
        # the phases of the columns of a relation, relative to each other
        self.assertEqual(ibp._column_phases([{0: one, 3: 2 * i}]), {0: 0, 3: 1})
        self.assertEqual(ibp._column_phases([{0: i, 3: -i}, {1: one}]), {0: 0, 3: 0, 1: 0})
        phases = ibp._column_phases([{0: one, 1: i}, {2: i, 3: i}, {1: i, 2: i / 2}])
        self.assertEqual([phases[0] ^ phases[n] for n in range(4)], [0, 1, 1, 1])
        # relations that are not rational up to phases
        self.assertIsNone(ibp._column_phases([{0: one, 1: one + i}]))
        self.assertIsNone(ibp._column_phases([{0: one, 1: i}, {0: one, 1: one}]))
        self.assertIsNone(
            ibp._column_phases([{0: one, 1: i}, {1: one, 2: one}, {2: i, 0: -i}])
        )

    def test_other_relations(self):
        """Without such phases, the relations are reduced as before."""
        i, one = sp.QQ_I(0, 1), sp.QQ_I(1, 0)
        relations = [{0: one, 1: i, 2: one}, {0: one, 1: one}]
        with mock.patch.object(Quotient, "_reduce_rational") as reduce:
            quotient = Quotient(relations, 3, sp.QQ_I)
        reduce.assert_not_called()
        self.assertEqual(quotient.kept, [0])
        for relation in relations:
            self.assertEqual(quotient.reduce(relation), {})
        # and over the other fields, the phases are not looked for
        with mock.patch.object(ibp, "_column_phases") as phases:
            Quotient([{0: sp.QQ(1), 1: sp.QQ(2)}], 2, sp.QQ)
        phases.assert_not_called()


class TestAgainstOracles(unittest.TestCase):
    """4D counts modulo IBP: with our relations, without them (momentum
    space), and from v1."""

    def check(self, operator, n_derivatives, v1=True):
        ours = count_4d_with_ibp(operator, n_derivatives)
        self.assertEqual(ours, momentum_count_with_statistics(operator, n_derivatives))
        if v1:
            self.assertEqual(ours, v1_count_with_ibp(operator, n_derivatives))

    def test_contents(self):
        for operator, n in [
            (phi**2 * phic**2, 4),
            (W**2, 2),
            (B * phi * phic, 2),
            (l * lc * phi * phic, 1),
            (e * ec * B, 1),
            (l * lc, 3),
            (W**2 * phi * phic, 2),
        ]:
            with self.subTest(operator=str(operator), n=n):
                self.check(operator, n)

    def test_field_strengths_cubed_with_derivatives(self):
        for operator, expected in [(W**3, 4), (B**3, 0), (B * W**2, 4)]:
            with self.subTest(operator=str(operator)):
                self.check(operator, 2)
                self.assertEqual(count_4d_with_ibp(operator, 2), expected)

    def smeft_dimension_6(self, flavors):
        """(off shell, on shell): the numbers of independent operators of
        the SMEFT at dimension 6 in 4D, modulo total derivatives and, on
        shell, the equations of motion (an operator and its hermitian
        conjugate count as two). Each field content against v1."""
        off_shell = on_shell = 0
        for operator in smeft.smeft(flavors).operators(6):
            if not operator.content or not operator.is_neutral:
                continue
            n = 6 - operator.dimension
            if abs(n - round(n)) > 1e-9:
                continue
            n = round(n)
            with self.subTest(operator=str(operator)):
                ours = count_4d_with_ibp(operator, n)
                self.assertEqual(ours, v1_count_with_ibp(operator, n))
                off_shell += ours
                ours = on_shell_count(operator, n, epsilon_policy=EpsilonPolicy.EVERYWHERE)
                self.assertEqual(ours, v1_on_shell_count(operator, n))
                on_shell += ours
        return off_shell, on_shell

    def test_smeft_dimension_6(self):
        # on shell: the Hilbert series, arXiv:1512.03433; off shell: the 81
        # redundant operators of the Green's basis (8 bosonic, 73 with
        # fermions: the count of arXiv:2112.12724) besides these 84
        self.assertEqual(self.smeft_dimension_6(1), (84 + 81, 84))

    def test_smeft_dimension_6_three_flavors(self):
        # on shell: arXiv:1512.03433 (2499 that conserve baryon number, and
        # 273 that do not with their conjugates); off shell: from v1 only
        self.assertEqual(self.smeft_dimension_6(3), (3710, 3045))


if __name__ == "__main__":
    unittest.main()
