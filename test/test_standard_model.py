from basisgen.eft import Operator, EFT
from basisgen.smeft import (
    sm_gauge_algebra, sm_scalars, sm_fermions, sm_field_classes, smeft,
    phi, phic, u, uc, B, W, G, GL, GR, BL, BR, WL, WR
)
from basisgen.weights import Weight

import unittest
from collections import Counter


class TestSMEFT(unittest.TestCase):
    def test_dimension_5_basis(self):
        invariants_by_dimension = {2: 1, 4: 14, 5: 16}

        for dimension, number_of_invariants in invariants_by_dimension.items():
            self.assertEqual(
                smeft(1).invariants(dimension).count(),
                number_of_invariants
            )

    def test_higgs_dimension_8_basis(self):
        higgs_only = EFT(sm_gauge_algebra, [phi, phic])

        invariants = EFT.Invariants({
            Operator(Counter({phic: 1, phi: 1})): {0: 1},

            Operator(Counter({phic: 2, phi: 2})): {0: 1, 2: 2, 4: 3},

            Operator(Counter({phic: 3, phi: 3})): {0: 1, 2: 2},

            Operator(Counter({phic: 4, phi: 4})): {0: 1}
        })

        self.assertEqual(
            higgs_only.invariants(8, verbose=False),
            invariants
        )

    def test_3_flavors(self):
        self.assertEqual(smeft(3).invariants(4).count(), 62)

    def test_one_model(self):
        """The same model gives the counting, in which the pairs of
        `Field.strength_tensors` take the place of the field strengths, and
        the explicit operators."""
        eft = smeft(1)
        pairs = EFT(
            sm_gauge_algebra,
            sm_scalars + [BL, BR, WL, WR, GL, GR] + sm_fermions(1)
        )
        self.assertEqual(eft.fields[2:5], [B, W, G])
        self.assertEqual(B.counting_fields(), [BL, BR])
        self.assertTrue(B.counting_fields()[1]._force_use_eom)
        for use_eom in (True, False):
            invariants = eft.invariants(6, use_eom=use_eom)
            expected = pairs.invariants(6, use_eom=use_eom)
            self.assertEqual(invariants, expected)
            self.assertEqual(str(invariants), str(expected))
            classes = sm_field_classes()
            self.assertEqual(
                invariants.show_by_classes(classes), expected.show_by_classes(classes)
            )
        self.assertEqual(str(eft.covariants(4)), str(pairs.covariants(4)))
        self.assertEqual(eft.explicit_operators(4).count(), 27)

    def test_operator_u_uc_GL_GR_D(self):
        operator = u(1) * uc(1) * GL * GR

        self.assertEqual(
            operator.invariants(8, ignore_lower_dimensions=True),
            {1: 3}
        )

    def test_off_shell_differentiation_has_no_duplicates(self):
        # D BL has two Lorentz irreps off shell; two copies must give each
        # unordered pair once.
        operator = Operator(Counter({BL: 2, BR: 1}))
        operators = list(operator.differentiate_fields(2, use_eom=False))
        self.assertEqual(len(operators), len(set(operators)))

    def test_covariants_higgs(self):
        covariants = EFT(sm_gauge_algebra, [phi, phic]).covariants(3)

        known_covariants = {
            (Weight([0, 0]), Weight([0, 0, 1]), (-0.5,)):
            Counter({(phic._to_operator(), 0): 1, (phi * phic**2, 0): 1}),

            (Weight([1, 1]), Weight([0, 0, 1]), (-0.5,)):
            Counter({(phic._to_operator(), 1): 1})
        }

        for key in known_covariants:
            self.assertEqual(
                covariants[key],
                known_covariants[key]
            )


if __name__ == '__main__':
    unittest.main()
