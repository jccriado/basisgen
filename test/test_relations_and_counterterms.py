"""4D bases and counterterms: the sampling of the 4D relations, the
counterterm bases and their documents."""

import itertools
import time
import unittest

import numpy as np

import basisgen as bg
from basisgen import four_dimensions


class TestSampling(unittest.TestCase):
    def test_symmetric_random(self):
        """Independent random components, one for each multiset of the
        symmetric indices, the free indices left as they are."""
        rng = np.random.default_rng(0)

        def random(shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)

        tensor = four_dimensions.symmetric_random(random, 3, 3, before=1, after=1)
        self.assertEqual(tensor.shape, (3,) + (4,) * 5)
        for permutation in itertools.permutations([2, 3, 4]):
            order = [0, 1, *permutation, 5]
            np.testing.assert_array_equal(tensor, np.transpose(tensor, order))
        # C(3 + 3, 3) = 20 independent components
        self.assertEqual(len(np.unique(tensor[0, 0, ..., 0])), 20)
        self.assertEqual(four_dimensions.symmetric_random(random, 2, 0).shape, (2,))

    def test_many_derivatives_on_one_field(self):
        """The off-shell 4D basis of a real scalar at dimension 10 (s^2 D^8:
        8 derivatives on one field) is fast, and agrees with the counting."""
        s = bg.Field("s", bg.scalar)
        eft = bg.EFT(None, [s])
        start = time.perf_counter()
        basis = eft.green_basis_4D(10)
        counts = basis.count(by_class=True)
        self.assertLess(time.perf_counter() - start, 30)
        self.assertEqual(counts, dict(eft.invariants(10, on_shell=False).count(by_class=True)))
        self.assertEqual(basis.count(), 40)

    def test_samples_from_the_singlets(self):
        """The number of samples follows the 4D singlets, not the number of
        d-dimensional structures."""
        psi = bg.Field("psi", bg.Dirac_spinor, charges=[-1])
        B = bg.Field("B", bg.field_strength)
        eft = bg.EFT(None, [psi, psi.conjugate, B])
        seen = []
        original = four_dimensions.exact_values

        def spy(structures, slot_list, samples, *args, **kwargs):
            seen.append((len(structures), four_dimensions.lorentz_singlets(slot_list), samples))
            return original(structures, slot_list, samples, *args, **kwargs)

        four_dimensions.exact_values = spy
        try:
            basis = eft.green_basis_4D(7, content_filter=psi**2 * psi.conjugate**2)
            self.assertEqual(basis.count(), 17)
        finally:
            four_dimensions.exact_values = original
        self.assertTrue(any(structures > singlets + 8 for structures, singlets, _ in seen))
        for structures, singlets, samples in seen:
            self.assertEqual(samples, min(structures, singlets) + 8)

    def test_repr(self):
        """The repr and `count(by_class=True)` have the classes with
        operators (as `invariants`)."""
        V = bg.Field("V", bg.vector)
        basis = bg.EFT(None, [V]).on_shell_basis(4)
        self.assertEqual(repr(basis), "<FourDimensionalBasis (on shell): 2 operators in 2 classes>")
        self.assertEqual(len(basis.count(by_class=True)), 2)
        self.assertEqual(basis.count(by_class=True), bg.EFT(None, [V]).invariants(4).count(by_class=True))


def su2_doublet_eft(*extra):
    G = bg.algebra("SU2")
    psi = bg.Field("psi", bg.L_spinor, bg.irrep(G, "1"))
    W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
    fields = [psi, psi.conjugate]
    for field in extra:
        fields += [field, field.conjugate]
    return bg.EFT(G, fields + [W])


def _sign(permutation):
    return (-1) ** sum(
        permutation[i] > permutation[j]
        for i, j in itertools.combinations(range(len(permutation)), 2)
    )


class TestChernSimons(unittest.TestCase):
    """eps f F A A is a total derivative: it is not in the counterterm bases."""

    def test_total_derivative(self):
        """Its 3-point (F -> dA - dA) and 4-point (F -> f A A) parts vanish
        on off-shell plane waves with momentum conservation, after Bose
        symmetrization; those of f F_mu nu A^mu A^nu do not."""
        rng = np.random.default_rng(3)

        def c(*shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)

        eps = np.zeros((4,) * 4)
        for permutation in itertools.permutations(range(4)):
            eps[permutation] = _sign(permutation)
        f = np.zeros((3,) * 3)
        for permutation in itertools.permutations(range(3)):
            f[permutation] = _sign(permutation)
        metric = np.diag([1.0, -1, -1, -1])
        momenta = [c(4), c(4)]
        momenta.append(-momenta[0] - momenta[1])
        polarizations, colors = c(3, 4), c(3, 3)

        def strength(i):
            return np.outer(momenta[i], polarizations[i]) - np.outer(polarizations[i], momenta[i])

        def odd(i, j, k):
            return np.einsum(
                "mnrs,mn,r,s,abc,a,b,c->", eps, strength(i), polarizations[j], polarizations[k],
                f, colors[i], colors[j], colors[k],
            )

        def even(i, j, k):
            return np.einsum(
                "mn,mp,nq,p,q,abc,a,b,c->", strength(i), metric, metric, polarizations[j],
                polarizations[k], f, colors[i], colors[j], colors[k],
            )

        permutations = list(itertools.permutations(range(3)))
        scale = sum(abs(odd(*p)) for p in permutations)
        self.assertGreater(scale, 1)
        self.assertLess(abs(sum(odd(*p) for p in permutations)), 1e-12 * scale)
        self.assertGreater(abs(sum(even(*p) for p in permutations)), 1e-3)
        e4, c4 = c(4, 4), c(4, 3)
        four = [
            np.einsum("mnrs,m,n,r,s,ade,abc,d,e,b,c->", eps, *e4[list(p)], f, f, *c4[list(p)])
            for p in itertools.permutations(range(4))
        ]
        self.assertLess(abs(sum(four)), 1e-12 * sum(map(abs, four)))

    def test_counts(self):
        """The 4D counterterms of SU(2) and SU(3) with a chiral fermion: the
        counting with vector fields minus the gauge invariants, plus the
        theta term (a gauge invariant that is a total derivative)."""
        G3 = bg.algebra("SU3")
        q = bg.Field("q", bg.L_spinor, bg.irrep(G3, "1 0"))
        gluon = bg.Field("G", bg.field_strength, bg.irrep(G3, "1 1"))
        for eft, algebra, d_count in [
            (su2_doublet_eft(), bg.algebra("SU2"), 6), (bg.EFT(G3, [q, q.conjugate, gluon]), G3, 8),
        ]:
            with self.subTest(eft=str(eft.fields)):
                basis = eft.counterterm_basis(4)
                self.assertEqual(basis.count(), d_count)
                (strength,) = [f for f in eft.fields if f.lorentz.is_field_strength]
                matter = [f for f in eft.fields if f is not strength]
                vector = bg.Field("V", bg.vector, strength.internal_irrep)
                with_vectors = bg.EFT(algebra, matter + [vector])
                expected = (
                    with_vectors.invariants(4, on_shell=False).count()
                    - eft.invariants(4, on_shell=False).count() + 1
                )
                four_d = eft.counterterm_basis(4, scheme="NDR").in_4D().count()
                self.assertEqual(four_d, expected)
                self.assertNotIn("ε^μνρσ ε^ABC", basis.to_text())

    def test_spurions(self):
        """At a generic spurion, eps f F A^(i) A^(i) is a total derivative too
        (removed) and eps f F A^(i) A^(j) of two spurions is not (kept); the
        identity limit maps it to zero."""
        from basisgen.counterterms import identity_limit

        chi = bg.Field("chi", bg.L_spinor, bg.irrep("SU2", "1"))
        eft = su2_doublet_eft(chi)
        spurions = eft.counterterm_basis(4, spurions=True)
        texts = {
            str(operator): str(items[0]) for (operator, n), items in spurions.items()
            if n == 0 and any(f.lorentz.is_field_strength for f in operator.content)
        }
        self.assertEqual(set(texts), {"W W_psi^2", "W W_chi^2", "W W_psi W_chi"})
        self.assertNotIn("ε^μνρσ", texts["W W_psi^2"] + texts["W W_chi^2"])
        self.assertIn("ε^μνρσ", texts["W W_psi W_chi"])
        reference = eft.counterterm_basis(4)
        limit = identity_limit(spurions, reference)
        images = {
            key[3]: image for key, image in limit.items() if str(key[0]) == "W W_psi W_chi"
        }
        self.assertEqual(len(images), 2)
        self.assertEqual(sorted(map(len, images.values())), [0, 1])


class TestCountertermOptions(unittest.TestCase):
    def test_without_reduction(self):
        """With ibp=False or reduce_statistics=False the raw operators are
        printed and written, as in green_basis."""
        eft = su2_doublet_eft()
        for options in ({"ibp": False}, {"reduce_statistics": False},
                        {"ibp": False, "spurions": True}):
            with self.subTest(**options):
                basis = eft.counterterm_basis(4, **options)
                self.assertIs(basis.options["hermiticity"], False)
                self.assertTrue(str(basis).startswith("== W"))
                self.assertTrue(basis.to_latex())
                document = basis.to_document()
                self.assertEqual(document.count(), basis.count())
                self.assertEqual(bg.Document(document).validate(), [])
        self.assertIs(eft.counterterm_basis(2).options["hermiticity"], True)

    def test_content_filter(self):
        from basisgen.counterterms import counterterm_basis, formal_gauge_fields

        eft = su2_doublet_eft()
        psi = eft.fields[0]
        (W_mu,), _ = formal_gauge_fields(eft)
        full = counterterm_basis(eft, 4)
        only = counterterm_basis(eft, 4, content_filter=lambda content: psi in content.content)
        self.assertEqual(
            only.count(by_class=True),
            {key: n for key, n in full.count(by_class=True).items() if psi in key[0].content},
        )
        self.assertEqual(only.count(), 1)
        listed = counterterm_basis(eft, 4, content_filter=[W_mu**2, W_mu**4])
        self.assertEqual(listed.count(), 4)
        with self.assertRaisesRegex(ValueError, "no gauge field"):
            counterterm_basis(eft, 4, content_filter=psi * psi.conjugate)

    def test_spurion_fields(self):
        from basisgen.counterterms import counterterm_basis

        eft = su2_doublet_eft()
        psi = eft.fields[0]
        default = counterterm_basis(eft, 4).count(by_class=True)
        for given in (["psi"], "psi", [psi], [psi.conjugate], ["psi*", psi]):
            with self.subTest(given=given):
                basis = counterterm_basis(eft, 4, spurion_fields=given)
                self.assertEqual(basis.count(by_class=True), default)
                self.assertEqual(basis.options["counterterms"]["spurions"], ["psi"])
        other = bg.Field("chi", bg.L_spinor, bg.irrep("SU2", "1"))
        for given, error in [
            (["chi"], "no field 'chi'"), ([other], "not a field of the EFT"),
            (["W"], "not a chiral fermion"), ([1], None),
        ]:
            with self.subTest(given=given):
                if error is None:
                    with self.assertRaises(TypeError):
                        counterterm_basis(eft, 4, spurion_fields=given)
                else:
                    with self.assertRaisesRegex(ValueError, error):
                        counterterm_basis(eft, 4, spurion_fields=given)
        dirac = bg.Field("e", bg.Dirac_spinor, charges=[-1])
        B = bg.Field("B", bg.field_strength)
        with self.assertRaisesRegex(ValueError, "not a chiral fermion"):
            counterterm_basis(bg.EFT(None, [dirac, dirac.conjugate, B]), 4, spurion_fields=[dirac])

    def test_several_abelian_factors(self):
        """A spurion field charged under one of two U(1)s: the gauge field is
        that U(1)'s, named after its boson, and the identity limit works."""
        from basisgen.counterterms import formal_gauge_fields, identity_limit

        chi = bg.Field("chi", bg.L_spinor, charges=[1, 0])
        psi = bg.Field("psi", bg.Dirac_spinor, charges=[0, 1])
        B1 = bg.Field("B1", bg.field_strength, charges=[0, 0])
        B2 = bg.Field("B2", bg.field_strength, charges=[0, 0])
        eft = bg.EFT(None, [chi, chi.conjugate, psi, psi.conjugate, B1, B2])
        basis = eft.counterterm_basis(4)
        self.assertEqual(
            basis.to_document()["options"]["counterterms"]["gauge_fields"],
            [{"name": "B1_mu", "factor": "U1_1"}],
        )
        spurions = eft.counterterm_basis(4, spurions=True)
        self.assertEqual(len(identity_limit(spurions, basis)), spurions.count())
        # the second U(1), with the bosons listed in the other order
        chi2 = bg.Field("chi", bg.L_spinor, charges=[0, 1])
        _, record = formal_gauge_fields(bg.EFT(None, [chi2, chi2.conjugate, B2, B1]))
        self.assertEqual(record, [{"name": "B1", "factor": "U1_2"}])
        # a combination of the two
        chi3 = bg.Field("chi", bg.L_spinor, charges=[1, 1])
        _, record = formal_gauge_fields(bg.EFT(None, [chi3, chi3.conjugate, B1, B2]))
        self.assertEqual(record, [
            {"name": "U1c1", "factor": None, "abelian_combination": {"U1_1": "1", "U1_2": "1"}}
        ])


if __name__ == "__main__":
    unittest.main()
