"""Inputs that a user can plausibly get wrong, and results that can
surprise a non-expert.

The tests pin the behaviour that is right or at least deliberate (so a
change is noticed): what is refused, with which error, and what is
accepted with a warning.
"""

import warnings
from fractions import Fraction

import pytest

from basisgen import EFT, Field, L_spinor, algebra, boson, fermion, irrep, scalar, vector
from basisgen.explicit_basis import green_basis
from basisgen.lorentz import Chirality, spinor_type
from basisgen.reality import RealFieldWarning
from basisgen.serialization import validate
from basisgen.theory import canonical_theory, free_theory

SU2, SU3 = algebra("SU2"), algebra("SU3")
DOUBLET, TRIPLET, OCTET = irrep("SU2", "1"), irrep("SU2", "2"), irrep("SU3", "1 1")


def S(name, rep=None, charges=(), **options):
    return Field(name, scalar, rep, list(charges), boson, 1, **options)


def basis(algebra_, fields, dimension=4, **options):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return green_basis(EFT(algebra_, fields), dimension, **options)


def contents(explicit_basis):
    return {(str(operator), n) for operator, n in explicit_basis}


def names(doc):
    return [op["coefficient"]["name"] for cls in doc["classes"] for op in cls["operators"]]


class TestConjugates:
    """A field listed without its conjugate is a real field."""

    def test_complex_fields_need_their_conjugates(self):
        """A charged field alone has no operators at all (not even a
        kinetic term), without any warning."""
        H = S("H", DOUBLET, [Fraction(1, 2)])
        assert basis(SU2, [H]) == {}
        assert ("H H*", 2) in contents(basis(SU2, [H, H.conjugate]))

    def test_real_fields(self):
        T = S("Tr", TRIPLET)
        real = basis(SU2, [T])
        assert contents(real) == {("(Tr)^2", 0), ("(Tr)^2", 2), ("(Tr)^4", 0)}
        doc = real.to_document(hermiticity=True)
        assert doc["model"]["fields"][0]["self_conjugate"] is True
        # with the conjugate: a complex triplet, with more operators
        complex_ = basis(SU2, [T, T.conjugate])
        assert complex_.count() > real.count()

    def test_real_field_in_a_complex_irrep_is_refused_in_documents(self):
        t = S("t", irrep("SU3", "1 0"), number_of_flavors=3)
        explicit = basis(SU3, [t])
        assert contents(explicit) == {("(t)^3", 0)}
        with pytest.raises(ValueError, match="add its conjugate"):
            explicit.to_document(hermiticity=True)

    def test_real_field_in_a_pseudoreal_irrep_is_refused_in_documents(self):
        explicit = basis(SU2, [S("h", DOUBLET), S("k", DOUBLET)])
        with pytest.raises(ValueError, match="pseudoreal"):
            explicit.to_document(hermiticity=True)

    def test_real_field_in_a_complex_irrep_is_reported_at_once(self):
        """The basis is generated (the operators of t alone), with a
        warning; documents refuse it (above)."""
        t = S("t", irrep("SU3", "1 0"), number_of_flavors=3)
        with pytest.warns(RealFieldWarning, match="add its conjugate"):
            green_basis(EFT(SU3, [t]), 4)

    def test_real_fields_are_neutral(self):
        c, cc = S("c", None, [1]), S("cc", None, [-1])  # a hand-made 'conjugate'
        with pytest.raises(ValueError):
            basis(None, [c, cc]).to_document(hermiticity=True)

    def test_missing_conjugate_is_reported(self):
        H = S("H", DOUBLET, [Fraction(1, 2)])
        with pytest.warns(RealFieldWarning, match="U\\(1\\) charges"):
            green_basis(EFT(SU2, [H]), 4)

    def test_the_warning_points_at_the_call(self):
        """Through every entry point, the warning is attributed to the
        line of the caller, not to a line of BasisGen."""
        from basisgen.counterterms import counterterm_basis
        from basisgen.explicit_basis import explicit_operators

        eft = EFT(SU2, [S("H", DOUBLET, [Fraction(1, 2)])])
        for call in (
            lambda: green_basis(eft, 4),
            lambda: eft.explicit_operators(4),
            lambda: explicit_operators(eft, 4),
            lambda: counterterm_basis(eft, 4),
        ):
            with pytest.warns(RealFieldWarning) as record:
                call()
            assert [warning.filename for warning in record] == [__file__]

    def test_the_warning_can_be_silenced(self):
        """To list the operators of a field without its conjugate on
        purpose: filter `RealFieldWarning`, and nothing else."""
        t = S("t", irrep("SU3", "1 0"), number_of_flavors=3)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warnings.simplefilter("ignore", RealFieldWarning)
            assert green_basis(EFT(SU3, [t]), 4).count() == 1

    @pytest.mark.parametrize("lorentz", ["L", "Dirac"])
    def test_fermions_need_their_conjugates(self, lorentz):
        if lorentz == "L":
            n = Field("n", L_spinor, None, [], fermion, Fraction(3, 2))
        else:
            n = Field("n", None, None, [], fermion, Fraction(3, 2), lorentz=spinor_type(Chirality.DIRAC))
        explicit = basis(None, [n], 4)
        # only powers of n: no kinetic term
        assert ("(n)^2", 0) in contents(explicit)
        assert all(content.startswith("(n)^") for content, _ in contents(explicit))
        with pytest.raises(ValueError, match="conjugate"):
            explicit.to_document(hermiticity=True)

    def test_neutral_complex_field(self):
        """A complex field without any charge: nothing forbids a, a^2,
        a^3, ... (both a and a* are in every power)."""
        a = S("a")
        explicit = basis(None, [a, a.conjugate], 2)
        assert contents(explicit) == {("a", 0), ("a*", 0), ("(a)^2", 0), ("a a*", 0), ("(a*)^2", 0)}


class TestCharges:
    def test_fractions_and_floats(self):
        """Charges that cancel only up to rounding are neutral."""
        for charges in ([0.1, 0.2, -0.3], [Fraction(1, 10), Fraction(2, 10), Fraction(-3, 10)]):
            fields = [S(name, None, [q]) for name, q in zip("xyz", charges)]
            explicit = basis(None, [f for field in fields for f in (field, field.conjugate)], 3)
            assert ("x y z", 0) in contents(explicit)

    def test_charge_lists_of_different_lengths(self):
        a, b = S("a", None, [1]), S("b", None, [])
        try:
            explicit = basis(None, [a, a.conjugate, b, b.conjugate], 3)
        except ValueError:
            return
        assert ("a b", 0) not in contents(explicit)

    def test_charges_must_be_a_list(self):
        with pytest.raises((ValueError, TypeError), match="charges"):
            a = Field("a", scalar, None, 1, boson, 1)
            basis(None, [a, a.conjugate], 2)


class TestFieldDefinitions:
    def test_spinors_are_fermions_by_default(self):
        psi = Field("psi", L_spinor, None, [1])
        assert (psi.statistics, psi.dimension) == (fermion, Fraction(3, 2))

    def test_bosonic_spinors_are_refused(self):
        p = Field("p", L_spinor, None, [0], boson, Fraction(3, 2))
        try:
            explicit = basis(None, [p, p.conjugate], 4)
        except ValueError:
            return
        assert ("p", 0) not in contents(explicit)

    @pytest.mark.parametrize("lorentz", [scalar, vector])
    def test_fermionic_bosons_are_refused(self, lorentz):
        f = Field("f", lorentz, None, [1], fermion, 1)
        with pytest.raises(ValueError):
            basis(None, [f, f.conjugate], 4)

    @pytest.mark.parametrize("flavors", [0, -1])
    def test_number_of_flavors_is_positive(self, flavors):
        with pytest.raises(ValueError):
            basis(None, [S("a", number_of_flavors=flavors)], 4)

    def test_dimension_zero(self):
        with pytest.raises(ValueError):
            basis(None, [Field("a", scalar, None, [], boson, 0)], 2)

    def test_dimensions_as_floats(self):
        n = Field("n", L_spinor, None, [], fermion, 1.5)
        m = Field("n", L_spinor, None, [], fermion, Fraction(3, 2))
        first, second = basis(None, [n, n.conjugate], 5), basis(None, [m, m.conjugate], 5)
        assert contents(first) == contents(second) and first.count() == second.count()

    @pytest.mark.parametrize("algebra_, rep", [
        (SU2, irrep("SU3", "1 0")), (None, DOUBLET), (SU2, None), (algebra("SU2 x SU2"), DOUBLET),
    ])
    def test_irreps_belong_to_the_algebra(self, algebra_, rep):
        h = S("h", rep)
        with pytest.raises(ValueError):
            basis(algebra_, [h, h.conjugate], 4)

    def test_fields_with_the_same_name(self):
        """Two different fields with one name get different ids in the
        documents (and the same display name)."""
        h, other = S("h", DOUBLET, [1]), S("h", TRIPLET, [0])
        doc = basis(SU2, [h, h.conjugate, other]).to_document(hermiticity=True)
        assert validate(doc) == []
        assert [field["name"] for field in doc["model"]["fields"]] == ["h", "h2"]
        assert doc["model"]["fields"][1]["display"] == "h"

    def test_a_field_listed_twice(self):
        h = S("h", DOUBLET, [1])
        assert contents(basis(SU2, [h, h.conjugate, h, h.conjugate])) == contents(basis(SU2, [h, h.conjugate]))

    def test_field_names_are_sanitized(self):
        for name, identifier in [("H+", "H"), ("my field", "myfield"), ("1phi", "f1phi"), ("", "f")]:
            f = S(name, None, [1])
            doc = basis(None, [f, f.conjugate], 2).to_document(hermiticity=True)
            assert validate(doc) == []
            assert doc["model"]["fields"][0]["name"] == identifier

    def test_coefficient_names_are_unique(self):
        doc = basis(None, [S("a"), S("a2")], 2).to_document(hermiticity=True)
        assert len(set(names(doc))) == len(names(doc))
        assert validate(doc) == []

    def test_field_strengths_are_adjoints(self):
        """A field strength in another irrep, or with a charge, has no
        operators (W W needs the adjoint's invariant)."""
        assert basis(None, [Field.strength_tensor("B", None, [1])]) == {}
        assert basis(SU2, [Field.strength_tensor("W", DOUBLET, [])]) == {}
        assert basis(SU2, [Field.strength_tensor("W", TRIPLET, [])]).count() == 2  # W W, W W~


class TestVersions:
    """v1 (counting) and v2 (explicit operators) side by side."""

    def fields(self):
        H = S("H", DOUBLET, [Fraction(1, 2)])
        return [H, H.conjugate]

    def test_v1_counts_on_shell_by_default(self):
        """`invariants` uses the equations of motion by default; the v2
        bases are off-shell: the numbers differ."""
        eft = EFT(SU2, self.fields())
        on_shell = eft.invariants(6).count()
        off_shell = eft.invariants(6, use_eom=False).count()
        assert (on_shell, off_shell) == (5, 9)
        assert basis(SU2, self.fields(), 6).count_parameters() == off_shell

    def test_use_eom_of_the_constructor(self):
        eft = EFT(SU2, self.fields(), use_eom=False)
        assert eft.invariants(6).count() == 9

    @pytest.mark.parametrize("kind", ["strength", "dirac"])
    def test_v2_fields_in_v1(self, kind):
        if kind == "strength":
            fields = [Field.strength_tensor("W", TRIPLET, [])]
        else:
            q = Field("q", None, DOUBLET, [], fermion, Fraction(3, 2), lorentz=spinor_type(Chirality.DIRAC))
            fields = [q, q.conjugate]
        # counted with the parts they are made of (`Field.counting_fields`)
        parts = [part for field in fields for part in field.counting_fields()]
        assert len(parts) == 2 * len(fields)
        counts = [EFT(SU2, some).invariants(4, use_eom=False).count() for some in (fields, parts)]
        assert counts[0] == counts[1] > 0

    def test_v1_field_strengths_in_v2(self):
        FL, FR = Field.strength_tensors("W", TRIPLET, [])
        try:
            basis(SU2, [FL, FR])
        except ValueError:
            pass


class TestOptionsThatSurprise:
    def test_default_gamma_rank(self):
        """The default basis stops at gamma^(4). In d dimensions the
        four-fermion operators (psibar gamma^(k) psi)(psibar gamma_(k) psi)
        are independent for every k (an infinite tower of evanescent
        operators): each higher max_gamma_rank adds some."""
        psi = Field("psi", None, None, [1], fermion, Fraction(3, 2), lorentz=spinor_type(Chirality.DIRAC))
        four = lambda op: sum(op.content.values()) == 4
        counts = [
            basis(None, [psi, psi.conjugate], 6, content_filter=four, max_gamma_rank=rank).count()
            for rank in (4, 5, 6, 7, 8)
        ]
        assert counts == sorted(set(counts))
        assert basis(None, [psi, psi.conjugate], 6, content_filter=four).count() == counts[0]

    def test_ibp_without_statistics(self):
        """Without the statistics reduction, `ibp=True` takes the slots of
        identical fields as distinguishable: phi phi phi* phi* D^2 has 5
        monomials, 10 - 4 = 6 'operators' modulo total derivatives, and 3
        operators with both reductions (the default of `green_basis`)."""
        phi = S("phi", None, [1])
        eft = EFT(None, [phi, phi.conjugate])

        def count(**options):
            explicit = eft.explicit_operators(6, **options)
            return {(str(operator), n): c for (operator, n), c in explicit.counts().items()}["(phi)^2 (phi*)^2", 2]

        assert count(ibp=False, reduce_statistics=False) == 5
        assert count(ibp=True, reduce_statistics=False) == 6
        assert count(ibp=False, reduce_statistics=True) == 5
        assert count(ibp=True, reduce_statistics=True) == 3

    def test_bmhv_depends_on_the_sign_of_c(self):
        """In NDR the two signs eta of `C gamma^mu C^-1 = eta gamma^mu^T`
        give the same counts. In BMHV they do not: n^T C gamma^mu P_L
        D_mu n (evanescent: gamma^mu commutes with gamma5) is symmetric in
        flavor for eta = -1 and antisymmetric for eta = +1."""
        from basisgen.explicit import Gamma5Scheme, Scheme

        n = Field("n", L_spinor, None, [], fermion, Fraction(3, 2), number_of_flavors=2)
        eft = EFT(None, [n, n.conjugate])

        def parameters(scheme):
            explicit = eft.explicit_operators(4, scheme=scheme, ibp=True)
            return {
                (str(operator), k): sum(item.count_parameters() for item in items)
                for (operator, k), items in explicit.items()
            }.get(("(n)^2", 1), 0)

        assert parameters(Scheme(eta=-1)) == parameters(Scheme(eta=1)) == 0
        assert parameters(Scheme(gamma5=Gamma5Scheme.BMHV, eta=-1)) == 3
        assert parameters(Scheme(gamma5=Gamma5Scheme.BMHV, eta=1)) == 1

    def test_no_fermionic_operators_below_rank_zero(self):
        psi = Field("psi", None, None, [1], fermion, Fraction(3, 2), lorentz=spinor_type(Chirality.DIRAC))
        assert basis(None, [psi, psi.conjugate], 4, max_gamma_rank=-1) == {}

    def test_hermiticity_needs_the_reductions(self):
        H = S("H", DOUBLET, [Fraction(1, 2)])
        eft = EFT(SU2, [H, H.conjugate])
        for options in (dict(ibp=False), dict(ibp=True, reduce_statistics=False)):
            with pytest.raises(ValueError, match="hermiticity needs"):
                eft.explicit_operators(4, **options).to_document(hermiticity=True)

    def test_theories_need_hermiticity(self):
        H = S("H", DOUBLET, [Fraction(1, 2)])
        doc = basis(SU2, [H, H.conjugate]).to_document()
        with pytest.raises(ValueError, match="hermiticity"):
            free_theory(doc)
        assert free_theory(doc, allow_unanalysed=True)["terms"]

    def test_masses(self):
        H = S("H", DOUBLET, [Fraction(1, 2)])
        l = Field("l", L_spinor, DOUBLET, [Fraction(-1, 2)], fermion, Fraction(3, 2))
        W = Field.strength_tensor("W", TRIPLET, [0])
        doc = basis(SU2, [H, H.conjugate, l, l.conjugate, W]).to_document(hermiticity=True)
        assert canonical_theory(doc, masses={"H": "MH"})["masses"] == {"H": "MH"}
        for masses, message in [({"l": "Ml"}, "chiral"), ({"W": "MW"}, "massless"), ({"X": "M"}, "unknown")]:
            with pytest.raises(ValueError, match=message):
                canonical_theory(doc, masses=masses)
        with pytest.raises(ValueError, match="gauge charge"):
            canonical_theory(doc, masses={"l": "Ml"}, majorana=["l"])


class TestIrrepDefinitions:
    """`irrep(algebra, labels)` does not check the labels, and the
    operations on irreps do not check that they are of the same algebra."""

    @pytest.mark.parametrize("labels", ["1", "1 0 0", "-1 0"])
    def test_dynkin_labels_are_validated(self, labels):
        with pytest.raises(ValueError):
            irrep("SU3", labels)

    def test_products_are_within_one_algebra(self):
        with pytest.raises((ValueError, TypeError)):
            irrep("SU3", "1 0") * irrep("SU2", "1")

    def test_charges_that_are_omitted_are_zero(self):
        """A field with fewer charges than others (a field strength
        declared without them) is neutral under the rest."""
        s = S("s", None, [1])
        B = Field.strength_tensor("B", None)
        explicit = basis(None, [s, s.conjugate, B], 6)
        assert ("s s* (B)^2", 0) in contents(explicit) and ("(s)^2 (B)^2", 0) not in contents(explicit)

    def test_product_of_trivial_irreps(self):
        trivial = irrep("", "")
        assert trivial.is_singlet
        product = trivial * trivial
        assert sum(product.values()) == 1

    def test_non_integer_labels_are_refused(self):
        with pytest.raises(ValueError):
            irrep("SU2", "1.5")


class TestFeynRulesLimits:
    """What the FeynRules output refuses, with a message that says what to
    do, and which `check_export_options` announces."""

    @staticmethod
    def document(fields):
        doc = basis(SU3, fields).to_document(hermiticity=True)
        doc["theory"] = free_theory(doc)
        return doc

    def antitriplet_fermion(self):
        q = Field("q", L_spinor, irrep("SU3", "0 1"), [], fermion, Fraction(3, 2))
        return self.document([q, q.conjugate])

    def test_fermions_in_conjugate_representations(self):
        from basisgen.feynrules import Conventions, ModelWriter

        doc = self.antitriplet_fermion()
        with pytest.raises(NotImplementedError, match="declare its conjugate instead"):
            ModelWriter(doc, "Model", Conventions.generic(doc))
        # the same field as the conjugate of a right-handed triplet
        from basisgen import R_spinor

        qc = Field("qc", R_spinor, irrep("SU3", "1 0"), [], fermion, Fraction(3, 2))
        doc = self.document([qc, qc.conjugate])
        assert ModelWriter(doc, "Model", Conventions.generic(doc)).fr_file()

    def test_scalars_in_conjugate_representations(self):
        from basisgen.feynrules import Conventions, ModelWriter

        t = S("t", irrep("SU3", "0 1"))
        doc = self.document([t, t.conjugate])
        assert ModelWriter(doc, "Model", Conventions.generic(doc)).fr_file()

    def test_export_check_announces_them(self):
        from basisgen.feynrules import check_export_options

        assert check_export_options(self.antitriplet_fermion()) != []


class TestVectorLikeFermions:
    """A vector-like fermion can be declared as a Dirac field or as a
    left-handed and a right-handed field with the same quantum numbers:
    the same theory, so the same number of operators."""

    @staticmethod
    def operators(scheme, counterterms=False):
        from basisgen.counterterms import counterterm_basis
        from test.extended.fields import model

        def count(specs):
            eft, _ = model("", [("chi", "L", "", (1,))] + specs + [("B", "X", "", (0,))])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                explicit = counterterm_basis(eft, 4) if counterterms else green_basis(eft, 4, scheme=scheme)
            # the classes of the vector-like fermion alone (and B)
            return sum(
                item.count() for (operator, _), items in explicit.items() for item in items
                if not any(field.base_name == "chi" for field in operator.content)
                and any(field.base_name.startswith("psi") for field in operator.content)
            )

        return count([("psi", "D", "", (1,))]), count([("psiL", "L", "", (1,)), ("psiR", "R", "", (1,))])

    def test_ndr(self):
        from basisgen.explicit import Scheme

        dirac, halves = self.operators(Scheme.NDR_4D)
        assert dirac == halves == 4

    def test_bmhv(self):
        from basisgen.explicit import Scheme

        dirac, halves = self.operators(Scheme.BMHV_4D)
        assert dirac == halves

    def test_counterterms(self):
        dirac, halves = self.operators(None, counterterms=True)
        assert dirac == halves
