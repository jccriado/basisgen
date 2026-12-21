"""The user interface: the top level, the uniform workflow of the bases
(every kind a method of `EFT`, every result with the same interface and the
same meaning of its counts), options given by name, and the names that
were replaced, which keep working."""

import json
import re
from fractions import Fraction

import pytest

import basisgen as bg
from basisgen import standard_model as sm
from basisgen.explicit_basis import ExplicitBasis
from basisgen.four_dimensions import FourDimensionalBasis
from basisgen.matching import MatchingProblem, check

RESULT_INTERFACE = ["count", "to_text", "to_latex", "to_document", "save"]


def toy(number_of_flavors=2):
    """(eft, fields): an SU(2) theory with a doublet scalar, a chiral
    doublet with flavors and the field strength."""
    G = bg.algebra("SU2")
    H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [Fraction(1, 2)])
    l = bg.Field(
        "l", bg.L_spinor, bg.irrep(G, "1"), [Fraction(-1, 2)],
        number_of_flavors=number_of_flavors,
    )
    W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
    return bg.EFT(G, [H, H.conjugate, l, l.conjugate, W]), (H, l, W)


@pytest.fixture(scope="module")
def bases():
    eft, _ = toy()
    return eft, {
        "green": eft.green_basis(5),
        "counterterms": eft.counterterm_basis(4),
        "4D": eft.green_basis_4D(5),
        "on shell": eft.on_shell_basis(5),
    }


class TestTopLevel:
    def test_package_docstring_runs(self, capsys):
        """The examples of the package docstring, the top of the API page."""
        blocks = re.findall(r"^```python\n(.*?)^```", bg.__doc__, re.S | re.M)
        assert len(blocks) == 2
        namespace = {}
        for block in blocks:
            exec(block, namespace)
        printed = capsys.readouterr().out
        assert "f^ABC" in printed and "== H H* ==" in printed

    def test_all(self):
        assert set(bg.__all__) == {
            "algebra", "irrep", "singlets",
            "Field", "scalar", "L_spinor", "R_spinor", "Dirac_spinor", "vector",
            "field_strength",
            "EFT", "Scheme",
            "Document",
        }
        for name in bg.__all__:
            assert hasattr(bg, name)

    def test_replaced_names_still_import(self):
        for name in [
            "boson", "fermion", "standard", "dual", "conjugate", "Gamma5Scheme",
            "EpsilonPolicy", "FieldContent", "Operator", "smeft", "matching_problem",
            "L_tensor", "R_tensor", "lorentz_algebra", "singlet_coefficients",
        ]:
            assert hasattr(bg, name), name
        assert bg.smeft is sm.smeft
        assert bg.matching_problem is bg.matching.matching_problem


class TestGroupTheory:
    def test_algebra_by_name_or_object(self):
        G = bg.algebra("SU3 x SU2")
        assert bg.algebra(G) is G
        assert bg.irrep(G, "1 0 1") == bg.irrep("SU3 x SU2", "1 0 1") == bg.irrep(G, [1, 0, 1])
        with pytest.raises(TypeError, match="algebra"):
            bg.irrep(3, "1 0")
        with pytest.raises(ValueError, match="Dynkin labels"):
            bg.irrep(G, "1 0")

    def test_count_singlets(self):
        octet, triplet = bg.irrep("SU3", "1 1"), bg.irrep("SU3", "1 0")
        assert (octet * octet * octet).count_singlets() == 2
        assert (triplet * triplet).count_singlets() == 0
        assert (triplet * triplet.conjugate).count_singlets() == 1
        assert len(bg.singlets([octet, octet, octet])) == 2

    def test_powers_by_name(self):
        triplet, octet = bg.irrep("SU3", "1 0"), bg.irrep("SU3", "1 1")
        for name, constant in [
            ("symmetric", bg.boson), ("boson", bg.boson),
            ("antisymmetric", bg.fermion), ("fermion", bg.fermion),
        ]:
            assert triplet.power(2, name) == triplet.power(2, constant)
        assert octet.power(3, "symmetric").count_singlets() == 1      # d^ABC
        assert octet.power(3, "antisymmetric").count_singlets() == 1  # f^ABC
        with pytest.raises(ValueError, match="statistics"):
            triplet.power(2, "mixed")


class TestFields:
    def test_field_strength(self):
        adjoint = bg.irrep("SU2", "2")
        W = bg.Field("W", bg.field_strength, adjoint)
        assert W == bg.Field.strength_tensor("W", adjoint)
        assert W.dimension == 2 and W.statistics == bg.boson
        assert [field.name for field in W.counting_fields()] == ["WL", "WR"]

    def test_no_gauge_irrep(self):
        phi = bg.Field("phi", bg.scalar, charges=[1])
        assert phi == bg.Field("phi", bg.scalar, None, [1])
        B = bg.Field("B", bg.field_strength)
        eft = bg.EFT(None, [phi, phi.conjugate, B])
        assert eft.green_basis(4).count() == eft.invariants(4, on_shell=False).count(flavors=True)

    def test_statistics_by_name(self):
        doublet = bg.irrep("SU2", "1")
        assert bg.Field("x", bg.scalar, doublet, statistics="fermion").statistics == bg.fermion

    def test_eft_takes_the_algebra_or_its_name(self):
        H = bg.Field("H", bg.scalar, bg.irrep("SU2", "1"), [Fraction(1, 2)])
        by_name = bg.EFT("SU2", [H, H.conjugate])
        by_object = bg.EFT(bg.algebra("SU2"), [H, H.conjugate])
        assert by_name.algebra == by_object.algebra
        assert repr(by_name) == "EFT(SU2; H, H*)"
        assert repr(bg.EFT(None, [])) == "EFT(no gauge algebra; )"
        with pytest.raises(ValueError, match="gauge algebra"):
            bg.EFT("SU3", [H])


class TestBases:
    def test_types(self, bases):
        _, results = bases
        assert isinstance(results["green"], ExplicitBasis)
        assert isinstance(results["counterterms"], ExplicitBasis)
        assert isinstance(results["4D"], FourDimensionalBasis) and not results["4D"].on_shell
        assert isinstance(results["on shell"], FourDimensionalBasis) and results["on shell"].on_shell

    @pytest.mark.parametrize("kind", ["green", "counterterms", "4D", "on shell"])
    def test_interface(self, bases, kind, tmp_path):
        _, results = bases
        basis = results[kind]
        for name in RESULT_INTERFACE:
            assert callable(getattr(basis, name)), name
        assert sum(basis.count(by_class=True).values()) == basis.count()
        assert sum(basis.count(flavors=True, by_class=True).values()) == basis.count(flavors=True)
        assert basis.count(by_class=True).keys() == basis.count(flavors=True, by_class=True).keys()
        assert all(
            count <= basis.count(flavors=True, by_class=True)[key] for key, count in basis.count(by_class=True).items()
        )
        assert str(basis) == basis.to_text() and basis.to_latex()
        assert "operators" in repr(basis)
        path = tmp_path / "basis.json"
        basis.save(path)
        document = bg.Document.load(path)
        assert document.validate() == []
        assert document.doc == json.loads(json.dumps(basis.to_document()))
        assert str(document) == basis.to_text()

    def test_4D_methods_are_in_4D(self, bases):
        eft, results = bases
        green = results["green"]
        assert results["4D"].count(by_class=True) == green.in_4D().count(by_class=True)
        assert results["on shell"].count(flavors=True, by_class=True) == green.in_4D(on_shell=True).count(flavors=True, by_class=True)
        assert results["4D"].to_text() == green.in_4D().to_text()
        for option in ["scheme", "ibp", "reduce_statistics"]:
            for method in [eft.green_basis_4D, eft.on_shell_basis]:
                with pytest.raises(TypeError, match=option):
                    method(4, **{option: "BMHV" if option == "scheme" else False})

    def test_counterterm_basis_is_the_function(self, bases):
        eft, results = bases
        direct = bg.counterterms.counterterm_basis(eft, 4)
        assert results["counterterms"].to_document()["classes"] == direct.to_document()["classes"]

    def test_counterterm_options(self, bases):
        """The counterterms have the defaults of the Green's basis but for
        the scheme; the basis at a generic spurion is an option."""
        eft, results = bases
        green, counterterms = results["green"].options, results["counterterms"].options
        assert counterterms["scheme"] == bg.Scheme("BMHV")
        for option in ["epsilon_policy", "max_epsilons", "max_gamma_rank", "ibp",
                       "reduce_statistics"]:
            assert counterterms[option] == green[option], option
        assert counterterms["counterterms"]["kind"] == "bmhv_counterterms"

        spurions = eft.counterterm_basis(4, spurions=True)
        assert spurions.options["counterterms"]["kind"] == "bmhv_spurion_counterterms"
        assert spurions.options["epsilon_policy"] == counterterms["epsilon_policy"]
        # the U(1) has no field strength: a global symmetry, with no spurion gauge field
        names = {field.name for field in spurions.eft.fields}
        assert "W_l" in names and "U1_l" not in names
        direct = bg.counterterms.counterterm_basis(eft, 4, spurions=True)
        assert spurions.to_document()["classes"] == direct.to_document()["classes"]
        assert bg.counterterms.spurion_basis(eft, 4).count(by_class=True) == spurions.count(by_class=True)
        with pytest.raises(ValueError, match="gauge_fields"):
            bg.counterterms.counterterm_basis(eft, 4, spurions=True, gauge_fields=[])

    def test_counts_agree(self, bases):
        """The counts mean the same in every result: those of the documents
        are those of their bases, and the 4D ones those of the counting."""
        eft, results = bases
        for kind in ["green", "counterterms"]:
            basis = results[kind]
            for hermiticity in [True, False]:
                document = bg.Document(basis.to_document(hermiticity=hermiticity))
                assert document.count() == basis.count(), (kind, hermiticity)
                assert document.count(flavors=True) == basis.count(flavors=True), (kind, hermiticity)
                assert sum(document.count(by_class=True).values()) == document.count()
        assert results["4D"].count(flavors=True) == \
            eft.invariants(5, on_shell=False).count(flavors=True)
        assert results["on shell"].count(flavors=True) == eft.invariants(5).count(flavors=True)
        assert results["on shell"].count() <= results["4D"].count() <= results["green"].count()

    def test_old_names_of_the_counts(self, bases):
        """The four methods that `count` replaced keep working."""
        eft, results = bases
        document = bg.Document(results["green"].to_document())
        for result in [*results.values(), document, eft.invariants(5)]:
            assert result.count_parameters() == result.count(flavors=True)
            assert result.parameter_counts() == result.count(flavors=True, by_class=True)
            if not isinstance(result, bg.EFT.Invariants):
                assert result.counts() == result.count(by_class=True)

    def test_one_flavor_counts_coincide(self):
        eft, _ = toy(number_of_flavors=1)
        for basis in [eft.green_basis(5), eft.green_basis_4D(5), eft.on_shell_basis(5)]:
            assert basis.count() == basis.count(flavors=True)
            assert basis.count(by_class=True) == basis.count(flavors=True, by_class=True)

    def test_pair_counts_twice_in_documents(self):
        """In a class that is its own conjugate, the document writes a
        non-hermitian operator once (+ h.c.), and counts it twice."""
        eft, (H, _, _) = toy()
        basis = eft.green_basis(6, content_filter=H**2 * H.conjugate**2)
        document = bg.Document(basis.to_document())
        entries = len(list(document.operators()))
        pairs = sum(
            1 for _, op in document.operators() if (op["hermiticity"] or {}).get("kind") == "pair"
        )
        assert pairs == 1 and basis.count() == document.count() == entries + pairs


class TestHermiticityDefault:
    def test_green_basis_is_hermitian(self):
        eft, _ = toy()
        basis = eft.green_basis(5)
        assert basis.to_document()["options"]["hermiticity"] is True
        assert basis.to_document() == basis.to_document(hermiticity=True)
        assert basis.to_text() == basis.to_text(hermiticity=True)
        assert basis.to_latex() == basis.to_latex(hermiticity=True)
        raw = basis.to_text(hermiticity=False)
        assert raw != basis.to_text() and "modulo total derivatives" in raw
        assert basis.to_document(hermiticity=False)["options"]["hermiticity"] is False

    def test_headers_agree(self):
        """Both forms of the text write the classes in the same way."""
        eft, _ = toy()
        basis = eft.green_basis(5)

        def headers(text):
            return [line for line in text.splitlines() if line.startswith("== ")]

        assert headers(basis.to_text()) == headers(basis.to_text(hermiticity=False))

    @pytest.mark.parametrize("options", [dict(ibp=False), dict(reduce_statistics=False)])
    def test_without_the_reductions(self, options):
        """Without IBP or statistics there are no hermitian operators."""
        eft, _ = toy()
        basis = eft.green_basis(4, **options)
        assert basis.to_document()["options"]["hermiticity"] is False
        assert basis.to_text() == basis.to_text(hermiticity=False)
        with pytest.raises(ValueError, match="hermiticity needs"):
            basis.to_document(hermiticity=True)

    def test_complex_field_taken_as_real(self):
        """A basis with a field that cannot be real but has no conjugate is
        printed as the reduction gives it."""
        H = bg.Field("H", bg.scalar, bg.irrep("SU2", "1"))
        with pytest.warns(bg.reality.RealFieldWarning):
            basis = bg.EFT("SU2", [H]).green_basis(4)
        assert basis.to_document()["options"]["hermiticity"] is False
        assert basis.to_text() == basis.to_text(hermiticity=False)
        with pytest.raises(ValueError):
            basis.to_document(hermiticity=True)


class TestOptionsByName:
    def test_scheme(self):
        assert bg.Scheme("BMHV") == bg.Scheme(gamma5=bg.Gamma5Scheme.BMHV) == bg.Scheme.BMHV_4D
        assert bg.Scheme("ndr") == bg.Scheme() == bg.Scheme.NDR_4D
        assert bg.Scheme("BMHV", epsilon=1).epsilon == 1
        with pytest.raises(ValueError, match="gamma5"):
            bg.Scheme("HV")

    def test_basis_options(self):
        eft, _ = toy()
        named = eft.green_basis(5, scheme="BMHV", epsilon_policy="never")
        enums = eft.green_basis(
            5, scheme=bg.Scheme.BMHV_4D, epsilon_policy=bg.EpsilonPolicy.NEVER
        )
        assert named.options == enums.options
        assert named.options["scheme"] == bg.Scheme.BMHV_4D
        assert named.options["epsilon_policy"] is bg.EpsilonPolicy.NEVER
        assert named.to_document() == enums.to_document()
        with pytest.raises(ValueError, match="epsilon_policy"):
            eft.green_basis(4, epsilon_policy="sometimes")
        with pytest.raises(ValueError, match="gamma5"):
            eft.green_basis(4, scheme="HV")

    def test_green_basis_defaults(self):
        """The method and the function behind it have the same defaults."""
        eft, _ = toy()
        assert eft.green_basis(5).options == bg.explicit_basis.green_basis(eft, 5).options
        assert eft.green_basis(5).options["epsilon_policy"] is bg.EpsilonPolicy.MATCHMAKER
        assert eft.green_basis(5).options["max_gamma_rank"] == \
            bg.lorentz_structures.DEFAULT_MAX_GAMMA_RANK

    def test_content_filter(self):
        eft, (H, l, _) = toy()
        content = H**2 * H.conjugate**2
        one = eft.green_basis(6, content_filter=content)
        assert {key[0] for key in one} == {content}
        assert one.count(by_class=True) == eft.green_basis(6, content_filter=[content]).count(by_class=True)
        assert one.count(by_class=True) == eft.green_basis(6, content_filter=lambda c: c == content).count(by_class=True)
        two = eft.green_basis(6, content_filter=[content, l * l.conjugate])
        assert {key[0] for key in two} == {content, l * l.conjugate}
        assert {key[0] for key in eft.green_basis(4, content_filter=H * H.conjugate)} == \
            {H * H.conjugate}
        with pytest.raises(TypeError, match="content_filter"):
            eft.green_basis(4, content_filter=3)


class TestCounting:
    def test_on_shell_is_use_eom(self):
        eft, _ = toy()
        assert eft.invariants(5) == eft.invariants(5, on_shell=True) == eft.invariants(5, use_eom=True)
        assert eft.invariants(5, on_shell=False) == eft.invariants(5, use_eom=False)
        assert eft.invariants(5) != eft.invariants(5, on_shell=False)
        assert eft.covariants(4, on_shell=False) == eft.covariants(4, use_eom=False)
        with pytest.raises(ValueError, match="disagree"):
            eft.invariants(4, on_shell=True, use_eom=False)

    def test_result(self):
        """The counting has the `count` of the bases."""
        eft, _ = toy()
        invariants = eft.invariants(5)
        operators = invariants.count(by_class=True)
        components = invariants.count(flavors=True, by_class=True)
        assert sum(operators.values()) == invariants.count()
        assert sum(components.values()) == invariants.count(flavors=True)
        assert list(operators) == list(components)
        assert all(operators[key] <= components[key] for key in operators)
        assert invariants.count() < invariants.count(flavors=True)
        assert "{} operators".format(invariants.count()) in repr(invariants)
        one_flavor = toy(number_of_flavors=1)[0].invariants(5)
        assert one_flavor.count(by_class=True) == one_flavor.count(flavors=True, by_class=True)

    def test_counts_without_the_flavor_symmetries(self):
        """Counts made by hand (BasisGen 1) are of flavor components: they
        are the numbers of operators only without flavors."""
        eft, (H, l, _) = toy(number_of_flavors=1)
        made = bg.EFT.Invariants({H * H.conjugate: {0: 1, 2: 1}})
        assert made.count() == made.count(flavors=True) == 2
        assert made.count(by_class=True) == {(H * H.conjugate, 0): 1, (H * H.conjugate, 2): 1}
        _, (H, l, _) = toy(number_of_flavors=3)
        made = bg.EFT.Invariants({l * l.conjugate: {1: 9}})
        assert made.count(flavors=True) == 9 and "9 flavor components" in repr(made)
        with pytest.raises(ValueError, match="flavor components only"):
            made.count()

    @staticmethod
    def with_split_fields():
        """An EFT whose field strengths and Dirac fermion the counting
        splits into their chiral parts."""
        G = bg.algebra("SU2")
        H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [Fraction(1, 2)])
        psi = bg.Field("psi", bg.Dirac_spinor, bg.irrep(G, "1"), [0], number_of_flavors=2)
        W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
        B = bg.Field("B", bg.field_strength, bg.irrep(G, "0"))
        return bg.EFT(G, [W, psi, psi.conjugate, B, H, H.conjugate])

    @pytest.mark.parametrize("on_shell", [True, False])
    def test_classes_of_the_bases(self, on_shell):
        """The table of the counts is that of the 4D bases: the same
        classes (of the fields of the EFT, not of their chiral parts), with
        the same text and in the same order, for those with operators."""
        for eft, dimension in [(toy(3)[0], 6), (self.with_split_fields(), 5)]:
            invariants = eft.invariants(dimension, on_shell=on_shell)
            basis = eft.on_shell_basis(dimension) if on_shell else eft.green_basis_4D(dimension)
            expected = basis.count(flavors=True, by_class=True)
            assert all(expected.values())  # only the classes with operators
            assert invariants.count(flavors=True, by_class=True) == expected
            assert list(invariants.count(flavors=True, by_class=True)) == list(expected)
            headers = [
                line[3:-3] for line in basis.to_text().splitlines() if line.startswith("== ")
            ]
            lines = str(invariants).splitlines()
            texts = [key[0].class_text(key[1]) for key in expected]
            assert [line.rsplit(": ", 1)[0] for line in lines] == texts
            assert [header for header in headers if header in texts] == texts
            assert [int(line.rsplit(": ", 1)[1]) for line in lines] == list(expected.values())
            # the operators too: as many as the bases have
            operators = basis.count(by_class=True)
            assert invariants.count(by_class=True) == {key: operators[key] for key in expected}
            assert "{} operators".format(basis.count()) in repr(invariants)

    def test_chiral_parts_are_put_together(self):
        eft = self.with_split_fields()
        W, psi, psic, B, H, Hc = eft.fields
        invariants = eft.invariants(4)
        counts = invariants.count(flavors=True, by_class=True)
        assert counts[W**2, 0] == counts[B**2, 0] == 2
        assert counts[psi * psic, 0] == 8
        assert "W^2: 2" in str(invariants).splitlines()
        raw = {str(content) for content in invariants.invariants}
        assert {"WL^2", "WR^2"} <= raw  # as counted
        for text in [str(invariants), str(eft.covariants(4))]:
            for part in ["WL", "WR", "BL", "BR", "psiL", "psiR"]:
                assert part not in text
        # the classes of `show_by_classes`: of the fields or of their parts
        classes = {W: "X", B: "X", psi: "psi", psic: "psi", H: "H", Hc: "H"}
        parts = {part: classes[field] for field in eft.fields for part in field.counting_fields()}
        assert invariants.show_by_classes(classes) == invariants.show_by_classes(parts)
        assert "X^2: 4" in invariants.show_by_classes(classes).splitlines()

    def test_smeft(self):
        eft = sm.smeft()
        dimension_6 = eft.invariants(6, ignore_lower_dimension=True)
        assert dimension_6.count(flavors=True) == 3045
        on_shell = eft.on_shell_basis(6, ignore_lower_dimension=True)
        # as many operators as the Warsaw basis, with their conjugates
        assert (on_shell.count(), on_shell.count(flavors=True)) == (84, 3045)


@pytest.fixture(scope="module")
def document():
    """(the document of a basis, its fields)."""
    eft, fields = toy()
    return eft.green_basis(5).to_document(), fields


class TestDocument:
    def test_to_document_gives_the_document(self, bases):
        """The document of a basis is the dict of the format itself."""
        _, results = bases
        for kind, basis in results.items():
            document = basis.to_document()
            assert type(document) is bg.Document and isinstance(document, dict), kind
            assert document == json.loads(document.to_json()), kind
            assert str(document) == basis.to_text(), kind
            assert "theory" not in document and "theory" not in repr(document), kind

    def test_theories(self, document):
        doc, (H, l, W) = document
        uv = doc.canonical_theory(masses={H: "mH"})
        assert type(uv) is bg.Document and "theory" not in doc
        assert {key: value for key, value in uv.items() if key != "theory"} == doc
        assert uv["theory"] == bg.theory.canonical_theory(doc, {"H": "mH"}, renormalizable=False)
        assert uv == doc.canonical_theory(masses={"H": "mH"})
        assert uv.parameters()[0] == "mH"
        assert all(name.startswith("lam") for name in uv.parameters()[1:])
        assert doc.canonical_theory(masses={H: "mH"}, complete=True)["theory"] == \
            bg.theory.canonical_theory(doc, {"H": "mH"}, renormalizable=False, complete=True)
        assert uv.validate() == [] and "theory with" in repr(uv)

        free = doc.free_theory(masses={H: "mH"})
        assert type(free) is bg.Document and "theory" not in doc
        assert free["theory"] == bg.theory.free_theory(doc, masses={"H": "mH"})
        assert free == doc.free_theory(masses={"H": "mH"})
        assert len(free.parameters()) > len(uv.parameters())
        assert all(name.startswith("alpha") for name in doc.free_theory().parameters())

    def test_majorana(self):
        eft, _ = toy()
        N = bg.Field("N", bg.L_spinor, bg.irrep("SU2", "0"))
        doc = bg.EFT("SU2", eft.fields + [N, N.conjugate]).green_basis(4).to_document()
        theory = doc.canonical_theory(masses={N: "MN"}, majorana=[N])
        assert theory == doc.canonical_theory(masses={"N": "MN"}, majorana=["N"])
        assert theory["theory"]["majorana"] == ["N"] and "MN" in theory.parameters()
        assert "MN" in theory.feynrules_files("Toy")["Toy.fr"]

    def test_a_theory_is_needed(self, document):
        doc, _ = document
        for call in [doc.parameters, doc.edit, lambda: doc.feynrules_files("Toy")]:
            with pytest.raises(ValueError, match="no theory"):
                call()

    def test_edit(self, document):
        doc, (H, l, W) = document
        theory = doc.canonical_theory(masses={H: "mH"})
        first, second = [name for name in theory.parameters() if name.startswith("lam")][:2]
        renamed = theory.edit(names={first: "kappa"})
        assert type(renamed) is bg.Document and first in theory.parameters()
        assert renamed.parameters() == [
            "kappa" if name == first else name for name in theory.parameters()
        ]
        assert second not in theory.edit(zero=[second]).parameters()
        assert theory.edit() == theory
        with pytest.raises(ValueError, match="unknown parameters"):
            theory.edit(zero=["kappa"])

    def test_edits_add_up(self, document):
        doc, (H, l, W) = document
        theory = doc.canonical_theory(masses={H: "mH"})
        first, second = [name for name in theory.parameters() if name.startswith("lam")][:2]
        renamed = theory.edit(names={first: "kappa"})
        assert renamed.edit(zero=[second]) == theory.edit(names={first: "kappa"}, zero=[second])
        assert renamed.edit(names={"kappa": "g"}) == theory.edit(names={first: "g"})
        assert renamed.edit(zero=["kappa"]) == theory.edit(zero=[first])
        with pytest.raises(ValueError, match="unknown parameters"):
            renamed.edit(zero=[first])

    def test_baryon(self, document):
        """The terms with two `l` go with a number of `l`."""
        doc, (H, l, W) = document
        theory = doc.canonical_theory(masses={H: "mH"})
        conserving = theory.edit(baryon={l: 1})
        assert conserving == theory.edit(baryon={"l": 1})
        assert set(conserving.parameters()) < set(theory.parameters())
        assert theory.edit(baryon={H: 1, l: -1}) == theory

    def test_feynrules_files(self, document):
        doc, (H, l, W) = document
        theory = doc.canonical_theory(masses={H: "mH"})
        files = theory.feynrules_files("Toy")
        assert set(files) == {"Toy.fr", "Toy_operators.json"}
        assert files == bg.feynrules.ModelWriter(dict(theory), "Toy").files()
        assert all(name in files["Toy.fr"] for name in theory.parameters())


@pytest.fixture(scope="module")
def setup():
    """(the UV theory, its matching problem with a heavy singlet)."""
    eft, (H, l, W) = toy()
    Sigma = bg.Field("Sigma", bg.scalar, bg.irrep("SU2", "0"))
    uv = bg.EFT("SU2", eft.fields + [Sigma])
    problem = uv.matching_problem(heavy=[Sigma], masses={Sigma: "MSigma", H: "mH"})
    return uv, problem


class TestMatching:
    def test_is_the_problem_document(self, setup):
        uv, problem = setup
        assert isinstance(problem, MatchingProblem) and isinstance(problem, dict)
        plain = bg.matching.matching_problem(
            uv.internal_algebra, uv.fields, heavy={"Sigma"},
            masses={"Sigma": "MSigma", "H": "mH"},
        )
        assert dict(problem) == plain
        assert problem.to_document() == plain and type(problem.to_document()) is dict
        assert json.loads(problem.to_json()) == json.loads(json.dumps(plain))
        check(problem)

    def test_fields_or_names(self, setup):
        uv, problem = setup
        by_name = uv.matching_problem(heavy="Sigma", masses={"Sigma": "MSigma", "H": "mH"})
        assert by_name == problem

    def test_views(self, setup, tmp_path):
        _, problem = setup
        assert problem.heavy == ["Sigma"]
        assert isinstance(problem.uv, bg.Document) and isinstance(problem.eft, bg.Document)
        assert problem.uv == problem["uv"]["document"]
        assert problem.parameters()[:2] == ["MSigma", "mH"]
        assert "mH" in problem.parameters("eft")
        with pytest.raises(ValueError, match="side"):
            problem.parameters("ir")
        assert "heavy fields: Sigma" in str(problem) and "Sigma" in repr(problem)
        assert "UV.fr" in problem.feynrules_files()
        problem.save(tmp_path / "problem.json")
        assert json.loads((tmp_path / "problem.json").read_text()) == json.loads(problem.to_json())

    def test_edit(self, setup):
        _, problem = setup
        coupling = next(name for name in problem.parameters() if name.startswith("lam"))
        edited = problem.edit(names={coupling: "kappa"})
        assert isinstance(edited, MatchingProblem)
        assert "kappa" in edited.parameters() and coupling not in edited.parameters()
        assert dict(edited) == bg.matching.edit(problem, {"names": {coupling: "kappa"}})
        assert coupling not in problem.edit(zero=[coupling]).parameters()
        assert problem.edit() == problem
        with pytest.raises(ValueError, match="unknown parameters"):
            problem.edit(zero=["kappa"])
        with pytest.raises(ValueError, match="heavy"):
            problem.edit(zero=["MSigma"])

    def test_theories_are_those_of_the_documents(self, setup):
        """The two sides are what the documents of the bases give."""
        uv, problem = setup
        H, Sigma = uv.fields[0], uv.fields[-1]
        masses = {Sigma: "MSigma", H: "mH"}
        assert problem.uv == uv.green_basis(4).to_document().canonical_theory(masses=masses)
        light = bg.EFT("SU2", uv.fields[:-1])
        assert problem.eft == light.green_basis(6).to_document().free_theory(masses={H: "mH"})
        assert problem.parameters() == problem.uv.parameters()
        assert problem.parameters("eft") == problem.eft.parameters()
        assert problem.feynrules_files("Toy") == problem.uv.feynrules_files("Toy")

    def test_edits_as_those_of_a_document(self, setup):
        """The edits of a problem are those of its UV document, and add up
        in the same way."""
        _, problem = setup
        first, second = [name for name in problem.parameters() if name.startswith("lam")][:2]
        renamed = problem.edit(names={first: "kappa"})
        assert renamed.uv == problem.uv.edit(names={first: "kappa"})
        both = renamed.edit(zero=[second])
        assert both == problem.edit(names={first: "kappa"}, zero=[second])
        assert both.uv == problem.uv.edit(names={first: "kappa"}).edit(zero=[second])
        assert renamed.edit(names={"kappa": "g"}) == problem.edit(names={first: "g"})
        assert renamed.edit(zero=["kappa"]).uv == problem.uv.edit(zero=[first])
        assert renamed.edit(names={"kappa": first}) == problem
        assert renamed.edit() == renamed
        with pytest.raises(ValueError, match="unknown parameters"):
            renamed.edit(zero=[first])
        check(both)

    def test_eft_renames(self, setup):
        """`eft_names` renames the Wilson coefficients of the EFT, as its
        document's `edit` does, and adds up like the other edits."""
        _, problem = setup
        first, second = [name for name in problem.parameters("eft") if name.startswith("alpha")][:2]
        renamed = problem.edit(eft_names={first: "c1"})
        assert isinstance(renamed, MatchingProblem)
        assert renamed.eft == problem.eft.edit(names={first: "c1"})
        assert renamed.uv == problem.uv
        assert renamed["edits"] == {"baryon": None, "zero": [], "names": {}, "eft_names": {first: "c1"}}
        check(json.loads(renamed.to_json()))
        assert renamed.edit(eft_names={"c1": "c2"}) == problem.edit(eft_names={first: "c2"})
        assert renamed.edit(eft_names={"c1": first}) == problem
        both = renamed.edit(eft_names={second: "c3"})
        assert both.eft == problem.eft.edit(names={first: "c1", second: "c3"})
        # with the UV edits, in one call or two
        coupling = next(name for name in problem.parameters() if name.startswith("lam"))
        together = problem.edit(names={coupling: "kappa"}, eft_names={first: "c1"})
        assert together == renamed.edit(names={coupling: "kappa"})
        assert together.uv == problem.uv.edit(names={coupling: "kappa"})
        assert "eft_names" not in problem.edit(names={coupling: "kappa"})["edits"]

    def test_eft_renames_errors(self, setup):
        _, problem = setup
        first, second = [name for name in problem.parameters("eft") if name.startswith("alpha")][:2]
        coupling = next(name for name in problem.parameters() if name.startswith("lam"))
        with pytest.raises(ValueError, match="unknown EFT parameters"):
            problem.edit(eft_names={coupling: "c1"})
        with pytest.raises(ValueError, match="light fields"):
            problem.edit(eft_names={"mH": "m"})
        with pytest.raises(ValueError, match="already"):
            problem.edit(eft_names={first: second})
        with pytest.raises(ValueError, match="share"):
            problem.edit(eft_names={first: coupling})
        with pytest.raises(ValueError, match="share"):
            problem.edit(names={coupling: first})
        with pytest.raises(ValueError, match="letters"):
            problem.edit(eft_names={first: "2c"})

    def test_edits_of_a_light_mass_reach_the_eft(self, setup):
        _, problem = setup
        edited = problem.edit(names={"mH": "m"}).edit(names={"m": "mh"})
        assert edited == problem.edit(names={"mH": "mh"})
        assert "mh" in edited.parameters() and "mh" in edited.parameters("eft")

    def test_baryon_numbers_add_up(self, setup):
        uv, problem = setup
        H, l = uv.fields[0], uv.fields[2]
        assert problem.edit(baryon={l: 1}) == problem.edit(baryon={"l": 1})
        assert problem.edit(baryon={H: 1}).edit(baryon={l: 1}) == \
            problem.edit(baryon={H: 1, l: 1})


class TestModels:
    def test_number_of_flavors(self):
        assert [f.number_of_flavors for f in bg.models.sm_fields(number_of_flavors=2)] == \
            [f.number_of_flavors for f in bg.models.sm_fields(n_flavors=2)]
        assert bg.models.sm_fields(2)[-1].number_of_flavors == 2

    def test_three_flavors_by_default(self):
        """The SM has 3 flavors wherever the number is not given."""
        flavors = {field.name: field.number_of_flavors for field in sm.smeft().fields}
        assert flavors == {field.name: field.number_of_flavors for field in sm.smeft(3).fields}
        assert flavors["Q"] == 3
        for fermion in [sm.Q, sm.Qc, sm.u, sm.uc, sm.d, sm.dc, sm.L, sm.Lc, sm.e, sm.ec]:
            assert fermion().number_of_flavors == 3, fermion.__name__
        assert {
            field.name: field.number_of_flavors for field in bg.models.sm_fields()
        } == flavors
