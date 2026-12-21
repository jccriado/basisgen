"""The text and LaTeX of operators (`basisgen.printers`): the names of the
fields, their indices and the numbers, and the LaTeX of whole bases, which
is compiled when `pdflatex` is installed."""

import pathlib
import re
import shutil
import subprocess
import tempfile
import unittest

import sympy as sp

import basisgen as bg
from basisgen.lorentz import Chirality
from basisgen.printers import (
    LatexPrinter,
    TextPrinter,
    barred_name,
    header_name,
    latex_name,
    number_text,
)

MACRON = "̄"


def bar(name):
    return "".join(letter + MACRON for letter in name)


def toy_eft():
    """An electroweak toy model: chiral fermions with flavors, a Higgs
    doublet and the two field strengths."""
    G = bg.algebra("SU2")
    H = bg.Field("H", bg.scalar, bg.irrep(G, "1"), [1 / 2])
    l = bg.Field("l", bg.L_spinor, bg.irrep(G, "1"), [-1 / 2], number_of_flavors=3)
    e = bg.Field("e", bg.R_spinor, bg.irrep(G, "0"), [-1], number_of_flavors=3)
    W = bg.Field("W", bg.field_strength, bg.irrep(G, "2"))
    B = bg.Field("B", bg.field_strength, bg.irrep(G, "0"))
    return bg.EFT(G, [H, H.conjugate, l, l.conjugate, e, e.conjugate, W, B])


def named_eft():
    """Fields whose names are not one letter, without a gauge group."""
    phi = bg.Field("phi", bg.scalar, charges=[1])
    psi = bg.Field("psi", bg.L_spinor, charges=[1], number_of_flavors=2)
    chi = bg.Field("chi_R", bg.R_spinor, charges=[1])
    N = bg.Field("N1", bg.R_spinor, charges=[0], number_of_flavors=2)
    V = bg.Field("V_1", bg.vector, charges=[1], number_of_flavors=2)
    X = bg.Field("Xfield", bg.vector, charges=[0])
    Psi = bg.Field("Psi", bg.Dirac_spinor, charges=[1])
    B = bg.Field("B", bg.field_strength)
    return bg.EFT(None, [
        phi, phi.conjugate, psi, psi.conjugate, chi, chi.conjugate, N, N.conjugate,
        V, V.conjugate, X, Psi, Psi.conjugate, B,
    ])


def left_right_eft():
    """Three simple factors: the letters of the fundamental indices of the
    third one are also letters of flavor indices."""
    G = bg.algebra("SU3 x SU2 x SU2")
    Hb = bg.Field("Hb", bg.scalar, bg.irrep(G, "0 0 1 1"))
    QL = bg.Field("QL", bg.L_spinor, bg.irrep(G, "1 0 1 0"), number_of_flavors=3)
    QR = bg.Field("QR", bg.R_spinor, bg.irrep(G, "1 0 0 1"), number_of_flavors=3)
    return bg.EFT(G, [Hb, QL, QL.conjugate, QR, QR.conjugate])


def formulas(latex):
    """The lines of a LaTeX output that are not comments, without their
    comments and their final line breaks."""
    out = []
    for line in latex.split("\n"):
        line = line.split("%")[0].strip()
        if line:
            assert line.endswith(r"\\"), line
            out.append(line[:-2].strip())
    return out


class TestNames(unittest.TestCase):
    def test_barred_name(self):
        """The bar is over the letters before the first digit or underscore."""
        for name, expected in [
            ("e", bar("e")), ("psi", bar("psi")), ("QL", bar("QL")),
            ("chi_R", bar("chi") + "_R"), ("N1", bar("N") + "1"), ("e_1", bar("e") + "_1"),
        ]:
            self.assertEqual(barred_name(name), expected)

    def test_latex_name(self):
        for name, expected in [
            ("H", ("H", [], 0)),
            ("phi", (r"\phi", [], 0)),
            ("Sigma", (r"\Sigma", [], 0)),
            ("chi_R", (r"\chi", ["R"], 0)),
            ("H2", ("H", ["2"], 0)),
            ("phi12", (r"\phi", ["12"], 0)),
            ("q_L_1", ("q", ["L", "1"], 0)),
            ("H_up", ("H", [r"\mathrm{up}"], 0)),
            ("W_nu", ("W", [r"\nu"], 0)),
            ("QL", (r"\mathit{QL}", [], 0)),
            ("Chi", (r"\mathit{Chi}", [], 0)),  # no \Chi in LaTeX
            ("Z'", ("Z", [], 1)),
            ("_x", ("x", [], 0)),
            ("φ", (r"\phi", [], 0)),
        ]:
            self.assertEqual(latex_name(name), expected, name)

    def test_latex_name_escapes(self):
        """The characters that LaTeX reads as commands are escaped, so
        that any name compiles (also in math mode)."""
        for name, expected in [
            ("a{b", (r"\mathit{a\{b}", [], 0)),
            ("c}", (r"\mathit{c\}}", [], 0)),
            ("t~", (r"\mathit{t\sim{}}", [], 0)),
            ("x^", (r"\mathit{x\hat{}}", [], 0)),
            ("a\\b", (r"\mathit{a\backslash{}b}", [], 0)),
            ("q#", (r"\mathit{q\#}", [], 0)),
            ("_", (r"\mathit{\_}", [], 0)),
            ("s_^", ("s", [r"\mathrm{\hat{}}"], 0)),
        ]:
            self.assertEqual(latex_name(name), expected, name)

    def test_header_name(self):
        self.assertEqual(header_name("W"), "W")
        self.assertEqual(header_name("W", gauge_field=True), "W_μ")
        self.assertEqual(header_name("W_l", gauge_field=True, spurion="l"), "W_l")

    def test_numbers(self):
        latex = LatexPrinter()
        for text, expected, expected_latex in [
            ("1/2", "1/2", r"\frac{1}{2}"),
            ("I", "i", "i"),
            ("I/2", "i/2", r"\frac{i}{2}"),
            ("3*I/2", "3i/2", r"\frac{3 i}{2}"),
            ("2*I", "2i", "2 i"),
            ("sqrt(3)/4", "√3/4", r"\frac{\sqrt{3}}{4}"),
            ("2*sqrt(3)/3", "2√3/3", r"\frac{2 \sqrt{3}}{3}"),
            ("sqrt(2)*I/2", "√2 i/2", r"\frac{\sqrt{2} i}{2}"),
            ("1/2 + I/2", "(1/2 + i/2)", r"\left(\frac{1}{2} + \frac{i}{2}\right)"),
        ]:
            value = sp.nsimplify(sp.sympify(text))
            self.assertEqual(number_text(value), expected)
            self.assertEqual(latex.number(value), expected_latex)


class TestFields(unittest.TestCase):
    text, latex = TextPrinter(), LatexPrinter()

    def both(self, **field):
        return self.text.field(**field), self.latex.field(**field)

    def test_indices(self):
        self.assertEqual(self.both(name="H"), ("H", "H"))
        self.assertEqual(
            self.both(name="l", flavor="p", gauge_indices=["a", "i"]),
            ("l[p,a,i]", "l^{a i}_{p}"),
        )
        lower, upper = (False, "μ"), (True, "ν")
        self.assertEqual(
            self.both(name="W", gauge_indices=["A"], indices=[lower, (False, "ν")]),
            ("W[A]_μν", r"W^{A}_{\mu \nu}"),
        )
        self.assertEqual(
            self.both(name="W", gauge_indices=["A"], indices=[upper, lower]),
            ("W[A]^ν_μ", r"W^{A \nu}{}_{\mu}"),
        )
        self.assertEqual(
            self.both(name="B", indices=[lower, upper]), ("B_μ^ν", r"B_{\mu}{}^{\nu}")
        )
        # with a subscript of its own, the Lorentz indices come after it
        self.assertEqual(
            self.both(name="V", flavor="p", indices=[upper]), ("V[p]^ν", r"V_{p}{}^{\nu}")
        )
        self.assertEqual(
            self.both(name="V_1", indices=[lower]), ("V_1_μ", r"V_{1}{}_{\mu}")
        )

    def test_conjugates(self):
        """A conjugate boson has a star, and a conjugate fermion its bar:
        neither is a `*` in the name of the field in LaTeX."""
        self.assertEqual(
            self.both(name="H", conjugate=True, gauge_indices=["a"]), ("H*[a]", "H^{* a}")
        )
        self.assertEqual(
            self.both(name="phi", conjugate=True), ("phi*", r"\phi^{*}")
        )
        self.assertEqual(
            self.both(name="V", conjugate=True, indices=[(True, "μ")]),
            ("V*^μ", r"V^{* \mu}"),
        )
        self.assertEqual(
            self.both(name="l", barred=True, conjugate=True, flavor="p", gauge_indices=["a"]),
            (bar("l") + "[p,a]", r"\bar{l}^{a}_{p}"),
        )
        self.assertEqual(
            self.both(name="chi_R", barred=True, conjugate=True, flavor="p"),
            (bar("chi") + "_R[p]", r"\bar{\chi}_{R,p}"),
        )
        self.assertEqual(
            self.both(name="QL", barred=True, conjugate=True),
            (bar("QL"), r"\overline{\mathit{QL}}"),
        )

    def test_long_index_names(self):
        """Indices past the letters of their pool have a number."""
        self.assertEqual(
            self.both(name="H", gauge_indices=["a9"], flavor="p1"),
            ("H[p1,a9]", "H^{a_{9}}_{p_{1}}"),
        )
        indices = [(False, "μ"), (False, "μ16"), (True, "ν")]
        self.assertEqual(self.text.indices(indices), "_{μ μ16}^ν")
        self.assertEqual(self.latex.gamma(indices), r"\gamma_{\mu \mu_{16}}{}^{\nu}")
        self.assertEqual(self.text.generators("σ", ["A"], "o1", "o2"), "(σ^A)_{o1 o2}")
        self.assertEqual(
            self.latex.generators("σ", ["A"], "o1", "o2"), r"\left(\sigma^{A}\right)_{o_{1} o_{2}}"
        )
        self.assertEqual(self.text.levi_civita(["a", "b9"], upper=False), "ε_{a b9}")
        self.assertEqual(self.text.adjoint_tensor("f", ["A", "B", "C9"]), "f^{A B C9}")

    def test_spurion_gauge_field(self):
        field = dict(
            name="W_nu", gauge_indices=["A"], indices=[(False, "μ")], species=("W", "nu")
        )
        self.assertEqual(self.both(**field), ("W_nu[A]_μ", r"W^{(\nu) A}_{\mu}"))
        derivatives = [(True, "ν")]
        self.assertEqual(self.text.symmetrized_jet(field, derivatives), "D^(ν W_nu[A]_μ)")
        self.assertEqual(
            self.latex.symmetrized_jet(field, derivatives), r"D^{(\nu} W^{(\nu) A}_{\mu)}"
        )
        # one derivative contracted with the field: no symmetrization to show
        derivatives = [(True, "μ")]
        self.assertEqual(self.text.symmetrized_jet(field, derivatives), "D^μ W_nu[A]_μ")
        self.assertEqual(
            self.latex.symmetrized_jet(field, derivatives), r"D^{\mu} W^{(\nu) A}_{\mu}"
        )

    def test_transposed(self):
        """TeX opens the braces of `{\\bar{l}^{a}}^{T}`, and then has two
        superscripts: a field with indices is in parentheses."""
        self.assertEqual(self.latex.transposed(r"\bar{l}^{a}_{p}"), r"(\bar{l}^{a}_{p})^{T}")
        self.assertEqual(self.latex.transposed(r"\psi"), r"\psi^{T}")
        self.assertEqual(
            self.latex.transposed(r"\left(D_{\mu} l\right)"), r"\left(D_{\mu} l\right)^{T}"
        )

    def test_projector(self):
        self.assertEqual(self.latex.projector(Chirality("L")), "P_{L}")


class TestBases(unittest.TestCase):
    def test_text(self):
        text = toy_eft().green_basis(6).to_text()
        e, l = bar("e"), bar("l")
        self.assertIn(
            "== e e* D ==\n"
            "   i/2 ((D_μ {e}[r]) γ^μ P_R e[p]) - i/2 ({e}[r] γ^μ P_R D_μ e[p])\n".format(e=e),
            text,
        )
        self.assertIn(
            "   (l[s,c]^T C P_L l[t,d]) H[a] H[b] ε_ac ε_bd + h.c.   [s t: sym]\n", text
        )
        self.assertIn("   ({l}[r,a] P_R e[s]) H[a] + h.c.\n".format(l=l), text)
        self.assertNotRegex(text, r"\bI\b|sqrt|\*I")

    def test_latex(self):
        latex = toy_eft().green_basis(6).to_latex()
        for expected in [
            "% == H H* D^2 ==\n" r"D_{\mu} H^{a} D^{\mu} H^{* a} \\" "\n",
            r"W^{A}_{\mu \nu} W^{B \mu}{}_{\rho} W^{C \nu \rho} \epsilon^{ABC} \\",
            r"\frac{i}{2} \left(\left(D_{\mu} \bar{e}_{r}\right) \gamma^{\mu} P_{R} e_{p}\right)"
            r" - \frac{i}{2} \left(\bar{e}_{r} \gamma^{\mu} P_{R} D_{\mu} e_{p}\right) \\",
            r"\left((l^{c}_{s})^{T} C P_{L} l^{d}_{t}\right) H^{a} H^{b} \epsilon_{ac} \epsilon_{bd}"
            r" + \mathrm{h.c.} \\  % flavor symmetry: s t: sym",
            r"\left(\bar{l}^{c}_{s} P_{R} C (\bar{l}^{d}_{t})^{T}\right) H^{* a} H^{* b}",
        ]:
            self.assertIn(expected, latex)

    def test_names(self):
        basis = named_eft().green_basis(4)
        text, latex = basis.to_text(), basis.to_latex()
        self.assertIn("({} P_L psi[p]) + h.c.".format(bar("chi") + "_R"), text)
        self.assertIn("V_1[p]_μ V_1*[r]^μ", text)
        for expected in [
            r"\left(\bar{\chi}_{R} P_{L} \psi_{p}\right) + \mathrm{h.c.} \\",
            r"\left(\bar{\Psi} \gamma^{\mu} P_{L} \Psi\right) \mathit{Xfield}_{\mu}",
            r"V_{1,p}{}_{\mu} V^{*}_{1,r}{}^{\mu} \\",
            r"\phi \phi^{*} \\",
        ]:
            self.assertIn(expected, latex)

    def test_latex_is_latex(self):
        """No text of the fields (`H*`, the bars, the Greek letters) or of
        the numbers (`I`, `sqrt`) is left in the formulas, and their braces
        match."""
        bases = [
            toy_eft().green_basis(6), toy_eft().counterterm_basis(4),
            toy_eft().counterterm_basis(4, spurions=True), named_eft().green_basis(4),
            left_right_eft().green_basis(
                6, content_filter=lambda content: sum(content.content.values()) == 5
            ),
        ]
        for basis in bases:
            for formula in formulas(basis.to_latex()):
                self.assertTrue(formula.isascii(), formula)
                self.assertNotRegex(formula, r"\*\^|[A-Za-z]\*|sqrt\(|\bI\b|(?<!\\)%")
                depth = 0
                for character in formula:
                    depth += {"{": 1, "}": -1}.get(character, 0)
                    self.assertGreaterEqual(depth, 0, formula)
                self.assertEqual(depth, 0, formula)
                self.assertEqual(formula.count(r"\left"), formula.count(r"\right"), formula)

    def test_label_clash(self):
        """A gauge index with the letter of a flavor index of the operator
        gets a prime."""
        basis = left_right_eft().green_basis(
            6, content_filter=lambda content: sum(content.content.values()) == 5
        )
        text = basis.to_text()
        QL, QR = bar("QL"), bar("QR")
        self.assertIn("({}[t,a,i] P_R QR[u,a,x]) Hb[u'] Hb[j] Hb[k]".format(QL), text)
        self.assertIn("({}[u,a,u'] P_L QL[t,a,l])".format(QR), text)
        self.assertNotRegex(text, r"\[u,[^\]]*\bu\]")
        self.assertIn(r"\overline{\mathit{QR}}^{a u'}_{u}", basis.to_latex())
        # the labels of the document are not changed
        document = basis.to_document()
        labels = {
            label
            for _, op in document.operators() for term in op["terms"]
            for slot in term["monomial"]["slots"] for label in slot.get("gauge", {}).values()
        }
        self.assertIn("u", labels)
        self.assertFalse(any("'" in label for label in labels))

    def test_singlets(self):
        octet = bg.irrep("SU3", "1 1")
        self.assertEqual(
            bg.singlets([octet] * 3).to_latex(),
            "x^{A}_{1} x^{B}_{2} x^{C}_{3} f^{ABC} \\\\\n"
            "x^{A}_{1} x^{B}_{2} x^{C}_{3} d^{ABC} \\\\",
        )
        doublets = bg.singlets([bg.irrep("SU2 x SU2", "1 1")] * 2)
        self.assertEqual(doublets.header(), "[1 1] x [1 1] of SU2 x SU2")
        sextet = bg.singlets(
            [bg.irrep("SU3", "2 0"), bg.irrep("SU3", "0 1"), bg.irrep("SU3", "0 1")]
        )
        self.assertIn("c1[1,0,1] = √2/2", sextet.to_text())


class TestGaugeFields(unittest.TestCase):
    """The gauge fields of the BMHV counterterms have the names of their
    field strengths."""

    def test_headers(self):
        basis = toy_eft().counterterm_basis(4)
        text = basis.to_text()
        self.assertIn("== W W_μ^2 ==\n   W[A]_μν W[B]^μ W[C]^ν ε^ABC\n", text)
        self.assertIn("== W_μ^2 ==\n   W[A]_μ W[A]^μ\n", text)
        self.assertIn("== H H* B_μ D ==\n   H[a] H*[a] D^μ B_μ\n", text)
        self.assertIn("% == W W_μ B_μ ==\n" r"W^{A}_{\mu \nu} W^{A \mu} B^{\nu} \\", basis.to_latex())
        headers = [content.class_text(n) for content, n in basis]
        self.assertEqual(len(set(headers)), len(headers))
        self.assertIn("W W_μ^2", headers)
        self.assertIn("W_μ^2 D^2", headers)

    def test_headers_with_the_field_strengths(self):
        """A document with the operators of the field strengths and those
        of the gauge fields (the UV theory of a matching problem with
        counterterms) has one header for each class."""
        eft = toy_eft()
        Sigma = bg.Field("Sigma", bg.scalar, bg.irrep("SU2", "0"))
        problem = bg.EFT("SU2", eft.fields + [Sigma]).matching_problem(
            heavy=[Sigma], masses={Sigma: "M"}, eft_dimension=4, counterterms=True
        )
        document = bg.Document.load(problem["uv"]["document"])
        headers = [document.class_header(cls) for cls in document.classes]
        self.assertEqual(len(set(headers)), len(headers))
        self.assertIn("W^2", headers)
        self.assertIn("W_μ^2", headers)
        counts = document.count(by_class=True)
        self.assertEqual(sum(counts.values()), document.count())
        self.assertEqual((counts["W^2"], counts["W_μ^2"]), (2, 1))
        # the FeynRules file stays ASCII, the map of its operators has the
        # headers
        files = problem.feynrules_files()
        self.assertTrue(files["UV.fr"].isascii())
        self.assertIn("(* W_mu^2 *)", files["UV.fr"])
        self.assertIn('"content": "W_μ^2"', files["UV_operators.json"])

    def test_spurion_gauge_fields(self):
        basis = toy_eft().counterterm_basis(4, spurions=True)
        text, latex = basis.to_text(), basis.to_latex()
        self.assertIn("== W W_l B_e ==\n   W[A]_μν W_l[A]^μ B_e^ν\n", text)
        self.assertIn(
            "% == W W_l B_e ==\n" r"W^{A}_{\mu \nu} W^{(l) A \mu} B^{(e) \nu} \\", latex
        )
        self.assertIn(r"D^{\mu} B^{(l)}_{\mu} D^{\nu} B^{(e)}_{\nu} \\", latex)


@unittest.skipUnless(shutil.which("pdflatex"), "needs pdflatex")
class TestCompiles(unittest.TestCase):
    def test_pdflatex(self):
        """The LaTeX of the bases compiles, each class in a `gather*`."""
        outputs = [
            toy_eft().green_basis(6).to_latex(),
            toy_eft().green_basis(5).to_latex(hermiticity=False),
            toy_eft().green_basis_4D(5).to_latex(),
            toy_eft().counterterm_basis(4).to_latex(),
            toy_eft().counterterm_basis(4, spurions=True).to_latex(),
            named_eft().green_basis(4, scheme="BMHV").to_latex(),
            left_right_eft().green_basis(
                6, content_filter=lambda content: sum(content.content.values()) == 5
            ).to_latex(),
            bg.singlets([bg.irrep("SU3", "1 1")] * 4).to_latex(),
        ]
        lines = [
            r"\documentclass{article}", r"\usepackage{amsmath}",
            r"\usepackage[paperwidth=200cm,paperheight=50cm]{geometry}",
            r"\begin{document}",
        ]
        for output in outputs:
            for block in output.split("\n\n"):
                lines += [r"\begin{gather*}", block, r"\end{gather*}"]
        lines.append(r"\end{document}")
        with tempfile.TemporaryDirectory() as directory:
            pathlib.Path(directory, "bases.tex").write_text("\n".join(lines), encoding="utf-8")
            result = subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "bases.tex"],
                cwd=directory, capture_output=True, text=True, errors="replace", timeout=300,
            )
        errors = re.findall(r"^!.*(?:\n.*){0,3}", result.stdout, re.M)
        self.assertEqual(errors, [])
        self.assertEqual(result.returncode, 0, result.stdout[-2000:])


if __name__ == "__main__":
    unittest.main()
