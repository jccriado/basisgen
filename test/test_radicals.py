"""The field of square roots `basisgen.radicals.RADICALS`: its arithmetic
against sympy's, its use as the domain of a DomainMatrix against numpy,
and the choice of field of `coefficients.number_field`."""

import random
import subprocess
import sys
from fractions import Fraction

import numpy as np
import pytest
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from basisgen.coefficients import converter, number_field
from basisgen.radicals import RADICALS, CoercionFailed, Radical, exact_number

ATOMS = [
    sp.S.One, sp.I, sp.sqrt(2), sp.sqrt(3), sp.sqrt(5), sp.sqrt(6), sp.sqrt(15), sp.sqrt(17),
    sp.sqrt(30), sp.I * sp.sqrt(2), sp.sqrt(sp.Rational(2, 3)), 1 / sp.sqrt(7),
]


def random_numbers(seed, atoms=ATOMS, max_terms=3):
    """Random sums of up to `max_terms` of the atoms, with small rational
    coefficients, as sympy numbers (always the same ones for a seed)."""
    generator = random.Random(seed)
    while True:
        yield sp.Add(*[
            sp.Rational(generator.randint(-5, 5), generator.randint(1, 4)) * atom
            for atom in generator.sample(atoms, generator.randint(0, max_terms))
        ])


def radical(value):
    return RADICALS.from_sympy(sp.sympify(value))


def same(element, value):
    return sp.expand(RADICALS.to_sympy(element) - value) == 0


def numeric(matrix):
    return np.array(matrix.to_Matrix().evalf(30).tolist(), dtype=complex)


class TestConversion:
    @pytest.mark.parametrize("value, terms", [
        (0, {}),
        (sp.Rational(-3, 4), {1: Fraction(-3, 4)}),
        (sp.I, {-1: 1}),
        (sp.sqrt(8), {2: 2}),
        (sp.sqrt(sp.Rational(2, 3)), {6: Fraction(1, 3)}),
        (1 / sp.sqrt(7), {7: Fraction(1, 7)}),
        (sp.sqrt(-2), {-2: 1}),
        (sp.Pow(-2, sp.Rational(1, 2), evaluate=False), {-2: 1}),
        (sp.Pow(2, sp.Rational(3, 2)), {2: 2}),
        (sp.Pow(2, sp.Rational(-3, 2)), {2: Fraction(1, 4)}),
        (sp.sqrt(3) * sp.I / 2 + 1, {1: 1, -3: Fraction(1, 2)}),
        (sp.sqrt(2) * sp.sqrt(3) - sp.sqrt(6), {}),
        (sp.sqrt(6) * (sp.sqrt(2) + sp.sqrt(3)), {3: 2, 2: 3}),
        (1 / (1 + sp.sqrt(2)), {1: -1, 2: 1}),
        ((1 + sp.sqrt(2)) ** 2 / (sp.sqrt(3) - sp.I) ** 2, {1: Fraction(3, 8), 2: Fraction(1, 4), -3: Fraction(3, 8), -6: Fraction(1, 4)}),
    ])
    def test_squarefree_terms(self, value, terms):
        """sum of q_d sqrt(d), d squarefree, sqrt(-n) = i sqrt(n)."""
        element = radical(value)
        assert {d: Fraction(int(q.numerator), int(q.denominator)) for d, q in element.terms.items()} == terms
        assert abs(complex(sp.N(RADICALS.to_sympy(element) - value, 30))) < 1e-20

    def test_round_trip(self):
        numbers = random_numbers(1)
        for _ in range(200):
            value = next(numbers)
            assert sp.expand(RADICALS.to_sympy(radical(value)) - value) == 0

    @pytest.mark.parametrize("value", [
        sp.cbrt(2), sp.Symbol("x"), sp.sqrt(2) + sp.Symbol("x"), sp.sqrt(1 + sp.sqrt(2)), sp.pi,
        sp.Pow(2, sp.Rational(1, 4)), 1 / (1 + sp.cbrt(2)), sp.Symbol("x") ** 2, 2 ** sp.Symbol("x"),
    ])
    def test_other_numbers_are_refused(self, value):
        with pytest.raises(CoercionFailed):
            RADICALS.from_sympy(value)

    def test_convert(self):
        half = sp.QQ(1, 2)
        assert RADICALS.convert(3) == radical(3)
        assert RADICALS.convert(half) == RADICALS.convert(Fraction(1, 2)) == radical(sp.Rational(1, 2))
        assert RADICALS.convert(sp.sqrt(2)) == radical(sp.sqrt(2))
        assert RADICALS.convert_from(half, sp.QQ) == radical(sp.Rational(1, 2))
        assert RADICALS.convert_from(sp.ZZ(2), sp.ZZ) == radical(2)
        assert RADICALS.convert_from(sp.QQ_I(1, 2), sp.QQ_I) == radical(1 + 2 * sp.I)
        assert RADICALS.convert_from(sp.QQ_I(0, 1), sp.QQ_I) == radical(sp.I)
        element = radical(sp.sqrt(5))
        assert RADICALS.convert(element) is element
        assert RADICALS.of_type(element) and not RADICALS.of_type(half)
        with pytest.raises(CoercionFailed):
            RADICALS.convert("sqrt(2)")


class TestArithmetic:
    def test_against_sympy(self):
        numbers = random_numbers(2)
        for _ in range(300):
            x, y = next(numbers), next(numbers)
            a, b = radical(x), radical(y)
            assert same(a + b, x + y)
            assert same(a - b, x - y)
            assert same(a * b, sp.expand(x * y))
            assert same(-a, -x)
            assert (a == b) == (sp.expand(x - y) == 0)
            assert hash(a + b) == hash(b + a)
            if b:
                quotient = a / b
                assert quotient * b == a
                assert abs(complex(sp.N(RADICALS.to_sympy(quotient) - x / y, 30))) < 1e-20

    def test_inverse(self):
        numbers = random_numbers(3, max_terms=5)
        for _ in range(100):
            element = radical(next(numbers))
            if element:
                assert element * element.inverse() == RADICALS.one
                assert 1 / element == element.inverse() == element ** -1
        # every sign of four square roots and i: a field of degree 32
        element = radical(1 + sp.sqrt(2) + sp.sqrt(3) + sp.sqrt(5) + sp.sqrt(7) + sp.I)
        assert element * element.inverse() == 1
        assert len(element.inverse().terms) == 32
        with pytest.raises(ZeroDivisionError):
            RADICALS.zero.inverse()
        with pytest.raises(ZeroDivisionError):
            radical(sp.sqrt(2)) / (radical(sp.sqrt(8)) - 2 * radical(sp.sqrt(2)))

    def test_rational_operands(self):
        """Integers, Fractions and elements of QQ act as elements."""
        a = radical(sp.sqrt(2) + sp.Rational(1, 3))
        for two in (2, Fraction(2), sp.QQ(2)):
            assert a * two == two * a == a + a
            assert a + two == two + a == radical(sp.sqrt(2) + sp.Rational(7, 3))
            assert a - two == -(two - a) == radical(sp.sqrt(2) - sp.Rational(5, 3))
            assert (a / two) * two == a
            assert two / a == 2 * a.inverse()
        assert a + 0 == a == 1 * a and not a - a and a - a == RADICALS.zero == 0
        assert a ** 2 == a * a and a ** 0 == 1 and a ** -2 == (a * a).inverse()
        with pytest.raises(TypeError):
            a + 0.5
        with pytest.raises(TypeError):
            a * "2"

    def test_equality_and_hash(self):
        """Equal to the rationals of the same value (as the keys of the
        dicts of sparse matrices are)."""
        assert radical(sp.Rational(1, 2)) == sp.QQ(1, 2) == radical(sp.sqrt(2)) * radical(sp.sqrt(2)) / 4
        assert hash(radical(3)) == hash(3) and hash(RADICALS.zero) == hash(0)
        assert hash(radical(sp.Rational(1, 2))) == hash(sp.QQ(1, 2))
        assert radical(sp.sqrt(2)) != radical(sp.sqrt(3)) and radical(sp.sqrt(2)) != 2
        assert radical(sp.I) != radical(1) and (radical(sp.sqrt(2)) == "sqrt(2)") is False
        assert len({radical(sp.sqrt(2)), radical(sp.sqrt(8)) / 2, radical(2)}) == 2
        assert bool(radical(sp.sqrt(2))) and not RADICALS.zero

    def test_text(self):
        assert repr(radical(sp.sqrt(3) / 2 - sp.I)) == str(sp.sqrt(3) / 2 - sp.I)
        assert str(RADICALS) == "QQ<sqrt>"
        assert RADICALS == type(RADICALS)() and hash(RADICALS) == hash(type(RADICALS)())
        assert RADICALS != sp.QQ and RADICALS.get_field() is RADICALS


class TestLinearAlgebra:
    """RADICALS as the domain of sympy's DomainMatrix."""

    ATOMS = [sp.S.One, sp.I, sp.sqrt(2), sp.sqrt(3), sp.sqrt(6), sp.I * sp.sqrt(2), sp.sqrt(sp.Rational(2, 3))]

    def matrix(self, numbers, rows, columns):
        entries = {}
        for i in range(rows):
            for j in range(columns):
                element = radical(next(numbers))
                if element:
                    entries.setdefault(i, {})[j] = element
        return DomainMatrix(entries, (rows, columns), RADICALS)

    @pytest.mark.parametrize("size", [3, 5])
    def test_rref_and_inverse(self, size):
        numbers = random_numbers(size, self.ATOMS)
        for _ in range(4):
            matrix = self.matrix(numbers, size, size + 2)
            reduced, pivots = matrix.rref()
            original, echelon = numeric(matrix), numeric(reduced)
            rank = np.linalg.matrix_rank(original, tol=1e-9)
            assert len(pivots) == rank
            # the same row space, and the identity at the pivots
            assert np.linalg.matrix_rank(np.vstack([original, echelon]), tol=1e-9) == rank
            assert np.allclose(echelon[:rank][:, list(pivots)], np.eye(rank))
            square = matrix.to_dense().extract(list(range(size)), list(range(size)))
            if square.rank() == size:
                inverse = square.inv()
                assert inverse * square == DomainMatrix.eye(size, RADICALS).to_dense()
                assert np.allclose(numeric(inverse) @ numeric(square), np.eye(size))

    def test_dependent_rows(self):
        first = {0: radical(1), 1: radical(sp.sqrt(2)), 2: radical(sp.I)}
        second = {column: value * radical(sp.sqrt(3) - 1) for column, value in first.items()}
        third = {1: radical(sp.sqrt(6)), 2: radical(1)}
        matrix = DomainMatrix({0: first, 1: second, 2: third}, (3, 3), RADICALS)
        reduced, pivots = matrix.rref()
        assert pivots == (0, 1)
        assert reduced.to_Matrix().applyfunc(sp.expand) == sp.Matrix([
            [1, 0, sp.I - sp.sqrt(3) / 3], [0, 1, sp.sqrt(6) / 6], [0, 0, 0],
        ])
        assert matrix.rank() == 2

    def test_matrices_of_smaller_fields(self):
        rational = DomainMatrix({0: {0: sp.QQ(1, 2)}, 1: {1: sp.QQ(3)}}, (2, 2), sp.QQ)
        gaussian = DomainMatrix({0: {1: sp.QQ_I(1, 2)}}, (1, 2), sp.QQ_I)
        assert rational.convert_to(RADICALS).to_Matrix() == sp.Matrix([[sp.Rational(1, 2), 0], [0, 3]])
        assert gaussian.convert_to(RADICALS).to_Matrix() == sp.Matrix([[0, 1 + 2 * sp.I]])
        assert rational.convert_to(RADICALS).domain == RADICALS


class TestNumberField:
    def test_smallest_field(self):
        assert number_field([1, sp.Rational(1, 2)]) == sp.QQ
        assert number_field([sp.I, 2]) == sp.QQ_I
        assert number_field([sp.sqrt(2), 1]) == RADICALS
        assert number_field([sp.I * sp.sqrt(2) / 3, sp.sqrt(17) + sp.sqrt(5)]) == RADICALS
        assert number_field([]) == sp.QQ

    def test_other_square_roots_fall_back_to_an_algebraic_field(self):
        value = sp.sqrt(1 + sp.sqrt(2))
        field = number_field([value, sp.I])
        assert field != RADICALS and field.is_AlgebraicField
        convert = converter(field)
        assert sp.expand(field.to_sympy(convert(value) * convert(value)) - 1 - sp.sqrt(2)) == 0

    @pytest.mark.parametrize("values", [
        [1, sp.Rational(2, 3)], [sp.I / 2, 1], [sp.sqrt(2), sp.sqrt(3) * sp.I / 2, 1],
    ])
    def test_converter(self, values):
        field = number_field(values)
        convert = converter(field)
        for value in values:
            assert sp.expand(field.to_sympy(convert(value)) - value) == 0
        assert convert(1) == field.one and convert(0) == field.zero
        total = sum((convert(value) for value in values), field.zero)
        assert sp.expand(field.to_sympy(total) - sp.Add(*values)) == 0


def test_radical_class():
    assert isinstance(radical(2), Radical) and radical(2).parent() is RADICALS


def test_exact_number_is_not_identified_numerically():
    """Exact numbers keep their value: `sympy.nsimplify` identifies them
    numerically and returns other numbers for these."""
    from basisgen.coefficients import simplified
    from basisgen.feynrules import mathematica_number

    value = -61 * sp.sqrt(35) / 35
    assert sp.nsimplify(value) != value  # the reason for exact_number
    assert exact_number(value) == value
    assert mathematica_number(-13 * sp.sqrt(30) / 160) == "-13*Sqrt[30]/160"
    assert simplified(sp.Rational(-221323, 35286)) == sp.Rational(-221323, 35286)


def test_exact_number_forms():
    assert exact_number(sp.sqrt(8) / sp.sqrt(3)) == 2 * sp.sqrt(6) / 3
    assert exact_number(1 / (1 + sp.sqrt(2))) == sp.sqrt(2) - 1
    assert exact_number(sp.sqrt(2) * sp.sqrt(3) - sp.sqrt(6)) == 0
    assert exact_number(Fraction(3, 2)) == sp.Rational(3, 2)
    # floats are identified
    assert exact_number(0.5) == sp.Rational(1, 2)
    assert exact_number(sp.sqrt(2).evalf() * sp.sqrt(2)) == 2
    # outside the field: as it is
    nested = sp.sqrt(2 + sp.sqrt(3))
    assert sp.simplify(exact_number(nested) - nested) == 0


def test_singlet_components_are_exact():
    """Components with numbers like 61 sqrt(35) / 35, which nsimplify
    changes."""
    import basisgen as bg

    singlets = bg.singlets([bg.irrep("SU2", label) for label in ("10", "9", "8", "7")])
    components = singlets[3].components()
    assert components[6, 4, 6, 3] == -61 * sp.sqrt(35) / 35
    assert all(
        RADICALS.to_sympy(RADICALS.from_sympy(value)) == value
        for value in components.values()
    )


def test_import_without_sympy():
    """sympy is optional for counting: without it basisgen imports, counts,
    and refuses only the operations that need sympy."""
    script = (
        "import sys\n"
        "sys.modules['sympy'] = None\n"  # every import of sympy fails
        "import basisgen as bg\n"
        "assert bg.radicals.RADICALS is None\n"
        "eft = bg.smeft(1)\n"
        "print(eft.invariants(6).count())\n"
        "try:\n"
        "    eft.green_basis(6)\n"
        "except Exception as error:\n"
        "    print(error)\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=True
    )
    count, error = result.stdout.splitlines()
    assert int(count) == 100
    assert error == "SymPy is required for this operation"
