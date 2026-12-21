"""The field of the square roots of the integers, Q(i, sqrt(2), sqrt(3), ...).

The numbers of the exact linear algebra of BasisGen (components of invariant
tensors in orthonormal bases, and what follows from them) are sums of
rationals times square roots of integers. They are kept here as sparse sums

    sum_d q_d sqrt(d),    d a squarefree integer (sqrt(-n) = i sqrt(n)),

which is one field for all of them (no field has to be found for each set
of numbers, nor numbers moved from one field to another), with cheap
arithmetic: most numbers have one term. `RADICALS` is that field, as a
domain for sympy's `DomainMatrix`.

(In sympy's `AlgebraicField` a number is a polynomial in a primitive
element: for the fields with four or five square roots that some irreps
need, writing one number as an element takes seconds, and a product is one
of dense polynomials of degree 16 or 32 with large coefficients.)
"""

import functools
import math
from fractions import Fraction

from basisgen.optional_sympy_import import sp

try:
    from sympy.polys.domains import QQ
    from sympy.polys.domains.characteristiczero import CharacteristicZero
    from sympy.polys.domains.field import Field
    from sympy.polys.domains.simpledomain import SimpleDomain
    from sympy.polys.polyerrors import CoercionFailed

    _DOMAIN_BASES = (Field, CharacteristicZero, SimpleDomain)
except ImportError:  # no sympy: nothing here can be used
    QQ = None
    _DOMAIN_BASES = ()
    CoercionFailed = ValueError


@functools.lru_cache(maxsize=None)
def _product(a, b):
    """(factor, d) with sqrt(a) sqrt(b) = factor sqrt(d), for squarefree a, b."""
    g = math.gcd(a, b)
    return (-g if a < 0 and b < 0 else g), (a // g) * (b // g)


@functools.lru_cache(maxsize=None)
def _generators(d):
    """The primes of d, and -1 if d < 0."""
    out = [-1] if d < 0 else []
    n, p = abs(d), 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            n //= p
        else:
            p += 1
    if n > 1:
        out.append(n)
    return tuple(out)


@functools.lru_cache(maxsize=None)
def _squarefree(n):
    """(s, d) with sqrt(n) = s sqrt(d), d squarefree, for an integer n != 0."""
    s, d = 1, (-1 if n < 0 else 1)
    n, p = abs(n), 2
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
            s *= p
        if n % p == 0:
            n //= p
            d *= p
        p += 1
    return s, d * n


class Radical:
    """An element of `RADICALS`: `terms` = {d: non-zero rational q_d}."""

    __slots__ = ("terms",)

    def __init__(self, terms):
        self.terms = terms

    def parent(self):
        return RADICALS

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        if not isinstance(other, Radical):
            other = _coerce(other)
            if other is None:
                return NotImplemented
        return self.terms == other.terms

    def __hash__(self):
        terms = self.terms
        if not terms:
            return hash(0)
        if len(terms) == 1 and 1 in terms:
            return hash(terms[1])
        return hash(frozenset(terms.items()))

    def __repr__(self):
        return str(RADICALS.to_sympy(self))

    def __neg__(self):
        return Radical({d: -q for d, q in self.terms.items()})

    def __pos__(self):
        return self

    def __add__(self, other):
        if not isinstance(other, Radical):
            other = _coerce(other)
            if other is None:
                return NotImplemented
        out = dict(self.terms)
        for d, q in other.terms.items():
            if d in out:
                total = out[d] + q
                if total:
                    out[d] = total
                else:
                    del out[d]
            else:
                out[d] = q
        return Radical(out)

    __radd__ = __add__

    def __sub__(self, other):
        if not isinstance(other, Radical):
            other = _coerce(other)
            if other is None:
                return NotImplemented
        out = dict(self.terms)
        for d, q in other.terms.items():
            if d in out:
                total = out[d] - q
                if total:
                    out[d] = total
                else:
                    del out[d]
            else:
                out[d] = -q
        return Radical(out)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Radical):
            other = _coerce(other)
            if other is None:
                return NotImplemented
        first, second = self.terms, other.terms
        if len(second) == 1:
            if not first:
                return self
            ((d2, q2),) = second.items()
            if d2 == 1:
                return Radical({d: q * q2 for d, q in first.items()})
            out = {}
            for d1, q1 in first.items():
                if d1 == 1:
                    out[d2] = q1 * q2
                else:
                    factor, d = _product(d1, d2)
                    out[d] = q1 * q2 * factor
            return Radical(out)
        if len(first) == 1:
            return other * self
        out = {}
        for d1, q1 in first.items():
            for d2, q2 in second.items():
                if d1 == 1:
                    d, value = d2, q1 * q2
                elif d2 == 1:
                    d, value = d1, q1 * q2
                else:
                    factor, d = _product(d1, d2)
                    value = q1 * q2 * factor
                if d in out:
                    total = out[d] + value
                    if total:
                        out[d] = total
                    else:
                        del out[d]
                else:
                    out[d] = value
        return Radical(out)

    __rmul__ = __mul__

    def inverse(self):
        terms = self.terms
        if not terms:
            raise ZeroDivisionError("division by zero in RADICALS")
        if len(terms) == 1:
            ((d, q),) = terms.items()
            return Radical({d: 1 / (q * d)})  # 1 / sqrt(d) = sqrt(d) / d
        # a + b sqrt(p), with a and b free of sqrt(p): the product with its
        # conjugate a - b sqrt(p) is free of sqrt(p)
        p = next(_generators(d)[0] for d in terms if d != 1)
        conjugate = Radical({
            d: (-q if (d < 0 if p == -1 else d % p == 0) else q) for d, q in terms.items()
        })
        return conjugate * (self * conjugate).inverse()

    def __truediv__(self, other):
        if not isinstance(other, Radical):
            other = _coerce(other)
            if other is None:
                return NotImplemented
        return self * other.inverse()

    def __rtruediv__(self, other):
        other = _coerce(other)
        if other is None:
            return NotImplemented
        return other * self.inverse()

    def __pow__(self, exponent):
        if not isinstance(exponent, int):
            return NotImplemented
        base = self if exponent >= 0 else self.inverse()
        out = RADICALS.one
        for _ in range(abs(exponent)):
            out = out * base
        return out


def _coerce(value):
    """A number that is not a Radical as one (None if it is not rational)."""
    if isinstance(value, int):
        return Radical({1: QQ(value)}) if value else RADICALS.zero
    if isinstance(value, QQ.dtype):
        return Radical({1: value}) if value else RADICALS.zero
    if isinstance(value, Fraction):
        return Radical({1: QQ(value.numerator, value.denominator)}) if value else RADICALS.zero
    return None


_from_sympy = {}


class RadicalField(*_DOMAIN_BASES):
    """The domain of `Radical`s (a field of characteristic zero)."""

    rep = "QQ<sqrt>"
    alias = "QQ_sqrt"
    dtype = Radical
    is_Numerical = True
    is_Exact = True
    has_assoc_Ring = False
    has_assoc_Field = True

    def __init__(self):
        self.zero = Radical({})
        self.one = Radical({1: QQ.one})

    def __eq__(self, other):
        return isinstance(other, RadicalField)

    def __hash__(self):
        return hash(self.rep)

    def __str__(self):
        return self.rep

    def get_field(self):
        return self

    def of_type(self, element):
        return isinstance(element, Radical)

    def convert(self, element, base=None):
        if isinstance(element, Radical):
            return element
        if base is not None and base != self:
            return self.convert_from(element, base)
        out = _coerce(element)
        if out is not None:
            return out
        if isinstance(element, sp.Basic):
            return self.from_sympy(element)
        if hasattr(element, "parent"):
            return self.convert_from(element, element.parent())
        raise CoercionFailed("cannot convert %r to %s" % (element, self))

    def from_ZZ(self, element, base):
        return _coerce(int(element))

    from_ZZ_python = from_ZZ_gmpy = from_ZZ

    def from_QQ(self, element, base):
        return _coerce(QQ.convert_from(element, base))

    from_QQ_python = from_QQ_gmpy = from_QQ

    def from_GaussianRationalField(self, element, base):
        out = {}
        if element.x:
            out[1] = QQ.convert(element.x)
        if element.y:
            out[-1] = QQ.convert(element.y)
        return Radical(out)

    from_GaussianIntegerRing = from_GaussianRationalField

    def from_QQ_sqrt(self, element, base):
        return element

    def from_sympy(self, value):
        """The Radical of a sympy number made of rationals, I and square
        roots of rationals with sums, products and integer powers
        (CoercionFailed for any other)."""
        try:
            return _from_sympy[value]
        except KeyError:
            pass
        out = _from_sympy[value] = self._from_sympy(value)
        return out

    def _from_sympy(self, value):
        if value.is_Rational:
            return _coerce(QQ(int(value.p), int(value.q)))
        if value is sp.I:
            return Radical({-1: QQ.one})
        if value.is_Mul:
            out = self.one
            for factor in value.args:
                out = out * self.from_sympy(factor)
            return out
        if value.is_Add:
            out = self.zero
            for term in value.args:
                out = out + self.from_sympy(term)
            return out
        if value.is_Pow and value.exp.is_Integer:
            return self.from_sympy(value.base) ** int(value.exp)
        if value.is_Pow and value.base.is_Rational and value.exp.is_Rational and value.exp.q == 2:
            # sqrt(p / q) = sqrt(p q) / q
            base, exponent = value.base, int(value.exp.p)
            s, d = _squarefree(int(base.p) * int(base.q))
            root = Radical({d: QQ(s, int(base.q))})
            return root ** exponent
        raise CoercionFailed("%s is not a sum of square roots of rationals" % (value,))

    def to_sympy(self, element):
        terms = []
        for d, q in sorted(element.terms.items(), key=lambda item: (abs(item[0]), item[0] < 0)):
            term = sp.Rational(int(q.numerator), int(q.denominator))
            if d < 0:
                term = term * sp.I
            if abs(d) != 1:
                term = term * sp.sqrt(abs(d))
            terms.append(term)
        return sp.Add(*terms)

    def is_positive(self, element):
        return self.to_sympy(element).is_positive

    def is_negative(self, element):
        return self.to_sympy(element).is_negative


RADICALS = RadicalField() if QQ is not None else None


def exact_number(value):
    """An exact number in its canonical form, as a sympy number: for a
    number of the field (sums and products of rationals, `I` and square
    roots of rationals), the sum of rationals times square roots of
    squarefree integers, found by exact arithmetic.

    `sympy.nsimplify` is not used for these: it identifies a number from
    its numerical value, and can return another number that agrees with it
    to 15 digits ($61 \\sqrt{35} / 35$ becomes a product of fractional
    powers of primes). It is used only for the numbers with floats (a
    charge or a dimension given as one), which have to be identified. Any
    other exact number is simplified as it is."""
    value = sp.sympify(value)
    try:
        return RADICALS.to_sympy(RADICALS.from_sympy(value))
    except CoercionFailed:
        pass
    if value.has(sp.Float):
        return sp.nsimplify(sp.expand(value))
    return sp.simplify(value)
