from __future__ import annotations

from basisgen.algebras import Algebra, Series, SimpleAlgebra, SemisimpleAlgebra
from basisgen.weights import Weight

import numbers
import re


def parse_weight(code):
    """The weight of a string of integers ('1 0 1'), a sequence of them, or
    one integer (for an algebra of rank 1)."""
    if isinstance(code, str):
        labels = code.split()
    elif isinstance(code, numbers.Number):
        labels = [code]
    else:
        try:
            labels = list(code)
        except TypeError:
            raise TypeError(
                "Dynkin labels are given as a string of integers ('1 0') or a "
                "list of them ([1, 0]), not {!r}".format(code)
            ) from None
    return Weight(_parse_label(label, code) for label in labels)


def _parse_label(label, code):
    """One Dynkin label as an int (an integer, a string of digits or a float
    with an integer value), or a ValueError."""
    if isinstance(label, numbers.Integral) and not isinstance(label, bool):
        return int(label)
    if isinstance(label, str) and re.fullmatch(r'[+-]?[0-9]+', label):
        return int(label)
    if isinstance(label, float) and label.is_integer():
        return int(label)
    alone = label is code or (isinstance(code, str) and [label] == code.split())
    where = "" if alone else " in {!r}".format(code)
    raise ValueError(
        "{!r}{} is not a Dynkin label: the labels of an irrep are "
        "non-negative integers, separated by spaces ('1 0') or in a list "
        "([1, 0])".format(label, where)
    )


_GROUP = re.compile(r'(SU|SO|Sp)([0-9]+)')
_ALGEBRA = re.compile(r'([A-G])([0-9]+)')

_HINTS = {
    'SO3': "use SU2 (the vector of SO(3) is its irrep '2')",
    'SO6': "use SU4 (the vector of SO(6) is its irrep '0 1 0')",
    'Sp2': "use SU2",
    'SU1': "there is no SU(1)",
    'SO2': "SO(2) = U(1): give it as a charge of the fields",
}


def _not_an_algebra(code, why=None):
    if why is None and re.fullmatch(r'[Uu]\(?1\)?', code):
        why = "U(1) factors are not part of the algebra: give them as charges of the fields"
    return ValueError(
        "'{}' is not a simple Lie algebra{}. Write groups as SU<N>, SO<N>, Sp<2N> "
        "or algebras as A<n>, B<n>, C<n>, D<n>, E6, E7, E8, F4, G2, and products "
        "as 'SU3 x SU2' or 'A2 + A1'".format(code, " ({})".format(why) if why else "")
    )


# Algebras out of the range of their series that are others
_RANK_HINTS = {
    (Series.B, 1): "B1 = A1: use A1, or SU2",
    (Series.C, 1): "C1 = A1: use A1, or SU2",
    (Series.D, 1): "D1 is SO(2) = U(1): give it as a charge of the fields",
    (Series.D, 2): "D2 = A1 + A1: use 'A1 + A1', or 'SU2 x SU2'",
    (Series.D, 3): "D3 = A3: use A3, or SU4",
    (Series.E, 3): "E3 = A2 + A1: use 'A2 + A1', or 'SU3 x SU2'",
    (Series.E, 4): "E4 = A4: use A4, or SU5",
    (Series.E, 5): "E5 = D5: use D5, or SO10",
}


def _simple_algebra(code, series, rank):
    """The simple algebra of a series and rank, or the ValueError of
    `_not_an_algebra` for `code`."""
    try:
        return SimpleAlgebra(series, rank)
    except SimpleAlgebra.IncorrectRank as error:
        if (series, rank) in _RANK_HINTS:
            why = _RANK_HINTS[series, rank]
        elif _GROUP.fullmatch(code):
            why = "there is no {}({})".format(*_GROUP.fullmatch(code).groups())
        else:
            why = "the rank n of {}<n> must satisfy {}".format(series, error.rank_bounds)
        raise _not_an_algebra(code, why) from None


def parse_simple_factor(code):
    """The algebra of one factor, in group ('SU3') or algebra ('A2')
    notation. 'SO4' is the semisimple A1 + A1."""
    if code in _HINTS:
        raise _not_an_algebra(code, _HINTS[code])

    match = _GROUP.fullmatch(code)
    if match:
        series, N = match.group(1), int(match.group(2))
        if series == 'SU':
            return _simple_algebra(code, Series.A, N - 1)
        if series == 'Sp':
            if N % 2:
                raise _not_an_algebra(code, "Sp(N) needs N even: Sp4 is C2")
            return _simple_algebra(code, Series.C, N // 2)
        if N == 4:
            # the Lorentz algebra, as a new object (not the shared one)
            return SemisimpleAlgebra([SimpleAlgebra(Series.A, 1), SimpleAlgebra(Series.A, 1)])
        if N % 2:
            return _simple_algebra(code, Series.B, (N - 1) // 2)
        return _simple_algebra(code, Series.D, N // 2)

    match = _ALGEBRA.fullmatch(code)
    if match:
        return _simple_algebra(code, Series[match.group(1)], int(match.group(2)))

    raise _not_an_algebra(code)


def parse_algebra(code) -> SimpleAlgebra | SemisimpleAlgebra:
    """The algebra a string names: 'SU3 x SU2' (groups), 'A2 + A1'
    (algebras), a single one, or '' (no gauge group: the trivial algebra,
    whose only irrep is the singlet `irrep('', '')`). Factors can be in
    either notation with either separator ('E6 x SU3'). An algebra is
    returned as it is, and None is the trivial algebra."""
    if isinstance(code, Algebra):
        return code
    if code is None:
        return SemisimpleAlgebra([])
    if not isinstance(code, str):
        raise TypeError(
            "an algebra is given by its name ('SU3 x SU2') or made with "
            "basisgen.algebra, not {!r}".format(code)
        )
    name = code
    code = code.replace(' ', '')

    if not code:
        return SemisimpleAlgebra([])

    if '+' in code and 'x' in code:
        raise ValueError(
            "'{}' mixes the separators '+' and 'x': write a product with one of "
            "them, as 'SU3 x SU2' or 'A2 + A1' (either notation for the "
            "factors)".format(name)
        )

    if '+' in code or 'x' in code:
        factors = re.split(r'[+x]', code)
        if not all(factors):
            raise _not_an_algebra(name, "an empty factor next to a separator '+' or 'x'")
        return sum(map(parse_simple_factor, factors), SemisimpleAlgebra([]))

    return parse_simple_factor(code)
