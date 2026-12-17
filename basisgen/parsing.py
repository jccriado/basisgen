from basisgen.algebras import Series, SimpleAlgebra, SemisimpleAlgebra
from basisgen.lorentz import lorentz_algebra
from basisgen.weights import Weight

import re


def parse_weight(code):
    return Weight(map(int, code.split()))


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


def parse_simple_factor(code):
    """The algebra of one factor, in group ('SU3') or algebra ('A2')
    notation. 'SO4' is the semisimple A1 + A1."""
    if code in _HINTS:
        raise _not_an_algebra(code, _HINTS[code])

    match = _GROUP.fullmatch(code)
    if match:
        series, N = match.group(1), int(match.group(2))
        if series == 'SU':
            return SimpleAlgebra(Series.A, N - 1)
        if series == 'Sp':
            if N % 2:
                raise _not_an_algebra(code, "Sp(N) needs N even: Sp4 is C2")
            return SimpleAlgebra(Series.C, N // 2)
        if N == 4:
            return lorentz_algebra
        if N % 2:
            return SimpleAlgebra(Series.B, (N - 1) // 2)
        return SimpleAlgebra(Series.D, N // 2)

    match = _ALGEBRA.fullmatch(code)
    if match:
        return SimpleAlgebra(Series[match.group(1)], int(match.group(2)))

    raise _not_an_algebra(code)


def parse_algebra(code):
    """The algebra a string names: 'SU3 x SU2' (groups), 'A2 + A1'
    (algebras), a single one, or '' (no gauge group: the trivial algebra,
    whose only irrep is the singlet `irrep('', '')`). Factors can be in
    either notation with either separator ('E6 x SU3')."""
    code = code.replace(' ', '')

    if not code:
        return SemisimpleAlgebra([])

    if '+' in code and 'x' in code:
        raise ValueError(
            "Mixed algebra-style and group-style notation in '{}'".format(code)
        )

    if '+' in code or 'x' in code:
        return sum(
            map(parse_simple_factor, re.split(r'[+x]', code)),
            SemisimpleAlgebra([])
        )

    return parse_simple_factor(code)
