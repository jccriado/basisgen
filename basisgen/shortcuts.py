from __future__ import annotations

from basisgen.algebras import SemisimpleAlgebra, SimpleAlgebra
from basisgen.irrep_bases import IrrepBasis
from basisgen.parsing import parse_algebra, parse_weight
from basisgen.representations import Irrep
from basisgen.statistics import Statistics


def algebra(name) -> SimpleAlgebra | SemisimpleAlgebra:
    """The semisimple Lie algebra of a gauge (or global) group: its simple
    factors, in group notation ('SU3 x SU2', with SU, SO and Sp) or algebra
    notation ('A2 + A1', with A to G), and '' for none. U(1) factors are
    not part of it: they are given by the charges of the fields.

    `irrep` and `EFT` take the algebra or its name."""
    return parse_algebra(name)


def irrep(algebra, highest_weight) -> Irrep:
    """The irrep of `algebra` (made with `algebra`, or its name: 'SU3',
    'SU3 x SU2', ...) with the given Dynkin labels ('1 0', '1 0 1', ...):
    one non-negative integer per simple root, those of all factors in a
    row, as a string or a list. A `basisgen.group_theory.Irrep`."""
    parsed, weight = parse_algebra(algebra), parse_weight(highest_weight)
    labels = list(weight)
    if len(labels) != parsed.rank:
        raise ValueError(
            "'{}' has {} Dynkin labels, but {} has rank {}: an irrep is given by "
            "one label per simple root (the triplet of SU3 is '1 0')".format(
                highest_weight, len(labels), algebra or "the trivial algebra", parsed.rank
            )
        )
    if any(label < 0 for label in labels):
        raise ValueError(
            "'{}': the Dynkin labels of an irrep are non-negative".format(highest_weight)
        )
    return Irrep(parsed, weight)


# Names of the values of options, which also take their names as strings
# ('boson', 'fermion', 'standard', 'dual').

boson = Statistics.BOSON
fermion = Statistics.FERMION

standard = IrrepBasis.STANDARD
"""The basis of an irrep in which its fields' indices are written: an index
that contracts with a field (in `basisgen.singlets`)."""

dual = conjugate = IrrepBasis.DUAL
"""The dual basis of an irrep: an index that contracts with the conjugate
of a field (in `basisgen.singlets`)."""
