from basisgen.irrep_bases import IrrepBasis
from basisgen.parsing import parse_algebra, parse_weight
from basisgen.representations import Irrep
from basisgen.statistics import Statistics

algebra = parse_algebra


def irrep(algebra, highest_weight):
    """The irrep of `algebra` ('SU3', 'SU3 x SU2', ...) with the given
    Dynkin labels ('1 0', '1 0 1', ...): one non-negative integer per
    simple root, those of all factors in a row."""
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


boson = Statistics.BOSON
fermion = Statistics.FERMION

standard = IrrepBasis.STANDARD
dual = conjugate = IrrepBasis.DUAL
