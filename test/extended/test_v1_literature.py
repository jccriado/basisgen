"""v1 counting against numbers from the literature.

The numbers of independent SMEFT operators (on shell: equations of motion
and integration by parts removed; an operator and its hermitian conjugate
count as two) are known from the Hilbert series, Henning, Lu, Melia and
Murayama, arXiv:1512.03433:

    dimension            5     6     7      8
    one generation       2    84    30    993
    three generations   12  3045  1542  44807

These are the only checks of the suite whose oracle is not computed here.
"""

import pytest

from basisgen.standard_model import smeft

from .common import case

SMEFT_COUNTS = {
    1: {5: 2, 6: 84, 7: 30, 8: 993},
    3: {5: 12, 6: 3045, 7: 1542, 8: 44807},
}

QUICK = {(1, 5), (1, 6), (3, 5)}


def _cases():
    return [
        case(
            flavors, dimension, count,
            ext=(flavors, dimension) not in QUICK,
            id="nf%d-dim%d" % (flavors, dimension),
        )
        for flavors, counts in SMEFT_COUNTS.items()
        for dimension, count in counts.items()
    ]


@pytest.mark.parametrize("flavors, dimension, count", _cases())
def test_smeft_counts(flavors, dimension, count):
    invariants = smeft(flavors).invariants(
        dimension, ignore_lower_dimension=True, verbose=False
    )
    assert invariants.count(flavors=True) == count


def test_lower_dimensions_are_included_by_default():
    # `invariants(n)` counts everything up to dimension n: 1 operator of
    # dimension 2, 13 of dimension 4 and 2 of dimension 5 (the kinetic terms
    # are removed by the equations of motion)
    assert smeft(1).invariants(5).count(flavors=True) == 1 + 13 + 2
    only_5 = smeft(1).invariants(5, ignore_lower_dimension=True)
    assert only_5.count(flavors=True) == 2


def test_off_shell_counts_are_larger():
    on_shell = smeft(1).invariants(6, ignore_lower_dimension=True)
    off_shell = smeft(1).invariants(
        6, ignore_lower_dimension=True, use_eom=False
    )
    assert on_shell.count(flavors=True) == 84
    assert off_shell.count(flavors=True) > 84


def test_argument_names_of_the_two_invariants():
    """`EFT.invariants` takes `ignore_lower_dimension`, `FieldContent.invariants`
    takes `ignore_lower_dimensions`: pinned, because either spelling given
    to the other function is a TypeError."""
    theory = smeft(1)
    with pytest.raises(TypeError):
        theory.invariants(5, ignore_lower_dimensions=True)
