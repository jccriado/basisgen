"""Group theory in modules without a test file of their own: weights and
the names of the bases of irreps."""

import pytest

import basisgen as bg
from basisgen.irrep_bases import IrrepBasis
from basisgen.weights import Weight


def test_weight_comparisons():
    assert Weight([1, 0]) != (1, 0)
    assert Weight([1, 0]) != None  # noqa: E711
    assert Weight([1, 0]) in [None, Weight([1, 0])]
    assert Weight([1, 0]) == Weight((1, 0))


def test_weights_of_different_lengths_do_not_add():
    with pytest.raises(ValueError, match="different lengths"):
        Weight([1, 0]) + Weight([1])
    with pytest.raises(ValueError, match="different lengths"):
        Weight([1, 0]) - Weight([1, 0, 0])
    assert Weight([1, 0]) + Weight([0, 1]) == Weight([1, 1])


def test_conjugate_names_the_dual_basis():
    assert bg.conjugate is bg.dual
    assert IrrepBasis.of("conjugate") is IrrepBasis.DUAL
    assert IrrepBasis.of(" Dual ") is IrrepBasis.DUAL
    octet = bg.irrep("SU3", "1 1")
    assert octet.matrices("conjugate") == octet.matrices("dual")


def test_unknown_basis_lists_the_names():
    with pytest.raises(ValueError, match="use 'standard' or 'dual' \\(or 'conjugate'\\)"):
        IrrepBasis.of("transpose")
    with pytest.raises(ValueError, match="unknown basis"):
        bg.irrep("SU2", "1").matrices(2)
