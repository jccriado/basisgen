r"""The Standard Model fields, and the SMEFT.

The gauge algebra is `sm_gauge_algebra` =
$\mathfrak{su}(3) \oplus \mathfrak{su}(2)$; hypercharge is the single U(1)
charge of each field. The Higgs doublet `phi` (and `phic`, its conjugate) and
the field strengths `B`, `W`, `G` are fields; the fermions are functions of the
number of flavors (`Q(1)`, `u(1)`, ...; 3 by default), each with its conjugate
(`Qc`, `uc`, ...). Fermions are 4-component spinors of definite chirality: `Q`
and `L` (named `l`) left-handed, `u`, `d` and `e` right-handed. `smeft(n)` is
the `EFT` of all of them, with 3 flavors by default:

```python
import basisgen as bg
from basisgen import standard_model as sm

print(sm.smeft().on_shell_basis(6).count(flavors=True))
```
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from basisgen.eft import EFT, Field
from basisgen.lorentz import L_spinor, R_spinor, field_strength, scalar
from basisgen.shortcuts import algebra, boson, fermion, irrep

from fractions import Fraction

if TYPE_CHECKING:
    from basisgen.representations import Irrep

sm_gauge_algebra = algebra('SU3 x SU2')


def sm_irrep(highest_weight_str) -> Irrep:
    r"""The irrep of $\mathfrak{su}(3) \oplus \mathfrak{su}(2)$ with Dynkin
    labels `highest_weight_str` ('1 0 1': a triplet doublet)."""
    return irrep('SU3 x SU2', highest_weight_str)


phi = Field(
    name='phi',
    lorentz_irrep=scalar,
    internal_irrep=sm_irrep('0 0 1'),
    charges=[Fraction(1, 2)],
    statistics=boson,
    dimension=1
)
phic = phi.conjugate

# Field strengths: one field each. In the counting of invariants and
# covariants, the pairs BL, BR, ... take their place
B = Field('B', field_strength, sm_irrep('0 0 0'), [0])
W = Field('W', field_strength, sm_irrep('0 0 2'), [0])
G = Field('G', field_strength, sm_irrep('1 1 0'), [0])

BL, BR = B.counting_fields()
WL, WR = W.counting_fields()
GL, GR = G.counting_fields()


def Q(number_of_flavors=3) -> Field:
    r"""Left-handed quark doublet, $(\mathbf{3}, \mathbf{2})$ with
    $Y = 1/6$."""
    return Field(
        name='Q',
        lorentz_irrep=L_spinor,
        internal_irrep=sm_irrep('1 0 1'),
        charges=[Fraction(1, 6)],
        statistics=fermion,
        dimension=Fraction(3, 2),
        number_of_flavors=number_of_flavors
    )


def Qc(number_of_flavors=3) -> Field:
    """The conjugate of `Q`."""
    return Q(number_of_flavors).conjugate


def u(number_of_flavors=3) -> Field:
    r"""Right-handed up quark, $(\mathbf{3}, \mathbf{1})$ with $Y = 2/3$."""
    return Field(
        name='u',
        lorentz_irrep=R_spinor,
        internal_irrep=sm_irrep('1 0 0'),
        charges=[Fraction(2, 3)],
        statistics=fermion,
        dimension=Fraction(3, 2),
        number_of_flavors=number_of_flavors
    )


def uc(number_of_flavors=3) -> Field:
    """The conjugate of `u`."""
    return u(number_of_flavors).conjugate


def d(number_of_flavors=3) -> Field:
    r"""Right-handed down quark, $(\mathbf{3}, \mathbf{1})$ with $Y = -1/3$."""
    return Field(
        name='d',
        lorentz_irrep=R_spinor,
        internal_irrep=sm_irrep('1 0 0'),
        charges=[-Fraction(1, 3)],
        statistics=fermion,
        dimension=Fraction(3, 2),
        number_of_flavors=number_of_flavors
    )


def dc(number_of_flavors=3) -> Field:
    """The conjugate of `d`."""
    return d(number_of_flavors).conjugate


def L(number_of_flavors=3) -> Field:
    r"""Left-handed lepton doublet `l`, $(\mathbf{1}, \mathbf{2})$ with
    $Y = -1/2$."""
    return Field(
        name='l',
        lorentz_irrep=L_spinor,
        internal_irrep=sm_irrep('0 0 1'),
        charges=[-Fraction(1, 2)],
        statistics=fermion,
        dimension=Fraction(3, 2),
        number_of_flavors=number_of_flavors
    )


def Lc(number_of_flavors=3) -> Field:
    """The conjugate of `L`."""
    return L(number_of_flavors).conjugate


def e(number_of_flavors=3) -> Field:
    r"""Right-handed charged lepton, $(\mathbf{1}, \mathbf{1})$ with
    $Y = -1$."""
    return Field(
        name='e',
        lorentz_irrep=R_spinor,
        internal_irrep=sm_irrep('0 0 0'),
        charges=[-1],
        statistics=fermion,
        dimension=Fraction(3, 2),
        number_of_flavors=number_of_flavors
    )


def ec(number_of_flavors=3) -> Field:
    """The conjugate of `e`."""
    return e(number_of_flavors).conjugate


def sm_fermions(number_of_flavors=3) -> list[Field]:
    """The SM fermions and their conjugates, with `number_of_flavors` flavors."""
    return [
        fermion(number_of_flavors)
        for fermion in [Q, Qc, u, uc, d, dc, L, Lc, e, ec]
    ]


sm_field_strengths = [B, W, G]
sm_field_strengths_explicit = sm_field_strengths  # name used before

sm_scalars = [phi, phic]


def sm_field_classes(number_of_flavors=1) -> dict[Field, str]:
    """Class ('phi', 'F' or 'psi') of each field of the counting, for the
    SMEFT with `number_of_flavors` flavors (fields that differ only in the
    number of flavors are equal, so the classes are those of any number)."""
    out = {}
    out.update({field: 'phi' for field in sm_scalars})
    out.update({
        part: 'F' for field in sm_field_strengths for part in field.counting_fields()
    })
    out.update({field: 'psi' for field in sm_fermions(number_of_flavors)})

    return out


def smeft(number_of_flavors=3) -> EFT:
    """The SMEFT with `number_of_flavors` flavors (3 by default): the
    `basisgen.EFT` of the SM fields."""
    return EFT(
        sm_gauge_algebra,
        sm_scalars + sm_field_strengths + sm_fermions(number_of_flavors)
    )


smeft_explicit = smeft  # name used before


__all__ = [
    "smeft", "sm_gauge_algebra", "sm_irrep", "phi", "phic", "B", "W", "G", "Q", "Qc",
    "u", "uc", "d", "dc", "L", "Lc", "e", "ec", "sm_fermions", "sm_scalars",
    "sm_field_strengths", "sm_field_classes",
]
