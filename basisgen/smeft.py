from basisgen import (
    irrep, algebra, scalar, L_spinor, R_spinor,
    boson, fermion, Field, EFT
)

from fractions import Fraction

sm_gauge_algebra = algebra('SU3 x SU2')


def sm_irrep(highest_weight_str):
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
B = Field.strength_tensor('B', sm_irrep('0 0 0'), [0])
W = Field.strength_tensor('W', sm_irrep('0 0 2'), [0])
G = Field.strength_tensor('G', sm_irrep('1 1 0'), [0])

BL, BR = B.counting_fields()
WL, WR = W.counting_fields()
GL, GR = G.counting_fields()


def Q(number_of_flavors=1):
    return Field(
        name='Q',
        lorentz_irrep=L_spinor,
        internal_irrep=sm_irrep('1 0 1'),
        charges=[Fraction(1, 6)],
        statistics=fermion,
        dimension=1.5,
        number_of_flavors=number_of_flavors
    )


def Qc(number_of_flavors=1):
    return Q(number_of_flavors).conjugate


def u(number_of_flavors=1):
    return Field(
        name='u',
        lorentz_irrep=R_spinor,
        internal_irrep=sm_irrep('1 0 0'),
        charges=[Fraction(2, 3)],
        statistics=fermion,
        dimension=1.5,
        number_of_flavors=number_of_flavors
    )


def uc(number_of_flavors=1):
    return u(number_of_flavors).conjugate


def d(number_of_flavors=1):
    return Field(
        name='d',
        lorentz_irrep=R_spinor,
        internal_irrep=sm_irrep('1 0 0'),
        charges=[-Fraction(1, 3)],
        statistics=fermion,
        dimension=1.5,
        number_of_flavors=number_of_flavors
    )


def dc(number_of_flavors=1):
    return d(number_of_flavors).conjugate


def L(number_of_flavors=1):
    return Field(
        name='l',
        lorentz_irrep=L_spinor,
        internal_irrep=sm_irrep('0 0 1'),
        charges=[-Fraction(1, 2)],
        statistics=fermion,
        dimension=1.5,
        number_of_flavors=number_of_flavors
    )


def Lc(number_of_flavors=1):
    return L(number_of_flavors).conjugate


def e(number_of_flavors=1):
    return Field(
        name='e',
        lorentz_irrep=R_spinor,
        internal_irrep=sm_irrep('0 0 0'),
        charges=[-1],
        statistics=fermion,
        dimension=1.5,
        number_of_flavors=number_of_flavors
    )


def ec(number_of_flavors=1):
    return e(number_of_flavors).conjugate


def sm_fermions(number_of_flavors):
    return [
        fermion(number_of_flavors)
        for fermion in [Q, Qc, u, uc, d, dc, L, Lc, e, ec]
    ]


sm_field_strengths = [B, W, G]
sm_field_strengths_explicit = sm_field_strengths  # name used before

sm_scalars = [phi, phic]


def sm_field_classes(number_of_flavors=1):
    """Class (phi, F or psi) of each field of the counting."""
    out = {}
    out.update({field: 'phi' for field in sm_scalars})
    out.update({
        part: 'F' for field in sm_field_strengths for part in field.counting_fields()
    })
    out.update({field: 'psi' for field in sm_fermions(1)})

    return out


def smeft(number_of_flavors=1):
    """The SMEFT, for the counting (`invariants`, `covariants`) and for the
    explicit operators (`explicit_operators`)."""
    return EFT(
        sm_gauge_algebra,
        sm_scalars + sm_field_strengths + sm_fermions(number_of_flavors)
    )


smeft_explicit = smeft  # name used before
