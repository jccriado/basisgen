import dataclasses
import enum

from basisgen.algebras import Series, SimpleAlgebra, SemisimpleAlgebra
from basisgen.representations import Irrep
from basisgen.weights import Weight


lorentz_algebra = SemisimpleAlgebra([
    SimpleAlgebra(Series.A, 1),
    SimpleAlgebra(Series.A, 1)
])


def lorentz_irrep(n, m):
    return Irrep(lorentz_algebra, Weight([round(2*n), round(2*m)]))


scalar = lorentz_irrep(0, 0)
L_spinor = lorentz_irrep(1/2, 0)
R_spinor = lorentz_irrep(0, 1/2)
vector = lorentz_irrep(1/2, 1/2)
L_tensor = lorentz_irrep(1, 0)
R_tensor = lorentz_irrep(0, 1)


# Explicit operators: Lorentz content of a field in 4-vector / Dirac-spinor
# language


class Chirality(enum.Enum):
    L = "L"
    R = "R"
    DIRAC = "Dirac"

    @property
    def opposite(self):
        return {
            Chirality.L: Chirality.R,
            Chirality.R: Chirality.L,
            Chirality.DIRAC: Chirality.DIRAC,
        }[self]


class LorentzKind(enum.Enum):
    SCALAR = "scalar"
    SPINOR = "spinor"
    VECTOR = "vector"
    FIELD_STRENGTH = "field_strength"
    GAUGE_FIELD = "gauge_field"


_N_INDICES = {
    LorentzKind.VECTOR: 1,
    LorentzKind.FIELD_STRENGTH: 2,
    LorentzKind.GAUGE_FIELD: 1,
}


@dataclasses.dataclass(frozen=True)
class LorentzType:
    """Lorentz content of an (unconjugated) field, for explicit operators.

    Spinors are 4-component Dirac spinors, with `chirality` telling which
    projector leaves them invariant (`P_L psi = psi` for `Chirality.L`).
    """

    kind: LorentzKind
    chirality: Chirality = None

    def __str__(self):
        if self.kind == LorentzKind.SPINOR:
            return "spinor({})".format(self.chirality.value)
        return self.kind.value

    __repr__ = __str__

    @property
    def is_spinor(self):
        return self.kind == LorentzKind.SPINOR

    @property
    def is_vector(self):
        return self.kind == LorentzKind.VECTOR

    @property
    def is_field_strength(self):
        return self.kind == LorentzKind.FIELD_STRENGTH

    @property
    def is_gauge_field(self):
        """A formal gauge field A_mu (BMHV counterterms): its index and its
        derivatives form one totally symmetric index group."""
        return self.kind == LorentzKind.GAUGE_FIELD

    @property
    def n_indices(self):
        """Number of vector indices of the field itself."""
        return _N_INDICES.get(self.kind, 0)

    @property
    def counting_irreps(self):
        """Irreps of the Lorentz algebra whose sum is this Lorentz type: those
        of its fields in the counting of invariants and covariants."""
        return {
            LorentzKind.SCALAR: [scalar],
            LorentzKind.SPINOR: {
                Chirality.L: [L_spinor],
                Chirality.R: [R_spinor],
                Chirality.DIRAC: [L_spinor, R_spinor],
            }.get(self.chirality),
            LorentzKind.VECTOR: [vector],
            LorentzKind.FIELD_STRENGTH: [L_tensor, R_tensor],
            # this kind is not counted: only so that nothing breaks
            LorentzKind.GAUGE_FIELD: [vector],
        }[self.kind]

    @staticmethod
    def from_irrep(lorentz_irrep):
        """Lorentz type of an irrep of the Lorentz algebra, or None if there is
        none."""
        return {
            scalar: scalar_type,
            L_spinor: spinor_type(Chirality.L),
            R_spinor: spinor_type(Chirality.R),
            vector: vector_type,
        }.get(lorentz_irrep)


def spinor_type(chirality):
    return LorentzType(LorentzKind.SPINOR, Chirality(chirality))


# A Dirac (vector-like) fermion: both chiralities in one 4-component field.
# It has no irrep of the Lorentz algebra, so it is a `LorentzType`, which
# `Field` takes in place of the irrep: Field("psi", Dirac_spinor, ...).
Dirac_spinor = spinor_type(Chirality.DIRAC)

scalar_type = LorentzType(LorentzKind.SCALAR)
vector_type = LorentzType(LorentzKind.VECTOR)

# A field strength F_{mu nu}: the sum of the irreps (1, 0) and (0, 1) of the
# Lorentz algebra, so also a `LorentzType` in place of the irrep:
# Field("W", field_strength, ...).
field_strength = field_strength_type = LorentzType(LorentzKind.FIELD_STRENGTH)
gauge_field_type = LorentzType(LorentzKind.GAUGE_FIELD)
