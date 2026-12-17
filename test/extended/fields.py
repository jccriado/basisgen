"""Field factories for the extended tests."""

from fractions import Fraction

from basisgen import EFT, Field, Operator, L_spinor, R_spinor, algebra, boson, fermion, irrep, scalar, vector
from basisgen.explicit import SlotList
from basisgen.lorentz import Chirality, spinor_type

KINDS = ("S", "L", "R", "D", "V", "X", "A")


def make_field(name, kind, rep=None, charges=(), flavors=1):
    """A field of the given kind: 'S' scalar, 'L'/'R' chiral fermion, 'D'
    Dirac fermion, 'V' vector (Proca), 'X' field strength, 'A' formal gauge
    field. `rep` is an internal irrep (None: no gauge group)."""
    charges = list(charges)
    if kind == "S":
        return Field(name, scalar, rep, charges, boson, 1, number_of_flavors=flavors)
    if kind == "V":
        return Field(name, vector, rep, charges, boson, 1, number_of_flavors=flavors)
    if kind in ("L", "R"):
        return Field(name, L_spinor if kind == "L" else R_spinor, rep, charges, fermion,
                     Fraction(3, 2), number_of_flavors=flavors)
    if kind == "D":
        return Field(name, None, rep, charges, fermion, Fraction(3, 2),
                     number_of_flavors=flavors, lorentz=spinor_type(Chirality.DIRAC))
    if kind == "X":
        return Field.strength_tensor(name, rep, charges)
    if kind == "A":
        return Field.gauge_field(name, rep, charges)
    raise ValueError(kind)


def with_conjugate(field):
    return [field, field.conjugate]


def model(group, specs):
    """(EFT, {name: Field}) of a gauge group ('' for none) and field specs

        (name, kind, Dynkin labels, charges, flavors, real)

    (the last three optional: no charges, one flavor, complex). Complex
    fields are listed with their conjugates; real ones (and field
    strengths) alone."""
    fields, by_name = [], {}
    for spec in specs:
        name, kind, weight = spec[:3]
        charges = spec[3] if len(spec) > 3 else ()
        flavors = spec[4] if len(spec) > 4 else 1
        real = spec[5] if len(spec) > 5 else False
        rep = irrep(group, weight) if group else None
        field = make_field(name, kind, rep, charges, flavors)
        by_name[name] = field
        if real or kind in ("X", "A"):
            fields.append(field)
        else:
            fields += with_conjugate(field)
            by_name[name + "*"] = field.conjugate
    return EFT(algebra(group) if group else None, fields), by_name


# Fields without gauge group, for the Lorentz tests (several of each kind,
# so that slots can be distinguishable)

def lorentz_field(kind, number=0, flavors=1):
    return make_field("%s%d" % (kind.lower(), number), kind, None, (), flavors)


# Typed names: the first letter of a name is its kind, a trailing '*' the
# conjugate; equal names are the same field ("L1", "L1*", "X2", ...)

def _typed_fields(names, flavors=1):
    fields = {}
    for name in names:
        key = name.rstrip("*")
        if key not in fields:
            fields[key] = make_field("f" + key, key[0], None, (), flavors)
    return {
        name: fields[name.rstrip("*")].conjugate if name.endswith("*") else fields[name.rstrip("*")]
        for name in names
    }


def typed_slot_list(spec):
    """SlotList of [(typed name, number of derivatives)]."""
    fields = _typed_fields([name for name, _ in spec])
    return SlotList([(fields[name], n) for name, n in spec])


def typed_operator(content, flavors=1):
    """Operator (field content) of {typed name: multiplicity}."""
    fields = _typed_fields(list(content), flavors)
    return Operator({fields[name]: multiplicity for name, multiplicity in content.items()})


def content_id(content, n_derivatives=0):
    text = " ".join(name if m == 1 else "%s^%d" % (name, m) for name, m in content.items())
    return text + (" D%d" % n_derivatives if n_derivatives else "")
