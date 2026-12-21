import enum


class IrrepBasis(enum.Enum):
    STANDARD = 1
    DUAL = 2

    @staticmethod
    def of(value):
        """The `IrrepBasis` that `value` names: a member, 'standard' or
        'dual' (or 'conjugate', as `basisgen.conjugate` is `basisgen.dual`)."""
        if isinstance(value, IrrepBasis):
            return value
        if isinstance(value, str):
            name = value.strip().upper()
            if name == "CONJUGATE":
                return IrrepBasis.DUAL
            if name in IrrepBasis.__members__:
                return IrrepBasis[name]
        raise ValueError(
            "unknown basis {!r}: use 'standard' or 'dual' (or 'conjugate')".format(value)
        )
