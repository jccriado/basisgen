import enum


class Statistics(enum.Enum):
    BOSON = 1
    FERMION = 2

    @staticmethod
    def of(value):
        """The `Statistics` that `value` names: a member, or one of
        'boson' / 'symmetric' and 'fermion' / 'antisymmetric'."""
        if isinstance(value, Statistics):
            return value
        if isinstance(value, str) and value.strip().lower() in _NAMES:
            return _NAMES[value.strip().lower()]
        raise ValueError(
            "unknown statistics {!r}: use 'boson' (or 'symmetric') or "
            "'fermion' (or 'antisymmetric')".format(value)
        )


_NAMES = {
    "boson": Statistics.BOSON,
    "symmetric": Statistics.BOSON,
    "fermion": Statistics.FERMION,
    "antisymmetric": Statistics.FERMION,
}
