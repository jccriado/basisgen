"""Model documents: operator documents with a theory section, for the
usual kinds of models.

Every function returns an operator document (`serialization`), with the
settings of `explicit_basis.green_basis` (NDR, 4D $C$ signs, statistics, IBP,
all dimensions, `epsilon_policy="matchmaker"`) and the hermiticity analysis, and a
theory section (`theory`) that records what a writer needs: the masses, the
Wilson coefficients (`wilson_coefficient` on the parameters), the Majorana
fields and the base fields.

- The Standard Model and its extensions: `sm_algebra`, `sm_fields` (the SM
  fields of `basisgen.standard_model`, possibly embedded in an algebra with more
  factors and U(1)s), `sm_extension_document` (a UV model: the SM plus new
  fields, the general theory of them all; the SM fields are its
  `base_fields`) and `sm_eft_document` (the EFT of the SM plus light new
  fields, every coefficient a Wilson coefficient).
- Any theory: `light_theory_documents` (the renormalizable theory of some
  light fields and their EFT), `extension_document` (a UV model: the light
  fields plus new ones; the light fields are its `base_fields`) and
  `standalone_document` (a model on no base, the complete theory by
  default).

A field in a document is named by `Field.name`; the SM fields are those of
`basisgen.standard_model` (phi, Q, u, d, l, e, B, W, G). The masses and the base
fields are given by name, so two fields cannot share one, and a new field
cannot have the name of a base field (ValueError).
"""

from __future__ import annotations

import copy
import warnings
from typing import TYPE_CHECKING

from basisgen.eft import EFT
from basisgen.explicit_basis import green_basis
from basisgen.representations import Irrep
from basisgen.serialization import check_distinct_names
from basisgen.shortcuts import algebra
from basisgen.standard_model import smeft
from basisgen.theory import canonical_theory, free_theory
from basisgen.weights import Weight

if TYPE_CHECKING:
    from basisgen.algebras import SemisimpleAlgebra
    from basisgen.eft import Field

SM_ALGEBRA = "SU3 x SU2"


def sm_algebra(extra_algebra=None) -> SemisimpleAlgebra:
    """The gauge algebra of the SM extended by `extra_algebra` (e.g.
    "SU2", "SU3 x SU2"): the SM's factors first, the new ones after them."""
    return algebra(SM_ALGEBRA + (" x " + extra_algebra if extra_algebra else ""))


def _embedded(field, algebra_, extra_rank, extra_charges):
    """`field` (an SM field) in the extended algebra: its highest weight with
    the new factors' zeros, its charges with the new U(1)s' zeros."""
    out = copy.copy(field)
    out.internal_irrep = Irrep(algebra_, Weight(list(field.internal_irrep.highest_weight) + [0] * extra_rank))
    out.charges = list(field.charges) + [0] * extra_charges
    return out


def _flavors(number_of_flavors, n_flavors):
    """`number_of_flavors`, or `n_flavors` (its name before) if given."""
    return number_of_flavors if n_flavors is None else n_flavors


def sm_fields(number_of_flavors=3, extra_algebra=None, extra_charges=0, *,
              n_flavors=None) -> list[Field]:
    """The SM's fields (`basisgen.standard_model`, `number_of_flavors`
    flavors), embedded in the SM extended by `extra_algebra` and
    `extra_charges` new U(1)s, as singlets of them."""
    fields = list(smeft(_flavors(number_of_flavors, n_flavors)).fields)
    if not extra_algebra and not extra_charges:
        return fields
    extended = sm_algebra(extra_algebra)
    return [
        _embedded(f, extended, extended.rank - algebra(SM_ALGEBRA).rank, extra_charges)
        for f in fields
    ]


def _check_new_names(base_fields, new_fields):
    """Raise ValueError if a new field has the name of a base field."""
    taken = sorted({field.base_name for field in base_fields} & {field.base_name for field in new_fields})
    if taken:
        raise ValueError(
            "new fields with the name of a base field: {} (rename them; the base fields are {})".format(
                ", ".join(taken), ", ".join(sorted({field.base_name for field in base_fields})))
        )


def basis_document(algebra_, fields, dimension) -> dict:
    """The document of every operator of `fields` up to `dimension`
    (`explicit_basis.green_basis`, with the hermiticity analysis), no
    theory. `algebra_`: a `SemisimpleAlgebra` or its name; None or "" for
    no gauge group (every field a singlet: `Field(..., internal_irrep=None)`)."""
    if isinstance(algebra_, str):
        algebra_ = algebra(algebra_)
    fields = list(fields)
    check_distinct_names(fields)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return green_basis(EFT(algebra_, fields), dimension).to_document(hermiticity=True)


def _names(fields):
    """The document names of `fields` (conjugates are not separate fields)."""
    return {field.name for field in fields if not field.is_conjugate}


def sm_extension_document(new_fields, masses, number_of_flavors=3, complete=False, majorana=(),
                          extra_algebra=None, extra_charges=0, dimension=4, *,
                          n_flavors=None) -> dict:
    r"""A UV model: the SM (with `number_of_flavors` flavors) plus `new_fields`
    (`Field`s of $SU(3) \times SU(2)$ and the hypercharge, conjugates included)
    up to `dimension` (four by default), with the general theory
    (`theory.canonical_theory`): canonical kinetic terms, the new fields'
    `masses` ({field name: mass parameter}), a free coupling for every other
    operator, those above dimension four (Wilson coefficients) included.
    `complete`, `majorana`: see `canonical_theory`. The SM fields are the
    theory's `base_fields`: their mass terms are the base model's.

    New gauge groups: `extra_algebra` (simple factors after the SM's, e.g.
    "SU2") and `extra_charges` (new U(1)s after the hypercharge); the new
    fields are then written on `sm_algebra(extra_algebra)` with every
    charge, and the SM fields are embedded as singlets (`sm_fields`)."""
    number_of_flavors = _flavors(number_of_flavors, n_flavors)
    base, new_fields = sm_fields(number_of_flavors, extra_algebra, extra_charges), list(new_fields)
    _check_new_names(base, new_fields)
    doc = basis_document(sm_algebra(extra_algebra), base + new_fields, dimension)
    doc["theory"] = canonical_theory(
        doc, masses, renormalizable=False, complete=complete, majorana=majorana,
        base_fields=_names(base),
    )
    return doc


def sm_eft_document(new_fields=(), dimension=6, number_of_flavors=3, masses=None,
                    extra_algebra=None, extra_charges=0, canonical=False, *,
                    n_flavors=None) -> dict:
    """The EFT of the SM (with `number_of_flavors` flavors) plus light `new_fields`
    up to `dimension`: every operator with a free Wilson coefficient
    (`theory.free_theory`, the renormalizable ones the matching's shifts);
    `masses` ({field name: mass parameter}) give the particle classes their
    masses. The SM fields are the theory's `base_fields`. Without new
    fields, the SMEFT. `canonical`: the kinetic and mass operators carry
    their canonical factors (`free_theory`)."""
    number_of_flavors = _flavors(number_of_flavors, n_flavors)
    base, new_fields = sm_fields(number_of_flavors, extra_algebra, extra_charges), list(new_fields)
    _check_new_names(base, new_fields)
    doc = basis_document(sm_algebra(extra_algebra), base + new_fields, dimension)
    doc["theory"] = free_theory(doc, masses=masses, base_fields=_names(base), canonical=canonical)
    return doc


def light_theory_documents(algebra_, light_fields, light_masses=None, eft_dimension=6,
                           complete=False) -> tuple[dict, dict]:
    """(base, eft): the renormalizable theory of `light_fields`
    (`canonical_theory` with `light_masses`) and their EFT up to
    `eft_dimension` (`free_theory`: every coefficient a Wilson coefficient).
    A UV model on them is `extension_document`."""
    base_doc = basis_document(algebra_, light_fields, 4)
    base_doc["theory"] = canonical_theory(base_doc, dict(light_masses or {}), complete=complete)
    eft_doc = basis_document(algebra_, light_fields, eft_dimension)
    eft_doc["theory"] = free_theory(eft_doc)
    return base_doc, eft_doc


def extension_document(algebra_, light_fields, new_fields, masses, dimension=4, complete=False,
                       majorana=()) -> dict:
    """A UV model on light fields (those of `light_theory_documents`): the
    light and `new_fields` up to `dimension`, the general theory
    (`canonical_theory` with the new fields' `masses`). The light fields are
    the theory's `base_fields`: their own operators are the base theory's."""
    light_fields, new_fields = list(light_fields), list(new_fields)
    _check_new_names(light_fields, new_fields)
    doc = basis_document(algebra_, light_fields + new_fields, dimension)
    doc["theory"] = canonical_theory(
        doc, masses, renormalizable=dimension <= 4, complete=complete, majorana=majorana,
        base_fields=_names(light_fields),
    )
    return doc


def standalone_document(algebra_, fields, masses, dimension=4, complete=True, majorana=()) -> dict:
    """A model on no base: every operator of `fields` up to `dimension`, the
    general theory (`canonical_theory`; `complete` by default: nothing left
    out, the theory one loop closes on)."""
    doc = basis_document(algebra_, fields, dimension)
    doc["theory"] = canonical_theory(
        doc, masses, renormalizable=dimension <= 4, complete=complete, majorana=majorana,
    )
    return doc


__all__ = [
    "SM_ALGEBRA", "basis_document", "extension_document", "light_theory_documents",
    "sm_algebra", "sm_eft_document", "sm_extension_document", "sm_fields", "standalone_document",
]
