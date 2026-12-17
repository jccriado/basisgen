import basisgen as bg

# Directly for irreps

phi = bg.irrep("SU2", "1")
Xi = bg.irrep("SU2", "2")
qLbar = bg.irrep("SU2 x SU2 x SU3 x SU2", "0 1 0 1 1")
lLbar = bg.irrep("SU2 x SU2 x SU3 x SU2", "0 1 0 0 1")
eR = bg.irrep("SU2 x SU2 x SU3 x SU2", "0 1 0 0 0")
uR = bg.irrep("SU2 x SU2 x SU3 x SU2", "0 1 1 0 0")

print("phi phi:")
print(bg.singlet_coefficients([phi, phi]))

print("\nphi* phi:")
print(bg.singlet_coefficients([phi, phi], bases=[bg.dual, bg.standard]))

print("\nphi Xi phi:")
print(bg.singlet_coefficients([phi, Xi, phi]))

print("\nqleu:")
print(bg.singlet_coefficients([qLbar, lLbar, eR, uR]))
print()


# How to do it for operators

print("===== For operators (to be automatized) =====")

phi = bg.Field(
    name="phi",
    lorentz_irrep=bg.scalar,
    internal_irrep=bg.irrep("SU2", "1"),
    charges=[1 / 2],
)

my_eft = bg.EFT(bg.algebra("SU2"), [phi, phi.conjugate])
invariants = my_eft.invariants(max_dimension=6, ignore_lower_dimension=True)

print("\n- Counting invariant operators of dimension 6:")
print(invariants)

print("\n- List of (operator, dict), where dict = {num_derivarives: num_invariants}")
print(list(invariants.invariants.items()))

print("\n- Constructing redundant set of operators with derivatives")
op = list(invariants.invariants.items())[1][0]
print(list(op.differentiate_fields(2, use_eom=False)))

print("\n- Take one")
fields = next(
    opd for opd in op.differentiate_fields(2, use_eom=False) if len(opd.content) == 2
).content
print(fields)

print("\n- Irreps")
irreps = [field.irrep for field, count in fields.items() for _ in range(count)]
print(irreps)

print("\n- Singlet coefficients")
print(bg.singlet_coefficients(irreps))
