from basisgen import EFT, Field, algebra, boson, irrep, vector

W = Field(name="W", lorentz_irrep=vector, internal_irrep=irrep("SU2", "0"), charges=[])
my_eft = EFT(algebra("SU2"), [W])

print([f.lorentz_irrep for f in W.differentiate(2, use_eom=False)])

covariants = my_eft.covariants(max_dimension=4, use_eom=False)
print(covariants)
