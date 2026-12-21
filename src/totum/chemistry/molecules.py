"""Common molecules, as variables that are ready to use.

Each is drawn with its bonds, as in a textbook. A drawing with bonds is one way to share out
electrons and not a measurement: `oxygen` in fact has two unpaired electrons.
"""

from totum.chemistry.atoms import Br, C, Cl, F, H, I, N, O, P, S
from totum.chemistry.bonding import anticlockwise, bond, clockwise, double, ring, triple
from totum.language.chemistry import molecule

__all__ = [
    "acetic_acid",
    "acetone",
    "acetylene",
    "ammonia",
    "aspirin",
    "benzene",
    "bromine",
    "butane",
    "caffeine",
    "carbon_dioxide",
    "carbon_monoxide",
    "carbonic_acid",
    "chlorine",
    "ethane",
    "ethanol",
    "ethylene",
    "fluorine",
    "formaldehyde",
    "glucose",
    "hydrogen",
    "hydrogen_chloride",
    "hydrogen_fluoride",
    "hydrogen_peroxide",
    "hydrogen_sulfide",
    "iodine",
    "isobutane",
    "methane",
    "methanol",
    "nitric_acid",
    "nitric_oxide",
    "nitrogen",
    "nitrogen_dioxide",
    "nitrous_oxide",
    "oxygen",
    "ozone",
    "phosphoric_acid",
    "propane",
    "sucrose",
    "sulfur_dioxide",
    "sulfur_trioxide",
    "sulfuric_acid",
    "urea",
    "water",
]


_methyl = C(H * 3)
_hydroxyl = O - H

# Elements that come as molecules.
hydrogen = molecule(H - H)
nitrogen = molecule(N - triple - N)
oxygen = molecule(O - double - O)
ozone = molecule(O - double - O(charge=1) - O(charge=-1))
fluorine = molecule(F - F)
chlorine = molecule(Cl - Cl)
bromine = molecule(Br - Br)
iodine = molecule(I - I)

# Water, air, and other small molecules.
water = molecule(H - O - H)
hydrogen_peroxide = molecule(H - O - O - H)
carbon_monoxide = molecule(C(charge=-1) - triple - O(charge=1))
carbon_dioxide = molecule(O - double - C - double - O)
ammonia = molecule(N(H * 3))
nitric_oxide = molecule(N(unpaired=1) - double - O)
nitrogen_dioxide = molecule(O - double - N(charge=1, unpaired=1) - O(charge=-1))
nitrous_oxide = molecule(N(charge=-1) - double - N(charge=1) - double - O)
sulfur_dioxide = molecule(O - double - S - double - O)
sulfur_trioxide = molecule(S(double - O, double - O, double - O))
hydrogen_sulfide = molecule(H - S - H)

# Acids.
hydrogen_fluoride = molecule(H - F)
hydrogen_chloride = molecule(H - Cl)
nitric_acid = molecule(H - O - N(double - O, O(charge=-1), charge=1))
sulfuric_acid = molecule(S(double - O, double - O, _hydroxyl, _hydroxyl))
phosphoric_acid = molecule(P(double - O, _hydroxyl, _hydroxyl, _hydroxyl))
carbonic_acid = molecule(C(double - O, _hydroxyl, _hydroxyl))
acetic_acid = molecule(_methyl - C(double - O) - O - H)

# Fuels and solvents.
methane = molecule(C(H * 4))
ethane = molecule(_methyl - _methyl)
propane = molecule(_methyl - C(H * 2) - _methyl)
butane = molecule(_methyl - C(H * 2) - C(H * 2) - _methyl)
isobutane = molecule(C(H, _methyl, _methyl, _methyl))
ethylene = molecule(C(H * 2) - double - C(H * 2))
acetylene = molecule(H - C - triple - C - H)
benzene = molecule(ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(H)))
methanol = molecule(_methyl - O - H)
ethanol = molecule(_methyl - C(H * 2) - O - H)
acetone = molecule(_methyl - C(double - O) - _methyl)
formaldehyde = molecule(C(H * 2) - double - O)

# Molecules of life and medicine. Most glucose in water is this ring, beta-D-glucopyranose.
_ring = bond()
glucose = molecule(
    C(H * 2, _hydroxyl)
    - C(H, _ring, turn=anticlockwise)
    - O
    - C(H, _hydroxyl, turn=clockwise)
    - C(H, _hydroxyl, turn=anticlockwise)
    - C(H, _hydroxyl, turn=clockwise)
    - C(H, _ring, _hydroxyl, turn=clockwise)
)
_six, _five = bond(), bond()
_fructose = (
    C(_five, C(H * 2, _hydroxyl), turn=anticlockwise)
    - O
    - C(H, C(H * 2, _hydroxyl), turn=anticlockwise)
    - C(H, _hydroxyl, turn=clockwise)
    - C(H, _five, _hydroxyl, turn=clockwise)
)
sucrose = molecule(
    C(H * 2, _hydroxyl)
    - C(H, _six, turn=anticlockwise)
    - O
    - C(H, O - _fructose, turn=anticlockwise)
    - C(H, _hydroxyl, turn=anticlockwise)
    - C(H, _hydroxyl, turn=clockwise)
    - C(H, _six, _hydroxyl, turn=clockwise)
)
urea = molecule(C(double - O, N(H * 2), N(H * 2)))
_shared, _small = bond(), bond()
caffeine = molecule(
    N(_methyl, _small)
    - C(H)
    - double
    - N
    - C(_shared)
    - double
    - C(_small)
    - C(double - O)
    - N(_methyl)
    - C(double - O)
    - N(_methyl, _shared)
)
aspirin = molecule(
    _methyl
    - C(double - O)
    - O
    - ring(C - double - C(H) - C(H) - double - C(H) - C(H) - double - C(C(double - O) - O - H))
)
