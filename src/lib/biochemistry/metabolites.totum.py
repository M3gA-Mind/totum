"""The small molecules that a cell burns sugar with, each drawn as the ion it mostly is in a cell.

In water near pH 7 an acid group such as a phosphate gives up its protons, so the molecules of
metabolism are ions, and a reaction between them balances only if the protons it takes or gives
are written. Each molecule here is drawn with the charge that Garrett and Grisham give it in their
table of the steps of glycolysis (Biochemistry, 3rd edition, 2005, pages 582 and 583), which is
the usual one in textbooks. The drawings are PubChem's, with those protons taken off. The hand of
a carbon is drawn only where PubChem draws it.

PubChem's record for the name "fructose 1,6-bisphosphate" (CID 445555) has no OH on carbon 2, so
it is not that sugar. This program drew it at first, and the step of glycolysis that makes it did
not balance. Beta-D-fructose 1,6-bisphosphate (CID 10267) is drawn instead. Fructose 6-phosphate is
PubChem's open chain (CID 69507), and glucose and its phosphate are rings, as PubChem draws them.

Two are drawn as they are, and not as their names are written:

- NAD+ carries a plus on the nitrogen of its ring, and two minuses on its phosphates, so it has
  one charge less than one. NADH has two.
- ATP, ADP, and phosphate are drawn with every proton of their phosphates off but one of
  phosphate's own. Near pH 7 some of each still holds one more; a molecule here is the form that a
  balanced equation names, and not the whole mixture of forms in a cell.
"""

_counting = use("counting")

# A phosphate group with both of its acid protons off, to join to a molecule by
# an oxygen.
_PHOSPHATE = "P(=O)([O-])[O-]"


def drawn(smiles, charge_, name):
    """Read a SMILES, and check that it has the charge that the textbook gives the molecule."""
    _counting.no_truth_values(charge_=charge_)
    # A wrong number of protons taken off shows up as a wrong charge.
    species = read_smiles(smiles)
    if charge(species) != charge_:
        raise ChemError(f"{name} is drawn with charge {charge(species)}, not {charge_}")
    return species


# A proton, H+, which reactions between ions take or give, and water.
proton = ion(H, 1)
water = molecule(H - O - H)
phosphate = drawn("O" + _PHOSPHATE, -2, "phosphate")

# The sugars and their phosphates in glycolysis, from glucose down to pyruvate,
# and lactate, which muscle makes from pyruvate when it runs short of oxygen.
glucose = drawn("C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O", 0, "glucose")
glucose_6_phosphate = drawn(
    "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O" + _PHOSPHATE, -2, "glucose 6-phosphate"
)
fructose_6_phosphate = drawn(
    "C([C@H]([C@H]([C@@H](C(=O)CO)O)O)O)O" + _PHOSPHATE, -2, "fructose 6-phosphate"
)
fructose_bisphosphate = drawn(
    f"C([C@@H]1[C@H]([C@@H]([C@](O1)(CO{_PHOSPHATE})O)O)O)O{_PHOSPHATE}",
    -4,
    "fructose 1,6-bisphosphate",
)
dihydroxyacetone_phosphate = drawn(f"C(C(=O)CO{_PHOSPHATE})O", -2, "dihydroxyacetone phosphate")
glyceraldehyde_3_phosphate = drawn(f"C(C(C=O)O)O{_PHOSPHATE}", -2, "glyceraldehyde 3-phosphate")
bisphosphoglycerate = drawn(
    f"C(C(C(=O)O{_PHOSPHATE})O)O{_PHOSPHATE}", -4, "1,3-bisphosphoglycerate"
)
phosphoglycerate_3 = drawn(f"C(C(C(=O)[O-])O)O{_PHOSPHATE}", -3, "3-phosphoglycerate")
phosphoglycerate_2 = drawn(f"C(C(C(=O)[O-])O{_PHOSPHATE})O", -3, "2-phosphoglycerate")
phosphoenolpyruvate = drawn(f"C=C(C(=O)[O-])O{_PHOSPHATE}", -3, "phosphoenolpyruvate")
pyruvate = drawn("CC(=O)C(=O)[O-]", -1, "pyruvate")
lactate = drawn("CC(C(=O)[O-])O", -1, "lactate")

# Adenosine, with a gap, {}, where a chain of two or three phosphates joins it.
_ADENOSINE = "C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)CO{})O)O)N"
atp = drawn(_ADENOSINE.format("P(=O)([O-])OP(=O)([O-])O" + _PHOSPHATE), -4, "ATP")
adp = drawn(_ADENOSINE.format("P(=O)([O-])O" + _PHOSPHATE), -3, "ADP")

# What NAD+ and NADH share: a sugar and two phosphates joined to adenosine. Each
# puts its own ring in front, and that ring is where NAD+ takes up a hydride.
_DINUCLEOTIDE = (
    "[C@H]2[C@@H]([C@@H]([C@H](O2)COP(=O)([O-])OP(=O)([O-])OC[C@@H]3[C@H]([C@H]"
    "([C@@H](O3)N4C=NC5=C(N=CN=C54)N)O)O)O)O"
)
nad = drawn("C1=CC(=C[N+](=C1)" + _DINUCLEOTIDE + ")C(=O)N", -1, "NAD+")
nadh = drawn("C1C=CN(C=C1C(=O)N)" + _DINUCLEOTIDE, -2, "NADH")

# The formula that PubChem gives for each molecule as it is stored there, and the protons that the
# drawing here gave up from it. PubChem stores NAD+ with one phosphate proton already off.
_PUBCHEM_FORMULAS = [
    (glucose, C * 6 + H * 12 + O * 6, 0),  # glucose, C6H12O6
    (glucose_6_phosphate, C * 6 + H * 13 + O * 9 + P, 2),  # glucose 6-phosphate, C6H13O9P
    (fructose_6_phosphate, C * 6 + H * 13 + O * 9 + P, 2),  # fructose 6-phosphate, C6H13O9P
    # fructose 1,6-bisphosphate, C6H14O12P2, CID 10267
    (fructose_bisphosphate, C * 6 + H * 14 + O * 12 + P * 2, 4),
    (
        dihydroxyacetone_phosphate,
        C * 3 + H * 7 + O * 6 + P,
        2,
    ),  # dihydroxyacetone phosphate, C3H7O6P
    (
        glyceraldehyde_3_phosphate,
        C * 3 + H * 7 + O * 6 + P,
        2,
    ),  # glyceraldehyde 3-phosphate, C3H7O6P
    (bisphosphoglycerate, C * 3 + H * 8 + O * 10 + P * 2, 4),  # 1,3-bisphosphoglycerate, C3H8O10P2
    (phosphoglycerate_3, C * 3 + H * 7 + O * 7 + P, 3),  # 3-phosphoglycerate, C3H7O7P
    (phosphoglycerate_2, C * 3 + H * 7 + O * 7 + P, 3),  # 2-phosphoglycerate, C3H7O7P
    (phosphoenolpyruvate, C * 3 + H * 5 + O * 6 + P, 3),  # phosphoenolpyruvate, C3H5O6P
    (pyruvate, C * 3 + H * 4 + O * 3, 1),  # pyruvic acid, C3H4O3
    (lactate, C * 3 + H * 6 + O * 3, 1),  # lactic acid, C3H6O3
    (atp, C * 10 + H * 16 + N * 5 + O * 13 + P * 3, 4),  # ATP, C10H16N5O13P3
    (adp, C * 10 + H * 15 + N * 5 + O * 10 + P * 2, 3),  # ADP, C10H15N5O10P2
    (nad, C * 21 + H * 27 + N * 7 + O * 14 + P * 2, 1),  # NAD+, C21H27N7O14P2
    (nadh, C * 21 + H * 29 + N * 7 + O * 14 + P * 2, 2),  # NADH, C21H29N7O14P2
]


@theorem
def each_ion_is_its_molecule_less_the_protons_it_gave_up():
    """Each drawing has the atoms of PubChem's formula once the protons of its charge come back.

    This holds every drawing against a formula that someone else wrote down.
    """
    # Put back the protons that each drawing gave up, and compare it with
    # PubChem's formula.
    return all(
        conserved(drawn + proton * protons if protons else drawn, molecule(atoms))
        for drawn, atoms, protons in _PUBCHEM_FORMULAS
    )


@theorem
def nadh_is_nad_with_a_hydride():
    """NADH holds one more hydrogen than NAD+ and one more electron: a hydride ion, H-."""
    return conserved(nad + ion(H, -1), nadh)


@theorem
def two_isomers_have_one_formula_and_differ():
    """The two trioses and the two phosphoglycerates share their formulas, but not their bonds."""
    return (
        formula(dihydroxyacetone_phosphate) == formula(glyceraldehyde_3_phosphate)
        and dihydroxyacetone_phosphate != glyceraldehyde_3_phosphate
        and formula(phosphoglycerate_3) == formula(phosphoglycerate_2)
        and phosphoglycerate_3 != phosphoglycerate_2
    )
