"""Drawn molecules used in the E. coli K-12 central metabolism network.

Species names, formulas, and ionic charges follow the BiGG e_coli_core model archived at
https://github.com/opencobra/cobrapy/blob/0.29.1/src/cobra/data/textbook.xml.gz.
The endings _c and _e distinguish cytosolic and extracellular pools of the same molecule.
The cytosolic D-glucose pool is added for the ATP-dependent glucokinase reaction.
Drawings used in glycolysis come from metabolites. Additional SMILES come from the cited
ChEBI entries (https://www.ebi.ac.uk/chebi/), with phosphate protons removed from
acetyl phosphate and alpha-D-ribose 5-phosphate to match the model's dianions. The drawings
represent one protonation state per substance. The glyceraldehyde phosphate and glucose
drawings retain the stereochemical detail supplied by metabolites.
"""

_m = use("metabolites")

# The molecule, formula and charge for each BiGG name before its compartment suffix.
_molecules = {
    "13dpg": (_m.bisphosphoglycerate, C * 3 + H * 4 + O * 10 + P * 2, -4),
    "2pg": (_m.phosphoglycerate_2, C * 3 + H * 4 + O * 7 + P, -3),
    "3pg": (_m.phosphoglycerate_3, C * 3 + H * 4 + O * 7 + P, -3),
    # https://www.ebi.ac.uk/chebi/CHEBI:58759
    "6pgc": (
        read_smiles("O=C([O-])[C@H](O)[C@@H](O)[C@H](O)[C@H](O)COP(=O)([O-])[O-]"),
        C * 6 + H * 10 + O * 10 + P,
        -3,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:57955
    "6pgl": (
        read_smiles("O=C1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H](O)[C@H]1O"),
        C * 6 + H * 9 + O * 9 + P,
        -2,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:30089
    "ac": (read_smiles("CC(=O)[O-]"), C * 2 + H * 3 + O * 2, -1),
    # https://www.ebi.ac.uk/chebi/CHEBI:15343
    "acald": (read_smiles("[H]C(C)=O"), C * 2 + H * 4 + O, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:57288
    "accoa": (
        read_smiles(
            "CC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])"
            "OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]"
        ),
        C * 23 + H * 34 + N * 7 + O * 17 + P * 3 + S,
        -4,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:16383
    "acon_C": (read_smiles("O=C([O-])/C=C(/CC(=O)[O-])C(=O)[O-]"), C * 6 + H * 3 + O * 6, -3),
    # https://www.ebi.ac.uk/chebi/CHEBI:15350
    "actp": (read_smiles("CC(=O)OP(=O)([O-])[O-]"), C * 2 + H * 3 + O * 5 + P, -2),
    "adp": (_m.adp, C * 10 + H * 12 + N * 5 + O * 10 + P * 2, -3),
    # https://www.ebi.ac.uk/chebi/CHEBI:16810
    "akg": (read_smiles("O=C([O-])CCC(=O)C(=O)[O-]"), C * 5 + H * 4 + O * 5, -2),
    # https://www.ebi.ac.uk/chebi/CHEBI:456215
    "amp": (
        read_smiles("Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]1O"),
        C * 10 + H * 12 + N * 5 + O * 7 + P,
        -2,
    ),
    "atp": (_m.atp, C * 10 + H * 12 + N * 5 + O * 13 + P * 3, -4),
    # https://www.ebi.ac.uk/chebi/CHEBI:16947
    "cit": (read_smiles("O=C([O-])CC(O)(CC(=O)[O-])C(=O)[O-]"), C * 6 + H * 5 + O * 7, -3),
    "co2": (carbon_dioxide, C + O * 2, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:57287
    "coa": (
        read_smiles(
            "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)"
            "[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCS"
        ),
        C * 21 + H * 32 + N * 7 + O * 16 + P * 3 + S,
        -4,
    ),
    "dhap": (_m.dihydroxyacetone_phosphate, C * 3 + H * 5 + O * 6 + P, -2),
    # https://www.ebi.ac.uk/chebi/CHEBI:16897
    "e4p": (
        read_smiles("[H]C(=O)[C@H](O)[C@H](O)COP(=O)([O-])[O-]"),
        C * 4 + H * 7 + O * 7 + P,
        -2,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:16236
    "etoh": (read_smiles("CCO"), C * 2 + H * 6 + O, 0),
    "f6p": (_m.fructose_6_phosphate, C * 6 + H * 11 + O * 9 + P, -2),
    "fdp": (_m.fructose_bisphosphate, C * 6 + H * 10 + O * 12 + P * 2, -4),
    # https://www.ebi.ac.uk/chebi/CHEBI:15740
    "for": (read_smiles("[H]C(=O)[O-]"), C + H + O * 2, -1),
    # https://www.ebi.ac.uk/chebi/CHEBI:28645
    "fru": (read_smiles("OC[C@H]1O[C@](O)(CO)[C@@H](O)[C@@H]1O"), C * 6 + H * 12 + O * 6, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:29806
    "fum": (read_smiles("O=C([O-])/C=C/C(=O)[O-]"), C * 4 + H * 2 + O * 4, -2),
    "g3p": (_m.glyceraldehyde_3_phosphate, C * 3 + H * 5 + O * 6 + P, -2),
    "g6p": (_m.glucose_6_phosphate, C * 6 + H * 11 + O * 9 + P, -2),
    "glc__D": (_m.glucose, C * 6 + H * 12 + O * 6, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:58359
    "gln__L": (read_smiles("NC(=O)CC[C@H]([NH3+])C(=O)[O-]"), C * 5 + H * 10 + N * 2 + O * 3, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:29985
    "glu__L": (read_smiles("[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]"), C * 5 + H * 8 + N + O * 4, -1),
    # https://www.ebi.ac.uk/chebi/CHEBI:36655
    "glx": (read_smiles("[H]C(=O)C(=O)[O-]"), C * 2 + H + O * 3, -1),
    "h": (_m.proton, H, 1),
    "h2o": (_m.water, H * 2 + O, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:15562
    "icit": (
        read_smiles("O=C([O-])C[C@H](C(=O)[O-])[C@@H](O)C(=O)[O-]"),
        C * 6 + H * 5 + O * 7,
        -3,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:16004
    "lac__D": (read_smiles("C[C@@H](O)C(=O)[O-]"), C * 3 + H * 5 + O * 3, -1),
    # https://www.ebi.ac.uk/chebi/CHEBI:15589
    "mal__L": (read_smiles("O=C([O-])C[C@H](O)C(=O)[O-]"), C * 4 + H * 4 + O * 5, -2),
    "nad": (_m.nad, C * 21 + H * 26 + N * 7 + O * 14 + P * 2, -1),
    "nadh": (_m.nadh, C * 21 + H * 27 + N * 7 + O * 14 + P * 2, -2),
    # https://www.ebi.ac.uk/chebi/CHEBI:58349
    "nadp": (
        read_smiles(
            "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])"
            "OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])"
            "[C@@H]3O)[C@@H](O)[C@H]2O)c1"
        ),
        C * 21 + H * 25 + N * 7 + O * 17 + P * 3,
        -3,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:57783
    "nadph": (
        read_smiles(
            "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])"
            "OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])"
            "[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1"
        ),
        C * 21 + H * 26 + N * 7 + O * 17 + P * 3,
        -4,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:28938
    "nh4": (read_smiles("[H][N+]([H])([H])[H]"), H * 4 + N, 1),
    "o2": (oxygen, O * 2, 0),
    # https://www.ebi.ac.uk/chebi/CHEBI:16452
    "oaa": (read_smiles("O=C([O-])CC(=O)C(=O)[O-]"), C * 4 + H * 2 + O * 5, -2),
    "pep": (_m.phosphoenolpyruvate, C * 3 + H * 2 + O * 6 + P, -3),
    "pi": (_m.phosphate, H + O * 4 + P, -2),
    "pyr": (_m.pyruvate, C * 3 + H * 3 + O * 3, -1),
    # https://www.ebi.ac.uk/chebi/CHEBI:61683
    "q8": (
        read_smiles(
            "COC1=C(OC)C(=O)C(C/C=C(\\C)CC/C=C(\\C)CC/C=C(\\C)CC/C=C(\\C)CC/C=C("
            "\\C)CC/C=C(\\C)CC/C=C(\\C)CCC=C(C)C)=C(C)C1=O"
        ),
        C * 49 + H * 74 + O * 4,
        0,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:61682
    "q8h2": (
        read_smiles(
            "COc1c(O)c(C)c(C/C=C(\\C)CC/C=C(\\C)CC/C=C(\\C)CC/C=C(\\C)CC/C=C(\\C)"
            "CC/C=C(\\C)CC/C=C(\\C)CCC=C(C)C)c(O)c1OC"
        ),
        C * 49 + H * 76 + O * 4,
        0,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:18189
    "r5p": (
        read_smiles("O=P([O-])([O-])OC[C@H]1O[C@H](O)[C@H](O)[C@@H]1O"),
        C * 5 + H * 9 + O * 8 + P,
        -2,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:58121
    "ru5p__D": (
        read_smiles("O=C(CO)[C@H](O)[C@H](O)COP(=O)([O-])[O-]"),
        C * 5 + H * 9 + O * 8 + P,
        -2,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:57483
    "s7p": (
        read_smiles("O=C(CO)[C@@H](O)[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])[O-]"),
        C * 7 + H * 13 + O * 10 + P,
        -2,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:30031
    "succ": (read_smiles("O=C([O-])CCC(=O)[O-]"), C * 4 + H * 4 + O * 4, -2),
    # https://www.ebi.ac.uk/chebi/CHEBI:57292
    "succoa": (
        read_smiles(
            "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)"
            "[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCS"
            "C(=O)CCC(=O)[O-]"
        ),
        C * 25 + H * 35 + N * 7 + O * 19 + P * 3 + S,
        -5,
    ),
    # https://www.ebi.ac.uk/chebi/CHEBI:57737
    "xu5p__D": (
        read_smiles("O=C(CO)[C@@H](O)[C@H](O)COP(=O)([O-])[O-]"),
        C * 5 + H * 9 + O * 8 + P,
        -2,
    ),
}

# Pools listed in the archived model plus cytosolic glucose for the documented glucose route.
_cytosolic = tuple(name for name in _molecules if name != "fru")
_extracellular = (
    "ac",
    "acald",
    "akg",
    "co2",
    "etoh",
    "for",
    "fru",
    "fum",
    "glc__D",
    "gln__L",
    "glu__L",
    "h",
    "h2o",
    "lac__D",
    "mal__L",
    "nh4",
    "o2",
    "pi",
    "pyr",
    "succ",
)
composition = {
    **{name + "_c": _molecules[name][0] for name in _cytosolic},
    **{name + "_e": _molecules[name][0] for name in _extracellular},
}


@theorem
def drawings_agree_with_the_core_model_formulas():
    """The drawings have the atoms and charges specified for the model's ionic forms."""
    for name, (species, atoms, signed_charge) in _molecules.items():
        expected = ion(atoms, signed_charge) if signed_charge else molecule(atoms)
        if formula(species) != expected:
            raise ChemError(f"{name} is drawn as {species}; the model gives {expected}")
    return True
