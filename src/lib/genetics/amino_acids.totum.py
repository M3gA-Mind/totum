"""The twenty amino acids that the genetic code names, and the proteins they make.

A protein is a chain of amino acids. Each joins the next by giving off a water molecule, so a
protein of n amino acids holds the atoms of all n less n - 1 waters. The part of each amino acid
left in the chain is its residue.

Each amino acid is drawn as PubChem draws it (read on 2026-12-14): neutral, with its hand, as the
L form that proteins are made of. In water an amino acid carries a plus and a minus, and a protein
carries charges where its side chains do; a formula here is that of the neutral molecule. The
mass of a protein is the sum of the masses of its atoms, from the abridged standard atomic weights,
which is the average that a mass spectrometer weighs for molecules with the usual mix of isotopes.

A protein here is the chain that the gene spells. What a cell does to it afterwards is left out:
bonds between two cysteines, which give off two hydrogens each, groups added to it, and pieces cut
from it.
"""

# One letter for each amino acid: its three letters, its drawing, and the formula PubChem gives.
amino_acids = {
    "A": ("Ala", read_smiles("C[C@@H](C(=O)O)N"), C * 3 + H * 7 + N + O * 2),  # L-alanine, CID 5950
    "R": (
        "Arg",
        read_smiles("C(C[C@@H](C(=O)O)N)CN=C(N)N"),
        C * 6 + H * 14 + N * 4 + O * 2,
    ),  # L-arginine, CID 6322
    "N": (
        "Asn",
        read_smiles("C([C@@H](C(=O)O)N)C(=O)N"),
        C * 4 + H * 8 + N * 2 + O * 3,
    ),  # L-asparagine, CID 6267
    "D": (
        "Asp",
        read_smiles("C([C@@H](C(=O)O)N)C(=O)O"),
        C * 4 + H * 7 + N + O * 4,
    ),  # L-aspartic acid, CID 5960
    "C": (
        "Cys",
        read_smiles("C([C@@H](C(=O)O)N)S"),
        C * 3 + H * 7 + N + O * 2 + S,
    ),  # L-cysteine, CID 5862
    "Q": (
        "Gln",
        read_smiles("C(CC(=O)N)[C@@H](C(=O)O)N"),
        C * 5 + H * 10 + N * 2 + O * 3,
    ),  # L-glutamine, CID 5961
    "E": (
        "Glu",
        read_smiles("C(CC(=O)O)[C@@H](C(=O)O)N"),
        C * 5 + H * 9 + N + O * 4,
    ),  # L-glutamic acid, CID 33032
    "G": ("Gly", read_smiles("C(C(=O)O)N"), C * 2 + H * 5 + N + O * 2),  # glycine, CID 750
    "H": (
        "His",
        read_smiles("C1=C(NC=N1)C[C@@H](C(=O)O)N"),
        C * 6 + H * 9 + N * 3 + O * 2,
    ),  # L-histidine, CID 6274
    "I": (
        "Ile",
        read_smiles("CC[C@H](C)[C@@H](C(=O)O)N"),
        C * 6 + H * 13 + N + O * 2,
    ),  # L-isoleucine, CID 6306
    "L": (
        "Leu",
        read_smiles("CC(C)C[C@@H](C(=O)O)N"),
        C * 6 + H * 13 + N + O * 2,
    ),  # L-leucine, CID 6106
    "K": (
        "Lys",
        read_smiles("C(CCN)C[C@@H](C(=O)O)N"),
        C * 6 + H * 14 + N * 2 + O * 2,
    ),  # L-lysine, CID 5962
    "M": (
        "Met",
        read_smiles("CSCC[C@@H](C(=O)O)N"),
        C * 5 + H * 11 + N + O * 2 + S,
    ),  # L-methionine, CID 6137
    "F": (
        "Phe",
        read_smiles("C1=CC=C(C=C1)C[C@@H](C(=O)O)N"),
        C * 9 + H * 11 + N + O * 2,
    ),  # L-phenylalanine, CID 6140
    "P": (
        "Pro",
        read_smiles("C1C[C@H](NC1)C(=O)O"),
        C * 5 + H * 9 + N + O * 2,
    ),  # L-proline, CID 145742
    "S": (
        "Ser",
        read_smiles("C([C@@H](C(=O)O)N)O"),
        C * 3 + H * 7 + N + O * 3,
    ),  # L-serine, CID 5951
    "T": (
        "Thr",
        read_smiles("C[C@H]([C@@H](C(=O)O)N)O"),
        C * 4 + H * 9 + N + O * 3,
    ),  # L-threonine, CID 6288
    "W": (
        "Trp",
        read_smiles("C1=CC=C2C(=C1)C(=CN2)C[C@@H](C(=O)O)N"),
        C * 11 + H * 12 + N * 2 + O * 2,
    ),  # L-tryptophan, CID 6305
    "Y": (
        "Tyr",
        read_smiles("C1=CC(=CC=C1C[C@@H](C(=O)O)N)O"),
        C * 9 + H * 11 + N + O * 3,
    ),  # L-tyrosine, CID 6057
    "V": (
        "Val",
        read_smiles("CC(C)[C@@H](C(=O)O)N"),
        C * 5 + H * 11 + N + O * 2,
    ),  # L-valine, CID 6287
}
"""Each amino acid by its one-letter code: (three-letter code, drawing, PubChem's formula)."""

# The water that each bond between two amino acids gives off, and the elements a
# protein holds.
_water = molecule(H - O - H)
_elements = [C, H, N, O, S]


def three_letters(letter):
    """The three-letter name of an amino acid, such as Glu for E, or Ter for a stop."""
    if letter == "*":
        return "Ter"
    return amino_acids[letter][0]


def _letters(chain):
    """The amino acids of a protein, refusing the stop that may end it."""
    if not isinstance(chain, Sequence) or chain.kind != "protein":
        raise ChemError(f"only a protein is made of amino acids, not {chain!r}")
    if str(chain).endswith("*"):
        raise ChemError("a stop is not an amino acid; leave it off, as with protein[:-1]")
    return str(chain)


def formula_of(chain):
    """The formula of a protein: its amino acids, less a water for each bond between two of them."""
    letters = _letters(chain)
    counts = {}

    # n amino acids make n - 1 bonds, and each bond takes away the atoms of one
    # water.
    for element in _elements:
        total = sum(count(element, amino_acids[letter][1]) for letter in letters)
        total -= (len(letters) - 1) * count(element, _water)
        counts[element] = total

    # Write the counts back as a formula, leaving out any element with none.
    atoms = [element * n if n > 1 else element for element, n in counts.items() if n]
    return molecule(sum(atoms[1:], atoms[0]))


def protein_mass(chain):
    """The molar mass of a protein in g/mol, which is its mass in daltons, from its formula."""
    return mass(formula_of(chain))


@theorem
def each_drawing_has_the_formula_pubchem_gives():
    """Each of the twenty drawings has the atoms of the formula that PubChem writes for it."""
    return len(amino_acids) == 20 and all(
        formula(drawn) == formula(molecule(atoms)) for _, drawn, atoms in amino_acids.values()
    )


@theorem
def joining_two_gives_off_water():
    """Glycine and alanine join into one chain and a water: the reaction balances."""
    joined = formula_of(protein("GA"))
    return balanced(amino_acids["G"][1] + amino_acids["A"][1] >> joined + _water)


@theorem
def one_amino_acid_is_its_own_chain():
    """A protein of one amino acid is that amino acid, with no water given off."""
    return formula_of(protein("W")) == formula(amino_acids["W"][1])


@theorem
def isoleucine_and_leucine_weigh_the_same():
    """They have one formula, so a mass alone cannot tell them apart, but not one drawing."""
    # Both are C6H13NO2; only where the branch of the side chain sits differs.
    leucine, isoleucine = amino_acids["L"][1], amino_acids["I"][1]
    return formula(leucine) == formula(isoleucine) and leucine != isoleucine


ubiquitin = protein("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG")
"""Ubiquitin, residues 1 to 76 of UniProt P0CG48, the same in people and in cattle."""

ubiquitin_weighed = measured(
    "8565.4(16) g/mol",
    "Enzo Life Sciences, data sheet of BML-UW8555, bovine ubiquitin, electrospray",
)
"""Ubiquitin as a mass spectrometer weighed it: 8565.4 +- 1.6 Da.

This is a maker's data sheet, not a paper that others reviewed; no such paper that gives the whole
mass with its error was found. Its +- is taken as the standard uncertainty.
"""


@theorem
def ubiquitin_weighs_what_its_sequence_says():
    """The mass from its 76 amino acids, 8564.9 Da, is what was weighed.

    Ubiquitin has no cysteine, so no bonds between cysteines change its mass, and nothing is cut
    from it once it is made.
    """
    # `protein_mass` is a bare number of grams per mole, so give it its unit
    # before comparing.
    return "C" not in str(ubiquitin) and agrees(
        protein_mass(ubiquitin) * quantity("1 g/mol"), ubiquitin_weighed
    )
