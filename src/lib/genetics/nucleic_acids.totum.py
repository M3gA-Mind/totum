"""DNA as molecules: its four nucleotides, how they pair, and the atoms of a strand.

A strand of DNA is a chain of nucleotides. Each is a sugar with a phosphate on one side and a base
on the other: adenine (A), cytosine (C), guanine (G), or thymine (T). The phosphate of one
nucleotide joins the sugar of the next and gives off a water, so a strand of n nucleotides holds
their atoms less n - 1 waters. Two strands wind around each other, A across from T and G across from
C (Watson and Crick 1953), so each strand fixes the other.

The nucleotides are drawn as PubChem draws them (read on 2026-12-14): neutral, with every proton on
the phosphate, as the 5'-monophosphates of deoxyadenosine, deoxycytidine, deoxyguanosine, and
thymidine. In water near pH 7 each phosphate in a strand carries a charge of minus one; a formula
here is that of the neutral molecule, and a strand keeps the phosphate at its start.
"""

# The water that each join between two nucleotides gives off, and the elements a
# strand is made of.
_water = molecule(H - O - H)
_elements = [C, H, N, O, P]

# Each base: its nucleotide as PubChem draws it, and the formula that PubChem gives (CID).
nucleotides = {
    "A": (
        read_smiles("C1[C@@H]([C@H](O[C@H]1N2C=NC3=C(N=CN=C32)N)COP(=O)(O)O)O"),
        C * 10 + H * 14 + N * 5 + O * 6 + P,  # dAMP, CID 12599
    ),
    "C": (
        read_smiles("C1[C@@H]([C@H](O[C@H]1N2C=CC(=NC2=O)N)COP(=O)(O)O)O"),
        C * 9 + H * 14 + N * 3 + O * 7 + P,  # dCMP, CID 13945
    ),
    "G": (
        read_smiles("C1[C@@H]([C@H](O[C@H]1N2C=NC3=C2N=C(NC3=O)N)COP(=O)(O)O)O"),
        C * 10 + H * 14 + N * 5 + O * 7 + P,  # dGMP, CID 135398597
    ),
    "T": (
        read_smiles("CC1=CN(C(=O)NC1=O)[C@H]2C[C@@H]([C@H](O2)COP(=O)(O)O)O"),
        C * 10 + H * 15 + N * 2 + O * 8 + P,  # dTMP, CID 9700
    ),
}
"""Each base of DNA by its letter: the drawing of its nucleotide, and PubChem's formula."""

hydrogen_bonds = {"A": 2, "T": 2, "G": 3, "C": 3}
"""How many hydrogen bonds hold each base to its partner across the double strand."""


def _bases(strand):
    """The letters of a strand of DNA, or a `ChemError` for anything else."""
    if not isinstance(strand, Sequence) or strand.kind != "DNA":
        raise ChemError(f"only DNA is made of these nucleotides, not {strand!r}")
    return str(strand)


def formula_of(strand):
    """The neutral formula of one strand of DNA: its nucleotides less a water for each bond."""
    letters = _bases(strand)

    # n nucleotides make n - 1 joins, and each join takes away the atoms of one
    # water.
    counts = {}
    for element in _elements:
        total = sum(count(element, nucleotides[letter][0]) for letter in letters)
        counts[element] = total - (len(letters) - 1) * count(element, _water)

    # Write the counts back as a formula, leaving out any element with none.
    atoms = [element * n if n > 1 else element for element, n in counts.items() if n]
    return molecule(sum(atoms[1:], atoms[0]))


def pairs_with(strand, other):
    """Whether two strands can wind into a double strand, each base across from its partner."""
    return _bases(other) == _bases(strand.reverse_complement())


def bonds_between(strand):
    """How many hydrogen bonds hold a strand to its partner: 2 for each A or T, 3 for G or C."""
    return sum(hydrogen_bonds[letter] for letter in _bases(strand))


@law(
    always=(
        "Each base of a double strand faces its partner, so A pairs with T and G with C for every "
        "double strand, of any length or sequence."
    ),
    source=(
        "Chargaff, Experientia 6:201 (1950), doi:10.1007/bf02173653; "
        "Watson and Crick, Nature 171:737 (1953), doi:10.1038/171737a0 (A pairs with T, G with C)"
    ),
)
def chargaff(strand):
    """In a double strand there is as much A as T, and as much G as C (Chargaff's rule).

    It holds for any double strand, because each base faces its partner. It need not hold for one
    strand alone.
    """
    # The partner strand is the reverse complement, so count the bases of both
    # together.
    both = _bases(strand) + _bases(strand.reverse_complement())
    return both.count("A") == both.count("T") and both.count("G") == both.count("C")


@theorem
def each_nucleotide_has_the_formula_pubchem_gives():
    """Each drawing has the atoms of the formula that PubChem writes for it."""
    return all(formula(drawn) == formula(molecule(atoms)) for drawn, atoms in nucleotides.values())


@theorem
def joining_two_nucleotides_gives_off_water():
    """dA and dC join into the strand AC and a water: the reaction balances."""
    joined = formula_of(dna("AC"))
    return balanced(nucleotides["A"][0] + nucleotides["C"][0] >> joined + _water)


@theorem
def a_strand_pairs_with_its_reverse_complement_and_no_other():
    """ATGC winds with GCAT, its partner read from its own start, and not with TACG."""
    return pairs_with(dna("ATGC"), dna("GCAT")) and not pairs_with(dna("ATGC"), dna("TACG"))


@theorem
def chargaff_holds_for_a_double_strand_but_not_one_strand():
    """The insulin gene alone has more G than C, but with its partner the counts match."""
    gene = use("genetic_code").insulin_gene

    # Count one strand alone: its G and C differ, though the double strand's
    # match.
    letters = str(gene)
    return chargaff(gene) and letters.count("G") != letters.count("C")


@theorem
def a_g_c_pair_holds_with_one_bond_more():
    """GGCC is held by 12 hydrogen bonds and AATT by 8."""
    return bonds_between(dna("GGCC")) == 12 and bonds_between(dna("AATT")) == 8
