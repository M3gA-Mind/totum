"""The genetic code: which amino acid each three bases of a gene stand for.

A cell reads a gene three bases at a time. Each three, a codon, stands for one amino acid or for
stop, so 64 codons name 20 amino acids and the end. The code is a table, and nearly the same in
every living thing. The mitochondria of animals read four codons otherwise.

Both tables are the NCBI's (https://ftp.ncbi.nih.gov/entrez/misc/data/gc.prt, read on
2026-12-14): table 1, the standard code, and table 2, the vertebrate mitochondrial code. They are
written here as NCBI writes them, one letter for each codon in the order TTT, TTC, TTA, TTG, TCT,
and so on, with T, C, A, G as the order of each base.

Reading a gene by the table is exact. What it leaves out is what a cell does besides: cutting
pieces out of the RNA before it is read (so the gene must be the coding sequence, as RefSeq gives
it, and not the stretch of the genome), the rare codons that are read as a 21st or 22nd amino acid,
and the cutting of the protein after it is made.
"""

# All 64 codons, in the order NCBI writes its tables: TTT, TTC, TTA, TTG, TCT,
# and so on.
_ORDER = "TCAG"
_CODONS = [a + b + c for a in _ORDER for b in _ORDER for c in _ORDER]


def _table(letters, starts):
    """A code from NCBI's line of amino acids, and its line that marks the start codons."""
    return {
        "amino acids": dict(zip(_CODONS, letters, strict=True)),
        "starts": {codon for codon, mark in zip(_CODONS, starts, strict=True) if mark == "M"},
    }


# The first line gives the amino acid of each codon, with * for stop; in the
# second, M marks a codon that can start a gene.
standard = _table(
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "---M------**--*----M---------------M----------------------------",
)
"""NCBI table 1: the code of nearly all genes in the nucleus of a cell."""

vertebrate_mitochondrial = _table(
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    "----------**--------------------MMMM----------**---M------------",
)
"""NCBI table 2: the code of the mitochondria of animals with a backbone, such as people."""


def _bases(gene):
    """The letters of a gene, as DNA, whether it was given as DNA or RNA."""
    if not isinstance(gene, Sequence) or gene.kind == "protein":
        raise ChemError(f"only DNA or RNA is read by the genetic code, not {gene!r}")
    return str(gene).replace("U", "T")


def codons(gene):
    """The codons of a gene, as DNA letters, three at a time from its start."""
    bases = _bases(gene)

    # A gene is read three bases at a time, so a base left over means it was cut
    # wrong.
    if len(bases) % 3:
        raise ChemError(f"a gene of {len(bases)} bases is not a whole number of codons")
    return [bases[i : i + 3] for i in range(0, len(bases), 3)]


def amino_acid(codon, table):
    """The one-letter amino acid that a codon stands for, or '*' for stop."""
    return table["amino acids"][_bases(codon)]


def translate(gene, table):
    """The protein that a gene spells, codon by codon, ending in '*' if it ends in a stop.

    A stop before the end is refused: the cell would stop there, so translate what comes before.
    """
    letters = [amino_acid(dna(codon), table) for codon in codons(gene)]

    # Only the last codon may be a stop.
    if "*" in letters[:-1]:
        at = letters.index("*") + 1
        raise ChemError(f"codon {at} of {len(letters)} is a stop; translate the gene up to it")
    return protein("".join(letters))


def _one_whole_gene(gene, made, table):
    """The gene is whole codons, begins with a start codon, and ends with its only stop."""
    bases = _bases(gene)

    # The shortest whole gene is a start codon and a stop codon: six bases.
    if len(bases) % 3 or len(bases) < 6:
        return False
    letters = [amino_acid(dna(codon), table) for codon in codons(gene)]
    return bases[:3] in table["starts"] and letters[-1] == "*" and "*" not in letters[:-1]


_NCBI_CODES = (
    "NCBI genetic code tables 1 and 2, https://ftp.ncbi.nih.gov/entrez/misc/data/gc.prt, "
    "read on 2026-12-20"
)


@law(when=_one_whole_gene, source=_NCBI_CODES)
def encodes(gene, made, table):
    """A gene encodes the protein that its codons spell, by the code of the cell that reads it.

    The first codon of a gene is read as methionine even where the table says otherwise, as cells
    do, so a gene in mitochondria that starts with ATA also starts its protein with M.
    """
    spelled = translate(gene, table)

    # Put methionine in place of whatever the table reads for the start codon.
    return protein("M") + spelled[1:] == made


def sense_codons(table):
    """The codons that stand for an amino acid, and not for stop."""
    return [codon for codon, letter in table["amino acids"].items() if letter != "*"]


# The coding sequence of the human gene for insulin, RefSeq NM_000207.3, bases 60 to 392, and of
# the gene for the beta chain of haemoglobin, RefSeq NM_000518.5, bases 51 to 494 (NCBI, read on
# 2026-12-14).
insulin_gene = dna(
    "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAG"
    "CCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGG"
    "CTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGG"
    "GGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAAC"
    "AATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
)
haemoglobin_beta_gene = dna(
    "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAG"
    "TTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGG"
    "GGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGT"
    "GCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACT"
    "GTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCA"
    "TCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAAT"
    "GCCCTGGCCCACAAGTATCACTAA"
)

# The same proteins as UniProt gives them, P01308 and P68871 (read on 2026-12-14), with the stop
# that ends every protein. The two chains of insulin were first sequenced from the protein itself
# by Sanger (1955), but UniProt's whole sequence, with the parts cut away later, also rests on the
# gene. So the check below is of the table and of how it is read, not of nature against itself.
insulin = protein(
    "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAED"
    "LQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN*"
)
haemoglobin_beta = protein(
    "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPK"
    "VKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFG"
    "KEFTPPVQAAYQKVVAGVANALAHKYH*"
)


@theorem
def sixty_four_codons_name_twenty_amino_acids_and_stop():
    """4 x 4 x 4 = 64 codons: 61 for amino acids and 3 for stop, which name all 20 amino acids."""
    letters = set(standard["amino acids"].values())
    return (
        len(standard["amino acids"]) == 64
        and len(sense_codons(standard)) == 61
        and letters == set("ACDEFGHIKLMNPQRSTVWY*")
    )


@theorem
def only_methionine_and_tryptophan_have_one_codon():
    """Most amino acids have two codons or more, so many changes of one base change nothing."""
    # Count how many codons stand for each amino acid.
    counts = {}
    for letter in standard["amino acids"].values():
        counts[letter] = counts.get(letter, 0) + 1
    return {letter for letter, n in counts.items() if n == 1} == {"M", "W"}


@theorem
def animal_mitochondria_read_four_codons_otherwise():
    """AGA and AGG are stops there, TGA is tryptophan, and ATA is methionine."""
    # Every codon that the mitochondrial table reads differently from the
    # standard one.
    changed = {
        codon: letter
        for codon, letter in vertebrate_mitochondrial["amino acids"].items()
        if standard["amino acids"][codon] != letter
    }
    return changed == {"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"}


@theorem
def the_insulin_gene_spells_insulin():
    """RefSeq's coding sequence for human insulin, read by the standard code, is UniProt's."""
    return encodes(insulin_gene, insulin, standard)


@theorem
def the_haemoglobin_gene_spells_its_beta_chain():
    """The same for the beta chain of human haemoglobin, 146 amino acids after its first M."""
    return (
        # 148 letters: the first M, 146 amino acids, and the stop.
        encodes(haemoglobin_beta_gene, haemoglobin_beta, standard) and len(haemoglobin_beta) == 148
    )


@theorem
def rna_is_read_as_its_gene():
    """The RNA copied from a gene spells the same protein."""
    return translate(insulin_gene.transcribed(), standard) == translate(insulin_gene, standard)


@theorem
def a_piece_of_a_gene_is_outside_the_law():
    """Without its start or its stop, a stretch of a gene is not read as a whole protein."""
    return (
        encodes.applies(insulin_gene, insulin, standard)
        # Cut off the start codon, then the stop codon: neither piece is a whole
        # gene.
        and not encodes.applies(insulin_gene[3:], insulin[1:], standard)
        and not encodes.applies(insulin_gene[:-3], insulin[:-1], standard)
    )
