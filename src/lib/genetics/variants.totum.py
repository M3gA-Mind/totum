"""A short list of variants in the human genome, each with what it was measured to do to a molecule.

A variant is a place in the genome where people differ, named by its rsid in dbSNP. This program
lists five, and for each says how many copies of it a person carries, read from the raw file of
23andMe or AncestryDNA (`read_genotypes`). It then gives what was measured about the molecule it
changes, with the source and with what it was measured in. It never says what a variant does to
a person's health; that is not what was measured, and it is not computed here
([ADR 51](../../../docs/adr/0051-describe-the-chemistry-of-life.md)). A variant that is not on
the list gets no answer at all.

Where each variant lies, on both reference genomes, and its two bases on the forward strand, are
dbSNP's (https://www.ncbi.nlm.nih.gov/snp, read on 2026-12-14). Each change of a protein is
written as ClinVar and dbSNP write it, and is checked here against the reference codon in RefSeq
and the genetic code, so a slip in the list fails a theorem.

Both companies give bases on the forward strand. A file on the other strand would show bases that
are neither of the two listed, and is refused, except at a variant whose two bases pair with each
other, such as rs334 (T and A), where the two strands cannot be told apart.
"""

from textwrap import wrap as _wrap

# The genetic code and the names of changes, to check each listed change of a
# protein.
_code = use("genetic_code")
_amino_acids = use("amino_acids")
_mutations = use("mutations")

# Each base and the base it pairs with on the other strand.
_PAIR = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _variant(rsid, gene, chromosome, places, bases, strand, coding, protein_, codon, effect):
    """One variant on the list. `codon` is (its number, its bases in RefSeq) if it is in one."""
    return thing(
        rsid,
        gene=gene,
        chromosome=chromosome,
        places=places,
        reference=bases[0],
        alternative=bases[1],
        strand=strand,
        coding=coding,
        protein_change=protein_,
        codon=codon,
        effect=effect,
    )


# Each variant: its rsid, its gene, its chromosome, its place on each reference
# genome, its two bases on the forward strand (reference, then variant), the
# strand its gene lies on, its change in HGVS notation, and (what was measured,
# the source, and what it was measured in).
listed = [
    _variant(
        "rs334",
        "HBB",
        "11",
        {"GRCh37": 5248232, "GRCh38": 5227002},
        ("T", "A"),
        "minus",
        "NM_000518.5:c.20A>T",
        "p.Glu7Val",
        (7, "GAG"),
        (
            "Haemoglobin S. Purified and without oxygen, it stays dissolved only up to "
            "17.3 +- 1 g/dl at 30 C, and above that it forms fibres.",
            "Noguchi, Torchia, and Schechter 1979, PNAS 76:4936",
            "haemoglobin purified from people with two copies",
        ),
    ),
    _variant(
        "rs671",
        "ALDH2",
        "12",
        {"GRCh37": 112241766, "GRCh38": 111803962},
        ("G", "A"),
        "plus",
        "NM_000690.4:c.1510G>A",
        "p.Glu504Lys",
        (504, "GAA"),
        (
            "Aldehyde dehydrogenase 2, which breaks down acetaldehyde. In livers with one copy "
            "it worked at 17% of the rate in livers with none; with two, too little to measure.",
            "Lai and others 2014, Alcoholism: Clinical and Experimental Research 38:44",
            "33 livers from surgery in Taiwan: 17 with no copy, 13 with one, 3 with two",
        ),
    ),
    _variant(
        "rs1801133",
        "MTHFR",
        "1",
        {"GRCh37": 11856378, "GRCh38": 11796321},
        ("G", "A"),
        "minus",
        "NM_005957.5:c.665C>T",
        "p.Ala222Val",
        (222, "GCC"),
        (
            "Methylenetetrahydrofolate reductase, an enzyme of folate. With one or two copies "
            "it was less active, and lost more of its activity when heated.",
            "Frosst and others 1995, Nature Genetics 10:111",
            "extracts of white blood cells",
        ),
    ),
    _variant(
        "rs4680",
        "COMT",
        "22",
        {"GRCh37": 19951271, "GRCh38": 19963748},
        ("G", "A"),
        "plus",
        "NM_000754.4:c.472G>A",
        "p.Val158Met",
        (158, "GTG"),
        (
            "Catechol-O-methyltransferase, which breaks down dopamine. Its activity with two "
            "copies of Val was about 38% above that with two copies of Met.",
            "Chen and others 2004, American Journal of Human Genetics 75:807",
            "the front of the brain, after death, in 108 people",
        ),
    ),
    _variant(
        "rs4988235",
        "MCM6",
        "2",
        {"GRCh37": 136608646, "GRCh38": 135851076},
        ("G", "A"),
        "minus",
        "NM_005915.6:c.1917+326C>T",
        None,
        None,
        (
            "Not in a protein: a switch 14,000 bases before the gene for lactase. With A it "
            "turned the gene on more: about 4 times more than with G in one study, and 2.8 "
            "against 2.2 times in another.",
            "Troelsen and others 2003, Gastroenterology 125:1686; Olds and Sibley 2003, "
            "Human Molecular Genetics 12:2333",
            "human gut cells grown in a dish (Caco-2)",
        ),
    ),
]
"""The variants on the list, each a thing with where it lies, its bases, and what was measured."""

# The list again, looked up by rsid.
_by_rsid = {variant.name: variant for variant in listed}


def _change_of_bases(coding):
    """The bases before and after in a coding change such as c.20A>T, on the strand of the gene."""
    # The change ends in its two bases, as in "20A>T".
    change = coding.split(":c.")[1]
    return change[-3], change[-1]


def _why_not_read(genome, variant):
    """Why this variant cannot be read in this genome, or None if it can."""
    if not isinstance(variant, Thing) or _by_rsid.get(variant.name) is not variant:
        return "only the variants on this list are read"
    if genome.build not in variant.places:
        return f"its place on {genome.build} is not on the list"
    if not genome.called(variant.name):
        return "the file has no genotype for it"

    # The file must put the variant where dbSNP does, or it is on another
    # reference genome.
    found = genome[variant.name]
    if found.chromosome != variant.chromosome or found.position != variant.places[genome.build]:
        return (
            f"the file puts it elsewhere than {genome.build} does; is it another reference genome?"
        )

    # A base that is neither of the two may mean a file read on the other
    # strand.
    if not set(found.alleles) <= {variant.reference, variant.alternative}:
        return f"the file reads a base other than {variant.reference} or {variant.alternative}"
    if len(found.alleles) != 2:
        return "the file has one base there, not two"
    return None


def _readable(genome, variant):
    """The file is on a reference genome on the list, and reads two of the listed bases there."""
    return _why_not_read(genome, variant) is None


def copies(genome, variant):
    """How many of a person's two copies carry the variant: 0, 1, or 2."""
    why = _why_not_read(genome, variant)
    if why is not None:
        raise ChemError(f"{getattr(variant, 'name', variant)} is not read: {why}")
    return genome[variant.name].alleles.count(variant.alternative)


@law(when=_readable)
def carries(genome, variant):
    """Whether a person carries a variant on the list, in one copy or two.

    This is what the file says, as the company read it. It says nothing about health.
    """
    return copies(genome, variant) > 0


def report(genome):
    """A line or two for each variant on the list: how many copies, and what was measured."""
    lines = []
    for variant in listed:
        named = f"{variant.name} in {variant.gene}, {variant.protein_change or variant.coding}"
        why = _why_not_read(genome, variant)
        if why is not None:
            lines.append(f"{named}: not read, because {why}.")
            continue

        # Then what was measured about its molecule, in what, and by whom.
        found, source, measured_in = variant.effect
        lines.append(f"{named}: {copies(genome, variant)} of 2 copies.")
        lines += _indented(found)
        lines += _indented(f"Measured in {measured_in}.")
        lines += _indented(f"Source: {source}.")
    return lines


def _indented(text):
    """A paragraph of the report, in lines of at most 88 letters, set in by two spaces."""
    return ["  " + line for line in _wrap(text, 86)]


@theorem
def each_protein_change_is_what_its_codon_spells():
    """Each listed change of an amino acid follows from its codon in RefSeq and the genetic code.

    For HBB the whole gene is in `genetic_code`, so the change is worked out from it. For the
    others the codon is RefSeq's: NM_000690.4 codon 504, NM_005957.5 codon 222, NM_000754.4 codon
    158. On the strand of the gene, the change of base must also be the forward strand's, turned
    over where the gene lies on the minus strand.
    """
    for variant in listed:
        # The bases of the change, turned over to the forward strand where the
        # gene lies on minus.
        before, after = _change_of_bases(variant.coding)
        forward = (_PAIR[before], _PAIR[after]) if variant.strand == "minus" else (before, after)
        if forward != (variant.reference, variant.alternative):
            return False
        if variant.codon is None:
            continue
        number, bases = variant.codon

        # The changed base must lie in the listed codon, and that codon must
        # spell the change.
        place = int(variant.coding.split(":c.")[1][:-3])
        if (place - 1) // 3 + 1 != number:
            return False
        change = _mutations.codon_change(
            dna(bases), (place - 1) % 3 + 1, after, number, _code.standard
        )
        if change != ("missense", variant.protein_change):
            return False

    # For HBB, read the codon from the whole gene as well.
    sickle = _mutations.protein_change(_code.haemoglobin_beta_gene, 20, "T", _code.standard)
    return sickle == ("missense", "p.Glu7Val") and listed[0].codon == (7, "GAG")


# A made-up file on GRCh37: one copy of rs671, none of rs4680, and at rs334 a C
# that neither of its listed bases is.
_made_up = Genotypes(
    "23andMe",
    "GRCh37",
    "made up for a theorem",
    {
        "rs671": ("12", 112241766, ("G", "A")),
        "rs4680": ("22", 19951271, ("G", "G")),
        "rs334": ("11", 5248232, ("C", "T")),
    },
)


@theorem
def a_made_up_genome_carries_what_it_says():
    """One copy of rs671 is carried, none of rs4680, and a base neither listed is refused."""
    rs671, rs4680, rs334 = (_by_rsid[name] for name in ("rs671", "rs4680", "rs334"))
    return (
        carries(_made_up, rs671)
        and copies(_made_up, rs671) == 1
        and not carries(_made_up, rs4680)
        and not carries.applies(_made_up, rs334)
    )


@theorem
def a_genome_on_the_other_reference_is_not_read_by_the_old_places():
    """The same rows called GRCh38 put rs671 where GRCh38 has nothing, so it is refused."""
    moved = Genotypes(
        "23andMe", "GRCh38", "made up for a theorem", {"rs671": ("12", 112241766, ("G", "A"))}
    )
    return carries.applies(_made_up, _by_rsid["rs671"]) and not carries.applies(
        moved, _by_rsid["rs671"]
    )
