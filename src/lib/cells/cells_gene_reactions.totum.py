"""From a coding sequence to a reaction enabled by a cited enzyme assignment.

A whole coding sequence spells its protein exactly under the given code. The formula of the
unmodified chain can then be counted with amino_acids.formula_of. Catalysis is a separate,
cited premise: the organism and assay must come from the annotation. The gene rule says which
alternatives suffice in the model. Enabled means that a listed alternative is present, with no
claim about enzyme abundance, reaction rates, or flux in a cell.
"""

from dataclasses import dataclass

_code = use("genetic_code")
_metabolites = use("metabolites")


@dataclass(frozen=True)
class _Catalysis:
    chain: Sequence
    reaction: Reaction
    organism: str
    citation: str


def catalyses(chain, reaction, *, organism, source=None):
    """Record that a protein catalyses a balanced reaction in the named organism.

    Give a primary reference as source text or a Source. A final stop marker, if present,
    is removed because it is not part of the protein.
    """
    if not isinstance(chain, Sequence) or chain.kind != "protein" or str(chain) == "*":
        raise ChemError("catalyses needs a protein sequence with at least one amino acid")
    if not isinstance(reaction, Reaction) or not balanced(reaction):
        raise ChemError("catalyses needs a balanced Reaction")
    if not isinstance(organism, str) or not organism.strip():
        raise ChemError("name the organism in the catalysis annotation")
    if isinstance(source, Source):
        reference = f"https://doi.org/{source.doi}" if source.doi else source.url
        source = " ".join(filter(None, (str(source), reference)))
    if not isinstance(source, str) or not source.strip():
        raise ChemError("a protein with no cited function needs a source for this reaction")
    return _Catalysis(
        protein(str(chain).removesuffix("*")), reaction, organism.strip(), source.strip()
    )


def _checked_genes(reaction, rule, present, annotations, table):
    """Match all supplied coding sequences to the annotations for this reaction."""
    if (
        not isinstance(rule, tuple)
        or not rule
        or any(
            not isinstance(part, tuple)
            or not part
            or any(not isinstance(gene, str) or not gene.strip() for gene in part)
            for part in rule
        )
    ):
        raise ChemError('give alternatives of required genes, such as (("a", "b"), ("c",))')

    genes = {}
    organisms = set()
    for gene in dict.fromkeys(gene for part in rule for gene in part):
        annotation = annotations.get(gene)
        if not isinstance(annotation, _Catalysis) or annotation.reaction != reaction:
            raise ChemError(f"{gene} has no cited function for this reaction; give its annotation")
        organisms.add(annotation.organism)
        chain = annotation.chain
        bases = None
        if gene in present:
            coding = present[gene]
            if not _code.encodes.applies(coding, chain, table):
                raise ChemError(f"{gene} needs a whole coding sequence with a start and final stop")
            if not _code.encodes(coding, chain + protein("*"), table):
                raise ChemError(f"{gene}: translation differs from the cited protein")
            bases = str(coding)
        genes[gene] = [bases, str(chain), annotation.citation]
    if len(organisms) != 1:
        raise ChemError("all genes in a rule must be annotated for the same organism")
    return genes, next(iter(organisms))


def _side_text(mixture):
    """Name each species by its drawing if known, or otherwise by its formula."""
    parts = []
    for species, amount in mixture.amounts.items():
        name = str(species) if species.graph is None else write_smiles(species)
        parts.append(name if amount == 1 else f"{amount} {name}")
    return " + ".join(sorted(parts))


def gene_reaction_data(reaction, rule, present, annotations, table):
    """Prepare replayable data for one reaction using public reference sequences.

    Each inner tuple lists genes required together. The outer tuple lists alternatives.
    The present mapping gives whole coding sequences. Every gene in the rule needs an
    annotation for this reaction and organism, including genes absent from present.
    Drawn molecules in a proof must be representable as SMILES. Proofs retain input sequences.
    """
    genes, organism = _checked_genes(reaction, rule, present, annotations, table)
    return {
        "reaction": f"{_side_text(reaction.reactants)} -> {_side_text(reaction.products)}",
        "organism": organism,
        "code": dict(table["amino acids"]),
        "starts": sorted(table["starts"]),
        "genes": genes,
        "rule": [list(part) for part in rule],
    }


def reaction_enabled(reaction, rule, present, annotations, table):
    """Whether an entire alternative is present under the supplied catalysis annotations."""
    _checked_genes(reaction, rule, present, annotations, table)
    return any(all(gene in present for gene in part) for part in rule)


# ADH1 (YOL086C) in the S. cerevisiae reference strain. The whole coding sequence is
# RefSeq NM_001183340.1; the reference chain is UniProtKB P00330, sequence version 5.
adh1_gene = dna(
    "ATGTCTATCCCAGAAACTCAAAAAGGTGTTATCTTCTACGAATCCCACGGTAAGTTGGAATACAAAGATA"
    "TTCCAGTTCCAAAGCCAAAGGCCAACGAATTGTTGATCAACGTTAAATACTCTGGTGTCTGTCACACTGA"
    "CTTGCACGCTTGGCACGGTGACTGGCCATTGCCAGTTAAGCTACCATTAGTCGGTGGTCACGAAGGTGCC"
    "GGTGTCGTTGTCGGCATGGGTGAAAACGTTAAGGGCTGGAAGATCGGTGACTACGCCGGTATCAAATGGT"
    "TGAACGGTTCTTGTATGGCCTGTGAATACTGTGAATTGGGTAACGAATCCAACTGTCCTCACGCTGACTT"
    "GTCTGGTTACACCCACGACGGTTCTTTCCAACAATACGCTACCGCTGACGCTGTTCAAGCCGCTCACATT"
    "CCTCAAGGTACCGACTTGGCCCAAGTCGCCCCCATCTTGTGTGCTGGTATCACCGTCTACAAGGCTTTGA"
    "AGTCTGCTAACTTGATGGCCGGTCACTGGGTTGCTATCTCCGGTGCTGCTGGTGGTCTAGGTTCTTTGGC"
    "TGTTCAATACGCCAAGGCTATGGGTTACAGAGTCTTGGGTATTGACGGTGGTGAAGGTAAGGAAGAATTA"
    "TTCAGATCCATCGGTGGTGAAGTCTTCATTGACTTCACTAAGGAAAAGGACATTGTCGGTGCTGTTCTAA"
    "AGGCCACTGACGGTGGTGCTCACGGTGTCATCAACGTTTCCGTTTCCGAAGCCGCTATTGAAGCTTCTAC"
    "CAGATACGTTAGAGCTAACGGTACCACCGTTTTGGTCGGTATGCCAGCTGGTGCCAAGTGTTGTTCTGAT"
    "GTCTTCAACCAAGTCGTCAAGTCCATCTCTATTGTTGGTTCTTACGTCGGTAACAGAGCTGACACCAGAG"
    "AAGCTTTGGACTTCTTCGCCAGAGGTTTGGTCAAGTCTCCAATCAAGGTTGTCGGCTTGTCTACCTTGCC"
    "AGAAATTTACGAAAAGATGGAAAAGGGTCAAATCGTTGGTAGATACGTTGTTGACACTTCTAAATAA"
)
adh1 = protein(
    "MSIPETQKGVIFYESHGKLEYKDIPVPKPKANELLINVKYSGVCHTDLHAWHGDWPLPVK"
    "LPLVGGHEGAGVVVGMGENVKGWKIGDYAGIKWLNGSCMACEYCELGNESNCPHADLSGY"
    "THDGSFQQYATADAVQAAHIPQGTDLAQVAPILCAGITVYKALKSANLMAGHWVAISGAA"
    "GGLGSLAVQYAKAMGYRVLGIDGGEGKEELFRSIGGEVFIDFTKEKDIVGAVLKATDGGA"
    "HGVINVSVSEAAIEASTRYVRANGTTVLVGMPAGAKCCSDVFNQVVKSISIVGSYVGNRA"
    "DTREALDFFARGLVKSPIKVVGLSTLPEIYEKMEKGQIVGRYVVDTSK"
)

# The ethanol assay is the primary reference for the function of the reference Adh1.
# The equation uses the NAD and NADH ionic forms defined by metabolites.
_acetaldehyde = read_smiles("CC=O")
ethanol_oxidation = reaction(
    ethanol + _metabolites.nad >> _acetaldehyde + _metabolites.nadh + _metabolites.proton
)
adh1_annotation = catalyses(
    adh1,
    ethanol_oxidation,
    organism="Saccharomyces cerevisiae S288C (reference sequence)",
    source="Ganzhorn et al. (1993), ethanol substrate assay for wild-type yeast Adh1, "
    "https://pubmed.ncbi.nlm.nih.gov/8463307/",
)
adh1_rule = (("ADH1",),)
_adh1_data = gene_reaction_data(
    ethanol_oxidation, adh1_rule, {"ADH1": adh1_gene}, {"ADH1": adh1_annotation}, _code.standard
)


@theorem
def the_adh1_gene_enables_ethanol_oxidation():
    """Exact translation and Boolean enablement, conditional on the cited Adh1 activity."""
    return show_gene_reaction(_adh1_data, enabled=True)
