"""What the programs on genes and proteins refuse, and cases beyond those they try themselves."""

from types import SimpleNamespace

import pytest

from totum import ChemError, Genotypes, dna, protein, quantity, rna, use


@pytest.fixture(scope="module")
def code() -> SimpleNamespace:
    return use("genetic_code")


@pytest.fixture(scope="module")
def amino_acids() -> SimpleNamespace:
    return use("amino_acids")


@pytest.fixture(scope="module")
def nucleic_acids() -> SimpleNamespace:
    return use("nucleic_acids")


@pytest.fixture(scope="module")
def melting() -> SimpleNamespace:
    return use("dna_melting")


@pytest.fixture(scope="module")
def mutations() -> SimpleNamespace:
    return use("mutations")


@pytest.fixture(scope="module")
def variants() -> SimpleNamespace:
    return use("variants")


def test_a_gene_must_be_whole_codons(code: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="a gene of 4 bases is not a whole number of codons"):
        code.translate(dna("ATGC"), code.standard)


def test_a_stop_before_the_end_is_refused(code: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="codon 2 of 3 is a stop; translate the gene up to it"):
        code.translate(dna("ATGTAAGGG"), code.standard)


def test_a_protein_is_not_read_by_the_code(code: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="only DNA or RNA is read by the genetic code"):
        code.codons(protein("MAL"))


def test_mitochondria_read_tga_as_tryptophan_and_start_at_ata(code: SimpleNamespace) -> None:
    gene = dna("ATATGAAGA")
    assert code.translate(gene, code.vertebrate_mitochondrial) == protein("MW*")
    assert code.encodes(gene, protein("MW*"), code.vertebrate_mitochondrial)
    assert not code.encodes.applies(gene, protein("MW*"), code.standard)


def test_rna_codons_are_read_as_their_dna(code: SimpleNamespace) -> None:
    assert code.amino_acid(rna("UGG"), code.standard) == "W"


def test_a_protein_with_its_stop_has_no_formula(amino_acids: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="a stop is not an amino acid"):
        amino_acids.formula_of(protein("MA*"))
    with pytest.raises(ChemError, match="only a protein is made of amino acids"):
        amino_acids.formula_of(dna("ATG"))


def test_three_letter_names(amino_acids: SimpleNamespace) -> None:
    assert amino_acids.three_letters("E") == "Glu"
    assert amino_acids.three_letters("*") == "Ter"


def test_only_dna_is_made_of_these_nucleotides(nucleic_acids: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="only DNA is made of these nucleotides"):
        nucleic_acids.formula_of(rna("AUG"))


def test_chargaff_need_not_hold_for_one_strand(nucleic_acids: SimpleNamespace) -> None:
    strand = dna("AAAA")
    assert nucleic_acids.chargaff(strand)
    assert str(strand).count("A") != str(strand).count("T")


@pytest.mark.parametrize(
    ("place", "base", "message"),
    [
        (0, "T", "place 0 is not one of the bases 1 to 444"),
        (445, "T", "place 445 is not one of the bases 1 to 444"),
        (True, "T", "`place` must be a number, not True"),
        (20, "U", "a base of DNA is A, C, G, or T, not 'U'"),
        (20, "AT", "a base of DNA is A, C, G, or T, not 'AT'"),
        (20, "A", "base 20 is already A, so nothing changes"),
    ],
)
def test_refuses_a_change_that_is_not_one_base(
    code: SimpleNamespace, mutations: SimpleNamespace, place: object, base: str, message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        mutations.changed(code.haemoglobin_beta_gene, place, base)


def test_a_change_of_the_last_stop_loses_it(
    code: SimpleNamespace, mutations: SimpleNamespace
) -> None:
    gene = code.haemoglobin_beta_gene
    assert mutations.protein_change(gene, 442, "C", code.standard) == (
        "stop lost",
        "p.Ter148GlnextTer?",
    )


def test_a_double_strand_needs_two_pairs(melting: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="at least two pairs"):
        melting.enthalpy_and_entropy(dna("A"))


def test_two_different_strands_count_a_quarter_of_the_concentration(
    melting: SimpleNamespace,
) -> None:
    strand = dna("ACGTTGCAAG")
    assert not melting.pairs_with_itself(strand)
    total = quantity("0.0001 mol/L")
    assert melting.melting_temperature(strand, total) < melting.melting_temperature(
        strand, 4 * total
    )


def _genome(build: str, rows: dict[str, tuple[str, int, tuple[str, ...] | None]]) -> Genotypes:
    return Genotypes("23andMe", build, "made up for a test", rows)


def _listed(variants: SimpleNamespace, rsid: str) -> object:
    return next(variant for variant in variants.listed if variant.name == rsid)


def test_counts_copies_on_either_reference_genome(variants: SimpleNamespace) -> None:
    old = _genome("GRCh37", {"rs4680": ("22", 19951271, ("A", "A"))})
    new = _genome("GRCh38", {"rs4680": ("22", 19963748, ("G", "A"))})
    assert variants.copies(old, _listed(variants, "rs4680")) == 2
    assert variants.copies(new, _listed(variants, "rs4680")) == 1


@pytest.mark.parametrize(
    ("build", "rows", "rsid", "why"),
    [
        ("GRCh37", {}, "rs671", "the file has no genotype for it"),
        ("NCBI36", {"rs671": ("12", 110726149, ("G", "A"))}, "rs671", "its place on NCBI36"),
        ("GRCh37", {"rs671": ("12", 111803962, ("G", "A"))}, "rs671", "puts it elsewhere"),
        ("GRCh37", {"rs671": ("12", 112241766, ("C", "T"))}, "rs671", "a base other than G or A"),
        ("GRCh37", {"rs671": ("12", 112241766, ("G",))}, "rs671", "one base there, not two"),
    ],
)
def test_refuses_a_variant_the_file_cannot_answer(
    variants: SimpleNamespace,
    build: str,
    rows: dict[str, tuple[str, int, tuple[str, ...] | None]],
    rsid: str,
    why: str,
) -> None:
    genome = _genome(build, rows)
    assert not variants.carries.applies(genome, _listed(variants, rsid))
    with pytest.raises(ChemError, match=why):
        variants.copies(genome, _listed(variants, rsid))


def test_a_variant_not_on_the_list_is_not_read(variants: SimpleNamespace) -> None:
    genome = _genome("GRCh37", {"rs99": ("1", 5, ("A", "A"))})
    with pytest.raises(
        ChemError, match="rs99 is not read: only the variants on this list are read"
    ):
        variants.copies(genome, "rs99")


def test_no_message_or_report_shows_a_genotype(variants: SimpleNamespace) -> None:
    genome = _genome("GRCh37", {"rs671": ("12", 112241766, ("C", "T"))})
    with pytest.raises(ChemError) as refused:
        variants.copies(genome, _listed(variants, "rs671"))
    assert "CT" not in str(refused.value) and "C, T" not in str(refused.value)
    assert all("CT" not in line for line in variants.report(genome))


def test_the_report_names_no_disease(variants: SimpleNamespace) -> None:
    genome = _genome("GRCh37", {"rs334": ("11", 5248232, ("T", "A"))})
    text = " ".join(variants.report(genome)).lower()
    assert "1 of 2 copies" in text
    for word in ("disease", "risk", "anemia", "anaemia", "trait", "intolerance", "diagnos"):
        assert word not in text


def test_the_shortest_gene_encodes_its_protein(code: SimpleNamespace) -> None:
    assert code.encodes(dna("ATGTAA"), protein("M*"), code.standard)


@pytest.mark.parametrize("base", ["T", "C", "G"])
def test_a_change_in_the_start_codon_is_not_called_a_substitution(
    code: SimpleNamespace, mutations: SimpleNamespace, base: str
) -> None:
    # TTG is still a start in the standard table, and CTG and GTG are not: either way HGVS
    # writes p.Met1?, since the code alone cannot tell where the protein now starts.
    gene = dna("ATGGGGTAA")
    assert mutations.protein_change(gene, 1, base, code.standard) == ("start changed", "p.Met1?")
    assert mutations.protein_change(gene, 3, "A", code.standard) == ("start changed", "p.Met1?")


@pytest.mark.parametrize("strand", [rna("GCGCGCGC"), protein("MAL"), "GCGCGCGC"])
def test_only_dna_is_melted_by_these_parameters(melting: SimpleNamespace, strand: object) -> None:
    with pytest.raises(ChemError, match="these parameters were measured for DNA"):
        melting.melting_temperature(strand, quantity("0.0001 mol/L"))
    with pytest.raises(ChemError, match="these parameters were measured for DNA"):
        melting.enthalpy_and_entropy(strand)


@pytest.mark.parametrize("gene", [rna("AUGGCC"), "ATGGCC"])
def test_only_a_gene_of_dna_is_changed(mutations: SimpleNamespace, gene: object) -> None:
    with pytest.raises(ChemError, match="a gene is changed as DNA, written dna"):
        mutations.changed(gene, 4, "A")


@pytest.mark.parametrize(("before", "after"), [("A", "U"), ("A", "AG"), (1, "A")])
def test_a_transition_is_between_bases_of_dna(
    mutations: SimpleNamespace, before: object, after: object
) -> None:
    with pytest.raises(ChemError, match="a base of DNA is A, C, G, or T"):
        mutations.transition(before, after)


@pytest.mark.parametrize("base", ["A", "C", "G", "T"])
def test_a_base_left_as_it_was_is_no_transition(mutations: SimpleNamespace, base: str) -> None:
    with pytest.raises(
        ChemError, match=f"a change needs two different bases, not {base} and {base}"
    ):
        mutations.transition(base, base)
    assert mutations.transition("A", "G") and mutations.transition("C", "T")
