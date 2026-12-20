"""DNA, RNA, and proteins as letters; FASTA files; and the raw genotype files of two companies.

Every genome file here is made up for the test, a few rows long, and says so in its header.
"""

import re
from pathlib import Path

import pytest

from totum import (
    ChemError,
    Genotypes,
    Sequence,
    dna,
    protein,
    read_fasta,
    read_gene_set,
    read_genotypes,
    rna,
)
from totum.checking import checker
from totum.checking.checker import check_file
from totum.cli import main

TWENTY_THREE = """\
# Made up for a test of Totum: no person has this genome.
# We are using reference human assembly build 37 (also known as Annotation Release 104).
# rsid\tchromosome\tposition\tgenotype
rs671\t12\t112241766\tGA
rs4988235\t2\t136608646\tGG
rs1\tX\t100\tA
rs2\tMT\t200\t--
i700\t1\t300\tDI
"""

ANCESTRY = """\
#AncestryDNA raw data download
#Made up for a test of Totum: no person has this genome.
#positions use human reference build 37.1 coordinates
rsid\tchromosome\tposition\tallele1\tallele2
rs671\t12\t112241766\tG\tA

#a comment between rows
rs3\t23\t400\tC\tC
rs4\t26\t500\t0\t0
"""


def write(folder: Path, name: str, text: str) -> Path:
    path = folder / name
    path.write_text(text, encoding="utf-8")
    return path


def test_a_strand_pairs_with_its_complement_read_backwards() -> None:
    strand = dna("ATGGCC")
    assert strand.complement() == dna("TACCGG")
    assert strand.reverse_complement() == dna("GGCCAT")
    assert strand.reverse_complement().reverse_complement() == strand
    assert rna("AUGC").reverse_complement() == rna("GCAU")


def test_transcription_writes_u_for_t() -> None:
    assert dna("ATGTTT").transcribed() == rna("AUGUUU")


def test_a_sequence_is_cut_and_joined_like_text_but_keeps_its_kind() -> None:
    strand = dna("ATGGCC")
    assert len(strand) == 6
    assert strand[0] == dna("A")
    assert strand[1:4] == dna("TGG")
    assert dna("ATG") + dna("GCC") == strand
    assert [str(base) for base in dna("AC")] == ["A", "C"]
    assert str(strand) == "ATGGCC"
    assert repr(strand) == 'dna("ATGGCC")'
    assert dna("ACG") != rna("ACG")


def test_a_protein_may_end_with_a_stop() -> None:
    assert len(protein("MAL*")) == 4
    assert protein("MAL*")[:3] == protein("MAL")


@pytest.mark.parametrize(
    ("make", "letters", "message"),
    [
        (dna, "ATGN", "letter 4 of dna.*more than one base"),
        (dna, "ATG CC", "letter 4 of dna.*space"),
        (dna, "atg", "letter 1 of dna.*lowercase 'a'"),
        (dna, "AUG", "U, which is a base of RNA"),
        (rna, "ATG", "T, which is a base of DNA"),
        (dna, "ATGQ", "written only with A, C, G, T"),
        (dna, "", "at least one letter"),
        (protein, "M*AL", r"stop, '\*', which may only end"),
        (protein, "**", r"letter 1 of protein.*stop, '\*', which may only end"),
        (protein, "MXL", "not one of the 20 amino acids"),
    ],
)
def test_refuses_letters_it_cannot_read_exactly(make: object, letters: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        make(letters)  # type: ignore[operator]


def test_a_protein_that_ends_in_a_stop_can_be_walked_indexed_and_cut() -> None:
    chain = protein("MAL*")
    assert [str(letter) for letter in chain] == ["M", "A", "L", "*"]
    assert chain[3] == protein("*")
    assert chain[2:] == protein("L*")
    assert chain[:3] + chain[3:] == chain


def test_refuses_what_a_kind_cannot_do() -> None:
    with pytest.raises(ChemError, match="a protein has no bases to pair"):
        protein("MAL").complement()
    with pytest.raises(ChemError, match="only DNA is transcribed"):
        rna("AUG").transcribed()
    with pytest.raises(ChemError, match="can only be joined to another of its kind"):
        dna("A") + rna("A")
    with pytest.raises(ChemError, match="outside a sequence of 3"):
        dna("ATG")[3]
    with pytest.raises(ChemError, match="the stretch 2:2 of a sequence of 3 is empty"):
        dna("ATG")[2:2]
    with pytest.raises(ChemError, match="without a step"):
        dna("ATG")[::2]
    with pytest.raises(ChemError, match="whole number or a slice"):
        dna("ATG")[True]
    with pytest.raises(ChemError, match="takes its letters as text"):
        dna(5)  # type: ignore[arg-type]
    with pytest.raises(ChemError, match="DNA, RNA, or protein"):
        Sequence("sugar", "A")


def test_reads_fasta_by_the_first_word_of_each_name(tmp_path: Path) -> None:
    file = write(tmp_path, "two.fa", ">first a gene\nATG\nGCC\n\n;a comment\n>second\r\nTTT\r\n")
    assert read_fasta(file, dna) == {"first": dna("ATGGCC"), "second": dna("TTT")}


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("; only a comment\n", "no '>' line"),
        ("ATG\n>a\nTTT\n", "letters before the first '>' line"),
        (">a\nATG\n>a\nTTT\n", "a is named twice"),
        (">\nATG\n", "must name its sequence"),
        (">a\n>b\nTTT\n", "a has no letters"),
        (">a\nATGN\n", "a: letter 4 of dna"),
    ],
)
def test_refuses_fasta_that_is_not_clear(tmp_path: Path, text: str, message: str) -> None:
    file = write(tmp_path, "bad.fa", text)
    with pytest.raises(ChemError, match=message):
        read_fasta(file, dna)


def test_fasta_must_be_told_what_it_holds(tmp_path: Path) -> None:
    file = write(tmp_path, "one.fa", ">a\nATG\n")
    with pytest.raises(ChemError, match="say what the file holds"):
        read_fasta(file, str)  # type: ignore[arg-type]


GENE_BUILD = "# build: demo-v1\n"
GENE_COLUMNS = "name\tcontig\tstart\tend\tstrand\tsequence\tprotein\n"
GENE_ROW = "demo\tchr1\t10\t18\t-\tATGGCCTAA\tMA\n"


def test_reads_a_gene_set_by_name_without_changing_strand_order(tmp_path: Path) -> None:
    other = "second\tchr2\t1\t9\t+\tATGTTTTAA\tMF\n"
    text = "# Made up for a test of Totum.\n" + GENE_BUILD + GENE_COLUMNS + GENE_ROW + other
    genes = read_gene_set(write(tmp_path, "genes.tsv", text), dna)
    assert list(genes) == ["demo", "second"]
    gene = genes["demo"]
    assert (gene.name, gene.build, gene.contig) == ("demo", "demo-v1", "chr1")
    assert (gene.start, gene.end, gene.strand) == (10, 18, "-")
    assert gene.sequence == dna("ATGGCCTAA")
    assert gene.protein == protein("MA")
    assert genes["second"].sequence == dna("ATGTTTTAA")
    assert "ATGGCCTAA" not in repr(genes)


def test_a_gene_set_refuses_a_sequence_that_is_not_whole_codons(tmp_path: Path) -> None:
    row = GENE_ROW.replace("18", "17").replace("ATGGCCTAA", "ATGGCCTA")
    file = write(tmp_path, "genes.tsv", GENE_BUILD + GENE_COLUMNS + row)
    with pytest.raises(ChemError, match=r"genes\.tsv:3: demo: 8 bases.*whole codons"):
        read_gene_set(file, dna)


@pytest.mark.parametrize("build", ["", "# build:  \n"])
def test_a_gene_set_refuses_a_file_with_no_stated_build(tmp_path: Path, build: str) -> None:
    file = write(tmp_path, "genes.tsv", build + GENE_COLUMNS + GENE_ROW)
    with pytest.raises(ChemError, match=r"genes\.tsv:.*state the reference build.*# build:"):
        read_gene_set(file, dna)


@pytest.mark.parametrize(
    ("data", "message"),
    [
        (
            GENE_COLUMNS + GENE_ROW.replace("ATGGCCTAA", "ATNGCCTAA"),
            "use a source that states every base",
        ),
        (GENE_COLUMNS + GENE_ROW.replace("\tMA", "\tMX"), "letter 2 of protein"),
        (GENE_COLUMNS + GENE_ROW.replace("\t-", "\t."), "write + or -"),
        (GENE_COLUMNS + GENE_ROW.replace("\t10", "\t0"), "positive whole numbers"),
        (GENE_COLUMNS + GENE_ROW.replace("\t18", "\t9"), "start must be at or before end"),
        (GENE_COLUMNS + GENE_ROW.replace("\t18", "\t19"), "match the coding sequence length"),
        (GENE_COLUMNS + GENE_ROW + GENE_ROW, "demo is named twice"),
        (GENE_COLUMNS + GENE_ROW.removeprefix("demo"), "name and contig"),
        (GENE_COLUMNS + GENE_ROW.replace("\tMA", ""), "write seven tab-separated fields"),
        (GENE_COLUMNS.replace("contig", "chromosome") + GENE_ROW, "write the tab-separated header"),
        (GENE_COLUMNS, "add at least one gene row"),
        ("# build: other-v1\n" + GENE_COLUMNS + GENE_ROW, "state the reference build just once"),
        (GENE_COLUMNS + GENE_ROW + GENE_BUILD, "state the reference build just once"),
    ],
)
def test_refuses_a_gene_set_it_cannot_read(tmp_path: Path, data: str, message: str) -> None:
    file = write(tmp_path, "genes.tsv", GENE_BUILD + data)
    with pytest.raises(ChemError, match=re.escape(message)):
        read_gene_set(file, dna)


def test_a_gene_set_requires_the_caller_to_state_dna(tmp_path: Path) -> None:
    with pytest.raises(ChemError, match=re.escape("read_gene_set(path, dna)")):
        read_gene_set(tmp_path / "genes.tsv", rna)


def test_a_gene_set_refuses_a_path_with_a_null_character() -> None:
    with pytest.raises(ChemError, match="give a file path without a null character"):
        read_gene_set("bad\x00.tsv", dna)


def test_refuses_files_it_cannot_open_or_that_are_not_text(tmp_path: Path) -> None:
    with pytest.raises(ChemError, match="cannot read"):
        read_fasta(tmp_path / "missing.fa", dna)
    (tmp_path / "genome.zip").write_bytes(b"PK\x03\x04rest")
    with pytest.raises(ChemError, match=r"genome\.zip is compressed; unzip it first"):
        read_genotypes(tmp_path / "genome.zip")
    (tmp_path / "latin.fa").write_bytes(b">a\xe9\nATG\n")
    with pytest.raises(ChemError, match="not text in UTF-8"):
        read_fasta(tmp_path / "latin.fa", dna)
    with pytest.raises(ChemError, match="named by its path as text"):
        read_fasta(5, dna)  # type: ignore[arg-type]


def test_a_relative_path_is_read_beside_the_program(tmp_path: Path) -> None:
    write(tmp_path, "gene.fa", ">g\nATG\n")
    write(tmp_path, "genes.tsv", GENE_BUILD + GENE_COLUMNS + GENE_ROW)
    write(tmp_path, "genome.txt", TWENTY_THREE)
    program = write(
        tmp_path,
        "reads.totum.py",
        "from totum import *\n"
        'assert read_fasta("gene.fa", dna)["g"] == dna("ATG")\n'
        'assert len(read_genotypes("genome.txt")) == 5\n'
        'assert read_gene_set("genes.tsv", dna)["demo"].build == "demo-v1"\n',
    )
    result = check_file(program)
    assert result.ok, result.problems


def test_reads_23andme(tmp_path: Path) -> None:
    genome = read_genotypes(write(tmp_path, "genome.txt", TWENTY_THREE))
    assert isinstance(genome, Genotypes)
    assert (genome.source, genome.build, len(genome)) == ("23andMe", "GRCh37", 5)
    assert genome["rs671"].alleles == ("G", "A")
    assert genome["rs671"].chromosome == "12"
    assert genome["rs671"].position == 112241766
    assert genome["rs1"].alleles == ("A",)
    assert genome["i700"].alleles == ("D", "I")
    assert list(genome) == ["rs671", "rs4988235", "rs1", "rs2", "i700"]
    assert "rs2" in genome and not genome.called("rs2") and genome.called("rs671")


def test_reads_ancestry_and_names_its_chromosomes(tmp_path: Path) -> None:
    genome = read_genotypes(write(tmp_path, "AncestryDNA.txt", ANCESTRY))
    assert (genome.source, genome.build) == ("AncestryDNA", "GRCh37")
    assert genome["rs671"].alleles == ("G", "A")
    assert genome["rs3"].chromosome == "X"
    assert not genome.called("rs4")


def test_never_shows_a_genotype_when_printed(tmp_path: Path) -> None:
    genome = read_genotypes(write(tmp_path, "genome.txt", TWENTY_THREE))
    assert repr(genome) == "Genotypes(23andMe, GRCh37, 5 rows from genome.txt)"
    assert repr(genome["rs671"]) == "Genotype(rs671, chromosome 12, GRCh37:112241766)"
    assert "GA" not in repr(genome) + repr(genome["rs671"])


def test_a_missing_or_uncalled_variant_is_an_error(tmp_path: Path) -> None:
    genome = read_genotypes(write(tmp_path, "genome.txt", TWENTY_THREE))
    with pytest.raises(ChemError, match=r"genome\.txt has no row for rs334"):
        genome["rs334"]
    with pytest.raises(ChemError, match="a row for rs2, but no genotype was called"):
        genome["rs2"]
    with pytest.raises(ChemError, match="by its rsid as text"):
        genome[671]  # type: ignore[index]


@pytest.mark.parametrize(
    ("said", "build"),
    [
        ("NCBI36", "NCBI36"),
        ("NCBI Build 36", "NCBI36"),
        ("hg18", "NCBI36"),
        ("hg19", "GRCh37"),
        ("GRCh37.p13", "GRCh37"),
        ("hg38", "GRCh38"),
    ],
)
def test_reads_every_usual_name_of_a_reference_genome(
    tmp_path: Path, said: str, build: str
) -> None:
    text = TWENTY_THREE.replace("build 37 (also known as Annotation Release 104)", said)
    file = write(tmp_path, "genome.txt", text)
    assert read_genotypes(file).build == build
    other = "GRCh38" if build != "GRCh38" else "GRCh37"
    with pytest.raises(ChemError, match=f"says its positions are on {build}, not {other}"):
        read_genotypes(file, build=other)


def test_the_reference_genome_is_never_guessed(tmp_path: Path) -> None:
    unnamed = TWENTY_THREE.replace("build 37", "an assembly")
    file = write(tmp_path, "genome.txt", unnamed)
    with pytest.raises(ChemError, match="does not say which reference genome"):
        read_genotypes(file)
    assert read_genotypes(file, build="GRCh38").build == "GRCh38"
    named = write(tmp_path, "named.txt", TWENTY_THREE)
    assert read_genotypes(named, build="GRCh37").build == "GRCh37"
    with pytest.raises(ChemError, match="says its positions are on GRCh37, not GRCh38"):
        read_genotypes(named, build="GRCh38")
    with pytest.raises(ChemError, match="one of NCBI36, GRCh37, GRCh38, not 'hg19'"):
        read_genotypes(file, build="hg19")
    both = write(tmp_path, "both.txt", "# GRCh38\n" + TWENTY_THREE)
    with pytest.raises(ChemError, match="several reference genomes: GRCh37, GRCh38"):
        read_genotypes(both)


@pytest.mark.parametrize(
    ("row", "message"),
    [
        ("rs9\t12\t5\tGZ", "genome.txt:9: the genotype of rs9 is not one or two of A, C, G, T"),
        ("rs9\t12\t5\tGAT", "the genotype of rs9 is not one or two"),
        ("rs9\t30\t5\tGA", "rs9 is on no chromosome that is known"),
        ("rs9\t12\tfive\tGA", "the position of rs9 is not a whole number"),
        ("rs9\t12\t5", "expected 4 columns"),
        ("rs671\t12\t5\tGA", "rs671 has two rows"),
    ],
)
def test_refuses_rows_it_cannot_read_and_never_shows_their_genotype(
    tmp_path: Path, row: str, message: str
) -> None:
    file = write(tmp_path, "genome.txt", TWENTY_THREE + row + "\n")
    with pytest.raises(ChemError, match=message) as refused:
        read_genotypes(file)
    assert "GZ" not in str(refused.value) and "GAT" not in str(refused.value)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("rsid,chromosome,position,genotype\nrs1,1,5,AA\n", "expected the header of a raw file"),
        ("# build 37\n", "no header naming its columns"),
        ("# build 37\n# rsid\tchromosome\tposition\tgenotype\n", "a header but no genotypes"),
    ],
)
def test_refuses_files_from_anywhere_else(tmp_path: Path, text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        read_genotypes(write(tmp_path, "genome.txt", text))


def test_the_programs_that_specify_sequences_pass(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    page = (Path(__file__).parent.parent / "docs/specs/sequences.md").read_text(encoding="utf-8")
    sources = re.findall(r"^```python totum\n(.*?)^```", page, re.M | re.S)
    assert len(sources) == 3
    (table,) = re.findall(r"^```tsv\n(.*?)^```", page, re.M | re.S)
    data = write(tmp_path, "genes.tsv", table)
    write(tmp_path, "genome.txt", TWENTY_THREE)
    for number, source in enumerate(sources):
        program = write(tmp_path, f"page{number}.totum.py", source)
        assert main([str(program)]) == 0, capsys.readouterr().err
    capsys.readouterr()

    (gene_source,) = (source for source in sources if "read_gene_set" in source)
    program = write(tmp_path, "annotated.totum.py", gene_source)
    data.write_text(table.replace("# build: demo-v1\n", ""), encoding="utf-8")
    assert main([str(program)]) == 1
    assert capsys.readouterr().err == (
        f"{program}:1: error: genes.tsv:2: state the reference build with '# build: BUILD'\n"
    )


def test_the_words_for_sequences_and_genomes_are_words_of_the_language() -> None:
    import totum
    from totum import language

    for word in ("dna", "rna", "protein", "read_fasta", "read_gene_set", "read_genotypes"):
        assert getattr(language, word) is getattr(totum, word)


def test_a_reference_genome_named_below_the_header_counts_too(tmp_path: Path) -> None:
    lines = TWENTY_THREE.replace("build 37", "an assembly").splitlines(keepends=True)
    text = "".join([*lines[:4], "# reference build 37\n", *lines[4:]])
    file = write(tmp_path, "genome.txt", text)
    assert read_genotypes(file).build == "GRCh37"
    with pytest.raises(ChemError, match="says its positions are on GRCh37, not GRCh38"):
        read_genotypes(file, build="GRCh38")


def test_a_program_named_but_not_on_disk_reads_files_beside_its_name(tmp_path: Path) -> None:
    # The site checks each program as /programs/program.totum.py, which is never written to disk.
    write(tmp_path, "genome.txt", TWENTY_THREE)
    source = 'from totum import *\n\ngenome = read_genotypes("genome.txt")\n'
    result = checker.check(source, str(tmp_path / "program.totum.py"))
    assert not (result.problems or checker.run(result))
    assert len(result.names["genome"]) == 5
