---
description: Words for DNA, RNA, and protein sequences, FASTA files, and raw genome files, with what each one refuses to read.
---

# Sequences and genomes

- Decided in: [ADR 51](../adr/0051-describe-the-chemistry-of-life.md) and
  [ADR 52](../adr/0052-read-sequences-and-genomes.md)

DNA, RNA, and proteins are long chains, and biology writes them as letters: one for each base of
DNA or RNA, and one for each amino acid of a protein. These words read such letters, and the files
that hold them, so that the library can say what they mean.

```python totum
# A tiny gene: start, one amino acid, and stop. Its other strand pairs
# A with T and G with C, and reads the other way.
gene = dna("ATGGCCTAA")
assert gene.reverse_complement() == dna("TTAGGCCAT")

# In RNA, U stands where DNA has T. A slice is a shorter sequence.
assert gene.transcribed() == rna("AUGGCCUAA")
assert gene[3:6] == dna("GCC")
```

## Sequences

| Write | Meaning |
| --- | --- |
| `dna("ATG")`, `rna("AUG")` | a strand, from its start (the 5' end) to its end, in the letters A, C, G, and T, or U for RNA |
| `protein("MAL")` | a protein, from its first amino acid to its last, in the one-letter codes of the 20 that the genetic code gives; `*` may end it, for a stop, and a piece cut from its end may be the stop alone |
| `s[0]`, `s[3:6]`, `s + t`, `len(s)` | one letter, a stretch, two joined, and the length, as with text; each part keeps its kind |
| `s.complement()` | the bases that pair with these, each across from its partner |
| `s.reverse_complement()` | the other strand of a double strand, read from its own start |
| `s.transcribed()` | the RNA copied from DNA: U for T |
| `read_fasta(path, dna)` | the sequences of a FASTA file, by the first word of each `>` line; say whether it holds `dna`, `rna`, or `protein` |

Two sequences are equal when they are of one kind and have the same letters. DNA and RNA with the
same letters are different molecules, so `dna("ACG") != rna("ACG")`.

Every letter must be known, so these are refused, each with a message that says what to write:

- Letters that stand for more than one base, such as N for any base, or R for A or G. Cut the
  sequence there.
- Lowercase letters. Some files use them to mark repeats. Decide what they mean, then write
  capitals.
- Spaces and line breaks inside one sequence. `read_fasta` joins the lines of a record itself.
- U in DNA and T in RNA, and a stop anywhere but at the end of a protein.
- The rare amino acids selenocysteine (U) and pyrrolysine (O), and the codes B, J, X, and Z,
  which mean "one of these" or "unknown".

A message names the place, counted from 1:

```text
letter 4 of dna(...) is 'N', which stands for more than one base; cut the sequence there, since each base must be known
```

A sequence is letters, not atoms. The library turns them into molecules, masses, and proteins.

## Annotated gene sets

Read a local table to look up a coding region and its annotated protein by gene name. Save this
made-up table as `genes.tsv`, with tabs between the fields.

```tsv
# Made up for an example of Totum.
# build: demo-v1
name	contig	start	end	strand	sequence	protein
demo	chr1	10	18	+	ATGGCCTAA	MA
```

In a program beside that file:

```python totum
genes = read_gene_set("genes.tsv", dna)
assert genes["demo"].sequence == dna("ATGGCCTAA")
assert genes["demo"].protein == protein("MA")
assert genes["demo"].build == "demo-v1"
```

Write the reference build once before the header. The reader keeps the stated build as text.
The file is UTF-8. Blank lines and other lines starting with `#` are ignored. Each row has a
unique gene name, a named contig (the reference sequence that carries the gene), and positive
start and end coordinates that count from 1 and include both endpoints.

The interval covers one contiguous coding region. Give its DNA in coding order from the 5′ end,
including for a row on the `-` strand. Give the protein as amino acid letters. All letters must
be known, the DNA must contain whole codons, and its length must match the interval. GFF3, FASTA
annotations, split coding regions, and alternative transcripts for the same gene are outside this
table format. Translation and checking the protein annotation belong to the library.

## Genomes

`read_genotypes(path)` reads the raw data that 23andMe and AncestryDNA give their customers. Each row
names a variant by its rsid, the place on the reference genome where it lies, and the bases found
there.

```python totum
# A raw file from a genome test, and one variant of it, by its name in dbSNP.
genome = read_genotypes("genome.txt")
assert genome["rs671"].alleles == ("G", "A")  # one base from each parent
assert genome["rs671"].chromosome == "12"
assert genome["rs671"].position == 112241766
assert genome.build == "GRCh37"  # the reference genome that the positions are on
```

| Write | Meaning |
| --- | --- |
| `read_genotypes(path)` | the genotypes in a raw file from 23andMe or AncestryDNA |
| `read_genotypes(path, build="GRCh37")` | the same, for a file that does not say which reference genome it uses: NCBI36, GRCh37, or GRCh38. A file's comments may name it as NCBI does (`build 37`, `NCBI36`, `GRCh37.p13`) or as UCSC does (`hg18`, `hg19`, `hg38`); if they do, `build=` must agree |
| `genome["rs671"]` | one variant: `.alleles`, `.chromosome`, `.position`, `.build`, and `.rsid` |
| `"rs671" in genome`, `genome.called("rs671")` | whether the file has a row for it, and whether that row has a genotype |
| `len(genome)`, `list(genome)` | the number of rows, and their rsids in order |

`alleles` holds two letters, or one on a chromosome that a person has once, such as Y. Each is A,
C, G, or T, or D or I where the company marks a deletion or an insertion. Both companies give
the bases on the forward strand of the reference genome. AncestryDNA numbers the other
chromosomes, and the reader names them: 23 is X, 24 is Y, 25 is the part that X and Y share (XY),
and 26 is the DNA of mitochondria (MT).

The reader refuses, rather than guesses:

- a file of any other kind, or one without the header that names its columns
- a compressed file; unzip the download first
- a file that does not say which reference genome it uses, unless `build` says it, and a `build`
  that disagrees with the file
- a row that cannot be read, or an rsid with two rows
- a variant with no genotype, which the file writes as `--` or `0`, and a variant that the
  file does not have

## Privacy

A genome belongs to the person it came from. So:

- Nothing here reaches the network. The file is read where it is.
- No message shows a genotype. It names the file, the line, and the rsid.
- Printing a genome shows no genotype either. `repr(genome)` gives the company, the reference
  genome, the number of rows, and the file name. `repr(genome["rs671"])` gives the place but not
  the bases.
- A relative path is read from the folder of the program, as a record of guesses is. Keep a
  real genome out of any folder that you share or commit.

## What it does not do

- It says nothing about what a variant does. The library does that, for the few variants it lists
  with a measured effect ([ADR 51](../adr/0051-describe-the-chemistry-of-life.md)).
- It reads no other formats, such as VCF, FASTQ, or the files of other companies.
- It does not move positions from one reference genome to another.
- `read_fasta` keeps only the first word of each name, and reads no other annotation.
