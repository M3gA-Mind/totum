# 52. Read sequences and genomes as words of the language

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 51](0051-describe-the-chemistry-of-life.md) brought biochemistry and genetics into the library,
and with them a person's genome. Biology stores DNA, RNA, and proteins as letters, and genomes as
rows of letters in files. Chemlean needs to read both before the library can say what they mean.

Laws belong in `src/lib/`, and the language gains only words that many laws need
([ADR 3](0003-describe-the-physical-world.md)). Reading a file is not a law.

## Decision

- **`dna`, `rna`, and `protein` are words.** Each holds its letters and checks them against its
  alphabet, as `read_smiles` checks a SMILES. A sequence can be cut, joined, paired, and
  transcribed, because those follow from the letters alone.
- **What the letters mean stays in the library.** The genetic code differs between mitochondria
  and the rest of a cell, and the atoms of each residue are chemistry. Both are tables of nature,
  with sources, so they are programs.
- **`read_fasta(path, kind)` must be told what the file holds.** FASTA does not say, and the
  letters A, C, G, and T are amino acids as well as bases.
- **`read_genotypes(path)` reads the raw files of 23andMe and AncestryDNA.** These are what people
  have. It finds the company from the header that names the columns, and the reference genome
  from the comments. If the file does not name one, the reader must be told; it never assumes one.
- **Every letter must be exact.** An unknown base, a lowercase letter, a letter that means "one of
  several", and a stop inside a protein are refused. A guess would change the molecule, and with
  it every theorem about it.
- **A genotype never appears in a message or a printout.** Messages name the file, the line, and
  the rsid. A refused row does not repeat what it held.
- **A relative path is read from the folder of the program,** as a record is, so a program reads
  the same file wherever it is run from.

## What was decided against

- **Sequences as molecules,** with every atom drawn. A chain of 300 residues can be drawn, but it
  cannot be read, and most questions about it are about its letters.
- **Parsing in the library.** It would need file access in library programs, and a parser is not
  a law, so it would have no theorem to prove.
- **Lenient letters,** such as reading N as "any base" or lowercase as capitals. Other tools do,
  and their results then depend on a choice that the reader never sees.
- **VCF, and the files of other companies.** VCF holds many people and many kinds of variants, and
  needs its own decision. A person has the raw file of a company.
- **Guessing the reference genome from the positions.** A position means nothing without its
  reference genome, and a wrong one would move every variant.

## Consequences

- Programs can hold genes and proteins in a few letters, and the genetics layer can turn them into
  molecules and proteins.
- A real genome file is never in the repository. Tests and examples use files of a few rows that
  say in their header that they were made up.
- A file from another company, or a new format from these two, is refused until the reader learns
  it.
