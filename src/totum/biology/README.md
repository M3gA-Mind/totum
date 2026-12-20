# totum.biology

Biological data as exact text, with nothing guessed. A sequence is only its letters, checked
against the alphabet of its kind. What the letters mean, such as the genetic code or the atoms of
each residue, belongs to the library in `src/lib/`, not here.

## Modules

| Module | Purpose |
| --- | --- |
| `sequences.py` | `Sequence`, `dna`, `rna`, `protein`: letters checked against an alphabet. `read_fasta` reads FASTA files and `read_gene_set` reads annotated gene tables (`Gene`). Also the file helpers `beside_caller` and `read_lines`. |
| `genotypes.py` | `Genotype`, `Genotypes`, `read_genotypes`: a person's genotypes from the raw file of 23andMe or AncestryDNA. |

## Reading order

1. `sequences.py`.
2. `genotypes.py`, which reuses the file helpers of `sequences.py`.

## How it relates to the rest

- An unknown base, a lowercase letter, or a space is refused with `ChemError`, because a guess
  would change the molecule.
- A genotype is private. No message shows one: a message may name the rsid and the line, and
  printing a `Genotypes` shows only where it came from and how many rows it has.
- `numbers/tables.py` uses `beside_caller` and `read_lines` to find files beside the program.
- The words `dna`, `rna`, `protein`, `read_fasta`, `read_gene_set`, and `read_genotypes` are
  exported by `totum/__init__.py` and `language.py`.
- The library in `src/lib/` (translation, gene reactions, variants) gives the sequences
  their meaning. `certificates.py` re-checks the `gene_reaction` claim: it redoes the translation
  and evaluates the Boolean alternatives of a gene rule. `chemistry.networks` takes those rules.
- Specs: [`sequences.md`](../../../docs/specs/sequences.md).
