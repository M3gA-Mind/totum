---
description: The genetics layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: genetics

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/genetics/`](../../../src/lib/genetics).

## Genetics

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `nucleic_acids` | the four nucleotides of DNA, drawn; strands and their partners | a strand is its nucleotides less a water for each bond; A pairs with T by 2 hydrogen bonds and G with C by 3; Chargaff's rule for a double strand | neutral molecules, not the ions of a strand in water | - | defined |
| `dna_melting` | two strands that match base for base, and their concentration | the nearest-neighbour model of SantaLucia: H and S summed over each two pairs in a row, and the melting temperature rises with concentration for a fixed duplex | negative enthalpy and melting denominator for the monotonicity proof; 1 M NaCl for the model; no mismatch, folding, or magnesium; within 1 K of four duplexes of 8 pairs, 3.8 K off for GTAGCTAC | `nucleic_acids`, `sources` | defined |
| `jukes_cantor` | one site with four possible bases | the transition probabilities solve the forward equation from each initial base | nonnegative time and the same fixed nonnegative rate for every ordered substitution | - | defined |
| `genetic_code` | genes as codons; NCBI's standard and vertebrate mitochondrial tables | 64 codons for 20 amino acids and stop; a gene spells its protein; RefSeq's insulin and haemoglobin genes spell UniProt's proteins | the coding sequence, after splicing; no rare 21st or 22nd amino acid; nothing done to the protein afterwards | - | defined |
| `amino_acids` | the 20 amino acids, drawn; proteins as chains of them | a protein is its amino acids less a water for each bond; its mass from its formula; ubiquitin weighs what its sequence says | the chain the gene spells, with no bonds between cysteines or groups added | `sources` | defined |
| `mutations` | a change of one base in a gene | synonymous, missense, nonsense, or stop lost, from the code alone, named in HGVS, and a changed start as p.Met1?; transitions and transversions; HBB c.20A>T is p.Glu7Val | what changes in the protein, not what that does to a body | `genetic_code` | defined |
| `variants` | five variants of the human genome, each with its place on GRCh37 and GRCh38, its two bases, and a measured effect with its source; a person's genotypes | how many copies a person carries; each listed change of an amino acid follows from its RefSeq codon | the file is on a listed reference genome and reads two listed bases; what was measured on a molecule, never on health ([ADR 51](../../adr/0051-describe-the-chemistry-of-life.md)) | `mutations` | defined |
