# genetics

Genes and proteins: DNA and its nucleotides, how two strands pair and melt, the genetic code that
turns a gene into a protein, the amino acids that proteins are made of, and what a change of one
base does to the protein. Genes and proteins are written as letters, with `dna(...)` and
`protein(...)` ([sequences](../../../docs/specs/sequences.md)). It builds on `foundations`
(`constants`). What a gene does to a body is outside it, except for the few variants that
[ADR 51](../../../docs/adr/0051-describe-the-chemistry-of-life.md) allows. See the [limits of cell models](../../../docs/specs/cell-model-limits.md)
for how to interpret claims about models and organisms.

| Program | What it claims |
| --- | --- |
| [`amino_acids`](amino_acids.totum.py) | The twenty amino acids, drawn and held against PubChem; a protein is its amino acids less a water for each bond, and ubiquitin weighs what its sequence says. |
| [`dna_melting`](dna_melting.totum.py) | SantaLucia's nearest-neighbour model of when two strands come apart, within 1 K of four measured duplexes and 3.8 K off for a fifth, in 1 M salt only. The model proves that a fixed duplex with negative enthalpy melts higher as concentration rises on the positive-temperature branch. |
| [`genetic_code`](genetic_code.totum.py) | The standard and the vertebrate mitochondrial codes from NCBI; the insulin and haemoglobin genes spell their proteins. |
| [`jukes_cantor`](jukes_cantor.totum.py) | The transition probabilities solve the four-state forward equation when every substitution has the same fixed rate. |
| [`mutations`](mutations.totum.py) | Whether a change of one base changes nothing, an amino acid, the start, or the end of the protein, named as in ClinVar: HBB c.20A>T is p.Glu7Val. |
| [`nucleic_acids`](nucleic_acids.totum.py) | The four nucleotides of DNA, drawn; strands lose a water for each bond, pair A with T and G with C, and obey Chargaff's rule. |
| [`variants`](variants.totum.py) | Five cited variants of the human genome, read from a raw file of 23andMe or AncestryDNA: how many copies, and what was measured about the molecule each changes. Never health. |
