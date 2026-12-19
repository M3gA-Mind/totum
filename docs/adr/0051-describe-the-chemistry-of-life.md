# 51. Describe the chemistry of life, and read a genome

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 3](0003-describe-the-physical-world.md) kept biology out of the library. So a person who wants
to work with their own genome, or with the chemistry that keeps a cell alive, finds nothing to
build on, though the atoms, bonds, reactions, rates, and energies that biology rests on are all
here. The owner of the project has decided to bring part of biology in.

[Our review of biology](../research/biology/README.md) found that its parts differ in how well they
can be checked:

- **Stoichiometry is exact.** A reaction in a cell conserves atoms and charge as any other does.
- **Energies are known with a stated error.** eQuilibrator gives Gibbs energies of reactions in
  cells with an uncertainty ([Beber et al. 2022](https://doi.org/10.1093/nar/gkab1106)).
- **The genetic code is a table,** and turning a gene into a protein is exact once the table is
  chosen.
- **Rates are known only where they were measured.** About one enzyme and reaction in ten has a
  measured turnover number even in *E. coli*
  ([Davidi & Milo 2017](https://weizmann.elsevierpure.com/ws/files/111308597/rm_COBIOT_LessonsonEnzymeKinetics_AM2017.pdf)).
- **What a genome does to a body is mostly unknown.** 53.4% of the variants in ClinVar are of
  uncertain significance ([Li et al. 2026](https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/200dc514-36da-46e6-ab36-ba201421d52e/content)),
  and only about 2% of the variants that change an amino acid have been clinically interpreted
  ([Sinnott-Armstrong et al. 2024](https://doi.org/10.7554/elife.88231)).
  [Disease mechanism](../research/biology/disease-mechanism.md) has the rest.

## Decision

- **Two layers come in:** biochemistry and genetics, each a folder of `src/lib/`.
  - **Biochemistry:** metabolites, pathways, the energy of a pathway in ATP, and named enzymes
    with measured constants. Each measured constant names the organism, temperature, and pH it was
    measured at.
  - **Genetics:** DNA, RNA, and proteins as sequences, and how their bases pair and melt. It also
    covers the genetic code and what a change of one base does to the protein.
- **Sequences and genome files are words of the language,** because they are input, as SMILES is.
  The language reads them and checks their letters. What they mean, such as the genetic code and
  the chemistry of each residue, is in `src/lib/`.
- **A person's genome may be read,** from the raw files that 23andMe and AncestryDNA give their
  customers. What the library says about it is limited:
  - It says exactly what a variant does to a codon, an amino acid, or a molecule.
  - It speaks of a listed variant only. Each one is named by its rsid, and has a measured effect on
    a molecule or an enzyme, a source, and the population it was measured in.
  - It never makes a diagnosis, a risk of disease, or a score summed over many variants. A
    variant that is not on the list gets no answer.
- **A genome stays where it is.** It is read from a file on the user's machine. A genotype never
  goes into a file of proofs, a record of guesses, or an error message; a message may name the
  rsid. The language does not reach the network, and this decision does not change that.
- **Still out:** whole-cell physiology, organisms, ecology, geology, weather, and engineering.
  The [map](../specs/world.md#cells) covers mathematical claims about hypothetical cell
  populations under stated assumptions.

## What was decided against

- **Saying nothing about genomes,** as [the first proposal](../research/biology/biochemistry-layer.md)
  suggested. It is the safest choice, but it leaves out the reason most people come to biology.
  A short list of cited variants gives them something true, and still claims nothing that was not
  measured.
- **Predicting traits or disease from a whole genome.** No method has a range or a bound on its
  error, so the library could only guess, and [it never guesses](0014-keep-every-guess-and-believe-none.md).
- **Flux balance analysis.** It needs a solver for linear programs, which would be a runtime
  dependency, and its answer depends on an objective that someone chose. A theorem that a
  pattern of flows breaks the stoichiometry needs neither, and may come later.
- **Proteins as shapes in space.** A protein of 300 residues can be written as atoms and bonds,
  but nothing here could say how it folds.
- **Physiology, such as what a fitness tracker measures.** It was left for a later decision. It
  needs its own map of where its formulas hold.

## Consequences

[ADR 79](0079-map-life-earth-and-statistics.md) maps additional population, Earth science, and statistics programs.

- ADR 3 still holds, except that biochemistry and genetics are now inside the map.
- The rows for the new programs go into [the map of the world](../specs/world.md), in the changes
  that write them.
- A test of the map requires every row to be `defined`, so each row arrives with its program.
- Each variant on the list is checked against the genetic code: the change of amino acid that the
  library computes from the codon must be the one that its source states.
- The list stays short. Adding a variant needs a primary source for its effect on a molecule,
  not a study of association alone.
