# Other notations: polymers, names, old line notations and file formats

This is a companion to [README.md](README.md). It covers notations that matter less to the core
of Totum's molecule model but show where the graph model is stretched or replaced: polymers
and biopolymers, systematic names, the line notations before SMILES, and the file formats that
carry structures between programs. Each section ends with the lesson for Totum.

## Macromolecules: HELM, BigSMILES, CurlySMILES

HELM names monomers from a shared library and joins them hierarchically. The Java parser's
README gives `PEPTIDE1{A.G.D.A'55'}$$$$V2.0` ([HELMNotationParser][helmparser]). HELM 2 adds
repeats, unknown connection points, probabilities and mixtures ([Pistoia HELM][helmspec]).
BigSMILES puts a polymer's repeat units inside `{...}` with bonding descriptors, describing an
*ensemble* rather than one molecule ([Lin 2019][bigsmiles]). G-BigSMILES adds weight
distributions such as `|flory_schulz(1e-3)|` ([Schneider 2024][gbig]). Canonicalizing
BigSMILES was still "an open problem" in 2024. A thesis proposes tree automata for it, which
cover every topology except ladders and macrocycles ([Leão 2024][bigcanon]). CurlySMILES adds
`{...}` annotations to SMILES for surfaces and devices ([Drefahl 2011][curly], abstract only).
**Lesson:** above about 100 atoms, practice moves from atoms to monomers with named attachment
points, and from one molecule to a distribution.

## IUPAC names as a language (OPSIN)

OPSIN parses systematic names with a regular grammar that guides tokenisation, then builds the
structure step by step from a parse tree ([Lowe 2011][opsin]). It reported 99.8%+ precision
and 98.7-99.2% recall on computer-generated names (abstract). Gaps remained: endo/exo,
`r`/`s` pseudo-asymmetry, α/β on arbitrary rings, much natural-product vocabulary and some
carbohydrate nomenclature ([Lowe 2012 thesis][lowethesis]). It is actively maintained (2.10.0,
November 2026). **Lesson:** names *are* a programming language, with locants as variables. They
are good for reading, not for computing.

## Older line notations: WLN and SLN

WLN (Wiswesser, 1949-1954; Smith's manual 1968) was a canonical notation designed to be
written by hand. A 2024 parser reads all 421 examples in Smith's manual. It found that many
WLN strings in PubChem and ChemSpider are OCR-damaged or wrong ([Blakey 2024][wln]).
**Lesson:** canonical-by-rule notations die when people must apply the rules by hand. They
also leave data that fails silently. SLN (Tripos) unified molecules, queries and Markush
structures in one syntax ([Ash 1997][sln], abstract only). We found no current open
implementation.

## Files: molfile/SDF, CML, CDXML, PDBx/mmCIF, BinaryCIF, CIF, QCSchema

- **Molfile/SDF (CTfile).** A connection table that lists atoms with 2D or 3D coordinates,
  then bonds by atom index ([Dalby 1992][ctfile]). It is the input that InChI and TUCAN
  consume. Stereo comes from wedges and coordinates, so the *drawing* decides the identity.
  InChI's issue #135 is a sugar whose "unclean" drawing gives a different stereo layer
  ([#135][in135]). V2000 cannot hold more than 999 atoms. InChI now switches to V3000 above
  that ([CHANGELOG][inchicl]).
- **CML** puts the same model into XML ([Murray-Rust 1999][cml]). We did not check its current
  maintenance. **CDXML** is ChemDraw's XML. Toolkits read it, and RDKit was still fixing
  atropisomer reads in 2026 ([#9330][rd9330]).
- **PDBx/mmCIF** is a dictionary-defined tabular format. From 21 July 2027 new PDB entries get
  12-character IDs and appear only in PDBx/mmCIF and PDBML. The legacy PDB format cannot
  hold them ([wwPDB][pdbid]). **MMTF** was a compact binary format with its own schema. RCSB
  stopped serving it on 2 July 2024 because it was not "metadata complete" ([RCSB][mmtfend];
  [rcsb/mmtf#49][mmtf49]). **BinaryCIF** kept MMTF's column encodings but serialises the
  standard CIF schema ([Sehnal 2020][bcif]). **Lesson:** a compact encoding survives only if it
  keeps the community's schema.
- **CIF** describes crystals by unit cell, space-group symmetry and atom sites ([Hall
  1991][cif]). It does not describe bonds. Molecules in it must be perceived from distances.
- **QCSchema** describes a calculation, not a molecule. Its molecule is `symbols` plus a flat
  `geometry` array, and the format adds driver, model, keywords and provenance ([QCSchema
  docs][qcs]). **Lesson:** keep the computational recipe separate from the structure, and
  record provenance.

## Sources

- Lin T.-S. et al. 2019, BigSMILES. [10.1021/acscentsci.9b00476][bigsmiles]
- Schneider L. et al. 2024, G-BigSMILES. [10.1039/d3dd00147d][gbig]
- Leão B. 2024, BigSMILES canonicalization (thesis). [10.47749/t/unicamp.2024.1455769][bigcanon]
- Drefahl A. 2011, CurlySMILES. [10.1186/1758-2946-3-1][curly] (abstract only)
- Zhang T. et al. 2012, HELM. [10.1021/ci3001925][helm] (title only); HELM pages at
  [Pistoia][helmspec]; [HELMNotationParser][helmparser]
- Lowe D. et al. 2011, OPSIN. [10.1021/ci100384d][opsin]; Lowe D. 2012, thesis.
  [10.17863/cam.16293][lowethesis]
- Blakey M. et al. 2024, WLN. [10.1186/s13321-024-00831-2][wln]
- Ash S. et al. 1997, SLN. [10.1021/ci960109j][sln] (abstract only)
- Dalby A. et al. 1992, CTfile. [10.1021/ci00007a012][ctfile] (title only)
- Murray-Rust P., Rzepa H. 1999, CML. [10.1021/ci990052b][cml] (title only)
- Bradley A. et al. 2017, MMTF. [10.1371/journal.pcbi.1005575][mmtf] (title only)
- Sehnal D. et al. 2020, BinaryCIF. [10.1371/journal.pcbi.1008247][bcif]
- Hall S. et al. 1991, CIF. [10.1107/S010876739101067X][cif] (title only)
- [wwPDB extended PDB IDs][pdbid]; [RCSB: switch from MMTF to BCIF][mmtfend];
  [rcsb/mmtf#49][mmtf49]; [QCSchema components][qcs]; [InChI CHANGELOG][inchicl];
  [InChI#135][in135]; [rdkit#9330][rd9330]

[bigsmiles]: https://doi.org/10.1021/acscentsci.9b00476
[gbig]: https://doi.org/10.1039/d3dd00147d
[bigcanon]: https://doi.org/10.47749/t/unicamp.2024.1455769
[curly]: https://doi.org/10.1186/1758-2946-3-1
[helm]: https://doi.org/10.1021/ci3001925
[helmspec]: https://pistoiaalliance.atlassian.net/wiki/spaces/PUB/pages/13795362/HELM%2BNotation
[helmparser]: https://github.com/PistoiaHELM/HELMNotationParser
[opsin]: https://doi.org/10.1021/ci100384d
[lowethesis]: https://doi.org/10.17863/cam.16293
[wln]: https://doi.org/10.1186/s13321-024-00831-2
[sln]: https://doi.org/10.1021/ci960109j
[ctfile]: https://doi.org/10.1021/ci00007a012
[cml]: https://doi.org/10.1021/ci990052b
[mmtf]: https://doi.org/10.1371/journal.pcbi.1005575
[bcif]: https://doi.org/10.1371/journal.pcbi.1008247
[cif]: https://doi.org/10.1107/S010876739101067X
[pdbid]: https://www.wwpdb.org/documentation/new-format-for-pdb-ids
[mmtfend]: https://www.rcsb.org/news/65a1af31c76ca3abcc925d0c
[mmtf49]: https://github.com/rcsb/mmtf/issues/49
[qcs]: https://molssi-qc-schema.readthedocs.io/en/latest/spec_components.html
[inchicl]: https://github.com/IUPAC-InChI/InChI/blob/main/INCHI-1-DOC/CHANGELOG.md
[in135]: https://github.com/IUPAC-InChI/InChI/issues/135
[rd9330]: https://github.com/rdkit/rdkit/issues/9330
