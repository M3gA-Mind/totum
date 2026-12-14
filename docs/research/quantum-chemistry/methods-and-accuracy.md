# Which method answers which question, at what cost and accuracy

Part of the [quantum chemistry review](README.md). Every figure below has a source. Two
warnings first.

- **These are statistics, not bounds.** An MAE of 1 kcal/mol over a test set says nothing
  guaranteed about the next molecule. Benchmarks also differ in what they measure:
  atomization energies, conformer energies, barrier heights and interaction energies have
  different typical sizes, so numbers from different sets cannot be compared directly.
  GMTKN55's own authors warn that WTMAD values "should not be mistaken as an indicator for a
  method's average error"; they rank methods
  ([Goerigk et al. 2017](https://doi.org/10.1039/C7CP04913G)).
- **Cost scaling is formal scaling with system size N.** Real cost depends on prefactors,
  memory, screening and hardware. The Skala authors make the same point: "the prefactors of
  that scaling can differ by orders of magnitude between methods"
  ([Luise et al. 2025](https://arxiv.org/abs/2506.14665)).

## One benchmark that spans the whole ladder

Wiggle150 scores 150 highly strained conformers of adenosine, benzylpenicillin and efavirenz
against DLPNO-CCSD(T)/CBS, and reports mean compute time per structure for every method on
the same hardware, so it is the closest thing to a single cost-accuracy chart
([Brew et al. 2025](https://doi.org/10.1021/acs.jctc.5c00015), Table 1 and SI Table S1; the
preprint is [CC BY](https://doi.org/10.26434/chemrxiv-2025-4mbsk-v3)). Strained geometries are
harder than equilibrium ones, so these errors are larger than typical.

| Method (family) | MAE, kcal/mol | RMSE, kcal/mol | Mean time per structure, s |
| --- | --- | --- | --- |
| DSD-PBEP86 (double hybrid DFT) | 0.72 | 0.90 | 2580 |
| ωB97M-V (range-separated hybrid DFT) | 0.87 | 1.18 | 1990 |
| DLPNO-MP2 (local MP2) | 0.88 | 1.13 | 15300 |
| r2SCAN-D4 (meta-GGA DFT) | 1.16 | 1.50 | 345 |
| B3LYP-D3BJ (hybrid DFT) | 1.41 | 1.84 | 1370 |
| r2SCAN-3c (composite DFT) | 1.72 | 2.19 | 57.9 |
| AIMNet2 (learned potential) | 2.39 | 3.13 | 0.0170 |
| B3LYP-D3BJ/6-31G(d) (small basis) | 3.46 | 4.01 | 105 |
| ANI-2x (learned potential) | 4.41 | 5.41 | 0.0128 |
| PBE-D3BJ (GGA DFT) | 4.91 | 5.68 | 244 |
| PM3 (semiempirical) | 9.48 | 12.2 | 1.22 |
| GFN2-xTB (tight binding) | 14.6 | 15.2 | 3.21 |
| HF-3c (minimal-basis Hartree-Fock) | 24.9 | 26.4 | 7.24 |
| MACE-MP-0 (materials-trained learned potential) | 26.6 | 28.5 | 0.272 |
| Sage 2.2.1 (classical force field) | 27.2 | 34.6 | 0.000381 |

Seven orders of magnitude in cost separate the force field from the double hybrid, and the
error falls by a factor of about forty. A learned potential trained on the right data sits at
DFT-like accuracy with force-field-like cost. A learned potential trained on the wrong data
(MACE-MP-0, trained for materials) is as bad as the force field. The authors note that newer
tight-binding methods did worse than older ones here, and quote an earlier study that common
force fields are "wholly unreliable for conformer screening".

## Methods by question

| Method | What it answers well | Formal cost | Accuracy, with source | Variational? |
| --- | --- | --- | --- | --- |
| W4 and similar composite coupled cluster | small-molecule thermochemistry, as a reference | CCSDT(Q) and beyond, very steep | RMSD 0.085 kcal/mol against Active Thermochemical Tables for 35 atomization energies ([Karton, Daon, Martin 2011](https://doi.org/10.1016/j.cplett.2011.05.007)) | no |
| CCSD(T) near the basis-set limit | reaction and atomization energies of molecules without strong multireference character | N^7 ([Friesner 2005](https://doi.org/10.1073/pnas.0408036102)) | W2.2, essentially CCSD(T)/CBS: RMSD 0.743 kcal/mol overall, 0.251 kcal/mol when systems with %TAE[(T)] ≥ 5% are left out ([Karton et al. 2011](https://doi.org/10.1016/j.cplett.2011.05.007)) | no |
| DLPNO-CCSD(T) | CCSD(T) for large molecules | near linear, as claimed ([Riplinger et al. 2013](https://doi.org/10.1063/1.4773581), title only) | used as the reference in Wiggle150; its own error against canonical CCSD(T) is not given in the sources read here | no |
| CCSD | correlated energies, excited states via EOM | N^6 ([Mardirossian, McClain, Chan 2017](https://doi.org/10.1063/1.5007779)) | not separately sourced here | no |
| MP2 | cheap correlation, dispersion | N^5 (same source) | DLPNO-MP2 MAE 0.88 kcal/mol on Wiggle150 | no |
| Hartree-Fock | orbitals, a reference for correlated methods | N^4 (same source) | misses correlation: the SCF part is only 24.0 to 53.3% of the atomization energy for the new W4-11 molecules ([Karton et al. 2011](https://doi.org/10.1016/j.cplett.2011.05.007)) | yes: an upper bound in its basis |
| Double-hybrid DFT | general main-group chemistry | N^5 (MP2 step) | WTMAD-2 2.2 to 3.1 kcal/mol on GMTKN55 ([Goerigk 2017](https://doi.org/10.1039/C7CP04913G); [Santra, Sylvetsky, Martin 2019](https://doi.org/10.1021/acs.jpca.9b03157)) | no |
| Hybrid DFT | the default for molecules | N^4 with exact exchange ([Luise et al. 2025](https://arxiv.org/abs/2506.14665)) | WTMAD-2: ωB97M-V 3.53, B3LYP-D3(BJ) 6.42 ([Najibi, Goerigk 2020](https://doi.org/10.1002/jcc.26411)) | no |
| Semilocal DFT (GGA, meta-GGA) | solids, large systems, MD | about N^3 ([OMol25 paper](https://arxiv.org/abs/2505.08762)) | WTMAD-2: PBE-D3(BJ) 10.32 ([Najibi, Goerigk 2020](https://doi.org/10.1002/jcc.26411)) | no |
| Learned functional (Skala) | main-group thermochemistry at semilocal cost | semilocal; within 30% of r2SCAN on GPU, as claimed | MAE 0.92 kcal/mol on the single-reference part of W4-17, 1.23 overall; lowest WTMAD-2 among functionals compared, per the authors ([Luise et al. 2025](https://arxiv.org/abs/2506.14665); not independently reproduced in sources read) | no |
| Tight binding (GFN2-xTB) | geometries and conformer search for large systems | about N^3 (not sourced here) | 14.6 kcal/mol MAE on strained conformers (Wiggle150) | no |
| Learned potentials | dynamics and screening at DFT accuracy | about N; see below | see below | no |
| Classical force fields | dynamics of large biomolecules | N to N log N (not sourced here) | 27.2 kcal/mol MAE on strained conformers (Wiggle150) | no |
| Full CI | exact answer in a basis; benchmarks | exponential ([Hermann, Schätzle, Noé 2020](https://doi.org/10.1038/s41557-020-0544-y)) | exact within the basis | yes |
| Neural wave functions (FermiNet, PauliNet) | strongly correlated small systems | polynomial, large prefactor | FermiNet beat CCSD(T) on N2 and hydrogen-chain dissociation, per the authors ([Pfau et al. 2020](https://doi.org/10.1103/PhysRevResearch.2.033429)) | yes (variational Monte Carlo) |

"Variational" matters for Totum. A variational method returns an energy that is an upper
bound on the exact energy of its model, whatever the error. Coupled cluster, perturbation
theory and approximate DFT have no such property: their error can have either sign. See
[error-bounds.md](error-bounds.md#the-variational-principle-and-its-limits).

## Learned potentials

Learned potentials fit energies and forces from a reference method. Their accuracy is
therefore bounded below by that reference, and their published accuracy depends heavily on
what the test set shares with training.

| Model | Year | Trained on | Independent result |
| --- | --- | --- | --- |
| ANI-1 | [2017](https://doi.org/10.1039/C6SC05720A) | DFT; later ANI-1ccx on coupled cluster ([2020](https://doi.org/10.1038/s41597-020-0473-z)) | ANI-2x 4.41 kcal/mol MAE on Wiggle150 |
| MACE-OFF23 | [2025](https://doi.org/10.1021/jacs.4c07099) | SPICE, ωB97M-D3BJ | authors report about 0.3 kcal/mol mean barrier error on biaryl torsions against coupled cluster, where the training DFT itself has 0.2 |
| AIMNet2 | [2025](https://doi.org/10.1039/d4sc08572h) | ωB97M-D3/def2-TZVPP and B97-3c references, neutral and charged | 2.39 kcal/mol MAE on Wiggle150, "particularly robust among the NNPs surveyed" ([Brew et al.](https://doi.org/10.1021/acs.jctc.5c00015)) |
| UMA (Meta FAIR) | [2025](https://arxiv.org/abs/2506.23971) | about half a billion structures, including OMol25 | best of 15 to 17 models on 9,017 reaction pathways: 96.4% of 3,713 CHNO barriers within 1 kcal/mol of DFT ([Ellis et al. 2026](https://doi.org/10.26434/chemrxiv.15012574/v1), preprint) |
| OMol25 baselines (eSEN) | [2025](https://arxiv.org/abs/2505.08762) | more than 140 million ωB97M-V/def2-TZVPD calculations, 83 elements | authors report at most 1 kcal/mol on Wiggle150, a level only ωB97M-V and two double hybrids reached |

Independent evaluations in 2026:

- On the SPICE test set (800 molecules and dimers, ωB97M-D3BJ reference), only UMA-m-1.1,
  UMA-s-1.1 and Orb-v3-omol stayed under 1 kcal/mol on every subset; all models were less
  accurate on charged molecules; and accuracy tracked model and training-set size
  ([Eastman, Pretti, Markland 2026](https://doi.org/10.1021/acs.jctc.6c00130), summary read;
  the full Table 2 is an image). The most accurate model was also among the slowest: UMA-m-1.1
  ran at 0.56 steps per second on 774 atoms, against 53 for AIMNet2 on one H100.
- On 21 noncovalent-interaction sets at or near CCSD(T)/CBS, errors were mostly under 1
  kcal/mol, but every model had large errors on the supramolecular S12L and L7 sets
  (MAE 9 to 33 kcal/mol on S12L). The authors found training-test overlap that "inflates
  apparent accuracy for all models, most strongly for those trained on the OMol25 data", and
  that the training functional sets "distinct and irreducible error floors"
  ([Nayal, Cho, Isayev 2026](https://cloudflare.iopscience.iop.org/article/10.1088/2632-2153/aea39f)).
- On reaction pathways, most models underestimated the hardest barriers by 6.5 to 85.2%, and
  force errors nearly doubled at transition states for the best model
  ([Ellis et al. 2026](https://doi.org/10.26434/chemrxiv.15012574/v1), preprint). Only neutral
  singlets were tested.

What this means for a language: a learned potential is a function with a domain (elements,
charges, spins, kinds of geometry) and an error floor (its training method). Outside the
domain it gives a confident wrong number. None of the models reviewed reports when an input
is outside its domain.

## Sources

- Brew et al. Wiggle150. J. Chem. Theory Comput. 21, 3922 (2025).
  [10.1021/acs.jctc.5c00015](https://doi.org/10.1021/acs.jctc.5c00015); preprint and SI data
  [10.26434/chemrxiv-2025-4mbsk-v3](https://doi.org/10.26434/chemrxiv-2025-4mbsk-v3)
- Goerigk et al. GMTKN55. Phys. Chem. Chem. Phys. 19, 32184 (2017).
  [10.1039/C7CP04913G](https://doi.org/10.1039/C7CP04913G)
- Najibi, Goerigk. DFT-D4 counterparts. J. Comput. Chem. (2020).
  [10.1002/jcc.26411](https://doi.org/10.1002/jcc.26411)
- Santra, Sylvetsky, Martin. Minimally empirical double hybrids. J. Phys. Chem. A 123, 5129
  (2019). [10.1021/acs.jpca.9b03157](https://doi.org/10.1021/acs.jpca.9b03157)
- Karton, Daon, Martin. W4-11. Chem. Phys. Lett. (2011).
  [10.1016/j.cplett.2011.05.007](https://doi.org/10.1016/j.cplett.2011.05.007)
- Friesner. Ab initio quantum chemistry. PNAS 102, 6648 (2005).
  [10.1073/pnas.0408036102](https://doi.org/10.1073/pnas.0408036102)
- Mardirossian, McClain, Chan. Lowering of the complexity of quantum chemistry methods. J.
  Chem. Phys. (2017). [10.1063/1.5007779](https://doi.org/10.1063/1.5007779)
- Riplinger et al. Near linear scaling PNO local coupled cluster. J. Chem. Phys. (2013).
  [10.1063/1.4773581](https://doi.org/10.1063/1.4773581) (title only)
- Luise et al. Accurate and scalable exchange-correlation with deep learning (Skala).
  [arXiv:2506.14665](https://arxiv.org/abs/2506.14665)
- Pfau et al. FermiNet. Phys. Rev. Research 2, 033429 (2020).
  [10.1103/PhysRevResearch.2.033429](https://doi.org/10.1103/PhysRevResearch.2.033429)
  (abstract); Hermann, Schätzle, Noé. PauliNet. Nat. Chem. (2020).
  [10.1038/s41557-020-0544-y](https://doi.org/10.1038/s41557-020-0544-y) (abstract)
- Smith et al. ANI-1. Chem. Sci. (2017). [10.1039/C6SC05720A](https://doi.org/10.1039/C6SC05720A)
  (title only); ANI-1ccx data. Sci. Data (2020).
  [10.1038/s41597-020-0473-z](https://doi.org/10.1038/s41597-020-0473-z) (title only)
- Kovács et al. MACE-OFF. J. Am. Chem. Soc. (2025).
  [10.1021/jacs.4c07099](https://doi.org/10.1021/jacs.4c07099); open copy
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC12123624/>
- Anstine, Zubatyuk, Isayev. AIMNet2. Chem. Sci. (2025).
  [10.1039/d4sc08572h](https://doi.org/10.1039/d4sc08572h) (excerpt)
- Wood et al. UMA. [arXiv:2506.23971](https://arxiv.org/abs/2506.23971) (abstract); Levine et
  al. OMol25. [arXiv:2505.08762](https://arxiv.org/abs/2505.08762)
- Eastman, Pretti, Markland. Accuracy and efficiency benchmarks of pretrained MLIPs. J. Chem.
  Theory Comput. 22, 6108 (2026). [10.1021/acs.jctc.6c00130](https://doi.org/10.1021/acs.jctc.6c00130);
  [arXiv:2601.16331](https://arxiv.org/abs/2601.16331)
- Nayal, Cho, Isayev. Critical benchmarking of MLIPs for noncovalent interactions. Mach.
  Learn.: Sci. Technol. (2026).
  <https://cloudflare.iopscience.iop.org/article/10.1088/2632-2153/aea39f>
- Ellis et al. Accuracy and limits of pretrained interatomic potentials across molecular
  reaction pathways. ChemRxiv (2026).
  [10.26434/chemrxiv.15012574/v1](https://doi.org/10.26434/chemrxiv.15012574/v1) (abstract
  and excerpts)
