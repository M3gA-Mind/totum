# Quantum chemistry on quantum computers

A companion to the [quantum computing review](README.md). Computing molecular energies is
the application most often promised for quantum computers. This page records what the
software looks like, how the cost estimates for two benchmark molecules have changed up to
December 2026, what experiments have actually done, and the honest limits.

## The software stack

The pipeline is the same in every toolkit: a classical program computes molecular orbitals
and integrals; the Hamiltonian is written in second quantization as a sum of fermion terms;
a mapping such as Jordan-Wigner turns fermion operators into Pauli strings on qubits; an
algorithm (variational, phase estimation, or sampling-based) runs on hardware or a
simulator.

- **OpenFermion** (Google, 2017): "an open-source software library written largely in Python
  under an Apache 2.0 license, aimed at enabling the simulation of fermionic and bosonic
  models and quantum chemistry problems on quantum hardware"
  ([McClean et al. 2020](https://doi.org/10.1088/2058-9565/ab8ebc)). Operators are written
  with labels such as `FermionOperator('3^ 1', -1.7)`
  ([tutorial](https://github.com/quantumlib/OpenFermion/blob/master/docs/tutorials/intro_to_openfermion.ipynb)).
- **Qiskit Nature** (IBM, now in `qiskit-community`): its 0.8 release came on 2026-06-01,
  after 0.7.2 in February 2024 ([releases](https://github.com/qiskit-community/qiskit-nature/releases)).
- **PennyLane** (Xanadu): differentiable programs, compiled through Catalyst
  ([Ittah et al. 2024](https://doi.org/10.21105/joss.06720)).
- **Qualtran** (Google): fault-tolerant algorithms with resource counting; Baiardi and Reiher
  used it for their reference estimates
  ([Baiardi and Reiher 2026](https://arxiv.org/abs/2603.22778)).
- **LIQUi|>** (Microsoft, 2014) already imported orbital integrals from classical chemistry
  codes ([Wecker and Svore 2014](https://arxiv.org/abs/1402.4467)).
- **HamLib** (2024): a dataset of qubit Hamiltonians from 2 to 1000 qubits, including
  molecular electronic and vibrational structure, for benchmarking and reproducibility
  ([Sawaya et al. 2024](https://doi.org/10.22331/q-2024-12-11-1559)).

What a language for nature can learn here is narrow but real: the Hamiltonian is data, a
sum of labelled terms with coefficients, and the mapping to qubits is a checkable function.
Everything is floating point, and no tool records the provenance or accuracy of a
coefficient.

## FeMoco and P450: how the estimates changed

FeMoco is the iron-molybdenum cofactor of nitrogenase, the enzyme that fixes nitrogen;
cytochrome P450 enzymes metabolize most drugs. Both became benchmarks because their
electronic structure is strongly correlated. The task estimated is the ground-state energy
of an active-space model to chemical accuracy (1.6 mHa), by quantum phase estimation on a
fault-tolerant machine. Costs are counted in Toffoli gates (the expensive operation under
the surface code) and logical qubits, then converted to physical qubits and time under
stated hardware assumptions.

### Two FeMoco models, not one

Reiher et al. proposed a 54-orbital active space in 2016
([Reiher et al. 2017](https://doi.org/10.1073/pnas.1619152114)). Li et al. then reported that
it "is not representative of the electronic structure of the FeMo cofactor ground-state"
and proposed a 76-orbital model with the open-shell character it lacked; they added that
quantum resource estimates "will not be much affected", but classical-difficulty
conclusions should not be drawn from the smaller model
([Li et al. 2019](https://doi.org/10.1063/1.5063376)). The literature since reports both,
as FeMoco-54 and FeMoco-76.

### Logical resources

From Table 1 of [Low et al. 2025](https://doi.org/10.1103/pb2g-j9cw)
([arXiv:2502.15882](https://arxiv.org/abs/2502.15882)), which collects the best prior
estimate for each method:

| Year | Method | FeMoco-54 logical qubits | FeMoco-54 Toffolis | FeMoco-76 logical qubits | FeMoco-76 Toffolis |
| --- | --- | --- | --- | --- | --- |
| 2017 | Trotterization (Reiher et al.) | 111 | 5.0 x 10^13 | - | - |
| 2019 | single factorization, qubitized | 3,320 | 9.5 x 10^10 | 3,628 | 1.2 x 10^11 |
| 2020 | double factorization | 3,600 | 2.3 x 10^10 | 6,404 | 5.3 x 10^10 |
| 2020 | tensor hypercontraction (THC) | 2,142 | 5.3 x 10^9 | 2,196 | 3.2 x 10^10 |
| 2024 | symmetry-compressed DF | 1,994 | 2.6 x 10^9 | - | - |
| 2025 | BLISS-THC | - | - | 1,512 | 4.3 x 10^9 |
| 2025 | spectrum amplification + DF/THC hybrid | 1,137 | 3.41 x 10^8 | 1,459 | 9.99 x 10^8 |

Sources for the rows: [Reiher et al. 2017](https://doi.org/10.1073/pnas.1619152114);
[Lee et al. 2021](https://doi.org/10.1103/PRXQuantum.2.030305) (THC, and its reanalysis of
earlier methods); [Rocca et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11403611/)
(SCDF); [arXiv:2501.06165](https://arxiv.org/abs/2501.06165) (BLISS-THC); Low et al. 2025.
Over eight years the Toffoli count for FeMoco-54 fell by a factor of about 150,000. The
largest steps came from better ways to write the Hamiltonian (factorizations that shrink
its 1-norm λ, since the number of block-encoding calls grows with λ), not from hardware.

For P450 (the Cpd I model, 58 orbitals), Goings et al. estimated about 4.6 million physical
qubits and 73 hours at 0.1% physical error, or about 500,000 qubits and 25 hours at 0.001%,
and say these "should be viewed as upper bounds"
([Goings et al. 2022](https://doi.org/10.1073/pnas.2203533119)). Low et al. 2025 report
1,150 logical qubits and 4.91 x 10^8 Toffolis for the same benchmark.

### Physical resources

Physical estimates depend on the error-correcting code, the physical error rate, cycle
time and layout. The headline numbers have moved fastest here.

| Year | Estimate | Assumptions | Source |
| --- | --- | --- | --- |
| 2021 | FeMoco-54: about 4 million physical qubits, under 4 days | surface code, 0.1% error, 1 µs cycle | [Lee et al. 2021](https://doi.org/10.1103/PRXQuantum.2.030305) |
| 2022 | P450: about 4.6 million qubits, 73 hours | same | [Goings et al. 2022](https://doi.org/10.1073/pnas.2203533119) |
| 2025 | FeMoco-54: 3.2 million qubits, 2.7 hours; FeMoco-76: 4.5 million, 8.6 hours | surface code, 0.1%, four CCZ factories | [Low et al. 2025](https://doi.org/10.1103/pb2g-j9cw) |
| 2026 | FeMoco-54: 89,000 qubits in under a month, or 2 million in 48 minutes; FeMoco-76: 167,000 in under a month | "yoked" dense surface code on a hex grid, 0.1%, 1 µs cycle, 10 µs reaction | [Low et al. 2026](https://arxiv.org/abs/2605.30455) |
| 2026 | FeMoco-54: 6,808 cat qubits, 23.6 hours (v2; v1 said 7,164) | cat qubits with phase-flip error 5 x 10^-4 and negligible bit-flip error | [Kroell et al. 2026](https://arxiv.org/abs/2610.37840) |
| 2026 | 20 to 50 orbital models of iron-sulfur clusters, P450 and CO2 catalysts: about 10^5 physical qubits, days to weeks | early fault tolerance, single-ancilla Trotter QPE, STAR architecture | [Baiardi and Reiher 2026](https://arxiv.org/abs/2603.22778) |

Read these with care:

- **They are estimates, by groups that build or sell the hardware or algorithms.** None has
  been run. The 2026 surface-code result is a preprint (read: abstract and introduction).
- **The cat-qubit figure assumes bit flips are negligible.** The authors' own extrapolation,
  with a realistic bit-flip rate of 10^-11 and an extra layer of "elevator codes", rises to
  roughly 12,700 to 19,800 cat qubits depending on architecture. Cat qubits at this scale do
  not exist.
- **Different papers solve different problems.** Baiardi and Reiher target smaller active
  spaces (20 to 50 orbitals) with partial fault tolerance; Low et al. target FeMoco-54 and
  76 with full error correction. Their numbers are not comparable.
- **The runtime is per phase-estimation run.** It assumes a good enough initial state.

## The state-preparation caveat

Phase estimation returns the ground-state energy with probability equal to the overlap
squared between the prepared state and the true ground state. Lee et al. found that the
best single Slater determinant's weight in the ground state is "already very small in
FeMo-co (~10^-7)", and that weights decay exponentially with the number of metal centres.
Better states help, but they argue that a classical method able to prepare states with
good overlap may also be able to compute the energy, and conclude that "evidence for such
an exponential advantage across chemical space has yet to be found", while polynomial
speedups remain possible
([Lee et al. 2023](https://doi.org/10.1038/s41467-023-37587-6)). Resource tables rarely
include this cost.

A 2025 cost model reaches a mixed verdict: classical methods
"will likely remain superior" in many cases for at least the next couple of decades, but
phase estimation could overtake full configuration interaction and high-order coupled
cluster for tens to hundreds of atoms within about a decade, and moderately accurate
methods in ten to fifteen years if hardware progress is favourable
([Gundlach et al. 2025](https://arxiv.org/abs/2508.20972); abstract only).

## What experiments have done

- **Error-corrected phase estimation, H2.** Quantinuum's H2-2 trapped-ion machine ran phase
  estimation on qubits encoded in the [[7,1,3]] color code, with mid-circuit error
  correction, for the hydrogen molecule. The published version reports an error of
  0.018(10) hartree against the exact answer in the basis, larger than chemical accuracy
  ([PRX Quantum, 2026-03-03](https://journals.aps.org/prxquantum/abstract/10.1103/m7j3-5sk6)).
  A later arXiv version, dated 2026-09-16, reports 0.001(13) hartree, "within the
  statistical uncertainty", with an uncertainty still about eight times chemical accuracy
  ([arXiv:2505.09133v3](https://arxiv.org/abs/2505.09133v3)). The circuits used 22 qubits
  and a code that corrects one error. This is the first end-to-end error-corrected chemistry
  pipeline by the authors' account, and the molecule has two electrons.
- **Sample-based quantum diagonalization, iron-sulfur clusters.** IBM researchers and collaborators used a Heron
  processor with up to 77 qubits and 10,570 gates, plus up to 6,400 nodes of the Fugaku
  supercomputer, for N2, [2Fe-2S] and [4Fe-4S] clusters. The quantum device samples
  configurations; the classical computer diagonalizes in their span. For [4Fe-4S] the
  authors write that "the quantum solutions produced are worse than other classical
  methods", though better than random sampling
  ([Robledo-Moreno et al. 2025](https://doi.org/10.1126/sciadv.adu9991)).
- **Benchmarking SQD across a thermochemistry set.** On 745 reactions from the W4-11 set,
  raw SQD energies were worse than CISD, with outliers up to 0.3 hartree; after
  extrapolation they reached CCSD-level accuracy on average, with outliers to 0.05 hartree
  ([Raisuddin et al. 2025](https://doi.org/10.48550/arxiv.2512.01012); abstract and summary).
- **Variational methods.** A 2025 study of ADAPT-VQE for benzene on IBM hardware concluded
  that "the noise levels in today's devices prevent meaningful evaluations of molecular
  Hamiltonians with sufficient accuracy to produce reliable quantum chemical insights"
  ([Carreras et al. 2025](https://doi.org/10.1039/d5cp03907j); abstract only).

As of December 2026, no quantum computation found in this review has produced a chemical
energy that classical methods could not already obtain, more accurately, for the same
system.

## Honest limits

- **The benchmark is a model, not the molecule.** Active spaces of 54 or 76 orbitals are
  choices; Li et al. showed the first FeMoco choice missed the physics. A quantum answer is
  only as good as the active-space Hamiltonian it solves.
- **Classical methods move too.** DMRG, selected CI and coupled cluster improve, and the
  P450 study defines the "classical-quantum advantage boundary" by running them
  ([Goings et al. 2022](https://doi.org/10.1073/pnas.2203533119)).
- **Energies are not mechanisms.** A ground-state energy at one geometry is one number. A
  reaction mechanism needs many geometries, excited states and dynamics, each multiplying
  the cost.
- **Estimates hide state preparation and assume hardware that does not exist.** Both are
  stated above.

## What this means for Totum

- **A resource estimate is a claim with a source and assumptions.** If the library cites
  one, it should carry the citation and the assumptions (error rate, code, cycle time) the
  way `measured` carries a source, and never present it as a result.
- **The Hamiltonian is the shared object.** A Totum Hamiltonian written once, with exact
  or bounded coefficients in energy units, could be checked classically on small cases and
  exported as Pauli strings to any of these toolkits. That is more durable than targeting
  one vendor's chemistry package.
- **Small exact cases are within reach today.** H2 in a minimal basis maps to four qubits
  (16 amplitudes) under Jordan-Wigner (a standard textbook case, not checked against a
  source here). An exact or bounded diagonalisation of such a Hamiltonian, checked against
  a published energy, is the kind of theorem the library already proves for hydrogen.
- **Do not plan around quantum hardware.** Nothing in the experimental record supports
  relying on it for chemistry yet; the classical path is where Totum's checks run.

## Sources

- McClean et al., OpenFermion, QST 5, 034014, 2020. https://doi.org/10.1088/2058-9565/ab8ebc
- Sawaya et al., HamLib, Quantum 8, 1559, 2024. https://doi.org/10.22331/q-2024-12-11-1559
- Reiher et al., Elucidating reaction mechanisms on quantum computers, PNAS 114, 7555, 2017.
  https://doi.org/10.1073/pnas.1619152114 (abstract only)
- Li et al., The electronic complexity of the ground-state of the FeMo cofactor, J. Chem.
  Phys., 2019. https://doi.org/10.1063/1.5063376 (abstract only)
- Lee et al., Even more efficient quantum computations of chemistry through tensor
  hypercontraction, PRX Quantum 2, 030305, 2021. https://doi.org/10.1103/PRXQuantum.2.030305
- Goings et al., Reliably assessing the electronic structure of cytochrome P450, PNAS, 2022.
  https://doi.org/10.1073/pnas.2203533119
- Rocca et al., Symmetry-compressed double factorization, JCTC 20(11), 2024.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11403611/ (tables only)
- Faster quantum chemistry simulations ... BLISS-THC and active volume compilation, 2025.
  https://arxiv.org/abs/2501.06165 (tables only)
- Low et al., Fast quantum simulation of electronic structure by spectrum amplification,
  Phys. Rev. X 15, 041016, 2025. https://doi.org/10.1103/pb2g-j9cw ;
  https://arxiv.org/abs/2502.15882
- Low et al., A denser planar surface code, 2026. https://arxiv.org/abs/2605.30455
  (abstract and introduction)
- Kroell et al., Ground-state energy estimation compiled on cat qubits, 2026.
  https://arxiv.org/abs/2610.37840 (abstract and Table I, v1 and v2)
- Baiardi and Reiher, Enabling chemically accurate quantum phase estimation in the early
  fault-tolerant regime, 2026. https://arxiv.org/abs/2603.22778 (abstract and Table 3)
- Lee et al., Evaluating the evidence for exponential quantum advantage in ground-state
  quantum chemistry, Nat. Commun. 14, 2023. https://doi.org/10.1038/s41467-023-37587-6
- Gundlach et al., Quantum advantage in computational chemistry?, 2025.
  https://arxiv.org/abs/2508.20972 (abstract only)
- Quantum error-corrected computation of molecular energies, PRX Quantum, 2026.
  https://journals.aps.org/prxquantum/abstract/10.1103/m7j3-5sk6 (abstract) ;
  https://arxiv.org/abs/2505.09133v3 (abstract and conclusions)
- Robledo-Moreno et al., Chemistry beyond the scale of exact diagonalization on a
  quantum-centric supercomputer, Sci. Adv. 11, eadu9991, 2025.
  https://doi.org/10.1126/sciadv.adu9991
- Raisuddin et al., From promise to practice: benchmarking quantum chemistry on quantum
  hardware, 2025. https://doi.org/10.48550/arxiv.2512.01012 (abstract and summary)
- Carreras, Orús and Casanova, Limitations of quantum hardware for molecular energy
  estimation using VQE, PCCP, 2025. https://doi.org/10.1039/d5cp03907j (abstract only)
- Alexeev et al., Quantum chemistry using 25-100 logical qubits, JCTC, 2025.
  https://doi.org/10.1021/acs.jctc.5c01038 (abstract only; not cited above)
- Ittah et al., Catalyst, JOSS, 2024. https://doi.org/10.21105/joss.06720
- Wecker and Svore, LIQUi|>, 2014. https://arxiv.org/abs/1402.4467
