# Catalogue: programs that calculate

Part of [the competitor analysis](README.md). This page lists programs that work out an answer:
electrons, moving atoms, quantum computers, rates, fields, units, and proofs. Totum does not compete
with them on speed. It can learn from how they check themselves, which [calculators](calculators.md)
describes. [The other page](catalogue.md) lists programs that search.

Read on 2026-12-10. Stars, dates, and most licences come from GitHub itself. Where GitHub could not
name a licence, we read the file. "None found" means that we found no licence, so do not copy from it.
A dash means that the program is not on GitHub; its licence is then as commonly stated, and we did not
check it. The descriptions are ours. Stars show how well known a program is, and not how good it is.

## Electrons in molecules and solids

Read closely in [calculators](calculators.md). For methods and accuracy, see [quantum chemistry](../quantum-chemistry/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [pyscf](https://github.com/pyscf/pyscf) | quantum chemistry written in Python | Python | Apache-2.0 | 1,743 | 2026-12 |
| [gpu4pyscf](https://github.com/pyscf/gpu4pyscf) | the same on graphics cards | Python, CUDA | Apache-2.0 | 376 | 2026-12 |
| [pyscfad](https://github.com/fishjojo/pyscfad) | the same, with exact slopes | Python | Apache-2.0 | 119 | 2026-11 |
| [psi4](https://github.com/psi4/psi4) | quantum chemistry, driven from Python | C++ | LGPL-3.0 | 1,244 | 2026-12 |
| [psi4numpy](https://github.com/psi4/psi4numpy) | each method as a short, readable script | Python | BSD-3-Clause | 408 | 2024-01 |
| [nwchem](https://github.com/nwchemgit/nwchem) | quantum chemistry for supercomputers | Fortran | ECL-2.0 | 632 | 2026-10 |
| [NWChemEx](https://github.com/NWChemEx/NWChemEx) | its successor, made of modules | Python | Apache-2.0 | 17 | 2026-12 |
| [Chemist](https://github.com/NWChemEx/Chemist) | names the things of chemistry for it | C++ | Apache-2.0 | 6 | 2026-12 |
| [SimDE](https://github.com/NWChemEx/SimDE) | tools to write modules for it | C++ | Apache-2.0 | 0 | 2026-12 |
| [TAMM](https://github.com/NWChemEx/TAMM) | tables with many indices, across machines | C++ | Apache-2.0 | 18 | 2026-11 |
| [mpqc](https://github.com/ValeevGroup/mpqc) | quantum chemistry, in parallel | C++ | none found | 83 | 2018-09 |
| [tiledarray](https://github.com/ValeevGroup/tiledarray) | large tables in blocks | C++ | GPL-3.0 | 330 | 2026-11 |
| [SeQuant](https://github.com/ValeevGroup/SeQuant) | derives many-electron equations by algebra | C++ | LGPL-3.0 | 42 | 2026-12 |
| [pdaggerq](https://github.com/edeprince3/pdaggerq) | the same, from Python | Python | Apache-2.0 | 67 | 2026-11 |
| [wickd](https://github.com/fevangelista/wickd) | the same, for harder starting states | C++ | MIT | 14 | 2026-09 |
| [Fermi.jl](https://github.com/FermiQC/Fermi.jl) | quantum chemistry in Julia | Julia | MIT | 168 | 2026-07 |
| [OpenMolcas](https://github.com/Molcas/OpenMolcas) | excited states and broken bonds | Fortran | LGPL-2.1 | 88 | 2026-12 |
| [cp2k](https://github.com/cp2k/cp2k) | solids and liquids | Fortran | GPL-2.0 | 1,255 | 2026-12 |
| [q-e](https://github.com/QEF/q-e) | Quantum ESPRESSO, for crystals | Fortran | GPL-2.0 | 711 | 2026-07 |
| [abinit](https://github.com/abinit/abinit) | crystals, with light and vibrations | Fortran | GPL | 272 | 2026-08 |
| [DFTK.jl](https://github.com/JuliaMolSim/DFTK.jl) | crystals, with bounds on some errors | Julia | MIT | 553 | 2026-11 |
| [hande](https://github.com/hande-qmc/hande) | electrons sampled by dice | Fortran | LGPL-2.1 | 81 | 2025-10 |
| [qmcpack](https://github.com/QMCPACK/qmcpack) | the same, for solids | C++ | NCSA | 413 | 2026-12 |
| [ferminet](https://github.com/google-deepmind/ferminet) | a network as the state of the electrons | Python | Apache-2.0 | 862 | 2026-10 |
| [block2-preview](https://github.com/block-hczhai/block2-preview) | strongly tied electrons, as chains of tables | C++ | GPL-3.0 | 135 | 2026-12 |
| [triqs](https://github.com/TRIQS/triqs) | electrons in solids that push each other hard | C++ | GPL-3.0 | 187 | 2026-08 |
| [xtb](https://github.com/grimme-lab/xtb) | fast and rough, for large molecules | Fortran | LGPL-3.0 | 894 | 2026-12 |
| [tblite](https://github.com/tblite/tblite) | a library for the same | Fortran | LGPL-3.0 | 232 | 2026-11 |
| [dftbplus](https://github.com/dftbplus/dftbplus) | the same idea, for solids too | Fortran | LGPL | 446 | 2026-12 |
| [mopac](https://github.com/openmopac/mopac) | the classic of fast and rough methods | Fortran | Apache-2.0 | 186 | 2026-12 |
| [dqc](https://github.com/diffqc/dqc) | density functionals with exact slopes | Python | Apache-2.0 | 126 | 2022-03 |
| [horton](https://github.com/theochem/horton) | a teaching and research toolbox | Python | GPL-3.0 | 110 | 2025-02 |
| [libcint](https://github.com/sunqm/libcint) | integrals over Gaussians | C | Apache-2.0 | 252 | 2026-11 |
| [libint](https://github.com/evaleev/libint) | integrals over Gaussians, written by a compiler | C++ | GPL and LGPL | 269 | 2026-11 |
| [basis_set_exchange](https://github.com/MolSSI-BSE/basis_set_exchange) | the sets of orbitals that all of them use | Python | BSD-3-Clause | 206 | 2026-08 |
| [QCEngine](https://github.com/MolSSI/QCEngine) | one way to call many of these programs | Python | BSD-3-Clause | 213 | 2026-10 |
| [QCElemental](https://github.com/MolSSI/QCElemental) | molecules and constants for it | Python | BSD-3-Clause | 204 | 2026-10 |
| [cclib](https://github.com/cclib/cclib) | reads the output of these programs | Python | BSD-3-Clause | 435 | 2026-12 |
| [kwant](https://github.com/kwant-project/kwant) | electrons that flow through tiny devices | Python | BSD-style | 113 | 2026-10 |
| [ASE](https://gitlab.com/ase/ase) | one way to hold atoms and call other programs | Python | GPL-2.0 | - | - |
| [GPAW](https://gitlab.com/gpaw/gpaw) | solids and surfaces on grids | Python | GPL-3.0 | - | - |
| [Libxc](https://gitlab.com/libxc/libxc) | every density functional, from formulas | C | MPL-2.0 | - | - |
| [Dalton](https://gitlab.com/dalton/dalton) | how molecules answer to fields | Fortran | LGPL-2.1 | - | - |
| [SIESTA](https://siesta-project.org/siesta/) | large solids | Fortran | GPL-3.0 | - | - |
| [Elk](https://elk.sourceforge.io) | crystals, with all electrons | Fortran | GPL | - | - |
| [Gaussian](https://gaussian.com) | the best known program of the field | Fortran | closed | - | - |
| [ORCA](https://www.faccts.de/orca/) | wide range, free for universities | C++ | closed | - | - |
| [Q-Chem](https://www.q-chem.com) | wide range | C++ | closed | - | - |
| [Molpro](https://www.molpro.net) | very accurate, for small molecules | Fortran | closed | - | - |
| [CFOUR](https://cfour.uni-mainz.de/cfour/) | very accurate, with vibrations | Fortran | own terms | - | - |
| [MRCC](https://www.mrcc.hu) | coupled clusters of any order | Fortran | own terms | - | - |
| [TURBOMOLE](https://www.turbomole.org) | fast, for large molecules | Fortran | closed | - | - |
| [AMS (ADF)](https://www.scm.com) | heavy elements | Fortran | closed | - | - |
| [Spartan](https://wavefun.com) | for teaching | - | closed | - | - |
| [VASP](https://www.vasp.at) | the usual choice for solids | Fortran | closed | - | - |
| [CASTEP](https://www.castep.org) | solids | Fortran | closed | - | - |
| [WIEN2k](http://www.wien2k.at) | crystals, with all electrons | Fortran | closed | - | - |

## Atoms in motion

See also [other systems](../quantum-chemistry/other-systems.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [openmm](https://github.com/openmm/openmm) | writes forces as formulas and compiles them | C++ | MIT and LGPL | 2,064 | 2026-12 |
| [lammps](https://github.com/lammps/lammps) | atoms, grains, and nearly anything between | C++ | GPL-2.0 | 3,165 | 2026-12 |
| [gromacs](https://github.com/gromacs/gromacs) | proteins and water, very fast | C++ | LGPL-2.1 | 985 | 2026-12 |
| [plumed2](https://github.com/plumed/plumed2) | measures and steers a simulation | C++ | LGPL-3.0 | 537 | 2026-12 |
| [hoomd-blue](https://github.com/glotzerlab/hoomd-blue) | soft matter on graphics cards | C++ | BSD-3-Clause | 463 | 2026-12 |
| [espresso](https://github.com/espressomd/espresso) | grains with charges in a liquid | C++ | GPL-3.0 | 274 | 2026-12 |
| [jax-md](https://github.com/jax-md/jax-md) | simulations that can be differentiated | Python | Apache-2.0 | 1,478 | 2026-10 |
| [torchmd](https://github.com/torchmd/torchmd) | the same, with PyTorch | Python | MIT | 725 | 2026-04 |
| [Molly.jl](https://github.com/JuliaMolSim/Molly.jl) | the same, in Julia | Julia | MIT | 504 | 2026-12 |
| [openff-toolkit](https://github.com/openforcefield/openff-toolkit) | forces chosen by patterns in a molecule | Python | MIT | 422 | 2026-12 |
| [physical_validation](https://github.com/shirtsgroup/physical_validation) | checks whether a simulation obeys physics | Python | MIT | 66 | 2024-07 |
| [i-pi](https://github.com/i-pi/i-pi) | nuclei as quantum particles | Python | GPL and MIT | 322 | 2026-11 |
| [QUIP](https://github.com/libAtoms/QUIP) | forces for many kinds of materials | Fortran | none found | 406 | 2026-05 |
| [mdanalysis](https://github.com/MDAnalysis/mdanalysis) | reads and analyzes simulations | Python | GPL and LGPL | 1,690 | 2026-12 |
| [mdtraj](https://github.com/mdtraj/mdtraj) | the same | Python | LGPL-2.1 | 748 | 2026-11 |
| [Amber](https://ambermd.org) | proteins and DNA | Fortran | partly free | - | - |
| [CHARMM](https://www.charmm.org) | proteins | Fortran | own terms | - | - |
| [Schrödinger](https://www.schrodinger.com) | drug design | - | closed | - | - |

## Quantum states and quantum computers

Read closely in [calculators](calculators.md). For languages, see [quantum computing](../quantum-computing/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [qutip](https://github.com/qutip/qutip) | states that change and lose coherence | Python | BSD-3-Clause | 2,116 | 2026-12 |
| [QuantumOptics.jl](https://github.com/qojulia/QuantumOptics.jl) | the same, in Julia | Julia | MIT | 628 | 2026-11 |
| [Stim](https://github.com/quantumlib/Stim) | very large circuits of simple gates, for error correction | C++ | Apache-2.0 | 865 | 2026-10 |
| [Cirq](https://github.com/quantumlib/Cirq) | circuits for Google's machines | Python | Apache-2.0 | 5,115 | 2026-12 |
| [qiskit](https://github.com/Qiskit/qiskit) | circuits for IBM's machines | Python | Apache-2.0 | 8,042 | 2026-12 |
| [pennylane](https://github.com/PennyLaneAI/pennylane) | circuits with slopes, to learn from | Python | Apache-2.0 | 3,555 | 2026-12 |
| [catalyst](https://github.com/PennyLaneAI/catalyst) | a compiler for it | Python | Apache-2.0 | 248 | 2026-12 |
| [OpenFermion](https://github.com/quantumlib/OpenFermion) | electrons as problems for a quantum computer | Python | Apache-2.0 | 1,754 | 2026-10 |
| [ReCirq](https://github.com/quantumlib/ReCirq) | experiments that were run with Cirq | Python | Apache-2.0 | 309 | 2026-12 |
| [tequila](https://github.com/tequilahub/tequila) | states goals and lets the machine optimize | Python | MIT | 443 | 2026-10 |
| [qdk](https://github.com/microsoft/qdk) | the language Q# and its tools | Rust | MIT | 1,055 | 2026-12 |
| [silq](https://github.com/silq-lang/silq) | a language that cleans up after itself | D | BSL-1.0 | 660 | 2026-12 |
| [openqasm](https://github.com/openqasm/openqasm) | the common text format for circuits | Python | Apache-2.0 | 1,535 | 2026-12 |
| [cuda-quantum](https://github.com/NVIDIA/cuda-quantum) | circuits on graphics cards | C++ | Apache-2.0 | 1,219 | 2026-12 |
| [amazon-braket-sdk-python](https://github.com/amazon-braket/amazon-braket-sdk-python) | many machines through one cloud | Python | Apache-2.0 | 374 | 2026-11 |
| [pyquil](https://github.com/rigetti/pyquil) | circuits for Rigetti's machines | Python | Apache-2.0 | 1,498 | 2026-10 |
| [qibo](https://github.com/qiboteam/qibo) | from simulation down to the control of qubits | Python | Apache-2.0 | 370 | 2026-12 |
| [ProjectQ](https://github.com/ProjectQ-Framework/ProjectQ) | an early framework, now quiet | Python | Apache-2.0 | 975 | 2024-04 |
| [Yao.jl](https://github.com/QuantumBFS/Yao.jl) | circuits in Julia | Julia | Apache-2.0 | 1,051 | 2026-11 |
| [QuEST](https://github.com/QuEST-Kit/QuEST) | simulates circuits on supercomputers | C++ | MIT | 501 | 2026-09 |
| [qulacs](https://github.com/qulacs/qulacs) | simulates them fast | C++ | MIT | 537 | 2026-12 |
| [qpp](https://github.com/softwareQinc/qpp) | the same, in C++ | C++ | MIT | 681 | 2026-12 |
| [staq](https://github.com/softwareQinc/staq) | translates and shortens circuits | C++ | MIT | 188 | 2026-01 |
| [core](https://github.com/munich-quantum-toolkit/core) | circuits as compact diagrams | C++ | MIT | 139 | 2026-12 |
| [tensorcircuit](https://github.com/tencent-quantum-lab/tensorcircuit) | circuits as networks of tables | Python | Apache-2.0 | 362 | 2025-10 |
| [pyzx](https://github.com/zxcalc/pyzx) | shortens circuits by rewriting diagrams | Python | Apache-2.0 | 561 | 2026-12 |
| [quizx](https://github.com/zxcalc/quizx) | the same, in Rust, with exact numbers | Rust | Apache-2.0 | 96 | 2026-11 |
| [QWIRE](https://github.com/inQWIRE/QWIRE) | circuits proved correct in Coq | Coq | MIT | 113 | 2025-05 |
| [mitiq](https://github.com/unitaryfoundation/mitiq) | takes noise out of results | Python | GPL-3.0 | 450 | 2026-12 |
| [pyGSTi](https://github.com/sandialabs/pyGSTi) | finds out what a gate really does | Python | Apache-2.0 | 192 | 2026-07 |
| [strawberryfields](https://github.com/XanaduAI/strawberryfields) | circuits of light; archived | Python | Apache-2.0 | 850 | 2026-01 |
| [quimb](https://github.com/jcmgray/quimb) | many particles as networks of tables | Python | Apache-2.0 | 682 | 2026-12 |
| [ITensors.jl](https://github.com/ITensor/ITensors.jl) | the same, with named indices | Julia | Apache-2.0 | 689 | 2026-09 |
| [tenpy](https://github.com/tenpy/tenpy) | the same, for chains of particles | Python | Apache-2.0 | 506 | 2026-12 |
| [netket](https://github.com/netket/netket) | networks as states of many particles | Python | Apache-2.0 | 712 | 2026-11 |
| [QuSpin](https://github.com/QuSpin/QuSpin) | exact answers for small systems | Python | BSD-3-Clause | 340 | 2026-04 |

## Rates, heat, and mixtures

Read closely in [calculators](calculators.md). For networks, see [reaction networks](../reaction-networks/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [cantera](https://github.com/Cantera/cantera) | flames, gases, and reactions | C++ | BSD-3-Clause | 898 | 2026-12 |
| [chempy](https://github.com/bjodah/chempy) | balancing, rates, and units in Python | Python | BSD-2-Clause | 659 | 2026-10 |
| [reaktoro](https://github.com/allanleal/reaktoro) | water, rock, and reactions together | C++ | LGPL-2.1 | 227 | 2026-02 |
| [pycalphad](https://github.com/pycalphad/pycalphad) | which phases an alloy has | Python | MIT | 438 | 2026-12 |
| [CoolProp](https://github.com/CoolProp/CoolProp) | properties of 100 and more fluids | C++ | MIT | 1,142 | 2026-12 |
| [thermo](https://github.com/CalebBell/thermo) | properties of chemicals for engineers | Python | MIT | 808 | 2026-07 |
| [chemicals](https://github.com/CalebBell/chemicals) | the data for it | Python | MIT | 320 | 2026-08 |
| [teqp](https://github.com/usnistgov/teqp) | equations of state with exact slopes | C++ | NIST terms | 90 | 2026-11 |
| [Catalyst.jl](https://github.com/SciML/Catalyst.jl) | networks of reactions, as equations or by chance | Julia | MIT | 540 | 2026-12 |
| [KappaTools](https://github.com/Kappa-Dev/KappaTools) | rules for molecules that bind | OCaml | LGPL-3.0 | 130 | 2026-04 |
| [bionetgen](https://github.com/RuleWorld/bionetgen) | the same idea, for cells | C++ | MIT | 73 | 2026-12 |
| [pysb](https://github.com/pysb/pysb) | such models as Python programs | Python | BSD-2-Clause | 201 | 2026-05 |
| [PyBNF](https://github.com/lanl/PyBNF) | fits such models to data | Python | BSD-3-Clause | 26 | 2026-12 |
| [COPASI](https://github.com/copasi/COPASI) | a workbench for the chemistry of cells | C++ | Artistic-2.0 | 135 | 2026-11 |
| [GillesPy2](https://github.com/StochSS/GillesPy2) | reactions one at a time, by chance | Python | GPL-3.0 | 84 | 2025-01 |
| [tellurium](https://github.com/sys-bio/tellurium) | models of cells in readable text | Python | Apache-2.0 | 149 | 2026-08 |
| [cobrapy](https://github.com/opencobra/cobrapy) | what a cell can make from its food | Python | GPL-2.0 | 602 | 2026-11 |
| [PyBaMM](https://github.com/pybamm-team/PyBaMM) | batteries from their physics | Python | BSD-3-Clause | 1,759 | 2026-12 |
| [Chemkin](https://www.ansys.com/products/fluids/ansys-chemkin-pro) | flames and engines | - | closed | - | - |
| [Thermo-Calc](https://www.thermocalc.com) | alloys | - | closed | - | - |

## Molecules as data

See [molecules](../molecules/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [rdkit](https://github.com/rdkit/rdkit) | the usual toolkit for molecules | C++, Python | BSD-3-Clause | 3,734 | 2026-12 |
| [openbabel](https://github.com/openbabel/openbabel) | translates between over a hundred formats | C++ | GPL-2.0 | 1,421 | 2026-09 |
| [cdk](https://github.com/cdk/cdk) | a toolkit in Java | Java | LGPL-2.1 | 615 | 2026-12 |
| [Indigo](https://github.com/epam/Indigo) | a toolkit in C++ | C++ | Apache-2.0 | 415 | 2026-12 |
| [datamol](https://github.com/datamol-io/datamol) | RDKit made simpler | Python | Apache-2.0 | 559 | 2026-11 |
| [deepchem](https://github.com/deepchem/deepchem) | learning from molecules | Python | MIT | 7,191 | 2026-08 |
| [chemprop](https://github.com/chemprop/chemprop) | predicts properties from graphs | Python | MIT | 2,545 | 2026-12 |
| [avogadrolibs](https://github.com/OpenChemistry/avogadrolibs) | draws and edits molecules | C++ | BSD-3-Clause | 721 | 2026-12 |
| [3Dmol.js](https://github.com/3dmol/3Dmol.js) | shows molecules in a browser | JavaScript | BSD-3-Clause | 1,040 | 2026-12 |
| [pymol-open-source](https://github.com/schrodinger/pymol-open-source) | pictures of proteins | C++, Python | own terms | 1,791 | 2026-12 |
| [PubChemPy](https://github.com/mcs07/PubChemPy) | asks PubChem | Python | MIT | 518 | 2025-09 |

## Small chemistry libraries

The closest in size to Totum, and in what they first do. None of them checks a claim.

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [mendeleev](https://github.com/lmmentel/mendeleev) | properties of elements | Python | MIT | 310 | 2026-11 |
| [periodictable](https://github.com/python-periodictable/periodictable) | elements, isotopes, and how they scatter | Python | public domain | 177 | 2026-10 |
| [molmass](https://github.com/cgohlke/molmass) | masses from formulas | Python | BSD-3-Clause | 75 | 2026-11 |
| [ChemFormula](https://github.com/molshape/ChemFormula) | reads and prints formulas | Python | MIT | 37 | 2025-11 |
| [chemlib](https://github.com/harirakul/chemlib) | balancing, amounts, and gases for students | Python | MIT | 65 | 2022-09 |
| [particle](https://github.com/scikit-hep/particle) | the table of known particles | Python | BSD-3-Clause | 168 | 2026-12 |

## Physics and engineering

See [physics](../physics/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [sympy](https://github.com/sympy/sympy) | algebra in Python, with some physics | Python | BSD | 15,181 | 2026-12 |
| [Symbolics.jl](https://github.com/JuliaSymbolics/Symbolics.jl) | algebra in Julia | Julia | MIT | 1,546 | 2026-12 |
| [sage](https://github.com/sagemath/sage) | a large system for mathematics | Python | GPL | 2,663 | 2026-12 |
| [form](https://github.com/form-dev/form) | very long formulas of particle physics | C | GPL-3.0 | 1,246 | 2026-11 |
| [feyncalc](https://github.com/FeynCalc/feyncalc) | diagrams of Feynman in Mathematica | Wolfram | GPL-3.0 | 367 | 2026-12 |
| [dolfinx](https://github.com/FEniCS/dolfinx) | solves equations that are written as mathematics | C++ | LGPL-3.0 | 1,271 | 2026-12 |
| [ufl](https://github.com/FEniCS/ufl) | the language for those equations | Python | LGPL-3.0 | 153 | 2026-12 |
| [firedrake](https://github.com/firedrakeproject/firedrake) | another solver for that language | Python | LGPL | 687 | 2026-12 |
| [dedalus](https://github.com/DedalusProject/dedalus) | equations as text, solved with waves | Python | GPL-3.0 | 718 | 2026-11 |
| [dealii](https://github.com/dealii/dealii) | finite elements in C++ | C++ | LGPL and Apache | 1,770 | 2026-12 |
| [moose](https://github.com/idaholab/moose) | finite elements for reactors and more | C++ | LGPL-2.1 | 2,437 | 2026-12 |
| [fipy](https://github.com/usnistgov/fipy) | equations of flow and spreading | Python | NIST terms | 657 | 2026-11 |
| [elmerfem](https://github.com/ElmerCSC/elmerfem) | several kinds of physics at once | Fortran | GPL and LGPL | 1,817 | 2026-12 |
| [deepxde](https://github.com/lululxvi/deepxde) | networks that must obey an equation | Python | LGPL-2.1 | 4,524 | 2026-11 |
| [physicsnemo](https://github.com/NVIDIA/physicsnemo) | the same, at scale | Python | Apache-2.0 | 3,558 | 2026-12 |
| [ModelicaStandardLibrary](https://github.com/modelica/ModelicaStandardLibrary) | parts of machines, joined as equations | Modelica | BSD-3-Clause | 638 | 2026-11 |
| [OpenModelica](https://github.com/OpenModelica/OpenModelica) | a compiler for that language | Modelica | OSMC | 1,519 | 2026-12 |
| [ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl) | the same idea in Julia | Julia | MIT | 1,713 | 2026-12 |
| [DifferentialEquations.jl](https://github.com/SciML/DifferentialEquations.jl) | solvers for change over time | Julia | MIT | 3,189 | 2026-10 |
| [diffrax](https://github.com/patrick-kidger/diffrax) | the same, with exact slopes | Python | Apache-2.0 | 2,139 | 2026-09 |
| [OpenFOAM-dev](https://github.com/OpenFOAM/OpenFOAM-dev) | flowing fluids | C++ | GPL | 2,354 | 2026-12 |
| [SU2](https://github.com/su2code/SU2) | air around wings | C++ | LGPL-2.1 | 1,886 | 2026-12 |
| [jax-cfd](https://github.com/google/jax-cfd) | fluids, with learned parts | Python | Apache-2.0 | 977 | 2026-10 |
| [meep](https://github.com/NanoComp/meep) | light in small structures | C++ | GPL-2.0 | 1,878 | 2026-12 |
| [PlasmaPy](https://github.com/PlasmaPy/PlasmaPy) | formulas for plasmas | Python | BSD-3-Clause | 727 | 2026-12 |
| [openmc](https://github.com/openmc-dev/openmc) | neutrons in reactors | Python | MIT | 1,163 | 2026-12 |
| [geant4](https://github.com/Geant4/geant4) | particles that pass through matter | C++ | own terms | 892 | 2026-12 |
| [root](https://github.com/root-project/root) | data of particle physics | C++ | LGPL-2.1 | 3,379 | 2026-12 |
| [mujoco](https://github.com/google-deepmind/mujoco) | bodies with joints that touch | C++ | Apache-2.0 | 18,893 | 2026-12 |
| [brax](https://github.com/google/brax) | the same, many at once | Python | Apache-2.0 | 3,279 | 2026-12 |
| [drake](https://github.com/RobotLocomotion/drake) | robots, with proofs of some properties | C++ | BSD-3-Clause | 4,273 | 2026-12 |
| [genesis-world](https://github.com/Genesis-Embodied-AI/genesis-world) | many kinds of physics for robots | Python | Apache-2.0 | 30,404 | 2026-12 |
| [taichi](https://github.com/taichi-dev/taichi) | a fast language for simulations | C++ | Apache-2.0 | 28,499 | 2025-07 |
| [rebound](https://github.com/hannorein/rebound) | planets and other bodies, very exactly | C | GPL-3.0 | 1,174 | 2026-12 |
| [galpy](https://github.com/jobovy/galpy) | orbits in galaxies | Python | BSD-3-Clause | 285 | 2026-12 |
| [GMAT](https://github.com/nasa/GMAT) | paths of spacecraft | C++ | Apache-2.0 | 162 | 2026-11 |
| [einsteinpy](https://github.com/einsteinpy/einsteinpy) | general relativity in Python | Python | MIT | 708 | 2026-11 |
| [athena](https://github.com/PrincetonUniversity/athena) | hot gas near black holes | C++ | BSD-3-Clause | 388 | 2026-11 |
| [mesa](https://github.com/MESAHub/mesa) | stars from birth to death | Fortran | LGPL-3.0 | 267 | 2026-12 |
| [CAMB](https://github.com/cmbant/CAMB) | the oldest light | Fortran | own terms | 266 | 2026-12 |
| [class_public](https://github.com/lesgourg/class_public) | the same | C | LGPL-3.0 | 322 | 2026-12 |
| [yt](https://github.com/yt-project/yt) | looks at simulations of the sky | Python | BSD | 564 | 2026-12 |
| [Einstein Toolkit](https://en.wikipedia.org/wiki/Cactus_Framework) | black holes that merge | C++ | LGPL and others | - | - |
| [Mathematica](https://www.wolfram.com/mathematica/) | algebra, data, and much more | Wolfram | closed | - | - |
| [Maple](https://www.maplesoft.com/products/Maple/) | algebra | Maple | closed | - | - |
| [COMSOL](https://www.comsol.com) | many kinds of physics at once | - | closed | - | - |

## Units, errors, and exact numbers

See [units](../physics/units-and-dimensions.md) and [exact arithmetic](../compilation/exact-arithmetic.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [numbat](https://github.com/sharkdp/numbat) | a language with units in its types. The closest to Totum's quantities | Rust | Apache-2.0 | 2,869 | 2026-10 |
| [pint](https://github.com/hgrecco/pint) | units in Python | Python | BSD | 2,834 | 2026-11 |
| [astropy](https://github.com/astropy/astropy) | units, constants, and tools for astronomers | Python | BSD-3-Clause | 5,455 | 2026-12 |
| [unyt](https://github.com/yt-project/unyt) | units on arrays | Python | BSD-3-Clause | 383 | 2026-12 |
| [openff-units](https://github.com/openforcefield/openff-units) | units for molecules | Python | MIT | 10 | 2026-12 |
| [Unitful.jl](https://github.com/JuliaPhysics/Unitful.jl) | units in Julia's types | Julia | MIT | 678 | 2026-11 |
| [mp-units](https://github.com/mpusz/mp-units) | units in C++, and kinds of quantities | C++ | MIT | 1,510 | 2026-12 |
| [uom](https://github.com/iliekturtles/uom) | units in Rust | Rust | Apache-2.0 | 1,267 | 2026-04 |
| [uncertainties](https://github.com/lmfit/uncertainties) | carries errors along, and knows which are shared | Python | BSD | 685 | 2026-11 |
| [scipy](https://github.com/scipy/scipy) | numerical methods, with the CODATA constants | Python | BSD-3-Clause | 15,295 | 2026-12 |
| [mpmath](https://github.com/mpmath/mpmath) | as many digits as asked for | Python | BSD-3-Clause | 1,247 | 2026-12 |
| [flint](https://github.com/flintlib/flint) | exact numbers, and balls with guaranteed errors | C | LGPL-3.0 | 691 | 2026-12 |
| [arb](https://github.com/flintlib/arb) | those balls, now part of FLINT | C | LGPL-2.1 | 484 | 2023-11 |
| [IntervalArithmetic.jl](https://github.com/JuliaIntervals/IntervalArithmetic.jl) | numbers with guaranteed bounds | Julia | MIT | 332 | 2026-12 |

## Proof

See [formal science](../formal-science/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [mathlib4](https://github.com/leanprover-community/mathlib4) | mathematics, proved in Lean | Lean | Apache-2.0 | 4,817 | 2026-12 |
| [physlib](https://github.com/leanprover-community/physlib) | physics, stated and proved in Lean | Lean | Apache-2.0 | 950 | 2026-12 |
| [LeanLJ](https://github.com/ATOMSLab/LeanLJ) | energies between atoms, proved in Lean | Lean | Apache-2.0 | 25 | 2025-07 |
