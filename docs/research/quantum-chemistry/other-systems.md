# Other systems: tensor languages, input decks, workflows and dynamics

Part of the [quantum chemistry review](README.md). Shorter accounts of systems that matter
less to Totum's design than those in the main file, or that repeat a lesson already drawn
there. Repository facts were read with `gh api` on 2026-12-10.

## SIAL and ACES III

ACES III rewrote the parallel parts of ACES II in a new language, the Super Instruction
Assembly Language. SIAL programs work on blocks ("super numbers") rather than single floats;
they compile to bytecode run by the Super Instruction Processor (SIP), a parallel virtual
machine in C and Fortran that handles contractions, communication and I/O
([Lotrich et al. 2008](https://doi.org/10.1063/1.2920482);
[Sanders et al. 2010](https://doi.org/10.1109/sc.2010.3); abstracts). From aces4's
[`mp2_rhf_disc.sialx`](https://github.com/UFParLab/aces4/blob/master/src/sialx/qm/cc/mp2_rhf_disc.sialx):

```text
PARDO mu, nu, lambda, sigma
      WHERE mu     < nu
      WHERE lambda < sigma
            execute compute_ubatch6 aoint[mu,nu,lambda,sigma] oed_kin oed_ovl fockrohf_a fockrohf_b
            PUT Daoint[mu,nu,lambda,sigma] = aoint[mu,nu,lambda,sigma]
ENDPARDO mu, nu, lambda, sigma
```

**Got right.** The algorithm is separated from the machine; the same SIAL ran on different
hardware, and the runtime could estimate memory from a dry run (per the
[SIAL Programmer Guide](http://qtp.ufl.edu/aces/downloads/SIALProgrammerGuide.pdf), table of
contents read). **Stopped.** SIAL is still a loop language: the programmer writes the
contractions and the symmetry cases by hand, as the four near-identical `PARDO` blocks show.
The public successor, [aces4](https://github.com/UFParLab/aces4), was last pushed on
2017-08-31.

## TAMM

TAMM, from PNNL, is an embedded C++ DSL in which tiled
index spaces, tensors and operations are declared, queued on a scheduler, and executed on CPUs,
GPUs or both ([Mutlu et al. 2023](https://doi.org/10.1063/5.0142433),
[arXiv:2201.01257](https://arxiv.org/abs/2201.01257)). From the paper's Figure 5:

```cpp
sch.allocate(A, B, C)
  (A(i, l) = 1.0)                      // SetOp
  (B(i, l) += -1.0 * A(i, l))          // AddOp
  (C(i, a) = 0.5 * A(i, l) * B(l, a))  // MultOp
  .execute();
```

Kowalski et al. describe it as infrastructure for NWChemEx's scalable methods
([2021](https://doi.org/10.1021/acs.chemrev.0c00998), abstract). Its first tagged release,
v0.1.0, came on 2026-04-12. Unlike TCE it does not derive equations; that is left to a
symbolic tool upstream.

## TiledArray and Cyclops

Both are C++ libraries for distributed tensor contraction written with index labels as
strings. TiledArray, from the Valeev group and the numerical back end of SeQuant and MPQC
([Calvin, Lewis, Valeev 2015](https://doi.org/10.1145/2833179.2833186)):

```cpp
C("i,j") = A("i,k") * B("k,j");
```

Cyclops (CTF) maps each contraction to a distributed layout at run time by computing memory
use and communication volume, and was used for CCSD and CCSDT in the Aquarius program
([Solomonik et al. 2014](https://doi.org/10.1016/j.jpdc.2014.06.002);
[IPDPS 2013](https://doi.org/10.1109/ipdps.2013.112), abstracts). The authors report CCSD on
8,192 Blue Gene/Q nodes and outperforming NWChem on Cray XE6 for their benchmarks. CTF's last
release was v1.5.5 in 2019, though the repository was pushed in July 2026. These libraries
are the "assembly language" of correlated methods: fast and general, but with no chemistry in
them.

## Wick-algebra generators: p†q and wick&d

Both turn a second-quantised expression into tensor equations, like the TCE's front end, but
as small libraries with Python interfaces. p†q (DePrince group) from
[`examples/ccsd_energy.py`](https://github.com/edeprince3/pdaggerq/blob/master/examples/ccsd_energy.py)
([Rubin, DePrince 2021](https://doi.org/10.1080/00268976.2021.1954709), title only):

```python
pq = pdaggerq.pq_helper("fermi")
pq.set_left_operators([["1"]])
pq.add_operator_product(1.0, ["f"])
pq.add_commutator(1.0, ["f"], ["t1"])
pq.add_double_commutator(0.5, ["v"], ["t1"], ["t1"])
pq.simplify()
terms = pq.strings()
```

Operators are strings and coefficients are floats (`0.5`), unlike SeQuant's
`rational(1, 2)`. Its examples include code generation (`ccsd_codegen.py`). wick&d
(Evangelista group) derives many-body theories on general Fermi vacua, as used in
multireference methods ([Evangelista 2022](https://doi.org/10.1063/5.0097858), title only);
it is installed as `pip install wickd`, and its last release is v1.0.1 (2023).

## Differentiable quantum chemistry: DQC and PySCFAD

DQC wrote Hartree-Fock and DFT in PyTorch so that energies can be differentiated with respect
to any input, including basis parameters and functionals
([Kasim, Lehtola, Vinko 2022](https://doi.org/10.1063/5.0076202), title only). It has not been
pushed since March 2022. PySCFAD instead makes PySCF itself differentiable with JAX, at the
mean-field level and beyond ([Zhang, Chan 2022](https://doi.org/10.1063/5.0118200), title
only), and is still released (v0.3.4, 2026-09-18). The lesson for Totum is that
differentiability belongs to the number type and the operations, which is how DFTK also gets
interval arithmetic: write the method generically and swap what a number is.

## Neural wave functions: FermiNet and PauliNet

FermiNet and PauliNet represent the many-electron wave function with a neural network and
optimise it by variational Monte Carlo. FermiNet's authors report dissociation curves of N2
and hydrogen chains "to significantly higher accuracy than the coupled cluster method"
([Pfau et al. 2020](https://doi.org/10.1103/PhysRevResearch.2.033429)); PauliNet builds in a
multireference Hartree-Fock baseline and the right physics, and "outperforms comparable
state-of-the-art VMC ansatzes" ([Hermann, Schätzle, Noé 2020](https://doi.org/10.1038/s41557-020-0544-y)).
Both are variational, so their energies are upper bounds up to Monte Carlo noise. Code:
[FermiNet](https://github.com/google-deepmind/ferminet) (pushed 2026-10-15, no tags) and
[DeepQMC](https://github.com/deepqmc/deepqmc) (1.3.0, 2026-07-20). Cost limits them to small
molecules.

## Input decks

Every commercial and most academic codes read a text file of keywords. Four real examples:

Gaussian 16, from its [input documentation](https://gaussian.com/input/), laid out with the
blank lines the page describes: a route line, a title, then charge, multiplicity and
coordinates.

```text
# HF/6-31G(d)

water energy

0 1
O -0.464 0.177 0.0
H -0.464 1.137 0.0
H 0.441 -0.143 0.0
```

ORCA 6.1, from its [first tutorial](https://www.faccts.de/docs/orca/6.1/tutorials/first_steps/first_calc.html):

```text
!HF DEF2-SVP
* xyz 0 1
O   0.0000   0.0000   0.0626
H  -0.7920   0.0000  -0.4973
H   0.7920   0.0000  -0.4973
*
```

Q-Chem 7.0 ([manual, example 4.2](https://manual.q-chem.com/latest/Ch4.S3.SS4.html)) uses
`$molecule` and `$rem` sections with `METHOD hf` and `BASIS sto-3g`. CP2K nests `&SECTION`
blocks (`&FORCE_EVAL`, `&DFT`, `&XC`, `&SUBSYS`), as in its regression test
[`H2O-noheader.inp`](https://github.com/cp2k/cp2k/blob/master/tests/QS/regtest-gpw-1/H2O-noheader.inp).
VASP reads `tag = value` lines in an INCAR file, and its own wiki warns that "the settings in
the INCAR file are the main source of errors and false results"
([VASP wiki](https://www.vasp.at/wiki/index.php/INCAR)).

Gaussian's rules show the cost of this style: keywords may be shortened "to their shortest
unique abbreviation within the entire Gaussian 16 system"; by that rule a new keyword can
make an old abbreviation ambiguous ([Gaussian input](https://gaussian.com/input/)). Defaults are invisible in
the file. The method is a word, and its meaning depends on the program and version. The
Chemist paper notes that the field has been moving from these "external DSLs" to embedded
Python ([Waldrop et al. 2025](https://doi.org/10.1021/acs.jpca.5c02993)).

## Workflows and provenance: QCArchive, AiiDA, ASE, atomate2

- **QCArchive** (QCSchema, QCElemental, QCEngine, QCFractal) stores calculations as records
  and runs them on many programs; see the main file
  ([Smith et al. 2021](https://doi.org/10.1002/wcms.1491)). QCFractal 0.71 was uploaded to
  PyPI on 2026-10-08.
- **AiiDA** records every calculation and its inputs and outputs in a provenance graph, for
  "automated reproducible workflows and data provenance"
  ([Huber et al. 2020](https://doi.org/10.1038/s41597-020-00638-4), title only); v2.9.4,
  2026-10-23.
- **ASE** gives one Python `Atoms` object and calculators for dozens of codes
  ([Larsen et al. 2017](https://doi.org/10.1088/1361-648X/aa680e), title only); 3.30.0 on
  PyPI, 2026-11-27.
- **atomate2** packages materials workflows for VASP and other codes
  ([Ganose et al. 2025](https://doi.org/10.1039/D5DD00019J), title only); v0.1.8, 2026-12-03.

All four solve Lee Cronin's "data cemetery" problem for computation more than any chemistry
language does: a result is stored with how it was made. None attaches a bound to the numbers
it stores.

## OpenMM custom forces and SMIRNOFF

**OpenMM.** A custom force is an energy expression. OpenMM parses it, "analytically
differentiates the expression to determine the corresponding force", then "uses just-in-time
compilation to generate machine code"
([Eastman et al. 2017](https://doi.org/10.1371/journal.pcbi.1005659)). From the
[CustomNonbondedForce header](https://github.com/openmm/openmm/blob/master/openmmapi/include/openmm/CustomNonbondedForce.h):

```python
force = CustomNonbondedForce(
    "4*epsilon*((sigma/r)^12-(sigma/r)^6); sigma=0.5*(sigma1+sigma2); epsilon=sqrt(epsilon1*epsilon2)"
)
```

This is the closest thing in the field to "write the law, compile to the hardware". The
drawback is the one ADR 5 already rejected: the expression is a string.

**SMIRNOFF.** OpenFF assigns parameters by SMARTS patterns on the chemical graph, not by atom
types ([Mobley et al. 2018](https://doi.org/10.1021/acs.jctc.8b00640)). Each parameter carries
its unit in the text, as in
[openff-2.2.1.offxml](https://github.com/openforcefield/openff-forcefields/blob/main/openforcefields/offxml/openff-2.2.1.offxml):

```xml
<Bond smirks="[#6X4:1]-[#6X4:2]" id="b1" length="1.533682189836 * angstrom ** 1"
      k="430.4753865522 * kilocalorie_per_mole ** 1 * angstrom ** -2"></Bond>
```

The force field is a versioned data file, separate from every engine that reads it. It needs
bonds and bond orders, which Totum does not have yet.


**Foyer** does the same job for the OpenMM XML format: atom types are defined by SMARTS
strings, so a force field is a portable data file
([foyer README](https://github.com/mosdef-hub/foyer);
[Klein et al. 2019](https://doi.org/10.1016/j.commatsci.2019.05.026), title only).

## Molecular dynamics engines

| Engine | How a simulation is written | Notes |
| --- | --- | --- |
| [LAMMPS](https://github.com/lammps/lammps) | command script | `pair_style lj/cut 2.5`, `fix 1 all nve`, `run 250` in [`examples/melt/in.melt`](https://github.com/lammps/lammps/blob/develop/examples/melt/in.melt); [Thompson et al. 2022](https://doi.org/10.1016/j.cpc.2021.108171) |
| [GROMACS](https://github.com/gromacs/gromacs) | `.mdp` parameter file plus topology | multi-level parallelism "from laptops to supercomputers" ([Abraham et al. 2015](https://doi.org/10.1016/j.softx.2015.06.001), title) |
| [PLUMED](https://github.com/plumed/plumed2) | its own input language for collective variables and biases, plugged into many engines | `d1: DISTANCE ATOMS=1,10` then `RESTRAINT ARG=d2 AT=0.9 KAPPA=3.0` ([regtest rt2](https://github.com/plumed/plumed2/blob/master/regtest/basic/rt2/plumed.dat)); [PLUMED 2](https://doi.org/10.1016/j.cpc.2013.09.018); the consortium publishes inputs for reproducibility ([2019](https://doi.org/10.1038/s41592-019-0506-8)) |
| [HOOMD-blue](https://github.com/glotzerlab/hoomd-blue) | a Python package | "runs simulations of particle systems on CPUs and GPUs" ([Anderson et al. 2020](https://doi.org/10.1016/j.commatsci.2019.109363)) |
| [JAX-MD](https://github.com/jax-md/jax-md) | Python compiled through JAX to XLA | "end-to-end differentiable"; 64-bit precision must be switched on with a JAX flag (README) |
| [TorchMD](https://github.com/torchmd/torchmd) | PyTorch | aims to "integrate seamlessly neural network potentials into the dynamics" (README; [Doerr et al. 2021](https://doi.org/10.1021/acs.jctc.0c01343)) |
| Desmond and Anton | Desmond software; Anton custom chips | Anton 3 claims more than 100-fold speedup over any other machine and reports mixed precision ([Shaw et al. 2021](https://doi.org/10.1145/3458817.3487397)); Desmond's algorithms in [Bowers et al. 2006](https://doi.org/10.1145/1188455.1188544) (title) |

PLUMED is the instructive case: a small declarative language for one concern (what to
measure and bias) that every major engine accepts. Anton is the opposite extreme: the
"compiler" is a chip designed for one force-field form. Both suggest that Totum should
describe the physics and let specialised back ends run it.

## The de facto languages

Language shares by GitHub's byte count, read 2026-12-10:

| Code | Top languages |
| --- | --- |
| NWChem | Fortran 93% |
| CP2K | Fortran 90%, C 7% |
| xtb | Fortran 97% |
| Psi4 | C++ 66%, Python 32% |
| PySCF | Python 87%, C 12% |
| GPU4PySCF | CUDA 62%, Python 36% |
| OpenMM | C++ 73%, Python 10%, C 9% |
| GROMACS | C++ 90% |
| LAMMPS | C++ 85% |
| Chemist | C++ 89%, Python 11% |
| SeQuant | C++ 94% |
| DFTK.jl | Julia 99% |

The pattern: Fortran for the codes started before about 2000, C++ for the newer engines,
CUDA for GPU kernels, and Python as the layer people write in. Julia (DFTK) is the main
exception and is where the error-bound work happens, because generic number types are easy
there. For Totum this is an argument for staying embedded in Python and treating the engines
as external programs, which is what ADR 2 already chose.

## Sources

All are linked inline above; the papers are listed here. Repositories and documentation pages
are cited where used.

- Lotrich et al. Parallel implementation of electronic structure energy, gradient, and
  Hessian calculations (ACES III). J. Chem. Phys. (2008).
  [10.1063/1.2920482](https://doi.org/10.1063/1.2920482) (abstract); Sanders et al. A
  block-oriented language and runtime system for tensor algebra. SC10.
  [10.1109/sc.2010.3](https://doi.org/10.1109/sc.2010.3) (abstract)
- Mutlu et al. TAMM. J. Chem. Phys. 159, 024801 (2023).
  [10.1063/5.0142433](https://doi.org/10.1063/5.0142433); Kowalski et al. From NWChem to
  NWChemEx. Chem. Rev. (2021). [10.1021/acs.chemrev.0c00998](https://doi.org/10.1021/acs.chemrev.0c00998) (abstract)
- Solomonik et al. A massively parallel tensor contraction framework for coupled-cluster
  computations. J. Parallel Distrib. Comput. 74, 3176 (2014).
  [10.1016/j.jpdc.2014.06.002](https://doi.org/10.1016/j.jpdc.2014.06.002) (abstract)
- Rubin, DePrince. p†q. Mol. Phys. (2021). [10.1080/00268976.2021.1954709](https://doi.org/10.1080/00268976.2021.1954709);
  Evangelista. wick&d. J. Chem. Phys. (2022). [10.1063/5.0097858](https://doi.org/10.1063/5.0097858) (titles only)
- Kasim, Lehtola, Vinko. DQC. J. Chem. Phys. (2022). [10.1063/5.0076202](https://doi.org/10.1063/5.0076202);
  Zhang, Chan. PySCFAD. J. Chem. Phys. (2022). [10.1063/5.0118200](https://doi.org/10.1063/5.0118200) (titles only)
- Huber et al. AiiDA 1.0. Sci. Data (2020). [10.1038/s41597-020-00638-4](https://doi.org/10.1038/s41597-020-00638-4);
  Larsen et al. ASE. J. Phys.: Condens. Matter (2017). [10.1088/1361-648X/aa680e](https://doi.org/10.1088/1361-648X/aa680e);
  Ganose et al. atomate2. Digital Discovery (2025). [10.1039/D5DD00019J](https://doi.org/10.1039/D5DD00019J) (titles only)
- Eastman et al. OpenMM 7. PLoS Comput. Biol. (2017).
  [10.1371/journal.pcbi.1005659](https://doi.org/10.1371/journal.pcbi.1005659); Mobley et al.
  SMIRNOFF. J. Chem. Theory Comput. (2018). [10.1021/acs.jctc.8b00640](https://doi.org/10.1021/acs.jctc.8b00640) (title only)
- Thompson et al. LAMMPS. Comput. Phys. Commun. (2022); Abraham et al. GROMACS. SoftwareX
  (2015); Tribello et al. PLUMED 2. Comput. Phys. Commun. (2014); PLUMED consortium. Nat.
  Methods (2019); Anderson et al. HOOMD-blue. Comput. Mater. Sci. (2020); Doerr et al.
  TorchMD. J. Chem. Theory Comput. (2021); Klein et al. foyer. Comput. Mater. Sci. (2019)
  (titles only; DOIs in the table above)
- Shaw et al. Anton 3. SC21. [10.1145/3458817.3487397](https://doi.org/10.1145/3458817.3487397);
  Bowers et al. Desmond algorithms. SC06. [10.1145/1188455.1188544](https://doi.org/10.1145/1188455.1188544) (title only)
