# Calculators, and how they check themselves

Part of [the competitor analysis](README.md). PySCF, Qiskit, Cantera, and their kind work out an answer to a
question that you bring. They are faster than Totum will ever be, and cover more. We read their source for one
thing: how they keep a wrong answer from looking right. A judge needs that.

For methods and accuracy see [quantum chemistry](../quantum-chemistry/README.md), for languages of circuits
[quantum computing](../quantum-computing/README.md), and for networks of reactions
[reaction networks](../reaction-networks/README.md). The [catalogue](catalogue-calculators.md) lists the rest.

## In short

| Program | Good at | Checks itself by | What we avoid |
| --- | --- | --- | --- |
| [PySCF](https://github.com/pyscf/pyscf) | quantum chemistry, readable Python | slow twins of fast code, sums that must come out | notes that a search did not settle, and returns the energy |
| [Psi4](https://github.com/psi4/psi4) | quantum chemistry, driven from Python | raises an error if a search does not settle | a check of stability that is off by default |
| [DFTK](https://github.com/JuliaMolSim/DFTK.jl) | solids, with bounds on some errors | each operator is the slope of its energy | |
| [QuTiP](https://github.com/qutip/qutip) | states that lose coherence | matrices that remember their parts | rescales the answer so that chances add up to one |
| [Stim](https://github.com/quantumlib/Stim) | huge circuits of simple gates | each gate stored in three forms | a check of signs by sampling |
| [Cirq](https://github.com/quantumlib/Cirq) | circuits | all forms of a gate must agree | "cannot tell" is reported as "no" |
| [PennyLane](https://github.com/PennyLaneAI/pennylane) | slopes of circuits | the same, with eigenvalues | numbers rounded on the way |
| [OpenFermion](https://github.com/quantumlib/OpenFermion) | electrons as operators | one normal form | drops small terms |
| [Cantera](https://github.com/Cantera/cantera) | flames and gases | one list of identities for every model | accepts a small imbalance of atoms |
| [ChemPy](https://github.com/bjodah/chempy) | chemistry in Python | bounds on each amount | checks pass when data is missing |
| [Catalyst.jl](https://github.com/SciML/Catalyst.jl) | networks of reactions | balance around each cycle | tolerances |
| [mp-units](https://github.com/mpusz/mp-units) | units in C++ | each measurement keeps its identity | |

What we say about code is our reading. We ran none of it.

## Say when a search did not settle

A calculation of electrons repeats until nothing changes. If it stops early, the energy is still an upper bound,
and everything else may be wrong. Psi4
[raises an error](https://github.com/psi4/psi4/blob/adb3e2316226358e632b9e904e2828c953abf40b/psi4/driver/procrouting/scf_proc/scf_iterator.py#L741).
PySCF measures
[how far it is from settled](https://github.com/pyscf/pyscf/blob/fa7a19080e779dd9f0a6d9e325211e094861738d/pyscf/scf/hf.py#L1216).

**Totum now raises an error too.** Until December 2026 only `coupled_clusters` did. `Molecule` in
[`molecular_orbitals`](../../../src/lib/chemistry/molecular_orbitals.totum.py) ran 60 rounds and answered.
For carbon monoxide with its atoms 5 bohr apart, the search flipped between two clouds for good, and the answer was about
8 hartree too high. Now a search that has not settled after 200 rounds is an error, and so it is in `many_electrons` and
`electron_correlation`. The search itself is better too. It takes the steps of Cancès and Le Bris while it is far from
settled, and those of Pulay, which PySCF and Psi4 use, close to the end. That carbon monoxide settles in 17 rounds, in
the lowest state that PySCF finds. OH with its bond stretched by a third went from 95 rounds to 20.

An error does not catch everything. Two nitrogen atoms 8 bohr apart settle at −106.36 hartree, and two single atoms at
−107.44. Electrons that are forced into pairs cannot describe a torn bond. With six electrons left alone, the same two
atoms come out at −107.44.

## Hold one thing in several forms

This is the strongest pattern that we found, in four projects that do not share code. Stim keeps
[a matrix, the effect, and a recipe](https://github.com/quantumlib/Stim/blob/ffe0d043598ed5df0851a3e6b4920359a23fafbd/src/stim/gates/gates.test.cc#L134)
for each gate, and tests compare them. Cirq has
[one call](https://github.com/quantumlib/Cirq/blob/e53305fa86f83389208be476f46c7474ed7288e3/cirq-core/cirq/testing/consistent_protocols.py#L49)
for all such checks. PennyLane compares
[eigenvalues and recipes](https://github.com/PennyLaneAI/pennylane/blob/fa17f3f4159ddab8f206372b8d772a819d4e754e/pennylane2/testing/operators.py#L163),
and quimb [all its simulators](https://github.com/jcmgray/quimb/blob/289fe3d1ea113a3584286f220c6f20e6f93d76db/tests/test_tensor/test_circuit/test_cross_backend.py#L1).

Totum's `@reduction` is the same idea, but compares one number and refuses a raw answer of zero. It could compare
whole states and matrices when they must be equal.

## Never repair an answer

QuTiP [rescales a state](https://github.com/qutip/qutip/blob/d0fe0fa2d7750e2e64f8676c6a94e7c24b425817/src/qutip/solver/solver_base.py#L151)
as it moves, so that its chances add up to one. That hides a wrong model, whose first sign is that they do not. Yao
[refuses](https://github.com/QuantumBFS/Yao.jl/blob/c85c7114f3cd5ad24951f4f44b8e779cf47503ba/lib/YaoBlocks/src/primitive/time_evolution.jl#L25)
such a model at the start. A `world()` could be told what must stay the same, and raise an error when it drifts.

## Matrices that remember their parts

QuTiP [compares the parts](https://github.com/qutip/qutip/blob/d0fe0fa2d7750e2e64f8676c6a94e7c24b425817/src/qutip/core/dimensions.py#L994)
of two matrices before it multiplies them, and ITensor gives
[each index a name](https://github.com/ITensor/ITensors.jl/blob/0b76d283550b25f9928a3f614cd0680ac90e0b95/src/index.jl#L354).
A system of two and three states then cannot be taken for one of three and two. If only the total size is compared, both
are six, and the answer looks fine.

**Totum had this fault.** [`mixed_states`](../../../src/lib/quantum/mixed_states.totum.py) takes one part of a system out of
the whole with `part(rho, sizes, keep)`, and used to compare only the total. A state with chances 1/3 and 2/3, put together with
one of 1/2, 3/8, and 1/8, gives both back for the sizes `(2, 3)`. Asked with `(3, 2)`, it gave 7/24, 3/8, 1/3 and 11/24,
13/24, which `is_state` accepts and which are wrong. Now a matrix made by `together` in
[`matrices`](../../../src/lib/foundations/matrices.totum.py) remembers where each part ends. `part` refuses other sizes, and
matrices that disagree cannot be added or multiplied. A matrix written by hand has no such memory, so for it only the total is
compared, where QuTiP would ask for the sizes.

## Identities for every model

Cantera runs [one list of identities](https://github.com/Cantera/cantera/blob/10b4cf797902a0c52bc200fddc7b6cadd8f7a55b/test/thermo_consistency/consistency.cpp#L15-L31)
against every model of a gas or a liquid. It
[found a fault](https://github.com/Cantera/cantera/blob/10b4cf797902a0c52bc200fddc7b6cadd8f7a55b/test/data/consistency-cases.yaml#L216-L227)
in one that ships with it. Known failures are skipped there. It is better to claim that they still fail, so that a fix is noticed.

## Guard against nothing equals nothing

DFTK tests that each operator is the slope of its energy, and then makes sure that it did not
[compare zero with zero](https://github.com/JuliaMolSim/DFTK.jl/blob/00a5e69afa9152d766a0ecb618255a809d145778/test/hamiltonian_consistency.jl#L95).
A theorem about a difference should likewise show that the difference is there.

## Let each measurement keep its name

In mp-units, [errors from one source](https://github.com/mpusz/mp-units/blob/fb770b837fa84ee938c2c87d9fa88c53f43199ba/src/utility/include/mp-units/utility/uncertain.h#L93-L101)
are added before they are squared, so `x - x` is exactly zero, and each result can say which measurement it owes its error
to. Totum requires a source for each measurement, and then keeps only that something was measured.

## What Totum should take

In order of value for a judge. Size is our guess: S is days, M is weeks.

| Take | From | Size |
| --- | --- | --- |
| Raise an error when a search for electrons does not settle (done) | Psi4 | S |
| Compare whole values between two routes, zero included | Stim, Cirq, PennyLane | M |
| Name what a world must keep, and stop when it drifts | against QuTiP | M |
| Matrices that remember their parts, by name | QuTiP, ITensor | M |
| Reject the same reaction listed twice, unless declared | [Cantera](https://github.com/Cantera/cantera/blob/10b4cf797902a0c52bc200fddc7b6cadd8f7a55b/src/kinetics/Kinetics.cpp#L112-L294) | S |
| Check the balance of rates around each cycle, exactly | [Catalyst.jl](https://github.com/SciML/Catalyst.jl/blob/39a9169677ba3b2804e8077ad4e02e89bcd2efd3/src/network_analysis.jl#L1064-L1073) | M |
| No more of a substance than its elements allow | [ChemPy](https://github.com/bjodah/chempy/blob/862f3a1193ceae9631fc27d10d7b32abb73dcffe/chempy/reactionsystem.py#L774-L830) | S |
| Check an equilibrium by one price for each element | [Cantera](https://github.com/Cantera/cantera/blob/10b4cf797902a0c52bc200fddc7b6cadd8f7a55b/test/python/test_equilibrium.py#L14-L51) | M |
| One list of identities for every gas | Cantera | M |
| Carry the names of sources into `--evidence` | mp-units | S |
| Work out every derived constant again, and prove that none was left out | [SciPy](https://github.com/scipy/scipy/blob/4ac58e81326b492b7a41eba2205aba106a32b2e0/scipy/constants/_codata.py#L2047-L2053) | S |
| Total spin of a state, to name what was found | [PySCF](https://github.com/pyscf/pyscf/blob/fa7a19080e779dd9f0a6d9e325211e094861738d/pyscf/scf/uhf.py#L441) | S |
| Skip tiny terms, and add them to the bound | adapted from PySCF | M |
| Products of symmetries by a bitwise *or else* | [PySCF](https://github.com/pyscf/pyscf/blob/fa7a19080e779dd9f0a6d9e325211e094861738d/pyscf/symm/param.py#L48) | M |

**What we leave,** with the reason:

- **One tolerance for everything.** It goes against [ADR 0004](../../adr/0004-bound-the-error-of-inexact-numbers.md).
- **Tests that compare with a stored number.** They show that nothing changed, and not that it was right.
- **Switches that turn checks off.**
- **Contexts** in which [`==` means something else](https://github.com/hgrecco/pint/blob/072281c5f1b3d5fe30d097cbb0791be03ee24d45/pint/facets/context/objects.py#L58-L79).
- **Simplifying `x/x` to 1**, which [hides a division by zero](https://github.com/openmm/openmm/blob/e724cf9a5d7188ed19529c9ce856001268af69d8/libraries/lepton/src/ParsedExpression.cpp#L247-L248).

## Open questions

- Should a world that must keep its energy fail, or say by how much it drifted?
- Is a state that was found always the lowest? A second start that ends lower proves that it was not. Proving that it is
  needs more.
- How much slower would the library be if each measurement kept its name?
