# Quantum programming and quantum simulation languages

What thirty years of languages for quantum computers teach a language that describes nature.
Totum already writes `amplitude`, `phase` and `sample`, and its library has programs on
[superposition](../../../src/lib/quantum/superposition.totum.py) and
[spin](../../../src/lib/quantum/spin.totum.py), where a state is a dictionary from outcomes to
amplitudes. This page asks what states, operators, measurement and Hamiltonians should look
like as first-class values, what can be exact, what must be bounded, and when a quantum
system can be simulated efficiently on an ordinary computer.

Companion pages go deeper: [`history-and-types.md`](history-and-types.md) (early languages,
the circuit SDKs, IRs, linear types, verification), [`simulation-and-exactness.md`](simulation-and-exactness.md)
(exact rings, efficient classical simulation, Bell and contextuality checks), and
[`chemistry.md`](chemistry.md) (FeMoco and P450 estimates to late 2026, experiments).

## Summary

- **Most amplitudes in practice are exact algebraic numbers.** A unitary can be built exactly
  from Clifford+T gates (with one spare qubit) if and only if its entries lie in the ring
  Z[1/√2, i] ([Giles and Selinger 2013](https://doi.org/10.1103/PhysRevA.87.032332)).
  Totum computes `1/sqrt(2)` as a bounded decimal, so its interferometer and Bell theorems
  can only say `agrees`. An exact cyclotomic number type would make them exact equalities,
  with no new dependency.
- **The useful split is "cheap structure or not".** Clifford circuits are simulated exactly
  in polynomial time ([Aaronson and Gottesman 2004](https://doi.org/10.1103/PhysRevA.70.052328));
  Stim analyses a 20,000-qubit surface-code circuit in 15 seconds
  ([Gidney 2021](https://doi.org/10.22331/q-2021-07-06-497)). Cost is exponential only in
  the non-Clifford gates, the entanglement, or the qubits, depending on the method, so a
  checker can say in advance which regime a program is in.
- **For a language about nature, Hamiltonians are the first-class object, not circuits.**
  SimuQ, OpenFermion, Bloqade and Pulser all make sites and operator sums the values, and
  treat circuits and pulses as compilation targets.
- **Linear types enforce no-cloning, but only for programs that own qubits.** QPL, Silq and
  Guppy reject copying a qubit at compile time; Quipper, embedded in Haskell, could not
  ([Rios and Selinger 2018](https://doi.org/10.4204/EPTCS.266.11)), and Q# still cannot
  ([arXiv:2206.03532](https://arxiv.org/abs/2206.03532)). Copying a description of a state
  is not cloning a state, so Totum needs linear types only if it writes programs for
  hardware.
- **Checking beats trusting.** VOQC is a circuit optimizer proved correct in Coq
  ([Hietala et al. 2021](https://doi.org/10.1145/3434318)); Giallar verified 44 of 56 Qiskit
  passes and found three bugs ([Tao et al. 2022](https://doi.org/10.1145/3519939.3523431)).
- **OpenQASM 3 is the one export format worth supporting.** Most toolchains read or write
  it, it keeps angles symbolic (`pi/4`), and Totum could emit it with no dependency.
  Pulse formats are too unstable: IBM removed pulse access from its machines and Qiskit in
  2025.
- **Chemistry on quantum computers is still a resource estimate, not a result.** The FeMoco
  benchmark fell from about 5 x 10^13 Toffoli gates (2017) to 3.4 x 10^8 (2025), and to an
  estimate of 89,000 physical qubits for a month-long run (2026). The only end-to-end
  error-corrected chemistry experiment found computes the energy of H2.

## The systems compared

Maintenance evidence is from each repository's latest release and latest commit, read with
the `gh` CLI on 2026-12-10.

| System | Year | Describes | Runs or compiles by | License | Maintained (evidence) | Link |
| --- | --- | --- | --- | --- | --- | --- |
| Knill's pseudocode | 1996 | quantum registers on a classical machine (QRAM) | on paper | report | historical | [OSTI](https://www.osti.gov/biblio/366453) |
| QCL | 1998 | procedural programs, C-like | its own simulator | source on site (license not checked) | historical; last thesis revision 2009 | [site](https://www.itp.tuwien.ac.at/~oemer/qcl.html) |
| QPL | 2004 | typed functional programs, superoperator semantics | on paper | paper | historical | [doi](https://doi.org/10.1017/S0960129504004256) |
| Quipper | 2013 | circuit families, embedded in Haskell | generates circuits | not checked | no recent release found | [doi](https://doi.org/10.1145/2491956.2462177) |
| LIQUi\|> | 2014 | circuits and Hamiltonians, F# | simulator to ~30 qubits | binary only | last commit 2018-08-23; superseded by Q# | [arXiv](https://arxiv.org/abs/1402.4467) |
| Quil | 2016 | instructions for a quantum abstract machine | quilc compiler | Apache-2.0 | spec commit 2026-09-25 | [repo](https://github.com/quil-lang/quil) |
| OpenQASM 3 | 2021 | circuits, real-time control, timing, pulses | many compilers | Apache-2.0 | spec v3.1.0 2024-05-15; commits 2026-12 | [repo](https://github.com/openqasm/openqasm) |
| Qiskit | 2017 | circuits, operators, transpiler | Python and Rust | Apache-2.0 | 2.6.3, 2026-12-03 | [repo](https://github.com/Qiskit/qiskit) |
| Cirq | 2018 | circuits for Google hardware | Python | Apache-2.0 | v1.7.0, 2026-06-30 | [repo](https://github.com/quantumlib/Cirq) |
| Q# / QDK | 2017 | quantum operations, adjoint and controlled | Rust compiler, QIR | MIT | v1.35.0, 2026-12-10 | [repo](https://github.com/microsoft/qdk) |
| Amazon Braket SDK | 2020 | circuits and analog programs for several vendors | cloud service | Apache-2.0 | v1.128.2, 2026-11-23 | [repo](https://github.com/amazon-braket/amazon-braket-sdk-python) |
| Silq | 2020 | high-level programs with automatic uncomputation | its own simulator | BSL-1.0 | no releases; commit 2026-12-06 | [repo](https://github.com/silq-lang/silq) |
| Tower | 2022 | data structures in superposition | to circuits | paper artifact | not checked | [doi](https://doi.org/10.1145/3563297) |
| Qrisp | 2024 | typed quantum variables, auto-uncomputation | to circuits | EPL-2.0 | 0.9, 2026-06-22 | [repo](https://github.com/eclipse-qrisp/Qrisp) |
| Guppy + HUGR | 2024 | hybrid programs with linear qubits, in Python | HUGR, then QIR or LLVM | Apache-2.0 | 1.3.0 internals, 2026-12-07 | [repo](https://github.com/quantinuum/guppylang) |
| Classiq Qmod | 2025 | quantum numbers and expressions | Classiq synthesis service | library MIT | 1.39.1, 2026-12-08 | [repo](https://github.com/Classiq/classiq-library) |
| QWIRE | 2017 | linear circuit language in Coq | Coq proofs | MIT | tag 2025-05-23 | [repo](https://github.com/inQWIRE/QWIRE) |
| SQIR / VOQC | 2021 | verified circuit optimizer in Coq | extracted OCaml | MIT | v1.1.0 2022-08-03; commit 2025-07-30 | [repo](https://github.com/inQWIRE/SQIR) |
| Qbricks | 2021 | verified circuit-building programs (Why3) | SMT solvers | LGPL-2.1 | 1.0.0 2023-03-15 | [repo](https://github.com/Qbricks/qbricks.github.io) |
| Giallar | 2022 | push-button checks of Qiskit passes | SMT | paper artifact | repository not located | [doi](https://doi.org/10.1145/3519939.3523431) |
| CoqQ | 2023 | quantum programs and a program logic in Coq | Coq proofs | MIT | no releases; commit 2024-12-28 | [repo](https://github.com/coq-quantum/CoqQ) |
| QIR | 2021 | quantum programs as LLVM IR | LLVM | see repo | spec 2.1, 2026-03-25 | [repo](https://github.com/qir-alliance/qir-spec) |
| Catalyst | 2024 | PennyLane programs, JIT | MLIR, LLVM, QIR | Apache-2.0 | v0.16.0b2, 2026-11-16 | [repo](https://github.com/PennyLaneAI/catalyst) |
| CUDA-Q | 2023 | C++ and Python kernels | MLIR (Quake), QIR, GPUs | Apache-2.0 | 0.17.0, 2026-11-16 | [repo](https://github.com/NVIDIA/cuda-quantum) |
| TKET | 2020 | retargetable circuit compiler | C++ / Rust | Apache-2.0 | v2.18.5, 2026-10-08 | [repo](https://github.com/Quantinuum/tket) |
| Quartz | 2022 | verified rewrite rules, superoptimizer | C++ | Apache-2.0 | v0.3.2 2025-12-10 | [repo](https://github.com/quantum-compiler/quartz) |
| PyZX | 2019 | ZX-diagrams and their rewriting | Python | Apache-2.0 | v0.10.9, 2026-12-02 | [repo](https://github.com/zxcalc/pyzx) |
| Stim | 2021 | stabilizer circuits and noise | C++ with SIMD | Apache-2.0 | v1.16.0, 2026-05-22 | [repo](https://github.com/quantumlib/Stim) |
| MQT DDSIM | 2019 | circuits as decision diagrams | C++ | MIT | v2.7.0, 2026-10-12 | [repo](https://github.com/munich-quantum-toolkit/ddsim) |
| QuTiP 5 | 2012 | open quantum systems and dynamics | Python, sparse | BSD-3-Clause | v5.3.1, 2026-08-04 | [repo](https://github.com/qutip/qutip) |
| SimuQ | 2024 | Hamiltonians on sites, analog compilation | solver to pulses | BSD-3-Clause-Clear | 0.3.1 2024-07-22; no later commit | [repo](https://github.com/PicksPeng/SimuQ) |
| Bloqade | 2023 | Rydberg atom programs | Braket, emulator | Apache-2.0 (analog) | bloqade v0.38.0, 2026-11-20 | [repo](https://github.com/QuEraComputing/bloqade-analog) |
| Pulser | 2021 | neutral-atom pulse sequences | Pasqal devices, emulator | Apache-2.0 | v1.10.2, 2026-12-09 | [repo](https://github.com/pasqal-io/Pulser) |
| OpenPulse | 2020 | microwave pulses, in OpenQASM `defcal` | vendor backends | part of the OpenQASM spec | IBM dropped pulse support in 2025 | [spec](https://doi.org/10.1145/3505636) |
| HamLib | 2024 | dataset of qubit Hamiltonians, 2 to 1000 qubits | data files | open data | paper 2024-12 | [doi](https://doi.org/10.22331/q-2024-12-11-1559) |
| OpenFermion | 2017 | fermion and qubit operators | Python | Apache-2.0 | v1.8.1, 2026-07-17 | [repo](https://github.com/quantumlib/OpenFermion) |
| PennyLane | 2018 | differentiable hybrid programs | Python, Catalyst | Apache-2.0 | v0.46.0b2, 2026-11-16 | [repo](https://github.com/PennyLaneAI/pennylane) |
| Qiskit Nature | 2021 | electronic structure to qubits | Python | Apache-2.0 | 0.8, 2026-06-01 (0.7.2 was 2024-02) | [repo](https://github.com/qiskit-community/qiskit-nature) |
| Qualtran | 2023 | fault-tolerant algorithms and resource counts | Python | Apache-2.0 | v0.7.0, 2026-01-22 | [repo](https://github.com/quantumlib/Qualtran) |

## The important systems

### OpenQASM 3: the shared assembly language

OpenQASM 2 described straight-line circuits. OpenQASM 3 adds classical types, loops, `if`
with blocks, subroutines, gate modifiers (`ctrl @`, `inv @`, `pow(k) @`), timing with
`delay` and a `duration` type, and pulse calibrations through `defcal`
([Cross et al. 2022](https://doi.org/10.1145/3505636)). The paper separates "real-time"
classical work, which must finish while qubits are still coherent, from "near-time" work,
which Python can do, and puts only the first into the language.

From the specification repository,
[`examples/ipe.qasm`](https://github.com/openqasm/openqasm/blob/main/examples/ipe.qasm):

```qasm
uint[n] power = 1;
for uint i in [0: n - 1] {  // implicitly cast val to int
  reset q;
  h q;
  ctrl @ pow(power) @ phase(theta) q, r;
  inv @ phase(c) q;
  h q;
  measure q -> c[0];
  c <<= 1;
  power <<= 1;
}
```

**Right.** One text format that most toolchains read and write; units on durations
(`x[30 ns] q[1]`); gate parameters in `gate` definitions are, in the paper's words,
"infinite precision angles", so `pi/4` stays symbolic until a `defcal` fixes a hardware
precision. Modifiers such as `inv @` and `ctrl @` make the adjoint and controlled versions
of any gate derivable rather than hand-written.

**Stopped.** It has no Hamiltonians, no observables and no states as values; a program is a
sequence of instructions on registers. `float[64]` and `angle[n]` are machine types. The
pulse layer it standardised became a casualty of vendor change (see OpenPulse below).

### Silq, Qrisp and Qmod: hiding uncomputation

Temporary values in a quantum program are entangled with the rest of the state, so dropping
one is a measurement. Programmers must "uncompute" them by running their computation
backwards. Silq does this automatically and safely, using type annotations: `!` for values
known classically, `qfree` for functions that create no superposition, `const` for
arguments a function preserves ([Bichsel et al. 2020](https://doi.org/10.1145/3385412.3386007)).
From the [Silq overview](https://silq.ethz.ch/overview), a controlled Hadamard:

```silq
if x {     // controlled on x,
  y:=H(y); // apply H to y
}
```

The authors solved all 28 tasks of Microsoft's Q# coding contests and report Silq programs
46% shorter than the reference Q# solutions and 38% shorter than Quipper, with half as many
quantum primitives. That is an author benchmark on line counts, not an independent study.
Qrisp adapts the Unqomp algorithm to give Python programmers an `auto_uncompute` decorator
and compiles down to gates ([Seidel et al. 2024](https://arxiv.org/abs/2406.14792)). Qmod,
Classiq's language, adds quantum numeric types (`QNum` with fraction digits and sign) and
builds "no-cloning into the semantics of quantum variables, by guaranteeing single-reference
within a given scope" ([Vax et al. 2025](https://arxiv.org/abs/2502.19368)).

**Right.** The programmer writes the arithmetic they mean; the compiler decides how to undo
it. Type annotations carry physical facts ("this function creates no superposition") that a
checker can use.

**Stopped.** Silq has no release and runs only on its own simulator. These languages target
algorithm designers building oracles. None describes a physical system or a Hamiltonian.

### Guppy and HUGR: linear qubits inside Python

Guppy is embedded in Python, but it does not trace the interpreter: it parses the decorated
function's source and compiles it statically to HUGR, a graph IR with linear types
([Koch et al. 2025](https://arxiv.org/abs/2510.12582);
[HUGR](https://arxiv.org/abs/2510.11420)). From the
[Guppy README](https://github.com/quantinuum/guppylang):

```python
@guppy
def teleport(src: qubit @ owned, tgt: qubit) -> None:
    """Teleports the state in `src` to `tgt`."""
    # Create ancilla and entangle it with src and tgt
    tmp = qubit()
    h(tmp)
    cx(tmp, tgt)
    cx(src, tmp)
    ...
```

`cx(q, q)` and a dropped qubit are compile-time errors, because a `qubit` value must be used
exactly once.

**Right.** It shows that an embedded Python language can still have its own static checks
if it reads the source rather than running it, which is close to what Totum's checker
already does when it rejects float literals before running a program.

**Stopped.** It is a programming language for Quantinuum's machines, not a description of
physics. Collections of linear values need unsafe escape hatches for indexing.

### Verified languages: SQIR and VOQC, Giallar, CoqQ

VOQC is a circuit optimizer whose every pass is proved in Coq to preserve the circuit's
matrix, and it still matched unverified optimizers of its day
([Hietala et al. 2021](https://doi.org/10.1145/3434318)). Giallar verified 44 of 56 Qiskit
passes with no manual proofs and found three real bugs; it could not verify approximate
synthesis, because nothing specified the error bound
([Tao et al. 2022](https://doi.org/10.1145/3519939.3523431)). Totum's bounded quantities
are that missing specification. All of these need Coq or an SMT solver. Details, CoqQ,
Qbricks and Quantum Hoare logic are in [`history-and-types.md`](history-and-types.md).

### Compilers and rewriting: TKET, Quartz, QUESO, Quasar, PyZX

Quartz enumerates small circuits over a gate set, verifies each candidate rewrite with an
automated prover, and applies them by backtracking search; on 26 circuits it reports 29%,
30% and 49% average gate reductions for three gate sets against 27%, 23% and 39% for the
best existing optimizers ([Xu et al. 2022](https://doi.org/10.1145/3519939.3523433)). QUESO
synthesizes symbolic rules in about two minutes, but checks equivalence by randomized
polynomial identity testing, so its rules carry "high-probability correctness guarantees",
not proofs ([Xu et al. 2023](https://doi.org/10.1145/3591254)).

The owner's notes called Quartz and QUESO "quantum e-graph optimisers". That is wrong.
Quartz uses backtracking search and lists equality saturation as future work; QUESO says
equality saturation with egg "cannot scale to large numbers of rules". E-graph optimizers
for circuits came later: QuEgg (a 2022 workshop paper) and Quasar, which runs equality
saturation on two e-graphs and reports 33.5% fewer gates
([Yang et al. 2026](https://doi.org/10.1145/3808254)).

PyZX rewrites ZX-diagrams, a graphical calculus of linear maps between qubits that is
complete for Clifford+T
([Jeandel et al. 2018](https://doi.org/10.1145/3209108.3209131)), and is the strongest of
these tools at cutting T gates, though in VOQC's later benchmark it increased total gate
count on 26 of 35 circuits ([Hietala et al. 2023](https://doi.org/10.1145/3604630)). Its
README's example is `zx.simplify.full_reduce(circuit)` on a random Clifford+T circuit.

**Right.** Rewrites are data that can be checked once and applied many times; a cost model
chooses among equal circuits. ZX shows that a small set of equations can be complete for a
useful fragment.

**Stopped.** All measure success in gate counts for the circuit model; none optimizes a
Hamiltonian description.

### Stim: speed from structure

Stim simulates only stabilizer circuits (Clifford gates, Pauli noise, measurements). Within
that limit it analyses "a distance 100 surface code circuit (20 thousand qubits, 8 million
gates, 1 million measurements) in 15 seconds" and then samples at 1 kHz, using a tableau,
256-bit SIMD and bulk Pauli-frame sampling ([Gidney 2021](https://doi.org/10.22331/q-2021-07-06-497)).
Its README is explicit: "There is no support for non-Clifford operations, such as T gates."
From its [getting-started notebook](https://github.com/quantumlib/Stim/blob/main/doc/getting_started.ipynb):

```python
circuit = stim.Circuit("""
    H 0
    TICK
    CX 0 1
    X_ERROR(0.2) 0 1
    TICK
    M 0 1
    DETECTOR rec[-1] rec[-2]
""")
```

**Right.** The language is restricted to what can be simulated exactly and fast, and says
so; noise is part of the program. **Stopped**, on purpose: no T gates, only Pauli noise. Why
this works is in [`simulation-and-exactness.md`](simulation-and-exactness.md).

### Hamiltonian languages: SimuQ, Bloqade, Pulser, OpenPulse

SimuQ's Hamiltonian Modeling Language makes sites first-class and writes a Hamiltonian as
an algebraic expression over site operators; a program is a sequence of (Hamiltonian,
duration) pairs, whose meaning is the product of the matrices e^(-iτH). Hardware makers
describe what their devices can do as an "abstract analog instruction set", and a solver
compiles one to the other, demonstrated on IBM, QuEra and IonQ machines
([Peng et al. 2024](https://doi.org/10.1145/3632923)). From
[`systems/ising.py`](https://github.com/PicksPeng/SimuQ/blob/main/src/simuq/systems/ising.py):

```python
def GenQS(n, T, J, h, is_chain=True):
    qs = QSystem()
    q = [Qubit(qs) for i in range(n)]
    H = 0
    for i in range(n - 1 if is_chain else n):
        H = H + J * q[i].Z * q[(i + 1) % n].Z
    for i in range(n):
        H = H + h * q[i].X
    qs.add_evolution(H, T)
    return qs
```

Bloqade and Pulser program Rydberg-atom arrays directly: an atom geometry plus waveforms for
Rabi frequency and detuning ([Bloqade](https://github.com/QuEraComputing/bloqade-analog);
[Silvério et al. 2022](https://doi.org/10.22331/q-2022-01-24-629)). OpenPulse, the
`defcal` grammar of OpenQASM 3, models devices as H(t) = H_sys + Σ α_k(t) H_k. IBM removed
pulse-level access from its processors on 3 February 2025 and removed `qiskit.pulse` in
Qiskit 2.0, citing cost at the 100-qubit scale
([IBM, Qiskit 2.0](https://www.ibm.com/quantum/blog/qiskit-2-0-release-summary)).

**Right.** The program says what physical system is meant, apart from what any machine can
do. **Stopped.** SimuQ has had no commit since July 2024, and its sites are two-level only in
the formal semantics (fermion and boson sites exist in the code). Coefficients are floats.
There is no shared format: each vendor's analog language is its own. HamLib fills the data
gap with a library of Hamiltonians from 2 to 1000 qubits, but as files, not a language
([Sawaya et al. 2024](https://doi.org/10.22331/q-2024-12-11-1559)).

### OpenFermion and the chemistry stack

OpenFermion turns electronic-structure problems into fermion operators, and those into qubit
operators by the Jordan-Wigner or Bravyi-Kitaev mappings
([McClean et al. 2020](https://doi.org/10.1088/2058-9565/ab8ebc)). From its
[introductory tutorial](https://github.com/quantumlib/OpenFermion/blob/master/docs/tutorials/intro_to_openfermion.ipynb):

```python
fermion_operator = FermionOperator("2^ 0", 3.17)
fermion_operator += hermitian_conjugated(fermion_operator)
jw_operator = jordan_wigner(fermion_operator)
jw_spectrum = eigenspectrum(jw_operator)
```

PennyLane, Qiskit Nature and Qualtran rest on the same idea; see [`chemistry.md`](chemistry.md).

**Right.** Operators are sparse sums of terms keyed by exact labels such as `'2^ 0'`, and
the fermion-to-qubit mapping has a checkable property: it preserves the spectrum.
**Stopped.** Coefficients are floats (`3.17`, `1. + 2.j`), and the spectrum is computed in
floating point. Nothing records where a coefficient came from or how accurate it is.

## What Totum should take

Every syntax sketch below is a proposal, not a feature. None exists today.

### 1. An exact number type for amplitudes

*Done: see [ADR 0013](../../adr/0013-hold-quantum-amplitudes-exactly.md), where the word is `turn`.
The text below is the proposal as it was made.*

Evidence: Clifford+T unitaries are exactly the unitaries over Z[1/√2, i]
([Giles and Selinger 2013](https://doi.org/10.1103/PhysRevA.87.032332)); the π/4 fragment
of ZX represents exactly the matrices over a finite extension of the dyadic rationals
([Jeandel et al. 2018](https://doi.org/10.1145/3209108.3209131)). Today Totum's
[spin program](../../../src/lib/quantum/spin.totum.py) proves the Tsirelson bound with
`agrees(abs(total), 2 * sqrt(2))`, and the interferometer's dark detector with `agrees(0, ...)`.
Both are exact facts that bounded arithmetic can only fail to refute.

Proposal: a cyclotomic number, a + bζ + cζ² + ... with `Fraction` coefficients for a fixed
root of unity ζ = e^(2πi/n), reduced modulo the cyclotomic polynomial. For n = 8 it holds
every Clifford+T amplitude, √2, and cos(π/4). `phase` would gain an exact form for rational
turns:

```python
# Proposal, not a feature.
eighth = root_of_unity(1, 8)  # e^(i pi/4), exact
half = (1 + eighth**2) / 2  # (1 + i)/2, exact
assert eighth**8 == 1  # an equality, not an agreement
assert chsh_total == 2 * sqrt2  # sqrt2 = eighth + eighth**7, exact
```

Spin states at these angles use half angles and need n = 16. `Amplitude` keeps `Quantity`
parts for everything else. This fits ADR 0004: a new exact kind, floats still banned. Details and cost in
[`simulation-and-exactness.md`](simulation-and-exactness.md).

### 2. States, operators and measurement as values, in the library first

Evidence: every simulation language in this review (SimuQ, OpenFermion, QuTiP) makes the
operator the value and the basis a set of labels; the `superposition` program already uses
dictionaries from outcomes to amplitudes. Keep that: it is readable and it names outcomes.

Proposal, in `src/lib/` before `src/totum/` (as the project rules ask):

```python
# Proposal, not a feature.
up, down = basis("up", "down")
plus = (up + down) / sqrt2  # a State over named outcomes
pair = up @ down - down @ up  # tensor product, labels ("up", "down")
X = operator({("up", "down"): 1, ("down", "up"): 1})
assert measure(plus, X) == {+1: 1, -1: 0}  # Born rule, exact
chances = measure(pair / sqrt2, Z @ Z)  # feeds `sample` as it is
```

Measurement returns the chances map `sample` already takes. Collapse (the state after) is a
separate function, because the [world map](../../specs/world.md) lists measurement among the
things nobody knows; the library should give the Born rule and the post-measurement state
as laws, not explain them. A new program row (for example `qubits`, with states, gates,
no-cloning and the Mermin-Peres square as theorems) goes on the map first.

### 3. Hamiltonians as sums of labelled terms

Evidence: SimuQ's site operators, OpenFermion's `'2^ 0'` labels and HamLib all reduce to
"coefficient times a product of named site operators". Pauli strings multiply exactly in the
group {±1, ±i} x {I, X, Y, Z}^n, so the algebra of Hamiltonians needs no matrices at all.

Proposal: `hamiltonian` as a dictionary from operator words to `Quantity` coefficients with
energy units (`quantity("1.2 eV")`), so a Hamiltonian is dimensionally checked like
everything else. Jordan-Wigner belongs in the library as a law with a theorem: the mapping
preserves anticommutation, checked exactly on small cases. Eigenvalues are algebraic, not
rational: bound them with exact characteristic polynomials and root isolation over
`Fraction`, never with floating diagonalisation. Time evolution e^(-iHt) is inexact in
general and must carry a bound.

### 4. Tell the user which regime a program is in

Evidence: Clifford circuits are cheap and exact; cost grows as about 2^(0.23 t) in the
number t of T gates ([Bravyi and Gosset 2016](https://doi.org/10.1103/PhysRevLett.116.250501));
dense state vectors double in size per qubit; LIQUi|> stopped at about 30 qubits on 32 GB
([Wecker and Svore 2014](https://arxiv.org/abs/1402.4467)).

Proposal: a dense exact state vector for small systems, plus a stabilizer tableau, both in
pure Python. Before simulating, count qubits and non-Clifford operations, and if the work
exceeds a stated limit, raise `ChemError` that says so and suggests a smaller case. This is
"reject, do not guess" applied to cost. Do not pull in Stim, QuTiP or a tensor-network
library: each is a runtime dependency, which needs an ADR.

### 5. Export to OpenQASM 3 only, and only from an exact circuit subset

Evidence: OpenQASM 3 is read by Qiskit, Braket, Catalyst and PyZX, and its gate angles stay
symbolic. Pulse formats are vendor-specific and IBM has already withdrawn its own.

Proposal: an optional `to_openqasm(circuit)` that emits text for circuits whose gates are in
a named set with exact angles (multiples of π/4, or rational multiples of π), and rejects
anything else. Text output needs no dependency. Check round trips exactly: the exported
circuit's matrix, recomputed in the exact ring, equals the source's. That is Totum's
"do not trust the solver" rule applied to a compiler, in the style of Giallar and VOQC.

### What not to copy

- **Floating-point amplitudes**, which every mainstream SDK uses.
- **Probabilistic equivalence checks as proof.** QUESO's filter is right with high
  probability; a Totum theorem must be checked exactly, or labelled a test.
- **Linear types for descriptions.** A State value is mathematics; reusing it is not
  cloning. Linear types (QPL, Guppy) matter only if Totum writes programs that run on
  qubits. If it ever does, Guppy shows the check can be a static pass over the source, which
  fits ADR 0002 better than relying on Python's types, the trap Quipper fell into.
- **Pulse-level and vendor formats**, except as plug-ins: they change faster than a language.
- **Promises of chemical advantage.** Cite resource estimates as claims with sources and
  assumptions, the way `measured` cites a measurement.

### Conflicts with current rules

- An exact cyclotomic type is a new word in the language: it needs `language.py`,
  `__init__.py`, `docs/specs/language.md` and tests in one change. It does not conflict
  with ADR 0004.
- States and Hamiltonians as values belong in `src/lib/` first; promoting them to the
  language is a design decision that many laws must need, per ADR 0003.
- Verification in the style of SQIR or CoqQ needs a proof kernel, which ADR 0002 and the
  roadmap rule out for now. The exact-check approach does not.

## Open questions

- **Is exact cyclotomic arithmetic fast enough?** Coefficients grow, and n qubits need 2^n
  entries. No source here measures exact ring arithmetic against floats at this scale.
- **Which roots of unity?** Z[1/√2, i] covers Clifford+T; other angles need other fields or
  bounds. Whether one field per program is enough is open.
- **Mixed states.** The `superposition` program's "recorded" rule is decoherence. Whether
  density matrices and channels should be values, and how to bound errors through them, is
  not settled by any language reviewed here; QuTiP does it in floating point.
- **Sound bounds on time evolution.** Rigorous bounds on Trotter and Taylor truncation
  exist in the algorithms literature, but no language reviewed here attaches them to values.
- **Analog targets.** There is no shared format for Hamiltonian programs on analog machines;
  SimuQ's instruction sets are the closest proposal and are not maintained.
- **Measurement.** The Born rule and collapse are rules, not explanations, and the library
  must state them as laws without pretending otherwise.

## Sources

Opened and read in full or in the relevant part, unless marked "abstract only". Sources for
the history, type systems and verification are repeated with more detail in
[`history-and-types.md`](history-and-types.md); those for exactness and simulation are in
[`simulation-and-exactness.md`](simulation-and-exactness.md); chemistry in
[`chemistry.md`](chemistry.md).

Languages and specifications

- Cross et al., OpenQASM 3, ACM TQC 3(3), 2022: https://doi.org/10.1145/3505636 ; examples: https://github.com/openqasm/openqasm/tree/main/examples
- Knill 1996, LAUR-96-2724: https://www.osti.gov/biblio/366453 ; Ömer 1998, QCL: https://tph.itp.tuwien.ac.at/~oemer/doc/qcldoc.pdf
- Selinger 2004, QPL: https://doi.org/10.1017/S0960129504004256 ; Rios and Selinger 2018, Proto-Quipper-M: https://doi.org/10.4204/EPTCS.266.11
- Green et al. 2013, Quipper (abstract only): https://doi.org/10.1145/2491956.2462177 ; Wecker and Svore 2014, LIQUi|>: https://arxiv.org/abs/1402.4467
- Smith, Curtis and Zeng 2016, Quil: https://arxiv.org/abs/1608.03355 ; Q# as a quantum algorithmic language, 2022: https://arxiv.org/abs/2206.03532
- Javadi-Abhari et al. 2024, Qiskit: https://arxiv.org/abs/2405.08810 ; Sivarajah et al. 2020, t|ket> (abstract only): https://doi.org/10.1088/2058-9565/ab8e92
- Bichsel et al. 2020, Silq: https://doi.org/10.1145/3385412.3386007 ; overview: https://silq.ethz.ch/overview
- Yuan and Carbin 2022, Tower: https://doi.org/10.1145/3563297 ; Seidel et al. 2024, Qrisp: https://arxiv.org/abs/2406.14792
- Koch et al. 2025, Guppy: https://arxiv.org/abs/2510.12582 ; HUGR: https://arxiv.org/abs/2510.11420 ; Vax et al. 2025, Qmod: https://arxiv.org/abs/2502.19368
- Ittah et al. 2024, Catalyst: https://doi.org/10.21105/joss.06720 ; QIR spec (metadata only): https://github.com/qir-alliance/qir-spec

Verification and compilers

- Hietala et al., VOQC, POPL 2021: https://doi.org/10.1145/3434318 ; extended, TOPLAS 2023: https://doi.org/10.1145/3604630
- Tao et al., Giallar, PLDI 2022: https://doi.org/10.1145/3519939.3523431 ; Zhou et al., CoqQ, POPL 2023: https://doi.org/10.1145/3571222
- Xu et al., Quartz, PLDI 2022: https://doi.org/10.1145/3519939.3523433 ; Xu et al., QUESO, PLDI 2023: https://doi.org/10.1145/3591254
- Xu et al., GUOQ, ASPLOS 2025 (abstract only): https://doi.org/10.1145/3669940.3707240 ; Yang et al., Quasar, PLDI 2026 (abstract and background): https://doi.org/10.1145/3808254
- QuEgg, EGRAPHS 2022 (abstract only): https://pldi22.sigplan.org/details/egraphs-2022-papers/9/QuEgg-Automatic-Optimization-of-Quantum-Circuits-Using-Equality-Graphs
- Kissinger and van de Wetering 2020, PyZX: https://doi.org/10.4204/EPTCS.318.14 ; Jeandel, Perdrix and Vilmart 2018: https://doi.org/10.1145/3209108.3209131

Exactness and simulation

- Giles and Selinger 2013: https://doi.org/10.1103/PhysRevA.87.032332 ; Aaronson and Gottesman 2004: https://doi.org/10.1103/PhysRevA.70.052328
- Gidney 2021, Stim: https://doi.org/10.22331/q-2021-07-06-497 ; Stim notebook: https://github.com/quantumlib/Stim/blob/main/doc/getting_started.ipynb ; Bravyi and Gosset 2016: https://doi.org/10.1103/PhysRevLett.116.250501

Hamiltonian, analog and chemistry software

- Peng et al. 2024, SimuQ: https://doi.org/10.1145/3632923 ; https://pypi.org/project/simuq/ ; Sawaya et al. 2024, HamLib: https://doi.org/10.22331/q-2024-12-11-1559
- Silvério et al. 2022, Pulser: https://doi.org/10.22331/q-2022-01-24-629 ; Bloqade analog README: https://github.com/QuEraComputing/bloqade-analog
- IBM, Qiskit 2.0 notes: https://quantum.cloud.ibm.com/docs/en/api/qiskit/release-notes/2.0 ; blogs: https://www.ibm.com/quantum/blog/qiskit-2-0-release-summary , https://www.ibm.com/quantum/blog/qiskit-1-3-release-summary
- McClean et al. 2020, OpenFermion: https://doi.org/10.1088/2058-9565/ab8ebc ; tutorial: https://github.com/quantumlib/OpenFermion/blob/master/docs/tutorials/intro_to_openfermion.ipynb

Repositories: every one in the comparison table; releases, licenses, and dates read with `gh` on 2026-12-10.
