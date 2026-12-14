# History, type systems and verified quantum languages

A companion to the [quantum computing review](README.md). It covers the early languages,
the circuit SDKs and intermediate representations, how languages enforce no-cloning, and
the languages whose programs come with proofs.

## The early languages, 1996 to 2014

### Knill's quantum pseudocode (1996)

Not a language but a set of conventions, in a Los Alamos report
([Knill 1996](https://www.osti.gov/biblio/366453); read via the
[scanned PDF](https://quantumpl.github.io/bib/publication/Knill1996/Knill1996.pdf)). Its
model, the quantum random access machine (QRAM), is still the model of nearly every
language since: "a classical machine with access to quantum registers", which prepares,
operates on and measures them. Knill takes "the view that a quantum register is just a
classical register not known to be in a classical state", proposes marking quantum
registers in the text, and names the meta-operations later languages built in: reversing an
operation, conditioning it, and making a classical algorithm reversible.

**What it got right.** The split between classical control and quantum data, and the idea
that inverse and controlled versions of an operation should be derived, not written.
**Where it stopped.** It was informal by design, and the report says the meta-operations
"need to be better formalized".

### QCL (1998)

Bernhard Ömer's Quantum Computation Language has a syntax "derived from classical
procedural languages like C or Pascal" and its own simulator; his 1998 thesis includes a
full implementation of Shor's algorithm ([Ömer 1998](https://tph.itp.tuwien.ac.at/~oemer/doc/qcldoc.pdf);
[project page](https://www.itp.tuwien.ac.at/~oemer/qcl.html)). Selinger later credited it
with "automatic scratch space management and syntactic reversibility of user-defined
quantum operators" ([Selinger 2004](https://doi.org/10.1017/S0960129504004256)).

**Stopped.** Selinger's criticism of QCL and its peers was that they were not guaranteed
free of run-time errors: nothing stopped a program from copying a quantum value.

### QPL (2004): quantum data, classical control

Selinger's QPL is a typed functional language with loops, recursion and structured data,
whose meaning is given by superoperators (maps on density matrices) ordered as a complete
partial order. Its slogan is "quantum data, classical control": data may be in
superposition, but which statement runs next is always classical. No-cloning "is enforced
by the syntax", and "any well-typed program is free of run-time errors"
([Selinger 2004](https://doi.org/10.1017/S0960129504004256)). The types are only `bit` and
`qbit`.

**Right.** A denotational semantics: a program means a superoperator, and two program
fragments are equal exactly when no larger program can tell them apart. Mixed states and
measurement are part of the meaning, not an afterthought.

**Stopped.** A paper language with no implementation at scale.

### Linear types: the quantum lambda calculus (2006)

Selinger and Valiron extended the lambda calculus with quantum types and gave it "a type
system using affine intuitionistic linear logic"
([Selinger and Valiron 2006](https://doi.org/10.1017/S0960129506005238); abstract only). A
linear value must be used exactly once; an affine one at most once. This is the standard
way to make no-cloning a type error: a qubit variable cannot be passed to two places.

### Quipper (2013) and Proto-Quipper

Quipper is a functional language embedded in Haskell for describing families of circuits,
and "can generate quantum gate representations using trillions of gates"
([Green et al. 2013](https://doi.org/10.1145/2491956.2462177); abstract only). Its authors
later explained why it is not type-safe: "Haskell is unable to enforce linearity", so "there
are some well-typed programs that lead to run-time errors", and "as an embedded language,
Quipper has no formal semantics; its behavior is only defined by its implementation"
([Rios and Selinger 2018](https://doi.org/10.4204/EPTCS.266.11)). Proto-Quipper-M is a
stand-alone fragment with a categorical model that distinguishes parameters, known when the
circuit is generated, from state, known when it runs.

**Lesson for Totum.** An embedded language inherits its host's type system. Totum is
embedded in Python on purpose ([ADR 0002](../../adr/0002-embed-the-language-in-python.md)),
so any guarantee Python cannot express has to come from Totum's own checker, not from
Python's types.

### LIQUi|> (2014)

Microsoft's F#-embedded language and simulator. It ran circuits, stabilizer circuits and
Hamiltonian simulations, including a Hubbard-model study and chemistry ground states, and
imported orbital integrals from classical chemistry codes. Its universal simulator was
limited by memory: "32GB of RAM allows roughly 30 qubits", and factoring 8193 took 31 qubits
and 7 million gates ([Wecker and Svore 2014](https://arxiv.org/abs/1402.4467)). The project
page says "the complete platform is freely available on GitHub"; that repository's last
commit was 2018-08-23, and Q# replaced it.

**Right.** Two simulators at different levels (universal and stabilizer), chosen by the
user, and Hamiltonian simulation in the same system as circuits.

## The circuit SDKs and intermediate representations

- **Quil (2016).** An instruction language for a "quantum abstract machine" with classical
  memory, gates defined as parameterised matrices, measurement into classical bits and
  conditional jumps ([Smith, Curtis and Zeng 2016](https://arxiv.org/abs/1608.03355)).
  OpenQASM 3 borrowed its `defcal` keyword from the Quil-T extension
  ([Cross et al. 2022](https://doi.org/10.1145/3505636)).
- **Qiskit, Cirq, Braket.** Python SDKs over floating-point matrices; Qiskit describes its
  transpiler as "an optimizing compiler for quantum programs" that rewrites circuits pass by
  pass ([Javadi-Abhari et al. 2024](https://arxiv.org/abs/2405.08810)). None keeps
  amplitudes exact.
- **Q#.** Derives adjoint and controlled versions of operations and allocates qubits in a
  stack-like scope. A paper analysing the language shows two programs that pass its type
  checker but fail at run time: returning a qubit after its scope ends, and
  `let q2 = q1; CNOT(q1, q2);`, which "is equivalent to cloning the underlying qubit.
  Currently, Q# cannot prevent this issue statically"
  ([Q# as a quantum algorithmic language](https://arxiv.org/abs/2206.03532)).
- **QIR, Catalyst, CUDA-Q.** QIR writes quantum programs as LLVM IR. Catalyst defines an
  MLIR dialect whose operations "consume and produce qubit 'state values'", so circuit data
  flow is visible to ordinary SSA passes, and lowers to LLVM IR with QIR syntax
  ([Catalyst docs](https://docs.pennylane.ai/projects/catalyst/en/stable/modules/mlir.html);
  [Ittah et al. 2024](https://doi.org/10.21105/joss.06720)). CUDA-Q uses an MLIR dialect
  called Quake and also emits QIR (described in
  [arXiv:2604.11599](https://arxiv.org/html/2604.11599v1), a third-party paper).
- **HUGR.** Quantinuum's graph IR, inspired by MLIR, where a qubit output port must have
  exactly one edge, "treating qubit as a linear type", and that rule is re-checked between
  optimisation passes ([HUGR 2025](https://arxiv.org/abs/2510.11420)).

These matter to Totum only if it someday compiles to hardware. The idea worth keeping is
the value-semantics view: a gate takes a qubit value and returns a new one, which makes
linearity a property of the data-flow graph.

## Safer high-level languages

| Language | Mechanism | Claimed benefit | Source |
| --- | --- | --- | --- |
| Silq (2020) | `!`, `qfree`, `const`, `mfree` annotations; automatic uncomputation | 46% shorter than Q# reference solutions, 38% shorter than Quipper (author benchmark) | [Bichsel et al.](https://doi.org/10.1145/3385412.3386007) |
| Tower (2022) | reversible pointer language, history-independent allocator, recursion bounded by classical parameters | first quantum sets that are reversible, history-independent and bounded-time | [Yuan and Carbin](https://doi.org/10.1145/3563297) |
| Qrisp (2024) | `QuantumVariable` types, generalized Unqomp uncomputation | lower resources for Shor's algorithm in their example | [Seidel et al.](https://arxiv.org/abs/2406.14792) |
| Guppy (2024) | linear `qubit` type, static compilation of Python source to HUGR | no-cloning and dropped-qubit errors at compile time | [Koch et al.](https://arxiv.org/abs/2510.12582) |
| Qmod (2025) | `QNum` fixed-point quantum numbers, single reference per scope, phase and amplitude encodings | intent separated from implementation; compiler chooses | [Vax et al.](https://arxiv.org/abs/2502.19368) |

Silq's rule for when uncomputation is safe is worth quoting, because it is the kind of
physical fact a type can carry: it is safe "if (i) the original evaluation of the
uncomputed value can be described classically, and (ii) the variables used to evaluate it
are preserved" ([Silq paper](https://files.sri.inf.ethz.ch/website/papers/pldi20-silq.pdf)).

Guppy, though embedded in Python, does not trace the interpreter; "Guppy code is parsed
separately and statically compiled", which "gives us the flexibility to add new syntactic
constructs, custom type checking, and better error messages"
([Koch et al. 2025](https://arxiv.org/abs/2510.12582)). Its linear lists need an unsafe
escape for indexing, and the paper says so.

## No-cloning: what a description language needs

The no-cloning theorem forbids a physical operation that maps every state ψ to ψ ⊗ ψ. A
type system enforces it by refusing to use a qubit variable twice. That protects programs
that act on physical qubits. It does not apply to a value that describes a state: writing
`plus` twice in a Totum theorem builds two descriptions, which nature allows.

So for Totum:

- States, operators and Hamiltonians, as library values, are ordinary immutable values.
- The no-cloning theorem itself belongs in the library as a law with a theorem, checkable
  exactly on one qubit: no linear map sends both |0> and |+> to |00> and |++>, since
  linearity applied to |+> = (|0> + |1>)/√2 gives (|00> + |11>)/√2, which is not |++>. This
  is the textbook argument, written here as an illustration, not taken from a source above.
- If Totum ever adds a circuit subset meant for hardware, linearity should be checked by
  its own checker reading the source, as Guppy does, and as Totum's checker already reads
  source to reject float literals. Python's types cannot do it, as Quipper showed.

## Verified languages and program logics

### Quantum Hoare logic (2011)

Ying built "a full-fledged Floyd-Hoare logic for both partial and total correctness of
quantum programs", using Selinger's superoperator semantics and quantum predicates as
Hermitian operators, and proved it relatively complete
([Ying 2011](https://doi.org/10.1145/2049706.2049708); abstract only). A predicate is an
observable, and "precondition holds" becomes an expectation value inequality.

### QWIRE (2017)

A circuit language in Coq with linear wire types and a density-matrix semantics, built on
Coq's standard real numbers with its own complex-number and matrix libraries; it has no
program logic (as described in the related work of
[Zhou et al. 2023](https://doi.org/10.1145/3571222)). Repository:
[inQWIRE/QWIRE](https://github.com/inQWIRE/QWIRE).

### SQIR and VOQC (2021)

SQIR is a small circuit language deeply embedded in Coq. Its semantics are matrices of
complex numbers, "but treats matrices symbolically in order to reason about programs that
use an arbitrary number of quantum bits". VOQC is an optimizer written as Coq functions and
proved to preserve that semantics. On 28 circuits it reduced total gate count by 17.8% on
average, against 10.1% for Qiskit, 10.6% for t|ket> and 24.8% for Nam et al.'s unverified
optimizer, and T-count by 41.4% against 42.6% for PyZX
([Hietala et al. 2021](https://doi.org/10.1145/3434318)). The extended version, on 35
circuits, reports 28.5% against 14.4% (Qiskit) and 18.5% (t|ket>), with the caveat that it
does not "claim superiority over existing tools"
([Hietala et al. 2023](https://doi.org/10.1145/3604630)). Coq extraction to OCaml is in the
trusted base.

### Qbricks (2021)

A circuit-building language with a specification language and "Hybrid Quantum Hoare
Logic", discharged by SMT solvers through Why3, using higher-order path sums as the symbolic
representation of states. It verified parametric implementations of Shor's order finding,
phase estimation and Grover search ([Chareton et al. 2021](https://arxiv.org/abs/2003.05841);
DOI [10.1007/978-3-030-72019-3_6](https://doi.org/10.1007/978-3-030-72019-3_6)). CoqQ's
authors note it is "proved sound in Why3 with only two assumed theorems about trigonometric
function sine".

### Giallar (2022)

Push-button verification of real Qiskit passes: no manual specifications, invariants or
proofs. Three loop templates with inferred invariants, and a symbolic circuit
representation with rewrite rules, checked by SMT. It verified 44 of 56 passes across 13
versions (v0.19 to v0.32). Of the 12 it could not verify, eight deal with pulses, two call
external solvers (Z3, CPLEX), one uses randomized routing, and one, `UnitarySynthesis`,
"produces an approximated circuit within a given error bound", which "cannot be verified
without a proper way to specify and reason about the error bound". Bugs found and confirmed
by Qiskit include a gate-merging pass that ignored classical conditions, and a commutation
pass that wrongly assumed commutation is transitive
([Tao et al. 2022](https://doi.org/10.1145/3519939.3523431)). VOQC's authors point out that
Giallar checks local equivalences and "does not provide a way to describe general quantum
states" ([Hietala et al. 2023](https://doi.org/10.1145/3604630)).

### CoqQ (2023)

A quantum programming language deeply embedded in Coq with a program logic proved sound
against a denotational semantics built on MathComp and MathComp Analysis. Assertions use
Dirac notation, and proofs can use local and parallel reasoning
([Zhou et al. 2023](https://doi.org/10.1145/3571222); abstract and related work read).

### What the verified languages teach

- **Exact semantics first.** Every one of them fixes a precise mathematical meaning
  (matrices, superoperators, path sums) and proves programs against it. Totum's exact
  amplitudes would give it the same footing without a proof assistant, for concrete cases.
- **Approximation is the gap.** Giallar's unverifiable pass is the one that approximates.
  A rewrite that is correct "within ε" needs ε as part of the value, which is what
  Totum's `Quantity` bound is.
- **Concrete checks are cheaper than proofs, and Totum already relies on them.** ADR 0002
  records that Totum has no proof kernel and that theorems cover the concrete cases they
  compute. Translation validation (compute both sides exactly and compare) is the
  verification style that fits.

## Sources

- Knill, Conventions for quantum pseudocode, LANL LAUR-96-2724, 1996.
  https://www.osti.gov/biblio/366453 ;
  https://quantumpl.github.io/bib/publication/Knill1996/Knill1996.pdf
- Ömer, A procedural formalism for quantum computing, 1998.
  https://tph.itp.tuwien.ac.at/~oemer/doc/qcldoc.pdf ; https://www.itp.tuwien.ac.at/~oemer/qcl.html
- Selinger, Towards a quantum programming language, MSCS 14(4):527-586, 2004.
  https://doi.org/10.1017/S0960129504004256 ; https://www.mathstat.dal.ca/~selinger/papers/qpl.pdf
- Selinger and Valiron, A lambda calculus for quantum computation with classical control,
  MSCS 16(3), 2006. https://doi.org/10.1017/S0960129506005238 (abstract only)
- Green et al., Quipper, PLDI 2013. https://doi.org/10.1145/2491956.2462177 (abstract only)
- Rios and Selinger, A categorical model for a quantum circuit description language, EPTCS
  266, 2018. https://doi.org/10.4204/EPTCS.266.11
- Wecker and Svore, LIQUi|>, 2014. https://arxiv.org/abs/1402.4467 ; Microsoft Research
  project page: https://www.microsoft.com/en-us/research/project/language-integrated-quantum-operations-liqui/
- Smith, Curtis and Zeng, A practical quantum instruction set architecture, 2016.
  https://arxiv.org/abs/1608.03355
- Cross et al., OpenQASM 3, ACM TQC 3(3), 2022. https://doi.org/10.1145/3505636
- Javadi-Abhari et al., Quantum computing with Qiskit, 2024. https://arxiv.org/abs/2405.08810
- Q# as a quantum algorithmic language, 2022. https://arxiv.org/abs/2206.03532
- Ittah et al., Catalyst, JOSS 9(99):6720, 2024. https://doi.org/10.21105/joss.06720 ;
  https://docs.pennylane.ai/projects/catalyst/en/stable/modules/mlir.html
- Kulkarni et al., OpenQASM 3.0 to CUDA-Q transpilation, 2026.
  https://arxiv.org/html/2604.11599v1 (abstract and background only)
- HUGR, 2025. https://arxiv.org/abs/2510.11420
- Bichsel et al., Silq, PLDI 2020. https://doi.org/10.1145/3385412.3386007
- Yuan and Carbin, Tower, OOPSLA 2022. https://doi.org/10.1145/3563297
- Seidel et al., Qrisp, 2024. https://arxiv.org/abs/2406.14792
- Koch et al., Guppy, 2025. https://arxiv.org/abs/2510.12582
- Vax et al., Qmod, 2025. https://arxiv.org/abs/2502.19368
- Ying, Floyd-Hoare logic for quantum programs, TOPLAS 33(6), 2011.
  https://doi.org/10.1145/2049706.2049708 (abstract only)
- Hietala et al., A verified optimizer for quantum circuits, POPL 2021.
  https://doi.org/10.1145/3434318 ; TOPLAS 2023. https://doi.org/10.1145/3604630
- Chareton et al., Qbricks, ESOP 2021. https://arxiv.org/abs/2003.05841
- Tao et al., Giallar, PLDI 2022. https://doi.org/10.1145/3519939.3523431
- Zhou et al., CoqQ, POPL 2023. https://doi.org/10.1145/3571222
