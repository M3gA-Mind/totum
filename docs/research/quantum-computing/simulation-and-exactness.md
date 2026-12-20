# Exact amplitudes, efficient simulation, and Bell checks

A companion to the [quantum computing review](README.md). Totum keeps every number exact
or gives it a guaranteed error bound ([ADR 0004](../../adr/0004-bound-the-error-of-inexact-numbers.md)).
This page asks how far exactness can go for quantum amplitudes, and when a quantum system
can be simulated on an ordinary computer at all.

## What Totum does today

`Amplitude` holds a real and an imaginary `Quantity`
([`amplitudes.py`](../../../src/totum/numbers/amplitudes.py)). `phase(angle)` computes
`cos` and `sin`, which are bounded, and `1 / sqrt(2)` is bounded too. So in the
[superposition program](../../../src/lib/quantum/superposition.totum.py) the dark port of an
interferometer is checked with `agrees(0, ...)`, and in the
[spin program](../../../src/lib/quantum/spin.totum.py) the Tsirelson bound is checked with
`agrees(abs(total), 2 * sqrt(2))`. The language spec says why this is weak: `agrees` passes
whenever the bounds overlap, and "bounds assume the worst and never cancel, so `x - x` is not
exactly zero if `x` is inexact" ([language.md](../../specs/language.md)). Every one of these
numbers is in fact an exact algebraic number.

## Exact rings for amplitudes

### The Clifford+T ring

Write ω = e^(iπ/4). The ring Z[1/√2, i], also written D[ω], consists of the numbers

    (a + b i + c √2 + d i √2) / 2^n,   with a, b, c, d integers and n ≥ 0

([Giles and Selinger 2013](https://doi.org/10.1103/PhysRevA.87.032332)). The results:

- Kliuchnikov, Maslov and Mosca proved that a 2 x 2 unitary is a product of Clifford and T
  gates if and only if its entries lie in this ring, and gave a synthesis algorithm with
  optimal Hadamard and T counts ([KMM, arXiv:1206.5236](https://arxiv.org/abs/1206.5236)).
- Giles and Selinger proved the conjecture for any number of qubits: a 2^n x 2^n unitary
  has an exact Clifford+T circuit, with ancillas, if and only if its entries lie in the
  ring, and one ancilla always suffices. Without ancillas the determinant must also be a
  particular root of unity. They note the circuits they synthesize are "very far from
  optimal" ([Giles and Selinger 2013](https://doi.org/10.1103/PhysRevA.87.032332)).
- Subrings give smaller gate sets. A unitary has an exact circuit (with one ancilla) over
  {X, CX, CCX, H}, the universal Toffoli-Hadamard set, if and only if it equals W / √2^q for
  an integer matrix W; adding S allows Gaussian-integer W. The same paper characterizes
  the subrings Z[1/2], Z[1/√2], Z[1/(i√2)] and Z[1/2, i]
  ([Amy, Glaudell and Ross 2020](https://doi.org/10.22331/q-2020-04-06-252)).
- Angles outside the ring are approximated, not represented. Ross and Selinger's gridsynth
  finds the shortest Clifford+T approximation of a z-rotation to within ε, typically with
  T-count 3 log2(1/ε) + O(log log(1/ε))
  ([Ross and Selinger 2016](https://www.mathstat.dal.ca/~selinger/papers/papers/gridsynth.pdf)).
  That is the same contract as a Totum bounded quantity: an exact object plus a
  guaranteed distance from the intended one.
- The diagrammatic view agrees: the π/4 fragment of the ZX-calculus is complete for
  Clifford+T, and "represents exactly all the matrices over some finite dimensional
  extension of the ring of dyadic rationals"
  ([Jeandel, Perdrix and Vilmart 2018](https://doi.org/10.1145/3209108.3209131)).

### Why this suits Totum

- **Equality is decidable.** Two elements are equal when their reduced coefficients are
  equal. No bound is needed, so `assert x == y` is a fact rather than an agreement.
- **Probabilities stay exact.** |x|² of an element of D[ω] lies in the real subring
  Z[1/√2]. For example cos²(π/8) = (2 + √2)/4, the chance of finding a spin "up" at 45° from
  its axis. (Own illustration.)
- **Order is decidable too.** The sign of p + q√2 with rational p and q can be found
  exactly by comparing p² with 2q² and checking signs, so `<` never needs to raise. (Own
  illustration; elementary algebra.)
- **No dependency.** Four `Fraction` coefficients, or integers and a power of two, are
  enough.

### Beyond π/4: cyclotomic fields

Every root of unity e^(2πik/n) lives in the cyclotomic field Q(ζ_n), whose elements are
polynomials in ζ_n with rational coefficients, reduced modulo the n-th cyclotomic
polynomial; the field has dimension φ(n) over Q. Sums, products and inverses are exact. This
covers phases at any rational fraction of a turn, cos(2πk/n) and sin(2πk/n), so most of the
"waves" in textbook quantum mechanics with rational angles. (Standard algebra, stated here
without a source from this review.) What it does not cover: e^(iθ) for θ not a rational
multiple of π, which includes time evolution e^(-iEt/ħ) with measured energies. Those stay
bounded `Quantity` values.

Costs to expect, from first principles rather than from any benchmark: coefficients grow
under repeated multiplication, so long circuits need reduction; deciding the sign of a real
element of Q(ζ_n) for large n needs more than the √2 trick above; and a state on n qubits
still has 2^n entries. No source reviewed here measures exact cyclotomic simulation against
floating point, so its speed for Totum is an open question.

### A sketch (proposal, not a feature)

*Done since, as `turn(share)`: see
[ADR 0013](../../adr/0013-hold-quantum-amplitudes-exactly.md). What follows is the first idea.*

```python
# Proposal, not a feature: exact amplitudes for the CHSH theorem in spin.totum.py.
w = root_of_unity(1, 16)  # e^(i pi/8)
sqrt2 = w**2 + w**14  # exactly sqrt(2)
singlet = {("up", "down"): 1 / sqrt2, ("down", "up"): -1 / sqrt2}


@theorem
def entangled_spins_reach_the_quantum_limit():
    total = chsh(lambda a, b: correlation(singlet, a, b), (0, 2), (1, 3))  # eighth turns
    return abs(total) == 2 * sqrt2  # equality, where today the program needs agrees
```

Angles are given in eighths of a turn. The CHSH total only needs √2, but `pointing` uses
half angles, so a spin state at π/4 needs cos(π/8) = √(2 + √2)/2, which is not in
Z[1/√2, i]. The spin program would need the sixteenth roots of unity. Choosing the field
is therefore part of writing an exact program.

## When is classical simulation efficient?

The useful question is not whether a system is quantum but which structure it has. Each
method below is efficient for one structure and exponential in something else.

| Method | Exploits | Cost grows with | Exact? | Tools |
| --- | --- | --- | --- | --- |
| Dense state vector | nothing | 2^n in qubits n | can be, with exact rings | most SDKs; LIQUi\|> ran ~30 qubits in 32 GB |
| Stabilizer tableau | Clifford gates, Pauli measurements | polynomial in n and gates | yes: bits and signs | CHP, Stim |
| Stabilizer rank | few non-Clifford gates | about 2^(0.23 t) in T count t | sampling is approximate | Bravyi-Gosset; ZX-reduced variants |
| Tensor networks | limited entanglement or shallow depth | set by the contraction plan | floating in practice | quimb, Pan-Zhang |
| Decision diagrams | repeated structure in amplitudes | number of distinct sub-vectors | floating in practice | MQT DDSIM |
| Master equations | small open systems | Hilbert space dimension squared | floating | QuTiP 5 |

### Stabilizer circuits: polynomial and exact

The Gottesman-Knill theorem says a circuit of CNOT, Hadamard and phase gates can be
simulated efficiently. Aaronson and Gottesman removed Gaussian elimination at the cost of
twice the memory, wrote CHP, which "can handle thousands of qubits easily", and proved that
simulating stabilizer circuits is complete for the class ⊕L, so such circuits "are probably
not even universal for classical computation"
([Aaronson and Gottesman 2004](https://doi.org/10.1103/PhysRevA.70.052328)). The state is a
table of bits plus signs: exact by construction.

Stim makes measurement linear rather than quadratic by tracking the inverse tableau, uses
cache-friendly layout and 256-bit SIMD, and samples many shots at once by propagating Pauli
frames against one reference sample. It analyses a distance-100 surface code circuit (20,000
qubits, 8 million gates, 1 million measurements) in 15 seconds, then samples at 1 kHz; the
author reports one or more orders of magnitude over earlier tools at large sizes, and notes
graphsim beat it on multi-level distillation
([Gidney 2021](https://doi.org/10.22331/q-2021-07-06-497)). Those are the author's own
benchmarks on a laptop.

### A few T gates: stabilizer rank

Any Clifford+T circuit with t T gates can be run as a Clifford circuit on t "magic" states.
Writing those as a sum of χ stabilizer states makes the cost about χ times a stabilizer
simulation. Bravyi and Gosset sample the output with cost exponential only in t, with
exponent γ ≤ 0.228, and simulated a 40-qubit hidden-shift circuit with nearly 50 T gates
([Bravyi and Gosset 2016](https://doi.org/10.1103/PhysRevLett.116.250501)). Bravyi et al.
extended this to Clifford plus arbitrary diagonal gates and simulated 40 to 50 qubits with
over 60 non-Clifford gates "without resorting to high-performance computers"
([Bravyi et al. 2019](https://quantum-journal.org/papers/q-2019-09-02-181/pdf/)). Kissinger
and van de Wetering interleaved these decompositions with ZX-calculus simplification and
report decompositions "many orders of magnitude smaller", exact norm calculations on random
50- and 100-qubit circuits with up to 70 T gates, and hidden-shift circuits with over 1000 T
gates ([Kissinger and van de Wetering 2022](https://doi.org/10.1088/2058-9565/ac5d20)).

### Tensor networks and decision diagrams

A tensor network writes the circuit as a graph of small tensors and contracts it; the cost
depends on the order of contraction. Pan and Zhang computed 2 x 10^6 exact amplitudes of
Google's 53-qubit, 20-cycle Sycamore circuit on 60 GPUs
([Pan and Zhang 2022](https://doi.org/10.1103/PhysRevLett.128.030501)), and generated 10^6
samples with fidelity about 0.0037 in about 15 hours on 512 GPUs, "the first time" the
supremacy sampling task was solved classically in practice, by their account
([Pan, Chen and Zhang 2022](https://doi.org/10.1103/PhysRevLett.129.090502)).

Decision diagrams store a state vector as a graph that shares repeated sub-vectors, so
states with structure take little memory
([Zulehner and Wille 2019](https://doi.org/10.1109/TCAD.2018.2834427); cited, not read).
Burgholzer, Ploier and Wille showed that, as with tensor networks, the order of operations
matters, and report heuristic orders "frequently yielding speedups of several orders of
magnitude" ([arXiv:2203.00703](https://arxiv.org/abs/2203.00703)).

Both are exact in principle but use floating-point numbers in the tools reviewed here.

### Open systems: QuTiP

QuTiP 5 solves master equations and other open-system dynamics, with a new data layer
(sparse CSR, diagonal, dense, and JAX formats) and sub-packages for circuits and optimal
control ([Lambert et al. 2026](https://doi.org/10.1016/j.physrep.2025.10.001)). Its
representation of a "quantum object" with dimensions and type (ket, operator,
superoperator) is the closest model in this review to a first-class state and operator, but
it is floating point throughout.

### What a Totum checker can do with this

Before running a quantum computation, count qubits and non-Clifford operations, and pick:

1. **Clifford only:** a stabilizer tableau. Exact and cheap. The Bell test, teleportation
   and error-correcting codes fit here.
2. **Small:** a dense exact state vector in the cyclotomic ring, up to a stated size.
3. **Neither:** raise `ChemError` saying how many qubits or non-Clifford gates the program
   uses and what the limit is. Do not fall back to floating point.

This is "reject, do not guess" applied to cost. Larger methods (stabilizer rank, tensor
networks) are worth having only behind an ADR, since a fast implementation means a runtime
dependency or a lot of code.

## Bell and contextuality checks

Totum's `spin` program already proves that no fixed answers exceed 2 in the CHSH sum, by
trying all 16 assignments, and that the singlet reaches 2√2, within bounds. Two exact
additions follow from this review.

**Tsirelson as an equality.** With exact amplitudes, the singlet's CHSH total at the best
angles is exactly 2√2, so `quantum_limit` can be tested with `==` at the limit and `<`
elsewhere, with no overlap error possible.

**The Mermin-Peres square.** Mermin gave a nine-observable proof of the Kochen-Specker
theorem, "requiring no intricate geometric argument"
([Mermin 1990](https://doi.org/10.1103/PhysRevLett.65.3373); abstract only). In the usual
form (own illustration, following the standard presentation):

| | | |
| --- | --- | --- |
| X⊗I | I⊗X | X⊗X |
| I⊗Y | Y⊗I | Y⊗Y |
| X⊗Y | Y⊗X | Z⊗Z |

Each row multiplies to +I. The first two columns multiply to +I and the third to −I. Any
assignment of ±1 to the nine entries makes the product of all row products equal to the
product of all column products, so the two cannot be +1 and −1. A library theorem can check
both halves exactly: the operator products with Pauli algebra over {±1, ±i}, and the
impossibility by trying all 512 assignments, just as `no_fixed_answers_go_beyond_two` does
for CHSH. The phrase "contextuality supplies the magic" refers to a stronger result: Howard
et al. prove an equivalence between the onset of contextuality and the possibility of
universal quantum computation by magic-state distillation
([Howard et al. 2014](https://doi.org/10.1038/nature13460); abstract only, so the exact
setting of the theorem is not checked here). It explains why the cheap stabilizer regime
above is exactly the non-contextual one, and why non-Clifford gates are where classical
simulation gets expensive.

## Sources

- Kliuchnikov, Maslov and Mosca, Fast and efficient exact synthesis of single qubit
  unitaries generated by Clifford and T gates, 2012-2013. https://arxiv.org/abs/1206.5236
- Giles and Selinger, Exact synthesis of multiqubit Clifford+T circuits, Phys. Rev. A 87,
  032332, 2013. https://doi.org/10.1103/PhysRevA.87.032332
- Amy, Glaudell and Ross, Number-theoretic characterizations of some restricted Clifford+T
  circuits, Quantum 4, 252, 2020. https://doi.org/10.22331/q-2020-04-06-252
- Ross and Selinger, Optimal ancilla-free Clifford+T approximation of z-rotations, QIC
  16(11-12), 2016. https://doi.org/10.26421/QIC16.11-12 ;
  https://www.mathstat.dal.ca/~selinger/papers/papers/gridsynth.pdf
- Jeandel, Perdrix and Vilmart, A complete axiomatisation of the ZX-calculus for Clifford+T,
  LICS 2018. https://doi.org/10.1145/3209108.3209131 ; Completeness of the ZX-calculus,
  LMCS 2020. https://arxiv.org/abs/1903.06035 (abstract only)
- Coecke and Duncan, Interacting quantum observables, New J. Phys. 13, 043016, 2011.
  https://doi.org/10.1088/1367-2630/13/4/043016 (abstract only)
- Kissinger and van de Wetering, PyZX, EPTCS 318, 2020. https://doi.org/10.4204/EPTCS.318.14
- Aaronson and Gottesman, Improved simulation of stabilizer circuits, Phys. Rev. A 70,
  052328, 2004. https://doi.org/10.1103/PhysRevA.70.052328
- Gidney, Stim, Quantum 5, 497, 2021. https://doi.org/10.22331/q-2021-07-06-497 ;
  https://github.com/quantumlib/Stim
- Bravyi and Gosset, Improved classical simulation of quantum circuits dominated by Clifford
  gates, PRL 116, 250501, 2016. https://doi.org/10.1103/PhysRevLett.116.250501
- Bravyi et al., Simulation of quantum circuits by low-rank stabilizer decompositions,
  Quantum 3, 181, 2019. https://quantum-journal.org/papers/q-2019-09-02-181/pdf/
- Kissinger and van de Wetering, Simulating quantum circuits with ZX-calculus reduced
  stabiliser decompositions, QST 7, 044001, 2022. https://doi.org/10.1088/2058-9565/ac5d20
- Pan and Zhang, Simulation of quantum circuits using the big-batch tensor network method,
  PRL 128, 030501, 2022. https://doi.org/10.1103/PhysRevLett.128.030501 (abstract only)
- Pan, Chen and Zhang, Solving the sampling problem of the Sycamore quantum circuits, PRL
  129, 090502, 2022. https://doi.org/10.1103/PhysRevLett.129.090502
- Zulehner and Wille, Advanced simulation of quantum computations, IEEE TCAD, 2019.
  https://doi.org/10.1109/TCAD.2018.2834427 (cited via later papers; not read)
- Burgholzer, Ploier and Wille, Simulation paths for quantum circuit simulation with
  decision diagrams, 2022. https://arxiv.org/abs/2203.00703
- Wille et al., The MQT handbook, QSW 2024. https://doi.org/10.1109/qsw62656.2024.00013
  (abstract and section II)
- Lambert et al., QuTiP 5, Physics Reports 1153, 2026.
  https://doi.org/10.1016/j.physrep.2025.10.001 (abstract and introduction)
- Wecker and Svore, LIQUi|>, 2014. https://arxiv.org/abs/1402.4467
- Mermin, Simple unified form for the major no-hidden-variables theorems, PRL 65, 3373,
  1990. https://doi.org/10.1103/PhysRevLett.65.3373 (abstract only)
- Howard, Wallman, Veitch and Emerson, Contextuality supplies the 'magic' for quantum
  computation, Nature 510, 351, 2014. https://doi.org/10.1038/nature13460 (abstract only)
