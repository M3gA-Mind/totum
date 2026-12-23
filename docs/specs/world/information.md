---
description: The quantum information layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: quantum information

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/information/`](../../../src/lib/information).

## Quantum information

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `qubits` | any number of systems with two states, and circuits of gates that turn them | gates keep the chances; when two circuits do the same; measurements; OpenQASM 3 export | up to 4096 outcomes with an amplitude, or 8 qubits as a matrix, and no noise; export supports H, X, Z, S, T, inverse S and T, CNOT, SWAP, and Toffoli | `spin` | defined |
| `physical_qubits` | particles, atoms, light, and circuits that have two levels of their own | levels from spin, charge, mass, and g; pulses as gates; links that make gates of two; the energy of a superconducting qubit | the wave is weak and fits one step only; the rest of the world is left out | `magnetic_moments`, `sources` | defined |
| `entanglement` | qubits whose whole is known better than its parts | how much a part shares with the rest; a known whole as one qubit and the rest in matched pairs (Schmidt); when a noisy pair is entangled, and how much of it is, in the mirror and in bits; one partner at a time | mixtures of two qubits, or any number if the whole is fully known | `mixed_states` | defined |
| `quantum_information` | states that are sent, hidden, or told apart | what can be copied; moving a state and its entanglement; two bits in one qubit; the best guess between two states; a key that shows who listened | always; the key is as safe as its proof by Shor and Preskill, which is quoted | `entanglement` | defined |
| `quantum_algorithms` | a circuit that asks a question about every outcome at once | finding a hidden sum, one among many, a phase, and the factors of 15; the Fourier circuit | gates without errors, and at most 12 qubits | `qubits` | defined |
| `stabilizers` | many qubits, by the products of Pauli matrices that are sure | gates and measurements as changes of a short table, which says the same as the full state | Hadamard gates, quarter turns, and controlled flips, but no eighth of a turn | `qubits` | defined |
| `error_correction` | one qubit that is spread over several | which errors a code can mend; codes of 5, 7, and 9 qubits; a small turn becomes a whole flip or none | the checks themselves are measured without errors | `stabilizers` | defined |
| `faulty_mending` | a line of qubits whose checks are read by faulty gates and measurements, again and again | the loss of a stored bit summed exactly over every fault, for 3, 5, and 7 qubits; the best decoder over all rounds against one that mends each round; the size a target loss asks for | line-code bit flips; at most 16 readings in the exact all-readings sums; sizing uses the Fowler fit with a supplied threshold or a certified finite-size crossing interval | `error_correction`, `sources` | defined |
| `fault_tolerant_surface_code` | one logical qubit under Pauli faults and wrong check readings | exact or bounded bit and phase loss with optimal and final-syndrome decoders; rotated distance-3 and distance-5 patches | independent fault locations, a perfect final syndrome, up to 256 locations and 200,000 retained histories | `error_correction`, `stabilizers`, `sources` | defined |
| `code_thresholds` | two sizes of a quantum code under one noise protocol | exact loss polynomials and certified finite-size crossings for repetition and rotated surface codes; test the sizing fit against exact losses | one polynomial per size and at most 64 independent locations; final-only sums up to 16,384 syndrome/parity classes; no infinite-family limit | `faulty_mending`, `fault_tolerant_surface_code` | defined |
| `nonlocality` | results of measurements far apart | the quantum limit for every state; plans made in advance fail even without averages; no message can be sent | always | `entanglement` | defined |
| `limits` | qubit ensembles, three-qubit states, phase probes, and local spin observables | Holevo, strong subadditivity, phase precision, and Lieb–Robinson bounds | finite qubit ensembles and measurements, three qubits, noiseless phase encoding, and finite open chains | `measurement`, `mixed_states`, `matrices`, `probability` | defined |
| `erasure` | memories in a heat bath, and cycles steered by a measurement | Landauer's k T ln 2 to erase a bit, as a rise in free energy; the Sagawa–Ueda work bound with feedback | mean works over many runs in one bath | `canonical_ensemble`, `constants`, `sources` | defined |
