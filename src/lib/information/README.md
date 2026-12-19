# information

Quantum information: qubits, the gates and circuits that turn them, the real things that can be
qubits, entanglement, what no plan made in advance can explain, what can be sent and hidden,
algorithms, and the correction of errors. It builds on `foundations` (`constants`, `matrices`,
`simulation`), `particles` (`particles`), `quantum` (`angular_momentum`, `magnetic_moments`,
`mixed_states`, `spin`, `spin_chains`, `superposition`, `time_evolution`), `bulk`
(`statistical_mechanics`), and `fields` (`polarization`).

| Program | What it claims |
| --- | --- |
| [`entanglement`](entanglement.totum.py) | When a whole is known and its parts are not: shared bits, a state as matched pairs, noisy pairs, cats, and swapping. |
| [`error_correction`](error_correction.totum.py) | How checks mend a qubit without looking at it, in codes of three to nine qubits. |
| [`faulty_mending`](faulty_mending.totum.py) | Mending when gates and readings fail too: the loss of a bit summed over every fault, and the size that a target asks for. |
| [`limits`](limits.totum.py) | How much a measurement learns, how three parts share information, how precisely probes resolve a phase, and how fast observables can spread along a chain. |
| [`nonlocality`](nonlocality.totum.py) | The quantum limit on correlations, two proofs that answers are not waiting to be found, and why no message gets through. |
| [`physical_qubits`](physical_qubits.totum.py) | Real things as qubits: levels from spin, charge, mass, and g, and the pulses that make each gate. |
| [`quantum_algorithms`](quantum_algorithms.totum.py) | Asking once about everything: a hidden sum, a search, the Fourier circuit, phases, and the factors of 15. |
| [`quantum_information`](quantum_information.totum.py) | What can be copied, moved, hidden, and told apart: teleportation, two bits in one qubit, and keys that show who listened. |
| [`qubits`](qubits.totum.py) | Systems with two states: gates, circuits and how to undo them, and measuring some of the qubits. |
| [`stabilizers`](stabilizers.totum.py) | Hundreds of qubits in a short table, and where that stops. |

## Writing a circuit

```python totum
q = use("qubits")

# Two qubits at 0. A Hadamard gate, then a controlled not, entangles them.
pair = q.run(q.start(2), q.hadamard(0), q.controlled_not(0, 1))

assert q.chances(pair) == {(0, 0): 1 / 2, (1, 1): 1 / 2}
print(sample(q.chances(pair), 5, seed=1))  # five times, what both qubits show
```

A state is a dictionary from each outcome to its amplitude, and lists only those that can happen.
All gates are exact, so the chances above are equal to a half, and not only close to it. `turned`
takes a share of a whole turn. A state may have at most 4096 outcomes, which 12 qubits can fill.

## How to check

```sh
uv run totum src/lib/information
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
