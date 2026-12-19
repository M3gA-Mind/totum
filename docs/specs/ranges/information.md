---
description: Where the laws of entanglement, circuits, and stabilizer tables hold.
---
# Information ranges

These laws cover qubits, entanglement, and circuits. The [range catalog](../ranges.md) describes how Totum checks their ranges. A case outside a range is an error and not `False`. A state whose chances do not add up to 1, for example, is refused and is not told that it fails the law.

| Law | Program | Holds when |
| --- | --- | --- |
| `stands_alone` | `entanglement` | The chances of the state add up to 1, and the places are different qubits of it. |
| `one_partner_at_a_time` | `entanglement` | Every tangle is from 0 to 1. |
| `no_message` | `nonlocality` | The chances of the state add up to 1, and the gate leaves the far qubit alone. |
| `is_a_fourier_sum` | `quantum_algorithms` | The number of qubits is a whole number, one or more. |
| `circuits_do_the_same` | `qubits` | The number of qubits is a whole number, one or more. |
| `describes` | `stabilizers` | The checks are as many as the qubits, real, and commuting, and none follows from another. |
