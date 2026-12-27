---
description: Where the laws of entanglement, circuits, and stabilizer tables hold.
---
# Information ranges

These laws cover qubits, entanglement, and circuits. The [range catalog](../ranges.md) describes how Totum checks their ranges. A case outside a range is an error and not `False`. A state whose chances do not add up to 1, for example, is refused and is not told that it fails the law.

| Law | Program | Holds when |
| --- | --- | --- |
| `stands_alone` | `entanglement` | The chances of the state add up to 1, and the places are different qubits of it. |
| `a_known_pair_mirrors_its_tangle` | `entanglement` | Exactly two qubits, in a state whose chances add up to 1. |
| `one_partner_at_a_time` | `entanglement` | Every tangle is from 0 to 1. |
| `no_message` | `nonlocality` | The chances of the state add up to 1, and the gate leaves the far qubit alone. |
| `is_a_fourier_sum` | `quantum_algorithms` | The number of qubits is a whole number, one or more. |
| `circuits_do_the_same` | `qubits` | The number of qubits is a whole number, one or more. |
| `erasing_costs_kt_ln2_a_bit` | `erasure` | The work is a plain number, a multiple of k T, and the bits are not below zero. |
| `information_pays_for_work` | `erasure` | The work, the free energy change, and the information are plain numbers, multiples of k T and nats, and the information is not below zero. |
| `cramer_rao` | `limits` | A whole number of measurements, at least one, and Fisher information above zero. |
| `berg_purcell_limit` | `limits` | The error squared is a number without units, not below zero, and the diffusion constant, the radius, the concentration, and the time are above zero. |
| `holevo_schumacher_westmoreland` | `limits` | A nonempty list of exact qubit states, each with an exact chance; the chances sum to one. |
| `describes` | `stabilizers` | The checks are as many as the qubits, real, and commuting, and none follows from another. |

## Finite-size code crossings

`code_thresholds.crossing` uses an odd distance from 3 and increasing exact unitless chances
from 0 to 1/2. Supply one polynomial per size, for at most 64 locations. The open search range
must contain exactly one sign-changing tie. Endpoint ties and tangencies are excluded. The
certified interval has width at most 1/1000000. The bundled `final_only_counts` uses a Code, a
positive whole number of rounds, and basis Z or X, with at most 64 fault locations and 16,384
final syndrome/parity classes.

`faulty_mending.scaled_fail` uses an odd distance from 3, an exact unitless chance strictly
between zero and the threshold, and an exact prefactor. A crossing
interval uses its lower endpoint. `distance_for` also needs an exact target strictly between
zero and one and searches through distance 100001. The reported distance is for the formula,
whose loss is checked against the exact curves in `code_thresholds`.
