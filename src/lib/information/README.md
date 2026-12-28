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
| [`erasure`](erasure.totum.py) | The least work to erase a bit, k T ln 2, as a rise in free energy, and the most work a measurement can pay for; checked on a bead in a feedback trap and a one-electron Szilard engine. |
| [`error_correction`](error_correction.totum.py) | How checks mend a qubit without looking at it, in codes of three to nine qubits. |
| [`faulty_mending`](faulty_mending.totum.py) | Mending when gates and readings fail too: the loss of a bit summed over every fault, and the size that a target asks for. |
| [`fault_tolerant_surface_code`](fault_tolerant_surface_code.totum.py) | Logical bit and phase loss under Pauli faults and wrong readings, with exact sums or bounds for any one-qubit stabilizer code. |
| [`code_thresholds`](code_thresholds.totum.py) | Certified crossings of exact finite-size logical loss curves and a check of the Fowler sizing fit. |
| [`limits`](limits.totum.py) | How much a measurement learns, how many bits a use qubit letters can carry by the Holevo–Schumacher–Westmoreland theorem, how three parts share information, how precisely probes resolve a phase, the Cramér–Rao bound on any unbiased estimate, and how fast observables can spread along a chain. |
| [`nonlocality`](nonlocality.totum.py) | The quantum limit on correlations, two proofs that answers are not waiting to be found, and why no message gets through. |
| [`physical_qubits`](physical_qubits.totum.py) | Real things as qubits: levels from spin, charge, mass, and g, and the pulses that make each gate. |
| [`quantum_algorithms`](quantum_algorithms.totum.py) | Asking once about everything: a hidden sum, a search, the Fourier circuit, phases, and the factors of 15. |
| [`quantum_information`](quantum_information.totum.py) | What can be copied, moved, hidden, and told apart: teleportation, two bits in one qubit, and keys that show who listened. |
| [`qubits`](qubits.totum.py) | Systems with two states: gates, circuits, measurements, and OpenQASM export. |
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

## Exporting a circuit

Pass the register size and the same gates you would pass to `run`.

```python totum
q = use("qubits")
print(q.openqasm(2, q.hadamard(0), q.controlled_not(0, 1), measure=True), end="")
```

```text
OPENQASM 3.0;
include "stdgates.inc";
qubit[2] q;
bit[2] c;
reset q;
h q[0];
cx q[0], q[1];
c = measure q;
```

Save the text as a `.qasm` file for an OpenQASM 3 toolchain. Omit `measure=True` to
export only initialization and gates. When included, measurement stores the result from
`q[i]` in `c[i]`.

Export accepts H, X, Z, S, T, inverse S and T, CNOT, SWAP, and Toffoli. It recognizes
an exact matrix regardless of its name and refuses other matrices, including general
rotations and gates with a bound on their error. The toolchain maps the circuit to the
target machine. [OpenQASM standard gates](https://github.com/openqasm/openqasm/blob/main/examples/stdgates.inc)

## Faulty stabilizer memories

```python totum
memory = use("fault_tolerant_surface_code")
line = use("error_correction").three_copies
losses = memory.independent_failures(line, 1, 1 / 10, 1 / 10, 1 / 10)
assert losses["best"] == {"Z": (7 / 250, 7 / 250), "X": (61 / 250, 61 / 250)}
```

`Z` gives the chance of losing a stored bit. `X` gives the chance of losing a stored phase.
Replace `line` with `memory.surface_3` or `memory.surface_5`. The last three chances are
independent bit, phase, and reading faults. Use `logical_failures` to give separate, mutually
exclusive X, Z, and Y fault chances instead. A final noiseless syndrome follows all faulty rounds.

Both decoders return exact rational endpoints. With `most=3`, for example, a history is kept if
at most three locations fault. A Y counts as one fault. The interval width is the exact probability
of every omitted history. Omitting the cutoff sums every history within the work limits, giving
equal endpoints. The program caps each case at 256 fault locations and 200,000 retained histories.

The best decoder uses all readings and chooses the more probable parity for each stored basis.
The final-only decoder uses the lightest net error seen for the final syndrome among the kept
histories. Ties use the smallest packed Pauli mask, with X bits below Z bits. In the two-round
repetition trial with X, Z, Y, and wrong readings each at 1/20, the best bit-loss interval lies
below 0.078 and the final-only interval lies above 0.084.

For both rotated patches, the one-round trial sets the independent bit, phase, and reading
chances to 1/10,000 and keeps histories through three faults. The best-decoder bit and phase
intervals are equal in each patch. Rounded outward, they are 1.79929–1.79931 × 10⁻⁷ at distance 3
and 2.90021–3.98126 × 10⁻¹⁰ at distance 5. The simulator checks the retained success probability
for each decoder and basis by applying the faults to stabilizer tables. A second distance-5 trial
uses two rounds and a cutoff of two faults.

For this example the model's distance-3 to distance-5 loss ratio is between 451 and 621,
against about 1.04 on Sycamore and 2.18 ± 0.09 with offline neural decoding on Willow.
The reported ratios are fits to per-cycle logical loss on actual circuits. The chips have
correlated gate errors, data idling, leakage, and errors in measurement and reset. Willow's
neural decoder uses device data. The model's fault chances were chosen independently of both
experiments and its one-round result includes a perfect final syndrome.
[Sycamore, Fig. 3](https://www.nature.com/articles/s41586-022-05434-1)
[Willow, Fig. 4d](https://www.nature.com/articles/s41586-024-08449-y)

## Finding a finite-size crossing

```python totum
thresholds = use("code_thresholds")
low, high = thresholds.crossing(thresholds.surface_code, thresholds.surface_counts, 3)
assert exact("0.092515") < low < high < exact("0.092517")
```

The distance-3 and distance-5 rotated patches store a bit for one round with independent X faults
and a perfect final syndrome. A minimum-weight correction gives the exact logical loss at each
distance. The crossing lies within the interval above. For repetition lines of length 3, 5 and 7
stored for 1, 2 and 3 rounds, the adjacent crossings lie near 0.048642 and 0.040712, respectively.
These are results for the specified finite sizes and storage times. They give no infinite-family
threshold. The distance-7 surface patch exceeds the final syndrome table limit.

For another family, supply a function taking a distance and returning a `Code`, and a noise
function taking that code and distance and returning a tuple of loss counts ordered by number of
faults. Each entry at weight `k` contributes `count[k] * p**k * (1-p)**(n-k)` for `n` independent
fault locations. Use `final_only_counts(code, rounds, basis)` for X faults when storing Z or Z
faults when storing X. The default search is the open interval from 0 to 1/2. Equal loss at its
ends does not count, and the search refuses zero or multiple sign-changing crossings.

Pass `(low, high)` as the threshold to `faulty_mending.distance_for`. It sizes the Fowler formula
using the lower bound. Fitting the prefactor to distance 3 at a fault chance of 1/1000 gives a
distance-5 estimate below 1/4,000,000. The exact distance-5 loss lies above that target.

The surface noise shares the perfect-readout assumption of a case studied by Dennis et al.
Their critical point concerns an infinite family and optimal decoding. Fowler's fit and Google's
Willow suppression use noisy circuits and different decoders. The device does not provide a
same-noise measurement for these loss curves.
[Dennis et al.](https://arxiv.org/abs/quant-ph/0110143)
[Fowler et al.](https://arxiv.org/abs/1208.0928)
[Google Quantum AI](https://www.nature.com/articles/s41586-024-08449-y)

## How to check

```sh
uv run totum src/lib/information
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
