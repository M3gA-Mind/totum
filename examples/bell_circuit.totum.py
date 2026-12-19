"""Entangle two qubits and export the circuit to OpenQASM 3."""

q = use("qubits")
circuit = q.hadamard(0), q.controlled_not(0, 1)
pair = q.run(q.start(2), *circuit)

assert q.chances(pair) == {(0, 0): 1 / 2, (1, 1): 1 / 2}


# Prints:
#
#     OPENQASM 3.0;
#     include "stdgates.inc";
#     qubit[2] q;
#     bit[2] c;
#     reset q;
#     h q[0];
#     cx q[0], q[1];
#     c = measure q;
#
@main
def export_bell_circuit():
    """Print the circuit with a measurement of both qubits."""
    print(q.openqasm(2, *circuit, measure=True), end="")
