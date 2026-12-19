---
description: Formal species, exact stoichiometry, and mass-action rates in a reaction network.
---

# Reaction networks

`network` defines a network using species names. Each reaction is a pair of dictionaries
of positive whole coefficients. An empty dictionary represents the zero complex.

```python
from totum import network

model = network([({"A": 1}, {"A": 1, "C": 1})])
print(model.stoichiometry)
```

```text
((0,), (1,))
```

The rows follow `model.species`, in alphabetical order, and the columns follow the reactions as
supplied. In this example the amount of A stays the same as C is produced. The left-kernel rows
in `model.conservation` give linear combinations of the state that every reaction leaves unchanged.
The solver checks each row by multiplying it by the stoichiometric matrix. `model.certificate` is a
JSON-safe record of the formal complexes and these results. The standard-library-only function
`totum.certificates.check_network_certificate` rebuilds the matrix from the complexes, checks each
conservation form and that the forms span the whole left kernel, then recomputes exact deficiency
and weak reversibility without using the network solver. It refuses a missing form or changed
structural result. This certificate checks structure and conservation; it does not certify rate
equations or the deficiency-zero theorem.

`model.rates(states, constants)` makes mass-action rates. Supply one unknown concentration per
species, in a dictionary keyed by name, and one exact number or formula per reaction. The result
can be passed directly to a motion proof such as `lasts`, or to `change` to show the derivative of
a conserved combination.

The deficiency is the number of distinct complexes less the number of connected components of
the undirected reaction graph and the rank of the stoichiometric matrix. A network is weakly
reversible when every directed reaction belongs to a cycle:

```python
from totum import network

a, b = {"A": 1}, {"B": 1}
model = network([(a, b), (b, a)])
assert model.deficiency == 0 and model.weakly_reversible
assert model.deficiency_zero_applies([1, 2])
```

For mass-action reactions with positive rate constants, these two conditions meet the hypotheses
of the deficiency-zero theorem. The theorem gives one positive steady state in each positive
stoichiometric compatibility class, meaning the positive concentrations that differ by a vector
in the column space of the stoichiometric matrix. `deficiency_zero_applies` checks both structural
conditions and requires exact positive rate constants. A formula that depends on unknowns could
depend on the state, so it cannot meet this check.
The equilibrium conclusion rests on the published theorem. [Feinberg, Theorem 4.1](https://www.mit.edu/~jadbabai/ESE680/Fei87a.pdf#page=24)
