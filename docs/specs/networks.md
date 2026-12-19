---
description: Exact stoichiometry, mass-action rates, and unit-bearing exchange bounds in a reaction network.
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


## A network with a boundary

Use `exchange` for a species that can cross the boundary. A `medium` names a set of these
exchange limits so a theorem can name the conditions it uses.

```python totum
bath = medium(
    "water bath",
    [
        exchange("feed", taken_up=quantity("2 mmol/s")),
        exchange("outlet", given_off=quantity("3 mmol/s")),
    ],
)
model = network(
    [({"feed": 1}, {"inside": 1}), ({"inside": 1}, {"outlet": 1})],
    composition={"feed": water, "inside": water, "outlet": water},
    medium=bath,
)

assert model.internal_species == ("inside",)
assert model.boundary_species == ("feed", "outlet")


@theorem
def water_bath_caps_the_feed():
    return bath.allows("feed", quantity("-0.002 mol/s")) and not (
        bath.allows("feed", quantity("-3 mmol/s"))
    )
```

The names in the maps distinguish roles such as feed and outlet even when both stand for water.
The example sets hypothetical limits. They are exact declarations in the model.

Each exchange has a coefficient of −1 in its named species row and zero elsewhere. This follows
[BiGG](https://bigg.ucsd.edu/models/iML1515/reactions/EX_glc__D_e) and the convention used by
[SBML FBC tooling](https://matthiaskoenig.github.io/sbmlutils/packages/fbc/). The signed flux is
negative for uptake and positive for secretion. Give non-negative magnitudes for `taken_up` and
`given_off`. An omitted direction has a zero limit. The bounds include their endpoints.
The units must be compatible with mol/s or mol/kg/s, with one dimension shared across exchanges.
`allows` checks an exact flux for a declared species and refuses a missing declaration or
incompatible units.

Pass the exchange entries in the reaction list for an unnamed boundary. When you pass a named
medium, put all exchange entries there. Its columns follow the internal reaction columns, in the
order written. Each species can have at most one exchange column. `model.exchange_columns` pairs
each exchange with its zero-based column index.

With a boundary, every internal reaction needs two sides and atomic composition to check.
Give `composition` as a map from each species name to a molecule or ion. This is also available
when checking a network without exchanges. The check requires each internal reaction to conserve
every element and charge. It refuses an unused name in `composition` and a species with a net
loss in some internal reaction, no net gain in any, and no exchange. An exchange declaration
marks the boundary even if a limit is zero. Plain `reaction()` requires atom and charge balance
and refuses exchange entries.

The certificate still checks the matrix and its formal invariants. It has no composition or
medium data. Exchange bounds describe allowed flux in each boundary column. They do not provide
time courses, prove a steady state, or ensure that all the limits can be reached together.
For a network with exchange columns, `rates` raises an error and `deficiency_zero_applies`
returns false because those tools require ordinary mass-action reactions.


## Check what a network conserves

Even without formulas, `consistent` can check whether the species admit positive weights
that every internal reaction conserves.

```python
from totum import consistent, network

model = network([({"A": 2}, {"B": 1})])
print(*consistent(model))
```

```text
1 2
```

The returned rational weights follow `model.species`. Each is strictly positive and
each internal column has dot product zero with them. An exchange is left out because it
moves matter across the boundary. The weights need only be possible masses. To check
chemical formulas, use `check_balance`. Totum uses the positive left-kernel criterion
of [Gevorgyan, Poolman and Fell](https://doi.org/10.1093/bioinformatics/btn425).
It writes each weight as a nonnegative variable plus a common lower bound and maximizes
that bound up to 1. If positive weights exist, scaling them makes the bound reach 1.
Otherwise the exact optimum certifies refusal.

`check_balance(model)` returns `"Internal reactions are balanced."` when each internal
reaction conserves every element and charge. A mismatch raises an error with the counts
or charges on each side. Missing data raises a separate error naming the species and
whether its formula or charge is missing. For a formal network, supply a composition map
as the second argument. An omitted entry signals a missing formula. A bare formula such
as `H * 2 + O` gives the atoms but leaves the charge unknown. Use `water` or
`molecule(H * 2 + O)` to state zero charge. Only species in internal reactions need data
for this check.

### Check for a closed ATP cycle

The ATP check adds a one-way probe for
ATP⁴⁻ + H₂O → ADP³⁻ + HPO₄²⁻ + H⁺. Give the five distinct species names in that order.
The check verifies their formulas and charges and requires internal atom and charge
balance. It accepts declared composition, or `composition=...` for a formal network.

```python totum
model = network([({"ATP": 1, "water": 1}, {"ADP": 1, "Pi": 1, "H+": 1})])
composition = {
    "ATP": ion(C * 10 + H * 12 + N * 5 + O * 13 + P * 3, -4),
    "ADP": ion(C * 10 + H * 12 + N * 5 + O * 10 + P * 2, -3),
    "Pi": ion(H + O * 4 + P, -2),
    "H+": ion(H, 1),
    "water": water,
}
assert no_atp_cycle(model, "ATP", "ADP", "Pi", "H+", "water", composition=composition)
```

At steady state, each species has zero net change. The probe consumes ATP so that ATP
production can be detected even at steady state. Totum sets all exchange fluxes to
zero and gives each directed internal reaction a nonnegative flux. A reversible
reaction takes two directed columns in this model. The probe flux is capped at 1 to
normalize the witness. Any positive solution can be rescaled to attain 1. An exact
zero optimum certifies that the network cannot supply the probe. A positive optimum
raises an error with a checkable steady-state flux. The diagnostic lists nonzero
internal fluxes by one-based reaction number and gives the probe flux separately.
This follows the dissipation test of [Fritzemeier et al.](https://doi.org/10.1371/journal.pcbi.1005494).

Run the check for each ATP pool you want to audit. The result applies to the named
pool, the protonation shown above, and the reaction directions supplied. Broader
thermodynamic claims need data beyond stoichiometry. The weights and fluxes use exact
rational arithmetic. In a theorem, the two linear programs write independently
replayable [optimum certificates](linear-programs.md).
