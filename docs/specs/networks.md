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


## Production at steady state

Use `cannot_make` to prove a ceiling on positive net output, or to show that the
declared fluxes cannot meet steady state at all.

```python totum
plant = network([({"feed": 1}, {"product": 1})])
empty = medium("empty", [])
assert weakly_producible(plant, ["feed"], "product")


@theorem
def the_empty_medium_cannot_supply_product():
    return cannot_make(plant, empty, "product")
```

Here the total of feed and product is conserved. Product belongs to that pool and the
medium supplies nothing from it. The proof records that conservation relation.

The medium passed to `cannot_make` supplies the full boundary. Its species must
already occur in the network. If it leaves out the target, the checker adds an outlet
for the target with no uptake and no upper limit on secretion. All other omitted exchanges
are closed. At steady state every species balances, including the outlet. The target's
signed exchange flux is the net amount made by ordinary reactions per unit time.
Each ordinary reaction runs forward. To set tighter limits, give
`flux_bounds={index: (lower, upper)}`, with zero-based indices in ordinary reaction order.
The lower bound is nonnegative. Use `None` for an unlimited upper bound. Give exact
quantities in compatible units of amount per time or amount per mass per time.

The certificate says which case applies.

- A **conservation relation** rules out weak producibility whenever it includes the target
  and has zero weight on every species with positive allowed uptake. It uses only the
  ordinary reaction matrix and the names of the supplied nutrients.
- A **primal and dual witness** proves an attainable maximum of zero or less when conservation
  alone leaves production possible. When every allowed interval contains zero, zero flux is
  feasible. Then a nonpositive maximum is exactly zero.
- A **Farkas ray** proves that the stated constraints admit no steady state. The reason names
  the positive reaction lower bounds used in the contradiction. A required maintenance
  flux is one way an interval excludes zero. BiGG lists an ATPM lower bound of 6.86 in
  iML1515 and a fixed flux of 8.39 in iAF1260. [iML1515 ATPM](https://bigg.ucsd.edu/models/iML1515/reactions/ATPM) · [iAF1260 ATPM](https://bigg.ucsd.edu/models/iAF1260/reactions/ATPM)

`weakly_producible(plant, ["feed"], "product")` checks the matrix-only question
directly. The reactions may run in either direction, and only the named nutrients may
enter. A positive answer exhibits fluxes that make the target at a positive rate while
every other net rate is nonnegative. A negative answer exhibits a conservation weight
vector. One such vector suffices because a nonnegative combination of extreme conservation
rays can be positive at the target and zero at the nutrients only when at least one ray
has those properties. In the paper's dedicated biomass reaction, positive changes to
existing input coefficients preserve the support of these biomass-containing pools.
[Imieliński et al., Theorem 1 and Alternative biomass compositions](https://pmc.ncbi.nlm.nih.gov/articles/PMC1414550/)

These are exact rational results about the declared model. They give no time course,
biological growth prediction, or thermodynamic test. The search is intended for small
networks. See [what a cell model may claim](cell-model-limits.md) and
[proof replay](certificates.md).
