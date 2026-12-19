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

The certificate says which case applies. Its words list the species, each reaction, and the
limits of each reaction and exchange that it used, so two claims about different networks never
read alike.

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

## Flux bounds at steady state

Use `at_most` to check what any steady-state flux can do within a medium. In this
formal network, a closed boundary forces the first reaction to stop.

```python totum
model = network([({"feed": 1}, {"product": 1})])
closed = medium("closed", [])
assert model.boundary_species == ()


@theorem
def no_flux_without_feed():
    return at_most(model, closed, {0: 1}) == quantity("0 mol/s") and blocked(model, 0)
```

The formula maps zero-based ordinary reaction indices and declared exchange species names
to exact rational coefficients. Exchanges are signed, positive for secretion and negative
for uptake. The supplied medium sets the whole boundary, and every omitted exchange is closed.
The default for `blocked` and `coupled` uses the network's own boundary, which may be closed.
All three accept the same optional `flux_bounds` as `cannot_make`.

The result of `at_most` is the attained maximum, as an exact quantity in mol/s or mol/kg/s.
A feasible flux attains it, and adding the constraints with nonnegative dual weights bounds
the formula for every feasible flux. An infeasible or unbounded problem has no finite maximum.
`at_most` raises an error in either case. A positive result from `blocked` or `coupled` records
both signed bounds. `coupled(model, left, right, ratio)` bounds
`left_flux - ratio * right_flux` and its negative by zero. This equality includes the case
where both fluxes are zero, so it involves no division. Both predicates return false when
the two bounds cannot establish zero on a feasible steady-state set.

The [lactate fermentation example](../../src/lib/cells/cells_metabolism.totum.py) bounds ATP
hydrolysis flux plus twice the signed glucose exchange by zero. It checks a ceiling of
two ATP per glucose without dividing by glucose uptake or prescribing a cellular objective.

## Gene essentiality

Give each gene-controlled ordinary reaction a tuple of alternatives. Each alternative is a
tuple of gene names required together. Give the objective as a linear flux formula.

```python totum
model = network(
    [({"feed": 1}, {"product": 1})],
    gene_rules={0: (("a", "partner"), ("b",))},
    objective={0: 1},
)
bath = medium(
    "feed",
    [
        exchange("feed", taken_up=quantity("1 mol/s")),
        exchange("product", given_off=quantity("1 mol/s")),
    ],
)
assert not essential(model, bath, "a")
assert essential(without(model, "a"), bath, "b")
```

`without` retains ordinary columns with a surviving alternative and every column without
a rule. It drops alternatives containing the deleted gene so a second deletion uses the
remaining alternatives. Species rows stay in the original order. The objective and surviving
rules follow the new column indices.

`essential` uses the supplied medium for both LPs. The intact network must attain a positive
maximum. The knockout needs an attained nonnegative maximum or a Farkas ray showing
infeasibility. The result is true when the knockout maximum is zero or the knockout is
infeasible. A positive knockout maximum gives false. The checker replays the LP witnesses
and checks the reaction columns, objective, and bounds that remain after applying the rules.
A knockout sets each deleted flux to zero, so a deleted reaction with a positive lower bound
in `flux_bounds` leaves no steady state. `essential` then proves the gene essential with
`flux_forced`, which names the first such reaction, and the checker refuses any other knockout
witness for it. The written rules are canonical: entries in increasing order of reaction, and each
rule's alternatives and genes sorted without repeats.
An optional `flux_bounds` map uses the intact ordinary reaction indices. If you already
have optimum witnesses, pass them as `intact_witness` and `knockout_witness`.

The [core model comparison](cell-model-limits.md#core-knockout-comparison) records where
an exact model result agrees with measured growth.
