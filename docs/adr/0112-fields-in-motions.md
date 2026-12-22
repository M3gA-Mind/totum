# 112. Fields of unknown shape in the rates and claims of a motion

**Status:** Implemented.

Many claims about motion are about every function of some kind, and not about one formula: the energy
`v^2/2 + V(x)` is kept in every potential `V`. [ADR 105](0105-fields-of-unknown-shape-and-first-order-parts.md) gave
`field("V", "1", of=[q], order=2)`, a function of unknown shape, but only for claims about numbers. A motion refused
it: the checker said "field applications are for pointwise comparisons".

```python totum
@theorem
def the_energy_in_any_potential_is_kept():
    x, v, E, q = unknown("x"), unknown("v"), unknown("E"), unknown("q")
    V = field("V", "1", of=[q], order=2)
    falls = [(x, v), (v, -partial(V(x), x))]
    return lasts(falls, [], never_falls=[E - v**2 / 2 - V(x) >= 0])
```

The checker says:

```text
field V of (q) through order 2, defined at every point
x changes at the rate v
v changes at the rate -V(x) [jet q=1]
E never changes
at first: -(1/2) * v**2 + E - V(x) >= 0
so, from then on: -(1/2) * v**2 + E - V(x) >= 0
```

## Decided

- **The rules.** A field may be in the rates and claims of `lasts`, `happens`, `hits`, `eventually`, `joined` and
  `tells`. Each argues for every motion that obeys its rates, at one moment after another, with facts about the
  numbers at that moment. A field is one function at every point, so its jets at the state are numbers at each
  moment, and the argument holds for every field of the declaration. Every other rule refuses a field, in the prover
  and in the checker, until it has an argument of its own: `repeats`, `settles`, `settles_at`, `returns`,
  `comes_back`, `root`, `no_closed_orbit`, `reaches`, `periodic_orbit`, `encloses`, `emerges`, `handover`,
  `there_is`, `there_is_by`, `refutes`, `cases` and `each_n`. An event of `lasts` takes no field in what it makes or
  in its `when`; a claim that it keeps may have one.
- **One motion from each start.** For each jet in the rates, the sum of its index, plus one, is at most the field's
  order. Then the rates are continuously differentiable where they have a value, and there is one motion from each
  start (Picard and Lindelöf). A field of order 1 may be in a rate by its value; a rate with `V'` needs order 2.
  The prover refuses less with the message "field V is in a rate with derivatives of order 1, so it needs order 2
  for the motion from a start to be one: declare it so", and the checker "a field in a rate needs one order more
  than the derivatives of it there".
- **The chain rule.** The change of a jet at moving arguments is the chain rule of ADR 105 (`_jet_change`): for each
  argument, its change times the jet one order higher in that slot, at the same arguments. A jet that would be above
  the field's order is refused. A jet's arguments are polynomials in any earlier atoms, so a field of a field, as
  `K(P(q, p))`, is a field too. The prover writes the jets that the chain rule needs (`_next_jets`).
- **A jet stands only for itself (`Placed`).** Wherever a statement about a motion is used with formulas put in for
  its unknowns, in an event, a `joined` link, a method's step and `goes_by`, a jet there stands only for a jet here of
  the same field (name, unit, order, index and coordinate units), at the arguments with the formulas put in. An event
  that makes x of x + 1 makes `F(x)` of `F(x + 1)`. Before this, any formula could stand for a jet. That was harmless
  only as no motion had one: an event x := x + 1 that kept `F(x)` as it was would show that `F(x) > 0` lasts for
  `x' = 0`, which is false of `F(q) = 1 - q` from x = 1/2. A claim about numbers says nothing of other points, and
  its jets may still stand for any formula, as its proof holds for every value of each.
- **The words.** A field is said as "field F of (y) through order 1, defined at every point" in a statement about a
  motion. A statement about numbers prints its field as before, without the last part, so that it reads as it did
  (ADR 71).
- **`partial` in a rate.** A rate made with `partial` is the formula in jets that it is: a jet says which derivative
  it is, at which arguments, so the rate needs no record of how it was made.

## Decided against

- **Each jet along the motion as a fixed unknown.** It changes with the state, and its rate is the chain rule.
- **Opening every rule at once.** Each rule's argument was read again for what it takes of the rates: uniqueness for
  `comes_back`, polynomial rates for `encloses` and `settles_at`, enclosures for `reaches`. Those stay closed until
  each has its own argument.

## What is not done

- A field in what an event makes, or in when it happens.
- `_carried` takes a jet for an atom that is not carried, so a `joined` with a field in its rates never says that its
  goal is sure to come ("unless the motion ends first"). That is safe, and says less than may be true.
- The search for what a motion keeps, `kept` and `rising`, does not differentiate fields.
- What holds of a field at every point is [ADR 113](0113-what-holds-at-every-point.md).
