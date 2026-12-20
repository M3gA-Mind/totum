---
description: How to state a law with its range, a reduction that replaces a simulation, a search, and a world.
---

# Laws, searches, and worlds

This page is for writing down a rule of nature, and for the words that go beyond a single check: a reduction that
replaces a simulation, a search for new laws, and a world that moves in time. It is part of
[the language reference](../language.md).

## Laws and the library

A law is a function that says whether a concrete case obeys it. Its docstring is
required, and says what the law claims and when it applies:

```python
gases = use("gases")


@theorem
def squeezing_a_gas():
    return gases.boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))
```

If the range of a law can be computed, state it too. It takes the same case as the law, and
its docstring names the range. Using the law outside it is an error, not `False`:

```python
def slow(energy, mass, speed):
    """The speed is below a tenth of the speed of light."""
    return speed * 10 < quantity("299792458 m/s")


@law(when=slow)
def newton_kinetic(energy, mass, speed):
    """The energy of motion is half the mass times the speed squared."""
    return energy == mass * speed**2 / 2
```

A law whose body returns a truth value still returns that value when given an unknown.
A successful range check only guards the call. It does not choose a formula.
A law whose body expresses a comparison can also take an unknown number as an argument.
The call returns the comparison, so `show(a_law(x))` asks the prover to establish it.
A symbolic range must be proved in the caller's context. If the range is only known as an
assumption, state it with `given`. Calling the law supplies the comparison without assuming
that it holds.

Some laws have no narrower range. Say why explicitly with `@law(always=...)`:

```python
@law(always="Lorentz transformations preserve the interval for every permitted speed.")
def interval_is_the_same_in_every_frame(separation, speed):
    """Moving observers disagree about time and distance, but not about the interval."""
    return agrees(interval(separation), interval(seen_from(separation, speed)))
```

The reason is a domain annotation, not a proof. It must be nonempty text, and a law cannot have both
`when` and `always`. A bare `@law` is refused in the library: a test (`test_a_bare_law_is_refused`) fails for a law with neither. Layers still being migrated, and the few laws that wait for a redesign, are listed in that test. Prefer a
computed range when one can be stated.

`use("gases")` looks for `gases.totum.py` beside your program first, then in every folder of
the library. A program of yours cannot share a name with a library program: `use` refuses it and asks you to rename yours. Names that start with `_` stay private. The
[map of the world](https://github.com/tinyhumansai/totum/blob/main/docs/specs/world.md)
lists every program in the library, what it claims, and where it holds.

## Core, derived, and empirical laws

[ADR 81](../../adr/0081-state-core-laws-and-check-what-follows.md) gives each library law
a standing. A core law states a premise and cites its source. A derived law names the premises
it uses and supplies a proof over its range. An empirical law names the observations it was
fitted to and the conditions of the fit.

For an ideal gas at fixed temperature and amount, the pressure-volume product is fixed.
The same core premise can be applied to two different states. The numbers in this example
express the quantities in consistent units. [OpenStax Chemistry, §9.2][ideal-gas-source].

```python totum
p, v = unknown("p"), unknown("v")
q, w = unknown("q"), unknown("w")
energy = unknown("energy")


def positive_volume(p, v, energy):
    """The volume is positive."""
    return v > 0


@law(when=positive_volume, over=(p, v, energy), source="OpenStax Chemistry 2e, §9.2")
def one_state(p, v, energy):
    """Pressure times volume equals the fixed energy scale."""
    return p * v == energy


def positive_volumes(p, v, q, w, energy):
    """Both volumes are positive."""
    return v > 0, w > 0


@law(
    when=positive_volumes,
    over=(p, v, q, w, energy),
    from_=[(one_state, (p, v, energy)), (one_state, (q, w, energy))],
    example=[p == 1, v == 2, q == 2, w == 1, energy == 2],
)
def same_product(p, v, q, w, energy):
    """The pressure-volume product agrees in the two states."""
    return p * v == q * w


assert same_product(1, 2, 2, 1, 2)
```

[ideal-gas-source]: https://openstax.org/books/chemistry-2e/pages/9-2-relating-pressure-volume-amount-and-temperature-the-ideal-gas-law

`over=` lists distinct unknowns in argument order. Put bounds in `when=`, which can
return one comparison or a tuple of comparisons. The declaration proves the implication
for every case. An `example=` provides one exact case when Totum needs help finding one
that satisfies the range and the premises.

Use `source=` for a core premise or `fitted_on=` for the data behind an empirical law.
Use `from_=` for a derived law. A dependency can be a law with the same positional
arguments, a pair of the law and its argument formulas, or a checked theorem. A theorem uses
the same unknown objects as the declaration. Export them with the theorem when importing
it through `use`. Totum uses the theorem's applicable checked comparisons and proves their
hypotheses from the law's own range. The proof also covers the range of each premise law
and the conclusion.

A concrete law can also give `source=` or `fitted_on=` without `over=`. This
records its standing and citation while preserving its concrete test. A law can be
used as a named premise after it has a symbolic declaration.

Symbolic declarations take exact formulas, including supported analytic atoms such as
exponentials, logarithms, waves, Gamma and its Abel-limit integral. The formula and its
arguments must have a value throughout the declared range. Totum checks units as the
formulas are made and freezes the comparisons for calls. A law whose only premises are
checked theorems and whose entire range is public can use its proof for concrete inputs
inside that range. This lets a law answer even when a symbolic Gamma atom has no numerical
evaluator. Concrete arguments
must be exact unless the declaration uses `agreement=True`. An agreement law returns
two polynomial expressions being compared.
The derivation proves their equality in the model. A concrete call evaluates the same
two expressions on its quantities and uses `agrees` to compare their error bounds.

A derivation can also introduce shared model variables through `context=`. The
`assuming=` function takes the inputs from `over=` followed by those variables. For
example, Boyle's law uses the same positive amount and temperature in both applications
of the ideal gas law. The public comparison and range depend only on the arguments
in `over=`. Only the extra variables can be constrained by `assuming=`. A condition
on a public argument belongs in `when=`, where a call can check it.

### Laws with no narrower range

- `normal_displacement_jump` (`interfaces`): The jump law holds for all normal displacement fields and free surface charges.
- `normal_magnetic_jump` (`interfaces`): The jump law holds for all normal magnetic flux densities.
- `tangential_electric_jump` (`polarization`): Across fixed interfaces with a finite rate of change of magnetic flux density.
- `tangential_magnetic_jump` (`polarization`): Across fixed interfaces with finite displacement current density.

- `ideal_mhd_induction` (`plasma_waves`): The three arguments are components for ideal, perfectly conducting MHD.

These laws declare why their claim holds throughout the model they describe. The reason is explanatory, not a proof.
Laws in the other layers of the library give theirs on a page for each layer: [biochemistry](reasons/biochemistry.md), [bulk](reasons/bulk.md), [chemistry](reasons/chemistry.md), [cosmos](reasons/cosmos.md), [fields](reasons/fields.md), [genetics](reasons/genetics.md), [information](reasons/information.md), [nuclei](reasons/nuclei.md), [particles](reasons/particles.md), and [quantum](reasons/quantum.md).

- `interval_is_the_same_in_every_frame` (`spacetime`): Lorentz transformations preserve the interval for every permitted speed.
- `independent_errors_add_as_squares` (`errors`): For independent errors with finite variances, the variance of their sum is the sum of their variances.
- `readings_are_consistent` (`errors`): The three-sigma chi-square cutoff defines this test of consistency for readings with stated spreads.
- `product_rule` (`calculus`): The product rule is an exact identity wherever both derivatives exist.
- `fundamental_theorem` (`calculus`): The fundamental theorem equates the integral of a derivative with the endpoint change when that integral exists.
- `observable` (`matrices`): A Hermitian matrix is exactly the condition for an operator to be observable.
- `unitary` (`matrices`): A unitary matrix is exactly a square transformation that preserves inner products and total probability.
- `chances_add_to_one` (`probability`): A probability distribution assigns shares between 0 and 1 that sum to one by definition.
- `independent` (`probability`): Independence is defined by the product rule for joint probability.
- `either` (`probability`): The probability of a union is the sum of both chances less their intersection.
- `no_state_is_below_the_lowest` (`variation`): For a Hermitian Hamiltonian, positive-definite overlaps, and a nonzero state, the Rayleigh quotient is at least the least energy.
- `conserved` (`least_action`): A quantity is conserved along a motion exactly when its time derivative is zero.
- `newton_second` (`mechanics`): In Newtonian mechanics, net force is defined as mass times acceleration.
- `newton_third` (`mechanics`): For a pairwise Newtonian interaction, the two forces are equal and opposite.
- `equal_areas` (`orbits`): Angular momentum is conserved under a central force, so radius times transverse speed is constant along the orbit.
- `energy_momentum` (`relativity`): A free body's energy, momentum, and rest mass obey the exact mass-shell identity in special relativity.
- `torque_spins_up` (`turning_bodies`): For rotation about a fixed axis with constant moment of inertia, torque is inertia times angular acceleration.
- `angular_momentum_kept` (`turning_bodies`): With zero external torque, angular momentum conservation keeps the sum of inertia times spin unchanged.
- `parallel_axes` (`turning_bodies`): For parallel axes, the moment of inertia differs by the body's mass times the square of the distance between them.
- `allowed_transition` (`hydrogen`): The electric-dipole selection rule requires the orbital quantum number to change by one and the magnetic quantum number by at most one.
- `respects_exclusion` (`shells`): The Pauli exclusion principle limits each subshell to its number of available states.
- `beats` (`waves`): The envelope of two tones has a beat frequency equal to the absolute difference of their frequencies.
- `atoms_are_conserved` (`conservation`): Chemical reactions rearrange existing atoms and keep each element's identity.
- `charge_is_conserved` (`conservation`): Every chemical reaction preserves net electric charge.
- `mass_is_conserved` (`conservation`): In this chemistry model, atom counts are conserved and masses sum fixed atomic masses; the mass defect from chemical binding energy is omitted.
- `probability_rate` (`schrodinger`): The product rule for squared amplitude holds for every solution of the equation.
- `dirac_component` (`dirac`): The free equation holds at all momenta and both signs of energy.
- `dirac_step_continuity` (`dirac`): A finite step keeps each component of a Dirac spinor continuous.
- `dirac_step_current` (`dirac`): This is the current equation for real spinor coefficients in one helicity block.
- `klein_gordon_equation` (`klein_gordon`): The free scalar equation is local; it applies at every point without a speed cutoff.
- `momentum_balance` (`elasticity`): Local momentum balance in a Newtonian continuum.
- `static_equilibrium` (`elasticity`): A body at rest has zero net force density in each direction.
- `_bending_resultant` (`elasticity`): Axial stress is linear in distance from the neutral line in this resultant.
- `_torsion_resultant` (`elasticity`): This is the torque resultant of a shear stress linear in radius.

## Reductions

Much of science is compression. Nobody follows the light inside a body to learn what it weighs, because
E = m c^2 gives the same answer in one line. A reduction is such a formula, tied to the raw physics that it
replaces:

```python
def let_it_fall(height):
    """Drop a stone and follow it in 1000 small steps until it lands."""
    speed, fallen, time = quantity("0 m/s"), quantity("0 m"), quantity("0 s")
    step = sqrt(height / quantity("9.8 m s^-2")) / 1000
    while fallen < height:
        speed += quantity("9.8 m s^-2") * step
        fallen += speed * step
        time += step
    return time


@reduction(of=let_it_fall, tried=[quantity("1 m"), quantity("80 m")], within=exact("0.001"))
def fall_time(height):
    """Without air, the time to fall grows as the square root of the height."""
    return sqrt(2 * height / quantity("9.8 m s^-2"))
```

- `of` is the raw physics. It takes the same case as the formula and works out the same number.
- `tried` lists cases. Each is worked out both ways when the program is checked, once.
- `within` is the most the two may differ, as a share of the raw answer, and at most `1 / 10`.
- `when` gives the range, as for a law.

If a case is further off than `within`, the program stops with an error. Afterwards `fall_time(height)` uses the
formula alone, and is an error outside its range. `fall_time.gap(height)` compares the two for another case,
even outside the range, and `fall_time.raw(height)` runs the raw physics.

`totum --reductions FILE...` says how far off each formula was, and how much time it saves:

```text
  reduction 'two_body_period': 5 cases tried, off by at most 3.2e-05, about 5,000 times faster
```

A reduction can also prove `within` across its range against an exact motion model. For
example, `use("catalysts").turnover_rate.proof` is the checked error bound for
Michaelis–Menten turnover. A reduction with only trials has `.proof` equal to `None`.

For a proved reduction, give three more arguments:

- `over` names the plain unknowns for the formula's inputs, in order. `when` gives a
  polynomial comparison or tuple of comparisons on those inputs. The checker uses the
  same comparisons for concrete calls. It also evaluates the formula it proved, on
  exact inputs with the declared units.
- `model` takes the same inputs and gives four things. Return the rates as in `lasts`,
  pairs of each state and its exact starting expression, a pair of the clock and the
  time to read it, and the exact reference expression to read. The clock is dimensionless,
  starts at zero, and has rate one. Rates and the reference may divide by expressions
  of the fixed inputs that have a value throughout the range.
- `proof` gives a theorem that shows invariants from the start, for example with `lasts`.
  Use `theorem.where(...)` to put input formulas in for its parameters. A function taking
  the inputs from `over` can return this placement when it depends on the range. Totum checks that its assumptions follow from the range, the stated start and rates, and
  the clock being between zero and the reading time. It then proves that the exact reference is
  positive at the reading time and that the formula differs by at most `within` times that
  reference. If the prover needs help finding a state that meets the invariants at that time,
  give its state values as equalities in `example=` for the first trial's inputs. The second
  checker replays both parts.

The bound applies to the declared exact trajectory at the reading time, provided the trajectory
exists until then. The numerical `of` function is still checked in the cases tried. Its
discretization error is outside the proof. `within` is a separate model error and is never added
to the numerical error on the value returned by the formula. Evidence distinguishes a reduction
with a proved bound from one with trials alone.

## Searching

A program can look for laws that nobody told it. `@question` lists the cases that decide, and
`record` keeps each guess with its fate:

```python
tried = record(hydrocarbons, "hydrocarbons.jsonl")
tried.try_claim("hydrogen <= 2 * carbon + 2")
```

A guess is text that compares two sums of products, and can never run code. It is `rejected` with the
case that breaks it, `undecided` if bounds overlap, or `holds` in the cases listed.
Checking such a program writes to its record, unless you use `totum --frozen`.
[Records of a search](../records.md) specifies all of this.

## Worlds

Some questions are about what happens, and not only about what holds. A world has things in it, a
clock, and rules for how fast the things change.

`world()` makes one, `w.add` and `w.let` give it things and rules, and `@rule` writes a rule. The words, the
rules, and how good a world is are in [worlds](../worlds.md).

## Reusing a motion in proofs

For claims about unknown states, `motion` names rate pairs once. Add two motions with `+`: rates
for the same state add, and states present in only one motion keep that rate. The same immutable
value can be passed to `lasts`, `happens`, `settles`, `reaches`, and the other words that take rates:

```python totum
amount = unknown("amount", "mol/L", above=0)
total = unknown("total", "mol/L", above=0)
forward = unknown("forward", "s^-1", above=0)
reverse = unknown("reverse", "s^-1", above=0)
source = motion([(amount, forward * total)])
sink = motion([(amount, -(forward + reverse) * amount)])
mixing = source + sink
equilibrium = mixing.equilibrium(amount)
```

`equilibrium` is calculated from the rate as `forward * total / (forward + reverse)`. For multiple
states, it solves the whole affine rate matrix with exact Cramer's rule, up to six states. The matrix
must be provably nonsingular: parameter ranges can establish that, and a determinant that may be
zero is refused. Every rate is then substituted back and checked to be exactly zero before a
coordinate is returned. Nonlinear rates are refused. This derives a stationary point only; it does
not show that a motion approaches it or is stable.
For a reversible elementary reaction, `use("kinetics").mass_action_motion(...)` builds rates from
the reaction's stoichiometric coefficients and the two directional rate constants. Its result is
a `Motion`, so it can be combined with another reaction's motion in the same way.
