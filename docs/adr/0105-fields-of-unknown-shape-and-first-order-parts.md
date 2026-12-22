# 105. Fields of unknown shape and first-order parts

**Status:** Fields and first-order parts implemented.

To derive the linearized field equations, write the metric as `η + eps * h`, with
`h` an arbitrary symmetric ripple on flat spacetime, and keep the coefficient
of `eps`. Today an `unknown` is a scalar held fixed under differentiation in
any other coordinate, and `partial` requires an explicit formula. The two
operations below let us state the coefficient identity for every ripple.

## Fields of unknown shape

The proposed declaration `F = field("F", "1", of=[q], order=2)` names a scalar
field with one real coordinate `q`, a dimensionless value, and derivatives
through order two. `F(q)` is its value at the named coordinate. `F(x - t)`
applies the same field at an expression, as in d'Alembert's formula in units
with wave speed one. Each argument must match its declared coordinate unit.
Use distinct unbounded real unknowns as declared coordinates and a
nonnegative integer order. The declared coordinates supply names, order and
units. Use scalar fields for metric components, sharing a declaration
between entries related by symmetry.

At a point the value and all partial derivatives through the declared order
are coordinates of a *jet*. Give each derivative an index with one count per
coordinate. The zero index gives the value. Differentiating in a coordinate
increments its count. The unit is the field's unit divided by each
coordinate's unit raised to its count. One index covers both orders of a
mixed partial, as for a field of class C^r, with continuous partial
derivatives through the declared order r. This is the jet definition in
[Olver, *Applications of Lie Groups to Differential Equations*, §2.3](https://link.springer.com/book/10.1007/978-1-4612-4350-2).

Jet entries are independent unknown real values except when they refer to the
same declaration, point and index, or when a proof gives a relation. A
theorem for every field proves a pointwise identity or comparison in these
values under its givens. It applies to the corresponding jets of fields
with the stated regularity. A given at one point can restrict that jet. To
differentiate a given as an identity requires it to hold in a neighborhood.
Claims of existence or uniqueness, initial or boundary values, and
regularity above the declared order require other rules. [ADR 112](0112-fields-in-motions.md)
lets a field be in the rates of a motion, with one order more than its derivatives there, so that
the motion from a start is one. [ADR 113](0113-what-holds-at-every-point.md) and
[ADR 114](0114-differentiate-an-identity-on-an-open-set.md) give premises at every point, and
their derivatives on an open set.

### Replay a derivative of a field

Identify each jet entry by its declaration, its ordered tuple of argument
formulas and its index. Intern repeated entries at the same arguments.
Distinct symbolic tuples can be treated as independent for a universal
identity, a stronger check. A counterexample must give the coordinate and
jet values at one assignment and use the same jet for a field wherever the
evaluated argument tuples coincide.

Extend [ADR 94](0094-replay-partial-derivatives-in-equations.md)'s residual
trace. Record the field declaration, its ordered coordinates and units, its
maximum order, the application arguments, and each jet index. When replaying
a partial of a jet entry at arguments `A`, for each argument slot `i`
multiply the jet with count `i` increased by one by `partial(A[i], x)`
and sum. A slot proved fixed by replay of the differentiation contributes
zero. At the original coordinate tuple, only the selected coordinate
contributes. Refuse a required entry beyond the declared order, even if it
would cancel later. Use the existing sum, product and elementary chain rules
for the surrounding formula.

The witness supplies the entries it uses. The independent checker validates
declarations, axes, argument formulas and indices, and reconstructs
the same transitions using exact arithmetic and only the standard library.

Units are checked by the prover, as for every other certificate
(see the module docstring of `certificates/`). The prover refuses a field
applied at an argument of another unit than its coordinate's. The checker
sees dimensions that the certificate declares for itself, so it only checks
that they agree with each other: each argument with its slot, and each
derivative's dimension with the field's value dimension divided by the
coordinate dimensions. A certificate that consistently relabels every
dimension of a field is not refused by the checker, and its dimensions are
not evidence of units.

A field has a name that is printed with its arguments, as `F(x)`. The checker
refuses a name that is a word the proof prints for an operation or function
(`sin`, `partial`, `pi`, `sqrt`, ...), as the field's words would read as
that operation. It also refuses a name that an unknown or a box root has, in
either order, so that one name is one thing in the words. The prover refuses
the function words with a message that says to rename the field. It gives a
field the name `x #2` in a certificate when an unknown is called `x`.
It checks the result is the value used by subsequent arithmetic and the final
comparison. A jet entry cannot enter as an ordinary independent unknown and
then acquire field provenance from a label. Retain the field operations and
their domain obligations through simplification. The checker renders the
declarations, applications and selected axes in the proof's words, following
[ADR 104](0104-words-name-every-premise.md).

## Derivative premises and examples

A `given` comparison can restrict the jet of any application in a pointwise numeric
proof. Use the same `partial` expressions as in a conclusion. The certificate rebuilds
the residual of each derivative premise with only preceding givens available for its
domain proofs, then checks that the result is the premise used by the arithmetic.

An explicit example names an individual jet entry with an equality such as
`partial(F(x), x) == 2` and supplies the coordinate with another equality such as
`x == 1`. Repeated partials can name higher entries through the declared order of the
field. This uses the field application and differentiation rules to identify the entry
and keeps one syntax for jet values in claims and examples. It also keeps the rule that
one example equality assigns one exact number. The writer records exact coordinates
and jet values for the givens. Replay checks the comparisons at that assignment and
requires a single value at each field, evaluated point, and derivative index.

## First-order parts

First-order replay specializes jets by matching the field declaration, derivative index, and
every specialized argument. A jet stores its arguments separately from the single argument
of atoms such as sine and log.

`first_order(f, eps)` gives the coefficient of `eps` at zero. Differentiate
the original formula with `partial(f, eps)` and evaluate that derivative
with `eps = 0`. The axis is an independent real unknown. Hold the other
inputs fixed. A field application whose arguments depend on `eps` is
evaluated at zero too, by the replay described below. The result is
independent of `eps` and has unit `unit(f) / unit(eps)`.
Multiplication by `eps` gives the linear term with the original unit.

Keep evaluation internal to `first_order`. In the proof file an evaluation
step refers to the derivative construction, its axis and the exact zero, and
supplies the specialized expression. Within that step, replay the formal
derivative from its original source and carry its domain obligations forward.
Rebuild it with the axis set to zero through the expression, including
arguments of compound atoms. Check the specialized value against the result
used in the residual. Substituting in the outer polynomial alone would
leave `eps` inside an atom such as
`sqrt(1 - eps)`. The `substituted` helper in `certificates/` checks
existential witness terms over plain polynomials. Its polynomial replacement
primitive can serve that part of rebuilding an expression. Evaluation
requires its own replay step and checks on the rebuilt atoms.

Check the source and derivative domains on the zero slice, including
obligations from canceled terms. Check the original trace for field arguments
that depend on `eps`, including applications that canceled. This replay
establishes a derivative at zero without proving a separate derivative claim
over the ambient domain. For the smooth operations that `partial`
supports, prove nonzero denominators and positive log and square root
arguments at zero. These strict conditions give an open neighborhood in
`eps` for each choice of the remaining inputs. Zero must be interior to
any declared restriction on the axis itself. Use givens independent of
`eps` to establish the zero-slice obligations. An `eps`-dependent given
cannot justify a local domain fact unless that fact is proved at zero
independently. In particular, a proof restricted to `eps > 0` cannot be
used as evidence at zero. There is no need to supply a single neighborhood
that works for every jet. For example, the denominator in
`1 / (1 + eps * h)` is one at zero for every finite field value `h`.

Keep evaluation and derivative provenance when the result is used in a
later expression, including a spatial derivative of a linearized tensor.
Such a derivative acts on the zero-specialized expression with the
remaining field dependencies and domain obligations.

A source built with `partial` refers to an earlier operation in the same
residual. The checker replays that operation and its prerequisites before
taking the coefficient. It then checks the retained domain at zero. A
source with an earlier coefficient evaluation is outside this rule.

A uniform bound `abs(f - f(0) - eps * first_order(f, eps)) <= C * eps**2`
on a stated box belongs to a later decision. It needs bounds throughout
the box, for example on a second derivative in `eps`. This decision
certifies a coefficient at zero.

## Alternatives considered

- **A separate symbolic tensor algebra.** The first application uses a finite
  array of scalar fields, ordinary arithmetic and indexed sums. Tensor
  notation can stay in the library. A separate algebra would add another
  expression and replay system.
- **A computer algebra system.** Search could suggest identities, but the
  checker needs exact independent replay. The core has no required runtime
  dependencies. The derivative and evaluation rules here are finite
  computations on the existing formulas.
- **A fixed basis for the ripple.** A proof for a fixed span covers that
  span. Extending it to arbitrary fields would require a separate argument.
  A jet uses only the derivative data needed at a point.

## Tests for the implementations

[Issue 611](https://github.com/tinyhumansai/totum/issues/611) must add:

- `test_dalembert_solves_the_wave_equation_for_every_shape` proves and replays
  the identity for `F(x - t) + G(x + t)` with independent second-order jets.
- `test_mixed_partials_of_a_field_commute` checks both orders of two axes
  give the same entry, with the correct unit.
- `test_a_wrong_wave_speed_is_refused_with_a_counterexample` uses
  `F(x - 2*t)` in the unit-speed equation and checks that the diagnostic
  names a jet point with a nonzero residual.
- `test_certificate_refuses_a_tampered_field_derivative` changes the field
  reference, axis or jet index while keeping the result fixed and checks
  refusal. Also test refusal of requests above the declared order.
  `test_certificate_refuses_a_field_derivative_recorded_under_another_field_name`
  and `test_certificate_refuses_a_field_derivative_recorded_at_another_argument`
  hold the field reference and the argument.
- `test_certificate_refuses_a_field_named_like_a_word_of_a_formula` and the tests
  beside it refuse a field named like a function word or like an unknown, and
  `test_a_field_applied_at_an_argument_of_another_unit_is_refused_in_the_prover`
  holds the units to the prover.

[Issue 612](https://github.com/tinyhumansai/totum/issues/612) must add:

- `test_first_order_part_of_relativistic_energy_is_kinetic_energy`
  shows that the first-order part of `m*c**2 / sqrt(1 - eps*v**2/c**2)`
  is `m*v**2/2`. The parameter scales squared speed. The coefficient in
  speed itself would be zero.
- `test_first_order_refuses_a_formula_undefined_at_zero` checks a pole and a
  canceled denominator, and checks that the diagnostic explains the
  requirement to give a formula defined and smooth at zero.
- `test_certificate_replays_evaluation_at_zero` checks a result involving a
  compound atom and mutates the evaluation point, axis and result
  individually. It also checks refusal if a domain proof works only away
  from zero.

The [planned program map](../specs/world/gaps.md#planned-programs) reserves
`cosmos/linear_gravity`. The language exports, proof format reference, and
library docstrings and ranges belong with their implementations.
