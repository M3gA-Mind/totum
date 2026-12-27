# 147. A bound on every partial derivative of order a to b at once

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

Claims about smooth motions bound many partial derivatives at once: "the force and its derivatives through
order 3 are at most 1", "the potential and its first two derivatives are at most 6 away from the mass". Before
this record each partial was an atom of its own, a field's jet ([ADR 105](0105-fields-of-unknown-shape-and-first-order-parts.md),
[ADR 112](0112-fields-in-motions.md)), and a bound was one claim for each, or a sum of squares for each order. For
two fields of twelve unknowns through order 3 that is 364 jets an order and a field, and a premise of about 41 KB.
For a function of six unknowns through order 9 it is 5,005 claims.

## Decision

`partials_at_most(f, of=[x1, ..., xn], orders=(a, b), bound=B)` is one claim: each partial derivative of f in the
unknowns `of`, of an order from a to b, has a value, not above B and not below -B. f may be a list of formulas: the bound
is then on every partial of each. `show` may claim it, and `everywhere` may take it for true at every point
([ADR 113](0113-what-holds-at-every-point.md)), with an example that meets each partial in the range.

```python
F = field("F", "1", of=[y], order=4)
SMALL = everywhere(
    [partials_at_most(F(y), of=[y], orders=(0, 3), bound=1)], at=[y], example=[(F, 0)]
)
```

The second checker prints it as the conjunction it is:

```text
field F of (y) through order 4, defined at every point
at every point y: F(y) and each of its partial derivatives in y through order 3 has a value, not above 1 and not below -1
```

With a = b = 0 it is the formula alone: "x**2 has a value, not above 2 and not below -2". With a >= 1: "each
partial derivative of G(y, z) and c * G(y, z) in (y, z) of order 1 to 2 has a value, not above
4 and not below -4". The sentence is made of words that the lines print already, so no name of a program that is
taken today becomes a word of the printed text (`lets._LINE_WORDS`): "at most B in size" would have reserved
`most` and `size`, which goals name.

**In the file it is one atom, P, held in one shape of claim.** P is the largest size of those partials. Its atom
(`"partials"`) holds a template: the formulas with each unknown put in by a fresh slot, the places of the slots it
is in, its orders, and a formula for each slot, its members, which the writer gives as the unknowns themselves.
A claim holds P only as `B - P >= 0`: P once, at the number -1 and the power 1, and B free of it
(`certificates/bounds_shape.py`). So the claim is, at the members, the conjunction over each formula T and each
multi-index alpha over the slots of `of` with a <= |alpha| <= b of |d^alpha T| <= B, and that each has a value.

## How the second checker reads it (`certificates/bounded_partials.py`)

1. **Rules.** A statement of a rule that takes none, `cases`, `there_is`, `refutes`, `whether`, `partials` and
   every rule but `numbers` and the motions of `_FIELDS_IN_MOTION`, holds no P anywhere in its atoms, as a floor
   or a least: so no walk over all the atoms of another rule meets one.
2. **Parts.** P is only in a claim of `show`, or in a claim of a premise at every point, and in no atom: not in
   `given`, `where`, rates, a start, `always`, a way or an event. Each is refused by name.
3. **Slots.** The slots of a template are distinct unknowns of it alone: in no other part of the statement, not a
   point, nothing fixed or moving, no unknown of a definition, with no bound, in no other template and in no
   bound's members. The template's unknowns are its slots.
4. **What a template is made of.** In a claim of `show`: sums, products, roots, one over, waves, e, logs, atan, erf,
   jets and numbers that a motion defines, each smooth where it has a value; each jet at an argument that holds a
   slot of `of` within its field's order by b more (j + b <= r), and such a number only itself, with b <= 1, as a
   definition has order 1 ([ADR 119](0119-numbers-a-motion-defines.md)). At every point: polynomials in the slots
   and in jets at polynomials of them alone (`Bound.total`), with the same orders of jets. So a premise's template
   with the example put in is a polynomial in its slots.
5. **A premise's example.** For each formula, each multi-index in range up to the formula's degree in the slots of
   `of` gives two proofs, that the partial at the members is at most B and at least -B; if a multi-index in range
   is past the degree of some formula, B >= 0 is shown once more. Each count is spent before anything is listed.

**Two steps read and show it.** `["partial", fact, k, alpha]` gives, from a fact `B' - P >= 0` with P among the
atoms with a value, `B' - D >= 0` and `B' + D >= 0`, where D is the partial at alpha of the k-th formula, worked out
by `_change` along the slots ([ADR 94](0094-replay-partial-derivatives-in-equations.md)'s replay) and rebuilt at the
members by looking up each atom that holds a slot (a jet by its field, index and arguments, a defined number by its
key, a wave, e, a log, a root, one over, atan or erf by what it is of). Each is compared as it is written, as
`follows._again` compares, never by `same`: `same` holds only where every atom has a value, so sin(x**2 * (1/x))
was found for sin(x) and gave 1/x a value at 0 (review Y1). An atom found holds no slot. Nothing of D is read from
the file, and no slot may be left in it. `["all_partials", P, B]` gives `B - P >= 0` once both bounds of each partial are facts, B is free
of P, and the members, each partial, each formula of the template and each atom that `_change` needed for a partial,
all at the members, have a value: so "has a value" is asked as it is said, as the derivative of log(x) leaves the log
out, which has none at x <= 0. `partial` gives a value only to what the claim says has one: each atom of the k-th
formula found at the members as it is written; with them each jet there, which has a value where its arguments do,
and the partner of each wave follow. It gives each of those alone, not what it is made of, and asks first that what each is made of is one
of them or has a value already, as `follows._number_at` and `Placed._ask_same_bound` ask. The rest of what D, and each
derivative on the way to it, is written with (one over a root or a log, e to -x**2 for erf, a derivative of a number
that a motion defines) it asks to have a value already, as ADR 94's `partial` asks each root to be above zero. The
claim does not say that those have one: the slope of sqrt(x**4) is 2 x, a number at 0, but `_change` writes it
2 x**3 / sqrt(x**4), and one over the root has no value there. Given one, `-1 >= 0` followed from a true bound used
at 0 (review X1). The count of the partials, worked out by the binomial in whole numbers, is spent first
([ADR 129](0129-bounded-work-for-every-check.md)): orders 0 to 32 in 40 slots, about 10^20, are refused before any
is listed.

**Where other statements read it.** `Placed` puts in for P only the same bound here: a lone atom of a template with
the same key, slots, orders and members, with the formulas put in; like a number that a motion defines, it need not
have a value yet. A template names its fields by name, so in every rule a jet of such a field there stands only for
the same jet here, at the arguments put in, as in a motion: in a rule about numbers a jet may else be put in for any
formula, and a bound shown of F, with F(y) put in as u, would be read of F. The last branch of `Placed` takes only the
kinds that reach it, an unknown, one over something, and a jet in a rule about numbers, and refuses any other. A
premise at a point (`_instance`) finds P again at the points, as it finds a jet. `use` gives P its value, as a number
that a motion defines, and so a bound that one theorem shows is used by another. That is what made X1 reachable, and
it is kept: what `use` gives is what the claim used says, that P and its members have a value, and `partial` takes
from that no more than the claim says. Without it, a bound with a root, a log or a wave would be used only in the
proof that shows it. The slots of a template are in no bound's members, so none is left in a partial put in there
(review X2). The key of a template names its slots by their place, and keys its jets and defined numbers as
every key does (`shapes._template_key`).

**Every walk over atoms refuses a kind it does not know** (`atoms._KINDS_READ`): `_parts_reached`, `_made_of`,
`frees`, `_let_exist`, the keys, `_atom_rate` and `_instance` send P to its members, and a kind added later to a
refusal, not to what it is of. P is opaque to `_vanishes`, has no rate, and has a value whatever is true only if
its template is of polynomials in jets.

**Names** (ADR 124) are not of a P atom or of a slot; a claim with P prints as its sentence, with names in B and
the members only.

## Why it cannot let a false claim through

P has a value at a point zeta of the slots where each formula T of its template has one, and each d^alpha T with
|alpha| <= b is a number there: what its sentence says, and no more. `_change` writes d^alpha T as a formula D, which
is d^alpha T where each atom of D, and of each derivative on the way to it, has a value: each of those is so on an
open set (one over: not 0; a log: above 0; one over a root: what it is of above 0; a defined number: in its open set
D; a field: everywhere), and C^b there: a jet of index j of a field of order r is C^(r - j) (ADR 105), a defined
number C^1 (ADR 119), each other kind C^infinity where it has a value. So there every d^alpha T is continuous, and
one multi-index stands for every order of mixed differentiation (Schwarz).

- **A hypothesis gives one conjunct.** `partial` works D out by the chain rule, and puts the members in by finding
  atoms as they are written, not by making them or by `same`; a premise is used only at points a proof names,
  and finds P again there. An upper bound on P from any fact is an upper bound on each conjunct. It gives a value to
  each atom of the formula found so, which is T's own atom at zeta, as P having a value says, and to nothing under
  it that has none; it asks a value of the rest of D, so D is d^alpha T where it is read.
- **A conclusion needs every conjunct.** `all_partials` asks both bounds of each, at each formula and multi-index.
- **An example meets every conjunct.** At every point a template is a polynomial in its slots with the example put
  in, so its partials past its degree are 0, and each other one is shown.
- **It means the same in every statement that reads it,** by the key and `Placed`, and is never taken for a formula:
  with P := 3, a shown `2 - P >= 0` would be `-1 >= 0`.

## What gives a value

Three rounds of review found a false file through `partial` giving a value (X1, Y1, Y2). So each place in the W5-J
code that gives an atom a value is listed here, with the sentence that says it has one and the test that holds it.
Each other place only asks.

| Where | What gets a value | The sentence that says so | Pinned by |
|---|---|---|---|
| `bounded_partials._partial` | each atom of the k-th formula found at the members as written, alone, once what it is made of has a value or is one of them | "f and each of its partial derivatives ... has a value": f has one only where each of its atoms does | `test_partial_gives_the_formula_and_its_jets_their_value`, `test_an_atom_only_the_same_at_the_members_is_not_found`, `test_partial_gives_an_atom_alone_once_its_parts_have_a_value`, the y1 and y2 tests |
| `bounded_partials._all_partials` | P, once each conjunct is a fact and each atom of it has a value | the claim it shows, `B - P >= 0` | `test_all_partials_asks_each_partial_and_each_member_to_have_a_value` |
| `steps.Run._use` | P in the claim put in, alone | the claim used, which holds here as its given do | `test_use_gives_a_bound_its_value` |
| `steps.Run._waves_follow` (as before W5-J) | a jet, where its arguments have a value; sin, cos, atan and erf, where their angle has one: so the jets of a slope and wave partners in `partial` | a field is defined at every point through its order (ADR 105); a wave of a number is a number | `test_partial_gives_the_formula_and_its_jets_their_value` |
| `steps.Run._waves_follow`, `formulas._parts_for_a_value`, the prover's `_Writer.make_exist` | P of polynomials in jets (`total`), where its jets have one | "at every point ...: F(y) ... has a value": a polynomial in jets of fields defined at every point, within their orders | `test_a_premise_bound_is_used_at_a_point_then_by_partial_in_a_proof_of_lasts` |
| `steps.Run._let_exist_with_parts` | the atoms of P's members, when P is given a value with its parts | P at its members has a value only where they have one, as a jet at its arguments | `test_a_bound_given_a_value_gives_its_members_one` |

Asked, not given: `Placed._ask_same_bound` (the members), `points._instance` (a premise at a point), `_example_goals`
(an example, which gives nothing), `fields_chosen` (a refusal). The prover's template (`prover/core/bounds.py`)
differentiates formally, and the second checker checks all that it writes.

## What was decided against

- **A new kind of claim**, which every reader of claims would have had to learn. An atom held in one shape reuses
  the readers of formulas, and is refused, by kind, wherever it is not taken.
- **An atom over the statement's own unknowns, with no template**: `use` at x := 3 would then read the partials
  of a constant.
- **Checking smoothness by `_change` levels**, as ADR 125's step 8: it would ask every jet through order b to be an
  atom of the file. The orders are asked of each atom instead.
- **Any formula in a premise's template**: with e of a slot, |e^y| <= 0 at every y would be met by an example of
  0 for a field, with one proof of 0 >= 0. Premises take what they take today.
- **Expanding P on read**: the cost that the claim is for avoiding.

## What is not done

- P in a way of `goes`, an ending of `tells`, `given`, or claimed of what `same_for_all` chooses; a strict or a
  lower bound; norms other than the largest partial; "every order".
- The prover takes the steps `partial` and `all_partials` in no search: a written proof checks, and a stated goal
  is open. A premise with P is not used at points by the search either. The prover writes no template with e or a
  log of a slot, and a bound at an example is checked by its partials only up to 10,000 of them.
- A number that a motion defines in a template has order 1 (b <= 1): higher orders wait for its derivatives of
  higher order.

## Consequences

- Atoms of the kind `partials` (`atoms.Bound`); the steps `partial` and `all_partials`; an entry of
  `examples_shown` for such a premise claim is `{"partials": [proof, ...]}`.
- The word `partials_at_most` (`prover/core/bounds.py`), its page `docs/specs/language/bounds.md`.
- Every program without the word reads, checks and prints as before. The word adds no word that a name may not
  be: in a refusal P prints as "(partial derivatives at (...))", of words that the lines print already.
