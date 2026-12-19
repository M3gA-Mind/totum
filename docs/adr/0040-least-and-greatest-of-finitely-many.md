# 40. The least and the greatest of finitely many numbers

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The research on three bodies has costs, and a step that reads "the least of these finitely many costs is
attained at a member and is not above any". About fifty files cite it. The language had no set, and no word
for a least, so the step stopped at the claim. A claim that the least of a list is at most each of them could
not be stated, and `show` could not be asked for it.

A sound word here is easy to get wrong in two ways. A number `m` that is only *given* to be below each
member says nothing of whether it is one of them, and is not the least. And a rule that took "the least of
the set" as an atom with no checked facts would be an axiom: it would assert every claim about it, including
false ones.

## Decision

Two words, for members that are written out:

```python
least(a, b, c)  # or least([a, b, c])
greatest(a, b, c)
```

- **`least`** is a number that is in every case one of its members and not above any. The members are
  polynomials in unknowns, with one unit, and at least one. A set with no member has no least, and is refused.
  Repeats and order do not count, so `least(a, b) == least(b, a, b)`, and with one member it is that member.
- **`greatest`** is minus the least of the negatives. It is no rule of its own, so there is one place to be wrong.
- **What the prover knows of `least`** is, for members `p1`, ..., `pn` and the least `m`: `pi - m >= 0` for each
  `i`, and, for up to six members, `(p1 - m) ... (pn - m) == 0`. The product is how "attained at a member" is
  said as one polynomial claim, with no `or`.
- **`lower`.** A goal that is the least, alone with the number 1, plus a rest without it, is shown by showing
  each `pi + rest`. Each is a goal about plain polynomials, which the existing search takes.
- **The proof file.** An atom `{"least": [P, ...]}` with `P` polynomials in unknown atoms, and two steps.
  `least`, atom, `which` adds `pi - m >= 0` for `which = i`, and the product `== 0` for `which = n`. It adds the
  atom to what has a value. `lower`, kind, goal, atom, facts is the rule above. `certificates.py` has both.
- **Quantifiers over a finite set** reduce to the members: "every member is `>= m`" is `n` facts, and "some
  member is `m`" is the product. There is no new induction. Where the members are explicit, there is nothing to
  induct on.

## Why it is sound

The atom is a function of the unknowns. In a state, the members are finitely many numbers, at least one. Let
`m` be the least of those. Then `pi - m >= 0` for each `i`, since `m` is the least. And `m` is one of them,
so one factor of the product is 0, and the product is 0. So the facts that the `least` step adds are true in
each state, and the atom has a value in each. They are all that is known of it: the checker adds no other fact.

- **`_vanishes` takes the atom for a free number.** An identity between formulas in the atom that holds when it is
  any number holds when it is the least. The other way round is the one that may give a wrong "no", which the
  checker allows. So the checker is no laxer for the new atom.
- **`lower`.** The goal is `m + r`, and `r` is without `m`, as the checker asks by taking `m` out of it. For each
  `i`, `pi + r >= 0`, or `> 0`, is a fact of the proof, with the formula that the checker works out itself. As
  `m` is one of the `pi`, `m + r` is one of the `pi + r`, so it is `>= 0`, or `> 0`. A `>` is asked of facts that
  are `>` and not only `>=`. Where `m` is taken to have a value is the `least` step: `lower` asks that the atom has one.
- **No rate.** A least is not smooth where two members meet, so `_change` refuses it. A statement of any rule other
  than `numbers` or `cases` that has one is refused when it is read, so `lasts`, `happens`, `settles`, `joined`,
  `reaches`, `repeats`, and `each_n` never see it. `kept` and `Placed` refuse it too, as they refuse an
  integral.
- **Members are only polynomials in unknowns.** They have a value in each state with nothing to be asked, so the
  atom has one. A root, a fraction, or another least in a member would have to be asked to have a value first. A
  least of a least is `least` of the members of both, and can be written as one.
- **The prover.** `_value` takes the least of the members for a sample case, and a least is not sampled as an
  unknown. A `lasts` that would take its change is refused. The prover's own claims are not trusted: `totum
  --proofs` writes each down and `certificates.py` checks it again.

## What was tried to fool it

- 30 random claims `least(..) - c >= 0` and `c - greatest(..) >= 0`, with a floor given and one member of about half
  of them lowered so that the claim is false, were made with a fixed seed. The search showed 13 and refused
  17. Each of the 13 was compared on a grid of 512 points with the true least or greatest, and was true at each
  point where the floor holds. Each was also written down and accepted by the checker. The test keeps them. A
  wider run of 160 claims of other shapes, with a time limit for each, showed 3 and refused 157, and none of
  the 3 was false on its grid. That run is not kept.
- Hand-made files that the checker has to refuse, 17 tests in `tests/test_finite_sets.py`: an atom with no member, with a member
  that is a root, a member changed, dropped, or added; a `lower` that leaves out a member, names one twice, has
  another rest, a rest that is made of the least, a `>` from facts that are not `>`, the wrong atom, or no `least`
  step before it; a `least` step for a member or an atom that is not there; a least in a statement about
  motion; the rate of a least; a least that another statement uses as an atom.
- The prover is asked for the claims that are false: `least(a, b) >= a`, `== a`, `> 0`, `greatest(a, b) <= a`, a floor
  under only some members, a strict floor from facts that are not strict. All are refused.

[Indexed induction](../specs/series.md#indexed-families-sums-and-products) later added symbolic
prefixes for sums and products. The limits below describe the least and greatest rules.

## Not part of the language

- **Index ranges `0..n-1` with a symbolic `n`.** This is the case that the research needs most, and it is not here.
  A sound version needs three things. Numbers with an index, `c(i)`, as a new atom, which the prover and the
  checker would take as one unknown per index for this rule. A bound on the index in a claim, and
  `forall i < n`, which is a claim about each of a symbolic number of unknowns. And an induction on `n` that adds
  one member `c(n)` to the least: `least(c(0..n)) = least(least(c(0..n-1)), c(n))`. That needs the least of
  two numbers, which is here, and the step of the induction ([ADR 28](0028-let-one-induction-rest-on-another.md),
  [ADR 29](0029-show-a-claim-for-each-n.md)) stated over the symbolic family. The last is a rule on its own, with
  an argument for why `n` is a whole number. None of that is certified here, and no word for it is added.
- **A set type, and a set that a condition picks out.** There is no set to take the least of, only its list.
- **`least` of a least.** It is refused as a member. `least(least(a, b), c)` is written `least(a, b, c)`.
- **Use by other theorems, and `where`.** An atom that is not an unknown cannot be put in for another name, as an
  integral cannot. A theorem that has a least in it can be shown and checked, and cannot be used by `using` of
  another theorem that renames it. `using` of one with the same formulas is shown by the prover and refused by
  the checker, as for an integral.
- **A product for more than six members.** The search is not given the product, as it has `2^n` terms. A claim
  that is true only by "it is one of them" is then not found by the search for that many members. `lower`
  needs no product. The checker's `least` step still adds the product for any number.
- **A proof of `least + rest` that is not each member.** If one `pi + rest` is not shown, nothing more is tried.
  That is the claim: `m + rest >= 0` is true exactly where each `pi + rest` is. A proof that rests on the product,
  such as for `rest - least`, is still searched for as before.

## A fix beside it

A proof that multiplies the negated goal by given facts, which the search found, could not be written down:
the product has the negated goal in it, which is a fact only in the step that says "it is not so". The witness
now writes such a product as its factors. The proof is the same, and the checker's rules are the same.
This was found because the lower bound for three members is such a proof. The test
`test_writes_down_a_proof_that_multiplies_the_negated_goal_by_three_given_facts` failed before it.

## What we decided against

- **`least` as a given number.** `m <= a, m <= b, (a - m) (b - m) == 0` as givens, with no atom. It is sound as an
  assumption but cannot show that a least exists, and the reader has to join it by reading each time.
- **Members that are anything with a value.** Roots and fractions need the atoms to have a value before the least has
  one, and `_vanishes` would have to eliminate in an order that has the least in it. Not needed yet.
- **An or.** `m == a or m == b` has no place in a claim, and the product of the gaps is the same.
- **Rates.** A least that is between two members for a time and then another has a kink. A rule for it would be
  a case split on which member is least, and `lasts` has none.
