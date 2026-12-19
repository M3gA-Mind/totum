# 92. Indexed folds use induction

Use a shared position and one arbitrary current value per family to verify sums and
products of symbolic length. Each fold has a state that starts at the operation's
identity and appends its term at every step. Splitting off the last term uses the
same append operation. Lean's finite-range zero and successor lemmas give this
decomposition for both sums and products.
[Mathematics in Lean](https://leanprover-community.github.io/mathematics_in_lean/C05_Elementary_Number_Theory.html#induction-and-recursion)

A family can be any sequence because the first value is arbitrary and each advance
supplies an independent new value. Within a step, every reference to that family
sees the same value. A certificate verifies the index, family and accumulator
updates, then verifies the base and step cases with the existing `repeats` rule.
This also lets different accumulators prove a common invariant, such as a sum's
linearity or a product's multiplicativity.

A general indexed atom would also need a representation of which index it reads,
when two such reads coincide, and how to substitute for them in other proof rules.
The callback scope gives this rule a single shared cursor and leaves ordinary
proof arithmetic unchanged. Explicit finite sets and arbitrary interval splits
would require additional rules for relating ranges and are outside this decision.
