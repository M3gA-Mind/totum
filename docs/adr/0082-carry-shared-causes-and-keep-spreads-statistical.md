# 82. Carry shared causes and keep spreads statistical

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

[ADR 0004](0004-bound-the-error-of-inexact-numbers.md) represents an inexact number by a
guaranteed interval. This is the right meaning for a bound, but it forgets which parts of two
values came from the same uncertain input. Subtracting a measured value from itself therefore
leaves a nonzero interval, even though the difference is exactly zero. Repeating an input in a
calculation can also make its interval grow as if each occurrence were a new, unrelated error.
The [audit](../research/formal-science/error-bounds-audit.md) reproduces this loss of
dependence.

The library has a separate `spread_through` calculation for estimated standard deviations and
pairwise correlations. It is an approximation for small spreads, and its result is not a
guaranteed bound. Treating that spread as the interval on a `Quantity` would turn a statistical
description into a promise that it cannot make. Measurement guidance makes the distinction too:
NIST combines standard uncertainties with covariance when estimating a standard deviation, and
describes coverage probabilities as properties of a probability distribution, not as hard
bounds ([NIST TN 1297](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-5-combined-standard-uncertainty)).
For nonlinear models and specified input distributions, the GUM Supplement 1 propagates the
distributions and reports output coverage information
([JCGM 101:2008](https://www.bipm.org/en/doi/10.59161/jcgm101-2008)).

## Decision

- Keep worst-case intervals as the meaning of a bounded `Quantity`. They continue to enclose
  every value allowed by their inputs, and comparisons and proofs continue to rely on that
  guarantee.
- Add dependence tracking for bounded inputs using affine arithmetic. Each independent source
  of bounded uncertainty has a noise symbol; values that share a cause share its symbol and
  coefficient. Linear operations preserve those shared terms, so subtracting the same value from
  itself cancels its uncertainty exactly. Nonlinear operations add a fresh remainder symbol with
  a bound large enough to enclose the omitted nonlinear terms. Arithmetic must remain outward
  bounded; dependence tracking may narrow an enclosure, never make it unsound. This follows the
  self-validated affine arithmetic model of Stolfi and de Figueiredo
  ([An Introduction to Affine Arithmetic](https://doi.org/10.5540/tema.2003.04.03.0297)).
- Keep probability distributions and spreads as a separate statistical description alongside
  bounds, not as a replacement for them. A statistical result must retain its input distribution
  assumptions, dependence, and stated coverage level. It must not silently become a hard bound
  or an unconditional theorem.
- A proof may conclude a deterministic statement from a guaranteed enclosure. A probabilistic
  statement may be claimed only under explicit distribution assumptions and a method whose
  numerical or sampling error is itself accounted for. Samples or a stated number of standard
  uncertainties alone are not a proof of a hard bound. This leaves ADR 0008's three-standard-
  uncertainty convention an assumption, not a guarantee.

## Consequences

- The same uncertain input can be reused without pretending each use is independent. Reusing one
  `Quantity` shares its bounded causes, so `x - x` is exactly zero. Distinct quantity instances
  have independent causes even when their centers and errors match.
- Bounds remain suitable for universal claims. They can still widen when nonlinear remainder
  terms are introduced, and comparisons still refuse when an enclosure cannot decide them.
- Statistical calculations can describe typical spread and coverage without weakening the
  guarantee carried by a `Quantity`. The assumptions behind such a result remain visible and
  conditional.
- Affine forms add bookkeeping and may cost more than interval arithmetic. This decision does
  not promise that they tighten every enclosure; it requires soundness, not a particular speedup.

## Alternatives

- **Keep interval arithmetic alone.** It is simple and sound, but cannot represent shared causes;
  repeated use of the same uncertain value loses dependence and causes avoidable widening.
- **Replace bounds with standard deviations.** This captures correlation and is useful for
  measurement models, but a standard deviation is not a guaranteed limit. It cannot preserve the
  meaning of existing interval comparisons and universal proofs.
- **Use distributions for every inexact quantity.** Distribution propagation can answer richer
  statistical questions, but it requires an explicit probability model and often numerical
  propagation. It does not supply the deterministic enclosure required by a proof.
- **Use affine arithmetic as if its coefficients were probabilities.** Its noise symbols encode
  bounded dependence, not probability distributions. Assigning probabilities to them would conflate
  guaranteed enclosures with statistical claims.

## Implementation boundary

`Ball` remains the materialized outward enclosure used by comparisons and proofs. A `Quantity`
also carries an affine center and bounded noise coefficients. Addition, subtraction, negation,
and multiplication propagate shared symbols; a nonlinear product keeps its first-order shared terms
and adds a new bounded symbol for the omitted cross terms. Other operations that currently return an
interval begin with a fresh symbol covering that whole interval, so no correlation is claimed where
none has been propagated. In every case, the affine enclosure is converted back to an outward-rounded
`Ball`. The separate statistical spread calculation and proof rules are unchanged.
