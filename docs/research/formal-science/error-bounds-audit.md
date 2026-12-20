# Audit of Totum's error bounds

This reads [`units.py`](../../../src/totum/numbers/units.py) and
[`functions.py`](../../../src/totum/numbers/functions.py) against the literature on interval and
ball arithmetic, and tests them. It answers four questions: is the design sound, how does it
compare to Arb, does worst-case widening hurt, and is three standard uncertainties a
defensible hard bound. It also reports one soundness hole, which is in the checker rather than
in the arithmetic. No code was changed.

## Short answers

| Question | Answer |
| --- | --- |
| Is the ball arithmetic sound as designed? | Yes, as far as reading and 3000 random fuzz cases show. Each rule matches a textbook enclosure. |
| How does it compare to Arb? | Same representation. About 30 times slower on `exp`; bounds slightly tighter at 160 bits; no precision retry; no correlation tracking either. |
| Does worst-case widening hurt? | Not in today's library. It will in long simulations: error grows geometrically with step count, as in any ball arithmetic. |
| Is 3σ a defensible hard bound? | As a stated assumption, yes. As a guarantee, no: CODATA's own G inputs sat up to 7.7σ apart. |
| Any soundness bug? | Yes: `int / int` makes a float that the checker never sees, so false claims about rationals pass. |

## What the design is

A `Quantity` is a midpoint `value` (a `Fraction`), a dimension, and a radius `error` (a
`Fraction`). This is midpoint-radius, or ball, arithmetic: the representation Arb uses, where
"only m needs to be tracked to full precision; a few digits suffice for r"
([Johansson 2017](https://arxiv.org/abs/1611.02831)). Totum keeps 160 bits of midpoint
(`PRECISION`) and rounds the radius up to 32 bits.

### The rules, checked one by one

| Operation | Totum's radius | Standard enclosure | Verdict |
| --- | --- | --- | --- |
| `a + b` | `ea + eb` | same | sound |
| `a * b` | `abs(a)·eb + (abs(b) + eb)·ea` | `abs(a)·eb + abs(b)·ea + ea·eb` | sound (identical) |
| `1 / a` | `ea / (abs(a)·(abs(a) − ea))`, error if `abs(a) ≤ ea` | same | sound |
| `a ** n` | `(abs(a) + ea)^n − abs(a)^n` | monotone bound | sound |
| `abs`, `-` | radius unchanged | 1-Lipschitz | sound |
| rounding | adds `abs(value − kept)`; then radius × (1 + 2⁻³¹), rounded to 32 bits | outward rounding | sound: rounding to nearest at 32 bits moves the radius by at most 2⁻³² relative, and (1 + 2⁻³¹)(1 − 2⁻³²) > 1 |
| `exp(a)` | `exp(a + ea) − exp(a)` plus series loss | monotone convex | sound: the upper side is the wider one |
| `log(a)` | `r / (1 − r)` with `r = ea / a`, plus loss | steepest at the lower end | sound |
| `sqrt(a)` | `ea / root` plus 2⁻ˢʰⁱᶠᵗ | `ea / √a`; `root` is rounded down, so this is larger | sound |
| `sin`, `cos` | `ea` plus series loss; `0 ± 1` once that reaches 1 | 1-Lipschitz | sound |
| comparisons | answer only when the balls are disjoint, else `ChemError` | "certainly" relations on intervals | sound |

The series code in `functions.py` uses the same expansions Mathlib proves bounds for:
`Real.exp_bound` for the Taylor series of `exp`, `Real.sin_bound` and `Real.cos_bound`, and
`Real.sum_range_sub_log_div_le` for the series of ½ log((1+x)/(1−x)) that `log` uses with
`z = (m − 1)/(m + 1)` (names confirmed in the lemmagraph index of Mathlib `e47bb54`). Totum
does not use those lemmas; it argues the loss in its module docstring: under 128 units in the
last place per term, fewer than 2¹² terms, so under 2¹⁹ against the 2²⁰ that `_LOST` allows.
The argument is informal and the margin is a factor of two, so it is the first thing a Lean
port should prove. The 48 guard bits then keep that loss far below the 160 bits reported.

### Fuzzing against an independent library

I drew 3000 random arguments (ordinary fractions, near-integers, values from 10⁻³⁰⁰ to 10⁹,
and values just below 1), then checked that the true value from mpmath at 1200 bits lies in
the ball for `sin`, `cos`, `exp`, `log` and `sqrt`. Each argument was tried exact and again
with a random radius, evaluated at both ends and the middle of the input ball.
`pi` was checked too. No case escaped. The script is a scratch file, not committed; it ran with
`uv run --with mpmath`. Random testing does not prove soundness, but it would have caught an
off-by-one in argument reduction or a series that stopped early.

## Comparison with Arb

Measured with python-flint (Arb in FLINT) at 160 bits on this machine, same inputs:

| Measure | Totum | Arb |
| --- | --- | --- |
| `exp(1/7)`, time per call | 25.4 µs | 0.75 µs |
| `exp(1/7)`, radius | 3.1 × 10⁻⁴⁹ | 1.6 × 10⁻⁴⁸ |
| `sqrt(2)`, radius | 4.9 × 10⁻⁵⁰ | 1.4 × 10⁻⁴⁸ |
| `sin(10⁶)`, radius | 2.2 × 10⁻⁵⁰ | 3.5 × 10⁻⁴⁹ |
| 200 steps of `z = z·x − x·x + 2 − x`, `x = √2`, radius | 1.2 × 10⁻¹⁶ | 1.7 × 10⁻¹⁵ |

Totum's radii are tighter because its midpoint carries 48 guard bits beyond 160. Arb's are
wider but it is 30 times faster, written in C, and covers far more functions (gamma, zeta,
Bessel, hypergeometric, polynomials, matrices). What Arb has that Totum should copy:

- **Precision retry.** Arb's documented pattern is to double the precision until the answer
  is accurate enough. Totum raises `ChemError` when bounds overlap, even when the overlap
  is only rounding at 160 bits. A retry at 320 or 640 bits would decide more comparisons; it
  cannot help when the overlap comes from a measured input.
- **Accuracy as a number.** `arb_rel_accuracy_bits` reports how many bits are right. Totum
  prints `± error` but a theorem cannot ask how much is known.
- **Exact zero handling.** Arb tracks exponents separately from mantissas, so tiny values do
  not inflate denominators. Totum's `_round` does this for inexact values, but exact
  `Fraction` values can grow without bound in long exact calculations; that is a speed risk,
  not a soundness one.

What not to copy: Arb's radius uses its own small floating format (`mag_t`) with upward
rounding everywhere. Totum's `Fraction` radius is simpler to audit, and speed does not yet
matter.

## Does worst-case widening hurt?

Ball arithmetic forgets that two operands are the same quantity. The dependency problem is
old and unavoidable without symbols. Today:

- `x - x` for `G = measured("6.67430(15)e-11 ...")` is `0 ± 9.1e-15`, not zero; the spec says
  so ([language.md](../../specs/language/numbers.md#error-bounds)).
- `G / G` gives `1 ± 1.3e-4`: twice the relative 3σ error of G, where the truth is exactly 1.
- In `hydrogen.totum.py`, `_reduced_mass` computes `me·M / (me + M)` with `me` on both sides,
  so its error is overcounted. The library still checks clean, so the overcount is harmless
  there today.
- The 200-step chain above grew the radius from 10⁻⁴⁹ to 10⁻¹⁶, a factor of about 1.45 per
  step. A rate simulation with thousands of steps would lose every digit. ADR 4 predicted this
  and steers experiments to closed forms.

So widening does not hurt the current library, but it caps any future `simulate` with rates.
The literature's answers, in order of cost:

1. **Higher precision** (Arb): helps rounding loss, not dependency.
2. **Rewriting** so a variable appears once: `me·M/(me+M) = 1/(1/me + 1/M)`. A cheap lint could
   flag a measured value used twice in one expression.
3. **Affine arithmetic or first-order Taylor models**: carry `value + Σ cᵢ εᵢ` with one noise
   symbol per measured input. Then `x − x = 0` and `G/G = 1` exactly, and correlations between
   CODATA constants could be entered. FloatLib uses this to prove `x(1 − x) ≤ 1/3` where plain
   intervals fail ([arXiv:2609.19352](https://arxiv.org/abs/2609.19352)); CORA and Flow* use
   higher-order Taylor models for ODE flowpipes. Cost: a new number type, perhaps 300 lines,
   and every function needs a linearisation with a proved remainder.
4. **Validated ODE integration** (Taylor-model flowpipes, as in Flow*), if `simulate` gains
   rates.

### A side effect: `agrees` gets weaker as error grows

`agrees(a, b)` is true when the balls overlap, so a wider ball passes more easily. The library
has 131 calls to `agrees` in `src/lib/` and `examples/`, including laws such as
`local_limit` in `spin.totum.py` (`agrees(abs(total), 2) or abs(total) < 2`). Widening never
makes such a theorem fail; it makes it vacuous. The language spec warns about this; the checker
does not show which theorems rest on `agrees`.

## Is three standard uncertainties a defensible hard bound?

`measured` turns `9.1093837139(28)` into a ball of radius 3 × 28 in the last digits, and the
docstring says "a result is sound only if the true value is no further off". ADR 4 records the
same condition. As a disclosed assumption this is reasonable. As a hard bound, it is not
something the data support:

- The GUM treats `k = 3` as giving "approximately 99 percent" only if the distribution is
  close to normal with enough degrees of freedom, and warns that intervals at 99 percent and
  above are "especially difficult" to justify because "so little information is generally
  available about the most extreme portions" of the distribution
  ([JCGM 100:2008, Annex G](https://www.iso.org/sites/JCGM/GUM/JCGM100/C045315e-html/C045315e_FILES/MAIN_C045315e/AG_e.html)).
  For a normal distribution, 3σ still leaves 0.27 percent outside.
- CODATA's value of G is `6.67430(15)` only after multiplying the input uncertainties by 3.9.
  Before that, the largest normalized residuals were 7.7, 6.8 and 4.8
  ([CODATA 2022](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf)). Measurements of
  the same constant, each with honest stated uncertainty, disagreed far beyond 3σ.
- The proton radius moved by 3.8 percent between CODATA 2014 and 2018, when the 2014
  uncertainty was 0.70 percent: more than five of its own standard uncertainties
  ([CODATA 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC9890581/)).
- Treating each measured constant as independent is safe for intervals (worst case covers any
  correlation), but it discards the correlation coefficients CODATA publishes, so bounds on
  combinations are wider than they need be.

Recommendations, in order of cost:

1. Keep `k = 3`, and make the checker print which theorems depend on a `measured` value, so
   "proved" and "proved if the measurements hold" are told apart.
2. Let `measured` take the coverage factor explicitly when a source gives an expanded
   uncertainty, as PDG and NUBASE values sometimes do. This is a language change.
3. Record the coverage as part of the quantity, so a theorem can say which assumption it used.

## A soundness hole: floats from integer division

The checker rejects float **literals** before running a program
([checker.py](../../../src/totum/checking/checker.py)), and `Quantity` refuses floats. But Python's
`/` on two `int`s returns a `float`, and so does `int ** negative int`. Neither involves a
literal, and neither reaches `Quantity`. A plain `Fraction` (which `mass` returns) also
silently becomes a `float` when multiplied by one. Reproduction, run with
`uv run totum floats.totum.py` on commit `677b4fb`:

```python totum
assert 1 / 10 + 2 / 10 > 3 / 10  # passes: false for rationals
assert mass(water) * (1 / 1000) > mass(water) / 1000  # fails: true for rationals
assert 10**-1 + 2 * 10**-1 != 3 * 10**-1  # fails: false for rationals
```

Output:

```text
floats.totum.py:4: error: this is false: mass(water) * (1 / 1000) > mass(water) / 1000
floats.totum.py:5: error: this is false: 10 ** -1 + 2 * 10 ** -1 != 3 * 10 ** -1
```

The first line is the bug: a false statement about rational numbers is accepted as true. The
second shows a true one rejected, which is the exact failure ADR 4 and the checker comment
("A float such as 18.015 is not exactly 18.015, so a true theorem would look false") set out to
prevent. A related case: `assert mass(water) == 18015 / 1000` is reported false.

I found no instance in `src/lib/` or `examples/`: library code divides quantities, not bare
integers. So this is a hole in the language, not a wrong result in the library.

Ways to close it, for whoever writes the fix (with a failing test first, per the rules):

- **Rewrite `/` in the AST** so `a / b` with two ints becomes `Fraction(a, b)`. This changes
  Python semantics inside programs and needs a line in `language.md`.
- **Reject at the boundary**: walk every assertion's and theorem's evaluated operands for
  floats. Hard to make complete, since the float can be consumed before the boolean appears.
- **Ban `/` between two int literals** in the AST check. Simple, but incomplete: `n / k` with
  two int variables still makes a float.

The first is the most complete. Literal `**` with a negative exponent needs the same treatment.

### Smaller issues found on the way

These are not soundness bugs, but they are rough edges:

- `bool(quantity("0 m"))` is `True`, because `Quantity` defines no `__bool__`. Inside a
  `@theorem` or law, `return x and y` with quantities silently uses truthiness. A top-level
  `assert` is protected; code inside functions is not.
- `measured("1.0(0) kg", "x")` yields an exact quantity: a stated uncertainty of zero is taken
  at its word. A measured value with zero uncertainty is almost always a typo.
- Printing `exp(1000)` raises `OverflowError`, because `_number` converts the midpoint to a
  `float`. The value itself is fine.
- Exact values print to ten digits with no `±`, so `str` of an exact repeating value hides
  that digits were dropped. Inexact values do count the dropped digits as error.
