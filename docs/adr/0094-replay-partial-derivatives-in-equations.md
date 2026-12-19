# 94. Replay partial derivatives in equations

- Status: accepted.
- Builds on [ADR 86](0086-partial-derivatives-need-certificate-provenance.md).

## State a formula and its equation

Declare each real coordinate as a separate `unknown`, with its unit and any bounds. Build the
field from those coordinates and any fixed parameters by ordinary arithmetic. The second argument
of `partial(field, x)` selects the coordinate that moves. All other independent unknowns are fixed
for that derivative. `partial(partial(field, x), x)` selects the same coordinate twice, and mixed
partials use the two coordinates in order. The result has the field's unit divided by the
coordinate's unit, even when its value is zero.

Use `show` to compare the derivatives in the equation. Its hypotheses must imply that the field and
the derivatives are defined throughout the domain of the proof. For example, the Gaussian on the
line uses positive time and diffusivity, with no bound on position. Its constant normalization can
be any positive number, including the heat kernel's `1 / sqrt(pi)`.

## Replay the equation

The prover already has the chain rule for a directional rate. A partial uses a unit rate along one
coordinate and zero along the others. The witness records the source and coordinate of each
derivative and connects the derivatives to the residual that was shown. The second checker replays
the differentiation in order, checks that the arguments are in their domains, and checks the
residual algebraically. This records differentiation even when its value simplifies to zero.

Using `change` gives the same expanded values and leaves the proof file with the subsequent
algebra alone. Storing standalone polynomial derivative records alongside a proof
would leave the connection between those records and the residual unchecked. The new proof
connects both computations. The standalone format from ADR 86 still serves polynomial
derivatives outside theorem proofs.

## Linear Fourier modes

For two species, supply the real `2 × 2` reaction Jacobian `J` at a homogeneous equilibrium, with
constant strictly positive diffusivities `du` and `dv`. Use unbounded Euclidean space, where every
real wave vector `k` is allowed. The spatial Laplacian multiplies its Fourier mode by
`-q`, with `q = |k|²`. The linear mode matrix is then `J - q diag(du, dv)`.
The derivation and the role of the spatial spectrum are described in
[Krause et al., Modern perspectives on near-equilibrium analysis of Turing systems, section 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8580451/).

Write `a` and `d` for the diagonal entries of `J`. Assume `tr(J) < 0` and `det(J) > 0`,
which give strict stability at `q = 0`. For `q >= 0` the mode trace stays negative. A real
two-by-two matrix of negative trace has a strictly growing mode exactly when its determinant is
negative. Complex conjugate eigenvalues have negative real part. Real eigenvalues with negative
product have opposite signs. A zero determinant leaves one neutral eigenvalue.

The `reaction_diffusion` program proves the determinant formula `A q² - B q + C`, where
`A = du dv`, `B = dv a + du d`, and `C = det(J)`. If this quadratic is negative at some
`q > 0`, then `B q > A q² + C > 0` and
`B² - 4 A C = (2 A q - B)² - 4 A (A q² - B q + C) > 0`.
Conversely, these two strict signs give a negative determinant at the positive minimizer
`q = B / (2 A)`. The library returns this exact squared wave number for rational inputs.
The minimizer is a witness of growth, and need not maximize the growth rate. On a bounded or
periodic domain the spatial spectrum must also contain a growing mode.

## Limits

The first claims concern closed-form PDE residuals and linear growth near a homogeneous
equilibrium. Initial and boundary values, existence and uniqueness of PDE solutions,
validated PDE enclosures, and nonlinear pattern formation are outside this decision.
