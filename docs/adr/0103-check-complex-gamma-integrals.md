# ADR 103. Check complex Gamma integrals by Abel limits

Use an exact rule for the family x^(s−1) exp(−b x) on the positive real ray.
The theorem has three parts.

1. For Re s > 0 and Re b > 0, the integral is holomorphic in b. On compact
   subsets of the open half-plane, positive exponential damping dominates
   the integrand and its b derivatives at infinity. At zero, x^(Re s−1)
   is integrable. For positive real b, substitute t = b x in Euler's
   definition of Gamma. The identity theorem extends the value
   Γ(s) exp(−s Log b) across the open right half-plane, where the principal
   logarithm has argument arctan(Im b / Re b).
2. At b = iw with w ≠ 0, letting the real damping decrease to zero
   gives the Abel value by continuity of the right side, with argument
   sign(w) π/2. For 0 < Re s < 1, the ordinary integral also converges.
   Integration by parts on [R, T] gives a vanishing endpoint at infinity
   and an absolutely integrable remainder with power Re s − 2. The same
   integration by parts with b = ε + iw bounds the tail in absolute value
   by R^(Re s−1) (1 + |s−1| / (1−Re s)) / |w|, uniformly for ε ≥ 0.
   This identifies the ordinary limit with the Abel value. For Re s ≥ 1,
   integrate from R to R + π/|w|. After factoring out
   R^(s−1) exp(−iwR), the integral tends to the nonzero integral of
   exp(−iwu) over that fixed interval. The tails fail the Cauchy criterion.
3. For real y ≠ 0, the recurrence and conjugation express Γ(1−iy) as
   −iy times the conjugate of Γ(iy). Euler reflection gives
   Γ(iy) Γ(1−iy) = π/(i sinh(πy)). Thus y sinh(πy) |Γ(iy)|² = π.
   The recurrence also gives |Γ(1+iy)|² = y² |Γ(iy)|².

The proof file preserves each integral's four inputs, ordinary or Abel interpretation,
and half-plane or boundary side. Replay checks the domain proofs and reconstructs the
principal logarithm, exponential, and rotation in real arithmetic. The squared-magnitude
equation follows from cos² + sin² = 1. Reflection checks both equations above in
cross-multiplied form. The certificate supplies premises and references to the
relevant named quantities. The checker constructs the equation.

Numeric quadrature without an error bound cannot establish the improper limit.
An unchecked table of transforms would allow the ordinary and Abel interpretations or
the two signs of the boundary argument to be interchanged. The rule uses the same
analytic theorem for every admitted s and b, including the power-law form of
Fresnel integrals and the opposite-sign Fourier coefficients of a horizon mode.

See [DLMF §5.2](https://dlmf.nist.gov/5.2#E1) for Euler's definition,
[§5.9](https://dlmf.nist.gov/5.9#E1) for the principal-branch Laplace formula
and [§5.5](https://dlmf.nist.gov/5.5#E3) for recurrence and reflection.
