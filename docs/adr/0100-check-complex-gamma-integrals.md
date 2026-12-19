# 100. Check complex Gamma integrals by Abel limits

Use an exact rule for the family (x^{s-1}e^{-bx}) on the positive real ray.
The inputs are pairs of real formulas. The theorem has three parts.

1. For (operatorname{Re}s>0) and (operatorname{Re}b>0), the integral is
   holomorphic in (b). On compact subsets of the open half-plane, positive
   exponential damping dominates the integrand and its (b) derivatives
   at infinity. At zero, (x^{operatorname{Re}s-1}) is integrable. For
   positive real (b), substitute (t=bx) in Euler's definition of Gamma.
   The identity theorem extends the value (Gamma(s)exp(-soperatorname{Log}b))
   across the open right half-plane. The logarithm there has argument
   (arctan(operatorname{Im}b/operatorname{Re}b)).
2. At (b=iw), (w\ne0), letting the real damping decrease to zero
   gives the Abel value by continuity of the right side, with argument
   (operatorname{sgn}(w)pi/2). For (0<operatorname{Re}s<1), the ordinary
   integral also converges. Integration by parts on ([R,T]) gives a
   vanishing endpoint at infinity and an absolutely integrable remainder
   with power (operatorname{Re}s-2). The same integration by parts with
   (b=\epsilon+iw) bounds the tail in absolute value by
   [
   \frac{R^{operatorname{Re}s-1}}{|w|}
       left(1+\frac{|s-1|}{1-operatorname{Re}s}ight),
   ]
   uniformly for (epsilon\ge 0). This identifies the ordinary limit with
   the Abel value. For (operatorname{Re}sge 1), integrate from (R) to
   (R+pi/|w|). After factoring (R^{s-1}e^{-iwR}), the integral tends
   to the nonzero integral of (e^{-iwu}) over that fixed interval. The
   tails fail the Cauchy criterion.
3. For real (y\ne0), the recurrence and conjugation give
   (Gamma(1-iy)=-iy,overline{Gamma(iy)}).
   Euler reflection gives
   (Gamma(iy)Gamma(1-iy)=pi/(isinh(pi y))).
   Thus (ysinh(pi y)|Gamma(iy)|^2=pi).
   Also (|Gamma(1+iy)|^2=y^2|Gamma(iy)|^2).

The proof file preserves each integral's four inputs, ordinary or Abel interpretation,
and half-plane or boundary side. Replay checks the domain proofs and reconstructs the
principal logarithm, exponential, and rotation in real arithmetic. The squared-magnitude
equation follows from (cos^2+sin^2=1). Reflection checks both equations above in
cross-multiplied form so that no reciprocal is assumed. The certificate supplies premises
and references to the relevant named quantities. The checker constructs the equation.

Numeric quadrature without an error bound cannot establish the improper limit.
An unchecked table of transforms would allow the ordinary and Abel interpretations or
the two signs of the boundary argument to be interchanged. The rule uses the same
analytic theorem for every admitted (s) and (b), including Fresnel integrals after
a power substitution and the opposite-sign Fourier coefficients of a horizon mode.

See [DLMF §5.2](https://dlmf.nist.gov/5.2#E1) for Euler's definition,
[§5.9](https://dlmf.nist.gov/5.9#E1) for the principal-value Laplace formula
and [§5.5](https://dlmf.nist.gov/5.5#E3) for recurrence and reflection.
