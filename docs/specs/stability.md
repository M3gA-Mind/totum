# Local stability of polynomial equilibria

`stable_at` checks an exact rational equilibrium of a polynomial ODE using a supplied Lyapunov
matrix, or finds one by solving an exact rational Lyapunov equation. A positive definite matrix
`P` with `Jᵀ P + P J` negative definite proves that the linearization is asymptotically stable. The
Lyapunov indirect theorem then gives local asymptotic stability of the nonlinear polynomial system
at that equilibrium.

```python
from fractions import Fraction
from totum import stable_at, unknown

x, v = unknown("x"), unknown("v")
proof = stable_at(
    [v, -x - 2 * v],
    [x, v],
    [0, 0],
    [[Fraction(3, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(1, 2)]],
)
print(proof.jacobian)
```

This prints `((Fraction(0, 1), Fraction(1, 1)), (Fraction(-1, 1), Fraction(-2, 1)))`. The
certificate is `proof.certificate`. `check_stability_certificate` independently verifies that the
point is an equilibrium, differentiates each rate exactly, checks `P` is symmetric positive
definite, and checks `Jᵀ P + P J` is symmetric negative definite with exact Sylvester pivots.
The result also has `proof.routh_hurwitz`, exact evidence from the Jacobian's characteristic
polynomial. For this oscillator its coefficients after the leading one are `(2, 1)`, and its
leading Hurwitz determinants are `(2, 2)`. `check_routh_hurwitz_certificate` checks that evidence
again using exact rational arithmetic and only the standard library. For a real monic polynomial,
positive leading Hurwitz determinants certify that every root has negative real part.

`unstable_at` proves local instability when you supply one exact positive rational eigenvalue and
its nonzero rational eigenvector. For a saddle with rates `x' = x`, `y' = -y`, the origin has the
eigenpair `(1, (1, 0))`:

```python
from totum import unstable_at, unknown

x, y = unknown("x"), unknown("y")
proof = unstable_at([x, -y], [x, y], [0, 0], 1, [1, 0])
assert proof.eigenvalue == 1 and proof.eigenvector == (1, 0)
```

`proof.certificate` is checked by `check_instability_certificate`, which independently checks the
point is an equilibrium, recomputes the Jacobian, and verifies `J v = λ v` with `λ > 0`. This is a
sufficient witness only; it does not find eigenpairs or prove instability when no positive rational
eigenpair is supplied.

Omit the Lyapunov matrix to solve `Jᵀ P + P J = -I` exactly:

```python
from fractions import Fraction
from totum import stable_at, unknown

x, v = unknown("x"), unknown("v")
proof = stable_at([v, -x - 2 * v], [x, v], [0, 0])
assert proof.lyapunov == ((Fraction(3, 2), Fraction(1, 2)), (Fraction(1, 2), Fraction(1, 2)))
```

The result is still passed through the same independent certificate checker. A system that is not
stable may have no positive definite solution; in that case the checked certificate is refused.

Rates and variables must be dimensionless rational polynomials, with one rate per distinct
variable. The point and witness use exact integers or fractions. At most six variables and powers up
to 64 are accepted. Automatic discovery solves one exact Lyapunov equation and does not search over
other right-hand sides or polynomial witnesses. It proves local asymptotic stability only, not
stability away from the equilibrium or a basin of attraction.
