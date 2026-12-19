# Matrix exponentials and linear motions

`expm(A, t)` computes the matrix exponential for a small exact rational matrix. If `A` is
nilpotent, it returns the finite series exactly. For a nonnilpotent matrix, give a Taylor `degree`;
the result includes a rational error bound if `||A||∞ |t| < 1`.

```python
from fractions import Fraction
from totum import linear_motion

drug = linear_motion([[-3, 1], [2, -2]], [1, 0])
state = drug.at(Fraction(1, 10), degree=4)
print(state.values)
```

This prints `(Fraction(179651, 240000), Fraction(3751, 24000))`. The model is the two-compartment
system `c₁' = -3 c₁ + c₂`, `c₂' = 2 c₁ - 2 c₂`, starting from `(1, 0)`. Each `MotionState` carries
an absolute error bound for each coordinate; here it is `4/28125`.

The Taylor value is `I + At + (At)²/2! + ... + (At)^n/n!`. Its certificate is checked
independently by reconstructing the series from the generator. `MotionState.certificate` also
includes the initial vector and resulting state; `check_linear_motion_certificate` checks their
matrix product and propagated error bound. If `z = ||A||∞ |t| < 1`, the
omitted tail has norm at most `z^(n+1) / ((n+1)! (1-z))`. This follows from the induced matrix norm
and the geometric bound `exp(z) <= 1/(1-z)`. `check_exponential_certificate` rechecks the exact
series and the bound. For `linear_motion`, the state error is this matrix bound times the infinity
norm of the initial state.

The generator must be a square rational matrix of size at most six. Taylor degree is from zero to
64. A nonnilpotent matrix needs a supplied degree and the norm condition above. There is no general
eigenvalue or algebraic-eigenvalue solver, and no Taylor error guarantee when `z >= 1`. The state is
an exact rational Taylor value with a bound, not an exact evaluation of the exponential.
