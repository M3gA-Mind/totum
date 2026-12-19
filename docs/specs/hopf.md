---
description: Check where a planar polynomial equilibrium changes stability and creates small periodic orbits.
---

# Hopf bifurcations

Use `hopf_at` to show that small periodic orbits appear near an equilibrium as a parameter passes a
critical value. A supercritical Hopf bifurcation creates attracting orbits on the side where the
equilibrium is unstable. A subcritical one creates repelling orbits on its stable side.

For the Brusselator with feed A fixed at 1, the bifurcation occurs at B = 2.

```python totum
x, y, b = unknown("x"), unknown("y"), unknown("b")


@theorem
def the_brusselator_changes_stability():
    rates = [1 - (b + 1) * x + x**2 * y, b * x - x**2 * y]
    return hopf_at(
        rates,
        [x, y],
        b,
        [1, 2, 2],
        kind="supercritical",
        crossing="increasing",
    )
```

The rates are in the order of the state variables, and the point lists the two state coordinates
followed by the parameter value. `crossing` is `"increasing"` if the trace of the state Jacobian
goes from negative to positive as the parameter increases, or `"decreasing"` for the reverse.

## What is checked

The supplied point must be an exact equilibrium. The state Jacobian must have zero trace
and positive determinant there, so its eigenvalues are a nonzero purely imaginary pair. Its
inverse gives the derivative of the nearby equilibrium as the parameter changes. The checker
differentiates the trace along that equilibrium and checks the claimed crossing direction.

The sign of the first Lyapunov coefficient determines the kind. The checker differentiates the
two rates through order three and evaluates the planar formula in coordinates where the linear
part is a rotation. The change of coordinates uses the square root of the determinant.
Multiplying the formula by eight times that square root cancels the square roots, so the checker
can find the sign with rational arithmetic. The proof file records
the polynomial family, the point, and the two signs, and replay checks them from scratch.
[Yuri Kuznetsov, *Andronov–Hopf bifurcation*](https://www.scholarpedia.org/article/Andronov-Hopf_bifurcation)

## Limits

The rates are dimensionless rational polynomials in two state variables and one parameter. Each
power is at most 64. The point is rational and the derivative of the trace and the first
Lyapunov coefficient must both be nonzero. A proof describes the behavior sufficiently near the
critical parameter. Use a [return map](rounds.md) to certify a periodic orbit at a specified
parameter value and state interval.
