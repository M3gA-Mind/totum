---
description: Exact linear programming with automatically found primal, dual, and Farkas witnesses.
---

# Linear programs

`optimum(c, constraints)` finds or checks the maximum of `c · x`, for `A x <= b` and `x >= 0`.
`infeasible(constraints)` finds or checks a Farkas ray proving that no such `x` exists. Numbers
are integers or fractions. Each constraint is `(coefficients, bound)`.

```python
from totum.algebra.linear_programs import infeasible, optimum

maximum = optimum((3, 2), [((1, 1), 4), ((1, 0), 2), ((0, 1), 3)])
print(maximum)
print(infeasible([((1,), 1), ((-1,), -2)]))
```

```text
10
True
```

The search uses exact simplex feasibility. For an optimum it solves the primal and dual slack
equations together, including zero duality gap. For infeasibility it normalizes the ray so
`y · b = -1`. The returned value is accepted only after checking the witness with exact arithmetic.
An optional `OptimumCertificate` or `FarkasCertificate` checks a witness supplied by the caller.

The independent `check_linear_program_certificate` in `certificates/linear_programs.py` reads only serialized
constraints and primal/dual values or a Farkas ray. It checks the inequalities and equality itself,
without using the search. Use either word in a theorem to write the constraints, result, and witness
to the proof file:

```python totum
@theorem
def packing_has_maximum_ten():
    return optimum((3, 2), [((1, 1), 4), ((1, 0), 2), ((0, 1), 3)]) == 10
```

An unbounded optimum or a feasible system has no certificate of the
requested kind; the search raises `ValueError` when it cannot find one. The solver is intended for
small exact programs; dense matrices can grow expensive as the number of rows and variables rise.
For a 50 by 50 identity constraint matrix, the automatic optimum search took about 0.03 seconds in
this environment.
