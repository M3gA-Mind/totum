"""Definite integrals for the prover: what is known of one, and the rules that give its value.

An integral here has an antiderivative that the program names. The rules show that its rate is the
integrand, and the value is the difference of the antiderivative at the two ends.

| Module | What it is |
| --- | --- |
| `records.py` | `_Integral`, `_Open`, and the facts and predicates that read them |
| `definite.py` | `integral`, `integral_substitution`, `by_parts` |
| `windows.py` | `abs_wave_integral`: the integral of the absolute value of a wave |

Each module imports the ones above it in this list. `totum.prover.core.unknowns` and
`totum.prover.core.search` import `records` and `windows` where they use them.
"""
