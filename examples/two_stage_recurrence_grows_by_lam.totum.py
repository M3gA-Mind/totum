"""A two-entry linear recurrence grows at least as fast as a supplied factor.

Let the state be `(J, A)`, with `J` changing to `F A` and `A` changing to `s J + p A` at
each step. If `lam >= 1` and `lam**2 <= F s + p lam`, then from `(F A0, A0)` the second entry
is at least `lam**n A0` after n steps, and `lam J` is at least `F lam**n A0`.

The entries are abstract exact numbers. This example makes no claim about any species, measured
survival or reproduction, or the source of these coefficients. Its rational instance only shows
how the recurrence is evaluated. The theorem holds for every exact choice satisfying its givens.

Based on the Problems of Life [two-stage recurrence problem](https://api.problemsoflife.xyz/api/catalog/two-stage-population-grows-by-lam/problem.totum.py).
"""

_matrices = use("matrices")

# State entries and coefficients of one generic two-entry linear recurrence.
_young = unknown("J", role="state", description="first entry of the two-stage state")
_adult = unknown("A", role="state", description="second entry of the two-stage state")
_factor = unknown("F", role="parameter", description="coefficient from A into J")
_s_coefficient = unknown("s", role="parameter", description="coefficient from J into A")
_p_coefficient = unknown("p", role="parameter", description="coefficient from A into A")
_lam = unknown("lam", role="parameter", description="claimed lower growth factor")
_start = unknown("A0", role="constant", description="positive scale for the initial state")
_growth = unknown(
    "y", role="state", description="the running value of lam raised to the step count"
)

# Each row gives one entry of the next state; y tracks the proposed lower bound.
_step = [
    (_young, _factor * _adult),
    (_adult, _s_coefficient * _young + _p_coefficient * _adult),
    (_growth, _lam * _growth),
]


@theorem
def the_second_entry_grows_at_least_by_lam_each_step():
    """From `(F A0, A0)`, after n steps `A >= y A0` and `lam J >= F y A0`, where `y = lam**n`.

    If `A >= y A0` and `lam J >= F y A0` now, the next second entry is at least
    `(F s / lam + p) y A0`, which is at least `lam y A0` by the condition on `lam`. The next first
    entry gives the other inequality. Both hold initially because `lam >= 1`.
    """
    with given(
        _factor > 0,
        _s_coefficient > 0,
        _s_coefficient <= 1,
        _p_coefficient >= 0,
        _p_coefficient <= 1,
        _lam >= 1,
        _lam**2 <= _factor * _s_coefficient + _p_coefficient * _lam,
        _start > 0,
    ):
        return repeats(
            _step,
            start=[(_young, _factor * _start), (_adult, _start), (_growth, 1)],
            keeps=[
                _adult >= _growth * _start,
                _lam * _adult >= _lam * _growth * _start,
                _lam * _young >= _factor * _growth * _start,
                _growth >= 1,
            ],
            example=[
                _factor == 4,
                _s_coefficient == exact("1/2"),
                _p_coefficient == exact("1/2"),
                _lam == exact("3/2"),
                _start == 1,
                _young == 4,
                _adult == 1,
                _growth == 1,
            ],
        )


# Prints:
#
#     Exact recurrence with F = 4, s = 1/2, p = 1/2, lam = 3/2, and (J, A) = (4, 1):
#     after 1 step: (J, A) = (4, 5/2); A >= 3/2
#     after 2 steps: (J, A) = (10, 13/4); A >= 9/4
#     after 3 steps: (J, A) = (13, 53/8); A >= 27/8
@main
def follow_an_exact_two_stage_recurrence():
    """Apply the two-by-two transition matrix to one exact rational initial state."""
    factor, survival = exact(4), exact("1/2")
    persistence, lam = exact("1/2"), exact("3/2")
    transition = _matrices.Matrix([[0, factor], [survival, persistence]])
    state = _matrices.column(factor, 1)
    growth = exact(1)
    print("Exact recurrence with F = 4, s = 1/2, p = 1/2, lam = 3/2, and (J, A) = (4, 1):")
    for step in range(1, 4):
        state = transition @ state
        growth *= lam
        young, adult = (row[0] for row in state.rows)
        step_name = f"after {step} step{'s' if step > 1 else ''}"
        print(f"{step_name}: (J, A) = ({young}, {adult}); A >= {growth}")
