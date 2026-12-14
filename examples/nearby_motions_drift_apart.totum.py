"""Two nearby motions of one law drift apart, and Gronwall's inequality says how fast.

A law `u' = f(u)` has no formula for its paths, but two paths from nearby starts can still be held
against each other. Here `f(u) = u - u^3`. Its slope is never above 1, so for two paths
`(x - y) (f(x) - f(y)) <= (x - y)^2`. That is a one-sided Lipschitz bound with `L = 1`, which is all
that is needed. Every law with `|f(x) - f(y)| <= L |x - y|` meets it.

The second path is pushed by a little each moment, `y' = f(y) + d`, with `d^2 <= s`: that is a
polygon that is not quite a path, or a measurement of a law. Let `g = (x - y)^2`. Then
`g' <= 3 g + s`, as `2 L + 1 = 3`: the bound of Gronwall's inequality has `K = 3` and `c = s`.
So `g < a e^(3 t) + (s / 3) (e^(3 t) - 1)` if `g < a` at the start.

The prover has no exponential of an unknown, so `gronwall` gives it as `E`, the number with
`E' = 3 E` and `E = 1` at the start. That is e^(3 t). `W` is `(s / 3) (E - 1)`. Neither is a formula
here. The last theorems keep `E` below 2 while `3 t <= 1/2`, with no exponential at all.
"""

# The two paths and the push on the second; the clock, E, and W; the bound a on
# the squared gap at the start, and the bound s on the square of the push.
_x, _y, _push = unknown("x"), unknown("y"), unknown("d")
_clock, _growth, _added = unknown("t"), unknown("E"), unknown("W")
_start, _small = unknown("a", above=0), unknown("s")


def _law(u):
    """The law: u changes at u - u^3, which is never steeper than 1 upwards."""
    return u - u**3


# How each unknown changes: x follows the law, y follows it with a push, and the
# clock runs at 1. `_all` adds E, which grows as e^(3 t), and W, which grows at
# s E.
_paths = [(_x, _law(_x)), (_y, _law(_y) + _push), (_clock, 1)]
_gap = (_x - _y) ** 2
_a_push_is_small = _push**2 <= _small
_all = [*_paths, (_growth, 3 * _growth), (_added, _small * _growth)]


@theorem
def two_nearby_paths_drift_apart_at_most_like_e():
    """If the squared gap starts below `a`, it stays below `a E + W`, with `E` and `W` as above.

    The change of the squared gap is `2 (x - y) (f(x) - f(y) - d)`. By the slope of `f`, that is at
    most `2 (x - y)^2 - 2 (x - y) d`. And `-2 (x - y) d <= (x - y)^2 + d^2` is `(x - y + d)^2 >= 0`.
    So the change is at most `3 g + s`.
    """
    return gronwall(
        _gap,
        _paths,
        grows_by=3,
        adds=_small,
        starts_below=_start,
        growth=_growth,
        total=_added,
        throughout=[_a_push_is_small],
        # Facts for the proof: a square is not below zero, and so the slope of f
        # is never above 1.
        using=[
            (_x - _y + _push) ** 2 >= 0,
            (_x - _y) ** 2 * (_x**2 + _x * _y + _y**2) >= 0,
            (_x - _y) * (_law(_x) - _law(_y)) <= (_x - _y) ** 2,
        ],
    )


@theorem
def the_growth_is_below_two_for_a_while():
    """While `3 t <= 1/2`, `E` is at most 2, as `E (1 - 3 t)` never rises above 1."""
    # E (1 - 3 t) cannot rise while E grows as e^(3 t). So E <= 1 / (1 - 3 t),
    # at most 2 to t = 1/6.
    soon = 1 - 3 * _clock
    return lasts(
        [(_clock, 1), (_growth, 3 * _growth)],
        always=[_growth > 0],
        never_falls=[_clock >= 0, 1 - _growth * soon >= 0],
        throughout=[_clock <= exact("1/6")],
        so=[_growth <= 2],
    )


@theorem
def what_is_added_is_at_most_two_pushes_a_second():
    """While `E <= 2`, `W' = s E <= 2 s`, so `W <= 2 s t` if `W` starts at 0 and `s >= 0`."""
    with given(_small >= 0):
        return lasts(
            [(_clock, 1), (_growth, 3 * _growth), (_added, _small * _growth)],
            always=[],
            never_falls=[2 * _small * _clock - _added >= 0],
            throughout=[_growth <= 2],
        )


@theorem
def two_nearby_paths_stay_close_for_a_sixth_of_a_second():
    """From a squared gap below `a`, the gap stays below `2 a + 2 s t`, up to `t = 1/6`.

    The theorems are put together in order: the gap is below `a E + W`, `E` is at most 2, and `W` is
    at most `2 s t`. The clock, `E`, and `W` start at 0, 1, and 0, as for e^(3 t).
    """
    with given(_small >= 0):
        return joined(
            [
                two_nearby_paths_drift_apart_at_most_like_e,
                the_growth_is_below_two_for_a_while,
                what_is_added_is_at_most_two_pushes_a_second,
            ],
            _all,
            # Where each motion starts, and what the three theorems then show
            # together.
            start=[_clock == 0, _growth == 1, _added == 0, _gap < _start],
            throughout=[_a_push_is_small, _clock <= exact("1/6")],
            always=[_gap < 2 * _start + 2 * _small * _clock],
        )


# Prints:
#
#     squared gap below a = 101/1000000 at the start, push d^2 <= s = 1/10000
#     t = 0: below 0.000101
#     t = 1/12: below 0.000139154081 ± 2.5e-14
#     t = 1/6: below 0.0001881448907 ± 2.7e-15
@main
def how_far_apart_after_a_while():
    """The bound `a e^(3 t) + (s / 3) (e^(3 t) - 1)`, with e^(3 t) worked out with its error."""
    # A small squared gap and a small push, made up to show the size of the
    # bound.
    start, small = exact("101/1000000"), exact("1/10000")
    print(f"squared gap below a = {start} at the start, push d^2 <= s = {small}")
    for moment in [exact(0), exact("1/12"), exact("1/6")]:
        grown = exp(3 * moment)
        bound = start * grown + small / 3 * (grown - 1)
        print(f"t = {moment}: below {bound}")
