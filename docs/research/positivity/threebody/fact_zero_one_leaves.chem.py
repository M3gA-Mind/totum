"""Three bodies with energy 0: if P passes every bound, one leaves two that are bound, for good.

A part of `what_is_left_at_zero_energy` in `fact_what_is_left.chem.py`. It builds on
`fact_zero_push.chem.py`, which says what rho, u, W and P = rho u^2 are. P never falls. Here it
passes every number. The other case is in `fact_zero_all_part.chem.py`.

The idea: P = rho u^2 is large when the size grows much faster than a fall from afar would make it.
Only a very close pair can pay for that. So one pair is close for good, and the third one flies off
faster than the pull of the pair can stop.

N is a number that is large enough, and is picked once. P >= N from some moment on:

    N >= 32 S, N >= C / 4 and N >= 24 K, where K = G M, S = G (m1 m2 + m1 m3 + m2 m3) / M and C is
    the largest of `the_nearest_pair_moves_no_faster_than_its_pull`, over the three pairs

The tree. From that moment on:

1. The nearest pair is within rho / 16 at each moment: shown.
2. So each distance is at most rho / 16, or at least 15 rho / 16: shown.
3. So the near pair is the same one for ever: shown, by `lasts`. Call its distance r.
4. With R the distance of the third from the middle of the pair: R >= rho, so R >= 16 r: shown.
5. R' > 0, and R R'^2 >= P / 4 >= 6 K: shown.
6. R'' >= -2 K / R^2: shown from the pull. So R'^2 / 2 - 2 K / R never falls: shown, by `lasts`.
   It is at least K / R1, with R1 the value of R at that moment, so R' is above a fixed number l.
7. The energy is 0, so that of the pair stays below a fixed number below 0. So the pair is bound,
   and r is at most a fixed number: shown.

So the third leaves with speed to spare, and the two that it leaves are bound. That its speed has a
limit is `a_far_body_that_goes_out_has_a_limit_speed` in `fact_what_is_left`, and the limit is at
least l > 0.

**In words**: what each letter stands for, that the axes add up, the formula for R'', and that the
moment for 1 to 5 is one moment. A test in floats tried 4 to 7 on 36,306 random states in space
with E = 0 and P above N. None failed. That is no proof, and it was not kept in the repository.
"""

from chemlean import *

_push = use("fact_zero_push")
rho, u, W, P = _push.rho, _push.u, _push.W, _push.P
r, pair_speed, S, C = _push.r, _push.pair_speed, _push.S, _push.C

_N = unknown("N", "m^3 s^-2", above=0)
_length, _speed = quantity("1 m"), quantity("1 m/s")
_flow = quantity("1 m^3 s^-2")


# --- 1 to 3. One pair is near for good. ---


@theorem
def the_nearest_pair_is_very_near():
    """P r <= 2 S rho for the nearest pair, from u^2 <= 2 W and W r <= S. So r <= rho / 16."""
    with given(u**2 <= 2 * W, W * r <= S, P >= _N, _N >= 32 * S):
        return show(P * r <= 2 * S * rho, using=[u**2 * r <= 2 * S]) and show(
            16 * r <= rho,
            using=[32 * S * r <= P * r, 32 * S * r <= 2 * S * rho, 2 * S * (16 * r) <= 2 * S * rho],
        )


_other = unknown("s", "m", above=0)


@theorem
def each_distance_is_very_near_or_far():
    """For the nearest one r <= rho / 16, and for the other two s >= rho - r >= 15 rho / 16.

    The second is `two_distances_from_one_body_add_up_to_the_size`. The product covers both.
    """
    with given(16 * r <= rho):
        near = show(
            (rho - 16 * r) * (15 * rho - 16 * r) >= 0 * rho**2,
            using=[rho - 16 * r, rho * (rho - 16 * r) >= 0 * rho**2],
        )
    with given(16 * r <= rho, r + _other >= rho):
        far = show(
            (rho - 16 * _other) * (15 * rho - 16 * _other) >= 0 * rho**2,
            using=[
                16 * _other - 15 * rho,
                rho * (16 * _other - 15 * rho) >= 0 * rho**2,
            ],
        )
    return near and far


@theorem
def the_near_pair_stays_the_near_pair():
    """A pair within rho / 2 is so for ever. To part it would have to pass where no distance is.

    The motion has no hit, so r changes without a jump. `a_pair_within_half_the_size_is_the_nearest`
    then gives r <= rho / 16 at each moment.
    """
    return lasts(
        [*_push.size_moves, (r, pair_speed)],
        always=[2 * r < rho],
        throughout=[rho > 0, r > 0, (rho - 16 * r) * (15 * rho - 16 * r) >= 0 * rho**2],
    )


@theorem
def a_pair_within_half_the_size_is_the_nearest():
    """The other two distances are at least rho - r > r. So `the_nearest_pair_is_very_near` is
    about this pair, at each moment from then on."""
    with given(2 * r < rho, r + _other >= rho):
        return show(_other > r)


# --- 4 and 5. The third one is far, and fast. ---

_m1, _m2, _m3 = (unknown(n, "kg", above=0) for n in ("m1", "m2", "m3"))
_x1, _x2 = unknown("x1", "m"), unknown("x2", "m")
R, third = unknown("R", "m", above=0), unknown("R'", "m/s")
_in, _out = unknown("n", above=0), unknown("f", above=0)


@theorem
def the_size_from_the_pair_and_the_third_along_one_axis():
    """sum of m x^2 = mu (x1 - x2)^2 + nu X^2, with X = x3 - (m1 x1 + m2 x2) / (m1 + m2).

    mu = m1 m2 / (m1 + m2) and nu = (m1 + m2) m3 / M. Add the axes, in words, and divide by M:
    rho^2 = n r^2 + f R^2, with n = mu / M and f = nu / M. With speeds for places it says
    2 T / M = n |v12|^2 + f |V|^2. The change of the first is rho u = n r r' + f R R'.
    """
    both = _m1 + _m2
    x3 = -(_m1 * _x1 + _m2 * _x2) / _m3
    apart = x3 - (_m1 * _x1 + _m2 * _x2) / both
    total = both + _m3
    return show(
        _m1 * _x1**2 + _m2 * _x2**2 + _m3 * x3**2
        == _m1 * _m2 / both * (_x1 - _x2) ** 2 + both * _m3 / total * apart**2
    )


@theorem
def the_two_weights_are_small():
    """n <= 1 and f <= 1 / 4: f is s (1 - s), with s = m3 / M."""
    both = _m1 + _m2
    total = both + _m3
    return show(_m1 * _m2 / (both * total) <= 1) and show(
        4 * both * _m3 / total**2 <= 1, using=[(both - _m3) ** 2 / total**2 >= 0]
    )


@theorem
def the_third_is_far():
    """R >= rho, as f R^2 = rho^2 - n r^2 >= rho^2 (1 - 1 / 256), and f <= 1 / 4. So R >= 16 r."""
    with given(
        rho**2 == _in * r**2 + _out * R**2,
        _in <= 1,
        4 * _out <= 1,
        16 * r <= rho,
        example=[
            rho == _length,
            r == _length / 16,
            2 * _length == R,
            _in == quantity("1") / 4,
            _out == quantity("1023") / 4096,
        ],
    ):
        far = show(
            rho <= R,
            using=[
                256 * r**2 <= rho**2,
                _in * r**2 <= r**2,
                4 * _out * R**2 <= R**2,
                rho**2 <= R**2,
            ],
        )
        return far and show(16 * r <= R, using=[rho <= R])


_K = unknown("G M", "m^3 s^-2", above=0)
_grow = unknown("R R'", "m^2/s")


@theorem
def the_pair_takes_little_part_in_the_growth():
    """f R R' >= rho u / 2, as rho u = n r r' + f R R', and (r r')^2 <= C r <= rho^2 u^2 / 4."""
    inner = unknown("r r'", "m^2/s")
    with given(
        u > 0,
        rho * u == _in * inner + _out * _grow,
        _in <= 1,
        inner**2 <= C * r,
        16 * r <= rho,
        P >= _N,
        4 * _N >= C,
        example=[
            rho == _length,
            u == _speed,
            inner == quantity("0 m^2/s"),
            r == _length / 16,
            _in == quantity("1") / 4,
            _out == quantity("1") / 4,
            _grow == quantity("4 m^2/s"),
            _flow == _N,
            _flow == C,
        ],
    ):
        return show(
            _out * _grow >= rho * u / 2,
            using=[
                16 * C * r <= C * rho,
                C * rho <= 4 * P * rho,
                inner**2 <= (rho * u / 2) ** 2,
                inner <= rho * u / 2,
                _in * inner <= rho * u / 2,
            ],
        )


@theorem
def the_third_is_fast():
    """R' > 0 and R R'^2 >= P / 4 >= 6 K.

    Squared, f R R' >= rho u / 2 says f^2 R^2 R'^2 >= rho P / 4. And rho >= f R, as rho^2 >= f R^2
    >= f^2 R^2. So f R R'^2 >= P / 4, with f <= 1.
    """
    with given(
        u > 0,
        _out * (R * third) >= rho * u / 2,
        rho**2 >= _out * R**2,
        4 * _out <= 1,
        P >= _N,
        _N >= 24 * _K,
        example=[
            rho == _length,
            2 * _length == R,
            _out == quantity("1") / 4,
            u == 5 * _speed,
            third == 5 * _speed,
            24 * _flow == _N,
            _flow == _K,
        ],
    ):
        out = show(third > 0, using=[_out * R * third > 0, _out * R * third / (_out * R) > 0])
        fast = show(
            R * third**2 >= 6 * _K,
            using=[
                (_out * R) ** 2 <= rho**2,
                _out * R <= rho,
                (_out * R * third) ** 2 >= (rho * u / 2) ** 2,
                (_out * R * third) ** 2 >= rho * P / 4,
                (_out * R * third) ** 2 >= _out * R * P / 4,
                _out * R * third**2 >= P / 4,
                R * third**2 >= _out * R * third**2,
            ],
        )
        return out and fast


# --- 6. It never comes back. ---

_acc, _g = unknown("R''", "m s^-2"), unknown("g", "m s^-2")
_turn = unknown("j^2", "m^4 s^-2")
_R1, _l = unknown("R1", "m", above=0), unknown("l", "m/s", above=0)


@theorem
def the_pull_on_the_third_is_at_most_twice_that_of_one_mass():
    """R'' = j^2 / R^3 - g >= -g >= -2 K / R^2, for R >= 16 r.

    g is at most K (R + r) / (R - r)^3, as in `the_pull_of_the_pair_is_near_G_M_over_R_squared` of
    `fact_what_is_left`: each of the two is within r of their middle. What turns round it, j^2 /
    R^3, only pushes outward. So there is a bound from below and none from above.
    """
    with (
        given(16 * r <= R, R - r > 0, _turn >= 0),
        given(_acc == _turn / R**3 - _g, _g <= _K * (R + r) / (R - r) ** 3),
    ):
        return show(
            _acc >= -2 * _K / R**2,
            using=[
                (R + r) / (R - r) ** 3 <= 2 / R**2,
                _K * (R + r) / (R - r) ** 3 <= 2 * _K / R**2,
                _turn / R**3 >= 0 * _g,
            ],
        )


@theorem
def the_third_never_comes_back():
    """R'^2 / 2 - 2 K / R never falls, and is at least K / R1 at the start, where R = R1.

    So R' > l for ever, for each l with l^2 < 2 K / R1. At the start R'^2 / 2 >= 3 K / R1, which is
    `the_third_is_fast`.
    """
    with given(_l**2 * _R1 < 2 * _K):
        return lasts(
            [(R, third), (third, _acc)],
            always=[R > 0, third > _l],
            never_falls=[R >= _R1, third**2 / 2 - 2 * _K / R >= _K / _R1],
            throughout=[_acc >= -2 * _K / R**2],
            using=[_l**2 < 2 * _K / _R1, third**2 > _l**2],
        )


# --- 7. The two that are left are bound. ---

_alpha, _beta = unknown("alpha", "m^3 s^-2", above=0), unknown("beta", "m^3 s^-2", above=0)
_seen, _V = unknown("|v12|", "m/s"), unknown("|V|", "m/s")
_rest = unknown("pull on the third", "m^2 s^-2")


@theorem
def the_two_that_are_left_are_bound():
    """The pair's energy, divided by M, is at most -f K / R1, so it stays below a number below 0.

    E = 0 says: n |v12|^2 / 2 - alpha / r + f |V|^2 / 2 - rest = 0, with alpha = G m1 m2 / M. The
    rest is the pull of the third on the two, at most beta / (R - r), with beta = G (m1 + m2) m3 / M
    = f K, as each of the two is at least R - r from it. And |V| >= |R'|.
    """
    pair = _in * _seen**2 / 2 - _alpha / r
    with (
        given(R - r > 0),
        given(
            16 * r <= R,
            _beta == _out * _K,
            _rest <= _beta / (R - r),
            pair + _out * _V**2 / 2 - _rest == quantity("0 m^2 s^-2"),
            third**2 <= _V**2,
            third**2 / 2 - 2 * _K / R >= _K / _R1,
            example=[
                16 * _length == R,
                r == _length,
                *[x == quantity("1") for x in (_in, _out)],
                *[x == _flow for x in (_K, _beta)],
                16 * _length == _R1,
                _rest == quantity("0 m^2 s^-2"),
                _speed == _V,
                third == _speed,
                _seen == quantity("0 m/s"),
                _alpha == _flow / 2,
            ],
        ),
    ):
        steps = [
            1 / (R - r) <= 2 / R,
            _beta / (R - r) <= 2 * _out * _K / R,
            _out * _V**2 / 2 >= _out * third**2 / 2,
            _out * (third**2 / 2 - 2 * _K / R) >= _out * (_K / _R1),
        ]
        return show(pair <= -_out * _K / _R1, using=steps)


@theorem
def the_two_that_are_left_stay_within_a_fixed_distance():
    """From n |v12|^2 / 2 - alpha / r <= -f K / R1 follows r <= alpha R1 / (f K)."""
    with given(_in * _seen**2 / 2 - _alpha / r <= -_out * _K / _R1):
        return show(
            r <= _alpha * _R1 / (_out * _K),
            using=[
                _in * _seen**2 >= 0 * _seen**2,
                _alpha / r >= _out * _K / _R1,
                _alpha * _R1 >= _out * _K * r,
            ],
        )


@theorem
def if_P_passes_every_bound_one_leaves_with_speed_to_spare():
    """E = 0, no hit, and P >= N at some moment: one leaves at more than a fixed speed, for ever,
    and the two that it leaves are bound, and stay within a fixed distance of each other."""
    return (
        _push.what_holds_at_energy_0()
        and the_nearest_pair_is_very_near()
        and each_distance_is_very_near_or_far()
        and the_near_pair_stays_the_near_pair()
        and a_pair_within_half_the_size_is_the_nearest()
        and the_size_from_the_pair_and_the_third_along_one_axis()
        and the_two_weights_are_small()
        and the_third_is_far()
        and the_pair_takes_little_part_in_the_growth()
        and the_third_is_fast()
        and the_pull_on_the_third_is_at_most_twice_that_of_one_mass()
        and the_third_never_comes_back()
        and the_two_that_are_left_are_bound()
        and the_two_that_are_left_stay_within_a_fixed_distance()
    )
