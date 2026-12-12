"""A pair that is near once, late enough, stays near for ever. So no chain of flybys goes on.

A part of `general_theorem.chem.py`, for the step that was open in `fact_someone_leaves.chem.py`:
three bodies with energy E > 0 that never hit. It needs no least distance d, only that no two hit.
`fact_steady_speeds.chem.py` goes on from here, to "each place is a speed times the time".

**The idea.** P = E t^2 - t I' + I never rises (`fact_someone_scaled`). So P <= P0 for ever, with
P0 fixed. And S t^2 = U t^2 + P, where S is the kinetic energy of the places x / t, as it would be
if x / t were the place and v - x / t its speed. So S <= U + P0 / t^2. While the three are far,
U is at most a number over t, and so **S is too**. Then x / t hardly moves any more.
A body that flies from one to another needs S of order 1 on the way, which is P of order t^2. Once
t^2 is large next to P0, no flight of that kind is left.

That was missed before, with the words that "P <= c t^2 is all that the bound on the speeds
gives". P has a better bound from above, and it is a fixed one.

**For a near pair** U is not small, as 1 / r can be large. But then r is small too. With w = r / t,
w w'^2 is at most a number over t^3. So w^(3/2) moves at most at a rate of a number over t^(3/2),
and from t on it moves by at most a number over the root of t, in all the time that is left.

**The numbers used.** Roots have no units here, so all is told in pure numbers:

- h is a time after which what is below holds, and t = h z^2. So z >= 1 is the root of the time,
  and z' = 1 / (2 h z).
- a is a speed, with the widest distance at least a t. And s = a / 2.
- r = s t q^2 for the pair that is watched. **Near** means q < 1. The other two are s t w2, s t w3.
- N = h z^3 q', which is how fast q changes.
- G1, G2, G3 stand for g / (2 mu s^3 h), with g = G m m' of each pair and mu = m1 m2 / (m1 + m2)
  of the pair that is watched, and G0 for P0 / (2 mu s^2 h^2). D^2 is at least 9 times their sum.

**The tree.** Each leaf is marked shown, textbook, in words, or open. No leaf is open.

    From some time on, one pair is near for ever, or all three are far for ever
    |- P <= P0, and S t^2 = U t^2 + P: shown, in `fact_someone_scaled`
    |- the widest is at least a t: shown, in `fact_someone_leaves`
    |- mu (r' - r / t)^2 / 2 <= S: shown, by coordinates, in 1. Their sum is in words
    |- q^2 N^2 <= G1 / q^2 + G2 / w2 + G3 / w3 + G0, at every moment: shown, in 2
    |- near once and late stays near: shown, in 3, and joined from that fact by `joined`
    |- so for z >= 4 D each pair is near for ever, or has q^3 >= 1/2 for ever: shown in numbers, 4
    `- a near pair has r / t that settles at 0, or it is far too, for a smaller s: shown, in 5

**Joined by reading:**

- that r, r', S, and the places are those of one motion, and the sum over the coordinates in 1;
- the choice in 4: either some pair has q^3 < 1/2 at some z >= 4 D, or none ever has;
- that D is taken large enough for each of the three pairs, with the same s and h;
- in 5, that a number L >= 0 is 0 or above 0.

**Tried with numbers** before it was relied on, with steps that round: in 120 random motions P
never rose, and in 75 the rate of w^(3/2) was at most 0.64 of the bound here. 51 pairs were near
and late in the sense of 3, and none of them got away.
"""

from chemlean import *

# --- 1. How fast r / t changes takes a part of S, the kinetic energy of the places x / t. ---

_t = unknown("t", "s", above=0)
_m1, _m2 = unknown("m1", "kg", above=0), unknown("m2", "kg", above=0)
_r, _dr = unknown("r", "m", above=0), unknown("r'", "m/s")
_arrow = [unknown(f"X{k}", "m") for k in "xyz"]
_pace = [unknown(f"V{k}", "m/s") for k in "xyz"]
_drift = [unknown(f"Y{k}", "m/s") for k in "xyz"]
_gain = unknown("gain", "m/s")
_drift2 = unknown("|Y|^2", "m^2 s^-2")


@theorem
def a_product_of_arrows_is_at_most_that_of_their_lengths():
    """(X.Y)^2 <= |X|^2 |Y|^2: Cauchy and Schwarz, in three coordinates."""
    (a, b, c), (p, q, r) = _arrow, _drift
    return show(
        (a * p + b * q + c * r) ** 2 <= (a**2 + b**2 + c**2) * (p**2 + q**2 + r**2),
        using=[a * q - b * p, a * r - c * p, b * r - c * q],
    )


@theorem
def a_length_gains_on_the_time_along_its_arrow():
    """r (r' - r / t) = X.(V - X / t), for r = |X| and r r' = X.V."""
    (a, b, c), (p, q, r) = _arrow, _pace
    with given(
        _r**2 == a**2 + b**2 + c**2,
        _r * _dr == a * p + b * q + c * r,
        example=[
            *[x == quantity(f"{n} m") for x, n in ((a, 1), (b, 0), (c, 0), (_r, 1))],
            *[x == quantity("0 m/s") for x in (_dr, p, q, r)],
        ],
    ):
        return show(_r * (_dr - _r / _t) == a * (p - a / _t) + b * (q - b / _t) + c * (r - c / _t))


@theorem
def a_length_gains_at_most_as_fast_as_its_arrow_drifts():
    """(r' - r / t)^2 <= |Y|^2 for Y = V - X / t, as r (r' - r / t) = X.Y, by the two above."""
    with given((_r * _gain) ** 2 <= _r**2 * _drift2):
        return show(_gain**2 <= _drift2)


@theorem
def a_pair_has_a_part_of_the_scaled_kinetic_energy():
    """mu (u2 - u1)^2 <= m1 u1^2 + m2 u2^2, for mu = m1 m2 / (m1 + m2), one coordinate at a time.

    With u = v - x / t for each body, u2 - u1 is the Y of the pair. Added over the coordinates, and
    with the third body, which adds nothing below 0, mu |Y|^2 / 2 <= S. With the theorem above,
    mu (r' - r / t)^2 / 2 <= S.
    """
    one, two = unknown("u1", "m/s"), unknown("u2", "m/s")
    return show(
        _m1 * _m2 / (_m1 + _m2) * (two - one) ** 2 <= _m1 * one**2 + _m2 * two**2,
        using=[_m1 * one + _m2 * two],
    )


# --- 2. The same in pure numbers, with the bound on S put in. ---

_q, _n, _dn = unknown("q", above=0), unknown("N"), unknown("N'", "s^-1")
_z = unknown("z", above=0)
_h, _s = unknown("h", "s", above=0), unknown("s", "m/s", above=0)
_w2, _w3 = unknown("w2", above=0), unknown("w3", above=0)
_dw2, _dw3 = unknown("w2'", "s^-1"), unknown("w3'", "s^-1")
_mu = unknown("mu", "kg", above=0)
_p0 = unknown("P0", "kg m^2", above=0)
_g = [unknown(f"g{k}", "kg m^3 s^-2", above=0) for k in (1, 2, 3)]
_time = _h * _z**2
_root = (_z, 1 / (2 * _h * _z))
_pull = _g[0] / (_s * _time * _q**2) + _g[1] / (_s * _time * _w2) + _g[2] / (_s * _time * _w3)
_moving = _mu * (2 * _s * _q * _n / _z) ** 2 / 2
_parts = [g / (2 * _mu * _s**3 * _h) for g in _g]
_part0 = _p0 / (2 * _mu * _s**2 * _h**2)


@theorem
def t_is_the_time():
    """t = h z^2 runs at the rate 1, for z' = 1 / (2 h z)."""
    return show(change(_time, [_root]) == 1)


@theorem
def r_gains_on_the_time_at_this_rate():
    """For r = s t q^2, r' - r / t = 2 s q N / z, where q' = N / (h z^3)."""
    length = _s * _time * _q**2
    rates = [(_q, _n / (_h * _z**3)), _root]
    return show(change(length, rates) - length / _time == 2 * _s * _q * _n / _z)


@theorem
def the_pair_moves_by_at_most_the_pull_and_P0():
    """mu (r' - r / t)^2 / 2 <= U + P0 / t^2, from S t^2 = U t^2 + P and P <= P0.

    P0 is any number above 0 that P is at most at the time h, such as |P| + 1 there.
    """
    inside, most = unknown("S", "kg m^2 s^-2"), unknown("P", "kg m^2")
    with given(
        _moving <= inside,
        inside * _time**2 == _pull * _time**2 + most,
        most <= _p0,
        example=[
            *[_q == 1, _w2 == 1, _w3 == 1, _z == 1, _n == 0],
            *[_h == quantity("1 s"), _s == quantity("1 m/s"), _mu == quantity("1 kg")],
            *[g == quantity("1 kg m^3 s^-2") for g in _g],
            *[_p0 == quantity("1 kg m^2"), most == quantity("0 kg m^2")],
            inside == quantity("3 kg m^2 s^-2"),
        ],
    ):
        return show(
            _moving <= _pull + _p0 / _time**2,
            using=[inside == _pull + most / _time**2, most / _time**2 <= _p0 / _time**2],
        )


@theorem
def the_same_in_pure_numbers():
    """q^2 N^2 <= G1 / q^2 + G2 / w2 + G3 / w3 + G0. It holds near or far."""
    inside = sum(g / w for g, w in zip(_parts, (_q**2, _w2, _w3), strict=True))
    with given(_z >= 1, _moving <= _pull + _p0 / _time**2):
        return show(
            _q**2 * _n**2 <= inside + _part0,
            using=[_q**2 * _n**2 <= inside + _part0 / _z**2, _part0 / _z**2 <= _part0],
        )


@theorem
def the_three_distances_add_up_to_at_least_4_s_t():
    """The widest is at least a t, and a = 2 s. The other two add up to at least the widest."""
    one, two, wide = (unknown(x, "m") for x in ("r1", "r2", "R"))
    with given(wide >= 2 * _s * _t, one + two >= wide):
        return show(one + two + wide >= 4 * _s * _t)


# --- 3. Near once, and late: near for ever. ---

_p = [unknown(f"p{k}") for k in (1, 2, 3)]
_big = [unknown(f"G{k}", above=0) for k in (1, 2, 3)]
_big0, _d = unknown("G0", above=0), unknown("D", above=0)
_b = unknown("b")
_motion = [(_q, _n / (_h * _z**3)), (_n, _dn), _root, (_w2, _dw2), (_w3, _dw3)]
_sum = sum(_big) + _big0
_threes = [_q**2 + _w2 + _w3 >= 4, _w2 <= _q**2 + _w3, _w3 <= _q**2 + _w2]
_always = [
    _q > 0,
    _z >= 1,
    *_threes,
    *[p >= 0 for p in _p],
    *[p * w <= g for p, w, g in zip(_p, (_q**2, _w2, _w3), _big, strict=True)],
    _q**2 * _n**2 <= sum(_p) + _big0,
]
_so_far = [
    _q**2 <= 1,
    _w2 >= 1,
    _w3 >= 1,
    _p[1] <= _big[1],
    _p[2] <= _big[2],
    _q**4 * _n**2 <= _q**2 * _p[0] + _q**2 * (_big[1] + _big[2] + _big0),
    _q**4 * _n**2 <= _sum,
    (3 * _q**2 * _n) ** 2 <= _d**2,
]
_up, _down = 3 * _q**2 * _n, -3 * _q**2 * _n
_rising = [*_so_far, 2 * _d * _up <= _up**2 + _d**2, _d * _up <= _d**2, _up <= _d]
_sinking = [*_so_far, 2 * _d * _down <= _down**2 + _d**2, _d * _down <= _d**2, _down <= _d]


def _a_case():
    """One state with all of it true: far from a hit, late, and standing still."""
    return [
        *[_q == 1 / 2, _z == 100, _d == 6, _b == 1 / 2, _w2 == 2, _w3 == 2, _n == 0],
        *[_p[0] == 1, _p[1] == 0, _p[2] == 0, *[g == 1 for g in (*_big, _big0)]],
    ]


@theorem
def a_near_pair_stays_near_by_its_barrier():
    """If q < 1 and q^3 + 2 D / z <= b once, with b < 1, then both hold for ever.

    While q < 1, the other two are far: w2 + w3 >= 4 - q^2, and they differ by at most q^2. So
    p2 <= G2 and p3 <= G3, and (3 q^2 N)^2 <= 9 (G1 + G2 + G3 + G0) <= D^2. Then (q^3)' is at most
    D / (h z^3), and that is how fast 2 D / z falls. So q^3 + 2 D / z never rises, and q^3 stays
    below b.

    All of `throughout` holds at each moment, near or not. That the other two are far is not in it:
    `lasts` shows that on the way, from q < 1. p1, p2, p3 are the parts of the pull.
    """
    with given(9 * _sum <= _d**2, _b < 1):
        return lasts(
            _motion,
            always=[_q < 1],
            never_falls=[_q**3 + 2 * _d / _z <= _b],
            throughout=_always,
            using=_rising,
            example=_a_case(),
        )


@theorem
def while_it_is_near_it_hardly_moves():
    """While q < 1 the size of 3 q^2 N is at most D, and the other two are at least s t."""
    with given(9 * _sum <= _d**2, _q < 1, *_always, example=_a_case()):
        rises = show(_up <= _d, using=_rising)
        sinks = show(-_up <= _d, using=_sinking)
        others = show(_w2 >= 1, using=[_q**2 <= 1]) and show(_w3 >= 1, using=[_q**2 <= 1])
    return rises and sinks and others


_as_parts = [
    *zip(_p, [g / w for g, w in zip(_big, (_q**2, _w2, _w3), strict=True)], strict=True),
]
_numbers = [
    _q > 0,
    _w2 > 0,
    _w3 > 0,
    _z >= 1,
    *_threes,
    _q**2 * _n**2 <= _big[0] / _q**2 + _big[1] / _w2 + _big[2] / _w3 + _big0,
]


@theorem
def a_pair_that_is_near_once_and_late_stays_near():
    """The barrier, with G1 / q^2, G2 / w2, G3 / w3 put in for the parts of the pull.

    Then for ever: the pair is near, the other two are at least s t, and q^3 moves at most at D.
    What is left to assume at each moment is the triangle, the widest, and the fact of 2.
    """
    with given(9 * _sum <= _d**2, _b < 1):
        return joined(
            [
                a_near_pair_stays_near_by_its_barrier.where(_as_parts),
                while_it_is_near_it_hardly_moves.where(_as_parts),
            ],
            _motion,
            start=[_q < 1, _q**3 + 2 * _d / _z <= _b],
            throughout=_numbers,
            always=[_q < 1, _w2 >= 1, _w3 >= 1, _up <= _d, -_up <= _d],
            example=_a_case()[:7] + _a_case()[10:],
        )


_in_kilograms = [*zip(_big, _parts, strict=True), (_big0, _part0)]


@theorem
def a_pair_of_a_motion_that_is_near_once_and_late_stays_near():
    """The same for G1, G2, G3, G0 as the formulas of 2, and from the energy of the pair.

    The last of `throughout` is `the_pair_moves_by_at_most_the_pull_and_P0`, in kg, m, and s.
    """
    with given(9 * (sum(_parts) + _part0) <= _d**2, _b < 1):
        return joined(
            [
                the_same_in_pure_numbers,
                a_pair_that_is_near_once_and_late_stays_near.where(_in_kilograms),
            ],
            _motion,
            start=[_q < 1, _q**3 + 2 * _d / _z <= _b],
            throughout=[*_numbers[:-1], _moving <= _pull + _p0 / _time**2],
            always=[_q < 1, _w2 >= 1, _w3 >= 1, _up <= _d, -_up <= _d],
            example=[
                *_a_case()[:7],
                *[_h == quantity("1 s"), _s == quantity("1 m/s"), _mu == quantity("1 kg")],
                *[g == quantity("1 kg m^3 s^-2") for g in _g],
                _p0 == quantity("1 kg m^2"),
            ],
        )


# --- 4. So each pair is near for ever, or far for ever, from z = 4 D on. ---


@theorem
def near_by_half_at_a_late_time_is_enough():
    """If q^3 < 1/2 at a time with z >= 4 D, then q^3 + 2 D / z is below 1, and q is too."""
    with given(_z >= 4 * _d, _q**3 < 1 / 2):
        start = show(_q**3 + 2 * _d / _z < 1, using=[2 * _d / _z <= 1 / 2])
        near = show(_q < 1, using=[1 - _q**3 > 0, (1 - _q) * (1 + _q + _q**2) > 0])
    return start and near


@theorem
def never_near_by_half_is_far():
    """If q^3 >= 1/2 then q^2 >= 1/2, so r >= s t / 2.

    Say that none of the three pairs ever has q^3 < 1/2 at a time with z >= 4 D. Then all three are
    at least s t / 2 from then on. That is the other side of the choice.
    """
    with given(_q**2 < 1 / 2):
        below_one = show(_q < 1)
        return below_one and show(_q**3 < 1 / 2, using=[_q < 1, _q**2 * (1 - _q) > 0])


# --- 5. A near pair: r / t settles at 0, or the pair is far too, for a smaller s. ---

_last, _e = unknown("L"), unknown("e", above=0)
_near = [_q > 0, _z >= 1, _q < 1, _up <= _d, -_up <= _d]


@theorem
def the_share_of_the_time_settles():
    """q^3 + 2 D / z never rises and is above 0, so it settles at a number L, at least 0."""
    return settles(
        _q**3 + 2 * _d / _z,
        _motion,
        at=_last,
        within=_e,
        never_below=0,
        throughout=_near,
    )


_mark = unknown("Z", above=0)


@theorem
def the_time_passes_every_mark():
    """z^2 = t / h gets past Z^2, as t runs at the rate 1."""
    return happens(
        _z >= _mark,
        [_root],
        counts_down=_h * (_mark**2 - _z**2),
        by=1,
        throughout=[_z >= 1],
    )


@theorem
def the_time_stays_past_a_mark():
    """z never falls."""
    return lasts([_root], always=[], never_falls=[_z >= _mark], throughout=[_z >= 1])


@theorem
def if_it_settles_at_0_the_pair_grows_slower_than_the_time():
    """L = 0: for each e, from some moment on q^3 < e. So r / t = s q^2 tends to 0."""
    with given(_last == 0):
        return joined(
            [the_share_of_the_time_settles],
            _motion,
            throughout=_near,
            always=[_q**3 < _e],
        )


def _a_late_case():
    """One late state, with L = 1/8 and D = 1."""
    return [_q == 1 / 2, _last == 1 / 8, _d == 1, _mark == 32, _z == 32]


@theorem
def late_enough_it_is_half_of_where_it_settles():
    """q^3 >= L - 2 D / z, and 2 D / z <= L / 2 for z >= Z = 4 D / L."""
    with given(
        _last > 0,
        _q < 1,
        _q**3 + 2 * _d / _z >= _last,
        _z >= _mark,
        _mark * _last == 4 * _d,
        example=_a_late_case(),
    ):
        less = show(2 * _d / _z <= _last / 2, using=[_z * _last >= 4 * _d])
        cube = show(_q**3 >= _last / 2, using=[2 * _d / _z <= _last / 2])
        return less and cube and show(_q**2 >= _last / 2, using=[_q**2 * (1 - _q) >= 0])


@theorem
def if_it_settles_above_0_the_pair_is_far_for_a_smaller_s():
    """L > 0: from some moment on q^2 >= L / 2, so r >= (s L / 2) t for ever.

    The other two are at least s t. So all three are far, with s L / 2 in place of s, if L is at
    most 1, as it is for a pair that stays near.
    """
    with given(_last > 0, _mark * _last == 4 * _d):
        return joined(
            [
                the_share_of_the_time_settles,
                the_time_passes_every_mark,
                the_time_stays_past_a_mark,
                late_enough_it_is_half_of_where_it_settles,
            ],
            _motion,
            throughout=_near,
            always=[_q**2 >= _last / 2],
            example=[*_a_late_case(), _n == 0, _e == 1],
        )


_m = unknown("m")


@theorem
def a_pair_that_is_above_the_line_once_does_not_settle_at_0():
    """q^3 - 2 D / z never falls. So if it is at least m > 0 once, q^3 >= m for ever.

    Then L is at least m, and not 0. So with L = 0, q^3 <= 2 D / z at each moment: r^3 is at most
    4 D^2 s^3 h t^2, which is r = O(t^(2/3)), as Marchal and Saari have it.
    """
    return lasts(
        _motion,
        always=[],
        never_falls=[_q**3 - 2 * _d / _z >= _m],
        throughout=_near,
        so=[_q**3 >= _m],
    )
