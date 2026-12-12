"""Three bodies with energy 0: one number, P, never falls.

A part of `what_is_left_at_zero_energy` in `fact_what_is_left.chem.py`. The two files that build on
it are `fact_zero_all_part.chem.py` and `fact_zero_one_leaves.chem.py`.

The common centre is at rest at the place 0. M is the mass of all three. Four numbers say enough:

    rho, the size:   M rho^2 = m1 |x1|^2 + m2 |x2|^2 + m3 |x3|^2, the length that Jacobi used
    u:               how fast rho grows, so M rho u = m1 x1.v1 + m2 x2.v2 + m3 x3.v3
    W = U / M:       the pull, U = G m1 m2 / r12 + G m1 m3 / r13 + G m2 m3 / r23, for each mass
    P = rho u^2:     the number that never falls

The tree:

1. rho' = u and rho u' = W - u^2.
   1a. (M rho u)' = 2 T - U, for one axis: shown. The axes are added in words.
   1b. At E = 0, T = U, so it is U, and the two rates follow: shown.
2. u^2 <= 2 W. From (sum m x.v)^2 <= (sum m |x|^2) (sum m |v|^2), and T = U: shown.
3. So P' = u (2 W - u^2) >= 0 while u > 0, and P never falls: shown. u > 0 comes, and stays:
   `a_zero_energy_size_that_never_grows_is_pushed_by_at_least_c` in `fact_what_is_left`.
4. The size goes past every length: shown. As rho u^2 >= P0, it grows at least like t^(2/3).
5. What the size says of the three distances.
   5a. rho^2 = sum of k_ij r_ij^2, with k_ij = m_i m_j / M^2, for one axis: shown.
   5b. Two distances from one body add up to at least rho: shown.
   5c. So a pair within rho / 2 is the nearest pair, and W <= S / r: shown.
   5d. r'^2 r <= C for the nearest pair, with C = 2 S / k: shown.

**In words**, so checked by nobody but the reader: that the three axes add up, that r' is at most
the speed of the one body as seen from the other, and what each letter stands for. A test in floats
tried 2, 5b and 5d on 400,000 random states with E = 0, in space, with a close pair in half of them.
None failed. That is no proof, and it was not kept in the repository.

Where it is from: that I' / I^(1/4) never falls is an old idea, from Sundman's work on three bodies
that meet, and McGehee's on the same. Here it is shown from the start, and no source is leaned on.
The distance d of the least approach is not used in this file.
"""

from chemlean import *

_m1, _m2, _m3 = (unknown(n, "kg", above=0) for n in ("m1", "m2", "m3"))
_all = _m1 + _m2 + _m3

# --- The motion, as the other two files use it. ---

rho, u = unknown("rho", "m", above=0), unknown("u", "m/s")
W = unknown("W", "m^2 s^-2")
P = rho * u**2
size_moves = [(rho, u), (u, (W - u**2) / rho)]

P0 = unknown("P0", "m^3 s^-2", above=0)
rho0 = unknown("rho0", "m", above=0)

# --- 1. How the size changes. ---

_xs = [unknown(f"x{k}", "m") for k in (1, 2, 3)]
_vs = [unknown(f"v{k}", "m/s") for k in (1, 2, 3)]
_k12, _k13, _k23 = (unknown(n, "kg s^-2") for n in ("q12", "q13", "q23"))


@theorem
def the_change_of_m_x_v_along_one_axis():
    """(sum of m x v)' = sum of m v^2 - sum of q_ij (x_i - x_j)^2, with q_ij = G m_i m_j / r_ij^3.

    The pull on body 1 along this axis is q12 (x2 - x1) + q13 (x3 - x1), and so on. Add the three
    axes, in words: the first sum is 2 T. The squares add up to r_ij^2, and q_ij r_ij^2 =
    G m_i m_j / r_ij, so the second sum is U.
    """
    (x1, x2, x3), (v1, v2, v3) = _xs, _vs
    f1 = _k12 * (x2 - x1) + _k13 * (x3 - x1)
    f2 = _k12 * (x1 - x2) + _k23 * (x3 - x2)
    f3 = _k13 * (x1 - x3) + _k23 * (x2 - x3)
    rates = [(x1, v1), (x2, v2), (x3, v3), (v1, f1 / _m1), (v2, f2 / _m2), (v3, f3 / _m3)]
    moving = _m1 * x1 * v1 + _m2 * x2 * v2 + _m3 * x3 * v3
    squares = _k12 * (x1 - x2) ** 2 + _k13 * (x1 - x3) ** 2 + _k23 * (x2 - x3) ** 2
    return show(
        change(moving, rates) == _m1 * v1**2 + _m2 * v2**2 + _m3 * v3**2 - squares,
    )


_mass = unknown("M", "kg", above=0)
_T, _U = unknown("T", "kg m^2 s^-2"), unknown("U", "kg m^2 s^-2")


@theorem
def the_rates_of_the_size():
    """With rho' = u and rho u' = W - u^2: (M rho^2 / 2)' = M rho u, and (M rho u)' = M W = U.

    2 T - U is U, as T = U when the energy is 0. So those are the rates that rho and u have.
    """
    with given(_T - _U == 0 * _U, _mass * W == _U):
        return show(change(_mass * rho**2 / 2, size_moves) == _mass * rho * u) and show(
            change(_mass * rho * u, size_moves) == 2 * _T - _U
        )


# --- 2. The size cannot grow faster than the speeds allow. ---

_aa, _bb, _cc = unknown("A", "kg m^2"), unknown("B", "kg m^2/s"), unknown("C", "kg m^2 s^-2")
_cp = unknown("C", "kg m^2 s^-2", above=0)
_lam = unknown("l", "s")
_m, _x, _v = unknown("m", "kg"), unknown("x", "m"), unknown("v", "m/s")


@theorem
def sums_of_squares_have_no_negative_mix():
    """A - 2 l B + l^2 C >= 0 for each number l, with A = sum m x^2, B = sum m x v, C = sum m v^2.

    One step adds one body along one axis, so nine steps are all three bodies. Each adds
    m (x - l v)^2.
    """
    return repeats(
        [(_aa, _aa + _m * _x**2), (_bb, _bb + _m * _x * _v), (_cc, _cc + _m * _v**2)],
        start=[
            (_aa, quantity("0 kg m^2")),
            (_bb, quantity("0 kg m^2/s")),
            (_cc, quantity("0 kg m^2 s^-2")),
        ],
        keeps=[_aa - 2 * _lam * _bb + _lam**2 * _cc >= quantity("0 kg m^2")],
        new=[_m, _x, _v],
        each=[_m >= quantity("0 kg")],
    )


@theorem
def the_mix_gives_cauchy_and_schwarz():
    """Take l = B / C. Then B^2 <= A C."""
    best = _bb / _cp
    with given(_aa - 2 * best * _bb + best**2 * _cp >= 0):
        return show(
            _bb**2 <= _aa * _cp,
            using=[_cp * (_aa - 2 * best * _bb + best**2 * _cp) >= quantity("0 kg^2 m^4 s^-2")],
        )


@theorem
def the_size_grows_no_faster_than_the_pull_allows():
    """u^2 <= 2 W. Here A = M rho^2, B = M rho u, and C = 2 T = 2 U = 2 M W."""
    with given((_mass * rho * u) ** 2 <= (_mass * rho**2) * (2 * _mass * W)):
        return show(
            u**2 <= 2 * W,
            using=[(_mass * rho * u) ** 2 / (_mass * rho) ** 2 <= 2 * W],
        )


# --- 3 and 4. P never falls, and the size goes past every length. ---


@theorem
def P_never_falls():
    """P' = u (2 W - u^2) >= 0. So from a moment with u > 0 on, P >= P0 > 0, u > 0, rho >= rho0.

    P0 and rho0 are the numbers at that moment. `throughout` is
    `the_size_grows_no_faster_than_the_pull_allows`.
    """
    return lasts(
        size_moves,
        always=[u > 0],
        never_falls=[rho >= rho0, P >= P0],
        throughout=[u**2 <= 2 * W],
    )


_far, _least = unknown("B", "m", above=0), unknown("w", "m/s", above=0)


@theorem
def while_the_size_is_small_it_grows_fast():
    """While rho <= B: u >= w, for a w with w^2 B <= P0."""
    with given(u > 0, P >= P0, rho <= _far, _least**2 * _far <= P0):
        return show(u >= _least, using=[_least**2 <= u**2])


@theorem
def the_size_goes_past_every_length():
    """rho > B comes, for each B. It stays so too, as rho' = u > 0."""
    return happens(
        rho > _far,
        size_moves,
        counts_down=_far - rho,
        by=_least,
        throughout=[u > 0, P >= P0, _least**2 * _far <= P0],
        using=[_least**2 <= u**2, u >= _least],
    )


# --- 5. The size and the three distances. ---

_r12, _r13, _r23 = (unknown(n, "m", above=0) for n in ("r12", "r13", "r23"))
_s12, _s13, _s23 = (unknown(n, above=0) for n in ("k12", "k13", "k23"))


@theorem
def the_size_from_the_distances_along_one_axis():
    """M sum of m x^2 = sum of m_i m_j (x_i - x_j)^2, as the centre is at 0.

    Add the axes, in words, and divide by M^2: rho^2 = k12 r12^2 + k13 r13^2 + k23 r23^2. With
    speeds for places it says 2 T / M = k12 v12^2 + ..., where v12 is how fast the one moves as
    seen from the other.
    """
    x1, x2, _ = _xs
    x3 = -(_m1 * x1 + _m2 * x2) / _m3
    return show(
        _all * (_m1 * x1**2 + _m2 * x2**2 + _m3 * x3**2)
        == _m1 * _m2 * (x1 - x2) ** 2 + _m1 * _m3 * (x1 - x3) ** 2 + _m2 * _m3 * (x2 - x3) ** 2
    )


@theorem
def the_weights_add_up_to_less_than_1():
    """k12 + k13 + k23 = (m1 m2 + m1 m3 + m2 m3) / M^2 < 1."""
    return show((_m1 * _m2 + _m1 * _m3 + _m2 * _m3) / _all**2 < 1)


@theorem
def two_distances_from_one_body_add_up_to_the_size():
    """r12 + r13 >= rho: each distance is at most r12 + r13, the third by the triangle.

    So if r12 <= rho / 2, then r13 >= rho / 2 >= r12. By names it holds for r12 + r23 too.
    """
    both = _r12 + _r13
    with given(
        rho**2 == _s12 * _r12**2 + _s13 * _r13**2 + _s23 * _r23**2,
        _s12 + _s13 + _s23 <= 1,
        _r23 <= both,
        example=[
            *[x == quantity("1 m") for x in (rho, _r12, _r13, _r23)],
            *[k == quantity("1") / 3 for k in (_s12, _s13, _s23)],
        ],
    ):
        return show(
            both >= rho,
            using=[
                _r12**2 <= both**2,
                _r13**2 <= both**2,
                _r23**2 <= both**2,
                _s12 * _r12**2 <= _s12 * both**2,
                _s13 * _r13**2 <= _s13 * both**2,
                _s23 * _r23**2 <= _s23 * both**2,
                (_s12 + _s13 + _s23) * both**2 <= both**2,
                rho**2 <= both**2,
            ],
        )


_a12, _a13, _a23 = (unknown(n, "m^3 s^-2", above=0) for n in ("g12", "g13", "g23"))


@theorem
def the_pull_of_the_nearest_pair():
    """With g_ij = G m_i m_j / M and S = g12 + g13 + g23, and r12 the least: g12 <= W r12 <= S."""
    pull = _a12 / _r12 + _a13 / _r13 + _a23 / _r23  # W
    with given(_r13 >= _r12, _r23 >= _r12):
        low = show(pull * _r12 >= _a12)
        high = show(
            pull * _r12 <= _a12 + _a13 + _a23,
            using=[_a13 * _r12 / _r13 <= _a13, _a23 * _r12 / _r23 <= _a23],
        )
        return low and high


r, pair_speed = unknown("r", "m", above=0), unknown("r'", "m/s")
S, C = unknown("S", "m^3 s^-2", above=0), unknown("C", "m^3 s^-2", above=0)
_seen = unknown("v12", "m/s")


@theorem
def the_nearest_pair_moves_no_faster_than_its_pull():
    """r'^2 r <= C, with C = 2 S / k12.

    2 T / M = 2 W is the sum of k_ij v_ij^2, by `the_size_from_the_distances_along_one_axis`, so
    k12 v12^2 <= 2 W. And r' is the part of v12 along the line between the two, in words.
    """
    with given(pair_speed**2 <= _seen**2, _s12 * _seen**2 <= 2 * W, W * r <= S, C * _s12 == 2 * S):
        return show(
            pair_speed**2 * r <= C,
            using=[
                _s12 * pair_speed**2 <= 2 * W,
                _s12 * pair_speed**2 * r <= 2 * W * r,
                _s12 * (pair_speed**2 * r) <= _s12 * C,
            ],
        )


@theorem
def what_holds_at_energy_0():
    """All of this file: P never falls, the size passes every length, and what it says of a pair."""
    return (
        the_change_of_m_x_v_along_one_axis()
        and the_rates_of_the_size()
        and sums_of_squares_have_no_negative_mix()
        and the_mix_gives_cauchy_and_schwarz()
        and the_size_grows_no_faster_than_the_pull_allows()
        and P_never_falls()
        and while_the_size_is_small_it_grows_fast()
        and the_size_goes_past_every_length()
        and the_size_from_the_distances_along_one_axis()
        and the_weights_add_up_to_less_than_1()
        and two_distances_from_one_body_add_up_to_the_size()
        and the_pull_of_the_nearest_pair()
        and the_nearest_pair_moves_no_faster_than_its_pull()
    )
