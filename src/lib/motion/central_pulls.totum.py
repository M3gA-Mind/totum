"""Bodies that pull along a line: what stays, and how near a planet with spin can come.

One fact about numbers is stated here, to be taken with `.where` (its unknowns are `l2_spin`,
`r_far`, `s_fast`, `mu_pull` and `e_top`): `spin_and_energy_keep_a_distance` says that if spin
squared is at most r^2 times speed squared, and the energy s / 2 - mu / r is at most e, then
l2 <= 2 e r^2 + 2 mu r.

Three bodies in space, with any masses above 0, keep their total momentum and their total spin for
ever when each pair pulls along the line between the two, with any strength that may change. They
keep their total energy too under Newton's gravity, with G above 0. The proofs hold for every start
and every strength, and `lasts` shows them without any path. Momentum and spin need no distance, so
they hold even if two bodies meet. Energy is claimed only for as long as no two bodies meet, as the
pull of gravity is not defined where they do. Spin does not rule out that two bodies meet. It could
rule out only that all three meet at one point, and that is not shown here.

A planet that moves around a fixed centre, pulled by mu / d^2, with spin h and an energy that never
rises above E, stays further than f from the centre. That needs E >= 0, and f small enough that
2 E f^2 + 2 mu f < h^2, and the planet off the centre at every moment, and a centre that does not
move. A planet at the centre is not covered.
"""

from fractions import Fraction

# ---- A fact about numbers ----

# A body at distance r from a centre, with speed squared s, spin squared l2, pull mu, and
# energy at most e.
r_far, s_fast = unknown("r", above=0), unknown("s")
l2_spin, mu_pull, e_top = unknown("l2", above=0), unknown("mu", above=0), unknown("e")


@theorem
def spin_and_energy_keep_a_distance():
    """If l2 <= r^2 s and s / 2 - mu / r <= e, then l2 <= 2 e r^2 + 2 mu r: r is not near 0."""
    with given(l2_spin <= r_far**2 * s_fast, s_fast / 2 - mu_pull / r_far <= e_top):
        return show(l2_spin <= 2 * e_top * r_far**2 + 2 * mu_pull * r_far)


# ---- Three bodies ----

# Three bodies a, b, c: each has a mass above 0, a place, and a velocity. Each pair has a
# strength.
masses = [unknown(f"m{n}", above=0) for n in "abc"]
places = [vector(*(unknown(f"{c}{n}") for c in "xyz")) for n in "abc"]
speeds = [vector(*(unknown(f"{c}{n}") for c in "uvw")) for n in "abc"]
strengths = {(0, 1): unknown("kab"), (0, 2): unknown("kac"), (1, 2): unknown("kbc")}
# A 3-4-5 triangle, so each distance in the examples is a whole number.
_corners = [(0, 0, 0), (3, 0, 0), (0, 4, 0)]


def added(parts):
    """The sum of a list of formulas or vectors."""
    out = parts[0]
    for part in parts[1:]:
        out = out + part
    return out


def moving(pull):
    """How each place and velocity of three bodies changes, if `pull(i, j)` is the push of j on i.

    `pull` returns a vector, and the push is divided by the mass of body i. Nothing is asked of it:
    it may be along the line between the two bodies, or not. The theorems below use it only for
    pushes along the line, and the tests use it for others, to see that they are refused.
    """
    accelerations = [added([pull(i, j) for j in range(3) if j != i]) / masses[i] for i in range(3)]
    return [(places[i][c], speeds[i][c]) for i in range(3) for c in range(3)] + [
        (speeds[i][c], accelerations[i][c]) for i in range(3) for c in range(3)
    ]


def central_motion(strength):
    """How three bodies move if each pair pulls along its line, `strength(pair)` per distance.

    Body i is pulled towards body j by the vector between them times the strength of their pair
    `(min(i, j), max(i, j))`. The same strength pulls both ways, so the pulls are equal and
    opposite.
    """
    return moving(lambda i, j: (places[j] - places[i]) * strength((min(i, j), max(i, j))))


far2 = {p: norm_squared(places[p[0]] - places[p[1]]) for p in strengths}
total_momentum = added([speeds[i] * masses[i] for i in range(3)])
total_spin = added([cross(places[i], speeds[i]) * masses[i] for i in range(3)])
gravity_constant, energy_at_start = unknown("G", above=0), unknown("E")


def gravity(pair):
    """Newton's gravity as a strength per unit of distance: G m m' / d^3, where d is above 0."""
    return gravity_constant * masses[pair[0]] * masses[pair[1]] / (far2[pair] * sqrt(far2[pair]))


def gravity_energy():
    """Energy of motion plus the energy of the pull, where the latter is -G m m' / d."""
    moving_part = added([masses[i] * norm_squared(speeds[i]) / 2 for i in range(3)])
    held_part = added(
        [gravity_constant * masses[p[0]] * masses[p[1]] / sqrt(far2[p]) for p in strengths]
    )
    return moving_part - held_part


example_start = [masses[i] == 1 for i in range(3)] + [
    claim
    for i in range(3)
    for c in range(3)
    for claim in (places[i][c] == _corners[i][c], speeds[i][c] == 0)
]
example_no_pulls = [strengths[p] == 0 for p in strengths]
momentum_at_start = [unknown(f"P{c}") for c in "xyz"]
spin_at_start = [unknown(f"L{c}") for c in "xyz"]


def stays(formulas, values):
    """What `lasts` takes to show that each formula keeps the value that it starts with."""
    return [side for f, v in zip(formulas, values, strict=True) for side in (f >= v, f <= v)]


@theorem
def momentum_keeps_its_value_for_ever_for_any_central_pulls():
    """The total momentum of three bodies keeps its starting value, for any pulls between pairs.

    The three bodies have any masses above 0. Each pair pulls along the line between its two, with a
    strength that may be any number and may change. The strength is not assumed to be the same for
    different pairs, and the bodies may meet: nothing in the proof divides by a distance.
    """
    return lasts(
        central_motion(lambda pair: strengths[pair]),
        always=[],
        never_falls=stays(total_momentum, momentum_at_start),
        so=[total_momentum[c] == momentum_at_start[c] for c in range(3)],
        example=[*example_start, *(momentum_at_start[c] == 0 for c in range(3)), *example_no_pulls],
    )


@theorem
def spin_keeps_its_value_for_ever_for_any_central_pulls():
    """The total spin of three bodies keeps its starting value, for any pulls between pairs.

    Each pair pulls along the line between its two, with a strength that may be any number and may
    change. A pull that is not along the line gives the pair a turn, and spin then changes: that is
    refused in the tests. Nothing is said about two of the bodies meeting.
    """
    return lasts(
        central_motion(lambda pair: strengths[pair]),
        always=[],
        never_falls=stays(total_spin, spin_at_start),
        so=[total_spin[c] == spin_at_start[c] for c in range(3)],
        example=[*example_start, *(spin_at_start[c] == 0 for c in range(3)), *example_no_pulls],
    )


@theorem
def gravity_keeps_the_energy_for_ever_while_no_two_meet():
    """With Newton's gravity the total energy of three bodies keeps its value while no two meet.

    G and the masses are above 0. The pull between two bodies is not defined where they meet, so
    each squared distance is above 0 at every moment, and that is assumed, not shown. After two
    bodies meet, nothing is said.
    """
    with given(*(far2[p] > 0 for p in strengths)):
        rates = central_motion(gravity)
        energy = gravity_energy()
    return lasts(
        rates,
        always=[],
        never_falls=[energy >= energy_at_start, energy <= energy_at_start],
        throughout=[sqrt(far2[p]) > 0 for p in strengths],
        so=[energy == energy_at_start],
        example=[*example_start, gravity_constant == 60, energy_at_start == -47],
    )


# ---- A planet around a fixed centre ----

_x, _y, _u, _v = (unknown(n) for n in "xyuv")
_mu, _h, _floor = unknown("mu", above=0), unknown("h", above=0), unknown("f", above=0)
_e = unknown("E")
_planet_spin = _x * _v - _y * _u


def planet(x, y, u, v, mu):
    """A planet at (x, y) going at (u, v), pulled by mu / d^2: its distance, its rates, its energy.

    It is for a planet that is not at the centre, so call it where `x^2 + y^2 > 0` is given.
    """
    d2 = x**2 + y**2
    d = sqrt(d2)
    rates = [(x, u), (y, v), (u, -mu * x / (d * d2)), (v, -mu * y / (d * d2))]
    return d, rates, (u**2 + v**2) / 2 - mu / d


_planet_start = [_x == 1, _y == 0, _u == 0, _v == 1, _mu == 1, _h == 1, _e == 0]


@theorem
def a_planets_spin_stays_and_its_energy_never_rises_above_E():
    """Around a fixed centre, pulled by mu / d^2, spin keeps its value h and energy stays at most E.

    It is shown while the planet is off the centre at every moment. Energy is only kept from rising
    above E: it is not said to stay at one value.
    """
    with given(_x**2 + _y**2 > 0):
        d, motion, energy = planet(_x, _y, _u, _v, _mu)
    return lasts(
        motion,
        always=[],
        never_falls=[_planet_spin >= _h, _planet_spin <= _h, energy <= _e],
        throughout=[d > 0],
        so=[_planet_spin == _h, energy <= _e],
        example=_planet_start,
    )


@theorem
def spin_and_energy_mean_a_distance_at_one_moment():
    """At one moment: with spin h, energy at most E, and f small enough, the planet is beyond f.

    Small enough means that 2 E f^2 + 2 mu f < h^2, with E not below 0. The step from spin to
    distance is the lemma `spin_and_energy_keep_a_distance`.
    """
    with given(_x**2 + _y**2 > 0):
        d, _, energy = planet(_x, _y, _u, _v, _mu)
        with given(
            _planet_spin == _h, energy <= _e, _e >= 0, 2 * _e * _floor**2 + 2 * _mu * _floor < _h**2
        ):
            assert show(_h**2 <= d**2 * (_u**2 + _v**2), using=[(_x * _u + _y * _v) ** 2 >= 0])
            here = spin_and_energy_keep_a_distance.where(
                [(l2_spin, _h**2), (r_far, d), (s_fast, _u**2 + _v**2), (mu_pull, _mu), (e_top, _e)]
            )
            assert show(_h**2 <= 2 * _e * d**2 + 2 * _mu * d, using=[here])
            if d > _floor:
                return show(d > _floor)
            return show(
                d > _floor, using=[_e * (_floor - d) * (_floor + d) >= 0, _mu * (_floor - d) >= 0]
            )


@theorem
def a_planet_with_spin_never_comes_near_the_centre():
    """A planet with spin h and energy at most E stays further than f from a fixed centre.

    The conditions are all of these: the pull is mu / d^2 towards a centre that does not move; the
    planet is off the centre at every moment; E is not below 0; and 2 E f^2 + 2 mu f < h^2. At the
    start its spin is h and its energy is at most E.
    """
    with given(_x**2 + _y**2 > 0):
        d, motion, energy = planet(_x, _y, _u, _v, _mu)
    return joined(
        [
            a_planets_spin_stays_and_its_energy_never_rises_above_E,
            spin_and_energy_mean_a_distance_at_one_moment,
        ],
        motion,
        always=[d > _floor],
        start=[_planet_spin == _h, energy <= _e],
        throughout=[d > 0, _e >= 0, 2 * _e * _floor**2 + 2 * _mu * _floor < _h**2],
        example=[*_planet_start, _floor == Fraction(1, 10)],
    )
