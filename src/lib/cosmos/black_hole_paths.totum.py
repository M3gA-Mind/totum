"""How light and bodies move close to a black hole, followed step by step.

Far from a black hole things move as Newton said. Close to it light can go round in circles, no
orbit holds, and at last every way leads in. Here a thing is sent on its way and followed, and the
size of the shadow, the last orbit, and the time to fall come out.

G = c = 1 here, and the mass of the hole is 1. So a distance of 1 is G M / c^2, which is 1.48 km
for the Sun, and a time of 1 is G M / c^3. `turn` is the turn of the hole, from 0 to 1. Everything
stays over the equator. A path against the turn has a negative `turning` or a `way` of -1.

Paths are followed in steps, and what the steps leave out is not in their bounds. Compared with four
times as many, the angle by which light bends is good to a part in a million, down to an aim of 5.25
at a still hole.
"""

_calculus = use("calculus")
_constants = use("constants")
_counting = use("counting")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_einstein = use("einstein_equations")
_expansion = use("expansion")
_geodesics = use("geodesics")
_holes = use("rotating_black_holes")
_orbits = use("orbits")
_simulation = use("simulation")

# A thousandth of an arcsecond, for shadows seen in the sky.
_mas = _curved.arcsecond / 1000
_STEPS = 32
"""How many steps it takes to go once round by one radian, far out."""

# Where the measured shadow, and the mass of our galaxy's hole, come from.
_EHT = "Event Horizon Telescope, ApJL 930, L12 (2022)"
_GRAVITY = "GRAVITY Collaboration, A&A 647, A59 (2021)"


def _rules(energy, turning, weight, turn):
    """What steers a thing: how fast its nearness speeds up, and how fast its angle changes.

    `weight` is 1 for a body, whose energy and turning are then per mass, and 0 for light.
    """
    # The turning beyond what the hole's own turn gives: L - a E.
    sideways = turning - turn * energy
    by_near = -2 * energy * turn * sideways - turn**2 * weight - sideways**2

    def speeding(near):
        """How fast the nearness speeds up, at this nearness."""
        return weight + by_near * near + 3 * sideways**2 * near**2

    def rounding(near):
        """How fast the angle changes, at this nearness."""
        if not turn:
            return turning
        left = 1 - 2 * near + turn**2 * near**2
        return sideways + turn * (energy - turn * sideways * near**2) / left

    return speeding, rounding


def _steps(rule, state, turning, energy, weight, turn, steps=_STEPS):
    """Equal steps along a path, without end, from this state."""
    size = sqrt((turning - turn * energy) ** 2 + weight)

    # Steps are shorter for things that go round faster.
    step = _simulation.middle(1 / (size * steps)).value
    state = tuple(_simulation.middle(x) for x in state)
    while True:
        yield state
        state = _simulation.follow(rule, state, step, 1)[-1]


def approach(near, pace, energy, turning, weight, turn=0, steps=_STEPS):
    """How near a thing gets to a black hole, step by step, for as long as it is asked for.

    A state is `(near, pace)`. `near` is 1 / distance, so 0 is endlessly far away, and `pace` is
    how fast it grows. Steps get shorter close to the hole. Nothing special happens at the edge.
    """
    _counting.no_truth_values(steps=steps)
    speeding, _ = _rules(energy, turning, weight, turn)

    def rule(state):
        """Nearness changes by its pace, and the pace by `speeding`."""
        return state[1], speeding(state[0])

    return _steps(rule, (near, pace), turning, energy, weight, turn, steps)


def follow(near, pace, energy, turning, weight, turn=0):
    """The same, with how far round it has gone and the time on a watch that it carries.

    A state is `(near, pace, angle, clock)`. The angle is the one seen from far away. For a hole
    that turns, it winds up without end at the edge, so stop before that.
    """
    speeding, rounding = _rules(energy, turning, weight, turn)

    def rule(state):
        """How nearness, pace, angle, and watch change in one step."""
        now, speed, _, _ = state

        # A body's watch runs at 1 / nearness^2 per step. Light has none.
        return speed, speeding(now), rounding(now), 1 / now**2 if weight else exact(0)

    return _steps(rule, (near, pace, exact(0), exact(0)), turning, energy, weight, turn)


def edge(turn):
    """How far out the edge of the hole is, from which nothing returns."""
    return _holes.horizon(1, turn)


def light_path(aim, turn=0):
    """Send light in from far away and follow it, until it has left again or gets to the edge.

    `aim` is how far it would pass from the middle if it went straight.
    """
    if aim == 0:
        raise ChemError("light that is sent at the middle has no angle to follow")

    # Stop at the edge, or once the light is endlessly far away again.
    stop, path = _simulation.middle(1 / edge(turn)), []

    # Light starts endlessly far away, moving in, with energy 1 and turning
    # `aim`.
    for state in follow(exact(0), exact(1), exact(1), aim, 0, turn):
        if state[0] > stop:
            return path
        path.append(state)
        if state[0] < 0:
            return path


def is_caught(aim, turn=0):
    """Whether light with this aim falls in."""
    stop = _simulation.middle(1 / edge(turn))
    for near, _ in approach(exact(0), exact(1), exact(1), aim, 0, turn):
        if near < 0 or near > stop:
            return near > 0


def bend(aim, turn=0):
    """The angle by which light is turned when it passes, in radians."""
    # The last two steps: before it left, and after.
    *_, (near, _, before, _), (beyond, _, after, _) = light_path(aim, turn)
    if beyond > 0:
        raise ChemError("this light falls in, so it has no way out")

    # It left during the last step. In a straight line it would have gone round by pi.
    return abs(before + (after - before) * near / (near - beyond)) - pi


def _between(inside, outside, falls, rounds=16):
    """Close in on the border between what falls in and what does not."""
    for _ in range(rounds):
        middle = (inside + outside) / 2
        inside, outside = (middle, outside) if falls(middle) else (inside, middle)
    return (inside + outside) / 2


def _fire_light_at_it(turn, way):
    """Fire light past the hole, closer and closer, until one ray falls in."""
    return _between(exact(1), exact(8), lambda aim: is_caught(way * aim, turn))


def _one_way_or_the_other(turn, way):
    """The turn is from 0 up to, but not including, 1, and the way is 1 or -1."""
    return 0 <= turn < 1 and way in (1, -1)


@reduction(
    of=_fire_light_at_it,
    when=_one_way_or_the_other,
    tried=[(exact(0), 1), (exact("3/5"), -1), (exact("9/10"), 1)],
    within=exact("0.0001"),
)
def shadow_edge(turn, way):
    """Light that passes closer than this is caught. For a still hole it is the root of 27.

    `way` is 1 for light that goes round with the hole, which may come closer, and -1 against it.
    """
    _counting.no_truth_values(way=way)
    third = _calculus.arccosine(-way * turn) / 3
    return 6 * cos(third) - way * turn


def _where_light_circles(turn):
    """How far out light goes round in a circle, which is 3 for a still hole."""
    return 2 * (1 + cos(2 * _calculus.arccosine(-turn) / 3)) if turn else exact(3)


def circle(distance, turn=0):
    """The energy and turning, per mass, of a body on a circle.

    With a negative turn, it goes round against the hole.
    """
    if not -1 < turn < 1:
        raise ChemError(f"the turn of a black hole is between -1 and 1, and not {turn}")
    if not distance > _where_light_circles(turn):
        raise ChemError(f"no body can circle there, at {distance}: light does so or falls in")
    root = sqrt(distance)
    below = sqrt(1 - 3 / distance + 2 * turn / root**3)
    turning = root * (1 - 2 * turn / root**3 + turn**2 / distance**2) / below
    return _holes.orbit_energy(distance, turn), turning


def holds(distance, turn=0):
    """Put a body on a circle, nudge it inwards, and see whether it comes back or falls in."""
    near = 1 / distance

    # Nudged inwards at a thousandth of its nearness. It holds if its pace turns
    # back, and falls if it gets 30% nearer.
    for now, pace in approach(near, near / 1000, *circle(distance, turn), 1, turn, 10):
        if pace < 0:
            return True
        if now > near * exact("1.3"):
            return False


def _nudge_circles(turn, way):
    """Put bodies on circles, nudge each inwards, and find the smallest circle that holds."""
    # No body can circle where light does, so the search starts just outside of that.
    start = _simulation.middle(_where_light_circles(way * turn) * exact("1.05"))
    return _between(start, exact(10), lambda distance: not holds(distance, way * turn), rounds=9)


def _cube_root(x):
    """The cube root of a number."""
    return exp(log(x) / 3)


@reduction(
    of=_nudge_circles,
    when=_one_way_or_the_other,
    tried=[(exact(0), 1), (exact("3/5"), 1), (exact("3/5"), -1)],
    within=exact("0.005"),
)
def last_orbit(turn, way):
    """Closer than this no circle holds, and a body spirals in. For a still hole it is 6.

    The formula is from Bardeen, Press, and Teukolsky (1972).
    """
    _counting.no_truth_values(way=way)
    one = 1 + _cube_root(1 - turn**2) * (_cube_root(1 + turn) + _cube_root(1 - turn))
    two = sqrt(3 * turn**2 + one**2)
    inner = (3 - one) * (3 + one + 2 * two)

    # Without a turn this is exactly zero, and its bound could reach below.
    return 3 + two - way * (sqrt(inner) if turn else 0)


def _drop_it(start, end):
    """Let go of a body and follow it inwards, reading the watch that it carries."""
    near, stop = 1 / exact(start), 1 / exact(end)

    # Let go at rest at `start`, where its energy is sqrt(1 - 2 / start).
    path = follow(near, exact(0), sqrt(1 - 2 * near), exact(0), 1)
    before = next(path)
    for state in path:
        if state[0] > stop:
            # The end lies between two steps: read the watch on a straight line.
            share = (stop - before[0]) / (state[0] - before[0])
            return before[3] + share * (state[3] - before[3])
        before = state


def time_to_fall(start, end):
    """By its own watch a body falls from rest in the time that Newton would give.

    Einstein changes what the watches of others show, and not this. It starts outside the edge and
    ends before the middle.
    """
    if not (start > 2 and 0 < end < start):
        raise ChemError("the fall must start outside the edge, at 2, and end further in")

    # Newton's fall: r = start (1 + cos a) / 2, and the time follows from a.
    angle = _calculus.arccosine(2 * exact(end) / start - 1)
    return sqrt(exact(start) ** 3 / 8) * (angle + sin(angle))


def shadow_across(pull, distance):
    """How wide the shadow of a still black hole looks from far away, in radians."""
    # The edge of the shadow is sqrt(27) G M / c^2 from the middle.
    return 2 * shadow_edge(0, 1) * pull / (_c**2 * distance)


def stretch_at_edge(pull):
    """How much harder the near end of a falling body is pulled than the far end, per length."""
    # The tide is 2 G M / r^3, at the edge, where r = 2 G M / c^2.
    return 2 * pull / _curved.schwarzschild_radius(pull) ** 3


@theorem
def the_steps_obey_einstein():
    """The rule that moves a thing here is the one that the curvature gives, exactly.

    Tried for light and for a body, around a still hole and two that turn, at three distances.
    """

    def holds_at(distance, turn, energy, turning, weight):
        """Whether the steps agree with the curvature here, for one thing."""
        near = 1 / exact(distance)
        speeding, rounding = _rules(energy, turning, weight, turn)

        # The metric and how paths curve in it, from `einstein_equations`.
        bent = _einstein.Curvature(_einstein.kerr(1, turn), (0, distance, 0, 0))
        table, paths = bent.metric, bent.paths

        # How fast the angle changes per step, by the rules here.
        around = rounding(near) * near**2

        # Energy is kept, which gives the clock far away. The length of a step gives the rest.
        time = (-energy - table[0][3] * around) / table[0][0]
        flat = table[0][0] * time**2 + 2 * table[0][3] * time * around + table[3][3] * around**2
        outward = (-weight - flat) / table[1][1]

        # The pull outwards that the curvature gives a path with these speeds.
        pull = (
            paths[1][0][0] * time**2
            + 2 * paths[1][0][3] * time * around
            + paths[1][3][3] * around**2
            + paths[1][1][1] * outward
        )

        # The rules here must give that pull, and the same turning.
        return -speeding(near) * near**2 + pull == 0 and (
            table[0][3] * time + table[3][3] * around == turning
        )

    # Distance, turn, energy, turning, and weight: two rays of light and a body.
    cases = [(7, "0", "1", "9", 0), (7, "3/5", "1", "-9", 0), (5, "3/5", "11/10", "3", 1)]
    return all(holds_at(r, exact(a), exact(e), exact(j), weight) for r, a, e, j, weight in cases)


@theorem
def a_sampled_schwarzschild_orbit_keeps_its_constants():
    """At r = 4 around a unit mass, the first eight steps preserve E = 1, L = 4 and norm = -1.

    This equatorial timelike circle has zero radial pace and acceleration. In proper time its
    angle advances uniformly, so the angle gained divided by the watch's elapsed time gives
    its angular velocity. The stepper carries no distant time, so use the zero radial
    acceleration of the circle in the metric to recover its future-directed time velocity.
    The sampled angular velocity and recovered time velocity give the energy, angular momentum,
    and mass shell exactly. The Runge-Kutta steps are exact here because the rates are constant.
    """
    near, energy, turning = exact("1/4"), exact(1), exact(4)
    metric = _einstein.kerr(1, 0)
    path = follow(near, exact(0), energy, turning, 1)
    # On a circle, Γ^r_tt (dt/dτ)^2 + Γ^r_φφ (dφ/dτ)^2 = 0.
    bent = _einstein.Curvature(metric, (0, 1 / near, 0, 0))
    radial = bent.paths[1]
    time_per_angle = sqrt(-radial[3][3] / radial[0][0])
    _, _, last_angle, last_watch = next(path)
    for _ in range(8):
        position, pace, angle, watch = next(path)
        elapsed = watch - last_watch
        if position != near or pace != 0 or elapsed <= 0:
            return False

        angular_speed = (angle - last_angle) / elapsed
        point = (0, 1 / position, 0, angle)
        p_t = bent.metric[0][0] * time_per_angle * angular_speed
        p_phi = bent.metric[3][3] * angular_speed
        shell = _geodesics.mass_shell(metric, point, (p_t, 0, 0, p_phi))
        if -p_t != energy or p_phi != turning or shell != -1:
            return False
        last_angle, last_watch = angle, watch
    return True


@theorem
def light_bends_as_the_exact_path_of_curved_spacetime_says():
    """That program adds up the whole path at once. Light that comes as close as 8 turns by 38."""
    metre = quantity("1 m")

    # A hole for which G M / c^2 is one metre, and light that comes closest at 8
    # from it.
    whole = _curved.bend_from_path(_c**2 * metre, 8 * metre)
    stepped = bend(8 / sqrt(1 - exact("1/4")))
    return abs(stepped / whole - 1) < exact("1e-5") and 38 < stepped * 180 / pi < 39


@theorem
def far_out_the_weak_formula_is_enough():
    """At 2000 it is off by 0.15%, and at 10 by half."""
    metre = quantity("1 m")

    def ratio(aim):
        """The bend found by steps, over that of the weak formula."""
        return bend(exact(aim)) / _curved.bend_of_light(_c**2 * metre, aim * metre)

    return abs(ratio(2000) - 1) < exact("0.002") and ratio(10) > exact("1.4")


@theorem
def light_can_come_back_the_way_it_came():
    """Near the shadow it turns by more than half a circle. A black hole shows you yourself."""
    return bend(exact("5.3")) > pi and bend(exact(6)) < pi


@theorem
def light_that_goes_with_the_hole_may_come_closer():
    """Light that goes round with a turning hole may pass closer to it.

    Light against it is caught further out. A still hole catches all within the
    root of 27.
    """
    with_it, still, against = (
        shadow_edge(exact("9/10"), 1),
        shadow_edge(0, 1),
        (shadow_edge(exact("9/10"), -1)),
    )
    return with_it < 3 < still < against and agrees(still**2, 27)


@theorem
def the_last_orbit_is_the_one_of_least_energy():
    """`rotating_black_holes` finds it from the slope of the energy, the other way round."""
    # Turns whose last orbits are at 2 and at 4.
    turns = [_holes.turn_with_last_orbit(exact(x)) for x in ("2", "4")]
    return all(
        abs(last_orbit(turn, 1) - x) < exact("1e-9") for turn, x in zip(turns, (2, 4), strict=True)
    ) and agrees(last_orbit(exact(0), 1), 6)


@theorem
def a_circle_stays_a_circle():
    """The energy and turning of a circle leave nothing that moves a body in or out."""
    return all(
        agrees(_rules(*circle(exact(r), turn), 1, turn)[0](1 / exact(r)), 0)
        for r, turn in ((8, exact(0)), (5, exact("3/5")), (9, exact("-3/5")))
    )


@theorem
def a_body_that_is_followed_falls_for_that_long():
    """Past the edge too. The steps know the curvature, and the formula is the one of Newton."""
    cases = ((10, 2), (10, 1), (6, exact("1/4")), (40, 2))
    return all(abs(_drop_it(*x) / time_to_fall(*x) - 1) < exact("0.001") for x in cases)


@theorem
def nothing_happens_at_the_edge():
    """A body that falls passes it at 2 and goes on. The middle is a short time away."""
    # From 10 to the edge, and from 10 to near the middle.
    edge_at, inside = time_to_fall(10, 2), time_to_fall(10, exact("1/1000"))
    return edge_at < inside < edge_at + exact("1.4") * 2


@theorem
def every_way_leads_in():
    """Once past the edge, nearness can only grow, even for light that tries to go round."""
    # Light aimed at 5 is inside the shadow, which is at about 5.2.
    caught = [state[0] for state in light_path(exact(5))]
    return is_caught(exact(5)) and caught == sorted(caught)


@theorem
def you_would_last_longer_in_a_larger_hole():
    """At the edge of a hole of one sun, your feet are pulled two billion g more than your head.

    At that of M87, with 6.5 billion suns, you would feel nothing.
    """
    # A body 2 m tall, with the stretch in units of g.
    tall, g = quantity("2 m"), _constants.standard_gravity
    small = stretch_at_edge(_orbits.sun.pull) * tall / g
    large = stretch_at_edge(exact("6.5e9") * _orbits.sun.pull) * tall / g
    return small > 2 * 10**9 and large < exact("1e-9")


@theorem
def the_stretch_is_the_curvature():
    """It is the same as for Newton, and comes out of the curvature without any force."""
    bent = _einstein.Curvature(_einstein.kerr(1, 0), (0, 4, 0, 0))

    # The curvature along time and distance, made into a tide per length.
    stretch = bent.riemann[0][1][0][1] / (bent.metric[0][0] * bent.metric[1][1])
    return stretch == exact(2) / 4**3


@theorem
def the_hole_in_our_galaxy_casts_the_shadow_that_was_seen():
    """4.297 million suns at 8275 parsecs: 53 millionths of an arcsecond. Seen: 48.7 +- 7.

    The mass and the distance come from stars that circle it, and not from the picture.
    """
    pull = measured("4.297(13)", _GRAVITY) * 10**6 * _orbits.sun.pull
    distance = measured("8274.9(93)", _GRAVITY) * _expansion.parsec

    # In millionths of an arcsecond.
    across = shadow_across(pull, distance) / _mas * 1000
    return abs(across - 53) < 1 and agrees(across, measured("48.7(70)", _EHT), within=22)


@theorem
def a_hole_that_turns_at_full_speed_is_not_covered():
    """A hole that turns at full speed is refused by the shadow's formula.

    The last orbit also refuses a way that is neither 1 nor -1.
    """
    return not (shadow_edge.applies(exact(1), 1) or last_orbit.applies(exact("1/2"), 0))
