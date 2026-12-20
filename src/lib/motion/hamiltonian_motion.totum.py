"""Motion in phase space: many starts at once cover a patch whose size never changes.

A point in phase space is a place and a momentum, and says all there is to know about a system that
moves. Hamilton's equations move each point by the slopes of one formula, the energy. Take a patch
of starts and let each of them move. The patch is stretched and bent, but its area stays what it was
(Liouville). With rubbing it shrinks.

Here a patch is small. Two small shifts from one point are two of its edges, and they change at the
second slopes of the energy. Those slopes are unknowns here, and may be other numbers at every
moment. So what is shown holds for every energy with smooth second slopes, along every path.

A large patch is many small ones side by side, and each keeps its area, so the whole does too. That
last step is the usual argument in words. No proof here holds it, and it is compared with a loop of
pendulums that are followed step by step.
"""

_action = use("least_action")
_follow = use("simulation").follow


def hamilton(energy, places, momenta):
    """Hamilton's equations: how fast each place and momentum changes, for an energy.

    `energy` is a formula of the unknowns in `places` and `momenta`. A place changes at the slope of
    the energy in its momentum, and a momentum at minus the slope in its place. The answer is a list
    of pairs, as `change` and `lasts` take it.
    """
    return [(q, change(energy, [(p, 1)])) for q, p in zip(places, momenta, strict=True)] + [
        (p, -change(energy, [(q, 1)])) for q, p in zip(places, momenta, strict=True)
    ]


def shifted(motion, shift):
    """How fast a small shift from a moving point changes.

    `motion` is what `hamilton` gives, and `shift` holds one unknown for each place and then for
    each momentum. The shift changes by how much the rates differ from one end of it to the other,
    which is their slope along the shift.
    """
    along = [(x, by) for (x, _), by in zip(motion, shift, strict=True)]
    return [(by, change(rate, along)) for (_, rate), by in zip(motion, shift, strict=True)]


def area(one, other):
    """The area between two small shifts, added up over the directions.

    Each shift holds its part along each place, and then along each momentum. In one direction this
    is the area of the patch with these two edges, and it has a sign: it turns around if the two
    edges swap. Its unit is that of momentum times distance, as for Planck's constant.
    """
    n = len(one) // 2
    return sum(one[i] * other[i + n] - one[i + n] * other[i] for i in range(n))


def volume(edges):
    """The volume between as many small shifts as phase space has directions: a determinant."""
    if len(edges) == 1:
        return edges[0][0]
    return sum(
        (-1) ** j * edges[0][j] * volume([[*row[:j], *row[j + 1 :]] for row in edges[1:]])
        for j in range(len(edges))
    )


def _edges(count, directions):
    """Small shifts of which nothing is known, each with a part along every place and momentum."""
    return [[unknown(f"e{k}{i}") for i in range(2 * directions)] for k in range(count)]


def _under_any_energy(edges, rubbing=0):
    """How fast small shifts change under an energy of which nothing is known but that it is smooth.

    Its second slopes are unknowns. The slope first in one direction and then in another is that the
    other way round, so the table of them is the same when it is turned over. Nothing else is asked
    of them. `rubbing` takes away that share of every momentum each second.
    """
    size = len(edges[0])
    n = size // 2
    slopes = {(i, j): unknown(f"s{i}{j}") for i in range(size) for j in range(i, size)}

    def slope(i, shift):
        """How much the slope of the energy in direction i changes along a shift."""
        return sum(slopes[min(i, j), max(i, j)] * shift[j] for j in range(size))

    return [
        (edge[i], slope(i + n, edge) if i < n else -slope(i - n, edge) - rubbing * edge[i])
        for edge in edges
        for i in range(size)
    ]


def _neither_way(formula, start):
    """What `lasts` takes to show that a formula stays at `start`: it never falls or rises."""
    return [formula >= start, start >= formula]


def _nothing_rubs(before, after, rubbing):
    """Nothing rubs: the share of its momentum that a body loses each second is zero."""
    return rubbing == 0 * rubbing


@law(
    when=_nothing_rubs,
    source=(
        "Tong, Classical Dynamics (Cambridge Part II lecture notes, 2004-2005), section 4.2, "
        "Liouville's theorem, equations (4.42)-(4.44): the volume of a region of phase space is "
        "kept, whether or not the energy is conserved"
    ),
)
def patches_keep_their_area(before, after, rubbing):
    """A patch of phase space has the same area at every time, however it is bent (Liouville).

    With several directions, it is the sum of the areas over the directions that stays, and the
    volume. It holds for every smooth energy, also one that changes with time. The theorems below
    show it for small patches: the sum of the areas in up to three directions, and the volume in
    two.
    """
    return agrees(after, before)


# Four systems, each by its energy alone. The numbers are plain, as in `least_action`.
def spring(q, p):
    """A mass of 2 on a spring of stiffness 5."""
    return p**2 / 4 + 5 * q**2 / 2


def pendulum(q, p):
    """A pendulum at the angle q, with its mass, its length, and gravity all 1."""
    return p**2 / 2 - cos(q)


def planet(x, y, u, v):
    """A planet of mass 1 around a mass at the centre, with G M = 1."""
    return (u**2 + v**2) / 2 - 1 / sqrt(x**2 + y**2)


def double_pendulum(angle, bend, whole, outer):
    """Two equal pendulums, one hung from the other, with masses, lengths, and gravity all 1.

    `angle` is that of the first, and `bend` how much further the second one leans. Their momenta
    are `whole`, for turning both as one, and `outer`, for turning the second alone. Wide swings of
    it are chaotic, as `chaos` shows.
    """
    tilt, inner = cos(bend), whole - outer
    moving = (inner**2 + 2 * outer**2 - 2 * inner * outer * tilt) / (2 * (2 - tilt**2))
    return moving - 2 * cos(angle) - cos(angle + bend)


def _loop(rubbing, time):
    """Follow 32 pendulums whose starts lie on a loop in phase space, step by step, and compare the
    area inside the loop at the end with that at the start.

    Each is followed by its own equation of motion, in 40 steps. The area is that of the polygon
    with the pendulums at its corners. Nothing here knows of Liouville's theorem.
    """

    def rule(state):
        """The speed, and the pull of gravity less the rubbing."""
        return (state[1], -sin(state[0]) - rubbing * state[1])

    def inside(corners):
        """The area of a polygon, from its corners in order."""
        after = [*corners[1:], corners[0]]
        return abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(corners, after, strict=True)) / 2)

    # A circle of radius 1/2 around a pendulum at rest at the angle 1.
    turns = [2 * pi * k / 32 for k in range(32)]
    starts = [(1 + cos(turn) / 2, sin(turn) / 2) for turn in turns]
    ends = [_follow(rule, start, exact(time) / 40, 40)[-1] for start in starts]
    return inside(ends) / inside(starts)


def _a_few_swings(rubbing, time):
    """The drag is from 0 to 1/2 of the momentum per unit of time, and the time is above 0 and up to
    4, which is over half of a small swing."""
    return 0 <= rubbing <= exact("1/2") and 0 < time <= 4


@reduction(
    of=_loop,
    when=_a_few_swings,
    tried=[(exact(0), exact(4)), (exact("1/10"), exact(4)), (exact("1/2"), exact(2))],
    within=exact("1e-3"),
)
def area_left(rubbing, time):
    """The share of its area that a patch still has: exp(-rubbing * time) in one direction.

    Without rubbing that is 1. It is the same for every patch, wherever it is and whatever the
    force.
    """
    return exp(-rubbing * time)


@theorem
def a_patch_keeps_its_area_for_ever_under_any_energy():
    """In one direction, for every smooth energy and at every later time."""
    edges, start = _edges(2, 1), unknown("start")
    size = area(*edges)
    return lasts(
        _under_any_energy(edges),
        always=[],
        never_falls=_neither_way(size, start),
        so=[size == start],
    )


@theorem
def no_patch_is_ever_squashed_flat():
    """In one direction, a patch with an area above zero has one at every later time."""
    edges = _edges(2, 1)
    return lasts(_under_any_energy(edges), always=[area(*edges) > 0])


@theorem
def areas_add_up_to_the_same_in_two_and_three_directions():
    """With several directions it is the sum of the areas that stays, for every smooth energy."""
    two, three, start = _edges(2, 2), _edges(2, 3), unknown("start")
    return lasts(
        _under_any_energy(two),
        always=[],
        never_falls=_neither_way(area(*two), start),
        so=[area(*two) == start],
    ) and lasts(
        _under_any_energy(three),
        always=[],
        never_falls=_neither_way(area(*three), start),
        so=[area(*three) == start],
    )


@theorem
def the_volume_stays_in_two_directions():
    """The four edges of a small block in phase space keep its volume, for every smooth energy."""
    edges, start = _edges(4, 2), unknown("start")
    size = volume(edges)
    return lasts(
        _under_any_energy(edges),
        always=[],
        never_falls=_neither_way(size, start),
        so=[size == start],
    )


@theorem
def rubbing_shrinks_every_patch():
    """With a steady drag in proportion to momentum, the area falls as exp(-rubbing * time).

    It is shown for every smooth energy: the area times exp(rubbing * time) stays what it was. So
    patches of starts end up with almost no area, and the system forgets where it began. If the
    drag changes with time but is never below zero, no patch ever grows.
    """
    edges, rubbing, start = _edges(2, 1), unknown("rubbing"), unknown("start")
    rates, size = _under_any_energy(edges, rubbing), area(*edges)
    clock = unknown("t")
    made_up_for = size * exp(rubbing * clock)
    return lasts(
        [*rates, (clock, 1)],
        always=[],
        never_falls=_neither_way(made_up_for, start),
        so=[made_up_for == start],
    ) and lasts(rates, always=[size > 0], never_falls=[start >= size], throughout=[rubbing >= 0])


@theorem
def the_energy_of_the_double_pendulum_is_that_of_its_two_bobs():
    """Written with momenta, it is the energy of motion of both bobs and that of their heights.

    The first bob moves at the speed w of its turn. The second has that speed and its own, z, at
    the bend between them. A momentum is the slope of the energy of motion in its turning speed.
    """
    angle, bend, w, z = (unknown(name) for name in ("angle", "bend", "w", "z"))
    moving = w**2 / 2 + (w**2 + z**2 + 2 * w * z * cos(bend)) / 2
    inner, outer = change(moving, [(w, 1)]), change(moving, [(z, 1)])
    heights = -cos(angle) - (cos(angle) + cos(angle + bend))
    return show(double_pendulum(angle, bend, inner + outer, outer) == moving + heights)


@theorem
def energy_stays_for_a_pendulum_a_planet_and_a_double_pendulum():
    """Each moves by the slopes of its own energy, and that energy never changes.

    The planet is taken never to be at the centre, where its energy has no value.
    """
    q, p, start = unknown("q"), unknown("p"), unknown("start")
    x, y, u, v = (unknown(name) for name in "xyuv")
    swing, both = pendulum(q, p), double_pendulum(x, y, u, v)
    with given(x**2 + y**2 > 0):
        distance = sqrt(x**2 + y**2)
        orbit = planet(x, y, u, v)
        around = hamilton(orbit, (x, y), (u, v))
    return (
        lasts(
            hamilton(swing, (q,), (p,)),
            always=[],
            never_falls=_neither_way(swing, start),
            example=[q == 0, p == 0, start == -1],
            so=[swing == start],
        )
        and lasts(
            around,
            always=[],
            never_falls=_neither_way(orbit, start),
            throughout=[distance > 0],
            example=[x == 1, y == 0, u == 0, v == 0, start == -1],
            so=[orbit == start],
        )
        and lasts(
            hamilton(both, (x, y), (u, v)),
            always=[],
            never_falls=_neither_way(both, start),
            example=[x == 0, y == 0, u == 0, v == 0, start == -3],
            so=[both == start],
        )
    )


@theorem
def a_planet_and_a_chaotic_pendulum_keep_the_sum_of_areas():
    """Their second slopes, worked out from their own energies, do what those of any energy do.

    In wide swings of the double pendulum nearby paths part ever faster, as `chaos` shows. The sum
    of the areas between them stays the same all the while.
    """
    x, y, u, v = (unknown(name) for name in "xyuv")
    edges, start = _edges(2, 2), unknown("start")
    size = area(*edges)
    with given(x**2 + y**2 > 0):
        distance = sqrt(x**2 + y**2)
        around = hamilton(planet(x, y, u, v), (x, y), (u, v))
        around += [pair for edge in edges for pair in shifted(around, edge)]
    both = hamilton(double_pendulum(x, y, u, v), (x, y), (u, v))
    both += [pair for edge in edges for pair in shifted(both, edge)]
    return lasts(
        around,
        always=[],
        never_falls=_neither_way(size, start),
        throughout=[distance > 0],
        so=[size == start],
    ) and lasts(both, always=[], never_falls=_neither_way(size, start), so=[size == start])


@theorem
def a_push_that_changes_with_time_changes_the_energy_but_no_area():
    """A pendulum pushed to a beat gains and loses energy, and its patches keep their area."""
    q, p, clock = unknown("q"), unknown("p"), unknown("t")
    push, beat, start = unknown("push"), unknown("beat"), unknown("start")
    energy = pendulum(q, p) - push * cos(beat * clock) * q
    motion, edges = hamilton(energy, (q,), (p,)), _edges(2, 1)
    edge_rates = [pair for edge in edges for pair in shifted(motion, edge)]
    ticking, size = [*motion, (clock, 1)], area(*edges)

    # The energy changes only as fast as its formula does by the clock alone.
    by_the_clock = push * beat * sin(beat * clock) * q
    return lasts(
        [*ticking, *edge_rates],
        always=[],
        never_falls=_neither_way(size, start),
        so=[size == start],
    ) and show(change(energy, ticking) == by_the_clock)


@theorem
def a_fair_change_of_variables_keeps_areas():
    """Mix place and momentum in any fixed way with r v - s u = 1, and every area stays the same.

    Such a change is called canonical. It may call a momentum a place, as a quarter turn does, and
    areas do not notice. A change that only doubles the place doubles every area.
    """
    r, s, u, v = (unknown(name) for name in "rsuv")
    one, other = _edges(2, 1)

    def mixed(edge):
        """A shift in the new variables."""
        return (r * edge[0] + s * edge[1], u * edge[0] + v * edge[1])

    with given(r * v - s * u == 1):
        fair = show(area(mixed(one), mixed(other)) == area(one, other))
    doubled = area((2 * one[0], one[1]), (2 * other[0], other[1]))
    return fair and show(doubled == 2 * area(one, other))


@theorem
def leapfrog_steps_keep_every_area_however_many_there_are():
    """A computer that moves first the momentum and then the place loses no area, at any step size.

    Each kick changes the momentum by the force at the place, and each move the place by the speed.
    The slope of the force may be another number at each kick, so this holds for every force. The
    steps are long or short: that changes the path, and never the area.
    """
    (a, b), (c, d) = _edges(2, 1)
    step, slope, mass = unknown("step"), unknown("slope"), unknown("m", above=0)
    kick = event([(b, b - step * slope * a), (d, d - step * slope * c)])
    move = event([(a, a + step * b / mass), (c, c + step * d / mass)])
    start, size = unknown("start"), area((a, b), (c, d))
    return lasts(
        [(x, 0) for x in (a, b, c, d)],
        always=[],
        never_falls=_neither_way(size, start),
        events=[kick, move],
        so=[size == start],
    )


@theorem
def naive_steps_make_areas_grow():
    """Moving both at once, by what they were before, makes every patch near a spring larger.

    Each step multiplies its area by 1 + step^2 k / m. So such a computer makes a swing grow that
    in nature does not.
    """
    (a, b), (c, d) = _edges(2, 1)
    step, stiff, mass = (unknown(name, above=0) for name in ("step", "k", "m"))

    def naive(x, y):
        """Both moved by the old values."""
        return (x + step * y / mass, y - step * stiff * x)

    before, after = area((a, b), (c, d)), area(naive(a, b), naive(c, d))
    with given(before > 0):
        return show(after > before)


@theorem
def hamilton_and_least_action_move_things_alike():
    """The energy of a spring and of a planet give the pulls that their Lagrangians give.

    At the place 3 a mass of 2 on a spring of 5 is pulled back at 15/2, and at the point (3, 4) the
    planet is pulled to the centre by 1/25.
    """
    q, p = unknown("q"), unknown("p")
    x, y, u, v = (unknown(name) for name in "xyuv")
    (back,) = _action.accelerations(_action.spring, (3,), (4,))
    ax, ay = _action.accelerations(_action.planet, (exact(3), exact(4)), (exact(1), exact(0)))
    _, (_, force) = hamilton(spring(q, p), (q,), (p,))
    with given(q == 3):
        # The momentum changes at the mass times the acceleration.
        alike = show(force == 2 * back)
    with given(x == 3, y == 4):
        *_, (_, fx), (_, fy) = hamilton(planet(x, y, u, v), (x, y), (u, v))
        pulls = show(fx == exact("-3/125")) and show(fy == exact("-4/125"))
    return alike and pulls and agrees(ax, exact("-3/125")) and agrees(ay, exact("-4/125"))


@theorem
def a_spring_turns_a_patch_and_keeps_its_area():
    """With units: after a quarter swing, places have become momenta, and the area is the same.

    A mass of 2 kg on 50 N/m. A patch of 1 cm by 0.03 kg m/s has an area of 3e-4 J s. A quarter
    swing turns a shift of place x into a momentum of -sqrt(m k) x, and one of momentum p into a
    place of p / sqrt(m k).
    """
    wide, high = quantity("1 cm"), quantity("0.03 kg m/s")
    none_, still = quantity("0 m"), quantity("0 kg m/s")
    root = sqrt(quantity("2 kg") * quantity("50 N/m"))
    before = area((wide, still), (none_, high))
    after = area((none_, -root * wide), (high / root, still))
    nothing, some = quantity("0 s^-1"), quantity("0.1 s^-1")
    return (
        patches_keep_their_area(before, after, nothing)
        and not patches_keep_their_area(before, 2 * after, nothing)
        and agrees(before, quantity("3e-4 J s"))
        and not patches_keep_their_area.applies(before, after, some)
    )


@theorem
def the_shortcut_is_refused_where_it_was_not_compared():
    """The loop gets long and bent, and its 32 corners miss more and more of its area: 0.06% after a
    time of 4, and 1.5% after 20. So a longer time is refused, as is a drag that was not tried."""
    return (
        area_left(exact(0), exact(3)) == 1
        and not area_left.applies(exact(0), exact(5))
        and not area_left.applies(exact("-1/10"), exact(3))
        and not area_left.applies(exact(1), exact(3))
    )
