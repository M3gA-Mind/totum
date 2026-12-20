"""Things that swing back and forth: springs and pendulums, without friction."""

_g = use("constants").standard_gravity
_mechanics = use("mechanics")
_bodies = use("interacting_bodies")


def spring_period(mass_, stiffness):
    """How long a mass on a spring takes to go there and back. The size does not matter."""
    return 2 * pi * sqrt(mass_ / stiffness)


def _let_two_atoms_swing(first, second, stiffness):
    """Join two bodies by a spring, stretch it by a tenth, let go, and time a quarter swing."""
    # A spring 1 m long, stretched to 1.1 m, with both bodies at rest.
    length = quantity("1 m")
    still = 0 * length * sqrt(stiffness / first)
    pair = [
        _bodies.body(first, (0 * length,), (still,)),
        _bodies.body(second, (length * exact("1.1"),), (still,)),
    ]

    # Steps of a two-hundredth of sqrt(m / k), the time scale of the lighter
    # body.
    lighter = first if first < second else second
    step = sqrt(lighter / stiffness) / 200
    path = _bodies.follow(pair, _bodies.spring(stiffness, length), step)

    # A quarter swing ends when the spring stops being stretched. Back up to
    # that moment.
    for passed, (one, other) in enumerate(path, start=1):
        stretch = other.place[0] - one.place[0] - length
        if stretch < 0 * stretch:
            over = stretch / (other.velocity[0] - one.velocity[0])
            return 4 * (passed * step - over)


@reduction(
    of=_let_two_atoms_swing,
    # Equal bodies, very unequal ones, and the heavier one first.
    tried=[
        (quantity("1 kg"), quantity("1 kg"), quantity("5 N/m")),
        (quantity("1 kg"), quantity("35 kg"), quantity("50 N/m")),
        (quantity("3 kg"), quantity("2 kg"), quantity("1 N/m")),
    ],
    within=exact("1e-5"),
)
def vibration_period(first, second, stiffness):
    """Two bodies on one spring swing like a single lighter body on a spring tied to a wall.

    The atoms of a molecule do this while the stretch is small.
    """
    return spring_period(first * second / (first + second), stiffness)


def position(amplitude_, period, time):
    """Where a swinging body is, starting from its furthest point."""
    return amplitude_ * cos(2 * pi * time / period)


def speed(amplitude_, period, time):
    """How fast it is moving then."""
    return -2 * pi * amplitude_ / period * sin(2 * pi * time / period)


def _small_swing(period, length, gravity, swing):
    """The pendulum swings less than 0.1 radians, about 6 degrees, to each side."""
    return swing * 10 < 1


@law(when=_small_swing, source="OpenStax University Physics Volume 1, §15.4, Pendulums")
def small_pendulum(period, length, gravity, swing):
    """The period of a pendulum depends only on its length and on gravity.

    Approximate: the true period is longer, by less than 0.07% in this range.
    """
    simple = 2 * pi * sqrt(length / gravity)
    return abs(period - simple) < simple * exact("0.0007")


def _below_the_top(length, gravity, swing):
    """The pendulum swings to each side, by less than half a turn."""
    return 0 < swing < pi


def _follow_the_bob(length, gravity, swing):
    """Let go of the bob and follow it along its arc, step by step, until it hangs straight down.

    Only the part of gravity that points along the arc speeds it up. By symmetry, the way down is
    a quarter of the whole swing.
    """
    # Steps of a two-hundredth of sqrt(L / g). The bob starts at rest, at its
    # widest. Times pi / pi rounds the angle, so it does not grow at every step
    # as exact fractions would.
    step, passed = sqrt(length / gravity) / 200, 0
    angle, turning = 1 * pi / pi * swing, 0 * sqrt(gravity / length)
    rate = -gravity / length * sin(angle)

    # Leapfrog: half a step of speeding up, a step of turning, and half a step
    # again.
    while angle > 0:
        turning += rate * step / 2
        angle += turning * step
        rate = -gravity / length * sin(angle)
        turning += rate * step / 2
        passed += 1

    # Back up to the moment it hung straight down. That is a quarter of a swing.
    return 4 * (passed * step - angle / turning)


@reduction(
    of=_follow_the_bob,
    when=_below_the_top,
    # A small swing, a wide one, and a very wide one in the Moon's weaker
    # gravity.
    tried=[
        (quantity("1 m"), _g, exact("0.05")),
        (quantity("25 cm"), _g, exact("1")),
        (quantity("1 m"), quantity("1.62 m s^-2"), exact("2.5")),
    ],
    within=exact("1e-5"),
)
def pendulum_period(length, gravity, swing):
    """The period of a pendulum that swings `swing` radians to each side, of any size below pi.

    Gauss showed that it is the small-swing period over the arithmetic-geometric mean of 1
    and cos(swing / 2). The two means below close in on that value from both sides.
    """
    # Taken again and again, the arithmetic and geometric means close in on each
    # other fast.
    high, low = exact(1), cos(exact("1/2") * swing)
    for _ in range(8):
        high, low = (high + low) / 2, sqrt(high * low)

    # Their middle, with an error wide enough to cover the gap that is left.
    middle, gap = (high + low) / 2, abs(high - low)
    between = Quantity.bounded(middle.value, middle.dimension, middle.error + gap.most)
    return 2 * pi * sqrt(length / gravity) / between


# A pendulum a metre long.
_metre = quantity("1 m")


@theorem
def a_metre_pendulum_takes_about_two_seconds():
    """A metre-long pendulum that swings a little takes about 2.007 seconds
    there and back.
    """
    return abs(pendulum_period(_metre, _g, exact("0.05")) - quantity("2.007 s")) < quantity("1 ms")


@theorem
def a_small_swing_hardly_changes_the_period():
    """At 0.09 radians to each side, the true period is still within the
    small-swing rule.
    """
    swing = exact("0.09")
    return small_pendulum(pendulum_period(_metre, _g, swing), _metre, _g, swing)


@theorem
def a_wide_swing_takes_18_percent_longer():
    """The known factor for a swing of 90 degrees is 1.18034."""
    factor = pendulum_period(_metre, _g, pi / 2) / (2 * pi * sqrt(_metre / _g))
    return abs(factor - exact("1.18034")) < exact("0.00001")


@theorem
def the_simple_rule_refuses_wide_swings():
    """The small-swing rule refuses a swing of one radian, about 57 degrees."""
    return not small_pendulum.applies(quantity("2 s"), _metre, _g, exact(1))


@theorem
def a_pendulum_cannot_swing_past_the_top():
    """A swing of 4 radians, more than half a turn, is refused: the bob would
    start past the top.
    """
    return not pendulum_period.applies(_metre, _g, exact(4))


@theorem
def heavy_hydrogen_swings_slower():
    """The same spring holds both, so only the masses matter: H-Cl against D-Cl.

    Their measured frequencies, 2991 and 2145 per centimetre, have a ratio of 1.394.
    """
    # The stiffness of the bond between hydrogen and chlorine.
    stiff = quantity("516 N/m")

    # Molar masses of hydrogen, deuterium (heavy hydrogen), and chlorine-35.
    # Only ratios matter.
    light, heavy, chlorine = quantity("1.008 g"), quantity("2.014 g"), quantity("34.97 g")
    ratio = vibration_period(heavy, chlorine, stiff) / vibration_period(light, chlorine, stiff)
    return abs(ratio - exact("1.394")) < exact("0.001")


@theorem
def a_spring_trades_energy_back_and_forth():
    """As a spring swings, its stored energy and its energy of motion trade, but
    their sum stays.
    """
    mass_, stiffness, reach = quantity("2 kg"), quantity("50 N/m"), quantity("10 cm")
    period, time = spring_period(mass_, stiffness), quantity("0.123 s")

    # At any moment, the two add up to what the spring held at its widest, k A^2
    # / 2.
    stored = stiffness * position(reach, period, time) ** 2 / 2
    moving = mass_ * speed(reach, period, time) ** 2 / 2
    return agrees(stored + moving, stiffness * reach**2 / 2)


@theorem
def a_spring_obeys_newton():
    """Follow the swing over a short time, and compare its force with `mechanics`."""
    mass_, stiffness, reach = quantity("2 kg"), quantity("50 N/m"), quantity("10 cm")
    period, time, step = spring_period(mass_, stiffness), quantity("0.123 s"), quantity("1 us")

    # The change of speed across two microseconds around that moment is the
    # acceleration.
    before, after = (speed(reach, period, time + way * step) for way in (-1, 1))
    pull = -stiffness * position(reach, period, time)
    push = mass_ * (after - before) / (2 * step)
    near = abs(push - pull) < abs(pull) * exact("1e-9")

    # At its widest, the spring pulls with k A, and speeds the mass up by k A /
    # m.
    return near and _mechanics.newton_second(stiffness * reach, mass_, stiffness * reach / mass_)
