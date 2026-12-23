"""Things that swing back and forth: springs and pendulums, without friction.

Two of them are pushed from outside. A spring whose stiffness grows with the swing answers a steady
push at up to three sizes at once, so sweeping the push's frequency up and down traces different
curves; and a pendulum whose pivot is shaken fast enough stands up, which the unshaken pendulum here
rightly refuses to do. The damped, driven spring with its quality factor is not here: `rubbing` has
it, where the damping belongs.
"""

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


# A spring whose stiffness grows with the swing, pushed steadily, with everything per unit mass:
# x'' + d x' + k x + c x^3 = f cos(w t). The first harmonic of the answer has an amplitude A that
# solves a cubic in A^2, which is where the three sizes come from.

_HOLMES = (
    "P. J. Holmes, A nonlinear oscillator with a strange attractor, Philosophical Transactions of "
    "the Royal Society A 292, 419 (1979), doi:10.1098/rsta.1979.0068"
)
_PROFILE = (
    "J. Kyziol and A. Okninski, Duffing-type equations: singular points of amplitude profiles and "
    "bifurcations, arXiv:2102.04850, equation for F(Omega, A)"
)
_SHAKEN = (
    "J. K. Krondorfer, M. Kainz, M. Diez and A. W. Hauser, Kapitza's pendulum as a classical "
    "prelude to Floquet-Magnus theory, arXiv:2507.02736, the stability of the inverted equilibrium"
)


def response_gap(amplitude_, stiffness, cubic, damping, force, omega):
    """How far a swing of this size is from answering that push: zero when it is the answer.

    A^2[(w^2 - k - 3 c A^2/4)^2 + (d w)^2] - f^2, the amplitude profile of the cubic spring.
    """
    detuning = omega**2 - stiffness - 3 * cubic * amplitude_**2 / 4
    return amplitude_**2 * (detuning**2 + (damping * omega) ** 2) - force**2


def _a_pushed_spring(amplitude_, stiffness, cubic, damping, force, omega):
    """The swing, the stiffness, the push and its frequency are above zero, and the damping is not
    below zero."""
    return (
        amplitude_ > 0 * amplitude_
        and stiffness > 0 * stiffness
        and force > 0 * force
        and omega > 0 * omega
        and damping >= 0 * damping
    )


@law(when=_a_pushed_spring, source=_HOLMES + "; the amplitude profile as given by " + _PROFILE)
def cubic_spring_answers_a_push(amplitude_, stiffness, cubic, damping, force, omega):
    """A steadily pushed spring with a cubic term swings at a size that leaves no gap in the
    amplitude profile.

    This is the first harmonic only: the answer also holds a third harmonic and higher ones, which
    harmonic balance drops, so the claim is about the size of the swing at the push's own frequency.
    Because the profile is a cubic in the square of the swing, one push can be answered by three
    sizes at once, two of them stable, and that is what makes the swing jump as the frequency is
    swept. A swing of zero is refused, as are a push of zero and a frequency of zero: with no push
    there is nothing to answer, and the profile would hold for any size at all.
    """
    return agrees(response_gap(amplitude_, stiffness, cubic, damping, force, omega), 0 * force**2)


def _shaken_fast_and_little(stable, length, gravity, shake, omega):
    """The length, gravity, the shake and its frequency are above zero, the shake is at most a tenth
    of the length, and it is at least ten times faster than the free swing."""
    return (
        length > 0 * length
        and gravity > 0 * gravity
        and shake > 0 * shake
        and omega > 0 * omega
        and 10 * shake <= length
        and omega >= 10 * sqrt(gravity / length)
    )


@law(when=_shaken_fast_and_little, source=_SHAKEN)
def shaking_holds_a_pendulum_up(stable: bool, length, gravity, shake, omega):
    """A pendulum whose pivot is shaken up and down stands on its head exactly while the pivot's
    top speed beats sqrt(2 g l).

    Averaging the fast shake leaves the bob in an effective potential whose curvature at the top is
    (shake omega / l)^2 / 2 - g / l, and the top is a minimum of it, rather than a maximum, once
    that is above zero. The averaging needs the shake to be small against the length and fast
    against the free swing, and both are in the range: a slow or wide shake is refused, because then
    the exact Mathieu equation decides and the pendulum may be thrown out by a resonance instead.
    """
    return stable == ((shake * omega) ** 2 > 2 * gravity * length)


def shaken_swing_rate(length, gravity, shake, omega, inverted=True):
    """How fast the shaken pendulum swings about the top, or about the bottom, after averaging.

    The square of (shake omega / l)^2 / 2 less or plus g / l. It is zero exactly at the threshold.
    """
    averaged = (shake * omega / length) ** 2 / 2
    return sqrt(averaged - gravity / length) if inverted else sqrt(averaged + gravity / length)


@theorem
def a_hardening_spring_answers_one_push_at_three_sizes():
    """With k = 1, c = 1, d = 1/10 and f = 1/5, at a frequency of 13/10 the profile changes sign
    three times between swings of 1/5 and 11/10, so three swings answer the same push.

    The signs are read at exact fractions, so the three crossings are exact: the roots sit near
    0.32, 0.80 and 1.05. At a frequency of 1/2, below the bend, the profile crosses once and the
    answer is single-valued. Those two counts together are the jump: sweeping the frequency up, the
    swing follows the small branch until it disappears.
    """
    stiffness, cubic, damping = exact(1), exact(1), exact("1/10")
    force = exact("1/5")

    def gap(size, omega):
        """The profile at a swing of this size, as a plain number."""
        return response_gap(size, stiffness, cubic, damping, force, omega)

    # Above the bend: four swings whose profiles alternate in sign, so three roots lie between them.
    many = [gap(exact(size), exact("13/10")) for size in ("1/5", "1/2", "9/10", "11/10")]
    signs = [value < 0 for value in many]

    # Below the bend: one sign change over the same range, so one root.
    few = [gap(exact(size), exact("1/2")) for size in ("1/5", "1/2", "9/10", "11/10")]
    return (
        signs == [True, False, True, False]
        and [value < 0 for value in few] == [True, False, False, False]
        and cubic_spring_answers_a_push.applies(exact("1/2"), stiffness, cubic, damping, force, 1)
        and not cubic_spring_answers_a_push.applies(
            exact(0), stiffness, cubic, damping, force, exact(1)
        )
    )


@theorem
def a_spring_with_no_cubic_term_answers_as_the_textbook_says():
    """Without the cubic term the profile is the square of the ordinary driven amplitude,
    f/sqrt((w^2 - k)^2 + (d w)^2), which is checked at five frequencies around resonance.
    """
    stiffness, damping, force = exact(4), exact("1/5"), exact("1/2")
    rates = [exact(r) for r in ("1/2", "3/2", "2", "5/2", "7/2")]
    sizes = [force / sqrt((omega**2 - stiffness) ** 2 + (damping * omega) ** 2) for omega in rates]
    return all(
        cubic_spring_answers_a_push(size, stiffness, 0, damping, force, omega)
        for size, omega in zip(sizes, rates, strict=True)
    )


@theorem
def a_pendulum_shaken_five_millimetres_at_a_thousand_a_second_stands_up():
    """Those are the numbers of the paper the law comes from, with a metre of string: a top speed of
    5 m/s against the sqrt(2 g l) = 4.43 m/s it must beat, so the top is stable, barely.

    Halving the shake puts the top speed below the threshold and the pendulum falls over. The free
    swing of such a pendulum is about 1.6 radians a second about the top, far slower than the shake.
    """
    shake, omega = quantity("5 mm"), quantity("1000 s^-1")
    gravity, length = quantity("9.81 m s^-2"), _metre
    rate = shaken_swing_rate(length, gravity, shake, omega)
    return (
        shaking_holds_a_pendulum_up(True, length, gravity, shake, omega)
        and shaking_holds_a_pendulum_up(False, length, gravity, shake / 2, omega)
        and abs(rate - quantity("1.64 s^-1")) < quantity("0.01 s^-1")
        and abs(sqrt(2 * gravity * length) - quantity("4.43 m/s")) < quantity("0.01 m/s")
    )


@theorem
def a_shake_that_is_slow_or_wide_is_refused():
    """The averaging behind the law needs a shake smaller than a tenth of the length and faster than
    ten free swings. A pendulum shaken at its own pace, or by its own length, is left to the exact
    equation, which can throw it out by a resonance the averaged picture cannot see.
    """
    gravity, slow = quantity("9.81 m s^-2"), quantity("3 s^-1")
    return (
        shaking_holds_a_pendulum_up.applies(True, _metre, gravity, quantity("5 mm"), slow * 400)
        and not shaking_holds_a_pendulum_up.applies(True, _metre, gravity, quantity("5 mm"), slow)
        and not shaking_holds_a_pendulum_up.applies(
            True, _metre, gravity, quantity("50 cm"), slow * 400
        )
    )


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
