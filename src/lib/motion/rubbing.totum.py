"""Rubbing, and swings that lose energy or are pushed: friction, damping, and resonance.

Two kinds of rubbing are here. Coulomb friction between dry surfaces does not grow with speed: a
block holds still up to a limit of force, and once it slides it is held back by a steady force.
Drag that grows with speed holds back a swing, and a push that repeats can feed the swing again.

The numbers of friction are measured and rough. They come from a textbook table, for clean dry
surfaces, and vary much with the surfaces and how they were cleaned. Coulomb's two rules are
approximations of that table. They are not exact laws.
"""

use("sources")

_counting = use("counting")
_g = use("constants").standard_gravity
_mechanics = use("mechanics")
_oscillations = use("oscillations")
_simulation = use("simulation")

# Friction between surfaces: static (no sliding) and kinetic (sliding), for dry, clean pairs.
# Serway and Jewett, Physics for Scientists and Engineers, table of coefficients of
# friction. The table gives two digits and no error. Rounding to two digits is only 0.005, and no
# source that was read gives a spread of measured coefficients for these pairs. So the standard
# uncertainty of 0.02 for steel and aluminium, and 0.5 for rubber, are ASSUMPTIONS, and not
# measured: each is a guess at how far a clean dry sample of that pair may stray from the table. The
# one check there is, other textbook tables for steel on steel, says that 0.02 is too small:
# `other_tables_of_steel_on_steel_are_not_all_inside_the_bound_taken_here` sets them against it.
# The theorems that use the numbers say which of their claims rest on the assumed bound.

steel_on_steel = (measured("0.74(2)", "serway-jewett"), measured("0.57(2)", "serway-jewett"))
aluminum_on_steel = (measured("0.61(2)", "serway-jewett"), measured("0.47(2)", "serway-jewett"))
rubber_on_concrete = (measured("1.0(5)", "serway-jewett"), measured("0.8(5)", "serway-jewett"))


def _at_rest(friction, normal, mu, speed):
    """The surfaces do not slide on each other."""
    return speed == 0 * speed


@law(when=_at_rest, source="OpenStax University Physics Volume 1, §6.2, Friction")
def static_friction(friction, normal, mu, speed):
    """Surfaces that do not slide can be held by a friction up to mu times the force that
    presses them together.

    Approximate: it says only how much force the surfaces hold, and the real limit changes with how
    long they have touched.
    """
    return abs(friction) <= mu * normal


def _sliding(friction, normal, mu, speed):
    """The surfaces slide on each other, at any speed above zero."""
    return speed > 0 * speed


@law(when=_sliding, source="OpenStax University Physics Volume 1, §6.2, Friction")
def kinetic_friction(friction, normal, mu, speed):
    """Surfaces that slide are held back by a friction of mu times the force that presses them
    together, whatever the speed.

    Approximate: for dry metals it changes by a few tenths of its size between a creep and a
    few metres a second, and is not to be trusted much beyond that.
    """
    return agrees(friction, mu * normal, within=mu * normal)


def slides(angle, mu_static):
    """Whether a block on a slope at `angle` to the level slides: when tan(angle) is over mu.

    Gravity along the slope is m g sin(angle). The most friction can hold is mu m g cos(angle).
    The mass cancels, and so does g.
    """
    return sin(angle) > mu_static * cos(angle)


def slope_acceleration(angle, mu_kinetic):
    """How fast a sliding block speeds up down a slope: g (sin(angle) - mu cos(angle))."""
    return _g * (sin(angle) - mu_kinetic * cos(angle))


def _slide_to_a_halt(speed, mu, gravity):
    """Slide a block along the level, hold it back by a steady force, and add up its work.

    Steps of a thousandth of a second. When a step would take the speed below zero, only the part
    of the step that is left is taken. Returns the distance and the work of friction.
    """
    # A body of 1 kg, since mass cancels. The force is mu m g, against the motion.
    body = quantity("1 kg")
    step = quantity("1 ms")
    force = mu * body * gravity
    place, work, now = 0 * speed * step, 0 * force * speed * step, speed
    while now > 0 * now:
        slower = now - force / body * step
        # The speed goes from `now` to `slower`, or to zero within the step.
        if slower < 0 * slower:
            part = now * body / force
            place, work, now = place + now * part / 2, work + force * now * part / 2, 0 * now
        else:
            # The mean of the two speeds is the speed over the step, as the force is steady.
            mean = (now + slower) / 2
            place, work, now = place + mean * step, work + force * mean * step, slower
    return place, work


def stopping_distance(speed, mu_kinetic, gravity):
    """How far a sliding block goes before it stops: v^2 / (2 mu g)."""
    return speed**2 / (2 * mu_kinetic * gravity)


def critical_damping(mass_, stiffness):
    """The damping, as force per speed, at which a mass on a spring stops swinging: 2 sqrt(m k)."""
    return 2 * sqrt(mass_ * stiffness)


def kind_of_damping(mass_, stiffness, damping):
    """Whether a damped mass on a spring is "under" damped, "critical" or "over" damped.

    Under: it turns back and swings. Over: it creeps back without turning. Critical: the
    border, where it comes back fastest without turning.
    """
    limit = critical_damping(mass_, stiffness)
    if damping < limit:
        return "under"
    return "critical" if damping == limit else "over"


def damping_rate(mass_, damping):
    """How fast the swing loses its height, gamma = b / m, in turns per second of its energy."""
    return damping / mass_


def quality_factor(mass_, stiffness, damping):
    """Q = sqrt(m k) / b. A swing loses about a 2 pi-th part of its energy for each radian, or
    1 / Q, so it rings for about Q radians."""
    return sqrt(mass_ * stiffness) / damping


def damped_frequency(mass_, stiffness, damping):
    """How fast a damped swing turns, in radians a second: sqrt(k / m - (b / 2 m)^2)."""
    return sqrt(stiffness / mass_ - (damping / (2 * mass_)) ** 2)


def _underdamped(mass_, stiffness, damping, reach, turns):
    """The damping is above zero and below the critical value, and the mass turns back between
    one and ten times."""
    return (
        0 * damping < damping < critical_damping(mass_, stiffness)
        and reach > 0 * reach
        and 1 <= turns <= 10
    )


def _follow_the_damped_swing(mass_, stiffness, damping, reach, turns):
    """Let go of a mass on a spring, pulled out by `reach` and held back by drag, and follow it
    step by step until its speed has changed sign `turns` times, and give the energy of the spring.

    Steps of a hundredth of sqrt(m / k). Only the equation of motion, m x'' = -k x - b x', is
    used, and the turns are found where the speed changes sign.
    """
    step = sqrt(mass_ / stiffness) / 100

    def rule(state):
        """The speed, and how fast it changes."""
        return (state[1], -(stiffness * state[0] + damping * state[1]) / mass_)

    state, count = (reach, 0 * reach / step), 0
    while True:
        after = _simulation.follow(rule, state, step, 1)[-1]
        if state[1] * after[1] < 0 * state[1] * after[1]:
            count += 1
            if count == turns:
                # The speed is zero somewhere in the step. Go there from the step before, by
                # its speed and its acceleration.
                part = state[1] / (state[1] - after[1]) * step
                place = state[0] + state[1] * part + rule(state)[1] * part**2 / 2
                return stiffness * place**2 / 2
        state = after


@reduction(
    of=_follow_the_damped_swing,
    when=_underdamped,
    # Lightly damped, damped a good deal, and almost critical.
    tried=[
        (quantity("1 kg"), quantity("100 N/m"), quantity("0.5 kg/s"), quantity("10 cm"), 4),
        (quantity("2 kg"), quantity("50 N/m"), quantity("8 kg/s"), quantity("5 cm"), 2),
        (quantity("0.5 kg"), quantity("200 N/m"), quantity("19 kg/s"), quantity("1 cm"), 1),
    ],
    within=exact("1e-6"),
)
def spring_energy_at_turn(mass_, stiffness, damping, reach, turns):
    """The energy of the spring at the nth turn of a damped swing is k reach^2 / 2 times
    exp(-n pi gamma / omega).

    Here gamma = b / m, and omega is the damped frequency. The mass is let go at rest, so it turns
    where its speed is zero, which is every half of a damped swing. The energy falls by the same
    share at every turn.
    """
    _counting.no_truth_values(turns=turns)
    rate = damping_rate(mass_, damping)
    omega = damped_frequency(mass_, stiffness, damping)
    return stiffness * reach**2 / 2 * exp(-turns * pi * rate / omega)


def natural_frequency(mass_, stiffness):
    """How fast a mass on a spring turns without drag, in radians a second: sqrt(k / m)."""
    return sqrt(stiffness / mass_)


def driven_amplitude(mass_, stiffness, damping, force, omega):
    """How far a mass on a spring, with drag, swings in the end under a push F cos(omega t).

    F / sqrt((k - m omega^2)^2 + (b omega)^2). It does not depend on how the swing began, as what
    the start left fades away by the factor exp(-b t / 2 m).
    """
    return force / sqrt((stiffness - mass_ * omega**2) ** 2 + (damping * omega) ** 2)


def phase_lag(mass_, stiffness, damping, omega):
    """How far the swing is behind the push, as the cosine and sine of the lag.

    Slow pushes give 0 turns: the mass follows the force. At omega = sqrt(k / m) it is a quarter
    turn, and fast pushes give half a turn: the mass moves against the force.
    """
    reach = stiffness - mass_ * omega**2
    around = sqrt(reach**2 + (damping * omega) ** 2)
    return reach / around, damping * omega / around


def _peaked(frequency, mass_, stiffness, damping):
    """The damping is above zero and below sqrt(2 m k), so that the swing is widest at a
    frequency above zero."""
    return 0 * damping < damping and damping**2 < 2 * mass_ * stiffness


def peak_frequency(mass_, stiffness, damping):
    """The frequency of the push at which the swing is widest: sqrt(k / m - (b / m)^2 / 2).

    It is below the natural frequency, by a share of 1 / (4 Q^2) for a high Q.
    """
    return sqrt(stiffness / mass_ - (damping / mass_) ** 2 / 2)


@law(
    when=_peaked,
    source=("OpenStax University Physics Volume 1, §15.6, Forced Oscillations, Eq. 15.29"),
)
def resonance_peak(frequency, mass_, stiffness, damping):
    """A pushed swing is widest at sqrt(k / m - (b / m)^2 / 2), not at the natural frequency.

    There is no such frequency when the damping is over sqrt(2 m k), and then the swing is widest
    for the slowest pushes.
    """
    return agrees(frequency, peak_frequency(mass_, stiffness, damping))


def power_edges(mass_, stiffness, damping):
    """The two frequencies at which the swing takes half of the most power that it can take.

    The power taken from the push is largest at the natural frequency. It halves at
    sqrt(omega0^2 + gamma^2 / 4) minus and plus gamma / 2, and these are gamma apart.
    """
    middle_ = sqrt(stiffness / mass_ + (damping / (2 * mass_)) ** 2)
    half = damping / (2 * mass_)
    return middle_ - half, middle_ + half


def power_taken(mass_, stiffness, damping, force, omega):
    """The mean power that a push F cos(omega t) puts into the swing, and drag takes out.

    It is b omega^2 A^2 / 2: drag times the mean square of the speed. In the end, all of it is
    lost to the drag.
    """
    return damping * omega**2 * driven_amplitude(mass_, stiffness, damping, force, omega) ** 2 / 2


def _follow_the_driven_swing(mass_, stiffness, damping, force, omega):
    """Push a mass on a spring from rest, step by step, and read how far it swings once the start
    has faded.

    Steps of a sixty-fourth of a push. The run lasts for 30 / gamma, so that the start has
    faded by exp(-15), and ends on a whole number of pushes. Over the last push, the swing
    is multiplied by cos and sin of the push, and added up, which gives a size without relying on
    where it peaks.
    """
    rate = damping / mass_
    step = 2 * pi / omega / 64
    pushes = int((30 / rate * omega / (2 * pi)).value) + 1

    def rule(state):
        """The speed, how it changes under the spring, drag, and push, and the clock."""
        place, speed, clock = state
        pull = -stiffness * place - damping * speed + force * cos(omega * clock)
        return (speed, pull / mass_, 1)

    start = (0 * force / stiffness, 0 * force / stiffness * omega, 0 * step)
    path = _simulation.follow(rule, start, step, pushes * 64)

    # The last push, 64 steps. Each reading is multiplied by cos or sin of its time, and the
    # means, doubled, give the share of the swing that keeps pace with the push, and the share
    # a quarter turn behind.
    last = path[-64:]
    keeps = 2 * sum(s[0] * cos(omega * s[2]) for s in last) / 64
    behind = 2 * sum(s[0] * sin(omega * s[2]) for s in last) / 64
    return sqrt(keeps**2 + behind**2)


def _driven_steadily(mass_, stiffness, damping, force, omega):
    """The damping is from a tenth of sqrt(m k) up to the critical value, so that Q is from 1/2
    to 10, and the push is from half to twice the natural frequency."""
    natural = natural_frequency(mass_, stiffness)
    return (
        sqrt(mass_ * stiffness) / 10 <= damping < critical_damping(mass_, stiffness)
        and natural / 2 <= omega <= 2 * natural
        and force > 0 * force
    )


@reduction(
    of=_follow_the_driven_swing,
    when=_driven_steadily,
    # A sharp resonance, a push at the natural frequency of a mild one, a push above it, and
    # damping almost critical.
    tried=[
        (
            quantity("1 kg"),
            quantity("100 N/m"),
            quantity("1 kg/s"),
            quantity("2 N"),
            quantity("10 s^-1"),
        ),
        (
            quantity("1 kg"),
            quantity("100 N/m"),
            quantity("5 kg/s"),
            quantity("1 N"),
            quantity("10 s^-1"),
        ),
        (
            quantity("2 kg"),
            quantity("50 N/m"),
            quantity("4 kg/s"),
            quantity("3 N"),
            quantity("7 s^-1"),
        ),
        (
            quantity("1 kg"),
            quantity("100 N/m"),
            quantity("19 kg/s"),
            quantity("1 N"),
            quantity("15 s^-1"),
        ),
    ],
    within=exact("1e-5"),
)
def steady_amplitude(mass_, stiffness, damping, force, omega):
    """In the end, the swing has the size F / sqrt((k - m omega^2)^2 + (b omega)^2), as
    `driven_amplitude` gives."""
    return driven_amplitude(mass_, stiffness, damping, force, omega)


# A steel block on a steel plane, dry.
_block, _plane = quantity("2 kg"), steel_on_steel
_turn = pi / 180


@theorem
def a_steel_block_stays_at_30_degrees_and_slides_at_40():
    """Steel on steel holds with mu = 0.74: tan 30 degrees is 0.58, and tan 40 degrees is 0.84.

    The block slides at an angle whose tangent passes mu. So the angle where it starts to slide
    is about 36 degrees, whatever the mass.
    """
    still, slips = slides(30 * _turn, _plane[0]), slides(40 * _turn, _plane[0])
    return not still and slips and not slides(30 * _turn, exact("0.58"))


# Other tables of the coefficients of friction for dry steel on steel, as quoted in the Physics
# Factbook, https://hypertextbook.com/facts/2005/steel.shtml, which gives no uncertainty for any
# of them: Sullivan, Technical Physics (1988) and Encarta (2004) 0.7 and 0.6; School for Champions
# 0.6 and 0.4; the CRC Handbook of Physical Quantities (1997) 0.74 and 0.57, the same as Serway's;
# and Weber, Manning, and White, College Physics (1965) 0.15 and 0.09, which may be for another
# state of the surfaces: the page does not say, and it is not left out here for that.
_OTHER_STEEL_TABLES = {
    "Sullivan and Encarta": (exact("0.7"), exact("0.6")),
    "School for Champions": (exact("0.6"), exact("0.4")),
    "Weber, Manning, and White": (exact("0.15"), exact("0.09")),
}


def _inside(measured_, number):
    """Whether a number lies inside the bound of a measured one: the bound is all it claims."""
    gap = measured_ - number
    return gap.least <= 0 <= gap.most


@theorem
def other_tables_of_steel_on_steel_are_not_all_inside_the_bound_taken_here():
    """Of three other tables, one is inside the bound of 0.02 of this one, and two are far outside.

    The bound taken for Serway's 0.74 is 0.06 (three times the assumed 0.02), so it holds 0.68 to
    0.80. Sullivan's 0.7 is inside. School for Champions' 0.6 is not, nor Weber's 0.15, and for
    sliding, 0.57 holds 0.51 to 0.63, and takes in 0.6 but not 0.4 or 0.09. So the assumed 0.02 is
    smaller than the spread between tables, and nothing here says which table is closer to a
    given pair of surfaces. The claims below that use the numbers are held to the values of the
    other tables too, where they can be.
    """
    static, kinetic = steel_on_steel
    sullivan, school, weber = (
        _OTHER_STEEL_TABLES[n]
        for n in ("Sullivan and Encarta", "School for Champions", "Weber, Manning, and White")
    )
    return (
        _inside(static, sullivan[0])
        and not _inside(static, school[0])
        and not _inside(static, weber[0])
        and _inside(kinetic, sullivan[1])
        and not _inside(kinetic, school[1])
        and not _inside(kinetic, weber[1])
    )


@theorem
def a_steel_block_holds_at_30_degrees_and_slides_at_40_in_three_of_four_tables():
    """With the static value of Serway, the CRC, Sullivan, or School for Champions, the same holds.

    Their values are 0.74, 0.7, and 0.6, and tan 30 degrees is 0.58 and tan 40 degrees is 0.84, so
    the block stays at 30 and slides at 40 for every one. The table of Weber, Manning, and White
    prints 0.15, and with it the block slides at 30 degrees already: the claim fails there, and
    the page does not say why that table differs.
    """
    holds = [
        not slides(30 * _turn, mu) and slides(40 * _turn, mu)
        for mu in (exact("0.74"), exact("0.7"), exact("0.6"))
    ]
    weber = _OTHER_STEEL_TABLES["Weber, Manning, and White"][0]
    return all(holds) and slides(30 * _turn, weber)


@theorem
def a_block_sliding_down_a_slope_obeys_newton():
    """On a slope of 40 degrees the push along it is m g sin, and friction takes m mu g cos of it.

    What is left moves the block with the acceleration that `mechanics` asks for. With the measured
    mu of steel on steel the block speeds up by 1 m/s^2 or more.
    """
    angle = 40 * _turn
    # The error of the measured mu is wide, so the law is tried with its middle value, 0.57.
    middle_mu = exact("0.57")
    net = _block * _g * (sin(angle) - middle_mu * cos(angle))
    return (
        _mechanics.newton_second(net, _block, slope_acceleration(angle, middle_mu))
        and slope_acceleration(angle, _plane[1]) > quantity("1 m s^-2")
        and not slides(angle, exact("0.9"))
    )


@theorem
def friction_takes_all_the_energy_of_a_slide():
    """A block thrown along the level at 2 m/s is stopped by friction, and the work of friction,
    added up step by step, is the energy of motion it had: m v^2 / 2.

    It stops where v^2 / (2 mu g) says.
    """
    speed, mu = quantity("2 m/s"), exact("1/2")
    place, work = _slide_to_a_halt(speed, mu, _g)
    energy = _mechanics.kinetic_energy(quantity("1 kg"), speed)
    return agrees(work, energy) and agrees(place, stopping_distance(speed, mu, _g))


@theorem
def static_friction_holds_up_to_a_limit_and_kinetic_is_steady():
    """A block that does not move can be held by a friction of 5 N or less, here, if mu * N is 10 N.
    One that slides is held back by 10 N, at any speed.
    """
    normal, mu, still = quantity("20 N"), exact("1/2"), quantity("0 m/s")
    slow, fast = quantity("0.01 m/s"), quantity("3 m/s")
    return (
        static_friction(quantity("5 N"), normal, mu, still)
        and not static_friction(quantity("11 N"), normal, mu, still)
        and kinetic_friction(quantity("10 N"), normal, mu, slow)
        and kinetic_friction(quantity("10 N"), normal, mu, fast)
    )


@theorem
def the_friction_laws_refuse_what_they_do_not_cover():
    """The static rule says nothing about a block that slides, and the kinetic rule nothing about
    one that is still."""
    normal, mu = quantity("20 N"), exact("1/2")
    return not static_friction.applies(quantity("5 N"), normal, mu, quantity("1 m/s")) and (
        not kinetic_friction.applies(quantity("10 N"), normal, mu, quantity("0 m/s"))
    )


@theorem
def three_kinds_of_damping_by_the_critical_value():
    """For a 1 kg mass on 100 N/m, the critical damping is 2 sqrt(m k) = 20 kg/s.

    Under it, the mass swings. At it, and over it, it creeps back without turning.
    """
    one, stiff = quantity("1 kg"), quantity("100 N/m")
    return (
        agrees(critical_damping(one, stiff), quantity("20 kg/s"))
        and kind_of_damping(one, stiff, quantity("5 kg/s")) == "under"
        and kind_of_damping(one, stiff, quantity("20 kg/s")) == "critical"
        and kind_of_damping(one, stiff, quantity("40 kg/s")) == "over"
    )


@theorem
def the_natural_frequency_is_that_of_oscillations():
    """Without drag, a mass on a spring turns at sqrt(k / m), which is 2 pi over the period of
    `oscillations`.
    """
    one, stiff = quantity("2 kg"), quantity("50 N/m")
    return agrees(natural_frequency(one, stiff), 2 * pi / _oscillations.spring_period(one, stiff))


@theorem
def a_swing_loses_two_pi_over_q_of_its_energy_each_round():
    """For Q = 200, a whole swing, two turns, leaves the share exp(-2 pi gamma / omega) of the
    energy, which loses about 2 pi / Q = 3.1%.
    """
    one, stiff, drag = quantity("1 kg"), quantity("100 N/m"), quantity("0.05 kg/s")
    fall = 1 - spring_energy_at_turn(one, stiff, drag, quantity("1 m"), 2) / (
        stiff / 2 * quantity("1 m") ** 2
    )
    return quality_factor(one, stiff, drag) == 200 and abs(fall - 2 * pi / 200) < exact("0.001")


@theorem
def a_swing_at_q_two_keeps_a_fifth_of_its_energy_at_each_turn():
    """At Q = 2, gamma / omega is 0.516, so the energy at each turn is exp(-pi * 0.516), about 20%
    of the one before. A swing with so little Q is gone in a few turns.
    """
    one, stiff, drag = quantity("1 kg"), quantity("100 N/m"), quantity("5 kg/s")
    first = spring_energy_at_turn(one, stiff, drag, quantity("1 m"), 1)
    left = first / (stiff / 2 * quantity("1 m") ** 2)
    return quality_factor(one, stiff, drag) == 2 and abs(left - exact("0.2")) < exact("0.01")


@theorem
def a_pushed_swing_at_the_natural_frequency_is_q_times_the_push_over_k():
    """With drag, the swing at the natural frequency is F / (b omega), which is Q F / k: here 8 cm
    for a push of 1 N on 100 N/m at Q = 8.
    """
    one, stiff, drag, force = (
        quantity("1 kg"),
        quantity("100 N/m"),
        quantity("1.25 kg/s"),
        quantity("1 N"),
    )
    swing = driven_amplitude(one, stiff, drag, force, natural_frequency(one, stiff))
    return agrees(swing, quality_factor(one, stiff, drag) * force / stiff) and agrees(
        swing, quantity("8 cm")
    )


@theorem
def a_slow_push_moves_the_swing_as_a_static_force_does():
    """A push far slower than the swing moves the mass by F / k, the stretch that a steady force
    gives a spring.
    """
    one, stiff, drag, force = (
        quantity("1 kg"),
        quantity("100 N/m"),
        quantity("2 kg/s"),
        quantity("1 N"),
    )
    swing = driven_amplitude(one, stiff, drag, force, quantity("0.01 s^-1"))
    return abs(swing - force / stiff) < quantity("1 um")


@theorem
def the_swing_is_widest_just_below_the_natural_frequency():
    """At Q = 5 the widest swing is at 0.99 of the natural frequency. A push at that frequency
    swings the mass further than pushes a little above or below it.
    """
    one, stiff, drag, force = (
        quantity("1 kg"),
        quantity("100 N/m"),
        quantity("2 kg/s"),
        quantity("1 N"),
    )
    peak = peak_frequency(one, stiff, drag)
    here = resonance_peak(peak, one, stiff, drag)
    step = quantity("0.01 s^-1")
    around = (driven_amplitude(one, stiff, drag, force, peak + way * step) for way in (-1, 1))
    top = driven_amplitude(one, stiff, drag, force, peak)
    return (
        here
        and all(top > other for other in around)
        and abs(peak / natural_frequency(one, stiff) - exact("0.99")) < exact("0.001")
    )


@theorem
def a_swing_with_a_lot_of_drag_has_no_peak():
    """Over sqrt(2 m k) of drag, the swing is widest for the slowest pushes, so the rule that
    names a peak is refused: here, 15 kg/s, for a 1 kg mass on 100 N/m.
    """
    one, stiff, drag = quantity("1 kg"), quantity("100 N/m"), quantity("15 kg/s")
    return not resonance_peak.applies(quantity("1 s^-1"), one, stiff, drag)


@theorem
def the_push_lags_a_quarter_turn_at_resonance():
    """The swing keeps pace with a slow push, is a quarter turn behind at the natural frequency, and
    goes against a fast one."""
    one, stiff, drag = quantity("1 kg"), quantity("100 N/m"), quantity("2 kg/s")
    nat = natural_frequency(one, stiff)
    slow, _ = phase_lag(one, stiff, drag, nat / 10)
    middle_cos, middle_sin = phase_lag(one, stiff, drag, nat)
    fast, _ = phase_lag(one, stiff, drag, 10 * nat)
    return (
        slow > exact("0.9")
        and agrees(middle_cos, 0, within=exact("1e-9"))
        and agrees(middle_sin, 1)
        and fast < -exact("0.9")
    )


@theorem
def the_power_curve_is_omega_zero_over_q_wide():
    """Where the swing takes half the most power it can, the two frequencies are gamma = omega0 / Q
    apart, and the power there is half of that at the natural frequency.
    """
    one, stiff, drag, force = (
        quantity("1 kg"),
        quantity("100 N/m"),
        quantity("2 kg/s"),
        quantity("1 N"),
    )
    nat = natural_frequency(one, stiff)
    low, high = power_edges(one, stiff, drag)
    top = power_taken(one, stiff, drag, force, nat)
    return (
        agrees(high - low, nat / quality_factor(one, stiff, drag))
        and agrees(power_taken(one, stiff, drag, force, low), top / 2)
        and agrees(power_taken(one, stiff, drag, force, high), top / 2)
    )


@theorem
def a_pushed_swing_that_has_settled_loses_what_the_push_gives():
    """In the end, the work of the push in a round is the work that drag takes, so the power that
    is taken is the mean of drag times speed squared, which for the swing of
    `driven_amplitude` is b omega^2 A^2 / 2.
    """
    one, stiff, drag, force = (
        quantity("1 kg"),
        quantity("100 N/m"),
        quantity("2 kg/s"),
        quantity("1 N"),
    )
    nat = natural_frequency(one, stiff)
    # The push and the speed are in step at the natural frequency, so the mean power is
    # F v / 2 = F (A omega) / 2.
    swing = driven_amplitude(one, stiff, drag, force, nat)
    return agrees(power_taken(one, stiff, drag, force, nat), force * swing * nat / 2)


@theorem
def the_shortcuts_refuse_swings_they_were_not_compared_with():
    """A swing with the critical damping or more never turns back, and one that turns back more
    than ten times was not followed, so `spring_energy_at_turn` refuses both. A push at ten
    times the natural frequency, or with a Q of 40, is refused by `steady_amplitude`.
    """
    one, stiff, reach = quantity("1 kg"), quantity("100 N/m"), quantity("10 cm")
    force, nat = quantity("1 N"), quantity("10 s^-1")
    return (
        not spring_energy_at_turn.applies(one, stiff, quantity("20 kg/s"), reach, 1)
        and not spring_energy_at_turn.applies(one, stiff, quantity("1 kg/s"), reach, 11)
        and not steady_amplitude.applies(one, stiff, quantity("0.25 kg/s"), force, nat)
        and not steady_amplitude.applies(one, stiff, quantity("5 kg/s"), force, 10 * nat)
    )
