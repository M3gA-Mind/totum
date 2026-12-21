"""Tidal friction: how long tides take, and what the delay does to a moon and its planet.

The sea does not rise at once under the Moon. It lags, and the bulge that the Earth carries is a
little ahead of the Moon. The Moon pulls that bulge back, and the bulge pulls the Moon forwards. So
the Moon gains turning and moves out, and the Earth loses exactly as much and spins slower. `tides`
says where this ends. This program says how long it takes.

The model is the simplest that has a delay: a tide that lags by a fixed angle, so that the torque is
proportional to `k2 / Q`. `k2` is the Love number, how much a body rises under a tide, and `Q` is
2 pi times the energy of a tide over what it loses in one round (so a small Q is much
friction). Only their ratio shows, and it is taken from measurement and not from a theory of the
seas. The Moon's own Q has been measured to hardly change with the period of the tide (the exponent
is -0.19 +- 0.13, Williams et al., J. Geophys. Res. 106, 27933, 2001), which is why Q is kept fixed
here and not the time lag.

`recession_rate` is the speed at which a moon moves out, `moon_distance` follows it for any time,
`days_lengthen` is the same loss as seen by the Earth, and `locking_time` is how long a moon takes
to turn one face to its planet. The orbit is a circle and the planet's spin is not tilted, so the
Sun's tide on the Earth is not here.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_orbits = use("orbits")
_simulation = use("simulation")
_system = use("solar_system")
_tides = use("tides")

_gravity = _constants.gravitational
_earth, _moon, _sun = _orbits.earth, _system.moon, _orbits.sun

# The tidal model uses the central inertia as a fixed input.
_hard_to_turn = middle(_constants.earth_moment_of_inertia)
_sidereal_day = _constants.earth_sidereal_day
# Love number: IERS conventions numerical standards,
# https://hpiers.obspm.fr/eop-pc/models/constants.html (IAG 1999).
solid_love_number = exact("0.3")

_day, _year = quantity("1 day"), quantity("1 yr")
_century = quantity("100 yr")
_arcsecond = _constants.arcsecond


def _distance_is_far(love_over_q, half_length):
    """The friction is above zero and the distance is at least 10 times the radius of the Earth."""
    return love_over_q > 0 and half_length >= 10 * _earth.radius


def _month(half_length):
    """The turning of the Moon's orbit as an angle per time, from Kepler's third law."""
    return sqrt((_earth.pull + _moon.pull) / half_length**3)


def _tide_rate(love_over_q, half_length):
    """The speed at which the Moon moves out, from the bulge that the Moon pulls on."""
    # The bulge leads by an angle of about 1 / Q, so the Moon is pulled with a force that falls off
    # as (R / a)^5. It adds 3 k2 / Q (m / M) (R / a)^5 times the speed of the orbit.
    size = 3 * love_over_q * _moon.pull / _earth.pull * (_earth.radius / half_length) ** 5
    return middle(size * _month(half_length) * half_length)


def _lag_range(speed, love_over_q, half_length):
    """The friction is above zero and the moon is at least 10 radii of the planet away."""
    return _distance_is_far(love_over_q, half_length)


@law(
    when=_lag_range,
    source=(
        "Broz et al., Observed tidal evolution of Kleopatra's outer satellite, Astron. "
        "Astrophys. 657 (2022), doi:10.1051/0004-6361/202142055, arXiv:2110.12702, Eq. "
        "2: the tidal torque over angular momentum is (3/2)(k2/Q) G m2^2 R1^5 a^-6 [m1 "
        "m2/(m1 + m2)]^-1 [G(m1 + m2) a]^(-1/2) (the paper takes it from de Pater and "
        "Lissauer, 2010); with L = mu sqrt(G(m1 + m2) a) for a circular orbit, da/dt = "
        "2 a Gamma/L gives the law for a moon of small mass m2 = m"
    ),
)
def lagging_tide_moves_a_moon_out(speed, love_over_q, half_length):
    """A moon moves out at `3 k2/Q (m/M) (R/a)^5 n a`, because the bulge of its planet lags.

    The planet turns faster than the moon circles it, and its bulge leads the moon. The speed falls
    off as a to the -11/2. `love_over_q` is k2 / Q of the planet, and `half_length` is the distance
    of the moon, from at least 10 radii out. Approximate: a circular orbit, in the plane of the
    equator, and a bulge that lags by a fixed angle at every tide.
    """
    return agrees(speed, _tide_rate(love_over_q, half_length))


def recession_rate(love_over_q, half_length):
    """How fast the Moon moves out, by `lagging_tide_moves_a_moon_out`, and refused outside it."""
    if not _distance_is_far(love_over_q, half_length):
        raise ChemError(
            "the lag needs k2/Q above zero and a distance of 10 radii or more, "
            f"not {love_over_q} at {half_length}"
        )
    return _tide_rate(love_over_q, half_length)


def love_over_q_for(rate, half_length):
    """The k2 / Q that makes the Moon move out this fast, at this distance."""
    return rate / _tide_rate(1, half_length)


def _grows_by_one_over_distance(love_over_q, half_length, time):
    """The Moon is at least 10 radii of the Earth out, at the start and at the end."""
    if not _distance_is_far(love_over_q, half_length):
        return False
    share = 1 + exact("13/2") * time * _tide_rate(love_over_q, half_length) / half_length
    return middle(share) > 0 and share >= exp(log(10 * _earth.radius / half_length) * exact("13/2"))


def _follow_the_distance(love_over_q, half_length, time):
    """Move the Moon out in 200 small steps in time, forwards or back, at the rate of the lag."""
    steps = 200

    def rule(state):
        """How fast the distance changes."""
        return (_tide_rate(love_over_q, state[0]),)

    states = _simulation.follow(rule, (half_length,), time / steps, steps)
    return states[-1][0]


@reduction(
    of=_follow_the_distance,
    when=_grows_by_one_over_distance,
    tried=[
        (exact("0.0255"), _moon.half_length, quantity("1e9 yr")),
        (exact("0.0255"), _moon.half_length, quantity("-1e9 yr")),
        (exact("0.0255"), _moon.half_length, quantity("-1.4e9 yr")),
        (exact("0.0012"), _moon.half_length / 2, quantity("4.5e9 yr")),
    ],
    within=exact("1e-06"),
)
def moon_distance(love_over_q, half_length, time):
    """How far the Moon is after this time (before now if it is below zero), at a steady k2 / Q.

    Since da/dt is proportional to a to the -11/2, a to the 13/2 grows at a steady rate:
    `a^(13/2) = a0^(13/2) + 13/2 C time`.
    """
    share = 1 + exact("13/2") * time * _tide_rate(love_over_q, half_length) / half_length
    return half_length * exp(log(share) * 2 / 13)


def time_at_distance(love_over_q, half_length, other):
    """How long ago the Moon was at `other`, if k2 / Q had always been this (negative if later)."""
    far = exp(log(other / half_length) * exact("13/2"))
    return exact("2/13") * half_length / _tide_rate(love_over_q, half_length) * (far - 1)


def orbit_turning(half_length):
    """The turning of the Moon's orbit, which the pair swap with the spin of the Earth."""
    both = _earth.pull + _moon.pull
    return _earth.pull * _moon.pull / (_gravity * both) * sqrt(both * half_length)


def days_lengthen(love_over_q, half_length):
    """How much longer each century makes the day, if the Moon alone raises the tide.

    The Earth loses the turning that the orbit of the Moon gains, so that
    `I d(spin) / dt = - d(orbit turning) / dt`.
    """
    # The orbit gains 1 / 2a of its turning for each length that it grows by.
    gain = orbit_turning(half_length) / (2 * half_length) * _tide_rate(love_over_q, half_length)
    spin = 2 * pi / _sidereal_day
    return middle(_day * gain / (_hard_to_turn * spin) * _century)


def tide_torque(love_over_q, pull, radius, half_length):
    """The torque of a tide that lags, on the body that is raised: `3/2 k2/Q G m^2 R^5 / a^6`.

    `pull` is that of the body that raises it. Nothing else is needed to find how fast the Moon
    moves out, or how fast the body is brought to a halt.
    """
    return middle(3 * love_over_q * pull**2 * radius**5 / (2 * _gravity * half_length**6))


def locking_time(love_over_q, pull, radius, inertia, spin, half_length):
    """How long a steady tide torque takes to stop a body turning at `spin` against its orbit.

    The torque of a lag of fixed angle does not depend on how fast the body turns, so the time is
    its turning over the torque. It uses the distance now. Closer in, as the Moon was, it is
    shorter.
    """
    return middle(inertia * spin / tide_torque(love_over_q, pull, radius, half_length))


# The Moon is a rock with a core, and for the tide of one month its Q is 37 (+6, -4); its Love
# number is 0.0300 in the same model (Williams, Boggs, Yoder, Ratcliff and Dickey, J. Geophys. Res.
# 106, 27933, 2001, https://www.physics.umd.edu/nglr/). The polar moment is 0.3944 of the mass and
# the radius squared. Q is taken at the top of its range, which makes the Moon take longer to lock.
_moon_love = exact("0.0300")
_moon_q_most = exact(43)
_moon_inertia = exact("0.3944") * _moon.pull / _gravity * _moon.radius**2

# The distance of the Moon grows by 3.82 +- 0.07 cm a year: the time that light takes to go there
# and back grows by 0.255 +- 0.005 ns a year (Dickey et al., Science 265, 482, 1994). It was read in
# Sanchez Munoz et al., which quotes it, because the review itself was not available.
moon_speed = measured("3.82(7) cm/yr", "dickey-1994")

# The tidal acceleration of the Moon, from laser ranging, and what Stephenson, Morrison and
# Hohenkerk (Proc. R. Soc. A 472, 20160404, 2016,
# https://pmc.ncbi.nlm.nih.gov/articles/PMC5247521/) found from eclipses: the day grows by 1.78 +-
# 0.03 ms a century. Tides alone predict 2.3 +- 0.1.
moon_acceleration = measured("25.82(3)", "stephenson-2016") * _arcsecond / _century**2
day_growth = measured("1.78(3) ms", "stephenson-2016")
day_growth_by_tides = measured("2.3(1) ms", "stephenson-2016")
spin_rate_by_tides = measured("-6.2(4)e-22 s^-2", "stephenson-2016")
spin_rate_not_by_tides = measured("1.5(4)e-22 s^-2", "stephenson-2016")

# The Moon has been there at least as long as its oldest zircon, which formed 4335 million years
# ago (Barboni et al., Sci. Adv. 3, e1602365, 2017,
# https://pmc.ncbi.nlm.nih.gov/articles/PMC5226643).
moon_age_least = quantity("4335e6 yr")

# What Rubincam, Tidal Friction in the Earth-Moon System and Laplace Planes: Darwin Redux, wrote
# (NASA, https://ntrs.nasa.gov/citations/20150022462): if the oceans kept their friction of today,
# the Moon would have been at the Earth 1.5e9 years ago. He quotes the same for Lambeck (1980) and
# Bills and Ray (1999). He quotes Ross and Schubert (1989) for the solid Earth: a lag of 0.004
# radians, which is not measured but taken for a model. Rubincam gives no error, so one unit of the
# last digit is taken as the standard uncertainty of the 1.5.
# Rubincam (NASA, 2015), quoting Lambeck and Bills and Ray
earlier_than_this = measured("1.5(1)e9 yr", "rubincam-2015")
solid_lag = exact("0.004")

# The k2 / Q of the Earth, from what laser ranging sees.
earth_love_over_q = love_over_q_for(moon_speed, _moon.half_length)


def _earth_spin():
    """How fast the Earth turns now, as an angle per time."""
    return 2 * pi / _sidereal_day


def _the_pair(love_over_q, time, steps):
    """Let the Earth and Moon swap turning for a time, in steps, and give each state on the way.

    A state is the distance of the Moon and the spin of the Earth. The Earth must turn faster than
    the Moon circles, or the lag would be in the other direction.
    """

    def rule(state):
        """How fast the distance and the spin change."""
        half_length, spin = state
        if not spin > _month(half_length):
            raise ChemError("the Earth turns slower than the Moon circles, so the lag reverses")
        rate = _tide_rate(love_over_q, half_length)
        return rate, middle(-orbit_turning(half_length) / (2 * half_length) * rate / _hard_to_turn)

    return _simulation.follow(rule, (_moon.half_length, _earth_spin()), time / steps, steps)


def _turning(state):
    """The turning of the Earth and of the orbit, together."""
    return middle(_hard_to_turn * state[1] + orbit_turning(state[0]))


def _energy(state):
    """The energy of the Earth's spin and of the orbit."""
    return middle(
        _hard_to_turn * state[1] ** 2 / 2 - _earth.pull * _moon.pull / (2 * _gravity * state[0])
    )


@theorem
def the_pace_falls_as_the_distance_to_the_11_halves():
    """Twice as far, the Moon moves out 2^(11/2) times slower: the squares differ by 2^11 = 2048.

    Only the square root of the pull over the distance cubed is not exact, and it is rounded to far
    better than a billionth."""
    near, far = (recession_rate(exact("0.0255"), k * _moon.half_length) for k in (1, 2))
    return abs((near / far) ** 2 / 2048 - 1) < exact("1e-9")


@theorem
def the_earth_has_a_q_of_12_when_its_k2_is_0_3():
    """The recession of 3.82 cm a year needs k2 / Q = 0.0254, and so Q = 11.8 (to within 0.7) if k2
    = 0.3.

    That is the Q of the Earth for the tide of the Moon, with the sea and the solid Earth together.
    It is the delay of the whole of the bulge, as one number.
    """
    q = solid_love_number / earth_love_over_q
    return agrees(q, 12)


@theorem
def the_acceleration_of_the_moon_gives_the_same_recession():
    """Laser ranging measures how the month shortens, `n-dot`, and the distance goes as n^(-2/3).

    So `a-dot = -2/3 a n-dot / n`. The tidal acceleration from the eclipses paper, 25.82 +- 0.03
    arcsec per century squared, gives the 3.82 +- 0.07 cm a year that was found from the time that
    light takes. Both come from the same experiment, in different years, and neither is the model.
    """
    month = _month(_moon.half_length)
    speed = exact("2/3") * _moon.half_length * moon_acceleration / month
    return agrees(speed, moon_speed)


@theorem
def the_lag_that_gives_the_recession_gives_the_day_2_point_1_ms_longer_each_century():
    """The Moon alone makes the day 2.1 ms longer. The tides together make it 2.3 +- 0.1 ms longer.

    The Sun raises a tide too, and the torque goes as the square of the height of a tide. With the
    same Q, the Sun's tide (45 to 47 hundredths of the Moon's, from `tides`) would add a fifth of
    the Moon's and give 2.5 ms. The measured 2.3 lies between the two: the Sun's tide takes some of
    the turning, but less than the same Q would give. The Sun's tide is raised on a sea that is
    nearly in step with it, and this program does not say why it takes less.
    """
    moon = days_lengthen(earth_love_over_q, _moon.half_length)
    by_sun = _tides.sea_rise(_sun.pull, quantity("1 au"), _earth.pull, _earth.radius)
    by_moon = _tides.sea_rise(_moon.pull, _moon.half_length, _earth.pull, _earth.radius)
    both = moon * (1 + (by_sun / by_moon) ** 2)
    total = middle(day_growth_by_tides)
    return quantity("2.0 ms") < moon < total < both


@theorem
def the_same_torque_stops_the_moon_and_speeds_the_orbit():
    """The torque on the Earth, 3/2 k2/Q G m^2 R^5 / a^6, equals the turning that the orbit gains.

    It follows from the rate of recession and the turning of a circle, without any other number.
    """
    gain = orbit_turning(_moon.half_length) / (2 * _moon.half_length)
    gain *= recession_rate(earth_love_over_q, _moon.half_length)
    torque = tide_torque(earth_love_over_q, _moon.pull, _earth.radius, _moon.half_length)
    return agrees(gain, torque)


@theorem
def the_pair_keeps_its_turning_and_loses_energy():
    """The Earth's spin and the orbit of the Moon swap turning, and the sum stays. Energy falls.

    A thousand years, a million, and a billion are followed in steps. In each one, the turning of
    the Earth and the orbit together stays within a hundred-millionth, and the energy of both
    falls with every step. That is friction: it takes away the energy and leaves the turning.
    """
    for time in (quantity("1e3 yr"), quantity("1e6 yr"), quantity("1e9 yr")):
        states = _the_pair(earth_love_over_q, time, 20)
        start = _turning(states[0])
        kept = all(abs(_turning(x) / start - 1) < exact("1e-8") for x in states)
        falls = all(_energy(states[i + 1]) < _energy(states[i]) for i in range(len(states) - 1))
        if not (kept and falls):
            return False
    return True


@theorem
def the_pair_gives_the_same_day_as_the_formula_in_a_century():
    """A century of steps leaves the same growth of the day as `days_lengthen`.

    The day is 2 pi over the spin, and it is the sidereal day here. It is longer by 2.1 ms in the
    century (the mean solar day is as much longer in the same ratio). The two agree to a millionth
    of the change, which is what four steps of the method leave.
    """
    states = _the_pair(earth_love_over_q, quantity("1 yr") * 100, 4)
    day = 2 * pi / states[-1][1]
    formula = days_lengthen(earth_love_over_q, _moon.half_length) * _sidereal_day / _day
    return abs(day - _sidereal_day - formula) < formula * exact("1e-6")


@theorem
def the_lagging_tide_law_holds_for_the_moon_and_is_refused_close_in():
    """The law holds at the distance of the Moon, and is not applied at 5 radii of the Earth."""
    k = earth_love_over_q
    speed = recession_rate(k, _moon.half_length)
    return lagging_tide_moves_a_moon_out(speed, k, _moon.half_length) and not (
        lagging_tide_moves_a_moon_out.applies(speed, k, 5 * _earth.radius)
    )


@theorem
def at_the_friction_of_today_the_moon_was_at_the_earth_1_5_billion_years_ago():
    """Follow the Moon back with the k2 / Q that laser ranging sees now, until it touches the Earth.

    It takes 1.55 billion years, as the sea has been. Rubincam writes 1.5e9 years, from Lambeck and
    from Bills and Ray. This is the same time found from the same rate, by another route: nobody
    is shown to be right by it, and only the model is held to what it says. How close is close
    enough: 0.35e9 years, which is the bound of 1.5e9 from the unit of its last digit (0.3) and the
    half unit that rounding to two digits can hide (0.05).
    """
    since = -time_at_distance(earth_love_over_q, _moon.half_length, _earth.radius)
    return agrees(since, earlier_than_this, within=quantity("0.35e9 yr"))


@theorem
def the_moon_is_older_than_that_so_the_friction_of_today_is_not_that_of_all_time():
    """The oldest zircon of the Moon is 4335 million years old, which is 2.8 times longer.

    The Moon was not at the Earth then. The turning that goes into the orbit is the sum of k2 / Q
    over time, so the friction that took the Moon out was on average less than 36% of today's, if it
    started at the Earth, and less than half of today's in any case. The model does not say why.
    The oceans are the large part of today's friction (see the next claim), and they are
    anomalously high: the shape of the sea basins decides, and it changes as continents move.
    """
    since = -time_at_distance(earth_love_over_q, _moon.half_length, _earth.radius)
    return middle(since) * 2 < moon_age_least and middle(since) / moon_age_least < exact("1/2")


@theorem
def rock_alone_would_give_one_twentieth_of_the_friction_of_today():
    """A lag of 0.004 radians and k2 = 0.3 give k2 / Q = 0.0012, and the ocean makes up the rest.

    The lag is that of the solid Earth in a model (Ross and Schubert, 1989, as Rubincam quotes it),
    and not a measurement. It is a model of the Earth, so this says what the sea must do, if the
    model is right. For a small lag, k2 / Q is k2 times the lag.
    """
    rock = solid_love_number * solid_lag
    return middle(rock / earth_love_over_q) < exact("1/10") and middle(rock / earth_love_over_q) > 0


@theorem
def the_day_grows_by_less_than_the_tides_give_and_the_rest_is_not_tidal():
    """The day lengthens by 1.78 +- 0.03 ms a century, and the tides alone give 2.3 +- 0.1.

    The two differ by more than their errors, at three standard uncertainties each (1.87 against
    1.99). The Earth turns faster than tides alone would let it: Stephenson and others find a
    push of +1.5 +- 0.4 in 1e-22 radians per second squared, which is not zero at the same bounds.
    They put it down to the Earth rising after the ice of the last glaciation (it changes the
    shape of the Earth, and with it how hard it is to turn), and to turning exchanged with the core.
    This program has neither, and does not claim to show it. The tides alone are in
    `the_lag_that_gives_the_recession_gives_the_day_2_point_1_ms_longer_each_century`.
    """
    return (
        day_growth.most < day_growth_by_tides.least
        and spin_rate_not_by_tides.least > 0
        and spin_rate_by_tides.most < 0
    )


@theorem
def the_moon_locked_to_the_earth_within_a_tenth_of_its_age():
    """The Moon turns one face to the Earth. At its own Q of 37 (+6 -4) the lock took about 0.22
    Gyr, under a tenth of the Moon's age.

    The time is its turning over the torque of the Earth's tide on it. The turning is the most that
    the Moon could have had, where its equator would fly apart, which makes the time the longest.
    The Q is the largest of its range, the distance is that of now, which is the farthest it has
    been, and the Moon is a sphere here. So the time is an upper bound for this model. Williams and
    others fit the Moon's Q at one month, and it changes so slowly with the period that the Q of a
    faster spin is no smaller than the Q at its range by much.
    """
    spin = sqrt(_moon.pull / _moon.radius**3)
    k = _moon_love / _moon_q_most
    lock = locking_time(k, _earth.pull, _moon.radius, _moon_inertia, spin, _moon.half_length)
    return lock < moon_age_least / 10 and lock > _year * 10**6


@theorem
def the_formula_for_the_distance_is_refused_once_the_moon_would_be_inside_the_earth():
    """Back 1.55 billion years the Moon would have gone through the Earth, so the formula stops."""
    k, now = earth_love_over_q, _moon.half_length
    return moon_distance.applies(k, now, quantity("-1.4e9 yr")) and not moon_distance.applies(
        k, now, quantity("-1.55e9 yr")
    )
