"""Grains in a liquid, kicked about by its molecules: Brownian motion (Einstein, 1905).

Nobody can say where one grain goes next. But the same molecules that kick a grain also slow it
down, and so the spread of many grains follows from the friction and the temperature alone.
Einstein showed that this spread tells how many molecules there are.
"""

from math import comb as _choose

_boltzmann = use("constants").boltzmann
_calculus = use("calculus")
_counting = use("counting")
_probability = use("probability")
_statistical = use("statistical_mechanics")
_viscous = use("viscous_flow")


def friction(viscosity, radius):
    """The drag on a small ball in a liquid, for each unit of speed (Stokes)."""
    speed = quantity("1 m/s")
    return _viscous.slow_drag(viscosity, radius, speed) / speed


def spread_rate(temperature, friction_):
    """How fast grains spread out (the diffusion coefficient of Einstein)."""
    return _boltzmann * temperature / friction_


def mean_square(rate, time):
    """The average of the squared distance covered along one line."""
    return 2 * rate * time


def mean_distance_in_a_plane(mean_square_):
    """The average distance on a flat picture, from the mean square along one line.

    The two directions are independent, so the distance is spread as Rayleigh found.
    """
    return sqrt(pi / 2 * mean_square_)


def forgetting_time(mass_, friction_):
    """How long a grain keeps going the way that it was kicked."""
    return mass_ / friction_


def _long(spread, temperature, friction_, mass_, time):
    """The time is over a thousand times as long as a grain remembers its last push."""
    return time > 1000 * forgetting_time(mass_, friction_)


@law(
    when=_long,
    source="Einstein, Ann. Phys. 322, 549 (1905), doi:10.1002/andp.19053220806",
)
def brownian_motion(spread, temperature, friction_, mass_, time):
    """The mean square distance along a line is 2 kT * time / friction, for grains on their own."""
    return agrees(spread, mean_square(spread_rate(temperature, friction_), time))


def crowd(rate, place, time):
    """The chance per length to find a grain at a place, if it was at 0 at time 0."""
    width = 2 * mean_square(rate, time)
    return _calculus.exponential(-(place**2) / width) / _calculus.root(pi * width)


def _a_density_that_spreads(density, rate, place, time):
    """The density is a function of place and time, and the diffusion rate is above zero."""
    return callable(density) and rate > 0 * rate


@law(
    when=_a_density_that_spreads,
    source="Fick, Ann. Phys. 170, 59 (1855), doi:10.1002/andp.18551700105",
)
def diffusion_equation(density, rate, place, time):
    """Where grains are crowded they spread out: n_t = D n_xx (Fick)."""
    x, t = _calculus.variables(place, time, order=2)
    found = density(x, t)
    change = _calculus.derivative(found, 1).value
    return agrees(change, rate * _calculus.derivative(found, 0, 0).value)


def walk(steps):
    """The chance of each place after steps of size 1, each to the left or the right."""
    _counting.no_truth_values(steps=steps)
    return {2 * k - steps: exact(_choose(steps, k)) / 2**steps for k in range(steps + 1)}


# The viscosity of water, about 1 mPa s, and room temperature, 20 C.
_water, _warm = quantity("1 mPa s"), quantity("293.15 K")

# A grain 1 micrometre across, and the drag that the water puts on it.
_radius = quantity("0.5 um")
_grain = friction(_water, _radius)


@theorem
def kicks_and_friction_have_one_cause():
    """The argument of Einstein. Let a steady force pull on grains until nothing changes.

    `statistical_mechanics` says how they are then spread out. As many must drift along the
    force as spread back against it, at every place, and only one spread rate does that.
    """
    # A steady pull of 10 femtonewtons on each grain, as gravity or a
    # field might give.
    force = quantity("10 fN")

    def density(x):
        """How crowded the grains are at `x`, up to a fixed factor:
        e^(force x / kT).
        """
        return _calculus.exponential(x * (force / (_boltzmann * _warm)))

    def balanced_at(place):
        """Whether the crowd is as Boltzmann says, and drift equals spread."""
        here = density(place)
        away = _statistical.boltzmann_ratio(-force * place, _warm)

        # Grains drift along the force at its speed against friction, and
        # diffuse back down the slope of the crowd.
        drift = here * force / _grain
        back = spread_rate(_warm, _grain) * _calculus.slope(density, place)
        return agrees(here, away) and agrees(drift, back)

    return all(balanced_at(quantity(x)) for x in ("0 um", "0.3 um", "2 um"))


@theorem
def the_cloud_solves_the_diffusion_equation():
    """A cloud that starts at one point and widens as a bell curve obeys
    Fick's equation.

    It is checked at places from the middle to 5 um out, after 1 and
    30 seconds.
    """
    rate = spread_rate(_warm, _grain)

    def holds(place, time):
        """Whether the cloud obeys the diffusion equation here and then."""
        return diffusion_equation(
            lambda x, t: crowd(rate, x, t), rate, quantity(place), quantity(time)
        )

    return all(holds(x, t) for x in ("0 um", "1 um", "5 um") for t in ("1 s", "30 s"))


@theorem
def the_cloud_solves_the_diffusion_equation_everywhere():
    """For every positive spread rate and time, a Gaussian with any fixed positive normalization
    satisfies Fick's equation at every place.

    The normalization 1 / sqrt(pi) gives the heat kernel used by `crowd`. The proof
    keeps it arbitrary and fixed while differentiating place and time. It checks the
    differential equation on the line for positive time.
    """
    rate = unknown("rate", "m^2/s", above=0)
    place = unknown("place", "m")
    time = unknown("time", "s", above=0)
    normalization = unknown("normalization", above=0)
    width = 4 * rate * time
    density = normalization * exp(-(place**2) / width) / sqrt(width)
    return show(partial(density, time) == rate * partial(partial(density, place), place))


@theorem
def blind_steps_go_as_far_as_the_root_of_their_number():
    """Every path of up to 400 steps is counted, exactly. The mean square is the number."""

    def holds(steps):
        """Whether the chances add to one, and the mean square is `steps`."""
        chances = walk(steps)
        return _probability.chances_add_to_one(chances) and (
            sum(p * x**2 for x, p in chances.items()) == steps
        )

    return all(holds(steps) for steps in (1, 2, 10, 400))


@theorem
def many_blind_steps_make_the_same_cloud():
    """With D = 1/2, a place holds twice the density, as a walk only reaches every other one."""
    chances = walk(400)

    # A step of size 1 in each unit of time spreads like D = 1/2, since
    # the mean square is 2 D t.
    cloud = {x: 2 * crowd(exact("1/2"), exact(x), exact(400)) for x in (0, 10, 20, 40)}
    return all(abs(chances[x] / p - 1) < exact("0.003") for x, p in cloud.items())


@theorem
def a_micrometre_grain_moves_about_a_micrometre_in_a_second():
    """This is why it can be seen in a microscope at all."""
    spread = mean_square(spread_rate(_warm, _grain), quantity("1 s"))

    # The mass of the grain: a ball of a material at 1.2 g/cm^3, a
    # little denser than water.
    weight = quantity("1.2 g/cm^3") * 4 * pi / 3 * _radius**3
    return brownian_motion(spread, _warm, _grain, weight, quantity("1 s")) and quantity(
        "0.9 um"
    ) < sqrt(spread) < quantity("1 um")


@theorem
def over_very_short_times_the_rule_does_not_hold():
    """A grain this small forgets a push within a tenth of a microsecond."""
    weight = quantity("1.2 g/cm^3") * 4 * pi / 3 * _radius**3
    return forgetting_time(weight, _grain) < quantity("0.1 us") and not brownian_motion.applies(
        quantity("0 m^2"), _warm, _grain, weight, quantity("1 us")
    )


@theorem
def the_average_distance_in_a_plane_is_what_rayleigh_found():
    """Add up distance times chance over rings, for a mean square of 1 in each direction."""

    def ring(r):
        """Distance r times the chance per length of r, which Rayleigh found."""
        return r**2 * _calculus.exponential(-(r**2) / 2)

    # Beyond 8, the rings hold less than 10 * e^-32.
    added = _calculus.integral(ring, exact(0), exact(8), pieces=32, order=12)
    return abs(added - mean_distance_in_a_plane(exact(1))) < exact("1e-6")


@theorem
def a_density_is_a_function_and_the_rate_is_above_zero():
    """A rate of nothing, and a density that is a number, are refused."""
    density = lambda x, t: x  # noqa: E731
    one = exact(1)
    return diffusion_equation.applies(density, one, one, one) and not any(
        (
            diffusion_equation.applies(density, 0 * one, one, one),
            diffusion_equation.applies(density, -one, one, one),
            diffusion_equation.applies(one, one, one, one),
        )
    )
