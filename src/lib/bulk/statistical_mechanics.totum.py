"""How the behaviour of many particles follows from counting, in thermal equilibrium."""

from math import comb as _count

# Planck's constant, the speed of light, and Boltzmann's constant, which turns a
# temperature into an energy.
_constants = use("constants")
_counting = use("counting")
_h, _c, _k = _constants.planck, _constants.speed_of_light, _constants.boltzmann
_identical = use("identical_particles")
_isotopes = use("isotopes")


def boltzmann_ratio(energy_gap, temperature):
    """How much less likely a state is than one that lies lower by this energy."""
    return exp(-energy_gap / (_k * temperature))


def places(mass_, temperature):
    """How many free particles of this mass fit into a volume before they crowd each other.

    One for each cube of the wavelength that its heat gives a particle.
    """
    # One over the square of the thermal wavelength; cubed, by taking its root,
    # it is per volume.
    square = 2 * pi * mass_ * _k * temperature / _h**2
    return square * sqrt(square)


def parted(mass_, energy, temperature, states=1):
    """How many pairs stay apart for each that is bound, times the number per volume to meet.

    This is the balance of Saha: one * other / bound, where each is a number per volume. It is the
    same for an electron and an ion as for two nuclei. `energy` is what it takes to part them, and
    `states` counts those of both when free over those when bound. `mass_` is that of one on
    its own times the other over the mass of the bound pair, so nearly that of a light electron.
    """
    _counting.no_truth_values(states=states)
    return states * places(mass_, temperature) * boltzmann_ratio(energy, temperature)


def populations(levels, temperature):
    """The chance of each level. `levels` maps a name to its energy and its number of states."""
    # Each level weighs its Boltzmann factor once for each of its states; the
    # chances share 1.
    weights = {
        name: states * boltzmann_ratio(energy, temperature)
        for name, (energy, states) in levels.items()
    }
    total = sum(weights.values())
    return {name: weight / total for name, weight in weights.items()}


def mean_energy(levels, temperature):
    """The average energy of a system with these levels."""
    # Each level's energy, weighed by how likely it is.
    chances = populations(levels, temperature)
    return sum(chances[name] * energy for name, (energy, _) in levels.items())


@law
def boltzmann_distribution(chance_high, chance_low, energy_gap, temperature):
    """In equilibrium, a state is less likely the more energy it has."""
    return agrees(chance_high, chance_low * boltzmann_ratio(energy_gap, temperature))


def entropy_of_count(ways):
    """The entropy of a state that can come about in equally likely ways (Boltzmann)."""
    return _k * log(ways)


def entropy(chances):
    """The entropy of states with these chances. Every chance must be above zero (Gibbs)."""
    return -_k * sum(chance * log(chance) for chance in chances)


def mean_square_speed(mass_, temperature):
    """The average squared speed of a molecule: each direction holds kT/2 of energy."""
    return 3 * _k * temperature / mass_


def mean_speed(mass_, temperature):
    """The average speed of a molecule."""
    return sqrt(8 * _k * temperature / (pi * mass_))


def likeliest_speed(mass_, temperature):
    """The speed at which molecules are most common."""
    return sqrt(2 * _k * temperature / mass_)


def speed_density(speed, mass_, temperature):
    """The chance per unit of speed that a molecule moves at this speed (Maxwell)."""
    # The number of directions grows with the speed squared; the Boltzmann
    # factor shrinks it.
    spread = mass_ / (2 * _k * temperature)
    return 4 * pi * sqrt(spread / pi) ** 3 * speed**2 * exp(-spread * speed**2)


def mode_energy(frequency, temperature):
    """The average energy of one mode of light or sound, above its lowest state (Planck)."""
    # A mode holds whole quanta of h times its frequency, as bosons with no cost
    # to make them.
    quantum = _h * frequency
    return quantum * _identical.mean_occupation(quantum, 0 * quantum, temperature, fermions=False)


def blackbody(wavelength, temperature):
    """The power a black surface gives off, per area and per unit of wavelength (Planck)."""
    return 2 * pi * _c / wavelength**4 * mode_energy(_c / wavelength, temperature)


def peak_wavelength(temperature):
    """Where a blackbody is brightest (Wien). The constant is from CODATA 2022."""
    return quantity("2.897771955e-3 m K") / temperature


@law
def stefan_boltzmann(power, area, temperature):
    """A black surface gives off power in proportion to the fourth power of temperature."""
    return agrees(power, _constants.stefan_boltzmann * area * temperature**4)


def _quanta_at_equilibrium(level, average):
    """Count how 500 particles can share their quanta when each trade is reversible.

    A uniformly chosen particle gives one quantum to another uniformly chosen particle if the
    giver has one. Each trade between different states has the same probability as its reverse.
    All allocations can reach each other by moving one quantum at a time, and picking the same
    particle twice leaves the state as it was. So the allocations have a uniform stationary
    distribution, reached from any start. Count them by inserting 499 separators in the quanta.
    To fix the first particle's share, count the allocations of what is left to 499 particles.
    """
    _counting.no_truth_values(level=level, average=average)
    people = 500
    level, total = exact(level), people * exact(average)
    if level < 0 or total < 0 or level.denominator != 1 or total.denominator != 1:
        raise ChemError("the level and total energy must each be nonnegative whole quanta")
    if level > total:
        return exact(0)
    all_allocations = _count(int(total) + people - 1, people - 1)
    allocations_at_level = _count(int(total - level) + people - 2, people - 2)
    return exact(allocations_at_level) / all_allocations


@reduction(
    of=_quanta_at_equilibrium,
    tried=[(0, 1), (1, 1), (3, 1), (0, 4), (6, 4)],
    within=exact("0.03"),
)
def chance_of_quanta(level, average):
    """Particles that trade equal quanta at random settle to the Boltzmann distribution.

    Each quantum more is less likely by the same factor, whatever the particles started with.
    """
    _counting.no_truth_values(level=level)
    return (average / exact(1 + average)) ** level / (1 + average)


# Room temperature, the mass of a molecule of nitrogen made of two atoms of
# nitrogen-14, and a system with one low state and three states 0.05 eV above
# it.
_room = quantity("300 K")
_nitrogen = 2 * _isotopes.isotope(N, 14).mass
_levels = {"low": (quantity("0 eV"), 1), "high": (quantity("0.05 eV"), 3)}


@theorem
def two_levels_follow_the_distribution():
    """Each of the three high states is compared with the low one."""
    chances = populations(_levels, _room)
    return agrees(sum(chances.values()), 1) and boltzmann_distribution(
        chances["high"] / 3, chances["low"], quantity("0.05 eV"), _room
    )


@theorem
def random_trades_are_what_temperature_means():
    """The factor between levels is e^(-gap / kT), at the temperature with this average."""
    # At this temperature a mode with quanta of this size holds one quantum on
    # average.
    gap = quantity("0.02 eV")
    warm = gap / (_k * log(2))
    factor = chance_of_quanta(5, 1) / chance_of_quanta(4, 1)
    return agrees(mode_energy(gap / _h, warm) / gap, 1) and agrees(
        factor, boltzmann_ratio(gap, warm)
    )


@theorem
def thinly_spread_particles_all_follow_boltzmann():
    """Fermions and bosons in `identical_particles` both tend to this when states are sparse."""
    # A state 1 eV up at room temperature is very rarely filled.
    gap, level = quantity("1 eV"), quantity("0 eV")
    share = boltzmann_ratio(gap, _room)
    return all(
        abs(_identical.mean_occupation(gap, level, _room, fermions=kind) / share - 1)
        < exact("1e-16")
        for kind in (True, False)
    )


@theorem
def both_kinds_of_entropy_agree():
    """Gibbs's entropy of eight equal chances is Boltzmann's entropy of eight
    ways.
    """
    return agrees(entropy([exact("1/8")] * 8), entropy_of_count(8))


@theorem
def nitrogen_moves_at_about_480_metres_per_second():
    """At 300 K, a molecule of nitrogen in the air moves at 476 m/s on average,
    give or take 1.
    """
    return abs(mean_speed(_nitrogen, _room) - quantity("476 m/s")) < quantity("1 m/s")


@theorem
def the_likeliest_speed_is_the_peak():
    """Maxwell's spread of speeds is highest at the likeliest speed, and lower
    1% to either side.
    """
    peak = likeliest_speed(_nitrogen, _room)
    top = speed_density(peak, _nitrogen, _room)
    return all(
        speed_density(peak * exact(factor), _nitrogen, _room) < top for factor in ("0.99", "1.01")
    )


@theorem
def slow_modes_hold_kt_each():
    """Where quanta are small, the old classical answer returns."""
    # A radio wave at 1 MHz has quanta far smaller than kT at room temperature.
    energy = mode_energy(quantity("1 MHz"), _room)
    return abs(energy / (_k * _room) - 1) < exact("1e-6")


@theorem
def the_blackbody_peak_is_where_wien_says():
    """Planck's law is brightest at Wien's wavelength, and dimmer a thousandth
    to either side.
    """
    # The temperature of the surface of the Sun.
    hot = _constants.solar_effective_temperature
    peak = peak_wavelength(hot)
    top = blackbody(peak, hot)
    return all(blackbody(peak * exact(factor), hot) < top for factor in ("0.999", "1.001"))


@theorem
def adding_up_all_wavelengths_gives_stefan_boltzmann():
    """Add slices from 100 nm to 100 micrometres, each 3.5% wider than the last."""
    # Slices equal in the logarithm of the wavelength, each weighed at its
    # middle.
    hot, slices = _constants.solar_effective_temperature, 200
    step = log(1000) / slices
    widths = [quantity("100 nm") * exp((i + exact("1/2")) * step) for i in range(slices)]
    total = sum(blackbody(wavelength, hot) * wavelength * step for wavelength in widths)
    return abs(total / (_constants.stefan_boltzmann * hot**4) - 1) < exact("0.0001")


@theorem
def the_speeds_add_up_and_average_out():
    """Add slices of 10 m/s up to 4000 m/s, which hardly any molecule exceeds."""
    step = quantity("10 m/s")

    # The middle of each slice, and the chance of a speed in it.
    speeds = [(i + exact("1/2")) * step for i in range(400)]
    chances = [speed_density(speed, _nitrogen, _room) * step for speed in speeds]
    average = sum(s * c for s, c in zip(speeds, chances, strict=True))
    square = sum(s**2 * c for s, c in zip(speeds, chances, strict=True))
    tiny = exact("1e-6")
    return (
        abs(sum(chances) - 1) < tiny
        and abs(average / mean_speed(_nitrogen, _room) - 1) < exact("0.0001")
        and abs(square / mean_square_speed(_nitrogen, _room) - 1) < tiny
    )
