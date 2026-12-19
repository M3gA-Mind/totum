"""The universe as a whole, averaged over its largest scales.

`size` is how large distances between galaxies are, compared with today: 1 now, and smaller
in the past. The measured numbers depend on the standard model of cosmology, in which most
matter is dark and most energy is dark energy. Nobody knows what either one is. Planck's matter
and baryon parameters, today's expansion rate, and the redshift at last scattering carry
their measured bounds. Fixsen's background temperature gives the temperature of the glow today.
"""

_constants = use("constants")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_orbits = use("orbits")

# Where the measured numbers come from.
_PLANCK = use("sources").planck_2018_vi

# A megaparsec is a million parsecs.
parsec = _constants.parsec
megaparsec = 1_000_000 * parsec

# The rate of expansion today, the shares of matter and baryons, and the heat of the glow left
# from the beginning. The baryon density parameter is Omega_b h^2, for h = H0 / (100 km/s/Mpc).
hubble_constant = measured("67.4(5) km/s", _PLANCK) / megaparsec
matter_share = measured("0.315(7)", _PLANCK)
baryon_density_parameter = measured("0.02237(15)", _PLANCK)
last_scattering = measured("1089.92(25)", _PLANCK)
# Planck 2018 VI calculates this primordial helium fraction from nucleosynthesis.
primordial_helium_fraction = exact("0.2454")
background_temperature = measured("2.7255(6) K", "Fixsen, ApJ 707, 916 (2009)")


def expansion_rate(size, now=hubble_constant, matter=matter_share):
    """The rate at which distances grow, when the universe had this size (Friedmann).

    What is not matter is dark energy, which does not thin out as space grows. The formula
    leaves out radiation, which mattered only when `size` was below about 1/1000.
    """
    # Matter thins out as 1 / size^3, and dark energy not at all.
    return now * sqrt(matter / size**3 + 1 - matter)


def _after_radiation(rate, size):
    """Distances were over a hundredth of what they are today."""
    return size > exact("1/100")


@law(when=_after_radiation)
def friedmann(rate, size):
    """What fills the universe sets how fast it expands. Space on the whole is flat."""
    return agrees(rate, expansion_rate(size))


def _nearby(speed, distance):
    """The galaxy moves away at less than a tenth of the speed of light."""
    return speed * 10 < _c


@law(when=_nearby)
def hubble_law(speed, distance):
    """Galaxies move away from us in proportion to their distance.

    On average only: nearby galaxies also have motions of their own, of some hundreds of km/s.
    """
    return agrees(speed, hubble_constant * distance)


def redshift(size):
    """How much the light that left at that time has been stretched since then."""
    return 1 / size - 1


def temperature_at(size):
    """How hot the glow that fills the universe was."""
    # Light is stretched with space, so the glow cools as 1 / size.
    return background_temperature / size


def critical_density(rate):
    """The density at which space is flat."""
    # Friedmann's equation for flat space: H^2 = 8 pi G rho / 3.
    return 3 * rate**2 / (8 * pi * _constants.gravitational)


def age(size=1, now=hubble_constant, matter=matter_share):
    """The time since the beginning, when the universe had this size."""
    # Friedmann's equation for matter and dark energy, solved for the time.
    ratio = sqrt((1 - matter) / matter * size**3)
    return 2 * log(ratio + sqrt(ratio**2 + 1)) / (3 * now * sqrt(1 - matter))


# Planck's middle values without their errors, to compare formulas more sharply.
_middle = (quantity("67.4 km/s") / megaparsec, exact("0.315"))


@theorem
def the_universe_is_about_13_8_billion_years_old():
    """Planck gives 13.787 +- 0.020 billion years.

    Planck fits the expansion rate and the share of matter together. Here their errors count
    separately, and three times over, so the bounds are far wider than Planck's.
    """
    planck = quantity("13.787e9 yr")
    close = abs(age(1, *_middle) - planck) < quantity("0.02e9 yr")
    return agrees(age(), planck, within=quantity("3e9 yr")) and close


@theorem
def the_age_adds_up_from_the_expansion():
    """Growing by a small step takes the step over the size and the rate of expansion."""
    # Two sizes close together, around half of today's.
    step, size = exact("1e-9"), exact("1/2")
    passed = age(size + step, *_middle) - age(size - step, *_middle)
    expected = 2 * step / (size * expansion_rate(size, *_middle))
    return abs(passed / expected - 1) < exact("1e-12") and friedmann(hubble_constant, exact(1))


@theorem
def the_early_universe_needs_its_light_counted():
    """When atoms formed, distances were 1100 times smaller, and light still weighed a lot."""
    return not friedmann.applies(hubble_constant, exact("1/1100"))


@theorem
def a_galaxy_at_100_megaparsecs_leaves_at_6740_kilometres_per_second():
    """A galaxy 100 megaparsecs away leaves at 6740 km/s, as Hubble's law says.

    Faster than a tenth of light, the law is refused.
    """
    speed, away = quantity("6740 km/s"), 100 * megaparsec
    return hubble_law(speed, away) and not hubble_law.applies(quantity("1e5 km/s"), away)


@theorem
def flat_space_expands_at_its_own_escape_speed():
    """Take a ball of space at the critical density. Its edge just barely escapes."""
    # A rate of expansion close to today's, and a ball a megaparsec in radius.
    rate, radius = quantity("2.2e-18 s^-1"), megaparsec
    mass_ = critical_density(rate) * 4 * pi * radius**3 / 3
    return agrees(_orbits.escape_speed(_constants.gravitational * mass_, radius), rate * radius)


@theorem
def the_edge_of_expansion_is_its_own_schwarzschild_radius():
    """Where space recedes at light speed, the mass inside fits `curved_spacetime` exactly."""
    # A rate of expansion close to today's.
    rate = quantity("2.2e-18 s^-1")
    radius = _c / rate
    mass_ = critical_density(rate) * 4 * pi * radius**3 / 3
    return agrees(_curved.schwarzschild_radius(_constants.gravitational * mass_), radius)


@theorem
def space_holds_about_five_atoms_per_cubic_metre():
    """That is the critical density today, counted as hydrogen. Most of it is not atoms."""
    # Hydrogen atoms that would weigh as much as the critical density.
    atoms = critical_density(hubble_constant) / (mass(H) * _constants.dalton)
    return quantity("4.5 m^-3") < atoms < quantity("5.5 m^-3")


@theorem
def the_oldest_light_comes_from_a_glowing_gas():
    """It left when distances were 1090 times smaller, at about 2970 K."""
    size = exact("1/1090")
    return redshift(size) == 1089 and abs(temperature_at(size) - quantity("2971 K")) < quantity(
        "3 K"
    )
