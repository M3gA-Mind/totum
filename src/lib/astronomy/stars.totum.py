"""Stars: how bright, how hot, how long they last, and what they leave behind."""

from totum import *

_constants = use("constants")
_c, _gravitational = _constants.speed_of_light, _constants.gravitational
_binding = use("binding")
_interiors = use("star_interiors")
_isotopes = use("isotopes")
_orbits = use("orbits")
_particles = use("particles")
_statistical = use("statistical_mechanics")

sun = _orbits.sun
solar_mass = sun.pull / _gravitational


def brightness(radius, temperature):
    """The power a star gives off, as a blackbody."""
    return 4 * pi * radius**2 * _constants.stefan_boltzmann * temperature**4


@law
def star_is_a_blackbody(power, radius, temperature):
    """A star shines about as a black surface of its size and temperature would.

    Approximate: within 1%, because a star's temperature is defined to make this fit.
    """
    expected = brightness(radius, temperature)
    return abs(power - expected) < expected / 100


def brightness_at(power, distance):
    """The power per area that arrives at a distance."""
    if not distance > quantity("0 m"):
        raise ChemError(f"light arrives at a distance above zero, not at {distance}")
    return power / (4 * pi * distance**2)


def planet_temperature(star, distance, reflected_share):
    """How warm a fast-turning planet without an atmosphere would be, on average."""
    absorbed = brightness_at(star.brightness, distance) * (1 - reflected_share) / 4
    return sqrt(sqrt(absorbed / _constants.stefan_boltzmann))


def fusion_energy():
    """The energy freed when four hydrogen atoms become one of helium.

    Each starts and ends as a neutral atom, so this counts the electrons and positrons that
    meet. Neutrinos carry off a few percent.
    """
    return _binding.energy_released([_isotopes.isotope(H, 1)] * 4, [_isotopes.isotope(He, 4)])


def lifetime(mass_, power, burned_share):
    """How long a star can shine on a share of its mass, taken as hydrogen."""
    per_mass = fusion_energy() / (4 * _isotopes.isotope(H, 1).mass)
    return mass_ * burned_share * per_mass / power


def white_dwarf_limit(nucleons_per_electron=2):
    """The largest mass that cold electrons can hold up (Chandrasekhar).

    `nucleons_per_electron` is the mass of an atom in daltons for each of its electrons. It is 2 for
    carbon, exactly, and close to that for helium and oxygen.

    Exclusion keeps electrons apart, until they move near the speed of light. Their pressure then
    grows as density to the power 4/3, and `star_interiors` builds such a star.
    """
    planck_mass = sqrt(_constants.reduced_planck * _c / _gravitational)
    per_electron = nucleons_per_electron * _constants.dalton
    return _interiors.ball(3).mass * sqrt(3 * pi) / 2 * planck_mass**3 / per_electron**2


@law
def white_dwarfs_stay_below_the_limit(mass_):
    """A white dwarf of helium, carbon, or oxygen is lighter than about 1.46 suns.

    Above that it collapses or explodes. Fast spin can shift the limit a little.
    """
    return mass_ < white_dwarf_limit()


@theorem
def the_sun_shines_as_a_blackbody():
    return star_is_a_blackbody(sun.brightness, sun.radius, sun.temperature)


@theorem
def sirius_is_about_25_times_brighter():
    """Measured: 1.7144 solar radii, 9845 K, and 24.74 +- 0.70 times the Sun's power."""
    radius = exact("1.7144") * sun.radius
    share = brightness(radius, quantity("9845 K")) / sun.brightness
    return abs(share - exact("24.74")) < exact("0.70")


@theorem
def the_sun_is_brightest_in_green_light():
    """From the peak that `statistical_mechanics` gives for a blackbody."""
    peak = _statistical.peak_wavelength(sun.temperature)
    return quantity("500 nm") < peak < quantity("505 nm") and _statistical.stefan_boltzmann(
        brightness(sun.radius, sun.temperature), 4 * pi * sun.radius**2, sun.temperature
    )


@theorem
def sunlight_brings_1361_watts_per_square_metre():
    flux = brightness_at(sun.brightness, quantity("1 au"))
    return abs(flux - quantity("1361 W/m^2")) < quantity("1 W/m^2")


@theorem
def without_its_air_the_earth_would_be_frozen():
    """It reflects about 30% of sunlight. Air keeps the surface about 33 degrees warmer."""
    found = planet_temperature(sun, quantity("1 au"), exact("0.3"))
    return abs(found - quantity("255 K")) < quantity("1 K")


@theorem
def fusing_hydrogen_frees_26_73_megaelectronvolts():
    return abs(fusion_energy() - quantity("26.73 MeV")) < quantity("0.01 MeV")


@theorem
def the_sun_lasts_about_ten_billion_years():
    """It burns about a tenth of its mass while it shines steadily."""
    years = lifetime(solar_mass, sun.brightness, exact("0.1"))
    return quantity("9e9 yr") < years < quantity("11e9 yr")


@theorem
def white_dwarfs_end_at_about_1_46_suns():
    """Sirius B, the nearest one, has 1.018 solar masses."""
    limit = white_dwarf_limit() / solar_mass
    return abs(limit - exact("1.456")) < exact("0.001") and white_dwarfs_stay_below_the_limit(
        exact("1.018") * solar_mass
    )


@theorem
def a_star_twice_as_bright_would_be_hotter_or_larger():
    return not star_is_a_blackbody(2 * sun.brightness, sun.radius, sun.temperature)
