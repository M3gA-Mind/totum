"""The constants of nature.

The speed of light, the Planck constant, the elementary charge, and the Boltzmann and Avogadro
constants are exact: they define the SI units. Other values are measured, follow from these, or are
fixed by convention. The Earth radii here keep their distinct meanings: mean, equatorial and polar
radii from JPL or NASA, the WGS 84 ellipsoid, and the reference sphere used by IGRF.
The rotation references give the conventional sidereal day, the WGS 84 angular velocity,
and the measured axial moment of inertia. CODATA values also serve as published references for
atomic units, scattering, and magnetic resonance.
"""

# The nominal solar effective temperature, exact by convention (IAU 2015 Resolution B3).
solar_effective_temperature = quantity("5772 K")

# A half circle holds this many arcseconds. A parsec uses the small-angle convention.
_arcseconds_in_half_circle = 648000
arcsecond = pi / _arcseconds_in_half_circle
parsec = _arcseconds_in_half_circle / pi * quantity("1 au")

# Where the measured constants below come from.
_CODATA = use("sources").codata_2022

# The five constants that define the SI units: exact, by definition.
speed_of_light = quantity("299792458 m/s")
planck = quantity("6.62607015e-34 J s")
elementary_charge = quantity("1.602176634e-19 C")
boltzmann = quantity("1.380649e-23 J/K")
avogadro = quantity("6.02214076e23 mol^-1")

# Constants that follow from the exact ones, so they are exact too.
# The gas constant is Boltzmann's constant for a mole, 6.02214076e23 particles.
# The Faraday constant is the charge on a mole of electrons.
gas_constant = avogadro * boltzmann
faraday = avogadro * elementary_charge
reduced_planck = planck / (2 * pi)

# The Stefan-Boltzmann constant: how much light a
# hot black body gives off, per area and kelvin^4.
stefan_boltzmann = 2 * pi**5 * boltzmann**4 / (15 * planck**3 * speed_of_light**2)

# Set by convention, for falling bodies on Earth.
standard_gravity = quantity("9.80665 m s^-2")

# Earth's mean radius, from https://ssd.jpl.nasa.gov/planets/phys_par.html.
earth_mean_radius = quantity("6371.0084 km")

# Earth's equatorial and polar radii, from the NASA Earth Fact Sheet. The source
# gives these rounded values without an uncertainty; retain the bounds already
# used in the comparison with Clairaut's rule.
_EARTH = "NASA Earth Fact Sheet, https://nssdc.gsfc.nasa.gov/planetary/factsheet/earthfact.html"
earth_equatorial_radius = measured("6378.137(1) km", _EARTH)
earth_polar_radius = measured("6356.752(1) km", _EARTH)

# WGS 84 defining values, https://earth-info.nga.mil/?action=wgs84&dir=wgs84.
earth_wgs84_equatorial_radius = quantity("6378137 m")
earth_wgs84_angular_velocity = quantity("7.292115e-5 s^-1")
earth_wgs84_flattening = 1 / exact("298.257223563")

# The conventional sidereal day (Aoki et al. 1982), rounded for the tidal models.
# The same IERS table gives the IAG 1999 axial moment of inertia.
_IERS = "IERS numerical standards, https://hpiers.obspm.fr/eop-pc/models/constants.html"
earth_sidereal_day = quantity("86164.0905 s")
earth_moment_of_inertia = measured("8.0365(2)e37 kg m^2", _IERS + ", IAG 1999")
earth_axial_inertia_factor = measured("0.3308(1)", _EARTH)

# The IGRF-13 reference sphere, a = 6371.2 km (https://www.ngdc.noaa.gov/IAGA/vmod/igrf.html).
earth_igrf_reference_radius = quantity("6371.2 km")

# Measured constants, each with its uncertainty in its last
# digits, in parentheses. G sets the strength of gravity;
# the fine-structure constant, that of electromagnetism.
gravitational = measured("6.67430(15)e-11 m^3 kg^-1 s^-2", _CODATA)
fine_structure = measured("7.2973525643(11)e-3", _CODATA)
vacuum_permittivity = measured("8.8541878188(14)e-12 F/m", _CODATA)
vacuum_permeability = measured("1.25663706127(20)e-6 N A^-2", _CODATA)

# CODATA 2022 reference values for atomic units, scattering, and magnetic resonance.
# See the NIST entries bohrrada0, hr, sigmat, and gammapbar.
bohr_radius_codata = measured("5.29177210544(82)e-11 m", _CODATA)
hartree_energy_codata = measured("4.3597447222060(48)e-18 J", _CODATA)
thomson_cross_section_codata = measured("6.6524587051(62)e-29 m^2", _CODATA)
# Cycles per second per tesla, the angular gyromagnetic ratio divided by 2 pi.
proton_resonance_per_tesla_codata = measured("42.577478461(18) MHz/T", _CODATA)

# The dalton is a twelfth of the mass of a carbon-12 atom, with the CODATA
# uncertainty carried by Totum's conversion from daltons to kilograms.
dalton = quantity("1 Da")

# Coulomb's constant: the force between two
# charges is this, times their product, over r^2.
coulomb = 1 / (4 * pi * vacuum_permittivity)


@theorem
def gravity_is_positive_within_its_measured_bounds():
    """The CODATA 2022 uncertainty interval for Newton's constant is above zero."""
    gravity = measured_unknown("G", gravitational)
    return show(gravity > 0)


@theorem
def gas_constant_value():
    """The gas constant, worked out from the exact
    SI constants, matches its published value.
    """
    return gas_constant == quantity("8.31446261815324 J/mol/K")


@theorem
def faraday_value():
    """The Faraday constant, worked out from the
    exact SI constants, matches its published value.
    """
    return faraday == quantity("96485.3321233100184 C/mol")


@theorem
def stefan_boltzmann_value():
    """The Stefan-Boltzmann constant, built from
    k, h, and c, matches its published value.
    """
    # The published value is rounded to ten
    # digits, so allow for the digits it drops.
    published = quantity("5.670374419e-8 J s^-1 m^-2 K^-4")
    return abs(stefan_boltzmann - published) < quantity("1e-17 J s^-1 m^-2 K^-4")


@theorem
def light_is_fixed_by_electricity_and_magnetism():
    """Light's speed follows from electricity
    and magnetism: c^2 = 1/(epsilon_0 mu_0).

    Maxwell's equations predict waves at this speed, and light is those waves.
    """
    return agrees(1 / (vacuum_permittivity * vacuum_permeability), speed_of_light**2)


@theorem
def the_fine_structure_constant_compares_electricity_with_quantum_action():
    """The fine-structure constant is the strength
    of the electric force between two electrons.

    It compares that force with the quantum of
    action and the speed of light, and has no units.
    """
    strength = coulomb * elementary_charge**2 / (reduced_planck * speed_of_light)
    return agrees(strength, fine_structure)


@theorem
def a_mole_of_daltons_is_almost_a_gram():
    """A mole of daltons weighs one gram, to within a part in 10^8.

    The mole is now fixed by a number, not
    by the gram, so the two differ slightly.
    """
    return abs(avogadro * dalton - quantity("1 g/mol")) < quantity("1e-8 g/mol")
