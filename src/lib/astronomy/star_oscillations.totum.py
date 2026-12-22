"""Star oscillations: what the ringing of a Sun-like star says about its mass and size.

Turbulence near the surface of a star with an outer convective zone makes it ring in many sound
waves at once. Two numbers sum up the ringing: the large separation, the even spacing in frequency
between overtones, and the frequency at which the ringing is strongest. Scaled to the Sun's, the
first follows the root of the star's mean density, and the second its surface gravity
(Chaplin and Miglio 2013).
"""

# Other programs of the library, which this one builds on.
_constants = use("constants")

# Where the measured numbers below come from.
use("sources")

# The Sun's two numbers, from nine years of SOHO/VIRGO data cut into 30-day pieces and measured
# as Kepler stars are (Huber et al. 2011).
solar_separation = measured("135.1(1) uHz", "huber-2011")
solar_peak = measured("3090(30) uHz", "huber-2011")
solar_temperature = _constants.solar_effective_temperature

# Stars with solar-like oscillations seen by CoRoT, Kepler, and from the ground lie between these
# effective temperatures (Chaplin and Miglio 2013, Figure 5).
_COOLEST, _HOTTEST = quantity("4000 K"), quantity("7000 K")

# How well the large separation follows the root of the density, from comparisons with the
# computed frequencies of models of Sun-like stars and red giants (Chaplin and Miglio 2013, §4.1).
_MODEL_ERROR = exact("0.03")


def _share(name, x):
    """Refuse a share of the Sun's that is not a number above zero."""
    plain = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
    if not (plain or (isinstance(x, Quantity) and x.dimension == pi.dimension)) or not x > 0:
        raise ChemError(f"{name} is a share of the Sun's above zero, not {x!r}")


def large_separation(mass, radius):
    """The spacing between overtones of a star of `mass` and `radius` in shares of the Sun's.

    Sound crosses a star in a time that goes as one over the root of its mean density, and the
    spacing is one over twice that time.
    """
    _share("mass", mass)
    _share("radius", radius)
    return solar_separation * sqrt(mass / radius**3)


def peak_frequency(mass, radius, temperature):
    """The frequency of the strongest ringing, for `mass` and `radius` in shares of the Sun's.

    It goes as the surface gravity over the root of the effective temperature, as the cutoff
    frequency of sound in the star's atmosphere does (Kjeldsen and Bedding 1995).
    """
    _share("mass", mass)
    _share("radius", radius)
    return solar_peak * mass / radius**2 / sqrt(temperature / solar_temperature)


def _a_star_with_solar_like_oscillations(separation, mass, radius, temperature):
    """The mass and the radius are above zero, and the effective temperature is from 4000 to
    7000 K, where solar-like oscillations have been seen."""
    return mass > 0 and radius > 0 and _COOLEST <= temperature <= _HOTTEST


@law(
    when=_a_star_with_solar_like_oscillations,
    source=(
        "Chaplin and Miglio, Asteroseismology of Solar-Type and Red-Giant Stars, Annu. Rev. "
        "Astron. Astrophys. 51, 353 (2013), eq. 7, doi:10.1146/annurev-astro-082812-140938"
    ),
)
def separation_follows_the_density(separation, mass, radius, temperature):
    """The large separation of a star agrees with the Sun's times the root of its mean density
    in the Sun's, `large_separation`, to 3%.

    Approximate: Sun-like stars and red giants match the computed frequencies of their models to
    2 to 3%, and red giants that burn helium in their cores differ from those that do not by a few
    percent more. The temperature does not enter the scaling, only the range.
    """
    expected = large_separation(mass, radius)
    spread = Quantity.bounded(exact(0), (0,) * 7, exact(1))  # From -1 to 1.
    return agrees(separation, expected * (1 + _MODEL_ERROR * spread))


# Alpha Centauri A, the brighter star of the nearest pair, whose mass is known from its orbit and
# its radius from its angular size, independently of its oscillations.
# Mass from the orbit with HARPS velocities (Kervella et al. 2016), radius from PIONIER
# interferometry and the parallax, and effective temperature from both (Kervella et al. 2017).
_alpha_cen_a_mass = measured("1.1055(39)", "kervella-2017")
_alpha_cen_a_radius = measured("1.2234(53)", "kervella-2017")
_alpha_cen_a_temperature = measured("5795(19) K", "kervella-2017")
# The large separation from 28 modes measured in its radial velocity with CORALIE
# (Bouchy and Carrier 2002, §3.5).
_alpha_cen_a_separation = measured("105.5(1) uHz", "bouchy-carrier-2002")


@theorem
def alpha_centauri_a_rings_as_its_density_says():
    """Its mass and radius give a separation of 105.0 +- 5.8 uHz, and Bouchy and Carrier measured
    105.5 +- 0.3. The bound comes mostly from the radius, which enters cubed.

    A separation of 120 uHz would not agree.
    """
    star = (_alpha_cen_a_mass, _alpha_cen_a_radius, _alpha_cen_a_temperature)
    return separation_follows_the_density(
        _alpha_cen_a_separation, *star
    ) and not separation_follows_the_density(quantity("120 uHz"), *star)


@theorem
def alpha_centauri_a_rings_most_where_its_modes_were_found():
    """Its strongest ringing comes out at 2.28 mHz, inside the 1.8 to 2.9 mHz where Bouchy and
    Carrier found its 28 modes. That band is wide, so this is a loose check."""
    peak = peak_frequency(_alpha_cen_a_mass, _alpha_cen_a_radius, _alpha_cen_a_temperature)
    return quantity("1.8 mHz") < peak < quantity("2.9 mHz")


@theorem
def the_scaling_refuses_stars_too_hot_or_too_cold_to_ring():
    """A star at 3500 K or 7500 K is outside the range; one at 5795 K is inside."""
    star = (_alpha_cen_a_separation, _alpha_cen_a_mass, _alpha_cen_a_radius)
    inside = separation_follows_the_density.applies(*star, quantity("5795 K"))
    cold = separation_follows_the_density.applies(*star, quantity("3500 K"))
    hot = separation_follows_the_density.applies(*star, quantity("7500 K"))
    return inside and not (cold or hot)
