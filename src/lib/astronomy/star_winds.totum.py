"""Winds that the light of a hot star drives out through its lines.

An O star shines so hard that its light, caught in the many lines of carbon, nitrogen and oxygen,
pushes the outer gas harder than gravity pulls it, and the gas streams away. Castor, Abbott and
Klein (Astrophys. J. 195, 157, 1975, doi:10.1086/153315) fit the push of all the lines as a power
of the optical depth, M(t) = k t^(-alpha) (their equation 12), and found the wind that this push
drives.

`eddington_factor` is Gamma = sigma_e L / (4 pi G M c), the push of the free electrons on the gas
over the pull of the star (their equation 21). `line_driven_wind` is their velocity law, equation
47: v^2 = alpha / (1 - alpha) 2 G M (1 - Gamma) (1 / R - 1 / r), so far out the wind blows at
sqrt(alpha / (1 - alpha)) times the escape speed that the star's light leaves, 1.53 times for
alpha = 0.7. Their O5 star, of 60 suns, gives 1524 km/s here against the 1515 km/s of their full
model.

The law is approximate. It takes the speed to be zero at the base of the wind, which the paper sets
at the sonic point, about the photosphere, and it leaves out the pressure of the gas, which the
paper shows matters only near that base and out past several hundred radii.
"""

_constants = use("constants")
_sun = use("orbits").sun

_CAK = (
    "Castor, Abbott and Klein, Radiation-driven winds in Of stars, Astrophys. J. 195, 157 "
    "(1975), doi:10.1086/153315, equation 47: v^2 = alpha / (1 - alpha) 2 G M (1 - Gamma) "
    "(1 / r_s - 1 / r), with Gamma = sigma_e L / (4 pi G M c) from equation 21"
)


def _kind(unit, **values):
    """Refuse a value that is not a quantity of the kind of `unit`."""
    for name, x in values.items():
        if not (isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension):
            raise ChemError(f"the {name} must be a quantity in {unit} or its kind: it is {x!r}")


def _plain(**values):
    """Refuse a value that is not a plain number."""
    for name, x in values.items():
        if isinstance(x, bool) or not isinstance(x, int | type(exact(1)) | Quantity):
            raise ChemError(f"the {name} must be a plain number: it is {x!r}")
        if isinstance(x, Quantity) and x.dimension != pi.dimension:
            raise ChemError(f"the {name} must be a plain number: it is {x!r}")


def eddington_factor(opacity, luminosity, pull):
    """Gamma = sigma_e L / (4 pi c G M): the push of light on the free electrons over gravity.
    `pull` is G M, and `opacity` sigma_e is the electrons' area per mass of gas."""
    _kind("m^2/kg", opacity=opacity)
    _kind("W", luminosity=luminosity)
    _kind("m^3 s^-2", pull=pull)
    return opacity * luminosity / (4 * pi * _constants.speed_of_light * pull)


def _blown_out(distance, radius, pull, eddington, alpha):
    """True when the wind is in the range of `line_driven_wind`."""
    _kind("m", distance=distance, radius=radius)
    _kind("m^3 s^-2", pull=pull)
    _plain(eddington=eddington, alpha=alpha)
    return (
        radius > 0 * radius
        and pull > 0 * pull
        and 0 <= eddington < 1
        and 0 < alpha < 1
        and radius <= distance <= 100 * radius
    )


def wind_speed(distance, radius, pull, eddington, alpha):
    """v = sqrt(alpha / (1 - alpha) 2 G M (1 - Gamma) (1 / R - 1 / r)), from the base out."""
    if not _blown_out(distance, radius, pull, eddington, alpha):
        raise ChemError(
            "the wind needs a radius and a pull above zero, an Eddington factor from 0 to below "
            "1, an alpha between 0 and 1, and a distance from one to 100 radii"
        )
    return sqrt(alpha / (1 - alpha) * 2 * pull * (1 - eddington) * (1 / radius - 1 / distance))


def terminal_speed(radius, pull, eddington, alpha):
    """v_inf = sqrt(alpha / (1 - alpha)) sqrt(2 G M (1 - Gamma) / R): the speed far out."""
    if not _blown_out(radius, radius, pull, eddington, alpha):
        raise ChemError(
            "the wind needs a radius and a pull above zero, an Eddington factor from 0 to below "
            "1, and an alpha between 0 and 1"
        )
    return sqrt(alpha / (1 - alpha) * 2 * pull * (1 - eddington) / radius)


def _wind_range(speed, distance, radius, pull, eddington, alpha):
    """The star's radius and pull are above zero, the Eddington factor is from 0 to below 1, alpha
    is between 0 and 1, and the distance is from the star's radius out to 100 radii."""
    _kind("m/s", speed=speed)
    return _blown_out(distance, radius, pull, eddington, alpha)


@law(when=_wind_range, source=_CAK)
def line_driven_wind(speed, distance, radius, pull, eddington, alpha):
    """The wind that a hot star's lines drive blows at v, with v^2 = alpha / (1 - alpha) 2 G M
    (1 - Gamma) (1 / R - 1 / r).

    `speed` is v at `distance` r from the centre of the star, `radius` R the base of the wind,
    `pull` G M, `eddington` Gamma, and `alpha` the power in the line push, M(t) = k t^(-alpha).
    Approximate: the speed is zero at the base, and the pressure of the gas is left out, so the
    law is good where the wind is much faster than sound, from near the base out to many radii.
    """
    return agrees(
        speed**2, alpha / (1 - alpha) * 2 * pull * (1 - eddington) * (1 / radius - 1 / distance)
    )


# The O5 star of Castor, Abbott and Klein, section IV: 60 suns, 9.66e5 suns of light, Gamma = 0.4,
# radius 13.8 suns, and alpha = 0.7 from equation 13.
_O5_PULL = 60 * _sun.pull
_O5_RADIUS = exact("13.8") * _sun.radius
_O5_GAMMA = exact("0.4")
_O5_ALPHA = exact("0.7")


@theorem
def an_o5_star_blows_at_about_1500_km_s():
    """Castor, Abbott and Klein (section IV) find a terminal speed of 1515 km/s for their O5 star
    from the full flow. The velocity law gives 1524 km/s, within 1% of it."""
    far = terminal_speed(_O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA)
    return quantity("1500 km/s") < far < quantity("1530 km/s")


@theorem
def the_wind_ends_faster_than_escape_by_the_root_of_alpha_over_one_less_alpha():
    """Far out, v_inf^2 = alpha / (1 - alpha) v_esc^2, with v_esc^2 = 2 G M (1 - Gamma) / R the
    escape speed that the light leaves: 7/3 for alpha = 0.7, so the wind ends 1.53 times faster,
    "somewhat larger than the escape velocity" (section VI). At 100 radii it has 99% of that
    speed squared, and at 4/3 of the radius it has a quarter."""
    escape = 2 * _O5_PULL * (1 - _O5_GAMMA) / _O5_RADIUS
    far = terminal_speed(_O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA) ** 2
    out = wind_speed(100 * _O5_RADIUS, _O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA) ** 2
    near = wind_speed(_O5_RADIUS * 4 / 3, _O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA) ** 2
    return (
        agrees(far, exact("7/3") * escape)
        and agrees(out, exact("99/100") * far)
        and agrees(near, far / 4)
    )


@theorem
def free_electrons_give_the_o5_star_its_gamma_of_0_4():
    """With sigma_e = 0.2 (1 + X) cm^2/g for gas of hydrogen fraction X = 0.7, 0.034 m^2/kg, the
    O5 star of 60 suns and 9.66e5 suns of light has Gamma = 0.419, near the 0.4 of the paper."""
    gamma = eddington_factor(quantity("0.034 m^2/kg"), exact("9.66e5") * _sun.brightness, _O5_PULL)
    return exact("0.41") < gamma < exact("0.43")


@theorem
def the_law_holds_only_out_from_the_base_of_a_bound_wind():
    """A case on each side of the range: at two radii the law applies; inside the star, past 100
    radii, or when light alone overcomes gravity (Gamma = 1), it does not."""
    two = 2 * _O5_RADIUS
    speed = wind_speed(two, _O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA)
    return (
        line_driven_wind.applies(speed, two, _O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA)
        and not line_driven_wind.applies(
            speed, _O5_RADIUS / 2, _O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA
        )
        and not line_driven_wind.applies(
            speed, 200 * _O5_RADIUS, _O5_RADIUS, _O5_PULL, _O5_GAMMA, _O5_ALPHA
        )
        and not line_driven_wind.applies(speed, two, _O5_RADIUS, _O5_PULL, exact(1), _O5_ALPHA)
    )
