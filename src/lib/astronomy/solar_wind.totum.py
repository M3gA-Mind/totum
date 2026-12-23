"""The solar wind, and the spiral into which the Sun's turning winds its magnetic field.

The corona streams out as the solar wind, at a few hundred km/s. A few solar radii out, at the
source surface, the field and the flow both become radial, and from there the field is carried
with the gas (`plasma.frozen_in_field`). The foot of each field line turns with the Sun, so the
line the gas carries out is wound into an Archimedean spiral: the Parker spiral.

`radial_field` is the field along the radius: the same flux crosses every sphere, so it falls as
1 / R^2. `parker_spiral` is the angle psi between the field and the radius,
tan(psi) = Omega R sin(theta) / V, and `azimuthal_field` the part of the field that it winds
across the radius, which falls as 1 / R. With a wind of 400 km/s the field is wound about 45
degrees at the Earth.

The model is Parker's (Astrophys. J. 128, 664, 1958), in the form of Owens and Forsyth (Living
Rev. Sol. Phys. 10, 5, 2013, doi:10.12942/lrsp-2013-5, section 2.3, equations 1 to 3): a steady
wind at one speed, exactly radial, and a field that exerts no force on it. `rotation` is the
turning rate of the Sun at the footpoint, and the Sun does not turn at one rate at every latitude.
Real winds are not steady either: hour by hour the angle scatters widely about the spiral
(Owens and Forsyth, figure 2), so the law is about the mean direction.
"""

use("sources")

_orbits = use("orbits")
_sun = _orbits.sun

# The source surface, where the field and the flow turn radial, is "typically placed around
# 2 - 2.5 R_S" (Owens and Forsyth 2013, section 2.2). The laws hold from its far edge out.
source_surface = exact("5/2") * _sun.radius

# A solar rotation period of "~25.4-day" (Owens and Forsyth 2013, section 1), quoted as a round
# value. The theorem below holds for every period from 25 to 26 days.
_period = quantity("25.4 day")


def _in(unit, **values):
    """Refuse a value that is not a quantity in `unit`, or a plain number when `unit` is None."""
    for name, x in values.items():
        if unit is None:
            fine = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
            fine = fine or (isinstance(x, Quantity) and x.dimension == pi.dimension)
        else:
            fine = isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension
        if not fine:
            how = "a plain number" if unit is None else f"a quantity in {unit} or its kind"
            raise ChemError(f"the {name} must be {how}: it is {x!r}")


def _beyond_the_source_surface(rotation, distance, colatitude, speed):
    """The wind and the turning are above zero, the colatitude is from 0 to pi, and the distance
    is at least 2.5 solar radii, past the source surface."""
    _in("s^-1", rotation=rotation)
    _in("m", distance=distance)
    _in(None, colatitude=colatitude)
    _in("m/s", speed=speed)
    return (
        rotation > 0 * rotation
        and speed > 0 * speed
        and distance >= source_surface
        and 0 <= colatitude <= pi
    )


def _need(rotation, distance, colatitude, speed):
    """Refuse a case outside the range of `parker_spiral`."""
    if not _beyond_the_source_surface(rotation, distance, colatitude, speed):
        raise ChemError(
            "the spiral needs a turning rate and a wind speed above zero, a colatitude from 0 "
            "to pi, and a distance of at least 2.5 solar radii"
        )


def spiral_tangent(rotation, distance, colatitude, speed):
    """tan(psi) = Omega R sin(theta) / V, for the angle psi between the field and the radius."""
    _need(rotation, distance, colatitude, speed)
    return rotation * distance * sin(colatitude) / speed


def _spiral_range(tangent, rotation, distance, colatitude, speed):
    """The wind and the turning are above zero, the colatitude is from 0 to pi, and the distance
    is at least 2.5 solar radii, past the source surface."""
    _in(None, tangent=tangent)
    return _beyond_the_source_surface(rotation, distance, colatitude, speed)


@law(
    when=_spiral_range,
    source=(
        "Owens and Forsyth, The Heliospheric Magnetic Field, Living Rev. Sol. Phys. 10, 5 "
        "(2013), doi:10.12942/lrsp-2013-5, section 2.3, equation 2: B_phi / B_R = V_phi / V_R "
        "= -Omega R sin(theta) / V_R, after Parker, Astrophys. J. 128, 664 (1958), "
        "doi:10.1086/146579"
    ),
)
def parker_spiral(tangent, rotation, distance, colatitude, speed):
    """The field of the solar wind lies at an angle psi to the radius, with tan(psi) = Omega R
    sin(theta) / V.

    In the frame that turns with the Sun the gas flows along the field, and there it moves across
    the radius at Omega R sin(theta) while it moves out at V. `tangent` is tan(psi), `rotation` the
    Sun's turning rate Omega at the footpoint, `distance` R from the centre of the Sun,
    `colatitude` theta from the Sun's pole, and `speed` the wind's speed V. Approximate: a steady
    wind at one speed, exactly radial, with a field that exerts no force on it, from the source
    surface out.
    """
    return agrees(tangent, rotation * distance * sin(colatitude) / speed)


def radial_field(field_at_source, source_distance, distance):
    """B_R(R) = B_R(R0) (R0 / R)^2: the same flux crosses every sphere, so it falls as 1 / R^2."""
    _in("T", field_at_source=field_at_source)
    _in("m", source_distance=source_distance, distance=distance)
    if not source_surface <= source_distance <= distance:
        raise ChemError(
            "the radial field is followed out from the source surface, 2.5 solar radii, "
            f"not from {source_distance} to {distance}"
        )
    return field_at_source * (source_distance / distance) ** 2


def azimuthal_field(field_at_source, source_distance, rotation, distance, colatitude, speed):
    """B_phi = -B_R(R0) Omega R0^2 sin(theta) / (V R): the wound part falls as 1 / R."""
    radial = radial_field(field_at_source, source_distance, distance)
    return -radial * spiral_tangent(rotation, distance, colatitude, speed)


def _equator_at_the_earth(period, speed):
    """tan(psi) in the plane of the Sun's equator at 1 au, for a turning period and a wind speed."""
    return spiral_tangent(2 * pi / period, quantity("1 au"), pi / 2, speed)


@theorem
def a_400_kilometre_per_second_wind_is_wound_about_45_degrees_at_the_earth():
    """Owens and Forsyth (2013, section 2.3): "Taking a solar wind speed of 400 km s^-1 ... the
    angle that the heliospheric magnetic field line makes with the radial direction is
    approximately 45 degrees in the vicinity of the Earth." The spiral gives 46.3 to 47.4 degrees
    for every period of the Sun's turning from 25 to 26 days, inside 40 to 50 degrees, which are
    tan = 0.839 and 1.192. This is the review's own worked value, not an independent measurement."""
    wind = quantity("400 km/s")
    slow, fast = (
        _equator_at_the_earth(quantity("26 day"), wind),
        _equator_at_the_earth(quantity("25 day"), wind),
    )
    return slow > exact("0.839") and fast < exact("1.192") and slow < fast


@theorem
def the_spiral_keeps_the_law_and_the_wound_field_falls_as_one_over_the_distance():
    """At the Earth the spiral meets its own law, and from 1 au to 5 au the radial field falls 25
    times while the wound part falls 5 times, as equations 1 and 3 of Owens and Forsyth say."""
    turning, wind = 2 * pi / _period, quantity("400 km/s")
    near, far = quantity("1 au"), quantity("5 au")
    start = quantity("1e-4 T")
    tangent = spiral_tangent(turning, near, pi / 2, wind)
    radial_ratio = radial_field(start, source_surface, near) / radial_field(
        start, source_surface, far
    )
    wound_ratio = azimuthal_field(start, source_surface, turning, near, pi / 2, wind) / (
        azimuthal_field(start, source_surface, turning, far, pi / 2, wind)
    )
    return (
        parker_spiral(tangent, turning, near, pi / 2, wind)
        and agrees(radial_ratio, 25)
        and agrees(wound_ratio, 5)
    )


@theorem
def the_spiral_is_stated_only_beyond_the_source_surface():
    """A case on each side of the range: at 2.5 solar radii the law applies, and just inside it,
    or in a wind that stands still, it does not."""
    turning, wind = 2 * pi / _period, quantity("400 km/s")
    edge, inside = source_surface, 2 * _sun.radius
    return (
        parker_spiral.applies(
            spiral_tangent(turning, edge, pi / 2, wind), turning, edge, pi / 2, wind
        )
        and not parker_spiral.applies(exact(0), turning, inside, pi / 2, wind)
        and not parker_spiral.applies(exact(0), turning, edge, pi / 2, 0 * wind)
    )
