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

from totum.numbers.units import middle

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


# A cloud thrown off the Sun, and the cosmic rays the wind sweeps aside. Both
# are the wind acting on something else: an ejection faster than the wind is
# held back by it as a body is held back by air, and galactic cosmic rays
# climbing into the heliosphere lose energy against it.
_constants = use("constants")
_DRAG = (
    "Napoletano, Forte, Del Moro, Pietropaolo, Giovannelli and Berrilli, A probabilistic approach "
    "to the drag-based model, arXiv:1801.04201, the drag acceleration and its closed solutions, "
    "after Vrsnak et al., Solar Phys. 285, 295 (2013), doi:10.1007/s11207-012-0035-4"
)
_FORCE_FIELD = (
    "Loparco and Mazziotta, A simple Local Interstellar Spectrum model to fit the proton fluxes "
    "measured by the AMS and the PAMELA experiments, arXiv:1302.5359, the force-field spectrum at "
    "Earth, after Gleeson and Axford, Astrophys. J. 154, 1011 (1968), doi:10.1086/149822"
)

# The drag on an ejection is fitted, not derived: the inversion of a set of
# arrivals peaks in the first bin, 0.2 to 0.4 per hundred million kilometres,
# with a tail to about 4. The slow wind blows at 400(33) km/s and the fast at
# 600(66).
typical_drag = measured("0.3(1)e-7 km^-1", "napoletano-2018")
slow_wind = measured("400(33) km/s", "napoletano-2018")
fast_wind = measured("600(66) km/s", "napoletano-2018")

# The modulation potential fitted to the AMS 1998 proton spectrum with a
# momentum power-law interstellar spectrum, and the energy a singly charged
# particle pays to climb against it.
modulation_potential = measured("0.566(80) GV", "loparco-2013")
modulation_energy = modulation_potential * _constants.elementary_charge


def _drag_sign(launch, wind):
    """+1 for an ejection that outruns the wind and is held back, -1 for one the wind pushes."""
    return 1 if middle(launch) > middle(wind) else -1


def drag_speed(launch, wind, drag, elapsed):
    """(v0 - w)/(1 + gamma (v0 - w) t) + w: the speed of an ejection held back by the wind.

    It approaches the wind's own speed from above, as one over the time, never crossing it.
    """
    _in("m/s", launch=launch, wind=wind)
    _in("m^-1", drag=drag)
    _in("s", elapsed=elapsed)
    side = _drag_sign(launch, wind)
    return (launch - wind) / (1 + side * drag * (launch - wind) * elapsed) + wind


def drag_distance(start, launch, wind, drag, elapsed):
    """r0 + w t + ln(1 + gamma (v0 - w) t)/gamma: how far that ejection has gone.

    The logarithm is the whole of the model: after the drag has taken hold the cloud is carried
    along with the wind, and everything it had above the wind's speed shows up as a slowly growing
    head start.
    """
    _in("m", start=start)
    side = _drag_sign(launch, wind)
    return start + wind * elapsed + side * log(1 + side * drag * (launch - wind) * elapsed) / drag


def _a_cloud_in_the_wind(distance, start, launch, wind, drag, elapsed):
    """The wind, the drag and the start are above zero, the time is not below zero, and the
    ejection left faster than the wind, so the wind holds it back rather than pushing it.
    """
    return (
        wind > 0 * wind
        and drag > 0 * drag
        and start > 0 * start
        and elapsed >= 0 * elapsed
        and launch > wind
    )


@law(when=_a_cloud_in_the_wind, source=_DRAG)
def drag_carries_the_cloud(distance, start, launch, wind, drag, elapsed):
    """An ejection thrown faster than the solar wind is held back by it as a body is held back by
    air, at a = -gamma (v - w)|v - w|, and so reaches r0 + w t + ln(1 + gamma (v0 - w) t)/gamma.

    The drag parameter gathers the cloud's shape, mass and cross-section, and is fitted from past
    arrivals rather than derived; it is taken as constant, which holds beyond 20 to 40 solar radii,
    where the wind's own speed has levelled off. An ejection slower than the wind, which the wind
    pushes instead, takes the other branch of the same solution and is refused here.
    """
    return agrees(distance, drag_distance(start, launch, wind, drag, elapsed))


def force_field_flux(interstellar, kinetic, potential, rest_energy):
    """J_LIS(T + phi) T(T + 2m)/((T + phi)^2 + 2 m (T + phi)): the flux that reaches the Earth.

    `interstellar` is the interstellar flux already read at the shifted energy T + phi. The factor
    is the ratio of the squared momenta at the two energies, which is what the force-field
    approximation says is conserved along a particle's way in.
    """
    shifted = kinetic + potential
    return (
        interstellar
        * kinetic
        * (kinetic + 2 * rest_energy)
        / (shifted * (shifted + 2 * rest_energy))
    )


def _a_ray_climbing_in(flux, interstellar, kinetic, potential, rest_energy):
    """The energy and the rest energy are above zero and the potential is not below zero."""
    return kinetic > 0 * kinetic and rest_energy > 0 * rest_energy and potential >= 0 * potential


@law(when=_a_ray_climbing_in, source=_FORCE_FIELD)
def the_wind_shifts_the_cosmic_ray_spectrum(flux, interstellar, kinetic, potential, rest_energy):
    """A galactic cosmic ray climbing into the heliosphere pays one energy, the modulation
    potential, so the spectrum seen at Earth is the interstellar one read at T + phi and scaled by
    T(T + 2m)/((T + phi)^2 + 2 m (T + phi)).

    One number stands for the whole of the wind's work, which is why the approximation is useful
    and also why it cannot say anything about drifts or the sign of the solar cycle: both would
    make the potential differ between positive and negative particles at the same rigidity. An
    energy of zero is refused, there being no spectrum to shift.
    """
    return agrees(flux, force_field_flux(interstellar, kinetic, potential, rest_energy))


@theorem
def the_closed_form_of_the_drag_solves_its_own_equation():
    """Differentiate the speed and the distance of the drag-based model: the distance's rate is the
    speed, and the speed's rate is -gamma (v - w)^2, which is the drag law for a cloud that is
    still outrunning the wind.
    """
    rate = unknown("drag", above=0)
    excess = unknown("excess", above=0)
    wind = unknown("wind", above=0)
    time = unknown("elapsed", above=0)
    with given(1 + rate * excess * time > 0):
        speed = excess / (1 + rate * excess * time) + wind
        distance = wind * time + log(1 + rate * excess * time) / rate
        assert show(partial(distance, time) == speed)
        assert show(partial(speed, time) == -rate * (speed - wind) ** 2)
    return True


@theorem
def a_thousand_kilometre_ejection_reaches_the_earth_in_about_two_days():
    """An ejection leaving the source surface at 1000 km/s into a 400 km/s wind, with the drag the
    inversion peaks at, passes one astronomical unit between 58 and 59 hours after launch, and by
    then has been slowed to 569 km/s, most of the way back to the wind's own speed.

    That two-day transit is what makes these forecasts worth making: the warning is as long as the
    journey.
    """
    launch, wind = quantity("1000 km/s"), quantity("400 km/s")
    drag, start = quantity("0.2e-7 km^-1"), source_surface
    early, late = 58 * quantity("3600 s"), 59 * quantity("3600 s")
    near = drag_distance(start, launch, wind, drag, early)
    far = drag_distance(start, launch, wind, drag, late)
    arrived = drag_speed(launch, wind, drag, late)
    return (
        near < quantity("1 au") < far
        and drag_carries_the_cloud(near, start, launch, wind, drag, early)
        and abs(arrived - quantity("569 km/s")) < quantity("2 km/s")
        and arrived < launch
    )


@theorem
def the_wind_hides_the_slow_rays_and_lets_the_fast_ones_through():
    """With the potential fitted to the 1998 proton spectrum, 0.566 GV, a 100 GeV proton arrives
    with 99% of its interstellar flux but a 1 GeV proton with only 53% of it.

    That is why the modulation is read at low energies and why a detector above a few tens of GeV
    may ignore it. The two ways of writing the factor, (T + phi)^2 + 2 m (T + phi) and
    (T + m + phi)^2 - m^2, are the same thing.
    """
    rest = quantity("938.272 MeV")
    potential, interstellar = middle(modulation_energy), exact(1)
    high = force_field_flux(interstellar, quantity("100 GeV"), potential, rest)
    low = force_field_flux(interstellar, quantity("1 GeV"), potential, rest)
    kinetic = quantity("1 GeV")
    shifted = kinetic + potential
    return (
        abs(high - exact("0.99")) < exact("0.01")
        and abs(low - exact("0.53")) < exact("0.01")
        and agrees(shifted * (shifted + 2 * rest), (kinetic + rest + potential) ** 2 - rest**2)
    )


@theorem
def a_cloud_slower_than_the_wind_and_a_ray_of_no_energy_are_refused():
    """The wind pushes a slow ejection instead of holding it back, which is the other branch of the
    solution; and a cosmic ray of no energy has no spectrum to shift.
    """
    launch, wind = quantity("1000 km/s"), quantity("400 km/s")
    drag, start = quantity("0.2e-7 km^-1"), source_surface
    elapsed = 58 * quantity("3600 s")
    distance = drag_distance(start, launch, wind, drag, elapsed)
    rest, potential = quantity("938.272 MeV"), middle(modulation_energy)
    kinetic = quantity("1 GeV")
    flux = force_field_flux(exact(1), kinetic, potential, rest)
    return (
        drag_carries_the_cloud.applies(distance, start, launch, wind, drag, elapsed)
        and not drag_carries_the_cloud.applies(distance, start, wind / 2, wind, drag, elapsed)
        and not drag_carries_the_cloud.applies(distance, start, launch, wind, 0 * drag, elapsed)
        and the_wind_shifts_the_cosmic_ray_spectrum.applies(
            flux, exact(1), kinetic, potential, rest
        )
        and not the_wind_shifts_the_cosmic_ray_spectrum.applies(
            flux, exact(1), 0 * kinetic, potential, rest
        )
    )
