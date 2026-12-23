"""Gas that falls onto a black hole or a dead star, and shines brighter than any star.

Gas that falls in gives up the energy of falling. It seldom falls straight: it has some turn, so it
spreads into a disc and creeps inwards while friction heats it. The smaller the hole, the hotter
its disc. This is how black holes are seen at all, from X-rays in our own galaxy to quasars at the
edge of the visible universe.
"""

from totum.numbers.units import middle

use("sources")

_calculus = use("calculus")
_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_boltzmann, _sigma = _constants.boltzmann, _constants.stefan_boltzmann
_curved = use("curved_spacetime")
_electrodynamics = use("quantum_electrodynamics")
_holes = use("rotating_black_holes")
_paths = use("black_hole_paths")
_particles = use("particles")
_simulation = use("simulation")
_stars = use("stars")
_statistical = use("statistical_mechanics")

# A solar mass, the Sun's, which the masses of holes are measured in.
_solar = _stars.solar_mass


def brightest(mass_):
    """The power at which light pushes gas away as hard as gravity pulls it in (Eddington).

    Light pushes on the electrons and gravity pulls on the protons, and neither goes without the
    other. This is for hydrogen, and light that goes out alike in every direction.
    """
    # Gravity pulls each proton in with G M m / r^2. Light pushes each electron
    # out with L / (4 pi r^2 c) times its Thomson area, the area that an
    # electron shows to light. The distance cancels, and the two balance at this
    # power.
    pull = 4 * pi * _gravity * mass_ * _particles.proton.mass
    return pull * _c / _electrodynamics.thomson_area


def _hydrogen_in_isotropic_light(power, mass_, electrons_per_nucleon, isotropic: bool):
    """The gas is fully ionized hydrogen (one free electron per nucleon)
    and the light is isotropic.
    """
    return electrons_per_nucleon == 1 and isotropic is True


@law(
    when=_hydrogen_in_isotropic_light,
    source=(
        "Lasota, Black hole accretion discs (2016), doi:10.1007/978-3-662-52859-4_1, Eq. (2), "
        "the Eddington luminosity"
    ),
)
def light_holds_gas_off(power, mass_, electrons_per_nucleon, isotropic: bool):
    """Gas falls in steadily only if what it gives off stays below the limit of Eddington.

    Give the number of free electrons per nucleon and whether the light goes out equally in
    every direction. The limit here uses Thomson scattering in fully ionized hydrogen.
    A thick disc can let light out at its sides, and a few sources pass the limit.
    """
    return power < brightest(mass_)


def share_freed(inner):
    """The share of m c^2 that gas gives up on its way to the last orbit at this distance.

    The distance is in units of G M / c^2. From there it falls in, and gives off nothing more.
    """
    if not inner >= 1:
        raise ChemError(
            "no last orbit is closer than 1, not even at a hole that turns as fast as can be"
        )

    # On the last orbit, at r, gas keeps sqrt(1 - 2 / (3 r)) of its rest energy
    # m c^2.
    return 1 - sqrt(1 - 2 / (3 * exact(inner)))


def growth_time(share):
    """How long a hole that shines at the limit takes to grow e times heavier.

    `share` of what falls towards it turns into light, and the rest falls in.
    """
    if not 0 < share < 1:
        raise ChemError(f"the share that turns into light is between 0 and 1, and not {share}")

    # Light pushes on one kilogram as hard as gravity pulls, so any mass gives
    # the same time.
    mass_ = quantity("1 kg")
    return share / (1 - share) * mass_ * _c**2 / brightest(mass_)


def disc_heat(mass_, fed, inner, distance):
    """How hot a thin disc is at a distance, if this much mass per time moves through it.

    What friction frees at a distance is shone away right there, from both sides (Shakura and
    Sunyaev, 1973). `inner` is where the disc ends. Gravity is that of Newton, which is off by some
    tens of percent in the innermost parts.
    """
    if not distance > inner:
        raise ChemError("the disc ends there, so it has no heat further in")
    return sqrt(sqrt(_shone(mass_, fed, inner, distance / inner) / _sigma))


def _shone(mass_, fed, inner, ratio):
    """The power that each side of the disc gives off per area, at `ratio` times its inner edge."""
    # No friction acts at the inner edge, where the gas falls freely, so less is
    # freed near it.
    left = 1 - _calculus.root(1 / ratio)
    return 3 * _gravity * mass_ * fed / (8 * pi * inner**3 * ratio**3) * left


def hottest(power, inner):
    """The highest heat of a disc that shines with this power. It is at 49/36 of its inner edge.

    The mass does not matter by itself. It sets how much gas has to fall in for this power.
    """
    # The heat is highest where shone power per area peaks, at r = (7/6)^2 of
    # the inner edge.
    ratio = exact("49/36")
    shone = 3 * power / (4 * pi * inner**2 * ratio**3) * (1 - 1 / sqrt(ratio))
    return sqrt(sqrt(shone / _sigma))


def _last(mass_, turn=0):
    """How far out the last orbit is."""
    # `last_orbit` gives the distance in units of G M / c^2.
    return _paths.last_orbit(exact(turn), 1) * _gravity * mass_ / _c**2


@theorem
def a_hole_of_one_sun_can_shine_like_30_000_suns():
    """The limit is 1.26e31 W for each solar mass. The Sun is at 3e-5 of it, so it is safe."""
    limit = brightest(_solar)
    sun = _stars.sun.brightness
    return (
        quantity("1.25e31 W") < limit < quantity("1.27e31 W")
        and light_holds_gas_off(sun, _solar, 1, True)
        and not light_holds_gas_off(40_000 * sun, _solar, 1, True)
        and not light_holds_gas_off.applies(sun, _solar, exact("1/2"), True)
        and not light_holds_gas_off.applies(sun, _solar, 1, False)
    )


@theorem
def falling_frees_up_to_60_times_what_fusion_does():
    """6% without turn and 42% at full turn, where gas on its last orbit is at 1."""
    # The last orbit is at 6 for a hole that does not turn, and at 1 for one
    # that turns fully.
    still, full = share_freed(6), share_freed(1)

    # Fusion frees 26.7 MeV from four protons, a share of 0.7% of their rest
    # energy.
    protons = 4 * _particles.proton.mass * _c**2
    fusion = _stars.fusion_energy() / protons

    # The same share from the energy of the last orbit around a still hole,
    # which binds about 6%.
    by_energy = 1 - _holes.orbit_energy(exact(6), 0)
    return agrees(still, by_energy) and 8 * fusion < still and 55 * fusion < full < 65 * fusion


@theorem
def the_disc_gives_off_half_of_the_energy_of_falling():
    """Added up over the whole disc. The other half is in the motion of the last orbit."""
    # A hole of 10 suns, fed 1e15 kg each second, with a disc that ends 90 km
    # out.
    mass_, fed, inner = 10 * _solar, quantity("1e15 kg/s"), quantity("90 km")

    def ring(x):
        """The power shone between x and x + dx, both sides together."""
        # x is the root of the inner edge over the distance, from 1 down to 0 far away.
        return 12 * pi * _gravity * mass_ * fed / (8 * pi * inner) * x * (1 - x) * 2

    # The same ring from the formula: 2 sides, each 2 pi r dr, with r = inner / x^2.
    x = exact("1/2")
    distance = inner / x**2
    again = 2 * _shone(mass_, fed, inner, 1 / x**2) * 2 * pi * distance * 2 * inner / x**3
    whole = _calculus.integral(ring, exact(0), exact(1))
    return agrees(again / ring(x), 1) and agrees(whole / (_gravity * mass_ * fed / (2 * inner)), 1)


@theorem
def the_hottest_place_is_just_outside_the_inner_edge():
    """The disc is hottest at 49/36 of its inner edge, and cooler on both sides.

    That is where the power shone per area stops rising and starts to fall.
    """
    mass_, fed, inner = 10 * _solar, quantity("1e15 kg/s"), quantity("90 km")

    def shone(x):
        """The power per area of each side, at x times the inner edge."""
        return _shone(mass_, fed, inner, x)

    peak = exact("49/36")

    # `hottest` goes by the power, and has to agree with the disc.
    # A disc gives off half the energy of falling to its inner edge: G M m / (2
    # r).
    power = _gravity * mass_ * fed / (2 * inner)
    again = disc_heat(mass_, fed, inner, inner * peak)

    # The slope is above zero just inside the peak, below it just outside, and
    # zero on it.
    rises = _calculus.slope(shone, exact("1.3"))
    falls = _calculus.slope(shone, exact("1.4"))
    flat = _calculus.slope(shone, peak)
    nothing = 0 * rises
    return (
        rises > nothing > falls and agrees(flat / rises, 0) and agrees(hottest(power, inner), again)
    )


@theorem
def a_black_hole_in_the_next_galaxy_glows_as_hot_as_this_says():
    """LMC X-3 has 6.98(56) suns (Orosz et al., ApJ 794, 154, 2014).

    It has a turn of about 0.3, shines at 0.27(1) of its limit, and its light has the colour of
    1.09 keV (Majumder et al., arXiv:2309.06845). Electrons in the disc make it look
    hotter than it is, by about 1.7, a factor that is quoted and not derived here (Shimura and
    Takahara, ApJ 445, 780, 1995). With Newton's gravity for the disc, this comes out 8% too cool.
    Three standard errors of the mass and the power allow for that, but only just.
    """
    suns = measured("6.98(56)", "orosz-2014")
    share = measured("0.27(1)", "majumder-2309-06845")

    # At the same share of the limit, power grows with the mass and the area with its square. So the
    # fourth power of the heat goes as share / mass. Those powers are compared, and not their roots.
    for_one = _boltzmann * hottest(brightest(_solar), _last(_solar, "0.3"))
    ratio = (exact("1.7") * for_one / quantity("1.09 keV")) ** 4 * share / suns
    return agrees(ratio, 1, within=exact("1/2")) and (
        exact("0.91") ** 4 < middle(ratio) < exact("0.93") ** 4
    )


@theorem
def small_holes_shine_in_x_rays_and_large_ones_in_ultraviolet():
    """Both at a tenth of the limit. A heavier hole has more room, so its disc is cooler."""

    def colour(suns):
        """The wavelength at which a disc around this many suns shines most."""
        mass_ = suns * _solar
        return _statistical.peak_wavelength(hottest(brightest(mass_) / 10, _last(mass_)))

    return colour(10) < quantity("1 nm") and (
        quantity("10 nm") < colour(10**8) < quantity("100 nm")
    )


@theorem
def a_quasar_eats_forty_suns_a_year():
    """One with a billion suns at its limit outshines a galaxy of 100 billion stars like ours."""
    # Each kilogram that falls in frees about 6% of its m c^2, for a hole that
    # does not turn.
    power = brightest(10**9 * _solar)
    fed = power / (share_freed(6) * _c**2) * quantity("1 yr") / _solar
    return 30 < fed < 50 and power > 10**11 * _stars.sun.brightness


@theorem
def holes_need_time_to_grow():
    """At a tenth freed, 50 million years for each factor of e.

    From 100 suns to a billion takes 800 million years without a pause. One of 800 million suns is
    seen when the universe was just 690 million years old (Banados et al., Nature 553, 473, 2018).
    How it grew so fast is an open question.
    """
    each = growth_time(exact("1/10"))

    # Going from 100 suns to a billion is a factor of 10^7, which is ln(10^7)
    # factors of e.
    needed = each * log(exact(10) ** 7)
    return quantity("49e6 yr") < each < quantity("51e6 yr") and (
        quantity("7.5e8 yr") < needed < quantity("8.5e8 yr")
    )


@theorem
def there_is_no_disc_inside_its_edge():
    """A disc has no heat inside where it ends, so that distance is refused."""
    try:
        disc_heat(_solar, quantity("1 kg/s"), quantity("9 km"), quantity("8 km"))
    except ChemError:
        return True
    return False


# How the disc creeps in: the alpha viscosity, the time the disc takes to change, and the steady
# flow. And where a star's magnetic field stops the disc, against the radius where it would turn
# with the star.

_ARMITAGE = (
    "Armitage, Physical processes in protoplanetary disks, arXiv:1509.06382 (2015), eqs. 69, 76,"
    " 81, 85-86 and 187; Shakura and Sunyaev, Astron. Astrophys. 24, 337 (1973); Pringle, Annu."
    " Rev. Astron. Astrophys. 19, 137 (1981)"
)
_mu0 = _constants.vacuum_permeability


def alpha_viscosity(alpha, sound_speed, height):
    """nu = alpha c_s H: the disc's turbulence written as a viscosity (Shakura and Sunyaev)."""
    for name, value in (("alpha", alpha), ("sound speed", sound_speed), ("height", height)):
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")
    return alpha * sound_speed * height


def viscous_time(distance, viscosity):
    """t_nu = r^2 / nu: how long the disc at a distance r takes to change."""
    return distance**2 / viscosity


def _a_disc_outside_its_star(surface_density, viscosity, rate, distance, star_radius):
    """The viscosity, the rate and the star's radius are above zero, and the place is outside the
    star."""
    return (
        viscosity > 0 * viscosity
        and rate > 0 * rate
        and star_radius > 0 * star_radius
        and distance > star_radius
    )


@law(when=_a_disc_outside_its_star, source=_ARMITAGE)
def steady_disc(surface_density, viscosity, rate, distance, star_radius):
    """A disc that feeds its star at a steady rate Mdot has nu Sigma = (Mdot / 3 pi)
    (1 - sqrt(R / r)) at a distance r (eq. 81): Mdot = 3 pi nu Sigma far out.

    It assumes no torque at the star's edge, so it is good at r much larger than R and only
    rough near it. Inside the star there is no disc, and the law refuses it.
    """
    expected = rate / (3 * pi) * (1 - sqrt(star_radius / distance))
    return agrees(viscosity * surface_density, expected)


def _root(volume, power):
    """The length whose power is this, for a quantity in m^power."""
    plain = volume / quantity(f"1 m^{power}")
    return exp(log(plain) / power) * quantity("1 m")


def magnetospheric_radius(field, radius, mass_, rate):
    """Where a star's dipole stops the disc: (4 pi B^2 R^6 / (mu0 Mdot sqrt(G M)))^(2/7), with B
    the field at the star's surface (eq. 85 with k = 1, in SI). It is an estimate: other ways of
    working it out differ by a factor near 1."""
    for name, value in (("field", field), ("radius", radius), ("mass", mass_), ("rate", rate)):
        if not value > 0 * value:
            raise ChemError(f"the {name} must be above zero: it is {value}")
    # Squared first, so that no root is taken of G M, whose unit is not a square.
    pushed = (4 * pi * field**2 * radius**6) ** 2 / (_mu0**2 * rate**2 * _gravity * mass_)
    return _root(pushed, 7)


def corotation_radius(mass_, period):
    """Where a circular orbit takes as long as the star's turn: (G M P^2 / (4 pi^2))^(1/3)."""
    return _root(_gravity * mass_ * period**2 / (4 * pi**2), 3)


def propeller(field, radius, mass_, rate, period):
    """Whether the field stops the disc outside corotation, where it would fling the gas off
    rather than let it fall: r_m > r_co."""
    return magnetospheric_radius(field, radius, mass_, rate) > corotation_radius(mass_, period)


@theorem
def the_viscous_time_is_one_over_alpha_omega_times_r_over_h_squared():
    """With nu = alpha c_s H and H = c_s / Omega, r^2 / nu = (1 / (alpha Omega)) (H / r)^-2 for
    every alpha, Omega, H and r above zero (eq. 187). Far out the steady disc carries
    Mdot = 3 pi nu Sigma; at a hundred star radii it is 0.9 of that."""
    alpha, omega = unknown("alpha"), unknown("turn", "s^-1")
    height, distance = unknown("height", "m"), unknown("distance", "m")
    with given(alpha > 0, omega > 0, height > 0, distance > 0):
        nu = alpha * (height * omega) * height
        timescale = show(distance**2 / nu == 1 / (alpha * omega) * (height / distance) ** -2)
    rate, star = quantity("1e15 kg/s"), quantity("7e8 m")
    nu_n = quantity("1e14 m^2/s")
    far = 100 * star
    sigma = rate / (3 * pi * nu_n) * exact("9/10")
    return (
        timescale
        and steady_disc(sigma, nu_n, rate, far, star)
        and not steady_disc(sigma * 10 / 9, nu_n, rate, far, star)
        and steady_disc.applies(sigma, nu_n, rate, far, star)
        # Inside the star there is no disc.
        and not steady_disc.applies(sigma, nu_n, rate, star / 2, star)
    )


@theorem
def a_young_suns_field_stops_its_disc_near_where_the_disc_turns_with_it():
    """A star of one solar mass and two solar radii, with a kilogauss field, fed at 10^-8 suns a
    year, stops its disc about 14 solar radii out (eq. 86); turning once in 7 days, it corotates
    with the disc at about 15 solar radii, 0.07 au. The two are near, as the torque on the star
    tends to make them; the field is not strong enough to be a propeller."""
    sun_radius, field = _stars.sun.radius, quantity("0.1 T")
    rate = quantity("1e-8 yr^-1") * _solar
    stop = magnetospheric_radius(field, 2 * sun_radius, _solar, rate)
    turn = corotation_radius(_solar, quantity("7 day"))
    return (
        13 * sun_radius < stop < 15 * sun_radius
        and 15 * sun_radius < turn < 16 * sun_radius
        and quantity("0.07 au") < turn < quantity("0.075 au")
        and not propeller(field, 2 * sun_radius, _solar, rate, quantity("7 day"))
        and propeller(10 * field, 2 * sun_radius, _solar, rate, quantity("7 day"))
    )
