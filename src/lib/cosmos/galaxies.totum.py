"""Galaxies: how fast stars circle, how clouds and lumps fall in, and how a mass bends light.

Stars in a galaxy's outskirts move faster than the matter we see can hold. Here that is stated
as a measurement, with Newton's law and the visible mass on one side and the speeds on the other.
It says that more mass is there, or that gravity differs. It does not say which. Clouds collapse
when they are longer than the Jeans length, lumps in a matter universe grow in step with its size,
brighter galaxies spin faster (an observed tendency), and a mass bends light into a ring.
A star also rocks in and out about its circle, at a rate the shear and vorticity of the disc
around it - Oort's constants - give. How many lumps of each mass there are follows Press and
Schechter: a power of the mass, cut off by an exponential past a mass that grows as the universe
does.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_c, _G = _constants.speed_of_light, _constants.gravitational
_calculus = use("calculus")
_curved = use("curved_spacetime")
_expansion = use("expansion")
_mechanics = use("mechanics")
_orbits = use("orbits")
_simulation = use("simulation")
_stars = use("stars")

# A kiloparsec, a thousand parsecs, and the Sun's mass.
kiloparsec = 1000 * _expansion.parsec
solar_mass = _stars.solar_mass

# Planck 2018 VI, table 2 gives 0.3153 +- 0.0073 (the abstract: 0.315 +- 0.007). Only the middle is
# used, as a parameter of the model, and its error is not carried through the lens distances.
_PLANCK_MATTER = exact("0.315")

# Units: a metre, a km/s, a kilogram, a density, and a pull (G times a mass).
_m, _kms, _kg, _rho = (quantity(x) for x in ("1 m", "1 km/s", "1 kg", "1 kg m^-3"))
_PULL = quantity("1 m^3 s^-2")


def _need_positive(unit, **named):
    """Refuse a length, speed, pull, or density that is zero or negative, or in the wrong unit."""
    for name, value in named.items():
        if not value > 0 * unit:
            raise ChemError(f"the {name.replace('_', ' ')} must be above zero: it is {value}")


# Where the speeds and the light of galaxies come from: the SPARC catalogue.


def circular_speed(pull, radius):
    """The speed of a circular orbit round a round mass, where `pull` is G times the mass inside."""
    _need_positive(_PULL, pull=pull)
    _need_positive(_m, radius=radius)
    return _orbits.orbit_speed(radius, radius, pull)


def enclosed_pull(speed, radius):
    """G times the mass inside a circular orbit, from its speed. Round mass only."""
    _need_positive(_kms, speed=speed)
    _need_positive(_m, radius=radius)
    return speed**2 * radius


def _an_orbit_round_a_mass(speed, radius, pull):
    """The speed, the radius, and the pull are above zero."""
    return speed > 0 * _kms and radius > 0 * _m and pull > 0 * _PULL


@law(
    when=_an_orbit_round_a_mass,
    source=("OpenStax University Physics Volume 1, §13.4, Satellite Orbits and Energy"),
)
def round_mass_sets_the_speed(speed, radius, pull):
    """A star circling a round mass moves at the speed that the mass inside gives it, to 2%.

    Approximate: the 2% allows for orbits that are a little oval. At the ends of an orbit of
    eccentricity e the speed is about e off the circular one, so 2% allows e up to 0.02. The
    Earth's is 0.017.
    """
    return abs(speed / circular_speed(pull, radius) - 1) < exact("1/50")


# A turning rate in the units the Oort constants are reported in: km/s for each kiloparsec.
_per_kiloparsec = _kms / kiloparsec


def turning_rate(speed, radius):
    """How fast a star on a circular orbit sweeps round: its speed over its radius."""
    _need_positive(_kms, speed=speed)
    _need_positive(_m, radius=radius)
    return speed / radius


def _need_a_held_curve(slope):
    """Refuse a rotation-curve slope that is not an exact number, or that is -1 or below."""
    if isinstance(slope, bool) or not isinstance(slope, (int, type(exact("1/2")))):
        raise ChemError(f"the slope must be an exact number without units: it is {slope}")
    if not slope > -1:
        raise ChemError(
            f"the slope must be above -1, where a circular orbit still holds: it is {slope}"
        )


def epicycle_squared(speed, radius, slope):
    """The square of the rate a star rocks in and out, for a speed going as R^slope.

    Kappa squared is 4 Omega squared times (1 + half of dln Omega / dln R), with Omega the turning
    rate. A speed proportional to R^slope makes dln Omega / dln R the slope less one, so kappa
    squared is 2 Omega squared times (1 + slope). It is the square that stays exact: 2, 1 and 4
    times Omega squared for a flat, a Kepler and a solid-body curve. At slope -1 and below the
    rocking stops and circular orbits no longer hold, so those are refused.
    """
    _need_a_held_curve(slope)
    return 2 * turning_rate(speed, radius) ** 2 * (1 + slope)


def epicyclic_frequency(speed, radius, slope):
    """How fast a star rocks in and out about a circular orbit, for a speed going as R^slope.

    The root of `epicycle_squared`, so kappa is Omega times the square root of 2(1 + slope): a flat
    curve rocks sqrt(2) times faster than it turns, a Kepler curve (slope -1/2) rocks once an orbit,
    which is why its orbits close, and a solid body (slope 1) twice. Taking the root makes the
    answer inexact where the square is exact, so compare squares when the comparison must be exact.
    """
    return sqrt(epicycle_squared(speed, radius, slope))


def oort_a(speed, radius, slope):
    """Oort's A, the shear of the disc: half of V/R less dV/dR, or (1 - slope) V / 2R."""
    _need_a_held_curve(slope)
    return turning_rate(speed, radius) * (1 - slope) / 2


def oort_b(speed, radius, slope):
    """Oort's B, the vorticity of the disc: minus half of V/R plus dV/dR, or -(1 + slope) V / 2R."""
    _need_a_held_curve(slope)
    return -turning_rate(speed, radius) * (1 + slope) / 2


def _a_disk_that_turns(a, b, speed, radius):
    """The disc turns, so A is above B, and the speed and the radius are above zero."""
    return a > b and speed > 0 * _kms and radius > 0 * _m


@law(
    when=_a_disk_that_turns,
    source="Binney and Tremaine, Galactic Dynamics, 2nd edition (2008), section 3.2.3",
)
def oort_constants_set_the_circular_speed(a, b, speed, radius):
    """A disc turns at A - B, so a star at a radius circles at that rate times the radius, to 10%.

    Approximate: the 10% allows for a disc that is not quite round. Oort's A and B are the shear
    and the vorticity of the velocity field close to the measuring point, and they give the turning
    rate only where the disc turns in circles. The Milky Way's does not quite: Bovy (2017) measures
    the two constants that vanish for a round disc, C and K, as -3.2(4) and -3.3(6) km/s/kpc, about
    an eighth of A - B, so a tenth is the finest this can be held to near the Sun.

    The ends of the two constants and of the radius are taken one by one, so that the rule keeps
    both sides: the slowest speed it allows is nine tenths of the low end of A - B times the low end
    of the radius, and the fastest is eleven tenths of the high ends. Measured constants make that
    band wide. With Bovy's +-0.4 on each, which `measured` carries as a ball of +-1.3, A - B is
    27.2 +- 2.5 km/s/kpc, 9% on its own, so the band at the Sun runs from 184 to 270 km/s and the
    claim is only that a speed is not outside it, never that it is within a tenth.
    """
    lowest = (a - b).least * radius.least * exact("9/10")
    highest = (a - b).most * radius.most * exact("11/10")
    return speed.most >= lowest and speed.least <= highest


def _need_exact(**named):
    """Refuse a slope or an anisotropy that is not an exact number without units."""
    for name, value in named.items():
        if isinstance(value, bool) or not isinstance(value, (int, type(exact("1/2")))):
            raise ChemError(f"the {name.replace('_', ' ')} must be an exact number: it is {value}")


def jeans_pull(spread, radius, density_fall, spread_fall, anisotropy):
    """G times the mass inside `radius` that holds a round cloud of stars still, by Jeans.

    `spread` is the spread of the stars' speeds along the radius. `density_fall` is minus the
    slope of the log of their number density against the log of the radius, and `spread_fall`
    the same for the spread squared. `anisotropy` is beta, 1 less the spread across the radius
    squared over that along it: 0 for orbits that go every way alike, 1 for orbits that are
    all radial, and below 0 for orbits that tend to circle. The pull is the radius times the
    spread squared times (density_fall + spread_fall - 2 beta).
    """
    _need_positive(_kms, spread=spread)
    _need_positive(_m, radius=radius)
    _need_exact(density_fall=density_fall, spread_fall=spread_fall, anisotropy=anisotropy)
    return radius * spread**2 * (density_fall + spread_fall - 2 * anisotropy)


def _a_still_round_cloud(pull, spread, radius, density_fall, spread_fall, anisotropy):
    """The pull, the spread and the radius are above zero, beta is at most 1, and the slopes
    leave a pull above zero: density_fall + spread_fall - 2 beta is above zero."""
    exact_numbers = all(
        not isinstance(x, bool) and isinstance(x, (int, type(exact("1/2"))))
        for x in (density_fall, spread_fall, anisotropy)
    )
    return (
        exact_numbers
        and pull > 0 * _PULL
        and spread > 0 * _kms
        and radius > 0 * _m
        and anisotropy <= 1
        and density_fall + spread_fall - 2 * anisotropy > 0
    )


@law(
    when=_a_still_round_cloud,
    source=(
        "Wolf et al., Accurate masses for dispersion-supported galaxies, MNRAS 406, 1220 (2010), "
        "doi:10.1111/j.1365-2966.2010.16753.x, arXiv:0908.2995, eqs. (8) and (9)"
    ),
)
def jeans_equation_sets_the_mass(pull, spread, radius, density_fall, spread_fall, anisotropy):
    """Stars that never collide, in a round, steady cloud with no stream, hold up by their spread.

    Jeans's equation for such a cloud says that the push of the spread of speeds, and of their
    leaning along or across the radius, balances the pull of the mass inside. Solved for the
    mass it is `jeans_pull`: the pull G M(r) agrees with r sigma_r^2 (gamma + gamma_sigma -
    2 beta). The same speeds and slopes allow a range of masses through beta, which a spread
    along the line of sight alone does not fix.
    """
    return agrees(pull, jeans_pull(spread, radius, density_fall, spread_fall, anisotropy))


def visible_speed(gas, disk, bulge):
    """The speed that gas and stars alone would give, adding the pulls of the three parts.

    SPARC gives the speed of each part from its light (stars) or its radio emission (gas), solving
    for the pull of a flat disk. `disk` and `bulge` are for one sun of mass per sun of light, and
    SPARC's fiducial values rescale them. The gas pull can be negative where gas lies outside.
    """
    # Speeds squared add, as pulls do. 1/2 and 7/10 are the suns of mass per sun
    # of light for disk and bulge. Gas with a negative speed pulls outwards.
    pull = gas * abs(gas) + exact("1/2") * disk**2 + exact("7/10") * bulge**2
    return sqrt(pull)


@law(
    always=(
        "It is a hypothesis put to the test and not a claim that holds: where it fails differs "
        "from one galaxy to the next, so no narrower range exists."
    ),
    source="Lelli, McGaugh and Schombert, SPARC (2016), doi:10.3847/0004-6256/152/6/157",
)
def visible_matter_sets_the_speed(observed, gas, disk, bulge):
    """Newton's law with only the visible matter gives the speed, as far as the errors tell.

    Approximate: the measured speed and the visible one agree if their bounds overlap. The visible
    speed is taken at SPARC's fiducial mass-to-light ratios, whose own uncertainty is not in it.
    Nature does not obey this in the outskirts of spiral galaxies. The law is here to be tested.
    There is no range, because where it fails differs from one galaxy to the next.
    """
    return agrees(observed, visible_speed(gas, disk, bulge))


def virial_mass(spread, radius):
    """Mass inside a radius in a steady, self-gravitating isotropic isothermal sphere.

    The velocity spread along the line of sight is constant and density varies as 1/r².
    For the sphere cut at the given radius, kinetic energy per unit mass is 3 spread² / 2.
    The surface term per unit mass is 3P(R)V/M = spread². The time boundary term vanishes in
    the steady model. The gravitational potential energy is -GM²/R, obtained by adding
    -GM(r) dM(r)/r over shells with M(r) proportional to r. The power-law virial theorem
    with degree -1 therefore determines GM/R from the speed spread.
    """
    _need_positive(_kms, spread=spread)
    _need_positive(_m, radius=radius)

    # All three virial terms are in units of mass times spread squared. Factor out the spread
    # once so its uncertainty is shared by the kinetic and surface terms.
    binding_per_mass = _mechanics.virial_balance(exact("3/2"), 1, 0) * spread**2
    return binding_per_mass * radius / _G


def _a_cluster_and_a_range_of_mass(low, high, spread, radius):
    """The velocity spread and the radius are above zero, and the range of masses is above zero
    and runs from low up to high.
    """
    return spread > 0 * _kms and radius > 0 * _m and low > 0 * _kg and high >= low


@law(when=_a_cluster_and_a_range_of_mass, source="Zwicky (1937), doi:10.1086/143864")
def settled_cluster_weighs_what_its_galaxies_say(low, high, spread, radius):
    """The mass of a settled cluster lies in the range found by other means.

    Approximate: the bounds of the estimate must overlap the range, with no further allowance. A
    real cluster's galaxies do not all move alike, and the X-ray range itself is uncertain by a
    factor of 2, so this tells a rule that is wrong by a factor of 2 or more, and nothing finer.
    """
    estimate = virial_mass(spread, radius)
    return estimate.most >= low.least and estimate.least <= high.most


_BTFR = "McGaugh 2012, AJ 143, 40, eq. 9: Mb = A Vf^4, A = 47 +- 6 Msun km^-4 s^4"

# 47 is a fit to data (+- 6, so 13%), so it is measured, with the bounds that `measured` gives it.
tully_fisher_constant = measured("47(6)", "mcgaugh-2012") * solar_mass / quantity("1 km/s") ** 4


def _fast(mass, speed):
    """The mass is above zero, the flat speed is 50 km/s or more, or its bounds reach it, and those
    bounds stay above zero.

    If they reach zero, the rule has no lower side, and any light mass would pass.
    """
    return (
        (mass - 0 * solar_mass).most > 0
        and (speed - 50 * _kms).most >= 0
        and (speed - 0 * _kms).least > 0
    )


@law(
    when=_fast,
    fitted_on=_BTFR,
)
def tully_fisher(mass, speed):
    """Stars and gas together weigh about 47 suns times the fourth power of the flat speed in km/s.

    Approximate: to a factor of 3, and the claim is only that the bounds do not rule that out. The
    ends of the constant, the speed and the mass are taken one by one, so that the rule keeps
    both sides: the lowest mass that the rule allows is the low end of 47 times the low end of the
    speed to the fourth power, over 3, and the highest is the same with the high ends, times 3.
    (Multiplying the bounded quantities first gave a low end below zero for six of the nine
    galaxies below, and so no lower side at all.) A mass a millionth of the rule is refused. The
    constant, 47 +- 6 (McGaugh 2012), is measured, so its bound is 38% and, with the speed to the
    fourth power, the bounds stay wide: for the nine galaxies below, the rule accepts masses from
    0.10 to 0.16 up to 5.2 to 7.6 times 47 V^4 at the central speed, so "within a factor of 3"
    cannot be decided for any of them, only "not outside it". An observed tendency with no
    derivation here, with a scatter of 0.25 dex (a factor of 1.8). Computed at the central values
    from SPARC table 1 (stars at 0.5 suns per sun of light, gas as 1.33 times the hydrogen): of
    127 galaxies with a flat speed of 50 km/s or more, 121 lie within a factor of 3 of it and 100
    within a factor of 2; the worst is 14 times too heavy and the lightest 0.24. Below 50 km/s, 5
    of 8 lie outside the factor of 3, up to 61 times. The masses scale with the square of the
    distance, which is uncertain to 10% or more.
    """
    lowest = tully_fisher_constant.least * max(0, speed.least) ** 4 / 3
    highest = 3 * tully_fisher_constant.most * max(0, speed.most) ** 4
    return mass.most >= lowest and mass.least <= highest


def baryon_mass(light, gas):
    """Stars at half a sun per sun of light, plus the gas with its helium (SPARC), from 1e9 suns.

    `light` and `gas` are in units of 1e9 suns (light) and 1e9 suns of hydrogen, as measured
    numbers, and not below zero. The half is a model of the stars (SPARC section 5.3 gives 0.5 as
    its fiducial value), and 1.33 is the share of helium, so these two are exact here and their
    error is not carried.
    """
    if not (light >= 0 and gas >= 0):
        raise ChemError(f"the light and the gas must not be below zero: they are {light} and {gas}")
    return (exact("1/2") * light + exact("1.33") * gas) * 10**9 * solar_mass


def comoving_distance(redshift, matter=_PLANCK_MATTER):
    """How far light has come, in units of c over the Hubble constant (flat universe)."""
    if not exact(redshift) >= 0:
        raise ChemError(f"the redshift must not be below zero: it is {redshift}")
    if not 0 < matter <= 1:
        raise ChemError(f"the share of matter must be above 0 and at most 1: it is {matter}")

    def slope(z):
        """1 over the rate of expansion at redshift z, in units of today's."""
        return 1 / _calculus.root(matter * (1 + z) ** 3 + 1 - matter)

    # Add up c dz / H from here to the redshift.
    return _calculus.integral(slope, exact(0), exact(redshift), pieces=2, order=8)


def distances(lens, source):
    """Lens, source, and lens-to-source distances (angular diameter), in metres.

    The Hubble constant is taken at its middle (it still counts as measured), because every
    claim here is a ratio of two of these distances, such as the angle of a ring, and the
    constant cancels in it. Carrying its bound would count it twice. Planck's matter share is
    taken exact.
    """
    if not 0 <= exact(lens) < exact(source):
        raise ChemError(f"the lens must be nearer than the source: redshifts {lens} and {source}")

    # Distances that light crossed, made into those by size, in metres.
    near, far = comoving_distance(lens), comoving_distance(source)
    scale = _c / middle(_expansion.hubble_constant)
    return (
        scale * near / (1 + exact(lens)),
        scale * far / (1 + exact(source)),
        scale * (far - near) / (1 + exact(source)),
    )


def ring_pull(angle, d_lens, d_source, d_between):
    """G times the mass inside a ring of this angle."""
    _need_positive(quantity("1"), angle=angle)
    _need_positive(_m, d_lens=d_lens, d_source=d_source, d_between=d_between)

    # The lens equation: the ring's angle squared is 4 G M d_between over c^2
    # d_lens d_source.
    return _c**2 * angle**2 * d_lens * d_source / (4 * d_between)


def ring_angle(pull, d_lens, d_source, d_between):
    """The angle from the lens at which a mass behind it is seen as a ring.

    This is `ring_pull` the other way round: the square root of 4 G M d_between over
    c^2 d_lens d_source. The root is not exact, so it carries a bound.
    """
    _need_positive(_PULL, pull=pull)
    _need_positive(_m, d_lens=d_lens, d_source=d_source, d_between=d_between)
    return sqrt(4 * pull * d_between / (_c**2 * d_lens * d_source))


def _small(angle, pull, d_lens, d_source, d_between):
    """The angle and the distances are above zero, and the ring is under a hundredth of a radian
    across from its centre."""
    return (
        angle > 0
        and d_lens > 0 * _m
        and d_source > 0 * _m
        and d_between > 0 * _m
        and angle < exact("1/100")
    )


@law(
    when=_small,
    source=(
        "Refsdal, The gravitational lens effect (1964), doi:10.1093/mnras/128.4.295, eq. (9); "
        "the ring is Einstein, Lens-Like Action of a Star by the Deviation of Light in the "
        "Gravitational Field (1936), doi:10.1126/science.84.2188.506"
    ),
)
def einstein_ring(angle, pull, d_lens, d_source, d_between):
    """A mass turns light by just the angle that makes the source look like a ring.

    Einstein (1936) found the ring, but for a source far behind the lens, where the distance
    between them is the source's own. The three distances here are Refsdal's (1964), who worked
    out the general case; for a lens far away they are angular-diameter distances, and the one
    between is not the difference of the other two.
    """
    # The light passes the mass at the angle times the distance of the lens.
    turn = _curved.bend_of_light(pull, angle * d_lens)
    return agrees(turn * d_between, angle * d_source)


def isothermal_ring_angle(spread, d_source, d_between):
    """The ring angle of a galaxy whose stars move with this spread (isothermal sphere)."""
    _need_positive(_kms, spread=spread)
    _need_positive(_m, d_source=d_source, d_between=d_between)
    return 4 * pi * spread**2 * d_between / (_c**2 * d_source)


def image_angles(source_angle, ring):
    """The angles of the two images of a point source that sits `source_angle` off the lens.

    One image lies outside the ring on the source's side, and one inside it on the other side, so
    the second angle is negative. The ring angle is the one that `ring_pull` inverts.
    """
    _need_positive(quantity("1"), ring=ring)
    if source_angle < 0:
        raise ChemError(f"the source's offset is measured from the lens, so not {source_angle}")
    apart = sqrt(source_angle**2 + 4 * ring**2)
    return (source_angle + apart) / 2, (source_angle - apart) / 2


def magnification(image, ring):
    """How much brighter an image at this angle is than the source would be on its own.

    A lens bends light without making any, so it is the ratio of the areas that the image and the
    source cover on the sky. It grows without bound as the image nears the ring.
    """
    _need_positive(quantity("1"), ring=ring)
    if image == 0:
        raise ChemError("an image cannot sit on the lens itself")
    return 1 / abs(1 - (ring / image) ** 4)


def _an_image_of_a_point_lens(image, source_angle, ring):
    """The ring is above zero, the source's offset is not below zero, the image is not on
    the lens, and both the image and the offset are under a hundredth of a radian, where an angle
    and its sine agree.
    """
    return (
        ring > 0
        and source_angle >= 0
        and image != 0
        and abs(image) < exact("1/100")
        and source_angle < exact("1/100")
    )


@law(
    when=_an_image_of_a_point_lens,
    source=("Refsdal, The gravitational lens effect (1964), doi:10.1093/mnras/128.4.295, eq. (4)"),
)
def a_point_lens_makes_two_images(image, source_angle, ring):
    """Each image of a point source sits where its own bending carries it back to the source:
    image^2 = source_angle image + ring^2.

    The two roots of that quadratic are the two images. It is written without the square root,
    which keeps it exact. Their product is minus the ring angle squared and their sum is the
    source's offset, so one image is always outside the ring and one inside, on opposite sides.

    For a point mass only, and for small angles: a real lens has a size and a spread of mass, and
    a galaxy or a cluster makes more than two images.
    """
    return agrees(image**2, source_angle * image + ring**2)


# Weak lensing. Bartelmann and Schneider, Weak Gravitational Lensing, Phys. Rep. 340, 291 (2001),
# doi:10.1016/S0370-1573(00)00082-X, arXiv:astro-ph/9912508: equation 3.7, the isothermal sphere in
# equations 3.16 to 3.18, and footnote 5 of section 3.1.


def critical_surface_density(d_lens, d_source, d_between):
    """Sigma_cr = c^2 D_s / (4 pi G D_l D_ls), equation 3.7: the mass per area that makes a lens
    strong. Somewhere above it, a lens can split a source into several images."""
    _need_positive(_m, d_lens=d_lens, d_source=d_source, d_between=d_between)
    return _c**2 * d_source / (4 * pi * _G * d_lens * d_between)


def convergence(density, d_lens, d_source, d_between):
    """kappa = Sigma / Sigma_cr, equation 3.7: the mass per area on the sky, in units of the
    critical one."""
    _need_positive(quantity("1 kg m^-2"), density=density)
    return density / critical_surface_density(d_lens, d_source, d_between)


def _two_convergences(shear, mean_inside, local):
    """The shear and both convergences are plain numbers, and neither convergence is negative."""
    for name, x in (("shear", shear), ("mean_inside", mean_inside), ("local", local)):
        plain = isinstance(x, int | type(exact(1))) and not isinstance(x, bool)
        if not (plain or (isinstance(x, Quantity) and x.dimension == pi.dimension)):
            raise ChemError(f"the {name} must be a plain number: it is {x!r}")
    return mean_inside >= 0 and local >= 0


@law(
    when=_two_convergences,
    source=(
        "Bartelmann and Schneider, Weak Gravitational Lensing, Phys. Rep. 340, 291 (2001), "
        "doi:10.1016/S0370-1573(00)00082-X, section 3.1, footnote 5"
    ),
)
def tangential_shear(shear, mean_inside, local):
    """Around a lens that looks the same in every direction, the shear at an angle from its centre
    is the mean convergence inside that angle less the convergence there: gamma_t = kappa_bar -
    kappa.

    It holds for any mass that is round on the sky, weak or strong, and it is what lets a cluster
    be weighed from the shapes of the galaxies behind it: in the weak regime, kappa well below 1,
    a galaxy's mean ellipticity measures gamma_t. It does not hold for a lens that is not round.
    """
    return agrees(shear, mean_inside - local)


def jeans_length(sound_speed, density):
    """The size beyond which a lump of gas pulls itself in faster than pressure can push back."""
    _need_positive(_kms, sound_speed=sound_speed)
    _need_positive(_rho, density=density)
    return sound_speed * sqrt(pi / (_G * density))


def _a_ripple_in_gas(grows, sound_speed, density, wavelength):
    """The sound speed, the density, and the wavelength are above zero, and `grows` is true or
    false.
    """
    return (
        isinstance(grows, bool)
        and sound_speed > 0 * _kms
        and density > 0 * _rho
        and wavelength > 0 * _m
    )


@law(
    when=_a_ripple_in_gas,
    source=("Jeans, The stability of a spherical nebula (1902), doi:10.1098/rsta.1902.0012"),
)
def jeans_collapse(grows: bool, sound_speed, density, wavelength):
    """A ripple in still gas grows if it is longer than the Jeans length, and otherwise rings."""
    return grows == (wavelength > jeans_length(sound_speed, density))


def _ripple_doubles(sound_speed, density, wavelength):
    """Follow a ripple in gas that pushes with pressure and pulls with gravity.

    The gas lies in a ring of 64 cells, one wave long, with its density a little off the mean.
    Each cell's density changes with the flow through it, and its speed with the pressure
    difference across it and the pull of the mass (Gauss's law, adding up the cells to its left).
    Time goes in steps of 1/20 of 1/sqrt(4 pi G rho). It returns the time for the density at the
    peak to double, or `None` if that takes over 8 of those units. Nothing here knows the Jeans
    length.
    """
    cells = 64

    # The unit of time, and how stiff the gas is next to gravity, per cell.
    unit = 1 / sqrt(4 * pi * _G * density)
    stiff = middle(sound_speed * cells * unit / wavelength).value ** 2

    def rate(state):
        """How density and flow change in each cell, by pressure and pull."""
        dens, flow = state[:cells], state[cells:]

        # The mass to the left of each cell, with half of its own.
        total, below = exact(0), []
        for x in dens:
            below.append(total + x / 2)
            total += x

        # Gauss's law: the pull comes from the mass to the left, less the mean.
        mean = sum(below) / cells
        return tuple(-(flow[(i + 1) % cells] - flow[i - 1]) / 2 for i in range(cells)) + tuple(
            -stiff * (dens[(i + 1) % cells] - dens[i - 1]) / 2 + mean - below[i]
            for i in range(cells)
        )

    # The density starts as one cosine wave, at rest.
    waves = tuple(middle(cos(2 * pi * i / cells)).value for i in range(cells))
    state, step, count = waves + (exact(0),) * cells, exact("1/20"), 0

    # Up to 160 steps, 8 units of time, until the peak doubles.
    while count < 160:
        later = _simulation.follow(rate, state, step, 1)[-1]
        count += 1
        if later[0] >= 2:
            # The doubling lies within the last step, on a line between its
            # ends.
            fraction = (2 - state[0]) / (later[0] - state[0])
            return (count - 1 + fraction) * step * unit
        state = later
    return None


def _longer_than_jeans(sound_speed, density, wavelength):
    """The sound speed, density, and wavelength are above zero, and the wave is at least 1.1 times
    the Jeans length."""
    if not (sound_speed > 0 * _kms and density > 0 * _rho and wavelength > 0 * _m):
        return False
    return wavelength > exact("1.1") * jeans_length(sound_speed, density)


@reduction(
    of=_ripple_doubles,
    when=_longer_than_jeans,
    tried=[
        (quantity("0.2 km/s"), quantity("1e-18 kg/m^3"), quantity("6e16 m")),
        (quantity("0.5 km/s"), quantity("1e-20 kg/m^3"), quantity("1e19 m")),
        (quantity("0.2 km/s"), quantity("1e-18 kg/m^3"), quantity("2e17 m")),
        (quantity("0.2 km/s"), quantity("1e-18 kg/m^3"), quantity("1.51e17 m")),
        (quantity("0.2 km/s"), quantity("1e-18 kg/m^3"), quantity("4.78e16 m")),
    ],
    within=exact("0.003"),
)
def doubling_time(sound_speed, density, wavelength):
    """A ripple longer than the Jeans length, starting at rest, doubles in this time.

    Approximate: the gap is at most 0.11% in the range (0.07% at 1.1 times the Jeans length, with
    its own bound of 0.11% from the measured G). The grid of the raw physics is 64 cells, and its
    error falls as the square of the cell: with 32 cells the gap was up to 0.47%, and with 128 it is
    under 0.03%. The bounds do not cover it. Closer to the Jeans length than 1.1 times the grid
    is worse (with 32 cells 1.07% at 1.05 times), and the range is left at 1.1 times.
    """
    wave = 2 * pi / wavelength

    # From rest it grows as cosh(t / T), which is 2 at t = T ln(2 + sqrt(3)).
    return log(2 + sqrt(3)) / sqrt(4 * pi * _G * density - (sound_speed * wave) ** 2)


def _shell_falls(density):
    """Drop a shell from rest inside a uniform cloud and follow it to the centre.

    Only the mass inside pulls on it, so its distance x (in the starting distance) obeys
    x'' = -1/x^2 in units of sqrt(3/(4 pi G rho)). Steps shrink as x^(3/2), and it stops at a
    thousandth of the start. Nothing here knows the time for the whole fall.
    """
    # The unit of time, sqrt(3 / (4 pi G rho)), and a start at rest at 1.
    unit = sqrt(3 / (4 * pi * _G * density))
    state, time = (exact(1), exact(0)), exact(0)
    while state[0] > exact("1/1000"):
        # Steps shrink as it nears the middle and speeds up.
        step = middle(sqrt(state[0] ** 3)).value / 50
        state = _simulation.follow(lambda s: (s[1], -1 / s[0] ** 2), state, step, 1)[-1]
        time += step
    return time * unit


def _dense(density):
    """The density is above zero."""
    return density > 0 * _rho


@reduction(
    of=_shell_falls,
    when=_dense,
    tried=[quantity("1e-18 kg/m^3"), quantity("1000 kg/m^3")],
    within=exact("0.0003"),
)
def free_fall_time(density):
    """A cloud with no pressure falls in on itself in this time (Newton).

    A uniform cloud that does not spin. The raw physics and the formula both scale as one over
    the square root of the density, so the gap does not depend on the density.

    Approximate: the gap is 1e-5, and its bound 1.3e-4 comes from the measured G. It does not
    move with 2 or 4 times as many steps. Stopping at a thousandth of the start leaves it at
    that size.
    """
    return sqrt(3 * pi / (32 * _G * density))


def _grow(matter, first, last):
    """Step the growth of a small lump in a flat universe of matter and dark energy.

    With x as the logarithm of the size, the density contrast d obeys
    d'' + (2 - 3w/2) d' = 3w/2 d, where w is the share of matter in the total (Friedmann). Start
    at a twentieth of `first`, at rest, and give the growth between `first` and `last`. Nothing
    here assumes that d grows with the size.
    """

    def rate(state):
        """How size, contrast, and its slope change with the log of the size."""
        size, d, slope = state
        w = matter / (matter + (1 - matter) * size**3)
        return size, slope, -(2 - 3 * w / 2) * slope + 3 * w / 2 * d

    # Start at a twentieth of `first`, with a contrast of 1, at rest.
    state, grown = (first / 20, exact(1), exact(0)), []
    for goal in (first, last):
        # 100 equal steps in the log of the size, up to each goal.
        steps = 100
        dx = middle(log(goal / state[0])).value / steps
        state = _simulation.follow(rate, state, dx, steps)[-1]
        grown.append(state[1])
    return grown[1] / grown[0]


def _grow_in_matter_era(first, last):
    """The start is after the size passed a hundredth, the end is not before the start, and dark
    energy is under 2% of matter."""
    return (
        first > exact("1/100")
        and last >= first
        and last**3 * (1 - _PLANCK_MATTER) < _PLANCK_MATTER / 50
    )


def _planck_growth(first, last):
    """Step the growth equation for Planck's share of matter."""
    return _grow(_PLANCK_MATTER, first, last)


@reduction(
    of=_planck_growth,
    when=_grow_in_matter_era,
    tried=[
        (exact("1/90"), exact("1/10")),
        (exact("1/40"), exact("1/5")),
        (exact("1/99"), exact("2095/10000")),
        (exact("1/10"), exact("1/10")),
        (exact("1/5"), exact("1/5") * exact("1/1000") + exact("1/5")),
    ],
    within=exact("0.005"),
)
def growth_factor(first, last):
    """In a universe of matter, small lumps grow in proportion to the size of the universe.

    Approximate: the gap is 0.4% at the widest case of the range, from a hundredth to 0.21 (the
    edge of the dark energy limit), 0.05% from a fifth to 0.21, and 0.08% from 1/99 to 1/90. It
    does not move with 2 or 4 times as many steps. An end before the start is outside the range:
    the steps then run backwards, which they were not built for, and the gap was 1.2% from 1/10
    to 1/40, 10% to 1/100, and 99% from 1/5 to 1/1000.
    """
    return last / first


# NGC 7331, SPARC: radius kpc, observed km/s (error), gas, disk, bulge km/s.
_ROWS = {
    "5.88": ("257(5)", "-6.26", "365.05", "92.22"),
    "8.55": ("255(5)", "16.59", "324.23", "76.48"),
    "15.00": ("238(3)", "45.59", "263.74", "57.74"),
    "24.57": ("237(3)", "62.97", "214.35", "45.11"),
    "36.31": ("238(9)", "47.97", "173.78", "37.11"),
}


def _ngc7331(radius):
    """The radius, the measured speed, and those of gas, disk, and bulge."""
    observed, gas, disk, bulge = _ROWS[radius]
    kms = quantity("1 km/s")
    return (
        exact(radius) * kiloparsec,
        measured(observed + " km/s", "sparc-2016"),
        exact(gas) * kms,
        exact(disk) * kms,
        exact(bulge) * kms,
    )


@theorem
def the_earth_circles_the_sun_as_a_round_mass_would_hold_it():
    """The year is 365.256 days (as in `orbits`, from NASA)."""
    # The Earth's speed on an orbit of its size, once round in a year.
    path = _orbits.earth_orbit
    speed = 2 * pi * path.half_length / _orbits.earth_sidereal_year
    return (
        round_mass_sets_the_speed(speed, path.half_length, _orbits.sun.pull)
        and not round_mass_sets_the_speed(speed * 2, path.half_length, _orbits.sun.pull)
        and not round_mass_sets_the_speed(speed / 2, path.half_length, _orbits.sun.pull)
    )


@theorem
def the_laws_of_galaxies_refuse_sizes_that_are_not_above_zero():
    """No speed, no radius, no spread, and a wavelength of nothing are refused, not found wrong."""
    pull = _orbits.sun.pull
    radius = _orbits.earth_orbit.half_length
    speed = 2 * pi * radius / _orbits.earth_sidereal_year
    spread = measured("1015(59) km/s", "colless-dunn-1996")
    low, high = exact("0.6e15") * solar_mass, exact("1.2e15") * solar_mass
    cloud = quantity("0.2 km/s"), quantity("1e-18 kg/m^3")
    return (
        round_mass_sets_the_speed.applies(speed, radius, pull)
        and settled_cluster_weighs_what_its_galaxies_say.applies(low, high, spread, radius)
        and jeans_collapse.applies(True, *cloud, quantity("1 au"))
        and not any(
            (
                round_mass_sets_the_speed.applies(0 * speed, radius, pull),
                round_mass_sets_the_speed.applies(speed, 0 * radius, pull),
                settled_cluster_weighs_what_its_galaxies_say.applies(high, low, spread, radius),
                settled_cluster_weighs_what_its_galaxies_say.applies(low, high, 0 * spread, radius),
                jeans_collapse.applies(True, *cloud, 0 * quantity("1 au")),
                jeans_collapse.applies(1, *cloud, quantity("1 au")),
            )
        )
    )


@theorem
def visible_matter_holds_only_the_inner_galaxy():
    """NGC 7331: the visible speed over the measured one is 1.05, 0.94, 0.83, 0.71 and 0.57.

    That is at 5.88, 8.55, 15, 24.6 and 36.3 kpc. Only at 5.88 kpc do the two agree within the
    errors. At 8.55 kpc the visible speed is 6% short, which is over three standard errors of
    the measured one, and the gap widens outward: that is the finding. The visible speed uses
    SPARC's fiducial mass-to-light ratios, whose uncertainty is not in these bounds.
    """
    # Where visible matter agrees, and where it falls short.
    inner, outer = ("5.88",), ("8.55", "15.00", "24.57", "36.31")
    return all(visible_matter_sets_the_speed(*_ngc7331(r)[1:]) for r in inner) and not any(
        visible_matter_sets_the_speed(*_ngc7331(r)[1:]) for r in outer
    )


@theorem
def the_speed_of_ngc_7331_stays_flat_while_the_mass_inside_grows():
    """From 15 to 36 kpc the speed is 238 km/s. Mass inside: 2.4 times; visible: 1.14.

    With the bounds of the measured speeds the mass inside grows at least 1.5 times, which the
    visible matter (1.14 times) cannot give.
    """
    near, far = _ngc7331("15.00"), _ngc7331("36.31")

    # The mass inside at both radii, from the visible and the measured speeds.
    seen_near, seen_far = visible_speed(*near[2:]), visible_speed(*far[2:])
    seen_growth = enclosed_pull(seen_far, far[0]) / enclosed_pull(seen_near, near[0])
    grown = enclosed_pull(far[1], far[0]) / enclosed_pull(near[1], near[0])
    return grown > exact("1.5") and seen_growth < exact("1.3")


@theorem
def coma_weighs_a_million_billion_suns_by_the_speeds_of_its_galaxies():
    """Line-of-sight spread 1015 +- 59 km/s (Colless and Dunn 1996, section 3.1), inside 2.5 Mpc.

    X-ray mass from ROSAT, 0.6 to 1.2 million billion suns (Briel et al. 1992, as quoted in
    section 4.2 there), with the Hubble constant taken as 100 km/s/Mpc. The estimate is 1.2 at its
    middle, at the top of the range, and its bounds reach from 0.8 to 1.6. A rule with a 4 for the
    2 gives twice that, which is refused. A rule with a 3 would give 1.8 and its bounds start at
    1.2, so these bounds cannot tell it from the right one.
    """
    # Colless and Dunn 1996, ApJ 458, 435, section 3.1
    spread = measured("1015(59) km/s", "colless-dunn-1996")

    # 2.5 Mpc, and the range of masses from X-rays.
    radius = exact("2.5") * 1000 * kiloparsec
    low, high = exact("0.6e15") * solar_mass, exact("1.2e15") * solar_mass
    return settled_cluster_weighs_what_its_galaxies_say(
        low, high, spread, radius
    ) and not settled_cluster_weighs_what_its_galaxies_say(
        low, high, spread * sqrt(exact(2)), radius
    )


_GALAXIES = [  # name, light (error) and HI mass in 1e9, flat speed (error) in km/s: SPARC Table 1
    ("D631-7", "0.196(9)", "0.290(1)", "57.7(27)"),
    ("F574-1", "6.537(596)", "3.524(1)", "97.8(41)"),
    ("NGC2403", "10.041(28)", "3.199(1)", "131.2(49)"),
    ("NGC3953", "141.301(521)", "2.832(1)", "220.8(61)"),
    ("NGC5033", "110.509(407)", "11.314(1)", "194.2(36)"),
    ("NGC7331", "250.631(693)", "11.067(1)", "239.0(54)"),
    ("UGC04278", "1.307(26)", "1.116(1)", "91.4(48)"),
    ("UGC06917", "6.832(120)", "2.023(1)", "108.7(35)"),
    ("UGC08550", "0.289(9)", "0.288(1)", "56.9(19)"),
]

# The table gives no error for the HI mass, so it has one unit in its last digit.


def _galaxy(light, gas, speed):
    """Its baryon mass and flat speed, with the errors that SPARC table 1 gives."""
    return (
        baryon_mass(measured(light, "sparc-2016"), measured(gas, "sparc-2016")),
        measured(speed + " km/s", "sparc-2016"),
    )


@theorem
def brighter_galaxies_spin_faster_by_a_fourth_power():
    """Nine SPARC galaxies of the best quality, from 57 to 239 km/s, may lie within a factor of 3.

    The bounds, with the constant measured, overlap the factor of 3 and do not settle it. At their
    central values the masses over 47 V^4 are 0.93, 1.85, 0.67, 0.67, 1.05, 0.91, 0.65, 0.93 and
    1.07, in the order of the list. These nine are a sample, and not the hardest cases: of the 87
    galaxies of best quality at 50 km/s or more, 69 are within a factor of 2 and 84 within a
    factor of 3. The other three are UGC 11914 (0.24), UGC 7399 (0.30), and UGC 7125, which is 8.8
    times too heavy: the rule fails for it, even with all the bounds. The bounds include the
    errors of light and speed, and not that of the distance. A mass a millionth of the galaxy's,
    a tenfold mass, or a speed below the range, is refused.
    """
    # The nine galaxies, each as a mass and a speed.
    found = [_galaxy(light, gas, speed) for _, light, gas, speed in _GALAXIES]
    return (
        all(tully_fisher(m, v) for m, v in found)
        and not tully_fisher(*_galaxy("2.712(80)", "4.629(1)", "65.2(21)"))  # UGC 7125
        and not tully_fisher(10 * found[0][0], found[0][1])
        and all(not tully_fisher(m / 1000000, v) for m, v in found)
        and not tully_fisher.applies(found[0][0], quantity("30 km/s"))
        and not tully_fisher.applies(found[0][0], quantity("49 km/s"))
        and tully_fisher.applies(found[0][0], quantity("51 km/s"))
        and tully_fisher.applies(found[0][0], measured("45(2) km/s", "sparc-2016"))
        and not tully_fisher.applies(found[0][0], measured("40(2) km/s", "sparc-2016"))
        and not tully_fisher.applies(-found[0][0], found[0][1])
    )


_LENSES = [  # zl, zs, line-of-sight spread, ring radius in arcseconds: SLACS V, tables 4 and 5
    ("0.2270", "0.9313", "229(18)", "0.96"),
    ("0.1955", "0.6322", "279(14)", "1.53"),
    ("0.1196", "0.1965", "266(13)", "0.79"),
    ("0.2939", "0.5248", "251(19)", "0.69"),
    ("0.3317", "0.5235", "333(23)", "1.16"),
]


def _overlap(x, y):
    """Whether the bounds of two numbers overlap, which is all that `agrees` asks of them."""
    return x.least <= y.most and y.least <= x.most


@theorem
def stars_moving_in_a_galaxy_predict_its_ring_of_light():
    """Bolton et al. 2008, ApJ 682, 964. Spread from the spectrum, ring from the HST image.

    The first five lenses of table 5 whose last column (a good spread) says Yes. The predicted
    ring angle, with the bounds of the spread, overlaps the ring in each (the Hubble constant
    cancels in it, and Planck's matter share, taken exact, moves it by at most 0.12% for one
    standard error, in three of the lenses), and a prediction of half the angle does not for the
    lens with the smallest bounds. The bounds are wide (the square of the spread), so this does
    not test finer than a factor of 2.
    """
    for zl, zs, spread, ring in _LENSES:
        _, d_source, d_between = distances(zl, zs)
        # Bolton et al. 2008, ApJ 682, 964, table 4
        sigma = measured(spread + " km/s", "bolton-2008")
        predicted = isothermal_ring_angle(sigma, d_source, d_between)
        if not _overlap(predicted, exact(ring) * _curved.arcsecond):
            return False

    # The lens with the smallest bounds, at half the predicted angle.
    _, d_source, d_between = distances("0.1955", "0.6322")
    # Bolton et al. 2008, ApJ 682, 964, table 4
    sigma = measured("279(14) km/s", "bolton-2008")
    half = isothermal_ring_angle(sigma, d_source, d_between) / 2
    return not _overlap(half, exact("1.53") * _curved.arcsecond)


@theorem
def the_mass_inside_a_ring_follows_from_its_angle_and_agrees_with_the_stars():
    """SDSS J0037-0942: the ring gives G M, the isothermal sphere gives pi spread^2 r.

    The ring's G M is worked out with the same lens equation that `einstein_ring` then checks, so
    the first two lines of the claim cannot fail, and show only that the range and the signs are
    right. The stars are the independent part: their G M overlaps it and not twice it.
    """
    d_lens, d_source, d_between = distances("0.1955", "0.6322")
    angle = exact("1.53") * _curved.arcsecond
    pull = ring_pull(angle, d_lens, d_source, d_between)
    # Bolton et al. 2008, ApJ 682, 964, table 4
    sigma = measured("279(14) km/s", "bolton-2008")

    # The stars' G M inside the ring: pi spread^2 times the ring's radius.
    stars_say = pi * sigma**2 * angle * d_lens
    return (
        einstein_ring(angle, pull, d_lens, d_source, d_between)
        and not einstein_ring(angle, 2 * pull, d_lens, d_source, d_between)
        and not einstein_ring.applies(exact("1/2"), pull, d_lens, d_source, d_between)
        and _overlap(pull, stars_say)
        and not _overlap(2 * pull, stars_say)
    )


@theorem
def two_images_straddle_the_ring_and_differ_by_one_in_brightness():
    """A source 3 millionths of a radian off a lens whose ring is 2: the images land at 4 and -1.

    Those are millionths of a radian, about 0.6 and 0.4 arcseconds, the scale of a galaxy's ring.
    They are exact because 3^2 + 4 x 2^2 is 25, so the root closes. The images are 5 millionths
    apart, which is Refsdal's eq. (13), the offset and the ring's diameter added in quadrature:
    5^2 = 3^2 + 4^2. They magnify by 16/15 and 1/15, so they differ by exactly one, which is his
    eq. (19): a lens bends light without making any, and the surplus of the brighter image over
    the fainter one is the source's own brightness. The law is shown to refuse an angle outside
    its range, and a wrong pairing.
    """
    millionth = exact("1/1000000")
    ring = 2 * millionth
    offset = 3 * millionth
    outside, inside = image_angles(offset, ring)

    # The quadratic's own two roots, with no square root taken.
    exactly_placed = outside == 4 * millionth and inside == -1 * millionth

    # Refsdal eq. (13): the images are apart by the offset and the ring's diameter in quadrature.
    apart = outside - inside
    quadrature = offset**2 + (2 * ring) ** 2

    # Refsdal eq. (19): the brighter image carries exactly one source's worth more light.
    brighter, fainter = magnification(outside, ring), magnification(inside, ring)

    return (
        exactly_placed
        and a_point_lens_makes_two_images(outside, offset, ring)
        and a_point_lens_makes_two_images(inside, offset, ring)
        and agrees(apart**2, quadrature)
        and brighter == exact("16/15")
        and fainter == exact("1/15")
        and brighter - fainter == 1
        and not a_point_lens_makes_two_images(outside, offset, 3 * millionth)
        and not a_point_lens_makes_two_images.applies(exact("1/50"), offset, ring)
    )


@theorem
def refsdals_example_gives_a_ring_0_055_arcseconds_across():
    """A star like the Sun 10 parsecs away, with a second star 100 parsecs away behind it.

    Refsdal works this out on his p. 300 and gets a ring 5.5 x 10^-2 arcseconds across. His value
    is quoted to two figures, so it is taken with a bound of one in the last of them. This checks
    the lens equation against the arithmetic of the paper it comes from, not against nature: for
    that, see `stars_moving_in_a_galaxy_predict_its_ring_of_light`. The distances are the plain
    ones of a static space, which is what his nearby example asks for.
    """
    parsec = _expansion.parsec
    d_lens, d_source = 10 * parsec, 100 * parsec
    d_between = d_source - d_lens
    pull = _G * solar_mass

    # The ring's angle from its centre, and the diameter that Refsdal quotes.
    ring = ring_angle(pull, d_lens, d_source, d_between)
    quoted = measured("5.5(1)e-2", "refsdal-1964") * _curved.arcsecond

    return (
        einstein_ring(ring, pull, d_lens, d_source, d_between)
        and _overlap(2 * ring, quoted)
        and not _overlap(ring, quoted)
    )


@theorem
def a_gas_cloud_collapses_only_beyond_the_jeans_length():
    """Followed on a grid: ripples at 1.5 and 1.1 Jeans lengths double, at 0.9 and 0.6 they ring."""
    speed, density = quantity("0.2 km/s"), quantity("1e-18 kg/m^3")
    jeans = jeans_length(speed, density)

    # Ripples longer and shorter than the Jeans length, far from it and near.
    long_, short = exact("1.5") * jeans, exact("0.6") * jeans
    grows, rings = _ripple_doubles(speed, density, long_), _ripple_doubles(speed, density, short)
    near_long, near_short = exact("1.1") * jeans, exact("0.9") * jeans
    return (
        jeans_collapse(grows is not None, speed, density, long_)
        and jeans_collapse(rings is not None, speed, density, short)
        and jeans_collapse(
            _ripple_doubles(speed, density, near_long) is not None, speed, density, near_long
        )
        and jeans_collapse(
            _ripple_doubles(speed, density, near_short) is not None, speed, density, near_short
        )
        and not jeans_collapse(True, speed, density, short)
        and doubling_time.applies(speed, density, long_)
        and not doubling_time.applies(speed, density, short)
        and not doubling_time.applies(speed, density, exact("1.099") * jeans)
        and doubling_time.applies(speed, density, exact("1.101") * jeans)
        and not doubling_time.applies(-speed, density, long_)
        and not doubling_time.applies(speed, -density, long_)
        and not doubling_time.applies(speed, density, -long_)
    )


@theorem
def a_cloud_falls_in_as_half_of_a_degenerate_orbit():
    """A shell dropped from rest falls for half the period of an orbit of half its size."""
    density, start = quantity("1e-18 kg/m^3"), quantity("1 au")

    # The mass inside the shell, as a pull.
    pull = _G * 4 * pi / 3 * density * start**3

    # An orbit squeezed flat, from the start to the middle, is half its size.
    # Half of its period is the fall.
    half_orbit = _orbits.orbit_period(start / 2, pull) / 2
    return agrees(free_fall_time(density), half_orbit) and not free_fall_time.applies(-density)


@theorem
def dark_energy_slows_the_growth_of_lumps_after_the_size_passes_a_half():
    """In matter alone lumps would double from size 1/2 to 1. With dark energy, less."""
    # The raw steps, from a size of 1/2 to 1, where the formula is refused.
    grown = growth_factor.raw(exact("1/2"), exact(1))
    return (
        not growth_factor.applies(exact("1/2"), exact(1))
        and not growth_factor.applies(exact("1/100"), exact("1/10"))
        and growth_factor.applies(exact("101/10000"), exact("1/10"))
        and not growth_factor.applies(exact("1/20"), exact("2096/10000"))
        and not growth_factor.applies(exact("1/20"), exact(0))
        and not growth_factor.applies(exact("1/20"), -exact("1/10"))
        and not growth_factor.applies(exact("1/10"), exact("1/40"))
        and growth_factor.applies(exact("1/10"), exact("1/10"))
        and grown < exact("19/10")
        and growth_factor(exact("1/20"), exact("1/5")) == 4
    )


@theorem
def the_share_of_matter_in_the_growth_equation_is_the_friedmann_one():
    """The share of matter, w, is the matter term over the squared rate of expansion."""
    size = exact("1/3")

    # The rate at a size of 1/3, in units of today's, and w as the growth
    # equation has it.
    rate = _expansion.expansion_rate(size, exact(1), _PLANCK_MATTER)
    w = _PLANCK_MATTER / (_PLANCK_MATTER + (1 - _PLANCK_MATTER) * size**3)
    return agrees(w, _PLANCK_MATTER / (size**3 * rate**2))


@theorem
def an_isothermal_galaxy_shears_light_by_its_mean_less_its_local_convergence():
    """SDSS J0037-0942 as an isothermal sphere, Sigma = sigma^2 / (2 G xi) (equation 3.16). At two
    and five ring radii its convergence is theta_E / (2 theta) (equation 3.17), and its shear,
    theta_E / (2 theta) (equation 3.18), is the mean convergence inside less the local one. Twice
    that shear is refused. The spread is taken at its middle, as the profile's parameter.
    """
    d_lens, d_source, d_between = distances("0.1955", "0.6322")
    # Bolton et al. 2008, ApJ 682, 964, table 4. Only the middle: the spread is a parameter of the
    # profile here, and its error would count twice in a difference of two convergences.
    sigma = middle(measured("279(14) km/s", "bolton-2008"))
    ring = isothermal_ring_angle(sigma, d_source, d_between)
    for times in (2, 5):
        reach = times * ring * d_lens
        local = convergence(sigma**2 / (2 * _G * reach), d_lens, d_source, d_between)
        # The mass inside the disc, pi sigma^2 xi / G, over its area.
        mean = convergence(sigma**2 / (_G * reach), d_lens, d_source, d_between)
        shear = 1 / (2 * times)
        if not (
            agrees(local, ring / (2 * times * ring))
            and tangential_shear(shear, mean, local)
            and not tangential_shear(2 * shear, mean, local)
        ):
            return False
    return True


@theorem
def a_ring_holds_the_critical_density_on_average():
    """Inside an Einstein ring the mean convergence is 1: the lens equation makes the mass in the
    ring pi (theta_E D_l)^2 Sigma_cr. For SDSS J0037-0942 (1.53 arcseconds), from `ring_pull`.
    This follows from the lens equation and cannot fail: it shows that Sigma_cr is the ring's
    density, and that the law applies on one side of its range and not the other.
    """
    d_lens, d_source, d_between = distances("0.1955", "0.6322")
    angle = exact("1.53") * _curved.arcsecond
    mass = ring_pull(angle, d_lens, d_source, d_between) / _G
    mean = convergence(mass / (pi * (angle * d_lens) ** 2), d_lens, d_source, d_between)
    return (
        agrees(mean, 1)
        and not agrees(mean, 2)
        and tangential_shear(exact("1/2"), mean, exact("1/2"))
        and tangential_shear.applies(0, 0, 0)
        and not tangential_shear.applies(exact("1/2"), mean, exact("-1/2"))
    )


@theorem
def a_flat_rotation_curve_rocks_root_two_times_faster_than_it_turns():
    """A flat, a Kepler and a solid-body curve rock sqrt(2), 1 and 2 times as fast as they turn.

    In each the rocking squared is exactly -4 B times A - B, which is Oort's way of writing it, and
    A - B is the turning rate itself. The squares hold exactly, not to a tolerance: 2, 1 and 4 times
    the turning rate squared. The rocking rate itself is the root of those, and a root of 2 carries
    a bound, so the squares are what is compared here. The speed and the radius are exact round
    figures, 220 km/s at 2.4e20 metres, about 7.8 kiloparsecs: the kiloparsec itself is measured,
    and two measured quantities can never be told apart exactly, however the algebra goes.
    """
    speed, radius = quantity("220 km/s"), quantity("2.4e20 m")
    rate = turning_rate(speed, radius)
    flat, kepler, solid = exact(0), exact("-1/2"), exact(1)
    oort = all(
        epicycle_squared(speed, radius, slope)
        == -4
        * oort_b(speed, radius, slope)
        * (oort_a(speed, radius, slope) - oort_b(speed, radius, slope))
        and oort_a(speed, radius, slope) - oort_b(speed, radius, slope) == rate
        for slope in (flat, kepler, solid)
    )
    return (
        oort
        and epicycle_squared(speed, radius, flat) == 2 * rate**2
        and epicycle_squared(speed, radius, kepler) == rate**2
        and epicycle_squared(speed, radius, solid) == 4 * rate**2
    )


@theorem
def the_oort_constants_give_the_speed_the_milky_way_s_own_curve_shows():
    """Gaia DR1 gives A = 15.3(4) and B = -11.9(4) km/s/kpc (Bovy 2017, abstract and table 1).

    The Sun is 8274.9(93) parsecs out (GRAVITY 2021), so the disc turns at 27.2 +- 2.5 km/s for
    each kiloparsec and carries the Sun at 225 km/s, with bounds from 204 to 246. The rotation curve
    from APOGEE and Gaia gives 229.0(2) km/s there (Eilers, Hogg, Rix and Ness 2019, table 1), 1.7%
    above the middle and well inside those bounds. The proper motions behind A and B and the spectra
    behind the curve are separate measurements, and neither used this rule. Twice B would put the
    turning rate at 39.1 km/s for each kiloparsec, so the slowest speed the rule would then allow is
    263 km/s, above the 229.6 the measurement reaches: that is refused. A disc that does not turn,
    or a radius of nothing, is outside the range.
    """
    a = measured("15.3(4)", "bovy-2017") * _per_kiloparsec
    b = -measured("11.9(4)", "bovy-2017") * _per_kiloparsec
    radius = measured("8274.9(93)", "gravity-2021") * _expansion.parsec
    speed = measured("229.0(2) km/s", "eilers-2019")
    return (
        oort_constants_set_the_circular_speed(a, b, speed, radius)
        and not oort_constants_set_the_circular_speed(a, 2 * b, speed, radius)
        and oort_constants_set_the_circular_speed.applies(a, b, speed, radius)
        and not oort_constants_set_the_circular_speed.applies(b, a, speed, radius)
        and not oort_constants_set_the_circular_speed.applies(a, b, speed, 0 * radius)
    )


# Toomre, On the gravitational stability of a disk of stars, ApJ 139, 1217 (1964),
# doi:10.1086/147861: fig. 5 and equations 63, 65, 67 and 68.
_TOOMRE = "Toomre, ApJ 139, 1217 (1964), doi:10.1086/147861, equation 65"
# The top of the neutral curve of fig. 5, sigma^2 alpha_crit^2 / kappa^2, as Toomre prints it.
_TOOMRE_PEAK = exact("0.2857")


def toomre_least_spread_squared(kappa_squared, surface_density):
    """The square of the least radial spread of speeds that keeps a disc of stars from rings.

    Toomre's equation 65: sigma_min = 0.2857^(1/2) kappa / alpha_crit = 3.36 G mu / kappa, with
    alpha_crit = kappa^2 / (2 pi G mu) the shortest stable wavenumber of a cold disc (equation 63).
    It is given squared, which keeps it exact.
    """
    _need_positive(_per_kiloparsec**2, kappa_squared=kappa_squared)
    _need_positive(_kg / _m**2, surface_density=surface_density)
    return _TOOMRE_PEAK * (2 * pi * _G * surface_density) ** 2 / kappa_squared


def cold_disc_longest_unstable_wave(kappa_squared, surface_density):
    """lambda_crit = 4 pi^2 G mu / kappa^2: with no spread of speeds, rings longer than this are
    held by the rotation (Toomre's equations 22 and 63); without rotation none would be."""
    _need_positive(_per_kiloparsec**2, kappa_squared=kappa_squared)
    _need_positive(_kg / _m**2, surface_density=surface_density)
    return 4 * pi**2 * _G * surface_density / kappa_squared


def _a_turning_disc_of_stars(stable, spread, kappa_squared, surface_density):
    """The disc turns, kappa^2 above zero, its spread and density are positive, and `stable` is
    true or false."""
    return (
        isinstance(stable, bool)
        and spread > 0 * _kms
        and kappa_squared > 0 * _per_kiloparsec**2
        and surface_density > 0 * _kg / _m**2
    )


@law(when=_a_turning_disc_of_stars, source=_TOOMRE)
def toomre_stars_steady_a_disc(stable: bool, spread, kappa_squared, surface_density):
    """A thin disc of stars is stable to rings exactly when its radial spread of speeds reaches
    Toomre's least, 3.36 G mu / kappa.

    For rings (axisymmetric disturbances) shorter than the radius, in a disc whose stars have
    nearly Gaussian speeds. A sheet that does not turn (kappa^2 = 0) is refused: with no rotation
    every long enough ring grows whatever the spread (equation 64), so there is no least spread.
    """
    least = toomre_least_spread_squared(kappa_squared, surface_density)
    return stable == (spread**2 >= least)


# Treu, Strong Lensing by Galaxies, Annu. Rev. Astron. Astrophys. 48, 87 (2010),
# doi:10.1146/annurev-astro-081309-130924, arXiv:1003.5567: equation 1, the time-delay surface.
_TREU = "Treu, Annu. Rev. Astron. Astrophys. 48, 87 (2010), equation 1"


def _two_images(delay, near, far, lens_redshift, d_lens, d_source, d_between):
    """Two images on opposite sides of the lens, the nearer above zero, at plain-number angles."""
    return 0 < near < far and lens_redshift >= 0


@law(when=_two_images, source=_TREU)
def isothermal_time_delay(delay, near, far, lens_redshift, d_lens, d_source, d_between):
    """Light from the image nearer an isothermal lens arrives later, by
    (1 + z_l) D_l D_s (far^2 - near^2) / (2 c D_ls).

    Equation 1 with the isothermal potential psi = theta_E |theta|: the images sit at theta_E plus
    and minus the source's offset, and the difference of the time-delay surface between them is
    this. Angles are in radians. When the source is as far out as the ring the nearer image
    shrinks to nothing (near = 0) and only one is left, so the law refuses.
    """
    scale = (1 + lens_redshift) * d_lens * d_source / (_c * d_between)
    return agrees(delay, scale * (far**2 - near**2) / 2)


@theorem
def the_suns_neighbourhood_needs_23_to_35_kilometres_a_second_of_spread():
    """Toomre: mu = 50 to 65 suns per square parsec and kappa = 2 (-B)^(1/2) (A - B)^(1/2) = 27 to
    32 km/s/kpc ask for a radial spread of 22.5 to 35 km/s (equation 67), and leave a cold disc
    unstable up to 8.5 to 15 kpc (equation 68).

    The light, fast-turning end uses A = 15 and B = -10, and the heavy, slow one A = 19.5 and
    B = -6.9, all in km/s/kpc, as he does. A spread of 20 km/s is short at either end, 36 enough at
    both. A disc that does not turn is refused.
    """
    per_area = solar_mass / _expansion.parsec**2
    light = (-4 * (-10) * (15 + 10) * _per_kiloparsec**2, 50 * per_area)
    heavy = (
        -4 * exact("-6.9") * (exact("19.5") + exact("6.9")) * _per_kiloparsec**2,
        65 * per_area,
    )
    low, high = (toomre_least_spread_squared(*disc) for disc in (light, heavy))
    short = [cold_disc_longest_unstable_wave(*disc) / kiloparsec for disc in (light, heavy)]
    return (
        (quantity("22.5 km/s") ** 2 < low < quantity("23 km/s") ** 2)
        and (quantity("34.5 km/s") ** 2 < high < quantity("35.5 km/s") ** 2)
        and exact("8.4") < short[0] < exact("8.6")
        and exact("15") < short[1] < exact("15.2")
        and all(
            toomre_stars_steady_a_disc(False, quantity("20 km/s"), *disc)
            and toomre_stars_steady_a_disc(True, quantity("36 km/s"), *disc)
            for disc in (light, heavy)
        )
        and not toomre_stars_steady_a_disc.applies(
            True, quantity("36 km/s"), 0 * light[0], light[1]
        )
    )


@theorem
def the_isothermal_delay_is_the_difference_of_the_time_delay_surface():
    """Equation 1 with psi = theta_E |theta|, at images theta_E + beta and -(theta_E - beta)."""
    near, far = unknown("near", "", above=0), unknown("far", "", above=0)
    ring, offset = (far + near) / 2, (far - near) / 2

    def surface(at, distance):
        return (at - offset) ** 2 / 2 - ring * distance

    return show(surface(-near, near) - surface(far, far) == (far**2 - near**2) / 2)


@theorem
def sdss_j0037_would_delay_a_source_halfway_to_its_ring_by_weeks():
    """Treu: galaxy lenses delay their images by weeks to months (section 6.1.1).

    SDSS J0037-0942 as an isothermal sphere with a spread of 279 km/s (its middle, as a parameter
    of the profile), and a source half of the ring angle off its centre: images at 3/2 and 1/2 of
    the ring, about two months apart. A source as far off as the ring leaves one image, refused.
    """
    d_lens, d_source, d_between = distances("0.1955", "0.6322")
    ring = isothermal_ring_angle(
        middle(measured("279(14) km/s", "bolton-2008")), d_source, d_between
    )
    geometry = (exact("0.1955"), d_lens, d_source, d_between)
    scale = (1 + geometry[0]) * d_lens * d_source / (_c * d_between)
    delay = scale * ring**2
    return (
        30 * quantity("1 day") < delay < 90 * quantity("1 day")
        and isothermal_time_delay(delay, ring / 2, 3 * ring / 2, *geometry)
        and not isothermal_time_delay(2 * delay, ring / 2, 3 * ring / 2, *geometry)
        and not isothermal_time_delay.applies(delay, 0 * ring, 2 * ring, *geometry)
    )


@theorem
def an_isothermal_sphere_of_stars_holds_a_flat_curve_at_root_two_times_its_spread():
    """Stars spread alike at every radius, with a density falling as r^-2 and orbits every way.

    Jeans gives a pull of 2 sigma^2 r, and `circular_speed`, from Newton's orbits alone, turns it
    into a circle at sqrt(2) sigma at every radius: the flat curve of the isothermal sphere.
    200 km/s at 10^20 and at 10^21 metres.
    """
    spread = quantity("200 km/s")
    found = []
    for radius in (quantity("1e20 m"), quantity("1e21 m")):
        pull = jeans_pull(spread, radius, 2, 0, 0)
        found.append(
            agrees(circular_speed(pull, radius) ** 2, 2 * spread**2)
            and jeans_equation_sets_the_mass(pull, spread, radius, 2, 0, 0)
        )
    return all(found)


@theorem
def a_plummer_cluster_holds_the_mass_its_density_says():
    """A Plummer sphere of mass M and scale a (Plummer 1911), with orbits every way alike.

    Its density goes as (1 + r^2/a^2)^(-5/2), and its spread squared is G M / (6 sqrt(r^2 + a^2)),
    from its distribution function (Dejonghe, MNRAS 224, 13 (1987)). At r = 3/4 a the slopes are
    9/5 and 9/25, and Jeans gives G M r^3 / (r^2 + a^2)^(3/2), 27/125 of the whole, which is what
    the density holds inside that radius. The spread is not independent of Jeans: both come from
    the same steady model. The numbers make a globular cluster of 230,000 suns: a = 4e16 m, and
    G M = 3e25 m^3/s^2, so the spread at r = 3e16 m is exactly 10 km/s.
    """
    whole, scale, radius = quantity("3e25 m^3 s^-2"), quantity("4e16 m"), quantity("3e16 m")
    reach = quantity("5e16 m")  # sqrt(r^2 + a^2), a 3-4-5 triangle.
    spread = quantity("10 km/s")
    share = exact("3/5")  # r / sqrt(r^2 + a^2), a number without units.
    density_fall, spread_fall = 5 * share**2, share**2
    inside = whole * share**3
    return (
        reach**2 == radius**2 + scale**2
        and radius == share * reach
        and spread**2 == whole / (6 * reach)
        and jeans_pull(spread, radius, density_fall, spread_fall, 0) == inside
        and inside == whole * exact("27/125")
        and jeans_equation_sets_the_mass(inside, spread, radius, density_fall, spread_fall, 0)
    )


@theorem
def orbits_that_circle_need_more_mass_than_radial_ones():
    """With the same spread along the radius, beta below 0 needs a heavier pull than beta above.

    Stars on radial orbits (beta = 1/2) push outward less, so less mass holds them, and stars
    that circle (beta = -1/2) more. A cloud whose slopes and leaning leave no pull, or a beta
    above 1, are refused.
    """
    spread, radius = quantity("10 km/s"), quantity("1e19 m")
    radial = jeans_pull(spread, radius, 3, 0, exact("1/2"))
    circling = jeans_pull(spread, radius, 3, 0, exact("-1/2"))
    return (
        radial < jeans_pull(spread, radius, 3, 0, 0) < circling
        and radial == 2 * radius * spread**2
        and not jeans_equation_sets_the_mass.applies(radial, spread, radius, 1, 0, 1)
        and not jeans_equation_sets_the_mass.applies(radial, spread, radius, 3, 0, exact("3/2"))
    )


# How many lumps of each mass (Press and Schechter 1974, section III a). Seeds of matter lie at
# random, so the mass in a volume V wanders by sigma sqrt(V), and its share delta_* = sigma /
# (rho sqrt V) falls as M^(-1/2). A region overdense by delta when the universe has size R1 stops
# expanding at about R2 = R1 / delta and falls together into one lump. The share of volumes bound
# by R2 is then 1/2 erfc(R1 rho^(1/2) M^(1/2) / (2^(1/2) R2 sigma)) (eq. 11); the underdense half
# of the mass falls onto them later, which doubles it (Appendix). So the lumps number
# n(M) = (2 rho / M) dP/dM = rho / (sqrt(2 pi) M*^2) (M / M*)^(-3/2) exp(-M / 2 M*) (eq. 13), with
# M* = (sigma^2 / rho) (R2 / R1)^2 the mass at which the typical lump has formed.
_PRESS_SCHECHTER = (
    "Press and Schechter, Formation of galaxies and clusters of galaxies by self-similar "
    "gravitational condensation, ApJ 187, 425 (1974), doi:10.1086/152650"
)
_MASS_SPREAD = quantity("1 kg^2 m^-3")


def lump_mass_scale(variance, density, growth):
    """The mass of the typical lump after the universe has grown by R2 / R1 from seeds of
    variance sigma^2 per volume and density rho: M* = (sigma^2 / rho) (R2 / R1)^2. With seeds all
    of mass m, sigma^2 = m rho, so M* is m (R2 / R1)^2."""
    _need_positive(_MASS_SPREAD, variance=variance)
    _need_positive(_rho, density=density)
    if not quantity("1") <= growth:
        raise ChemError(f"the growth must be at least 1: it is {growth}")
    return variance / density * growth**2


def lump_density(mass_, scale, density):
    """How many lumps there are per volume and per unit of mass: rho / (sqrt(2 pi) M*^2) (M /
    M*)^(-3/2) exp(-M / 2 M*) (Press and Schechter 1974, eq. 13)."""
    _need_positive(_kg, mass=mass_, typical_mass=scale)
    _need_positive(_rho, density=density)
    x = mass_ / scale
    return density / (sqrt(2 * pi) * scale**2) * exp(-exact("3/2") * log(x) - x / 2)


def _lumps_that_have_formed(number, mass_, scale, density):
    """The masses, the density, and the number are above zero, the number is per volume and per
    mass, and the mass is at most five typical masses: past that lies under 3 percent of the mass,
    where the form was not tested."""
    kinds = [(mass_, _kg), (scale, _kg), (density, _rho), (number, _rho / _kg**2)]
    return (
        all(
            isinstance(x, Quantity) and x.dimension == unit.dimension and x > 0 * unit
            for x, unit in kinds
        )
        and mass_ <= 5 * scale
    )


@law(when=_lumps_that_have_formed, source=_PRESS_SCHECHTER + ", section III a, eq. 13")
def press_schechter(number, mass_, scale, density):
    """Lumps of mass M number rho / (sqrt(2 pi) M*^2) (M / M*)^(-3/2) exp(-M / 2 M*) per volume
    and per unit of mass.

    Approximate: a linear estimate, for seeds placed at random (the case of most variance) in a
    universe of matter alone. That the underdense half of the mass doubles the lumps without
    changing their spread, and that lumps on the border of two volumes are not counted twice,
    are taken to be right to order unity.
    """
    return agrees(number, lump_density(mass_, scale, density))


def _mass_below(share):
    """The share of all the mass in lumps lighter than share M*, as an area under n(M) M from 0,
    found without erf: rho / sqrt(2 pi) times x^(-1/2) exp(-x / 2), over rho."""
    area = _calculus.integral_from_zero(
        lambda x: _calculus.exponential(-x / 2) / sqrt(2 * pi), exact("1/2"), share
    )
    return area


@theorem
def lumps_lighter_than_twice_m_star_hold_erf_1_of_the_mass():
    """The mass in lumps lighter than M is rho erf(sqrt(M / 2 M*)), from eq. 11 doubled; summed
    from eq. 13 up to 2 M*, it is erf(1), 84 percent, and so all of it in the end."""
    return agrees(_mass_below(exact(2)), erf(exact(1)))


@theorem
def the_median_lump_is_a_quarter_of_the_cutoff():
    """Half the mass is in lumps lighter than 0.455 M*, about a quarter of the cutoff mass
    2 M*, where the exponent reaches 1 (Press and Schechter, section III c)."""
    return erf(sqrt(exact("0.22"))) < exact("1/2") < erf(sqrt(exact("0.235")))


@theorem
def seeds_since_recombination_grow_two_million_fold():
    """From z = 1500 the universe grew 1500-fold, and seeds all of one mass grow 1500^2 = 2.25
    million-fold into the typical lump (section VI: 2 x 10^6)."""
    seed, rho = quantity("3e7 kg"), quantity("1e-27 kg m^-3")
    typical = lump_mass_scale(seed * rho, rho, 1500)
    return typical == seed * 1500**2


@theorem
def lumps_far_past_the_cutoff_are_not_counted():
    """At M* the count is rho / (sqrt(2 pi e) M*^2); at ten M* the law does not apply."""
    scale, rho = quantity("1e44 kg"), quantity("2.7e-27 kg m^-3")
    at_scale = lump_density(scale, scale, rho)
    return (
        agrees(at_scale, rho / (sqrt(2 * pi * exp(1)) * scale**2))
        and press_schechter(at_scale, scale, scale, rho)
        and not press_schechter(2 * at_scale, scale, scale, rho)
        and not press_schechter.applies(at_scale, 10 * scale, scale, rho)
    )
