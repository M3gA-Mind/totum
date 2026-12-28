"""Small-strain elasticity of isotropic solids in three Cartesian directions."""

use("sources")
_tensors = use("tensors")
_constants = use("constants")
_source = "Landau and Lifshitz, Theory of Elasticity, 3rd ed., sections 2 to 4"
_limit = exact("1/1000")
_zero_stress = quantity("0 Pa")
_stress, _bulk, _shear, _young = (
    unknown(name, "Pa") for name in ("stress", "bulk modulus", "shear modulus", "Young modulus")
)
_strain, _spherical, _poisson = (
    unknown(name) for name in ("strain", "diagonal trace", "Poisson ratio")
)


def _small_component(stress, strain, spherical_strain, bulk, shear):
    """The strain component has magnitude below 1/1000 and the diagonal trace below 3/1000."""
    return (
        -_limit < strain,
        strain < _limit,
        -3 * _limit < spherical_strain,
        spherical_strain < 3 * _limit,
    )


def _stress_component(strain, spherical_strain, bulk, shear):
    """Calculate the stress component from the volumetric and shear response."""
    return 2 * shear * strain + (bulk - 2 * shear / 3) * spherical_strain


@law(
    when=_small_component,
    over=(_stress, _strain, _spherical, _bulk, _shear),
    source=_source,
    agreement=True,
)
def isotropic_hooke(stress, strain, spherical_strain, bulk, shear):
    """An isotropic solid has stress σᵢⱼ = 2G εᵢⱼ + (K - 2G/3) δᵢⱼ tr ε.

    Take the trace of the strain tensor for a diagonal component and zero for a
    shear component. K is the bulk modulus and G the shear modulus. The strain
    component has magnitude below 1/1000 and the diagonal trace below 3/1000.
    Positive K and G describe a stable material.
    """
    return stress, _stress_component(strain, spherical_strain, bulk, shear)


def stress_tensor(strain, bulk, shear):
    """Compute the symmetric stress tensor in pascals from a dimensionless 3 by 3 strain table.

    Supply a symmetric Cartesian strain tensor with each component below a thousandth in
    magnitude, and positive bulk and shear moduli. Entries are in row order. A positive
    normal stress is a pull. The table keeps quantities and their bounds without packing.
    """
    if strain.sizes != (3, 3):
        raise ChemError("the strain tensor needs a 3 by 3 table")
    entries = strain.entries
    for i, j in ((1, 3), (2, 6), (5, 7)):
        if entries[i] is not entries[j] and entries[i] != entries[j]:
            raise ChemError("the strain tensor must be symmetric")
    if not all(abs(x) < _limit for x in entries):
        raise ChemError("the strain components must be below a thousandth in magnitude")
    if not all(_positive_moduli(0, bulk, shear)):
        raise ChemError("the bulk and shear moduli must be positive")

    trace = entries[0] + entries[4] + entries[8]
    diagonal = [_stress_component(entries[k], trace, bulk, shear) for k in (0, 4, 8)]
    xy, xz, yz = (_stress_component(entries[k], 0, bulk, shear) for k in (1, 2, 5))
    xx, yy, zz = diagonal
    return _tensors.Table((3, 3), (xx, xy, xz, xy, yy, yz, xz, yz, zz))


_divergence = unknown("stress divergence component", "N/m^3")
_force = unknown("body force density component", "N/m^3")


_density = unknown("mass density", "kg/m^3")
_acceleration = unknown("acceleration", "m/s^2")


@law(
    always="Local momentum balance in a Newtonian continuum.",
    over=(_divergence, _force, _density, _acceleration),
    source="Landau and Lifshitz, Theory of Elasticity, 3rd ed., sections 2 and 22",
    agreement=True,
)
def momentum_balance(divergence, body_force, density, acceleration):
    """The divergence of stress plus body force per volume equals density times acceleration."""
    return divergence + body_force, density * acceleration


@law(
    always="A body at rest has zero net force density in each direction.",
    over=(_divergence, _force),
    from_=[(momentum_balance, (_divergence, _force, quantity("1 kg/m^3"), quantity("0 m/s^2")))],
    agreement=True,
)
def static_equilibrium(divergence, body_force):
    """In static equilibrium each component of div(stress) + body force is zero.

    Supply the sum over j of the x_j partial derivatives of stress_ij and the body force
    per volume in the same direction.
    """
    return divergence + body_force, quantity("0 N/m^3")


def _positive_moduli(value, bulk, shear):
    """The bulk and shear moduli are positive."""
    return bulk > _zero_stress, shear > _zero_stress


def _poisson_range(poisson, bulk, shear):
    """The bulk and shear moduli are positive, and Poisson's ratio is between -1 and 1/2."""
    return (*_positive_moduli(poisson, bulk, shear), poisson > -1, poisson < exact("1/2"))


# Set the axial strain to a small positive value and the two transverse strains
# to minus Poisson's ratio times that strain. The transverse stress is zero.
_pull = exact("1/4000")
_trace = _pull * (1 - 2 * _poisson)
_lateral = (isotropic_hooke, (_zero_stress, -_pull * _poisson, _trace, _bulk, _shear))


@law(
    when=_poisson_range,
    over=(_poisson, _bulk, _shear),
    from_=[_lateral],
    example=[_poisson == 0, _bulk == quantity("2 Pa"), _shear == quantity("3 Pa")],
    agreement=True,
)
def poisson_ratio(poisson, bulk, shear):
    """The lateral contraction per axial extension in a pull is nu = (3K - 2G)/(6K + 2G).

    The bulk and shear moduli are positive, and Poisson's ratio is between -1 and 1/2.
    """
    return 2 * poisson * (3 * bulk + shear), 3 * bulk - 2 * shear


_uniaxial_response = [
    _lateral,
    (isotropic_hooke, (_young * _pull, _pull, _trace, _bulk, _shear)),
]
_uniaxial_example = [
    _young == quantity("6 Pa"),
    _poisson == 0,
    _bulk == quantity("2 Pa"),
    _shear == quantity("3 Pa"),
]


def _lateral_strain_range(young, bulk, shear, poisson):
    """The material has a Poisson ratio above minus one and below one half."""
    return poisson > -1, poisson < exact("1/2")


@law(
    when=_positive_moduli,
    over=(_young, _bulk, _shear),
    context=(_poisson,),
    assuming=_lateral_strain_range,
    from_=_uniaxial_response,
    example=_uniaxial_example,
    agreement=True,
)
def youngs_modulus(young, bulk, shear):
    """Young's modulus for a pull with free lateral faces is E = 9KG/(3K + G).

    The bulk and shear moduli are positive. The axial stress divided by the axial
    strain gives E, and the lateral stress vanishes.
    """
    return young * (3 * bulk + shear), 9 * bulk * shear


def _young_and_poisson_range(modulus, young, poisson):
    """The two moduli are positive, and Poisson's ratio is between -1 and 1/2."""
    return modulus > _zero_stress, young > _zero_stress, poisson > -1, poisson < exact("1/2")


def _bulk_from_young_factor(poisson):
    return 3 * (1 - 2 * poisson)


def _shear_from_young_factor(poisson):
    return 2 * (1 + poisson)


@law(
    when=_young_and_poisson_range,
    over=(_bulk, _young, _poisson),
    context=(_shear,),
    from_=_uniaxial_response,
    example=_uniaxial_example,
    agreement=True,
)
def bulk_modulus_from_young(bulk, young, poisson):
    """Bulk modulus is E / (3 (1 - 2 nu)) for isotropic elasticity.

    The two moduli are positive, and Poisson's ratio is between -1 and 1/2.
    Sum the three normal stresses in a pull with free lateral faces.
    """
    return bulk * _bulk_from_young_factor(poisson), young


@law(
    when=_young_and_poisson_range,
    over=(_shear, _young, _poisson),
    context=(_bulk,),
    from_=_uniaxial_response,
    example=_uniaxial_example,
    agreement=True,
)
def shear_modulus_from_young(shear, young, poisson):
    """Shear modulus is E / (2 (1 + nu)) for isotropic elasticity.

    The two moduli are positive, and Poisson's ratio is between -1 and 1/2.
    Subtract the transverse stress from the axial stress in a pull with free lateral faces.
    """
    return shear * _shear_from_young_factor(poisson), young


def _small_dilation(stress, bulk, volume_strain):
    """The volume strain has magnitude below 3/1000 and the bulk modulus is positive."""
    return -3 * _limit < volume_strain, volume_strain < 3 * _limit, bulk > _zero_stress


@law(
    when=_small_dilation,
    over=(_stress, _bulk, _spherical),
    from_=[(isotropic_hooke, (_stress, _spherical / 3, _spherical, _bulk, _bulk))],
    agreement=True,
)
def bulk_modulus(stress, bulk, volume_strain):
    """Under uniform dilation, mean tensile stress equals K times the volume strain.

    The volume strain has magnitude below 3/1000 and the bulk modulus is positive.
    """
    return stress, bulk * volume_strain


def _small_shear(stress, shear, engineering_strain):
    """The engineering shear strain has magnitude below 2/1000 and the shear modulus is positive."""
    return -2 * _limit < engineering_strain, engineering_strain < 2 * _limit, shear > _zero_stress


@law(
    when=_small_shear,
    over=(_stress, _shear, _strain),
    from_=[(isotropic_hooke, (_stress, _strain / 2, 0, _shear, _shear))],
    agreement=True,
)
def shear_modulus(stress, shear, engineering_strain):
    """Shear stress equals G times the engineering shear strain, twice the tensor shear strain.

    The engineering shear strain has magnitude below 2/1000 and the shear modulus is positive.
    """
    return stress, shear * engineering_strain


def _small_strain(stress, stiffness, strain):
    """The strain has magnitude below one thousandth."""
    return -_limit < strain, strain < _limit


def _elastic_constants(stress, stiffness, strain, bulk, shear, poisson):
    """The two stiffnesses are positive, with a Poisson ratio from -1 to 1/2."""
    return bulk > quantity("0 Pa"), shear > quantity("0 Pa"), poisson > -1, poisson < exact("1/2")


@law(
    when=_small_strain,
    over=(_stress, _young, _strain),
    context=(_bulk, _shear, _poisson),
    assuming=_elastic_constants,
    from_=[
        (youngs_modulus, (_young, _bulk, _shear, _poisson)),
        (poisson_ratio, (_poisson, _bulk, _shear)),
        (
            isotropic_hooke,
            (_stress, _strain, (1 - 2 * _poisson) * _strain, _bulk, _shear),
        ),
    ],
    example=[
        _stress == quantity("100 MPa"),
        _young == quantity("200 GPa"),
        _strain == exact("1/2000"),
        _bulk == quantity("100 GPa"),
        _shear == quantity("600 GPa") / 7,
        _poisson == exact("1/6"),
    ],
    agreement=True,
)
def hooke(stress, stiffness, strain):
    """A solid stretches in proportion to the force per area on it.

    The strain has magnitude below one thousandth. The lateral faces are free,
    so the two transverse strains are -Poisson's ratio times the axial strain and
    `stiffness` is Young's modulus.
    """
    return stress, stiffness * strain


@theorem
def uniaxial_hooke_checks_both_sides_of_the_strain_limit():
    """The uniaxial specialization has a strict small-strain range."""
    stiffness = quantity("200 GPa")
    return hooke(quantity("100 MPa"), stiffness, _limit / 2) and not hooke.applies(
        quantity("200 MPa"), stiffness, _limit
    )


@theorem
def volume_and_shear_strain_give_different_stresses():
    """An isotropic dilation leaves three equal normal stresses and the shear terms match G."""
    bulk, shear = quantity("90 GPa"), quantity("30 GPa")
    return (
        bulk_modulus(quantity("90 MPa"), bulk, exact("1/1000"))
        and shear_modulus(quantity("20 MPa"), shear, exact("1/1500"))
        and not bulk_modulus.applies(_zero_stress, bulk, exact("3/1000"))
        and not shear_modulus.applies(_zero_stress, shear, exact("-2/1000"))
    )


@theorem
def a_pull_can_expand_the_solid_sideways():
    """For K = 1 GPa and G = 3 GPa, Young's modulus is 4.5 GPa and nu = -1/4."""
    bulk, shear, young = quantity("1 GPa"), quantity("3 GPa"), quantity("4.5 GPa")
    poisson = exact("-1/4")
    return (
        youngs_modulus(young, bulk, shear)
        and poisson_ratio(poisson, bulk, shear)
        and bulk_modulus_from_young(bulk, young, poisson)
        and shear_modulus_from_young(shear, young, poisson)
        and not bulk_modulus_from_young.applies(bulk, young, exact("1/2"))
        and not shear_modulus_from_young.applies(shear, young, -1)
        and not youngs_modulus.applies(young, _zero_stress, shear)
        and not poisson_ratio.applies(exact("1/2"), bulk, shear)
        and isotropic_hooke(quantity("0 Pa"), 0, 0, bulk, shear)
        and not isotropic_hooke.applies(quantity("0 Pa"), _limit, 0, bulk, shear)
    )


@theorem
def gravity_is_balanced_by_a_stress_gradient():
    """A compressive stress that decreases upwards balances a downwards body force."""
    weight = quantity("25 kN/m^3")
    height = unknown("height", "m")
    normal_stress = weight * height
    gradient = partial(normal_stress, height)
    return (
        show(gradient == weight)
        and static_equilibrium(weight, -weight)
        and not static_equilibrium(weight, weight)
    )


_moment = unknown("bending moment", "N m")
_second_moment = unknown("second area moment", "m^4")
_curvature = unknown("beam curvature", "m^-1")
_outer_distance = unknown("outer fiber distance", "m")
_outer_strain = _curvature * _outer_distance


def _slender_beam(moment, young, second_moment, curvature, outer_distance):
    """Positive modulus, area moment and outer distance, with strain magnitude below 1/1000."""
    strain = curvature * outer_distance
    return (
        young > _zero_stress,
        second_moment > quantity("0 m^4"),
        outer_distance > quantity("0 m"),
        -_limit < strain,
        strain < _limit,
    )


@law(
    always="Axial stress is linear in distance from the neutral line in this resultant.",
    over=(_moment, _outer_distance, _second_moment, _stress),
    source="Landau and Lifshitz, Theory of Elasticity, 3rd ed., Bending of rods",
)
def _bending_resultant(moment, outer_distance, second_moment, outer_stress):
    """Integrating y times stress sigma = outer_stress y / outer_distance gives M c = sigma I."""
    return moment * outer_distance == outer_stress * second_moment


def _beam_material(
    moment, young, second_moment, curvature, outer_distance, stress, bulk, shear, poisson
):
    """Use the stable elastic material of the uniaxial law."""
    return _elastic_constants(stress, young, curvature * outer_distance, bulk, shear, poisson)


@law(
    when=_slender_beam,
    over=(_moment, _young, _second_moment, _curvature, _outer_distance),
    context=(_stress, _bulk, _shear, _poisson),
    assuming=_beam_material,
    from_=[
        (hooke, (_stress, _young, _outer_strain, _bulk, _shear, _poisson)),
        (_bending_resultant, (_moment, _outer_distance, _second_moment, _stress)),
    ],
    example=[
        _moment == quantity("6 N m"),
        _young == quantity("6000 Pa"),
        _second_moment == quantity("1 m^4"),
        _curvature == quantity("0.001 m^-1"),
        _outer_distance == quantity("0.5 m"),
        _stress == quantity("3 Pa"),
        _bulk == quantity("2000 Pa"),
        _shear == quantity("3000 Pa"),
        _poisson == 0,
    ],
    agreement=True,
)
def beam_bending(moment, young, second_moment, curvature, outer_distance):
    """A slender Euler-Bernoulli beam has signed bending moment E I times curvature.

    Use the sign of the curvature for the sign of the moment. Cross sections
    stay plane and normal to the neutral line, with negligible transverse shear.
    Young's modulus, second area moment, and outer distance from the neutral
    line are positive. The outer axial strain has magnitude below 1/1000.
    Axial strain is linear in distance from the neutral line. Integrating axial
    stress times this distance gives the outer stress times I / outer_distance.
    """
    return moment, young * second_moment * curvature


def _column_range(load, young, second_moment, effective_length):
    """Young's modulus, the second area moment, and the effective column length are positive."""
    return (
        young > _zero_stress
        and second_moment > quantity("0 m^4")
        and effective_length > quantity("0 m")
    )


def _buckling_load(young, second_moment, effective_length):
    return pi**2 * young * second_moment / effective_length**2


@law(
    when=_column_range,
    source="Wikipedia, Buckling, https://en.wikipedia.org/wiki/Buckling",
)
def euler_buckling(load, young, second_moment, effective_length):
    """An ideal Euler column first buckles at load pi² E I / (K L)².

    Use a straight, slender, prismatic elastic column under centered compression,
    with negligible imperfections and buckling before yield. The second moment
    of area I is about the weakest bending axis. K L is the effective length,
    with K = 1 for pinned ends, 2 for one fixed end and one free end, and 1/2
    for two fixed ends. The modulus, area moment, and effective length are positive.
    The derivation needs the least eigenvalue of the beam boundary-value
    problem. The closed-form partial derivatives from #292 can check a candidate
    mode. Excluding lower loads needs a boundary spectrum proof (#321).
    """
    return agrees(load, _buckling_load(young, second_moment, effective_length))


_torque = unknown("torque", "N m")
_radius = unknown("rod radius", "m")
_polar_moment = unknown("polar area moment", "m^4")
_twist = unknown("twist per length", "m^-1")


def _small_twist(torque, shear, radius, twist_rate, polar_moment):
    """Positive radius, shear modulus and polar area moment, and surface strain below 2/1000."""
    strain = radius * twist_rate
    return (
        shear > _zero_stress,
        radius > quantity("0 m"),
        polar_moment > quantity("0 m^4"),
        -2 * _limit < strain,
        strain < 2 * _limit,
    )


@law(
    always="This is the torque resultant of a shear stress linear in radius.",
    over=(_torque, _radius, _polar_moment, _stress),
    source="Landau and Lifshitz, Theory of Elasticity, 3rd ed., Torsion of rods",
)
def _torsion_resultant(torque, radius, polar_moment, surface_stress):
    """Integrating r times shear stress tau = surface_stress r / radius gives T radius = tau J."""
    return torque * radius == surface_stress * polar_moment


@law(
    when=_small_twist,
    over=(_torque, _shear, _radius, _twist, _polar_moment),
    context=(_stress,),
    from_=[
        (_torsion_resultant, (_torque, _radius, _polar_moment, _stress)),
        (shear_modulus, (_stress, _shear, _radius * _twist)),
    ],
    example=[
        _torque == quantity("1 N m"),
        _shear == quantity("1000 Pa"),
        _radius == quantity("1 m"),
        _twist == quantity("0.001 m^-1"),
        _polar_moment == quantity("1 m^4"),
        _stress == quantity("1 Pa"),
    ],
    agreement=True,
)
def _torsion_with_polar_moment(torque, shear, radius, twist_rate, polar_moment):
    """A solid round rod in uniform torsion has torque G J times twist per length.

    Use a straight prismatic circular rod, away from its ends. The radius, shear
    modulus, and polar area moment J are positive. The magnitude of the engineering
    shear strain at the surface is below 2/1000. Use the sign of the twist for the
    sign of the torque. Each circular section rotates as a plane, so shear strain
    and stress are linear in radius. Integrating radius times the shear stress gives
    surface stress times J / radius. For a circle, use `round_rod_polar_moment(radius)`.
    """
    return torque, shear * polar_moment * twist_rate


def round_rod_polar_moment(radius):
    """Calculate the polar moment of area pi R⁴ / 2 of a solid disk of positive radius."""
    if not radius > quantity("0 m"):
        raise ChemError("the rod radius must be positive")
    return pi * radius**4 / 2


def _round_rod_range(torque, shear, radius, twist_rate):
    """The radius and shear modulus are positive and the surface shear strain is below 2/1000."""
    return (
        shear > _zero_stress and radius > quantity("0 m") and radius * abs(twist_rate) < 2 * _limit
    )


@law(
    when=_round_rod_range,
    source="Landau and Lifshitz, Theory of Elasticity, 3rd ed., Torsion of rods",
)
def round_rod_torsion(torque, shear, radius, twist_rate):
    """A solid round rod in uniform torsion has torque G (pi R⁴ / 2) times twist per length.

    Use a straight prismatic circular rod, away from its ends. The radius and
    shear modulus are positive, and the magnitude of the engineering shear strain
    at the surface is below 2/1000. Use the sign of the twist for the sign of the torque.
    The disk moment follows from the certified radial integral. This call passes
    the bounded value of pi through that moment to the certified torque comparison.
    """
    return _torsion_with_polar_moment(
        torque, shear, radius, twist_rate, round_rod_polar_moment(radius)
    )


@theorem
def a_uniform_twist_has_only_tangential_shear():
    """Infinitesimal rotations of circular sections give tangential shear proportional to radius."""
    x, y, z = (unknown("rod coordinate " + axis, "m") for axis in ("x", "y", "z"))
    ux, uy = -_twist * z * y, _twist * z * x
    xz, yz = partial(ux, z), partial(uy, z)
    return (
        show(partial(ux, y) + partial(uy, x) == 0)
        and show(partial(ux, x) == 0)
        and show(partial(uy, y) == 0)
        and show(x * xz + y * yz == quantity("0 m"))
        and show(x * yz - y * xz == _twist * (x**2 + y**2))
    )


@theorem
def radial_moment_of_a_disk():
    """Integrating r² over concentric annuli gives J / (2 pi) = R⁴ / 4."""
    r = unknown("radial coordinate", "m")
    antiderivative = r**4 / 4
    return show(change(antiderivative, [(r, 1)]) == r**3) and show(
        integral(antiderivative, [(r, 1)], by=r, start=quantity("0 m"), end=_radius)
        == _radius**4 / 4
    )


_speed = unknown("elastic wave speed", "m/s")
_zero_speed = quantity("0 m/s")
_zero_density = quantity("0 kg/m^3")
# Divide the mode's momentum equation by its nonzero spatial curvature.
# An exact reference strain / length represents unit curvature per metre.
_reference_length = quantity("1 m") * _pull
_unit_curvature = quantity("1 m^-1")
_wave_momentum = (
    momentum_balance,
    (_divergence, quantity("0 N/m^3"), _density, _speed**2 * _unit_curvature),
)
_p_mode_response = (
    isotropic_hooke,
    (_divergence * _reference_length, _pull, _pull, _bulk, _shear),
)
_s_mode_response = (
    shear_modulus,
    (_divergence * _reference_length, _shear, _pull),
)


def _p_wave_range(speed, bulk, shear, density):
    """Speed, bulk modulus, shear modulus, and density are positive."""
    return speed > _zero_speed, bulk > _zero_stress, shear > _zero_stress, density > _zero_density


def _s_wave_range(speed, shear, density):
    """Speed, shear modulus, and density are positive."""
    return speed > _zero_speed, shear > _zero_stress, density > _zero_density


def _longitudinal_modulus(bulk, shear):
    return _stress_component(1, 1, bulk, shear)


def _p_wave_speed(bulk, shear, density):
    return sqrt(_longitudinal_modulus(bulk, shear) / density)


def _s_wave_speed(shear, density):
    return sqrt(shear / density)


@law(
    when=_p_wave_range,
    over=(_speed, _bulk, _shear, _density),
    context=(_divergence,),
    from_=[_wave_momentum, _p_mode_response],
    example=[
        _speed == quantity("1000 m/s"),
        _bulk == quantity("1 GPa"),
        _shear == quantity("1.5 GPa"),
        _density == quantity("3000 kg/m^3"),
        _divergence == quantity("3 GN/m^3"),
    ],
    agreement=True,
)
def p_wave_speed(speed, bulk, shear, density):
    """A longitudinal plane wave travels at sqrt((K + 4G/3) / density).

    The wave is of small amplitude in a homogeneous isotropic linear elastic
    solid. Speed, bulk modulus, shear modulus, and density are positive.
    Uniaxial strain produces normal stress by isotropic Hooke. The partial
    derivatives of the plane mode give the same spatial curvature in the stress
    divergence and, multiplied by speed squared, in the acceleration.
    """
    return density * speed**2, _longitudinal_modulus(bulk, shear)


@law(
    when=_s_wave_range,
    over=(_speed, _shear, _density),
    context=(_divergence,),
    from_=[_wave_momentum, _s_mode_response],
    example=[
        _speed == quantity("1000 m/s"),
        _shear == quantity("3 GPa"),
        _density == quantity("3000 kg/m^3"),
        _divergence == quantity("3 GN/m^3"),
    ],
    agreement=True,
)
def s_wave_speed(speed, shear, density):
    """A transverse plane wave travels at sqrt(G / density).

    The wave is of small amplitude in a homogeneous isotropic linear elastic
    solid. Speed, shear modulus, and density are positive. The engineering
    shear strain is the spatial derivative of the transverse displacement.
    The plane mode has the same spatial curvature in the shear stress
    divergence and, multiplied by speed squared, in the acceleration.
    """
    return density * speed**2, shear


@theorem
def plane_wave_momentum_residual_factors():
    """For a plane mode the inertial and restoring terms have a common spatial curvature."""
    x, t = unknown("place", "m"), unknown("time", "s")
    wavenumber = unknown("wavenumber", "m^-1")
    amplitude = unknown("displacement amplitude", "m")
    modulus = unknown("directional modulus", "Pa")
    displacement = amplitude * cos(wavenumber * (x - _speed * t))
    strain = partial(displacement, x)
    curvature = partial(strain, x)
    inertia = _density * partial(partial(displacement, t), t)
    stress_gradient = partial(modulus * strain, x)
    return show(curvature == -(wavenumber**2) * displacement) and show(
        inertia - stress_gradient == (_density * _speed**2 - modulus) * curvature
    )


def _rayleigh_range(speed, p_speed, s_speed):
    """Rayleigh speed is positive and sub-shear, and the inferred bulk modulus is positive."""
    return (
        quantity("0 m/s") < speed < s_speed
        and p_speed > quantity("0 m/s")
        and 4 * s_speed**2 < 3 * p_speed**2
    )


def _rayleigh_cubic(ratio_squared, speed_ratio_squared):
    r, b = ratio_squared, speed_ratio_squared
    return r**3 - 8 * r**2 + (24 - 16 * b) * r - 16 * (1 - b)


@law(
    when=_rayleigh_range,
    source="Rayleigh, Proc. Lond. Math. Soc. s1-17, 4 (1885), doi:10.1112/plms/s1-17.1.4",
)
def rayleigh_wave_speed(speed, p_speed, s_speed):
    """A Rayleigh wave on a traction-free isotropic half-space has a speed set by a cubic.

    Put r = (speed / s_speed)² and b = (s_speed / p_speed)². Then
    r³ - 8r² + (24 - 16b)r - 16(1 - b) = 0. The surface-wave speed is positive
    and below the shear speed. The P speed is positive and 4 S² < 3 P², as for
    positive bulk modulus. The derivation from decaying elastic waves and zero
    surface traction needs a certificate for the decaying half-space modes with the
    boundary traction conditions (#321). The factorization of the squared
    traction determinant and the cubic's unique sub-shear root are checked below.
    """
    return agrees(_rayleigh_cubic((speed / s_speed) ** 2, (s_speed / p_speed) ** 2), 0)


@theorem
def the_rayleigh_cubic_matches_the_squared_secular_equation():
    """Factor the squared traction determinant of Rahman and Barber (1995), equation 1.

    For 0 < r < 1 and 0 < b < 3/4, both sides of the unsquared equation
    are positive, so squaring preserves equality. Divide out r to discard
    the trivial zero-speed solution.
    """
    r, b = (unknown(name) for name in ("squared speed ratio", "squared S to P ratio"))
    return show((2 - r) ** 4 - 16 * (1 - b * r) * (1 - r) == r * _rayleigh_cubic(r, b))


@theorem
def the_rayleigh_cubic_has_one_sub_shear_root():
    """For 0 < b < 3/4, the Rayleigh cubic has one root between 0 and 1."""
    r, b, root = (
        unknown(name) for name in ("squared speed ratio", "squared S to P ratio", "Rayleigh root")
    )
    end = exact("15/16")
    with given(b > 0, b < 3 / 4):
        with given(r >= 0, r <= end):
            # Divide the cubic by (1 - r), which is positive here.
            rising = 16 * b - r**2 + 7 * r - 17 + 1 / (1 - r)
            show(rising * (1 - r) == _rayleigh_cubic(r, b))
        with given(end <= r, r <= 1):
            show(_rayleigh_cubic(r, b) > 0)
        return root_between(rising, by=r, start=0, end=end, rising_by=5, at=root)


def _brittle_plate(stress, young, half_crack, surface_energy):
    """Tensile stress, Young's modulus, crack half-length, and surface energy are positive."""
    return (
        stress > _zero_stress
        and young > _zero_stress
        and half_crack > quantity("0 m")
        and surface_energy > quantity("0 J/m^2")
    )


@law(
    when=_brittle_plate,
    source="Griffith, Phil. Trans. R. Soc. A 221, 163 (1921), doi:10.1098/rsta.1921.0006",
)
def griffith_fracture(stress, young, half_crack, surface_energy):
    """A central crack in a brittle plate can extend when pi a stress² / E reaches 2 gamma.

    Use a through crack of half-length a in a thin, isotropic linear-elastic plate
    wide compared with the crack, under remote tension normal to it. The crack
    tip's process zone is small relative to a, and the work of growth goes into
    the two new surfaces. Tensile stress, Young's modulus, crack half-length,
    and surface energy gamma are positive. Elastic energy released per area is
    pi a stress² / E. The derivation of that release rate from the elastic
    crack-tip boundary-value problem needs a proof for the crack-face tractions and
    the far-field loading (#321).
    """
    return pi * half_crack * stress**2 >= 2 * young * surface_energy


@theorem
def slender_beams_bend_and_ideal_columns_buckle():
    """Small elastic bending and ideal pinned-column buckling hold in their declared ranges."""
    young = quantity("6 GPa")
    second_moment = quantity("1e-7 m^4")
    curvature = quantity("0.01 m^-1")
    moment = quantity("6 N m")
    length = quantity("1 m")
    load = quantity("600 N") * pi**2
    return (
        beam_bending(moment, young, second_moment, curvature, quantity("0.05 m"))
        and not beam_bending.applies(moment, young, second_moment, curvature, quantity("0.1 m"))
        and euler_buckling(load, young, second_moment, length)
        and not euler_buckling.applies(load, young, second_moment, quantity("0 m"))
    )


@theorem
def a_small_twist_gives_a_torque():
    """A uniform twist of a thin circular rod gives torque proportional to twist rate."""
    shear = quantity("6 GPa")
    radius = quantity("0.01 m")
    small = quantity("0.01 m^-1")
    large = quantity("0.2 m^-1")
    torque = quantity("0.3 N m", kind="torque") * pi
    return (
        round_rod_torsion(torque, shear, radius, small)
        and not round_rod_torsion.applies(torque, shear, radius, large)
        and _torsion_with_polar_moment(torque, shear, radius, small, round_rod_polar_moment(radius))
        and not _torsion_with_polar_moment.applies(
            torque, shear, radius, large, round_rod_polar_moment(radius)
        )
    )


@theorem
def plane_waves_and_surface_waves_have_distinct_speeds():
    """Longitudinal motion is faster than shear, and the Rayleigh root is below shear speed."""
    bulk, shear = quantity("11 GPa"), quantity("3 GPa")
    density = quantity("3000 kg/m^3")
    s_speed = quantity("1000 m/s")
    p_speed = s_speed * sqrt(5)
    surface_p = s_speed * 16 / sqrt(133)
    surface_speed = s_speed * sqrt(3) / 2
    return (
        p_wave_speed(p_speed, bulk, shear, density)
        and not p_wave_speed.applies(p_speed, bulk, shear, -density)
        and s_wave_speed(s_speed, shear, density)
        and not s_wave_speed.applies(s_speed, shear, -density)
        and rayleigh_wave_speed(surface_speed, surface_p, s_speed)
        and not rayleigh_wave_speed.applies(s_speed, surface_p, s_speed)
    )


@theorem
def griffith_balances_released_energy_against_two_new_surfaces():
    """Differentiate the crack energy per unit thickness at fixed remote tension.

    At half-length a, the released potential energy per thickness is
    pi * a² * stress² / E. Two faces, each of length 2 a, cost 4 a gamma.
    Differentiate with respect to the full crack length 2 a to get the
    available energy minus the cost per area of crack growth. The symbol
    for pi lets the proof work with exact coefficients.
    """
    angular_factor = unknown("angular factor")
    young = unknown("material modulus", "Pa")
    stress = unknown("remote tensile stress", "Pa")
    half_crack = unknown("crack half length", "m")
    surface_energy = unknown("surface energy", "J/m^2")
    with given(young > _zero_stress):
        released = angular_factor * half_crack**2 * stress**2 / young
        cost = 4 * half_crack * surface_energy
        return show(
            partial(released - cost, half_crack) / 2
            == angular_factor * half_crack * stress**2 / young - 2 * surface_energy
        )


@theorem
def increasing_tension_can_extend_a_brittle_crack():
    """A central crack in an ideal brittle plate needs enough released energy for both surfaces."""
    young, half_crack = quantity("10 GPa"), quantity("1 mm")
    surface_energy = quantity("1 J/m^2")
    low, high = quantity("2 MPa"), quantity("3 MPa")
    return (
        griffith_fracture(high, young, half_crack, surface_energy)
        and not griffith_fracture(low, young, half_crack, surface_energy)
        and not griffith_fracture.applies(-high, young, half_crack, surface_energy)
    )


@theorem
def steel_column_buckles_below_the_ideal_load():
    """The pinned-end model gives 99.57 lbf for steel columns that failed at 96 and 97 lbf.

    Dally et al., Mechanics I: Statics, Appendix D-2, Table LR3. The columns were
    held in fixtures that approximate pinned ends, then compressed until a load
    cell recorded buckling. The report adopts a nominal Young's modulus of 30
    million psi. Using the reported
    dimensions, Euler is 3.7% and 2.6% high relative to the two readings. Totum uses
    a 0.6 lbf bound to cover rounding to whole pounds-force. Instrument error is unreported.
    """
    report = "dally-statics-buckling"
    inch = quantity("25.4 mm")
    pound_force = quantity("0.45359237 kg") * _constants.standard_gravity
    young = 30_000_000 * pound_force / inch**2
    second_moment = inch * (inch / 8) ** 3 / 12
    predicted = _buckling_load(young, second_moment, 22 * inch)

    first = measured("96.0(2)", report) * pound_force
    second = measured("97.0(2)", report) * pound_force
    first_gap, second_gap = predicted / first - 1, predicted / second - 1
    return (
        exact("0.036") < first_gap.value < exact("0.038")
        and exact("0.025") < second_gap.value < exact("0.027")
        and exact("0.01") < first_gap < exact("0.05")
        and exact("0.01") < second_gap < exact("0.05")
    )


@theorem
def comparing_granite_wave_speeds_with_static_moduli():
    """Static tests on 130 m level pink granite predict 5453 m/s for P and 3190 m/s for S.

    Eberhardt et al. (1998), Canadian Geotechnical Journal 35, 222-233, Tables 2, 3 and 5.
    The acoustic measurements give 4890 and 3030 m/s. Young's modulus comes from the
    axial stress-strain slope and Poisson's ratio from the strain response between
    crack closure and initiation. Neither used the acoustic speeds. Predictions at the
    reported means are 11.5% and 5.3% high, respectively. Totum propagates bounds of
    three reported specimen standard deviations, which give overlapping intervals.
    """
    report = "eberhardt-granite"
    young = measured("66.1(25) GPa", report)
    poisson = measured("0.24(3)", report)
    density = measured("2620(10) kg/m^3", report)
    bulk = young / _bulk_from_young_factor(poisson)
    shear = young / _shear_from_young_factor(poisson)
    measured_p = measured("4890(190) m/s", report)
    measured_s = measured("3030(120) m/s", report)
    p_gap = _p_wave_speed(bulk, shear, density) - measured_p
    s_gap = _s_wave_speed(shear, density) - measured_s
    return (
        exact("0.11") < p_gap.value / measured_p.value < exact("0.12")
        and exact("0.05") < s_gap.value / measured_s.value < exact("0.06")
        and abs(p_gap.value) <= p_gap.error
        and abs(s_gap.value) <= s_gap.error
    )


# Two elastic balls pressed together (Hertz 1882). They touch over a small circle of radius a,
# and the pressure in it is a dome, p0 sqrt(1 - r^2 / a^2). The two bodies count as one ball of
# radius 1/R = 1/R1 + 1/R2 against a rigid flat, with one modulus 1/E* = (1 - nu1^2)/E1 +
# (1 - nu2^2)/E2. Then a^3 = 3 F R / (4 E*), the centres approach by d = a^2 / R, and the force
# grows as d^(3/2): the contact grows stiffer as it is pressed, though each solid obeys Hooke.


def contact_modulus(young_1, poisson_1, young_2, poisson_2):
    """E*, the one modulus that two bodies of Young moduli E1 and E2 and Poisson ratios nu1 and
    nu2 have in contact: 1 / [(1 - nu1^2)/E1 + (1 - nu2^2)/E2]."""
    return 1 / ((1 - poisson_1**2) / young_1 + (1 - poisson_2**2) / young_2)


def contact_curvature_radius(radius_1, radius_2):
    """R, the radius of the one ball that stands for two: 1 / (1/R1 + 1/R2)."""
    return 1 / (1 / radius_1 + 1 / radius_2)


def contact_radius(force, radius, modulus):
    """a, the radius of the circle two balls touch over under `force`: (3 F R / (4 E*))^(1/3)."""
    cube = 3 * force * radius / (4 * modulus) / quantity("1 m^3")
    return exp(log(cube) / 3) * quantity("1 m")


def contact_approach(contact, radius):
    """d, how far the centres come together: a^2 / R."""
    return contact**2 / radius


def peak_contact_pressure(force, contact):
    """p0, the pressure at the middle of the circle: 3 F / (2 pi a^2), 1.5 times the mean."""
    return 3 * force / (2 * pi * contact**2)


def _small_circle(contact, force, radius, modulus):
    """The force, the radius of the ball, and the modulus are above zero, and the circle of
    contact is above zero and smaller than the ball."""
    return (
        force > quantity("0 N")
        and modulus > quantity("0 Pa")
        and quantity("0 m") < contact < radius
    )


@law(
    when=_small_circle,
    source=(
        "Hertz, Ueber die Beruehrung fester elastischer Koerper, J. reine angew. Math. 92, 156 "
        "(1882), doi:10.1515/crll.1882.92.156; Johnson, Contact Mechanics (1985), chapter 4, "
        "doi:10.1017/CBO9781139171731"
    ),
)
def hertz_contact(contact, force, radius, modulus):
    """Two smooth elastic balls pressed together by `force` touch over a circle whose radius
    cubed, times 4 E*, agrees with 3 F R.

    Approximate: the circle must be much smaller than the balls, so that each body is a
    half-space near it and the strains are small; the surfaces must not stick or rub, and no
    part may yield.
    """
    return agrees(4 * modulus * contact**3, 3 * force * radius)


@theorem
def the_force_goes_as_the_approach_to_the_three_halves():
    """With d = a^2 / R and a^3 = 3 F R / (4 E*), the force is (4/3) E* R^(1/2) d^(3/2): its
    square is 16/9 E*^2 R d^3. Shown exactly for a = 1/10 mm, R = 5 mm, E* = 100 GPa."""
    a, r, modulus = quantity("0.0001 m"), quantity("0.005 m"), quantity("1e11 Pa")
    force = 4 * modulus * a**3 / (3 * r)
    d = contact_approach(a, r)
    return force**2 == exact(16) / 9 * modulus**2 * r * d**3 and hertz_contact(a, force, r, modulus)


@theorem
def a_pressed_contact_grows_stiffer():
    """The stiffness dF/dd = 2 E* a grows with the circle: eight times the force makes the circle
    and the stiffness twice as large, and the approach four times as large."""
    r, modulus, force = quantity("0.005 m"), quantity("1e11 Pa"), quantity("10 N")
    small, large = contact_radius(force, r, modulus), contact_radius(8 * force, r, modulus)
    return agrees(large, 2 * small) and agrees(
        contact_approach(large, r), 4 * contact_approach(small, r)
    )


@theorem
def two_steel_balls_under_ten_newtons_touch_over_a_seventh_of_a_millimetre():
    """Two balls 2 cm across, of a steel with E = 200 GPa and nu = 0.3, pressed with 10 N:
    E* = 110 GPa and R = 5 mm, so they touch over a circle 70 micrometres in radius, come 1
    micrometre closer, and the pressure in the middle is nearly 1 GPa."""
    young, nu = quantity("2e11 Pa"), exact("0.3")
    modulus = contact_modulus(young, nu, young, nu)
    r = contact_curvature_radius(quantity("0.01 m"), quantity("0.01 m"))
    force = quantity("10 N")
    a = contact_radius(force, r, modulus)
    return (
        quantity("109 GPa") < modulus < quantity("110 GPa")
        and r == quantity("0.005 m")
        and quantity("69 um") < a < quantity("70 um")
        and quantity("0.97 um") < contact_approach(a, r) < quantity("0.98 um")
        and quantity("970 MPa") < peak_contact_pressure(force, a) < quantity("980 MPa")
    )


@theorem
def a_contact_as_wide_as_the_ball_is_refused():
    """Hertz's circle is small beside the balls; one as wide as the ball is out of the law."""
    r, modulus = quantity("0.005 m"), quantity("1e11 Pa")
    law = hertz_contact
    return law.applies(quantity("0.0001 m"), quantity("10 N"), r, modulus) and not law.applies(
        r, quantity("10 N"), r, modulus
    )


# Beams that ring: the bending wave of a slender beam, and its tones.
_RINGING_BEAM = (
    "Zhan and Gu, A fundamental numerical and theoretical study for the vibrational properties"
    " of nanowires, J. Appl. Phys. 111, 124303 (2012), doi:10.1063/1.4729485, arXiv:1209.3091,"
    " eqs. 5 and 6"
)
_ringing_calculus = use("calculus")

# The first roots of cos b cosh b = -1 (one end clamped, one free) and of cos b cosh b = 1 (both
# ends clamped), to six figures; the theorems below bracket each to 1e-4.
cantilever_roots = (exact("1.87510"), exact("4.69409"))
clamped_roots = (exact("4.73004"),)


def beam_frequency(young, second_moment, density, area, length, root):
    """f = b^2 / (2 pi L^2) sqrt(E I / (rho A)): a tone of a beam, for a root b (eq. 6)."""
    for name, value, unit in (
        ("Young's modulus", young, "Pa"),
        ("second moment", second_moment, "m^4"),
        ("density", density, "kg/m^3"),
        ("area", area, "m^2"),
        ("length", length, "m"),
    ):
        if value.dimension != quantity(f"1 {unit}").dimension or not value.value > 0:
            raise ChemError(f"the {name} must be a quantity in {unit} above zero")
    if not root > 0:
        raise ChemError("the root must be above zero")
    return root**2 / (2 * pi * length**2) * sqrt(young * second_moment / (density * area))


def _slender_ringing_beam(frequency, young, second_moment, density, area, length, root):
    """The beam's quantities are above zero, and its radius of gyration is at most L / 10.

    The radius of gyration is sqrt(I / A). Past a tenth of the length, shear and the turning of
    the cross sections (Timoshenko) lower the tones by more than a few percent.
    """
    try:
        beam_frequency(young, second_moment, density, area, length, root)
    except ChemError, AttributeError:
        return False
    return second_moment / area <= (length / 10) ** 2


@law(when=_slender_ringing_beam, source=_RINGING_BEAM)
def beam_vibration(frequency, young, second_moment, density, area, length, root):
    """A slender beam rings at f = b^2 / (2 pi L^2) sqrt(E I / (rho A)).

    Its sideways bending obeys E I w'''' + rho A w_tt = 0 (eq. 5). A clamped end holds w = w' = 0
    and a free end w'' = w''' = 0. The roots b of cos b cosh b = -1 for a cantilever and of
    cos b cosh b = 1 for a beam clamped at both ends (`cantilever_roots`, `clamped_roots`) give
    its tones. They are not harmonics: a cantilever's second tone is 6.27 times its first.
    """
    tone = beam_frequency(young, second_moment, density, area, length, root)
    return agrees(frequency, tone)


@theorem
def the_tables_roots_solve_the_end_conditions():
    """cos b cosh b + 1 changes sign between 1.8751 and 1.8752 and between 4.6940 and 4.6941,
    and cos b cosh b - 1 between 4.7300 and 4.7301. So each tabled root is right to 1e-4."""

    def held(b, sign):
        return cos(b) * cosh(b) + sign

    return (
        held(exact("1.8751"), 1) > 0 > held(exact("1.8752"), 1)
        and held(exact("4.6940"), 1) < 0 < held(exact("4.6941"), 1)
        and held(exact("4.7300"), -1) < 0 < held(exact("4.7301"), -1)
    )


def _cantilever_mode(b):
    """The cantilever's shape in units of its length: cosh bx - cos bx - s (sinh bx - sin bx)."""
    s = (cosh(b) + cos(b)) / (sinh(b) + sin(b))
    ex = _ringing_calculus.exponential

    def shape(x):
        bx = b * x
        up, down = ex(bx), ex(-bx)
        return (
            (up + down) / 2
            - _ringing_calculus.cosine(bx)
            - s * ((up - down) / 2 - _ringing_calculus.sine(bx))
        )

    return shape


@theorem
def a_cantilevers_first_shape_bends_as_the_beam_equation_asks():
    """With b = 1.87510 the cantilever's shape W has W'''' = b^4 W at x = 1/2, which is eq. 5 for
    a tone. It is clamped at x = 0 (W = W' = 0) and free at x = 1, where W'' and W''' are
    below 1e-4 of their size at the clamp."""
    b = cantilever_roots[0]
    shape = _cantilever_mode(b)
    (x,) = _ringing_calculus.variables(exact("1/2"), order=4)
    w = shape(x)
    fourth = _ringing_calculus.derivative(w, 0, 0, 0, 0).value
    (end,) = _ringing_calculus.variables(exact(1), order=3)
    tip = shape(end)
    bend = _ringing_calculus.derivative(tip, 0, 0).value
    shear = _ringing_calculus.derivative(tip, 0, 0, 0).value
    (start,) = _ringing_calculus.variables(exact(0), order=2)
    root = shape(start)
    clamp_bend = _ringing_calculus.derivative(root, 0, 0).value
    tiny = exact("1e-4") * clamp_bend
    return (
        agrees(fourth, b**4 * w.value)
        and agrees(root.value, 0)
        and agrees(_ringing_calculus.derivative(root, 0).value, 0)
        and abs(bend) < tiny
        and abs(shear) < tiny * b
    )


@theorem
def a_steel_strip_30_cm_long_rings_at_9_hertz_and_its_overtone_is_not_a_harmonic():
    """A steel strip 300 mm long, 25 mm wide and 1 mm thick, clamped at one end, with
    E = 200 GPa and rho = 7850 kg/m^3: I = b h^3 / 12, A = b h, and its first tone is 9.06 Hz.
    The second is 56.8 Hz, 6.27 times higher, not twice. Clamped at both ends the first tone is
    6.36 times the cantilever's. A strip only twice as long as it is thick is refused."""
    young, density = quantity("200 GPa"), quantity("7850 kg/m^3")
    width, thick, length = quantity("25 mm"), quantity("1 mm"), quantity("300 mm")
    second, area = width * thick**3 / 12, width * thick
    first, second_tone = (
        beam_frequency(young, second, density, area, length, b) for b in cantilever_roots
    )
    both = beam_frequency(young, second, density, area, length, clamped_roots[0])
    stubby = quantity("5 mm")
    return (
        quantity("9.05 Hz") < first < quantity("9.07 Hz")
        and quantity("56.7 Hz") < second_tone < quantity("56.9 Hz")
        and exact("6.26") < second_tone / first < exact("6.28")
        and exact("6.35") < both / first < exact("6.37")
        and beam_vibration(first, young, second, density, area, length, cantilever_roots[0])
        and not beam_vibration(both, young, second, density, area, length, cantilever_roots[0])
        and not beam_vibration.applies(
            first, young, width * stubby**3 / 12, density, width * stubby, quantity("10 mm"), 1
        )
    )


# The catenary: a chain that hangs under its own weight between two supports.
_CATENARY = (
    "Ito, Lambert W function and hanging chain revisited, arXiv:1809.07047 (2018),"
    " doi:10.48550/arXiv.1809.07047, eqs. 7 to 11"
)
_hanging_calculus = use("calculus")


def catenary_parameter(weight, span, horizontal_tension):
    """beta = rho g d / (2 T_h): how deeply the chain hangs, from its weight per length rho g,
    the span d between the supports and the horizontal pull T_h (eq. 8)."""
    for name, value, unit in (
        ("weight per length", weight, "N/m"),
        ("span", span, "m"),
        ("horizontal tension", horizontal_tension, "N"),
    ):
        # The lowest value its bounds allow must be above zero, not only its centre.
        if value.dimension != quantity(f"1 {unit}").dimension or not value.least > 0:
            raise ChemError(f"the {name} must be a quantity in {unit} above zero")
    return weight * span / (2 * horizontal_tension)


def catenary_height(span, beta, x):
    """y(x) = d / (2 beta) (cosh((2x - d) beta / d) - cosh beta): the chain's height below the
    supports, which are at x = 0 and x = d at the same height (eq. 9)."""
    return span / (2 * beta) * (cosh((2 * x - span) * beta / span) - cosh(beta))


def catenary_length(span, beta):
    """l = (d / beta) sinh beta: the length of chain between the supports (eq. 10)."""
    return span / beta * sinh(beta)


def catenary_sag(span, beta):
    """h = (d / beta) sinh^2(beta / 2): how far the lowest point hangs below the supports."""
    return span / beta * sinh(beta / 2) ** 2


def _a_hanging_chain(length, span, weight, horizontal_tension):
    """The weight per length, the span and the horizontal tension are above zero, in N/m, m, N.

    The supports are at one height, and the chain neither stretches nor resists bending.
    """
    try:
        catenary_parameter(weight, span, horizontal_tension)
    except ChemError, AttributeError:
        return False
    return True


@law(when=_a_hanging_chain, source=_CATENARY)
def catenary(length, span, weight, horizontal_tension):
    """A chain hanging between supports at one height is a catenary of length (d / beta) sinh beta.

    With beta = rho g d / (2 T_h), every link is pulled by its neighbours along the chain and down
    by its weight, so y'' = (rho g / T_h) sqrt(1 + y'^2) (eq. 7); its solution is a cosh (eq. 9),
    the length is (d / beta) sinh beta (eq. 10) and the sag is (d / beta) sinh^2(beta / 2). An arch
    of the same shape turned upside down stands in pure compression.
    """
    beta = catenary_parameter(weight, span, horizontal_tension)
    return agrees(length, catenary_length(span, beta))


@theorem
def the_hanging_chain_obeys_its_balance_of_forces_and_sags_as_sinh_squared():
    """In units of the span, with beta = 1/2, the shape solves y'' = 2 beta sqrt(1 + y'^2) at
    x = 1/5, 1/2 and 4/5 (eq. 7 with rho g / T_h = 2 beta / d), and is 0 at both supports. Its
    lowest point, at x = 1/2, is (1 / beta) sinh^2(beta / 2) below them."""
    beta = exact("1/2")

    def shape(x):
        up = _hanging_calculus.exponential((2 * x - 1) * beta)
        down = _hanging_calculus.exponential(-(2 * x - 1) * beta)
        return ((up + down) / 2 - cosh(beta)) / (2 * beta)

    balanced = True
    for at in (exact("1/5"), exact("1/2"), exact("4/5")):
        (x,) = _hanging_calculus.variables(at, order=2)
        y = shape(x)
        slope = _hanging_calculus.derivative(y, 0).value
        bend = _hanging_calculus.derivative(y, 0, 0).value
        balanced = balanced and agrees(bend**2, (2 * beta) ** 2 * (1 + slope**2)) and bend > 0
    ends = catenary_height(1, beta, 0), catenary_height(1, beta, 1)
    return (
        balanced
        and agrees(ends[0], 0)
        and agrees(ends[1], 0)
        and agrees(-catenary_height(1, beta, exact("1/2")), catenary_sag(1, beta))
    )


@theorem
def a_tight_chain_sags_as_a_parabola_and_a_heavy_one_does_not():
    """A chain of 1 kg per metre across a 100 m span, pulled at 1000 N, has beta = 0.490, is
    104.1 m long and sags 12.51 m: 2% more than the parabola rho g d^2 / (8 T_h) gives. Pulled
    50 times harder, beta = 0.01, and the parabola is right to 1e-5. Weightless chain is refused."""
    weight = quantity("1 kg/m") * _constants.standard_gravity
    span = quantity("100 m")
    beta = catenary_parameter(weight, span, quantity("1000 N"))
    length, sag = catenary_length(span, beta), catenary_sag(span, beta)
    parabola = weight * span**2 / (8 * quantity("1000 N"))
    tight = catenary_parameter(weight, span, quantity("49033.25 N"))
    tight_parabola = weight * span**2 / (8 * quantity("49033.25 N"))
    return (
        exact("0.490") < beta < exact("0.491")
        and quantity("104.0 m") < length < quantity("104.1 m")
        and quantity("12.50 m") < sag < quantity("12.52 m")
        and exact("1.01") < sag / parabola < exact("1.03")
        and abs(catenary_sag(span, tight) / tight_parabola - 1) < exact("1e-5")
        and catenary(length, span, weight, quantity("1000 N"))
        and not catenary(span, span, weight, quantity("1000 N"))
        and not catenary.applies(length, span, 0 * weight, quantity("1000 N"))
    )
