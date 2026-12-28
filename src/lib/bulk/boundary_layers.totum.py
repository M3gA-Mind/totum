"""The steady laminar boundary layer and the Blasius flat-plate profile.

A thin layer keeps transverse viscous diffusion and drops streamwise diffusion. For a flat plate
with a uniform outer stream, the reduced equation has a similarity solution. Its wall shear
comes from a bounded shooting solution and a tail estimate, as in Töpfer's scaling method
(https://doi.org/10.1016/j.compfluid.2012.12.012).
"""

_calculus = use("calculus")
_viscous = use("viscous_flow")


def _thin_layer(aspect, laminar_attached, viscosity, velocity, x, y):
    """The layer is steady, two-dimensional, laminar and attached, with thickness at most
    a tenth of the streamwise scale, a Reynolds number of at least 100, and y >= 0.
    """
    return (
        laminar_attached is True
        and 0 < aspect <= exact("0.1")
        and 0 < viscosity <= exact("0.01")
        and y >= 0
    )


def _full_streamwise_pressure_gradient(aspect, laminar_attached, viscosity, velocity, x, y):
    """Find the gradient needed to cancel the streamwise Navier-Stokes residual."""

    def flow(t, x, y, z):
        """Zero pressure isolates the inertial and viscous terms."""
        u, v = velocity(x, y)
        return 0 * x, u, v, 0

    return -_viscous.Flow(flow, viscosity, (0, x, y, 0)).left_over[0]


def _trial_velocity(x, y):
    """A local velocity field from the stream function (1 + x^2) y^2."""
    return 2 * (1 + x**2) * y, -2 * x * y**2


@reduction(
    of=_full_streamwise_pressure_gradient,
    tried=[
        (exact("0.05"), True, exact("0.0025"), _trial_velocity, 1, exact("0.05")),
        (exact("0.1"), True, exact("0.01"), _trial_velocity, 1, exact("0.1")),
    ],
    within=exact("0.06"),
    when=_thin_layer,
)
def prandtl_streamwise_pressure_gradient(aspect, laminar_attached: bool, viscosity, velocity, x, y):
    """Omit streamwise viscous diffusion when finding the required pressure gradient.

    All inputs are dimensionless, with both coordinates divided by the streamwise reference
    length and both velocity components divided by the same outer speed. Thus viscosity is the
    inverse Reynolds number and pressure is divided by density times the squared outer speed.
    For the included local velocity field, compare the two pressure gradients at x = 1 and
    y = aspect. The trials bound the two relative errors by 6%. The aspect and viscosity
    cutoffs screen for the leading-order model. A uniform error bound needs a separate proof.
    """
    x, y = _calculus.variables(x, y, order=2)
    u, v = (0 * x + speed for speed in velocity(x, y))
    return (
        viscosity * _calculus.derivative(u, 1, 1).value
        - u.value * _calculus.derivative(u, 0).value
        - v.value * _calculus.derivative(u, 1).value
    )


def _prandtl_range(aspect, laminar_attached, viscosity, velocity, pressure, x, y):
    """The layer is steady, two-dimensional, laminar and attached, with thickness at most
    a tenth of the streamwise scale, a Reynolds number of at least 100, and y >= 0.
    """
    return _thin_layer(aspect, laminar_attached, viscosity, velocity, x, y)


@law(
    when=_prandtl_range,
    source=(
        "Bastankhah, L4 Fluid Mechanics, §4.3, "
        "https://majidbastankhah.github.io/l4-fluid-mechanics/notes/ch4.html"
    ),
)
def prandtl_boundary_layer(aspect, laminar_attached: bool, viscosity, velocity, pressure, x, y):
    """Check continuity, streamwise momentum and zero normal pressure gradient at a point.

    The smooth fluid is incompressible and Newtonian, with constant kinematic viscosity and no
    body force. The velocity and pressure functions use the scales of
    prandtl_streamwise_pressure_gradient. The caller supplies the thickness ratio and confirms
    that the flow is laminar and attached. In stretched coordinates with aspect ratio epsilon,
    inverse Reynolds number of order epsilon squared, and bounded scaled derivatives,
    streamwise diffusion is order epsilon squared relative to transverse diffusion. Normal
    momentum makes the leading-order pressure constant across the layer. The thickness and
    Reynolds cutoffs screen for this approximation. The range requires attachment as a stated
    hypothesis. The checked PDE limit awaits support for differential laws and limits
    of parameterized flows (tinyhumansai/totum#321). See Bastankhah, L4 Fluid Mechanics, §4.3.
    https://majidbastankhah.github.io/l4-fluid-mechanics/notes/ch4.html
    """
    along, normal = _calculus.variables(x, y, order=1)
    u, v = (0 * along + speed for speed in velocity(along, normal))
    p = 0 * along + pressure(along, normal)
    return (
        agrees(_calculus.derivative(u, 0).value + _calculus.derivative(v, 1).value, 0)
        and agrees(_calculus.derivative(p, 1).value, 0)
        and agrees(
            _calculus.derivative(p, 0).value,
            prandtl_streamwise_pressure_gradient(
                aspect, laminar_attached, viscosity, velocity, x, y
            ),
        )
    )


@theorem
def the_thin_layer_checks_both_momentum_directions():
    """A parabolic shear flow balances a constant streamwise pressure gradient."""

    def velocity(x, y):
        return 2 * y - y**2, 0

    def pressure(x, y):
        return -x / 50

    viscosity = exact("0.01")
    inside, outside = exact("0.1"), exact("0.11")
    return (
        prandtl_boundary_layer(inside, True, viscosity, velocity, pressure, 1, 0)
        and not prandtl_boundary_layer.applies(outside, True, viscosity, velocity, pressure, 1, 0)
        and not prandtl_streamwise_pressure_gradient.applies(
            outside, True, viscosity, velocity, 1, 0
        )
    )


def _above_the_plate(eta, profile, curvature, third_derivative):
    """The dimensionless distance from the plate is nonnegative."""
    return eta >= 0


@law(
    when=_above_the_plate,
    source=(
        "Bastankhah, L4 Fluid Mechanics, chapter 4, "
        "https://majidbastankhah.github.io/l4-fluid-mechanics/notes/ch4.html; Fazio, "
        "doi:10.1016/j.compfluid.2012.12.012"
    ),
)
def blasius_equation(eta, profile, curvature, third_derivative):
    """Test 2 f''' + f f'' = 0 in the steady laminar flat-plate model.

    The plate has no slip and no suction. The outer speed U is uniform and positive.
    Use eta = y sqrt(U / (nu x)) for x > 0 and stream function sqrt(nu U x) f(eta).
    Substitution in the Prandtl equations gives this ODE with f(0) = f'(0) = 0 and
    f'(infinity) = 1. The derivation from the PDE awaits differential substitutions in
    named law proofs (tinyhumansai/totum#321).
    """
    return 2 * third_derivative + profile * curvature == 0


_f, _p, _q = unknown("f"), unknown("f'"), unknown("f''")
_limit, _margin = unknown("lim f'"), unknown("margin", above=0)
_rates = [(_f, _p), (_p, _q), (_q, -_f * _q / 2)]
_shot_curvature = exact("1/3")
_start = [_f == 0, _p == 0, _q == _shot_curvature]
_floor = exact("1.0022")
_ceiling = exact("1.0031")
_tail_start = [_p >= _floor, _f >= 5, _p + 2 * _q / 5 <= _ceiling]
_shear_low, _shear_high = exact("0.3315"), exact("0.3325")


@theorem
def blasius_curvature_stays_positive():
    """Curvature starts positive and changes in proportion to itself."""
    return lasts(_rates, always=[_q > 0])


@theorem
def blasius_shot_reaches_the_tail():
    """Enclose the shot from curvature 1/3, up to eta = 7 with exact interval arithmetic."""
    return encloses(_rates, start=_start, time=7, steps=4000, goal=_tail_start)


@theorem
def blasius_tail_stays_bounded():
    """Curvature stays positive and f' + 2 f'' / 5 decreases once f >= 5."""
    return lasts(
        _rates,
        always=[_q > 0],
        never_falls=[_p >= _floor, _f >= 5, _p + 2 * _q / 5 <= _ceiling],
        so=[_p <= _ceiling],
        example=[_f == 5, _p == _floor, _q == exact("0.001")],
    )


@theorem
def blasius_tail_velocity_settles():
    """A rising tangential velocity bounded by the tail estimate has a limit."""
    return settles(
        _p,
        _rates,
        at=_limit,
        within=_margin,
        never_above=_ceiling,
        throughout=[_q > 0, _p <= _ceiling],
        example=[_p == _floor, _q == exact("0.001")],
    )


@theorem
def blasius_shot_has_a_limit():
    """Join the finite enclosure, tail invariants, and bounds on the limiting velocity.

    On the tail f'' is positive and bounded by 5 * (ceiling - floor) / 2. Since f' is
    bounded, f grows at most linearly on each finite interval. The polynomial vector field
    can therefore be continued at every finite time, so the limit applies at infinity.
    """
    return joined(
        [
            blasius_curvature_stays_positive,
            blasius_shot_reaches_the_tail,
            blasius_tail_stays_bounded,
            blasius_tail_velocity_settles,
        ],
        _rates,
        start=_start,
        always=[_limit >= _floor, _limit <= _ceiling],
    )


@theorem
def blasius_rescaled_shear_is_bounded():
    """Check both comparisons for the wall curvature after rescaling the enclosed shot.

    For a solution F, f(eta) = a F(a eta) has nth derivative a^(n+1) F^(n)(a eta).
    Both terms of the ODE scale by a^4, so a = 1 / sqrt(lim F') gives f'(infinity) = 1.
    ODE uniqueness identifies all positive wall curvatures as rescalings of the shot.
    Starting with zero curvature gives the zero solution. Starting with negative curvature
    keeps it negative by the integrating factor for f'', and f' cannot approach one.
    Thus f''(0) = (1/3) / (lim F')^(3/2) is unique. Square the two positive comparisons
    to use exact rational arithmetic.
    """
    with given(_limit >= _floor, _limit <= _ceiling):
        return show(_shear_low**2 * _limit**3 < _shot_curvature**2) and show(
            _shot_curvature**2 < _shear_high**2 * _limit**3
        )


def blasius_wall_shear_bounds():
    """The strict lower and upper bounds on the normalized Blasius curvature f''(0)."""
    return _shear_low, _shear_high


# The surface layer of the air: Monin-Obukhov similarity.

_MONIN_OBUKHOV = (
    "Foken, 50 years of the Monin-Obukhov similarity theory, Boundary-Layer Meteorol. 119 "
    "(2006) 431, doi:10.1007/s10546-006-9048-6, read in its conference version (16th AMS "
    "Symposium on Boundary Layers and Turbulence, 2004, paper 7.1), equations (1), (14) and "
    "(15), the functions of Businger, Wyngaard, Izumi and Bradley (1971)"
)
_FRACTION = type(exact(1))
_KARMAN = exact("0.35")  # The von Karman constant that Businger et al. fitted with.
_NEUTRAL_HEAT = exact("0.74")  # 1 / Pr_t in neutral air, in the same fit.


def obukhov_length(friction_velocity, temperature, heat_flux, density, heat_capacity, gravity):
    """L = -v*^3 / (kappa (g / T) H / (c_p rho)): the height where buoyancy matches shear.

    H is the sensible heat flux upward from the ground. Air warmed from below (H > 0) gives
    L < 0, unstable; air cooled from below gives L > 0, stable.
    """
    buoyancy = gravity / temperature * heat_flux / (heat_capacity * density)
    if buoyancy == 0 * buoyancy:
        raise ChemError("with no heat flux the air is neutral and L is infinite")
    return -(friction_velocity**3) / (_KARMAN * buoyancy)


def momentum_profile(stability):
    """phi_m(z / L): (1 - 15 z/L)^(-1/4) for unstable air, 1 + 4.7 z/L for stable air."""
    if not _in_the_surface_layer(stability):
        raise ChemError("give z / L as an exact number above -2 and below 1")
    if stability < 0:
        return 1 / sqrt(sqrt(1 - 15 * stability))
    return 1 + exact("4.7") * stability


def heat_profile(stability):
    """phi_H(z / L): 0.74 (1 - 9 z/L)^(-1/2) for unstable air, 0.74 + 4.7 z/L for stable air."""
    if not _in_the_surface_layer(stability):
        raise ChemError("give z / L as an exact number above -2 and below 1")
    if stability < 0:
        return _NEUTRAL_HEAT / sqrt(1 - 9 * stability)
    return _NEUTRAL_HEAT + exact("4.7") * stability


def _in_the_surface_layer(stability):
    """z / L is an exact number above -2 and below 1, where the 1971 fit holds."""
    return (
        isinstance(stability, int | _FRACTION)
        and not isinstance(stability, bool)
        and -2 < stability < 1
    )


@law(when=_in_the_surface_layer, source=_MONIN_OBUKHOV)
def monin_obukhov(stability):
    """In the surface layer, wind and temperature change with height by functions of z / L only.

    z / L is an exact number above -2 and below 1, where the 1971 fit holds. Monin and Obukhov
    found that kappa z / v* dv/dz = phi_m(z / L) and z / T* dT/dz = phi_H(z / L), with L the
    Obukhov length, so that one number sets the shape of both profiles at every height. The
    check takes the fit of Businger et al. (1971): both functions take their neutral values,
    1 and 0.74, at z / L = 0. Air warmed from below (z / L < 0) mixes better, so both fall below
    them, and air cooled from below damps the eddies, so both rise above them. Refused: z / L at
    or below -2, or at or above 1, outside the data that the fit came from.
    """
    momentum, heat = momentum_profile(stability), heat_profile(stability)
    if stability == 0:
        return momentum == 1 and heat == _NEUTRAL_HEAT
    side = 1 if stability > 0 else -1
    return side * (momentum - 1) > 0 and side * (heat - _NEUTRAL_HEAT) > 0


@theorem
def air_warmed_from_below_mixes_and_air_cooled_from_below_does_not():
    """At z / L = -1, phi_m = 16^(-1/4) = 1/2; at z / L = 1/2, phi_m = 3.35 and phi_H = 3.09.

    A day with 300 K air, 200 W/m^2 rising from the ground and v* = 0.3 m/s has L of about
    -14 m. Neutral air (no heat flux) has no Obukhov length.
    """
    day = obukhov_length(
        quantity("0.3 m/s"),
        quantity("300 K"),
        quantity("200 W/m^2"),
        quantity("1.2 kg/m^3"),
        quantity("1005 J kg^-1 K^-1"),
        quantity("9.8 m s^-2"),
    )
    return (
        monin_obukhov(-1)
        and momentum_profile(-1) == exact("1/2")
        and monin_obukhov(exact("1/2"))
        and momentum_profile(exact("1/2")) == exact("3.35")
        and heat_profile(exact("1/2")) == exact("3.09")
        and monin_obukhov(0)
        and quantity("-15 m") < day < quantity("-14 m")
        and not monin_obukhov.applies(-2)
        and not monin_obukhov.applies(1)
    )


assert blasius_equation(2, 3, 4, -6)
assert not blasius_equation.applies(-1, 3, 4, -6)


# The Ekman layer: a steady wind or current over a floor on a turning planet.
_EKMAN = (
    "Kim and Farrell, Statistical state dynamics based study of the turbulent Ekman layer,"
    " arXiv:2601.03033 (2026), doi:10.48550/arXiv.2601.03033, eqs. 2.4 to 2.7, after Ekman,"
    " Ark. Mat. Astron. Fys. 2, no. 11 (1905)"
)
_m = quantity("1 m")
_QUANTITY = type(_m)


def _need_positive(unit, **named):
    """Refuse a value that is not a quantity in `unit`, or is not above zero."""
    for name, value in named.items():
        if not (isinstance(value, _QUANTITY) and value.dimension == quantity(unit).dimension):
            raise ChemError(f"the {name} must be a quantity in {unit}")
        # The lowest value its bounds allow must be above zero, not only its centre.
        if not value.least > 0:
            raise ChemError(f"the {name} must be above zero")


def ekman_depth(viscosity, coriolis):
    """delta = sqrt(2 nu / f): how deep the turning reaches into the layer.

    With f = 2 Omega it is the paper's D = sqrt(nu / Omega).
    """
    _need_positive("1 m^2/s", viscosity=viscosity)
    _need_positive("1 s^-1", **{"Coriolis parameter": coriolis})
    return sqrt(2 * viscosity / coriolis)


def ekman_profile(speed, depth, height):
    """The velocity (u, v) at a height above the floor, for a geostrophic flow U along x.

    u = U (1 - e^-h cos h) and v = U e^-h sin h, with h = height / delta (eqs. 2.5 and 2.7).
    v is the flow across the isobars, toward low pressure; it is to the left of the flow above
    where f is above zero.
    """
    if not depth > 0 * depth:
        raise ChemError("the depth must be above zero")
    if height < 0 * height:
        raise ChemError("the height must not be below the floor")
    h = height / depth
    fade = exp(-h)
    return speed * (1 - fade * cos(h)), speed * fade * sin(h)


def _turning_floor(along, across, speed, coriolis, viscosity, height):
    """The geostrophic speed, f and the viscosity are above zero, and the height is not below 0.

    So the floor is still, f is that of the northern hemisphere, and the flow above it is steady.
    """
    try:
        _need_positive("1 m/s", speed=speed)
        _need_positive("1 s^-1", **{"Coriolis parameter": coriolis})
        _need_positive("1 m^2/s", viscosity=viscosity)
    except ChemError:
        return False
    return isinstance(height, _QUANTITY) and height.dimension == _m.dimension and height >= 0 * _m


@law(when=_turning_floor, source=_EKMAN)
def ekman_layer(along, across, speed, coriolis, viscosity, height):
    """Under a geostrophic flow U, a still floor turns the wind into the Ekman spiral.

    The Coriolis force, the viscous stress and the pressure gradient balance (eq. 2.4). Along
    the flow, u = U (1 - e^-h cos h); across it, v = U e^-h sin h, with h = z / sqrt(2 nu / f).
    The flow is laminar, steady and the same at every point of the floor. A turbulent layer
    obeys it only with an eddy viscosity in place of nu, and then only roughly.
    """
    u, v = ekman_profile(speed, ekman_depth(viscosity, coriolis), height)
    return agrees(along, u) and agrees(across, v)


def _spiral(h):
    """The profile in units of U and delta, as series, for the calculus program."""
    fade = _calculus.exponential(-h)
    return 1 - fade * _calculus.cosine(h), fade * _calculus.sine(h)


@theorem
def the_ekman_spiral_balances_turning_against_friction_and_sticks_to_the_floor():
    """In units of U and delta, with f = 2 and nu = 1, so that delta = 1, the profile solves
    nu u'' = -f v and nu v'' = f (u - 1) at heights 1/2, 1 and 3 (eq. 2.4). It is 0 at the floor,
    so the floor is still, and at height 20 it is within 1e-8 of the flow above."""
    solves = True
    for at in (exact("1/2"), exact(1), exact(3)):
        (h,) = _calculus.variables(at, order=2)
        u, v = _spiral(h)
        u2 = _calculus.derivative(u, 0, 0).value
        v2 = _calculus.derivative(v, 0, 0).value
        solves = solves and agrees(u2, -2 * v.value) and agrees(v2, 2 * (u.value - 1))
    floor = ekman_profile(exact(1), exact(1), exact(0))
    top_u, top_v = ekman_profile(exact(1), exact(1), exact(20))
    return (
        solves and floor == (0, 0) and abs(top_u - 1) < exact("1e-8") and abs(top_v) < exact("1e-8")
    )


@theorem
def the_wind_at_the_floor_turns_45_degrees_and_half_a_depth_crosses_the_isobars():
    """Just above the floor du/dz = dv/dz = U / delta, so the stress on the floor points 45
    degrees from the flow above. Across the isobars the layer carries U delta / 2 per metre of
    floor: the integral of e^-h sin h from 0 to 30 is 1/2, to within 1e-6."""
    along = _calculus.slope(lambda h: _spiral(h)[0], exact(0))
    across = _calculus.slope(lambda h: _spiral(h)[1], exact(0))
    carried = _calculus.integral(lambda h: _spiral(h)[1], exact(0), exact(30), pieces=30)
    return (
        agrees(along, 1) and agrees(across, 1) and exact("0.499999") < carried < exact("0.500001")
    )


@theorem
def the_ekman_layer_of_the_lower_air_is_about_300_metres_deep():
    """With an eddy viscosity of 5 m^2/s and f = 1e-4 per second, at about 43 degrees north,
    delta = 316 m. The paper's D = sqrt(nu / Omega) is the same length for f = 2 Omega. Under
    a 10 m/s flow, 100 m up the wind is 3.1 m/s along it and 2.3 m/s across it, and the law
    holds there and refuses a height below the floor or f of the southern hemisphere."""
    nu, f = quantity("5 m^2/s"), quantity("1e-4 s^-1")
    depth = ekman_depth(nu, f)
    speed, up = quantity("10 m/s"), quantity("100 m")
    u, v = ekman_profile(speed, depth, up)
    return (
        quantity("316 m") < depth < quantity("317 m")
        and quantity("3.0 m/s") < u < quantity("3.2 m/s")
        and quantity("2.2 m/s") < v < quantity("2.4 m/s")
        and ekman_layer(u, v, speed, f, nu, up)
        and not ekman_layer(v, u, speed, f, nu, up)
        and not ekman_layer.applies(u, v, speed, f, nu, -up)
        and not ekman_layer.applies(u, v, speed, -f, nu, up)
    )
