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
