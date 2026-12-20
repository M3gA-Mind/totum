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


assert blasius_equation(2, 3, 4, -6)
assert not blasius_equation.applies(-1, 3, 4, -6)
