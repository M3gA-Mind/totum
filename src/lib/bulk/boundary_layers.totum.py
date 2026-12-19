"""The steady laminar boundary layer and the Blasius flat-plate profile.

A thin layer keeps transverse viscous diffusion and drops streamwise diffusion. For a flat plate
with a uniform outer stream, the reduced equation has a similarity solution. Its wall shear
comes from a bounded shooting solution and a tail estimate, as in Töpfer's scaling method
(https://doi.org/10.1016/j.compfluid.2012.02.012).
"""


def _above_the_plate(eta, profile, curvature, third_derivative):
    """The dimensionless distance from the plate is nonnegative."""
    return eta >= 0


@law(when=_above_the_plate)
def blasius_equation(eta, profile, curvature, third_derivative):
    """Test 2 f''' + f f'' = 0 in the steady laminar flat-plate model.

    The plate has no slip and no suction. The outer speed U is uniform and positive.
    Use eta = y sqrt(U / (nu x)) for x > 0 and stream function sqrt(nu U x) f(eta).
    Substitution in the Prandtl equations gives this ODE with f(0) = f'(0) = 0 and
    f'(infinity) = 1. The derivation from the PDE awaits differential substitutions in
    named law proofs (tinyhumansai/totum#359).
    """
    return 2 * third_derivative + profile * curvature == 0


_f, _p, _q = unknown("f"), unknown("f'"), unknown("f''")
_limit, _margin = unknown("lim f'"), unknown("margin", above=0)
_rates = [(_f, _p), (_p, _q), (_q, -_f * _q / 2)]
_shot_curvature = exact("1/3")
_start = [_f == 0, _p == 0, _q == _shot_curvature]
_floor = exact("1.0022")
_ceiling = exact("1.0031")
_tail_start = [_q > 0, _p >= _floor, _f >= 5, _p + 2 * _q / 5 <= _ceiling]
_shear_low, _shear_high = exact("0.3315"), exact("0.3325")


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
    can therefore be continued at every finite time; the limit is at infinity.
    """
    return joined(
        [blasius_shot_reaches_the_tail, blasius_tail_stays_bounded, blasius_tail_velocity_settles],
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
    Starting with zero curvature gives the zero solution; starting with negative curvature
    keeps it negative by the integrating factor for f'', and f' cannot approach one.
    Thus f''(0) = (1/3) / (lim F')^(3/2) is unique. Square the two positive comparisons
    to use exact rational arithmetic.
    """
    return show(_shear_low**2 * _ceiling**3 < _shot_curvature**2) and show(
        _shot_curvature**2 < _shear_high**2 * _floor**3
    )


def blasius_wall_shear_bounds():
    """The strict lower and upper bounds on the normalized Blasius curvature f''(0)."""
    return _shear_low, _shear_high


assert blasius_equation(2, 3, 4, -6)
