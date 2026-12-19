"""One real massless scalar wave outside a Schwarzschild black hole.

Use G = c = 1 and the regular chart (t, r, u, azimuth), where u is the cosine of
colatitude, -1 < u < 1. The mass M is positive and r > 2M. An angular harmonic of
degree l has spherical Laplacian eigenvalue -l(l+1). Removing a factor of 1/r
leaves a wave in time and tortoise radius with the spin-zero Regge-Wheeler potential.
See Khavkine, https://users.math.cas.cz/~khavkine/talk-ium-schw.pdf, slides 6 to 9.
"""

_einstein = use("einstein_equations")


def _wave_coefficients(metric, event):
    """The inverse metric and the drift of the scalar wave operator."""
    geometry = _einstein.Curvature(metric, event)
    inverse = geometry.inverse
    drift = [
        -sum(inverse[a][b] * geometry.paths[c][a][b] for a in range(4) for b in range(4))
        for c in range(4)
    ]
    return inverse, drift


def wave_operator(metric, event, field):
    """Apply the metric wave operator to an exact smooth scalar formula.

    Give four independent coordinate unknowns and the domain where the metric is smooth
    and invertible. Contract the scalar Hessian with the inverse metric. The connection
    term is the metric's path turning, obtained from its first slopes.
    """
    if len(event) != 4 or not all(isinstance(x, Unknown) for x in event):
        raise ChemError("give four independent coordinate unknowns to the wave operator")
    inverse, drift = _wave_coefficients(metric, event)
    first = [partial(field, axis) for axis in event]
    return sum(
        inverse[a][b] * partial(first[a], event[b]) for a in range(4) for b in range(4)
    ) + sum(drift[c] * first[c] for c in range(4))


def _lapse(mass_, radius):
    """The Schwarzschild factor f = 1 - 2M/r."""
    return 1 - 2 * mass_ / radius


def tortoise_radius(mass_, radius):
    """The radial coordinate r* = r + 2M log(r/(2M) - 1) for M > 0 and r > 2M."""
    if not (mass_ > 0 and radius > 2 * mass_):
        raise ChemError("give a positive mass and a radius beyond twice the mass")
    return radius + 2 * mass_ * log((radius - 2 * mass_) / (2 * mass_))


def tortoise_derivative(mass_, radius, mode):
    """Differentiate a smooth formula in the tortoise radius, holding time fixed."""
    return _lapse(mass_, radius) * partial(mode, radius)


def radial_wave_residual(mass_, radius, degree, t, mode):
    """Return -R_tt + R_r*r* - V_l R for an exterior mode R(t,r).

    Supply independent time and radius unknowns, positive mass, radius beyond twice
    the mass, and a nonnegative degree. The result vanishes for a radial solution.
    """
    outward = tortoise_derivative(mass_, radius, mode)
    return (
        -partial(partial(mode, t), t)
        + tortoise_derivative(mass_, radius, outward)
        - regge_wheeler_potential(mass_, radius, degree) * mode
    )


@theorem
def the_tortoise_derivative_is_the_radial_derivative_times_the_lapse():
    """For every exterior radius, dr*/dr = 1/f, so d/dr* = f d/dr."""
    mass_, radius = unknown("M", above=0), unknown("r")
    with given(radius > 2 * mass_, example=[mass_ == 1, radius == 4]):
        return show(_lapse(mass_, radius) * partial(tortoise_radius(mass_, radius), radius) == 1)


@theorem
def separation_gives_the_regge_wheeler_equation_at_every_event():
    """For each nonzero spherical harmonic Y, □(RY/r)=0 iff the radial residual vanishes.

    The proof includes the angular residual Δ_S²Y + l(l+1)Y before setting it to zero.
    The quadratic polynomials used here span every value, first derivative, and pure
    second derivative of R and Y at each event: choose the quadratic coefficients for
    the second derivatives, then the linear ones for the first derivatives, then the
    constants. Mixed derivatives drop out because the Schwarzschild inverse is diagonal.
    Thus the identity applies to any twice differentiable R(t,r) and Y(u,azimuth).
    For a harmonic, the only factor on the radial residual is Y/(r-2M). At its nodes
    the wave equation holds automatically. A nonzero harmonic has a direction off
    its nodes, which gives the converse for each (t,r) when □(RY/r)=0 at every angle.
    """
    mass_, degree = unknown("M", above=0), unknown("l")
    t, r, u, angle = unknown("t"), unknown("r"), unknown("u"), unknown("azimuth")
    a, b, c, d, e = [unknown(name) for name in ("R0", "Rt0", "Rr0", "Rtt", "Rrr")]
    p, q, s, v, w = [unknown(name) for name in ("Y0", "Yu0", "Ya0", "Yuu", "Yaa")]
    with given(
        r > 2 * mass_,
        u > -1,
        u < 1,
        degree >= 0,
        example=[mass_ == 1, r == 4, u == 0, degree == 1],
    ):
        radial = a + b * t + c * r + (d * t**2 + e * r**2) / 2
        harmonic = p + q * u + s * angle + (v * u**2 + w * angle**2) / 2
        side = 1 - u**2
        angular_residual = (
            partial(side * partial(harmonic, u), u)
            + partial(partial(harmonic, angle), angle) / side
            + degree * (degree + 1) * harmonic
        )
        metric = _einstein.kerr(mass_, 0)
        wave = wave_operator(metric, (t, r, u, angle), radial * harmonic / r)
        residual = radial_wave_residual(mass_, r, degree, t, radial)
        return show(
            (r - 2 * mass_) * wave
            == harmonic * residual + _lapse(mass_, r) * radial * angular_residual / r**2
        )
