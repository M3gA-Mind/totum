"""The two families of closed orbits in Bertrand's theorem.

In Newtonian relative motion, the two attractive central potentials are proportional to
−1/r and r². The derivations below establish closure for those potentials. The converse
of Bertrand's theorem is outside this program.
"""

_pull_unit = quantity("1 m^3/s^2")
_spin_unit = quantity("1 m^2/s")
_frequency_unit = quantity("1 s^-1")
_length_unit = quantity("1 m")
_speed_unit = quantity("1 m/s")
# A full-turn angle is below seven radians. The default 48-digit sine and cosine
# enclosures, including the error in pi, fit inside this share of the state scale.
_rounding = exact("1e-40")


def _bound_kepler(pull, spin, eccentricity):
    """The pull is positive, the specific angular momentum is nonzero, and 0 ≤ e < 1."""
    return pull > 0 * _pull_unit and abs(spin) > 0 * _spin_unit and 0 <= eccentricity < 1


def kepler_radial_state(pull, spin, eccentricity, angle):
    """Give inverse radius and outward radial speed at a true anomaly in radians.

    Pull is G times the total mass. Spin is signed angular momentum per unit reduced mass.
    The direction of closest approach is the angular origin.
    """
    if not _bound_kepler(pull, spin, eccentricity):
        raise ChemError(
            "give positive Kepler pull, nonzero specific spin, and eccentricity in [0, 1)"
        )
    return (
        pull / spin**2 * (1 + eccentricity * cos(angle)),
        pull / spin * eccentricity * sin(angle),
    )


@law(when=_bound_kepler)
def kepler_orbit_closes(pull, spin, eccentricity):
    """Every bounded noncollision Kepler orbit returns to its full state after one revolution.

    The pull is positive, the specific angular momentum h is nonzero, and 0 ≤ e < 1.
    Newton's radial equation is r̈ − r θ̇² = −pull/r², and zero torque gives θ̇ = h/r².
    For u = 1/r this gives u″ + u = pull/h², with primes in θ. Its full solution,
    after choosing the angular origin, is u = (pull/h²)(1 + e cos θ).
    The reciprocal radius is strictly positive and bounded away from zero. One turn
    takes finite time since dt/dθ = r²/h is bounded. The angular direction, u and
    ṙ = −h u′ repeat. The transverse velocity h u therefore repeats as well.

    A certificate from the equations of motion waits on tinyhumansai/totum#291 for
    exact return of periodic motions. This check evaluates the analytic state before
    at closest approach and after one revolution.
    """
    angle = 2 * pi if spin > 0 * _spin_unit else -2 * pi
    inverse_radius, radial_speed = kepler_radial_state(pull, spin, eccentricity, angle)
    inverse_scale, speed_scale = pull / spin**2, pull / abs(spin)
    return (
        agrees(cos(angle), 1, within=_rounding)
        and agrees(sin(angle), 0, within=_rounding)
        and agrees(
            inverse_radius, inverse_scale * (1 + eccentricity), within=_rounding * inverse_scale
        )
        and agrees(radial_speed, 0 * _speed_unit, within=_rounding * speed_scale)
    )


def _harmonic_range(frequency, position, velocity):
    """The angular frequency is positive and the initial state has two planar coordinates."""
    return (
        frequency > 0 * _frequency_unit
        and len(position) == len(velocity) == 2
        and all(0 * _length_unit <= abs(r) for r in position)
        and all(0 * _speed_unit <= abs(v) for v in velocity)
    )


def harmonic_state(frequency, position, velocity, elapsed):
    """Give the planar position and velocity at a time in the isotropic quadratic potential."""
    if not _harmonic_range(frequency, position, velocity):
        raise ChemError("give positive angular frequency and two position and velocity coordinates")
    angle = frequency * elapsed
    c, s = cos(angle), sin(angle)
    pairs = tuple(zip(position, velocity, strict=True))
    return (
        tuple(c * r + s * v / frequency for r, v in pairs),
        tuple(c * v - s * r * frequency for r, v in pairs),
    )


@law(when=_harmonic_range)
def harmonic_orbit_closes(frequency, position, velocity):
    """Every planar orbit in an attractive isotropic quadratic potential is periodic.

    The angular frequency is positive and the initial state has two planar coordinates.
    For potential per unit mass ω²|r|²/2, Newton gives r̈ = −ω² r. In each Cartesian
    direction the general solution is r₀ cos(ωt) + (v₀/ω) sin(ωt), as substitution and
    the initial conditions show. Both directions and both velocities repeat after
    2π/ω. The force is regular at the origin, so even straight-line oscillations
    through the origin follow the same equation.

    A certificate from the equations of motion waits on tinyhumansai/totum#291 for
    exact return of periodic motions. This check evaluates the analytic state after
    one period and compares it with the initial state.
    """
    final = harmonic_state(frequency, position, velocity, 2 * pi / frequency)
    final_position, final_velocity = final
    return all(
        agrees(r, end_r, within=_rounding * (abs(r) + abs(v) / frequency))
        and agrees(v, end_v, within=_rounding * (abs(v) + abs(r) * frequency))
        for r, v, end_r, end_v in zip(
            position, velocity, final_position, final_velocity, strict=True
        )
    )


@theorem
def a_kepler_ellipse_returns_after_a_full_turn():
    """A synthetic eccentric Kepler orbit closes. Zero spin and parabolic energy are excluded."""
    pull, spin, e = 2 * _pull_unit, 2 * _spin_unit, exact("1/2")
    return (
        kepler_orbit_closes(pull, spin, e)
        and kepler_orbit_closes(pull, -spin, e)
        and not kepler_orbit_closes.applies(pull, 0 * spin, e)
        and not kepler_orbit_closes.applies(pull, spin, 1)
    )


@theorem
def a_quadratic_ellipse_returns_after_a_full_period():
    """Two independent Cartesian motions repeat together in one isotropic potential."""
    frequency = 2 * _frequency_unit
    position, velocity = (2 * _length_unit, _length_unit), (_speed_unit, 3 * _speed_unit)
    return harmonic_orbit_closes(frequency, position, velocity) and not (
        harmonic_orbit_closes.applies(0 * frequency, position, velocity)
    )
