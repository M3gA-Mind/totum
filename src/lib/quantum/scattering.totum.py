"""Waves that bounce off a force: partial waves, phase shifts, and the areas that follow.

A slow particle meets a force and leaves as a spherical wave, shifted in phase by the force. Each
orbital turns by its own phase shift. Here they are found for a hard ball and a square well by
stepping the radial equation outward, and then written as formulas. The same shifts give the area
4 pi a^2 at low energy, the optical theorem, the Born approximation, and Rutherford's area from a
screened charge, and Mott's area for two identical charges, whose two waves are added by
`identical_particles.exchange_area`.

Most phase shifts are given as tangents. For the s-wave square well, the continuous phase
gives Levinson's bound-state count, even at a zero-energy threshold. A separate isolated
elastic pole gives the Breit-Wigner cross section. The raw steps are exact arithmetic cut
into steps, so their bounds do not cover the size of the steps.
"""

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_hbar = _constants.reduced_planck
_particles = use("particles")
_identical = use("identical_particles")
_matter_waves = use("matter_waves")
_electrostatics = use("electrostatics")
_schrodinger, _calculus = use("schrodinger"), use("calculus")
_neutron, _proton = _particles.neutron, _particles.proton

# The lengths, range and area below are row 6 of Table 4 (Houk and Wilson 1968, Houk 1971).
# Babenko and Petrov, arXiv:0704.1024, Table 4, row Expt. [10, 12]

# `_round` keeps 30 decimal places. Below are a barn, 1e-28 m^2, the unit of
# areas in nuclear physics, and other units used often.
_SCALE = 10**30
_barn = quantity("1e-28 m^2")
_nm = quantity("1 nm")
_one_per_nm = quantity("1 nm^-1")
_tenth = exact("1/10")


def _need(**values):
    """Refuse a value that is not above zero, saying which it was."""
    for name, x in values.items():
        try:
            fine = x > 0 * x
        except TypeError, ChemError:
            raise ChemError(
                f"the {name} must be a number or a quantity above zero: {x!r}"
            ) from None
        if not fine:
            raise ChemError(f"the {name} must be above zero: it is {x}")


def _in(unit, **values):
    """Refuse a value that is not a quantity in `unit`, or in a unit of its kind."""
    want = quantity(f"1 {unit}").dimension
    for name, x in values.items():
        if not (isinstance(x, Quantity) and x.dimension == want):
            raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")


def _waves(shifts):
    """Refuse a list of shifts that has nothing in it, since no wave means no area."""
    if not shifts:
        raise ChemError("the shifts need at least one partial wave: the list is empty")


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


def _plain(x):
    """Whether x is a number with no unit. It never raises, so that a range can use it."""
    if isinstance(x, Quantity):
        return x.dimension == pi.dimension
    return isinstance(x, int | type(exact(1))) and not isinstance(x, bool)


def _a_direction(angle):
    """Refuse an angle that is not between 0 and pi, where nothing is scattered or it is missing."""
    if not 0 < middle(angle) <= middle(pi):
        raise ChemError(f"the angle must be above 0 and at most pi, in radians: it is {angle}")


def _round(x):
    """Keep exact numbers small: round to 30 places. The error is far below every bound used."""
    return exact(round(x * _SCALE)) / _SCALE


def _riccati(orbital, x):
    """The two free radial waves at x = k r: x j(x) and x n(x), built from sin and cos."""
    # Start from the orbitals 0 and 1, and go up by the rule that links three in
    # a row.
    s, c = sin(x), cos(x)
    j, n = [s, s / x - c], [-c, -c / x - s]
    for m in range(1, orbital):
        j.append((2 * m + 1) / x * j[m] - j[m - 1])
        n.append((2 * m + 1) / x * n[m] - n[m - 1])
    return j[orbital], n[orbital]


def _tan_from_waves(orbital, x_before, x_at, u_before, u_at):
    """The shift that makes the free wave j - tan(delta) n pass through two values of u."""
    jb, nb = _riccati(orbital, x_before)
    ja, na = _riccati(orbital, x_at)
    return (u_before * ja - u_at * jb) / (u_before * na - u_at * nb)


def _march(bend, x, step, first, second, count):
    """Step u'' = bend(x) u outward by Numerov's rule. Gives count + 1 values."""
    # Numerov's rule: each value from the two before it, with an error of order
    # step^6 per step.
    k = step * step / 12
    values = [first, second]
    before, here = bend(x), bend(x + step)
    for n in range(2, count + 1):
        ahead = bend(x + n * step)
        top = (2 + 10 * k * here) * values[-1] - (1 - k * before) * values[-2]
        values.append(_round(top / (1 - k * ahead)))
        before, here = here, ahead
    return values


def _slide(u, slope, g, h):
    """Where u'' = -g u takes a wave one step on, from its value and slope (a series to h^7)."""
    g1, g2, g3 = g * h * h, (g * h * h) ** 2, (g * h * h) ** 3
    return u * (1 - g1 / 2 + g2 / 24 - g3 / 720) + slope * h * (1 - g1 / 6 + g2 / 120 - g3 / 5040)


def _follow_hard_ball(orbital, k, a):
    """Start at the surface of a hard ball, where the wave is zero, and step the radial equation.

    In units of 1 / k the equation is u'' = (l (l + 1) / x^2 - 1) u. After six radians the wave is
    compared with the free waves at its last two points, which gives tan(delta).

    The bounds of the answer do not cover the 600 steps. With twice as many the answer moves by
    2.3e-6 for orbital 6 at the edge k a = 2, about a fourth of `within`; from orbital 8 up the
    steps are off by more than `within` (2.4e-5), which is why the range stops at 6.
    """
    x0, count = (k * a).value, 600
    h = exact(6) / count
    pull = exact(orbital * (orbital + 1))

    def bend(x):
        """The factor in u'' = bend(x) u: the barrier of turning, less the
        energy."""
        return _round(pull / x**2 - 1)

    # One step out from the surface: the series of a wave that starts at 0 with
    # slope 1.
    first = _round(h + bend(x0) * h**3 / 6 - 2 * pull / x0**3 * h**4 / 12)
    u = _march(bend, x0, h, exact(0), first, count)
    return _tan_from_waves(orbital, x0 + (count - 1) * h, x0 + count * h, u[-2], u[-1])


def _not_too_close(orbital, k, a):
    """The orbital is from 0 to 6, the ball is not too small for the steps (k a is at least a third
    of the orbital number), and tan(delta) is not nearly 0 or infinite: past k a = orbital + 1 the
    free waves j and n must both be above 1/20 in size.

    Where j or n is zero, the shift is zero or infinite, and the steps' own error is a large share
    of it. At 1e-5 from such a point the gap is 1.3e-5.
    """
    if not (
        (isinstance(orbital, int) and not isinstance(orbital, bool))
        and 0 <= orbital <= 6
        and _above_zero(k, a)
    ):
        return False
    x = k * a
    if not _plain(x) or x * 3 < orbital:
        return False
    if x <= orbital + 1:
        return True
    j, n = _riccati(orbital, x)
    return abs(j) > exact("1/20") and abs(n) > exact("1/20")


@reduction(
    of=_follow_hard_ball,
    when=_not_too_close,
    tried=[
        (0, _one_per_nm, _nm),
        (1, _one_per_nm, quantity("1.5 nm")),
        (2, _one_per_nm, quantity("2 nm")),
        (1, _one_per_nm, _nm / 3),
        (3, _one_per_nm, _nm),
        (6, _one_per_nm, 2 * _nm),
    ],
    within=exact("1e-5"),
)
def hard_ball_tan_shift(orbital, k, a):
    """A wave of this orbital meets a hard ball of radius a and turns by tan(delta) = j(ka) / n(ka).

    The wave must vanish at the surface. For the s-wave this is delta = -ka. The free waves j and n
    are the spherical ones, written with sin and cos.
    """
    _need(k=k, a=a)
    j, n = _riccati(orbital, k * a)
    return j / n


def _follow_well(k, k0, a):
    """Step the radial equation of an s-wave through a square well, and then out of it.

    The wave starts at the centre as zero with slope 1. Inside, u'' = -(1 + (k0/k)^2) u. At the
    edge its slope is found from the last five points. Outside, u'' = -u.

    The bounds of the answer do not cover the steps: 600 inside and 1200 outside. With twice as
    many, the answer moves by 2e-7 at most in the range (it moved by 2e-6 with half as many,
    and by far more for a faint well, which is why the range has a lower limit).
    """
    edge, inside, outside = (k * a).value, 600, 1200
    deep = 1 + ((k0 / k) ** 2).value
    h = edge / inside
    u = _march(lambda x: -deep, exact(0), h, exact(0), _round(_slide(0, 1, deep, h)), inside)

    # The slope at the edge, from the last five values inside (a five-point
    # difference).
    w = u[-5:][::-1]
    slope = _round((25 * w[0] - 48 * w[1] + 36 * w[2] - 16 * w[3] + 3 * w[4]) / (12 * h))

    # Outside, follow the free wave for six radians, from the value and slope at
    # the edge.
    far = exact(6) / outside
    out = _march(lambda x: -1, edge, far, u[-1], _round(_slide(u[-1], slope, 1, far)), outside)
    return _tan_from_waves(0, edge + (outside - 1) * far, edge + outside * far, out[-2], out[-1])


def _resolved(k, k0, a):
    """The steps can follow the well: k a is below 3 and K a is below 6, with K^2 = k^2 + k0^2.

    Nor may the wave's slope at the edge be nearly zero, as it is at a resonance, where tan(delta)
    blows up and the slope found from the steps is too uncertain: cos(K a) is above 1/20.
    And the shift may not be so small that the steps' own error is as big: k k0^2 a^3 is at
    least 2e-5, since the shift of a faint well is k0^2 / k times a length.
    """
    if not _above_zero(k, k0, a):
        return False
    big = sqrt(k**2 + k0**2) * a
    return (
        k * a < 3
        and big < 6
        and abs(cos(big)) > exact("1/20")
        and k * k0**2 * a**3 >= exact("2e-5")
    )


@reduction(
    of=_follow_well,
    when=_resolved,
    tried=[
        (_one_per_nm, _one_per_nm, _nm),
        (_one_per_nm, quantity("1.5 nm^-1"), quantity("2 nm")),
        (quantity("0.05 nm^-1"), _one_per_nm, _nm),
        (quantity("2.9 nm^-1"), quantity("5 nm^-1"), _nm),
        (quantity("0.1 nm^-1"), quantity("1.63 nm^-1"), _nm),
    ],
    within=exact("1e-5"),
)
def square_well_tan_shift(k, k0, a):
    """An s-wave of wavenumber k in a square well of radius a, deep enough for wavenumber k0.

    Inside the wave is sin(K r), with K^2 = k^2 + k0^2, and outside it is sin(k r + delta). Their
    slopes must meet at the edge, which gives tan(delta).
    """
    _need(k=k, k0=k0, a=a)
    big = sqrt(k**2 + k0**2)
    inner, outer = sin(big * a) / cos(big * a), sin(k * a) / cos(k * a)
    return (k * inner - big * outer) / (big + k * inner * outer)


def scattering_length(k0, a):
    """Minus the slope of the s-wave shift at zero energy: a (1 - tan(k0 a) / (k0 a)) for a well."""
    _need(k0=k0, a=a)
    return a * (1 - sin(k0 * a) / cos(k0 * a) / (k0 * a))


# Write k times the resonant amplitude as u + i v. Multiplying by x + i removes
# the pole at x = -i. These are the real and imaginary parts of that equation.
_x, _separation, _u, _v = (unknown(s) for s in ("detuning", "separation", "real", "imaginary"))


@law(
    always=(
        "The two equations are the parts of one equation that defines a pure elastic pole, so "
        "they hold at every detuning on it."
    ),
    over=(_x, _u, _v),
    source="J. R. Taylor, Scattering Theory (1972), §20, pure Breit-Wigner pole",
)
def elastic_pole_real(detuning, real, imaginary):
    """The real part of (x + i)(u + i v) = -1 for a pure elastic pole."""
    return detuning * real - imaginary == -1


@law(
    always=(
        "The two equations are the parts of one equation that defines a pure elastic pole, so "
        "they hold at every detuning on it."
    ),
    over=(_x, _u, _v),
    source="J. R. Taylor, Scattering Theory (1972), §20, pure Breit-Wigner pole",
)
def elastic_pole_imaginary(detuning, real, imaginary):
    """The imaginary part of (x + i)(u + i v) = -1 for a pure elastic pole."""
    return real + detuning * imaginary == 0


def _isolated_pole(detuning, separation):
    """Within one full width of the center, with other poles and thresholds at least two full
    widths from the center. Both detuning and separation are in half-widths.
    """
    return detuning >= -2, detuning <= 2, separation >= 4


def _breit_wigner_range(detuning, separation, real, imaginary):
    """Within one full width of the center, with other poles and thresholds at least two full
    widths from the center. Both detuning and separation are in half-widths.
    """
    return _isolated_pole(detuning, separation)


def _pole_denominator(detuning):
    """The squared size of x + i."""
    return 1 + detuning**2


@law(
    when=_breit_wigner_range,
    over=(_x, _separation, _u, _v),
    from_=[(elastic_pole_real, (_x, _u, _v)), (elastic_pole_imaginary, (_x, _u, _v))],
    example=[_x == 0, _separation == 4, _u == 0, _v == 1],
    agreement=True,
)
def breit_wigner(detuning, separation, real, imaginary):
    """The elastic partial cross section divided by its unitarity area is 1 / (1 + x²).

    The pole is at E_r - i Γ/2 and x = (E - E_r)/(Γ/2). In the pure pole model the scattering
    matrix is (x - i)/(x + i), so the reduced amplitude (S - 1)/(2i) satisfies the two named
    pole equations. The squared amplitude gives the fraction of the unitarity area.
    This is exact for one elastic pole with no background and a constant width. The window
    limits where to use that model. Separation alone supplies no error bound on background,
    inelasticity or energy dependence of the width.
    """
    return _pole_denominator(detuning) * (real**2 + imaginary**2), 1


def breit_wigner_fraction(energy, center, width, separation):
    """The fraction of the unitarity area for a pure pole, inside the Breit-Wigner window.

    Use exact numbers on one scale, or quantities with matching dimensions. The
    ratios also work with frequencies because the common conversion to energy cancels.
    """
    values = (energy, center, width, separation)
    if isinstance(energy, Quantity):
        compatible = all(
            isinstance(value, Quantity) and value.dimension == energy.dimension for value in values
        )
    else:
        compatible = all(_plain(value) and not isinstance(value, Quantity) for value in values)
    if not compatible:
        raise ChemError("give the pole inputs as exact numbers or quantities with matching units")
    _need(width=width)
    detuning, clearance = 2 * (energy - center) / width, 2 * separation / width
    if not (_plain(detuning) and _plain(clearance) and all(_isolated_pole(detuning, clearance))):
        raise ChemError(
            "an isolated pole needs detuning at most one width and separation at least two widths"
        )
    return 1 / _pole_denominator(detuning)


def breit_wigner_cross_section(energy, center, width, separation, unitarity_area):
    """Multiply the pure pole fraction by 4 pi (2 l + 1)/k² at the incident energy.

    Supply that area for a spinless partial wave, or the corresponding area with spin weights.
    The caller supplies the distance in energy from the center to the nearest other pole or
    channel threshold. Energies are in the same units.
    """
    _in("J", energy=energy, center=center, width=width, separation=separation)
    _in("m^2", unitarity_area=unitarity_area)
    _need(unitarity_area=unitarity_area)
    return unitarity_area * breit_wigner_fraction(energy, center, width, separation)


def _wave_numbers(incident, depth):
    """Whether both wavenumbers times the radius over pi are positive dimensionless numbers."""
    return _plain(incident) and _plain(depth) and incident > 0 and depth > 0


def square_well_phase(incident, depth):
    """The continuous s-wave shift in radians, on the branch with delta(infinity) = 0.

    Inputs are k a / pi and k0 a / pi. Matching the radial wave and its slope gives
    exp(i(k a + delta)) proportional to cos(K a) + i (k/K) sin(K a), with positive
    proportionality. After rotation by -K a the real part is positive, so the
    arctangent of imaginary over real gives a continuous correction to (K - k) a.
    This formula keeps the phase through poles of its tangent.
    """
    if not _wave_numbers(incident, depth):
        raise ChemError(
            "the incident and well wavenumbers times the radius over pi must be positive"
        )
    inside = sqrt(incident**2 + depth**2)
    angle, ratio = pi * inside, incident / inside
    sine, cosine = sin(angle), cos(angle)
    return pi * (inside - incident) + atan(
        (ratio - 1) * sine * cosine / (cosine**2 + ratio * sine**2)
    )


def _levinson_range(depth):
    """The well depth k0 a / pi is a positive rational number, including half-integer thresholds."""
    return isinstance(depth, int | type(exact(1))) and not isinstance(depth, bool) and depth > 0


def square_well_threshold_phase(depth):
    """The limit of the continuous s-wave phase at k = 0, expressed in units of pi.

    As k tends to zero, the arctangent correction tends to the negative principal
    remainder of K a modulo pi. At a half integer the sine is nonzero and the cosine
    vanishes quadratically in k, so the correction tends to zero there.
    """
    if not _levinson_range(depth):
        raise ChemError("the well depth k0 a / pi must be a positive rational number")
    depth = exact(depth)
    remainder = (depth + exact("1/2")) % 1 - exact("1/2")
    return depth if remainder == -exact("1/2") else depth - remainder


@law(when=_levinson_range)
def levinson_square_well(depth):
    """The continuous s-wave phase increase from infinite to zero energy is pi per bound state.

    A zero-energy half-bound state contributes pi/2. The decaying exterior radial solution
    requires K cot(K a) = -κ, with (K a)² + (κ a)² = (k0 a)². There is one root in each
    negative-cotangent interval whose left endpoint lies strictly below k0 a. At equality,
    κ = 0 gives the half-bound state. Compare this count with the phase branch obtained
    independently by matching the positive-energy radial waves.

    The general certificate awaits symbolic endpoint limits in the science prover
    (tinyhumansai/totum#321). Bounded arctangent evaluates the phase at a given wavenumber.
    It cannot yet prove its continuous branch and both endpoint limits for every well.
    """
    depth = exact(depth)
    half = exact("1/2")
    whole = (depth - half) // 1
    if (depth - half) % 1 == 0:
        return square_well_threshold_phase(depth) == whole + exact("1/2")
    return square_well_threshold_phase(depth) == whole + 1


def _sin_squared(t):
    """sin^2(delta), from t = tan(delta)."""
    return t**2 / (1 + t**2)


def area_of_partial_waves(shifts, k):
    """The total area: 4 pi / k^2 times the sum of (2 l + 1) sin^2(delta), from each tan(delta)."""
    _need(k=k)
    _waves(shifts)
    return 4 * pi / k**2 * sum((2 * m + 1) * _sin_squared(t) for m, t in enumerate(shifts))


def forward_part_in_step(shifts, k):
    """Im f(0), the part of the forward wave that is in step with the beam: the same sum over k."""
    _need(k=k)
    _waves(shifts)
    return sum((2 * m + 1) * _sin_squared(t) for m, t in enumerate(shifts)) / k


def _legendre(orbital, x):
    """The Legendre polynomial P_l(x), which gives the shape of orbital l in
    angle."""
    p = [exact(1), x]
    for m in range(1, orbital):
        p.append(((2 * m + 1) * x * p[m] - m * p[m - 1]) / (m + 1))
    return p[orbital]


def area_by_angle(shifts, k, slices=60):
    """Add up |f|^2 over every direction, by Simpson's rule in cos(theta), with f from the shifts.

    f(theta) = (1 / k) times the sum of (2 l + 1) e^(i delta) sin(delta) P_l(cos theta).

    The bounds do not cover the size of the slices. At 15 slices for each partial wave the sum is
    off from the optical theorem by 1.9e-5 at most (hard balls, k a from 1 to 5, 4 to 16 waves),
    and 1.2e-6 at 30 slices for each, so fewer slices are refused.
    """
    _need(k=k)
    _waves(shifts)
    if not isinstance(slices, int) or slices < 2 or slices % 2:
        raise ChemError(f"Simpson's rule needs an even number of slices, 2 or more: it is {slices}")
    if slices < 15 * len(shifts):
        raise ChemError(
            f"{len(shifts)} partial waves need at least {15 * len(shifts)} slices, 15 for each: "
            f"it is {slices}"
        )

    def size(x):
        """|f|^2 at cos(theta) = x.

        With t = tan(delta), e^(i delta) sin(delta) is (t + i t^2) / (1 + t^2).
        """
        parts = [(2 * m + 1) * _legendre(m, x) / (1 + t**2) for m, t in enumerate(shifts)]
        real = sum(p * t for p, t in zip(parts, shifts, strict=True))
        imaginary = sum(p * t**2 for p, t in zip(parts, shifts, strict=True))
        return (real**2 + imaginary**2) / k**2

    # Simpson's weights 1, 4, 2, 4, ..., 1, then 2 pi for every turn around the
    # beam.
    weights = [1 if i in (0, slices) else 4 if i % 2 else 2 for i in range(slices + 1)]
    total = sum(w * size(-1 + exact(2 * i) / slices) for i, w in enumerate(weights))
    return 2 * pi * total * 2 / (3 * slices)


def _a_wave_that_leaves_the_beam(area, k, forward):
    """The wave number is above zero."""
    return k > 0 * k


@law(
    when=_a_wave_that_leaves_the_beam,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §6.2.4, The "
        "Optical Theorem"
    ),
)
def optical_theorem(area, k, forward):
    """The total area is (4 pi / k) Im f(0): what leaves the beam is shown by the forward wave."""
    return abs(area - 4 * pi / k * forward) < area / 10**4


def _slow_and_short(area, k, length, reach):
    """The wave is slow: k times the scattering length is below 1/20 and k times the reach is below
    1/10, and the length is not far below the reach: at least 50 k^2 reach^3.

    Where the length is nearly zero, the shape of the force decides the area: it goes as k^4 and not
    as the length squared. For a well the area was 77 times 4 pi a^2 at k a = 0.05 and a length of
    4e-5 nm.
    """
    if not (_above_zero(k, reach) and _plain(k * length) and _plain(k * reach)):
        return False
    return (
        k * abs(length) < exact("1/20")
        and k * reach < _tenth
        and abs(length) >= 50 * k**2 * reach**3
    )


@law(
    when=_slow_and_short,
    source=(
        "D. Tong, Lectures on Applications of Quantum Mechanics (Cambridge Part II, "
        "2017), section 10.2.5, The Scattering Length: sigma = 4 pi a_s^2, "
        "https://www.damtp.cam.ac.uk/user/tong/aqm/aqm.pdf"
    ),
)
def low_energy_area(area, k, length, reach):
    """At low energy only the s-wave is scattered, and the area is 4 pi a^2 (to 2%).

    The next terms are (k a)^2 and k^2 a r, at most 0.25% and 1% where k a is below 1/20 and k r is
    below 1/10, and the shape of the force adds at most 0.7% where the length is at least
    50 k^2 r^3, so 2% leaves room.

    A hard ball of radius a has scattering length a, so its area is four times its shadow.
    """
    return abs(area - 4 * pi * length**2) < area / 50


def born_tan_shift(k, k0, a):
    """The first-order shift of a shallow square well: (k0^2 / k) (a / 2 - sin(2 k a) / (4 k))."""
    _need(k=k, k0=k0, a=a)
    return k0**2 / k * (a / 2 - sin(2 * k * a) / (4 * k))


def _shallow(shift, k, k0, a):
    """The well is shallow: k0 a is below 1/2."""
    return _above_zero(k, k0, a) and k0 * a < exact("1/2")


@law(when=_shallow)
def born_shift(shift, k, k0, a):
    """For a shallow well the shift is the first-order one, to 11% (Born).

    The next term of the series is the gap: at the edge, k0 a = 1/2, the first-order shift is
    10.0% off for slow waves (k a below 0.1) and less for faster ones.
    """
    return abs(shift - born_tan_shift(k, k0, a)) < abs(shift) * exact("0.11")


def screened_charge_area(coupling, energy, reduced_mass, angle, screening):
    """Born's area per solid angle for a charge screened over a length L.

    It is (2 m C / hbar^2)^2 / (q^2 + 1 / L^2)^2, where C = Z1 Z2 e^2 / (4 pi eps0) and
    q = 2 k sin(angle / 2) says how much the wave is bent.
    """
    _in("J m", coupling=coupling)
    _in("J", energy=energy)
    _in("kg", reduced_mass=reduced_mass)
    _in("m", screening=screening)
    _need(energy=energy, reduced_mass=reduced_mass, screening=screening)
    _a_direction(angle)

    # The wavenumber, and how much the wave is bent: q = 2 k sin(angle / 2).
    k = sqrt(2 * reduced_mass * energy) / _hbar
    q = 2 * k * sin(angle / 2)
    return (2 * reduced_mass * coupling / _hbar**2) ** 2 / (q**2 + 1 / screening**2) ** 2


def rutherford_area(coupling, energy, angle):
    """Rutherford's area per solid angle: (C / (4 E))^2 / sin^4(angle / 2).

    This is for two particles that differ. For two identical ones, see `mott_area`.
    """
    _in("J m", coupling=coupling)
    _in("J", energy=energy)
    _need(energy=energy)
    _a_direction(angle)
    return (coupling / (4 * energy)) ** 2 / sin(angle / 2) ** 4


def _far_and_weak(area, coupling, energy, reduced_mass, angle, screening, identical):
    """The two particles differ, the screen is wide (q L above 20), and Born holds: C / (hbar v) is
    below 1/10.

    Two identical particles follow Mott's formula instead (see `mott`), which has a second term for
    the partner that recoils, and a third from the exchange of the two. At 60 degrees, with
    C / (hbar v) of 0.07, it gives 22% less than Rutherford for spin 1/2, and at 120 degrees 7 times
    as much.
    """
    if identical is not False:
        return False
    if not _above_zero(energy, reduced_mass, screening) or not 0 < middle(angle) <= middle(pi):
        return False
    k = sqrt(2 * reduced_mass * energy) / _hbar

    # C / (hbar v), the strength of the charge compared with the speed
    # (Sommerfeld's parameter).
    sommerfeld = abs(coupling) * sqrt(reduced_mass / (2 * energy)) / _hbar
    return 2 * k * sin(angle / 2) * screening > 20 and sommerfeld < _tenth


@law(
    when=_far_and_weak,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §6.4, Rutherford "
        "Scattering"
    ),
)
def rutherford(area, coupling, energy, reduced_mass, angle, screening, identical: bool):
    """A screened charge, seen from well inside its screen, scatters as Rutherford says (to 1%).

    The screen costs a factor (1 + 1 / (q L)^2)^-2, which is 0.5% at the edge q L = 20. The two
    particles must differ, so `identical` must be False: two identical ones are refused here, and
    are covered by `mott`.
    """
    return abs(area / rutherford_area(coupling, energy, angle) - 1) < exact("1/100")


def _sommerfeld(coupling, energy, reduced_mass):
    """C / (hbar v): how strong the charge is against the speed, with v the relative speed."""
    return coupling * sqrt(reduced_mass / (2 * energy)) / _hbar


def coulomb_amplitude(coupling, energy, reduced_mass, angle):
    """The wave that two point charges send out at `angle`, up to a phase they all share.

    It is -(eta / (2 k sin^2(angle / 2))) e^(-i eta ln sin^2(angle / 2)), with k the wavenumber
    and eta = C / (hbar v). The exact answer has one more factor, Gamma(1 + i eta) / Gamma(1 - i
    eta), whose size is 1 and which does not depend on the angle. It is dropped, because the area
    of every pair of waves is the same without it. So this is not the whole wave, and its phase is
    not to be read. Its square is `rutherford_area`.
    """
    _in("J m", coupling=coupling)
    _in("J", energy=energy)
    _in("kg", reduced_mass=reduced_mass)
    _need(coupling=coupling, energy=energy, reduced_mass=reduced_mass)
    _a_direction(angle)
    k = sqrt(2 * reduced_mass * energy) / _hbar
    eta = _sommerfeld(coupling, energy, reduced_mass)
    sine_squared = sin(angle / 2) ** 2
    return amplitude(-eta / (2 * k * sine_squared)) * phase(-eta * log(sine_squared))


def pair_area(coupling, energy, reduced_mass, angle, symmetric: bool):
    """Area per solid angle of two identical charges, in spin states that a swap changes or not.

    The wave out at `angle` and the one out at pi - angle are the same event, since the particles
    are the same. Their waves add, or subtract: |f(angle) + f(pi - angle)|^2 when the spin
    states are symmetric, and |f(angle) - f(pi - angle)|^2 when they change sign. `symmetric` is
    True or False.
    """
    if symmetric is not True and symmetric is not False:
        raise ChemError(f"`symmetric` must be True or False: it is {symmetric!r}")
    here = coulomb_amplitude(coupling, energy, reduced_mass, angle)
    partner = coulomb_amplitude(coupling, energy, reduced_mass, pi - angle)
    return (here + partner if symmetric else here - partner).probability


def mott_area(coupling, energy, reduced_mass, angle, spin):
    """Mott's area per solid angle for two identical charges that are not polarised, of spin `spin`.

    The spin states are all equally likely. The symmetric ones (`symmetric_share`) scatter
    as |f + f'|^2 and the rest as |f - f'|^2, with f' the wave at pi - angle. This sums them from
    the waves of `coulomb_amplitude`. Compare `mott_area_in_closed_form`.
    """
    here = coulomb_amplitude(coupling, energy, reduced_mass, angle)
    partner = coulomb_amplitude(coupling, energy, reduced_mass, pi - angle)
    return _identical.exchange_area(here, partner, spin)


def mott_area_in_closed_form(coupling, energy, reduced_mass, angle, spin):
    """Mott's formula, written out: (C / 4E)^2 times

    1 / sin^4 + 1 / cos^4 + (-1)^(2 s) / (2 s + 1) * 2 cos(eta ln tan^2) / (sin^2 cos^2),

    with sin and cos of angle / 2 and tan^2 of it. The first term is Rutherford's, and the second is
    the same for the partner that comes out the other way. The third comes from the swap, and
    has the sign of the particles: plus for bosons, minus for fermions.
    """
    _in("J m", coupling=coupling)
    _in("J", energy=energy)
    _in("kg", reduced_mass=reduced_mass)
    _need(coupling=coupling, energy=energy, reduced_mass=reduced_mass)
    _a_direction(angle)
    spin = _identical.checked_spin(spin)
    eta = _sommerfeld(coupling, energy, reduced_mass)
    sine_squared, cosine_squared = sin(angle / 2) ** 2, cos(angle / 2) ** 2
    sign = 1 if spin.denominator == 1 else -1
    swap = sign * 2 * cos(eta * log(sine_squared / cosine_squared)) / (2 * spin + 1)
    return (coupling / (4 * energy)) ** 2 * (
        1 / sine_squared**2 + 1 / cosine_squared**2 + swap / (sine_squared * cosine_squared)
    )


def screened_pair_area(coupling, energy, reduced_mass, angle, screening, spin):
    """The same area from Born's wave of a screened charge, which has no phase to carry.

    The wave is -(2 m C / hbar^2) / (q^2 + 1 / L^2), as in `screened_charge_area`, with the swap
    done on it in the same way as in `mott_area`. This is a second way to the area: it does not
    use the waves of `coulomb_amplitude`.
    """
    _in("J m", coupling=coupling)
    _in("J", energy=energy)
    _in("kg", reduced_mass=reduced_mass)
    _in("m", screening=screening)
    _need(energy=energy, reduced_mass=reduced_mass, screening=screening)
    _a_direction(angle)
    _identical.checked_spin(spin)
    k = sqrt(2 * reduced_mass * energy) / _hbar

    def wave(turn):
        q = 2 * k * sin(turn / 2)
        return -(2 * reduced_mass * coupling / _hbar**2) / (q**2 + 1 / screening**2)

    return _identical.exchange_area(wave(angle), wave(pi - angle), spin)


def _identical_far_and_weak(area, coupling, energy, reduced_mass, angle, screening, spin):
    """The spin is 0, 1/2, 1, ...; the speed is under a fifth of light; both screens are wide
    (q L above 20, for the angle and for pi - angle); and Born holds: C / (hbar v) is below 1/10.

    The speed is v = sqrt(2 E / m) for the relative energy E and reduced mass m.
    """
    if not _identical.is_spin(spin):
        return False
    if not _above_zero(coupling, energy, reduced_mass, screening):
        return False
    if not 0 < middle(angle) < middle(pi):
        return False
    k = sqrt(2 * reduced_mass * energy) / _hbar
    nearest = min(middle(sin(angle / 2)), middle(cos(angle / 2)))
    slow = 2 * energy / reduced_mass < (_constants.speed_of_light / 5) ** 2
    return (
        slow
        and 2 * k * nearest * screening > 20
        and _sommerfeld(coupling, energy, reduced_mass) < _tenth
    )


@law(when=_identical_far_and_weak)
def mott(area, coupling, energy, reduced_mass, angle, screening, spin):
    """Two identical screened charges, well inside the screen, scatter as Mott says (to 2%).

    `area` is `screened_pair_area`, and the claim is that it is `mott_area`. That is Born's wave
    with a swap against the exact wave of two point charges, with a swap too. They agree where
    Born holds.
    The spin must be 0, 1/2, 1, ... and the angle is between 0 and pi, both not included.
    It does not cover a beam or target that is polarised, forces that depend on spin, and
    speeds near that of light.
    """
    return abs(area / mott_area(coupling, energy, reduced_mass, angle, spin) - 1) < exact("1/50")


def deuteron_binding(triplet_length, triplet_range, reduced_mass):
    """The binding energy that the triplet scattering length and effective range imply.

    The expansion k cot(delta) = -1/a + r k^2 / 2 has a pole at k = i kappa, so that
    kappa = (1 - sqrt(1 - 2 r / a)) / r, and the energy is hbar^2 kappa^2 / (2 m).
    """
    _in("m", triplet_length=triplet_length, triplet_range=triplet_range)
    _in("kg", reduced_mass=reduced_mass)
    _need(triplet_length=triplet_length, triplet_range=triplet_range, reduced_mass=reduced_mass)
    if middle(2 * triplet_range) >= middle(triplet_length):
        raise ChemError(
            "no bound state: the scattering length must be more than twice the effective range"
        )
    kappa = (1 - sqrt(1 - 2 * triplet_range / triplet_length)) / triplet_range
    return (_hbar * kappa) ** 2 / (2 * reduced_mass)


def spin_averaged_area(triplet_length, singlet_length):
    """A neutron and a proton scatter as a triplet three times in four: pi (3 a_t^2 + a_s^2)."""
    return pi * (3 * triplet_length**2 + singlet_length**2)


def slow_neutron_wavenumber(energy):
    """The relative wavenumber of a neutron of this energy that hits a proton at rest."""
    _in("J", energy=energy)
    _need(energy=energy)
    wavelength = _matter_waves.wavelength_at_energy(_neutron.mass, energy)
    return 2 * pi / wavelength * _proton.mass / (_proton.mass + _neutron.mass)


# The scattering lengths of a neutron and a proton with spins alike (triplet)
# and opposite (singlet), the triplet's effective range, and the cross section
# near zero energy.
_triplet = measured("5.405(6) fm", "babenko-petrov-0704-1024")
_singlet = measured("-23.728(13) fm", "babenko-petrov-0704-1024")
_triplet_range = measured("1.738(7) fm", "babenko-petrov-0704-1024")
_np_area = measured("20.436(23)", "babenko-petrov-0704-1024") * _barn


@theorem
def a_hard_ball_turns_an_s_wave_back_by_ka():
    """delta = -ka, so a ball twice the size turns the wave twice as far."""
    # k a = 1/4 and 1/2.
    small = hard_ball_tan_shift(0, _one_per_nm, _nm / 4)
    big = hard_ball_tan_shift(0, _one_per_nm, _nm / 2)
    return agrees(small, -sin(exact("1/4")) / cos(exact("1/4"))) and agrees(
        big, -sin(exact("1/2")) / cos(exact("1/2"))
    )


@theorem
def the_centrifugal_barrier_keeps_high_orbitals_out():
    """At ka = 1/2, tan(delta) of orbital l falls by more than 10 and then 30 times as l goes up.

    The leading term, -(ka)^(2l+1) / ((2l+1)!! (2l-1)!!), is the start of a series in (ka)^2. At
    ka = 1/10 it is 0.60% off for orbital 1 and 0.26% for orbital 2, and the check allows 1%. At
    ka = 1/2 it is 14.6% off for orbital 1 and 6.3% for orbital 2, so it is not used there.
    """
    # The orbital 2 case is too close to the ball for the formula's range, so its steps are used.
    t = [hard_ball_tan_shift(m, _one_per_nm, _nm / 2) for m in range(2)]
    t.append(hard_ball_tan_shift.raw(2, _one_per_nm, _nm / 2))

    # At k a = 1/10 the leading terms are -1/3000 and -1/4500000.
    slow = [hard_ball_tan_shift.raw(m, _one_per_nm, _nm / 10) for m in (1, 2)]
    return (
        abs(t[0]) > abs(t[1]) * 10
        and abs(t[1]) > abs(t[2]) * 30
        and abs(slow[0] + exact("1/3000")) < abs(slow[0]) * exact("0.01")
        and abs(slow[1] + exact("1/4500000")) < abs(slow[1]) * exact("0.01")
    )


@theorem
def a_well_turns_the_wave_forward_and_a_ball_backward():
    """An attractive well pulls the wave in, so delta is above 0. A hard ball pushes it out."""
    shallow = quantity("0.5 nm^-1")
    return (
        square_well_tan_shift(_one_per_nm, shallow, _nm) > 0
        and hard_ball_tan_shift(0, _one_per_nm, _nm) < 0
    )


@theorem
def the_scattering_length_changes_sign_when_the_well_binds():
    """Shallow, a is below 0. Past k0 a = pi/2 the well holds a bound state, and a is above 0."""
    return scattering_length(_one_per_nm, _nm) < 0 * _nm < scattering_length(2 * _one_per_nm, _nm)


@theorem
def the_scattering_length_is_minus_the_slope_of_the_well_shift_at_zero_energy():
    """For a well, -tan(delta) / k at k a = 1/1000 is a (1 - tan(k0 a) / (k0 a)), to 1%."""
    k = quantity("0.001 nm^-1")
    return all(
        abs(-square_well_tan_shift(k, depth, _nm) / k - scattering_length(depth, _nm))
        < abs(scattering_length(depth, _nm)) / 100
        for depth in (_one_per_nm, 2 * _one_per_nm)
    )


@theorem
def the_steps_are_not_trusted_near_a_resonance_a_pole_a_zero_or_a_small_ball():
    """Near a resonance, a pole or zero of tan(delta), or a small ball, steps and formula differ.

    At k0 a = 3 pi / 2 the well has a zero-energy half-bound state. The test is close to it. A
    ball much smaller than the orbital's reach has a wave that is almost zero where the steps start.
    The s-wave of a ball has tan(delta) = -tan(ka), which is infinite at ka = pi/2 and zero at
    ka = pi. There the gap is 3.5e-5 and 1.8e-5, above 1e-5, so the range leaves them out.
    """
    # 4.7124 is close to 3 pi / 2; 1.5708 and 3.1416 are close to pi / 2 and pi.
    k, depth = quantity("0.01 nm^-1"), quantity("4.7124 nm^-1")
    ball = (3, _one_per_nm, _nm / 10)
    pole, zero = (0, _one_per_nm, quantity("1.5708 nm")), (0, _one_per_nm, quantity("3.1416 nm"))
    return (
        not square_well_tan_shift.applies(k, depth, _nm)
        and square_well_tan_shift.gap(k, depth, _nm) > exact("1e-5")
        and not hard_ball_tan_shift.applies(*ball)
        and hard_ball_tan_shift.gap(*ball) > exact("1e-5")
        and not hard_ball_tan_shift.applies(*pole)
        and hard_ball_tan_shift.gap(*pole) > exact("1e-5")
        and not hard_ball_tan_shift.applies(*zero)
        and hard_ball_tan_shift.gap(*zero) > exact("1e-5")
        and square_well_tan_shift.applies(k, 2 * _one_per_nm, _nm)
        and hard_ball_tan_shift.applies(3, _one_per_nm, _nm)
        and hard_ball_tan_shift.applies(0, _one_per_nm, quantity("1.4 nm"))
    )


@theorem
def a_slow_wave_sees_the_area_four_pi_a_squared():
    """A hard ball and a well, both at k a = 1/50, give 4 pi a^2 to 2%.

    A well that has almost no scattering length (k0 a = 4.4961, the length is 0.012 nm) is outside
    the range: its area is 1.07 times 4 pi a^2 at k a = 0.05 from the shape of the force, and 105
    times at a length of 4.5e-5 nm.
    """
    # With a = 1 nm, k a = 1/50. 4.4934 nm^-1 is where tan(k0 a) = k0 a, and the
    # length is zero.
    k = quantity("0.02 nm^-1")
    ball = area_of_partial_waves([hard_ball_tan_shift(0, k, _nm)], k)
    well = area_of_partial_waves([square_well_tan_shift(k, _one_per_nm, _nm)], k)
    length = scattering_length(_one_per_nm, _nm)
    wide, zero = quantity("0.05 nm^-1"), quantity("4.4934 nm^-1")
    faint = scattering_length(zero + quantity("1e-5 nm^-1"), _nm)
    faint_area = area_of_partial_waves([square_well_tan_shift.formula(wide, zero, _nm)], wide)
    return (
        low_energy_area.applies(ball, k, _nm, _nm)
        and low_energy_area(ball, k, _nm, _nm)
        and low_energy_area(well, k, length, _nm)
        and not low_energy_area(well, k, length * 2, _nm)
        and not low_energy_area.applies(faint_area, wide, faint, _nm)
        and faint_area > 4 * pi * faint**2 * 10
    )


@theorem
def faster_waves_are_not_given_four_pi_a_squared():
    """At ka = 2 the s-wave area is far from 4 pi a^2, and the law is refused there."""
    k = 2 * _one_per_nm
    ball = area_of_partial_waves([hard_ball_tan_shift(0, k, _nm)], k)
    return not low_energy_area.applies(ball, k, _nm, _nm) and ball < 4 * pi * _nm**2 / 2


@theorem
def the_optical_theorem_ties_the_area_to_the_forward_wave():
    """Adding |f|^2 over every direction gives (4 pi / k) Im f(0). A factor 2 is refused."""
    # The first four partial waves of a hard ball at k a = 1.
    shifts = [hard_ball_tan_shift(m, _one_per_nm, _nm).value for m in range(4)]
    area = area_by_angle(shifts, _one_per_nm)
    forward = forward_part_in_step(shifts, _one_per_nm)
    return (
        optical_theorem(area, _one_per_nm, forward)
        and not optical_theorem(area, _one_per_nm, forward * 2)
        and optical_theorem(area_of_partial_waves(shifts, _one_per_nm), _one_per_nm, forward)
    )


@theorem
def born_follows_a_shallow_well_and_fails_a_deep_one():
    """A shallow well turns the wave by what Born's first order says, to 11%; a
    deep one does not.

    The deep well is out of the range, and there Born is off by more than the
    whole shift.
    """
    k, shallow, deep = quantity("0.3 nm^-1"), quantity("0.4 nm^-1"), 2 * _one_per_nm
    near, far = square_well_tan_shift(k, shallow, _nm), square_well_tan_shift(k, deep, _nm)
    return (
        born_shift.applies(near, k, shallow, _nm)
        and born_shift(near, k, shallow, _nm)
        and not born_shift.applies(far, k, deep, _nm)
        and abs(far - born_tan_shift(k, deep, _nm)) > abs(far)
    )


def _positron_and_proton():
    """A positron and a proton, which differ, at 10 keV of relative energy."""
    # C, the strength of the pull, is the potential energy at 1 nm times 1 nm.
    positron, charge = _particles.positron, _proton.charge * _constants.elementary_charge
    coupling = _electrostatics.potential_energy(charge, charge, _nm) * _nm
    reduced = positron.mass * _proton.mass / (positron.mass + _proton.mass)
    return charge, coupling, quantity("10 keV"), reduced


@theorem
def a_screened_charge_scatters_as_rutherford_well_inside_its_screen():
    """A positron and a proton at 10 keV, with a screen 100 wavelengths wide: 1 / sin^4 to 1%.

    The ratio of the areas at 60 and 120 degrees is 9 to 1. The two particles differ. Two protons
    would not do: for identical ones the area is Mott's, which is not this one.
    """
    _, coupling, energy, reduced = _positron_and_proton()

    # Screens are measured in units of 1 / k, the wavelength over 2 pi.
    k = sqrt(2 * reduced * energy) / _hbar

    def case(angle, screen):
        """The arguments of `rutherford` at this angle and width of screen,
        for two that differ."""
        area = screened_charge_area(coupling, energy, reduced, angle, screen)
        return area, coupling, energy, reduced, angle, screen, False

    sixty, hundred_twenty, close = (
        case(pi / 3, 100 / k),
        case(2 * pi / 3, 100 / k),
        case(pi / 3, 1 / k),
    )
    identical = (*sixty[:-1], True)
    return (
        rutherford(*sixty)
        and rutherford(*hundred_twenty)
        and abs(sixty[0] / hundred_twenty[0] - 9) < exact("0.01")
        and not rutherford.applies(*close)
        and abs(close[0] / rutherford_area(coupling, energy, pi / 3) - 1) > exact("1/10")
        and not rutherford.applies(*identical)
    )


@theorem
def rutherford_head_on_is_a_sixteenth_of_the_closest_approach_squared():
    """At 180 degrees the area is (d / 4)^2, where d = C / E is how near the charges come."""
    charge, coupling, energy, _ = _positron_and_proton()
    closest = _electrostatics.closest_approach(charge, charge, energy)
    return agrees(rutherford_area(coupling, energy, pi), (closest / 4) ** 2)


@theorem
def neutron_proton_scattering_at_rest_gives_20_4_barns():
    """pi (3 a_t^2 + a_s^2) agrees with the cross section measured near zero energy.

    The singlet length was fitted partly to that cross section, so the two are not independent.
    """
    area = spin_averaged_area(_triplet, _singlet)
    equal_weights = pi * 2 * (_triplet**2 + _singlet**2)
    return (
        agrees(area, _np_area)
        and not agrees(equal_weights, _np_area)
        and agrees(area / _barn, exact("20.4"), within=_tenth)
    )


@theorem
def thermal_neutrons_see_the_low_energy_area_but_fast_ones_do_not():
    """At 0.0253 eV, k a_s is 6e-4. At 10 MeV it is about 8, and 4 pi a^2 would be far too small."""
    # 0.0253 eV is the energy of a neutron at room temperature, a thermal
    # neutron.
    thermal = slow_neutron_wavenumber(quantity("0.0253 eV"))
    fast = slow_neutron_wavenumber(quantity("10 MeV"))
    area = spin_averaged_area(_triplet, _singlet)
    return low_energy_area.applies(area, thermal, _singlet, _triplet_range) and not (
        low_energy_area.applies(area, fast, _singlet, _triplet_range)
    )


@theorem
def the_triplet_length_and_range_give_the_deuteron_binding_energy():
    """kappa from a_t and r_t gives 2.22 MeV, and m_p + m_n - m_d lies inside its bounds.

    The 3-sigma bounds on a_t and r_t make the implied energy uncertain by 11%, about 0.25 MeV,
    while the mass defect (CODATA 2022) is known to a millionth. So this shows that the two are
    consistent to 11%, and no more. The effective-range form is itself an approximation, so a
    finer check would say little. The triplet range was fitted with the deuteron in mind, so this
    checks the form.
    Using the proton mass in place of the reduced mass doubles the energy, which is refused.
    """
    # The masses of the proton, neutron, and deuteron, as energies, from CODATA
    # 2022.
    proton = _particles.proton_rest_energy
    neutron = _particles.neutron_rest_energy
    deuteron = _particles.deuteron_rest_energy
    binding = proton + neutron - deuteron
    reduced = _proton.mass * _neutron.mass / (_proton.mass + _neutron.mass)
    implied = deuteron_binding(_triplet, _triplet_range, reduced)
    same_mass = deuteron_binding(_triplet, _triplet_range, _proton.mass)
    return agrees(implied, binding, within=quantity("0.3 MeV")) and not agrees(same_mass, binding)


@theorem
def the_shifted_wave_of_a_well_solves_the_schrodinger_equation():
    """In and out of the well the wave solves `schrodinger`'s equation, and it joins at the edge.

    In units where hbar and the mass are 1, k = 3 and k0 = 4 give K = 5 inside: the energy is
    9/2 and the well is 8 deep. Outside, sin(k r + delta) is a share of sin(k r) + tan(delta)
    cos(k r). With twice the shift, the slopes no longer meet.
    """
    edge = exact("1/5")
    shift = square_well_tan_shift(exact(3), exact(4), edge)

    def inside(r):
        """The wave inside the well, sin(K r) with K = 5."""
        return _calculus.sine(5 * r)

    def outside(r, tangent=shift):
        """The wave outside, sin(3 r) + tan(delta) cos(3 r), a share of sin(3
        r + delta)."""
        return _calculus.sine(3 * r) + tangent * _calculus.cosine(3 * r)

    def steepness(wave):
        """The slope of a wave over its value, at the edge. Where two waves
        join, these agree."""
        (r,) = _calculus.variables(edge)
        return _calculus.derivative(wave(r), 0).value / wave(r).value

    energy = exact("9/2")
    return (
        _schrodinger.stationary(inside, lambda r: exact(-8), energy, [(exact("1/7"),)])
        and _schrodinger.stationary(outside, lambda r: 0, energy, [(exact("2/7"),), (exact(1),)])
        and not _schrodinger.stationary(outside, lambda r: exact(-8), energy, [(exact(1),)])
        and agrees(steepness(inside), steepness(outside))
        and not agrees(steepness(inside), steepness(lambda r: outside(r, 2 * shift)))
    )


@theorem
def a_size_that_is_not_above_zero_is_outside_every_range():
    """A wavenumber, radius or energy of zero or below, an orbital past 6, and a faint well are all
    outside the ranges, which do not raise."""
    k = _one_per_nm

    # Values that are fine, so that only the one that is not fine leaves each
    # range.
    angle, mass, energy, coupling = (
        pi / 3,
        _proton.mass / 2,
        quantity("2.5 MeV"),
        _nm * quantity("1 J"),
    )
    return (
        hard_ball_tan_shift.applies(6, k, 2 * _nm)
        and not hard_ball_tan_shift.applies(7, k, 3 * _nm)
        and not hard_ball_tan_shift.applies(-1, k, _nm)
        and not hard_ball_tan_shift.applies(0, k, -_nm)
        and not hard_ball_tan_shift.applies(0, 0 * k, _nm)
        and not square_well_tan_shift.applies(-k, k, _nm)
        and not square_well_tan_shift.applies(k, 0 * k, _nm)
        and not square_well_tan_shift.applies(quantity("1e-3 nm^-1"), quantity("1e-2 nm^-1"), _nm)
        and square_well_tan_shift.applies(quantity("1e-2 nm^-1"), quantity("1e-1 nm^-1"), _nm)
        and not low_energy_area.applies(0 * _nm**2, -k / 100, _nm, _nm)
        and not born_shift.applies(0, k, -k / 4, _nm)
        and not rutherford.applies(0, coupling, energy, mass, angle, _nm, False)
        and not rutherford.applies(0, coupling, -energy, mass, angle, _nm, False)
        and not rutherford.applies(0, coupling, energy, mass, 0 * angle, _nm, False)
    )


def _two_protons():
    """Two protons at 2.3 MeV of relative energy: C / (hbar v) is 0.073, and v is a tenth of c."""
    charge = _proton.charge * _constants.elementary_charge
    coupling = _electrostatics.potential_energy(charge, charge, _nm) * _nm
    return coupling, quantity("2.3 MeV"), _proton.mass / 2


@theorem
def two_identical_protons_scatter_as_mott_says_and_not_as_rutherford():
    """Two protons at 2.3 MeV: 22% under Rutherford at 60 degrees, and 7.0 times it at 120.

    At 90 degrees the swap term takes away exactly what the partner adds, so for spin 1/2 the area
    is Rutherford's, and for spin 0 it is 4 times that. The waves of `coulomb_amplitude` and the
    formula of `mott_area_in_closed_form` give the same number each time.
    """
    coupling, energy, mass = _two_protons()
    half = exact("1/2")

    def ratio(angle, spin):
        """Mott's area over Rutherford's, from the waves, and from the formula, with their sizes."""
        raw = mott_area(coupling, energy, mass, angle, spin)
        formula = mott_area_in_closed_form(coupling, energy, mass, angle, spin)
        return raw / rutherford_area(coupling, energy, angle), agrees(raw, formula)

    sixty, agreed_at_sixty = ratio(pi / 3, half)
    ninety, agreed_at_ninety = ratio(pi / 2, half)
    wide, agreed_at_wide = ratio(2 * pi / 3, half)
    bosons, agreed_for_bosons = ratio(pi / 2, 0)
    return (
        abs(sixty - exact("0.7789")) < exact("0.0005")
        and abs(ninety - 1) < exact("1e-6")
        and abs(wide - exact("7.010")) < exact("0.005")
        and abs(bosons - 4) < exact("1e-6")
        and agreed_at_sixty
        and agreed_at_ninety
        and agreed_at_wide
        and agreed_for_bosons
    )


@theorem
def two_fermions_in_one_spin_state_do_not_scatter_to_a_right_angle():
    """At 90 degrees the wave out and the wave of the partner are the same, and a sign cancels them.

    For states of spin that change sign under a swap, the area there is exactly 0. It holds at
    any strength, here C / (hbar v) of 1.1 for two protons at 10 keV, which no Born step reaches.
    The states that do not change sign get 4 times Rutherford's area.
    """
    coupling, _, mass = _two_protons()
    energy = quantity("10 keV")
    odd = pair_area(coupling, energy, mass, pi / 2, False)
    even = pair_area(coupling, energy, mass, pi / 2, True)
    return (
        _sommerfeld(coupling, energy, mass) > 1
        and agrees(odd, 0 * odd)
        and abs(even / rutherford_area(coupling, energy, pi / 2) - 4) < exact("1e-6")
    )


@theorem
def born_with_a_swap_follows_mott_where_born_holds_and_not_where_it_does_not():
    """Two protons at 2.3 MeV, behind a screen 100 wavelengths wide, for spin 1/2 and spin 0.

    The area from Born's wave with the swap is within 2% of Mott's at 30, 60, 90 and 150 degrees.
    It is refused when C / (hbar v) is 1.1, when the screen is only a wavelength wide, for a
    spin of 1/3, and for a speed over a fifth of light. At 10 keV, where Born fails, its area is 22%
    under Mott's at 60 degrees for spin 1/2, and 33% over for spin 0, since the swap term has no
    phase.
    """
    coupling, energy, mass = _two_protons()
    k = sqrt(2 * mass * energy) / _hbar
    wide, half = 100 / k, exact("1/2")

    def case(angle, spin, screen=wide, strength=coupling, at=energy):
        """The arguments of `mott`, with the area of Born's wave with the swap."""
        # A spin that does not exist has no area to give, and only the range is asked about it.
        area = screened_pair_area(
            strength, at, mass, angle, screen, spin if _identical.is_spin(spin) else 0
        )
        return area, strength, at, mass, angle, screen, spin

    ours = [
        case(angle, spin) for angle in (pi / 6, pi / 3, pi / 2, 5 * pi / 6) for spin in (half, 0)
    ]
    slow = quantity("10 keV")
    # The screen is 100 wavelengths of the slow wave here too.
    slow_screen = 100 * _hbar / sqrt(2 * mass * slow)
    low_fermions = case(pi / 3, half, screen=slow_screen, at=slow)
    low_bosons = case(pi / 3, 0, screen=slow_screen, at=slow)
    return (
        all(mott(*each) for each in ours)
        and abs(low_fermions[0] / mott_area(*low_fermions[1:5], half) - exact("0.775"))
        < exact("0.005")
        and abs(low_bosons[0] / mott_area(*low_bosons[1:5], 0) - exact("1.331")) < exact("0.005")
        and not mott.applies(*case(pi / 3, half, at=slow))
        and not mott.applies(*case(pi / 3, half, screen=1 / k))
        and not mott.applies(*case(pi / 3, exact("1/3")))
        and not mott.applies(*case(pi / 3, half, at=quantity("100 MeV")))
        and not mott.applies(*case(pi, half))
    )


@theorem
def identical_particles_are_asked_for_a_spin_and_a_direction_that_exist():
    """A spin of -1/2 or 1/3, an angle of 0, or a strength of 0 or less is refused."""
    coupling, energy, mass = _two_protons()
    half = exact("1/2")
    refused = []
    for call in (
        lambda: mott_area(coupling, energy, mass, pi / 3, exact("1/3")),
        lambda: mott_area(coupling, energy, mass, pi / 3, -half),
        lambda: mott_area(coupling, energy, mass, 0 * pi, half),
        lambda: mott_area(coupling, -energy, mass, pi / 3, half),
        lambda: pair_area(coupling, energy, mass, pi / 3, 1),
    ):
        try:
            call()
        except ChemError:
            refused.append(True)
    return len(refused) == 5


@theorem
def a_pure_pole_gives_half_the_unitarity_area_at_one_half_width():
    """The amplitude at x = 1 is (-1 + i)/2, and its squared size is 1/2."""
    half = exact("1/2")
    return (
        elastic_pole_real(1, -half, half)
        and elastic_pole_imaginary(1, -half, half)
        and breit_wigner(1, 4, -half, half)
        and not breit_wigner.applies(3, 4, -half, half)
        and not breit_wigner.applies(1, 3, -half, half)
        and breit_wigner_fraction(11, 10, 2, 4) == half
    )


@theorem
def levinson_counts_the_turns_lost_by_taking_the_tangent():
    """A well can hold zero, one or two bound states; each threshold adds half a unit of pi."""
    k = exact("1e-5")
    cases = (("1/4", "0"), ("1/2", "1/2"), ("3/4", "1"), ("3/2", "3/2"), ("7/4", "2"))
    return not levinson_square_well.applies(0) and all(
        levinson_square_well(depth)
        and square_well_threshold_phase(depth) == expected
        and abs(square_well_phase(k, depth) / pi - expected) < exact("1e-3")
        for depth, expected in ((exact(d), exact(e)) for d, e in cases)
    )


@theorem
def the_natural_rubidium_pole_underpredicts_the_trapped_atoms_wing():
    """An independent lifetime predicts 4.29% extinction where a raw data point gives 5.65%.

    Volz and Schmoranzer measured the 5P3/2 lifetime from decay in a fast beam
    (Phys. Scr. T65, 48, https://doi.org/10.1088/0031-8949/1996/T65/007). The width in frequency
    is 1/(2 pi τ), about 6.07 MHz. Tey et al. measured the transmission of a weak circularly
    polarized probe through one trapped 87Rb atom (https://doi.org/10.1038/nphys1096, Fig. 4,
    https://arxiv.org/abs/0802.3005). The extinction in this geometry is proportional to the
    single cycling transition's cross section in the weak-probe model.

    Read the lowest blue marker at 35.4 MHz to set the center and 10.0% extinction scale, then
    compare with a separate blue marker at 38.9 MHz. Values are read from markers and error bars.
    The natural-width prediction misses by about 1.36 percentage points at that marker; the
    probe linewidth and trapping field can broaden the line. The peak sets the normalization,
    and the wing tests the shape. Neither value comes from the paper's Lorentzian fit.
    The plotted bars mark one standard deviation. The propagated Totum measurement bounds,
    which use three standard deviations as input, overlap.
    """
    decay = measured("26.24(4) ns", "volz-schmoranzer-1996")
    trace = "tey-2008"
    center = measured("35.4(1) MHz", trace)
    at = measured("38.9(1) MHz", trace)
    peak_extinction = 1 - measured("0.9000(15)", trace)
    wing_extinction = 1 - measured("0.9435(15)", trace)
    width = 1 / (2 * pi * decay)
    # The other plotted line is about 19 MHz away and is probed in the opposite polarization.
    # In the single cycling channel model, the other hyperfine branches do not couple.
    separation = quantity("15 MHz")
    predicted = peak_extinction * breit_wigner_fraction(at, center, width, separation)
    miss = wing_extinction - predicted
    return exact("0.013") < middle(miss) < exact("0.014") and abs(miss.value) <= miss.error


@theorem
def the_optical_theorem_needs_a_wave_number_above_zero():
    """A wave number of zero is refused, and not found to break the theorem."""
    shifts = [hard_ball_tan_shift(m, _one_per_nm, _nm).value for m in range(4)]
    area = area_by_angle(shifts, _one_per_nm)
    forward = forward_part_in_step(shifts, _one_per_nm)
    return optical_theorem.applies(area, _one_per_nm, forward) and not (
        optical_theorem.applies(area, 0 * _one_per_nm, forward)
    )
