"""A two-level atom under a resonant drive, under a distant drive, or between two pulses.

The rotating-wave Hamiltonian is (Ω X + Δ Z)/2 in angular frequency units. Δ is the drive
frequency minus the atomic frequency, and state 0 is the bare ground state. Spontaneous emission
lowers state 1 into state 0 at rate Γ. The optical Bloch model includes this decay alone.
Ramsey interrogation uses two ideal, equal-phase π/2 pulses and a coherent dark time.
"""

from totum.numbers.units import as_quantity, middle

use("sources")

_m = use("matrices")
_mixed = use("mixed_states")
_open = use("open_systems")
_evolution = use("time_evolution")
_lower = _m.Matrix([[0, 1], [0, 0]])
_half = exact("1/2")
_zero = exact(0)


def _physical_arrow(x, y, z, drive, detuning, decay):
    """The Bloch vector has length at most one and the spontaneous decay rate is nonnegative."""
    return x**2 + y**2 + z**2 <= 1 and decay >= 0 * decay


def optical_bloch_rates(x, y, z, drive, detuning, decay):
    """Rates of the Bloch vector, with z = +1 in the ground state."""
    return (
        -detuning * y - decay * x / 2,
        detuning * x - drive * z - decay * y / 2,
        drive * y + decay * (1 - z),
    )


def _projected_lindblad(rho, energy, jumps):
    """Project the trace-zero matrix of rates onto the three Pauli matrices."""
    derivative = _open.rate(rho, energy, jumps)
    return tuple(as_quantity((axis @ derivative).trace.re) for axis in _m.pauli)


@law(
    when=_physical_arrow,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 5.5, optical Bloch equations "
        "(5.125)-(5.127)"
    ),
)
def optical_bloch(x, y, z, drive, detuning, decay):
    """The optical Bloch rates equal the Pauli projections of Lindblad's equation.

    Use one time unit for the angular drive, detuning, and spontaneous decay rates.

    The symbolic law link waits on matrix-valued premises in the science prover.
    See https://github.com/tinyhumansai/totum/issues/321.
    The polynomial identity for the projected coefficients is checked separately.
    """
    rho = _mixed.from_arrow(x, y, z)
    coherent = _projected_lindblad(rho, _evolution.driven(drive, detuning), ())
    # The jump enters twice. Scale the dissipator by Γ instead of taking a root of its units.
    dissipative = _projected_lindblad(rho, _evolution.driven(0, 0), (_lower,))
    return all(
        agrees(rate, turning + decay * damping)
        for rate, turning, damping in zip(
            optical_bloch_rates(x, y, z, drive, detuning, decay), coherent, dissipative, strict=True
        )
    )


def _decaying(drive, detuning, decay):
    """The spontaneous decay rate is positive."""
    return decay > 0 * decay


def _width_squared(drive, decay):
    """Square of the angular full width of the scattering line."""
    return decay**2 + 2 * drive**2


def _denominator(drive, detuning, decay):
    """The denominator common to the three steady Bloch coordinates."""
    return _width_squared(drive, decay) + 4 * detuning**2


def _steady_numerators(drive, detuning, decay, denominator):
    """The three stationary Bloch coordinates multiplied by their common denominator."""
    return 4 * drive * detuning, -2 * drive * decay, denominator - 2 * drive**2


def scattering_rate(drive, detuning, decay):
    """Photons scattered per time at steady state, with positive spontaneous decay."""
    if not _decaying(drive, detuning, decay):
        raise ChemError("steady scattering requires positive spontaneous decay")
    return decay * drive**2 / _denominator(drive, detuning, decay)


@law(
    when=_decaying,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 5.7.1, eqs (5.272) and (5.276): R_sc = "
        "Gamma rho_ee, rho_ee = Omega^2/(Gamma^2 + 4 Delta^2 + 2 Omega^2)"
    ),
)
def steady_scattering(drive, detuning, decay):
    """The steady state emits Γ Ω²/(Γ² + 2 Ω² + 4 Δ²) photons per unit time.

    The three stationary Bloch equations have determinant
    -Γ (Γ² + 2 Ω² + 4 Δ²)/4, so positive decay gives one stationary vector.
    Emission counts Γ times its excited population (1 - z)/2.
    The symbolic law link to Lindblad waits on matrix-valued premises.
    See https://github.com/tinyhumansai/totum/issues/321.
    """
    denominator = _denominator(drive, detuning, decay)
    numerators = _steady_numerators(drive, detuning, decay, denominator)
    x, y, z = (component / denominator for component in numerators)
    rates = optical_bloch_rates(x, y, z, drive, detuning, decay)
    return agrees(scattering_rate(drive, detuning, decay), decay * (1 - z) / 2) and all(
        agrees(rate, 0 * rate) for rate in rates
    )


def _visible_line(drive, decay):
    """The spontaneous decay rate is positive and the drive is nonzero."""
    return decay > 0 * decay and abs(drive) > 0 * drive


def scattering_width(drive, decay):
    """Angular full width at half maximum of the steady scattering line."""
    if not _visible_line(drive, decay):
        raise ChemError("power broadening requires positive decay and nonzero drive")
    return sqrt(_width_squared(drive, decay))


@law(
    when=_visible_line,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 5.7.1, eqs (5.276)-(5.278): line shape 1 + "
        "(2 Delta/Gamma)^2 + 2 Omega^2/Gamma^2, width sqrt(2) Omega when strong"
    ),
)
def power_broadening(drive, decay):
    """The scattering line has angular full width at half maximum √(Γ² + 2 Ω²).

    The denominator increases strictly with |Δ|, so the two half-height points
    determine the full width. The symbolic law link waits on the matrix-valued
    Lindblad premise and a root in the law declaration.
    See https://github.com/tinyhumansai/totum/issues/321.
    """
    width = scattering_width(drive, decay)
    return agrees(
        scattering_rate(drive, width / 2, decay), scattering_rate(drive, 0 * drive, decay) / 2
    )


def _off_resonance(drive, detuning):
    """The detuning is nonzero and the drive magnitude is at most the detuning magnitude."""
    return abs(detuning) > 0 * detuning and abs(drive) <= abs(detuning)


def stark_shift(drive, detuning):
    """Leading shift of the bare ground level in angular frequency units."""
    if not _off_resonance(drive, detuning):
        raise ChemError("the light shift requires nonzero detuning and |drive| <= |detuning|")
    return drive**2 / (4 * detuning)


@law(
    when=_off_resonance,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 5.8.5 (dressed states, eqs 5.458-5.460) and "
        "eq (5.551): ground-state shift hbar Omega^2/(4 Delta)"
    ),
)
def light_shift(drive, detuning):
    """The ground-level light shift is Ω²/(4 Δ), with error at most Ω⁴/(16 |Δ|³).

    Diagonalising the rotating Hamiltonian gives the dressed gap g = √(Δ² + Ω²).
    Rationalising twice gives the error Ω⁴/[4 |Δ| (g + |Δ|)²]. Since g ≥ |Δ|,
    this gives the stated bound. The symbolic law link waits on matrix spectra
    and square-root comparisons in law declarations.
    See https://github.com/tinyhumansai/totum/issues/321.
    """
    magnitude = abs(detuning)
    gap = sqrt(detuning**2 + drive**2)
    # Rationalize the error itself. Subtracting two nearly equal shifts would lose it.
    error = drive**4 / (4 * magnitude * (gap + magnitude) ** 2)
    bound = drive**4 / (16 * magnitude**3)
    return (error - bound).least <= 0


def _nonnegative_time(chance, detuning, time):
    """The dark time is nonnegative."""
    return time >= 0 * time


def ramsey_probability(detuning, time):
    """Excited-state probability for ideal in-phase π/2 pulses, with detuning in cycles per time."""
    if not time >= 0 * time:
        raise ChemError("Ramsey dark time must be nonnegative")
    return (1 + cos(2 * pi * detuning * time)) / 2


@law(
    when=_nonnegative_time,
    source=(
        "N. F. Ramsey, A Molecular Beam Resonance Method with Separated Oscillating "
        "Fields, Phys. Rev. 78, 695 (1950), doi:10.1103/PhysRev.78.695"
    ),
)
def ramsey_fringe(chance, detuning, time):
    """Two ideal in-phase π/2 pulses give excited probability (1 + cos(2 π Δν T))/2.

    The first pulse sends the ground state to (|0⟩ - i |1⟩)/√2. In the dark the
    components acquire opposite phases ±π Δν T. The second pulse adds both paths
    to the excited state with amplitude -i cos(π Δν T). Squaring and doubling
    the angle gives the fringe. Δν is in cycles per unit time.
    The symbolic law link to Schrödinger
    waits on composing propagators and certifying trigonometric identities.
    See https://github.com/tinyhumansai/totum/issues/321.
    """
    return agrees(chance, ramsey_probability(detuning, time))


def _positive_time(width, time):
    """The dark time is positive."""
    return time > 0 * time


def ramsey_width(time):
    """Full width of the central Ramsey fringe at half maximum, in cycles per time."""
    if not time > 0 * time:
        raise ChemError("a Ramsey linewidth requires positive dark time")
    return 1 / (2 * time)


@law(
    when=_positive_time,
    source=(
        "N. F. Ramsey, A Molecular Beam Resonance Method with Separated Oscillating "
        "Fields, Phys. Rev. 78, 695 (1950), doi:10.1103/PhysRev.78.695"
    ),
)
def ramsey_linewidth(width, time):
    """The central Ramsey fringe has ordinary-frequency full width 1/(2 T) at half maximum.

    The first half-height points have phases ±π/2. The symbolic law link waits
    on trigonometric ordering and first crossings in law declarations.
    See https://github.com/tinyhumansai/totum/issues/321.
    """
    return agrees(width, ramsey_width(time))


@theorem
def lindblad_gives_the_driven_bloch_rates():
    """Project the constant and linear parts of the Lindblad generator for each term."""
    x, y, z = (unknown(name) for name in ("x", "y", "z"))
    drive, detuning, decay = (unknown(name) for name in ("drive", "detuning", "decay"))
    # Lindblad is affine on the trace-one plane and linear in each angular rate. A jump
    # sqrt(Γ) L multiplies its dissipator by Γ, as both terms contain L and L†.
    origin = _mixed.from_arrow(0, 0, 0)
    basis = tuple(_mixed.from_arrow(*vector) for vector in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    total = [_zero, _zero, _zero]
    for energy, jumps, scale in (
        (_evolution.driven(1, 0), (), drive),
        (_evolution.driven(0, 1), (), detuning),
        (_evolution.driven(0, 0), (_lower,), decay),
    ):
        centre = _projected_lindblad(origin, energy, jumps)
        projected = [_projected_lindblad(rho, energy, jumps) for rho in basis]
        for k in range(3):
            component = centre[k] + sum(
                coord * (point[k] - centre[k])
                for coord, point in zip((x, y, z), projected, strict=True)
            )
            total[k] = total[k] + scale * component
    return all(
        show(a == b)
        for a, b in zip(total, optical_bloch_rates(x, y, z, drive, detuning, decay), strict=True)
    )


@theorem
def the_stationary_vector_cancels_every_rate():
    """Multiply by the positive line denominator and check the stationary equations exactly."""
    drive, detuning, decay = (unknown(name) for name in ("drive", "detuning", "decay"))
    denominator = _denominator(drive, detuning, decay)
    x, y, z = _steady_numerators(drive, detuning, decay, denominator)
    # The rates are affine in z, so their common denominator multiplies the constant term.
    first, second, third = optical_bloch_rates(x, y, z, drive, detuning, decay)
    return (
        show(first == 0)
        and show(second == 0)
        and show(third + decay * (denominator - 1) == 0)
        and show(decay * (denominator - z) == 2 * decay * drive**2)
    )


@theorem
def the_scattering_denominator_doubles_at_half_width():
    """At a detuning with 4 Δ² equal to the squared width, the line halves."""
    drive, detuning, decay = (unknown(name) for name in ("drive", "detuning", "decay"))
    width = _width_squared(drive, decay)
    with given(4 * detuning**2 == width):
        show(_denominator(drive, detuning, decay) == 2 * width)
    # Moving farther from the centre increases the denominator by this positive product.
    nearer, step = unknown("nearer"), unknown("step", above=0)
    increase = _denominator(drive, nearer + step, decay) - _denominator(drive, nearer, decay)
    with given(nearer >= 0):
        return show(increase == 4 * step * (2 * nearer + step)) and show(increase > 0)


@theorem
def driving_broadens_a_line_that_reaches_half_height():
    """For Ω = Γ = 1 the angular width is √3, and the line peaks at resonance."""
    one = exact(1)
    return (
        optical_bloch(exact("1/4"), exact("-1/3"), exact("1/2"), one, -one, one)
        and not optical_bloch.applies(1, 1, 1, one, 0, one)
        and steady_scattering(one, 0, one)
        and steady_scattering(one, -one, one)
        and not steady_scattering.applies(one, 0, 0)
        and scattering_rate(one, 0, one) == exact("1/3")
        and power_broadening(one, one)
        and not power_broadening.applies(0, one)
        and agrees(scattering_width(one, one), sqrt(3))
    )


@theorem
def the_dressed_ground_shift_changes_sign_with_detuning():
    """At Δ = ±2 and Ω = 1 the leading shift is ±1/8 and the exact magnitude is about 0.118."""
    one, detuning = exact(1), exact(2)
    return (
        light_shift(one, detuning)
        and light_shift(one, -detuning)
        and light_shift(0, detuning)
        and stark_shift(one, detuning) == exact("1/8")
        and stark_shift(one, -detuning) == exact("-1/8")
        and not light_shift.applies(one, 0)
        and not light_shift.applies(detuning, one)
    )


@theorem
def two_pulses_make_a_ramsey_fringe():
    """Follow each constant part of the pulse sequence with the Schrödinger propagator."""
    ground = _m.column(1, 0)
    pulse = _evolution.driven(1, 0)
    split = _evolution.evolved(ground, pulse, pi / 2)
    time = exact(2)
    width = ramsey_width(time)
    for detuning, expected in ((0, 1), (width / 2, _half), (-width / 2, _half), (width, 0)):
        dark = _evolution.evolved(split, _evolution.driven(0, 2 * pi * detuning), time)
        after = _evolution.evolved(dark, pulse, pi / 2)
        if not agrees(_evolution.chances(after)[1], expected, within=exact("1e-20")):
            return False
        if not ramsey_fringe(expected, detuning, time):
            return False
    return (
        ramsey_fringe(1, width, 0)
        and not ramsey_fringe.applies(1, 0, -time)
        and ramsey_linewidth(width, time)
        and not ramsey_linewidth.applies(width, 0)
    )


_NIST_F3 = "hoth-2023-nist-f3"


@theorem
def the_nist_fountain_resolves_about_one_hertz():
    """At 0.38 s the ideal width is 1.31579 Hz, 0.01579 Hz above the reported 1.3 Hz.

    Hoth et al. report the time between the two passages through the microwave cavity and
    the observed fringe FWHM. The time is from the fountain sequence, independent of the width.
    They give rounded numbers, so the bounds below reflect the reporting precision and carry
    no claim about the experiment's statistical uncertainty.
    """
    # Three times the parenthetical number rounds half of the last reported digit up.
    dark_time = measured("0.3800(17) s", _NIST_F3)
    observed = measured("1.300(17) Hz", _NIST_F3)
    nominal_gap = ramsey_width(middle(dark_time)) - middle(observed)
    return agrees(ramsey_width(dark_time), observed) and quantity(
        "0.0157 Hz"
    ) < nominal_gap < quantity("0.0159 Hz")
