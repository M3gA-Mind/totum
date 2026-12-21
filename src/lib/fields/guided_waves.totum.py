"""Waves carried by a line, trapped by conducting walls, or gathered into a beam.

The uniform line uses the telegrapher's equations with distributed inductance L,
capacitance C, resistance R, and conductance G. The guide and cavity are empty and
have perfectly conducting walls. The Gaussian beam solves the scalar paraxial equation.
"""

from totum.numbers.units import as_quantity as _as_quantity

use("sources")
_light_speed = use("constants").speed_of_light
_maxwell = use("maxwell")
_circuits = use("circuits")

_LINE_SOURCE = "Michael Steer, Microwave and RF Design II, §2.2.2, Transmission Line Theory"
_dv_dx, _dv_dt = unknown("V_x", "V/m"), unknown("V_t", "V/s")
_di_dx, _di_dt = unknown("I_x", "A/m"), unknown("I_t", "A/s")
_voltage, _current = unknown("V", "V"), unknown("I", "A")
_l, _c = unknown("L_per_length", "H/m"), unknown("C_per_length", "F/m")
_r, _g = unknown("R_per_length", "ohm/m"), unknown("G_per_length", "S/m")


def _voltage_coefficients(space_slope, time_slope, current, inductance, resistance):
    """Inductance per length is positive and resistance per length is nonnegative."""
    return inductance > 0, resistance >= 0


def _current_coefficients(space_slope, time_slope, voltage, capacitance, conductance):
    """Capacitance per length is positive and conductance per length is nonnegative."""
    return capacitance > 0, conductance >= 0


@law(
    when=_voltage_coefficients,
    over=(_dv_dx, _di_dt, _current, _l, _r),
    source=_LINE_SOURCE,
    agreement=True,
)
def telegrapher_voltage(space_slope, time_slope, current, inductance, resistance):
    """On a uniform line with L > 0 and R >= 0 per length, the voltage's slope
    along the line is minus L times the current's time slope, less R times the current.
    """
    return space_slope, -inductance * time_slope - resistance * current


@law(
    when=_current_coefficients,
    over=(_di_dx, _dv_dt, _voltage, _c, _g),
    source=_LINE_SOURCE,
    agreement=True,
)
def telegrapher_current(space_slope, time_slope, voltage, capacitance, conductance):
    """On a uniform line with C > 0 and G >= 0 per length, the current's slope
    along the line is minus C times the voltage's time slope, less G times the voltage.
    """
    return space_slope, -capacitance * time_slope - conductance * voltage


_speed, _impedance = unknown("v", "m/s"), unknown("Z", "ohm")
_unit_slope = quantity("1 A/m")

# For a right-moving profile V = Z I and I = F(x - v t), the chain rule
# gives I_t = -v I_x, V_x = Z I_x and V_t = Z I_t. The lossless equations
# are homogeneous in the slopes, so normalize any nonzero I_x to -1 A/m.
_traveling_wave = [
    (
        telegrapher_voltage,
        (-_impedance * _unit_slope, _speed * _unit_slope, quantity("0 A"), _l, quantity("0 ohm/m")),
    ),
    (
        telegrapher_current,
        (-_unit_slope, _impedance * _speed * _unit_slope, quantity("0 V"), _c, quantity("0 S/m")),
    ),
]
_line_case = [
    _speed == quantity("0.5 m/s"),
    _impedance == quantity("2 ohm"),
    _l == quantity("4 H/m"),
    _c == quantity("1 F/m"),
]


def _positive_line(result, inductance, capacitance):
    """The proposed result and both distributed storage coefficients are positive."""
    return result > 0, inductance > 0, capacitance > 0


def _positive_impedance(speed, inductance, capacitance, impedance):
    """The right-moving voltage-to-current ratio is positive."""
    return impedance > 0


def _positive_speed(impedance, inductance, capacitance, speed):
    """The wave moves in the positive direction."""
    return speed > 0


@law(
    when=_positive_line,
    over=(_speed, _l, _c),
    context=(_impedance,),
    assuming=_positive_impedance,
    from_=_traveling_wave,
    example=_line_case,
    agreement=True,
)
def propagation_speed(speed, inductance, capacitance):
    """A right-moving wave on a uniform lossless line travels at 1/sqrt(L C).
    The proposed speed and L and C per length must be positive.
    """
    return inductance * capacitance * speed**2, 1


@law(
    when=_positive_line,
    over=(_impedance, _l, _c),
    context=(_speed,),
    assuming=_positive_speed,
    from_=_traveling_wave,
    example=_line_case,
    agreement=True,
)
def characteristic_impedance(impedance, inductance, capacitance):
    """The voltage-to-current ratio is sqrt(L/C) for a right-moving wave on a uniform
    lossless line. The proposed impedance and L and C per length must be positive.
    """
    return capacitance * impedance**2, inductance


_reflection, _load = unknown("reflection"), unknown("Z_load", "ohm")
_one_amp = quantity("1 A")


def _real_load(reflected, impedance, load):
    """The line impedance is positive and the load is a finite nonnegative resistance."""
    return impedance > 0, load >= 0


@law(
    when=_real_load,
    over=(_reflection, _impedance, _load),
    from_=[
        (
            _circuits.ohm,
            (
                _impedance * _one_amp * (1 + _reflection),
                _one_amp * (1 - _reflection),
                _load,
                quantity("0 ohm/A"),
            ),
        )
    ],
    example=[_reflection == 1 / 3, _impedance == quantity("2 ohm"), _load == quantity("4 ohm")],
    agreement=True,
)
def reflection_coefficient(reflected, impedance, load):
    """The voltage reflected by a finite nonnegative resistive load is (R - Z)/(R + Z)
    times the incident voltage on a uniform lossless line of positive impedance Z.

    Forward and backward waves have opposite current signs. Normalize the incident current to
    one amp, then apply Ohm's law for a constant load resistance to the sum of the voltages and
    the difference of the currents.
    """
    return (load + impedance) * reflected, load - impedance


def _has_dimension(example, *values):
    """Whether every value has the same physical dimension as the example quantity."""
    return all(
        value is not None and value.dimension == example.dimension
        for value in map(_as_quantity, values)
    )


def _finite_ratio(ratio, reflected):
    """The proposed ratio is at least one and the real reflection has magnitude below one."""
    return _has_dimension(pi, ratio, reflected) and ratio >= 1 and abs(reflected) < 1


@law(
    when=_finite_ratio,
    source=(
        "Wikipedia, Standing wave ratio, section on voltage standing wave ratio, "
        "https://en.wikipedia.org/wiki/Standing_wave_ratio"
    ),
)
def standing_wave_ratio(ratio, reflected):
    """On a uniform lossless line the finite voltage standing-wave ratio is
    (1 + |reflection|)/(1 - |reflection|), for real |reflection| < 1 and ratio >= 1.

    The maximum envelope adds the magnitudes of the two waves and the minimum subtracts
    them. A theorem checks the envelope bounds for every relative phase. The named derivation
    remains open because the polynomial law declarations of #349 cannot use trigonometric
    expressions or the derivative certificates introduced in #292. This needs
    functional premises in the science prover (#321).
    """
    return agrees(ratio * (1 - abs(reflected)), 1 + abs(reflected))


_input_impedance = unknown("Z_input", "ohm")
_length, _frequency = unknown("line_length", "m"), unknown("frequency", "Hz")


def _a_quarter_wavelength(input_impedance, impedance, load, length, frequency, speed):
    """Impedances, length, frequency, and speed are positive and 4 length frequency equals speed."""
    return (
        input_impedance > 0,
        impedance > 0,
        load > 0,
        length > 0,
        frequency > 0,
        speed > 0,
        4 * length * frequency == speed,
    )


@law(
    when=_a_quarter_wavelength,
    over=(_input_impedance, _impedance, _load, _length, _frequency, _speed),
    context=(_reflection,),
    from_=[
        (reflection_coefficient, (_reflection, _impedance, _load)),
        (reflection_coefficient, (-_reflection, _impedance, _input_impedance)),
    ],
    example=[
        _input_impedance == quantity("1 ohm"),
        _impedance == quantity("2 ohm"),
        _load == quantity("4 ohm"),
        _length == quantity("1 m"),
        _frequency == quantity("1 Hz"),
        _speed == quantity("4 m/s"),
        _reflection == 1 / 3,
    ],
    agreement=True,
)
def quarter_wave_transformer(input_impedance, impedance, load, length, frequency, speed):
    """A lossless quarter-wave line transforms a positive real load R to Z²/R.
    All impedances are positive and positive length is exactly speed over four frequencies.

    The round trip adds a half turn, so the input reflection is the negative of the load
    reflection. The impedance calculation is certified from the two reflection laws.
    Separate checks establish the harmonic line residuals and the exact half-turn sign.
    Linking the phase step to that declaration needs functional premises in the
    science prover (#321).
    """
    return input_impedance * load, impedance**2


def _at_plane_wall(fields, normal_axis):
    """The fields are at a plane wall with normal along x (0), y (1), or z (2)."""
    return (
        isinstance(fields, _maxwell.Fields) and type(normal_axis) is int and 0 <= normal_axis <= 2
    )


@law(
    when=_at_plane_wall,
    source="MIT 6.013, Electromagnetics and Applications, §2.6, Boundary conditions",
)
def conducting_wall(fields, normal_axis):
    """At a stationary perfect conducting wall, tangential E and normal B vanish
    for fields with no trapped flux inside the conductor.

    Use it at each face of the guide or cavity, with the normal index 0, 1, or 2,
    together with the vacuum equations in `maxwell` in the empty interior.
    """
    return agrees(fields.magnetic[normal_axis], 0) and all(
        agrees(component, 0)
        for axis, component in enumerate(fields.electric)
        if axis != normal_axis
    )


def _nonnegative_indices(indices):
    """The mode indices are integers at least zero."""
    return all(type(index) is int and index >= 0 for index in indices)


def _guide_mode(frequency, width, height, m, n, mode):
    """Positive frequency and sides; TE needs a nonzero index and TM needs both nonzero."""
    return (
        _has_dimension(quantity("1 Hz"), frequency)
        and _has_dimension(quantity("1 m"), width, height)
        and frequency > 0 * frequency
        and width > 0 * width
        and height > 0 * height
        and _nonnegative_indices((m, n))
        and ((mode == "TE" and m + n > 0) or (mode == "TM" and m > 0 and n > 0))
    )


def _mode_frequency_squared(sides, indices):
    """The squared frequency of a rectangular conducting region at the given mode indices."""
    return (
        _light_speed**2
        / 4
        * sum((index / side) ** 2 for side, index in zip(sides, indices, strict=True))
    )


@law(when=_guide_mode, source="MIT 6.013, Electromagnetics and Applications, §9.3.2")
def rectangular_cutoff(frequency, width, height, m, n, mode):
    """An empty rectangular conducting guide has cutoff c/2 times sqrt((m/a)^2 + (n/b)^2).

    Frequency and sides a, b are positive. The two mode indices are nonnegative
    integers. TE needs at least one nonzero index and TM needs both nonzero.
    Waves of that mode propagate only above cutoff (MIT 6.013, §9.3.2).
    The derivation remains open for the discrete Dirichlet (TM) or Neumann (TE) transverse
    spectrum. The pointwise derivative certificates from #292 need boundary-value proof rules
    for this step (science prover #321).
    """
    return agrees(frequency**2, _mode_frequency_squared((width, height), (m, n)))


def _box_mode(frequency, width, height, depth, m, n, p):
    """All sides and frequency are positive, with at least two positive integer mode indices."""
    return (
        _has_dimension(quantity("1 Hz"), frequency)
        and _has_dimension(quantity("1 m"), width, height, depth)
        and all(value > 0 * value for value in (frequency, width, height, depth))
        and _nonnegative_indices((m, n, p))
        and sum(1 for index in (m, n, p) if index > 0) >= 2
    )


@law(when=_box_mode, source="MIT 6.013, Electromagnetics and Applications, §9.4.1")
def cavity_mode(frequency, width, height, depth, m, n, p):
    """An empty perfectly conducting box resonates at c/2 times
    sqrt((m/a)^2 + (n/b)^2 + (p/d)^2).

    The three side lengths and frequency are positive. At least two of the
    nonnegative integer indices must be positive for a nonzero field (MIT 6.013, §9.4.1).
    The derivation remains open for the discrete spectrum imposed by all six faces.
    The pointwise derivative certificates from #292 need boundary-value proof rules
    for this step (science prover #321).
    """
    return agrees(frequency**2, _mode_frequency_squared((width, height, depth), (m, n, p)))


def _gaussian_envelope_parts(radius_squared, along):
    """The real and imaginary parts of exp(-radius_squared/q) / q for q = 1 + i along."""
    denominator = 1 + along**2
    decay = exp(-radius_squared / denominator) / denominator
    phase_angle = radius_squared * along / denominator
    cosine, sine = cos(phase_angle), sin(phase_angle)
    return decay * (cosine + along * sine), decay * (sine - along * cosine)


def _positive_beam(width, rayleigh, gouy, envelope, waist, wavelength, z, x, y):
    """Lengths have length units; waist, wavelength, width, and Rayleigh range are positive.
    The Gouy phase is dimensionless and the envelope is a dimensionless amplitude.
    """
    return (
        _has_dimension(quantity("1 m"), waist, wavelength, width, rayleigh, z, x, y)
        and isinstance(envelope, Amplitude)
        and _has_dimension(pi, gouy, envelope.re, envelope.im)
        and all(value > 0 * value for value in (waist, wavelength, width, rayleigh))
    )


@law(when=_positive_beam)
def gaussian_beam(width, rayleigh, gouy, envelope, waist, wavelength, z, x, y):
    """A Gaussian with unit on-axis amplitude at its waist solves the scalar paraxial equation.

    Waist and wavelength and the proposed width and Rayleigh range are positive.
    At any real x, y, z, z_R = pi w_0² / wavelength, width = w_0 sqrt(1 + (z/z_R)²),
    and the Gouy phase is atan(z/z_R). The envelope removes the carrier exp(i k z).
    The width is the radius where the amplitude has fallen to 1/e of its axial value
    (University of Colorado Boulder PHYS 4430, Gaussian Beams, §5.2).

    For x, y in waist units and s = z/z_R, set q = 1 + i s and rho² = x² + y².
    The envelope u = exp(-rho²/q)/q has 4i u_s/u = 4/q - 4 rho²/q² and
    (u_xx + u_yy)/u = -4/q + 4 rho²/q². The two cancel exactly.
    A theorem certifies both real residuals using the derivative certificates from #292.
    Linking that proof to the law declaration needs functional premises in the science
    prover (#321), beyond the polynomial declarations introduced in #349.
    """
    expected_range = pi * waist**2 / wavelength
    along = z / expected_range
    expected_width = waist * sqrt(1 + along**2)
    expected_gouy = atan(along)
    expected_real, expected_imaginary = _gaussian_envelope_parts((x**2 + y**2) / waist**2, along)
    return all(
        agrees(value, expected)
        for value, expected in (
            (width, expected_width),
            (rayleigh, expected_range),
            (gouy, expected_gouy),
            (envelope.re, expected_real),
            (envelope.im, expected_imaginary),
        )
    )


def _electrical_length(length, frequency, inductance, capacitance):
    """A line's length measured in radians of a harmonic wave."""
    return 2 * pi * frequency * length * sqrt(inductance * capacitance)


def _short_section(length, frequency, inductance, capacitance):
    """Positive length, frequency, L, and C with electrical length at most 1/10 radian."""
    return (
        _has_dimension(quantity("1 m"), length)
        and _has_dimension(quantity("1 Hz"), frequency)
        and _has_dimension(quantity("1 H/m"), inductance)
        and _has_dimension(quantity("1 F/m"), capacitance)
        and all(value > 0 * value for value in (length, frequency, inductance, capacitance))
        and _electrical_length(length, frequency, inductance, capacitance) <= 1 / 10
    )


_transfer_entries = ((0, 0), (0, 1), (1, 0), (1, 1))
_lc_trial = (quantity("1 mm"), quantity("1 GHz"), quantity("250 nH/m"), quantity("100 pF/m"))
_lc_relative_error = 3 / 500


def _short_section_entry(length, frequency, inductance, capacitance, entry):
    """Positive length, frequency, L, and C with electrical length at most 1/10 radian.
    The entry is a (row, column) pair of integers from 0 to 1.
    """
    return (
        isinstance(entry, tuple)
        and len(entry) == 2
        and all(type(index) is int and 0 <= index <= 1 for index in entry)
        and _short_section(length, frequency, inductance, capacitance)
    )


def _line_coefficient(length, frequency, inductance, capacitance, entry):
    """Evaluate a transfer coefficient of the distributed harmonic telegrapher solution.

    From load to input, the forward and backward waves acquire factors exp(i theta)
    and exp(-i theta). Their sum gives voltage and their difference gives normalized
    current, so the matrix entries are cos(theta) and i sin(theta).
    """
    theta = _electrical_length(length, frequency, inductance, capacitance)
    row, column = entry
    return cos(theta) if row == column else sin(theta)


@reduction(
    of=_line_coefficient,
    when=_short_section_entry,
    tried=[
        (factor * _lc_trial[0], *_lc_trial[1:], entry)
        for factor in (1, 3)
        for entry in _transfer_entries
    ],
    within=_lc_relative_error,
)
def lumped_lc_coefficient(length, frequency, inductance, capacitance, entry):
    """The input-side series inductor and load-side shunt capacitor approximate the line.

    Return the real diagonal or imaginary off-diagonal coefficient of the matrix
    mapping load to input. Current is multiplied by the line impedance, so both
    coordinates have voltage units. The components are L times length and C times length.
    """
    angular_frequency = 2 * pi * frequency
    impedance = sqrt(inductance / capacitance)
    series = angular_frequency * (inductance * length) / impedance
    shunt = angular_frequency * (capacitance * length) * impedance
    row, column = entry
    return ((1 - series * shunt, series), (shunt, 1))[row][column]


@law(when=_short_section)
def short_line_lc(length, frequency, inductance, capacitance):
    """A positive uniform lossless line of electrical length theta <= 1/10 radian
    has a lumped LC limit: series inductance L times length and shunt capacitance C times length.

    The normalized line transfer matrix has cos(theta) on the diagonal and i sin(theta)
    off it. The circuit matrix has diagonal 1 - theta² and 1 and off-diagonal i theta.
    Both diagonal errors are at most theta², and both off-diagonal errors at most theta³/6.
    A theorem certifies these bounds and this law checks the four coefficients against
    the distributed solution to within 0.006 of each line coefficient. Connecting the
    harmonic residuals and Taylor certificates to a named derivation needs functional
    premises in the science prover (#321).
    """
    return all(
        lumped_lc_coefficient.gap(length, frequency, inductance, capacitance, entry)
        <= _lc_relative_error
        for entry in _transfer_entries
    )


@theorem
def the_lumped_lc_matrix_converges_to_the_line_matrix():
    """On 0 <= theta <= 1/10, certify both diagonal and both off-diagonal errors."""
    angle, theta = unknown("angle"), unknown("theta")
    with given(theta >= 0, theta <= 1 / 10):
        sine = taylor_bound(sin(angle), by=angle, at=0, end=theta, order=2, bound=1)
        cosine = taylor_bound(cos(angle), by=angle, at=0, end=theta, order=1, bound=1)
        return (
            show(all(sine))
            and show(cos(theta) <= 1)
            and show(cos(theta) >= 1 - theta**2 / 2, using=[cosine[1]])
        )


@theorem
def lossless_line_harmonics_obey_both_telegrapher_equations():
    """Check both residuals for counterpropagating waves with arbitrary amplitudes and phases.

    Scale distance and time by the wavenumber and angular frequency and current by the
    characteristic impedance. The speed and impedance laws give V_x = -I_t and I_x = -V_t.
    """
    x, t = unknown("x"), unknown("t")
    forward, backward = unknown("A"), unknown("B")
    forward_phase, backward_phase = unknown("phase_forward"), unknown("phase_backward")
    incoming = forward * cos(t - x + forward_phase)
    outgoing = backward * cos(t + x + backward_phase)
    voltage, current = incoming + outgoing, incoming - outgoing
    return show(partial(voltage, x) == -partial(current, t)) and show(
        partial(current, x) == -partial(voltage, t)
    )


@theorem
def the_standing_wave_has_two_extremes():
    """The squared envelope is bounded by the out-of-phase and in-phase values.

    Absorb the sign of the reflection into its phase. These bounds are attained at
    relative phases of a half turn and zero.
    """
    relative_phase, magnitude = unknown("relative_phase"), unknown("reflection_magnitude")
    with given(magnitude >= 0, magnitude < 1):
        squared = (1 + magnitude * cos(relative_phase)) ** 2 + (
            magnitude * sin(relative_phase)
        ) ** 2
        return (
            show(squared >= (1 - magnitude) ** 2)
            and show(squared <= (1 + magnitude) ** 2)
            and turn(0) == 1
            and turn(1 / 2) == -1
        )


@theorem
def the_gaussian_envelope_solves_the_paraxial_equation():
    """Check 4 i u_s + u_xx + u_yy = 0 for all real x, y, s in waist and Rayleigh units."""
    x, y, s = unknown("x"), unknown("y"), unknown("s")
    real, imaginary = _gaussian_envelope_parts(x**2 + y**2, s)

    def transverse(field):
        """The Laplacian in the two directions perpendicular to the beam."""
        return partial(partial(field, x), x) + partial(partial(field, y), y)

    return show(transverse(real) == 4 * partial(imaginary, s)) and show(
        transverse(imaginary) == -4 * partial(real, s)
    )


@theorem
def series_resistance_and_shunt_conductance_both_drop_the_wave():
    """Check both lossy line equations with nonzero slopes and resistive terms."""
    voltage = (quantity("-13 V/m"), quantity("2 A/s"), quantity("1 A"), quantity("4 H/m"))
    current = (quantity("-11 A/m"), quantity("3 V/s"), quantity("2 V"), quantity("1 F/m"))
    resistance, conductance = quantity("5 ohm/m"), quantity("4 S/m")
    return (
        telegrapher_voltage.applies(*voltage, resistance)
        and telegrapher_voltage(*voltage, resistance)
        and not telegrapher_voltage.applies(*voltage, -resistance)
        and telegrapher_current.applies(*current, conductance)
        and telegrapher_current(*current, conductance)
        and not telegrapher_current.applies(*current, -conductance)
    )


@theorem
def a_lossless_line_has_a_speed_and_an_impedance():
    """For 4 H/m and 1 F/m, the speed is 1/2 m/s and the impedance 2 ohms."""
    coefficients = (quantity("4 H/m"), quantity("1 F/m"))
    cases = (
        (propagation_speed, quantity("0.5 m/s")),
        (characteristic_impedance, quantity("2 ohm")),
    )
    return all(
        rule.applies(result, *coefficients)
        and rule(result, *coefficients)
        and not rule.applies(result, coefficients[0], -coefficients[1])
        for rule, result in cases
    )


@theorem
def a_load_reflects_and_a_quarter_wave_changes_its_impedance():
    """A 100-ohm load on a 50-ohm line reflects 1/3 of the voltage; its input is 25 ohms."""
    line, load = quantity("50 ohm"), quantity("100 ohm")
    reflected = 1 / 3
    length, frequency, speed = quantity("0.5 m"), quantity("100 MHz"), quantity("2e8 m/s")
    transformer = (quantity("25 ohm"), line, load, length, frequency, speed)
    return (
        reflection_coefficient.applies(reflected, line, load)
        and reflection_coefficient(reflected, line, load)
        and not reflection_coefficient.applies(reflected, line, -load)
        and standing_wave_ratio.applies(2, reflected)
        and standing_wave_ratio(2, reflected)
        and not standing_wave_ratio.applies(2, 1)
        # The backward phase changes by +1/4 turn and the forward phase by -1/4.
        and turn(1 / 4) / turn(-1 / 4) == -1
        and quarter_wave_transformer.applies(*transformer)
        and quarter_wave_transformer(*transformer)
        and not quarter_wave_transformer.applies(*transformer[:-1], 2 * speed)
    )


@theorem
def a_short_section_acts_like_its_total_inductance_and_capacitance():
    """A millimetre of line with L = 250 nH/m and C = 100 pF/m is short at 1 GHz."""
    section = (quantity("1 mm"), quantity("1 GHz"), quantity("250 nH/m"), quantity("100 pF/m"))
    return (
        short_line_lc.applies(*section)
        and short_line_lc(*section)
        and not short_line_lc.applies(10 * section[0], *section[1:])
        and not lumped_lc_coefficient.applies(10 * section[0], *section[1:], (0, 0))
    )


@theorem
def a_light_wave_can_run_along_a_conducting_face():
    """Electric field along x is normal to the x face and tangential to the z face."""
    field = _maxwell.Fields(_maxwell.light_wave, (0, 0, 0, 0))
    return (
        _maxwell.no_magnetic_poles(field)
        and _maxwell.faraday(field)
        and _maxwell.empty_space(field)
        and conducting_wall.applies(field, 0)
        and conducting_wall(field, 0)
        and not conducting_wall(field, 2)
        and not conducting_wall.applies(field, 3)
    )


@theorem
def a_box_needs_two_nonzero_indices_but_a_te_guide_needs_one():
    """Use metre sides to make the lowest allowed guide and cavity families easy to compare."""
    side = quantity("1 m")
    half_wave = _light_speed / (2 * side)
    guide = (half_wave, side, side, 1, 0)
    cavity = (sqrt(2) * half_wave, side, side, side, 1, 1, 0)
    return (
        rectangular_cutoff.applies(*guide, "TE")
        and rectangular_cutoff(*guide, "TE")
        and not rectangular_cutoff.applies(*guide, "TM")
        and rectangular_cutoff(sqrt(2) * half_wave, side, side, 1, 1, "TM")
        and cavity_mode.applies(*cavity)
        and cavity_mode(*cavity)
        and not cavity_mode.applies(*cavity[:-2], 0, 0)
    )


@theorem
def a_gaussian_spreads_and_its_phase_changes_away_from_the_waist():
    """At three quarters of the Rayleigh range the radius has grown to 5/4 of its waist."""
    waist, wavelength = quantity("1 mm"), quantity("500 nm")
    rayleigh = 2 * pi * quantity("1 m")
    along, across = 3 / 4, waist / 2
    q = amplitude(1, along)
    exponent = -(1 / 4) / q
    envelope = phase(exponent.im) * exp(exponent.re) / q
    beam = (
        5 * waist / 4,
        rayleigh,
        atan(along),
        envelope,
        waist,
        wavelength,
        along * rayleigh,
        across,
        0 * across,
    )
    return (
        gaussian_beam.applies(*beam)
        and gaussian_beam(*beam)
        and not gaussian_beam.applies(*beam[:4], 0 * waist, *beam[5:])
    )


@theorem
def rg58_matches_its_pulse_delay_and_echo():
    """An RG-58 line gives 196.9 Mm/s and 49.61 ohms from independently measured L and C.

    Johnson and Graham, High-Speed Signal Propagation (2003), Fig. 2.7, report a
    10-inch RG-58/U specimen measured shorted for L and open for C. Jensign's
    [RG-58A/U pulse test](https://www.jensign.com/Discovery/cablespeed/index.html)
    uses a different assembly of the same cable family. A 464-inch round trip took
    59.6 ns, about 0.26 ns below the central prediction and consistent with the
    reading bounds. The nominal 50-ohm load is 0.39 ohms
    above the predicted impedance. It leaves no resolved echo at the 100.6 ns cursor.
    The predicted voltage echo is 0.39 percent of the incident pulse, below about
    2 percent readable on the trace (one tenth of a 200 mV division for a 1 V pulse).
    """
    lc_source = "johnson-graham-2003"
    pulse_source = "jensign-coax-pulse"
    # The sources give no instrument uncertainty. Allow half a last reported digit,
    # rounded outwards to what measured() can represent. These are reading bounds.
    specimen = quantity("0.254 m")
    inductance = measured("64.00(17) nH", lc_source) / specimen
    capacitance = measured("26.00(17) pF", lc_source) / specimen
    speed = sqrt(1 / (inductance * capacitance))
    impedance = sqrt(inductance / capacitance)
    path = measured("11.7860(2) m", pulse_source)
    delay = measured("59.60(2) ns", pulse_source)
    load = quantity("50 ohm")
    reflected = (load - impedance) / (load + impedance)
    return (
        propagation_speed(speed, inductance, capacitance)
        and characteristic_impedance(impedance, inductance, capacitance)
        and agrees(path / speed, delay)
        and abs(reflected) < exact("0.02")
    )


@theorem
def wr90_cutoff_predicts_the_measured_dispersion():
    """The vacuum TE10 cutoff is 6.557 GHz. It predicts delays below the measured ones.

    Keysight's [Techniques for Advanced Cable Testing](https://www.keysight.com/content/dam/keysight/en/doc/gate/application-notes/5992-0604.pdf),
    Fig. 13, gives three S11 group-delay readings for a nominal 2.5-foot WR-90 guide.
    At 8.62, 10.30, and 11.98 GHz the measured delays are 7.951, 6.666, and 6.131 ns.
    Using the nominal width and length, the model is low by 120, 74, and 57 ps.
    From the guide dispersion omega² = c² (beta² + (pi/a)²), the group speed is
    c sqrt(1 - (cutoff/frequency)²). S11 measures a round trip. The predictions
    treat the air as vacuum and use only the guide length, without connector delay.
    """
    width, height = quantity("22.86 mm"), quantity("10.16 mm")
    round_trip = 2 * quantity("0.762 m")
    cutoff = sqrt(_mode_frequency_squared((width, height), (1, 0)))
    citation = "keysight-5992-0604"
    # Allow three counts of the last displayed delay digit. This is a reading
    # allowance, since the application note gives no uncertainty for the markers.
    markers = (
        ("8.62 GHz", "7.951(1) ns", "115 ps", "125 ps"),
        ("10.30 GHz", "6.666(1) ns", "70 ps", "79 ps"),
        ("11.98 GHz", "6.131(1) ns", "52 ps", "61 ps"),
    )
    for frequency, reading, lower, upper in markers:
        group_speed = _light_speed * sqrt(1 - (cutoff / quantity(frequency)) ** 2)
        residual = measured(reading, citation) - round_trip / group_speed
        if not quantity(lower) < residual < quantity(upper):
            return False
    return rectangular_cutoff(cutoff, width, height, 1, 0, "TE")


@theorem
def a_box_mode_uses_the_vacuum_equations_and_all_six_walls():
    """The (1, 0, 1) mode has an electric field along y and nodes at the x and z walls.

    In Maxwell's units with c = 1, choose a cube of side pi. The potential's
    separated sine factors fit x and z, and its time frequency is sqrt(2)
    radians per time. Check a nonzero interior field and the boundary equations
    on each face. The general spectrum needs the boundary proof named in cavity_mode.
    """
    calculus = use("calculus")
    angular_frequency = sqrt(2)

    def potential(t, x, y, z):
        """A transverse vector potential with zero scalar potential."""
        transverse = calculus.sine(x) * calculus.sine(z)
        return 0 * t, 0, transverse * calculus.cosine(t * angular_frequency), 0

    time, middle = 1, pi / 2
    interior = _maxwell.Fields(potential, (time, middle, middle, middle))
    return (
        interior.electric[1] > 0
        and _maxwell.empty_space(interior)
        and _maxwell.faraday(interior)
        and _maxwell.no_magnetic_poles(interior)
        and all(
            conducting_wall(
                _maxwell.Fields(
                    potential,
                    (time, *(face if index == axis else middle for index in range(3))),
                ),
                axis,
            )
            for axis in range(3)
            for face in (0, pi)
        )
    )
