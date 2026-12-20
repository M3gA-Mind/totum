"""Light, eddy currents and static charge at plane electromagnetic boundaries.

The normal field jumps complement the tangential boundary laws in polarization.
The optical formulas use coherent monochromatic waves in lossless media. The
conductor models use a uniform half-space or a perfectly conducting grounded plane.
"""

from totum.numbers.units import as_quantity as _as_quantity

use("sources")
_constants = use("constants")
_electrostatics = use("electrostatics")
_polarization = use("polarization")

_MAXWELL = "MIT 6.013 Electromagnetics and Applications, §2.6.2, Boundary conditions"
_d_before, _d_after = unknown("D_before", "C/m^2"), unknown("D_after", "C/m^2")
_surface_charge = unknown("surface_charge", "C/m^2")
_b_before, _b_after = unknown("B_before", "T"), unknown("B_after", "T")


@law(
    always="The jump law holds for all normal displacement fields and free surface charges.",
    over=(_d_before, _d_after, _surface_charge),
    source=_MAXWELL,
    agreement=True,
)
def normal_displacement_jump(before, after, surface_charge):
    """The normal displacement increases by the free surface charge density.

    Take the normal from the first medium into the second."""
    return after - before, surface_charge


@law(
    always="The jump law holds for all normal magnetic flux densities.",
    over=(_b_before, _b_after),
    source=_MAXWELL,
    agreement=True,
)
def normal_magnetic_jump(before, after):
    """Normal magnetic flux is continuous across an interface."""
    return after, before


_reactive = unknown("Im_Y_out_over_Y_in")
_rr, _ri = unknown("Re_r"), unknown("Im_r")
_magnetic = quantity("1 A/m")


def _reactive_admittance(reactive, real_r, imag_r):
    """The outgoing admittance is purely imaginary and nonzero."""
    return reactive**2 > 0


@law(
    when=_reactive_admittance,
    over=(_reactive, _rr, _ri),
    from_=[
        (
            _polarization.tangential_magnetic_jump,
            ((1 - _rr) * _magnetic, -_reactive * _ri * _magnetic, 0 * _magnetic),
        ),
        (
            _polarization.tangential_magnetic_jump,
            (-_ri * _magnetic, _reactive * (1 + _rr) * _magnetic, 0 * _magnetic),
        ),
    ],
    example=[_reactive == 1, _rr == 0, _ri == -1],
    agreement=True,
)
def reactive_reflection_balance(reactive, real_r, imag_r):
    """Reactive Fresnel reflection obeys (1 + b²) |r|² = 1 + b².

    The transmitted field is 1 + r by continuity of tangential electric field.
    Here b is the imaginary outgoing admittance divided by incident admittance.
    """
    scale = 1 + reactive**2
    return scale * (real_r**2 + imag_r**2), scale


def _optical_number(value):
    """Whether a value is a dimensionless number."""
    number = _as_quantity(value)
    return number is not None and number.dimension == quantity("1").dimension


def _above_critical(index_in, index_out, sine_in):
    """The indices are positive, incidence is below grazing, and n_in sin(i) exceeds n_out."""
    return (
        all(_optical_number(x) for x in (index_in, index_out, sine_in))
        and index_in > 0
        and index_out > 0
        and 0 < sine_in < 1
        and index_in * sine_in > index_out
    )


def _normal_decay(index_in, index_out, sine_in):
    """The positive imaginary normal wave number in units of the vacuum wave number."""
    return sqrt((index_in * sine_in) ** 2 - index_out**2)


def evanescent_amplitudes(index_in, index_out, sine_in):
    """Return (r, t) for each of s and p tangential electric polarization.

    Use fields proportional to exp(i(kz - ωt)) with depth z into the second medium.
    The media are lossless and nonmagnetic. Both indices are positive, and incidence
    is above critical and below grazing.
    """
    if not _above_critical(index_in, index_out, sine_in):
        raise ChemError(
            "evanescent reflection needs incidence above the critical angle and below grazing"
        )
    cosine = sqrt(1 - sine_in**2)
    decay = _normal_decay(index_in, index_out, sine_in)
    across_in = index_in * cosine
    within_in = index_in / cosine
    across_out = amplitude(0, decay)
    within_out = amplitude(0, -(index_out**2) / decay)
    across = (across_in - across_out) / (across_in + across_out)
    within = (within_in - within_out) / (within_in + within_out)
    return (across, 1 + across), (within, 1 + within)


def _total_reflection_range(power, index_in, index_out, sine_in):
    """The indices are positive, incidence is below grazing, and n_in sin(i) exceeds n_out."""
    return _optical_number(power) and _above_critical(index_in, index_out, sine_in)


@law(
    when=_total_reflection_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.4.2, Total Internal Reflection,"
        " https://davidtong.org/teaching/electromagnetism/"
    ),
)
def total_internal_reflection(power, index_in, index_out, sine_in):
    """Above critical and below grazing, both reflected power fractions are one.

    The outgoing wave has imaginary normal wave number and no mean normal power.
    The power identity is certified by reactive_reflection_balance.
    Certification that dispersion selects the reactive admittance waits on #321
    for composing the square-root branch with a complex-amplitude law.
    """
    return agrees(power, 1)


def _evanescent_range(depth, wavelength, index_in, index_out, sine_in):
    """The vacuum wavelength is positive and incidence is above critical and below grazing."""
    length = quantity("1 m").dimension
    depth, wavelength = _as_quantity(depth), _as_quantity(wavelength)
    return (
        depth is not None
        and depth.dimension == length
        and wavelength is not None
        and wavelength.dimension == length
        and wavelength > quantity("0 m")
        and _above_critical(index_in, index_out, sine_in)
    )


@law(
    when=_evanescent_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.4.2, Total Internal Reflection,"
        " https://davidtong.org/teaching/electromagnetism/"
    ),
)
def evanescent_depth(depth, wavelength, index_in, index_out, sine_in):
    """The field drops by 1/e in λ₀/(2π sqrt(n_in² sin²(i) - n_out²)) beyond critical.

    This is field-amplitude depth. Certification from Maxwell dispersion and the
    decaying outgoing wave waits on #321 for named square-root and exponential laws.
    """
    return agrees(depth, wavelength / (2 * pi * _normal_decay(index_in, index_out, sine_in)))


def _evanescent_field_range(field, transmitted, depth, wavelength, index_in, index_out, sine_in):
    """Dimensionless field amplitudes, nonnegative depth, and valid evanescent-wave inputs."""
    return (
        all(isinstance(a, Amplitude) and _optical_number(a.re) for a in (field, transmitted))
        and _evanescent_range(depth, wavelength, index_in, index_out, sine_in)
        and depth >= quantity("0 m")
    )


@law(
    when=_evanescent_field_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.4.2, Total Internal Reflection,"
        " https://davidtong.org/teaching/electromagnetism/"
    ),
)
def evanescent_field(field, transmitted, depth, wavelength, index_in, index_out, sine_in):
    """The normalized transmitted field falls as exp(-depth / penetration depth).

    Supply amplitudes at the same position along the interface. The depth is
    measured into the second medium, away from the boundary. Certification
    from the outgoing dispersion branch waits on #321 for the amplitude of a
    complex exponential with imaginary wave number.
    """
    decay = 2 * pi * _normal_decay(index_in, index_out, sine_in) * depth / wavelength
    expected = transmitted * exp(-decay)
    return agrees(field.re, expected.re) and agrees(field.im, expected.im)


def _film_range(power, incident, film, substrate, round_trip_cosine):
    """The three wave admittances are positive and the round-trip cosine is in [-1, 1]."""
    return (
        all(_optical_number(x) for x in (power, incident, film, substrate, round_trip_cosine))
        and min(incident, film, substrate) > 0
        and -1 <= round_trip_cosine <= 1
    )


def _film_power(incident, film, substrate, round_trip_cosine):
    """Evaluate one film's reflected power from its two signed interface amplitudes."""
    (front, _), _ = _polarization.fresnel_amplitudes(incident, film, 1, 1)
    (back, _), _ = _polarization.fresnel_amplitudes(film, substrate, 1, 1)
    interference = 2 * front * back * round_trip_cosine
    return (front**2 + back**2 + interference) / (1 + (front * back) ** 2 + interference)


@law(when=_film_range)
def film_reflection(power, incident, film, substrate, round_trip_cosine):
    """One coherent lossless film reflects |(r₀₁ + r₁₂ e^{iφ})/(1 + r₀₁ r₁₂ e^{iφ})|².

    Supply the tangential wave admittances for one polarization, and cos(φ)
    for the phase of the full round trip in the film. At normal incidence the
    admittances can be the three indices for nonmagnetic media, and φ = 4π n d/λ₀.
    Certification from both Maxwell interfaces waits on #321 for complex propagation
    between the boundaries and summing the reflected wave series.
    """
    return agrees(power, _film_power(incident, film, substrate, round_trip_cosine))


def _etalon_range(power, mirror_power, round_trip_cosine):
    """Equal lossless mirrors have 0 ≤ R < 1 and the round-trip cosine is in [-1, 1]."""
    return (
        all(_optical_number(x) for x in (power, mirror_power, round_trip_cosine))
        and 0 <= mirror_power < 1
        and -1 <= round_trip_cosine <= 1
    )


@law(when=_etalon_range)
def fabry_perot_transmission(power, mirror_power, round_trip_cosine):
    """A lossless symmetric Fabry-Perot transmits (1-R)²/[(1-R)²+2R(1-cos φ)].

    The round-trip phase φ includes both reflection phases. Certification from
    the interface matching waits on #321 for the named coherent wave series.
    """
    open_power = 1 - mirror_power
    return agrees(
        power, open_power**2 / (open_power**2 + 2 * mirror_power * (1 - round_trip_cosine))
    )


def _quarter_wave_range(power, incident, film, substrate):
    """The three indices are positive for a lossless quarter-wave layer at normal incidence."""
    return (
        all(_optical_number(x) for x in (power, incident, film, substrate))
        and min(incident, film, substrate) > 0
    )


@law(when=_quarter_wave_range)
def quarter_wave_reflection(power, incident, film, substrate):
    """A lossless quarter-wave layer has zero reflection when n_film² = n_in n_out.

    The round-trip phase is π. This returns the reflection at that design wavelength
    even when the film index cannot be chosen to cancel reflection completely.
    Certification from the two-interface film law waits on #321 for its complex
    propagation premise.
    """
    return film_reflection(power, incident, film, substrate, -1)


def _conductor_range(permeability, conductivity, omega):
    """Permeability, conductivity, and angular frequency are positive in magnetic diffusion."""
    for value, unit in ((permeability, "H/m"), (conductivity, "S/m"), (omega, "Hz")):
        number, zero = _as_quantity(value), quantity(f"0 {unit}")
        if number is None or number.dimension != zero.dimension or not number > zero:
            return False
    return True


def skin_depth(permeability, conductivity, omega):
    """The 1/e amplitude depth in a uniform conducting half-space, dropping displacement current."""
    if not _conductor_range(permeability, conductivity, omega):
        raise ChemError(
            "skin depth needs positive permeability, conductivity, and angular frequency"
        )
    return sqrt(2 / (permeability * conductivity * omega))


def _skin_range(depth, permeability, conductivity, omega):
    """Positive permeability, conductivity and angular frequency in a conducting half-space."""
    number = _as_quantity(depth)
    return (
        number is not None
        and number.dimension == quantity("1 m").dimension
        and _conductor_range(permeability, conductivity, omega)
    )


@law(
    when=_skin_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.6.2, Electromagnetic Waves in "
        "Conductors, https://davidtong.org/teaching/electromagnetism/"
    ),
)
def conducting_skin_depth(depth, permeability, conductivity, omega):
    """Magnetic diffusion in a conducting half-space gives depth sqrt(2/(mu sigma omega)).

    This model neglects displacement current, so use it for sigma much larger than εω.
    Certification from the bulk Maxwell equations waits on #321 for the complex
    diffusion mode and its outgoing, exponentially decaying branch.
    """
    return agrees(depth, skin_depth(permeability, conductivity, omega))


def eddy_current(surface, depth, skin):
    """Return a tangential eddy current at depth z, as J(0) exp((-1+i)z/δ).

    Surface current here means the volume current density at z = 0.
    The phasor convention is exp(-iωt).
    """
    depth, skin = _as_quantity(depth), _as_quantity(skin)
    zero = quantity("0 m")
    if (
        depth is None
        or skin is None
        or depth.dimension != zero.dimension
        or skin.dimension != zero.dimension
        or depth < zero
        or not skin > zero
    ):
        raise ChemError("eddy current needs a nonnegative depth and a positive skin depth")
    if not _current_density(surface):
        raise ChemError("eddy current needs a surface current density amplitude")
    position = depth / skin
    return surface * exp(-position) * phase(position)


def _current_density(value):
    """Whether a phasor has the units of a volume current density."""
    return isinstance(value, Amplitude) and value.re.dimension == quantity("1 A/m^2").dimension


def _eddy_range(current, surface, depth, skin):
    """Current density phasors, nonnegative depth, and positive skin depth."""
    depth, skin = _as_quantity(depth), _as_quantity(skin)
    zero = quantity("0 m")
    return (
        _current_density(current)
        and _current_density(surface)
        and depth is not None
        and skin is not None
        and depth.dimension == zero.dimension
        and skin.dimension == zero.dimension
        and depth >= zero
        and skin > zero
    )


@law(
    when=_eddy_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §7.6.2, Electromagnetic Waves in "
        "Conductors, https://davidtong.org/teaching/electromagnetism/"
    ),
)
def eddy_current_profile(current, surface, depth, skin):
    """The eddy-current density in a conducting half-space follows J(0) exp((-1+i)z/δ).

    Supply depths from the plane boundary into the conductor. Certification
    waits on #321 for differentiating the complex diffusion mode in a named law.
    """
    expected = eddy_current(surface, depth, skin)
    return agrees(current.re, expected.re) and agrees(current.im, expected.im)


def _place_in_half_space(place):
    """Whether a point has three length coordinates and positive height."""
    zero = quantity("0 m")
    return (
        isinstance(place, (list, tuple))
        and len(place) == 3
        and all(isinstance(x, Quantity) and x.dimension == zero.dimension for x in place)
        and place[2] > zero
    )


def plane_image(charge, place):
    """Return the real charge and its opposite mirror for a grounded conductor at z = 0."""
    if not _place_in_half_space(place):
        raise ChemError("the charge must have three length coordinates above the grounded plane")
    if not isinstance(charge, Quantity) or charge.dimension != quantity("1 C").dimension:
        raise ChemError("the image source must be a quantity of charge")
    x, y, z = place
    return ((charge, (x, y, z)), (-charge, (x, y, -z)))


def _image_range(potential, charge, place, point):
    """The source and observation points are above the grounded plane and distinct."""
    return (
        isinstance(charge, Quantity)
        and charge.dimension == quantity("1 C").dimension
        and isinstance(potential, Quantity)
        and potential.dimension == quantity("1 V").dimension
        and _place_in_half_space(place)
        and _place_in_half_space(point)
        and not all(agrees(a, b) for a, b in zip(place, point, strict=True))
    )


@law(
    when=_image_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §2.4.3, Method of Images, "
        "https://davidtong.org/teaching/electromagnetism/"
    ),
)
def grounded_plane_potential(potential, charge, place, point):
    """Above a grounded conducting plane, the potential is that of a charge and its image.

    Opposite charges at mirrored locations give zero potential on the plane
    and solve the exterior Poisson problem. Certification waits on #321 for
    the uniqueness of the Dirichlet boundary-value problem.
    """
    return agrees(potential, _electrostatics.potential(plane_image(charge, place), point))


@theorem
def normal_jumps_distinguish_charge_from_magnetic_flux():
    """A free charge sheet changes normal displacement while normal magnetic flux is continuous."""
    displacement, flux = quantity("1 C/m^2"), quantity("1 T")
    return (
        normal_displacement_jump(-displacement, displacement, 2 * displacement)
        and not normal_displacement_jump(-displacement, displacement, displacement)
        and normal_magnetic_jump(flux, flux)
        and not normal_magnetic_jump(flux, 2 * flux)
    )


@theorem
def a_critical_ray_has_no_finite_evanescent_depth():
    """At critical incidence the imaginary normal wave number is zero."""
    wavelength = quantity("600 nm")
    args = (wavelength, wavelength, 2, 1)
    depth = wavelength / (2 * pi * sqrt(exact("39/25")))
    (_, transmitted), _ = evanescent_amplitudes(2, 1, 4 / 5)
    return (
        not evanescent_depth.applies(*args, 1 / 2)
        and evanescent_depth(depth, *args[1:], 4 / 5)
        and evanescent_field(transmitted * exp(-1), transmitted, depth, *args[1:], 4 / 5)
        and not evanescent_field.applies(transmitted, transmitted, -depth, *args[1:], 4 / 5)
        and total_internal_reflection(1, 2, 1, 4 / 5)
        and reactive_reflection_balance(1, 0, -1)
        and not reactive_reflection_balance(1, 0, 1 / 2)
        and not reactive_reflection_balance.applies(0, 0, -1)
        and not total_internal_reflection.applies(1, 2, 1, 1 / 2)
    )


@theorem
def matched_quarter_wave_coating_and_lossless_etalon():
    """A matching film cancels at a quarter wave and an etalon passes on resonance."""
    return (
        quarter_wave_reflection(0, 1, 2, 4)
        and not quarter_wave_reflection.applies(0, 1, 0, 4)
        and film_reflection(9 / 25, 1, 2, 4, 1)
        and not film_reflection.applies(0, 1, 2, 4, 2)
        and fabry_perot_transmission(1, 1 / 2, 1)
        and not fabry_perot_transmission.applies(1, 1, 1)
    )


@theorem
def eddy_current_loses_one_e_fold_at_the_skin_depth():
    """The current amplitude drops by 1/e with one radian of phase lag."""
    mu, sigma, omega = quantity("1 H/m"), quantity("2 S/m"), quantity("1 Hz")
    depth = skin_depth(mu, sigma, omega)
    current = amplitude(quantity("1 A/m^2"))
    inside = eddy_current(current, depth, depth)
    return (
        conducting_skin_depth(depth, mu, sigma, omega)
        and not conducting_skin_depth.applies(depth, mu, sigma, 0 * omega)
        and agrees(inside.probability, current.probability * exp(-2))
        and eddy_current_profile(inside, current, depth, depth)
        and not eddy_current_profile.applies(inside, current, -depth, depth)
    )


@theorem
def mirrored_charge_grounds_the_plane():
    """Equal distances to the opposite charges give zero potential on the conducting plane."""
    zero, metre = quantity("0 m"), quantity("1 m")
    charge, place = quantity("1 nC"), (zero, zero, metre)
    plane, above = (metre, zero, zero), (zero, zero, 2 * metre)
    charges = plane_image(charge, place)
    return (
        agrees(_electrostatics.potential(charges, plane), quantity("0 V"))
        and grounded_plane_potential(
            _electrostatics.potential(charges, above), charge, place, above
        )
        and not grounded_plane_potential.applies(quantity("0 V"), charge, place, plane)
    )


@theorem
def deposited_magnesium_fluoride_reduces_glass_reflection():
    """The design predicts 1.26% versus about 1.18% measured, a 0.08-point excess.

    Woo et al., Fig. 6 and accompanying text, give the 0.16% porous-film minimum
    and a 1.02 percentage point difference from the dense film. The nominal
    1.38 film and 1.52 substrate indices and quarter-wave phase describe the
    design. The observed minima came from the spectrophotometer.
    """
    observed = measured("0.0118(0)", "woo-2007-mgf2", sample="dense MgF₂ film on glass")
    predicted = _film_power(1, exact("1.38"), exact("1.52"), -1)
    difference = predicted - observed
    return abs(difference - exact("0.0008")) < exact("0.0004")


_copper_conductivity = quantity("5.8e7 S/m")


def _copper_depth(frequency):
    """Copper modeled with 58 MS/m (100% IACS) and vacuum permeability."""
    return skin_depth(_constants.vacuum_permeability, _copper_conductivity, 2 * pi * frequency)


def _wire_impedance_ratio(depth, radius):
    """Internal impedance over DC resistance for a round wire with r²/(2δ²) < 1/4.

    Divide the I₀ and 2 I₁/z power series for z = (1+i)r/δ. For this range
    each tail after order 6 is below (1/4)^7 / (7!)² / (1 - 1/256).
    """
    x = (radius / depth) ** 2 / 2
    assert x < 1 / 4
    factor = amplitude(0, -x)
    term, top, bottom = amplitude(1), amplitude(1), amplitude(1)
    for k in range(1, 7):
        term *= factor / k**2
        top += term
        bottom += term / (k + 1)
    # |bottom| exceeds 3/4 on this range. The two series tails together
    # change the real part of their quotient by less than 10^-10.
    real = (top / bottom).re
    return real + Quantity.bounded(0, real.dimension, exact("1e-10"))


@theorem
def copper_wire_resistance_at_sixty_hertz():
    """The round-wire AC/DC resistance ratio is about 0.0008 above the measured ratio.

    Kennelly et al., Table III, report 1.0038 for No. 0000 copper at 23.5 °C
    with the return 60 cm away. The isolated model uses 11.68 mm diameter
    and neglects proximity effects. The planar skin depth is about 8.53 mm.
    """
    depth = _copper_depth(quantity("60 Hz"))
    ratio = _wire_impedance_ratio(depth, quantity("5.84 mm"))
    observed = measured(
        "1.0038(0)",
        "kennelly-1915-copper",
        sample="No. 0000 copper wire",
        temperature=quantity("296.65 K"),
    )
    return abs(depth - quantity("8.53 mm")) < quantity("0.01 mm") and exact(
        "0.0007"
    ) < ratio - observed < exact("0.0009")


@theorem
def smooth_copper_trace_underpredicts_board_loss_at_one_gigahertz():
    """The smooth trace predicts about 0.36 dB, about 0.09 dB below the observed line loss.

    Liew et al. measured the 200 mm copper microstrip with a network analyzer.
    Read about 0.45 dB from the blue single-ended curve at 1 GHz in Fig. 4.
    The nominal trace width is 0.40 mm and the impedance is 50 ohms (Fig. 3
    and the board description). Use the skin depth of about 2.09 μm and put
    a uniform surface current on the face toward the reference plane. The
    estimate omits loss in the return plane, dielectric, and surface texture.
    """
    depth = _copper_depth(quantity("1 GHz"))
    surface_resistance = 1 / (_copper_conductivity * depth)
    resistance_per_length = surface_resistance / quantity("0.40 mm")
    amplitude_decay = resistance_per_length / (2 * quantity("50 ohm"))
    loss = 20 / log(10) * amplitude_decay * quantity("200 mm")
    # Compare the plotted reading. The interval allows for reading the graph,
    # whose line covers about 0.05 dB vertically at this frequency.
    observed = measured(
        "0.45(0)", "liew-2014-copper-loss", sample="single-ended microstrip in Fig. 4"
    )
    return abs(depth - quantity("2.09 um")) < quantity("0.01 um") and exact(
        "0.06"
    ) < observed - loss < exact("0.12")
