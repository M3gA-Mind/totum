"""Solitary and shock profiles on a line, and growing waves at a fluid interface."""

_INTERFACE = "Imperial College, https://www.ma.imperial.ac.uk/~ajm8/Hydrostab/kelvin.pdf"


def _kdv_range(value, dispersion, inverse_width, centre, place, time):
    """The dispersion coefficient and inverse width are positive."""
    return dispersion > quantity("0 m^3/s") and inverse_width > quantity("0 m^-1")


def _phase_direction(phase, direction):
    """Choose the decaying exponential numerically and the requested branch symbolically."""
    if isinstance(phase, Unknown):
        return direction
    # The midpoint chooses an algebraic form. The exponential still uses the whole bound.
    midpoint = phase.value if isinstance(phase, Quantity) else phase
    return -1 if midpoint < 0 else 1


def _soliton(dispersion, inverse_width, centre, place, time, direction=1):
    speed = 4 * dispersion * inverse_width**2
    phase = inverse_width * (place - centre - speed * time)
    decay = exp(-2 * _phase_direction(phase, direction) * phase)
    return 2 * speed * decay / (1 + decay) ** 2


@law(when=_kdv_range, source="Korteweg and de Vries (1895), doi:10.1080/14786449508620739")
def kdv_soliton(value, dispersion, inverse_width, centre, place, time):
    """A single pulse of the KdV equation u_t + 6 u u_x + beta u_xxx = 0.

    On the infinite line with positive dispersion beta and inverse width a, the
    pulse has speed c = 4 beta a² and height c/2 times sech² of its moving phase.
    The substitution theorem checks the equation at every place and time. Named
    derivations under #349 would need to accept the partials from #292. See #321. For the
    unit-dispersion case, see https://www.math.utoronto.ca/khesin/teaching/integrable/scattering.pdf.
    """
    return agrees(value, _soliton(dispersion, inverse_width, centre, place, time))


def _burgers_range(value, viscosity, left, right, centre, place, time):
    """Viscosity is positive and the velocity on the left exceeds that on the right."""
    return viscosity > quantity("0 m^2/s") and left > right


def _shock(viscosity, left, right, centre, place, time, direction=1):
    speed = (left + right) / 2
    jump = left - right
    phase = jump * (place - centre - speed * time) / (4 * viscosity)
    direction = _phase_direction(phase, direction)
    decay = exp(-2 * direction * phase)
    return speed - jump * direction * (1 - decay) / (2 * (1 + decay))


@law(
    when=_burgers_range,
    source=(
        "Burgers (1948), doi:10.1016/S0065-2156(08)70100-5, and Cole (1951), doi:10.1090/qam/42889"
    ),
)
def burgers_shock(value, viscosity, left, right, centre, place, time):
    """A smooth compressive front of viscous Burgers, u_t + u u_x = nu u_xx.

    On the infinite line with positive viscosity, the left velocity exceeds the
    right velocity and the front travels at their mean. The substitution theorem
    checks the equation at every place and time. Named derivations of function-valued
    PDE solutions under #349 would need to accept the partials from #292. See #321 and
    https://www.math.umd.edu/~mariakc/burgers.pdf, equation (2).
    """
    return agrees(value, _shock(viscosity, left, right, centre, place, time))


@theorem
def kdv_soliton_solves_kdv():
    """Substitute the entire traveling soliton into KdV with arbitrary parameters."""
    beta = unknown("dispersion", "m^3/s", above=0)
    width = unknown("inverse width", "m^-1", above=0)
    centre, x, t = unknown("centre", "m"), unknown("x", "m"), unknown("t", "s")
    for direction in (1, -1):
        u = _soliton(beta, width, centre, x, t, direction)
        ux = partial(u, x)
        uxxx = partial(partial(ux, x), x)
        assert show(partial(u, t) + 6 * u * ux + beta * uxxx == quantity("0 m/s^2"))
    return True


@theorem
def burgers_shock_solves_viscous_burgers():
    """Substitute the entire traveling shock into viscous Burgers with arbitrary parameters."""
    viscosity = unknown("viscosity", "m^2/s", above=0)
    left, right = unknown("left", "m/s"), unknown("right", "m/s")
    centre, x, t = unknown("centre", "m"), unknown("x", "m"), unknown("t", "s")
    with given(left > right):
        for direction in (1, -1):
            u = _shock(viscosity, left, right, centre, x, t, direction)
            ux = partial(u, x)
            assert show(partial(u, t) + u * ux == viscosity * partial(ux, x))
    return True


_growth = unknown("growth", "s^-1")
_upper, _lower = (unknown(name, "kg/m^3") for name in ("upper density", "lower density"))
_above, _below = (unknown(name, "m/s") for name in ("upper speed", "lower speed"))
_k = unknown("wave number", "m^-1")
_g = unknown("downward acceleration", "m/s^2")
_zero_speed = quantity("0 m/s")
_zero_gravity = quantity("0 m/s^2")


def _interface_range(growth, upper, lower, above, below, wave_number, gravity):
    """Both densities and the wave number are positive, and gravity and growth are nonnegative."""
    return growth >= 0, upper > 0, lower > 0, wave_number > 0, gravity >= 0


@law(
    when=_interface_range,
    over=(_growth, _upper, _lower, _above, _below, _k, _g),
    source=_INTERFACE,
    agreement=True,
)
def interface_dispersion(growth, upper, lower, above, below, wave_number, gravity):
    """A growing or neutral mode in the frame moving with the density-weighted mean flow.

    Two semi-infinite incompressible inviscid fluids meet at a flat horizontal
    interface. Background flow is uniform, and speeds are components along the
    perturbation wave vector. Infinitesimal perturbations are irrotational in each
    fluid, and surface tension is zero. Positive gravity points downward. The
    dispersion equation balances the square of the growth rate with terms from
    shear and buoyancy.
    The derivation from linearized Euler and its kinematic and dynamic interface
    conditions remains open after #358. The pointwise PDE proofs in #292 do not
    solve the matching problem for decaying modes on two half-spaces. See #321.
    """
    return (
        (upper + lower) ** 2 * growth**2,
        upper * lower * wave_number**2 * (above - below) ** 2
        + (upper**2 - lower**2) * gravity * wave_number,
    )


def _shear_range(growth, upper, lower, above, below, wave_number):
    """Both densities and the wave number are positive, growth is nonnegative, and speeds differ."""
    return growth >= 0, upper > 0, lower > 0, wave_number > 0, (above - below) ** 2 > 0


@law(
    when=_shear_range,
    over=(_growth, _upper, _lower, _above, _below, _k),
    from_=[(interface_dispersion, (_growth, _upper, _lower, _above, _below, _k, _zero_gravity))],
    example=[
        _growth == quantity("1 s^-1"),
        _upper == quantity("1 kg/m^3"),
        _lower == quantity("1 kg/m^3"),
        _above == quantity("1 m/s"),
        _below == quantity("-1 m/s"),
        _k == quantity("1 m^-1"),
    ],
    agreement=True,
)
def kelvin_helmholtz_growth(growth, upper, lower, above, below, wave_number):
    """Shear with zero gravity gives Kelvin-Helmholtz growth.

    The interface assumptions are those of interface_dispersion. The rate is
    k times the speed difference in absolute value times sqrt(rho_upper rho_lower)
    divided by the density sum.
    """
    return (
        (upper + lower) ** 2 * growth**2,
        upper * lower * wave_number**2 * (above - below) ** 2,
    )


def _heavy_over_light(growth, upper, lower, gravity, wave_number):
    """The upper density exceeds the positive lower density, gravity and wave number
    are positive, and growth is nonnegative.
    """
    return growth >= 0, upper > 0, lower > 0, upper > lower, gravity > 0, wave_number > 0


@law(
    when=_heavy_over_light,
    over=(_growth, _upper, _lower, _g, _k),
    from_=[(interface_dispersion, (_growth, _upper, _lower, _zero_speed, _zero_speed, _k, _g))],
    example=[
        _growth == quantity("1 s^-1"),
        _upper == quantity("3 kg/m^3"),
        _lower == quantity("1 kg/m^3"),
        _g == quantity("2 m/s^2"),
        _k == quantity("1 m^-1"),
    ],
    agreement=True,
)
def rayleigh_taylor_growth(growth, upper, lower, gravity, wave_number):
    """A heavier upper fluid with no shear gives Rayleigh-Taylor growth.

    The interface assumptions are those of interface_dispersion. The squared rate
    is g k times the density difference divided by the density sum.
    """
    return (upper + lower) * growth**2, (upper - lower) * gravity * wave_number


@theorem
def profiles_keep_their_height_at_the_moving_centre():
    """At the moving centre the soliton reaches half its speed and the shock its mean."""
    speed = quantity("1 m/s")
    dispersion = quantity("1 m^3/s")
    inverse_width = quantity("1 m^-1")
    viscosity = quantity("1 m^2/s")
    centre, time = quantity("1 m"), quantity("2 s")
    crest, front = quantity("9 m"), quantity("5 m")
    return (
        kdv_soliton(2 * speed, dispersion, inverse_width, centre, crest, time)
        and not kdv_soliton.applies(2 * speed, dispersion, 0 * inverse_width, centre, crest, time)
        and burgers_shock(2 * speed, viscosity, 3 * speed, speed, centre, front, time)
        and not burgers_shock.applies(2 * speed, viscosity, speed, 3 * speed, centre, front, time)
    )


@theorem
def interface_growth_requires_the_stated_density_and_flow():
    """Pure shear and a heavy-over-light arrangement both admit positive growth."""
    growth = quantity("1 s^-1")
    density = quantity("1 kg/m^3")
    speed = quantity("1 m/s")
    wave_number = quantity("1 m^-1")
    gravity = quantity("2 m/s^2")
    return (
        interface_dispersion(growth, density, density, speed, -speed, wave_number, 0 * gravity)
        and kelvin_helmholtz_growth(growth, density, density, speed, -speed, wave_number)
        and not kelvin_helmholtz_growth.applies(growth, density, density, speed, speed, wave_number)
        and rayleigh_taylor_growth(growth, 3 * density, density, gravity, wave_number)
        and not rayleigh_taylor_growth.applies(growth, density, 3 * density, gravity, wave_number)
        and not interface_dispersion.applies(
            growth, density, density, speed, -speed, -wave_number, gravity
        )
    )


# The focusing nonlinear Schrodinger equation in the units of optical fibres and deep water,
# i psi_t + psi_xx / 2 + |psi|^2 psi = 0, with x, t and psi all pure numbers.
_NLS = (
    "Hasegawa and Tappert (1973), doi:10.1063/1.1654836; Zakharov and Shabat (1972); in the"
    " scaled form of Alejo, Fanelli and Munoz, arXiv:2008.11590, eqs. 1.1, 2.1 and 2.4"
)


def _nls_height(amplitude, speed, centre, place, time, direction=1):
    """|psi| = A sech(A (x - x0 - v t)), written with one decaying exponential."""
    phase = amplitude * (place - centre - speed * time)
    decay = exp(-_phase_direction(phase, direction) * phase)
    return 2 * amplitude * decay / (1 + decay**2)


def _nls_range(height, amplitude, speed, centre, place, time):
    """The amplitude is above zero."""
    return amplitude > 0


@law(when=_nls_range, source=_NLS)
def nls_soliton(height, amplitude, speed, centre, place, time):
    """A bright soliton of i psi_t + psi_xx / 2 + |psi|^2 psi = 0 on the infinite line.

    psi = A sech(A (x - x0 - v t)) exp(i (v x - (v^2 - A^2) t / 2)): the amplitude A fixes the
    width 1 / A, and the speed v is free. This law gives the height |psi|; the substitution
    theorem checks both the real and the imaginary part of the equation everywhere.
    """
    return agrees(height, _nls_height(amplitude, speed, centre, place, time))


def modulational_growth_rate(background, wave_number):
    """Gamma = (K / 2) sqrt(4 a^2 - K^2): how fast a ripple of wave number K grows on a flat
    wave psi = a exp(i a^2 t) of the focusing equation."""
    return wave_number / 2 * sqrt(4 * background**2 - wave_number**2)


def _unstable_band(growth, background, wave_number):
    """The background is above zero and the ripple's wave number lies between 0 and 2 a."""
    return background > 0 and 0 < wave_number < 2 * background


@law(when=_unstable_band, source=_NLS)
def modulational_instability(growth, background, wave_number):
    """A flat wave of the focusing equation is unstable to ripples longer than pi / a.

    A small ripple of wave number K below 2 a grows as exp(Gamma t), with
    Gamma = (K / 2) sqrt(4 a^2 - K^2), fastest at K = sqrt(2) a where Gamma = a^2. It is the
    linear stage only; the grown ripple breaks into solitons and breathers.
    """
    return agrees(growth, modulational_growth_rate(background, wave_number))


@theorem
def nls_soliton_solves_the_focusing_equation():
    """Put psi = u exp(i theta) into the equation with arbitrary A > 0, v and x0.

    For a real u, the real part is -u theta_t + (u_xx - u theta_x^2) / 2 + u^3 = 0 and the
    imaginary part is u_t + u_x theta_x + u theta_xx / 2 = 0; both hold.
    """
    amplitude = unknown("amplitude", above=0)
    speed, centre = unknown("speed"), unknown("centre")
    x, t = unknown("x"), unknown("t")
    theta = speed * x - (speed**2 - amplitude**2) * t / 2
    for direction in (1, -1):
        u = _nls_height(amplitude, speed, centre, x, t, direction)
        ux = partial(u, x)
        real = -u * partial(theta, t) + (partial(ux, x) - u * partial(theta, x) ** 2) / 2 + u**3
        imaginary = partial(u, t) + ux * partial(theta, x) + u * partial(partial(theta, x), x) / 2
        assert show(real == 0)
        assert show(imaginary == 0)
    return True


@theorem
def ripples_grow_fastest_at_root_two_times_the_background():
    """At K = sqrt(2) a the rate is a^2, and it vanishes at K = 2 a.

    Scaling x by sqrt(2) turns the equation into i u_t + u_xx + |u|^2 u = 0 of Alejo, Fanelli
    and Munoz, whose ripples on e^(it) grow at |k| sqrt(2 - k^2) (their eq. 2.4); with
    K = sqrt(2) k and a = 1 the two rates are the same.
    """
    a = exact(3)
    k = exact("1/2")
    return (
        agrees(modulational_growth_rate(a, sqrt(exact(2)) * a), a**2)
        and modulational_growth_rate(a, 2 * a) == 0
        and agrees(modulational_growth_rate(1, sqrt(exact(2)) * k), k * sqrt(2 - k**2))
        and modulational_instability(a**2, a, sqrt(exact(2)) * a)
        and not modulational_instability(2 * a**2, a, sqrt(exact(2)) * a)
        and not modulational_instability.applies(0, a, 2 * a)
        and nls_soliton(2, 2, 1, 0, 3, 3)
        and not nls_soliton.applies(1, 0, 1, 0, 3, 3)
    )


# A field on a line that is an angle, so that its energy only cares about it up
# to a whole turn: phi_tt - phi_xx + sin(phi) = 0, in the units where the speed
# of waves and the mass are both 1. Its solitary wave is a kink, a place where
# the angle turns once from 0 to a whole turn and stays there; nothing local can
# undo that, which is what makes it stable.
_SINE_GORDON = (
    "V. G. Ivancevic and T. T. Ivancevic, Sine-Gordon solitons, kinks and breathers as physical "
    "models of nonlinear excitations in living cellular structures, arXiv:1305.0613, the "
    "one-soliton solution and the sine-Gordon Hamiltonian density"
)


def kink(place, time, speed, direction=1):
    """4 arctan(exp(gamma (x - v t))): the angle turns once, over a width that contracts with the
    speed, since the equation is Lorentz covariant with waves for light.
    """
    stretch = 1 / sqrt(1 - speed**2)
    return 4 * atan(exp(direction * stretch * (place - speed * time)))


def _kink_phase(place, time, speed, direction=1):
    """gamma (x - v t), the kink's own coordinate, narrowed by its speed."""
    return direction * (place - speed * time) / sqrt(1 - speed**2)


def kink_slope(place, time, speed, direction=1):
    """phi_x of that kink, 2 gamma sech(phase).

    The prover differentiates exponentials but not the arctangent, so the kink's own derivatives
    are written through sin(phi/2) = sech(phase) and cos(phi/2) = -tanh(phase), which
    `the_kink_is_the_same_as_its_half_angle_form` checks against the arctangent itself.
    """
    stretch = direction / sqrt(1 - speed**2)
    return 2 * stretch / cosh(_kink_phase(place, time, speed, direction))


def kink_rate(place, time, speed, direction=1):
    """phi_t of that kink, which is -v times its slope: it only moves by moving along."""
    return -speed * kink_slope(place, time, speed, direction)


def kink_sine(place, time, speed, direction=1):
    """sin(phi) of that kink, 2 sin(phi/2) cos(phi/2) = -2 sech(phase) tanh(phase)."""
    phase = _kink_phase(place, time, speed, direction)
    return -2 * tanh(phase) / cosh(phase)


def kink_energy_density(place, time, speed, direction=1):
    """The Hamiltonian density (phi_t^2 + phi_x^2)/2 + 1 - cos(phi) of that kink.

    The well term is 1 - cos(phi) = 2 sin^2(phi/2) = 2 sech^2(phase).
    """
    phase = _kink_phase(place, time, speed, direction)
    slope = kink_slope(place, time, speed, direction)
    rate = kink_rate(place, time, speed, direction)
    return (rate**2 + slope**2) / 2 + 2 / cosh(phase) ** 2


def _a_kink_below_the_speed_of_waves(value, speed, place, time):
    """The kink runs slower than the waves of the same field, so its speed is under 1."""
    return -1 < speed < 1


@law(when=_a_kink_below_the_speed_of_waves, source=_SINE_GORDON)
def sine_gordon_kink(value, speed, place, time):
    """The travelling kink of phi_tt - phi_xx + sin(phi) = 0 is 4 arctan(exp(gamma(x - v t))),
    with gamma = 1/sqrt(1 - v^2), in the units where waves run at 1.

    A kink at or above the speed of the field's own waves is refused: the Lorentz factor would not
    be a number, and the equation has no such solution.
    """
    return agrees(value, kink(place, time, speed))


@theorem
def the_kink_is_the_same_as_its_half_angle_form():
    """For the arctangent kink, sin(phi/2) is sech of its phase and cos(phi/2) is minus tanh, so
    sin(phi) is -2 sech tanh and 1 - cos(phi) is 2 sech^2.

    Checked at rest and at half the speed of the field's waves, a width either side of the middle
    and at the middle itself. These are what let the equation be written through exponentials,
    which the prover can differentiate.
    """
    for speed in (exact(0), exact("1/2")):
        for place in (exact(-1), exact(0), exact(1)):
            angle = kink(place, exact(0), speed)
            phase = _kink_phase(place, exact(0), speed)
            if not (
                agrees(sin(angle / 2), 1 / cosh(phase))
                and agrees(cos(angle / 2), -tanh(phase))
                and agrees(sin(angle), kink_sine(place, exact(0), speed))
            ):
                return False
    return True


@theorem
def the_kink_solves_the_sine_gordon_equation_at_any_speed_below_one():
    """Substitute the whole travelling kink, forward and backward, into
    phi_tt - phi_xx + sin(phi) = 0, with the speed left as an unknown under 1.

    The field itself enters through its slope, its rate and its sine, as above. A kink at three
    fifths of the waves' speed holds the law at its own value and not at another; one at six
    fifths is refused, since no such kink exists.
    """
    x, t, v = unknown("x"), unknown("t"), unknown("v")
    with given(v > -1, v < 1):
        for direction in (1, -1):
            rate = kink_rate(x, t, v, direction)
            slope = kink_slope(x, t, v, direction)
            assert show(partial(rate, t) - partial(slope, x) + kink_sine(x, t, v, direction) == 0)
    speed, place, time = exact("3/5"), exact(1), exact(1)
    value = kink(place, time, speed)
    return (
        sine_gordon_kink(value, speed, place, time)
        and not sine_gordon_kink(value + 1, speed, place, time)
        and sine_gordon_kink.applies(value, speed, place, time)
        and not sine_gordon_kink.applies(value, exact("6/5"), place, time)
    )


@theorem
def a_kink_turns_the_field_once_and_an_antikink_turns_it_back():
    """Far behind a kink the angle is zero and far ahead it is a whole turn, so the difference
    across it is one turn whatever its speed; across an antikink it is minus one.

    Twenty widths out the exponential tails are a hundredth of a millionth of a turn; this reads
    the two ends there and allows a millionth, which is where the arctangent's own precision stops.
    That difference is the kink's topological charge: it counts turns, and no smooth change of the
    field can alter it.
    """
    for speed in (exact(0), exact("1/2"), exact("-3/5")):
        far = 20 * sqrt(1 - speed**2)
        for direction, turns in ((1, 1), (-1, -1)):
            behind = kink(-far, exact(0), speed, direction)
            ahead = kink(far, exact(0), speed, direction)
            if not abs(ahead - behind - turns * 2 * pi) < exact("1e-6"):
                return False
    return True


@theorem
def a_kink_at_rest_carries_an_energy_of_eight_and_a_moving_one_carries_more():
    """The kink's energy density is 4 gamma^2 sech^2(gamma(x - v t)), whose antiderivative in x is
    4 gamma tanh of the same phase, so the energy on the whole line is 8 gamma: 8 at rest, and
    larger by the Lorentz factor when it moves, as a relativistic particle of rest mass 8.

    The density identity and the antiderivative are checked symbolically; the total is read off the
    antiderivative twenty widths either side, where its tails are under 1e-8.
    """
    x, t, v = unknown("x"), unknown("t"), unknown("v")
    with given(v > -1, v < 1):
        stretch = 1 / sqrt(1 - v**2)
        phase = _kink_phase(x, t, v)
        assert show(kink_energy_density(x, t, v) == 4 * stretch**2 / cosh(phase) ** 2)
        assert show(partial(4 * stretch * tanh(phase), x) == kink_energy_density(x, t, v))
    for speed in (exact(0), exact("1/2")):
        stretch = 1 / sqrt(1 - speed**2)
        far = 20 * sqrt(1 - speed**2)
        carried = (
            4
            * stretch
            * (tanh(_kink_phase(far, exact(0), speed)) - tanh(_kink_phase(-far, exact(0), speed)))
        )
        if not abs(carried - 8 * stretch) < exact("1e-8"):
            return False
    return True


# What the KdV flow keeps. Each of its conserved quantities is the integral of a
# density whose rate of change in time is the slope of a flux, so that nothing
# leaves a line with quiet ends: the first two are the mass and the momentum.
_CONSERVED = (
    "Miura, Gardner and Kruskal, Korteweg-de Vries Equation and Generalizations. II. Existence of "
    "Conservation Laws and Constants of Motion, J. Math. Phys. 9, 1204 (1968), "
    "doi:10.1063/1.1664701"
)


def soliton_mass_so_far(dispersion, inverse_width, centre, place, time):
    """The running integral of the soliton's height along the line: 2 c tanh(a phase)/(2 a) for the
    speed c = 4 beta a^2, so the whole line carries c/a = 4 beta a.
    """
    speed = 4 * dispersion * inverse_width**2
    phase = inverse_width * (place - centre - speed * time)
    return speed * tanh(phase) / (2 * inverse_width)


@theorem
def the_mass_and_the_momentum_of_the_flow_are_carried_by_fluxes():
    """For the whole travelling soliton, u_t is the slope of -(3 u^2 + beta u_xx), and (u^2)_t the
    slope of -(4 u^3 + 2 beta u u_xx - beta u_x^2).

    Those are the first two conservation laws of the hierarchy: a density whose time derivative is
    a total derivative in x, so its integral over a line with quiet ends cannot change. The third
    and later densities need the Miura transformation, which is not written here.
    """
    beta = unknown("dispersion", "m^3/s", above=0)
    width = unknown("inverse width", "m^-1", above=0)
    centre, x, t = unknown("centre", "m"), unknown("x", "m"), unknown("t", "s")
    for direction in (1, -1):
        u = _soliton(beta, width, centre, x, t, direction)
        ux = partial(u, x)
        uxx = partial(ux, x)
        assert show(partial(u, t) == -partial(3 * u**2 + beta * uxx, x))
        assert show(partial(u**2, t) == -partial(4 * u**3 + 2 * beta * u * uxx - beta * ux**2, x))
    return True


@theorem
def one_soliton_carries_a_mass_of_four_beta_over_its_width():
    """The running mass differentiates back to the soliton's height, and read twenty widths either
    side of the pulse it comes to 4 beta a, where a is the inverse width: a taller, narrower pulse
    carries more.
    """
    beta = unknown("dispersion", "m^3/s", above=0)
    width = unknown("inverse width", "m^-1", above=0)
    centre, x, t = unknown("centre", "m"), unknown("x", "m"), unknown("t", "s")
    for direction in (1, -1):
        running = soliton_mass_so_far(beta, width, centre, x, t)
        assert show(partial(running, x) == _soliton(beta, width, centre, x, t, direction))
    dispersion, inverse_width = quantity("1 m^3/s"), quantity("2 m^-1")
    zero, far = quantity("0 m"), quantity("10 m")
    carried = soliton_mass_so_far(
        dispersion, inverse_width, zero, far, quantity("0 s")
    ) - soliton_mass_so_far(dispersion, inverse_width, zero, -far, quantity("0 s"))
    return abs(carried - 4 * dispersion * inverse_width) < quantity("1e-8 m^2/s")


# Two KdV solitons pass through each other, and each comes out shifted.

_TWO_SOLITONS = (
    "Zabusky and Kruskal, Phys. Rev. Lett. 15 (1965) 240, doi:10.1103/PhysRevLett.15.240, who "
    "saw the shift; the exact two-soliton solution and its shifts as in Zhang, Integrability and "
    "transformations in the bilinear method: an introduction, Open Commun. Nonlinear Math. "
    "Phys. (2026) 198, doi:10.46298/ocnmp.18521, equations (16), (43) and (45) to (47)"
)
_FRACTION = type(exact(1))


def _bilinear(k, w):
    """(D_x D_t + D_x^4) on e^(eta_a) . e^(eta_b), per e^(eta_a + eta_b), for k = k_a - k_b."""
    return k * w + k**4


def two_soliton_coefficient(fast, slow):
    """A_12 = ((k1 - k2) / (k1 + k2))^2 in f = 1 + e^eta1 + e^eta2 + A_12 e^(eta1 + eta2)."""
    if not _two_solitons(fast, slow):
        raise ChemError("give two exact wavenumbers k1 > k2 > 0")
    return ((fast - slow) / (fast + slow)) ** 2


def soliton_phase_shifts(fast, slow):
    """How far each soliton is moved by meeting the other: (2/k1) ln(1/r) and (2/k2) ln r.

    Here r = (k1 - k2) / (k1 + k2). The taller, faster one jumps ahead and the slower falls back.
    """
    ratio = sqrt(two_soliton_coefficient(fast, slow))
    return -2 * log(ratio) / fast, 2 * log(ratio) / slow


def _two_solitons(fast, slow):
    """The wavenumbers are exact numbers, and k1 > k2 > 0."""
    return (
        all(isinstance(k, int | _FRACTION) and not isinstance(k, bool) for k in (fast, slow))
        and fast > slow > 0
    )


@law(when=_two_solitons, source=_TWO_SOLITONS)
def solitons_pass_through_with_a_phase_shift(fast, slow):
    """Two KdV solitons cross and leave unchanged in shape and speed, each shifted in place.

    The wavenumbers are exact numbers, and k1 > k2 > 0. For u_t + 6 u u_x + u_xxx = 0, with
    u = 2 (ln f)_xx, eta_i = k_i x - k_i^3 t, the bilinear equation (D_x D_t + D_x^4) f . f = 0
    is solved by f = 1 + e^eta1 + e^eta2 + A_12 e^(eta1 + eta2). The check finds A_12 from the
    bilinear operator, -P(k1 - k2, w1 - w2) / P(k1 + k2, w1 + w2) with P(k, w) = k w + k^4 and
    w_i = -k_i^3, and finds it equal to ((k1 - k2) / (k1 + k2))^2. Long after the crossing, f
    is e^eta2 (1 + A_12 e^eta1) along the fast soliton, so it has moved ahead by
    -ln(A_12) / k1. The slow one has moved back by -ln(A_12) / k2. The fast shift times k1
    equals the slow one times k2. Refused: equal wavenumbers, which make no second soliton.
    """
    w1, w2 = -(fast**3), -(slow**3)
    found = -_bilinear(fast - slow, w1 - w2) / _bilinear(fast + slow, w1 + w2)
    ahead, behind = soliton_phase_shifts(fast, slow)
    return (
        found == two_soliton_coefficient(fast, slow)
        and ahead > 0 > behind
        and agrees(fast * ahead, -slow * behind)
    )


@theorem
def a_soliton_twice_as_wide_lets_the_other_by_with_a_ninth():
    """k1 = 2 and k2 = 1 give A_12 = (1/3)^2 = 1/9, the fast soliton moves ahead by ln 3, and the
    slow one falls back by 2 ln 3."""
    ahead, behind = soliton_phase_shifts(2, 1)
    return (
        solitons_pass_through_with_a_phase_shift(2, 1)
        and two_soliton_coefficient(2, 1) == exact("1/9")
        and agrees(ahead, log(3))
        and agrees(behind, -2 * log(3))
        and solitons_pass_through_with_a_phase_shift(exact("3/2"), exact("1/2"))
        and not solitons_pass_through_with_a_phase_shift.applies(1, 1)
    )
