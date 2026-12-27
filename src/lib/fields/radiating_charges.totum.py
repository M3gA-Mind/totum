"""A charge that speeds up, slows down, or turns sheds energy as light.

The power goes as the charge squared and the acceleration squared (Larmor). Fast charges
radiate far more (Lienard), which is why electron rings lose so much energy. This program has
electric and magnetic dipole power, the pattern on the sky, antennas, classical atomic collapse,
synchrotron loss, power, cooling and spectrum, and the scattering of light by a free electron
(Thomson). A fast electron that scatters light loses power as it would to a magnetic field of
the same energy density (inverse Compton), so the two stand as U_r to U_B.
"""

# `middle` is the middle of a quantity's error bound, for a range that must
# never raise.
from totum.numbers.units import middle

# The constants of nature: the speed of light, the charge of a proton, and the
# constants of empty space, eps0 for electric fields and mu0 for magnetic ones.
use("sources")
_constants = use("constants")
_c, _e = _constants.speed_of_light, _constants.elementary_charge
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability

# Other programs of the library that this one builds on.
_calculus = use("calculus")
_electromagnetism = use("electromagnetism")
_expansion = use("expansion")
_electrodynamics = use("quantum_electrodynamics")
_hydrogen = use("hydrogen")
_particles = use("particles")
_photon_scattering = use("photon_scattering")
_spacetime = use("spacetime")
_electron = _particles.electron.mass

# The classical electron radius, e^2 / (4 pi eps0 m c^2): where the electric
# energy of a ball of charge e would equal the electron's rest energy. The
# impedance of space, sqrt(mu0 / eps0), is the ratio of the electric field of
# light to its magnetic field over mu0.
classical_electron_radius = _e**2 / (4 * pi * _eps * _electron * _c**2)
impedance_of_space = sqrt(_mu / _eps)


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


def _above_zero(*values):
    """Whether every value is above zero. It never raises, so that a range can use it."""
    return all(x > 0 * x for x in values)


def _three(name, vector):
    """Refuse anything but the three components of a vector."""
    if not isinstance(vector, (tuple, list)) or len(vector) != 3:
        raise ChemError(f"the {name} needs three components (x, y, z): it is {vector!r}")


def _dot(a, b):
    """The dot product: the parts of two vectors multiplied, and added."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def _cross(a, b):
    """The cross product: a vector at right angles to both."""
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


_RADIATION_SOURCE = "Jackson, Classical Electrodynamics, 3rd ed., §§14.1-14.3"


def _retarded_geometry(displacement, velocity):
    """Check the supplied retarded state, and return its distance, direction and velocity over c."""
    _three("retarded displacement", displacement)
    _three("retarded velocity", velocity)
    _in("m", **{f"displacement component {i}": x for i, x in enumerate(displacement)})
    _in("m/s", **{f"velocity component {i}": x for i, x in enumerate(velocity)})
    distance_squared = _dot(displacement, displacement)
    if not distance_squared > 0 * distance_squared:
        raise ChemError("the observer must be away from the retarded charge")
    if not _dot(velocity, velocity) < _c**2:
        raise ChemError("the retarded charge must have speed below the speed of light")
    distance = sqrt(distance_squared)
    direction = tuple(x / distance for x in displacement)
    beta = tuple(x / _c for x in velocity)
    return distance, direction, beta


def retarded_potentials(charge_, displacement, velocity):
    """A point charge's scalar and vector Liénard-Wiechert potentials in SI units.

    Supply the displacement from the source at emission to the observer, and the source
    velocity at emission. The observation follows emission by the length of that displacement
    divided by c. The input prescribes the retarded state of the trajectory.
    """
    _in("C", charge=charge_)
    distance, direction, beta = _retarded_geometry(displacement, velocity)
    voltage = _constants.coulomb * charge_ / (distance * (1 - _dot(direction, beta)))
    return voltage, tuple(voltage * b / _c for b in beta)


def _away_from_subluminal_charge(voltage, vector, charge_, displacement, velocity):
    """The observer is away from the retarded charge, whose speed is below the speed of light."""
    _three("retarded displacement", displacement)
    _three("retarded velocity", velocity)
    squared = _dot(displacement, displacement)
    return squared > 0 * squared and _dot(velocity, velocity) < _c**2


@law(when=_away_from_subluminal_charge, source=_RADIATION_SOURCE)
def lienard_wiechert(voltage, vector, charge_, displacement, velocity):
    """The potentials share the denominator R(1 - n·β), and A = φv/c²."""
    _three("vector potential", vector)
    expected_voltage, expected_vector = retarded_potentials(charge_, displacement, velocity)
    return agrees(voltage, expected_voltage) and all(
        agrees(a, b) for a, b in zip(vector, expected_vector, strict=True)
    )


def _acceleration_field(charge_, distance, direction, beta, acceleration):
    """The part of the retarded electric field falling as one over distance."""
    slant = 1 - _dot(direction, beta)
    lean = tuple(x - y for x, y in zip(direction, beta, strict=True))
    scale = _constants.coulomb * charge_ / (_c**2 * distance * slant**3)
    return tuple(scale * x for x in _cross(direction, _cross(lean, acceleration)))


def retarded_fields(charge_, displacement, velocity, acceleration):
    """The point charge's electric and magnetic fields at its supplied retarded state."""
    _in("C", charge=charge_)
    _three("retarded acceleration", acceleration)
    _in("m/s^2", **{f"acceleration component {i}": x for i, x in enumerate(acceleration)})
    distance, direction, beta = _retarded_geometry(displacement, velocity)
    slant = 1 - _dot(direction, beta)
    near = _constants.coulomb * charge_ * (1 - _dot(beta, beta)) / (distance**2 * slant**3)
    far = _acceleration_field(charge_, distance, direction, beta, acceleration)
    electric = tuple(near * (n - b) + e for n, b, e in zip(direction, beta, far, strict=True))
    return electric, tuple(x / _c for x in _cross(direction, electric))


def _retarded_field_range(electric, magnetic, charge_, displacement, velocity, acceleration):
    """The observer is away from the retarded charge, whose speed is below the speed of light."""
    return _away_from_subluminal_charge(0, (), charge_, displacement, velocity)


@law(
    when=_retarded_field_range,
    source=(
        "David Tong, Electromagnetism lecture notes, §6.4.3, Computing the Electric and"
        " Magnetic Fields, https://davidtong.org/teaching/electromagnetism/. The proof "
        "from the potentials waits on tinyhumansai/totum#321."
    ),
)
def lienard_wiechert_fields(electric, magnetic, charge_, displacement, velocity, acceleration):
    """The retarded fields have velocity (1/R²) and acceleration (1/R) terms.

    The magnetic field is cross(n, E)/c.

    Certification from the potentials waits on #321 for differentiating an implicitly
    defined retarded time and binding those derivatives in a named law.
    """
    _three("electric field", electric)
    _three("magnetic field", magnetic)
    expected_e, expected_b = retarded_fields(charge_, displacement, velocity, acceleration)
    return all(
        agrees(x, y)
        for x, y in zip((*electric, *magnetic), (*expected_e, *expected_b), strict=True)
    )


_power, _scale = unknown("power", "W"), unknown("scale", "W")
_beta2, _across_scale = unknown("beta_squared"), unknown("across_scale", "W")


def _radiating_motion(power, scale, beta_squared, across_scale):
    """The flux scale is nonnegative, beta squared is in [0, 1), and the correction
    is in [0, beta_squared times scale].
    """
    return (
        scale >= 0,
        beta_squared >= 0,
        beta_squared < 1,
        across_scale >= 0,
        across_scale <= beta_squared * scale,
    )


def _integrated_power(scale):
    """The numerator of the integrated power in the Liénard formula."""
    return exact("4/3") * scale


@law(
    when=_radiating_motion,
    over=(_power, _scale, _beta2, _across_scale),
    source=_RADIATION_SOURCE,
    agreement=True,
)
def lienard_integrated_power(power, scale, beta_squared, across_scale):
    """The total retarded radiation flux is Liénard's power, after angular integration.

    The scale is q²a²/(8π ε₀ c³). The transverse correction uses the same scale
    with |cross(v, a)|²/c² in place of a². Certification from the retarded field waits
    on #321 for its full solid-angle integral and the named-law link to that integral.
    """
    return power * (1 - beta_squared) ** 3, _integrated_power(scale - across_scale)


def _nonnegative_scale(power, scale):
    """The flux scale is nonnegative."""
    return scale >= 0


@law(
    when=_nonnegative_scale,
    over=(_power, _scale),
    from_=[(lienard_integrated_power, (_power, _scale, 0, 0))],
    example=[_power == quantity("4 W"), _scale == quantity("3 W")],
    agreement=True,
)
def larmor_at_rest(power, scale):
    """Larmor's instantaneous rest-frame power is 4/3 of the azimuth-integrated flux scale."""
    return power, _integrated_power(scale)


def _add_up_the_flow(charge_, acceleration, speed):
    """Fly 1 km out and add up the flow of energy through 128 patches of equal solid angle.

    The charge moves along x and is pushed along z. Each patch has the radiation field of a moving,
    accelerating charge, E = q n x ((n - b) x a) / (4 pi eps0 c^2 (1 - n . b)^3 r), with b = v / c,
    and the magnetic field B = n x E / c. The energy flows at E x B / mu0. What reaches the sphere
    in a time was sent in a time shorter by the factor 1 - n . b, so each patch counts that much.
    The sum never uses the formula of Larmor, nor the pattern.

    The bounds do not cover the size of the patches. With 4 times as many (32 rings of 16) the
    power moves by 0.15% at most in the range, a third of `within`.
    """
    # A sphere of 1 km, cut into 16 bands of equal height, which have equal area
    # (Archimedes), and each band into 8. So all 128 patches have the same area.
    radius, rings, around = quantity("1 km"), 16, 8

    # The push is along z, and the motion along x, as b, a share of the speed of
    # light.
    push = (0 * acceleration, 0 * acceleration, acceleration)
    beta = (speed / _c, 0 * speed / _c, 0 * speed / _c)

    # The part of the field that is the same in every direction, and the area of
    # one patch.
    patch = 4 * pi * radius**2 / (rings * around)
    total = quantity("0 W")
    for i in range(rings):
        # The middle of band i, from -1 at the bottom to 1 at the top, and the
        # radius there.
        height = exact(2 * i + 1) / rings - 1
        width = sqrt(1 - height**2)
        for j in range(around):
            turn = 2 * pi * j / around

            # The direction to the middle of the patch, a vector of length 1.
            n = (width * cos(turn), width * sin(turn), height)

            # 1 - n . b is how far the charge lags its own light, sent in that
            # direction.
            slant = 1 - _dot(n, beta)

            # The radiation fields there, and the energy that flows out through
            # the patch.
            electric = _acceleration_field(charge_, radius, n, beta, push)
            magnetic = tuple(x / _c for x in _cross(n, electric))
            flow = tuple(x / _mu for x in _cross(electric, magnetic))
            total += _dot(flow, n) * patch * slant
    return total


def _larmor(charge_, acceleration):
    """Larmor's power, q^2 a^2 / (6 pi eps0 c^3), for a charge at rest or very slow."""
    scale = charge_**2 * acceleration**2 / (8 * pi * _eps * _c**3)
    return _integrated_power(scale)


def _slow_charge(charge_, acceleration, speed):
    """The charge moves at under a fortieth of the speed of light."""
    return abs(speed) * 40 < _c


@reduction(
    of=_add_up_the_flow,
    when=_slow_charge,
    tried=[
        # A charge at rest, a slow one, and one just under a fortieth of c.
        (_e, quantity("1e20 m/s^2"), quantity("0 m/s")),
        (-3 * _e, quantity("5e18 m/s^2"), quantity("1e6 m/s")),
        (_e, quantity("1e20 m/s^2"), quantity("7.4e6 m/s")),
    ],
    within=exact("0.005"),
)
def larmor_power(charge_, acceleration, speed):
    """The power that a slow charge radiates while it accelerates, q^2 a^2 / (6 pi eps0 c^3).

    The speed does not enter. It only sets the range: at a fortieth of c the power is already
    0.13% above this (pushed across the motion) or 0.19% (along it), and at c / 10 it is 2% or 3%.
    """
    return _larmor(charge_, acceleration)


def _slow(power, charge_, acceleration, speed):
    """The charge moves at under a fortieth of the speed of light."""
    return abs(speed) * 40 < _c


@law(
    when=_slow,
    source=(
        "David Tong, Electromagnetism lecture notes, §6.2.2, Power Radiated: Larmor "
        "Formula, https://davidtong.org/teaching/electromagnetism/. The proof of the "
        "slow-speed bound from the relativistic power waits on tinyhumansai/totum#321."
    ),
)
def larmor(power, charge_, acceleration, speed):
    """A slow charge radiates the power q²a²/(6π ε₀ c³), to 1%, however it is pushed.

    The rest-frame power is certified by larmor_at_rest. A named-law proof of the
    slow-speed bound from the full relativistic angular integral waits on #321.
    """
    formula = larmor_power(charge_, acceleration, speed)
    return abs(power - formula) < formula / 100


def lienard_power(charge_, velocity, acceleration):
    """The power of a charge at any speed, from its velocity and acceleration as (x, y, z).

    Pushing along the motion radiates gamma^6 times Larmor, and pushing across it gamma^4 times.
    """
    _three("velocity", velocity)
    _three("acceleration", acceleration)

    beta_squared = _dot(velocity, velocity) / _c**2
    if not beta_squared < 1:
        raise ChemError("the speed must be below the speed of light")
    # Factor the velocity-cross-acceleration subtraction before evaluating it.
    # For a transverse push the unfactored terms nearly cancel at high gamma.
    gap = 1 - beta_squared
    along = _dot(velocity, acceleration) / _c
    proper_squared = _dot(acceleration, acceleration) / gap**2 + along**2 / gap**3
    return _integrated_power(charge_**2 * proper_squared / (8 * pi * _eps * _c**3))


def _slower_than_light(power, charge_, velocity, acceleration):
    """The velocity is below the speed of light, and it and the acceleration have three
    components.
    """
    _three("velocity", velocity)
    _three("acceleration", acceleration)
    return _dot(velocity, velocity) < _c**2


@law(
    when=_slower_than_light,
    source=(
        "David Tong, Electromagnetism lecture notes, §6.4.5, Bremsstrahlung, Cyclotron "
        "and Synchrotron Radiation, https://davidtong.org/teaching/electromagnetism/"
    ),
)
def lienard(power, charge_, velocity, acceleration):
    """The power is q^2 gamma^6 (a^2 - (v x a)^2 / c^2) / (6 pi eps0 c^3), at any speed below c."""
    return agrees(power, lienard_power(charge_, velocity, acceleration))


def pattern(charge_, acceleration, angle):
    """The power sent into each steradian, at an angle from the line of the acceleration."""
    # It goes as sin^2: nothing along the push, and most at right angles to it.
    return charge_**2 * acceleration**2 * sin(angle) ** 2 / (16 * pi**2 * _eps * _c**3)


def _spiral_in(radius):
    """Follow a classical hydrogen electron as it radiates, until it is a hundredth as far out.

    At each step the electron circles at the radius where the Coulomb pull gives it the speed
    that Newton demands. It has the energy of that orbit, and the acceleration of Larmor's
    formula sends out power. It loses 1/200 of its energy in the time that takes, and settles in
    the closer orbit that has the energy it still has. The times add up.

    The bounds do not cover the steps, and the error goes with their size: with 1/400 of the
    energy a step the time moves by 0.50%, and by 0.25% more with 1/800, about a quarter of
    `within`. It does not depend on the radius.
    """
    # The Coulomb pull is k e^2 / r^2, and the electron is followed until a
    # hundredth as far out.
    pull, stop, time = _constants.coulomb * _e**2, radius / 100, quantity("0 s")

    # In a circular orbit the energy is half the potential energy:
    # -k e^2 / (2 r).
    energy = -pull / (2 * radius)
    while radius > stop:
        # The pull is the acceleration that Newton asks for, and Larmor's
        # formula gives the power.
        acceleration = pull / (_electron * radius**2)
        power = _larmor(_e, acceleration)

        # Losing 1/200 of the energy takes this long, and leaves the orbit with
        # what is left.
        time -= energy / power / 200
        energy += energy / 200
        radius = -pull / (2 * energy)
    return time


def _wide(radius):
    """The orbit is over 100 classical electron radii wide, so the electron moves under 0.1 c."""
    return middle(radius) > middle(100 * classical_electron_radius)


@reduction(
    of=_spiral_in,
    when=_wide,
    # The Bohr radius of hydrogen, and three times it.
    tried=[_hydrogen.bohr_radius, 3 * _hydrogen.bohr_radius],
    within=exact("0.02"),
)
def fall_time(radius):
    """The time for a classical electron to spiral into the nucleus is r^3 / (4 r_e^2 c).

    Both sides use Larmor's power all the way in. Close to the nucleus the electron is no longer
    slow, so there the true power would be larger: the time is for the slow classical model.
    """
    return radius**3 / (4 * classical_electron_radius**2 * _c)


def radiation_resistance(length, wavelength, shape, pieces=20, angles=40):
    """The resistance that a thin straight antenna shows for the power that it radiates.

    The antenna is cut into `pieces` short wires. `shape` gives the current in each as a share
    of the peak, for a place from -1 (one tip) to 1 (the other). Each wire has the far field of
    a current element, and the fields add with the delay of each wire. The energy that crosses
    a sphere, taken over `angles` rings, is half the resistance times the peak current squared.
    It needs no formula for an antenna, and is good to about a percent. Each wire adds its field
    with the delay of its place, so a current that is not the same at u and -u is counted in full,
    sine part as well as cosine part.

    The bounds do not cover the pieces and rings. For a half-wave dipole 20 pieces and 40 rings
    give 73.20 ohms, 40 pieces 73.11, and 80 pieces 73.09, while more rings change nothing
    (2e-5): the pieces matter, and a piece longer than a fifth of a wavelength is refused.
    """
    _in("m", length=length, wavelength=wavelength)
    _need(length=length, wavelength=wavelength)

    # Pieces and rings must be whole numbers, and each piece short next to the
    # wavelength.
    if not (
        (isinstance(pieces, int) and not isinstance(pieces, bool))
        and (isinstance(angles, int) and not isinstance(angles, bool))
        and pieces >= 1
        and angles >= 1
    ):
        raise ChemError(f"pieces and angles must be whole numbers, 1 or more: {pieces}, {angles}")
    if length / pieces * 5 > wavelength:
        raise ChemError(
            f"each piece must be at most a fifth of a wavelength: {pieces} pieces of "
            f"{length} are longer than that for a wavelength of {wavelength}; use more pieces"
        )

    # k turns a distance into a phase. A short wire of current I and length dl
    # sends the far field Z0 k I dl sin(angle) / (4 pi r), with Z0 the impedance
    # of space.
    k = 2 * pi / wavelength
    strength = impedance_of_space * k / (4 * pi)
    total = quantity("0 V^2")

    # The sky is cut into rings, each at an angle from the line of the antenna.
    for j in range(angles):
        angle = pi * (2 * j + 1) / (2 * angles)

        # The middles of the pieces, from -1 to 1, and the delay of each as a
        # phase.
        places = [exact(2 * i + 1) / pieces - 1 for i in range(pieces)]
        phases = [k * length / 2 * u * cos(angle) for u in places]

        # The fields add as waves: the parts in step, and the parts a quarter
        # turn behind.
        real = sum(shape(u) * cos(phase) for u, phase in zip(places, phases, strict=True))
        imaginary = sum(shape(u) * sin(phase) for u, phase in zip(places, phases, strict=True))

        # r E of all the pieces at 1 A, squared, times the share of the sphere
        # in this ring.
        far = strength * sin(angle) * length / pieces * quantity("1 A")
        total += far**2 * (real**2 + imaginary**2) * sin(angle) * pi / angles

    # Go round the axis (2 pi). The power is R I^2 / 2, and r^2 E^2 / Z0 is the
    # flow, so this is R.
    return 2 * pi * total / impedance_of_space / quantity("1 A") ** 2


def _short(length, wavelength):
    """The antenna is at most a tenth of a wavelength long."""
    return _above_zero(length, wavelength) and length * 10 <= wavelength


def _add_up_a_short_wire(length, wavelength):
    """Add up a wire whose current falls in a straight line from the feed point to each tip."""
    return radiation_resistance(length, wavelength, lambda u: 1 - abs(u))


@reduction(
    of=_add_up_a_short_wire,
    when=_short,
    tried=[(quantity("10 cm"), quantity("1 m")), (quantity("3 cm"), quantity("10 m"))],
    within=exact("0.01"),
)
def short_dipole_resistance(length, wavelength):
    """A short antenna, fed in the middle, has the resistance 20 pi^2 (length / wavelength)^2."""
    return impedance_of_space * pi / 6 * (length / wavelength) ** 2


def dipole_power(moment, turning):
    """The mean power of an electric dipole that swings with peak moment `moment` and `turning`."""
    # Larmor's power at the peak acceleration of the charge, halved: the mean of
    # cos^2 is a half.
    return moment**2 * turning**4 / (12 * pi * _eps * _c**3)


magnetic_dipole_coefficient = _mu / (6 * pi * _c**3)
"""The vacuum coefficient in the power of a changing magnetic dipole, μ₀/(6πc³)."""

_dipole_acceleration_squared = unknown("dipole_acceleration_squared", "A^2 m^4/s^4")
_dipole_coefficient = unknown("magnetic_dipole_coefficient", "W s^4 A^-2 m^-4")
_source_size_ratio = unknown("source_size_over_reduced_wavelength")
_distance_ratio = unknown("reduced_wavelength_over_distance")
_source_speed_ratio = unknown("source_speed_over_c")


def _magnetic_dipole_range(power, acceleration_squared, coefficient, size, distance, speed):
    """The squared dipole acceleration is nonnegative and the vacuum coefficient is positive.
    Source size over reduced wavelength, reduced wavelength over distance, and source speed
    over c are each in [0, 1/40).
    """
    return (
        acceleration_squared >= 0,
        coefficient > 0,
        size >= 0,
        size < exact("1/40"),
        distance >= 0,
        distance < exact("1/40"),
        speed >= 0,
        speed < exact("1/40"),
    )


@law(
    when=_magnetic_dipole_range,
    over=(
        _power,
        _dipole_acceleration_squared,
        _dipole_coefficient,
        _source_size_ratio,
        _distance_ratio,
        _source_speed_ratio,
    ),
    source="Jackson, Classical Electrodynamics, 3rd ed., §9.3",
    agreement=True,
)
def magnetic_dipole_radiation(power, acceleration_squared, coefficient, size, distance, speed):
    """The leading vacuum magnetic-dipole power is μ₀ |m̈|² / (6πc³) at retarded time.

    Pass the squared norm of the second time derivative of the magnetic moment and
    `magnetic_dipole_coefficient`. The coefficient is a parameter so a proof can treat
    the measured permeability as a fixed positive constant. The reduced wavelength is
    λ/(2π). For multiple frequencies, require the ratios to hold for the relevant radiation.
    A distance ratio of zero is the far-zone limit. The law gives the magnetic-dipole
    contribution to the outgoing power. Higher multipoles and near fields are omitted.
    """
    return power, coefficient * acceleration_squared


@theorem
def a_small_current_loop_has_the_magnetic_dipole_power():
    """A sinusoidal circular current loop at ka = 1/100 agrees within one part in 10,000.

    The independent calculation integrates the finite loop's far field from Nikolova,
    Loop Antennas, Eq. (12.23), which comes from the current around the wire.
    https://www.ece.mcmaster.ca/faculty/nikolova/antenna_dload/current_lectures/L12_Loop.pdf
    """
    radius, peak_current = quantity("1 m"), quantity("1 A")
    ka = exact("1/100")
    turning = ka * _c / radius
    peak_moment = peak_current * pi * radius**2
    # The sinusoid's second derivative has mean square equal to half its peak square.
    squared = (peak_moment * turning**2) ** 2 / 2
    power = magnetic_dipole_coefficient * squared

    # The finite loop radiates η π I₀² (ka)²/4 times the integral of
    # J₁(ka sin θ)² sin θ. For x in [0, ka], the alternating series puts J₁(x)
    # between x/2 - x³/16 and that sum plus x⁵/384. Squaring bounds the remainder
    # after x²/4 - x⁴/16 between zero and x⁶/4.
    # The integrals of sin³ θ and sin⁵ θ from 0 to π are 4/3 and 16/15.
    scale = (_mu * _c) * pi * peak_current**2 * ka**4 / 12
    loop_power = scale * (1 - ka**2 / 5)
    remainder = scale * ka**4  # sin⁷ θ is no larger than sin³ θ.
    inputs = (squared, magnetic_dipole_coefficient)
    return (
        magnetic_dipole_radiation(power, *inputs, ka, 0, 0)
        and not magnetic_dipole_radiation(2 * power, *inputs, ka, 0, 0)
        and abs(power - loop_power) + remainder < power / 10000
        and not magnetic_dipole_radiation.applies(power, *inputs, 1, 0, 0)
        and not magnetic_dipole_radiation.applies(power, *inputs, ka, 1, 0)
        and not magnetic_dipole_radiation.applies(power, *inputs, ka, 0, 1)
    )


def thomson_area_from_radiation(field, wavelength):
    """The area within which a free electron scatters light, found from Larmor's formula.

    Light shakes the electron with the push e E cos(w t), so it radiates half of the peak Larmor
    power on average. The area is that power over the intensity of the light.
    """
    _need(field=field, wavelength=wavelength)

    # The peak push e E gives the electron the peak acceleration e E / m.
    shake = _e * field / _electron

    # A plane wave of this field and wavelength, and the electron's peak
    # speed, a / w.
    light = _electromagnetism.plane_wave(field, wavelength)
    speed = shake * wavelength / (2 * pi * _c)

    # Half the peak power is the mean, and over the intensity of the light it is
    # an area.
    return larmor_power(_e, shake, speed) / 2 / _electromagnetism.intensity(light)


def energy_lost_per_turn(charge_, energy, mass_, radius):
    """The energy that a particle in a ring of this radius radiates in one turn (synchrotron).

    The push across the motion is v^2 / radius, which radiates gamma^4 times Larmor's power. A
    turn takes 2 pi radius / v. The `energy` is the total energy, with the rest energy.
    """
    _need(mass_=mass_, radius=radius, energy=energy)
    if middle(energy) <= middle(mass_ * _c**2):
        raise ChemError(
            f"the energy includes the rest energy and the particle must move, so it must be "
            f"above m c^2: it is {energy}"
        )

    # gamma is the total energy over the rest energy, and it gives the speed.
    stretch = energy / (mass_ * _c**2)
    speed = _c * sqrt(1 - 1 / stretch**2)

    # Larmor times gamma^4, with a = v^2 / R, for the time of one turn,
    # 2 pi R / v.
    return charge_**2 * stretch**4 * speed**3 / (3 * _eps * radius * _c**3)


# A gigaelectronvolt, a push of 1e20 m/s^2 for several cases, and no speed or
# push.
_GEV = quantity("1 GeV")
_push = quantity("1e20 m/s^2")
_none, _no_push = quantity("0 m/s"), quantity("0 m/s^2")
_ring = quantity("3026 m")  # The effective bending radius of LEP, CERN-PH-EP/2004-030, 2.1.


@theorem
def only_a_slow_charge_obeys_larmor():
    """At 0.6 c a push across the path radiates (5/4)^4 times Larmor's power, along it (5/4)^6."""
    slow = larmor_power(_e, _push, _none)

    # At 0.6 c, gamma is 5/4.
    quick = _c * exact("3/5")
    across = lienard_power(_e, (quick, _none, _none), (_no_push, _push, _no_push))
    along = lienard_power(_e, (quick, _none, _none), (_push, _no_push, _no_push))
    return (
        # Larmor holds for a slow charge, and is refused at 0.6 c, where it is
        # over half out.
        larmor(slow, _e, _push, quantity("1 m/s"))
        and not larmor(2 * slow, _e, _push, quantity("1 m/s"))
        and not larmor.applies(across, _e, _push, quick)
        and not larmor_power.applies(_e, _push, quick)
        and larmor_power.gap(_e, _push, quick) > exact("1/2")
        and larmor_power.applies(_e, _push, _c / 50)
        and agrees(across / slow, exact("625/256"))
        and agrees(along / slow, exact("15625/4096"))
        and not lienard(slow, _e, (quick, _none, _none), (_no_push, _push, _no_push))
    )


@theorem
def no_charge_moves_as_fast_as_light_in_lienards_law():
    """At the speed of light, and faster, the law is refused, and not found to fail."""
    push = (_no_push, _push, _no_push)
    quick = (_c * exact("3/5"), _none, _none)
    power = lienard_power(_e, quick, push)
    return lienard.applies(power, _e, quick, push) and not any(
        lienard.applies(power, _e, (speed, _none, _none), push) for speed in (_c, 2 * _c)
    )


@theorem
def a_charge_radiates_what_it_would_at_rest_with_its_proper_acceleration():
    """Larmor's formula holds in the frame of the charge, and all frames agree on the power.

    The acceleration there is found from gamma^4 a^2 + gamma^6 (v . a)^2 / c^2.
    """
    # A charge at sqrt(0.4) c, about 0.63 c, pushed partly along its motion.
    velocity = (_c * exact("3/5"), _c * exact("1/5"), _none)
    push = (quantity("3e19 m/s^2"), quantity("4e19 m/s^2"), _no_push)
    stretch = _spacetime.gamma(sqrt(_dot(velocity, velocity)))
    along = _dot(velocity, push)
    proper = sqrt(stretch**4 * _dot(push, push) + stretch**6 * along**2 / _c**2)
    return agrees(lienard_power(_e, velocity, push), larmor_power(_e, proper, _none))


@theorem
def the_pattern_adds_up_to_larmors_power():
    """Nothing goes along the push, and most goes across it, in a doughnut around it."""
    # The integral of sin^3 from 0 to pi, and going round the push gives 2 pi.
    wedge = _calculus.integral(lambda x: _calculus.sine(x) ** 3, exact(0), pi)
    total = 2 * pi * wedge * pattern(_e, _push, pi / 2)
    return (
        agrees(total, larmor_power(_e, _push, _none))
        and agrees(pattern(_e, _push, exact(0)), quantity("0 W"))
        and pattern(_e, _push, pi / 4) < pattern(_e, _push, pi / 2)
    )


@theorem
def the_far_field_of_a_swinging_dipole_is_a_light_wave():
    """At right angles and 1 m away, the pattern gives the intensity of a plane wave."""
    # A charge e that swings 1 nm, in light of 500 nm, looked at from 1 m.
    moment, wavelength, far = _e * quantity("1 nm"), quantity("500 nm"), quantity("1 m")

    # w = 2 pi c / wavelength, and a swing of 1 nm at that rate has the
    # peak push w^2 x 1 nm.
    turning = 2 * pi * _c / wavelength
    shake = turning**2 * quantity("1 nm")

    # The peak far field at right angles to the swing, e a / (4 pi eps0 c^2 r).
    field = _e * shake / (4 * pi * _eps * _c**2 * far)
    wave = _electromagnetism.plane_wave(field, wavelength)
    return agrees(
        pattern(_e, shake, pi / 2) / 2 / far**2, _electromagnetism.intensity(wave)
    ) and agrees(
        dipole_power(moment, turning), larmor_power(_e, shake, turning * quantity("1 nm")) / 2
    )


@theorem
def a_half_wave_antenna_has_73_ohms():
    """Fitzpatrick, Classical Electromagnetism, section 9.2, eqs (9.27)-(9.29): 73 ohms.

    The book integrates the power of a cosine current numerically: R = 0.6094 Z0 / pi, with Z0
    the impedance of space, which is 73.1 ohms.

    The sum is done without it. The short-antenna formula fails here: it would give 49 ohms.
    """
    wavelength = quantity("1 m")

    # A half-wave antenna carries a cosine current, largest at the feed and zero
    # at the tips.
    summed = radiation_resistance(wavelength / 2, wavelength, lambda u: cos(pi * u / 2))

    # What the short-antenna formula would say for it.
    short = impedance_of_space * pi / 6 / 4
    return (
        abs(summed - quantity("73.1 ohm")) < quantity("0.3 ohm")
        and abs(short - quantity("49 ohm")) < quantity("0.5 ohm")
        and not short_dipole_resistance.applies(wavelength / 2, wavelength)
        and abs(short_dipole_resistance.gap(quantity("10 cm"), wavelength)) < exact("0.01")
    )


@theorem
def a_current_that_leans_to_one_tip_radiates_the_sum_of_its_two_halves():
    """An even current and an odd one send out fields a quarter turn apart, so powers add.

    The cosine current of a half-wave dipole plus a current u times that, which is odd, radiates
    the sum of what each radiates alone: 73.20 and 1.24 ohm make 74.44. A sum of only the cosine
    parts of the fields would drop the odd part, and give 73.20 ohm for the total.
    """
    wavelength = quantity("1 m")
    half = wavelength / 2

    def even(u):
        """A cosine current, the same on both halves."""
        return cos(pi * u / 2)

    def odd(u):
        """The cosine current times u, which flows the other way on one half."""
        return u * cos(pi * u / 2)

    both = radiation_resistance(half, wavelength, lambda u: even(u) + odd(u))
    each = radiation_resistance(half, wavelength, even) + radiation_resistance(
        half, wavelength, odd
    )
    return agrees(both, each) and radiation_resistance(half, wavelength, odd) > quantity("1 ohm")


@theorem
def a_classical_atom_falls_in_16_picoseconds():
    """Olsen and McDonald, Classical Lifetime of a Bohr Atom, eq. 8: 1.6e-11 s for hydrogen.

    Nature disagrees. Hydrogen lasts, so the electron is not a charge that circles and radiates.
    """
    radius = _hydrogen.bohr_radius
    fall = fall_time(radius)

    # The time of one turn of that orbit, at the speed c sqrt(r_e / r).
    period = 2 * pi * radius / (_c * sqrt(classical_electron_radius / radius))
    return (
        # It falls in over 50,000 turns, and the time goes as the cube of the
        # radius.
        abs(fall - quantity("1.6e-11 s")) < quantity("0.05e-11 s")
        and fall / period > 50000
        and not fall_time.applies(10 * classical_electron_radius)
        and agrees(fall_time(3 * radius) / fall, 27)
    )


@theorem
def a_ring_of_electrons_radiates_2_9_gev_a_turn_at_100_gev():
    """CERN-PH-EP/2004-030, section 2.1: LEP lost 2.9 GeV a turn at 100 GeV, in a ring of 3026 m.

    That number was worked out with this formula, and is not a measured loss. Lienard's power
    over one turn must give the same loss as the closed form, at 100 GeV and for a slow electron
    at v = 0.6 c, where a missing factor of (v / c)^2 would show.
    """
    electron_ = _particles.electron.mass

    def by_lienard(energy, radius):
        """The loss in one turn: Lienard's power times the time a turn takes."""
        # The speed from the energy, and the push v^2 / r towards the centre of
        # the ring.
        speed = _c * sqrt(1 - (electron_ * _c**2 / energy) ** 2)
        push = (_no_push, speed**2 / radius, _no_push)
        return lienard_power(_e, (speed, _none, _none), push) * 2 * pi * radius / speed

    lost = energy_lost_per_turn(_e, 100 * _GEV, electron_, _ring)

    # 5/4 of the rest energy is a speed of 0.6 c.
    slow = energy_lost_per_turn(_e, electron_ * _c**2 * exact("5/4"), electron_, quantity("1 m"))
    return (
        agrees(lost, by_lienard(100 * _GEV, _ring))
        and abs(lost - quantity("2.9 GeV")) < _GEV / 20
        and agrees(slow, by_lienard(electron_ * _c**2 * exact("5/4"), quantity("1 m")))
    )


@theorem
def a_shaken_electron_scatters_the_thomson_area():
    """CODATA 2022 lists 6.6524587051(62)e-29 m^2, which it works out from the electron radius.

    That is a calculated value and not a measurement, so it checks the arithmetic and the
    constants, and not nature. A measured Thomson area is not used here.

    Any colour and strength gives the same area. For hard light that is too large: see the
    smaller area of Klein and Nishina in `photon_scattering`.
    """
    # Two colours and strengths of light, to show that the area depends on
    # neither.
    here = thomson_area_from_radiation(quantity("100 V/m"), quantity("500 nm"))
    other = thomson_area_from_radiation(quantity("3 V/m"), quantity("2 um"))
    published = middle(_constants.thomson_cross_section_codata)

    # The area of Klein and Nishina at 6 keV and at 10 MeV, as a share of
    # Thomson's.
    soft = _photon_scattering.scattering_area(quantity("6 keV")) / here
    hard = _photon_scattering.scattering_area(quantity("10 MeV")) / here
    return (
        agrees(here, other)
        and agrees(here, published)
        and agrees(here, _electrodynamics.thomson_area)
        and exact("0.97") < soft < exact("0.98")
        and hard < exact("0.08")
    )


@theorem
def a_speed_a_charge_or_an_antenna_that_makes_no_sense_is_refused():
    """A charge faster than 1/40 of c in either direction, a radius that is too small, and an
    antenna of no length are outside the ranges. Three components are needed for a vector."""
    return (
        not larmor_power.applies(_e, _push, -_c)
        and not larmor_power.applies(_e, _push, -_c / 20)
        and larmor_power.applies(_e, _push, -_c / 50)
        and not larmor.applies(0 * quantity("1 W"), _e, _push, -2 * _c)
        and not fall_time.applies(-_hydrogen.bohr_radius)
        and not fall_time.applies(0 * _hydrogen.bohr_radius)
        and not short_dipole_resistance.applies(quantity("-1 cm"), quantity("1 m"))
        and not short_dipole_resistance.applies(quantity("1 cm"), 0 * quantity("1 m"))
        and short_dipole_resistance.applies(quantity("1 cm"), quantity("1 m"))
    )


def _cherenkov_range(cosine, index, beta):
    """The phase index exceeds one and the particle is subluminal but faster than the wave."""
    return not isinstance(cosine, bool) and index > 1 and 0 < beta < 1 and index * beta > 1


@law(
    when=_cherenkov_range,
    source=("Wikipedia, Cherenkov radiation, https://en.wikipedia.org/wiki/Cherenkov_radiation"),
)
def cherenkov_angle(cosine, index, beta):
    """The Cherenkov cone has cos θ = 1/(nβ) in a homogeneous transparent dielectric.

    Use the phase index at the observed wavelength and uniform rectilinear motion.
    Successive emissions arrive in phase when the projected particle speed along the
    ray equals the phase speed. Certification from the dielectric wave equation
    waits on #321 for a proof of the coherent far-field limit.
    """
    return agrees(cosine * index * beta, 1)


def _cherenkov_index(threshold, index):
    """The phase index exceeds one."""
    return not isinstance(threshold, bool) and index > 1


@law(
    when=_cherenkov_index,
    source=(
        "Wikipedia, Cherenkov radiation, "
        "https://en.wikipedia.org/wiki/Cherenkov_radiation (threshold velocity)"
    ),
)
def cherenkov_onset(threshold, index):
    """The lower endpoint of particle speeds that form a cone, in units of c, is 1/n.

    At the endpoint the cone collapses to the forward direction. Certification waits
    on #321 for taking the endpoint of the phase-matching range as a named law.
    """
    return agrees(threshold * index, 1)


def cherenkov_threshold(index):
    """Return the threshold speed as a fraction of c at the given phase index."""
    if not cherenkov_onset.applies(0, index):
        raise ChemError("the Cherenkov phase index must exceed one")
    return exact(1) / index


def _synchrotron_range(turning, gamma, radius):
    """The curvature radius is positive and the Lorentz factor is at least ten."""
    return radius > 0 * radius and gamma >= 10


@law(when=_synchrotron_range)
def synchrotron_critical_frequency(turning, gamma, radius):
    """The leading ultrarelativistic critical angular frequency is 3 c gamma³/(2 radius).

    Use classical emission in vacuum, locally circular motion, and negligible
    photon recoil. At gamma ≥ 10 the speed differs from c by at most 0.51%. This is
    the characteristic frequency of the asymptotic spectrum, in rad/s.
    Certification from the retarded field waits on #321 for its Fourier
    integral and the ultrarelativistic asymptotic expansion.
    """
    return agrees(2 * radius * turning, 3 * _c * gamma**3)


def _slow_reaction(force, charge_, mass_, jerk, speed, timescale):
    """Mass is positive, speed is below c/40, and the driving time exceeds 100 reaction times."""
    reaction_time = (
        2 * _constants.coulomb * charge_**2 / (3 * mass_ * _c**3) if mass_ > 0 * mass_ else 0
    )
    return mass_ > 0 * mass_ and 40 * abs(speed) < _c and timescale > 100 * reaction_time


@law(
    when=_slow_reaction,
    source=(
        "Wikipedia, Abraham-Lorentz force, "
        "https://en.wikipedia.org/wiki/Abraham%E2%80%93Lorentz_force"
    ),
)
def abraham_lorentz(force, charge_, mass_, jerk, speed, timescale):
    """One component of the leading classical self-force is q²/(6π ε₀ c³) times jerk.

    Supply a smooth prescribed nonrelativistic trajectory and its shortest driving
    timescale. The point-particle formula uses the physical (renormalized) mass.
    The force is evaluated on that trajectory. Certification from the potentials
    waits on #321 for the near-source limit and the subtraction of the singular
    self-field.
    """
    return agrees(3 * _c**3 * force, 2 * _constants.coulomb * charge_**2 * jerk)


@theorem
def synchrotron_frequency_and_self_force_depend_on_curvature_and_jerk():
    """Doubling the radius halves the critical frequency, and constant acceleration has no jerk."""
    radius = quantity("3 m")
    gamma = 20
    frequency = _c * gamma**3 / (2 * quantity("1 m"))
    mass_ = _particles.electron.mass
    time = quantity("1 ns")
    jerk = quantity("1e20 m/s^3")
    force = _constants.coulomb * _e**2 * jerk * 2 / (3 * _c**3)
    return (
        synchrotron_critical_frequency(frequency, gamma, radius)
        and synchrotron_critical_frequency(frequency / 2, gamma, 2 * radius)
        and not synchrotron_critical_frequency.applies(frequency, 2, radius)
        and abraham_lorentz(force, _e, mass_, jerk, _none, time)
        and abraham_lorentz(0 * force, _e, mass_, 0 * jerk, _none, time)
        and not abraham_lorentz.applies(force, _e, mass_, jerk, _c / 10, time)
        and not abraham_lorentz.applies(force, _e, mass_, jerk, _none, 0 * time)
    )


@theorem
def the_water_cone_is_near_the_phototube_opening_angle():
    """The Super-K electron-event fit is 2.17 to 2.29 degrees wider than the model cone.

    Malek, Super-Kamiokande thesis, Fig. 5.16A, fitted combinations of three hit
    phototubes and found a mean of 44.08 degrees. The bound covers the rounding
    of the displayed mean. The optical input is the separate Daimon and Masumura
    prism measurement at 404.77 nm and 19 °C. A representative beta of 0.9999
    and that single wavelength give 41.8 to 41.9 degrees. The event was broadband,
    and the reconstructed opening angle includes track scattering and detector effects.
    """
    angle = measured(
        "44.080(2)",
        "malek-super-k",
    )
    index = measured("1.343205(1)", "daimon-masumura-2007")
    beta = exact("0.9999")
    predicted = 1 / (index * beta)
    return (
        cherenkov_angle(predicted, index, beta)
        and cos(exact("41.9") * pi / 180) < predicted < cos(exact("41.8") * pi / 180)
        and exact("2.17") < angle - exact("41.9")
        and angle - exact("41.8") < exact("2.29")
        and cherenkov_onset(cherenkov_threshold(index), index)
        and not cherenkov_onset.applies(1, 1)
        and not cherenkov_angle.applies(1, index, exact("0.7"))
    )


@theorem
def retarded_fields_reduce_to_coulomb_with_no_motion():
    """At rest the scalar potential and radial electric field reduce to Coulomb's expressions."""
    radius = quantity("2 m")
    displacement = (radius, 0 * radius, 0 * radius)
    still = (_none,) * 3
    voltage, vector = retarded_potentials(_e, displacement, still)
    electric, magnetic = retarded_fields(_e, displacement, still, (_no_push,) * 3)
    return (
        lienard_wiechert(voltage, vector, _e, displacement, still)
        and lienard_wiechert_fields(electric, magnetic, _e, displacement, still, (_no_push,) * 3)
        and agrees(electric[0], voltage / radius)
        and not lienard_wiechert.applies(voltage, vector, _e, displacement, (_c, _none, _none))
        and not lienard_wiechert_fields.applies(
            electric, magnetic, _e, (0 * radius,) * 3, still, (_no_push,) * 3
        )
    )


@theorem
def the_lienard_integral_gives_larmor_at_rest():
    """The exact rest limit gives 4 W for a flux scale of 3 W, and zero at zero scale."""
    scale, power = quantity("3 W"), quantity("4 W")
    zero = quantity("0 W")
    return (
        lienard_integrated_power(power, scale, 0, zero)
        and larmor_at_rest(power, scale)
        and larmor_at_rest(zero, zero)
        and not lienard_integrated_power.applies(power, scale, 1, zero)
        and not larmor_at_rest.applies(power, -scale)
    )


@theorem
def the_rest_frame_flux_integral_has_the_larmor_factor():
    """The polar cosine ranges from -1 to 1, and the azimuth is already integrated."""
    cosine = unknown("polar_cosine")
    primitive = _scale * (cosine - cosine**3 / 3)
    rates = [(cosine, 1)]
    return show(change(primitive, rates) == _scale * (1 - cosine**2)) and show(
        integral(primitive, rates, by=cosine, start=-1, end=1) == _integrated_power(_scale)
    )


_SYNCHROTRON_SOURCE = (
    "Rybicki and Lightman, Radiative Processes in Astrophysics (Wiley, 1979), section 6.1,"
    " eqs. 6.5-6.7b"
)


def _lorentz_factor(gamma):
    """Refuse a Lorentz factor below one."""
    if not gamma >= 1:
        raise ChemError(f"the Lorentz factor must be at least one: it is {gamma}")


def synchrotron_mean_power(gamma, field):
    """The power an electron radiates in a magnetic field, averaged over its pitch angle.

    It is (4/3) sigma_T c beta^2 gamma^2 U_B, where sigma_T is the Thomson area and
    U_B = B^2 / (2 mu0) is the energy per volume of the field. beta^2 gamma^2 is gamma^2 - 1.
    """
    _lorentz_factor(gamma)
    _need(field=field)
    _in("T", field=field)
    density = _electromagnetism.energy_density(quantity("0 V/m"), field)
    return exact("4/3") * _electrodynamics.thomson_area * _c * (gamma**2 - 1) * density


def _electron_in_a_field(power, gamma, field):
    """The Lorentz factor is at least one and the field is above zero."""
    return not isinstance(gamma, bool) and gamma >= 1 and field > 0 * field


@law(when=_electron_in_a_field, source=_SYNCHROTRON_SOURCE)
def synchrotron_power(power, gamma, field):
    """An electron whose pitch angles are spread evenly radiates (4/3) sigma_T c beta^2 gamma^2 U_B.

    At one pitch angle alpha the power is (2/3) r_e^2 c beta^2 gamma^2 B^2 sin^2 alpha in the
    book's units (eq. 6.5b), Lienard's power for a push across the motion. The mean of sin^2 alpha
    over all directions is 2/3 (eq. 6.6). It holds at any speed below that of light, for a classical
    electron that loses little of its energy in one turn and to one photon. A proof from `lienard`
    waits on the prover for the mean over directions: the theorem
    `an_electron_in_a_field_radiates_two_thirds_of_lienards_power_across_it` checks it by number.
    """
    return agrees(power, synchrotron_mean_power(gamma, field))


def synchrotron_cooling_time(gamma, field_across):
    """The time an ultrarelativistic electron takes to radiate half its energy, 1 / (A gamma).

    With the part of the field across the motion B_perp = B sin(alpha) held fixed, the electron
    loses its energy as d gamma / dt = -A gamma^2, with A = e^4 B_perp^2 / (6 pi eps0 m^3 c^3) in SI
    units. That is the energy gamma m c^2 over the power it radiates now.
    """
    _lorentz_factor(gamma)
    _need(field_across=field_across)
    _in("T", field_across=field_across)
    rate = _e**4 * field_across**2 / (6 * pi * _eps * _electron**3 * _c**3)
    return 1 / (rate * gamma)


def _ultrarelativistic(time, gamma, field_across):
    """The Lorentz factor is at least ten and the field across the motion is above zero."""
    return not isinstance(gamma, bool) and gamma >= 10 and field_across > 0 * field_across


@law(
    when=_ultrarelativistic,
    source=(
        "Rybicki and Lightman, Radiative Processes in Astrophysics (Wiley, 1979), Problem 6.1,"
        " from eq. 6.5b"
    ),
)
def synchrotron_cooling(time, gamma, field_across):
    """An electron loses half its energy in 1 / (A gamma0), and gamma = gamma0 / (1 + A gamma0 t).

    A is e^4 B_perp^2 / (6 pi eps0 m^3 c^3): 5.1e8 s / (gamma0 B_perp^2) with B_perp in gauss. The
    pitch angle stays fixed and nothing feeds the electron energy. It takes beta as 1: the
    loss is truly A (gamma^2 - 1), which at gamma = 10 makes the half time 2.4% longer, and less
    above.
    """
    return agrees(time, synchrotron_cooling_time(gamma, field_across))


def _broad_power_law(index, electron_index):
    """The electron index p is above 1/3."""
    return not isinstance(electron_index, bool) and electron_index > exact("1/3")


@law(
    when=_broad_power_law,
    source=(
        "Rybicki and Lightman, Radiative Processes in Astrophysics (Wiley, 1979), section 6.3,"
        " eq. 6.22b; the range from eqs. 6.34a and 6.36"
    ),
)
def synchrotron_spectral_index(index, electron_index):
    """Electrons with N(gamma) ~ gamma^-p radiate a power that falls as nu^-s, with s = (p - 1)/2.

    It needs the electrons to span energies wide enough that their own limits leave the spectrum
    alone, which this law does not check. Below p = 1/3 the sum over energies diverges: the
    spectrum of one electron rises as x^(1/3) at low frequency (eq. 6.34a), and Gamma(p/4 - 1/12)
    of eq. 6.36 is infinite at p = 1/3. Losses steepen the spectrum, which this does not follow.
    """
    return agrees(2 * index, electron_index - 1)


@theorem
def an_electron_in_a_field_radiates_two_thirds_of_lienards_power_across_it():
    """The power averaged over pitch angles is 2/3 of Lienard's for a field across the motion.

    The push across the motion is e v B / (gamma m), from the Lorentz force. Lienard's power for
    it does not use the Thomson area, and the 2/3 is the mean of sin^2 over all directions, found
    by adding up sin^3 from 0 to pi.
    """
    field = quantity("1 uT")
    gamma = 1000
    speed = _c * sqrt(1 - exact(1) / gamma**2)
    push = _e * speed * field / (gamma * _electron)
    across = lienard_power(_e, (speed, _none, _none), (_no_push, push, _no_push))
    mean_square = _calculus.integral(lambda x: _calculus.sine(x) ** 3, exact(0), pi) / 2
    slow = synchrotron_mean_power(exact("5/4"), field)
    slow_speed = _c * exact("3/5")
    slow_push = _e * slow_speed * field / (exact("5/4") * _electron)
    slow_across = lienard_power(_e, (slow_speed, _none, _none), (_no_push, slow_push, _no_push))
    return (
        agrees(mean_square, exact("2/3"))
        and agrees(synchrotron_mean_power(gamma, field), mean_square * across)
        and agrees(slow, slow_across * exact("2/3"))
        and synchrotron_power(slow, exact("5/4"), field)
        and not synchrotron_power(2 * slow, exact("5/4"), field)
        and agrees(synchrotron_mean_power(1, field), quantity("0 W"))
        and not synchrotron_power.applies(slow, exact("1/2"), field)
        and not synchrotron_power.applies(slow, exact("5/4"), -field)
    )


@theorem
def an_electron_in_one_gauss_loses_half_its_energy_in_5_1e8_seconds_over_gamma():
    """Rybicki and Lightman, Problem 6.1: t_half = 5.1e8 / (gamma0 B_perp^2) s, B_perp in gauss.

    The book works that number out from the same formula, so it checks the units and constants,
    and not nature. The cooling time is also gamma m c^2 over the power at a pitch angle of 90
    degrees, which is 3/2 of the mean over pitch angles.
    """
    gauss = quantity("1e-4 T")
    gamma = 1000
    time = synchrotron_cooling_time(gamma, gauss)
    energy = gamma * _electron * _c**2
    mean = synchrotron_mean_power(gamma, gauss)
    return (
        abs(time * gamma - quantity("5.1e8 s")) < quantity("0.1e8 s")
        and agrees(synchrotron_cooling_time(gamma, 2 * gauss), time / 4)
        and agrees(synchrotron_cooling_time(2 * gamma, gauss), time / 2)
        and abs(energy / (time * mean) - exact("3/2")) < exact("1e-5")
        and synchrotron_cooling(time, gamma, gauss)
        and not synchrotron_cooling(2 * time, gamma, gauss)
        and synchrotron_cooling.applies(time, 10, gauss)
        and not synchrotron_cooling.applies(time, 9, gauss)
        and not synchrotron_cooling.applies(time, gamma, 0 * gauss)
    )


@theorem
def an_electron_loses_energy_as_one_over_one_plus_a_gamma_t():
    """gamma0 / (1 + A gamma0 t) has d gamma / dt = -A gamma^2.

    It is half of gamma0 at t = 1 / (A gamma0).
    """
    start = unknown("initial_lorentz_factor")
    rate = unknown("loss_rate", "s^-1")
    time = unknown("time", "s")
    with given(start >= 10, rate > 0, time >= 0):
        lorentz = start / (1 + rate * start * time)
        return show(change(lorentz, [(time, 1)]) == -rate * lorentz**2) and show(
            start / (1 + rate * start / (rate * start)) == start / 2
        )


@theorem
def electrons_of_index_p_radiate_a_spectrum_of_index_p_minus_one_over_two():
    """p = 3 gives s = 1 and p = 2.4 gives s = 0.7; p of 1/3 and below are outside the range."""
    return (
        synchrotron_spectral_index(1, 3)
        and synchrotron_spectral_index(exact("0.7"), exact("2.4"))
        and not synchrotron_spectral_index(exact("0.7"), 3)
        and synchrotron_spectral_index.applies(exact("-0.3"), exact("0.4"))
        and not synchrotron_spectral_index.applies(exact("-1/3"), exact("1/3"))
        and not synchrotron_spectral_index.applies(-1, -1)
    )


_COMPTON_SOURCE = (
    "Ghisellini, Radiative Processes in High Energy Astrophysics, Lecture Notes in Physics 873"
    " (Springer, 2013), doi:10.1007/978-3-319-00612-3, arXiv:1202.5949, section 5.5, eqs."
    " 5.16, 5.23-5.26 and 5.31-5.37; Rybicki and Lightman, Radiative Processes in Astrophysics"
    " (Wiley, 1979), section 7.2"
)


def _beta_squared(gamma):
    return 1 - 1 / gamma**2


def inverse_compton_power(gamma, radiation):
    """The power an electron loses by scattering light of energy density U_r coming from every
    direction: (4/3) sigma_T c beta^2 gamma^2 U_r, the synchrotron power with U_r for U_B."""
    _lorentz_factor(gamma)
    _need(radiation=radiation)
    _in("J/m^3", radiation=radiation)
    return exact("4/3") * _electrodynamics.thomson_area * _c * (gamma**2 - 1) * radiation


def scattered_power(gamma, radiation):
    """The power in the light an electron scatters: sigma_T c gamma^2 (1 + beta^2 / 3) U_r. Less
    the sigma_T c U_r it takes in, it is the electron's loss."""
    _lorentz_factor(gamma)
    beta2 = _beta_squared(gamma)
    return _electrodynamics.thomson_area * _c * gamma**2 * (1 + beta2 / 3) * radiation


def compton_dominance(radiation, field):
    """U_r / U_B: how much more power an electron gives to scattered light than to synchrotron
    light, the same for every electron in the Thomson regime."""
    _need(radiation=radiation, field=field)
    return radiation / _electromagnetism.energy_density(quantity("0 V/m"), field)


def mean_scattered_energy(gamma, photon_energy):
    """The mean energy of a photon after it scatters off a fast electron, for light from every
    direction: (4/3) gamma^2 epsilon, the loss over the rate of scatterings sigma_T c U_r /
    epsilon, for gamma much above one."""
    _lorentz_factor(gamma)
    return exact("4/3") * gamma**2 * photon_energy


def _thomson_regime(power, gamma, radiation, photon_energy):
    """The Lorentz factor is at least one, the light has energy, and twice gamma times the photon
    energy is below m c^2.

    In the electron's frame a photon has gamma (1 - beta cos psi) times its energy, at most
    gamma (1 + beta), below 2 gamma, times it. While that is below m c^2 the electron hardly
    recoils and the Thomson area holds; above it is the Klein-Nishina regime, where the area
    shrinks and the electron scatters less and cools less."""
    return (
        not isinstance(gamma, bool)
        and gamma >= 1
        and radiation > 0 * radiation
        and photon_energy > 0 * photon_energy
        and 2 * gamma * photon_energy < _electron * _c**2
    )


@law(when=_thomson_regime, source=_COMPTON_SOURCE)
def inverse_compton(power, gamma, radiation, photon_energy):
    """An electron in light from every direction loses (4/3) sigma_T c beta^2 gamma^2 U_r.

    It is the rate of scatterings times the energy each one gives: as in synchrotron loss with
    U_B, so the two powers stand as U_r to U_B."""
    return agrees(power, inverse_compton_power(gamma, radiation))


@theorem
def the_electron_loses_what_it_scatters_less_what_it_takes_in():
    """gamma^2 (1 + beta^2 / 3) - 1 = (4/3) gamma^2 beta^2 for every speed below light, with
    gamma^2 = 1 / (1 - beta^2): the scattered power less the power taken in is the loss. And a
    head-on photon, sent back along the motion, leaves with (1 + beta) / (1 - beta) =
    gamma^2 (1 + beta)^2 times its energy, near 4 gamma^2; one caught from behind, the inverse."""
    beta = unknown("beta")
    with given(beta > 0, beta < 1, example=[beta == exact("3/5")]):
        gamma2 = 1 / (1 - beta**2)
        return show(gamma2 * (1 + beta**2 / 3) - 1 == exact("4/3") * gamma2 * beta**2) and show(
            (1 + beta) / (1 - beta) == gamma2 * (1 + beta) ** 2
        )


@theorem
def light_and_a_field_of_the_same_energy_density_take_the_same_power():
    """With U_r = U_B the electron loses as much to scattering as to synchrotron light, at any
    gamma; at ten times U_B, ten times as much. The scattered power is the loss plus sigma_T c U_r,
    and the mean photon leaves with 4/3 gamma^2 of its energy."""
    field = quantity("1 uT")
    density = _electromagnetism.energy_density(quantity("0 V/m"), field)
    gamma = exact("5/4")
    eV = quantity("1 eV")
    loss = inverse_compton_power(gamma, density)
    taken = _electrodynamics.thomson_area * _c * density
    return (
        agrees(loss, synchrotron_mean_power(gamma, field))
        and agrees(
            inverse_compton_power(1000, 10 * density), 10 * synchrotron_mean_power(1000, field)
        )
        and agrees(compton_dominance(10 * density, field), 10)
        and agrees(scattered_power(gamma, density) - taken, loss)
        and mean_scattered_energy(1000, eV) == exact("4/3") * 10**6 * eV
        and inverse_compton(loss, gamma, density, eV)
        and not inverse_compton(2 * loss, gamma, density, eV)
    )


@theorem
def electrons_falling_into_a_bowl_of_light_lose_seven_times_more_than_those_rising():
    """Light from one half of the sky only: an electron flying into it meets photons head on.
    The losses go as the mean of (1 - beta mu)^2 over the half it faces, 1 + beta + beta^2 / 3
    against 1 - beta + beta^2 / 3 for the half behind; at beta = 3/5 that is 43/13, and near
    the speed of light, 7 (Ghisellini, eq. 5.36)."""

    def ratio(beta):
        down = _calculus.integral(lambda mu: (1 - beta * mu) ** 2, exact(-1), exact(0))
        up = _calculus.integral(lambda mu: (1 - beta * mu) ** 2, exact(0), exact(1))
        return down / up

    return agrees(ratio(exact("3/5")), exact("43/13")) and agrees(ratio(exact(1)), exact(7))


@theorem
def the_cosmic_background_matches_a_field_of_3_2_microgauss():
    """The light left from the big bang, at Fixsen's 2.7255(6) K, holds 4 sigma T^4 / c =
    4.2e-14 J/m^3, 0.26 eV per cubic centimetre. A field of 3.24 microgauss holds as much, so in a
    weaker field a fast electron loses more to the background than to synchrotron light. That is
    worked out from the temperature, so it checks the arithmetic. An electron of gamma = 1000
    scatters these photons in the Thomson regime; one of gamma = 10^6 meeting 2 eV starlight is
    in the Klein-Nishina regime and is refused."""
    temperature = _expansion.background_temperature
    background = 4 * _constants.stefan_boltzmann * temperature**4 / _c
    field = sqrt(2 * _mu * background)
    eV = quantity("1 eV")
    warm_photon = 3 * _constants.boltzmann * temperature
    loss = inverse_compton_power(1000, background)
    return (
        quantity("4.16e-14 J/m^3") < background < quantity("4.19e-14 J/m^3")
        and quantity("0.259 eV/cm^3") < background < quantity("0.263 eV/cm^3")
        and quantity("3.23e-10 T") < field < quantity("3.25e-10 T")
        and agrees(compton_dominance(background, field), 1)
        and agrees(compton_dominance(background, field / 10), 100)
        and inverse_compton(loss, 1000, background, warm_photon)
        and not inverse_compton.applies(loss, 10**6, background, 2 * eV)
    )


# A radio source that absorbs its own synchrotron light, and how bright it can be.
_SELF_ABSORPTION = (
    "Kellermann and Pauliny-Toth, The spectra of opaque radio sources, ApJ 155, L71 (1969),"
    " doi:10.1086/180305, as quoted in Singal, Maximum brightness temperature of an incoherent"
    " synchrotron source: inverse Compton limit - a misnomer, ApJ 703, L109 (2009),"
    " doi:10.1088/0004-637X/703/2/L109, arXiv:0909.1925, eqs. 2, 8 and 16"
)
_k = _constants.boltzmann
_GHZ = quantity("1 GHz")
_KP_TEMPERATURE = sqrt(exact(10)) * quantity("1e11 K")  # 10^11.5 K, where the losses match


def brightness_temperature(intensity, frequency):
    """T_b = c^2 I / (2 k nu^2): the heat a black body would need to be this bright (eq. 2).

    `intensity` is power per area, per hertz and per steradian (W m^-2 Hz^-1 sr^-1), and the
    form is Rayleigh and Jeans', for h nu far below k T.
    """
    _in("W m^-2 Hz^-1", intensity=intensity)
    _need(intensity=intensity, frequency=frequency)
    return _c**2 * intensity / (2 * _k * frequency**2)


def compton_to_synchrotron(frequency, temperature):
    """P_c / P_s = x (1 + x), x = (nu_m / GHz) (T_m / 10^11.5 K)^5 (eq. 16).

    The electrons that make a self-absorbed source's light scatter that light up again; the
    1 is one scattering and x the second. Here nu_m is the turnover and T_m its brightness
    temperature.
    """
    _in("Hz", frequency=frequency)
    _in("K", temperature=temperature)
    _need(frequency=frequency, temperature=temperature)
    once = frequency / _GHZ * (temperature / _KP_TEMPERATURE) ** 5
    return once * (1 + once)


def _a_self_absorbed_source(ratio, frequency, temperature):
    """The turnover frequency and the brightness temperature there are above zero, and the
    ratio of losses is a plain number."""
    try:
        _in("Hz", frequency=frequency)
        _in("K", temperature=temperature)
    except ChemError:
        return False
    plain = isinstance(ratio, int | type(exact(1))) or (
        isinstance(ratio, Quantity) and ratio.dimension == pi.dimension
    )
    return not isinstance(ratio, bool) and plain and _above_zero(frequency, temperature)


@law(when=_a_self_absorbed_source, source=_SELF_ABSORPTION)
def brightness_temperature_limit(ratio, frequency, temperature):
    """A self-absorbed source loses x (1 + x) as much to inverse Compton as to synchrotron light.

    The turnover frequency and the brightness temperature there are above zero, and the
    ratio of losses is a plain number. Below its turnover nu_m the source is opaque to its own
    light and its intensity rises as nu^(5/2) (eq. 8). The turnover fixes the field, which falls
    as T_m^-2, so its energy density falls as T_m^-4 (eqs. 3 and 4), while the energy density
    of the light grows with T_m: the ratio of the two losses, W_photons / W_field, goes as the
    fifth power of T_m. It is 1 near 10^11.5 K at 1 GHz, and above 10^12 K the electrons cool
    in a flash: no incoherent source stays brighter for long. An estimate, for a uniform
    source; Singal argues the bound seen is set by equipartition rather than by the losses.
    """
    return agrees(ratio, compton_to_synchrotron(frequency, temperature))


@theorem
def rayleigh_and_jeans_put_the_peak_intensity_at_3_07e_37_t_nu_squared():
    """In cgs units I_m = 2 k T_m nu_m^2 / c^2 = 3.07e-37 T_m nu_m^2 erg s^-1 cm^-2 Hz^-1 sr^-1.

    So a source of 3.07e-11 W m^-2 Hz^-1 sr^-1 at 1 GHz is at 1e11 K, to 0.1%.
    """
    cgs = quantity("1e-7 J s^-1 cm^-2 Hz^-1") / (quantity("1 K") * quantity("1 Hz") ** 2)
    coefficient = 2 * _k / _c**2 / cgs
    hot = brightness_temperature(quantity("3.07e-11 W m^-2 Hz^-1"), _GHZ)
    return exact("3.07e-37") < coefficient < exact("3.08e-37") and abs(
        hot / quantity("1e11 K") - 1
    ) < exact("0.001")


@theorem
def at_one_gigahertz_the_losses_match_just_under_3e11_kelvin():
    """x (1 + x) = 1 at x = 0.618, so T_m = 10^11.5 K times 0.618^(1/5) = 2.87e11 K at 1 GHz.

    At 1e12 K, x = 10^2.5 and the electrons lose 1e5 times more to scattering than to
    synchrotron light; at 1e11 K only a third of a percent.
    """
    below, above = quantity("2.86e11 K"), quantity("2.88e11 K")
    return (
        compton_to_synchrotron(_GHZ, below) < 1 < compton_to_synchrotron(_GHZ, above)
        and compton_to_synchrotron(_GHZ, quantity("1e12 K")) > 10**5
        and exact("0.003") < compton_to_synchrotron(_GHZ, quantity("1e11 K")) < exact("0.004")
    )


@theorem
def twice_the_brightness_is_thirty_two_times_the_scattering():
    """Far below the limit the second scattering is small, and doubling T_m multiplies x by 32.

    At one temperature x grows evenly with the turnover frequency: five times at 5 GHz.
    """
    cool = quantity("1e10 K")
    once = _GHZ / _GHZ * (cool / _KP_TEMPERATURE) ** 5
    doubled = compton_to_synchrotron(_GHZ, 2 * cool)
    return (
        abs(doubled / (32 * once) - 1) < exact("0.001")
        and agrees(5 * _GHZ / _GHZ * (cool / _KP_TEMPERATURE) ** 5, 5 * once)
        and compton_to_synchrotron(5 * _GHZ, cool) > 5 * compton_to_synchrotron(_GHZ, cool)
        and brightness_temperature_limit(compton_to_synchrotron(_GHZ, cool), _GHZ, cool)
        and not brightness_temperature_limit.applies(exact(1), 0 * _GHZ, cool)
        and not brightness_temperature_limit.applies(quantity("1 K"), _GHZ, cool)
    )
