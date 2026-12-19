"""A charge that speeds up, slows down, or turns sheds energy as light.

The power goes as the charge squared and the acceleration squared (Larmor). Fast charges
radiate far more (Lienard), which is why electron rings lose so much energy. This program has
the power, the pattern on the sky, antennas, the collapse that a classical atom would suffer,
the loss in a synchrotron, and the scattering of light by a free electron (Thomson).
"""

# `middle` is the middle of a quantity's error bound, for a range that must
# never raise.
from totum.units import middle

# The constants of nature: the speed of light, the charge of a proton, and the
# constants of empty space, eps0 for electric fields and mu0 for magnetic ones.
_constants = use("constants")
_c, _e = _constants.speed_of_light, _constants.elementary_charge
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability

# Other programs of the library that this one builds on.
_calculus = use("calculus")
_electromagnetism = use("electromagnetism")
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
    scale = charge_ / (4 * pi * _eps * _c**2 * radius)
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
            lean = tuple(x - y for x, y in zip(n, beta, strict=True))

            # The radiation fields there, and the energy that flows out through
            # the patch.
            electric = tuple(scale * x / slant**3 for x in _cross(n, _cross(lean, push)))
            magnetic = tuple(x / _c for x in _cross(n, electric))
            flow = tuple(x / _mu for x in _cross(electric, magnetic))
            total += _dot(flow, n) * patch * slant
    return total


def _larmor(charge_, acceleration):
    """Larmor's power, q^2 a^2 / (6 pi eps0 c^3), for a charge at rest or very slow."""
    return charge_**2 * acceleration**2 / (6 * pi * _eps * _c**3)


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


@law(when=_slow)
def larmor(power, charge_, acceleration, speed):
    """A slow charge radiates the power q^2 a^2 / (6 pi eps0 c^3), to 1%, however it is pushed."""
    formula = larmor_power(charge_, acceleration, speed)
    return abs(power - formula) < formula / 100


def lienard_power(charge_, velocity, acceleration):
    """The power of a charge at any speed, from its velocity and acceleration as (x, y, z).

    Pushing along the motion radiates gamma^6 times Larmor, and pushing across it gamma^4 times.
    """
    _three("velocity", velocity)
    _three("acceleration", acceleration)

    # gamma = 1 / sqrt(1 - v^2 / c^2), which grows without end as v nears c.
    speed = sqrt(_dot(velocity, velocity))
    stretch = _spacetime.gamma(speed)

    # The part of the push across the motion, times the speed.
    across = _cross(velocity, acceleration)
    return (
        charge_**2
        * stretch**6
        / (6 * pi * _eps * _c**3)
        * (_dot(acceleration, acceleration) - _dot(across, across) / _c**2)
    )


@law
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
    """Wikipedia, Dipole antenna: 73.1 ohms, from the integral Cin(2 pi) with a cosine current.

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
