"""All of Maxwell's equations, checked by differentiating fields at points in space and time.

Electric and magnetic fields both come from one potential with four parts. Two of the four
equations then hold by themselves, and the other two say how charges and currents make fields.
Units are chosen so that c = 1 and the electric constant is 1, which leaves plain numbers.
"""

_calculus = use("calculus")
_counting = use("counting")
_electromagnetism = use("electromagnetism")

# The parts of an event are numbered: 0 is time, and 1, 2, 3 are x, y, z.
_SPACE = (1, 2, 3)


def _d(x, *by):
    """A derivative as a number, by time (0) or by x, y, or z (1, 2, or 3)."""
    return _calculus.derivative(x, *by).value


class Fields:
    """The fields of a potential at one event, with the slopes that Maxwell's equations need.

    `potential` gives four functions of t, x, y, and z: the voltage, and the three parts of the
    magnetic potential.
    """

    def __init__(self, potential, event):
        """Differentiate the potential up to three times."""
        # Each coordinate carries its slopes up to the third, since some checks
        # differentiate the fields twice more.
        event = [exact(x) if isinstance(x, int | str) else x for x in event]
        voltage, *vector = potential(*_calculus.variables(*event, order=3))
        zero = 0 * voltage
        vector = [zero + a for a in vector]
        slope = _calculus.derivative

        # The electric field is minus the slope of the voltage, less the change
        # of the magnetic potential in time. The magnetic field is how the
        # magnetic potential turns (its curl).
        self._electric = [-slope(voltage, i) - slope(vector[i - 1], 0) for i in _SPACE]
        self._magnetic = [
            slope(vector[k - 1], j) - slope(vector[j - 1], k) for j, k in ((2, 3), (3, 1), (1, 2))
        ]

    @property
    def electric(self):
        """The electric field."""
        return tuple(x.value for x in self._electric)

    @property
    def magnetic(self):
        """The magnetic field."""
        return tuple(x.value for x in self._magnetic)

    @property
    def charge(self):
        """The charge per volume that this field needs: how much it spreads out (Gauss)."""
        return sum(_d(self._electric[i - 1], i) for i in _SPACE)

    @property
    def poles(self):
        """How much the magnetic field spreads out."""
        return sum(_d(self._magnetic[i - 1], i) for i in _SPACE)

    @staticmethod
    def _curl(field):
        """How a field turns about each axis: its curl, as three numbers."""
        return tuple(_d(field[k - 1], j) - _d(field[j - 1], k) for j, k in ((2, 3), (3, 1), (1, 2)))

    @property
    def current(self):
        """The current per area that this field needs (Ampere, with Maxwell's own term)."""
        turning = self._curl(self._magnetic)
        return tuple(c - _d(e, 0) for c, e in zip(turning, self._electric, strict=True))

    @property
    def induction_left_over(self):
        """The turning of the electric field, plus the change of the magnetic one (Faraday)."""
        turning = self._curl(self._electric)
        return tuple(c + _d(b, 0) for c, b in zip(turning, self._magnetic, strict=True))

    @property
    def energy_balance(self):
        """The change of energy, plus what flows out (Poynting)."""
        e, b = self._electric, self._magnetic

        # In these units the energy per volume is (E^2 + B^2) / 2, and it flows
        # along E x B.
        energy = sum(x * x for x in (*e, *b)) / 2
        flow = [e[j] * b[k] - e[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1))]
        return _d(energy, 0) + sum(_d(flow[i - 1], i) for i in _SPACE)

    @property
    def invariants(self):
        """E^2 - B^2 and E . B, which are the same for everyone who looks."""
        e, b = self.electric, self.magnetic
        return (
            sum(x * x for x in e) - sum(x * x for x in b),
            sum(x * y for x, y in zip(e, b, strict=True)),
        )


def _zero(numbers):
    """Whether every number in the list is zero."""
    return all(agrees(x, 0) for x in numbers)


@law(
    always=(
        "The magnetic field is the curl of the potential, and a curl has no source, "
        "so it holds for every potential and every event."
    ),
    source=(
        "David Tong, Electromagnetism lecture notes, §3.2, The Vector Potential, "
        "https://davidtong.org/teaching/electromagnetism/"
    ),
)
def no_magnetic_poles(fields):
    """Magnetic field lines never start or end."""
    return agrees(fields.poles, 0)


@law(
    always=(
        "Both fields are made from one potential, and Faraday's equation then holds "
        "for every potential and every event."
    ),
    source=(
        "David Tong, Electromagnetism lecture notes, §4.1, Faraday's Law of Induction, "
        "https://davidtong.org/teaching/electromagnetism/"
    ),
)
def faraday(fields):
    """A changing magnetic field makes an electric one that goes round it."""
    return _zero(fields.induction_left_over)


def _fields_of_a_potential(fields):
    """The argument is the fields of a potential at an event, made by `Fields`."""
    return isinstance(fields, Fields)


@law(
    when=_fields_of_a_potential,
    source=(
        "David Tong, Electromagnetism lecture notes, §4.3, And There Was Light, "
        "https://davidtong.org/teaching/electromagnetism/"
    ),
)
def empty_space(fields):
    """Where there are no charges or currents, neither kind of field needs any."""
    return agrees(fields.charge, 0) and _zero(fields.current)


def _fields_that_need_no_current(fields):
    """The argument is the fields of a potential at an event, and they need no current there."""
    return isinstance(fields, Fields) and _zero(fields.current)


@law(
    when=_fields_that_need_no_current,
    source=(
        "David Tong, Electromagnetism lecture notes, §4.4, Transport of Energy: The "
        "Poynting Vector, https://davidtong.org/teaching/electromagnetism/"
    ),
)
def energy_is_conserved(fields):
    """Where the fields need no current, energy in one place changes only by flowing (Poynting)."""
    return agrees(fields.energy_balance, 0)


def still_charge(t, x, y, z):
    """The potential of a charge of 4 pi that does not move."""
    return 1 / _calculus.root(x**2 + y**2 + z**2), 0, 0, 0


# Three fifths of the speed of light, so that gamma is 5/4 and the numbers
# stay simple.
_SPEED = exact("3/5")


def moving_charge(t, x, y, z, speed=_SPEED):
    """The same charge moving along x (Lienard and Wiechert, for a steady speed)."""
    squeeze = 1 - speed**2

    # The distance to where the charge is now, with the distances across its
    # path squeezed.
    apart = _calculus.root((x - speed * t) ** 2 + squeeze * (y**2 + z**2))
    return 1 / apart, speed / apart, 0, 0


def light_wave(t, x, y, z):
    """Light that moves along z and shakes along x."""
    return 0 * t, _calculus.sine(z - t), 0, 0


def small_magnet(t, x, y, z):
    """The potential of a small magnet that points along z."""
    # The magnetic potential of a magnet m along z is m x r / r^3: it circles
    # the z axis.
    far = _calculus.root(x**2 + y**2 + z**2) ** 3
    return 0 * t, -y / far, x / far, 0


# Most checks are made at the time 1/2 and the place (2, 3, 6), which is 7
# from the centre.
_event = (exact("1/2"), 2, 3, 6)


@theorem
def any_potential_obeys_two_of_the_equations():
    """Here a potential without any meaning. It does need charges and currents somewhere."""

    def odd(t, x, y, z):
        """A made-up potential: four polynomials in t, x, y, and z."""
        return x**2 * y - t * z**2, t**3 * x, x * y * z, y**3 - t * x

    fields = Fields(odd, _event)
    return no_magnetic_poles(fields) and faraday(fields) and not empty_space(fields)


@theorem
def charge_cannot_appear_from_nothing():
    """The charge and the current that any potential needs are always in balance.

    Without the term that Maxwell added, this would fail. Third slopes are needed, so it is
    checked with a potential whose sources are simple: voltage t x^2, and nothing else.
    """
    # The charge at (2, 3, 6) at the times 1 and 2, and the current along x
    # through the places x = 3 and x = 2 at the time 1. Whatever charge appears
    # must have flowed in.
    before, after = (Fields(lambda t, x, y, z: (t * x**2, 0, 0, 0), (t, 2, 3, 6)) for t in (1, 2))
    right, left = (Fields(lambda t, x, y, z: (t * x**2, 0, 0, 0), (1, x, 3, 6)) for x in (3, 2))
    change = after.charge - before.charge
    flowing_out = right.current[0] - left.current[0]
    return change + flowing_out == 0 and change != 0


@theorem
def a_still_charge_obeys_gauss_and_coulomb():
    """At a distance of 7 its field is 1 / 49."""
    fields = Fields(still_charge, _event)

    # 7 from the charge the field is 1 / 49, so its square is 1 / 2401.
    size = sum(x**2 for x in fields.electric)
    return empty_space(fields) and _zero(fields.magnetic) and agrees(size, exact("1/2401"))


@theorem
def a_moving_charge_makes_a_magnetic_field():
    """Its field is still a solution, and the magnetic part is v x E. So magnetism is
    electricity, seen by someone who moves past it.
    """
    fields = Fields(moving_charge, _event)
    e, speed = fields.electric, exact("3/5")

    # With the motion along x, v x E is (0, -v E_z, v E_y).
    turned = (0, -speed * e[2], speed * e[1])
    return empty_space(fields) and all(
        agrees(a, b) for a, b in zip(fields.magnetic, turned, strict=True)
    )


@theorem
def the_field_of_a_fast_charge_is_flattened():
    """Straight ahead it is weaker by 1 - v^2, and to the side it is stronger by gamma."""
    # At the moment the charge passes the centre, 2 ahead of it and 2 to its
    # side. A charge at rest would give 1 / 4 at both.
    ahead = Fields(moving_charge, (0, 2, 0, 0)).electric[0]
    side = Fields(moving_charge, (0, 0, 2, 0)).electric[1]
    still = exact("1/4")
    return agrees(ahead / still, exact("16/25")) and agrees(side / still, exact("5/4"))


@theorem
def light_needs_nothing_to_travel_in():
    """Changing fields make each other, so a wave goes on by itself at the speed c = 1."""
    fields = Fields(light_wave, _event)

    def slower(t, x, y, z):
        """A wave of the same shape that moves at half the speed of light."""
        return 0 * t, _calculus.sine(z - t / 2), 0, 0

    # Only the wave at the speed 1 goes on with no charges or currents to
    # drive it.
    return (
        empty_space(fields)
        and energy_is_conserved(fields)
        and not empty_space(Fields(slower, _event))
    )


@theorem
def the_checks_of_empty_space_need_fields_and_the_energy_check_needs_no_current():
    """A number is no field, and fields that need a current are refused, and not found to fail."""

    def under_a_current(t, x, y, z):
        """A magnetic potential that grows as x squared, so a current must make its field."""
        return 0 * t, 0, 0, x * x

    light = Fields(light_wave, _event)
    driven = Fields(under_a_current, _event)
    return (
        empty_space.applies(light)
        and energy_is_conserved.applies(light)
        and not empty_space.applies(exact(1))
        and not energy_is_conserved.applies(exact(1))
        and empty_space.applies(driven)
        and not empty_space(driven)
        and not energy_is_conserved.applies(driven)
    )


@theorem
def in_light_both_fields_are_equal_and_at_right_angles():
    """Everyone agrees on that, at any speed. The wave of `electromagnetism` does the same."""
    # In light, E^2 - B^2 and E . B are both zero, and those two are the same
    # for everyone.
    plain = _electromagnetism.plane_wave(quantity("1 V/m"), quantity("500 nm"))
    return _zero(Fields(light_wave, _event).invariants) and (
        _electromagnetism.wave_obeys_maxwell(plain)
    )


@theorem
def two_waves_pass_through_each_other():
    """The equations are linear, so fields simply add. Here light meets light at a right angle."""

    def both(t, x, y, z):
        """Light along z, shaking along x; and twice as strong along x,
        shaking along y.
        """
        return 0 * t, _calculus.sine(z - t), 2 * _calculus.cosine(x - t), 0

    fields = Fields(both, _event)
    return empty_space(fields) and energy_is_conserved(fields)


@theorem
def a_small_magnet_fades_with_the_cube_of_distance():
    """Above its pole the field is 2 / r^3, and beside it, half as strong and the other way."""
    # 2 above the magnet, on its axis, the field is 2 / 8; 2 beside it, -1 / 8.
    above, beside = (Fields(small_magnet, x).magnetic[2] for x in ((0, 0, 0, 2), (0, 2, 0, 0)))
    return (
        empty_space(Fields(small_magnet, _event))
        and agrees(above, exact("1/4"))
        and agrees(beside, exact("-1/8"))
    )


@theorem
def a_change_of_potential_may_change_nothing():
    """Adding slopes of any function leaves the fields as they are (gauge symmetry)."""

    def moved(t, x, y, z):
        """The moving charge's potential, changed by the slopes of t x y^2."""
        # The function is t x y^2. The voltage loses its slope in time, and the rest gains.
        v, a, b, c = moving_charge(t, x, y, z)
        return v - x * y**2, a + t * y**2, b + 2 * t * x * y, c

    one, other = Fields(moving_charge, _event), Fields(moved, _event)
    return all(
        agrees(a, b)
        for a, b in zip(one.electric + one.magnetic, other.electric + other.magnetic, strict=True)
    )


@theorem
def the_speed_of_light_follows_from_two_measured_numbers():
    """1 / sqrt(e0 m0), measured with charges and with wires, is c."""
    constants = use("constants")
    speed = 1 / sqrt(constants.vacuum_permittivity * constants.vacuum_permeability)
    return agrees(speed, constants.speed_of_light)


@theorem
def the_strongest_lasers_still_obey_these_equations():
    """Quantum theory ends them at 1.3e18 V/m, where empty space makes electron pairs.

    The strongest laser so far reached 1.1e23 W/cm^2 (Yoon et al., Optica 2021), and its field is
    under a thousandth of that.
    """
    constants, electric = use("constants"), use("quantum_electrodynamics")
    light = quantity("1.1e23 W cm^-2")

    # Light of intensity I has a peak field E with I = eps c E^2 / 2.
    field = sqrt(2 * light / (constants.vacuum_permittivity * constants.speed_of_light))
    return field / electric.breaking_field() < exact("1/1000")


def _monochromatic(angular_frequency, electric, magnetic, d_electric, d_magnetic, eps, rho, j):
    """One positive angular frequency in a homogeneous, isotropic, nonmagnetic medium.
    Frequency, relative permittivity, and free charge density are numeric.
    """
    _counting.no_truth_values(angular_frequency=angular_frequency, eps=eps, rho=rho)
    return angular_frequency > 0


def _phasor_agrees(left, right):
    """Compare both quadratures, preserving the bounds of each."""
    left, right = amplitude(1) * left, amplitude(1) * right
    return agrees(left.re, right.re) and agrees(left.im, right.im)


def _spatial_curl(slopes):
    """Curl from a matrix whose row is a field component and whose column is a derivative."""
    return tuple(slopes[k][j] - slopes[j][k] for j, k in ((1, 2), (2, 0), (0, 1)))


@law(
    when=_monochromatic,
    source="Jackson, Classical Electrodynamics, 3rd ed., sections 6.6 and 7.5",
)
def matter_maxwell(angular_frequency, electric, magnetic, d_electric, d_magnetic, eps, rho, j):
    """Check the four macroscopic Maxwell equations for complex field amplitudes.

    Use exp(-i omega t), with c, vacuum permittivity, and vacuum permeability set to
    one as in Fields. Supply the three spatial derivatives of each component as a row.
    For scalar relative permittivity eps at this frequency, displacement is eps times
    electric field and its spatial derivatives scale by eps. Gauss's law and the
    Ampere-Maxwell law use the free charge rho and free current j. With unit relative
    permeability the magnetic field is also the field used in the current equation.
    See Jackson, Classical Electrodynamics, 3rd ed., sections 6.6 and 7.5.
    """
    if any(
        len(slopes) != 3 or any(len(row) != 3 for row in slopes)
        for slopes in (d_electric, d_magnetic)
    ):
        raise ChemError("supply three spatial derivatives for each of three components")
    dt = amplitude(0, -angular_frequency)
    div_e = sum(d_electric[i][i] for i in range(3))
    div_b = sum(d_magnetic[i][i] for i in range(3))
    return (
        _phasor_agrees(eps * div_e, rho)
        and _phasor_agrees(div_b, 0)
        and all(
            _phasor_agrees(curl + dt * b, 0)
            for curl, b in zip(_spatial_curl(d_electric), magnetic, strict=True)
        )
        and all(
            _phasor_agrees(curl - dt * (eps * e), current)
            for curl, e, current in zip(_spatial_curl(d_magnetic), electric, j, strict=True)
        )
    )


@theorem
def a_dielectric_wave_uses_displacement_current():
    """At index two the normalized wave number is twice the angular frequency."""
    x, z = (1, 0, 0), (0, 0, 0)
    d_e = ((0, 0, amplitude(0, 2)), z, z)
    d_b = (z, (0, 0, amplitude(0, 4)), z)
    case = (1, x, (0, 2, 0), d_e, d_b)
    return (
        matter_maxwell(*case, 4, 0, z)
        and not matter_maxwell(*case, 1, 0, z)
        and not matter_maxwell.applies(0, *case[1:], 4, 0, z)
    )
