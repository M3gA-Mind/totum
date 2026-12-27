"""A body held by a blade that may slide along itself but never sideways: the Chaplygin sleigh.

A knife edge (a blade, a skate, a wheel that cannot skid) stops one point of a body from moving
across the blade. That is a rule about velocities, -ẋ sin θ + ẏ cos θ = 0, and no rule about
positions follows from it: a sleigh can still reach every place and heading. Such a constraint is
called nonholonomic. `blade_constraint_cannot_be_integrated` checks the test for it, Frobenius's
w ∧ dw ≠ 0.

The sleigh is a rigid body of mass m and inertia J about its centre of mass, which lies on the
blade's line at a distance a ahead of the blade. With u the speed of the blade along itself and
ω the turn rate, and no force from outside, Kuznetsov (2019), equations (2.1) and (2.2), give

    m u̇ = m a ω²,    (J + m a²) ω̇ = -m a u ω,    ½ m u² + ½ (J + m a²) ω² = constant.

So the energy stays, but the momentum does not: the blade pushes sideways. Unless the centre
of mass is over the blade (a = 0), where a turning sleigh circles for ever, the turning dies
away and the sleigh ends up gliding straight, with its centre of mass ahead of the blade
(Fedorov and García-Naranjo 2010, section 3). `sleigh_rolls_out` checks the closed form
of that motion, u = V tanh s and ω = ±√(m / (J + m a²)) V sech s with s growing at the rate
m a V / (J + m a²), against the equations. It is derived here from (2.1), not quoted from the
sources. Nothing rubs: there is no friction along the blade and no rolling resistance.
"""

_KG, _M, _S = quantity("1 kg"), quantity("1 m"), quantity("1 s")
_MASS, _INERTIA, _LENGTH = quantity("1 kg"), quantity("1 kg m^2"), quantity("1 m")
_SPEED, _RATE = quantity("1 m/s"), quantity("1 s^-1")
_FRACTION = type(exact(1))

_SLEIGH_SOURCE = (
    "Kuznetsov, Complex dynamics in generalizations of the Chaplygin sleigh, "
    "arXiv:1909.01130 (2019), equations (2.1) and (2.2) with no outside force; Fedorov and "
    "García-Naranjo, The hydrodynamic Chaplygin sleigh, J. Phys. A 43 (2010) 434013, section 3"
)


def _quantity(value, unit, what):
    """The value, if it is a quantity with the unit of `unit`."""
    if not isinstance(value, Quantity):
        raise ChemError(f"{what} must be a quantity such as {unit}, not {value!r}")
    if value.dimension != unit.dimension:
        raise ChemError(f"{what} must have the unit of {unit}, not {value}")
    return value


def _exact(value, what):
    """The value, if it is an exact plain number."""
    if isinstance(value, bool) or not isinstance(value, (int, _FRACTION)):
        raise ChemError(f"{what} must be an exact number such as exact('1/2'), not {value!r}")
    return value


def _body(mass, inertia, offset):
    """The mass, the inertia about the centre of mass, and the offset, each checked."""
    mass = _quantity(mass, _MASS, "the mass")
    inertia = _quantity(inertia, _INERTIA, "the inertia about the centre of mass")
    offset = _quantity(offset, _LENGTH, "the offset of the centre of mass from the blade")
    if not mass > 0 * _MASS:
        raise ChemError(f"the mass must be above zero, not {mass}")
    if inertia < 0 * _INERTIA:
        raise ChemError(f"the inertia cannot be below zero, not {inertia}")
    return mass, inertia, offset


def _turning_inertia(mass, inertia, offset):
    """J + m a²: the inertia about the blade's point of contact."""
    return inertia + mass * offset**2


def sleigh_rates(mass, inertia, offset, speed, spin):
    """How fast the blade speed u and the turn rate ω change: (a ω², -m a u ω / (J + m a²)).

    The inertia is about the centre of mass; the offset a is how far the centre of mass is ahead
    of the blade, negative if it is behind. A body with no turning inertia at all (J and a both
    zero) is refused: its turning is then not decided.
    """
    mass, inertia, offset = _body(mass, inertia, offset)
    speed = _quantity(speed, _SPEED, "the speed along the blade")
    spin = _quantity(spin, _RATE, "the turn rate")
    turning = _turning_inertia(mass, inertia, offset)
    if not turning > 0 * _INERTIA:
        raise ChemError("a point mass sitting on the blade has no turning inertia; give J or a")
    return offset * spin**2, -mass * offset * speed * spin / turning


def _a_body_that_can_turn(mass, inertia, offset, speed, spin):
    """The mass is above zero, J is not below zero, and J + m a² is above zero."""
    return (
        mass > 0 * _MASS
        and inertia >= 0 * _INERTIA
        and _turning_inertia(mass, inertia, offset) > 0 * _INERTIA
    )


@law(when=_a_body_that_can_turn, source=_SLEIGH_SOURCE)
def sleigh_keeps_its_energy(mass, inertia, offset, speed, spin):
    """The blade does no work: ½ m u² + ½ (J + m a²) ω² does not change.

    The mass is above zero, J is not below zero, and J + m a² is above zero. Its rate of change is
    m u u̇ + (J + m a²) ω ω̇ = m u a ω² - m a u ω², which is zero. The sideways push of the blade
    acts on a point that does not move sideways. Refused: a point mass sitting on the blade
    (J = a = 0), which has no turning inertia, so nothing fixes how it turns.
    """
    gain, turn = sleigh_rates(mass, inertia, offset, speed, spin)
    return mass * speed * gain + _turning_inertia(mass, inertia, offset) * spin * turn == 0 * (
        _MASS * _SPEED**2 * _RATE
    )


def sleigh_final_speed(mass, inertia, offset, speed, spin):
    """The straight-line speed V = √(u² + (J + m a²) ω² / m) that the sleigh settles to.

    All the energy ends up in the glide. The sign of the final speed is the sign of a: the
    centre of mass ends up ahead of the blade. A sleigh that is not turning already glides
    straight, and keeps its speed u. Refused: a turning sleigh with a = 0, the centre of mass
    over the blade, which circles for ever and never glides straight.
    """
    sleigh_rates(mass, inertia, offset, speed, spin)
    mass, inertia, offset = _body(mass, inertia, offset)
    speed = _quantity(speed, _SPEED, "the speed along the blade")
    if _quantity(spin, _RATE, "the turn rate") == 0 * _RATE:
        return speed
    if offset == 0 * _LENGTH:
        raise ChemError(
            "with the centre of mass over the blade (a = 0) a turning sleigh circles for ever "
            "and never glides straight; give a nonzero a or no turn rate"
        )
    final = sqrt(speed**2 + _turning_inertia(mass, inertia, offset) * spin**2 / mass)
    return final if offset > 0 * _LENGTH else -final


def _rolling_out(mass, inertia, offset, top_speed, stretch):
    """The mass is above zero, J is not below zero, a is not zero, and V and e^s are above zero."""
    return (
        mass > 0 * _MASS
        and inertia >= 0 * _INERTIA
        and offset != 0 * _LENGTH
        and top_speed > 0 * _SPEED
        and stretch > 0
    )


@law(when=_rolling_out, source=_SLEIGH_SOURCE)
def sleigh_rolls_out(mass, inertia, offset, top_speed, stretch):
    """u = V tanh s, ω = ±√(m / (J + m a²)) V sech s, ṡ = m a V / (J + m a²), solve the sleigh.

    The mass is above zero, J is not below zero, a is not zero, and V and the stretch e^s are above
    zero. With q = e^s, tanh s = (q² - 1) / (q² + 1) and sech s = 2 q / (q² + 1) are exact, and
    d tanh / ds = sech², d sech / ds = -sech tanh. The check puts both into (2.1): u̇ = a ω², and
    ω̇ ω = -(m a / (J + m a²)) u ω², which avoids the square root. As s grows, tanh s goes to 1 and
    sech s to 0: the turning dies away and the blade glides at V. Refused: a = 0, the centre of
    mass over the blade, where u and ω never change and the sleigh circles for ever.
    """
    mass, inertia, offset = _body(mass, inertia, offset)
    top_speed = _quantity(top_speed, _SPEED, "the final speed")
    q = _exact(stretch, "the stretch e^s")
    tanh_s, sech_s = (q**2 - 1) / (q**2 + 1), 2 * q / (q**2 + 1)
    turning = _turning_inertia(mass, inertia, offset)
    pace = mass * offset * top_speed / turning
    speed = top_speed * tanh_s
    spin_squared = mass / turning * top_speed**2 * sech_s**2
    gain = top_speed * pace * sech_s**2
    turn_times_spin = -(mass / turning) * top_speed**2 * pace * sech_s**2 * tanh_s
    return gain == offset * spin_squared and turn_times_spin == (
        -mass * offset / turning * speed * spin_squared
    )


def _twist(p, q, r, dp, dq, dr):
    """w · curl w for w = p dx + q dy + r dθ: the one number in w ∧ dw in three dimensions.

    Each of dp, dq, dr is the triple of partial derivatives by x, y and θ.
    """
    curl = (dr[1] - dq[2], dp[2] - dr[0], dq[0] - dp[1])
    return p * curl[0] + q * curl[1] + r * curl[2]


def _a_heading(cosine, sine):
    """The cosine and sine are exact and lie on the unit circle: they are a heading."""
    return (
        not isinstance(cosine, bool)
        and not isinstance(sine, bool)
        and isinstance(cosine, (int, _FRACTION))
        and isinstance(sine, (int, _FRACTION))
        and cosine**2 + sine**2 == 1
    )


@law(when=_a_heading, source=_SLEIGH_SOURCE)
def blade_constraint_cannot_be_integrated(cosine, sine):
    """No rule about where the sleigh is follows from its blade: w ∧ dw is not zero.

    The cosine and sine are exact and lie on the unit circle: they are a heading. The blade's
    rule is w = -sin θ dx + cos θ dy = 0. Its derivatives by θ are -cos θ and -sin θ, and by x
    and y zero, so w · curl w = -(sin² θ + cos² θ) = -1 at every heading. By Frobenius's theorem,
    w ∧ dw ≠ 0 means w = 0 is no surface in (x, y, θ): the constraint is nonholonomic. Refused:
    a pair off the unit circle, such as (1, 1), which is no heading.
    """
    twist = _twist(-sine, cosine, 0, (0, 0, -cosine), (0, 0, -sine), (0, 0, 0))
    return twist == -1


@theorem
def a_sleigh_spun_on_the_spot_glides_off_at_two_metres_a_second():
    """1 kg, J = 3 kg m², a = 1 m, spun at 1 per second from rest: it ends gliding at 2 m/s.

    J + m a² = 4 kg m², so V = √(4 / 1) m/s = 2 m/s, forward because a > 0. The energy stays
    at every speed and turn rate tried, and a point mass on the blade is refused.
    """
    m, J, a = 1 * _KG, 3 * _KG * _M**2, 1 * _M
    spin = 1 / _S
    still = 0 * _M / _S
    return (
        sleigh_final_speed(m, J, a, still, spin) == 2 * _M / _S
        and sleigh_final_speed(m, J, -a, still, spin) == -2 * _M / _S
        and sleigh_keeps_its_energy(m, J, a, still, spin)
        and sleigh_keeps_its_energy(m, J, -a, 3 * _M / _S, -2 / _S)
        and not sleigh_keeps_its_energy.applies(m, 0 * J, 0 * a, still, spin)
    )


@theorem
def the_closed_form_solves_the_sleigh_at_every_stage():
    """At s = 0, s = log 2 and s = -log 3, the tanh and sech motion meets both equations.

    At s = 0 the blade is still for a moment and the turn rate is at its largest. The motion
    is refused when the centre of mass is over the blade.
    """
    m, J, a, V = 2 * _KG, 1 * _KG * _M**2, exact("1/2") * _M, 3 * _M / _S
    return (
        all(sleigh_rolls_out(m, J, a, V, q) for q in (1, 2, exact("1/3")))
        and sleigh_rolls_out(m, J, -a, V, 2)
        and not sleigh_rolls_out.applies(m, J, 0 * a, V, 2)
    )


@theorem
def a_blade_constrains_no_position():
    """The twist is -1 at headings 0, 90 degrees and the 3-4-5 angle; (1, 1) is no heading."""
    return (
        blade_constraint_cannot_be_integrated(1, 0)
        and blade_constraint_cannot_be_integrated(0, 1)
        and blade_constraint_cannot_be_integrated(exact("3/5"), exact("-4/5"))
        and not blade_constraint_cannot_be_integrated.applies(1, 1)
    )
