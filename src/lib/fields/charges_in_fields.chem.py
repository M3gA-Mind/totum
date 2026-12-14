"""Charges that move in steady electric and magnetic fields, followed in time.

A charged body has a mass, a charge, a place, and a velocity. Rules push it by the Lorentz force
(`magnetism`) or the Coulomb force (`electrostatics`). Circles, helices, the E x B drift, the
velocity filter, and the magnetic mirror come out of following the body, and the formulas for
them are held against that. The bodies are slow: Newton's second law is used, and the range of
each law says where that stops.
"""

from totum import *

_constants = use("constants")
_c, _e = _constants.speed_of_light, _constants.elementary_charge
_magnetism = use("magnetism")
_electrostatics = use("electrostatics")
_relativity = use("relativity")
_particles = use("particles")

_metre, _rest, _none, _zero = quantity("1 m"), quantity("0 m/s"), quantity("0 V/m"), quantity("0 T")
_TICKS = 24
_electron, _proton = quantity("9.1093837139e-31 kg"), quantity("1.67262192595e-27 kg")


def charged_body(mass_, charge_, place, velocity):
    """Something with a mass, a charge, a place, and a velocity, the last two as three numbers."""
    if len(place) != 3 or len(velocity) != 3:
        raise ChemError("a place and a velocity need three directions: x, y, and z")
    if not mass_ > 0 * mass_:
        raise ChemError(f"the mass must be above zero: it is {mass_}")
    return thing(
        "charged body", mass=mass_, charge=charge_, place=tuple(place), velocity=tuple(velocity)
    )


def _all(world_):
    return {name: one for name, one in world_.things.items() if one.name == "charged body"}


@rule
def moves(world_):
    """The place of each charged body changes as fast as its velocity says."""
    return {name: {"place": one.velocity} for name, one in _all(world_).items()}


def pushed_by(electric=(_none,) * 3, magnetic=(_zero,) * 3):
    """A rule by which fields push each charged body: sideways by `magnetic`, along by `electric`.

    Each is three numbers, or a function that gives them for a place. The fields stay as given,
    whatever the charges do to them, which holds for a lone charge or a thin beam.
    """

    def at(field, place):
        return field(place) if callable(field) else field

    @rule
    def lorentz_pushes(world_):
        """A steady field gives each charge the Lorentz force of `magnetism`, over its mass."""
        return {
            name: {
                "velocity": tuple(
                    f / one.mass
                    for f in _magnetism.force_on_charge(
                        one.charge, one.velocity, at(electric, one.place), at(magnetic, one.place)
                    )
                )
            }
            for name, one in _all(world_).items()
        }

    return lorentz_pushes


def slow(speed):
    """The speed is below a tenth of the speed of light."""
    return speed * 10 < _c


def _real(mass_, charge_, field):
    """Whether the mass and the field are above zero and the charge is not zero."""
    return mass_ > 0 * mass_ and field > 0 * field and abs(charge_) > 0 * charge_


def bottle(strength, length):
    """A magnetic bottle with the field `strength` at its middle and growing along z.

    It is the field of two coils to second order, with no current between them:
    B_z = B (1 + (z^2 - (x^2 + y^2) / 2) / L^2), B_x = -B x z / L^2, B_y = -B y z / L^2.
    """

    def field(place):
        x, y, z = place
        return (
            -strength * x * z / length**2,
            -strength * y * z / length**2,
            strength * (1 + (z**2 - (x**2 + y**2) / 2) / length**2),
        )

    return field


@rule
def coulomb_pushes(world_):
    """Two charges push on each other with equal and opposite forces (Coulomb), if both are slow.

    A moving charge also makes a magnetic field that pushes on another moving charge, by about
    v^2 / c^2 of the electric push. It is left out. It is not equal and opposite: one charge can
    move straight at the other, which feels nothing from it, while that one moves across and does
    push back. The fields carry the missing momentum. So a charge faster than a tenth of the speed
    of light is refused.
    """
    held = _all(world_)
    if len(held) < 2:
        raise ChemError("it takes two charged bodies to push on each other")
    for name, one in held.items():
        if not slow(sqrt(sum(v**2 for v in one.velocity))):
            raise ChemError(
                f"{name} moves faster than a tenth of the speed of light; the magnetic push "
                "between moving charges is not equal and opposite, and this rule has no such push"
            )
    rates = {name: [_rest / quantity("1 s")] * 3 for name in held}
    names = list(held)
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            away = [x - y for x, y in zip(held[a].place, held[b].place, strict=True)]
            distance = sqrt(sum(x**2 for x in away))
            size = _electrostatics.force(held[a].charge, held[b].charge, distance) / distance
            for name, sign in ((a, 1), (b, -1)):
                gained = [sign * size * x / held[name].mass for x in away]
                rates[name] = [r + g for r, g in zip(rates[name], gained, strict=True)]
    return {name: {"velocity": tuple(r)} for name, r in rates.items()}


def _follow(mass_, charge_, speed, along, electric, magnetic, tick=None):
    """A world with one charge at the origin, moving across and along z, in uniform fields.

    A tick is a 24th of the time in which the field could turn the motion by a radian. The fields
    are an electric one along y and a magnetic one along z, the sizes `electric` and `magnetic`.
    """
    start = charged_body(mass_, charge_, (0 * _metre,) * 3, (speed, _rest, along))
    push = pushed_by((_none, electric, _none), (_zero, _zero, magnetic))
    tick = tick or mass_ / (abs(charge_) * magnetic) / _TICKS
    return world(tick).add("q", start).let(moves, push)


def _turn(mass_, charge_, electric, field, speed):
    """Follow a charge round once, to where its sideways speed has changed sign twice.

    It gives the time of one turn, and how far the charge has gone along x by then. Numbers must
    be exact.
    """
    here = _follow(mass_, charge_, speed, _rest, electric, field)
    tick = here.tick
    here = here.after(tick)
    before, crossings = here.q, 0
    while True:
        here = here.after(tick)
        now = here.q
        if (before.velocity[1] > _rest) != (now.velocity[1] > _rest):
            crossings += 1
            if crossings == 2:
                share = before.velocity[1] / (before.velocity[1] - now.velocity[1])
                return (
                    here.time - tick + tick * share,
                    before.place[0] + (now.place[0] - before.place[0]) * share,
                )
        before = now


def _one_turn_time(mass_, charge_, field, speed):
    """Follow a charge across a magnetic field, and time one turn."""
    return _turn(mass_, charge_, _none, field, speed)[0]


def _slow_charge(mass_, charge_, field, speed):
    """The speed is above zero and below a tenth of light's, and mass and field are above zero."""
    return _real(mass_, charge_, field) and speed > 0 * speed and slow(speed)


@reduction(
    of=_one_turn_time,
    when=_slow_charge,
    tried=[
        (_electron, -_e, quantity("1 mT"), quantity("1e6 m/s")),
        (_proton, _e, quantity("1 T"), quantity("1e5 m/s")),
        (4 * _proton, 2 * _e, quantity("0.1 T"), quantity("3e6 m/s")),
        # at the edges: the fastest, the slowest and the strongest and weakest field
        (_electron, -_e, quantity("100 T"), quantity("2.99e7 m/s")),
        (_proton, _e, quantity("1e-3 T"), quantity("2.99e7 m/s")),
        (_proton, _e, quantity("10 T"), quantity("1e-3 m/s")),
    ],
    within=exact("1e-6"),
)
def cyclotron_period(mass_, charge_, field, speed):
    """A charge in a magnetic field goes round in 2 pi m / (|q| B), however fast it goes.

    Approximate: it is 0.5% short at a tenth of the speed of light, and more beyond it.
    """
    return 2 * pi * mass_ / (abs(charge_) * field)


def _slow_turn(period, mass_, charge_, field, speed):
    """The speed is above zero and below a tenth of light's, and mass and field are above zero."""
    return _slow_charge(mass_, charge_, field, speed)


@law(when=_slow_turn)
def cyclotron_law(period, mass_, charge_, field, speed):
    """The time of one turn is 2 pi m / (|q| B), and the speed does not come into it."""
    return agrees(period, cyclotron_period(mass_, charge_, field, speed))


def _drift_by_following(mass_, charge_, electric, field, start):
    """Start a charge in crossed fields, moving at `start` along x, and follow it one turn.

    Give its mean speed along x over the turn. At rest it goes round a cycloid; at another speed
    it goes round a curtate or a prolate one. The mean over a turn is a fixed point of the push
    (the electric and magnetic pushes cancel at that speed, so a charge moving at it keeps on), and
    any steps of any size give it. So this checks the sign and size of the pushes the world gives,
    and not the stepping; the period and the depth of the cycloid check that.
    """
    time, along = _turn(mass_, charge_, electric, field, start)
    return along / time


def _slow_drift(mass_, charge_, electric, field, start):
    """Twice E / B, and the speed of the start, together are below a tenth of the speed of light.

    The electric field is not zero, and the mass and the magnetic field are above zero.
    """
    if not (_real(mass_, charge_, field) and abs(electric) > 0 * electric):
        return False
    return slow(2 * abs(electric) / field + abs(start))


@reduction(
    of=_drift_by_following,
    when=_slow_drift,
    tried=[
        (_electron, -_e, quantity("1 V/m"), quantity("1 mT"), quantity("0 m/s")),
        (_proton, _e, quantity("1e3 V/m"), quantity("1 T"), quantity("3e3 m/s")),
        (4 * _proton, 2 * _e, quantity("1e5 V/m"), quantity("0.1 T"), quantity("-2e6 m/s")),
        (_proton, _e, quantity("1.4e7 V/m"), quantity("1 T"), quantity("0 m/s")),
        (_electron, -_e, quantity("1e4 V/m"), quantity("0.1 T"), quantity("5e5 m/s")),
        # at the edges: 2 E / B + |start| just under a tenth of light's speed, and a reversed E
        (_proton, _e, quantity("1e7 V/m"), quantity("1 T"), quantity("-9.9e6 m/s")),
        (_electron, -_e, quantity("-1e4 V/m"), quantity("0.1 T"), quantity("5e5 m/s")),
        (_proton, _e, quantity("1e-9 V/m"), quantity("1 T"), quantity("1e6 m/s")),
    ],
    within=exact("1e-6"),
)
def drift_speed(mass_, charge_, electric, field, start):
    """Crossed fields carry any charge sideways at E / B, whatever its mass, charge, and start.

    The start is the speed along x at which it is let go, which is not E / B. The range is that of
    the Newtonian raw run. In nature the drift stays E / B up to the speed of light, as the
    push on a charge going at E / B is nothing at any speed, but the charge itself, in a turn
    round it, goes faster than that and is not followed by Newton's second law.
    """
    return electric / field


def _crossed_and_slow(drift, electric, magnetic):
    """The electric field is across the magnetic one, and E / B is below a tenth of light's."""
    if len(electric) != 3 or len(magnetic) != 3 or len(drift) != 3:
        return False
    across = sum(e * b for e, b in zip(electric, magnetic, strict=True))
    size = lambda v: sqrt(sum(x**2 for x in v))  # noqa: E731
    return (
        size(magnetic) > 0 * size(magnetic)
        and agrees(across, 0 * across)
        and slow(size(electric) / size(magnetic))
    )


@law(when=_crossed_and_slow)
def drift_law(drift, electric, magnetic):
    """Crossed fields carry a charge at E x B / B^2, the same way for every charge and mass.

    In nature this holds for any E under cB. The range stops at a tenth of the speed of light, as
    far as the Newtonian run that follows charges here goes.
    """
    by, size = _magnetism.cross(electric, magnetic), sum(b**2 for b in magnetic)
    return all(agrees(d, x / size) for d, x in zip(drift, by, strict=True))


def filter_speed(electric, field):
    """The one speed that goes straight through crossed electric and magnetic fields: E / B."""
    if not abs(field) > 0 * field:
        raise ChemError(f"the magnetic field must not be zero: it is {field}")
    return electric / field


def _slow_filter(speed, electric, field):
    """The speed is below a tenth of the speed of light, and the magnetic field is not zero."""
    return abs(field) > 0 * field and slow(abs(speed))


@law(when=_slow_filter)
def velocity_filter(speed, electric, field):
    """A charge goes straight through crossed fields only at the speed E / B, for any charge."""
    return agrees(speed, filter_speed(electric, field))


def mirror_point(length, pitch_sin):
    """How far along a bottle a charge goes before it turns back, from its angle to the field.

    At the middle it moves at an angle with sine `pitch_sin` to the field. The field grows as
    1 + z^2 / L^2, so the charge turns where that equals 1 / sin^2, at z = L cot(angle).
    The sine must be above 0 and at most 1, and the length above zero.
    """
    if not 0 < pitch_sin <= 1:
        raise ChemError(f"the sine of the pitch must be above 0 and at most 1: it is {pitch_sin}")
    if not length > 0 * length:
        raise ChemError(f"the length of the bottle must be above zero: it is {length}")
    return length * sqrt(1 / pitch_sin**2 - 1)


def _smooth(reached, length, pitch_sin, gyro_radius):
    """The circle is under a twentieth of the bottle, and the pitch sine is 3/5 up to below 1."""
    return (
        length > 0 * length
        and gyro_radius > 0 * gyro_radius
        and gyro_radius * 20 < length
        and exact("3/5") <= pitch_sin < 1
    )


@law(when=_smooth)
def magnetic_mirror(reached, length, pitch_sin, gyro_radius):
    """Charges turn back where the field is 1 / sin^2 (pitch) times that at the middle.

    The energy across the field over the field stays the same while the field changes slowly
    (the magnetic moment is conserved), and a magnetic field does no work.

    Approximate: to 1%, if the circle is a twentieth of the length or less and the sine of the pitch
    is 3/5 or more. The charge turns short of the point by the share (circle / length)^2 times 3.5
    to 4 when the sine is 3/5 or more: 0.9% at a twentieth, 0.2% at a fortieth. At a smaller pitch
    it goes further out, and turns shorter: with the circle at a twentieth, 1.3% at a sine of 1/2,
    2.1% at 2/5 and 6.1% at 1/5, so the range stops at 3/5. At a sine of 1 it turns at the middle.
    """
    return abs(reached / mirror_point(length, pitch_sin) - 1) < exact("1/100")


def relativistic_period(mass_, charge_, field, momentum):
    """The time of one turn at any speed: 2 pi E / (|q| B c^2), the energy in place of the mass.

    The radius is p / (|q| B) and the speed is p c^2 / E, so one turn takes 2 pi r / v.
    The mass and the field must be above zero, the charge not zero.
    """
    if not _real(mass_, charge_, field):
        raise ChemError(
            "the mass and the field must be above zero and the charge not zero: "
            f"they are {mass_}, {field}, {charge_}"
        )
    energy = sqrt((momentum * _c) ** 2 + (mass_ * _c**2) ** 2)
    return 2 * pi * energy / (abs(charge_) * field * _c**2)


@law
def relativistic_cyclotron(period, mass_, charge_, field, momentum):
    """The time of one turn is 2 pi E / (|q| B c^2), at any speed."""
    return agrees(period, relativistic_period(mass_, charge_, field, momentum))


@theorem
def going_round_takes_the_time_of_the_formula_whatever_the_speed():
    """Ten times the speed gives a circle ten times as wide in the same time."""
    case = (_proton, _e, quantity("1 T"))
    slower = cyclotron_period.raw(*case, quantity("1e4 m/s"))
    faster = cyclotron_period.raw(*case, quantity("1e5 m/s"))
    radius = lambda v: _magnetism.circle_radius(_proton * v, _e, quantity("1 T"))  # noqa: E731
    return (
        abs(faster / slower - 1) < exact("1e-6")
        and abs(faster / cyclotron_period(*case, quantity("1e5 m/s")) - 1) < exact("1e-6")
        and abs(radius(quantity("1e5 m/s")) / radius(quantity("1e4 m/s")) - 10) < exact("1e-9")
    )


@theorem
def the_period_is_refused_for_a_fast_charge_and_a_wrong_one_is_false():
    """At a tenth of light's speed or more the range stops it, and half or double is false."""
    case = (_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
    fast = (_proton, _e, quantity("1 T"), quantity("1e8 m/s"))
    right = cyclotron_period(*case)
    return (
        not cyclotron_law.applies(right, *fast)
        and not cyclotron_period.applies(*fast)
        and not cyclotron_period.applies(_proton, _e, quantity("-1 T"), quantity("1e5 m/s"))
        and not cyclotron_period.applies(_proton, _e, quantity("1 T"), quantity("0 m/s"))
        and not cyclotron_period.applies(-_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
        and cyclotron_law(right, *case)
        and not cyclotron_law(right / 2, *case)
        and not cyclotron_law(right * 2, *case)
    )


_TRAP = "Hanneke, Fogwell Hoogerheide and Gabrielse, arXiv:1009.4831, Table I"
_RING = "Bennett et al. (Muon g-2), Phys. Rev. D 73, 072003 (2006), arXiv:hep-ex/0602035"


@theorem
def a_single_electron_in_a_penning_trap_turns_at_150_ghz():
    """Table I gives 5.36 T and a cyclotron frequency of 150.0 GHz, as typical values.

    Each is one unit of its last printed digit. The trap shifts the frequency by about
    v_z^2 / (2 f), a millionth of it with the table's 200 MHz axial frequency, below that
    rounding. The table does not say how the field was found, so the two may not be independent.
    The speed of 1e6 m/s is only there to meet the range; the period does not depend on it.
    """
    field, frequency = measured("5.36(1) T", _TRAP), measured("150.0(1) GHz", _TRAP)
    mass_, speed = _particles.electron.mass, quantity("1e6 m/s")
    return cyclotron_law(1 / frequency, mass_, -_e, field, speed) and not agrees(
        2 / frequency, cyclotron_period(mass_, -_e, field, speed)
    )


@theorem
def muons_in_that_ring_turn_in_149_ns_where_the_slow_formula_gives_5():
    """Momentum 3.094 GeV/c in 1.4513 T gives the 7.112 m radius of the Brookhaven ring, at any
    speed. The relativistic period fits the 149 ns of the paper, and the slow one is far out.

    The field, radius, and period are nominal values of the ring (Table VI and the text); the
    paper gives no uncertainty, so each is one unit of its last digit. The momentum is the magic
    one, fixed by the muon's anomaly and mass and not by this field, so the radius is a check.
    """
    mass_, field = _particles.muon.mass, measured("1.4513(1) T", _RING)
    momentum = measured("3.094(1) GeV", _RING) / _c
    seen = measured("149(1) ns", _RING)
    slow_one = cyclotron_period(mass_, _e, field, quantity("1e5 m/s"))
    return (
        agrees(_magnetism.circle_radius(momentum, _e, field), measured("7.112(1) m", _RING))
        and relativistic_cyclotron(seen, mass_, _e, field, momentum)
        and not cyclotron_law.applies(seen, mass_, _e, field, _c * exact("0.9994"))
        and seen / slow_one > 25
    )


@theorem
def at_low_speed_the_relativistic_period_is_the_slow_one_and_carries_the_energy():
    """It differs by the factor gamma, 5.6e-8 here. The energy it gives is that of `relativity`."""
    speed, field = quantity("1e5 m/s"), quantity("1 T")
    momentum = _relativity.momentum(_proton, speed)
    fast_one = relativistic_period(_proton, _e, field, momentum)
    energy = _e * field * _c**2 * fast_one / (2 * pi)
    return (
        exact("1e-8") < fast_one / cyclotron_period(_proton, _e, field, speed) - 1 < exact("1e-7")
        and relativistic_cyclotron(fast_one, _proton, _e, field, momentum)
        and agrees(energy, _relativity.energy(_proton, speed))
    )


@theorem
def a_charge_that_also_moves_along_the_field_winds_a_helix():
    """Along the field it keeps its speed. Across, it goes out one diameter and comes back."""
    field, across, along = quantity("1 T"), quantity("1e5 m/s"), quantity("5e4 m/s")
    here = _follow(_proton, _e, across, along, _none, field)
    widest = 0 * _metre
    for _ in range(160):
        here = here.after(here.tick)
        widest = max(
            widest, sqrt(here.q.place[0] ** 2 + here.q.place[1] ** 2), key=lambda x: x.value
        )
    radius = _magnetism.circle_radius(_proton * across, _e, field)
    return (
        abs(widest / (2 * radius) - 1) < exact("1e-3")
        and abs(here.q.velocity[2] / along - 1) < exact("1e-12")
        and abs(here.q.place[2] / (along * here.time) - 1) < exact("1e-12")
    )


@theorem
def crossed_fields_carry_every_charge_the_same_way_at_the_same_speed():
    """An electron and a proton in the same fields drift together, and a reversed drift is false."""
    electric, field = quantity("1e3 V/m"), quantity("1 T")
    fields = ((_none, electric, _none), (_zero, _zero, field))
    drift = (quantity("1e3 m/s"), _rest, _rest)
    reversed_ = (-quantity("1e3 m/s"), _rest, _rest)
    along = (_none, _none, quantity("1e12 V/m"))
    sides = [_turn(m, q, electric, field, _rest) for m, q in ((_electron, -_e), (_proton, _e))]
    return (
        drift_law(drift, *fields)
        and not drift_law(reversed_, *fields)
        and not drift_law.applies(drift, along, fields[1])
        and not drift_speed.applies(_proton, _e, quantity("1e8 V/m"), field, _rest)
        and not drift_speed.applies(_proton, _e, _none, field, _rest)
        and not drift_speed.applies(_proton, _e, electric, -field, _rest)
        and abs(drift_speed(_proton, _e, electric, field, _rest) - drift[0]) < quantity("1e-9 m/s")
        and all(abs(x / t - drift[0]) < quantity("0.1 m/s") for t, x in sides)
    )


@theorem
def a_charge_let_go_in_crossed_fields_dips_along_the_electric_field_by_two_m_e_over_q_b_squared():
    """A proton goes along the field, an electron against it, and the depth depends on the mass.

    This holds the stepping to more than the drift does: the depth of the cycloid is not a fixed
    point, so a wrong force or a wrong clock would change it. The mass is the proton's or the
    electron's, which is 1836 times less, and so is the depth.
    """
    electric, field = quantity("1e3 V/m"), quantity("1 T")
    result = []
    for mass_, charge_ in ((_proton, _e), (_electron, -_e)):
        here = _follow(mass_, charge_, _rest, _rest, electric, field)
        deepest = 0 * _metre
        for _ in range(160):
            here = here.after(here.tick)
            deepest = max(deepest, here.q.place[1] * charge_ / abs(charge_), key=lambda x: x.value)
        result.append(deepest / (2 * mass_ * electric / (abs(charge_) * field**2)))
    return all(abs(r - 1) < exact("1e-3") for r in result)


def _sideways(mass_, charge_, speed, electric, field):
    """How far a charge has gone in y after 150 ticks, sent along x through crossed fields."""
    here = _follow(mass_, charge_, speed, _rest, electric, field)
    return here.after(here.tick * 150).q.place[1]


@theorem
def only_one_speed_goes_straight_through_crossed_fields():
    """Electron or proton, the speed E / B goes straight, and faster and slower ones bend apart."""
    electric, field = quantity("1e3 V/m"), quantity("1 mT")
    speed = filter_speed(electric, field)
    right = [_sideways(m, q, speed, electric, field) for m, q in ((_electron, -_e), (_proton, _e))]
    fast = _sideways(_proton, _e, speed * 2, electric, field)
    slower = _sideways(_proton, _e, speed / 2, electric, field)
    return (
        velocity_filter(speed, electric, field)
        and not velocity_filter(speed * 2, electric, field)
        and not velocity_filter.applies(_c, electric, field)
        and all(abs(y) < quantity("1e-12 m") for y in right)
        and fast * slower < quantity("0 m^2")
        and min(abs(fast), abs(slower)) > quantity("1 um")
    )


@theorem
def a_magnetic_bottle_turns_a_charge_back_where_the_formula_says():
    """A proton at pitch sine 3/5 goes out to 4/3 of the length of the bottle, and turns there."""
    strength, length, speed = quantity("1 T"), quantity("2.5 cm"), quantity("1e5 m/s")
    here = _follow(_proton, _e, speed * exact("3/5"), speed * exact("4/5"), _none, strength)
    here = (
        world(here.tick).add("q", here.q).let(moves, pushed_by(magnetic=bottle(strength, length)))
    )
    reached, last = 0 * _metre, here.q
    while True:
        here = here.after(here.tick)
        reached = max(reached, here.q.place[2], key=lambda x: x.value)
        if here.q.velocity[2] < _rest and last.velocity[2] > _rest:
            break
        last = here.q
    gyro = _magnetism.circle_radius(_proton * speed * exact("3/5"), _e, strength)
    kept = sqrt(sum(v**2 for v in here.q.velocity))
    return (
        magnetic_mirror(reached, length, exact("3/5"), gyro)
        and not magnetic_mirror(reached * 2, length, exact("3/5"), gyro)
        and not magnetic_mirror.applies(reached, length, exact("3/5"), length)
        and not magnetic_mirror.applies(reached, length, exact("2/5"), gyro)
        and not magnetic_mirror.applies(reached, length, 1, gyro)
        and not magnetic_mirror.applies(reached, length, exact("3/5"), -gyro)
        and abs(kept / speed - 1) < exact("1e-4")
    )


def _two_protons(speed):
    """Two protons a nanometre apart, the first moving along x at `speed`, under Coulomb's push."""
    still, start = (_rest,) * 3, quantity("1 nm")
    return (
        world(quantity("2 fs"))
        .add("a", charged_body(_proton, _e, (0 * _metre,) * 3, (speed, _rest, _rest)))
        .add("b", charged_body(_proton, _e, (start, 0 * _metre, 0 * _metre), still))
        .let(moves, coulomb_pushes)
    )


@theorem
def two_protons_pushing_apart_keep_their_momentum_and_energy():
    """Let go 1 nm apart, they gain the energy that the potential between them held."""
    later = _two_protons(_rest).after(quantity("300 fs"))
    gap = later.b.place[0] - later.a.place[0]
    held = _electrostatics.potential_energy(_e, _e, quantity("1 nm"))
    left = _electrostatics.potential_energy(_e, _e, gap)
    gained = sum(_proton * v**2 / 2 for one in (later.a, later.b) for v in one.velocity)
    return (
        abs(later.a.velocity[0] + later.b.velocity[0]) < quantity("1e-9 m/s")
        and abs((held - left) / gained - 1) < exact("1e-6")
        and gap > quantity("2 nm")
    )


@theorem
def a_charge_faster_than_a_tenth_of_light_is_refused_by_the_coulomb_rule():
    """The message says why, and nothing is followed."""
    try:
        _two_protons(quantity("1e8 m/s")).after(quantity("2 fs"))
    except ChemError as problem:
        return "not equal and opposite" in str(problem)
    return False


@theorem
def the_magnetic_push_between_two_moving_charges_is_not_equal_and_opposite():
    """One charge moves at the other, which moves across. Only one of them is pushed."""
    far, speed = quantity("1 nm"), quantity("1e6 m/s")
    k, nothing = _constants.vacuum_permeability / (4 * pi), 0 * far

    def field(velocity, away):
        size = sqrt(sum(x**2 for x in away))
        return tuple(k * _e / size**3 * part for part in _magnetism.cross(velocity, away))

    mover, crosser, no_e = (speed, _rest, _rest), (_rest, speed, _rest), (_none,) * 3
    on_crosser = _magnetism.force_on_charge(
        _e, crosser, no_e, field(mover, (far, nothing, nothing))
    )
    on_mover = _magnetism.force_on_charge(_e, mover, no_e, field(crosser, (-far, nothing, nothing)))
    share = (speed / _c) ** 2
    return (
        all(agrees(x, 0 * x) for x in on_crosser)
        and abs(abs(on_mover[1]) / _electrostatics.force(_e, _e, far) - share) < share / 1000
    )
