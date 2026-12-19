"""Steady currents and the magnetic fields around them. Directions are written as (x, y, z)."""

_constants = use("constants")
_counting = use("counting")
_e, _mu = _constants.elementary_charge, _constants.vacuum_permeability
_electromagnetism = use("electromagnetism")
_mechanics = use("mechanics")
_electron = use("particles").electron.mass


def field_of_wire(current, distance):
    """The magnetic field around a long straight wire. It circles the wire."""
    return _mu * current / (2 * pi * distance)


def field_in_coil(current, turns_per_length):
    """The magnetic field inside a long coil. It points along the coil."""
    return _mu * turns_per_length * current


def cross(a, b):
    """The cross product: at right angles to both directions."""
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def force_on_charge(charge_, velocity, electric, magnetic):
    """The force on a moving charge, in each direction (Lorentz)."""
    # The magnetic push, v x B, is at right angles both to the motion and to
    # the field.
    push = cross(velocity, magnetic)
    return tuple(charge_ * (e + p) for e, p in zip(electric, push, strict=True))


@law(
    always=(
        "The Lorentz force is the force on a point charge, for every charge, velocity, "
        "and pair of fields."
    ),
    source="OpenStax, University Physics Volume 2, §11.2, Magnetic Fields and Lines",
)
def lorentz_force(force, charge_, velocity, electric, magnetic):
    """Electric fields push a charge along them, and magnetic fields push it sideways."""
    expected = force_on_charge(charge_, velocity, electric, magnetic)
    return all(agrees(f, x) for f, x in zip(force, expected, strict=True))


def circle_radius(momentum, charge_, magnetic):
    """The radius of the circle that a charge follows across a magnetic field, at any speed."""
    return momentum / (abs(charge_) * magnetic)


def force_between_wires(current_a, current_b, distance, length):
    """The pull between two parallel wires whose currents run the same way."""
    return field_of_wire(current_a, distance) * current_b * length


_voltage, _turns, _time = unknown("voltage", "V"), unknown("turns"), unknown("time", "s")
_before, _after = unknown("before", "Wb"), unknown("after", "Wb")


def _coil(voltage, turns, flux_before, flux_after, time):
    """The number of turns and the elapsed time are positive."""
    return turns > 0, time > 0


@law(
    when=_coil,
    over=(_voltage, _turns, _before, _after, _time),
    from_=[(_electromagnetism.faraday_integral, (_voltage * _time, _turns * (_after - _before)))],
    example=[
        _voltage == quantity("-5 V"),
        _turns == 100,
        _before == quantity("0.02 Wb"),
        _after == quantity("0.03 Wb"),
        _time == quantity("0.2 s"),
    ],
    agreement=True,
)
def induction(voltage, turns, flux_before, flux_after, time):
    """A coil's average voltage opposes the change in flux through its turns.

    Each turn sees the same flux, so the linked change is the change per turn
    times the number of turns. The voltage is averaged over the given time.
    """
    return voltage * time, turns * (flux_before - flux_after)


# One ampere and one metre, the sizes most theorems below use.
_ampere, _metre = quantity("1 A"), quantity("1 m")


@theorem
def the_field_of_a_wire_obeys_ampere():
    """Around a circle the field is the same everywhere."""
    # The field 1 m from the wire, added up along a circle of that radius.
    around = field_of_wire(_ampere, _metre) * 2 * pi * _metre
    return _electromagnetism.ampere_maxwell_law(around, _ampere, quantity("0 V m/s"))


@theorem
def the_old_definition_of_the_ampere_still_holds():
    """Until 2019, two wires a metre apart fixed the ampere by a force of 2e-7 N per metre."""
    force = force_between_wires(_ampere, _ampere, _metre, _metre)
    return abs(force / quantity("2e-7 N") - 1) < exact("1e-8")


@theorem
def magnetic_fields_do_no_work():
    """The push is at right angles to the motion, so a charge turns but keeps its speed."""
    velocity = tuple(quantity(v) for v in ("3 m/s", "4 m/s", "12 m/s"))
    magnetic = tuple(quantity(b) for b in ("1 T", "-2 T", "5 T"))
    still = (quantity("0 V/m"),) * 3
    force = force_on_charge(_e, velocity, still, magnetic)

    # Power is force times velocity, so a push at right angles to the motion
    # gives none.
    power = sum(f * v for f, v in zip(force, velocity, strict=True))
    return lorentz_force(force, _e, velocity, still, magnetic) and agrees(power, quantity("0 W"))


@theorem
def crossed_fields_let_one_speed_through():
    """J. J. Thomson used this to measure electrons."""
    nothing, speed = quantity("0 m/s"), quantity("1e6 m/s")

    # An electron at 1e6 m/s along x, with an electric field along y and a
    # magnetic one along z. Their pushes cancel when the speed is E / B, here
    # 1e4 V/m over 0.01 T.
    force = force_on_charge(
        -_e,
        (speed, nothing, nothing),
        (quantity("0 V/m"), quantity("1e4 V/m"), quantity("0 V/m")),
        (quantity("0 T"), quantity("0 T"), quantity("0.01 T")),
    )
    return all(agrees(part, quantity("0 N")) for part in force)


@theorem
def a_turning_charge_obeys_newton():
    """In a circle, force is mass times speed squared over radius, as in `mechanics`."""
    speed, magnetic = quantity("1e6 m/s"), quantity("1 mT")

    # An electron at 1e6 m/s in a field of 1 mT turns on a circle of radius
    # m v / (e B).
    radius = circle_radius(_mechanics.momentum(_electron, speed), -_e, magnetic)
    return _mechanics.newton_second(_e * speed * magnetic, _electron, speed**2 / radius) and (
        abs(radius - quantity("5.69 mm")) < quantity("0.01 mm")
    )


@theorem
def a_coil_turns_motion_into_voltage():
    """A flux growing from 0.02 to 0.03 Wb in 0.2 s drives -5 V round 100 turns.

    Each turn gives -0.05 V, and the turns add up like batteries in a row.
    """
    voltage, before, after = quantity("-5 V"), quantity("0.02 Wb"), quantity("0.03 Wb")
    return (
        induction(voltage, 100, before, after, quantity("0.2 s"))
        and not induction.applies(voltage, 0, before, after, quantity("0.2 s"))
        and not induction.applies(voltage, 100, before, after, quantity("0 s"))
    )


@theorem
def a_coil_with_1000_turns_per_metre_gives_over_a_millitesla():
    """A long coil of 1000 turns a metre, carrying 1 A, has 1.257 mT inside.

    That is the permeability of the vacuum times 1000 A/m.
    """
    inside = field_in_coil(_ampere, quantity("1000 m^-1"))
    return quantity("1.25 mT") < inside < quantity("1.26 mT")
