"""Charges that move in steady electric and magnetic fields, followed in time.

A charged body has a mass, a charge, a place, and a velocity. Rules push it by the Lorentz force
(`magnetism`) or the Coulomb force (`electrostatics`). Circles, helices, the E x B drift, the
velocity filter, and the magnetic mirror come out of following the body, and the formulas for
them are held against that. The bodies are slow: Newton's second law is used, and the range of
each law says where that stops.
"""

from totum.numbers.units import middle

use("sources")

# Constants of nature, and the programs whose laws this one builds on.
_constants = use("constants")
_c, _e = _constants.speed_of_light, _constants.elementary_charge
_magnetism = use("magnetism")
_electrostatics = use("electrostatics")
_relativity = use("relativity")
_particles = use("particles")

# A metre, and no speed, no electric field, and no magnetic field (a tesla, T,
# is its unit).
_metre, _rest, _none, _zero = quantity("1 m"), quantity("0 m/s"), quantity("0 V/m"), quantity("0 T")

# How many steps a charge takes in the time a magnetic field turns it by one
# radian.
_TICKS = 24

# The measured masses of the electron and proton, from `particles`.
_electron, _proton = _particles.electron.mass, _particles.proton.mass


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
    """The things in the world that are charged bodies, by name."""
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
        """The field at a place, or the field itself if it is even."""
        return field(place) if callable(field) else field

    @rule
    def lorentz_pushes(world_):
        """A steady field gives each charge the Lorentz force of `magnetism`, over its mass."""
        # Newton's second law: the velocity changes by the force over the mass.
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
        """The three parts of the field of the bottle at a place."""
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
    # Every pair of charged bodies pushes, so there must be at least one pair.
    held = _all(world_)
    if len(held) < 2:
        raise ChemError("it takes two charged bodies to push on each other")

    # Refuse a fast charge before anything moves.
    for name, one in held.items():
        if not slow(sqrt(sum(v**2 for v in one.velocity))):
            raise ChemError(
                f"{name} moves faster than a tenth of the speed of light; the magnetic push "
                "between moving charges is not equal and opposite, and this rule has no such push"
            )

    # Each body's velocity starts with no change, and gains the push of each
    # pair it is in.
    rates = {name: [_rest / quantity("1 s")] * 3 for name in held}
    names = list(held)
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            # The line from b to a, and its length.
            away = [x - y for x, y in zip(held[a].place, held[b].place, strict=True)]
            distance = sqrt(sum(x**2 for x in away))

            # Coulomb's force over the distance: times each part of that line,
            # it gives the push.
            size = _electrostatics.force(held[a].charge, held[b].charge, distance) / distance

            # a is pushed one way along the line and b the other: equal and
            # opposite.
            for name, sign in ((a, 1), (b, -1)):
                gained = [sign * size * x / held[name].mass for x in away]
                rates[name] = [r + g for r, g in zip(rates[name], gained, strict=True)]
    return {name: {"velocity": tuple(r)} for name, r in rates.items()}


def _follow(mass_, charge_, speed, along, electric, magnetic, tick=None):
    """A world with one charge at the origin, moving across and along z, in uniform fields.

    A tick is a 24th of the time in which the field could turn the motion by a radian. The fields
    are an electric one along y and a magnetic one along z, the sizes `electric` and `magnetic`.
    """
    # The charge starts at the origin, moving at `speed` along x and `along`
    # along z.
    start = charged_body(mass_, charge_, (0 * _metre,) * 3, (speed, _rest, along))
    push = pushed_by((_none, electric, _none), (_zero, _zero, magnetic))

    # The field turns the charge by a radian in m / (|q| B); unless told, a tick
    # is a 24th of that.
    tick = tick or middle(mass_) / (abs(charge_) * magnetic) / _TICKS
    return world(tick).add("q", start).let(moves, push)


def _turn(mass_, charge_, electric, field, speed):
    """Follow a charge round once, to where its sideways speed has changed sign twice.

    It gives the time of one turn, and how far the charge has gone along x by then. Numbers must
    be exact.
    """
    # Take one step first, so that the sideways speed is no longer exactly zero.
    here = _follow(mass_, charge_, speed, _rest, electric, field)
    tick = here.tick
    here = here.after(tick)
    before, crossings = here.q, 0
    while True:
        here = here.after(tick)
        now = here.q

        # The sideways speed changes sign twice in each full turn.
        if (before.velocity[1] > _rest) != (now.velocity[1] > _rest):
            crossings += 1
            if crossings == 2:
                # Find where it crossed zero, on a straight line between the
                # last two steps, and give the time and the place along x there.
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
        # An electron, a proton, and a body with four proton masses and two
        # charges, like a helium nucleus, each in a field and at a speed.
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


@law(
    when=_slow_turn,
    source=(
        "OpenStax, University Physics Volume 2, §11.3, Motion of a Charged Particle in "
        "a Magnetic Field"
    ),
)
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
        # Charges let go at rest, and moving with the drift or against it.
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

    # E and B are at right angles when the sum of the products of their parts is
    # zero.
    across = sum(e * b for e, b in zip(electric, magnetic, strict=True))
    size = lambda v: sqrt(sum(x**2 for x in v))  # noqa: E731
    return (
        size(magnetic) > 0 * size(magnetic)
        and agrees(across, 0 * across)
        and slow(size(electric) / size(magnetic))
    )


@law(
    when=_crossed_and_slow,
    source=(
        "Wikipedia, Guiding center, section Electric field, "
        "https://en.wikipedia.org/wiki/Guiding_center"
    ),
)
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


@law(
    when=_slow_filter,
    source=(
        "OpenStax, University Physics Volume 2, §11.7, Applications of Magnetic Forces "
        "and Fields (velocity selector)"
    ),
)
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


@law(
    when=_smooth,
    source=(
        "Wikipedia, Magnetic mirror, sections Mathematical derivation and Mirror "
        "ratios, https://en.wikipedia.org/wiki/Magnetic_mirror"
    ),
)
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

    # The energy of the charge, its rest energy included: E^2 = (p c)^2 + (m
    # c^2)^2.
    energy = sqrt((momentum * _c) ** 2 + (mass_ * _c**2) ** 2)
    return 2 * pi * energy / (abs(charge_) * field * _c**2)


def _a_charge_in_a_field(period, mass_, charge_, field, momentum):
    """The mass and the field are above zero, and the charge is not zero."""
    return _real(mass_, charge_, field)


@law(
    when=_a_charge_in_a_field,
    source=(
        "David Tong, Electromagnetism lecture notes, §5.4.2, Motion in Constant Fields,"
        " https://davidtong.org/teaching/electromagnetism/"
    ),
)
def relativistic_cyclotron(period, mass_, charge_, field, momentum):
    """The time of one turn is 2 pi E / (|q| B c^2), at any speed."""
    return agrees(period, relativistic_period(mass_, charge_, field, momentum))


_HILLAS = (
    "A M Hillas, The origin of ultra-high-energy cosmic rays, Annual Review of Astronomy and "
    "Astrophysics 22, 425 (1984), doi:10.1146/annurev.aa.22.090184.002233; in the form of Kotera "
    "and Olinto, Annual Review of Astronomy and Astrophysics 49, 119 (2011), arXiv:1101.4256, "
    "where it reads r_L <= R, that is E <= Z e B R c"
)


def largest_energy(charge_, field, size, moving=1):
    """The most energy a place of this `size` and `field` can hold on to (Hillas).

    The circle the charge follows must fit inside, which for one whose energy is far above its
    rest energy means |q| B R c. `moving` is the speed of whatever scatters the charge, as a share
    of light's: only that share of the limit is reached in practice, and left at 1 this is what
    the field can hold rather than what a shock can give.
    """
    return abs(charge_) * field * size * _c * moving


def _a_charge_held_in_a_place(held: bool, energy, charge_, field, size):
    """The energy, the field, and the size are above zero, and the charge is not zero."""
    return energy > 0 * energy and field > _zero and size > 0 * size and charge_ != 0 * charge_


@law(when=_a_charge_held_in_a_place, source=_HILLAS)
def stays_in_the_source(held: bool, energy, charge_, field, size):
    """A place holds a charge only while the circle it follows fits inside it (Hillas).

    That circle has the radius `magnetism.circle_radius` gives, and a charge far above its rest
    energy carries a momentum of E / c, so the place holds it exactly while E <= |q| B R c. The
    rest energy is left out, which costs nothing above a few times it.

    Necessary and not sufficient: a place that can hold a charge still has to accelerate it, and
    one that streams outwards faster than the charge turns leaves it less room than `size`.
    """
    radius = _magnetism.circle_radius(energy / _c, charge_, field)
    return held == (radius <= size)


# A microgauss and a kiloparsec, the units the criterion is usually quoted in, and an exavolt of
# energy, which is what one of each holds a single charge up to.
_MICROGAUSS, _KILOPARSEC = quantity("1e-10 T"), 1000 * _constants.parsec
_EXAVOLT = quantity("1 EeV")


@theorem
def a_microgauss_across_a_kiloparsec_holds_about_an_exavolt():
    """A charge of one stays inside such a place up to 0.93 EeV, the quoted one EeV per charge.

    A hundred times that energy makes a circle 108 kiloparsecs across, far wider than the disc of
    the Galaxy, which is why the highest-energy cosmic rays are looked for outside it.
    """
    most = largest_energy(_e, _MICROGAUSS, _KILOPARSEC) / _EXAVOLT
    wide = _magnetism.circle_radius(100 * _EXAVOLT / _c, _e, _MICROGAUSS) / _KILOPARSEC
    return exact("0.92") < most < exact("0.93") and abs(wide - 108) < 1


@theorem
def a_place_holds_a_charge_up_to_that_energy_and_no_further():
    """It holds one at half the limit and not one at twice it, and a neutral body, a place of no
    size, and no field at all are outside the law's range.

    Half and twice, rather than the limit itself, because the parsec carries the bound of the
    astronomical unit: at the limit the circle and the place are the same size to within that.
    """
    most = largest_energy(_e, _MICROGAUSS, _KILOPARSEC)
    case = (_e, _MICROGAUSS, _KILOPARSEC)
    return (
        stays_in_the_source(True, most / 2, *case)
        and stays_in_the_source(False, 2 * most, *case)
        and not stays_in_the_source.applies(True, most, 0 * _e, _MICROGAUSS, _KILOPARSEC)
        and not stays_in_the_source.applies(True, most, _e, _MICROGAUSS, 0 * _KILOPARSEC)
        and not stays_in_the_source.applies(True, most, _e, _zero, _KILOPARSEC)
    )


@theorem
def going_round_takes_the_time_of_the_formula_whatever_the_speed():
    """Ten times the speed gives a circle ten times as wide in the same time."""
    # A proton in a field of one tesla, timed at two speeds ten times apart.
    case = (_proton, _e, quantity("1 T"))
    slower = cyclotron_period.raw(*case, quantity("1e4 m/s"))
    faster = cyclotron_period.raw(*case, quantity("1e5 m/s"))

    # The radius of its circle at a speed: its momentum over its charge times
    # the field.
    # The same measured mass cancels from both radii, but bounds do not track
    # that correlation, so use its middle value for this exact ratio.
    proton_mass = middle(_proton)
    radius = lambda v: _magnetism.circle_radius(proton_mass * v, _e, quantity("1 T"))  # noqa: E731
    return (
        abs(faster / slower - 1) < exact("1e-6")
        and abs(faster / cyclotron_period(*case, quantity("1e5 m/s")) - 1) < exact("1e-6")
        and abs(radius(quantity("1e5 m/s")) / radius(quantity("1e4 m/s")) - 10) < exact("1e-9")
    )


@theorem
def the_period_is_refused_for_a_fast_charge_and_a_wrong_one_is_false():
    """At a tenth of light's speed or more the range stops it, and half or double is false."""
    # A proton at a slow speed, and at a third of the speed of light.
    case = (_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
    fast = (_proton, _e, quantity("1 T"), quantity("1e8 m/s"))
    right = cyclotron_period(*case)
    return (
        # The range refuses the fast proton, a field below zero, no speed, and a
        # negative mass.
        not cyclotron_law.applies(right, *fast)
        and not cyclotron_period.applies(*fast)
        and not cyclotron_period.applies(_proton, _e, quantity("-1 T"), quantity("1e5 m/s"))
        and not cyclotron_period.applies(_proton, _e, quantity("1 T"), quantity("0 m/s"))
        and not cyclotron_period.applies(-_proton, _e, quantity("1 T"), quantity("1e5 m/s"))
        # Within the range, the right period holds, and half or double of it
        # does not.
        and cyclotron_law(right, *case)
        and not cyclotron_law(right / 2, *case)
        and not cyclotron_law(right * 2, *case)
    )


# The papers that the measured numbers below come from.
# Hanneke, Fogwell Hoogerheide and Gabrielse, arXiv:1009.4831, Table I


@theorem
def a_single_electron_in_a_penning_trap_turns_at_150_ghz():
    """Table I gives 5.36 T and a cyclotron frequency of 150.0 GHz, as typical values.

    Each is one unit of its last printed digit. The trap shifts the frequency by about
    v_z^2 / (2 f), a millionth of it with the table's 200 MHz axial frequency, below that
    rounding. The table does not say how the field was found, so the two may not be independent.
    The speed of 1e6 m/s is only there to meet the range; the period does not depend on it.
    """
    # The field of the trap, and how often the electron goes round (a GHz is 1e9
    # times a second).
    field, frequency = (
        measured("5.36(1) T", "hanneke-1009-4831"),
        measured("150.0(1) GHz", "hanneke-1009-4831"),
    )
    mass_, speed = _particles.electron.mass, quantity("1e6 m/s")

    # One turn takes one over the frequency; twice that is false.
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
    # The field of the ring, and the momentum of a muon in it (a GeV, a billion
    # electronvolts, over the speed of light is a momentum).
    mass_, field = _particles.muon.mass, measured("1.4513(1) T", "bennett-2006")
    momentum = measured("3.094(1) GeV", "bennett-2006") / _c

    # The time of one turn that the paper gives.
    seen = measured("149(1) ns", "bennett-2006")

    # The slow formula, at a slow speed, which its period does not depend on.
    slow_one = cyclotron_period(mass_, _e, field, quantity("1e5 m/s"))
    return (
        # The radius follows from the momentum and the field. The relativistic
        # period fits, the slow law is out of range for the muons, and its
        # period is over 25 times too short.
        agrees(
            _magnetism.circle_radius(momentum, _e, field), measured("7.112(1) m", "bennett-2006")
        )
        and relativistic_cyclotron(seen, mass_, _e, field, momentum)
        and not cyclotron_law.applies(seen, mass_, _e, field, _c * exact("0.9994"))
        and seen / slow_one > 25
    )


@theorem
def a_relativistic_turn_needs_a_mass_a_field_and_a_charge():
    """A field of zero, a mass of zero, and a charge of zero are refused, not found wrong."""
    case = (_proton, _e, quantity("1 T"), quantity("1e-22 kg m/s"))
    period = relativistic_period(*case)
    return relativistic_cyclotron.applies(period, *case) and not any(
        relativistic_cyclotron.applies(period, *other)
        for other in (
            (_proton, _e, quantity("0 T"), case[3]),
            (0 * _proton, _e, case[2], case[3]),
            (_proton, 0 * _e, case[2], case[3]),
        )
    )


@theorem
def at_low_speed_the_relativistic_period_is_the_slow_one_and_carries_the_energy():
    """It differs by the factor gamma, 5.6e-8 here. The energy it gives is that of `relativity`."""
    speed, field = quantity("1e5 m/s"), quantity("1 T")

    # A proton at 1e5 m/s, a three-thousandth of the speed of light.
    momentum = _relativity.momentum(_proton, speed)
    fast_one = relativistic_period(_proton, _e, field, momentum)

    # Work the energy back out of the period: E = |q| B c^2 T / (2 pi).
    energy = _e * field * _c**2 * fast_one / (2 * pi)
    return (
        exact("1e-8") < fast_one / cyclotron_period(_proton, _e, field, speed) - 1 < exact("1e-7")
        and relativistic_cyclotron(fast_one, _proton, _e, field, momentum)
        and agrees(energy, _relativity.energy(_proton, speed))
    )


@theorem
def a_charge_that_also_moves_along_the_field_winds_a_helix():
    """Along the field it keeps its speed. Across, it goes out one diameter and comes back."""
    # A proton across a 1 T field at 1e5 m/s, and along it at half that.
    field, across, along = quantity("1 T"), quantity("1e5 m/s"), quantity("5e4 m/s")
    here = _follow(_proton, _e, across, along, _none, field)

    # Follow it for 160 ticks, a little over one turn, keeping its widest reach
    # from the z axis.
    widest = 0 * _metre
    for _ in range(160):
        here = here.after(here.tick)
        widest = max(
            widest, sqrt(here.q.place[0] ** 2 + here.q.place[1] ** 2), key=lambda x: x.value
        )

    # The radius of the circle it goes round; the widest point is a diameter
    # from the start.
    radius = _magnetism.circle_radius(_proton * across, _e, field)
    return (
        # It reaches out a diameter, and keeps its speed along the field, and
        # moves at that speed.
        abs(widest / (2 * radius) - 1) < exact("1e-3")
        and abs(here.q.velocity[2] / along - 1) < exact("1e-12")
        and abs(here.q.place[2] / (along * here.time) - 1) < exact("1e-12")
    )


@theorem
def crossed_fields_carry_every_charge_the_same_way_at_the_same_speed():
    """An electron and a proton in the same fields drift together, and a reversed drift is false."""
    electric, field = quantity("1e3 V/m"), quantity("1 T")

    # E along y and B along z, so the drift, E / B = 1e3 m/s, is along x.
    fields = ((_none, electric, _none), (_zero, _zero, field))
    drift = (quantity("1e3 m/s"), _rest, _rest)
    reversed_ = (-quantity("1e3 m/s"), _rest, _rest)

    # A strong electric field along B is not across it, which is out of range.
    along = (_none, _none, quantity("1e12 V/m"))

    # An electron and a proton, each let go at rest and followed for one turn.
    sides = [_turn(m, q, electric, field, _rest) for m, q in ((_electron, -_e), (_proton, _e))]
    return (
        drift_law(drift, *fields)
        and not drift_law(reversed_, *fields)
        and not drift_law.applies(drift, along, fields[1])
        and not drift_speed.applies(_proton, _e, quantity("1e8 V/m"), field, _rest)
        and not drift_speed.applies(_proton, _e, _none, field, _rest)
        and not drift_speed.applies(_proton, _e, electric, -field, _rest)
        and abs(drift_speed(_proton, _e, electric, field, _rest) - drift[0]) < quantity("1e-9 m/s")
        # Each went E / B along x over its turn, to within 0.1 m/s.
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

    # Follow a proton and an electron from rest for 160 ticks, keeping the
    # furthest each goes the way it is pushed: along the electric field for the
    # proton, against it for the electron.
    result = []
    for mass_, charge_ in ((_proton, _e), (_electron, -_e)):
        here = _follow(mass_, charge_, _rest, _rest, electric, field)
        deepest = 0 * _metre
        for _ in range(160):
            here = here.after(here.tick)
            deepest = max(deepest, here.q.place[1] * charge_ / abs(charge_), key=lambda x: x.value)

        # Compare that with 2 m E / (|q| B^2), the depth of the cycloid.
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

    # The speed E / B, here 1e6 m/s.
    speed = filter_speed(electric, field)

    # At that speed an electron and a proton go straight; at double or half it,
    # a proton bends.
    right = [_sideways(m, q, speed, electric, field) for m, q in ((_electron, -_e), (_proton, _e))]
    fast = _sideways(_proton, _e, speed * 2, electric, field)
    slower = _sideways(_proton, _e, speed / 2, electric, field)
    return (
        velocity_filter(speed, electric, field)
        and not velocity_filter(speed * 2, electric, field)
        and not velocity_filter.applies(_c, electric, field)
        and all(abs(y) < quantity("1e-12 m") for y in right)
        # The fast and the slow proton bend to opposite sides, each by more than
        # a micrometre.
        and fast * slower < quantity("0 m^2")
        and min(abs(fast), abs(slower)) > quantity("1 um")
    )


@theorem
def a_magnetic_bottle_turns_a_charge_back_where_the_formula_says():
    """A proton at pitch sine 3/5 goes out to 4/3 of the length of the bottle, and turns there."""
    # A 1 T bottle 2.5 cm long, and a proton at 1e5 m/s.
    strength, length, speed = quantity("1 T"), quantity("2.5 cm"), quantity("1e5 m/s")

    # Its velocity is 3/5 across the field and 4/5 along it, so the sine of its
    # pitch is 3/5.
    here = _follow(_proton, _e, speed * exact("3/5"), speed * exact("4/5"), _none, strength)

    # The same proton, now in the field of the bottle instead of a uniform one.
    here = (
        world(here.tick).add("q", here.q).let(moves, pushed_by(magnetic=bottle(strength, length)))
    )

    # Follow it until its speed along z turns from forward to backward, keeping
    # its furthest z.
    reached, last = 0 * _metre, here.q
    while True:
        here = here.after(here.tick)
        reached = max(reached, here.q.place[2], key=lambda x: x.value)
        if here.q.velocity[2] < _rest and last.velocity[2] > _rest:
            break
        last = here.q

    # The radius of its circle at the middle, and its speed at the end, which a
    # magnetic field cannot change.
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
    # Let them go at rest, and follow them for 300 fs (a femtosecond, fs, is
    # 1e-15 s).
    later = _two_protons(_rest).after(quantity("300 fs"))
    gap = later.b.place[0] - later.a.place[0]

    # The potential energy at the start and at the end; what was lost must have
    # become motion.
    held = _electrostatics.potential_energy(_e, _e, quantity("1 nm"))
    left = _electrostatics.potential_energy(_e, _e, gap)
    gained = sum(_proton * v**2 / 2 for one in (later.a, later.b) for v in one.velocity)
    return (
        # Their momenta cancel, the energy adds up, and they have flown more
        # than 2 nm apart.
        abs(later.a.velocity[0] + later.b.velocity[0]) < quantity("1e-9 m/s")
        and abs((held - left) / gained - 1) < exact("1e-6")
        and gap > quantity("2 nm")
    )


@theorem
def a_charge_faster_than_a_tenth_of_light_is_refused_by_the_coulomb_rule():
    """The message says why, and nothing is followed."""
    # Send one proton at a third of the speed of light; the rule must refuse it.
    try:
        _two_protons(quantity("1e8 m/s")).after(quantity("2 fs"))
    except ChemError as problem:
        return "not equal and opposite" in str(problem)
    return False


@theorem
def the_magnetic_push_between_two_moving_charges_is_not_equal_and_opposite():
    """One charge moves at the other, which moves across. Only one of them is pushed."""
    far, speed = quantity("1 nm"), quantity("1e6 m/s")

    # mu0 / (4 pi), the constant in the magnetic field of a moving charge (Biot
    # and Savart).
    k, nothing = _constants.vacuum_permeability / (4 * pi), 0 * far

    def field(velocity, away):
        """The magnetic field of a charge moving at `velocity`, at a place
        `away` from it."""
        size = sqrt(sum(x**2 for x in away))
        return tuple(k * _e / size**3 * part for part in _magnetism.cross(velocity, away))

    # One proton moves along x, straight at the other, which moves along y. No
    # electric field.
    mover, crosser, no_e = (speed, _rest, _rest), (_rest, speed, _rest), (_none,) * 3

    # A moving charge makes no magnetic field straight ahead of it, so the
    # crosser feels nothing.
    on_crosser = _magnetism.force_on_charge(
        _e, crosser, no_e, field(mover, (far, nothing, nothing))
    )

    # The crosser's field does push the mover.
    on_mover = _magnetism.force_on_charge(_e, mover, no_e, field(crosser, (-far, nothing, nothing)))

    # That push is (v / c)^2 of the Coulomb push between them.
    share = (speed / _c) ** 2
    return (
        all(agrees(x, 0 * x) for x in on_crosser)
        and abs(abs(on_mover[1]) / _electrostatics.force(_e, _e, far) - share) < share / 1000
    )
