"""Electric charges at rest. Places are written as (x, y, z)."""

from totum import *

_constants = use("constants")
_k, _eps = _constants.coulomb, _constants.vacuum_permittivity
_electromagnetism = use("electromagnetism")
_mechanics = use("mechanics")
_particles = use("particles")


def force(charge_a, charge_b, distance):
    """The force between two charges. Positive pushes them apart, and negative pulls."""
    return _k * charge_a * charge_b / distance**2


@law
def coulomb_law(force_, charge_a, charge_b, distance):
    """The force between charges at rest falls with the square of the distance."""
    return agrees(force_, force(charge_a, charge_b, distance))


def field(charges, place):
    """The electric field at a place, adding up every charge (superposition).

    `charges` lists pairs of a charge and its place.
    """
    total = [quantity("0 V/m")] * 3
    for charge_, where in charges:
        offset = [a - b for a, b in zip(place, where, strict=True)]
        distance = sqrt(sum(step**2 for step in offset))
        total = [
            sum_ + _k * charge_ * step / distance**3
            for sum_, step in zip(total, offset, strict=True)
        ]
    return tuple(total)


def potential(charges, place):
    """The energy per charge at a place, set to zero far away."""
    result = quantity("0 V")
    for charge_, where in charges:
        offset = [a - b for a, b in zip(place, where, strict=True)]
        result += _k * charge_ / sqrt(sum(step**2 for step in offset))
    return result


def potential_energy(charge_a, charge_b, distance):
    """The energy stored in a pair of charges, set to zero far apart."""
    return _k * charge_a * charge_b / distance


def closest_approach(charge_a, charge_b, energy):
    """How near a light body comes to a heavy one that repels it, when aimed straight at it."""
    if not charge_a * charge_b > 0 * charge_a * charge_b:
        raise ChemError("charges of opposite sign attract, so nothing stops them")
    return _k * charge_a * charge_b / energy


def _add_up_a_shell(charge_, radius, distance):
    """Cut a charged shell into 1600 equal pieces, and add up the push of every one."""
    rings = around = 40
    here = (0 * radius, 0 * radius, distance)
    pieces = []
    for i in range(rings):
        # Slices of equal thickness cut a sphere into bands of equal area.
        height = exact(2 * i + 1) / rings - 1
        width = sqrt(1 - height**2)
        for j in range(around):
            angle = 2 * pi * j / around
            place = (radius * width * cos(angle), radius * width * sin(angle), radius * height)
            pieces.append((charge_ / (rings * around), place))
    return field(pieces, here)[2]


def _outside(charge_, radius, distance):
    """The place is further from the centre than twice the radius of the shell."""
    return distance > 2 * radius


@reduction(
    of=_add_up_a_shell,
    when=_outside,
    tried=[
        (quantity("1 uC"), quantity("10 cm"), quantity("25 cm")),
        (quantity("-3 uC"), quantity("1 m"), quantity("9 m")),
    ],
    within=exact("0.001"),
)
def field_of_shell(charge_, radius, distance):
    """From outside, a charged shell acts as if all of its charge sat at the centre (Newton).

    It holds right down to the surface. The range leaves out places so near that the pieces of
    the raw sum, and not the shell, would decide the answer.
    """
    return _k * charge_ / distance**2


def flux_through_sphere(charge_, radius, offset, rings=200):
    """The field leaving a sphere with a charge inside, `offset` away from its centre.

    It adds up rings of equal area, so it is an estimate: good to one part in 10,000 while the
    charge is no further than half the radius from the centre.
    """
    total = quantity("0 V m")
    for i in range(rings):
        u = exact(2 * i + 1) / rings - 1
        distance = sqrt(radius**2 + offset**2 - 2 * radius * offset * u)
        outward = _k * charge_ * (radius - offset * u) / distance**3
        total += outward * 4 * pi * radius**2 / rings
    return total


_e = _constants.elementary_charge
_nanometre, _nothing = quantity("1 nm"), quantity("0 m")


@theorem
def electricity_beats_gravity_by_42_powers_of_ten():
    """Two electrons repel 4.17e42 times more strongly than they attract."""
    mass_ = _particles.electron.mass
    push = force(-_e, -_e, _nanometre)
    pull = _mechanics.gravity(mass_, mass_, _nanometre)
    return coulomb_law(push, _e, _e, _nanometre) and abs(push / pull - exact("4.166e42")) < exact(
        "0.002e42"
    )


@theorem
def the_field_of_one_charge_obeys_gauss():
    """Around a centred charge the field is the same everywhere on a sphere."""
    outward = field([(_e, (_nothing, _nothing, _nothing))], (_nanometre, _nothing, _nothing))[0]
    return _electromagnetism.gauss_law(outward * 4 * pi * _nanometre**2, _e)


@theorem
def inside_a_shell_there_is_no_field():
    """The pieces cancel there, so the formula for outside must refuse it."""
    charge_, radius, distance = quantity("1 uC"), quantity("1 m"), quantity("30 cm")
    inside = field_of_shell.raw(charge_, radius, distance)
    return not field_of_shell.applies(charge_, radius, distance) and (
        abs(inside) < _k * charge_ / radius**2 / 1000
    )


@theorem
def it_does_not_matter_where_inside_the_charge_sits():
    flux = flux_through_sphere(_e, _nanometre, _nanometre / 2)
    return abs(flux * _eps / _e - 1) < exact("0.0001")


@theorem
def opposite_charges_cancel_halfway_in_potential_but_not_in_field():
    left, right = (-_nanometre, _nothing, _nothing), (_nanometre, _nothing, _nothing)
    pair, middle = [(_e, left), (-_e, right)], (_nothing, _nothing, _nothing)
    return (
        agrees(potential(pair, middle), quantity("0 V"))
        and field(pair, middle)[0] > quantity("1e9 V/m")
        and potential_energy(_e, -_e, _nanometre) < quantity("0 J")
    )


@theorem
def alpha_particles_stop_outside_the_gold_nucleus():
    """A 5 MeV alpha particle gets no closer than about 45.5 fm. The nucleus is about 7 fm wide
    from centre to edge."""
    nearest = closest_approach(2 * _e, 79 * _e, quantity("5 MeV"))
    return abs(nearest - quantity("45.5 fm")) < quantity("0.1 fm")


@theorem
def a_positive_charge_pushes_away_from_itself():
    charge_at = (_nanometre, _nothing, _nothing)
    beyond, before = (2 * _nanometre, _nothing, _nothing), (_nothing, _nothing, _nothing)
    expected = force(_e, _e, _nanometre) / _e
    return agrees(field([(_e, charge_at)], beyond)[0], expected) and agrees(
        field([(_e, charge_at)], before)[0], -expected
    )
