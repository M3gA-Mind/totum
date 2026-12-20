"""Electric charges at rest. Places are written as (x, y, z)."""

_constants = use("constants")
_counting = use("counting")

# Coulomb's constant, k = 1 / (4 pi eps), sets the strength of the force
# between charges.
_k, _eps = _constants.coulomb, _constants.vacuum_permittivity
# Rational model value for the exact force and potential used in symbolic proofs.
_k_exact = quantity("8.9875517923e9 N m^2 C^-2")
_electromagnetism = use("electromagnetism")
_mechanics = use("mechanics")
_particles = use("particles")


def force(charge_a, charge_b, distance):
    """The force between two charges. Positive pushes them apart, and negative pulls."""
    return _k * charge_a * charge_b / distance**2


def force_exact(charge_a, charge_b, distance):
    """Coulomb force between two point charges, using exact rational k."""
    return _k_exact * charge_a * charge_b / distance**2


def _separated(_force, _charge_a, _charge_b, distance):
    """Two point charges are at a positive separation."""
    return distance > 0 * distance


@law(when=_separated, source="OpenStax, University Physics Volume 2, §5.3, Coulomb's Law")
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

        # Each charge adds a field k q / d^2 that points away from it, along the
        # offset.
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

        # Each charge adds k q / d. Potentials are numbers, not arrows, so they
        # simply add.
        result += _k * charge_ / sqrt(sum(step**2 for step in offset))
    return result


def potential_energy(charge_a, charge_b, distance):
    """The energy stored in a pair of charges, set to zero far apart."""
    return _k * charge_a * charge_b / distance


def potential_energy_exact(charge_a, charge_b, distance):
    """Coulomb potential energy between two point charges, using exact rational k."""
    return _k_exact * charge_a * charge_b / distance


def closest_approach(charge_a, charge_b, energy):
    """How near a light body comes to a heavy one that repels it, when aimed straight at it."""
    if not charge_a * charge_b > 0 * charge_a * charge_b:
        raise ChemError("charges of opposite sign attract, so nothing stops them")
    return _k * charge_a * charge_b / energy


def _add_up_a_shell(charge_, radius, distance):
    """Cut a charged shell into 1600 equal pieces, and add up the push of every one."""
    # 40 bands from pole to pole, each cut into 40 pieces round the axis.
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
    # Two shells to hold the shortcut against: a small positive one and a large
    # negative one.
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
    _counting.no_truth_values(rings=rings)
    total = quantity("0 V m")
    for i in range(rings):
        u = exact(2 * i + 1) / rings - 1

        # The ring at height u, as a share of the radius: its distance from the
        # charge, and the part of the charge's field that points straight out of
        # the sphere there.
        distance = sqrt(radius**2 + offset**2 - 2 * radius * offset * u)
        outward = _k * charge_ * (radius - offset * u) / distance**3

        # Each ring covers an equal share of the sphere's area, 4 pi r^2.
        total += outward * 4 * pi * radius**2 / rings
    return total


# The charge of a proton. An electron carries minus this.
_e = _constants.elementary_charge
_nanometre, _nothing = quantity("1 nm"), quantity("0 m")


@theorem
def electricity_beats_gravity_by_42_powers_of_ten():
    """Two electrons repel 4.17e42 times more strongly than they attract."""
    mass_ = _particles.electron.mass

    # Both forces fall with the square of the distance, so their ratio is the
    # same at any distance.
    push = force(-_e, -_e, _nanometre)
    pull = _mechanics.gravity(mass_, mass_, _nanometre)
    return coulomb_law(push, _e, _e, _nanometre) and abs(push / pull - exact("4.166e42")) < exact(
        "0.002e42"
    )


@theorem
def coulombs_law_refuses_zero_or_negative_separation():
    """The point-charge formula only takes a positive separation."""
    separated = quantity("1 nm")
    zero = quantity("0 m")
    return coulomb_law.applies(force(_e, _e, separated), _e, _e, separated) and not (
        coulomb_law.applies(quantity("0 N"), _e, _e, zero)
        or coulomb_law.applies(quantity("0 N"), _e, _e, -separated)
    )


@theorem
def the_field_of_one_charge_obeys_gauss():
    """Around a centred charge the field is the same everywhere on a sphere."""
    outward = field([(_e, (_nothing, _nothing, _nothing))], (_nanometre, _nothing, _nothing))[0]

    # The field 1 nm away, times the area of a sphere of that radius, is the
    # flux leaving it.
    return _electromagnetism.gauss_law(outward * 4 * pi * _nanometre**2, _e)


@theorem
def inside_a_shell_there_is_no_field():
    """The pieces cancel there, so the formula for outside must refuse it."""
    charge_, radius, distance = quantity("1 uC"), quantity("1 m"), quantity("30 cm")

    # 30 cm from the centre of a shell of radius 1 m, the pieces should cancel
    # almost entirely.
    inside = field_of_shell.raw(charge_, radius, distance)
    return not field_of_shell.applies(charge_, radius, distance) and (
        abs(inside) < _k * charge_ / radius**2 / 1000
    )


@theorem
def it_does_not_matter_where_inside_the_charge_sits():
    """A charge sends the same flux through a sphere wherever inside it sits.

    Here it sits half a radius from the centre, so the field on the sphere is
    far from even. The flux is still what Gauss's law says.
    """
    # Gauss's law: the flux times eps is the charge inside.
    flux = flux_through_sphere(_e, _nanometre, _nanometre / 2)
    return abs(flux * _eps / _e - 1) < exact("0.0001")


@theorem
def opposite_charges_cancel_halfway_in_potential_but_not_in_field():
    """Halfway between +e and -e the potential is zero, but the field is not.

    The two fields both point from + to -, so they add. The pair has negative
    energy: it takes work to pull them apart.
    """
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
    # An alpha particle carries 2e and gold has 79 protons. The alpha stops
    # where all its 5 MeV has turned into the energy of the two charges.
    nearest = closest_approach(2 * _e, 79 * _e, quantity("5 MeV"))
    return abs(nearest - quantity("45.5 fm")) < quantity("0.1 fm")


@theorem
def a_positive_charge_pushes_away_from_itself():
    """The field of a positive charge points away from it on both sides.

    Beyond the charge it points outwards along x, and before the charge it
    points back along -x.
    """
    charge_at = (_nanometre, _nothing, _nothing)
    beyond, before = (2 * _nanometre, _nothing, _nothing), (_nothing, _nothing, _nothing)
    expected = force(_e, _e, _nanometre) / _e
    return agrees(field([(_e, charge_at)], beyond)[0], expected) and agrees(
        field([(_e, charge_at)], before)[0], -expected
    )


def _coordinates(place):
    """Require three length coordinates measured from the expansion origin."""
    if (
        not isinstance(place, (list, tuple))
        or len(place) != 3
        or any(not isinstance(x, Quantity) or x.dimension != _nothing.dimension for x in place)
    ):
        raise ChemError("each multipole position needs three length coordinates")


def _outside_sources(fields, charges, place):
    """The observation radius is positive and exceeds the radius of every source charge."""
    if not isinstance(charges, (list, tuple)):
        raise ChemError("the multipole charges need a list or tuple of charge and position pairs")
    _coordinates(place)
    r2 = sum(x**2 for x in place)
    if not r2 > 0 * r2:
        return False
    for source in charges:
        if not isinstance(source, (list, tuple)) or len(source) != 2:
            raise ChemError("each multipole source needs a charge and a position")
        _coordinates(source[1])
        if not r2 > sum(x**2 for x in source[1]):
            return False
    return True


def multipole_fields(charges, place):
    """Return the monopole, dipole, and quadrupole terms of an exterior electrostatic field.

    Use a list or tuple of (charge, position) pairs, with all positions measured
    from one origin. This returns individual terms of the convergent Coulomb
    expansion. Higher terms may be needed to approximate the full field.
    """
    if not _outside_sources((), charges, place):
        raise ChemError("the observation radius must be positive and outside the source charges")

    radius = sqrt(sum(x**2 for x in place))
    direction = tuple(x / radius for x in place)
    monopole = [quantity("0 C/m^2")] * 3
    dipole = monopole.copy()
    quadrupole = monopole.copy()
    # For each charge form its contribution to p = q a and
    # Q_ij = q(3 a_i a_j - |a|² δ_ij), then contract Q with the ray.
    for charge_, where in charges:
        if not isinstance(charge_, Quantity) or charge_.dimension != _e.dimension:
            raise ChemError("each multipole source needs a quantity of charge")
        along = sum(x * n for x, n in zip(where, direction, strict=True))
        size2 = sum(x**2 for x in where)
        for i, (a, n) in enumerate(zip(where, direction, strict=True)):
            monopole[i] += charge_ * n / radius**2
            dipole[i] += charge_ * (3 * along * n - a) / radius**3
            # E_Q = k [(5/2)(n·Qn)n - Qn]/r⁴.
            quadrupole[i] += (
                charge_ * (3 * (5 * along**2 - size2) * n - 6 * along * a) / (2 * radius**4)
            )
    return tuple(tuple(_k * x for x in term) for term in (monopole, dipole, quadrupole))


@law(
    when=_outside_sources,
    source=(
        "David Tong, Electromagnetism lecture notes, §2.2.3, General Charge "
        "Distributions, https://davidtong.org/teaching/electromagnetism/"
    ),
)
def electric_multipoles(fields, charges, place):
    """The first three exterior Coulomb field terms decay as 1/r², 1/r³, and 1/r⁴.

    These are the monopole, electric dipole, and trace-free electric quadrupole
    terms. Certification from Coulomb's law waits on #321 for expanding the
    potential in source radius over observation radius and differentiating its
    coefficients in a named law.
    """
    if (
        not isinstance(fields, (list, tuple))
        or len(fields) != 3
        or any(not isinstance(vector, (list, tuple)) or len(vector) != 3 for vector in fields)
    ):
        raise ChemError("the multipole fields need three vectors with three components each")
    expected = multipole_fields(charges, place)
    return all(
        agrees(a, b)
        for actual, term in zip(fields, expected, strict=True)
        for a, b in zip(actual, term, strict=True)
    )


@theorem
def a_pair_of_equal_charges_has_a_quadrupole_but_no_dipole():
    """On the charge axis the quadrupole field is 6 k q a²/r⁴ for charges at ±a."""
    a, radius = quantity("1 cm"), quantity("1 m")
    charges = [(_e, (a, _nothing, _nothing)), (_e, (-a, _nothing, _nothing))]
    place = (radius, _nothing, _nothing)
    terms = multipole_fields(charges, place)
    monopole, dipole, quadrupole = terms
    return (
        electric_multipoles(terms, charges, place)
        and agrees(monopole[0], 2 * _k * _e / radius**2)
        and all(agrees(x, quantity("0 V/m")) for x in dipole)
        and agrees(quadrupole[0], 6 * _k * _e * a**2 / radius**4)
        and not electric_multipoles.applies(terms, charges, charges[0][1])
    )
