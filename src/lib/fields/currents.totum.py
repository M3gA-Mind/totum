"""The magnetic field of a steady current of any shape, and what a field does to a loop of current.

Cut a wire into short pieces and add the field of each one (Biot and Savart). That gives the
field of any shape, and the long wire, the long coil, and the loop of `magnetism` and
`maxwell` are held against it. A field pushes on a wire, so it turns a loop of current like the
needle of a compass: the torque is the magnetic moment crossed with the field. Far from a loop
its field is that of the small magnet of `maxwell`. Places and directions are (x, y, z).
"""

use("sources")

# The constants of nature, and the fields of a wire, a coil, and a small magnet,
# from other programs. mu0, the magnetic constant, sets how much field one
# ampere makes.
_constants = use("constants")
_counting = use("counting")
_mu = _constants.vacuum_permeability
_magnetism = use("magnetism")
_maxwell = use("maxwell")

# One ampere, the current in most of the cases below.
_AMPERE = quantity("1 A")


def _size(v):
    """The length of a vector: the root of the sum of its squares."""
    return sqrt(sum(x**2 for x in v))


def _dot(a, b):
    """The dot product: the parts of two vectors multiplied, and added."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def _three(**vectors):
    """Refuse anything that is not three numbers: x, y, and z."""
    for name, v in vectors.items():
        if len(v) != 3:
            raise ChemError(f"the {name} needs three numbers, x, y, and z: it has {len(v)}")


def piece_field(current, piece, offset):
    """The field of one short piece of wire (Biot and Savart).

    `piece` is its length and direction, and `offset` goes from the piece to the place.
    The field circles the piece, and falls with the square of the distance. The place cannot be
    on the piece.
    """
    _three(piece=piece, offset=offset)

    # On the piece itself the distance is zero, and the field would be endless.
    if not _size(offset) > 0 * _size(offset):
        raise ChemError("the place is on the piece, where its field is endless: move the place")

    # mu0 I / (4 pi r^3) times dl x r: the third power, not the square, because
    # r has a length.
    scale = _mu * current / (4 * pi * _size(offset) ** 3)
    return tuple(scale * x for x in _magnetism.cross(piece, offset))


def _near(field, current, piece, offset):
    """The piece is shorter than a tenth of the distance from it to the place."""
    return 10 * _size(piece) < _size(offset)


@law(when=_near, source="OpenStax, University Physics Volume 2, §12.1, The Biot-Savart Law")
def biot_savart(field, current, piece, offset):
    """A piece of wire makes a field at right angles to it and to the line from it: I dl x r / r^3.

    This is the field of a piece that is short compared with its distance. The whole field of a
    wire is the sum over its pieces.
    """
    expected = piece_field(current, piece, offset)
    return all(agrees(f, x) for f, x in zip(field, expected, strict=True))


def field_of_pieces(current, pieces, place):
    """The field at a place, adding the field of every piece (superposition).

    `pieces` lists pairs of the middle of a piece and its length and direction.
    """
    _three(place=place)

    # Fields add: start from none, and add the field of each piece in turn.
    total = [quantity("0 T")] * 3
    for middle, piece in pieces:
        # The offset runs from the middle of the piece to the place.
        offset = tuple(a - b for a, b in zip(place, middle, strict=True))
        total = [t + f for t, f in zip(total, piece_field(current, piece, offset), strict=True)]
    return tuple(total)


def straight_pieces(start, end, count):
    """Cut a straight wire into `count` equal pieces, `count` being a whole number above 0."""
    _counting.no_truth_values(count=count)
    _three(start=start, end=end)
    if count != int(count) or count < 1:
        raise ChemError(f"a wire is cut into a whole number of pieces, 1 or more: it is {count}")

    # One step is the length and direction of one piece.
    step = tuple((b - a) / count for a, b in zip(start, end, strict=True))

    # The middle of piece i is i and a half steps from the start.
    return [
        (tuple(a + (2 * i + 1) * s / 2 for a, s in zip(start, step, strict=True)), step)
        for i in range(count)
    ]


def ring_pieces(radius, count, height=None):
    """Cut a circular loop around the z axis into `count` equal pieces, at a height on that axis.

    The radius must be above zero and `count` a whole number above 0.
    """
    _counting.no_truth_values(count=count)
    if not radius > 0 * radius:
        raise ChemError(f"the radius of a loop must be above zero: it is {radius}")
    if count != int(count) or count < 1:
        raise ChemError(f"a loop is cut into a whole number of pieces, 1 or more: it is {count}")

    # With no height given, the loop lies in the plane z = 0.
    height = 0 * radius if height is None else height
    result = []
    for i in range(count):
        # The middle of piece i is at this angle, and the piece is the arc it
        # spans.
        angle = pi * (2 * i + 1) / count
        around = radius * 2 * pi / count

        # Its middle on the circle, and its length pointing along the circle,
        # anticlockwise.
        result.append(
            (
                (radius * cos(angle), radius * sin(angle), height),
                (-around * sin(angle), around * cos(angle), 0 * radius),
            )
        )
    return result


@law(
    always=(
        "The force on a straight wire in an even field is the current times the wire's length "
        "vector crossed with the field, for every current, wire, and field."
    ),
    source=(
        "OpenStax, University Physics Volume 2, §11.4, Magnetic Force on a "
        "Current-Carrying Conductor"
    ),
)
def force_on_wire(force, current, length, field):
    """A straight wire of current in an even field is pushed at right angles to both: I L x B."""
    push = _magnetism.cross(length, field)
    return all(agrees(f, current * p) for f, p in zip(force, push, strict=True))


def moment_of_loop(current, area):
    """The magnetic moment of a flat loop: the current times its area, along the loop's axis."""
    # The loop lies flat in the xy plane, so its moment points along z.
    return (0 * current * area, 0 * current * area, current * area)


@law(
    always=(
        "In an even field the torque on a moment is the moment crossed with the field, "
        "for every moment and every field."
    ),
    source=("OpenStax, University Physics Volume 2, §11.5, Force and Torque on a Current Loop"),
)
def magnetic_torque(torque, moment, field):
    """A magnetic moment in a field is turned towards it: the torque is moment x field."""
    push = _magnetism.cross(moment, field)
    return all(agrees(t, p) for t, p in zip(torque, push, strict=True))


@law(
    always=(
        "In an even field the energy of a moment is minus its dot product with the field, "
        "for every moment and every field."
    ),
    source=("OpenStax, University Physics Volume 2, §11.5, Force and Torque on a Current Loop"),
)
def magnetic_energy(energy, moment, field):
    """A moment in a field has energy -m . B: least when aligned, most when opposed."""
    return agrees(energy, -_dot(moment, field))


def _add_up_a_loop(current, radius, height):
    """Cut a loop into 48 pieces, and add the field of each on the axis, at a height above it."""
    return field_of_pieces(current, ring_pieces(radius, 48), (0 * radius, 0 * radius, height))[2]


def _a_loop(current, radius, height):
    """The radius is above zero and the current is not zero."""
    return radius > 0 * radius and abs(current) > 0 * current


@reduction(
    of=_add_up_a_loop,
    when=_a_loop,
    # In the plane of the loop, a little above it, and a bigger loop further
    # off.
    tried=[
        (_AMPERE, quantity("10 cm"), quantity("0 m")),
        (_AMPERE, quantity("10 cm"), quantity("7 cm")),
        (quantity("3 A"), quantity("2 m"), quantity("5 m")),
    ],
    within=exact("1e-6"),
)
def field_on_loop_axis(current, radius, height):
    """On the axis of a loop the field points along it: mu I R^2 / (2 (R^2 + z^2)^(3/2))."""
    return _mu * current * radius**2 / (2 * sqrt(radius**2 + height**2) ** 3)


def _add_up_a_long_wire(current, distance, length):
    """Cut a straight wire into pieces an eighth of the distance long, and add them up.

    The place is level with the middle of the wire, `distance` from it.
    """
    # Eight pieces for each distance of wire, so a piece is an eighth of the
    # distance long.
    count = 8 * int((length / distance).value)
    half = length / 2
    nothing = 0 * distance

    # The wire lies along z with its middle at the origin, and the place is out
    # along x.
    pieces = straight_pieces((nothing, nothing, -half), (nothing, nothing, half), count)

    # There the field circles the wire, so it points along y.
    return field_of_pieces(current, pieces, (distance, nothing, nothing))[1]


def _long(current, distance, length):
    """The wire is at least twenty times as long as the place is far from it."""
    return distance > 0 * distance and abs(current) > 0 * current and length >= 20 * distance


@reduction(
    of=_add_up_a_long_wire,
    when=_long,
    tried=[
        (_AMPERE, quantity("5 cm"), quantity("1 m")),
        (quantity("20 A"), quantity("1 cm"), quantity("1 m")),
        (_AMPERE, quantity("1 cm"), quantity("20.99 cm")),  # as short as the range allows
    ],
    within=exact("0.01"),
)
def field_near_long_wire(current, distance, length):
    """Near a long wire the field is that of an endless one: mu I / (2 pi r), of `magnetism`.

    The range leaves out places near the ends, where the field is weaker. At twenty times the
    distance, an endless wire is a half of one per cent too strong.
    """
    return _magnetism.field_of_wire(current, distance)


def _add_up_a_coil(current, turns_per_length, radius, length):
    """Stack one loop of 8 pieces for every turn of a coil, and add the field at its middle.

    The turns are 1 / n apart. A part of a turn at the end is left out, so the coil is shorter than
    `length` by less than one turn.
    """
    # A whole number of turns: n turns a metre, for the length of the coil.
    turns = int((turns_per_length * length).value)
    pieces = []
    for i in range(turns):
        # The turns are 1 / n apart, with the middle of the coil at the origin.
        height = (2 * i + 1 - turns) / (2 * turns_per_length)
        pieces += ring_pieces(radius, 8, height)

    # The field is read at the middle of the coil, where it points along the
    # axis.
    nothing = 0 * radius
    return field_of_pieces(current, pieces, (nothing, nothing, nothing))[2]


def _long_coil(current, turns_per_length, radius, length):
    """The coil is at least twenty times as long as its radius, and its turns are at most half a
    radius apart."""
    return (
        radius > 0 * radius
        and length >= 20 * radius
        and turns_per_length * radius >= 2
        and abs(current) > 0 * current
    )


@reduction(
    of=_add_up_a_coil,
    when=_long_coil,
    tried=[
        (_AMPERE, quantity("500 m^-1"), quantity("5 mm"), quantity("10 cm")),
        (quantity("2 A"), quantity("60 m^-1"), quantity("5 cm"), quantity("1 m")),
        (_AMPERE, quantity("400 m^-1"), quantity("5 mm"), quantity("10 cm")),
        # a part of a turn left over, and the shortest coil and the sparsest turns allowed
        (_AMPERE, quantity("204.99 m^-1"), quantity("1 cm"), quantity("20 cm")),
        (_AMPERE, quantity("200 m^-1"), quantity("1 cm"), quantity("20 cm")),
    ],
    within=exact("0.01"),
)
def field_in_long_coil(current, turns_per_length, radius, length):
    """In the middle of a long coil the field is mu n I, of `magnetism`, whatever the radius.

    The raw sum has 8 pieces in each turn, which is exact on the axis. The range leaves out coils
    so short that the field fades towards the ends (half a per cent too weak at twenty radii), and
    coils whose turns are so far apart that the field ripples: at one radius apart it is 1.8% out,
    and at two radii apart 26%.
    """
    return _magnetism.field_in_coil(current, turns_per_length)


def _add_up_forces_on_a_loop(current, radius, field):
    """Push on each of 24 pieces of a loop in the xy plane, and add up each push's turning."""
    total = quantity("0 N m")
    for middle, piece in ring_pieces(radius, 24):
        # The push on a piece is I dl x B, and it turns the loop by r x F about
        # its centre.
        push = _magnetism.cross(piece, field)
        turn = _magnetism.cross(middle, tuple(current * p for p in push))

        # Only the turning about y is kept, to compare with the formula.
        total += turn[1]
    return total


def _loop_in_field(current, radius, field):
    """The radius is above zero, and neither the current nor the field along x is zero."""
    return (
        len(field) == 3
        and radius > 0 * radius
        and abs(current) > 0 * current
        and abs(field[0]) > 0 * field[0]
    )


@reduction(
    of=_add_up_forces_on_a_loop,
    when=_loop_in_field,
    tried=[
        (_AMPERE, quantity("10 cm"), (quantity("0.1 T"), quantity("0 T"), quantity("0 T"))),
        (
            quantity("2 A"),
            quantity("3 cm"),
            (quantity("0.5 T"), quantity("0.2 T"), quantity("-1 T")),
        ),
    ],
    within=exact("1e-6"),
)
def turning_of_loop_about_y(current, radius, field):
    """A flat loop in the xy plane turns about y as its moment crossed with the field says."""
    # The moment of the loop is the current times its area, pi r^2.
    moment = moment_of_loop(current, pi * radius**2)
    return _magnetism.cross(moment, field)[1]


def _far(current, radius, height):
    """The place is at least ten times the radius of the loop from it, on its axis."""
    return radius > 0 * radius and abs(current) > 0 * current and abs(height) >= 10 * radius


@reduction(
    of=_add_up_a_loop,
    when=_far,
    tried=[
        (_AMPERE, quantity("1 cm"), quantity("10 cm")),
        (quantity("5 A"), quantity("1 m"), quantity("40 m")),
        (_AMPERE, quantity("1 cm"), quantity("-10 cm")),
    ],
    within=exact("0.02"),
)
def field_of_small_loop(current, radius, height):
    """Far from a loop, on its axis, the field is that of a small magnet: mu m / (2 pi z^3).

    The moment m is the current times the area. At ten radii this is 1.5% too strong.
    """
    return _mu * current * pi * radius**2 / (2 * pi * abs(height) ** 3)


def coil_pair_field(turns, current, radius, gap, height):
    """Add up the pieces of two flat coils on one axis, `gap` apart, at a height on the axis.

    The height is measured from the middle between them. Each coil is one loop of `turns` turns.
    """
    _counting.no_truth_values(turns=turns)
    # Two rings of 48 pieces, half a gap below the middle and half a gap above
    # it.
    first = ring_pieces(radius, 48, -gap / 2)
    second = ring_pieces(radius, 48, gap / 2)
    here = (0 * radius, 0 * radius, height)

    # The turns of a flat coil all lie in one place, so it has `turns` times the
    # field of one.
    return turns * field_of_pieces(current, first + second, here)[2]


def helmholtz_field(turns, current, radius):
    """The field in the middle of two flat coils one radius apart, each of `turns` turns."""
    _counting.no_truth_values(turns=turns)
    # The axis formula for each coil, half a radius away, added:
    # (4/5)^(3/2) mu N I / R.
    return exact(8) / (5 * sqrt(5)) * _mu * turns * current / radius


@theorem
def a_piece_of_wire_obeys_biot_and_savart():
    """Close to a short piece the field circles it, and a field twice as strong is refused."""
    # A piece 1 mm long along y, and a place 2 cm away along x: twenty times as
    # far.
    piece = (quantity("0 m"), quantity("1 mm"), quantity("0 m"))
    offset = (quantity("2 cm"), quantity("0 m"), quantity("0 m"))
    field = piece_field(_AMPERE, piece, offset)
    twice = tuple(2 * f for f in field)
    return biot_savart(field, _AMPERE, piece, offset) and not biot_savart(
        twice, _AMPERE, piece, offset
    )


@theorem
def biot_and_savart_is_refused_for_a_piece_as_long_as_its_distance():
    """Seen from 5 mm, a piece 1 cm long is not short: the law is refused."""
    piece = (quantity("0 m"), quantity("1 cm"), quantity("0 m"))
    offset = (quantity("5 mm"), quantity("0 m"), quantity("0 m"))
    return not biot_savart.applies(piece_field(_AMPERE, piece, offset), _AMPERE, piece, offset)


@theorem
def a_wire_in_a_field_is_pushed_sideways():
    """A 10 cm wire with 5 A across a 0.2 T field feels 0.1 N, and nothing along the field."""
    length = (quantity("0.1 m"), quantity("0 m"), quantity("0 m"))
    field = (quantity("0 T"), quantity("0.2 T"), quantity("0 T"))
    push = (quantity("0 N"), quantity("0 N"), quantity("0.1 N"))
    along = (quantity("0 N"), quantity("0 N"), quantity("0 N"))
    amp = 5 * _AMPERE
    parallel = (quantity("0 T"), quantity("0 T"), quantity("0 T"))

    # A wire along x in a field along y is pushed along z:
    # 5 A x 0.1 m x 0.2 T = 0.1 N.
    return (
        force_on_wire(push, amp, length, field)
        and not force_on_wire(along, amp, length, field)
        # A field along the wire, or no field, does not push it at all.
        and force_on_wire(along, amp, length, (quantity("0.2 T"), quantity("0 T"), quantity("0 T")))
        and force_on_wire(along, amp, length, parallel)
    )


@theorem
def the_pieces_of_a_loop_add_up_to_the_axis_formula_and_a_wrong_one_does_not():
    """The axis formula agrees with the sum of 48 pieces to 0.1%.

    A formula twice as strong would be 50% out, so the sum can tell the two
    apart.
    """
    here = field_on_loop_axis(_AMPERE, quantity("10 cm"), quantity("5 cm"))
    raw = field_on_loop_axis.raw(_AMPERE, quantity("10 cm"), quantity("5 cm"))
    return abs(here / raw - 1) < exact("0.001") and abs(here / (2 * raw) - 1) > exact("0.4")


@theorem
def a_loop_turns_as_the_sum_of_pushes_on_its_pieces():
    """In a 0.1 T field along x, a 1 A loop of 10 cm radius has 3.14e-3 N m about y."""
    field = (quantity("0.1 T"), quantity("0 T"), quantity("0 T"))
    turn = turning_of_loop_about_y(_AMPERE, quantity("10 cm"), field)

    # m B = 1 A x pi (0.1 m)^2 x 0.1 T = 3.14e-3 N m, as the moment is at
    # right angles to B.
    return abs(turn - quantity("3.1415926e-3 N m")) < quantity("1e-9 N m")


# A real pair of coils, on its maker's page: 320 turns each, 136 mm across,
# 4.2 mT per ampere.
_per_ampere = measured(
    "4.2(1)e-3 T/A", "3b-helmholtz-d1000644"
)  # the page gives two digits: one unit of the last


@theorem
def a_pair_of_coils_one_radius_apart_has_the_helmholtz_field():
    """Summed from pieces, 320 turns of 68 mm radius make 4.231 mT per ampere in the middle."""
    # Half the maker's diameter of 136 mm, and the coils one radius apart: the
    # Helmholtz gap.
    radius = quantity("68 mm")
    summed = coil_pair_field(320, _AMPERE, radius, radius, 0 * radius)
    formula = helmholtz_field(320, _AMPERE, radius)
    return abs(summed / formula - 1) < exact("0.001")


@theorem
def a_published_helmholtz_pair_gives_the_field_that_the_pieces_add_up_to():
    """The maker's 4.2 mT/A is rounded, with an "approx." diameter, and was probably worked out
    rather than measured with a probe, so it checks the geometry and not the physics.

    Coils on top of each other would give 5.9 mT/A, and coils two radii apart 2.1 mT/A.
    """
    radius = quantity("68 mm")

    # Per ampere, in the middle: coils a radius apart, on top of each other, two
    # radii apart.
    pair = coil_pair_field(320, _AMPERE, radius, radius, 0 * radius) / _AMPERE
    one = coil_pair_field(320, _AMPERE, radius, 0 * radius, 0 * radius) / _AMPERE
    far = coil_pair_field(320, _AMPERE, radius, 2 * radius, 0 * radius) / _AMPERE
    return (
        agrees(pair, _per_ampere) and not agrees(one, _per_ampere) and not agrees(far, _per_ampere)
    )


@theorem
def the_field_between_helmholtz_coils_is_flat_and_not_for_other_gaps():
    """A quarter radius off the middle it moves by under 0.5%; with gap two radii, over 5%."""
    radius = quantity("10 cm")

    # For each gap, the field at the middle and a quarter radius along the axis
    # from it.
    flat, dip = {}, {}
    for gap, seen in ((radius, flat), (2 * radius, dip)):
        for height in (quantity("0 m"), radius / 4):
            seen[height] = coil_pair_field(1, _AMPERE, radius, gap, height)
    centre, off = flat[quantity("0 m")], flat[radius / 4]
    centre2, off2 = dip[quantity("0 m")], dip[radius / 4]
    return abs(off / centre - 1) < exact("0.005") and abs(off2 / centre2 - 1) > exact("0.05")


@theorem
def a_long_wire_and_a_long_coil_hold_only_when_long():
    """A wire twice as long as its distance, a coil twice as long as its radius, or one with its
    turns two radii apart, fall short."""
    # Each case is outside its range: too short, or with turns too far apart.
    wire = (_AMPERE, quantity("5 cm"), quantity("10 cm"))
    coil = (_AMPERE, quantity("1000 m^-1"), quantity("1 cm"), quantity("2 cm"))
    sparse = (_AMPERE, quantity("100 m^-1"), quantity("5 mm"), quantity("10 cm"))
    wire_ratio = field_near_long_wire.raw(*wire) / _magnetism.field_of_wire(wire[0], wire[1])
    coil_ratio = field_in_long_coil.raw(*coil) / _magnetism.field_in_coil(coil[0], coil[1])
    return (
        # Short, negative, or empty cases are refused by every range.
        not field_near_long_wire.applies(*wire)
        and not field_near_long_wire.applies(_AMPERE, quantity("-5 cm"), quantity("1 m"))
        and not field_in_long_coil.applies(
            _AMPERE, quantity("500 m^-1"), quantity("-5 mm"), wire[2]
        )
        and not field_on_loop_axis.applies(_AMPERE, quantity("-10 cm"), quantity("5 cm"))
        and not field_on_loop_axis.applies(0 * _AMPERE, quantity("10 cm"), quantity("5 cm"))
        and not field_of_small_loop.applies(_AMPERE, quantity("-1 cm"), quantity("10 cm"))
        and not turning_of_loop_about_y.applies(
            _AMPERE, quantity("-1 cm"), (quantity("1 T"), quantity("0 T"), quantity("0 T"))
        )
        and not field_in_long_coil.applies(*coil)
        and not field_in_long_coil.applies(*sparse)
        and abs(field_in_long_coil.gap(*sparse)) > exact("0.2")
        # Twice as long as it is wide, a wire or a coil gives 1 / sqrt(2) of the
        # endless field.
        and abs(wire_ratio - exact("0.707")) < exact("0.01")
        and abs(coil_ratio - exact("0.707")) < exact("0.01")
    )


@theorem
def near_a_loop_the_small_magnet_formula_is_too_strong_by_the_missing_terms():
    """Two radii above a loop the small-magnet formula is 40% too strong, so it is refused there."""
    case = (_AMPERE, quantity("10 cm"), quantity("20 cm"))

    # The small-magnet field two radii above a loop of 10 cm radius.
    ratio = _mu * _AMPERE * pi * quantity("10 cm") ** 2 / (2 * pi * quantity("20 cm") ** 3)
    return not field_of_small_loop.applies(*case) and (
        abs(ratio / field_of_small_loop.raw(*case) - exact("1.4")) < exact("0.01")
    )


@theorem
def far_from_a_loop_it_is_the_small_magnet_of_maxwell():
    """Above and beside a loop the field is 2 : -1, as for the potential in `maxwell`."""
    radius, far = quantity("1 cm"), quantity("30 cm")
    nothing = 0 * radius

    # A ring of 1 cm radius, read 30 cm above it and 30 cm out in its plane.
    pieces = ring_pieces(radius, 48)
    above = field_of_pieces(_AMPERE, pieces, (nothing, nothing, far))[2]
    beside = field_of_pieces(_AMPERE, pieces, (far, nothing, nothing))[2]

    # The same two places, above and beside, for the small magnet of `maxwell`.
    maxwell_above = _maxwell.Fields(_maxwell.small_magnet, (0, 0, 0, 2)).magnetic[2]
    maxwell_beside = _maxwell.Fields(_maxwell.small_magnet, (0, 2, 0, 0)).magnetic[2]
    return abs(above / beside - maxwell_above / maxwell_beside) < exact("0.01")


# Earth's field is nearly that of a dipole, a small magnet. IGRF, the
# international reference field, gives its three coefficients, and the radius
# that it is worked out at.

# NOAA's rough range of the strength of the field over Earth's surface.
# The three coefficients are fitted to measurements, and the file gives no error. The twelve
# candidate models for 2020 differ by 5 to 15 nT, as the root mean square over the whole field
# (Alken et al. 2021, https://doi.org/10.1186/s40623-020-01281-4, Table 4). One coefficient can
# hardly differ by more than the whole, so each is given a bound of 15 nT here: (50) counts the
# last digit printed, so it is 5.0 nT, and a bound is three times that. It is the spread between
# candidate models, and not an error that the makers of IGRF-13 state.
# Of the dipole they give the field at its equator, B0 = sqrt(g10^2 + g11^2 + h11^2).
_g10 = measured("29404.8(50) nT", "igrf-13")
_g11 = measured("1450.9(50) nT", "igrf-13")
_h11 = measured("4652.5(50) nT", "igrf-13")
_dipole_term = sqrt(_g10**2 + _g11**2 + _h11**2)

# The reference radius of IGRF, the radius of the Earth in its model.
_earth_radius = _constants.earth_igrf_reference_radius
# The page gives no uncertainty: one unit of the last digit, which is 1000 nT.
_weakest, _strongest = (
    measured("25000(1000)e-9 T", "noaa-geomagnetic-faq"),
    measured("65000(1000)e-9 T", "noaa-geomagnetic-faq"),
)


def _earth_as_a_loop(size):
    """A small loop whose moment is Earth's dipole, as the field at its equator says (B0).

    Its radius is `size`, and the current follows from the moment m = 4 pi a^3 B / mu.
    Returns the field on its axis and in its plane, at the Earth's radius, and their ratio, which
    does not depend on the current or its error.
    """
    # A dipole of moment m has the field mu m / (4 pi a^3) at its equator,
    # a away: so this is m.
    moment = 4 * pi * _earth_radius**3 * _dipole_term / _mu

    # A loop's moment is its current times its area, so this current gives the
    # loop that moment.
    current = moment / (pi * size**2)
    nothing = 0 * size
    pieces = ring_pieces(size, 48)
    # The pieces nearly cancel, and all carry the one current. Its error is the same for all, so
    # the sum is done for 1 A and scaled once. Otherwise the error would count once for each piece.
    up = field_of_pieces(_AMPERE, pieces, (nothing, nothing, _earth_radius))[2]
    side = field_of_pieces(_AMPERE, pieces, (_earth_radius, nothing, nothing))[2]
    share = current / _AMPERE
    return up * share, abs(side) * share, up / abs(side)


@theorem
def a_loop_with_the_moment_of_the_earth_has_a_field_in_the_range_of_the_surface():
    """Its field is 29.8 uT in its plane and twice that on its axis, inside 25 to 65 uT.

    The 25 to 65 uT is NOAA's rough range of the field over the surface, which has more than the
    dipole in it, and the dipole's B0 is fitted to measurements. So the match is loose by
    construction. What it rules out is a moment twice or half the real one, which would leave
    the range at the poles or at the equator.
    The ratio of two to one is held by `maxwell` below, and here to half a per cent, as a loop of
    100 km radius is not a point (it is off by 0.07%).
    """
    size = quantity("100 km")

    # The pole is on the axis of the loop, and the equator in its plane.
    pole, equator, ratio = _earth_as_a_loop(size)
    return (
        # Both lie inside NOAA's range, and twice or half the moment would leave
        # it.
        pole < _strongest
        and equator > _weakest
        and 2 * pole > _strongest
        and equator / 2 < _weakest
        and abs(ratio - 2) < exact("0.005")
    )


@theorem
def a_compass_needle_is_turned_towards_the_field():
    """A needle of moment 0.01 A m^2 (a size chosen here) at 30 degrees in Earth's equatorial field.

    The torque turns it towards the field, and the energy is least when it points along it.
    """
    size = quantity("0.01 A m^2")

    # The field at Earth's magnetic equator, B0, along x.
    field = (_dipole_term, 0 * _dipole_term, 0 * _dipole_term)

    def moment(angle):
        """The needle's moment, at `angle` from the field, in the xy plane."""
        return (size * cos(angle), size * sin(angle), 0 * size)

    def energy(angle):
        """Its energy in the field, -m . B."""
        return -_dot(moment(angle), field)

    angle = pi / 6
    turn = _magnetism.cross(moment(angle), field)
    nothing = quantity("0 N m")

    # A negative turn about z swings the needle back to x. The energy rises all
    # the way round, by 2 m B from along the field to against it.
    return (
        magnetic_torque(turn, moment(angle), field)
        and magnetic_energy(energy(angle), moment(angle), field)
        and turn[2] < nothing
        and energy(0 * pi) < energy(angle) < energy(pi / 2) < energy(pi)
        and agrees(energy(pi) - energy(0 * pi), 2 * size * _dipole_term)
    )


@theorem
def a_moment_along_the_field_feels_no_torque():
    """A needle along the field is not turned; a made-up torque is refused."""
    size = quantity("0.01 A m^2")
    field = (quantity("30 uT"), quantity("0 T"), quantity("0 T"))
    along = (size, quantity("0 A m^2"), quantity("0 A m^2"))
    none = (quantity("0 N m"),) * 3
    return magnetic_torque(none, along, field) and not magnetic_torque(
        (quantity("0 N m"), quantity("0 N m"), quantity("3e-7 N m")), along, field
    )


@theorem
def a_moment_opposed_to_the_field_has_the_most_energy():
    """Against the field, a needle has the energy +m B: the most it can have."""
    size, field = quantity("0.01 A m^2"), quantity("30 uT")
    zero = quantity("0 A m^2")
    against = (-size, zero, zero)
    push = (field, quantity("0 T"), quantity("0 T"))
    high, low = size * field, -size * field
    return (
        magnetic_energy(high, against, push)
        and not magnetic_energy(low, against, push)
        and not magnetic_energy(2 * high, against, push)
    )
