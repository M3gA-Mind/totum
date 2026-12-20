"""Things held to a path, a surface, or a wire, solved without the forces that hold them.

D'Alembert's principle (1743) says that along any small shift that the constraints allow, the
forces that do the work add up to the masses times the accelerations: the sum of (force - mass x
acceleration) . shift is zero. The pull of a rod, the push of a surface or the tension of a string
never appears, so a pendulum, an Atwood machine or a block on a movable wedge needs one equation
for each way that it can move. It holds only for constraints that do no work on an allowed shift.
A rough surface does work, and so does a wire that is being moved.
"""

_mechanics = use("mechanics")
_least_action = use("least_action")
_g = use("constants").standard_gravity

_KG, _M, _S, _CM = quantity("1 kg"), quantity("1 m"), quantity("1 s"), quantity("1 cm")
_FRACTION = type(exact(1))
_ACC, _FORCE = quantity("1 m s^-2"), quantity("1 N")


def _quantity(value, unit, what, positive=False):
    """The value, if it is a number with the unit of `unit` (and above zero if `positive`).

    An unknown of a proof passes. Text, None, True and plain numbers do not, and the message says
    what to give instead.
    """
    if value is None or isinstance(value, (str, bool, float, int, _FRACTION)):
        raise ChemError(f"{what} must be a quantity such as '1 {unit}', not {value!r}")
    if isinstance(value, Quantity):
        if value.dimension != quantity(f"1 {unit}").dimension:
            raise ChemError(f"{what} must be in {unit}, not {value}")
        if positive and not value.least > 0:
            raise ChemError(f"{what} must be above zero, not {value}")
    return value


def _plain(value, what, positive=True):
    """The value, if it is an exact plain number (and above zero if `positive`)."""
    if isinstance(value, bool) or not isinstance(value, (int, _FRACTION)):
        raise ChemError(f"{what} must be an exact number such as exact('1.5'), not {value!r}")
    if positive and not value > 0:
        raise ChemError(f"{what} must be above zero, not {value}")
    return value


def _list(values, what):
    """The values as a tuple, if they come in a list or a tuple."""
    if not isinstance(values, list | tuple):
        raise ChemError(f"{what} must be a list with one number per direction, not {values!r}")
    return tuple(values)


def _directions(masses, forces, accelerations, shift):
    """The four lists as tuples, each number checked, and all of one length."""
    masses, forces = _list(masses, "the masses"), _list(forces, "the forces")
    accelerations, shift = _list(accelerations, "the accelerations"), _list(shift, "the shift")
    if not len(masses) == len(forces) == len(accelerations) == len(shift):
        raise ChemError("give a mass, a force, an acceleration and a shift for each direction")
    for each, unit, what, positive in (
        (masses, "kg", "a mass", True),
        (forces, "N", "a force", False),
        (accelerations, "m s^-2", "an acceleration", False),
        (shift, "m", "a shift", False),
    ):
        for value in each:
            _quantity(value, unit, what, positive)
    return masses, forces, accelerations, shift


def _dot(row, shift):
    """The sum of products of two lists of the same length, as one number with a unit."""
    if len(row) != len(shift) or not shift:
        raise ChemError("give one number per direction in each row and in the shift")
    total = None
    for a, b in zip(row, shift, strict=True):
        total = a * b if total is None else total + a * b
    return total


def virtual_work(masses, forces, accelerations, shift):
    """The sum of (force - mass x acceleration) times the shift, with one number per direction."""
    masses, forces, accelerations, shift = _directions(masses, forces, accelerations, shift)
    return _dot([f - m * a for m, f, a in zip(masses, forces, accelerations, strict=True)], shift)


def _rows(rows, count):
    """The constraints as tuples of plain numbers, one number per direction in each."""
    out = []
    for row in _list(rows, "the constraints"):
        row = _list(row, "each constraint")
        if len(row) != count:
            raise ChemError("give one number per direction in each row and in the shift")
        out.append(
            tuple(
                x if isinstance(x, Quantity) else _plain(x, "a constraint number", False)
                for x in row
            )
        )
    return out


def _allowed(masses, forces, accelerations, rows, shift):
    """The shift is not zero, and no constraint changes along it.

    Each constraint is a row: how fast the thing held fixed changes along each direction. An
    allowed shift has dot product zero with every row. It is made at one moment, so a wire that
    moves is held still for it. Lists that cannot be read are outside it.
    """
    try:
        *_, shift = _directions(masses, forces, accelerations, shift)
        rows = _rows(rows, len(shift))
    except ChemError:
        return False
    moves = any(not agrees(d, 0 * d) for d in shift)
    return moves and all(agrees(_dot(r, shift), 0 * _dot(r, shift)) for r in rows)


@law(
    when=_allowed,
    source=(
        "Cline, Variational Principles in Classical Mechanics (open textbook, University of "
        "Rochester), section 6.3, d'Alembert's principle, equation (6.25): the sum of "
        "(F - dp/dt) . delta r vanishes when the constraint forces do no work"
    ),
)
def d_alembert(masses, forces, accelerations, rows, shift):
    """Along a shift that the constraints allow, force - mass x acceleration does no work.

    `forces` are all but the forces of constraint, and `rows` are the constraints. Friction on a
    surface is not one of those: list it among the forces, or the law is false.
    """
    work = virtual_work(masses, forces, accelerations, shift)
    return agrees(work, 0 * work)


def _solve(rows):
    """Solve linear equations exactly. Each row is the coefficients and then the right side."""
    rows = [list(r) for r in rows]
    for i in range(len(rows)):
        j = next((k for k in range(i, len(rows)) if rows[k][i] != 0), None)
        if j is None:
            raise ChemError("the constraints leave the motion undetermined")
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in range(len(rows)):
            if k != i:
                rows[k] = [a - rows[k][i] * b for a, b in zip(rows[k], rows[i], strict=True)]
    return [r[-1] for r in rows]


def atwood_acceleration(first, second, gravity):
    """How fast the first mass goes down on a string over a light pulley, from the principle.

    The shift of the first mass down by d and the second up by d gives (m1 - m2) g = (m1 + m2) a.
    """
    _quantity(first, "kg", "the first mass", True)
    _quantity(second, "kg", "the second mass", True)
    _quantity(gravity, "m s^-2", "gravity", True)
    return (first - second) * gravity / (first + second)


def atwood_with_pulley(first, second, pulley_mass, gravity):
    """The same, when the pulley turns: its moment of inertia / radius^2 adds to the mass moved.

    The pulley turns by d / R when the masses move d, so the principle adds I a d / R^2 to the
    work of the motion and (m1 - m2) g = (m1 + m2 + I / R^2) a. Friction in the bearing is not
    in it.
    """
    _quantity(first, "kg", "the first mass", True)
    _quantity(second, "kg", "the second mass", True)
    _quantity(pulley_mass, "kg", "the pulley's inertia over its radius squared", True)
    _quantity(gravity, "m s^-2", "gravity", True)
    return (first - second) * gravity / (first + second + pulley_mass)


def wedge_accelerations(block, wedge, sine, cosine, gravity):
    """A block slides on a wedge, and the wedge on the floor, both without friction.

    The face goes down towards +x. Gives the acceleration of the wedge along x and of the block
    along the face, from the shifts of wedge and block together, and of the block alone.
    Plain numbers in kg, m and s, with sine^2 + cosine^2 = 1.
    """
    _plain(block, "the block's mass")
    _plain(wedge, "the wedge's mass")
    _plain(gravity, "gravity")
    if _plain(sine, "the sine") ** 2 + _plain(cosine, "the cosine") ** 2 != 1:
        raise ChemError("the sine and cosine of one angle have squares that add up to 1")
    return _solve(
        [[wedge + block, block * cosine, 0], [block * cosine, block, block * gravity * sine]]
    )


def _wedge_by_newton(block, wedge, sine, cosine, gravity):
    """The same from Newton's second law for each body, with the push between them unknown."""
    return _solve(
        [
            [wedge, 0, sine, 0],
            [block, block * cosine, -sine, 0],
            [0, -block * sine, -cosine, -block * gravity],
        ]
    )[:2]


_BLOCK, _WEDGE, _SINE, _COSINE, _G = 1, 3, exact("3/5"), exact("4/5"), exact("9.8")
_TOGETHER, _ALONE = (1, 1, 0), (0, _COSINE, -_SINE)  # shifts of (wedge x, block x, block y)


def _wedge_case(along, slide):
    """The 1 kg block on the 3 kg wedge with a 3-4-5 face, g = 9.8, and these accelerations.

    The directions are the wedge x, the block x and the block y. Only gravity pulls the block.
    """
    masses = (_WEDGE * _KG, _BLOCK * _KG, _BLOCK * _KG)
    forces = (0 * _FORCE, 0 * _FORCE, -_BLOCK * _G * _FORCE)
    accelerations = (along * _ACC, (along + slide * _COSINE) * _ACC, -slide * _SINE * _ACC)
    return masses, forces, accelerations, [(-_SINE, _SINE, _COSINE)]


def _small(shift):
    return tuple(x * _CM for x in shift)


@theorem
def a_block_on_a_wedge_moves_the_same_by_the_principle_and_by_newton():
    """Both routes give -7/5 m/s^2 for the wedge and 7 m/s^2 for the block along the face."""
    by_principle = wedge_accelerations(_BLOCK, _WEDGE, _SINE, _COSINE, _G)
    by_newton = _wedge_by_newton(_BLOCK, _WEDGE, _SINE, _COSINE, _G)
    return by_principle == by_newton == [exact("-7/5"), exact(7)]


@theorem
def the_principle_holds_for_each_shift_the_wedge_allows_and_fails_for_a_bolted_wedge():
    """The wedge case holds for both shifts. Holding the wedge still, as if bolted down, breaks it.

    A shift that moves the block off the face is not allowed, and is refused.
    """
    case = _wedge_case(exact("-7/5"), exact(7))
    bolted = _wedge_case(exact(0), _G * _SINE)
    return (
        all(d_alembert(*case, _small(shift)) for shift in (_TOGETHER, _ALONE))
        and not d_alembert(*bolted, _small(_TOGETHER))
        and not d_alembert.applies(*case, _small((0, 1, 0)))
    )


@theorem
def lagranges_equations_give_the_same_wedge():
    """The rule of Euler and Lagrange from least_action, for (wedge x, distance along the face)."""

    def lagrangian(x, s, u, v):
        block = (u + v * _COSINE) ** 2 + (v * _SINE) ** 2
        return _WEDGE * u**2 / 2 + _BLOCK * block / 2 + _BLOCK * _G * _SINE * s + 0 * x

    along, slide = _least_action.accelerations(lagrangian, (0, 0), (exact(1), exact(2)))
    return agrees(along, exact("-7/5")) and agrees(slide, exact(7))


@theorem
def a_pendulum_obeys_the_principle_without_its_rod():
    """A 2 kg bob 3 m across and 4 m below its pivot moves at 2 m/s on a rod.

    Its acceleration is 3/5 g along the arc, and v^2 / L = 4/5 m/s^2 towards the pivot. The work
    along the arc is zero. Along the rod the shift is refused. An acceleration a fifth too
    large fails. The part towards the pivot is the rod's work, so the principle does not test it.
    """
    mass_, g = 2 * _KG, _g
    arc, out = (exact("-4/5"), exact("-3/5")), (exact("3/5"), exact("-4/5"))
    along, centripetal = g * exact("3/5"), exact("4/5") * _ACC
    acceleration = tuple(along * a - centripetal * o for a, o in zip(arc, out, strict=True))
    masses, forces = (mass_, mass_), (0 * _FORCE, -mass_ * g)
    rod, tangent = [(3, -4)], (4 * _CM, 3 * _CM)
    wrong = tuple(a * exact("6/5") for a in acceleration)
    return (
        d_alembert(masses, forces, acceleration, rod, tangent)
        and not d_alembert(masses, forces, wrong, rod, tangent)
        and not d_alembert.applies(masses, forces, acceleration, rod, (3 * _CM, -4 * _CM))
    )


def _atwood_case(first, second, acceleration):
    """Two masses on a string over a pulley, both places measured downwards."""
    return (first, second), (first * _g, second * _g), (acceleration, -acceleration), [(1, 1)]


@theorem
def an_atwood_machine_needs_no_tension():
    """Masses of 0.5 and 0.3 kg fall at g/4. Newton finds the tension twice, and it agrees.

    The principle never needed that number. A formula that leaves the second mass out of the
    total fails, and so does a shift that stretches the string.
    """
    first, second = quantity("0.5 kg"), quantity("0.3 kg")
    a = atwood_acceleration(first, second, _g)
    pull_one, pull_two = first * (_g - a), second * (_g + a)
    wrong = (first - second) * _g / first
    shift = (_CM, -_CM)
    return (
        a == _g / 4
        and d_alembert(*_atwood_case(first, second, a), shift)
        and not d_alembert(*_atwood_case(first, second, wrong), shift)
        and _mechanics.newton_second(first * _g - pull_one, first, a)
        and _mechanics.newton_second(pull_two - second * _g, second, a)
        and pull_one == pull_two
        and not d_alembert.applies(*_atwood_case(first, second, a), (_CM, _CM))
    )


@theorem
def a_lever_balances_when_its_virtual_work_is_zero():
    """Archimedes' law of the lever, with no acceleration: 6 kg at 1 m against 2 kg at 3 m.

    The shifts are 1 cm up and 3 cm down. With the 2 kg at 2 m it does not balance.
    """
    masses, forces = (6 * _KG, 2 * _KG), (-6 * _KG * _g, -2 * _KG * _g)
    rest = (0 * _ACC, 0 * _ACC)
    return (
        d_alembert(masses, forces, rest, [(3, 1)], (1 * _CM, -3 * _CM))
        and not d_alembert(masses, forces, rest, [(2, 1)], (1 * _CM, -2 * _CM))
        and not d_alembert.applies(masses, forces, rest, [(3, 1)], (_CM, _CM))
    )


@theorem
def friction_is_not_a_constraint_that_the_principle_can_drop():
    """A 2 kg block slides down a 3-4-5 slope at 2g/5, with friction of a quarter of the push.

    As a force of constraint, friction leaves a gap of m g cos / 4 times the shift. Listed
    among the forces, it closes.
    """
    mass_, a = 2 * _KG, _g * exact("2/5")
    down = (_COSINE, -_SINE)
    gravity = (0 * _FORCE, -mass_ * _g)
    friction = tuple(-exact("1/4") * mass_ * _g * _COSINE * x for x in down)
    both = tuple(f + r for f, r in zip(gravity, friction, strict=True))
    masses, slide, shift = (mass_, mass_), tuple(x * a for x in down), _small(down)
    rows = [(_SINE, _COSINE)]
    gap = virtual_work(masses, gravity, slide, shift)
    return (
        d_alembert(masses, both, slide, rows, shift)
        and not d_alembert(masses, gravity, slide, rows, shift)
        and agrees(gap, mass_ * _g * _COSINE * _CM / 4)
    )


@theorem
def a_wire_that_is_moved_does_work_on_the_bead_along_the_real_path():
    """A bead on a wire turning at 2 rad/s, 3 m out and sliding out at 1 m/s, with no force on it.

    Its acceleration is 4 m/s^2 across the wire. The shift along the wire at a fixed moment is
    allowed, and gives zero. The real motion in 10 ms goes across the wire too, so it is refused,
    and its work is not zero: the wire does work on it, and the principle is not about that.
    """
    mass_, wire = 2 * _KG, [(0, 1)]
    masses, still = (mass_, mass_), (0 * _FORCE, 0 * _FORCE)
    acceleration = (0 * _ACC, quantity("4 m s^-2"))
    along = (_CM, 0 * _CM)
    real = (quantity("1 m/s") * quantity("10 ms"), quantity("6 m/s") * quantity("10 ms"))
    work = virtual_work(masses, still, acceleration, real)
    return (
        d_alembert(masses, still, acceleration, wire, along)
        and not d_alembert.applies(masses, still, acceleration, wire, real)
        and agrees(work, quantity("-0.48 N m"))
    )


@theorem
def it_refuses_what_it_cannot_read():
    """Lists of different lengths are refused, and so is a shift of nothing."""
    one = ((_KG,), (0 * _FORCE,), (0 * _ACC,), [])
    try:
        virtual_work((_KG,), (0 * _FORCE, 0 * _FORCE), (0 * _ACC,), (_CM,))
    except ChemError as problem:
        return (
            "for each direction" in str(problem)
            and not d_alembert.applies(*one, (0 * _CM,))
            and not d_alembert.applies((_KG,), (0 * _FORCE,), (0 * _ACC,), [], (3,))
            and not d_alembert.applies((_KG,), (0 * _FORCE,), (0 * _ACC,), [(1, 2)], (_CM,))
        )
    return False


_STIFFNESS = 5000  # Of the string, in weights of both masses per metre of stretch.


def _steps(m1, m2, total, ring):
    """Steps of at most a sixteenth of one ring, in whole tens."""
    steps = 20
    while total > steps * sqrt(m1 * m2 / (m1 + m2) / ring) / 16:
        steps += 10
    return steps


def _in_range(first, second, time):
    """Each mass is 50 g to 2 kg, they differ by a tenth of their sum to a factor of ten, and the
    fall lasts 0.2 to 0.5 s.

    Masses that are nearly alike fall slowly, so the ringing of the string is a larger share.
    """
    heavy, light = (first, second) if first > second else (second, first)
    return (
        light >= _KG / 20
        and heavy <= 2 * _KG
        and heavy <= 10 * light
        and 10 * (heavy - light) >= heavy + light
        and _S / 5 <= time <= _S / 2
    )


def _let_go_on_a_stiff_string(first, second, time):
    """Let go, follow both masses on a stretchy string over a pulley: how far did the first fall?

    The string pulls by its stretch times a stiffness, chosen to stretch it by 0.2 mm under the
    weight of both masses. It rings a little, and goes slack nowhere. Pulley and string have no
    mass and no friction. A step is at most a sixteenth of one ring: half a step for the speeds,
    a step for the places, half a step for the speeds.
    """
    m1, m2, total = first / _KG, second / _KG, time / _S
    pull = _g / _ACC  # In kg, m and s as plain numbers, which is far faster.
    ring = (m1 + m2) * pull * _STIFFNESS
    steps = _steps(m1, m2, total, ring)
    # The bounds of a ringing string grow by 10 times for every 38 steps or so, as the bound of
    # a sum of turning things does. Rounding cannot stop that: it is how far the numbers could have
    # strayed. So the digits kept grow with the steps, to leave the bounds tiny at the end.
    with digits(50 + steps // 25):
        one = pi / pi  # As near to one as the digits kept: exact fractions would grow.
        m1, m2, total, pull, ring = m1 * one, m2 * one, total * one, pull * one, ring * one
        step = total / steps
        x = y = u = v = 0 * one

        def pulls(x, y):
            tension = ring * (x + y)
            return pull - tension / m1, pull - tension / m2

        a, b = pulls(x, y)
        for _ in range(steps):
            u, v = u + a * step / 2, v + b * step / 2
            x, y = x + u * step, y + v * step
            a, b = pulls(x, y)
            u, v = u + a * step / 2, v + b * step / 2
        return x * _M


@reduction(
    of=_let_go_on_a_stiff_string,
    when=_in_range,
    tried=[
        (quantity("0.5 kg"), quantity("0.3 kg"), quantity("0.4 s")),
        (quantity("1 kg"), quantity("0.1 kg"), quantity("0.5 s")),
        (quantity("61.2 g"), quantity("50 g"), quantity("0.2 s")),
    ],
    within=exact("0.003"),
)
def atwood_fall(first, second, time):
    """How far the first mass falls from rest in a given time (upwards if it is the lighter).

    Half the acceleration of the principle times the time squared.
    """
    return atwood_acceleration(first, second, _g) * time**2 / 2


@theorem
def the_formula_holds_inside_its_range_and_is_refused_outside():
    """At two corners of the range the formula and the stiff string differ by under 0.3%.

    Masses of 50 g and 51 g fall so slowly that the ringing is 1.3% of the fall: outside.
    """
    corners = [
        (quantity("50 g"), quantity("61.2 g"), quantity("0.2 s")),
        (quantity("2 kg"), quantity("0.2 kg"), quantity("0.5 s")),
    ]
    near = (quantity("50 g"), quantity("51 g"), quantity("0.4 s"))
    return (
        all(atwood_fall.applies(*c) and atwood_fall.gap(*c) < exact("0.003") for c in corners)
        and not atwood_fall.applies(*near)
        and atwood_fall.gap(*near) > exact("0.003")
        and not atwood_fall.applies(_KG, _KG, quantity("0.4 s"))
    )


# Johnson, "Making Atwood's Machine Work", The Physics Teacher 39 (2001) 154-158, Table I and the
# text (http://users.df.uba.ar/vladimir/labo1/atwood.pdf). He let masses go on a light PASCO pulley,
# and gives the pull g' that the ideal formula would need for the acceleration he saw. The inertia
# of the pulley is the maker's, as the paper quotes it, and its circumference comes from six turns
# of string. He prints no uncertainty of the masses, of g', or of the inertia, so the numbers stand
# here as printed, and nothing below says that a formula agrees with them.
_JOHNSON = [
    (quantity("0.02601 kg"), quantity("0.00602 kg"), quantity("8.57 m s^-2")),
    (quantity("0.37626 kg"), quantity("0.02003 kg"), quantity("9.61 m s^-2")),
]
"""The sum of the two masses, their difference, and g'."""

_wheel = quantity("1.8e-6 kg m^2") / (quantity("0.15225 m") / (2 * pi)) ** 2
"""The inertia of his pulley over its radius squared."""


@theorem
def a_real_machine_falls_more_slowly_and_the_turning_pulley_is_part_of_why():
    """Both of Johnson's machines fall more slowly than the ideal formula says.

    With 26.01 g in all, 6.02 g apart, the ideal acceleration is 2.27 m/s^2, and he saw 1.98. The
    inertia of the pulley brings the formula down to 2.03. With 376.26 g, 20.03 g apart, these are
    0.522, 0.512, and 0.518. So the pulley accounts for part of the gap and not for all of it, and
    he puts the rest down to the bearing, whose drag this program does not hold. Only the order
    of the three is claimed, as he prints no uncertainty to say what agreement would mean.
    """

    def in_order(total, apart, seen_pull):
        heavy, light = (total + apart) / 2, (total - apart) / 2
        seen = seen_pull * apart / total
        turning = atwood_with_pulley(heavy, light, _wheel, _g)
        return seen < turning < atwood_acceleration(heavy, light, _g)

    return all(in_order(*row) for row in _JOHNSON)


m1, m2 = unknown("m1", "kg", above=0), unknown("m2", "kg", above=0)
_pull = unknown("g", "m s^-2", above=0)
_shift = unknown("d", "m")
_wedge_mass, _block_mass = unknown("M", "kg", above=0), unknown("m", "kg", above=0)
_sine, _cosine = unknown("sin", "", above=0), unknown("cos", "", above=0)
_inertia, _radius = unknown("I", "kg m^2", above=0), unknown("R", "m", above=0)
_arm1, _arm2 = unknown("l1", "m", above=0), unknown("l2", "m", above=0)


@theorem
def an_atwood_machine_does_no_net_work_for_any_masses_and_needs_no_tension():
    """For every pair of masses and every g, the formula has zero virtual work, and tension agrees.

    Zero work for any shift. The string pulls both masses with one tension, m1 (g - a) = m2 (g + a),
    again for every pair. With a pulley of any inertia and radius, the work of the motion is the
    same as the pull of the weights.
    """
    a = atwood_acceleration(m1, m2, _pull)
    work = virtual_work((m1, m2), (m1 * _pull, m2 * _pull), (a, -a), (_shift, -_shift))
    turning = atwood_with_pulley(m1, m2, _inertia / _radius**2, _pull)
    pulled = (m1 - m2) * _pull * _shift
    moved = (m1 + m2) * turning * _shift + _inertia * (turning / _radius) * (_shift / _radius)
    return show(work == 0) and show(m1 * (_pull - a) == m2 * (_pull + a)) and show(pulled == moved)


@theorem
def a_block_on_a_wedge_obeys_both_routes_for_any_masses_and_any_angle():
    """A wedge and a block of any masses, on any angle (sin^2 + cos^2 = 1), fit both routes.

    The wedge goes -m g sin cos / (M + m sin^2) and the block along the face (M + m) g sin /
    (M + m sin^2). The push between them is M m g cos / (M + m sin^2). These solve the two equations
    of the principle, and the three of Newton's second law with that push.
    """
    first, second = _wedge_mass, _block_mass
    with given(
        _sine**2 + _cosine**2 == 1, example=[_sine == exact("3/5"), _cosine == exact("4/5")]
    ):
        low = first + second * _sine**2
        along = -second * _pull * _sine * _cosine / low
        slide = (first + second) * _pull * _sine / low
        push = first * second * _pull * _cosine / low
        return (
            show((first + second) * along + second * _cosine * slide == 0)
            and show(second * _cosine * along + second * slide == second * _pull * _sine)
            and show(first * along + _sine * push == 0)
            and show(second * along + second * _cosine * slide - _sine * push == 0)
            and show(_cosine * push + second * _sine * slide == second * _pull)
        )


@theorem
def a_lever_balances_for_any_masses_and_arms_when_the_moments_match():
    """For any mass and arms, the virtual work is zero when the other mass is m1 l1 / l2.

    That is m1 l1 = m2 l2. The shifts are l1 up and l2 down, for each unit of turn.
    """
    rest = (0 * _ACC, 0 * _ACC)
    other = m1 * _arm1 / _arm2
    work = virtual_work(
        (m1, other),
        (-m1 * _pull, -other * _pull),
        rest,
        (_arm1 * _shift / _M, -_arm2 * _shift / _M),
    )
    return show(work == 0)
