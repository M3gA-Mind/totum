"""A small ball in slow flow that is not the same everywhere: the laws of Faxen.

Stokes gave the drag on a ball in flow that is the same everywhere. Where the flow bends, the ball
feels different speeds on different sides, and Faxen showed that the drag follows the average of
the flow over the ball's surface: the speed at its centre, plus a^2/6 times how much the flow
curves there. The flow's spin turns the ball. So a ball in the middle of a pipe is slower than the
water there. This is not the wall correction that Faxen also found, for a ball moving beside a
wall. The measured force in still water checks Stokes drag. In a pipe, Goldsmith and Mason
measured ball speeds that test the predicted lag indirectly. They saw 4.0 to 11.2% lag in their
widest tube, more than the 1.4 to 3.5% from curvature alone. The tube wall can act on the sphere.
A direct force measurement that isolates the curvature term is still open.

Why the average over the surface: a ball that moves in still fluid is pulled evenly over its
surface, by 3 mu U / (2 a) for each area, and a ball that turns by 3 mu (spin x n). The reciprocal
theorem then turns the force on a held ball into the sum of the flow times that pull, which is the
flow averaged over the surface. Below, the flows of Stokes around both balls are checked against
the equations and their pull is found from them, and the sums are compared with the laws. The
theorem holds for any ambient flow that itself obeys the creeping-flow equations, such as a pipe
flow.
"""

from functools import cache as _cache

use("sources")

_fluids = use("fluids")
_viscous = use("viscous_flow")
_calculus = use("calculus")


def _need(unit, name, x, positive=False):
    """Refuse a value that is not a quantity in `unit` (or of its kind), or not above zero."""
    if not isinstance(x, Quantity) or x.dimension != quantity(f"1 {unit}").dimension:
        raise ChemError(f"the {name} must be a quantity in {unit} or a unit of its kind: {x!r}")
    if positive and not x > 0 * x:
        raise ChemError(f"the {name} must be above zero: it is {x}")


def _need_three(unit, name, v):
    """Refuse something that is not three quantities in `unit`, such as a speed along x, y, z."""
    if not isinstance(v, tuple | list) or len(v) != 3:
        raise ChemError(f"the {name} must be three quantities in {unit}, along x, y, and z: {v!r}")
    for x in v:
        _need(unit, name, x)


def _need_flow(flow, at, bands=1):
    """Refuse a flow that cannot be called, a place that is not three lengths, or bad `bands`."""
    if not callable(flow):
        raise ChemError("the flow must be a function of x, y, and z that gives the three speeds")
    _need_three("m", "place", at)
    if isinstance(bands, bool) or not isinstance(bands, int) or bands < 1:
        raise ChemError(f"the number of bands must be a whole number from 1 up: {bands!r}")


def _holds(check, *args):
    """True if `check` accepts what it is given, and False if it refuses: for ranges."""
    try:
        check(*args)
    except ChemError:
        return False
    return True


def _plus(terms):
    terms = list(terms)
    return sum(terms[1:], terms[0])


def _size(v):
    return sqrt(_plus(x * x for x in v))


def _all_agree(found, expected):
    return all(agrees(f, e) for f, e in zip(found, expected, strict=True))


@_cache
def _directions(bands, /):
    """Directions out of a sphere, each with its share of the surface. The shares add up to 1.

    Rings are equally wide in t = tan(theta / 2), a ratio of whole numbers, so no root is needed.
    Each has four points a quarter turn apart, and a mirror ring below. Weights 2/3 for the middle
    of each step and 1/3 for its edge are Simpson's rule: the error falls 16-fold as steps halve.
    """
    rings = [(exact(f"{2 * k + 1}/{2 * bands}"), exact("2/3")) for k in range(bands)]
    rings += [
        (exact(f"{j}/{bands}"), exact(f"1/{6 if j == bands else 3}")) for j in range(1, bands + 1)
    ]
    points = []
    for t, count in rings:
        wide = 1 + t * t
        up, out = (1 - t * t) / wide, 2 * t / wide
        share = count * t / wide**2  # the area of the ring, up to a factor that all rings share
        for side in (up, -up):
            for direction in ((out, 0, side), (0, out, side), (-out, 0, side), (0, -out, side)):
                points.append((direction, share))
    total = sum(share for _, share in points)
    return tuple((direction, share / total) for direction, share in points)


def _seen(flow, centre, radius, bands):
    return [
        (n, share, flow(*(c + radius * k for c, k in zip(centre, n, strict=True))))
        for n, share in _directions(bands)
    ]


def surface_average(flow, centre, radius, bands=10):
    """The average of a flow over the surface of a ball, in `16 * bands` pieces weighted by area.

    `flow(x, y, z)` gives the three parts of the speed. Nothing of Faxen is used.
    """
    _need_flow(flow, centre, bands)
    _need("m", "radius of the ball", radius, positive=True)
    seen = _seen(flow, centre, radius, bands)
    return tuple(_plus(share * u[i] for _, share, u in seen) for i in range(3))


def spin_from_surface(flow, centre, radius, bands=10):
    """The spin that a ball gets from the flow, found from its surface alone.

    Flow that turns like a solid at w moves the point at n at w x (a n), and the average of n x u
    over the surface is then 2/3 of w times a. So 3 / (2 a) times it is the spin.
    """
    _need_flow(flow, centre, bands)
    _need("m", "radius of the ball", radius, positive=True)
    seen = _seen(flow, centre, radius, bands)
    turned = [
        (share, (n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]))
        for n, share, u in seen
    ]
    return tuple(3 * _plus(share * v[i] for share, v in turned) / (2 * radius) for i in range(3))


def _slopes(flow, at, *by):
    """Each part of the flow differentiated by the coordinates in `by`, with a unit even if 0."""
    x, y, z = _calculus.variables(*at, order=2)
    unit = Quantity(exact(1), flow(*at)[0].dimension) / Quantity(exact(1), at[0].dimension) ** len(
        by
    )
    found = [_calculus.derivative(0 * x + part, *by).value for part in flow(x, y, z)]
    return [f if isinstance(f, Quantity) else f * unit for f in found]


def laplacian(flow, at):
    """How much the flow curves at a point: the second slopes of each part, added up.

    `flow` takes x, y, and z as quantities and gives the three parts of the speed as quantities.
    """
    _need_flow(flow, at)
    ones = [_slopes(flow, at, j, j) for j in range(3)]
    return tuple(_plus(ones[j][i] for j in range(3)) for i in range(3))


def curl(flow, at):
    """How much the flow turns at a point, twice the spin of a leaf that floats in it."""
    _need_flow(flow, at)
    d = [_slopes(flow, at, j) for j in range(3)]  # d[j][i]: part i by coordinate j
    return (d[1][2] - d[2][1], d[2][0] - d[0][2], d[0][1] - d[1][0])


def poiseuille(centre_speed, pipe_radius):
    """The flow of a round pipe along z, with its axis at x = y = 0, as a function of x, y, z."""
    _need("m/s", "speed on the axis", centre_speed)
    _need("m", "radius of the pipe", pipe_radius, positive=True)
    nothing = 0 * centre_speed
    return lambda x, y, z: (nothing, nothing, centre_speed * (1 - (x**2 + y**2) / pipe_radius**2))


def _translating_ball(radius, viscosity, speed):
    """Pressure and velocity of the creeping flow around a ball that moves at `speed` (Stokes).

    Far away the fluid is still, and on the surface it moves with the ball. The pressure is divided
    by the density, which is taken to be 1. Written for x, y, z as series or numbers.
    """
    a, mu = radius, viscosity

    def flow(x, y, z):
        r = _calculus.root(x * x + y * y + z * z)
        along = speed[0] * x + speed[1] * y + speed[2] * z
        push = [
            3 * a * (v / r + along * c / r**3) / 4 + a**3 * (v / r**3 - 3 * along * c / r**5) / 4
            for v, c in zip(speed, (x, y, z), strict=True)
        ]
        return (3 * mu * a * along / (2 * r**3), *push)

    return flow


def _turning_ball(radius, spin):
    """Pressure and velocity of the creeping flow around a ball that turns at `spin`.

    The speed is a^3 (spin x position) / r^3 and the pressure is 0.
    """

    def flow(x, y, z):
        r = _calculus.root(x * x + y * y + z * z)
        w, k = spin, radius**3 / r**3
        return (
            0 * x,
            k * (w[1] * z - w[2] * y),
            k * (w[2] * x - w[0] * z),
            k * (w[0] * y - w[1] * x),
        )

    return flow


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _pull(flow, viscosity, at, direction):
    """The force on each area of a ball's surface, from the pressure and the friction of a flow.

    It is -p n + mu (grad u + grad u transposed) n, where n is the direction out of the surface,
    found from the slopes of the flow at that point (not from any formula for the answer).
    """
    pressure, *speed = flow(*_calculus.variables(*at, order=2))
    zero = 0 * pressure
    slope = [[_calculus.derivative(zero + speed[i], j).value for j in range(3)] for i in range(3)]
    return tuple(
        -pressure.value * n_i
        + viscosity * _plus((slope[i][j] + slope[j][i]) * direction[j] for j in range(3))
        for i, n_i in enumerate(direction)
    )


def _against_fluid(flow, curving, velocity, radius):
    """What the ball moves against: the flow averaged over the ball, less the ball's speed."""
    return tuple(f + radius**2 * c / 6 - v for f, c, v in zip(flow, curving, velocity, strict=True))


def _need_ball(density, viscosity, radius):
    _need("kg/m^3", "density", density, positive=True)
    _need("Pa s", "viscosity", viscosity, positive=True)
    _need("m", "radius of the ball", radius, positive=True)


def _need_push(force, density, viscosity, radius, velocity, flow, curving):
    _need_ball(density, viscosity, radius)
    for unit, name, v in (
        ("N", "force", force),
        ("m/s", "speed of the ball", velocity),
        ("m/s", "speed of the flow", flow),
        ("m^-1 s^-1", "curving of the flow", curving),
    ):
        _need_three(unit, name, v)


def _creeping(force, density, viscosity, radius, velocity, flow, curving):
    """The ball creeps: the Reynolds number of its speed against the fluid is below 0.1."""
    if not _holds(_need_push, force, density, viscosity, radius, velocity, flow, curving):
        return False
    seen = _size(_against_fluid(flow, curving, velocity, radius))
    return _fluids.reynolds(density, seen, 2 * radius, viscosity) < exact("0.1")


@law(
    when=_creeping,
    source="Faxen, Ann. Phys. 373, 89 (1922), doi:10.1002/andp.19223731003",
)
def faxen_force(force, density, viscosity, radius, velocity, flow, curving):
    """The force of the fluid on a ball: Stokes drag, with the flow averaged over the ball.

    It is 6 pi mu a times (the flow at the centre + a^2/6 times its curving there - the ball's
    speed). `flow` and `curving` are the speed and its Laplacian at the centre, as if the ball
    were not there. Exact if the flow around is itself a creeping one, as its Laplacian is then
    harmonic and the average over the surface has no more terms. Otherwise
    off by terms of order a^4. The walls are far away, and the ball creeps: the Reynolds number
    of its speed against the fluid is below 0.1. The range cannot test that the flow around the
    ball creeps too (the Reynolds number of its own shear, density x shear x a^2 / mu, is small),
    as the law is not given the shear: a fast flow past a ball that goes with it is not covered.
    """
    _need_push(force, density, viscosity, radius, velocity, flow, curving)
    seen = _against_fluid(flow, curving, velocity, radius)
    return _all_agree(force, tuple(6 * pi * viscosity * radius * s for s in seen))


def _half(turning, spin):
    return tuple(c / 2 - s for c, s in zip(turning, spin, strict=True))


def _need_turn(torque, density, viscosity, radius, spin, turning):
    _need_ball(density, viscosity, radius)
    for unit, name, v in (
        ("N m", "torque", torque),
        ("s^-1", "spin of the ball", spin),
        ("s^-1", "curl of the flow", turning),
    ):
        _need_three(unit, name, v)


def _turning_slowly(torque, density, viscosity, radius, spin, turning):
    """The ball turns slowly against the fluid: the Reynolds number of its rim is below 0.1."""
    if not _holds(_need_turn, torque, density, viscosity, radius, spin, turning):
        return False
    seen = _size(_half(turning, spin)) * radius
    return _fluids.reynolds(density, seen, radius, viscosity) < exact("0.1")


@law(
    when=_turning_slowly,
    source="Faxen, Ann. Phys. 373, 89 (1922), doi:10.1002/andp.19223731003",
)
def faxen_torque(torque, density, viscosity, radius, spin, turning):
    """The torque of the fluid on a ball: 8 pi mu a^3 times (half the curl of the flow - the spin).

    `turning` is the curl of the flow at the centre of the ball. A ball that nothing turns
    spins at half of it. The Reynolds number of the ball's rim against the fluid is below 0.1.
    """
    _need_turn(torque, density, viscosity, radius, spin, turning)
    seen = _half(turning, spin)
    return _all_agree(torque, tuple(8 * pi * viscosity * radius**3 * x for x in seen))


def _need_pipe(centre_speed, ball_radius, pipe_radius, offset):
    _need("m/s", "speed on the axis", centre_speed)
    _need("m", "radius of the ball", ball_radius, positive=True)
    _need("m", "radius of the pipe", pipe_radius, positive=True)
    _need("m", "offset from the axis", offset)


def _small_in_the_pipe(centre_speed, ball_radius, pipe_radius, offset):
    """The ball is at most a fifth as wide as the pipe, and lies wholly inside it."""
    if not _holds(_need_pipe, centre_speed, ball_radius, pipe_radius, offset):
        return False
    zero = 0 * offset
    return zero < ball_radius * 5 <= pipe_radius and zero <= offset < pipe_radius - ball_radius


def _off_the_axis(centre_speed, ball_radius, pipe_radius, offset):
    """The ball is at most a fifth as wide as the pipe, lies inside it, and is off its axis."""
    return (
        _small_in_the_pipe(centre_speed, ball_radius, pipe_radius, offset) and offset > 0 * offset
    )


def _average_in_a_pipe(centre_speed, ball_radius, pipe_radius, offset):
    """The speed of a ball that nothing pushes: the flow averaged over its surface in pieces.

    This is the law of Faxen in another form: in a creeping flow, the force on the ball is
    6 pi mu a times (this average - its speed). A theorem below shows that step, by the reciprocal
    theorem.
    """
    flow, at = poiseuille(centre_speed, pipe_radius), (offset, 0 * offset, 0 * offset)
    return surface_average(flow, at, ball_radius)[2]


def _spin_in_a_pipe(centre_speed, ball_radius, pipe_radius, offset):
    """The spin of a ball that nothing turns, about the y axis, found from n x u on its surface."""
    flow, at = poiseuille(centre_speed, pipe_radius), (offset, 0 * offset, 0 * offset)
    return spin_from_surface(flow, at, ball_radius)[1]


_radius, _speed = quantity("1 cm"), quantity("2 cm/s")
_cases = [
    (_speed, _radius / 5, _radius, quantity("0 m")),
    (_speed, _radius / 10, _radius, _radius / 2),
    (_speed, _radius / 5, _radius, 3 * _radius / 5),
    (_speed, _radius / 20, _radius, 9 * _radius / 10),
]


@reduction(of=_average_in_a_pipe, when=_small_in_the_pipe, tried=_cases, within=exact("0.00005"))
def free_ball_speed(centre_speed, ball_radius, pipe_radius, offset):
    """How fast a ball that nothing pushes goes along a pipe, `offset` from the axis.

    The speed of the fluid at the centre of the ball, less 2/3 of (a / R)^2 times the speed on the
    axis. So it always lags, more for a larger ball. The walls are not in the model: they slow a
    real ball further, by an amount that this program does not know. Approximate: to 1 part in
    20,000 of the raw average.
    """
    return centre_speed * (1 - (offset**2 + 2 * ball_radius**2 / 3) / pipe_radius**2)


@reduction(of=_spin_in_a_pipe, when=_off_the_axis, tried=_cases[1:], within=exact("0.00005"))
def free_ball_spin(centre_speed, ball_radius, pipe_radius, offset):
    """How fast a ball that nothing turns spins in a pipe, about the axis across its path.

    Half the curl of the flow at the centre of the ball: the offset times the speed on the axis,
    over the radius squared. The ball's size does not matter, as the flow is no more than quadratic.
    """
    return offset * centre_speed / pipe_radius**2


_water, _mu, _bead = quantity("1000 kg/m^3"), quantity("0.93 mPa s"), quantity("0.77 um")
_zero = quantity("0 m")
_no_speed, _no_turn = quantity("0 m/s"), quantity("0 s^-1")
_none, _flat, _free = (_no_speed,) * 3, (quantity("0 m^-1 s^-1"),) * 3, (_no_turn,) * 3
_still, _calm = (quantity("0 N"),) * 3, (quantity("0 N m"),) * 3


@theorem
def a_bead_in_still_water_feels_the_drag_that_stokes_found():
    """Beads 1.54 um wide in water drag at 13.4(2) nN s/m. Then 2/3 or 3/2 of it fail.

    The flow is the same everywhere, so the part for curving is not tested. The viscosity of water
    at 23 C and the width of the bead are the authors' values, taken here as exact. They give the
    drag 6 pi mu a = 13.5 nN s/m, and the authors put 2.3% on it. The measurement did not use
    Stokes' law: the authors found the drag from the thermal motion of the bead and its response
    to a driven stage. The beads were 30 um from each wall, and the authors call the value a bulk
    value; the walls could add up to about 1.4% each by the wall law of Faxen (9/16 of the
    radius over the distance), which is not in this program and is below the 2.3% they give.
    """
    # Schaffer, Norrelykke and Howard, Langmuir 23, 3654 (2007), arXiv:physics/0603037, Sect. V.A.
    drag = measured("13.4(2) nN s/m", "schaffer-2007")
    slip = quantity("1 um/s")
    pushed = (_no_speed, _no_speed, -slip)

    def agree(per_speed):
        force = (_still[0], _still[0], per_speed * slip)
        return faxen_force(force, _water, _mu, _bead, pushed, _none, _flat)

    return agree(drag) and not agree(drag * 2 / 3) and not agree(drag * 3 / 2)


@theorem
def a_ball_in_a_real_pipe_lags_more_than_curvature_alone_predicts():
    """Goldsmith and Mason (1962) measured a larger lag than the wall-free prediction.

    Table II lists three positions in the widest tube (radius 0.400 cm, sphere radius 0.053 cm).
    The authors timed the sphere and calculated the local liquid speed from the measured
    volume flow and parabolic profile, without using the curvature correction in either
    step. They used Happel and Byrne's correction separately to compare with the lag. The
    speeds in the computation are normalized by the speed on the axis, which cancels.

    At r/R = 0.430, 0.625 and 0.813, the measured lags relative to the local liquid speed
    are 4.0%, 4.6% and 11.2%. Curvature alone gives 1.44%, 1.92% and 3.45%, a miss of
    2.56, 2.68 and 7.75 percentage points. The particle Reynolds number based on the
    axis speed is below 0.013 even with the largest flow (0.0712 cm^3/s), the lower
    viscosity from Table I for system 2 (0.5 Pa s) and a fluid density of 2000 kg/m^3.
    The tube wall is only about 1.4 to 4.3 sphere radii from the centre at these positions.
    Table II does not distinguish the horizontal and vertical setups in system 2. Wall
    effects and any axial settling in the vertical setup are omitted by the force-free
    model, so this measures the lag, with no separate reading of the curvature force.
    """
    source_key = "goldsmith-mason-1962"
    radius = measured("0.053(1) cm", source_key)
    pipe = measured("0.4000(17) cm", source_key)
    # One last digit as standard uncertainty where none is given. The pipe's three-standard-
    # uncertainty bound covers the specified bore tolerance of 0.005 cm.
    reference = quantity("1 cm")
    speed = quantity("1 cm/s")
    ball = reference * (radius / pipe)
    flow = poiseuille(speed, reference)
    readings = (
        ("0.430(1)", "0.040(1)"),
        ("0.625(1)", "0.046(1)"),
        ("0.813(1)", "0.112(1)"),
    )
    misses = []
    for position, lag in readings:
        offset = reference * measured(position, source_key)
        local_speed = flow(offset, _zero, _zero)[2]
        predicted_lag = 1 - free_ball_speed(speed, ball, reference, offset) / local_speed
        misses.append(measured(lag, source_key) - predicted_lag)
    return all(
        miss > 0 and exact(low) < miss.value < exact(high)
        for miss, (low, high) in zip(
            misses, (("0.025", "0.027"), ("0.026", "0.028"), ("0.076", "0.079")), strict=True
        )
    )


@theorem
def a_ball_in_a_linear_flow_goes_with_the_fluid_and_spins_at_half_the_curl():
    """In u = (g y, 2g z, 3g x) the flow does not curve, so only the spin changes.

    A ball turning at w in still fluid, or held still in flow that spins at w, feels a torque of
    8 pi mu a^3 w, as in the textbooks.
    """
    shear, where = quantity("3 s^-1"), (quantity("0.2 m"),) * 3

    def flow(x, y, z):
        return (shear * y, 2 * shear * z, 3 * shear * x)

    here, turning, spin = flow(*where), curl(flow, where), quantity("0.0002 s^-1")
    half = tuple(c / 2 for c in turning)
    turn, double = (_no_turn, _no_turn, spin), (_no_turn, _no_turn, 2 * spin)
    torque = 8 * pi * _mu * _bead**3 * spin
    off, no = _calm[0], -torque
    return (
        _all_agree(laplacian(flow, where), _flat)
        and faxen_force(_still, _water, _mu, _bead, here, here, laplacian(flow, where))
        and faxen_torque(_calm, _water, _mu, _bead, half, turning)
        and not faxen_torque(_calm, _water, _mu, _bead, _free, turning)
        and _all_agree(half, (-shear, -3 * shear / 2, -shear / 2))
        and faxen_torque((off, off, no), _water, _mu, _bead, turn, _free)
        and faxen_torque((off, off, torque), _water, _mu, _bead, _free, double)
        and not faxen_torque((off, off, no * 3 / 4), _water, _mu, _bead, turn, _free)
    )


@theorem
def the_curving_of_a_pipe_flow_is_its_pressure_drop_over_the_viscosity():
    """For a creeping flow mu times the Laplacian of the speed is the slope of the pressure."""
    pipe, drop, viscosity = quantity("1 cm"), quantity("4 Pa/m"), quantity("1 mPa s")
    centre = _viscous.through_a_pipe(pipe, drop, viscosity)(_zero)
    flow = poiseuille(centre, pipe)
    curving = laplacian(flow, (quantity("2 mm"), quantity("1 mm"), quantity("3 mm")))
    return agrees(curving[2], -drop / viscosity)


@theorem
def a_ball_on_the_axis_of_a_pipe_goes_slower_by_two_thirds_of_a_over_r_squared():
    """A ball 1/20 as wide as the pipe goes at 599/600 of the speed on the axis, with no push."""
    pipe, ball = quantity("1 cm"), quantity("0.5 mm")
    flow, at = poiseuille(_speed, pipe), (_zero,) * 3
    goes = free_ball_speed(_speed, ball, pipe, _zero)
    velocity = (_no_speed, _no_speed, goes)
    push = faxen_force(_still, _water, _mu, ball, velocity, flow(*at), laplacian(flow, at))
    return goes == _speed * exact("599/600") and push


@theorem
def a_ball_off_the_axis_spins_at_half_the_curl_and_one_on_the_axis_does_not():
    """The spin is the offset times the speed on the axis, over R^2: 0.8 / s for 4 mm in 1 cm."""
    pipe, ball, offset = quantity("1 cm"), quantity("1 mm"), quantity("4 mm")
    spin, flow = free_ball_spin(_speed, ball, pipe, offset), poiseuille(_speed, pipe)
    on_axis = spin_from_surface(flow, (_zero,) * 3, ball)
    return (
        agrees(spin, quantity("0.8 s^-1"))
        and agrees(curl(flow, (offset, _zero, _zero))[1] / 2, spin)
        and all(agrees(s, _no_turn) for s in on_axis)
    )


@theorem
def the_formulas_hold_at_the_corners_and_with_more_pieces():
    """Just inside the range edges, and with 2 and 4 times the pieces, the tolerance holds."""
    pipe, limit = quantity("1 cm"), exact("0.00005")
    corners = [
        (_speed, pipe / 5, pipe, pipe * exact("0.799")),
        (_speed, pipe / 20, pipe, pipe * exact("0.949")),
        (_speed, pipe / 10, pipe, pipe * exact("0.899")),
        (_speed, pipe / 5, pipe, _zero),
    ]
    flow, ball, where = poiseuille(_speed, pipe), pipe / 5, (pipe * exact("0.79"), _zero, _zero)
    speed, spin = surface_average(flow, where, ball)[2], spin_from_surface(flow, where, ball)[1]
    return (
        all(abs(free_ball_speed.gap(*c)) < limit for c in corners)
        and all(abs(free_ball_spin.gap(*c)) < limit for c in corners[:-1])
        and all(
            abs(surface_average(flow, where, ball, n)[2] - speed) / speed < limit / 3
            and abs(spin_from_surface(flow, where, ball, n)[1] - spin) / spin < limit / 3
            for n in (20, 40)
        )
    )


@theorem
def balls_that_are_too_fast_too_wide_or_too_near_the_wall_are_outside_the_laws():
    """A ball 0.5 mm wide in water creeps below 0.09 mm/s, and turns slowly below 0.37 / s.

    A ball in a pipe is covered up to a fifth of its width, and while it lies inside.
    """
    ball, pipe = quantity("0.5 mm"), quantity("1 cm")

    def pushed(speed):
        return (_still, _water, _mu, ball, (_no_speed, _no_speed, speed), _none, _flat)

    def turned(spin):
        return (_calm, _water, _mu, ball, (_no_turn, _no_turn, spin), _free)

    return (
        faxen_force.applies(*pushed(quantity("90 um/s")))
        and not faxen_force.applies(*pushed(quantity("100 um/s")))
        and faxen_torque.applies(*turned(quantity("0.3 s^-1")))
        and not faxen_torque.applies(*turned(quantity("0.5 s^-1")))
        and free_ball_speed.applies(_speed, pipe / 5, pipe, _zero)
        and not free_ball_speed.applies(_speed, pipe / 5, pipe, pipe * exact("0.8"))
        and not free_ball_speed.applies(_speed, pipe * exact("0.21"), pipe, _zero)
        and not free_ball_spin.applies(_speed, pipe / 10, pipe, pipe)
        and not free_ball_spin.applies(_speed, pipe / 10, pipe, _zero)
        and free_ball_spin.applies(_speed, pipe / 10, pipe, pipe / 2)
    )


_ball, _grip, _push = exact(2), exact(3), (exact(1), exact(-2), exact(3))
_turn = (exact(2), exact(-1), exact(1))
_out = [n for n, _ in _directions(2)][
    ::7
]  # some directions out of a sphere, as whole-number ratios


def _obeys_stokes(flow, point):
    """The creeping-flow equations at a point: no fluid piles up, and the pressure slope is mu times
    the curving of the speed. The flow gives pressure (over the density 1), then the speed."""
    pressure, *speed = flow(*_calculus.variables(*point, order=2))
    zero = 0 * pressure
    d = _calculus.derivative
    spreading = _plus(d(zero + speed[i], i).value for i in range(3))
    left = [
        d(zero + pressure, i).value
        - _grip * _plus(d(zero + speed[i], j, j).value for j in range(3))
        for i in range(3)
    ]
    return agrees(spreading, 0) and all(agrees(x, 0) for x in left)


@theorem
def the_flow_around_a_moving_ball_obeys_stokes_and_pulls_evenly_on_its_surface():
    """Known flow around a moving ball fits the equations, and the pull on it is even.

    The flow is that of Stokes for a ball of radius 2 that moves at (1, -2, 3) in a fluid of
    viscosity 3. It obeys the creeping-flow equations at points outside the ball, moves with the
    ball on its surface, and the force on each area of the surface found from its pressure and
    slopes is -3 mu U / (2 a) at every direction tried. The sum is -6 pi mu a U, the drag of Stokes.
    The flow without its a^3 part fits the equations but not the ball, and one with twice the
    pressure fits the ball but not the equations.
    """
    flow = _translating_ball(_ball, _grip, _push)

    def thin(x, y, z):
        """The flow with its a^3 part left out: it fits the equations but not the ball."""
        r = _calculus.root(x * x + y * y + z * z)
        along = _push[0] * x + _push[1] * y + _push[2] * z
        return (
            3 * _ball * _grip * along / (2 * r**3),
            *(
                3 * _ball * (v / r + along * c / r**3) / 4
                for v, c in zip(_push, (x, y, z), strict=True)
            ),
        )

    def pushed(x, y, z):
        """The same flow with twice the pressure: it fits the ball but not the equations."""
        p, *u = flow(x, y, z)
        return 2 * p, *u

    outside = [(2, 3, 6), (-4, 4, 7), (1, -4, 8)]
    drag = _viscous.slow_drag(_grip, _ball, _push[0])
    wanted = tuple(-3 * _grip * v / (2 * _ball) for v in _push)
    on_surface = [tuple(_ball * c for c in n) for n in _out]

    def sticks(f):
        return all(
            all(agrees(u, v) for u, v in zip(f(*at)[1:], _push, strict=True)) for at in on_surface
        )

    even = all(
        all(agrees(f, w) for f, w in zip(_pull(flow, _grip, at, n), wanted, strict=True))
        for at, n in zip(on_surface, _out, strict=True)
    )
    return (
        agrees(4 * pi * _ball**2 * wanted[0], -drag)
        and all(_obeys_stokes(flow, e) for e in outside)
        and sticks(flow)
        and even
        and _obeys_stokes(thin, outside[0])
        and not sticks(thin)
        and not _obeys_stokes(pushed, outside[0])
    )


@theorem
def the_flow_around_a_turning_ball_obeys_stokes_and_pulls_as_minus_three_mu_spin_cross_n():
    """Known flow around a ball of radius 2 that turns at (2, -1, 1), in a fluid of viscosity 3.

    It obeys the creeping-flow equations at points outside the ball, moves with the ball on its
    surface, and the force on each area of the surface, found from its slopes, is -3 mu (spin x n)
    at every direction tried. Its torque follows in the next theorems, by adding it up.
    """
    flow = _turning_ball(_ball, _turn)
    on_surface = [tuple(_ball * c for c in n) for n in _out]
    stuck = all(
        all(agrees(u, a * v) for u, v in zip(flow(*at)[1:], _cross(_turn, n), strict=True))
        for at, n, a in zip(on_surface, _out, (_ball,) * len(_out), strict=True)
    )
    even = all(
        all(
            agrees(f, -3 * _grip * v)
            for f, v in zip(_pull(flow, _grip, at, n), _cross(_turn, n), strict=True)
        )
        for at, n in zip(on_surface, _out, strict=True)
    )
    return all(_obeys_stokes(flow, e) for e in [(2, 3, 6), (-4, 4, 7)]) and stuck and even


def _held_ball_by_reciprocity(flow, centre, radius, viscosity, along, about, bands):
    """The force along axis `along` and the torque about axis `about` on a ball held still.

    This uses no law of Faxen. The reciprocal theorem says that the force on the held ball, along
    the direction of a ball that moves at 1 m/s in still fluid, is minus the sum of (flow x pull of
    that moving ball) over the surface. The same holds for a ball that turns at 1 / s, which gives
    the torque. The pulls are taken from the flows of Stokes above, at each point of the surface
    (not from the formula -3 mu U / 2 a), in the metre, kilogram, and second.
    """
    a, mu = (x.value for x in (radius / quantity("1 m"), viscosity / quantity("1 Pa s")))
    axes = [tuple(exact(int(i == k)) for i in range(3)) for k in (along, about)]
    moving, turning = _translating_ball(a, mu, axes[0]), _turning_ball(a, axes[1])
    area, pa = 4 * pi * radius**2, quantity("1 Pa")
    force = torque = 0 * quantity("1 N m/s")
    for n, share, u in _seen(flow, centre, radius, bands):
        at = tuple(a * c for c in n)
        for field, mine in ((moving, "f"), (turning, "t")):
            pull = _pull(field, mu, at, n)
            part = share * area * _plus(c * w * pa for c, w in zip(u, pull, strict=True))
            if mine == "f":
                force = force - part
            else:
                torque = torque - part
    return force / quantity("1 m/s"), torque / quantity("1 s^-1")


@theorem
def a_ball_held_in_a_pipe_flow_feels_the_faxen_force_and_torque_by_the_reciprocal_theorem():
    """The pull of the moving and the turning ball, summed with the flow, gives Faxen's laws.

    A ball one fifth as wide as the pipe, at 3/5 of the way out, is held still. The sum over its
    surface of (the undisturbed flow x the pull on a ball that moves, or turns, in still fluid)
    is the force along the pipe and the torque across it. They agree with 6 pi mu a (u + a^2/6 times
    its Laplacian) and with 8 pi mu a^3 times half the curl, to 2 parts in 100,000 (the error of
    the sum over the surface; the torque is off by 1 part in 10,000 with half the pieces). A force
    without the curving term, or a torque three quarters as large, are far off.
    """
    pipe, speed = quantity("2 cm"), quantity("1 mm/s")
    ball, mu = pipe / 5, quantity("1 Pa s")
    centre, flow = (pipe * exact("3/5"), _zero, _zero), poiseuille(speed, pipe)
    force, torque = _held_ball_by_reciprocity(flow, centre, ball, mu, 2, 1, 10)
    flat = 6 * pi * mu * ball * flow(*centre)[2]
    faxen = 6 * pi * mu * ball * (flow(*centre)[2] + ball**2 * laplacian(flow, centre)[2] / 6)
    half = 8 * pi * mu * ball**3 * curl(flow, centre)[1] / 2
    limit = exact("0.00002")
    return (
        abs(force / faxen - 1) < limit
        and abs(torque / half - 1) < limit
        and abs(force / flat - 1) > exact("0.001")
        and abs(torque / (3 * half / 4) - 1) > exact("0.1")
    )
