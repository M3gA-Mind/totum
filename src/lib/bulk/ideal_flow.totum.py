"""Flow with no friction: d'Alembert's paradox, lift, and the vortices of Helmholtz.

Without friction, a steady flow past a body pushes on it from the front and the back alike, and the
body feels no drag. Circulation around it gives a push at a right angle to the flow, a lift (Kutta
and Joukowski). Vortices stay with the fluid and keep their strength. The pressure over a body is
added up panel by panel, and whirls are followed in time. Nature does feel drag, and it comes from
the friction that these laws leave out. The field's version of a whirl, the global string, is
here too: its tension grows with the logarithm of its size, and a loop of it shrinks steadily as
it radiates.

All of it is approximate in the same way: the fluid cannot be squeezed, it has no friction, and its
flow has no whirl except the ones that are put in. A body is smooth, so a sum over its panels
shrinks faster than any power of the panel size, until it is as exact as the numbers.
"""

from totum import *

use("sources")

_fluids = use("fluids")
_viscous = use("viscous_flow")
_calculus = use("calculus")
_simulation = use("simulation")

_PANELS = 256
_METRE, _SECOND = quantity("1 m"), quantity("1 s")


_PLAIN = (_METRE / _METRE).dimension


def _is(value, unit):
    """Whether this is a quantity of the unit given, or of a unit of its kind."""
    return isinstance(value, Quantity) and value.dimension == quantity(f"1 {unit}").dimension


def _need(unit, floor="above", **values):
    """Refuse a value that is not a quantity in `unit`, and one that is below the `floor`.

    The floor is "above" (zero is refused too), "from" (zero is let through) or "none".
    """
    for name, x in values.items():
        if not _is(x, unit):
            raise ChemError(f"the {name} must be a quantity in {unit}, or its kind: it is {x!r}")
        if floor == "above" and not x > 0 * x:
            raise ChemError(f"the {name} must be above zero: it is {x}")
        if floor == "from" and not x >= 0 * x:
            raise ChemError(f"the {name} must not be below zero: it is {x}")


def _plain(name, value):
    """Refuse a value that is not a plain number: a whole number, a fraction, or a unitless one."""
    ok = isinstance(value, (int, type(exact(1)))) or (
        isinstance(value, Quantity) and value.dimension == _PLAIN
    )
    if isinstance(value, bool) or not ok:
        raise ChemError(f"the {name} must be a plain number: it is {value!r}")


def _place(name, place):
    """Refuse anything but a place in the plane: two lengths, `(x, y)`."""
    if not (isinstance(place, (tuple, list)) and len(place) == 2):
        raise ChemError(f"the {name} must be two lengths (x, y): it is {place!r}")
    _need("m", floor="none", **{f"x of the {name}": place[0], f"y of the {name}": place[1]})


def _list(name, values):
    """Refuse anything but a list or tuple, and give it back as a tuple."""
    if not isinstance(values, (tuple, list)):
        raise ChemError(f"the {name} must be a list: it is {values!r}")
    return tuple(values)


# Flow past a body, with the pressure added up over its surface.


def body(radius, focus, centre):
    """A smooth body that a flow with no friction passes, along its length, in two dimensions.

    It is a circle of `radius` around `centre` (two lengths, from the middle of the plane), moved by
    z -> z + focus^2 / z (Joukowski). With `centre` at 0 it is an ellipse, and a circle with
    `focus` 0. A centre off the middle bends it into a lopsided shape with a fat nose and a thin
    tail. The circle must surround both points z = focus and z = -focus, or the body has a corner.
    """
    _need("m", radius=radius)
    _need("m", floor="from", focus=focus)
    _place("centre", centre)
    x, y = centre
    if not ((focus - x) ** 2 + y**2 < radius**2 and (focus + x) ** 2 + y**2 < radius**2):
        raise ChemError("the circle must surround both foci, so move its centre or make it bigger")
    return thing("body", radius=radius, focus=focus, centre=(x, y))


def _length(z):
    return sqrt(z.re**2 + z.im**2)


def pressure_force(shape, density, speed, circulation, incidence):
    """The drag and the lift on a body per length, summed over 256 panels (see `panel_force`)."""
    return panel_force(shape, density, speed, circulation, incidence, _PANELS)


def panel_force(shape, density, speed, circulation, incidence, panels):
    """Add up the pressure over the surface of a body in a steady flow, per length of the body.

    Gives the part of the force along the flow (the drag) and across it (the lift), with the lift
    positive when the circulation runs clockwise. The flow comes at `incidence` radians, a plain
    number, to the length of the body. Its speed along the surface is worked out from a complex
    velocity potential, then Bernoulli gives the pressure on each of `panels` panels, and the force
    is the sum of pressure times panel. A pressure that is the same everywhere adds up to nothing
    on a closed body, so it is left out: the pressures are those above the far-away one.

    Each panel is a step of 2 pi / `panels` in the angle round the circle, and it is given the
    length and direction that the surface has at its middle, where the pressure is taken. Then the
    sum is a midpoint rule for a smooth curve that closes, and it converges faster than any power
    of the panel size. The straight chord between two corners would not: its length differs from
    that at the middle by a term of the second order, and the drag would only shrink as the square.
    """
    if not (
        isinstance(shape, Thing)
        and shape.name == "body"
        and set(shape.properties) == {"radius", "focus", "centre"}
    ):
        raise ChemError(f"the body must be made by `body(radius, focus, centre)`: it is {shape!r}")
    _need("kg/m^3", density=density)
    _need("m/s", speed=speed)
    _need("m^2/s", floor="none", circulation=circulation)
    _plain("incidence", incidence)
    if isinstance(panels, bool) or not isinstance(panels, int):
        raise ChemError(f"the panels must be a whole number: it is {panels!r}")
    if panels < 8:
        raise ChemError("at least 8 panels are needed to add up the pressure on a body")
    a, c = shape.radius, shape.focus / shape.radius
    middle_ = amplitude(shape.centre[0] / a, shape.centre[1] / a)
    flow_in, flow_out = phase(incidence), phase(-incidence)
    swirl = amplitude(0, circulation / (speed * a) / (2 * pi))
    along = across = exact(0)
    for k in range(panels):
        turn = phase(2 * pi * (2 * k + 1) / (2 * panels))
        z = middle_ + turn
        velocity = flow_out - flow_in / (turn * turn) + swirl / turn
        v = _length(velocity) / _length(1 - c * c / (z * z))
        side = amplitude(0, 1) * turn * (1 - c * c / (z * z)) * (2 * pi / panels)
        along -= (1 - v * v) * side.im
        across += (1 - v * v) * side.re
    scale = density * speed**2 * a / 2
    return (
        scale * (along * cos(incidence) + across * sin(incidence)),
        scale * (across * cos(incidence) - along * sin(incidence)),
    )


def pressure_lift(density, speed, circulation, shape, incidence):
    """The lift on a body per length, from the sum of the pressure over its surface."""
    return pressure_force(shape, density, speed, circulation, incidence)[1]


def _resolved(density, speed, circulation, shape, incidence):
    """The circle clears both foci by a fifth of its radius, and the circulation is not small.

    The circulation is at least half the speed times the radius. The first keeps the tail from
    getting too thin for panels: the sum converges more slowly as the tail thins, and at the edge of
    this range 256 panels were off by 4e-15 of the lift. The second keeps the lift well above what
    the sum gets wrong even with no circulation, since the gap is a share of the lift.
    """
    if not (
        isinstance(shape, Thing)
        and shape.name == "body"
        and _is(density, "kg/m^3")
        and _is(speed, "m/s")
        and _is(circulation, "m^2/s")
    ):
        return False
    if not (density > 0 * density and speed > 0 * speed):
        return False
    a, c = shape.radius, shape.focus
    x, y = shape.centre
    clear = all((c * s - x) ** 2 + y**2 < (4 * a / 5) ** 2 for s in (1, -1))
    return clear and 2 * abs(circulation) >= speed * a


_shapes = [
    body(quantity("1 m"), quantity("0.6 m"), (quantity("-0.1 m"), quantity("0.15 m"))),
    body(quantity("1 m"), quantity("0.5 m"), (quantity("0 m"), quantity("0 m"))),
    body(quantity("2 m"), quantity("1.2 m"), (quantity("-0.2 m"), quantity("-0.1 m"))),
]
_AIR, _WIND = quantity("1.2 kg/m^3"), quantity("10 m/s")
_NO_FRICTION = quantity("0 Pa s")


@reduction(
    of=pressure_lift,
    tried=[
        (_AIR, _WIND, quantity("5 m^2/s"), _shapes[0], exact("1/10")),
        (_AIR, _WIND, quantity("-6 m^2/s"), _shapes[1], exact("-1/5")),
        (_AIR, quantity("40 m/s"), quantity("45 m^2/s"), _shapes[2], exact("3/10")),
    ],
    within=exact("1e-9"),
    when=_resolved,
)
def lift_from_circulation(density, speed, circulation, shape, incidence):
    """The lift per length is the density, the speed, and the circulation (Kutta and Joukowski).

    The shape of the body and the angle of the flow do not matter.
    """
    return density * speed * circulation


def _not_squeezed(push, density, speed, size, sound_speed):
    """The flow is below three tenths of the speed of sound, so air can be taken as not squeezed."""
    return _is(speed, "m/s") and _is(sound_speed, "m/s") and 10 * speed < 3 * sound_speed


@law(
    when=_not_squeezed,
    source=(
        "Wikipedia, Kutta-Joukowski theorem, "
        "https://en.wikipedia.org/wiki/Kutta%E2%80%93Joukowski_theorem"
    ),
)
def kutta_joukowski(lift, density, speed, circulation, sound_speed):
    """A body in a steady frictionless flow is pushed across it by density x speed x circulation.

    The push is per length of a long body, and the same for any shape. The circulation is that of
    the speed along any loop around the body, and it is what makes the pressure higher on one side.
    Approximate: friction and the squeezing of the fluid are left out, and the flow must be steady.
    The lift must be within a thousandth of that. This was not fitted to data: it is far above the
    1e-9 that the sums over panels leave, and a lift 1% too big fails it.
    """
    _need("N/m", floor="none", lift=lift)
    _need("kg/m^3", density=density)
    _need("m/s", speed=speed)
    _need("m^2/s", floor="none", circulation=circulation)
    wanted = density * speed * circulation
    return abs(lift - wanted) <= abs(wanted) / 1000


def _refused(rule, *case):
    """Whether a law, used on a case outside its range, is refused with an error."""
    try:
        rule(*case)
    except ChemError:
        return True
    return False


def _without_friction(drag, density, speed, size, sound_speed, viscosity):
    """The fluid has no friction (viscosity 0) and the flow is below 0.3 of the speed of sound.

    No real fluid is in this range: air and water have friction, however small, and then the law
    is refused. That is the paradox, and the reason is in the boundary layer.
    """
    return (
        _is(viscosity, "Pa s")
        and viscosity == 0 * viscosity
        and _is(speed, "m/s")
        and _is(sound_speed, "m/s")
        and 10 * speed < 3 * sound_speed
    )


@law(
    when=_without_friction,
    source=(
        "Wikipedia, D'Alembert's paradox, https://en.wikipedia.org/wiki/D%27Alembert%27s_paradox"
    ),
)
def d_alembert(drag, density, speed, size, sound_speed, viscosity):
    """A body in a steady flow with NO FRICTION feels no force along the flow (d'Alembert).

    Nature breaks this law, and so it is only for a fluid whose `viscosity` is 0: for any real
    fluid the call is refused, and a real ball feels drag (see the theorems below). `size` is the
    width of the body for one of unit length, or its frontal area, so that density x speed squared
    x size is a force of the same kind as the drag. Approximate: the drag must be below a millionth
    of that, which is all that the sums over panels of this program leave over, and a drag from
    friction or from a wake is thousands of times larger. The flow has to stay attached to the
    body, with no whirls leaving it.
    """
    _need("kg/m^3", density=density)
    _need("m/s", speed=speed)
    if not (isinstance(size, Quantity) and size > 0 * size):
        raise ChemError(f"the size must be a width or an area above zero: it is {size!r}")
    force = density * speed**2 * size
    if not (isinstance(drag, Quantity) and drag.dimension == force.dimension):
        raise ChemError(
            f"the drag must be a force in the unit of density x speed^2 x size: {drag!r}"
        )
    return abs(drag) < force / 10**6


def sphere_pressure_force(radius, density, speed):
    """The force of pressure on a ball in a steady flow with no friction, as two numbers.

    The first is the force along the flow on the whole ball, and the second the one on its upstream
    half alone. Flow past a ball has a velocity potential of (3/2) speed x radius x cos(angle) on
    its surface. The speed along the surface is the change of that over each of 64 rings, divided
    by the length of the ring along the surface, and Bernoulli gives the pressure on each ring.
    The pressures are those above the far-away one.
    """
    _need("m", radius=radius)
    _need("kg/m^3", density=density)
    _need("m/s", speed=speed)
    rings = 64
    whole = front = exact(0)
    for k in range(rings):
        angle, next_ = pi * k / rings, pi * (k + 1) / rings
        slope = 3 * (cos(next_) - cos(angle)) / (2 * (next_ - angle))
        push = -(1 - slope**2) * (sin(next_) ** 2 - sin(angle) ** 2)
        whole += push
        if 2 * k + 1 > rings:
            front += push
    scale = pi * radius**2 * density * speed**2 / 2
    return whole * scale, front * scale


# Whirls. A point whirl turns the fluid around it at a speed of circulation / (2 pi distance).


def whirl_velocity(at, whirls):
    """The velocity at a place, `(x, y)`, from whirls given as `(circulation, (x, y))`.

    Counterclockwise circulation is positive. A place on a whirl itself is an error: the speed there
    would be endless.
    """
    _place("place", at)
    for whirl in _list("whirls", whirls):
        if not (isinstance(whirl, (tuple, list)) and len(whirl) == 2):
            raise ChemError(f"each whirl must be (circulation, (x, y)): it is {whirl!r}")
        _need("m^2/s", floor="none", circulation=whirl[0])
        _place("place of the whirl", whirl[1])
    return _velocity(at, whirls)


def _velocity(at, whirls):
    """`whirl_velocity` for places and whirls that are already known to be good."""
    x, y = at
    u = v = 0 * _METRE / _SECOND
    for strength, (px, py) in whirls:
        du, dv = _swirl(strength, x - px, y - py)
        u, v = u + du, v + dv
    return u / (2 * pi), v / (2 * pi)


def _swirl(strength, dx, dy):
    """The speed that a whirl gives at a distance, times 2 pi: nothing but arithmetic."""
    closeness = dx * dx + dy * dy
    if not closeness > 0 * closeness:
        raise ChemError("a point whirl has an endless speed at its own place")
    return -strength * dy / closeness, strength * dx / closeness


def _carried(strengths, count):
    """How fast every place in a state changes: whirls are carried by the others, loops by all."""

    def rule(state):
        places = [(state[i], state[i + 1]) for i in range(0, len(state), 2)]
        whirls = list(zip(strengths, places[:count], strict=True))
        rates = []
        for i, place in enumerate(places):
            others = [w for j, w in enumerate(whirls) if j != i] if i < count else whirls
            rates += _velocity(place, others)
        return tuple(rates)

    return rule


def follow_whirls(strengths, places, step, count, loop=()):
    """The places of whirls, and of fluid points on a `loop`, after each of `count` steps.

    Each whirl is carried by the flow of all the others, and each point of the loop by the flow of
    all whirls. A state lists every `x` and `y`, whirls first. Steps follow Runge and Kutta, so
    half the step leaves about a sixteenth of the error.
    """
    strengths, places, loop = (
        _list("strengths", strengths),
        _list("places", places),
        _list("loop", loop),
    )
    if len(strengths) != len(places):
        raise ChemError("each whirl needs a circulation and a place")
    _need("m^2/s", floor="none", **{f"circulation {i}": g for i, g in enumerate(strengths)})
    for place in (*places, *loop):
        _place("place", place)
    _need("s", step=step)
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise ChemError(f"the count must be a whole number of steps, at least 1: it is {count!r}")
    start = [x for place in [*places, *loop] for x in place]
    return _simulation.follow(_carried(strengths, len(places)), start, step, count)


def loop_circulation(state, strengths):
    """The circulation around the loop in a state of `follow_whirls`: the speed along it, added up.

    Its points are the ones after the whirls, in order, and the last joins the first. The speed is
    averaged over each side, so a loop with few points leaves an error that shrinks with the square
    of their spacing.
    """
    strengths, state = _list("strengths", strengths), _list("state", state)
    count = len(strengths)
    _need("m^2/s", floor="none", **{f"circulation {i}": g for i, g in enumerate(strengths)})
    _need("m", floor="none", **{f"entry {i} of the state": x for i, x in enumerate(state)})
    if len(state) % 2 or len(state) < 2 * count + 6:
        raise ChemError("the state must hold each whirl and then at least 3 points of a loop")
    places = [(state[i], state[i + 1]) for i in range(0, len(state), 2)]
    whirls = list(zip(strengths, places[:count], strict=True))
    loop = places[count:]
    speeds = [_velocity(p, whirls) for p in loop]
    total = 0 * _METRE * _METRE / _SECOND
    for k, (a, b) in enumerate(zip(loop, [*loop[1:], loop[0]], strict=True)):
        (ua, va), (ub, vb) = speeds[k], speeds[(k + 1) % len(loop)]
        total += (ua + ub) * (b[0] - a[0]) / 2 + (va + vb) * (b[1] - a[1]) / 2
    return total


def curl(velocity):
    """The vorticity of a velocity field: a function of three series that gives three series."""

    if not callable(velocity):
        raise ChemError(f"the velocity must be a function of x, y and z: it is {velocity!r}")

    def vorticity(x, y, z):
        u, v, w = (x * 0 + part for part in velocity(x, y, z))
        d = _calculus.derivative
        return d(w, 1) - d(v, 2), d(u, 2) - d(w, 0), d(v, 0) - d(u, 1)

    return vorticity


def _a_vorticity_at_a_point(vorticity, point):
    """The vorticity is a function of x, y, and z, and the point is three numbers (x, y, z)."""
    return callable(vorticity) and isinstance(point, (tuple, list)) and len(point) == 3


@law(
    when=_a_vorticity_at_a_point,
    source="Helmholtz, J. Reine Angew. Math. 55, 25 (1858), doi:10.1515/crll.1858.55.25",
)
def vortex_lines_do_not_end(vorticity, point):
    """The vorticity of a flow has no source: its vortex lines close, or reach the edge (Helmholtz).

    `vorticity` takes three series, `x`, `y`, and `z`, and gives its three parts as series. The
    law asks that its divergence is 0 at `point`. Then what goes into a piece of vortex tube comes
    out of it, and the strength of the tube is the same along it. Holds for any fluid, since it is
    only about what a vorticity can be: it is the curl of a speed.
    """
    for coordinate in point:
        _plain("coordinate", coordinate)
    x, y, z = _calculus.variables(*point, order=2)
    wx, wy, wz = vorticity(x, y, z)
    d = _calculus.derivative
    return agrees((d(wx, 0) + d(wy, 1) + d(wz, 2)).value, 0)


def _unspread(here, there, radius, age, viscosity):
    """Friction has spread the vorticity by under a tenth of the radius of the tube: 400 nu t < r^2.

    A whirl spreads over a width of about the root of 4 x viscosity x time (Lamb and Oseen).
    """
    return (
        _is(radius, "m")
        and _is(age, "s")
        and _is(viscosity, "m^2/s")
        and 400 * viscosity * age < radius**2
    )


@law(
    when=_unspread,
    source="Helmholtz, J. Reine Angew. Math. 55, 25 (1858), doi:10.1515/crll.1858.55.25",
)
def helmholtz_tube(here, there, radius, age, viscosity):
    """The strength of a vortex tube is the same along it: vorticity x cross-section (Helmholtz).

    `here` and `there` each hold a vorticity and the area of the tube at the place. The tube may
    stretch, and it then spins faster where it is thinner. Holds for flow without friction, so
    for a tube that was made not long ago, as far as its `radius` is concerned.
    """
    for name, tube in (("here", here), ("there", there)):
        if not (isinstance(tube, (tuple, list)) and len(tube) == 2):
            raise ChemError(f"{name} must be (vorticity, area of the tube): it is {tube!r}")
        _need("s^-1", floor="none", **{f"vorticity {name}": tube[0]})
        _need("m^2", **{f"area {name}": tube[1]})
    _need("m", radius=radius)
    _need("s", floor="from", age=age)
    _need("m^2/s", floor="from", viscosity=viscosity)
    return agrees(here[0] * here[1], there[0] * there[1])


# Air at room temperature. The speed of sound follows from the adiabatic index 7/5 of air, the
# pressure of one atmosphere, and the density, so it is a computed number and not a measured one.
_sound = sqrt(exact("7/5") * quantity("1 atm") / _AIR)

# NASA Glenn Research Center, Beginners Guide to Aeronautics, "Shape Effects on Drag",
# https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/shape-effects-on-drag/: "a sphere has a
# Cd that varies from .07 to .5", found by "placing models in a wind tunnel". The page gives one or
# two digits, so the bound is taken as half of the last one.
_least_ball_drag = measured("0.070(2)", "nasa-shape-drag")
_most_ball_drag = measured("0.50(2)", "nasa-shape-drag")


# https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/dynamic-pressure/
# https://engineering.purdue.edu/~wassgren/teaching/ME30800/NotesAndReading/BernoullisEquation_Reading.pdf
_stream_density = unknown("rho", "kg m^-3")
_stream_speed = unknown("speed", "m/s")
_speed_gradient = unknown("speed_gradient", "s^-1")
_pressure_gradient = unknown("pressure_gradient", "Pa/m")
_enthalpy_gradient = unknown("enthalpy_gradient", "m s^-2")
_stream = (_stream_density, _stream_speed, _speed_gradient, _pressure_gradient, _enthalpy_gradient)
_stream_case = [
    _stream_density == quantity("1 kg m^-3"),
    _stream_speed == quantity("1 m/s"),
    _speed_gradient == quantity("1 s^-1"),
    _pressure_gradient == quantity("-1 Pa/m"),
    _enthalpy_gradient == quantity("-1 m s^-2"),
]


def _positive_density(density, speed, speed_gradient, pressure_gradient, enthalpy_gradient):
    """The density along the streamline is positive."""
    return density > 0


@law(
    when=_positive_density,
    over=_stream,
    source="NASA Glenn, Dynamic Pressure, differential momentum equation",
)
def euler_streamline_momentum(density, speed, speed_gradient, pressure_gradient, enthalpy_gradient):
    """In steady inviscid flow without body forces, pressure changes the streamline momentum."""
    return density * speed * speed_gradient + pressure_gradient == 0


@law(when=_positive_density, over=_stream, source="Purdue ME 308, Bernoulli's equation, Eq. 5.355")
def isentropic_enthalpy_gradient(
    density, speed, speed_gradient, pressure_gradient, enthalpy_gradient
):
    """At constant entropy, the enthalpy gradient is the pressure gradient per density."""
    return density * enthalpy_gradient == pressure_gradient


@law(
    when=_positive_density,
    over=_stream,
    from_=[euler_streamline_momentum, isentropic_enthalpy_gradient],
    example=_stream_case,
)
def bernoulli_streamline_differential(
    density, speed, speed_gradient, pressure_gradient, enthalpy_gradient
):
    """The gradient of specific enthalpy plus specific kinetic energy vanishes."""
    return speed * speed_gradient + enthalpy_gradient == 0


@theorem
def a_steady_isentropic_streamline_obeys_the_bernoulli_differential():
    """The two premises fit a state with increasing speed and decreasing pressure."""
    case = tuple(
        quantity(text) for text in ("1 kg m^-3", "1 m/s", "1 s^-1", "-1 Pa/m", "-1 m s^-2")
    )
    invalid = (quantity("0 kg m^-3"), *case[1:])
    laws = [
        euler_streamline_momentum,
        isentropic_enthalpy_gradient,
        bernoulli_streamline_differential,
    ]
    return all(item(*case) and not item.applies(*invalid) for item in laws)


@theorem
def a_lopsided_body_feels_no_drag_and_the_sum_gets_exact_faster_than_any_power():
    """The sum is 0 over the width, and 16 to 64 panels shrink it by far more than a power.

    Nothing here makes the two sides alike: the body is not symmetric and it has a circulation.
    Its pressure is high at the nose, low over the back, and the sum along the flow still cancels.
    For a smooth closed curve the error of a midpoint rule falls faster than any power of the
    step, and here doubling the panels from 16 to 32 and from 32 to 64 divides it by over a
    hundred and by over a thousand. A sum along chords would only have fallen to a quarter.
    """
    shape, circulation, incidence = _shapes[0], quantity("5 m^2/s"), exact("1/10")
    width = 2 * shape.radius
    scale = _AIR * _WIND**2 * width

    def drag(panels):
        return abs(panel_force(shape, _AIR, _WIND, circulation, incidence, panels)[0])

    sixteen, thirty_two, sixty_four, wide = drag(16), drag(32), drag(64), drag(256)
    return (
        sixteen > scale / 10_000
        and 100 * thirty_two < sixteen
        and 1000 * sixty_four < thirty_two
        and wide < scale / 10**9
        and d_alembert(wide, _AIR, _WIND, width, _sound, _NO_FRICTION)
    )


@theorem
def the_pressure_of_a_ball_pulls_its_front_half_and_cancels_overall():
    """The whole sum is 0 by the mirror symmetry of the ball, which the lopsided body above lacks.

    The front half alone feels a pull of a sixteenth of the density x speed squared x frontal area,
    to 1% of that, as adding up the pressure 1 - (9/4) sin^2(angle) by hand gives, and the back half
    the same push.
    """
    radius, speed = quantity("0.1 m"), quantity("50 m/s")
    whole, front = sphere_pressure_force(radius, _AIR, speed)
    size = pi * radius**2
    return (
        abs(whole) < _AIR * speed**2 * size / 10**9
        and abs(front + _AIR * speed**2 * size / 16) < _AIR * speed**2 * size / 1600
        and d_alembert(whole, _AIR, speed, size, _sound, _NO_FRICTION)
    )


@theorem
def lift_is_the_density_times_speed_times_circulation_for_any_shape():
    """Pressure summed over three different bodies gives the same lift, to a part in 10^9.

    Flipping the circulation flips the lift, and doubling it doubles the lift.
    """
    circulation = quantity("6 m^2/s")
    shapes = [(_shapes[0], exact("1/10")), (_shapes[1], exact("-1/5")), (_shapes[2], exact("3/10"))]
    lifts = [pressure_lift(_AIR, _WIND, circulation, s, a) for s, a in shapes]
    wanted = _AIR * _WIND * circulation
    ellipse, tilt = _shapes[1], exact("-1/5")
    down = pressure_lift(_AIR, _WIND, -circulation, ellipse, tilt)
    double = pressure_lift(_AIR, _WIND, 2 * circulation, ellipse, tilt)
    return (
        all(abs(lift / wanted - 1) < exact("1e-9") for lift in lifts)
        and abs(down / lifts[1] + 1) < exact("1e-9")
        and abs(double / lifts[1] - 2) < exact("2e-9")
        and lift_from_circulation.gap(_AIR, _WIND, circulation, _shapes[0], exact("1/10"))
        < exact("1e-9")
    )


@theorem
def a_wrong_lift_or_a_fast_flow_is_refused():
    """The pressure sum passes, one that is 1% more, twice or half fails, and 150 m/s is too fast.

    The lift is the sum over the panels of one body, and not the formula, so the law is not fed
    its own answer.
    """
    circulation = quantity("6 m^2/s")
    lift = pressure_lift(_AIR, _WIND, circulation, _shapes[0], exact("1/10"))
    return (
        kutta_joukowski(lift, _AIR, _WIND, circulation, _sound)
        and not kutta_joukowski(exact("1.01") * lift, _AIR, _WIND, circulation, _sound)
        and not kutta_joukowski(2 * lift, _AIR, _WIND, circulation, _sound)
        and not kutta_joukowski(lift / 2, _AIR, _WIND, circulation, _sound)
        and not kutta_joukowski.applies(lift, _AIR, quantity("150 m/s"), circulation, _sound)
        and d_alembert(quantity("0 N/m"), _AIR, _WIND, quantity("2 m"), _sound, _NO_FRICTION)
        and not d_alembert(quantity("12 N/m"), _AIR, _WIND, quantity("2 m"), _sound, _NO_FRICTION)
        and not d_alembert.applies(
            quantity("0 N/m"), _AIR, quantity("150 m/s"), quantity("2 m"), _sound, _NO_FRICTION
        )
        and not lift_from_circulation.applies(
            _AIR, _WIND, quantity("1 m^2/s"), _shapes[0], exact("1/10")
        )
    )


@theorem
def the_ideal_flow_past_a_cylinder_obeys_navier_and_stokes_yet_slips():
    """Its whirl is 0, so friction adds nothing to the equations, and any friction fits.

    Only the wall disagrees: at the top of the cylinder the water moves at twice the speed far
    away, and a real wall holds the water still. Units are the radius and the far speed. At that
    point Bernoulli gives the pressure of the surface formula, 1 - 4 sin^2(angle), as -3 / 2 of
    the density x speed squared.
    """

    def flow(t, x, y, z):
        near = (x * x + y * y) ** 2
        u = 1 - (x * x - y * y) / near
        v = -2 * x * y / near
        return (1 - u * u - v * v) / 2, u, v, 0 * x

    event = (0, 2, 1, 0)
    obeys = all(
        _viscous.nothing_piles_up(found) and _viscous.navier_stokes(found)
        for found in (_viscous.Flow(flow, exact(f), event) for f in ("1/100", "3", "100"))
    )
    density, far = _fluids.water_density, quantity("2 m/s")
    top = _fluids.bernoulli(
        density,
        (quantity("0 Pa"), far, 0 * _METRE),
        (-3 * density * far**2 / 2, 2 * far, 0 * _METRE),
    )
    flat = _fluids.bernoulli(
        density, (quantity("0 Pa"), far, 0 * _METRE), (quantity("0 Pa"), 2 * far, 0 * _METRE)
    )
    return obeys and top and not flat


@theorem
def real_balls_feel_the_drag_that_ideal_ones_do_not():
    """NASA's tunnels measured 0.07 to 0.5 of density x speed squared / 2 x frontal area on balls.

    That is 3.5% to 25% of density x speed squared x area. The law of d'Alembert says 0, so it is
    false for those drags. It is also refused for any fluid with friction, even a viscosity of a
    billionth of a pascal second, for that is the range of the law. Prandtl's reason (1904):
    friction holds a thin layer of fluid against the surface, the layer lets go on the back of a
    bluff body, and a wake with low pressure is left there. The front is pushed as the ideal flow
    says and the back is not, so the pressures no longer cancel.
    """
    radius, speed = quantity("0.1 m"), quantity("50 m/s")
    size = pi * radius**2
    drags = [c * _AIR * speed**2 * size / 2 for c in (_least_ball_drag, _most_ball_drag)]
    tiny = quantity("1e-9 Pa s")
    return (
        _least_ball_drag > exact("0.05")
        and all(not d_alembert(d, _AIR, speed, size, _sound, _NO_FRICTION) for d in drags)
        and all(not d_alembert.applies(d, _AIR, speed, size, _sound, tiny) for d in drags)
        and all(_refused(d_alembert, d, _AIR, speed, size, _sound, tiny) for d in drags)
        and all(abs(d) > _AIR * speed**2 * size / 10**3 for d in drags)
        and drags[1] > 5 * drags[0]
    )


_THREE = quantity("3 m^2/s")


@theorem
def two_equal_whirls_circle_each_other_at_circulation_over_pi_distance_squared():
    """Two whirls of 2 m^2/s a metre apart turn about their middle at 2 / pi radians a second.

    That is the circulation over pi x distance squared. Each whirl is carried by the flow of the
    other, and is followed for a second in 20 steps. It lands within a micrometre of the circle,
    which is far above the error of the steps, about 6 nm.
    """
    strength = quantity("2 m^2/s")
    places = [(0 * _METRE, 0 * _METRE), (_METRE, 0 * _METRE)]
    start = follow_whirls([strength, strength], places, _SECOND / 20, 20)[-1]
    turn = 2 / pi * _SECOND / _SECOND
    one = (_METRE * (1 - cos(turn)) / 2, -_METRE * sin(turn) / 2)
    two = (_METRE * (1 + cos(turn)) / 2, _METRE * sin(turn) / 2)
    tiny = quantity("1 um")
    return all(abs(a - b) < tiny for a, b in zip(start, [*one, *two], strict=True))


@theorem
def opposite_whirls_travel_together_at_circulation_over_two_pi_distance():
    """Whirls of 2 and -2 m^2/s a metre apart move side by side at 1 / pi m/s, a metre apart."""
    strength = quantity("2 m^2/s")
    places = [(0 * _METRE, 0 * _METRE), (0 * _METRE, _METRE)]
    last = follow_whirls([strength, -strength], places, _SECOND / 20, 20)[-1]
    tiny = quantity("1 um")
    return (
        abs(last[0] + _METRE / pi) < tiny
        and abs(last[2] + _METRE / pi) < tiny
        and abs(last[3] - last[1] - _METRE) < tiny
    )


@theorem
def whirls_keep_their_circulation_weighted_centre_for_every_circulation_and_distance():
    """Each pushes the other with the same weighted speed and the opposite sign, so a sum cancels.

    For any two whirls, the circulation of one times the speed that the other gives it, plus the
    same for the other, is 0. So the sum of circulation x place does not change. That is proved for
    every case below. It is then followed for three whirls over a second.
    """
    g1, g2 = unknown("g1", "m^2/s"), unknown("g2", "m^2/s")
    dx, dy = unknown("dx", "m"), unknown("dy", "m")
    zero = quantity("0 m^3 s^-2")
    with given(dx * dx + dy * dy > 0 * dx * dx):
        on_one = _swirl(g2, -dx, -dy)
        on_two = _swirl(g1, dx, dy)
        every_case = show(g1 * on_one[0] + g2 * on_two[0] == zero) and show(
            g1 * on_one[1] + g2 * on_two[1] == zero
        )
    strengths = [quantity("3 m^2/s"), quantity("-1 m^2/s"), quantity("2 m^2/s")]
    places = [(0 * _METRE, 0 * _METRE), (_METRE, 0 * _METRE), (0 * _METRE, 2 * _METRE)]
    states = follow_whirls(strengths, places, _SECOND / 20, 20)

    def weighted(state):
        return [sum(g * state[2 * i + k] for i, g in enumerate(strengths)) for k in (0, 1)]

    tiny = quantity("1e-15 m^3 s^-1")
    return every_case and all(
        abs(a - b) < tiny for a, b in zip(weighted(states[0]), weighted(states[-1]), strict=True)
    )


@theorem
def a_loop_that_moves_with_the_fluid_keeps_its_circulation_and_a_fixed_one_does_not():
    """Kelvin's circulation theorem, for a loop of 64 fluid points around one of two whirls.

    The whirls are 3 and 1 m^2/s a metre apart, and the loop starts 0.3 m around the first. After
    2.5 s the pair has turned, the whirl has gone 0.36 m, and the loop went with it and was bent:
    its points are now 0.294 to 0.313 m from the whirl. Its circulation is still the 3 of the whirl
    inside, to 0.5%. The same loop held at its first place has the whirls outside it, and counts
    less than a hundredth of that. At the start the loop is 0.2% short, as a polygon of 64 sides,
    and the 0.4% short at the end is that too, and not the steps: with 128 points and half the
    step it is 0.10% short, with 256 points and a quarter of the step 0.03% (a run of 17 s, so not
    done here), and with 64 points and half the step it is 0.41% short, as before.
    """
    strengths = [_THREE, quantity("1 m^2/s")]
    places = [(0 * _METRE, 0 * _METRE), (_METRE, 0 * _METRE)]
    sides = 64
    loop = [
        (cos(2 * pi * k / sides) * _METRE * 3 / 10, sin(2 * pi * k / sides) * _METRE * 3 / 10)
        for k in range(sides)
    ]
    states = follow_whirls(strengths, places, _SECOND / 10, 25, loop)
    first, last = states[0], states[-1]
    held = [*last[:4], *first[4:]]
    reach = [
        sqrt((x - last[0]) ** 2 + (y - last[1]) ** 2)
        for x, y in zip(last[4::2], last[5::2], strict=True)
    ]
    return (
        abs(loop_circulation(first, strengths) - _THREE) < _THREE / 400
        and abs(loop_circulation(last, strengths) - _THREE) < _THREE / 200
        and abs(loop_circulation(held, strengths)) < _THREE / 100
        and sqrt((last[0] - first[0]) ** 2 + (last[1] - first[1]) ** 2) > _METRE * 3 / 10
        and max(reach) > exact("1.05") * min(reach)
    )


@theorem
def vortex_lines_close_for_every_flow_tried_and_not_for_a_wrong_vorticity():
    """The vorticity of a speed field has no divergence, for three odd fields at three places.

    The fields are (x y z, sin(x z) + x y^2, e^y z^2), the flow of Arnold, Beltrami and Childress
    (sin z + cos y, sin x + cos z, sin y + cos x), and (y z^2, x^2 z, x y^2). Nobody chose them
    to be nice. Three things are refused: a vorticity of (x, 0, 0), which has a source, so it is the
    vorticity of no flow; a curl with the sign of one term slipped, for the first field; and the
    same for the third. So the law can fail, and the true curl passes it for a reason.
    """
    d = _calculus.derivative

    def odd(x, y, z):
        return x * y * z, _calculus.sine(x * z) + x * y * y, _calculus.exponential(y) * z * z

    def beltrami(x, y, z):
        sine, cosine = _calculus.sine, _calculus.cosine
        return sine(z) + cosine(y), sine(x) + cosine(z), sine(y) + cosine(x)

    def cubic(x, y, z):
        return y * z * z, x * x * z, x * y * y

    def invented(x, y, z):
        return x, 0 * x, 0 * x

    def slipped(velocity):
        def vorticity(x, y, z):
            u, v, w = (x * 0 + part for part in velocity(x, y, z))
            return d(w, 1) + d(v, 2), d(u, 2) - d(w, 0), d(v, 0) - d(u, 1)

        return vorticity

    places = [
        (exact("3/10"), exact("1/2"), exact("-1/5")),
        (exact("-7/5"), exact("2"), exact("1/3")),
        (exact("0"), exact("0"), exact("0")),
    ]
    flows = (odd, beltrami, cubic)
    return (
        all(vortex_lines_do_not_end(curl(flow), place) for flow in flows for place in places)
        and not vortex_lines_do_not_end(invented, places[0])
        and not vortex_lines_do_not_end(slipped(odd), places[0])
        and not vortex_lines_do_not_end(slipped(cubic), places[1])
    )


@theorem
def a_stretched_tube_spins_faster_by_as_much_as_it_gets_longer_for_every_tube():
    """A tube of fluid keeps its volume and its strength, so its vorticity grows with its length.

    Given both, the vorticity after over the one before is the length after over the length before.
    This is shown for every tube. A concrete one is stretched to twice its length in water. Its
    range ends at 25 s for a radius of 10 cm, so 20 s is inside and 30 s is outside.
    """
    w1, w2 = unknown("w1", "s^-1", above=0), unknown("w2", "s^-1", above=0)
    a1, a2 = unknown("a1", "m^2", above=0), unknown("a2", "m^2", above=0)
    l1, l2 = unknown("l1", "m", above=0), unknown("l2", "m", above=0)
    with given(a1 * l1 == a2 * l2, w1 * a1 == w2 * a2):
        every = show(w2 * l1 == w1 * l2)
    spin, area = quantity("4 s^-1"), quantity("0.03 m^2")
    water = _fluids.water_viscosity / _fluids.water_density
    here, there = (spin, area), (2 * spin, area / 2)
    radius, soon, late = quantity("10 cm"), quantity("1 s"), quantity("1 h")
    return (
        every
        and helmholtz_tube(here, there, radius, soon, water)
        and not helmholtz_tube(here, (spin, area / 2), radius, soon, water)
        and not helmholtz_tube.applies(here, there, radius, late, water)
        and helmholtz_tube.applies(here, there, radius, quantity("20 s"), water)
        and not helmholtz_tube.applies(here, there, radius, quantity("30 s"), water)
    )


@theorem
def senseless_flows_and_bodies_are_refused_with_a_reason():
    """No speed, text, a wrong unit, True, a focus outside the circle, and a whirl on its place."""
    kilo, zero = quantity("1 kg"), quantity("0 m/s")
    five = quantity("5 m^2/s")
    messages = []
    for attempt in (
        lambda: pressure_force(_shapes[0], _AIR, zero, five, 0),
        lambda: pressure_force(_shapes[0], "air", _WIND, five, 0),
        lambda: pressure_force(_shapes[0], _AIR, kilo, five, 0),
        lambda: pressure_force(_shapes[0], _AIR, _WIND, five, True),
        lambda: panel_force(_shapes[0], _AIR, _WIND, five, 0, True),
        lambda: body(quantity("1 m"), quantity("2 m"), (quantity("0 m"), quantity("0 m"))),
        lambda: body(quantity("1 m"), quantity("0 m"), None),
        lambda: whirl_velocity((_METRE, _METRE), [(_THREE, (_METRE, _METRE))]),
        lambda: follow_whirls([_THREE], [(_METRE, _METRE)], _SECOND, 0),
        lambda: d_alembert(quantity("0 N/m"), _AIR, _WIND, _METRE, _sound, True),
    ):
        try:
            attempt()
        except ChemError as error:
            messages.append(str(error))
    words = (
        "speed must be above zero",
        "density must be a quantity",
        "speed must be a quantity",
        "`incidence` must be a number, not True",
        "`panels` must be a number, not True",
        "surround both foci",
        "centre must be two lengths",
        "endless",
        "count must be a whole number",
        "`viscosity` must be a number, not True",
    )
    return len(messages) == len(words) and all(w in m for w, m in zip(words, messages, strict=True))


@theorem
def a_vorticity_is_a_function_and_a_point_has_three_numbers():
    """A number for a vorticity, and a point with two coordinates, are refused."""
    spin = lambda x, y, z: (0 * x, 0 * y, 0 * z)  # noqa: E731
    return vortex_lines_do_not_end.applies(spin, (1, 2, 3)) and not any(
        (
            vortex_lines_do_not_end.applies(exact(1), (1, 2, 3)),
            vortex_lines_do_not_end.applies(spin, (1, 2)),
        )
    )


# ---------------------------------------------------------------------------------------------
# A whirl of a field that cannot be squeezed out: the global string
# ---------------------------------------------------------------------------------------------

# A complex field whose size is fixed at f far from a line, and whose phase turns once around
# it, makes a global string, the field's version of a line whirl in a fluid that has no friction.
# Its energy per length, the tension, is mu = 2 pi f^2 ln(R / delta), nearly all of it in the
# turning phase far from the core of width delta ~ 1/f: like the energy of a whirl in a fluid, it
# grows with the logarithm of the distance R out to which the whirl is felt. A loop of it shakes
# and sends out the field's massless waves (Goldstone bosons, axions) with a power P =
# Gamma f^2 that does not depend on its size, Gamma about 65, so it shrinks at the steady rate
# kappa = P / mu = Gamma / (2 pi ln(R / delta)): about 0.15 of light speed. Units: hbar = c = 1,
# lengths in 1/f.
_BATTYE = (
    "Battye and Shellard, Axion string constraints, Phys. Rev. Lett. 73, 2954 (1994), "
    "doi:10.1103/PhysRevLett.73.2954, arXiv:astro-ph/9403018, the tension in section 2 and "
    "eqs. 2 and 3; Battye and Shellard, Global string radiation, Nucl. Phys. B 423, 260 (1994), "
    "doi:10.1016/0550-3213(94)90573-8, arXiv:astro-ph/9311017, eq. 2.4"
)


def _wide(ratio):
    """Refuse a ratio R / delta that is not a plain number above 1: a string felt no further out
    than its own core."""
    _plain("ratio", ratio)
    if not ratio > 1:
        raise ChemError(f"the ratio R / delta must be above 1: it is {ratio}")


def global_string_tension(scale, ratio):
    """mu = 2 pi f^2 ln(R / delta): the energy per length of a global string whose field has
    size f, felt out to R, with a core of width delta."""
    _plain("scale", scale)
    _wide(ratio)
    return 2 * pi * scale**2 * log(ratio)


def shrinking_rate(ratio, radiation=65):
    """kappa = Gamma / (2 pi ln(R / delta)): how fast a loop's length falls, as a share of light
    speed, when it radiates P = Gamma f^2 out of its tension."""
    _plain("radiation", radiation)
    if not radiation > 0:
        raise ChemError(f"the radiation factor must be above zero: it is {radiation}")
    _wide(ratio)
    return radiation / (2 * pi * log(ratio))


def loop_length(start, elapsed, ratio, radiation=65):
    """l = l_i - kappa (t - t_i): the length of a loop a time after it was cut, until it is gone."""
    _plain("start", start)
    _plain("elapsed", elapsed)
    if not start > 0:
        raise ChemError(f"the loop must start with a length above zero: it is {start}")
    if elapsed < 0:
        raise ChemError(f"the time since the loop was cut must not be below zero: it is {elapsed}")
    return start - shrinking_rate(ratio, radiation) * elapsed


def _a_loop_that_has_not_yet_gone(length, start, elapsed, ratio, radiation):
    """Plain numbers: a length cut above zero, a time since that is not below zero and leaves the
    loop a length above zero, R / delta above 1 and a radiation factor above zero."""
    values = (length, start, elapsed, ratio, radiation)
    try:
        for name, x in zip(
            ("length", "start", "elapsed", "ratio", "radiation"), values, strict=True
        ):
            _plain(name, x)
    except ChemError:
        return False
    if not (start > 0 and elapsed >= 0 and ratio > 1 and radiation > 0):
        return False
    return loop_length(start, elapsed, ratio, radiation) > 0


@law(when=_a_loop_that_has_not_yet_gone, source=_BATTYE)
def global_string_loop_decays(length, start, elapsed, ratio, radiation):
    """A loop of global string shrinks steadily, l = l_i - kappa (t - t_i), with
    kappa = Gamma / (2 pi ln(R / delta)).

    Approximate: the loop moves as a light string whose tension is fixed by the logarithm of its
    size over its core, which changes slowly; Gamma depends on the shape of the loop, and 65 is
    an average over shapes (Battye and Shellard). Strings in the early universe also feel the
    drag of hot matter, left out here.
    """
    return agrees(length, loop_length(start, elapsed, ratio, radiation))


@theorem
def a_loop_radiates_what_its_tension_loses():
    """The energy mu l of the loop, plus P = kappa mu for each unit of time since it was cut, is
    mu l_i at every time: the waves carry off what the string loses. With ln(R / delta) = 70, as
    for a loop of today's size, kappa is 0.148, the 0.15 of the source, and a loop is gone after
    6.8 of its first lengths."""
    ratio = exp(70)
    mu, kappa = global_string_tension(1, ratio), shrinking_rate(ratio)
    start = exact(100)
    kept = all(
        agrees(mu * loop_length(start, t, ratio) + kappa * mu * t, mu * start)
        for t in (exact(0), exact(100), exact(600))
    )
    return (
        kept
        and exact("0.147") < kappa < exact("0.148")
        and exact("6.7") < 1 / kappa < exact("6.8")
        and global_string_loop_decays(loop_length(start, 600, ratio), start, 600, ratio, 65)
        and not global_string_loop_decays.applies(exact(1), start, 700, ratio, 65)
    )


@theorem
def most_of_a_global_strings_energy_is_far_from_its_core():
    """The phase that turns around the string holds 2 pi f^2 ln(R / delta): for R / delta of
    e^70, 440 times the f^2 of the core, and twice as much for a string felt twice as far in
    logarithm."""
    near, far = global_string_tension(1, exp(35)), global_string_tension(1, exp(70))
    return exact(439) < far < exact(440) and agrees(far, 2 * near)
