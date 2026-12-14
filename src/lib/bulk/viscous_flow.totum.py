"""Flow with friction: the equations of Navier and Stokes, checked at points in the fluid.

They are Newton's second law for a small piece of fluid. Nobody has a general solution, and
nobody knows whether a smooth flow always stays smooth in three dimensions. A few flows are
known exactly, and each of them is put into the equations here.
"""

from totum import *

_calculus = use("calculus")
_fluids = use("fluids")
_mechanics = use("mechanics")


def _d(x, *by):
    """A derivative as a number, by time (0) or by x, y, or z (1, 2, or 3)."""
    return _calculus.derivative(x, *by).value


class Flow:
    """What the equations say about a flow at one place and time.

    `flow` gives the pressure divided by the density, and the three parts of the velocity, as
    functions of t, x, y, and z. `friction` is the viscosity divided by the density.
    """

    def __init__(self, flow, friction, event):
        """Take the slopes that the equations need."""
        event = [exact(x) if isinstance(x, int | str) else x for x in event]
        pressure, *speeds = flow(*_calculus.variables(*event, order=2))
        zero = 0 * pressure
        speeds = [zero + v for v in speeds]
        # How much more fluid leaves a place than enters it.
        self.spreading = sum(_d(speeds[i - 1], i) for i in (1, 2, 3))
        # What is left of force = mass x acceleration, for each direction.
        self.left_over = tuple(
            _d(v, 0)
            + sum(speeds[j - 1].value * _d(v, j) for j in (1, 2, 3))
            + _d(zero + pressure, i)
            - friction * sum(_d(v, j, j) for j in (1, 2, 3))
            for i, v in zip((1, 2, 3), speeds, strict=True)
        )
        self.spin = _d(speeds[1], 1) - _d(speeds[0], 2)


@law
def nothing_piles_up(flow):
    """As much fluid leaves every place as enters it, if it cannot be squeezed."""
    return agrees(flow.spreading, 0)


@law
def navier_stokes(flow):
    """A piece of fluid speeds up as pressure and friction push it.

    Approximate: the fluid is not squeezed, and it is thick enough to count as continuous.
    """
    return all(agrees(x, 0) for x in flow.left_over)


def _obeys(flow, friction, event):
    found = Flow(flow, friction, event)
    return nothing_piles_up(found) and navier_stokes(found)


def through_a_pipe(radius, drop, viscosity):
    """The speed at a distance from the middle of a round pipe. `drop` is pressure per length."""

    def speed(away):
        return drop * (radius**2 - away**2) / (4 * viscosity)

    return speed


def pipe_flow(radius, drop, viscosity):
    """The volume per time through a round pipe (Hagen and Poiseuille)."""
    return pi * drop * radius**4 / (8 * viscosity)


def slow_drag(viscosity, radius, speed):
    """The drag on a small ball that creeps through a fluid (Stokes)."""
    return 6 * pi * viscosity * radius * speed


def slip(path_over_radius):
    """How many times faster a tiny drop falls, as air slips past it (Cunningham and Millikan).

    The drag of Stokes takes air to be smooth. But air is made of molecules, and a drop feels that
    when they fly a good part of its radius between hits. Divide the drag by this number.
    Approximate, and only for paths below a third of the radius. The factor 0.874 is measured, from
    how drops of different sizes compare (Millikan, Phys. Rev. 2, 109, 1913).
    """
    if not 0 <= path_over_radius * 3 < 1:
        raise ChemError("the molecules must fly less than a third of the radius between hits")
    return 1 + exact("0.874") * path_over_radius


def _creeping(force, density, viscosity, radius, speed):
    """The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1."""
    return _fluids.reynolds(density, speed, 2 * radius, viscosity) < exact("0.1")


@law(when=_creeping)
def stokes_drag(force, density, viscosity, radius, speed):
    """Approximate: to 2%, as the ball must creep."""
    return abs(force / slow_drag(viscosity, radius, speed) - 1) < exact("0.02")


_event = (exact("1/2"), exact("1/3"), exact("1/4"), 1)


@theorem
def between_two_plates_the_speed_grows_evenly():
    """One plate stands still and the other slides. No pressure is needed."""
    return _obeys(lambda t, x, y, z: (0 * t, 3 * y, 0, 0), exact(2), _event)


@theorem
def in_a_pipe_the_speed_is_a_parabola():
    """The pressure drops evenly along z. A flatter flow would not obey the equations."""
    friction, drop = exact(2), exact(8)

    def right(t, x, y, z):
        return -drop * z, 0, 0, drop * (1 - x**2 - y**2) / (4 * friction)

    def flatter(t, x, y, z):
        return -drop * z, 0, 0, drop * (1 - (x**2 + y**2) ** 2) / (4 * friction)

    found = Flow(flatter, friction, _event)
    return _obeys(right, friction, _event) and not navier_stokes(found)


@theorem
def twice_as_wide_a_pipe_carries_sixteen_times_as_much():
    """The volume is the sum of the speed over the whole opening."""
    radius, drop, viscosity = quantity("1 cm"), quantity("1 Pa/m"), quantity("1 mPa s")
    speed = through_a_pipe(radius, drop, viscosity)
    added = _calculus.integral(lambda r: 2 * pi * r * speed(r), 0 * radius, radius, 2, 6)
    return agrees(added, pipe_flow(radius, drop, viscosity)) and agrees(
        pipe_flow(2 * radius, drop, viscosity) / pipe_flow(radius, drop, viscosity), 16
    )


@theorem
def a_pattern_of_whirls_dies_away_by_friction():
    """Taylor and Green, 1937. Here the fluid also carries its own speed along, and the pressure
    balances that. Without friction the whirls would turn for ever.
    """
    friction = exact("1/10")

    def whirls(fading):
        def flow(t, x, y, z):
            left = _calculus.exponential(-fading * t)
            u = _calculus.cosine(x) * _calculus.sine(y) * left
            v = -_calculus.sine(x) * _calculus.cosine(y) * left
            p = -(_calculus.cosine(2 * x) + _calculus.cosine(2 * y)) * left**2 / 4
            return p, u, v, 0

        return flow

    return (
        _obeys(whirls(2 * friction), friction, _event)
        and not navier_stokes(Flow(whirls(friction), friction, _event))
        and _obeys(whirls(exact(0)), exact(0), _event)
    )


@theorem
def a_shaken_plate_moves_only_the_fluid_near_it():
    """The motion fades as e^(-k y), and k = sqrt(pace / 2 friction). So honey follows further."""
    friction, k = exact(2), exact("3/2")
    pace = 2 * friction * k**2

    def flow(t, x, y, z):
        return 0 * t, _calculus.exponential(-k * y) * _calculus.cosine(pace * t - k * y), 0, 0

    return _obeys(flow, friction, _event)


@theorem
def a_whirlpool_can_turn_without_any_spin():
    """Where the speed falls as 1 / r, a floating leaf goes round but does not turn itself.

    Faster water then has lower pressure, as Bernoulli says.
    """

    def flow(t, x, y, z):
        square = x**2 + y**2
        return -1 / (2 * square), -y / square, x / square, 0

    found = Flow(flow, exact(2), _event)
    return nothing_piles_up(found) and navier_stokes(found) and agrees(found.spin, 0)


@theorem
def fog_hangs_in_the_air():
    """A drop 10 um wide falls 3 mm a second. Weight and drag are then equal."""
    air, water = quantity("1.2 kg/m^3"), quantity("998 kg/m^3")
    viscosity, radius = quantity("1.81e-5 Pa s"), quantity("5 um")
    weight = 4 * pi * radius**3 / 3 * (water - air) * use("constants").standard_gravity
    speed = weight / (6 * pi * viscosity * radius)
    left = weight - slow_drag(viscosity, radius, speed)
    return (
        quantity("2.9 mm/s") < speed < quantity("3.1 mm/s")
        and stokes_drag(weight, air, viscosity, radius, speed)
        and _mechanics.newton_second(left, quantity("5.2e-13 kg"), quantity("0 m s^-2"))
    )


@theorem
def a_falling_stone_is_too_fast_for_this_drag():
    ball = (quantity("1 N"), quantity("1.2 kg/m^3"), quantity("1.81e-5 Pa s"), quantity("1 cm"))
    return not stokes_drag.applies(*ball, quantity("10 m/s"))


@theorem
def a_finer_fog_slips_through_the_air():
    """Molecules of air fly about 66 nm. A drop 1 um wide falls an eighth faster for it."""
    path = quantity("66 nm")
    small, large = slip(path / quantity("0.5 um")), slip(path / quantity("0.1 mm"))
    return abs(small - exact("1.115")) < exact("0.001") and large < exact("1.001")
