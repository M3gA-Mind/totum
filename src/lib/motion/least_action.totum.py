"""Motion from one rule: things take a path whose action does not change if the path is bent.

The action is the sum over time of the Lagrangian, which for slow things is the energy of
motion minus the stored energy. The rule gives Newton's laws, and much more: each symmetry of
the Lagrangian gives something that is conserved (Noether, 1918).
"""

from totum import *

_calculus = use("calculus")
_mechanics = use("mechanics")
_relativity = use("relativity")


def _slopes(function, numbers, first, second=None):
    """Derivatives of a function of several numbers, as plain numbers."""
    series = function(*_calculus.variables(*numbers, order=2))
    by = (first,) if second is None else (first, second)
    return _calculus.derivative(series, *by).value


def _root(x):
    """The square root of a number or of a series."""
    return _calculus.root(x) if hasattr(x, "order") else sqrt(x)


def accelerations(lagrangian, places, speeds):
    """How things must speed up, from the rule of Euler and Lagrange.

    `lagrangian` is a function of all places and then all speeds. The rule says that the change
    in time of dL/dv is dL/dx. That is a set of equations for the accelerations, solved here.
    """
    n, at = len(places), (*places, *speeds)
    rows = []
    for i in range(n):
        push = _slopes(lagrangian, at, i)
        drift = sum(_slopes(lagrangian, at, n + i, j) * speeds[j] for j in range(n))
        row = [_slopes(lagrangian, at, n + i, n + j) for j in range(n)]
        rows.append([*row, push - drift])
    for i in range(n):
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in range(n):
            if k != i:
                rows[k] = [a - rows[k][i] * b for a, b in zip(rows[k], rows[i], strict=True)]
    return tuple(row[-1] for row in rows)


def momenta(lagrangian, places, speeds):
    """dL/dv for each direction."""
    n = len(places)
    return tuple(_slopes(lagrangian, (*places, *speeds), n + i) for i in range(n))


def energy(lagrangian, places, speeds):
    """What stays the same because the rules do not change with time."""
    total = sum(p * v for p, v in zip(momenta(lagrangian, places, speeds), speeds, strict=True))
    return total - lagrangian(*places, *speeds)


def change_in_time(quantity_, lagrangian, places, speeds):
    """How fast any function of places and speeds changes along the true motion."""
    at, n = (*places, *speeds), len(places)
    rates = (*speeds, *accelerations(lagrangian, places, speeds))
    return sum(_slopes(quantity_, at, i) * rates[i] for i in range(2 * n))


@law
def conserved(quantity_, lagrangian, places, speeds):
    """This function of places and speeds stays the same while things move."""
    return agrees(change_in_time(quantity_, lagrangian, places, speeds), 0)


def action(lagrangian, path, start, end):
    """The sum of the Lagrangian over time along any path of one thing in one direction.

    `path` gives the place at a time, and `path.speed` how fast that changes.
    """

    def at(time):
        return lagrangian(path(time), path.speed(time))

    return _calculus.integral(at, start, end, 4, 8)


class Throw:
    """A path through the same two ends, bent by a chosen amount: x = v t - g t^2 / 2 + bend."""

    def __init__(self, pull, length, bend):
        """`length` is the time in the air."""
        self.pull, self.length, self.bend = pull, length, bend

    def __call__(self, t):
        """The height at a time."""
        arc = t * (self.length - t)
        return arc * self.pull / 2 + self.bend * arc * t

    def speed(self, t):
        """How fast the height changes."""
        return (self.length - 2 * t) * self.pull / 2 + self.bend * (2 * self.length * t - 3 * t**2)


_mass, _pull = exact(2), exact("49/5")


def falling(x, v):
    """A stone near the ground."""
    return _mass * v**2 / 2 - _mass * _pull * x


def spring(x, v):
    """A mass of 2 on a spring of stiffness 5."""
    return _mass * v**2 / 2 - 5 * x**2 / 2


def planet(x, y, u, v):
    """Around a mass at the center, with G M = 1."""
    return (u**2 + v**2) / 2 + 1 / _root(x**2 + y**2)


@theorem
def newton_follows():
    """A stone falls at g whatever it weighs, and a spring pulls back by k x / m."""
    (fall,), (back,) = accelerations(falling, (3,), (4,)), accelerations(spring, (3,), (4,))
    stone = quantity("2 kg")
    pace = quantity("1 m s^-2")
    return (
        fall == -_pull
        and back == exact("-15/2")
        and _mechanics.newton_second(quantity("-15 N"), stone, back * pace)
    )


@theorem
def a_thrown_stone_takes_the_path_of_least_action():
    """Any bend of the path, either way, raises the action."""
    true, *bent = (
        action(falling, Throw(_pull, exact(2), exact(b)), exact(0), exact(2))
        for b in ("0", "1/10", "-1/10", "1/2")
    )
    return all(x > true for x in bent)


@theorem
def gravity_pulls_by_the_inverse_square():
    """At the point (3, 4), five away: the pull is 1/25 towards the center."""
    ax, ay = accelerations(planet, (exact(3), exact(4)), (exact(1), exact(0)))
    return agrees(ax, exact("-3/125")) and agrees(ay, exact("-4/125"))


@theorem
def because_rules_do_not_change_energy_is_conserved():
    """For a spring and for a planet. A wrong energy, with the sign of one part changed, is not."""
    at = ((exact(3), exact(4)), (exact("1/5"), exact("1/3")))

    def right(x, y, u, v):
        return (u**2 + v**2) / 2 - 1 / _calculus.root(x**2 + y**2)

    def wrong(x, y, u, v):
        return (u**2 + v**2) / 2 + 1 / _calculus.root(x**2 + y**2)

    return (
        conserved(lambda x, v: _mass * v**2 / 2 + 5 * x**2 / 2, spring, (3,), (4,))
        and energy(spring, (3,), (4,)) == exact("77/2")
        and conserved(right, planet, *at)
        and not conserved(wrong, planet, *at)
    )


@theorem
def because_all_directions_are_alike_turning_is_conserved():
    """Angular momentum, for a planet. Along one direction its momentum does change."""
    at = ((exact(3), exact(4)), (exact("1/5"), exact("1/3")))
    return conserved(lambda x, y, u, v: x * v - y * u, planet, *at) and not conserved(
        lambda x, y, u, v: u + 0 * x, planet, *at
    )


@theorem
def an_ellipse_stays_where_it_is():
    """With exactly 1 / r, one more thing is conserved: the arrow to the closest point."""
    at = ((exact(3), exact(4)), (exact("1/5"), exact("1/3")))

    def arrow(x, y, u, v):
        return v * (x * v - y * u) - x / _calculus.root(x**2 + y**2)

    def crowded(x, y, u, v):
        return planet(x, y, u, v) + exact("1/10") / (x**2 + y**2)

    return conserved(arrow, planet, *at) and not conserved(arrow, crowded, *at)


@theorem
def because_all_places_are_alike_momentum_is_conserved():
    """Two things that pull on each other, and on nothing else."""

    def pair(x, y, u, v):
        return u**2 + 3 * v**2 / 2 - (x - y) ** 4

    at = ((exact(1), exact(3)), (exact(2), exact(-1)))
    return conserved(lambda x, y, u, v: 2 * u + 3 * v + 0 * x, pair, *at) and not conserved(
        lambda x, y, u, v: 2 * u + 0 * x, pair, *at
    )


@theorem
def einsteins_energy_follows_from_his_lagrangian():
    """L = -m sqrt(1 - v^2), with c = 1. At v = 3/5 the energy is 5/4 m and the momentum 3/4 m."""

    def free(x, v):
        return -_mass * _root(1 - v**2) + 0 * x

    at = ((exact(0),), (exact("3/5"),))
    (push,) = momenta(free, *at)
    whole = energy(free, *at)
    mass_, light = quantity("2 kg"), use("constants").speed_of_light
    direct = _relativity.energy(mass_, exact("3/5") * light) / (mass_ * light**2)
    return (
        agrees(whole, _mass * direct)
        and agrees(direct, exact("5/4"))
        and agrees(push, _mass * exact("3/4"))
        and agrees(whole**2 - push**2, _mass**2)
    )


@theorem
def quantum_paths_explain_the_rule():
    """Each path adds an amplitude that turns with its action. Near the true path they agree.

    Small bends change the action by their square, so paths close by stay in step. Far from it,
    equal steps change the action more and more, and the amplitudes cancel.
    """
    values = [
        action(falling, Throw(_pull, exact(2), b * exact("1/10")), exact(0), exact(2))
        for b in range(5)
    ]
    steps = [values[k + 1] - values[k] for k in range(4)]
    return all(agrees(steps[k], steps[0] * (2 * k + 1)) for k in range(4))
