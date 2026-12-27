"""Motion from one rule: things take a path whose action does not change if the path is bent.

The action is the sum over time of the Lagrangian, which for slow things is the energy of
motion minus the stored energy. The rule gives Newton's laws, and much more: each symmetry of
the Lagrangian gives something that is conserved (Noether, 1918). The same kind of question,
which curve makes a sum least, gives the brachistochrone: the fastest slide is a cycloid.
"""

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

    # One equation per direction i: the sum over j of d2L/dv_i dv_j times a_j is
    # dL/dx_i, less how dL/dv_i changes as the places move.
    rows = []
    for i in range(n):
        push = _slopes(lagrangian, at, i)
        drift = sum(_slopes(lagrangian, at, n + i, j) * speeds[j] for j in range(n))
        row = [_slopes(lagrangian, at, n + i, n + j) for j in range(n)]
        rows.append([*row, push - drift])

    # Solve them by elimination: make each row 1 on the diagonal, and clear its
    # column elsewhere.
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
    # Momentum times speed, added up, less the Lagrangian.
    total = sum(p * v for p, v in zip(momenta(lagrangian, places, speeds), speeds, strict=True))
    return total - lagrangian(*places, *speeds)


def change_in_time(quantity_, lagrangian, places, speeds):
    """How fast any function of places and speeds changes along the true motion."""
    at, n = (*places, *speeds), len(places)

    # Places change at the speeds, and speeds at the accelerations. Add each
    # slope times its rate.
    rates = (*speeds, *accelerations(lagrangian, places, speeds))
    return sum(_slopes(quantity_, at, i) * rates[i] for i in range(2 * n))


@law(always=("A quantity is conserved along a motion exactly when its time derivative is zero."))
def conserved(quantity_, lagrangian, places, speeds):
    """This function of places and speeds stays the same while things move."""
    return agrees(change_in_time(quantity_, lagrangian, places, speeds), 0)


def action(lagrangian, path, start, end):
    """The sum of the Lagrangian over time along any path of one thing in one direction.

    `path` gives the place at a time, and `path.speed` how fast that changes.
    """

    def at(time):
        """The Lagrangian at one moment along the path."""
        return lagrangian(path(time), path.speed(time))

    # In 4 pieces, each summed from a series of 8 terms.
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


# A mass of 2 and a gravity of 49/5, or 9.8, as plain numbers, so that
# everything stays exact.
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
    # At the place 3 and the speed 4. The spring pulls back by 5 times 3, over
    # the mass of 2.
    (fall,), (back,) = accelerations(falling, (3,), (4,)), accelerations(spring, (3,), (4,))

    # The same in units: 15 N pulls 2 kg back at 7.5 m/s^2.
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
    # A throw that lasts 2, then the same throw bent by 1/10, by -1/10, and by
    # 1/2.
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
        """The energy of a planet: its energy of motion, less 1 / r."""
        return (u**2 + v**2) / 2 - 1 / _calculus.root(x**2 + y**2)

    def wrong(x, y, u, v):
        """The same, with the sign of the stored part turned."""
        return (u**2 + v**2) / 2 + 1 / _calculus.root(x**2 + y**2)

    # For the spring, the energy is 2 times 4^2 / 2 plus 5 times 3^2 / 2, which
    # is 77/2.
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

    # Turning, x v - y u, stays the same. Momentum along x, u, does not.
    return conserved(lambda x, y, u, v: x * v - y * u, planet, *at) and not conserved(
        lambda x, y, u, v: u + 0 * x, planet, *at
    )


@theorem
def an_ellipse_stays_where_it_is():
    """With exactly 1 / r, one more thing is conserved: the arrow to the closest point."""
    at = ((exact(3), exact(4)), (exact("1/5"), exact("1/3")))

    def arrow(x, y, u, v):
        """The part along x of an arrow that points from the centre to the
        closest point.
        """
        return v * (x * v - y * u) - x / _calculus.root(x**2 + y**2)

    def crowded(x, y, u, v):
        """The planet with an extra stored energy as 1 / r^2, so the pull is no
        longer 1 / r^2.
        """
        return planet(x, y, u, v) + exact("1/10") / (x**2 + y**2)

    return conserved(arrow, planet, *at) and not conserved(arrow, crowded, *at)


@theorem
def because_all_places_are_alike_momentum_is_conserved():
    """Two things that pull on each other, and on nothing else."""

    def pair(x, y, u, v):
        """Masses 2 and 3 on a line, held by a stored energy that depends only
        on their distance.
        """
        return u**2 + 3 * v**2 / 2 - (x - y) ** 4

    at = ((exact(1), exact(3)), (exact(2), exact(-1)))

    # The total momentum, 2 u + 3 v, stays the same. The momentum of the first
    # alone does not.
    return conserved(lambda x, y, u, v: 2 * u + 3 * v + 0 * x, pair, *at) and not conserved(
        lambda x, y, u, v: 2 * u + 0 * x, pair, *at
    )


@theorem
def einsteins_energy_follows_from_his_lagrangian():
    """L = -m sqrt(1 - v^2), with c = 1. At v = 3/5 the energy is 5/4 m and the momentum 3/4 m."""

    def free(x, v):
        """A free body, with c = 1. Its place does not matter, though `0 * x`
        names it.
        """
        return -_mass * _root(1 - v**2) + 0 * x

    at = ((exact(0),), (exact("3/5"),))
    (push,) = momenta(free, *at)
    whole = energy(free, *at)

    # The same energy from `relativity`, in kilograms and metres, as a share of
    # m c^2.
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
    # The action of the throw, bent by 0, 1/10, 2/10, 3/10, and 4/10.
    values = [
        action(falling, Throw(_pull, exact(2), b * exact("1/10")), exact(0), exact(2))
        for b in range(5)
    ]

    # If the action grows as the square of the bend, its steps grow as 1, 3, 5,
    # 7.
    steps = [values[k + 1] - values[k] for k in range(4)]
    return all(agrees(steps[k], steps[0] * (2 * k + 1)) for k in range(4))


# The brachistochrone (Johann Bernoulli, 1696): the curve down which a bead, let go from rest and
# sliding without rubbing, gets from one point to a lower one first. Its time is the sum of
# length over speed, (1 / sqrt(2 g)) times the integral of sqrt((1 + y'^2) / y) dx, with y the
# depth below the start. That is least on a cycloid: the path of a point on a circle of
# diameter k rolling under the line through the start (Coleman 2010, sections 5 to 8).
def cycloid(diameter, turn):
    """How far across and how far down the cycloid of diameter k is after the circle has turned
    by theta: k/2 (theta - sin theta) and k/2 (1 - cos theta) (Coleman 2010, section 6)."""
    return diameter / 2 * (turn - sin(turn)), diameter / 2 * (1 - cos(turn))


def _on_the_first_arch(time, diameter, turn, gravity):
    """The circle and the gravity are larger than zero, and the end is on the first arch of the
    cycloid, after the start and before the circle has turned once: 0 < theta < 2 pi."""
    return diameter > 0 and gravity > 0 and 0 < turn < 2 * pi


@law(
    when=_on_the_first_arch,
    source=(
        "Coleman, A detailed analysis of the brachistochrone problem, arXiv:1001.2181 (2010), "
        "sections 6 to 8"
    ),
)
def brachistochrone(time, diameter, turn, gravity):
    """A bead let go from rest slides down the cycloid of diameter k, to the point where the
    circle has turned by theta, in theta sqrt(k / 2 g), and no other curve to that point is
    faster.

    The time is Coleman's minimum, sqrt(k) theta / sqrt(2 g). Along the cycloid the path grows
    as k sin(theta / 2) per turn and the speed, sqrt(2 g y), as sqrt(2 g k) sin(theta / 2), so
    the time grows evenly with the turn. Each lower point has one cycloid through it, with
    theta between 0 and 2 pi; past 2 pi the bead would have to stop and start again. The bead
    does not rub, does not roll, and keeps to the curve.
    """
    return agrees(time, turn * sqrt(diameter / (2 * gravity)))


def _straight_slide(across, down, gravity):
    """The time to slide from rest down a straight ramp: its length L, at the steady speed-up
    g down / L, takes sqrt(2 L / (g down / L))."""
    length = sqrt(across**2 + down**2)
    return sqrt(2 * length / (gravity * down / length))


@theorem
def a_cycloid_beats_a_straight_ramp_to_its_lowest_point():
    """On a circle of diameter 2, with g = 9.8, the lowest point is pi across and 2 down. The
    cycloid takes pi / sqrt(9.8), about 1.004; the straight ramp, though shorter, takes
    sqrt((pi^2 + 4) / 9.8), about 1.189, and the law refuses it."""
    diameter = exact(2)
    across, down = cycloid(diameter, pi)
    fastest = pi * sqrt(diameter / (2 * _pull))
    ramp = _straight_slide(across, down, _pull)
    return (
        agrees(across, pi)
        and agrees(down, diameter)
        and brachistochrone(fastest, diameter, pi, _pull)
        and agrees(ramp, sqrt((pi**2 + 4) / _pull))
        and ramp > fastest
        and not brachistochrone(ramp, diameter, pi, _pull)
    )


@theorem
def the_cycloid_keeps_bernoullis_first_integral():
    """Along the fastest curve, depth times (1 + slope^2) stays at k (Coleman 2010, section 5).
    On the cycloid the slope is sin theta / (1 - cos theta); at theta = pi/2, 2 pi/3 and 3 pi/2
    the product is k each time, and the depth alone is not."""
    diameter = exact(3)

    def kept(turn):
        """Depth times one plus the square of the slope, at one point of the cycloid."""
        _, down = cycloid(diameter, turn)
        slope = sin(turn) / (1 - cos(turn))
        return down * (1 + slope**2)

    turns = (pi / 2, 2 * pi / 3, 3 * pi / 2)
    depths = [cycloid(diameter, turn)[1] for turn in turns]
    return all(agrees(kept(turn), diameter) for turn in turns) and not agrees(depths[0], depths[1])


@theorem
def the_brachistochrone_holds_only_on_the_first_arch():
    """Inside the first arch the law applies, at pi and at 31/5, just short of 2 pi. At the start,
    at 63/10, just past the cusp after one turn, and on a circle of no size it does not."""
    law = brachistochrone
    time, diameter = exact(1), exact(2)
    return (
        law.applies(time, diameter, pi, _pull)
        and law.applies(time, diameter, exact("31/5"), _pull)
        and not law.applies(time, diameter, exact(0), _pull)
        and not law.applies(time, diameter, exact("63/10"), _pull)
        and not law.applies(time, exact(0), pi, _pull)
    )
