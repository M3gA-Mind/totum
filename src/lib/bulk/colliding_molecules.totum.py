"""Molecules as hard balls in a box, followed from one collision to the next.

Nothing here knows about pressure, temperature, or the gas laws. Balls fly straight until two
of them touch or one meets a wall. They bounce without losing energy. What a gas does comes out
of many such bounces, and `gases` holds its formulas against that. The initial speeds come from
the repeatable integer draws in `simulation`.

The time of each bounce is worked out, and not cut into steps. But a tiny doubt grows manyfold at
every collision, as it does in a real gas, until no bounds can say where anything is. So each ball
is nudged as it bounces, by less than 1e-30 of the box and of a usual speed, to a place and a
velocity that are known again. The bounds on a pressure therefore cover the arithmetic, and not
the nudges. The path of one ball means nothing by itself. Averages over many balls and bounces
are taken not to depend on the nudges, which is an assumption.
"""

from itertools import product as _product

_mechanics = use("mechanics")
_simulation = use("simulation")

# One, give or take 1e-45. Exact fractions grow at every step, and a tiny error stops that.
_ROUND = Quantity.bounded(exact(1), pi.dimension, exact("1e-45"))


def _nudged(numbers):
    """The same numbers without the doubt that has built up in them, as explained above."""
    tiny = exact("1e-45")
    if any(x.error > exact("1e-30") for x in numbers):
        raise ChemError("these molecules bounce too wildly to be followed")
    return [Quantity(x.value, x.dimension, abs(x.value) * tiny, x.measured) for x in numbers]


def _dot(a, b):
    """The dot product of two lists of three numbers."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def _velocity_component(draw):
    """Pick a whole number evenly from -1 billion up to, but excluding, 1 billion."""
    # Take 31 bits as before. Redraw the unused values so every component has
    # the same chance and existing seeds pick the same gas.
    while True:
        picked = draw.below(2**31)
        if picked < 2 * 10**9:
            return picked - 10**9


class Gas:
    """Equal balls in a cube. `place` and `velocity` hold three numbers for each of them.

    Both are plain numbers: places count in sides of the cube, and speeds in the usual speed. So
    what is known only roughly, such as a measured mass, stays out of the collisions, and the
    doubt about it goes straight into the pressure.

    The walls stop the centre of a ball, so the whole cube is open to a ball on its own.
    """

    def __init__(self, count_, side, size, mass_, mean_square, seed=1):
        """Set out balls on a grid, flying in random directions at random speeds.

        `size` is the width of a ball. The speeds are scaled to have this mean square.
        """
        self.side, self.mass, self.mean_square = side, mass_, mean_square
        self.size = size / side

        # The fewest rows that make a cubic grid with a place for every ball.
        rows = next(n for n in range(1, count_ + 1) if n**3 >= count_)
        if not self.size * rows < 1:
            raise ChemError("these molecules do not fit in the box")

        # The seed fixes the random draw, so the same gas comes out every time.
        draw = _simulation.Dice(seed)
        spots = list(_product(range(rows), repeat=3))[:count_]
        self.place = [[exact(2 * n + 1) / (2 * rows) * _ROUND for n in spot] for spot in spots]

        # Random whole numbers for each velocity, then scaled so that the
        # mean square speed is 1.
        picked = [[_velocity_component(draw) for _ in range(3)] for _ in spots]
        total = sum(_dot(v, v) for v in picked)
        scale = sqrt(exact(count_) / total)
        self.velocity = [[scale * n for n in v] for v in picked]

        # `given` adds up the momentum handed to the walls, in units of mass
        # and of the usual speed.
        self.time = self.given = exact(0) * _ROUND
        self.meetings = 0
        self._due = {}
        for one in range(count_):
            self._plan(one, range(one))

    def _plan(self, one, others):
        """Work out when this ball meets its next wall, and when it meets each of the others."""
        place, velocity = self.place[one], self.velocity[one]

        # In each direction, the time to reach the wall that the ball flies
        # toward.
        walls = []
        for way, (x, v) in enumerate(zip(place, velocity, strict=True)):
            if v > 0:
                walls.append(((1 - x) / v, way))
            elif v < 0:
                walls.append((-x / v, way))
        first = walls[0]
        for wall in walls[1:]:
            first = wall if wall[0] < first[0] else first

        # A pair of the same ball twice stands for a wall, and `first[1]`
        # says which direction it faces.
        self._due[one, one] = self.time + first[0], first[1]
        for other in others:
            pair = (max(one, other), min(one, other))
            wait = self._wait(*pair)
            if wait is None:
                self._due.pop(pair, None)
            else:
                self._due[pair] = self.time + wait, None

    def _wait(self, one, other):
        """How long until two balls touch, or `None` if they will miss."""
        apart = [a - b for a, b in zip(self.place[one], self.place[other], strict=True)]
        speed = [a - b for a, b in zip(self.velocity[one], self.velocity[other], strict=True)]
        closing = _dot(apart, speed)
        if closing >= 0:
            return None

        # They touch when their distance is one width. That is a quadratic
        # in the time.
        fast, gap = _dot(speed, speed), _dot(apart, apart) - self.size**2
        inside = closing**2 - fast * gap

        # The earlier root, in a form that does not subtract two nearly
        # equal numbers.
        return gap / (sqrt(inside) - closing) if inside > 0 else None

    def bounce(self):
        """Go on to the next bounce, and let it happen."""
        # The earliest of all the planned bounces happens first.
        (one, other), (when, way) = (None, None), (None, None)
        for pair, (time, wall) in self._due.items():
            if when is None or time < when:
                (one, other), (when, way) = pair, (time, wall)
        self.time, before = _nudged([when])[0], self.time
        wait = self.time - before

        # Until then, every ball flies straight.
        for place, velocity in zip(self.place, self.velocity, strict=True):
            for k in range(3):
                place[k] += velocity[k] * wait

        # A ball that meets a wall turns back, and gives the wall twice its
        # momentum that way.
        if way is not None:
            self.given += 2 * abs(self.velocity[one][way])
            self.velocity[one][way] = -self.velocity[one][way]
            self._nudge(one)
            self._plan(one, [k for k in range(len(self.place)) if k != one])
            return

        # Equal balls swap the part of their velocity that points from one to the other.
        self.meetings += 1
        line = [a - b for a, b in zip(self.place[one], self.place[other], strict=True)]
        speed = [a - b for a, b in zip(self.velocity[one], self.velocity[other], strict=True)]
        share = _dot(line, speed) / self.size**2
        for k in range(3):
            self.velocity[one][k] -= share * line[k]
            self.velocity[other][k] += share * line[k]
        self._nudge(one)
        self._nudge(other)
        self._plan(one, [k for k in range(len(self.place)) if k not in (one, other)])
        self._plan(other, [k for k in range(len(self.place)) if k not in (one, other)])
        self._due.pop((max(one, other), min(one, other)), None)

    def _nudge(self, one):
        """Clear the doubt built up in the place and velocity of this ball."""
        self.place[one] = _nudged(self.place[one])
        self.velocity[one] = _nudged(self.velocity[one])

    def run(self, bounces):
        """Let this many bounces happen, and return the gas."""
        for _ in range(bounces):
            self.bounce()
        return self

    @property
    def energy(self):
        """The energy of motion of all the molecules."""
        speeds = (sqrt(_dot(v, v) * self.mean_square) for v in self.velocity)
        return sum(_mechanics.kinetic_energy(self.mass, speed) for speed in speeds)

    @property
    def pressure(self):
        """What the walls were given so far, per unit of time and of area."""
        # Momentum per time is force, spread over six walls of area side^2. The
        # time counts in sides crossed at the usual speed, which gives one more
        # side and one more mean square.
        return self.given / self.time / 6 * self.mass * self.mean_square / self.side**3


# A test box, not a real gas: a 1 m cube of balls 10 cm wide, each of 1 kg, with
# a mean square speed of 3 m^2/s^2.
_box = quantity("1 m"), quantity("10 cm"), quantity("1 kg"), quantity("3 m^2 s^-2")


@theorem
def collisions_keep_the_energy():
    """Every ball changes its speed many times, but not the total."""
    gas = Gas(12, *_box)
    before = gas.energy
    after = gas.run(200).energy
    return gas.meetings > 20 and abs(after / before - 1) < exact("1e-28")


@theorem
def nobody_leaves_the_box():
    """After 100 bounces, every ball is in the cube, within the nudges."""
    gas = Gas(12, *_box).run(100)
    edge = exact("1e-29")
    return all(-edge < x < 1 + edge for place in gas.place for x in place)


@theorem
def too_many_do_not_fit():
    """A thousand balls 10 cm wide do not fit in a 1 m cube: `Gas` says so."""
    try:
        Gas(1000, *_box)
    except ChemError:
        return True
    return False
