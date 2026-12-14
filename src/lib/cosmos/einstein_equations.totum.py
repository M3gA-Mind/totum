"""Gravity as curved spacetime, checked by working out the curvature itself (Einstein, 1915).

A spacetime is a table of 4 by 4 numbers at each event, the metric, which says how far apart
two neighbours are. Its slopes give the paths of falling things, and the slopes of those give
the curvature. Here the curvature is computed exactly, with fractions and no rounding, at chosen
events. A solution found by someone else can then be tested against the equation itself.

Lengths, times, and masses are all plain numbers, in units where G = c = 1. The second
coordinate angle is replaced by its cosine, which turns every metric here into fractions.
"""

_calculus = use("calculus")

# The four directions: time and three of space.
_ALL = range(4)


def flat(t, x, y, z):
    """Spacetime without gravity."""
    return [[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


def kerr(mass_, turn, stretch=0):
    """Outside a mass that turns: `turn` is its angular momentum divided by its mass (Kerr, 1963).

    Without turning it is the metric of Schwarzschild. `stretch` is a cosmological constant, and
    may be used only when nothing turns.
    """
    if turn and stretch:
        raise ChemError("give either a turn or a cosmological constant, not both")

    def metric(t, r, u, angle):
        """The metric at an event: time, distance, cosine u, and angle."""
        around = r**2 + turn**2 * u**2

        # `around` and `edge` are the Sigma and Delta of Kerr's metric.
        edge = r**2 - 2 * mass_ * r + turn**2 - stretch * r**4 / exact(3)
        side = 1 - u**2

        # How the turning drags time along the angle round.
        drag = -2 * mass_ * turn * r * side / around
        return [
            [-1 + 2 * mass_ * r / around + stretch * r**2 / exact(3), 0, 0, drag],
            [0, around / edge, 0, 0],
            [0, 0, around / side, 0],
            [drag, 0, 0, side * (r**2 + turn**2 - turn * drag)],
        ]

    return metric


def charged(mass_, charge_):
    """Outside a mass with electric charge (Reissner and Nordstrom)."""

    def metric(t, r, u, angle):
        """The metric at an event: time, distance, cosine u, and angle."""
        f = 1 - 2 * mass_ / r + charge_**2 / r**2
        return [
            [-f, 0, 0, 0],
            [0, 1 / f, 0, 0],
            [0, 0, r**2 / (1 - u**2), 0],
            [0, 0, 0, r**2 * (1 - u**2)],
        ]

    return metric


def expanding(size):
    """Flat space that grows. `size` is a function of time, counted in steps of `size` itself."""

    def metric(t, x, y, z):
        """The metric at an event: every entry grows with the size squared."""
        s = size(t) ** 2
        return [[-s, 0, 0, 0], [0, s, 0, 0], [0, 0, s, 0], [0, 0, 0, s]]

    return metric


def wave(shape):
    """A gravitational wave of any shape and any strength that moves along z (Brinkmann)."""

    def metric(t, x, y, z):
        """The metric at an event: the wave stretches x and squeezes y."""
        h = shape(t - z) * (x**2 - y**2)
        return [[-1 + h, 0, 0, -h], [0, 1, 0, 0], [0, 0, 1, 0], [-h, 0, 0, 1 + h]]

    return metric


def _inverse(table):
    """The inverse of a table of fractions, by elimination."""
    size = len(table)

    # Put the unit table beside the table, and clear one column at a time.
    rows = [[*row, *(exact(int(i == j)) for j in range(size))] for i, row in enumerate(table)]
    for i in range(size):
        # A row with a factor in this column goes up, and is scaled to 1.
        pivot = next(k for k in range(i, size) if rows[k][i] != 0)
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k in range(size):
            if k != i:
                factor = rows[k][i]
                rows[k] = [a - factor * b for a, b in zip(rows[k], rows[i], strict=True)]
    return [row[size:] for row in rows]


def _slope(x, *by):
    """A slope of one entry of the metric. Plain numbers in it are the same everywhere."""
    if hasattr(x, "order"):
        return _calculus.derivative(x, *by).value
    return exact(0) if by else exact(1) * x


class Curvature:
    """Everything about the curvature of a metric at one event."""

    def __init__(self, metric, event):
        """Work out the slopes of the metric, and from them the curvature."""
        event = [exact(x) if isinstance(x, (int, str)) else x for x in event]

        # The metric as numbers that carry their own first and second slopes.
        table = metric(*_calculus.variables(*event, order=2))

        # Its value, and its slopes along each direction, once and twice.
        at = [[_slope(x) for x in row] for row in table]
        first = [[[_slope(x, e) for x in row] for row in table] for e in _ALL]
        second = [[[[_slope(x, e, f) for x in row] for row in table] for f in _ALL] for e in _ALL]
        self.metric, self.inverse = at, _inverse(at)

        # How falling things turn, with every index down (Christoffel).
        self.turning = [
            [[(first[b][m][c] + first[c][m][b] - first[m][b][c]) / 2 for c in _ALL] for b in _ALL]
            for m in _ALL
        ]

        # The same with one index up, which says how a path turns.
        raised = [
            [
                [sum(self.inverse[n][m] * self.turning[m][b][c] for m in _ALL) for c in _ALL]
                for b in _ALL
            ]
            for n in _ALL
        ]
        self.paths = raised

        def riemann(a, b, c, d):
            """One entry of the Riemann curvature, with every index down."""
            bent = second[b][c][a][d] + second[a][d][b][c]
            bent = bent - second[a][c][b][d] - second[b][d][a][c]
            turned = sum(
                raised[n][b][c] * self.turning[n][a][d] - raised[n][b][d] * self.turning[n][a][c]
                for n in _ALL
            )
            return bent / 2 + turned

        self.riemann = [
            [[[riemann(a, b, c, d) for d in _ALL] for c in _ALL] for b in _ALL] for a in _ALL
        ]

        # The Ricci curvature, its average over directions, and its trace.
        self.ricci = [
            [
                sum(self.inverse[a][c] * self.riemann[a][b][c][d] for a in _ALL for c in _ALL)
                for d in _ALL
            ]
            for b in _ALL
        ]
        self.scalar = sum(self.inverse[a][b] * self.ricci[a][b] for a in _ALL for b in _ALL)

        # What matter sets (Einstein).
        self.einstein = [
            [self.ricci[a][b] - self.scalar * at[a][b] / 2 for b in _ALL] for a in _ALL
        ]

    @property
    def strength(self):
        """The sum of all squared curvatures, which no choice of coordinates can hide."""
        g = self.inverse

        # Only the entries of the inverse metric that are not zero.
        links = [(a, b, g[a][b]) for a in _ALL for b in _ALL if g[a][b] != 0]
        return sum(
            self.riemann[a][b][c][d] * self.riemann[e][f][h][k] * p * q * r * s
            for a, e, p in links
            for b, f, q in links
            for c, h, r in links
            for d, k, s in links
        )


def _nothing(table):
    """Whether every entry of a table is zero."""
    return all(x == 0 for row in table for x in row)


@law
def empty_space(curvature):
    """Without matter the averaged curvature vanishes: R_ab = 0. Tides remain."""
    return _nothing(curvature.ricci)


@law
def matter_tells_space_how_to_curve(curvature, density, pressure, motion):
    """G_ab = 8 pi T_ab, for a fluid with this density and pressure.

    `motion` is the velocity of the fluid with its index down. To stay with fractions, the
    density and the pressure are given already multiplied by 8 pi.
    """
    return all(
        curvature.einstein[a][b]
        == (density + pressure) * motion[a] * motion[b] + pressure * curvature.metric[a][b]
        for a in _ALL
        for b in _ALL
    )


# An event outside the masses: t = 0, r = 7, u = 3/5, and an angle of 1.
_event = (0, 7, exact("3/5"), 1)


@theorem
def flat_space_has_no_curvature():
    """In any coordinates: around a center without a mass, only the coordinates are curved."""
    # Flat space, and the space around no mass in round coordinates.
    plain, round_ = Curvature(flat, (0, 1, 2, 3)), Curvature(kerr(0, 0), _event)
    return all(
        x == 0 for c in (plain, round_) for a in c.riemann for b in a for d in b for x in d
    ) and not _nothing(round_.turning[2])


@theorem
def schwarzschild_solved_the_equation():
    """He found it within weeks, in 1915. The tides do not vanish: they are 48 M^2 / r^6."""
    found = Curvature(kerr(2, 0), _event)
    return empty_space(found) and found.strength == 48 * exact(2) ** 2 / exact(7) ** 6


@theorem
def a_slightly_wrong_metric_is_caught():
    """If time slowed by 2M/r and lengths did not stretch, space would not be empty."""

    def wrong(t, r, u, angle):
        """Schwarzschild's metric, with lengths along r left unstretched."""
        table = kerr(2, 0)(t, r, u, angle)
        table[1][1] = 1
        return table

    return not empty_space(Curvature(wrong, _event))


@theorem
def a_turning_mass_also_solves_it():
    """It took until 1963 to find this metric, and here it takes a moment to check."""
    found = Curvature(kerr(2, exact("3/2")), _event)
    return empty_space(found) and found.metric[0][3] != 0 and found.strength > 0


@theorem
def nothing_special_happens_at_the_edge():
    """The curvature at the horizon is finite. It grows without limit only at the center."""
    # Just outside and just inside the edge at 2 M, and close to the middle.
    strengths = [
        Curvature(kerr(1, 0), (0, r, exact("3/5"), 1)).strength for r in ("2001/1000", "1999/1000")
    ]
    deep = Curvature(kerr(1, 0), (0, exact("1/100"), exact("3/5"), 1)).strength
    return all(exact("0.74") < x < exact("0.76") for x in strengths) and deep > 10**13


@theorem
def electric_fields_bend_space_as_well():
    """There the averaged curvature is not zero, but its trace is, as light has no mass."""
    found = Curvature(charged(2, 1), _event)
    return not empty_space(found) and found.scalar == 0 and found.ricci[2][2] != 0


@theorem
def dark_energy_is_curvature_without_matter():
    """With a cosmological constant L, R_ab = L g_ab around a mass (Kottler)."""
    amount = exact("1/1000")
    found = Curvature(kerr(2, 0, amount), _event)
    return (
        all(found.ricci[a][b] == amount * found.metric[a][b] for a in _ALL for b in _ALL)
        and found.scalar == 4 * amount
    )


@theorem
def a_universe_of_dust_grows_as_the_square():
    """Matter without pressure needs s = t^2, with s as the step of the clock."""
    t = exact(3)
    size = t**2
    found = Curvature(expanding(lambda x: x**2), (t, 1, 2, 3))

    # The density, times 8 pi, that this growth asks for. The dust is at rest,
    # so its motion points along time.
    density = 3 * (2 / t) ** 2 / size**2
    return matter_tells_space_how_to_curve(found, density, 0, (-size, 0, 0, 0))


@theorem
def a_universe_of_light_grows_in_step():
    """Light pushes with a third of its energy, and then s = t."""
    t = exact(3)
    found = Curvature(expanding(lambda x: x), (t, 1, 2, 3))

    # The density, times 8 pi. Light presses with a third of it; dust would not.
    density = 3 / t**4
    return matter_tells_space_how_to_curve(found, density, density / 3, (-t, 0, 0, 0)) and (
        not matter_tells_space_how_to_curve(found, density, 0, (-t, 0, 0, 0))
    )


@theorem
def waves_of_any_shape_pass_through_empty_space():
    """Einstein doubted it in 1936. This is exact, and not only for weak waves."""
    # Two shapes for the wave, and the curvature of each.
    shapes = (lambda u: u**3 - 2 * u, lambda u: 1 / (1 + u**2))
    waves = [Curvature(wave(s), (2, 1, 3, exact("1/2"))) for s in shapes]
    return all(empty_space(w) and w.riemann[0][1][0][1] != 0 for w in waves)


@theorem
def a_wave_has_no_strength_of_its_own():
    """Its squared curvature is zero, yet it stretches one way and squeezes the other."""
    w = Curvature(wave(lambda u: u**2 + 1), (2, 1, 3, 0))
    return w.strength == 0 and w.riemann[1][0][1][0] == -w.riemann[2][0][2][0] != 0


@theorem
def far_away_the_equation_is_newtons():
    """A thing at rest far from a mass falls with M / r^2, up to one part in r / (2 M)."""
    # A million times M away, at rest.
    r = exact(10**6)
    fall = -Curvature(kerr(1, 0), (0, r, exact("3/5"), 1)).paths[1][0][0]
    return abs(fall / (-1 / r**2) - 1) < exact("3e-6")
