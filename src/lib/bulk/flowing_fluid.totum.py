"""Fluid that flows, followed cell by cell: Navier and Stokes with nothing known in advance.

The equations of `viscous_flow` can be checked anywhere, but few flows that obey them can be written
down. Here a flat sheet of fluid is cut into square cells. At every moment the fluid carries its
own speed along, friction evens the speed out, something may push it, and pressure keeps it from
piling up. Put it into a `world`, and it flows.

Speeds sit on the edges of the cells and pressure in their middles (Harlow and Welch, Phys. Fluids
8, 2182, 1965), so what leaves one cell enters the next one. The solver uses fractions. It rounds
scaled grids and pressure modes with `middle` to keep the fractions short over many ticks.

This is an estimate. Its error comes from the size of the cells, and half the size leaves about a
quarter of it. The flow is the same at every depth, so real turbulence, which needs depth, does not
form. Whirls smaller than a few cells are lost.
"""

from functools import cache as _cache
from math import lcm as _lcm

from totum.numbers.exactness import integer_sumprod as _sumprod
from totum.numbers.units import middle as _middle

_fluids = use("fluids")
_viscous = use("viscous_flow")

# Zero and a half as plain numbers, and the units in which the cells keep their
# numbers.
_NONE, _HALF = 0, exact("1/2")
_METRE, _SPEED = quantity("1 m"), quantity("1 m/s")
_GAIN, _SPREAD = quantity("1 m s^-2"), quantity("1 m^2/s")


def _plain(x, unit):
    """A quantity as the midpoint of its bound in the given unit."""
    return _middle(x / unit).value


class Grid:
    """Two numbers for each cell: along x on its left edge, and along y on its lower edge.

    Both are counted in `unit`, so a grid of speeds cannot be added to one of accelerations.
    """

    def __init__(self, along, up, unit):
        """Take each part as a list of columns."""
        self.along, self.up, self.unit = along, up, unit

    def __add__(self, other):
        """Add two grids of the same kind."""
        if not isinstance(other, Grid) or other.unit != self.unit:
            raise ChemError("only a grid of the same size and kind can be added to a grid")

        def added(one, two):
            """Two lists of columns, added number by number."""
            return [
                [a + b for a, b in zip(p, q, strict=True)] for p, q in zip(one, two, strict=True)
            ]

        return Grid(added(self.along, other.along), added(self.up, other.up), self.unit)

    def __mul__(self, by):
        """Multiply by a number or a quantity, such as a time."""
        # The unit of the product is the grid's unit times that of `by`; the
        # numbers are scaled.
        by = by if isinstance(by, Quantity) else Quantity(exact(by))
        unit = Quantity(exact(1), by.dimension)
        size = _plain(by, unit)
        along, up = (
            [[_middle(a * size) for a in row] for row in part] for part in (self.along, self.up)
        )
        return Grid(along, up, self.unit * unit)

    @property
    def fastest(self):
        """The most that any cell can have, along x and y together."""
        return (_largest(self.along) + _largest(self.up)) * self.unit


def fluid(
    cells, size, density, viscosity, *, walls=(False, False), slide=None, push=None, swirl=None
):
    """A sheet of fluid, as columns and rows of square cells that are `size` wide.

    `walls` says whether walls close it along x and along y. Without them, what leaves on one side
    comes back in on the other. Fluid sticks to a wall, and the upper one can `slide` along x.
    `push` is a force per volume along x and y, such as a pressure that drops along a pipe.

    The fluid starts at rest, or along the lines on which `swirl(x, y)` stays the same. That is a
    speed times a length, and its slope is the speed, so no fluid piles up whatever the swirl is.
    """
    columns, rows = cells
    if columns < 1 or rows < 1:
        raise ChemError("a fluid needs at least one cell along x and along y")
    if not (size > 0 * size and density > 0 * density and viscosity > 0 * viscosity):
        raise ChemError("the size of a cell, the density, and the viscosity must be above zero")
    if slide is not None and not walls[1]:
        raise ChemError("only a wall can slide; close the fluid along y with walls=(..., True)")
    none = 0 * density * _GAIN

    # The swirl at every corner of a cell. Without one, it is zero everywhere
    # and nothing moves.
    edges = [[0 * size * _SPEED] * (rows + 1) for _ in range(columns + 1)]
    if swirl is not None:
        edges = [[swirl(i * size, j * size) for j in range(rows + 1)] for i in range(columns + 1)]

    # Each speed is the difference of the swirl at the two ends of its edge,
    # over its length. What enters a cell then always equals what leaves it.
    along = [
        [_plain((edges[i][j + 1] - edges[i][j]) / size, _SPEED) for j in range(rows)]
        for i in range(columns + 1)
    ]
    up = [
        [_plain((edges[i][j] - edges[i + 1][j]) / size, _SPEED) for j in range(rows + 1)]
        for i in range(columns)
    ]

    # Cosines and sines are off by a little, so one side may miss the other by that much.
    tiny = exact("1e-20") * (1 + _largest(along, up))
    for start, end, wall in (
        (along[0], along[-1], walls[0]),
        ([row[0] for row in up], [row[-1] for row in up], walls[1]),
    ):
        if any(abs(a - b) > tiny for a, b in zip(start, end, strict=True)):
            raise ChemError("the swirl must be the same on opposite sides of the fluid")
        if wall and any(abs(a) > tiny for a in start):
            raise ChemError(
                "the swirl must not change along a wall, or fluid would pass through it"
            )

    # No fluid passes through a wall, so the speed across it is zero.
    if walls[0]:
        along[0] = [_NONE] * rows
    if walls[1]:
        up = [[_NONE, *row[1:]] for row in up]
    return thing(
        "fluid",
        flow=Grid(along[:-1], [row[:-1] for row in up], _SPEED),
        size=size,
        density=density,
        viscosity=viscosity,
        walls=tuple(walls),
        slide=0 * _SPEED if slide is None else slide,
        push=(none, none) if push is None else tuple(push),
    )


@_cache
def _waves(count, wall, /):
    """The patterns of pressure along a row of cells, and how strongly each one bends.

    Walls allow cosines that are level at both ends. Otherwise they are the waves that fit around.
    The sum over all cells of one pattern times another is 0, and of one times itself is 1.
    """
    patterns, bends = [], []

    # Pattern k turns k times around the row, or k halves with walls at its
    # ends.
    for k in range(count):
        turns = exact(k) / (2 * count) if wall else exact(k) / count
        if wall:
            row = [cos(2 * pi * turns * (j + 1 / 2)) for j in range(count)]
        elif 2 * k <= count:
            row = [cos(2 * pi * turns * j) for j in range(count)]
        else:
            row = [sin(2 * pi * turns * j) for j in range(count)]

        # Scale each pattern so that its squares add up to 1.
        length = sqrt(sum(x**2 for x in row))
        patterns.append([_plain(x / length, 1) for x in row])
        bends.append(_plain(2 * cos(2 * pi * turns) - 2, 1))
    return patterns, bends


def _integers(vector):
    """Write a vector of fractions as whole numbers with a common denominator."""
    denominator = _lcm(*(x.denominator for x in vector))
    return [x.numerator * (denominator // x.denominator) for x in vector], denominator


def _times(a, b):
    """The product of two tables of numbers, the second given by its columns."""
    rows, columns = list(map(_integers, a)), list(map(_integers, b))
    return [[_sumprod(row, column) / (d * e) for column, e in columns] for row, d in rows]


def _pressure(pile, walls):
    """The pressure whose push undoes what piles up in each cell.

    It is split into waves along x and y, and each wave is settled on its own. No other method is
    as quick for a sheet this small, and it leaves only the error of rounding.
    """
    # Write what piles up as a sum of waves, divide each by how strongly it
    # bends, and add the waves back up into a pressure in each cell. The constant
    # mode can be zero, since only pressure differences matter.
    (xs, bend_x), (ys, bend_y) = _waves(len(pile), walls[0]), _waves(len(pile[0]), walls[1])
    waves = _times(_times(xs, list(zip(*pile, strict=True))), ys)
    for i, a in enumerate(bend_x):
        for j, b in enumerate(bend_y):
            waves[i][j] = _middle(waves[i][j] / (a + b)) if i or j else _NONE
    across = list(zip(*ys, strict=True))
    return _times(list(zip(*xs, strict=True)), list(zip(*_times(waves, across), strict=True)))


def _piles(along, up):
    """How much more leaves each cell than enters it, times the size of a cell."""
    columns, rows = len(along), len(along[0])
    return [
        [
            along[(i + 1) % columns][j] - along[i][j] + up[i][(j + 1) % rows] - up[i][j]
            for j in range(rows)
        ]
        for i in range(columns)
    ]


def _changes(here):
    """How fast the speeds in a fluid change."""
    u, v, size = here.flow.along, here.flow.up, _plain(here.size, _METRE)
    slide = _plain(here.slide, _SPEED)

    # Friction spreads speed as the viscosity over the density does, across a
    # cell squared.
    rub = _plain(here.viscosity / here.density, _SPREAD) / size**2
    push_x, push_y = (_plain(push / here.density, _GAIN) for push in here.push)

    # The fluid carries its speed along. Speeds between two edges are averaged,
    # hence the 4.
    carry = 1 / (4 * size)
    columns, rows = len(u), len(u[0])
    closed_x, closed_y = here.walls

    # Give all speeds one denominator, and the four coefficients another.
    # This lets the stencil use whole numbers until it has added up each gain.
    scale = _lcm(
        slide.denominator, *(x.denominator for part in (u, v) for row in part for x in row)
    )

    def scaled(x):
        """Count steps of the common denominator."""
        return x.numerator * (scale // x.denominator)

    slide = scaled(slide)
    u, v = ([[scaled(x) for x in row] for row in part] for part in (u, v))
    (push_x, push_y, carry, rub), denominator = _integers(
        (push_x, push_y, carry / scale**2, rub / scale)
    )
    du, dv = [], []
    for i in range(columns):
        left, right = i - 1, (i + 1) % columns
        u0, u1, u2, v0, v1, v2 = u[left], u[i], u[right], v[left], v[i], v[right]
        gain_u, gain_v = [], []
        for j in range(rows):
            above = (j + 1) % rows

            # Behind a wall, a speed is mirrored, so that the fluid sticks to the wall itself.
            x, y = u1[j], v1[j]
            low = -x if closed_y and j == 0 else u1[j - 1]
            high = 2 * slide - x if closed_y and above == 0 else u1[above]
            near = -y if closed_x and i == 0 else v0[j]
            far = -y if closed_x and right == 0 else v2[j]

            # Each gain is the push, less what the flow carries out of the cell,
            # plus what friction brings in from its four neighbours. An edge on
            # a wall does not move.
            if closed_x and i == 0:
                gain_u.append(_NONE)
            else:
                ahead, behind = x + u2[j], x + u0[j]
                carried = (
                    ahead * ahead
                    - behind * behind
                    + (x + high) * (v1[above] + v0[above])
                    - (x + low) * (y + v0[j])
                )
                spread = u2[j] + u0[j] + high + low - 4 * x
                gain_u.append((push_x - carry * carried + rub * spread) / denominator)
            if closed_y and j == 0:
                gain_v.append(_NONE)
            else:
                ahead, behind = y + v1[above], y + v1[j - 1]
                carried = (
                    ahead * ahead
                    - behind * behind
                    + (y + far) * (u2[j] + u2[j - 1])
                    - (y + near) * (x + u1[j - 1])
                )
                spread = v1[above] + v1[j - 1] + far + near - 4 * y
                gain_v.append((push_y - carry * carried + rub * spread) / denominator)
        du.append(gain_u)
        dv.append(gain_v)
    largest = _largest(du, dv)  # Rounding is a share of these, even if pressure cancels them.

    # Pressure pushes from high to low, by just enough that no cell gains or
    # loses fluid.
    pressure = _pressure(_piles(du, dv), here.walls)
    for i in range(columns):
        p, before = pressure[i], pressure[i - 1]
        if not (closed_x and i == 0):
            du[i] = [a - (b - c) for a, b, c in zip(du[i], p, before, strict=True)]
        dv[i] = [a if closed_y and j == 0 else a - (p[j] - p[j - 1]) for j, a in enumerate(dv[i])]

    # Do not trust the pressure: add up again what enters and leaves each cell.
    if _largest(_piles(du, dv)) > largest * exact("1e-18"):
        raise ChemError("the pressure does not keep the fluid from piling up")
    return Grid(du, dv, _GAIN)


def _largest(*parts):
    """The largest size of any number in some tables."""
    return max(abs(a) for part in parts for row in part for a in row)


def longest_tick(here):
    """The longest tick that can follow this fluid, or `None` if any can.

    In a tick, fluid must not cross a whole cell, and friction must not even out more than there is.
    The method stands 2.7 times the second limit that a single look per tick would (Runge and
    Kutta).
    """
    # A sliding lid may be faster than any fluid, and counts as well.
    fastest = here.flow.fastest
    if abs(here.slide) > fastest:
        fastest = abs(here.slide)

    # Friction evens out a cell in about its size squared over 8 times the
    # viscosity per density.
    by_friction = exact("2.7") * here.density * here.size**2 / (8 * here.viscosity)
    if fastest == 0 * fastest:
        return by_friction
    by_speed = here.size / fastest
    return by_speed if by_speed < by_friction else by_friction


@rule
def flows(world_):
    """Fluid carries its own speed along, is evened out by friction, and never piles up.

    These are the equations of Navier and Stokes for a flat flow. Approximate: no whirl is smaller
    than a few cells, and the fluid is not squeezed, so it is far slower than sound. Friction turns
    motion into heat, so this cannot be followed back.
    """
    # Every fluid in the world changes its flow; anything else is left alone.
    rates = {}
    for name, one in world_.things.items():
        if one.name == "fluid":
            longest = longest_tick(one)
            if world_.tick > longest:
                raise ChemError(
                    f"a tick of {world_.tick} is too long for '{name}'; "
                    f"it needs one of at most {longest}, or larger cells"
                )
            rates[name] = {"flow": _changes(one)}
    return rates


def speed_at(here, place):
    """The speed of the fluid at a place, along x and y, evened out between the nearest edges."""
    # The place counted in cells, which must lie inside any walls.
    count = len(here.flow.along), len(here.flow.along[0])
    spot = [_plain(x, here.size) for x in place]
    for x, n, closed in zip(spot, count, here.walls, strict=True):
        if closed and not 0 <= x <= n:
            raise ChemError(f"there is no fluid at {', '.join(map(str, place))}")

    def read(part, way, i, j):
        """A speed on the grid, or beyond its sides."""
        # Beyond a wall, the speed is mirrored, so that it matches the wall's
        # own on the wall. Without walls, the sheet wraps around.
        at, sign, extra = [i, j], 1, 0
        for k in (0, 1):
            if here.walls[k] and not 0 <= at[k] < count[k]:
                if k == way:
                    return _NONE  # On the wall itself.
                if k == 1 and at[k] > 0:
                    extra = 2 * _plain(here.slide, _SPEED)
                at[k], sign = 0 if at[k] < 0 else count[k] - 1, -1
            at[k] %= count[k]
        return extra + sign * part[at[0]][at[1]]

    # For each direction, find the four nearest edges, and weigh each by how
    # near it is.
    found = []
    for way, part in enumerate((here.flow.along, here.flow.up)):
        shifted = [x if k == way else x - _HALF for k, x in enumerate(spot)]
        (i, a), (j, b) = ((x // 1, x) for x in shifted)
        a, b = a - i, b - j
        mixed = (1 - a) * ((1 - b) * read(part, way, i, j) + b * read(part, way, i, j + 1)) + a * (
            (1 - b) * read(part, way, i + 1, j) + b * read(part, way, i + 1, j + 1)
        )
        found.append(mixed * _SPEED)
    return tuple(found)


def mean_speed(here):
    """The speed along x, on average over the whole fluid."""
    numbers = [a for row in here.flow.along for a in row]
    return (sum(numbers) / len(numbers)) * _SPEED


def _push_between_plates(gap, drop, density, viscosity):
    """Push still fluid between two plates, cell by cell, until its speed stops growing.

    Sixteen cells from plate to plate make it 0.8% too fast, and twice as many a quarter of that.
    """
    # One column of sixteen cells between walls at the top and bottom; along x
    # it wraps around.
    size = gap / 16
    here = fluid((1, 16), size, density, viscosity, walls=(False, True), push=(drop, 0 * drop))

    # Friction needs about this long to cross the gap, and a tick that is fine enough for it.
    across = _middle(density * gap**2 / viscosity)
    now = world(across / 800).add("water", here).let(flows)

    # Step on until the mean speed grows by less than one part in ten thousand.
    before = 0 * _SPEED
    while True:
        now = now.after(across / 10)
        speed = mean_speed(now.water)
        if speed - before < speed / 10_000:
            return speed
        before = speed


def _smooth(gap, drop, density, viscosity):
    """The flow stays smooth: a Reynolds number below 1000, from the mean speed and the gap."""
    speed = drop * gap**2 / (12 * viscosity)
    return _fluids.reynolds(density, speed, gap, viscosity) < 1000


# The density and viscosity of water at 20 degrees Celsius, from `fluids`, and
# of honey.
_water = (_fluids.water_density, _fluids.water_viscosity)
_honey = (quantity("1400 kg/m^3"), quantity("10 Pa s"))


@reduction(
    of=_push_between_plates,
    when=_smooth,
    # Each case: the gap, how fast pressure drops along the plates, and the
    # fluid.
    tried=[
        (quantity("1 mm"), quantity("100 Pa/m"), *_water),
        (quantity("0.1 mm"), quantity("5 kPa/m"), *_water),
        (quantity("2 cm"), quantity("10 kPa/m"), *_honey),
    ],
    within=exact("0.01"),
)
def flow_between_plates(gap, drop, density, viscosity):
    """The mean speed between two still plates, when pressure drops evenly along them.

    Twice the gap lets the fluid flow four times as fast. Its density makes no difference in the
    end, and only sets how long it takes to get there.
    """
    return drop * gap**2 / (12 * viscosity)


@theorem
def a_fast_flow_between_plates_is_refused():
    """Two centimetres of water would be turbulent, and the formula would be far too high."""
    return not flow_between_plates.applies(quantity("2 cm"), quantity("100 Pa/m"), *_water)


# A made-up fluid, as light as air but very thick: its viscosity over density is
# 0.1 m^2/s.
_thick = (quantity("1 kg/m^3"), quantity("0.1 Pa s"))


def _whirls(count):
    """Whirls that fill a square, turning left and right in turns, in a world that ticks slowly."""
    side = 2 * pi * _METRE

    def swirl(x, y):
        """Whirls of Taylor and Green: one each way in every pi metres."""
        return -cos(x / _METRE) * cos(y / _METRE) * _SPEED * _METRE

    return (
        world(quantity("100 ms"))
        .add("sea", fluid((count, count), side / count, *_thick, swirl=swirl))
        .let(flows)
    )


def _too_fast(count, time):
    """How much more speed is left in the whirls than in those of Taylor and Green."""
    # Exactly, the speed fades as exp(-2 nu t), with nu the viscosity over
    # density, 0.1 m^2/s.
    start = _whirls(count)
    left = start.after(time).sea.flow.fastest / start.sea.flow.fastest
    return left / exp(-2 * exact("0.1") * time / quantity("1 s")) - 1


@theorem
def whirls_die_away_as_taylor_and_green_said():
    """Their flow obeys the equations of `viscous_flow`. The cells know nothing of it, come within
    0.6%, and with half the size four times closer.
    """
    calculus, friction = use("calculus"), exact("0.1")

    def known(t, x, y, z):
        """The pressure and speeds of the whirls of Taylor and Green, as they
        fade with time.
        """
        left = calculus.exponential(-2 * friction * t)
        u, v = calculus.cosine(x) * calculus.sine(y), -calculus.sine(x) * calculus.cosine(y)
        p = -(calculus.cosine(2 * x) + calculus.cosine(2 * y)) * left**2 / 4
        return p, u * left, v * left, 0

    # The flow is checked at one time and place; the cells are run with 8 and 16
    # each way.
    event = (quantity("2 s") / quantity("1 s"), exact("1/3"), exact("1/4"), 1)
    coarse, fine = (_too_fast(count, quantity("2 s")) for count in (8, 16))
    return (
        _viscous.navier_stokes(_viscous.Flow(known, friction, event))
        and 0 < fine < exact("0.006")
        and exact("3.5") < coarse / fine < exact("4.5")
    )


@_cache
def _box(count):
    """A box of fluid under a sliding lid, after the lid has moved by 10 times its own length."""
    thick = (quantity("100 kg/m^3"), quantity("1 Pa s"))  # A Reynolds number of 100.
    box = fluid((count, count), _METRE / count, *thick, walls=(True, True), slide=_SPEED)
    return world(quantity("50 ms")).add("box", box).let(flows).after(quantity("10 s"))


# The speed along the line up through the middle, as a share of that of the lid, for a Reynolds
# number of 100: Ghia, Ghia, and Shin, J. Comput. Phys. 48, 387 (1982), table I, every height but
# those next to another one. They used 129 cells each way.
_ghia = {
    "0.9531": "0.68717",
    "0.8516": "0.23151",
    "0.7344": "0.00332",
    "0.6172": "-0.13641",
    "0.5000": "-0.20581",
    "0.4531": "-0.21090",
    "0.2813": "-0.15662",
    "0.1719": "-0.10150",
    "0.1016": "-0.06434",
    "0.0547": "-0.03717",
}


def _gaps(count):
    """How far the speeds in the box are from those numbers."""
    # The speed along x at the middle of the box, at each height they give.
    box = _box(count).box
    return [
        abs(speed_at(box, (_METRE / 2, exact(height) * _METRE))[0] / _SPEED - exact(speed))
        for height, speed in _ghia.items()
    ]


@theorem
def a_lid_drags_the_fluid_around_as_others_found():
    """No formula is known here. With 12 cells each way, no speed is off by 4% of the lid's."""
    return all(gap < exact("0.04") for gap in _gaps(12))


@theorem
def finer_cells_come_closer_to_what_others_found():
    """The error goes as the square of the size, so from 8 cells to 12 it should about halve."""
    return exact("1.7") < sum(_gaps(8)) / sum(_gaps(12)) < exact("2.8")


@theorem
def nothing_piles_up_after_many_ticks():
    """After 200 ticks, no cell has gained or lost fluid, to 18 digits: none is
    squeezed.
    """
    flow = _box(12).box.flow
    return _largest(_piles(flow.along, flow.up)) < exact("1e-18")


@theorem
def fluid_sticks_to_the_walls():
    """Fluid at the floor stands still, and at the lid moves with it, as real
    fluid does.
    """
    box = _box(12).box
    at_floor = speed_at(box, (_METRE / 3, 0 * _METRE))
    at_lid = speed_at(box, (_METRE / 3, _METRE))
    return (
        abs(at_floor[0]) < _SPEED / 10**20
        and abs(at_lid[0] - _SPEED) < _SPEED / 10**20
        and at_floor[1] == at_lid[1] == 0 * _SPEED
    )


@theorem
def a_fluid_without_walls_goes_on_for_ever():
    """So a place to the left of the sheet is one further right, and the speeds between the edges
    of cells are close to those of the swirl that it was made from.
    """
    sea, side = _whirls(16).sea, 2 * pi * _METRE

    # A place between edges, and the same place shifted by whole sheets.
    x, y = quantity("1 m"), quantity("2.5 m")
    u, v = speed_at(sea, (x, y))
    beyond = speed_at(sea, (x - side, y + 2 * side))
    return (
        abs(u - cos(1) * sin(exact("2.5")) * _SPEED) < _SPEED / 30
        and abs(v + sin(1) * cos(exact("2.5")) * _SPEED) < _SPEED / 30
        and all(abs(a - b) < _SPEED / 10**15 for a, b in zip((u, v), beyond, strict=True))
    )


@theorem
def still_fluid_stays_still():
    """Even if it is pushed, as by its weight, as long as a wall is in the way."""
    # The weight of a cubic metre of this fluid, at 1 kg/m^3, pulls down.
    weight = quantity("-9.8 N/m^3")
    pool = fluid((4, 4), _METRE, *_thick, walls=(True, True), push=(0 * weight, weight))
    later = world().add("pool", pool).let(flows).after(quantity("20 ms")).pool
    return later.flow.fastest < _SPEED / 10**20


@theorem
def a_tick_that_is_too_long_is_refused():
    """Both when friction is too quick for it, and when the fluid crosses a cell."""
    thick = fluid((4, 4), quantity("1 cm"), quantity("1 kg/m^3"), quantity("1 Pa s"))
    quick = _whirls(8).sea

    # A tick of 1 ms is too long for friction in cells of 1 cm, and of 1 s for
    # fluid at 1 m/s.
    refused = 0
    for here, tick in ((thick, quantity("1 ms")), (quick, quantity("1 s"))):
        try:
            world(tick).add("sea", here).let(flows).after(tick)
        except ChemError:
            refused += 1
    return refused == 2 and longest_tick(thick) > quantity("10 us")


@theorem
def what_cannot_be_a_fluid_is_refused():
    """A swirl through a wall or one that does not fit around, a loose lid, and a place outside."""
    closed = {"walls": (True, True)}
    size, flat = _METRE / 4, _SPEED * _METRE

    def made(**options):
        """A fluid of four by four cells, with some options."""
        return fluid((4, 4), size, *_thick, **options)

    refused = 0
    for attempt in (
        lambda: made(swirl=lambda x, y: x / _METRE * flat, **closed),
        lambda: made(swirl=lambda x, y: x * y / _METRE**2 * flat),
        lambda: made(slide=_SPEED),
        lambda: fluid((0, 4), size, *_thick),
        lambda: fluid((4, 4), 0 * size, *_thick),
        lambda: speed_at(made(**closed), (2 * _METRE, _METRE / 2)),
    ):
        try:
            attempt()
        except ChemError:
            refused += 1
    return refused == 6
