"""Galaxies that flee: the further away, the faster (Hubble, 1929).

Light from most galaxies is redder than it should be, as if they ran away from us. Vesto Slipher
had measured that for dozens of them. Edwin Hubble found how far away 24 are, and saw that the speed
grows with the distance. Georges Lemaitre had explained two years before what that means: nothing
runs from us, but space itself grows everywhere.

Hubble was right about the line and wrong about its slope, by a factor of more than six. These are
the numbers of their table 1 (Proc. Natl. Acad. Sci. 15, 168, 1929), as they were printed, mistakes
and all. They gave a slope of 465(50) km/s for each million parsecs, after they took out the motion
of the Sun. That motion is left in here, so the slopes below are a little different.
"""

# The laws this experiment builds on.
use("sources")
source("hubble-1929", "Hubble, Proc. Natl. Acad. Sci. 15, 168 (1929)", year=1929)

constants = use("constants")
distances = use("distances")
expansion = use("expansion")
simulation = use("simulation")
middle = simulation.middle

# The name, the distance in millions of parsecs, and the speed away from us in km/s.
table = """
    small_cloud 0.032 170
    large_cloud 0.034 290
    6822 0.214 -130
    598 0.263 -70
    221 0.275 -185
    224 0.275 -220
    5457 0.45 200
    4736 0.5 290
    5194 0.5 270
    4449 0.63 200
    4214 0.8 300
    3031 0.9 -30
    3627 0.9 650
    4826 0.9 150
    5236 0.9 500
    1068 1.0 920
    5055 1.1 450
    7331 1.1 500
    4258 1.4 500
    4151 1.7 960
    4382 2.0 500
    4472 2.0 850
    4486 2.0 800
    4649 2.0 1090
"""
# Hubble gives no error for a single galaxy. So the bracket is only a 1 in the last printed digit,
# to mark that these were measured, and `middle` drops it. The scatter about the line is far larger.
# Hubble, Proc. Natl. Acad. Sci. 15, 168 (1929), table 1
galaxies = [
    (
        name,
        middle(measured(f"{far}(1)", "hubble-1929")),
        middle(measured(f"{speed}(1)", "hubble-1929")),
    )
    for name, far, speed in (row.split() for row in table.split("\n") if row.strip())
]

# Each galaxy's distance by name, and the unit of the slope: km/s for each
# million parsecs. A parsec is about 3.26 light years.
far = {name: away for name, away, _ in galaxies}
per_megaparsec = quantity("1 km/s") / expansion.megaparsec


def line(points):
    """The straight line closest to the points: its slope, and its height at zero."""
    # The line passes through the average point, with the slope that makes the
    # squared misses smallest (least squares).
    count = len(points)
    x, y = (sum(values) / count for values in zip(*points, strict=True))
    slope = sum((a - x) * (b - y) for a, b in points) / sum((a - x) ** 2 for a, _ in points)
    return slope, y - slope * x


def line_from_us(points):
    """The slope of the line through nothing at no distance."""
    return sum(a * b for a, b in points) / sum(a * a for a, _ in points)


# Hubble's points, the line closest to them, and the closest line that starts at
# us: no speed at no distance, as space that grows everywhere would give.
points = [(away, speed) for _, away, speed in galaxies]
slope, start = line(points)
through_us = line_from_us(points)

# Dice with a fixed seed, so that every run deals the same.
dice = simulation.Dice(1929)


def mixed():
    """The same speeds, dealt out to the galaxies by chance."""
    pool = [speed for _, speed in points]
    return [(away, pool.pop(dice.below(len(pool)))) for away, _ in points]


# Deal the speeds out a thousand times. If distance did not matter, lines as
# steep as the real one would turn up among these.
by_chance = [line(mixed())[0] for _ in range(1000)]

# If nothing ever sped up or slowed down, everything was in one place this long ago.
then = 1 / (through_us * per_megaparsec)
now = 1 / expansion.hubble_constant


@theorem
def far_galaxies_flee_faster():
    """A thousand times the speeds were dealt out by chance, and never gave so steep a line."""
    return max(by_chance) < slope


@theorem
def the_slope_is_the_one_that_hubble_found():
    """They gave 465(50) for single galaxies, and said that 500 would do."""
    # Both lines fitted here, against the slope printed in the paper.
    hubble = middle(measured("465(50)", "hubble-1929"))
    return all(abs(found - hubble) < 50 for found in (slope, through_us))


@theorem
def it_was_more_than_six_times_too_steep():
    """The oldest light gives 67.4(5) today (Planck, 2018)."""
    # The line through us, against the slope measured today, as `expansion`
    # gives it.
    ratio = through_us * per_megaparsec / expansion.hubble_constant
    return 6 < ratio < 7


@theorem
def the_distances_were_wrong_and_not_the_speeds():
    """The Large Magellanic Cloud is half as far again, and Messier 87 over eight times as far.

    The near ones were judged by stars that pulse, which come in two sorts, and nobody knew it. In
    the far ones, glowing clouds of gas were taken for single stars. The new numbers come from stars
    that hide each other (Pietrzynski and others, Nature 567, 200, 2019), and from the paper with
    the picture of the black hole in Messier 87 (Event Horizon Telescope, ApJL 875, L1, 2019).
    """
    # Today's distances in millions of parsecs, each divided by the one in
    # Hubble's table.
    cloud = measured("0.04959(55)", "pietrzynski-2019") / far["large_cloud"]
    messier_87 = measured("16.8(8)", "eht-m87-2019") / far["4486"]
    return exact("1.4") < cloud < exact("1.55") and 7 < messier_87 < 10


@theorem
def the_universe_came_out_younger_than_the_earth():
    """It would be 2.3 billion years old. The Earth is 4.54 billion (Dalrymple, 2001).

    With the slope of today it is 14.5. Both are the age if it had always grown at the same pace.
    The real one is 13.8 (`expansion`).
    """
    return then < quantity("2.5e9 yr") < quantity("4.54e9 yr") < now


def drawing(width=56, rows=12):
    """Speed against distance. Each * is a galaxy, and each . the line through us."""
    # One row for each 100 km/s, from the top down to -300, and 40 thousand
    # parsecs to a column.
    lines = []
    for level in range(rows - 1, -4, -1):
        cells = [" "] * width

        # A . where the line through us crosses the row, at the middle of each
        # column.
        for i in range(width):
            if round((through_us * exact(2 * i + 1) / 50 / 100).value) == level:
                cells[i] = "."

        # A * for each galaxy whose speed rounds to this row.
        for away, speed in points:
            if round((speed / 100).value) == level:
                # The table gives whole thousands of parsecs, and 40 of them fit into one column.
                cells[min(round((away * 1000).value) // 40, width - 1)] = "*"
        lines.append(f"{level * 100:5} |{''.join(cells)}".rstrip())
    return lines


# Prints:
#     the line goes up by 454 km/s per million parsecs, or 424 through us
#     the steepest of 1000 by chance: 388
#     everything in one place 2.3 billion years ago, and today we say 14.5
#
#     speed away from us in km/s, up to 2.2 million parsecs
#      1100 |                                                  *
#      1000 |                                          *
#       900 |                         *                        ......
#       800 |                                            ......*
#       700 |                                      ......
#       600 |                      *         ......
#       500 |                      *    *....   *              *
#       400 |                     ......*
#       300 |*           *  .....*
#       200 |*        ..*...*      *
#       100 |   ......
#         0 |...                   *
#      -100 |     **
#      -200 |      *
#      -300 |
@main
def find_the_line():
    """Print both slopes, the steepest by chance, the age, and a chart."""
    unit = "km/s per million parsecs"
    print(f"the line goes up by {float(slope.value):.0f} {unit},", end=" ")
    print(f"or {float(through_us.value):.0f} through us")
    print(f"the steepest of 1000 by chance: {float(max(by_chance).value):.0f}")
    print(f"everything in one place {float(middle(then / quantity('1e9 yr')).value):.1f}", end=" ")
    print(
        f"billion years ago, and today we say {float(middle(now / quantity('1e9 yr')).value):.1f}"
    )
    print()
    print("speed away from us in km/s, up to 2.2 million parsecs")
    print("\n".join(drawing()))
