"""The first planet found around a star like the Sun: 51 Pegasi b (Mayor and Queloz, 1995).

Nobody saw it. Its star comes and goes by some 60 metres a second, every 4.2 days, because a planet
half as heavy as Jupiter circles it. That was a shock: it is seven times closer to its star than
Mercury is to the Sun, and nobody knew how such a planet could be there (Nature 378, 355).

Here are the 37 speeds that their telescope in France had measured by the day they announced it, 6
October 1995. They were later worked out again with better methods, and published by Naef et al.
(A&A 414, 351, 2004). The program tries thousands of periods, without being told which is right.
Then it mixes the speeds up among the nights, to see how often chance would do as well.
"""

from totum.numbers.units import middle

# The library's laws of planets and orbits, and chance that can be repeated.
source("iau-circular-6251", "IAU Circular 6251 (1995)", year=1995)
source("naef-2004", "Naef et al., A&A 414, 351 (2004), in the NASA Exoplanet Archive", year=2004)

exoplanets = use("exoplanets")
orbits = use("orbits")
simulation = use("simulation")

# The units of the periods and of the speeds.
day, speed_unit = quantity("1 day"), quantity("1 m/s")

# Day (Julian date less 2,400,000), speed away from us in m/s (plus 33,000), and its standard error.
# From https://exoplanetarchive.ipac.caltech.edu, file UID_0113357_RVC_003.
measurements = (
    "49610.5268 -258 9, 49612.4657 -225 9, 49655.3067 -272 7, 49728.2289 -310 7, "
    "49729.2266 -248 7, 49730.2367 -196 8, 49739.2682 -221 8, 49750.2491 -249 8, "
    "49751.2471 -233 9, 49753.2480 -313 8, 49755.2534 -187 7, 49765.2616 -283 8, "
    "49766.2602 -314 8, 49766.2690 -318 8, 49767.2594 -233 8, 49903.5400 -185 8, "
    "49903.5488 -190 7, 49904.5722 -227 7, 49906.5974 -256 7, 49906.6036 -258 7, "
    "49907.5560 -167 7, 49908.5876 -213 7, 49909.5704 -299 7, 49910.5872 -270 9, "
    "49910.5984 -266 7, 49969.3782 -294 7, 49969.5823 -290 7, 49970.4281 -215 7, "
    "49970.6222 -209 7, 49971.4353 -189 7, 49971.6131 -212 8, 49972.3454 -262 7, "
    "49972.3521 -269 7, 49974.3930 -245 8, 49975.4237 -200 7, 49976.4366 -250 7, "
    "49976.5922 -276 7"
)

# The measurements: where they come from, each night as (day, speed, error), and
# the first day.
nights = [tuple(exact(x) for x in row.split()) for row in measurements.split(", ")]
first = nights[0][0]

# One wave in 1024 steps, in whole numbers, so that thousands of periods can be tried quickly.
FINE, SIZE = 1024, 2**12
wave = [round(middle(cos(2 * pi * k / FINE)).value * SIZE) for k in range(FINE)]

# A night with a smaller error counts for more: its weight is 1 over its error
# squared.
weights = [round(10_000 / error**2) for _, _, error in nights]

# Whole numbers are quick, so the search uses these. What it finds is worked out again from
# `readings`, which know that they were measured.
speeds = [int(speed) for _, speed, _ in nights]
readings = [middle(measured(f"{speed}({error})", "naef-2004")) for _, speed, error in nights]


def sums(speeds, turns):
    """Every sum of products that least squares needs, for a wave with this many turns per day."""
    # Where in one turn each night falls. The columns are the cosine there, the
    # sine (the cosine a quarter turn back), a steady speed, and the measured
    # speeds.
    steps = [int((when - first) * turns * FINE) % FINE for when, _, _ in nights]
    columns = [wave[k] for k in steps], [wave[k - FINE // 4] for k in steps], [1] * 37, speeds

    # Each column times the weights, then every weighted product of two columns.
    heavy = [[w * x for w, x in zip(weights, column, strict=True)] for column in columns]
    return [[sum(a * b for a, b in zip(h, c, strict=True)) for c in columns] for h in heavy]


def determinant(table):
    """Of a table of whole numbers, by its first row."""
    if len(table) == 1:
        return table[0][0]

    # Each entry of the first row times the determinant of the rest without its
    # column, in turn with + and -.
    rest = [[row[:k] + row[k + 1 :] for row in table[1:]] for k in range(len(table))]
    return sum(
        (-1) ** k * x * determinant(r) for k, (x, r) in enumerate(zip(table[0], rest, strict=True))
    )


def misfit(speeds, turns):
    """What the best wave of this period leaves unexplained: a sum of squares, in errors.

    The best of all waves need not be known for that. It is a ratio of two determinants (Gram).
    """
    table = sums(speeds, turns)

    # The whole table, over the part for the wave and the steady speed alone.
    return exact(1) * determinant(table) / determinant([row[:3] for row in table[:3]]) / 10_000


def best_wave(speeds, turns):
    """How high the best wave is, and the speed and shift that belong to it (Cramer's rule)."""
    table = sums(speeds, turns)
    whole = determinant([row[:3] for row in table[:3]])
    right = [row[3] for row in table[:3]]

    # Cramer's rule: each number is a determinant with its column swapped for
    # the speeds, over `whole`.
    parts = []
    for k in range(3):
        swapped = [[*row[:k], x, *row[k + 1 : 3]] for row, x in zip(table[:3], right, strict=True)]
        parts.append(middle(exact(1) * determinant(swapped) / whole))

    # The wave was made SIZE times too tall, so its parts come out SIZE times
    # too small.
    return parts[0] * SIZE, parts[1] * SIZE, parts[2]


def search(speeds, count=2000):
    """Try periods from 2 days to 50, evenly spread in turns per day, and keep the best."""
    slow, fast = exact("1/50"), exact("1/2")
    return min(
        (misfit(speeds, turns), turns)
        for turns in (slow + (fast - slow) * k / count for k in range(count + 1))
    )


# The best of 2001 periods, found with whole numbers.
left, near = search(speeds)

# Once more around the best one, in steps that are 200 times finer.
_, turns = min(
    (misfit(speeds, t), t) for t in (near + exact(k) / 800_000 for k in range(-200, 201))
)

# With that period, from the measured readings: what is left, and the best wave.
# `swing` is how far the star comes and goes, and `steady` its speed when the
# planet is left out.
left = misfit(readings, turns)
period = day / turns
up, across, steady = best_wave(readings, turns)
swing = middle(sqrt(up**2 + across**2))

# The chance with which the nights are mixed up, the same each time.
dice = simulation.Dice(1995)


def mixed():
    """The same speeds, dealt out to the nights by chance."""
    pool = list(speeds)
    return [pool.pop(dice.below(len(pool))) for _ in speeds]


# Eight searches over speeds mixed up among the nights: what chance can do.
by_chance = [search(mixed())[0] for _ in range(8)]

# The star weighs 1.07 suns, has 1.19 times the Sun's radius, and is at 5761 K. That is from its
# light and not from its planet (Rosenthal et al., ApJS 255, 8, 2021).
star = exact("1.07") * orbits.sun.pull

# The predictions, from the swing and the period: the least mass of the planet,
# the size of its orbit, how warm it is, and its mass in Jupiters.
planet = exoplanets.planet_from_wobble(star, swing * speed_unit, period)
size = exoplanets.orbit_size(star, period, planet)
heat = exoplanets.warmth(quantity("5761 K"), exact("1.19") * orbits.sun.radius, size)
jupiters = planet / orbits.jupiter.pull


def turn_at(when):
    """How far round the planet is at a time, as a share of one turn."""
    return (when - first) * turns % 1


@theorem
def one_period_stands_out():
    """With it, a wave leaves a fourteenth of what is left if the star is taken to stand still."""
    # What is left if the star stood still: the weighted squares about the mean
    # speed.
    total = sum(weights)
    mean = sum(w * v for w, v in zip(weights, speeds, strict=True)) / exact(total)
    still = sum(w * (v - mean) ** 2 for w, v in zip(weights, speeds, strict=True)) / 10_000
    return 13 < still / left < 15


@theorem
def chance_does_not_make_such_a_wave():
    """With the speeds mixed up, the best of 2001 periods leaves over five times as much.

    They are mixed up eight times here. In 600 more, which take too long to repeat each time, it was
    never less than five times either.
    """
    return min(by_chance) > 5 * left


@theorem
def it_is_the_wave_that_they_published():
    """They gave 59(3) m/s (IAU Circular 6251). These are the same nights, worked out anew."""
    return agrees(
        swing * speed_unit,
        measured("59(3) m/s", "iau-circular-6251"),
        within=10 * speed_unit,
    )


@theorem
def the_years_since_kept_the_period():
    """4.2308 days is the value since (Rosenthal et al., 2021). One year of nights came to 0.1%."""
    return abs(period / quantity("4.230797 day") - 1) < exact("0.001")


@theorem
def the_planet_is_a_giant_next_to_its_star():
    """It has at least half of the mass of Jupiter. Speeds of later years gave 0.46.

    The more the orbit is tilted, the heavier it is. At 0.05 au it is over seven times closer than
    Mercury is to the Sun, and at some 1300 K.
    """
    return (
        exact("0.45") < jupiters < exact("0.52")
        and quantity("0.052 au") < size < quantity("0.053 au")
        and orbits.mercury_orbit.half_length > 7 * size
        and quantity("1200 K") < heat < quantity("1400 K")
    )


@theorem
def the_wave_is_not_the_whole_story():
    """What is left is over twice what the errors allow for 37 nights and 4 numbers to choose.

    So the true errors are larger than those given, or the star does something else as well. Its
    surface might breathe, which some first took for the whole wave.
    """
    return 2 < left / (37 - 4) < 3


# Prints:
#
#     best of 2001 periods: 4.2283 days
#     left over: 79, and with the nights mixed up at least 667
#     the star swings by 60 m/s, so something circles it that has at least
#     0.50 times the mass of Jupiter, 0.052 au away
#
#     speed away from us, over one turn (* a night, . the wave)
#       75 m/s
#       60 m/s               *...**..*.
#       45 m/s           *...    *     *..
#       30 m/s        .*.                 **.*  *
#       15 m/s      *.          *            ...
#        0 m/s   ****                           *.
#      -15 m/s  **                                **                     **.
#      -30 m/s                                    **...                 ...
#      -45 m/s                                         ....*        *..*
#      -60 m/s                                             ..*...**..
#      -75 m/s                                                    *
#
@main
def find_the_planet():
    """Print the period, the planet, and the nights against the wave."""
    # The period, how much it leaves, and the planet that the swing calls for.
    print(f"best of 2001 periods: {float((period / day).value):.4f} days")
    print(f"left over: {float(left.value):.0f}, and with the nights mixed up at least", end=" ")
    print(f"{float(min(by_chance)):.0f}")
    print(f"the star swings by {float(swing.value):.0f} m/s,", end=" ")
    print("so something circles it that has at least")
    far = float((size / quantity("1 au")).value)
    print(f"{float(jupiters.value):.2f} times the mass of Jupiter, {far:.3f} au away")
    print()

    # A picture of one turn: each row is a band of 15 m/s, and each column a
    # sixtieth of a turn.
    print("speed away from us, over one turn (* a night, . the wave)")
    width, rows = 60, range(75, -90, -15)
    for row in rows:
        line = [" "] * width

        # The wave, where it passes through this band.
        for k in range(width):
            angle = 2 * pi * k / width
            height = middle(up * cos(angle) + across * sin(angle)).value
            if abs(height - row) * 2 <= 15:
                line[k] = "."

        # Each night, at its place in the turn, without the steady speed of the
        # star.
        for when, speed, _ in nights:
            if abs(speed - steady - row) * 2 <= 15:
                line[int(turn_at(when) * width)] = "*"
        print(f"{row:>4} m/s  " + "".join(line).rstrip())
