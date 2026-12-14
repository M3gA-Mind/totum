"""The search for the wind of the ether, and the most famous nothing in physics.

Waves need something to move in, and so light was thought to move in an ether that fills space.
The Earth rushes through it, so light should need longer along that wind than across it. Michelson
and Morley split a beam, sent the halves both ways, and slowly turned the whole instrument on a
pool of mercury (American Journal of Science 34, 333, 1887). The stripes should have moved by 0.4 of
their width, and did not.

Here the light is followed through the instrument, from mirror to moving mirror, at each of the 16
marks of a turn. That is done in a world with an ether and in one where relativity holds. The
readings that each would give then go through the same analysis as the real ones.
"""

# The laws this experiment builds on.
constants = use("constants")
orbits = use("orbits")
simulation = use("simulation")
spacetime = use("spacetime")

# The speed of light, and the instrument.
c = constants.speed_of_light
arm = quantity("11 m")  # The way there, after many mirrors.
wavelength = arm / 20_000_000  # The paper counts 2e7 waves of yellow light on it: 550 nm.

# The wind the ether should blow: the Earth's speed around the Sun, at its
# average distance.
year_orbit = orbits.earth_orbit.half_length
earth_speed = orbits.orbit_speed(year_orbit, year_orbit, orbits.sun.pull)


def along(length, wind):
    """The time there and back along the wind, if light moves at c in the ether."""
    return length / (c - wind) + length / (c + wind)


def across(length, wind):
    """The time there and back across the wind. Light has to aim a little upstream."""
    return 2 * length / sqrt(c**2 - wind**2)


def shift(wind):
    """How far the stripes should move in a quarter turn, as a share of their distance.

    The two arms change places, so the difference counts twice.
    """
    # A delay, times c over the wavelength, is how many waves one half falls
    # behind the other.
    return 2 * (along(arm, wind) - across(arm, wind)) * c / wavelength


# The readings at 16 marks in one turn, and the first mark again. Each is the mean of six turns. The
# stripes were about 50 divisions apart.
readings = {
    "8 July, noon": "44.7 44.0 43.5 39.7 35.2 34.7 34.3 32.5 28.2 "
    "26.2 23.8 23.2 20.3 18.7 17.5 16.8 13.7",
    "9 July, noon": "57.4 57.3 58.2 59.2 58.7 60.2 60.8 62.0 61.5 "
    "63.3 65.8 67.3 69.7 70.7 73.0 70.2 72.2",
    "11 July, noon": "27.3 23.5 22.0 19.3 19.2 19.3 18.7 18.8 16.2 "
    "14.3 13.3 12.8 13.3 12.3 10.2 7.3 6.5",
    "8 July, evening": "61.2 63.3 63.3 68.2 67.7 69.3 70.3 69.8 69.0 "
    "71.3 71.3 70.5 71.2 71.2 70.5 72.5 75.7",
    "9 July, evening": "26.0 26.0 28.2 29.2 31.5 32.0 31.3 31.7 33.0 "
    "35.8 36.5 37.3 38.8 41.0 42.7 43.7 44.0",
    "12 July, evening": "66.8 66.5 66.0 64.3 62.2 61.0 61.3 59.7 58.2 "
    "55.7 53.7 54.7 55.0 58.2 58.5 57.0 56.0",
}


def movement(numbers):
    """How far the stripes moved to and fro twice in each turn, as the wind would make them.

    They also drifted steadily, as the instrument warmed or cooled. After a whole turn it stands
    as before, so the change from the first reading to the last is that drift alone.
    """
    # Take the drift out, a little more at each mark.
    drift = (numbers[16] - numbers[0]) / 16
    steady = [numbers[k] - drift * k for k in range(16)]

    # Fit the wave that goes to and fro twice in each turn, at the 16 marks.
    turns = [pi * k / 4 for k in range(16)]
    waves = [
        sum(y * wave(a) for y, a in zip(steady, turns, strict=True)) / 8 for wave in (cos, sin)
    ]

    # From its lowest to its highest, in widths of a stripe, which were 50
    # divisions.
    return 2 * sqrt(waves[0] ** 2 + waves[1] ** 2) / 50


# Each day's readings as exact numbers, and how far the stripes moved on each.
# Then the three noons together, and the three evenings, averaged mark by mark
# before they are analysed.
days = {day: [exact(x) for x in row.split()] for day, row in readings.items()}
seen = {day: movement(numbers) for day, numbers in days.items()}
together = {
    part: movement([sum(column) / 3 for column in zip(*rows, strict=True)])
    for part, rows in (
        ("noon", [row for day, row in days.items() if "noon" in day]),
        ("evening", [row for day, row in days.items() if "evening" in day]),
    )
}


# The instrument, with light followed through it. Everything is told as somebody at rest in the
# ether sees it: the instrument moves along the x-axis, and light always has the speed c.


def there_and_back(arm_, wind):
    """The time for light to reach a mirror and return, while the whole instrument moves on.

    `arm_` is where the mirror is, as seen from the splitter. Light that leaves now meets it after
    a time t in which the mirror has moved too: |arm_ + wind t| = c t.
    """
    # Squaring |arm_ + wind t| = c t gives a quadratic in t, with these parts.
    x, y = arm_
    size, left = x**2 + y**2, c**2 - wind**2

    def meets(towards):
        """The time one way: out to the mirror if `towards` is 1, back if -1."""
        along_ = towards * x * wind
        return (along_ + sqrt(along_**2 + size * left)) / left

    return meets(1) + meets(-1)


def stripes(wind, shrinks):
    """Where the stripes are at each mark, in widths of a stripe, while the instrument turns."""
    # With relativity, an arm is shorter along the motion, by the factor gamma.
    squeeze = spacetime.gamma(wind) if shrinks else exact(1)

    # At each mark both arms, at right angles, have turned. One half of the
    # light comes back later than the other, by this many waves.
    found = []
    for mark in range(16):
        turn = pi * mark / 8
        x, y = arm * cos(turn), arm * sin(turn)
        one, other = (x / squeeze, y), (-y / squeeze, x)
        late = there_and_back(one, wind) - there_and_back(other, wind)
        found.append(simulation.middle(late * c / wavelength).value)
    return found


def read(places, seed):
    """Six turns, read as they did: to a tenth of a division, with a drift and an unsteady eye."""
    # Each reading: where the stripes are, at 50 divisions to a stripe, with a
    # steady drift of -0.8 division a mark, and an eye that wobbles by about 3.
    # Then the mean of six turns.
    dice, drift = simulation.Dice(seed), exact("-0.8")
    turns = [
        [50 * places[k % 16] + drift * k + 3 * dice.scatter() for k in range(17)] for _ in range(6)
    ]
    return [round(sum(column) / 6 * 10) / 10 for column in zip(*turns, strict=True)]


# Where the stripes would be in each world, and six runs of each, read and
# analysed like the real ones.
with_ether = stripes(earth_speed, shrinks=False)
with_relativity = stripes(earth_speed, shrinks=True)
made = {
    "made with an ether": [movement(read(with_ether, seed)) for seed in range(6)],
    "made with relativity": [movement(read(with_relativity, seed)) for seed in range(6, 12)],
}


@theorem
def light_followed_through_the_mirrors_needs_the_time_of_the_formula():
    """For an arm along the wind and one across it."""
    still = quantity("0 m")
    return agrees(there_and_back((arm, still), earth_speed), along(arm, earth_speed)) and agrees(
        there_and_back((still, arm), earth_speed), across(arm, earth_speed)
    )


@theorem
def turning_the_instrument_would_move_the_stripes():
    """Twice to and fro in each turn, by the full shift of the formula."""
    swing = max(with_ether) - min(with_ether)
    return abs(swing / shift(earth_speed) - 1) < exact("1e-6")


@theorem
def if_moving_arms_shrink_nothing_moves():
    """At every angle, not only along and across. So the stripes cannot tell that one moves."""
    return max(with_relativity) - min(with_relativity) < exact("1e-6")


@theorem
def they_would_have_seen_the_ether_and_they_did_not():
    """Every made run with an ether shows it clearly. The real ones look like the others."""
    ether, none = made["made with an ether"], made["made with relativity"]
    return min(ether) > 6 * max(seen.values()) and max(seen.values()) < 2 * max(none)


@theorem
def the_ether_predicts_a_shift_of_0_4():
    """The paper says the same. The speed of the Earth is 29.8 km/s, from its orbit."""
    return abs(shift(earth_speed) - exact("0.4")) < exact("0.01")


@theorem
def the_stripes_moved_by_less_than_a_seventh_of_that_on_any_day():
    """On each day, the stripes moved under a seventh of what the ether says."""
    return all(7 * moved < shift(earth_speed) for moved in seen.values())


@theorem
def averaged_over_three_days_hardly_anything_is_left():
    """If it were a real wind, the days would add up. But they cancel, as chance errors do.

    The paper says certainly less than a twentieth. It is a seventeenth and a thirty-first here,
    where any wobble of that shape counts as wind, whichever way it points.
    """
    return all(16 * moved < shift(earth_speed) for moved in together.values())


@theorem
def a_wind_could_not_be_faster_than_a_quarter_of_the_speed_of_the_earth():
    """The paper ends with this limit. The shift goes as the square of the speed."""
    return all(moved < shift(earth_speed / 4) for moved in together.values())


@theorem
def relativity_predicts_nothing_at_any_speed():
    """Someone in the ether would see the arm along the motion shortened, by just enough."""

    def same(wind):
        """Whether the shortened arm takes as long as the one across.

        The time across is also that of an arm at rest, slowed as clocks are.
        """
        shorter = arm / spacetime.gamma(wind)
        return (
            spacetime.length_contraction(shorter, arm, wind)
            and agrees(along(shorter, wind), across(arm, wind))
            and spacetime.time_dilation(across(arm, wind), 2 * arm / c, wind)
        )

    return all(same(wind) for wind in (earth_speed, c / 2, c * exact("0.99")))


# Prints:
#
#     expected: 0.39 of the distance between stripes
#     8 July, noon:      0.021
#     9 July, noon:      0.031
#     11 July, noon:     0.051
#     8 July, evening:   0.028
#     9 July, evening:   0.022
#     12 July, evening:  0.049
#     noon:              0.023
#     evening:           0.013
#     made with an ether: 0.388, 0.394, 0.382, 0.409, 0.372, 0.413
#     made with relativity: 0.010, 0.003, 0.031, 0.011, 0.041, 0.026
#
@main
def turn_the_instrument():
    """Print what the ether predicts, what each day showed, and made runs."""
    print(f"expected: {float(shift(earth_speed).value):.2f} of the distance between stripes")
    for day, moved in (seen | together).items():
        print(f"{day + ':':18} {float(moved.value):.3f}")
    for world, moved in made.items():
        print(f"{world}: " + ", ".join(f"{float(m.value):.3f}" for m in moved))
