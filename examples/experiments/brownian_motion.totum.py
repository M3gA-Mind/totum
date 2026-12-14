"""Counting molecules by watching specks of dust (Einstein, 1905, and Perrin, 1909).

Specks in water never stop trembling. Einstein said that molecules kick them, and that how far
they get tells how many molecules there are. Perrin's student Chaudesaigues followed specks of resin
under a microscope and noted where each was every 30 seconds. After this, few still doubted atoms
(Perrin, Brownian Movement and Molecular Reality, 1910, tables on pages 60 and 61).

The number of molecules comes out about a sixth too high. The eight rows also differ from one
another by about that much.

Both halves of the story are played out here. First a heavy speck is hit by light molecules, one
at a time, with nothing but the rule for two balls that bounce. Then specks are watched through a
microscope every 30 seconds, as Chaudesaigues did, in worlds with different numbers of molecules.
"""

from itertools import pairwise

# The library's constants, its laws of diffusion, and its tools for simulations
# with chance.
constants = use("constants")
diffusion = use("diffusion")
simulation = use("simulation")

# The radius of the specks of resin, in micrometres (um).
radius = quantity("0.212 um")

# Seconds, the mean distance on the page in micrometres, and the mean square along one line, in
# square micrometres. One square is printed as "1 8", with a digit missing. It must be 128, as the
# number of molecules printed beside it, 78e22, was worked out from it.
first_series = "30 8.9 50.2; 60 13.4 113.5; 90 14.2 128; 120 15.2 144"
second_series = "30 8.4 45; 60 11.6 86.5; 90 14.8 140; 120 17.5 195"

# The water was at 17 degrees in the first series. For the second, only its viscosity is given, and
# water is that thick at 13 degrees.
# Each series with its temperature, in kelvin, and the viscosity of the water,
# how thick it is.
conditions = [
    (first_series, quantity("290.15 K"), quantity("1.1 mPa s")),
    (second_series, quantity("286.15 K"), quantity("1.2 mPa s")),
]

# The measurement: one row per time in each series, with the friction on a speck
# by Stokes.
rows = [
    (
        exact(time) * quantity("1 s"),
        exact(distance) * quantity("1 um"),
        exact(square) * quantity("1 um^2"),
        temperature,
        diffusion.friction(viscosity, radius),
    )
    for series, temperature, viscosity in conditions
    for time, distance, square in (row.split() for row in series.split(";"))
]


def molecules_per_mole(time, square, temperature, friction):
    """Avogadro's number, from how far the specks spread.

    It needs only the gas constant, which is known from pumps and thermometers. This is the
    formula of Einstein with R / N in place of the Boltzmann constant.
    """
    return 2 * constants.gas_constant * temperature * time / (friction * square)


# Einstein's formula turns each row into a number of molecules in a mole. The
# theorems compare these with today's value, 6.022e23, which these rows were not
# used to find.
found = [molecules_per_mole(time, square, *rest) for time, _, square, *rest in rows]
mean_found = sum(found) / len(found)


# The middle of a number's bound, for estimates that say they are.
middle = simulation.middle

# A speck among molecules, along one line. A molecule weighs 1, has a mean squared speed of 1, and
# the time between two chances to hit is 1. The speck weighs 20. Friction and heat are not put in.
speck = 20
fastest = 8  # Twice as fast relative to the speck means hit twice as often, up to this speed.
# Places and speeds are kept as whole numbers of this many parts of 1.
fine = 2**30


def kick(speed, molecule_speed):
    """The speed of the speck after a molecule bounced off it. Energy and momentum are kept."""
    return speed + 2 * (molecule_speed - speed) / (speck + 1)


def tremble(steps, dice):
    """Let molecules hit the speck, and note where it is and how fast after each moment.

    Both are noted as whole numbers of `fine` parts.
    """
    place, speed, places, speeds = 0, 0, [], []
    for _ in range(steps):
        # A molecule with a speed from the bell curve. It hits with a chance
        # that grows with its speed relative to the speck.
        other = dice.scatter()
        if dice.share() * fastest < abs(other - exact(speed) / fine):
            speed = round(kick(speed, other * fine))

        # The speck moves on at its speed for one moment.
        place += speed
        places.append(place)
        speeds.append(speed)
    return places, speeds


def drag(speed, parts=400):
    """The mean push of molecules on a speck that is held at a steady speed, over all of theirs."""
    # Add up the kicks of molecules at speeds from -6 to 6, each weighted by how
    # common that speed is on the bell curve, and by how often it hits.
    total = weights = exact(0)
    for k in range(-parts, parts + 1):
        other = exact(6 * k) / parts
        weight = middle(exp(-(other**2) / 2))
        often = abs(other - speed) / fastest
        total += weight * often * speck * (kick(speed, other) - speed)
        weights += weight
    return -total / weights


# The first half of the story: a speck hit 600,000 times, and where it was and
# how fast after each.
places, speeds = tremble(600_000, simulation.Dice(1905))
warmth = (
    speck * sum(v**2 for v in speeds) / len(speeds) / fine**2
)  # Twice its mean energy, as for molecules.

# The friction that the same hits make: the drag on a speck at a slow, steady
# speed, per speed.
slowing = middle(drag(exact("0.02")) / exact("0.02")).value
memory = speck / slowing  # How long it keeps going the way that it was pushed.


def spread_over(time):
    """The mean square of how far the speck gets in this time, and how far luck may move that."""
    # Cut the path into pieces this long, and square how far it got in each.
    return simulation.average(((b - a) / fine) ** 2 for a, b in pairwise(places[time::time]))


def expected_over(time):
    """What Einstein said, 2 kT * time / friction, less what the memory of pushes takes off.

    Langevin worked that out in 1908: a speck needs some time to get going. Here kT is 1.
    """
    return 2 / slowing * (time - memory * (1 - middle(exp(-time / memory)).value))


def watch(avogadro, dice, specks=400):
    """Note where specks are after each 30 seconds, in a world with this number of molecules.

    Each gives how far it got along two lines. Then their mean square gives the number back.
    """
    # The first row of Chaudesaigues: 30 s, in water at 17 degrees, with his
    # specks.
    time, temperature, rubbing = rows[0][0], rows[0][3], rows[0][4]

    # In this world, kT is the gas constant over its number of molecules, times
    # the temperature. Each speck moves along a line by a bell curve with a
    # spread of sqrt(2 kT time / friction).
    heat = constants.gas_constant / avogadro * temperature
    usual = middle(sqrt(2 * heat / rubbing * time))
    squares = [(usual * dice.scatter()) ** 2 for _ in range(2 * specks)]
    square = sum(squares) / len(squares)
    return molecules_per_mole(time, square, temperature, rubbing)


# The second half: worlds with half, the same, and twice as many molecules as
# ours.
dice = simulation.Dice(1909)
worlds = [quantity("3e23 mol^-1"), constants.avogadro, quantity("12e23 mol^-1")]
counted = [watch(world, dice) for world in worlds]


@theorem
def the_speck_gets_as_warm_as_the_molecules():
    """Nobody told it how fast to move. Its mean energy comes to theirs, within 5%."""
    return abs(warmth - 1) < exact("0.05")


@theorem
def single_hits_spread_the_speck_as_einstein_said():
    """Over 2 and over 10 times its memory, with the friction that the same hits make.

    A tenth is allowed, as a speck of only 20 molecules does not move slowly against them.
    """

    def holds(time):
        """Within a tenth of the formula, with luck moving the mean by less than
        a fifteenth.
        """
        found_, luck = spread_over(time)
        return abs(found_ / expected_over(time) - 1) < exact("0.1") and luck < found_ / 15

    return holds(100) and holds(round(10 * memory))


@theorem
def watching_specks_counts_the_molecules_of_any_world():
    """400 specks find the number to 15%, also where it is half or twice as large as ours."""
    return all(
        abs(found_ / world - 1) < exact("0.15")
        for found_, world in zip(counted, worlds, strict=True)
    )


@theorem
def every_row_finds_avogadros_number_roughly():
    """From specks one can see, to atoms a thousand times smaller, and never off by 1.6 or more."""
    # Today's value, 6.022e23 molecules in a mole, against each row.
    true = constants.avogadro
    return all(exact("0.9") < number / true < exact("1.6") for number in found)


@theorem
def the_mean_is_the_7e23_that_perrin_gave():
    """He was 16% too high. Today the number is 6.022e23, exactly."""
    # The mean of the eight rows is 7.0e23 to within 0.15e23, and 1.1 to 1.2
    # times today's value.
    ratio = mean_found / constants.avogadro
    return abs(mean_found - quantity("7.0e23 mol^-1")) < quantity("0.15e23 mol^-1") and (
        exact("1.1") < ratio < exact("1.2")
    )


@theorem
def waiting_four_times_as_long_takes_a_speck_twice_as_far():
    """A steady walk would go four times as far. Here it is 1.7 and 2.1 times."""
    # The distance at 120 s over that at 30 s, in each series. A random walk
    # goes twice as far.
    ratios = [rows[i + 3][1] / rows[i][1] for i in (0, 4)]
    return all(exact("1.6") < ratio < exact("2.2") for ratio in ratios)


@theorem
def distances_in_the_plane_are_spread_as_chance_would_have_it():
    """Two columns were measured apart, and blind chance ties them together. They fit to 1.1%."""
    # The mean distance on the page should be sqrt(pi / 2) times the root of the
    # mean square.
    return all(
        abs(distance / diffusion.mean_distance_in_a_plane(square) - 1) < exact("0.011")
        for _, distance, square, *_ in rows
    )


@theorem
def the_formula_holds_for_specks_this_small():
    """Einstein's law with today's constant, for the same water and the same specks."""

    def holds(time, temperature, friction):
        """The law holds in this row, for a speck of resin at 1.2 g per cubic
        centimetre.
        """
        weight = quantity("1.2 g/cm^3") * 4 * pi / 3 * radius**3
        square = diffusion.mean_square(diffusion.spread_rate(temperature, friction), time)
        return diffusion.brownian_motion(square, temperature, friction, weight, time)

    return all(holds(time, *rest) for time, _, _, *rest in rows)


# Prints:
#
#       30 s:  8.9 um, so 6.6e+23 molecules per mole
#       60 s: 13.4 um, so 5.8e+23 molecules per mole
#       90 s: 14.2 um, so 7.7e+23 molecules per mole
#      120 s: 15.2 um, so 9.1e+23 molecules per mole
#       30 s:  8.4 um, so 6.6e+23 molecules per mole
#       60 s: 11.6 um, so 6.9e+23 molecules per mole
#       90 s: 14.8 um, so 6.4e+23 molecules per mole
#      120 s: 17.5 um, so 6.1e+23 molecules per mole
#     mean: 6.9e+23
#     after 600000 chances to be hit, a speck has 1.02 times their energy
#     a world with 3.0e+23 molecules: 2.9e+23 counted
#     a world with 6.0e+23 molecules: 6.3e+23 counted
#     a world with 1.2e+24 molecules: 1.2e+24 counted
#
@main
def count_molecules():
    """Prints the number of molecules that each row gives, and what the two
    simulations found.
    """
    for (time, distance, *_), number in zip(rows, found, strict=True):
        seconds, micrometres = float(time.value), float(distance.value * 10**6)
        count = float(number.value)
        print(f"{seconds:4.0f} s: {micrometres:4.1f} um, so {count:.1e} molecules per mole")
    print(f"mean: {float(mean_found.value):.1e}")

    # The speck that was hit one molecule at a time, then the worlds with other
    # numbers.
    print(
        f"after {len(places)} chances to be hit, a speck has {float(warmth):.2f} times their energy"
    )
    for world, number in zip(worlds, counted, strict=True):
        print(f"a world with {float(world.value):.1e} molecules: {float(number.value):.1e} counted")
