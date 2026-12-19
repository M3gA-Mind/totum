"""The charge of the electron, from one drop of oil (Millikan, Phys. Rev. 2, 109, 1913).

A drop falls in air, slowly. A voltage pulls it up again, and it takes a new speed whenever it
catches or loses a charge. These are the times that Millikan printed for his drop number 6, which he
watched for 45 minutes. The program finds the charge without being told what it should be.

To see that this is no trick, it also makes drops of its own. Each is pulled by its weight and the
field, is slowed by air, trembles as molecules hit it, and picks up charges by chance, while
somebody with a slightly unsteady hand stops a clock. The same analysis then has to find the
charge that was put in, also in a world where it is different, and has to notice if there is no
smallest charge.
"""

from itertools import pairwise

source("hopper-laby-1941", "Hopper and Laby 1941", year=1941)

constants = use("constants")
diffusion = use("diffusion")
fluids = use("fluids")
simulation = use("simulation")
viscous_flow = use("viscous_flow")

middle = simulation.middle

# The apparatus: the distance between the two lines that the drop is timed
# across, the gap between the plates, the voltage across them, and the density
# of the oil.
distance, plate_gap = quantity("10.21 mm"), quantity("16 mm")
voltage = quantity("5085.0 V")  # The mean of 5088.8 V at the start and 5081.2 V at the end.
field = voltage / plate_gap
oil = quantity("0.9199 g/cm^3")
air = quantity("1.19 kg m^-3")  # At 22.8 degrees and 75.6 cm of mercury.
gravity = quantity("9.803 m s^-2")  # In Chicago.
path_over_radius = exact("0.034")  # How far air molecules fly between hits, from his table.

# The viscosity of air that Millikan used.
millikan_viscosity = quantity("1.824e-5 Pa s")

# Hopper and Laby, Proc. R. Soc. A 178, 243 (1941). Also at 23 degrees.
better_viscosity = measured("1.83006(250)e-5 Pa s", "hopper-laby-1941")


def average(text):
    """The mean of a row of times in seconds."""
    times = [exact(x) for x in text.split()]
    return sum(times) / len(times) * quantity("1 s")


# The 23 times that drop 6 took to fall, in seconds.
fall_time = average(
    "11.848 11.890 11.908 11.904 11.882 11.906 11.838 11.816 11.776 11.840 11.904 11.870 11.952 "
    "11.860 11.846 11.912 11.910 11.918 11.870 11.888 11.894 11.878 11.880"
)

# One entry for each charge that the drop had in turn.
rises = """
80.708; 22.366 22.390 22.368; 140.565; 79.600; 34.748 34.762 34.846; 29.286 29.236; 137.308;
34.638; 22.104 22.268; 500.1; 19.704 19.668; 77.630 77.806; 42.302
"""
rise_times = [average(row) for row in rises.split(";")]


class Reading:
    """What the times of one drop tell. Nothing here knows the charge of the electron."""

    def __init__(self, fall_time, rise_times):
        """Drag grows with speed. So charge goes as the speed up plus the speed down.

        That holds whatever the drop weighs and however sticky air is. The smallest jump between two
        charges that follow each other is about one unit. On its own it is not sharp enough to
        count 25 of them, so units up to a tenth off are tried too. The one that leaves all
        charges nearest to whole numbers is kept.
        """
        self.fall_time = fall_time
        self.pulls = [distance / fall_time + distance / rise for rise in rise_times]
        self.jumps = [abs(a - b) for a, b in pairwise(self.pulls)]
        smallest = min(self.jumps)
        sizes = [simulation.middle(pull / smallest).value for pull in self.pulls]

        def counted(tenths_of_percent):
            """The charges, in a unit this many tenths of a percent above the
            smallest jump."""
            return [size / (1 + exact(tenths_of_percent) / 1000) for size in sizes]

        best = min(range(-100, 101), key=lambda n: sum((x - round(x)) ** 2 for x in counted(n)))
        self.counts = [round(x) for x in counted(best)]
        self.unit = sum(self.pulls) / sum(self.counts)

    @property
    def misses(self):
        """How far each charge is from a whole number of units."""
        return [
            abs(pull / self.unit - count_)
            for pull, count_ in zip(self.pulls, self.counts, strict=True)
        ]

    def radius(self, viscosity):
        """The size of the drop, from how fast it falls: its weight in air is equal to the drag."""
        speed = distance / self.fall_time
        slips = viscous_flow.slip(path_over_radius)
        return sqrt(9 * viscosity * speed / (2 * gravity * (oil - air) * slips))

    def charge(self, viscosity):
        """The charge of one unit: the field lifts it as hard as air drags at its share of speed."""
        drag = viscous_flow.slow_drag(viscosity, self.radius(viscosity), self.unit)
        return drag / viscous_flow.slip(path_over_radius) / field


# Millikan's drop, read with the viscosity he used, and with the better one.
drop = Reading(fall_time, rise_times)
first, better = drop.charge(millikan_viscosity), drop.charge(better_viscosity)

# A drop made here. It is as large as his, in the same air and field.
size, sticky, room = quantity("2.76 um"), quantity("1.83e-5 Pa s"), quantity("296 K")

# The drag on it for each m/s, as air slips past, and its weight less what the
# air carries.
drag_per_speed = middle(
    viscous_flow.slow_drag(sticky, size, quantity("1 m/s"))
    / quantity("1 m/s")
    / viscous_flow.slip(path_over_radius)
)
pulled_down = middle((oil - air) * 4 * pi / 3 * size**3 * gravity)

# How far it trembles in each tick of 0.1 s, as molecules of air hit it.
tick = quantity("0.1 s")
trembling = middle(sqrt(diffusion.mean_square(diffusion.spread_rate(room, drag_per_speed), tick)))
unsteady = quantity("0.035 s")  # Of the hand on the clock.


def trip(force, dice):
    """Let the drop move between the two lines, tick by tick, and stop the clock."""
    # Each tick it moves on at its steady speed, plus a tremble of chance.
    steady = middle(abs(force) / drag_per_speed) * tick
    place, ticks = 0 * distance, 0
    while place < distance:
        last = steady + trembling * dice.scatter()
        place, ticks = place + last, ticks + 1

    # The clock stops where it crossed the line, between two ticks, and the hand
    # adds its error.
    return (ticks - (place - distance) / last) * tick + unsteady * dice.scatter()


def watch(charge_steps, dice):
    """Watch a made drop for as long as Millikan did, and give what the times tell."""
    falls = [trip(pulled_down, dice) for _ in range(23)]
    rises = [trip(charge_ * field - pulled_down, dice) for charge_ in charge_steps]
    return Reading(sum(falls) / 23, rises)


def whole_charges(unit_charge, dice):
    """Charges that the drop has in turn, after catching or losing a few units each time."""
    number, found = 18, []
    for _ in range(13):
        # Catch or lose 1 to 7 units at once, and stay from 16 to 26 units.
        step = (1 + dice.below(7)) * (1 if dice.below(2) else -1)
        number = number + step if 16 <= number + step <= 26 else number - step
        number = min(max(number, 16), 26)
        found.append(number * unit_charge)
    return found


def made(unit_charge, seed):
    """Run the experiment in a world where this is the smallest charge."""
    dice = simulation.Dice(seed)
    return watch(whole_charges(unit_charge, dice), dice)


# Three drops with the charge of our world, and one where it is 2.1e-19 C.
ours = [made(middle(constants.elementary_charge), seed) for seed in (1, 2, 3)]
heavier = made(quantity("2.1e-19 C"), seed=4)

# And one whose charges have any size, from 16 to 26 times 1.6e-19 C.
_dice = simulation.Dice(5)
smooth = watch([(16 + 10 * _dice.share()) * quantity("1.6e-19 C") for _ in range(13)], _dice)


@theorem
def charge_comes_in_whole_numbers():
    """From speeds alone. All 13 charges are within a tenth of a whole number of units.

    For numbers picked at random that has a chance of 0.2^13, or one in a billion.
    """
    return len(drop.misses) == 13 and all(miss < exact("0.1") for miss in drop.misses)


@theorem
def the_drop_carried_the_numbers_of_charges_that_millikan_counted():
    """Each time, it counts as many charges on drop 6 as Millikan did."""
    return drop.counts == [18, 24, 17, 18, 21, 22, 17, 21, 24, 16, 25, 18, 20]


@theorem
def each_change_is_a_whole_number_too():
    """It caught or lost from 1 to 9 at once, and never a part of one."""
    steps = [jump / drop.unit for jump in drop.jumps]
    return all(abs(step - round(step.value)) < exact("0.1") for step in steps) and (
        {round(step.value) for step in steps} <= set(range(1, 10))
    )


@theorem
def a_drop_reaches_its_speed_at_once():
    """Followed from rest, it is within a millionth of its final speed after 2 milliseconds."""
    # The mass of the drop that is made here.
    weighs = oil * 4 * pi / 3 * size**3

    def rule(state):
        """How fast the speed changes: the pull less the drag, over the mass."""
        return ((pulled_down - drag_per_speed * state[0]) / weighs,)

    # Follow it from rest, for 100 steps of 20 microseconds.
    speeds = simulation.follow(rule, (quantity("0 m/s"),), quantity("20 us"), 100)
    return abs(speeds[-1][0] / (pulled_down / drag_per_speed) - 1) < exact("1e-6")


@theorem
def the_analysis_finds_the_charge_that_was_put_in():
    """In three runs with our charge, and in one with a charge that nature does not have."""
    true = constants.elementary_charge
    return all(abs(run.charge(sticky) / true - 1) < exact("0.01") for run in ours) and abs(
        heavier.charge(sticky) / quantity("2.1e-19 C") - 1
    ) < exact("0.01")


@theorem
def it_would_notice_if_charge_were_smooth():
    """With charges of any size, some are far from every whole number."""
    return any(miss > exact("0.2") for miss in smooth.misses)


@theorem
def the_drop_hangs_in_balance():
    """The weight, less what the air carries, is the drag. The drop is 5.5 micrometres wide."""
    radius, slips = drop.radius(millikan_viscosity), viscous_flow.slip(path_over_radius)
    volume = 4 * pi / 3 * radius**3
    lift = oil * volume * gravity - (
        viscous_flow.slow_drag(millikan_viscosity, radius, distance / fall_time) / slips
    )
    return fluids.buoyancy(lift, air, volume, gravity) and (
        quantity("5.5 um") < 2 * radius < quantity("5.6 um")
    )


@theorem
def millikan_found_1_592e_19_coulombs():
    """He printed 4.774e-10 in older units, which is this number."""
    return abs(first - quantity("1.592e-19 C")) < quantity("0.002e-19 C")


@theorem
def his_error_was_the_viscosity_of_air():
    """It was 0.33% low, which makes the charge 0.5% low, as it counts to the power 3/2.

    The charge known today lies within the error that the better viscosity leaves. If that
    viscosity is taken as it stands, what is left is 0.14%.
    """
    true, as_it_stands = constants.elementary_charge, drop.charge(quantity("1.83006e-5 Pa s"))
    return (
        agrees(better, true)
        and exact("0.006") < 1 - first / true < exact("0.007")
        and abs(as_it_stands / true - 1) < exact("0.002")
    )


# Prints:
#
#     numbers of charges: [18, 24, 17, 18, 21, 22, 17, 21, 24, 16, 25, 18, 20]
#     with the viscosity of 1913: 1.592e-19 C
#     with a better one:          1.600e-19 C
#     today:                      1.602e-19 C
#     a drop made here:           1.599e-19 C
#     a drop made here:           1.600e-19 C
#     a drop made here:           1.600e-19 C
#     made with 2.1e-19 C:        2.098e-19 C
#
@main
def read_the_charge_off_the_drops():
    """Print the charge from Millikan's drop, and from the drops made here."""
    print(f"numbers of charges: {drop.counts}")
    print(f"with the viscosity of 1913: {float(first.value):.3e} C")
    print(f"with a better one:          {float(better.value):.3e} C")
    print(f"today:                      {float(constants.elementary_charge.value):.3e} C")
    for run in ours:
        print(f"a drop made here:           {float(run.charge(sticky).value):.3e} C")
    print(f"made with 2.1e-19 C:        {float(heavier.charge(sticky).value):.3e} C")
