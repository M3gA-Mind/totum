"""Weighing the Earth in a shed, with lead balls on a wire (Cavendish, 1798).

Two small balls hang from a wire at the ends of a long arm. Two heavy ones are brought near, and
their gravity turns the arm by a few millimetres. How stiff the wire is follows from how slowly the
arm swings. So the pull of the lead is known, and with it the strength of gravity and the mass of
the Earth. All 29 results are here (Phil. Trans. R. Soc. 88, 469).

The instrument is also built here, and left to swing: an arm on a wire, pulled by the wire and by
two balls of lead, followed second by second while the balls are moved from one side to the other.
It is read as Cavendish read his, by the points where the arm turns back.

They also hold a slip: Cavendish gives 5.48 as the mean, but his own numbers give 5.448.
"""

from totum import *

constants = use("constants")
mechanics = use("mechanics")
orbits = use("orbits")
oscillations = use("oscillations")
simulation = use("simulation")

inch, grain = quantity("2.54 cm"), quantity("64.79891 mg")
water = quantity("1 g/cm^3")

lead_ball, small_ball = 2_439_000 * grain, 11_262 * grain
arm, pointer = exact("36.65") * inch, exact("38.3") * inch  # Lengths from the wire.
apart = exact("8.85") * inch  # From the middle of a lead ball to the middle of a small one.

# His own corrections. The arm itself is slow to move, which is like 398 grains more on each ball.
moving = small_ball + 398 * grain
# The lead ball did not stand quite opposite the small one. It also pulls at the arm, and at the
# ball at the other end, and the rods that carry it pull too.
aim, extra_pull = exact("0.9779"), exact("0.9983") + exact("0.0139") + exact("0.0077")

# How far the pointer moved, in divisions of a twentieth of an inch; the time of one swing, in
# minutes and seconds; and the density of the Earth in the last column of his table (water is 1).
# In the first rows the balls came from the middle. In those marked * they went from one side to the
# other, which moves the arm twice as far.
table = """
13.42 14:55 5.5;  13.17 14:55 5.61; 14.69 14:42 4.88; 14.14 14:42 5.07; 13.56 14:39 5.26;
13.28 14:54 5.55; 2.95 6:54 5.36;  6.18* 7:01 5.29;  5.92* 7:03 5.58;  5.9* 7:05 5.65;
5.98* 7:05 5.57;  2.9 6:57 5.53;   5.71* 6:57 5.62;  3.03 6:57 5.29;   5.9* 6:57 5.44;
3.00 6:57 5.34;   5.54* 6:57 5.79; 6.32* 6:58 5.1;   6.15* 6:59 5.27;  6.07* 7:01 5.39;
6.09* 7:03 5.42;  6.12* 7:06 5.47; 5.97* 7:07 5.63;  6.27* 7:06 5.34;  6.13* 7:06 5.46;
6.34* 7:07 5.3;   6.1* 7:16 5.75;  5.78* 7:02 5.68;  5.64* 7:03 5.85
"""


def read(row):
    """The divisions moved from the middle, the time of one swing, and the printed density."""
    moved, time, density = row.split()
    minutes, seconds = time.split(":")
    half = 2 if moved.endswith("*") else 1
    swing = (60 * exact(minutes) + exact(seconds)) * quantity("1 s")
    return exact(moved.rstrip("*")) / half, swing, exact(density)


runs = [read(row) for row in table.split(";")]


def stiffness(swing):
    """The force for each length that a ball is moved aside, from the time of one swing.

    `oscillations` gives the time there and back, so a swing to one side is half of it.
    """
    trial = quantity("1 N/m")
    return trial * (oscillations.spring_period(moving, trial) / (2 * swing)) ** 2


def gravity_constant(divisions, swing):
    """The strength of gravity: the pull on a small ball, against what the law of Newton needs."""
    aside = divisions * inch / 20 * arm / pointer
    pull = stiffness(swing) * aside / (aim * extra_pull)
    newton = mechanics.gravity(lead_ball, small_ball, apart) / constants.gravitational
    return pull / newton


def earth_density(strength):
    """The density of the Earth, if it pulls at its surface as it does."""
    radius = 41_800_000 * 12 * inch / 2  # The size that Cavendish used.
    # A pendulum that takes one second for each swing was 39.14 inches long in London.
    surface = exact("39.14") * inch * pi**2 / quantity("1 s^2")
    return surface / (strength * 4 * pi / 3 * radius)


strengths = [gravity_constant(divisions, swing) for divisions, swing, _ in runs]
densities = [earth_density(strength) / water for strength in strengths]
printed = [density for *_, density in runs]
strength = sum(strengths) / len(strengths)
mean_density = sum(printed) / len(printed)
spread = sqrt(sum((x - mean_density) ** 2 for x in printed) / (len(printed) - 1))


# The instrument, left to swing. The wire is as stiff as it must be for a swing of 7 minutes.
free_swing = quantity("423 s")
wire = simulation.middle(stiffness(free_swing))
attraction = simulation.middle(constants.gravitational * lead_ball * small_ball * aim * extra_pull)
second = quantity("1 s")


def swing_from(place, side, minutes):
    """The place of a small ball at every 2 seconds, with the lead on one side (1 or -1).

    Two things pull at it: the wire, more the further it is turned, and the lead, more the nearer
    it is. Air takes a little from each swing.
    """
    loss = moving / quantity("2 h")

    def rule(state):
        where, speed = state
        lead = side * attraction / (apart - side * where) ** 2
        return speed, (lead - wire * where - loss * speed) / moving

    start = (place, 0 * place / second)
    return [state[0] for state in simulation.follow(rule, start, 2 * second, 30 * minutes)]


def turning_points(places):
    """Where the arm turns back, and when, as somebody sees who watches the pointer."""
    return [
        (2 * second * i, places[i])
        for i in range(1, len(places) - 1)
        if (places[i] - places[i - 1]) * (places[i + 1] - places[i]) <= 0 * places[0] ** 2
    ]


def resting_place(turns):
    """The point about which the arm swings, from three turns in a row, as he worked it out."""
    (_, a), (_, b), (_, c) = turns[:3]
    return (a + 2 * b + c) / 4


at_first = turning_points(swing_from(0 * apart, -1, 40))
then = turning_points(swing_from(resting_place(at_first), 1, 40))
seen_motion = (resting_place(then) - resting_place(at_first)) * pointer / arm / (inch / 20)
seen_swing = (then[3][0] - then[0][0]) / 3
found_here = gravity_constant(seen_motion / 2, seen_swing)


@theorem
def the_swinging_arm_moves_as_far_as_his_did():
    """By about 6 twentieths of an inch when the lead goes round, with gravity as known today."""
    his = [2 * divisions for divisions, swing, _ in runs if swing < 600 * second]
    return min(his) < seen_motion < max(his) and quantity("6.9 min") < seen_swing < quantity(
        "7.3 min"
    )


@theorem
def his_way_of_reading_it_gives_gravity_back():
    """To 2%, which is what he left out for small swings: the lead pulls harder when nearer."""
    return abs(found_here / constants.gravitational - 1) < exact("0.02")


@theorem
def his_29_densities_follow_from_what_he_saw():
    """Newton and the swings give each number in his last column, to 1%."""
    return len(runs) == 29 and all(
        abs(found / density - 1) < exact("0.01")
        for found, density in zip(densities, printed, strict=True)
    )


@theorem
def the_strength_of_gravity_comes_out_within_two_percent():
    """It took about a century to do much better."""
    return abs(strength / constants.gravitational - 1) < exact("0.02")


@theorem
def the_earth_is_about_5_and_a_half_times_as_dense_as_water():
    """Today it is 5.513. His mean is off by less than twice what chance explains."""
    earth = orbits.earth
    today = earth.pull / constants.gravitational / (4 * pi / 3 * quantity("6371.0 km") ** 3) / water
    chance = spread / sqrt(len(printed))
    return abs(today - exact("5.513")) < exact("0.002") and (abs(mean_density - today) < 2 * chance)


@theorem
def cavendish_made_a_slip_in_his_mean():
    """He wrote 5.48. Reading 4.88 as 5.88 in the third run would explain it."""
    misread = mean_density + exact("1") / 29
    return round(mean_density * 1000) == 5448 and round(misread * 100) == 548


@theorem
def the_pull_was_fifty_million_times_weaker_than_the_weight():
    pull = mechanics.gravity(lead_ball, small_ball, apart)
    weight = small_ball * constants.standard_gravity
    return quantity("0.1 uN") < pull < quantity("0.2 uN") and weight > 4 * 10**7 * pull


# Prints:
#
#     strength of gravity: 6.750e-11 m^3 kg^-1 s^-2
#     mass of the Earth:   5.90e+24 kg
#     density:             5.448 times that of water
#     built here: the arm moves 6.21 divisions, and one swing takes
#     7.18 minutes, so gravity is 6.667e-11
#
@main
def weigh_the_earth():
    mass_of_earth = constants.standard_gravity * quantity("6371 km") ** 2 / strength
    print(f"strength of gravity: {float(strength.value):.3e} m^3 kg^-1 s^-2")
    print(f"mass of the Earth:   {float(mass_of_earth.value):.2e} kg")
    print(f"density:             {float(mean_density):.3f} times that of water")
    print(
        f"built here: the arm moves {float(seen_motion.value):.2f} divisions, and one swing takes"
    )
    print(f"{float(seen_swing.to('min')):.2f} minutes, so gravity is {float(found_here.value):.3e}")
