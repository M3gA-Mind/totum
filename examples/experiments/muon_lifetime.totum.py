"""Muons that should not reach the ground, but do, because moving clocks run slow.

It follows Frisch and Smith, "Measurement of the relativistic time dilation using mu-mesons",
Am. J. Phys. 31, 342 (1963). They counted about 563 muons per hour on Mount Washington, 1917 m
up, and about 412 at sea level. The numbers are as given in Wikipedia, "Experimental testing
of time dilation".
"""

# The library's laws of decay and of moving clocks, and the muon with its
# measured lifetime.
decay = use("decay")
muon = use("particles").muon
spacetime = use("spacetime")

# Measured: how far above the sea the first count was made, on Mount Washington.
height = quantity("1917 m")

# They picked muons between 0.9950 and 0.9954 times the speed of light.
speed = exact("0.9952") * use("constants").speed_of_light

# The lifetime in the table is the average life. Half of the muons are gone
# after log 2 times it.
half_life = muon.lifetime * log(2)

# Measured by Frisch and Smith: muons counted in an hour, up on the mountain and
# at sea level.
on_the_mountain, at_sea_level = 563, 412

# The prediction: the fall takes this long on the ground, but only `own_time` on
# the muon's clock, which runs slow by the factor gamma.
fall = height / speed
own_time = fall / spacetime.gamma(speed)


def arrive(time, seed):
    """Send the muons of one hour down, each with its own luck."""
    # Each muon decays by chance. Draw one fate for each of those counted on the
    # mountain.
    chance = decay.chance_to_survive(time, half_life)
    fates = sample({"lands": chance, "decays": 1 - chance}, on_the_mountain, seed)
    return fates.count("lands")


# Two simulations with the same luck: one with the fall timed on the ground, one
# on the muon.
without_relativity, with_relativity = arrive(fall, seed=1), arrive(own_time, seed=1)


@theorem
def without_relativity_hardly_any_would_arrive():
    """Their average life is 2.2 microseconds, and the fall takes 6.4."""
    # Without slow clocks, about 30 would be left, while over 12 times as many
    # were counted.
    expected = on_the_mountain * decay.chance_to_survive(fall, half_life)
    return 29 < expected < 31 and at_sea_level > 12 * expected


@theorem
def with_relativity_the_count_is_about_right():
    """The formula gives 423 for muons that keep their speed. Real ones slow down in the air
    and so live a little less long, and 412 were counted."""
    # Timed on the muon's own clock, the prediction is within 20 of the count.
    expected = on_the_mountain * decay.chance_to_survive(own_time, half_life)
    return 422 < expected < 425 and abs(expected - at_sea_level) < 20


@theorem
def the_muon_sees_a_shorter_mountain():
    """Seen by the muon, its life is ordinary, but the way down is short. Both views agree."""
    # To the muon the mountain is shorter by gamma, and crossing it takes its
    # own time.
    mountain = height / spacetime.gamma(speed)
    return (
        spacetime.length_contraction(mountain, height, speed)
        and spacetime.time_dilation(fall, own_time, speed)
        and agrees(mountain / speed, own_time)
    )


# Prints:
#
#     of 563 muons, 412 were counted at sea level
#     simulated without relativity: 25
#     simulated with relativity:    409
#
@main
def count_muons_at_sea_level():
    """Print the count that was measured beside the two simulated ones."""
    print(f"of {on_the_mountain} muons, {at_sea_level} were counted at sea level")
    print(f"simulated without relativity: {without_relativity}")
    print(f"simulated with relativity:    {with_relativity}")
