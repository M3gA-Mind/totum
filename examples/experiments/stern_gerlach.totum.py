"""The Stern-Gerlach experiment: silver atoms in an uneven magnet take one of two paths.

Stern and Gerlach saw two spots in 1922, where older physics expected a smear. A chain of
magnets shows more: measuring one direction erases what was known about another.
"""

# The laws this experiment builds on.
probability = use("probability")
shells = use("shells")
spin = use("spin")

# Two ways to turn a magnet, as angles in radians: upright, and a quarter turn
# from that.
upright, sideways = 0, pi / 2


def magnet(state, angle, atoms, seed):
    """Send atoms through a magnet turned to an angle, and count which way they go."""
    found = sample(spin.measure(state, angle), atoms, seed)
    return found.count("up"), found.count("down")


# The oven gives atoms with no preferred direction: half are up along any axis. Keep only
# those that the first magnet sends up, and pass them on.
first_up, first_down = magnet(spin.pointing(sideways), upright, 10_000, seed=1)

# Three more magnets: upright again, then sideways, then upright once more for
# those that went right. Each seed fixes the dice, so every run gives the same
# counts.
again_up, again_down = magnet(spin.up, upright, first_up, seed=2)
right, left = magnet(spin.up, sideways, first_up, seed=3)
last_up, last_down = magnet(spin.pointing(sideways), upright, right, seed=4)

# For n fair coin tosses, the spread in the count is sqrt(n) / 2. Allow four times that.


def fair(one, other):
    """Whether two counts look like coin tosses."""
    return (one - other) ** 2 < 16 * (one + other)


@theorem
def silver_has_one_unpaired_electron():
    """It gives the whole atom a spin of one half, and so two paths."""
    return shells.unpaired_electrons(Ag) == 1


@theorem
def a_second_magnet_the_same_way_up_changes_nothing():
    """Every atom that went up goes up again: the first left each surely up."""
    return again_up == first_up and again_down == 0


@theorem
def a_sideways_magnet_splits_them_evenly():
    """Up says nothing about the axis at right angles: half go each way."""
    return fair(right, left)


@theorem
def measuring_sideways_erases_up():
    """Every atom here went up before. After a sideways magnet, half of them go down."""
    return last_down > 0 and fair(last_up, last_down)


@theorem
def chances_add_up_at_any_angle():
    """At any angle of the magnet, an atom surely goes one way or the other."""
    return all(probability.chances_add_to_one(spin.measure(spin.up, a)) for a in (0, 1, 2))


# Prints:
#
#     first magnet, upright: 5028 up, 4972 down
#     the 5028 that went up, upright again: 5028 up, 0 down
#     the same 5028, sideways: 2587 right, 2441 left
#     the 2587 that went right, upright: 1262 up, 1325 down
#
@main
def send_silver_through_magnets():
    """Print how many atoms each of the four magnets sends each way."""
    print(f"first magnet, upright: {first_up} up, {first_down} down")
    print(f"the {first_up} that went up, upright again: {again_up} up, {again_down} down")
    print(f"the same {first_up}, sideways: {right} right, {left} left")
    print(f"the {right} that went right, upright: {last_up} up, {last_down} down")
