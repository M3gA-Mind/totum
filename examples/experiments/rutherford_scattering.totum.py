"""Alpha particles fired at gold: how Rutherford found the nucleus.

In 1909 Geiger and Marsden saw a few alpha particles bounce back from thin metal. Rutherford
saw what it meant: all the positive charge sits in a tiny spot. Here each particle is moved
step by step under the electric force, and the angles are compared with Rutherford's formula.
"""

# Library programs: constants of nature, electric forces, isotopes, and motion.
constants = use("constants")
electrostatics = use("electrostatics")
isotopes = use("isotopes")
mechanics = use("mechanics")

# An alpha particle is the nucleus of helium-4. Each nucleus has the charge of
# its protons.
alpha, gold = isotopes.isotope(He, 4), isotopes.isotope(Au, 197)
charge_alpha = alpha.protons * constants.elementary_charge
charge_gold = gold.protons * constants.elementary_charge

# Each alpha particle starts with 5 MeV of motion, which gives its speed.
energy = quantity("5 MeV")
mass_alpha = alpha.mass
speed = sqrt(2 * energy / mass_alpha)

# Fired straight at the nucleus, it stops where all that energy has turned into
# electric energy.
head_on = electrostatics.closest_approach(charge_alpha, charge_gold, energy)


def fly(miss, steps=600):
    """Fire one particle that would miss the nucleus by a distance, and return its velocity.

    Gold is heavy enough to stay put. Each step uses the force at its middle (leapfrog).
    """
    # Start 60 head-on distances to the left, flying right, for long enough to
    # get as far past.
    x, y = -60 * head_on, miss
    along, across = speed, 0 * speed
    step = 120 * head_on / speed / steps

    # Half a step, a push from the force at the middle, and the other half.
    for _ in range(steps):
        x, y = _tidy(x + along * step / 2), _tidy(y + across * step / 2)
        distance = sqrt(x**2 + y**2)
        push = electrostatics.force(charge_alpha, charge_gold, distance) / mass_alpha
        along = _tidy(along + push * x / distance * step)
        across = _tidy(across + push * y / distance * step)
        x, y = _tidy(x + along * step / 2), _tidy(y + across * step / 2)
    return along, across


def _tidy(q):
    """Keep the middle value only: the steps themselves are a far larger error than rounding."""
    return Quantity(q.value, q.dimension)


def tangent_of_half(miss):
    """Rutherford's formula: the tangent of half the angle."""
    return head_on / (2 * miss)


def tangent_of_half_found(velocity):
    """The same, from the direction in which a particle left."""
    along, across = velocity
    return across / (sqrt(along**2 + across**2) + along)


# Four particles, aimed to miss by a half, one, two, and four times the head-on
# distance.
misses = [head_on * exact(share) for share in ("1/2", "1", "2", "4")]
flights = {miss: fly(miss) for miss in misses}


def chance_beyond_right_angle(thickness):
    """The chance that a thin gold foil throws a particle backwards.

    That takes a miss of less than half the head-on distance, from any of its nuclei.
    """
    # Gold atoms in each volume: the density of gold over the mass of one atom.
    # Each nucleus is a small disc that the particle must hit, of radius half
    # the head-on distance.
    per_volume = quantity("19.3 g cm^-3") / gold.mass
    return per_volume * thickness * pi * (head_on / 2) ** 2


# Fire 100,000 particles at a foil 400 nm thick, with dice that give the same
# throws each run.
foil = quantity("400 nm")
back = chance_beyond_right_angle(foil)
bounced = sample({"back": back, "on": 1 - back}, 100_000, seed=1).count("back")


@theorem
def steps_agree_with_rutherfords_formula():
    """Within 3%, because the flight starts and ends at a finite distance."""
    return all(
        abs(tangent_of_half_found(flight) / tangent_of_half(miss) - 1) < exact("0.03")
        for miss, flight in flights.items()
    )


@theorem
def no_energy_is_lost():
    """Almost all of it is motion again at the end, 60 times further out than it came near."""
    return all(
        abs(mechanics.kinetic_energy(mass_alpha, sqrt(a**2 + b**2)) / energy - 1) < exact("0.02")
        for a, b in flights.values()
    )


@theorem
def a_smeared_out_charge_could_never_do_this():
    """Thomson's atom spreads the charge over the whole atom, about 144 pm from its centre.

    The most energy an alpha particle could gain at its edge is far too small to stop it.
    """
    # The electric energy at the edge of the atom. Inside a ball of even charge,
    # at its centre, it is 3/2 of that, the most there is.
    hill = electrostatics.potential_energy(charge_alpha, charge_gold, quantity("144 pm"))
    return hill * exact("3/2") < energy / 1000


@theorem
def few_bounce_back_but_some_do():
    """About one in 26,000 from a foil 400 nm thick."""
    return 25_000 < 1 / back < 27_000 and 0 < bounced < 15


# Prints:
#
#     aimed straight at gold, it stops 45.5 fm away
#     6 of 100000 alpha particles bounced back
#
@main
def fire_alpha_particles_at_gold():
    """Print how close one comes head on, and how many bounced back."""
    print(f"aimed straight at gold, it stops {float((head_on * 10**15).value):.1f} fm away")
    print(f"{bounced} of 100000 alpha particles bounced back")
