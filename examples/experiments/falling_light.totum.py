"""Light that falls down a tower gains energy (Pound and Rebka, 1960).

Clocks deeper in gravity run slower. So light sent down a tower should arrive with a slightly
higher pitch than light made there. Over 22.5 m the change is 2.5 parts in 10^15. Iron nuclei give
off and take in gamma rays with a pitch that sharp, and by moving the source slowly Pound and Rebka,
and then Pound and Snider, could measure it (Phys. Rev. 140, B788, 1965).

The experiment is also run here. Iron at one end of the tower gives off rays, iron at the other end
takes them in if the pitch is right, and the source is moved slowly towards and away. Only
what gets through is counted, with the luck that counting has, and the change of pitch is found
from the difference. Nothing but the counts goes into the answer.
"""

# The laws it builds on, and the Earth.
source("pound-snider-1965", "Pound and Snider 1965", year=1965)

constants = use("constants")
curved = use("curved_spacetime")
light = use("light")
mechanics = use("mechanics")
noise = use("noise")
relativity = use("relativity")
simulation = use("simulation")
earth = use("orbits").earth

# The height of the tower, and the energy of the gamma ray of iron-57.
c = constants.speed_of_light
tower = quantity("22.5 m")
gamma_ray = quantity("14.4 keV")

# The bottom and the top of the tower, from the middle of the Earth.
ground, top = earth.radius, earth.radius + tower

# Light keeps the number of waves it was sent with. It is the clocks beside it that differ.
gain = curved.clock_rate(earth.pull, top) / curved.clock_rate(earth.pull, ground) - 1

# The measurement, against which twice `gain` is the prediction.
# Up and down were compared, which doubles the effect. The result was 0.9990 times 4.905e-15, with
# an error of 0.0076 from counting and up to 0.010 from everything else: 0.0126 together.
both_ways = measured("0.9990(126)", "pound-snider-1965") * exact("4.905e-15")


# The line of iron-57. Its state lives for 98.3 ns (half-life), and what lives shortly has no sharp
# energy. The iron that takes the rays in is as unsharp as the iron that gives them off.
half_life = quantity("98.3 ns")
unsharp = simulation.middle(2 * constants.reduced_planck * log(2) / half_life / gamma_ray).value
deepest = exact("0.3")  # The share of rays that is taken in when the pitch is just right.


def gets_through(off_pitch):
    """The share of the rays that passes the iron, when their pitch is off by this share."""
    return 1 - deepest / (1 + (2 * off_pitch / unsharp) ** 2)


def count_rays(off_pitch, sent, dice):
    """Send many rays, and count those that arrive. Luck moves a count by about its root."""
    expected = sent * gets_through(off_pitch)
    return expected + simulation.middle(noise.spread_of_counts(expected)).value * dice.scatter()


def measure(true_change, dice, sent=10**9):
    """Find a change of pitch by moving the source to either side of the line in turn."""
    side = unsharp / 4  # Here the count changes fastest, and the source moves at 0.05 mm/s.

    # Count with the source moved to either side of the line. A change of pitch
    # makes one side pass more rays than the other.
    towards, away = (count_rays(sign * side + true_change, sent, dice) for sign in (1, -1))
    lopsided = (towards - away) / (towards + away)

    # How lopsided the counts are for a small known change is found by trying one.
    trial = unsharp / 1000
    known = gets_through(side + trial) - gets_through(side - trial)
    return lopsided * trial * (gets_through(side + trial) + gets_through(side - trial)) / known


# Forty runs down the tower against up it, and forty on level ground, where
# nothing changes.
dice = simulation.Dice(1960)
change = simulation.middle(gain).value
runs = [measure(change, dice) - measure(-change, dice) for _ in range(40)]  # Down, less up.
counted, chance = simulation.average(runs)
level, level_chance = simulation.average(measure(exact(0), dice) for _ in range(40))


@theorem
def the_change_is_far_smaller_than_the_line_is_wide():
    """By about 260 times. That is why it took so many rays, and such a sharp line."""
    return 200 < unsharp / change < 300


@theorem
def counting_rays_finds_the_change():
    """Up against down in the tower, as they did, from nothing but counts."""
    return abs(counted - 2 * change) < 4 * chance and chance < 2 * change / 100


@theorem
def on_level_ground_the_counts_show_nothing():
    """With no change of pitch, the counts find no more than luck can make."""
    return abs(level) < 4 * level_chance


@theorem
def the_measured_change_is_the_one_from_curved_spacetime():
    """To 4% at the edge of the error, which is taken as three times the standard one."""
    return agrees(both_ways, 2 * gain) and abs(both_ways / (2 * gain) - 1) < exact("0.04")


@theorem
def no_change_at_all_is_ruled_out():
    """The measurement is over 70 of its errors away from zero."""
    return not agrees(both_ways, 0) and both_ways > 70 * exact("0.0126") * exact("4.905e-15")


@theorem
def it_also_follows_from_energy_and_mass():
    """Light with energy E has the mass E / c^2, and falling gives that mass more energy.

    If light gained nothing, one could turn it into matter at the bottom, lift that, and get energy
    out of nowhere.
    """
    # The mass of the ray, its weight at the ground, and the work that gravity
    # does on it down the tower.
    mass_ = gamma_ray / c**2
    weight = mass_ * earth.pull / ground**2
    return abs(mechanics.work(weight, tower) / (gamma_ray * gain) - 1) < exact("1e-5")


@theorem
def moving_the_source_at_under_a_micrometre_a_second_undoes_it():
    """This is how it was measured: the Doppler shift cancels what gravity adds."""
    # The speed whose Doppler shift equals the gain, and the pitch of the ray.
    speed = gain * c
    pitch = gamma_ray / constants.planck
    heard = relativity.doppler(pitch * (1 + gain), speed)
    return quantity("0.7 um/s") < speed < quantity("0.8 um/s") and (
        abs(heard / pitch - 1) < gain / 10**6
    )


# Prints:
#
#     change over the tower: 2.453e-15
#     measured, both ways:   4.900095e-15 ± 1.9e-16
#     computed, both ways:   4.906e-15
#     wavelength of the ray: 86.1 pm
#     counted here:          4.904e-15 +- 7e-18
#
@main
def count_the_rays():
    """Print the change of pitch: computed, measured, and counted here."""
    print(f"change over the tower: {float(gain.value):.3e}")
    print(f"measured, both ways:   {both_ways}")
    print(f"computed, both ways:   {float(2 * gain.value):.3e}")
    print(
        f"wavelength of the ray: {float((constants.planck * c / gamma_ray).value * 10**12):.1f} pm"
    )
    print(f"counted here:          {float(counted):.3e} +- {float(chance.value):.0e}")
