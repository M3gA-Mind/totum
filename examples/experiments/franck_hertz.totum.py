"""Atoms take energy in lumps, even from electrons (Franck and Hertz, 1914).

Electrons fly through mercury vapour. Up to 4.9 volts they bounce off the atoms and lose nothing.
At 4.9 volts they suddenly lose everything, and the vapour starts to glow in one ultraviolet line.
Bohr had said a few months before that atoms have steps of energy, and here was one.

The tube is built here: a hot wire, 4 cm of thin mercury vapour, a wire mesh, and a plate behind it
that holds back slow electrons with half a volt. Electrons go through it one by one, from atom to
atom, and the current is the number that reach the plate. Left out is that a higher voltage also
draws more electrons from the wire, which makes the real curve climb between its falls.
"""

from itertools import pairwise

# The library's constants, the hydrogen atom, light, repeatable chance, and the
# isotopes.
constants = use("constants")
hydrogen = use("hydrogen")
light = use("light")
simulation = use("simulation")
isotope = use("isotopes").isotope

# The charge of one electron. Through one volt, an electron gains e times a volt
# of energy.
e = constants.elementary_charge

# Both numbers are from their papers (Verh. Dtsch. Phys. Ges. 16, 457 and 512). They said that the
# voltage was good to 0.1 V, which is taken as the whole error and not as a standard one.
low, high = quantity("4.8 V"), quantity("5.0 V")
line = quantity("253.6 nm")

# The energy of one photon of that line: what an atom takes from an electron in
# one lump.
step = light.photon_energy(line)


# The tube. Electrons fly about 0.5 mm between two atoms. Most hits only turn them aside, as an atom
# weighs 370,000 times as much, so they lose nothing. But with enough energy, about 1 hit in 5
# makes the atom take its step. Where an electron is tells how much energy the field has given it.
# So only the way ahead is followed, and not the zigzag, which only makes it wait.
tube, flight = quantity("40 mm"), quantity("0.5 mm")
takes_it = exact("0.2")
hops = (tube / flight).value  # Flights on the way, on average.
volt = quantity("1 V")
need = simulation.middle(step / (e * volt)).value  # The step of an atom, in volts.


def send(volts, dice, waits):
    """Send one electron through the tube. Give its energy at the end, and how many atoms lit."""
    way, energy, taken = exact(0), dice.share() / 4, 0  # The hot wire gives it a little at first.
    while True:
        # The way on to the next atom is drawn by chance.
        further = waits[dice.below(len(waits))]

        # If it is past the plate, the field gives it the volts of the rest of
        # the way.
        if way + further >= 1:
            return energy + volts * (1 - way), taken

        # Otherwise the field gives it energy for the way it went, and the atom
        # may take a step.
        way += further
        energy += volts * further
        if energy >= need and dice.happens(takes_it):
            energy, taken = energy - need, taken + 1


# Chance that can be repeated: one seed gives the same electrons every time.
dice = simulation.Dice(1914)

# Flights of random length, as a share of the tube.
waits = [simulation.middle(-log(dice.share()) / hops).value for _ in range(512)]

# The voltages tried, from 0.5 V to 15.8 V in steps of 0.3 V, and the electrons
# sent at each.
settings = [exact(tenth) / 10 for tenth in range(5, 160, 3)]
electrons = 250


def current(volts):
    """The share of the electrons that can still climb half a volt and reach the plate."""
    ends = [send(volts, dice, waits)[0] for _ in range(electrons)]
    return exact(sum(1 for energy in ends if energy > exact("1/2"))) / electrons


# The current at each voltage, and how many atoms 50 electrons light at 4, 6,
# and 11 V.
curve = {volts: current(volts) for volts in settings}
lit = {volts: sum(send(volts, dice, waits)[1] for _ in range(50)) for volts in (4, 6, 11)}


def dips(curve):
    """The voltages with the least current, between one rise and the next.

    A dip counts if luck cannot make it: it is 5 times as deep as the share of this many
    electrons can scatter.
    """
    # By chance, a share of n electrons strays by up to about 1 / (2 sqrt(n)).
    volts, luck = list(curve), 1 / (2 * sqrt(electrons)).value

    # A dip is deep, and the lowest of the 6 settings on each side.
    return [
        here
        for k, here in enumerate(volts)
        if 1 - curve[here] > 5 * luck
        and curve[here] == min(curve[v] for v in volts[max(0, k - 6) : k + 7])
    ]


@theorem
def the_lost_energy_is_the_energy_of_the_light():
    """Volts and wavelengths have nothing to do with each other, unless light comes in lumps."""
    return low * e < step < high * e


@theorem
def this_measures_the_planck_constant():
    """Energy times wavelength over the speed of light. They got within 2%, as here."""
    # The Planck constant must lie between what the two ends of their voltage
    # give.
    least, most = (volts * e * line / constants.speed_of_light for volts in (low, high))
    return least < constants.planck < most and most / least < exact("1.05")


@theorem
def the_current_falls_again_and_again():
    """Three times up to 15.8 V, about 4.9 V apart. The tube was told of one step, not of three."""
    low_points = dips(curve)
    gaps = [b - a for a, b in pairwise(low_points)]
    return len(low_points) == 3 and all(abs(gap - need) < exact("0.6") for gap in gaps)


@theorem
def below_the_step_nothing_is_lost_and_nothing_glows():
    """At 4 V every electron arrives. From 4.9 V on atoms take energy, and give it back as light."""
    below = [share for volts, share in curve.items() if 1 < volts < exact("4.5")]
    return all(share == 1 for share in below) and lit[4] == 0 < lit[6] < lit[11]


@theorem
def hydrogen_would_need_more_than_twice_as_much():
    """Its first step is 10.2 eV, from the energy levels that Bohr could compute."""
    atom = isotope(H, 1)
    first = light.photon_energy(hydrogen.wavelength(2, 1, atom))
    return quantity("10.1 eV") < first < quantity("10.3 eV") and first > 2 * step


# Prints:
#
#     one step: 4.888966815 eV
#       0.5 V  ##################################################
#       0.8 V  ##################################################
#       1.1 V  ##################################################
#       1.4 V  ##################################################
#       1.7 V  ##################################################
#       2.0 V  ##################################################
#       2.3 V  ##################################################
#       2.6 V  ##################################################
#       2.9 V  ##################################################
#       3.2 V  ##################################################
#       3.5 V  ##################################################
#       3.8 V  ##################################################
#       4.1 V  ##################################################
#       4.4 V  ##################################################
#       4.7 V  #################################################
#       5.0 V  #######################
#       5.3 V  ######################################
#       5.6 V  ##################################################
#       5.9 V  ##################################################
#       6.2 V  ##################################################
#       6.5 V  ##################################################
#       6.8 V  ##################################################
#       7.1 V  ##################################################
#       7.4 V  ##################################################
#       7.7 V  ##################################################
#       8.0 V  ##################################################
#       8.3 V  ##################################################
#       8.6 V  ##################################################
#       8.9 V  ##################################################
#       9.2 V  ##################################################
#       9.5 V  ##################################################
#       9.8 V  ##########################################
#      10.1 V  #################################
#      10.4 V  ##################################################
#      10.7 V  ##################################################
#      11.0 V  ##################################################
#      11.3 V  ##################################################
#      11.6 V  ##################################################
#      11.9 V  ##################################################
#      12.2 V  ##################################################
#      12.5 V  ##################################################
#      12.8 V  ##################################################
#      13.1 V  ##################################################
#      13.4 V  ##################################################
#      13.7 V  ##################################################
#      14.0 V  ##################################################
#      14.3 V  ##################################################
#      14.6 V  ################################################
#      14.9 V  ###################################
#      15.2 V  ##################################################
#      15.5 V  ##################################################
#      15.8 V  ##################################################
#
@main
def raise_the_voltage():
    """Print the energy of one step, then the current at each voltage."""
    print(f"one step: {step.show('eV')}")
    for volts, share in curve.items():
        print(f"{float(volts):5.1f} V  {'#' * round(share * 50)}")
