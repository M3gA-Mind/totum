"""E = mc^2, from the argument of Einstein and from three experiments.

Einstein's paper of September 1905 (Annalen der Physik 18, 639) is three pages long. A body sends
out two equal flashes of light, in opposite directions. Someone who moves past sees one flash
gain energy and the other lose some, and finds that the body must have lost mass. The first part
below repeats this.

An argument is not a test. The sharpest test so far weighs atoms that catch a neutron, and
measures the light that they give off. Masses come from atoms circling in a magnet, and energies
from wavelengths, so neither number was worked out from the other.

Both experiments are also played out here, one nucleus at a time. The flashes leave in any
direction, the atom is kicked, and the next flash comes from a moving atom. Then what is left is
weighed.
"""

# The laws this experiment builds on.
source("dewey-2006", "Dewey et al. 2006", year=2006)
source("rainville-2005", "Rainville et al. 2005", year=2005)
source("smith-1939", "Smith 1939", year=1939)

calculus = use("calculus")
constants = use("constants")
binding = use("binding")
isotope = use("isotopes").isotope
light = use("light")
mechanics = use("mechanics")
relativity = use("relativity")
simulation = use("simulation")
sun = use("orbits").sun

# The speed of light and Planck's constant.
c, h = constants.speed_of_light, constants.planck

# The argument. Two flashes with this much energy in all leave a body at rest. They push equally
# hard in opposite directions, so it stays at rest.
flashes = quantity("1 J")


def seen_in_passing(speed):
    """The energy of both flashes for someone who moves along their line (the Doppler shift)."""
    # The flash ahead is seen with more energy, and the one behind with less, by
    # these factors.
    share = speed / c
    ahead = calculus.root((1 + share) / (1 - share))
    behind = calculus.root((1 - share) / (1 + share))
    return flashes / 2 * (ahead + behind)


def lost_motion(speed):
    """The energy of motion that the body lost, for someone who sees it pass at this speed.

    Its speed has not changed. But in passing the flashes have more energy than at rest, and
    only the energy of motion of the body can have paid for that.
    """
    return seen_in_passing(speed) - flashes


# Slow bodies have the energy m v^2 / 2, so the second slope at rest is the mass.
lost_mass = calculus.slope(lost_motion, quantity("0 m/s"), times=2)


@theorem
def light_has_the_doppler_shift_of_relativity():
    """One J of light arrives as the same share of a J that its frequency does."""
    # At 3/5 of the speed of light: the shifts of a frequency of 1 Hz, seen from
    # both sides.
    speed, one = c * exact("3/5"), quantity("1 Hz")
    both = relativity.doppler(one, speed) + relativity.doppler(one, -speed)
    return agrees(both / one / 2, seen_in_passing(speed) / flashes)


@theorem
def a_body_that_gives_off_energy_loses_the_mass_e_over_c_squared():
    """This is the formula, and here it is exact: there is no error bound on either side."""
    return lost_mass == flashes / c**2


@theorem
def it_is_the_mass_of_newton_that_goes():
    """At 100 km/s the old formula with the lost mass gives what the flashes took away."""
    speed = quantity("100 km/s")
    newton = mechanics.kinetic_energy(lost_mass, speed)
    return abs(lost_motion(speed) / newton - 1) < exact("1e-6")


# The test. A silicon or sulfur nucleus catches a neutron and gives off light in steps. Hydrogen
# does the same, and subtracting it removes the neutron, which is too slippery to weigh.
# Wavelengths: Dewey et al., Phys. Rev. C 73, 044303 (2006), table 7, as measured. Masses: the
# same paper, table 9, from Rainville et al., Nature 438, 1096 (2005).
# Dewey et al. 2006, table 7


def energy_given_off(wavelengths, atom):
    """The energy of the light, and of the kick that each flash gives to the atom.

    The kick is tiny, and follows from the momentum of light alone, without E = mc^2.
    """
    waves = [measured(f"{text}e-12 m", "dewey-2006") for text in wavelengths]
    return sum(
        light.photon_energy(w) + light.photon_momentum(w) ** 2 / (2 * atom.mass) for w in waves
    )


# Hydrogen catches a neutron and becomes heavy hydrogen, with one flash. For
# silicon and sulfur: the energy of their flashes, less that of hydrogen, and
# the mass that went, as it was weighed. The two were measured apart. E = mc^2
# is the prediction that they match.
hydrogen = energy_given_off(["0.557671328(99)"], isotope(H, 2))
caught = {
    "silicon": (
        energy_given_off(["0.35034013(15)", "0.25128808(21)"], isotope(Si, 29)) - hydrogen,
        measured("0.00670861569(47)", "rainville-2005") * constants.dalton,
    ),
    "sulfur": (
        energy_given_off(["1.47429265(47)", "0.52103883(24)", "0.228730944(95)"], isotope(S, 33))
        - hydrogen,
        measured("0.00688901053(50)", "rainville-2005") * constants.dalton,
    ),
}


# The play: dice with a fixed seed, so every run is the same, and energies in
# keV, a thousand electronvolts.
middle = simulation.middle
dice = simulation.Dice(1905)
kev = quantity("1 keV")


def plain(energy):
    """An energy in keV, as a plain number."""
    return middle(energy / kev).value


def give_off(body, rest_flash):
    """Let a body send out a flash in any direction. Its energy in the frame of the body is given.

    `body` is its energy and its momentum times c, along three lines. Both are kept in all.
    Gives the flash as the detector sees it, and the body after it.
    """
    # What the body weighs, times c^2, is sqrt(E^2 - (pc)^2), whatever its
    # speed.
    energy, *push = body
    weight = middle(sqrt(energy**2 - sum(p**2 for p in push))).value

    # The flash leaves in a direction picked at random.
    way = dice.direction()

    # The Doppler shift of a source that moves: energies are as `rest_flash` to the body at rest.
    ahead = energy - sum(p * w for p, w in zip(push, way, strict=True))
    flash = middle(rest_flash * weight / ahead)

    # The body keeps the energy that the flash did not take, and is pushed back
    # by it.
    return flash, (
        energy - flash,
        *(middle(p - flash * w) for p, w in zip(push, way, strict=True)),
    )


def catch_neutrons(atom, flashes, times):
    """Let atoms catch a slow neutron, one by one. Give the energies that the detector saw.

    Also gives what the last atom weighs less than at first, times c^2, and how fast it goes.
    """
    # At first the atom and the neutron are at rest: all they have is what they
    # weigh, times c^2.
    start = plain(atom.mass * c**2 + use("particles").neutron.mass * c**2)
    seen_ = [[] for _ in flashes]

    # Each atom starts at rest, and sends out the flashes in turn, kicked by
    # each one.
    for _ in range(times):
        body = (start, exact(0), exact(0), exact(0))
        for number, energy in enumerate(flashes):
            flash, body = give_off(body, energy)
            seen_[number].append(flash)

    # Weigh the last atom, as above.
    energy, *push = body
    weight = middle(sqrt(energy**2 - sum(p**2 for p in push))).value
    return [simulation.average(x) for x in seen_], start - weight


def flashes_of(wavelengths):
    """The energy of each flash, as the atom that sends it sees it. The kicks come by themselves."""
    return [plain(light.photon_energy(exact(text) * quantity("1e-12 m"))) for text in wavelengths]


# What goes in: the atom before it catches the neutron, and the energy of each
# of its flashes, from the wavelengths above without their errors. Then 200
# atoms of each are played out.
put_in = {
    "hydrogen": (isotope(H, 1), flashes_of(["0.557671328"])),
    "silicon": (isotope(Si, 28), flashes_of(["0.35034013", "0.25128808"])),
    "sulfur": (isotope(S, 32), flashes_of(["1.47429265", "0.52103883", "0.228730944"])),
}
played = {name: catch_neutrons(atom, waves, 200) for name, (atom, waves) in put_in.items()}


def split_lithium(hits, speed_up, dice):
    """Shoot protons at lithium. Both helium nuclei of each hit, as energy and momentum times c.

    Seen by somebody who moves with the whole, they leave in opposite directions, with half of the
    energy each. That is then told as seen in the room.
    """
    # Masses as energies in keV, then the momentum of the proton times c, from
    # its energy of motion.
    proton, target = (middle(isotope(*x).mass * c**2 / kev).value for x in ((H, 1), (Li, 7)))
    helium = middle(isotope(He, 4).mass * c**2 / kev).value
    push = middle(sqrt(speed_up * (speed_up + 2 * proton))).value  # Of the proton, along one line.

    # All the energy there is, what proton and lithium weigh together as one
    # body, and the momentum of each helium nucleus as seen by somebody who
    # moves with the whole.
    total = proton + target + speed_up
    whole = middle(sqrt(total**2 - push**2)).value
    each = middle(sqrt((whole / 2) ** 2 - helium**2)).value

    # For each hit, a direction at random, for one helium nucleus and the
    # opposite for the other. Then both are told as seen in the room, where the
    # whole moves along the first line.
    pairs_ = []
    for _ in range(hits):
        along, *aside = dice.direction()
        pairs_.append(
            [
                (
                    (total * whole / 2 + push * way * each * along) / whole - helium,
                    ((total * way * each * along + push * whole / 2) / whole),
                    *(way * each * x for x in aside),
                )
                for way in (1, -1)
            ]
        )
    return pairs_


tracks = split_lithium(300, exact(500), dice)  # With half a million volts.


@theorem
def what_is_left_weighs_less_by_the_flashes():
    """Weighed after the last flash, against the masses that were measured without any light.

    Silicon less hydrogen, as in the real test. The kicks are in it too.
    """
    # The weight lost in play, less that of hydrogen, against the mass lost as
    # weighed.
    _, base = played["hydrogen"]
    return all(
        abs((played[name][1] - base) * kev / (caught[name][1] * c**2) - 1) < exact("2e-6")
        for name in caught
    )


@theorem
def later_flashes_are_smeared_and_still_right_on_average():
    """The first comes from an atom at rest. It kicks the atom to 1/7600 of the speed of light.

    The second comes from there, in any direction, so it is spread by that share over root 3.
    """
    (first, sure), (second, unsure) = played["silicon"][0]
    given = put_in["silicon"][1]
    kicked = given[0] / plain(isotope(Si, 29).mass * c**2)
    spread = unsure * sqrt(200) / second
    return (
        (first, sure) == (given[0], 0)
        and abs(second - given[1]) < 4 * unsure
        and abs(spread / (kicked / sqrt(3)) - 1) < exact("0.2")
    )


@theorem
def two_tracks_leave_in_opposite_directions():
    """As Cockcroft and Walton saw.

    Both together always have what the masses say and the proton brought. How it is shared depends
    on the direction: each has from 7.8 to 10 MeV.
    """

    def opposite(one, other):
        """Whether two tracks point away from each other."""
        return sum(a * b for a, b in zip(one[1:], other[1:], strict=True)) < 0

    both = [one[0] + other[0] for one, other in tracks]
    masses = [isotope(Li, 7), isotope(H, 1)], [isotope(He, 4)] * 2
    freed = middle(binding.energy_released(*masses))  # The tracks used the middles too.
    return all(
        opposite(*pair) and all(7800 < track[0] < 10_000 for track in pair) for pair in tracks
    ) and all(abs((total - 500) * kev / freed - 1) < exact("1e-6") for total in both)


@theorem
def weighed_atoms_and_measured_light_agree():
    """To within the errors, and those are a few parts in a million."""
    return all(
        agrees(energy, mass_ * c**2) and abs(energy / (mass_ * c**2) - 1) < exact("5e-6")
        for energy, mass_ in caught.values()
    )


@theorem
def no_other_number_would_do():
    """If it were E = mc^2 / 2, or 1.00001 mc^2, the same test would fail."""
    return not any(
        agrees(energy, factor * mass_ * c**2)
        for energy, mass_ in caught.values()
        for factor in (exact("1/2"), exact("1.00001"))
    )


@theorem
def splitting_lithium_agreed_already_in_the_1930s():
    """Cockcroft and Walton split lithium with a proton in 1932, the first time with a machine.

    Two helium nuclei flew apart. Their energy was later measured as 17.28(3) MeV (Smith, Phys.
    Rev. 56, 548, 1939). The masses say 17.35 MeV.

    This is a weaker test than the one above: tables of masses are partly made from the energies
    of reactions, so the two sides are not fully independent.
    """
    seen = measured("17.28(3) MeV", "smith-1939")
    from_mass = binding.energy_released([isotope(Li, 7), isotope(H, 1)], [isotope(He, 4)] * 2)
    return agrees(seen, from_mass) and abs(seen / from_mass - 1) < exact("0.01")


@theorem
def the_sun_gets_lighter_by_four_million_tonnes_a_second():
    """The Sun's light of one second, over c^2, is the mass it loses then."""
    # The Sun's power, 3.828e26 W, as listed in `orbits`: the nominal value of
    # IAU 2015 Resolution B3.
    each_second = sun.brightness * quantity("1 s") / c**2
    return quantity("4.2e9 kg") < each_second < quantity("4.3e9 kg")


# Prints:
#
#     1 J of light takes away 1.112650056e-17 kg
#     silicon: the square root of E / m is 299792321.1 ± 9.4e+02 m/s
#     sulfur: the square root of E / m is 299792485 ± 6.3e+02 m/s
#     the speed of light is      299792458 m/s
#     hydrogen catches a neutron: 2223.2 keV of light, and 2224.6 keV/c^2 gone
#     silicon catches a neutron: 3539.0 and 4933.9 keV of light, and 8473.6 keV/c^2 gone
#     sulfur catches a neutron: 841.0 and 2379.6 and 5420.5 keV of light, and 8641.6 keV/c^2 gone
#
@main
def weigh_light():
    """Print the mass of 1 J of light, the test against c, and the play."""
    # The mass of 1 J of light, then the square root of E / m for each weighed
    # atom, against c.
    print(f"1 J of light takes away {lost_mass.show('kg')}")
    for name, (energy, mass_) in caught.items():
        print(f"{name}: the square root of E / m is {sqrt(energy / mass_).show('m/s')}")
    print(f"the speed of light is      {c.show('m/s')}")

    # Each atom played out: the light the detector saw, and the weight it lost,
    # times c^2.
    for name, (seen_flashes, lost) in played.items():
        flashes_ = " and ".join(f"{float(energy):.1f}" for energy, _ in seen_flashes)
        print(
            f"{name} catches a neutron: {flashes_} keV of light, and {float(lost):.1f} keV/c^2 gone"
        )
