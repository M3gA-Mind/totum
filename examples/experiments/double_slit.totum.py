"""The double slit, one electron at a time.

It follows a real experiment: Bach, Pope, Liou, and Batelaan, "Controlled double-slit electron
diffraction", New J. Phys. 15, 033018 (2013). Each electron is alone in the machine and lands
in one spot. Stripes appear only after many of them.

The program knows no formula for stripes. It adds an amplitude for every path through the
slits, as `superposition` and `matter_waves` say. The beam here is ideal, so its stripes are
sharper than the measured ones, whose visibility was about 0.82 at best. Between clear stripes and
none lies everything that `decoherence` describes, and one such case is shown too.
"""

# The laws this experiment builds on.
decoherence = use("decoherence")
electron_mass = use("particles").electron.mass
matter_waves = use("matter_waves")
probability = use("probability")
superposition = use("superposition")

# The machine: electrons with 600 eV of energy of motion, two slits 62.3 nm wide
# whose centres are 272.6 nm apart, and a screen 240 mm behind them. The
# wavelength of each electron follows from its energy (de Broglie).
energy = quantity("600 eV")
slit_width, slit_gap = quantity("62.3 nm"), quantity("272.6 nm")
screen_distance = quantity("240 mm")
wavelength = matter_waves.wavelength_at_energy(electron_mass, energy)


def through(slit, spot):
    """The amplitude to reach a spot on the screen through one slit: -1 is left, 1 is right."""
    centre = slit * slit_gap / 2
    return matter_waves.opening_amplitude(
        centre, slit_width, spot, screen_distance, wavelength, strips=24
    )


# Watch 320 micrometres of the screen, in steps of 4.
spots = [position * quantity("4 um") for position in range(-40, 41)]

# For each spot, the amplitude to reach it through the left slit, and through
# the right one.
paths = {spot: (through(-1, spot), through(1, spot)) for spot in spots}


def pattern(chance):
    """The chance of each spot, for an electron that lands somewhere in view."""
    found = {spot: chance(ways) for spot, ways in paths.items()}
    total = sum(found.values())
    return {spot: size / total for spot, size in found.items()}


# Four runs: nothing records which slit, something surely does, something does
# half the time, and only the left slit is open.
both_open = pattern(superposition.chance)
path_recorded = pattern(superposition.chance_if_recorded)
half_recorded = pattern(lambda ways: decoherence.chance(ways, exact("1/2")))
left_only = pattern(lambda ways: ways[0].probability)

# The bright middle, a dark stripe beside it, and the next bright stripe.
middle = spots[40]
dark, bright = spots[40 + 5], spots[40 + 11]  # 20 and 44 micrometres from the middle


@theorem
def the_wavelength_is_the_one_in_the_paper():
    """The paper gives 50.07 +- 0.13 pm."""
    # De Broglie's prediction, from the energy alone, against the wavelength the
    # paper gives.
    return abs(wavelength - quantity("50.07 pm")) < quantity("0.13 pm")


@theorem
def stripes_are_about_44_micrometres_apart():
    """Of all the spots between 30 and 60 micrometres out, the one at 44 is the brightest."""
    nearby = [s for s in spots if quantity("30 um") < s < quantity("60 um")]
    return all(both_open[s] < both_open[bright] for s in nearby if s != bright)


@theorem
def opening_a_second_slit_darkens_some_spots():
    """With one slit open, electrons do arrive there. With two, almost none do."""
    one, two = paths[dark][0].probability, superposition.chance(paths[dark])
    return two < one / 4


@theorem
def two_slits_are_not_the_sum_of_one_and_one():
    """In the middle, twice as many electrons arrive as both slits bring on their own."""
    ways = paths[middle]
    return agrees(superposition.chance(ways), 2 * superposition.chance_if_recorded(ways))


@theorem
def recording_the_slit_removes_the_stripes():
    """If anything records the path, the dark spot is nearly as bright as its neighbours."""
    return path_recorded[dark] > path_recorded[middle] * exact("0.95") and (
        both_open[dark] < both_open[middle] / 10
    )


@theorem
def half_a_record_leaves_stripes_that_are_less_clear():
    """The dark spot fills up halfway to what it is when the path is surely known."""

    def clear(chances):
        """How clear the stripes are, from the middle spot and the dark one."""
        return decoherence.visibility(chances[middle], chances[dark])

    return clear(both_open) > clear(half_recorded) + exact("0.3") and (
        clear(half_recorded) > clear(path_recorded) + exact("0.3")
    )


@theorem
def every_electron_lands_somewhere():
    """In each run, the chances of all the spots in view add up to one."""
    return all(
        probability.chances_add_to_one(chances)
        for chances in (both_open, half_recorded, path_recorded, left_only)
    )


def draw(title, chances, electrons, seed):
    """Fire electrons one by one, and draw where they landed."""
    # Each electron lands at random, as likely at a spot as its chance there.
    # Count each spot.
    landed = sample(chances, electrons, seed)
    counts = [landed.count(spot) for spot in spots]

    # A chart six rows high: a spot gets a # in a row if its count reaches that
    # height.
    print(f"{title}, {electrons} electrons")
    for level in range(6, 0, -1):
        print("  " + "".join("#" if 6 * c > (level - 1) * max(counts) else " " for c in counts))
    print("  " + "-" * len(spots))


# Prints:
#
#     Both slits open, 20 electrons
#                                                 #         ##
#                                                 #         ##
#                                                 #         ##
#               #       # ##        ###     ## ## ##      # ##       #
#               #       # ##        ###     ## ## ##      # ##       #
#               #       # ##        ###     ## ## ##      # ##       #
#       ---------------------------------------------------------------------------------
#     Both slits open, 3000 electrons
#                                               ##
#                                    #         ###         #
#                                   ####      #####       ####
#                        ###       ######    #######    ######        ##
#                       ######    #######   ########    #######    ######
#          ######### ###########################################  ########## ########
#       ---------------------------------------------------------------------------------
#     Both slits open, path half recorded, 3000 electrons
#                                               ##
#                                    ##       ####        ##
#                                  #####      ######      ####
#                        ####      #######  #########  ########      # ##
#                       ##################################################     #
#        ##############################################################################
#       ---------------------------------------------------------------------------------
#     Both slits open, path recorded, 3000 electrons
#                                          ###  ####      #
#                                  ### ################# ### # #
#                            # ## ############################### #
#                       # ############################################ ###
#                # ######################################################### ###
#       ################################################################################
#       ---------------------------------------------------------------------------------
#
@main
def fire_electrons_at_two_slits():
    """Draw the landings, with the path unknown, half known, or known."""
    draw("Both slits open", both_open, 20, seed=1)
    draw("Both slits open", both_open, 3000, seed=1)
    draw("Both slits open, path half recorded", half_recorded, 3000, seed=1)
    draw("Both slits open, path recorded", path_recorded, 3000, seed=1)
