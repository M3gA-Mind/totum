"""Electrons notice a magnet that they never touch (Tonomura and others, 1986).

A magnetic field is hidden inside a ring. One part of an electron's wave goes through the hole, and
the other goes around outside. Neither meets any field, so no force acts. Still the stripes that
the two make together are shifted, as Aharonov and Bohm had said in 1959.

To be sure that no field leaks out, Tonomura's group closed the ring into niobium and cooled it. A
superconductor keeps fields in, and it only holds whole steps of flux, of h / 2e. So the stripes may
shift by nothing or by half of their spacing, and by nothing in between. That is what they saw.
The numbers are from Phys. Rev. Lett. 56, 792 and Phys. Rev. A 34, 815 (1986).
"""

# Library programs: constants of nature, the phase a field gives a wave, and
# superconductors.
source("osakabe-1986", "Osakabe and others, Phys. Rev. A 34, 815 (1986)", year=1986)

constants = use("constants")
geometric_phase = use("geometric_phase")
superconductivity = use("superconductivity")

# The charge of an electron, the Planck constant, and the step of flux a
# superconductor holds.
e, h = constants.elementary_charge, constants.planck
step = superconductivity.flux_quantum

# Where the measured field comes from.
source = "osakabe-1986"

# The magnet in the ring is 1 um wide and 20 nm thick, and its field was 0.95 T when warm. The paper
# gives no errors for these. One in the last digit is assumed for the field, and the size is taken
# as given, so the flux is better known here than it was.
warm_flux = measured("0.95(1) T", source) * quantity("1 um") * quantity("20 nm")


def shift(flux):
    """How far the stripes move, as a share of their spacing, from the phase between both ways."""
    return geometric_phase.hidden_phase(e, flux) / (2 * pi)


def brightness(flux, place):
    """How bright it is at a place, counted in stripes, if both ways are as strong."""
    # Add the two waves: 1 for one way, and a turn of the phase for the other.
    # In step, it is 1.
    return (1 + phase(2 * pi * (place + shift(flux)))).probability / 4


@theorem
def the_way_does_not_matter_but_the_flux_does():
    """Any loop through the hole has the same phase, and a loop that misses the ring has none.

    This takes one step of flux, at 0, and corners in any unit of length. Seen from close
    by, the part of the ring that the two ways enclose is a long thin magnet.
    """
    # Three square loops: one close around the hole, one wider, and one beside
    # the ring.
    near = [(exact(x), exact(y)) for x, y in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
    wide = [(5 * x, 2 * y) for x, y in near]
    missed = [(x + 4, y) for x, y in near]
    return all(
        geometric_phase.only_the_flux_inside_counts(way, step, rounds)
        for way, rounds in ((near, 1), (wide, 1), (missed, 0))
    )


@theorem
def a_cold_ring_moves_the_stripes_by_half_or_not_at_all():
    """An odd number of steps makes bright stripes dark, and an even number changes nothing."""
    # In the middle of a bright stripe, 1 is bright and 0 is dark.
    middle_ = exact(0)
    return all(agrees(brightness(n * step, middle_), int(n % 2 == 0)) for n in range(12))


@theorem
def half_a_shift_shows_that_charges_pair_up():
    """If niobium held whole steps of h / e, as for single electrons, no shift could ever be seen.

    So one picture showed two things: the hidden field acts, and superconductors use pairs.
    """
    # A step of h / e turns the phase by a whole turn, so the stripes would not
    # move.
    alone = h / e
    return all(agrees(brightness(n * alone, exact(0)), 1) for n in range(6)) and agrees(
        alone, 2 * step
    )


@theorem
def a_leak_cannot_explain_it():
    """Shifts of one half were seen, and what leaked out is ten times too little for that.

    The paper puts the leak below h / 20e just above the temperature where niobium lets go, and far
    below h / 200e in the cold. This takes the larger one, and adds nothing to what the paper says.
    """
    # The most that the paper says can leak out.
    most = h / (20 * e)
    return abs(shift(step) - 1 / 2) < exact("1e-9") and shift(most) < shift(step) / 9


@theorem
def the_shift_follows_the_flux_when_it_is_not_held():
    """The paper says that the ring holds "approximately 5" h / e when warm. Its size gives 4.6.

    Both come from the size and the field of the magnet, so this only checks that they mean the
    same. With the error assumed for the field it is 4.4 to 4.8, which is about 5. Cooling to 15 K
    makes the magnet 5% stronger. So the stripes should move by 0.23 of their spacing. The paper
    says a quarter.
    """
    # The shift when warm, in stripes. Cooling adds 5% to it, which is a fifth
    # to a quarter more.
    held = shift(warm_flux)
    return exact("4.4") < held < exact("4.8") and 1 / 5 < held * exact("0.05") < 1 / 4


# Prints:
#
#     0 steps of flux
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#       hole    ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#     1 steps of flux
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#       hole      .:*###*:.   .:*###*:.   .:*###*:.   .:*###*:.
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#     2 steps of flux
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#       hole    ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#     3 steps of flux
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#       hole      .:*###*:.   .:*###*:.   .:*###*:.   .:*###*:.
#       outside ##*:.   .:*###*:.   .:*###*:.   .:*###*:.   .:*#
#
@main
def look_through_the_hole():
    """Draw the stripes beside the ring and behind it, for 0 to 3 steps."""
    # Marks for how bright a place is, from a space for dark to # for bright.
    marks = " .:*#"
    for steps in (0, 1, 2, 3):
        # 48 places, 12 to a stripe, outside the ring (no flux) and behind the
        # hole.
        outside, inside = (
            "".join(
                marks[round(float(brightness(flux, exact(k) / 12).value) * 4)] for k in range(48)
            )
            for flux in (0 * step, steps * step)
        )
        print(f"{steps} steps of flux")
        for name, line in (("outside", outside), ("hole", inside), ("outside", outside)):
            print(f"  {name:8}{line}")
