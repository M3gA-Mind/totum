"""Electrons bounce off a crystal like waves (Davisson and Germer, 1927).

De Broglie said in 1924 that everything that moves is a wave, with the Planck constant over the
momentum as its length. Davisson and Germer shot slow electrons at a crystal of nickel. They came
off in sharp beams, where the waves from neighbouring rows of atoms are in step (Phys. Rev. 30, 705;
Proc. Natl. Acad. Sci. 14, 317, 1928).

The crystal is built here from its rows and layers of atoms. Every electron takes the paths over all
of them at once. The gun and the detector are then turned through the same voltages and angles, and
electrons are fired one by one.
"""

# Library programs: waves of matter, crystals, adding amplitudes, and tools to
# simulate.
calculus = use("calculus")
constants = use("constants")
matter_waves = use("matter_waves")
optics = use("optics")
simulation = use("simulation")
solids = use("solids")
superposition = use("superposition")
electron = use("particles").electron

# Nickel: a cube with 4 atoms that repeats every 0.3524 nm, as X-rays show. The surface cuts off a
# corner of the cube, and the rows of atoms on it are sqrt(6) / 4 of the edge apart.
edge = quantity("352.4 pm")
rows = edge * sqrt(6) / 4


def length(volts):
    """The wavelength of electrons that fell through this voltage, from their momentum."""
    return matter_waves.wavelength_at_energy(electron.mass, volts * quantity("1 eV"))


def in_step(angle, order=1, angle_in=0):
    """The wavelength that would be in step at this angle, from the crystal alone."""
    # Waves from neighbouring rows are in step when their paths differ by whole
    # wavelengths: the spacing times the change in the sine of the angle is the
    # order times the wavelength.
    turn = pi / 180
    return rows * abs(sin(exact(angle) * turn) - sin(exact(angle_in) * turn)) / order


# Volts and degrees of the beams that are due to the top layer of atoms alone (1927, table II).
surface_beams = [(32, 85), (33, 80), (35, 75), (36, 70), (exact("38.5"), 65), (exact("42.5"), 60)]


# The crystal, as electrons see it. They come straight down. Each layer lies 1 / sqrt(3) of the edge
# below the last, and its rows are shifted by a third of their distance. On one side of the
# crystal that makes a path shorter, and on the other side longer.
deep = edge / sqrt(3)

# Inside the metal electrons are faster, as if they had fallen through some more volts. This number
# is put in by hand, to place the beam on the first side at 54 V. All else then follows.
pulled_in = 13

# An electron that goes one layer deeper and comes back has this amplitude left. It loses energy
# after some 0.5 nm in a metal, and then is not counted.
left_over = exact("0.6")


def from_rows(volts, angle, count_=20):
    """The share that all rows of one layer send this way: 1 if every path is in step."""
    wave, slant = length(volts), sin(exact(angle) * pi / 180)

    # The path from row k is k times the spacing times the sine longer than that
    # from the first.
    paths = [matter_waves.path_amplitude(k * rows * slant, wave) for k in range(count_)]
    return simulation.middle(superposition.chance(paths) / count_**2)


def from_layers(volts, angle, side, count_=6):
    """How strongly the layers together send electrons this way, against the top one alone."""
    # Inside the metal the wave is shorter, so it goes back out more steeply, as
    # light bends in glass. `steep` is the cosine of its angle inside.
    outside, inside = length(volts), length(volts + pulled_in)
    slant = sin(exact(angle) * pi / 180)
    steep = sqrt(1 - (slant * inside / outside) ** 2)

    # Down one layer and out again, in wavelengths, less what the shift of the rows saves.
    extra = deep * (1 + steep) / inside - side * rows * slant / outside / 3

    # Each layer deeper adds `extra` to the path, and keeps less of the
    # amplitude.
    paths = [
        left_over**k * matter_waves.path_amplitude(k * extra * outside, outside)
        for k in range(count_)
    ]
    return simulation.middle(superposition.chance(paths))


def strength(volts, angle, side):
    """What the detector finds at this angle, for one setting of the gun."""
    return from_rows(volts, angle) * from_layers(volts, angle, side)


def strongest(volts, side):
    """Turn the detector by half degrees, and give the strongest beam away from the mirror beam."""
    angles = [exact(half) / 2 for half in range(60, 160)]
    return max((strength(volts, angle, side), angle) for angle in angles)


# Turn the gun from 38 to 86 V, 4 V at a time, and find the strongest beam on
# each side.
gun = range(38, 90, 4)
beams = {side: {volts: strongest(volts, side) for volts in gun} for side in (1, -1)}


def best(side):
    """The voltage and angle at which the beam is strongest."""
    volts = max(gun, key=lambda v: beams[side][v])
    return volts, beams[side][volts][1]


# Fire electrons one by one, at 54 V. Each arrives at one angle only.
degrees = range(30, 80)
pattern = {angle: strength(54, angle, 1) for angle in degrees}
dice = simulation.Dice(1927)
chances, arrived = simulation.piled(pattern), dict.fromkeys(degrees, 0)
for _ in range(2000):
    arrived[dice.pick(chances)] += 1


@theorem
def the_beam_is_strongest_near_54_volts_and_50_degrees():
    """The voltage was set by hand, within a step of 4 V. The angle was not, and is 1 degree off."""
    volts, angle = best(1)
    return abs(volts - 54) <= 4 and abs(angle - 50) <= 2


@theorem
def on_the_other_side_it_needs_a_higher_voltage():
    """They found 65 V and 44 degrees there. Nothing was adjusted for it, and it fits to 6 V."""
    volts, angle = best(-1)
    return volts > best(1)[0] and abs(volts - 65) <= 6 and abs(angle - 44) <= 2


@theorem
def electrons_land_one_by_one_and_make_the_beam():
    """Most of 2000 land within 3 degrees of the peak, though each was fired alone."""
    top = max(arrived, key=arrived.__getitem__)
    near = sum(n for angle, n in arrived.items() if abs(angle - top) <= 3)
    return abs(top - 50) <= 2 and near > 1500


@theorem
def the_rows_of_atoms_are_where_the_weight_of_nickel_puts_them():
    """The density of 8.908 g/cm^3 gives the same cube, so the spacing does not rest on waves."""
    found = solids.crystal_density(molecule(Ni), solids.face_centred, edge)
    return abs(found / quantity("8.908 g/cm^3") - 1) < exact("0.003") and (
        abs(rows - quantity("215 pm")) < quantity("1 pm")
    )


@theorem
def the_famous_beam_at_54_volts_and_50_degrees_fits():
    """167 pm from the speed of the electrons, and 165 pm from the crystal."""
    moving, seen = length(54), in_step(50)
    return abs(moving - quantity("167 pm")) < quantity("1 pm") and abs(
        seen - quantity("165 pm")
    ) < quantity("1 pm")


@theorem
def the_beam_moves_with_the_voltage_as_waves_must():
    """Six beams, from 32 to 42.5 volts, all within 1.1%."""
    return all(
        abs(in_step(angle) / length(volts) - 1) < exact("0.011") for volts, angle in surface_beams
    )


@theorem
def two_careful_beams_of_1928_fit_to_one_percent():
    """One is of second order, and for the other the electrons came in at 44.5 degrees."""
    second = in_step(exact("62.8"), order=2), length(165)
    tilted = in_step(exact("11.9"), angle_in=exact("44.5")), length(130)
    return all(abs(seen / moving - 1) < exact("0.01") for seen, moving in (second, tilted))


@theorem
def the_planck_constant_can_be_read_off_the_crystal():
    """Turned around, each beam gives it as wavelength times momentum. The mean is 0.7% low."""
    found = [in_step(angle) * constants.planck / length(volts) for volts, angle in surface_beams]
    return abs(sum(found) / len(found) / constants.planck - 1) < exact("0.01")


@theorem
def fifty_rows_make_a_sharp_beam():
    """Add one amplitude for each row. Five degrees off the beam, next to nothing is left."""
    wave = length(54)

    def strength(sine):
        """The share that 50 rows send at this sine: 1 if all are in step."""
        paths = [matter_waves.path_amplitude(k * rows * sine, wave) for k in range(50)]
        return superposition.chance(paths) / 50**2

    # The first beam is where the sine of the angle is the wavelength over the
    # spacing.
    peak = wave / rows
    beam = calculus.arctangent(peak / sqrt(1 - peak**2))
    return (
        agrees(strength(peak), 1)
        and optics.grating(1, wave, rows, beam)
        and strength(sin(beam - pi / 36)) < exact("0.01")
    )


# Prints:
#
#     54.0 V at 50 degrees: 167 pm moving, 165 pm in step
#     32.0 V at 85 degrees: 217 pm moving, 215 pm in step
#     33.0 V at 80 degrees: 213 pm moving, 213 pm in step
#     35.0 V at 75 degrees: 207 pm moving, 208 pm in step
#     36.0 V at 70 degrees: 204 pm moving, 203 pm in step
#     38.5 V at 65 degrees: 198 pm moving, 196 pm in step
#     42.5 V at 60 degrees: 188 pm moving, 187 pm in step
#     2000 electrons at 54 V, by angle:
#       42
#       43
#       44
#       45  #
#       46  #
#       47
#       48  ###
#       49  #####################
#       50  ##############################################
#       51  #################################################
#       52  ################################
#       53  ########
#       54
#       55
#       56  #
#       57
#       58
#       59
#     strongest beam at 54 V, 50.5 degrees. They saw it at 54 V, 50 degrees
#     strongest beam at 70 V, 43.0 degrees. They saw it at 65 V, 44 degrees
#
@main
def turn_the_detector():
    """Print two wavelengths for each beam that was seen.

    One is from the speed of the electrons, and one from the crystal. Then
    the electrons fired one by one, and where the strongest beams come out.
    """
    for volts, angle in [(54, 50), *surface_beams]:
        moving, seen = (float(x.value * 10**12) for x in (length(volts), in_step(angle)))
        print(
            f"{float(volts):4} V at {angle} degrees: {moving:.0f} pm moving, {seen:.0f} pm in step"
        )
    print("2000 electrons at 54 V, by angle:")
    for angle in range(42, 60):
        print(f"  {angle}  {'#' * (arrived[angle] // 12)}")
    for side, seen in ((1, "54 V, 50 degrees"), (-1, "65 V, 44 degrees")):
        volts, angle = best(side)
        print(f"strongest beam at {volts} V, {float(angle)} degrees. They saw it at {seen}")
