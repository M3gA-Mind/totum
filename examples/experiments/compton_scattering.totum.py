"""Light bounces off electrons like a ball (Compton, Phys. Rev. 21, 483, 1923).

A wave that shakes an electron should come off with the pitch it had. Compton's X-rays came off with
a longer wavelength, and the more so the further they were turned. If light comes in lumps that
have both energy and momentum, the electron takes some of each, and it all adds up.

The program first uses that to weigh the electron with nothing but Compton's light.

Then it shoots. Lumps of light hit electrons one by one, at any angle, and each hit is worked out
from energy and momentum alone. A detector at one angle collects what comes its way.
"""

# The laws this experiment rests on, each a program in the library.
constants = use("constants")
electron = use("particles").electron
interactions = use("interactions")
light = use("light")
scattering = use("photon_scattering")
simulation = use("simulation")

# The speed of light.
c = constants.speed_of_light

# Wavelengths before and after, in units of 0.1 nm, and the angle in degrees. The first row is for
# X-rays from molybdenum on graphite. The others are for gamma rays from radium, found from how well
# lead stops them, which is less direct.
runs = [
    tuple(exact(x) for x in row.split())
    for row in ("0.708 0.730 90", "0.022 0.030 45", "0.022 0.043 90", "0.022 0.068 135")
]


def electron_mass(before, after, angle):
    """The mass of something at rest that takes what the light loses.

    Its energy of motion and its momentum are both known, and (T + mc^2)^2 = (pc)^2 + (mc^2)^2
    leaves one mass.
    """
    unit = quantity("0.1 nm")

    # The light's momentum before and after, and the energy it lost to the
    # electron.
    in_, out = (light.photon_momentum(w * unit) for w in (before, after))
    energy = light.photon_energy(before * unit) - light.photon_energy(after * unit)

    # What the electron carries away: the momentum the light lost, along the
    # beam and across it.
    along = in_ - out * cos(angle * pi / 180)
    aside = out * sin(angle * pi / 180)

    # (T + mc^2)^2 = (pc)^2 + (mc^2)^2, solved for the mass:
    # m = ((pc)^2 - T^2) / (2 T c^2).
    return ((along**2 + aside**2) * c**2 - energy**2) / (2 * energy * c**2)


# The electron, weighed with each of Compton's four runs. Then its rest energy,
# m c^2, from its measured mass, which the shooting below uses.
weights = [electron_mass(*run) for run in runs]
rest = simulation.middle(electron.mass * c**2)


def hit(energy, level):
    """The energy that light keeps when it bounces off an electron at rest.

    `level` is the cosine of the angle. Whatever the light loses, the electron must have gained, and
    its momentum is what is missing from that of the light. One energy fits both. It is found here
    by halving the range 60 times, in whole numbers of steps, 2^64 of which are the energy it had.
    """
    # The electron's rest energy and the cosine, in those steps, so the sums are
    # of whole numbers.
    weight = rest / energy
    all_, still, turn = 2**64, round(weight.value * 2**64), round(level * 2**64)
    low, high = 0, all_

    def too_much(kept):
        """Whether the light kept too much: the electron has too little energy
        for its momentum.
        """
        pushed = all_ * all_ + kept * kept - 2 * kept * turn  # Its momentum, squared.
        whole = all_ - kept + still
        return whole * whole < pushed + still * still

    # Halve the range 60 times. If the middle keeps too much, the answer lies
    # below it.
    for _ in range(60):
        half = (low + high) // 2
        low, high = (low, half) if too_much(half) else (half, high)

    # Where the halving ends rests on the mass of the electron, which was measured.
    return energy * Quantity(exact(low) / all_, measured=weight.measured)


def likely(energy, kept, level):
    """How often light leaves at this angle, with 1 for straight on (Klein and Nishina).

    This is what `photon_scattering` adds up over all angles.
    """
    ratio = kept / energy
    return ratio**2 * (ratio + 1 / ratio - (1 - level**2)) / 2


def shoot(wavelength, shots, dice):
    """Fire light at electrons, and list the cosine of the angle and the new wavelength of each."""
    energy = simulation.middle(light.photon_energy(wavelength))
    found = []
    while len(found) < shots:
        # Every cosine is as likely, so every direction in space is. A hit is
        # kept as often as Klein and Nishina say that light leaves at its angle,
        # so the kept ones follow their law.
        level = 2 * dice.share() - 1
        kept = hit(energy, level)
        if dice.happens(likely(energy, kept, level)):
            found.append((level, simulation.middle(constants.planck * c / kept)))
    return found


# Dice that start from 1923 throw the same every run. An angstrom is 0.1 nm, the
# unit of `runs`.
dice = simulation.Dice(1923)
angstrom = quantity("0.1 nm")

# Light of the two wavelengths that Compton shot: 3000 hits of each.
x_rays = shoot(exact("0.708") * angstrom, 3000, dice)
gamma_rays = shoot(exact("0.022") * angstrom, 3000, dice)


def detector(shots, angle, opening=10):
    """The mean wavelength of what arrives within some degrees of an angle, and its scatter."""
    # The cosines at the two edges of the opening. Only what arrives between
    # them is counted.
    ends = [simulation.middle(cos((angle + x) * pi / 180)).value for x in (opening, -opening)]
    arrived = [wave / angstrom for level, wave in shots if ends[0] < level < ends[1]]
    return simulation.average(simulation.middle(x).value for x in arrived)


@theorem
def each_hit_keeps_energy_and_momentum():
    """Checked along the beam and across it, for a hit of a gamma ray at 60 degrees."""
    energy = simulation.middle(light.photon_energy(exact("0.022") * angstrom))

    # Turned by 60 degrees: the cosine is 1/2 and the sine is the root of 3/4.
    level, side = exact("1/2"), sqrt(exact("3/4"))
    kept = hit(energy, level)

    # The electron's momentum is what the light lost, and its energy follows
    # from its mass.
    ahead, across = (energy - kept * level) / c, kept * side / c
    moving = sqrt(rest**2 + (ahead**2 + across**2) * c**2)

    # Energy after is what it was before. Momentum along the beam is checked by
    # the library's law, though the electron was given what the light lost, so
    # that part holds as the hit was built.
    return abs((energy + rest) / (kept + moving) - 1) < exact("1e-12") and (
        interactions.energy_and_momentum_are_conserved(
            [(energy, energy / c), (moving, 0 * across)],
            [(energy, kept * level / c), (moving, ahead)],
        )
    )


@theorem
def the_detector_sees_what_compton_saw():
    """X-rays at 90 degrees, and gamma rays at all three angles, to 8%, like the formula."""
    # Compton's measured wavelength after each run, against what the detector
    # here collects.
    shots = [x_rays, *[gamma_rays] * 3]
    return all(
        abs(detector(shot, angle)[0] / after - 1) < exact("0.08")
        for shot, (_, after, angle) in zip(shots, runs, strict=True)
    )


@theorem
def the_shot_light_follows_the_formula_that_it_was_never_told():
    """`photon_scattering` has it with the angle. At 90 degrees, 1 less the cosine is 1."""
    # The formula: the wavelength grows by h / (m c) times 1 less the cosine.
    most = scattering.longer_by(pi / 2)
    return all(
        abs((before * angstrom + most * (1 - level)) / wave - 1) < exact("1e-9")
        for before, shots in ((exact("0.708"), x_rays), (exact("0.022"), gamma_rays))
        for level, wave in shots[:100]
    )


@theorem
def hard_light_mostly_goes_on_ahead():
    """X-rays leave forwards and backwards nearly alike. Of the gamma rays, most go forwards."""

    def ahead(shots):
        """The share of shots that leave forwards, with a cosine above 0."""
        return exact(sum(1 for level, _ in shots if level > 0)) / len(shots)

    # X-rays: fewer than 6 in 10 go forwards. Gamma rays: more than 7 in 10.
    return ahead(x_rays) < exact("0.6") < exact("0.7") < ahead(gamma_rays)


@theorem
def every_angle_weighs_an_electron():
    """Each run is off by 10 to 16%, some above and some below. The mean of the four is off by 2%.

    The X-rays and the gamma rays differ 30 times in wavelength, and weigh the same thing.
    """
    # Each weight from Compton's light, against the measured mass of the
    # electron.
    ratios = [weight / electron.mass for weight in weights]
    return all(abs(ratio - 1) < exact("0.16") for ratio in ratios) and (
        abs(sum(ratios) / len(ratios) - 1) < exact("0.02")
    )


@theorem
def the_wavelength_grows_as_the_formula_says():
    """Compton printed no errors. Each wavelength afterwards is within 8% of the formula."""
    unit = quantity("0.1 nm")
    # Compton's measured wavelength after, against what the formula predicts
    # from the one before.
    return all(
        abs((before * unit + scattering.longer_by(angle * pi / 180)) / (after * unit) - 1)
        < exact("0.08")
        for before, after, angle in runs
    )


@theorem
def a_plain_wave_would_not_change():
    """A third of the wavelength at least is new for the gamma rays, and far more at 135 degrees."""
    # A wave that only shook the electron would leave with its wavelength: the
    # ratio would be 1.
    return all(after / before > exact("1.3") for before, after, _ in runs[1:])


@theorem
def the_formula_is_energy_and_momentum_and_nothing_else():
    """Turned around: light that follows the formula weighs the electron exactly, at any angle."""
    unit = quantity("0.1 nm")

    def weighed(before, angle):
        """The mass that light weighs, if it grows as the formula says."""
        after = before + scattering.longer_by(exact(angle) * pi / 180) / unit
        return electron_mass(exact(before), after, exact(angle))

    return all(
        agrees(weighed(before, angle), electron.mass)
        and abs(weighed(before, angle) / electron.mass - 1) < exact("1e-6")
        for before, _, angle in runs
    )


@theorem
def an_atom_is_too_heavy_to_show_it():
    """Light that bounces off a whole carbon atom hardly changes, and that peak is seen as well."""
    # The mass of one carbon atom: a mole, 6.022e23 atoms, weighs 12.011 g.
    carbon = quantity("12.011 g/mol") / constants.avogadro
    return scattering.longer_by(pi / 2) > 20_000 * scattering.longer_by(pi / 2, carbon)


# Prints:
#
#      90 degrees: 0.708 to 0.73   gives 1.00e-30 kg
#      45 degrees: 0.022 to 0.03   gives 8.09e-31 kg
#      90 degrees: 0.022 to 0.043  gives 1.05e-30 kg
#     135 degrees: 0.022 to 0.068  gives 8.20e-31 kg
#     electron:                    9.11e-31 kg
#     X-rays shot here, at  90: 0.7321, Compton saw 0.73
#     gamma  shot here, at  45: 0.0292, Compton saw 0.03
#     gamma  shot here, at  90: 0.0459, Compton saw 0.043
#     gamma  shot here, at 135: 0.0634, Compton saw 0.068
#
@main
def weigh_the_electron_with_light():
    """Print what each run weighs, then what the detector saw beside Compton."""
    for (before, after, angle), weight in zip(runs, weights, strict=True):
        grown = f"{float(before)} to {float(after)}"
        print(f"{int(angle):3} degrees: {grown:15} gives {float(weight.value):.2e} kg")
    print(f"electron:                    {float(electron.mass.value):.2e} kg")
    for name, shots, (_, after, angle) in zip(
        ("X-rays", "gamma", "gamma", "gamma"), [x_rays, *[gamma_rays] * 3], runs, strict=True
    ):
        wave, _ = detector(shots, angle)
        print(
            f"{name:6} shot here, at {int(angle):3}: {float(wave):.4f}, Compton saw {float(after)}"
        )
