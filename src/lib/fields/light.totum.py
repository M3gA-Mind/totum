"""Light and the energy it carries."""

_constants = use("constants")
_electromagnetism = use("electromagnetism")
_matter_waves = use("matter_waves")

# The energy that frees an electron from a metal, from Wikipedia, "Work function". It varies
# with how the surface was made.
caesium_hold, platinum_hold = quantity("1.95 eV"), quantity("5.12 eV")


def _positive_wave(wavelength, frequency):
    """A vacuum wave has positive wavelength and frequency."""
    return wavelength > 0 * wavelength and frequency > 0 * frequency


@law(
    when=_positive_wave,
    source="OpenStax, University Physics Volume 2, §16.2, Plane Electromagnetic Waves",
)
def wave_speed(wavelength, frequency):
    """In a vacuum, wavelength times frequency is the speed of light."""
    return wavelength * frequency == _constants.speed_of_light


def photon_energy(wavelength):
    """The energy of one photon (Planck and Einstein)."""
    return _constants.planck * _constants.speed_of_light / wavelength


def matter_wavelength(momentum):
    """The wavelength of a moving particle (de Broglie)."""
    return _matter_waves.wavelength(momentum)


def photon_momentum(wavelength):
    """The momentum of one photon."""
    return _constants.planck / wavelength


def threshold(hold):
    """The longest wavelength that can free electrons from a metal."""
    return _constants.planck * _constants.speed_of_light / hold


def _above_threshold(_electron_energy, wavelength, hold):
    """One photon has enough energy to free an electron from a metal with positive work function."""
    return wavelength > 0 * wavelength and hold > 0 * hold and photon_energy(wavelength) >= hold


def freed_electron_energy(wavelength, hold):
    """The most energy that a freed electron can carry. `hold` is the metal's work function."""
    left = photon_energy(wavelength) - hold
    if left < 0 * left:
        raise ChemError("these photons carry too little energy to free any electrons")
    return left


@law(
    when=_above_threshold,
    source="OpenStax, University Physics Volume 3, §6.2, Photoelectric Effect",
)
def photoelectric(electron_energy, wavelength, hold):
    """One photon frees one electron, and what is left of its energy moves the electron.

    Brighter light frees more electrons, but not faster ones. This suits ordinary light: very
    strong lasers can free an electron with several photons at once.
    """
    return agrees(electron_energy, freed_electron_energy(wavelength, hold))


_metre = quantity("1 m")
_metre_wave_frequency = _constants.speed_of_light / _metre


@theorem
def a_metre_wave():
    """A wave of light 1 m long passes 299,792,458 times a second.

    That is the speed of light in metres per second. It is exact, because it
    defines the metre.
    """
    return wave_speed(_metre, _metre_wave_frequency)


@theorem
def the_vacuum_wave_law_takes_positive_wavelengths_and_frequencies():
    """A vacuum wave needs both a positive wavelength and positive frequency."""
    return wave_speed.applies(_metre, _metre_wave_frequency) and not (
        wave_speed.applies(0 * _metre, _metre_wave_frequency)
        or wave_speed.applies(_metre, 0 * _metre_wave_frequency)
    )


@theorem
def the_single_photon_law_checks_its_threshold():
    """A photon at threshold can free an electron; one below it cannot."""
    return photoelectric.applies(
        quantity("0 eV"), threshold(caesium_hold), caesium_hold
    ) and not photoelectric.applies(quantity("0 eV"), 2 * threshold(caesium_hold), caesium_hold)


@theorem
def green_light_carries_about_2_3_electronvolts():
    """One photon of green light, 532 nm long, carries about 2.33 eV.

    An electronvolt is the energy one electron gains by crossing one volt.
    """
    return abs(photon_energy(quantity("532 nm")) - quantity("2.33 eV")) < quantity("0.01 eV")


@theorem
def light_can_break_a_chlorine_molecule():
    """The bond in Cl2 takes about 243 kJ/mol, which light of 450 nm carries."""
    # A mole of photons, 6.022e23 of them, against a mole of bonds.
    per_mole = photon_energy(quantity("450 nm")) * _constants.avogadro
    return per_mole > quantity("243 kJ/mol")


@theorem
def violet_light_frees_electrons_from_caesium_but_not_from_platinum():
    """Violet light frees electrons from caesium, but not from platinum.

    Caesium holds its electrons loosely, and platinum tightly. A photon of
    400 nm carries about 3.1 eV: more than caesium's 1.95 eV, less than
    platinum's 5.12.
    """
    violet = quantity("400 nm")
    return photoelectric(photon_energy(violet) - caesium_hold, violet, caesium_hold) and (
        # The longest wavelength each metal answers: platinum's is shorter than
        # 400 nm, and caesium's longer.
        threshold(platinum_hold) < violet < threshold(caesium_hold)
    )


@theorem
def photons_push_as_hard_as_waves():
    """Count the photons in a wave of `electromagnetism`, and add up their momentum."""
    wavelength = quantity("500 nm")
    wave = _electromagnetism.plane_wave(quantity("100 V/m"), wavelength)
    carried = _electromagnetism.intensity(wave)

    # Power per area over the energy of one photon is how many photons arrive
    # per area and second. Each brings a momentum of h over its wavelength.
    photons = carried / photon_energy(wavelength)
    return _electromagnetism.wave_obeys_maxwell(wave) and agrees(
        photons * photon_momentum(wavelength), _electromagnetism.light_pressure(carried)
    )
