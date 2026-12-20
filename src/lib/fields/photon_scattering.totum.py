"""What happens when a photon meets matter: it bounces, it gives up energy, or it vanishes.

Soft light shakes a whole electron and leaves with the same colour. Hard light knocks the
electron away and leaves with less energy. Above twice the energy of an electron's mass it can
turn into an electron and a positron.
"""

use("sources")

_attenuation = use("attenuation")
_calculus = use("calculus")
_constants = use("constants")
_c, _planck = _constants.speed_of_light, _constants.planck
_electrodynamics = use("quantum_electrodynamics")
_interactions = use("interactions")
_light = use("light")
_particles = use("particles")
_relativity = use("relativity")
_electron = _particles.electron

# The rest energy of an electron, its mass times c^2: about 511 keV.
_rest = _electron.mass * _c**2

# The Compton wavelength of the electron, h / (m c). Light that bounces
# straight back off an electron gains twice this.
compton_wavelength = _planck / (_electron.mass * _c)


def longer_by(angle, mass_=_electron.mass):
    """How much the wavelength of light grows when it bounces off a free particle at rest."""
    return _planck / (mass_ * _c) * (1 - cos(angle))


def _light_scattered_by_an_angle(wavelength, after, angle):
    """Both wavelengths are above zero, and the angle is from 0 to a half turn."""
    return wavelength > 0 * wavelength and after > 0 * after and 0 <= angle <= pi


@law(
    when=_light_scattered_by_an_angle,
    source="OpenStax, University Physics Volume 3, §6.3, The Compton Effect",
)
def compton(wavelength, after, angle):
    """The change in wavelength depends on the angle alone, and not on the light (Compton)."""
    return agrees(after - wavelength, longer_by(angle))


def energy_after(energy, angle):
    """The energy that light keeps after bouncing off an electron at rest."""
    return energy / (1 + energy / _rest * (1 - cos(angle)))


def scattering_area(energy):
    """The area within which one electron scatters light (Klein and Nishina, over all angles).

    For very soft light the terms nearly cancel, so `quantum_electrodynamics.thomson_area` is
    the better choice below a hundredth of the electron's rest energy.
    """
    # The energy of the light, in units of the electron's rest energy.
    x = energy / _rest
    if not x > exact("0.01"):
        raise ChemError("use thomson_area for light this soft")
    wide = 1 + 2 * x
    first = (1 + x) / x**2 * (2 * (1 + x) / wide - log(wide) / x)
    return (
        exact("3/4")
        * _electrodynamics.thomson_area
        * (first + log(wide) / (2 * x) - (1 + 3 * x) / wide**2)
    )


def depth(area, per_volume):
    """How far light goes on average before something with this area stops it."""
    return 1 / (area * per_volume)


def share_left(distance, depth_):
    """The share of light that is still on its way after a distance (Beer and Lambert)."""
    return _attenuation.share_left(distance / depth_)


def pair_threshold(target_mass):
    """The least energy at which light can turn into an electron and a positron.

    Something must take up the push, so light alone in empty space never does this. The
    lighter the target, the more energy is wasted on moving it.
    """
    return 2 * _rest * (1 + _electron.mass / target_mass)


def _small(area, size, wavelength, index):
    """The particle is at most a tenth of a wavelength across."""
    return size * 10 <= wavelength


def blue_sky_area(size, wavelength, index):
    """The area within which a small clear sphere scatters light (Rayleigh)."""
    # How strongly the material bends light: zero for an index of 1, as in
    # empty space.
    bend = (index**2 - 1) / (index**2 + 2)
    return 2 * pi**5 / 3 * size**6 / wavelength**4 * bend**2


@law(
    when=_small,
    source=(
        "David Tong, Electromagnetism lecture notes, §6.3.2, Rayleigh Scattering, "
        "https://davidtong.org/teaching/electromagnetism/"
    ),
)
def rayleigh(area, size, wavelength, index):
    """Small things scatter blue light far more than red: it goes as 1 / wavelength^4."""
    return agrees(area, blue_sky_area(size, wavelength, index))


def boosted(energy, gamma):
    """The most energy that a fast electron can give to soft light that it meets head-on."""
    return 4 * gamma**2 * energy


_right_angle = pi / 2


@theorem
def light_gains_2_4_picometres_at_a_right_angle():
    """In 1923 this settled that light comes in lumps that carry momentum."""
    published = measured("2.42631023538(76)e-12 m", "nist-codata-2022")
    molybdenum = quantity("71.1 pm")  # The X-rays that Compton used.
    return agrees(compton_wavelength, published) and compton(
        molybdenum, molybdenum + published, _right_angle
    )


@theorem
def light_scatters_through_an_angle_up_to_a_half_turn():
    """An angle past a half turn, or a wavelength of zero, is refused, and not found to fail."""
    wavelength = quantity("71.1 pm")
    after = wavelength + longer_by(_right_angle)
    return compton.applies(wavelength, after, _right_angle) and not any(
        compton.applies(*case)
        for case in (
            (wavelength, after, 3 * _right_angle),
            (wavelength, after, -_right_angle),
            (0 * wavelength, after, _right_angle),
            (wavelength, 0 * after, _right_angle),
        )
    )


@theorem
def the_change_follows_from_energy_and_momentum():
    """Give the electron what the light loses, and check that its energy and momentum fit."""

    def holds(energy, angle):
        """Whether the electron's energy and momentum then fit its mass."""
        after = energy_after(energy, angle)

        # The momentum that the light gives up, along its first path and across
        # it, goes to the electron, and so does the energy that it loses.
        along = (energy - after * cos(angle)) / _c
        aside = after * sin(angle) / _c
        gained = energy - after + _rest
        momentum = sqrt(along**2 + aside**2)
        return _relativity.energy_momentum(gained, momentum, _electron.mass)

    return all(
        holds(quantity(energy), exact(angle))
        for energy in ("10 keV", "662 keV", "5 MeV")
        for angle in ("1/2", "2")
    )


@theorem
def energy_and_wavelength_tell_the_same_story():
    """The wavelength and the energy give the same light after a bounce.

    Here light of 100 keV bounces through an angle of 2 radians.
    """
    energy = quantity("100 keV")
    before = _planck * _c / energy
    after = before + longer_by(exact(2))
    return agrees(_light.photon_energy(after), energy_after(energy, exact(2)))


@theorem
def light_bounced_straight_back_keeps_at_most_half_an_electron_mass():
    """However hard the gamma ray, the peak seen in detectors stays below 255.5 keV."""
    # Straight back is an angle of pi. The harder the light, the closer it
    # keeps to half of 511 keV.
    kept = [energy_after(quantity(e), pi) for e in ("662 keV", "10 MeV", "10 GeV")]
    return kept[0] < kept[1] < kept[2] < _rest / 2 and kept[2] > _rest * exact("0.4999")


@theorem
def adding_up_every_angle_gives_the_area():
    """Integrate the formula of Klein and Nishina, which `quantum_electrodynamics` derives."""

    def holds(energy):
        """Whether the formula over every angle adds up to `scattering_area`."""
        x = energy / _rest

        def part(cosine):
            """How much light goes to the angle with this cosine, unscaled."""
            # The share of its energy that the light keeps at this angle.
            kept = 1 / (1 + x * (1 - cosine))
            return kept * kept * (kept + 1 / kept - (1 - cosine * cosine))

        whole = _calculus.integral(part, exact(-1), exact(1), pieces=12, order=8)
        return agrees(exact("3/8") * _electrodynamics.thomson_area * whole, scattering_area(energy))

    return holds(quantity("100 keV")) and holds(quantity("662 keV"))


@theorem
def soft_light_sees_the_full_area_and_hard_light_much_less():
    """Light of 6 keV meets 97% of the electron's classical area; 10 MeV, 7%."""
    soft = scattering_area(quantity("6 keV")) / _electrodynamics.thomson_area
    hard = scattering_area(quantity("10 MeV")) / _electrodynamics.thomson_area
    return exact("0.97") < soft < exact("0.98") and exact("0.07") < hard < exact("0.08")


@theorem
def ten_centimetres_of_water_stop_about_half_of_medical_gamma_rays():
    """For the 662 keV light of caesium-137. Water has 10 electrons for each 18 g/mol."""
    # Electrons per volume of water: a gram per cubic centimetre, over 18.015 g
    # per mole of molecules, times 10 electrons in each, times a mole, which is
    # 6.022e23.
    electrons = quantity("1 g/cm^3") / quantity("18.015 g/mol") * 10 * _constants.avogadro

    # On average the light goes 11 to 12 cm, so after 10 cm, 41% to 44% of it
    # is left.
    reach = depth(scattering_area(quantity("661.7 keV")), electrons)
    left = share_left(quantity("10 cm"), reach)
    return quantity("11 cm") < reach < quantity("12 cm") and exact("0.41") < left < exact("0.44")


@theorem
def light_makes_pairs_from_1022_kiloelectronvolts():
    """Near a heavy nucleus. Near another electron it takes twice as much."""
    # A nucleus of 207 g/mol, as heavy as lead, and a lone electron.
    heavy, light_ = (
        pair_threshold(quantity("207 g/mol") / _constants.avogadro),
        pair_threshold(_electron.mass),
    )

    # Charge is kept: a photon has none, and an electron and a positron cancel.
    charges = _interactions.charge_is_conserved(
        [_particles.photon], [_electron, _particles.positron]
    )
    return (
        charges
        and agrees(light_, 4 * _rest)
        and abs(heavy - quantity("1022.0 keV")) < (quantity("0.1 keV"))
    )


@theorem
def the_sky_is_blue():
    """Blue light of 450 nm is scattered 4.4 times as much as red light of 650 nm."""
    # A grain 0.4 nm across, with an index of 1.5. A grain of 1 um is too big
    # for the formula.
    size, index = quantity("0.4 nm"), exact("1.5")
    blue, red = (blue_sky_area(size, quantity(w), index) for w in ("450 nm", "650 nm"))
    return (
        rayleigh(blue, size, quantity("450 nm"), index)
        and abs(blue / red - exact("4.353")) < exact("0.001")
        and not rayleigh.applies(blue, quantity("1 um"), quantity("450 nm"), index)
    )


@theorem
def fast_electrons_turn_light_into_gamma_rays():
    """A 1 GeV electron can lift green light of 2.33 eV to about 36 MeV."""
    # gamma, the electron's energy over its rest energy, is about 1957.
    top = boosted(quantity("2.33 eV"), quantity("1 GeV") / _rest)
    return quantity("35 MeV") < top < quantity("36 MeV")
