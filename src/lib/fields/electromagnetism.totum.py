"""Electric and magnetic fields, as Maxwell's equations describe them."""

from totum import *

_constants = use("constants")
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability
_c = _constants.speed_of_light


@law
def gauss_law(electric_flux, charge_inside):
    """The electric field leaving a closed surface is set by the charge inside, and only that."""
    return agrees(electric_flux, charge_inside / _eps)


@law
def no_magnetic_charge(magnetic_flux):
    """As much magnetic field enters any closed surface as leaves it.

    Nobody has ever found a single magnetic pole.
    """
    return agrees(magnetic_flux, 0 * magnetic_flux)


@law
def faraday_law(voltage_around, flux_change):
    """A changing magnetic flux drives a voltage around a loop that opposes the change."""
    return agrees(voltage_around, -flux_change)


@law
def ampere_maxwell_law(magnetic_around, current, electric_flux_change):
    """Currents and changing electric fields both make a magnetic field around them."""
    return agrees(magnetic_around, _mu * (current + _eps * electric_flux_change))


def plane_wave(strength, wavelength):
    """Light in a vacuum, as an electric and a magnetic wave at right angles to each other.

    `strength` is the peak of the electric field. Each wave is a cosine of
    `wave_number` times position less `turning` times time.
    """
    wave_number = 2 * pi / wavelength
    return thing(
        "plane wave",
        electric=strength,
        magnetic=strength / _c,
        wave_number=wave_number,
        turning=_c * wave_number,
    )


@law
def wave_obeys_maxwell(wave):
    """A plane wave keeps itself going: each field changes just as the other one demands.

    For cosines, the two laws about changing fields become these conditions on their peaks.
    """
    faraday = agrees(wave.wave_number * wave.electric, wave.turning * wave.magnetic)
    ampere = agrees(wave.wave_number * wave.magnetic, _mu * _eps * wave.turning * wave.electric)
    return faraday and ampere


def energy_density(electric, magnetic):
    """The energy per volume that fields hold."""
    return _eps * electric**2 / 2 + magnetic**2 / (2 * _mu)


def intensity(wave):
    """The power per area that a wave carries, averaged over each cycle."""
    return wave.electric * wave.magnetic / (2 * _mu)


def light_pressure(intensity_):
    """The push per area of light on a surface that absorbs it. A mirror feels twice this."""
    return intensity_ / _c


_wave = plane_wave(quantity("100 V/m"), quantity("500 nm"))


@theorem
def light_is_a_wave_in_these_fields():
    """The measured strengths of electricity and magnetism give the speed of light."""
    cycles = _wave.turning / (2 * pi)
    return (
        wave_obeys_maxwell(_wave)
        and agrees(1 / sqrt(_eps * _mu), _c)
        and agrees(cycles * quantity("500 nm"), _c)
    )


@theorem
def a_wave_at_another_speed_breaks_maxwell():
    slow = thing(
        "slow wave",
        electric=_wave.electric,
        magnetic=_wave.magnetic,
        wave_number=_wave.wave_number,
        turning=_wave.turning * exact("0.99"),
    )
    return not wave_obeys_maxwell(slow)


@theorem
def a_wave_carries_its_energy_at_the_speed_of_light():
    """The average of a squared cosine is one half."""
    average = energy_density(_wave.electric, _wave.magnetic) / 2
    return agrees(average * _c, intensity(_wave))


@theorem
def both_fields_hold_equal_energy():
    nothing = quantity("0 V/m"), quantity("0 T")
    return agrees(
        energy_density(_wave.electric, nothing[1]), energy_density(nothing[0], _wave.magnetic)
    )


@theorem
def sunlight_pushes_with_under_5_micropascals():
    """Sunlight brings about 1361 W/m^2 to the Earth."""
    pressure = light_pressure(quantity("1361 W/m^2"))
    return abs(pressure - quantity("4.54e-6 Pa")) < quantity("1e-8 Pa")


@theorem
def a_growing_flux_drives_a_current_against_it():
    return faraday_law(quantity("-2 V"), quantity("2 Wb/s")) and no_magnetic_charge(
        quantity("3 Wb") - quantity("3 Wb")
    )


@theorem
def a_filling_capacitor_acts_like_a_current():
    """No charge crosses the gap, but its growing field makes the same magnetic field."""
    current, none = quantity("1 A"), quantity("0 A")
    around = _mu * current
    return ampere_maxwell_law(around, current, quantity("0 V m/s")) and ampere_maxwell_law(
        around, none, current / _eps
    )
