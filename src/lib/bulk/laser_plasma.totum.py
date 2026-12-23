"""What a strong laser does to a plasma: it pushes the electrons out of its own focus.

A free electron quivers in the light's field, and if the field is stronger on one side of it than
the other, the quiver does not bring it back: averaged over a cycle it is pushed down the gradient
of the intensity, out of the focus. That push, the ponderomotive force, is the slope of an energy
e^2 E^2/(4 m w^2), so a long wavelength pushes far harder than a short one at the same field.

Pushed out, the electrons leave the ions behind and swing back at the plasma frequency, which is
the wake a laser leaves. The wake cannot hold any field: once every electron in the wave is taking
part, the plasma cannot carry a larger one, and the wave breaks. That ceiling, m c w_p/e, is the
accelerating gradient a laser wakefield cannot exceed, and it is what makes a plasma worth
accelerating in: it is thousands of times the field a metal cavity holds.
"""

_constants = use("constants")
_e, _eps = _constants.elementary_charge, _constants.vacuum_permittivity
_c = _constants.speed_of_light

_particles = use("particles")
_m_e = _particles.electron.mass

_plasma = use("plasma")

_REVIEW = (
    "A. Doepp et al., Physics of Laser-Wakefield Accelerators, CERN Yellow Reports, "
    "arXiv:2007.04622, the ponderomotive energy, the normalized vector potential, and the cold "
    "nonrelativistic and cold relativistic wavebreaking fields"
)
_TAJIMA = (
    "T. Tajima and J. M. Dawson, Laser electron accelerator, Phys. Rev. Lett. 43, 267 (1979), "
    "doi:10.1103/PhysRevLett.43.267"
)
_DAWSON = (
    "J. M. Dawson, Nonlinear electron oscillations in a cold plasma, Phys. Rev. 113, 383 (1959), "
    "doi:10.1103/PhysRev.113.383"
)


def normalized_amplitude(field, frequency):
    """a_0 = e E/(m c w): how fast the quiver is, as a share of light's speed.

    Below 1 the electron quivers slowly and the magnetic part of the wave can be left out; at 1 and
    above the motion is relativistic and the electron drifts forward as well as across.
    """
    return _e * field / (_m_e * _c * frequency)


def wave_breaking_field(density):
    """m c w_p/e, the largest field a cold plasma wave can carry, from `plasma.plasma_frequency`.

    Read off Gauss's law with every electron of the wave taking part, so that the density
    perturbation is the whole density.
    """
    return _m_e * _c * _plasma.plasma_frequency(density) / _e


def relativistic_wave_breaking_field(density, wave_lorentz):
    """That ceiling times sqrt(2 (gamma_p - 1)) for a wake running at the Lorentz factor gamma_p.

    A wake that runs near light can hold far more than the cold nonrelativistic field, because its
    electrons have to catch up with a wave that is itself fast before they break it.
    """
    return wave_breaking_field(density) * sqrt(2 * (wave_lorentz - 1))


def _a_cold_plasma_wave(field, density):
    """The density of electrons and the field are above zero."""
    return density > 0 * density and field > 0 * field


@law(when=_a_cold_plasma_wave, source=_DAWSON)
def wave_breaking_caps_the_wake(field, density):
    """A cold, non-relativistic plasma wave breaks once its field reaches m c w_p/e, so that is the
    accelerating gradient a wakefield in a plasma of that density cannot exceed.

    Cold means the electrons' own heat is ignored, which lowers the ceiling, and non-relativistic
    means the wake itself is slow; a wake running at a Lorentz factor gamma_p holds
    sqrt(2 (gamma_p - 1)) times as much. A plasma with no electrons has no wave to break, and a
    field of zero is no wave either, so both are refused.
    """
    return agrees(field, wave_breaking_field(density))


def _a_quivering_electron(energy, field, frequency):
    """The field and the frequency of the light are above zero, the energy is not below zero, and
    the normalized amplitude a_0 is below 1, so the electron quivers slower than light."""
    return (
        field > 0 * field
        and frequency > 0 * frequency
        and energy >= 0 * energy
        and normalized_amplitude(field, frequency) < 1
    )


@law(when=_a_quivering_electron, source=_REVIEW)
def light_holds_an_electron_at_this_energy(energy, field, frequency):
    """An electron in light of field E and angular frequency w carries a cycle-averaged quiver
    energy e^2 E^2/(4 m w^2), and the ponderomotive force is the slope of it.

    The force itself is -grad of this energy, so it is the gradient of the intensity that pushes,
    not the intensity: an electron sitting in a wide, flat beam feels nothing. Light of zero field
    or zero frequency is not light, and a negative energy is not an energy, so all three are
    refused.

    This is the slow quiver of light with a_0 below 1. At a_0 of 1 and above the electron moves
    near light and drifts forward too, its mass grows with the quiver, and the energy is no longer
    this square, so such light is refused.
    """
    return agrees(energy, _e**2 * field**2 / (4 * _m_e * frequency**2))


def ponderomotive_energy(field, frequency):
    """That energy, for a given field and frequency."""
    return _e**2 * field**2 / (4 * _m_e * frequency**2)


@theorem
def a_plasma_of_a_billion_billion_electrons_a_cubic_centimetre_breaks_at_96_gigavolts_a_metre():
    """At 10^18 electrons per cubic centimetre a cold wake cannot hold more than 96 GV/m, within a
    part in a hundred of the review's own figure, and the ceiling follows the square root of the
    density, so four times as many electrons raise it twice.

    That is some thousands of times the 30 MV/m or so a metal accelerating cavity holds before it
    breaks down, which is the whole reason to accelerate in a plasma.
    """
    density = quantity("1e18 cm^-3")
    field = wave_breaking_field(density)
    quadrupled = wave_breaking_field(4 * density)
    return (
        abs(field - quantity("96 GV/m")) < quantity("1 GV/m")
        and abs(quadrupled - 2 * field) < field / 1000
        and field > 1000 * quantity("30 MV/m")
        and wave_breaking_caps_the_wake(field, density)
    )


@theorem
def a_wake_running_at_a_lorentz_factor_of_nineteen_holds_six_times_the_cold_field():
    """The review's own example: in a plasma of 5 x 10^18 electrons a cubic centimetre a wake with
    a Lorentz factor of 19 breaks at six times the cold non-relativistic field, because
    sqrt(2 (19 - 1)) is exactly 6.
    """
    density = quantity("5e18 cm^-3")
    cold = wave_breaking_field(density)
    return abs(relativistic_wave_breaking_field(density, exact(19)) - 6 * cold) < cold / 1000


@theorem
def the_quiver_energy_is_a_quarter_of_the_rest_energy_times_the_quiver_speed_squared():
    """e^2 E^2/(4 m w^2) is m c^2 a_0^2/4, so the normalized amplitude is the whole of it: at a_0
    of a tenth, in 800 nm light, the electron holds 1.3 keV, and a hundred times the intensity, so
    ten times the field, holds a hundred times as much.

    The wavelength matters as much as the strength: the same field at ten times the wavelength
    pushes with a hundred times the energy, which is why these lasers are built in the infrared.
    """
    frequency = 2 * pi * _c / quantity("800 nm")
    field = exact("1/10") * _m_e * _c * frequency / _e
    energy = ponderomotive_energy(field, frequency)
    amplitude_ = normalized_amplitude(field, frequency)
    long_light = ponderomotive_energy(field, frequency / 10)
    return (
        agrees(energy, _m_e * _c**2 * amplitude_**2 / 4)
        and abs(energy - quantity("1.3 keV")) < quantity("0.1 keV")
        and abs(ponderomotive_energy(10 * field, frequency) - 100 * energy) < energy / 1000
        and abs(long_light - 100 * energy) < energy / 1000
        and light_holds_an_electron_at_this_energy(energy, field, frequency)
    )


@theorem
def the_push_follows_the_slope_of_the_light_and_points_out_of_the_focus():
    """For a beam whose quiver energy falls as exp(-2 r^2/w^2) away from its axis, the push is
    4 r/w^2 times that energy, which is zero on the axis and points outwards everywhere else.

    So an electron on the axis of a wide beam feels nothing however strong the light is, and one
    beside the axis is thrown out of the beam; that is how a laser pulse empties a channel in a
    plasma and leaves a wake behind it.
    """
    r, w, u = unknown("r"), unknown("w"), unknown("u")
    with given(w > 0):
        energy = u * exp(-2 * r**2 / w**2)
        return show(-change(energy, [(r, 1)]) == 4 * r / w**2 * energy)


@theorem
def a_plasma_with_no_electrons_or_light_with_no_frequency_is_refused():
    """Neither a plasma of nothing nor a field of nothing has a wave to break, and light of zero
    frequency pushes nothing. Light at a_0 = 2 is outside the slow quiver.
    """
    density = quantity("1e18 cm^-3")
    field = wave_breaking_field(density)
    frequency = 2 * pi * _c / quantity("800 nm")
    strong = 2 * _m_e * _c * frequency / _e
    return (
        wave_breaking_caps_the_wake.applies(field, density)
        and not wave_breaking_caps_the_wake.applies(field, 0 * density)
        and not wave_breaking_caps_the_wake.applies(0 * field, density)
        and light_holds_an_electron_at_this_energy.applies(
            ponderomotive_energy(field, frequency), field, frequency
        )
        and not light_holds_an_electron_at_this_energy.applies(
            ponderomotive_energy(field, frequency), field, 0 * frequency
        )
        # Light at a_0 = 2 quivers the electron near light, where the square no longer holds.
        and not light_holds_an_electron_at_this_energy.applies(
            ponderomotive_energy(strong, frequency), strong, frequency
        )
    )
