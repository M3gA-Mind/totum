"""Electric and magnetic fields, as Maxwell's equations describe them."""

_constants = use("constants")

# The vacuum permittivity and permeability say how strongly charges and
# currents make fields.
_eps, _mu = _constants.vacuum_permittivity, _constants.vacuum_permeability
_c = _constants.speed_of_light


@law(
    always="Gauss's law holds for every closed surface and every charge inside it.",
    source="OpenStax, University Physics Volume 2, §16.1",
)
def gauss_law(electric_flux, charge_inside):
    """The electric field leaving a closed surface is set by the charge inside, and only that."""
    return agrees(electric_flux, charge_inside / _eps)


@law(
    always="No magnetic pole has been found, so every closed surface has as much flux in as out.",
    source="OpenStax, University Physics Volume 2, §16.1",
)
def no_magnetic_charge(magnetic_flux):
    """As much magnetic field enters any closed surface as leaves it.

    Nobody has ever found a single magnetic pole.
    """
    return agrees(magnetic_flux, 0 * magnetic_flux)


_volt_time, _linked_flux = unknown("volt_time", "V s"), unknown("linked_flux", "Wb")
_voltage, _rate, _span = unknown("voltage", "V"), unknown("rate", "Wb/s"), unknown("span", "s")


@law(
    always="Faraday's law holds for every loop and every change of the flux linked with it.",
    over=(_volt_time, _linked_flux),
    source="OpenStax University Physics Volume 2, §13.1, Faraday's law, integrated in time",
    agreement=True,
)
def faraday_integral(volt_time, linked_flux_change):
    """The time integral of the loop voltage opposes the change of linked magnetic flux."""
    return volt_time, -linked_flux_change


def _elapsed(voltage_around, flux_change, span):
    """Both averages refer to the same positive time interval."""
    return span > 0


@law(
    always="Faraday's law holds for every loop and every rate of change of its linked flux.",
    over=(_voltage, _rate),
    context=(_span,),
    assuming=_elapsed,
    from_=[(faraday_integral, (_voltage * _span, _rate * _span))],
    example=[_voltage == quantity("-2 V"), _rate == quantity("2 Wb/s"), _span == quantity("1 s")],
    agreement=True,
)
def faraday_law(voltage_around, flux_change):
    """Average voltage around a loop is minus the average rate of change of its flux."""
    return voltage_around, -flux_change


@law(
    always="The law holds for every loop, counting all its current and all its electric flux.",
    source="OpenStax, University Physics Volume 2, §16.1",
)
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


def _a_cosine_wave(wave):
    """The wave gives its wave number, its turning, and the peaks of its two fields."""
    return all(
        name in wave.properties for name in ("wave_number", "turning", "electric", "magnetic")
    )


@law(
    when=_a_cosine_wave,
    source="OpenStax, University Physics Volume 2, §16.2, Plane Electromagnetic Waves",
)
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


_stress, _electric_pull, _magnetic_pull, _diagonal_energy = (
    unknown(name, "Pa") for name in ("stress", "electric_pull", "magnetic_pull", "diagonal_energy")
)


def _field_energy_range(stress, electric_pull, magnetic_pull, diagonal_energy):
    """The diagonal energy term is nonnegative, or zero for an off-diagonal entry."""
    return diagonal_energy >= 0


def _stress_entry(electric_pull, magnetic_pull, diagonal_energy):
    """Electric and magnetic tension minus the isotropic energy term."""
    return electric_pull + magnetic_pull - diagonal_energy


@law(
    when=_field_energy_range,
    over=(_stress, _electric_pull, _magnetic_pull, _diagonal_energy),
    source="Jackson, Classical Electrodynamics, 3rd ed., §6.7",
    agreement=True,
)
def maxwell_stress_component(stress, electric_pull, magnetic_pull, diagonal_energy):
    """One vacuum Maxwell stress entry is ε₀ Eᵢ Eⱼ + Bᵢ Bⱼ/μ₀ - δᵢⱼ u.

    Supply the two signed tension products and the field energy density for a
    diagonal entry, or zero there for an off-diagonal entry. The divergence of
    this stress gives the force density plus the change of field momentum.
    Certification of that local balance from Maxwell's equations waits on #321
    for linking differentiated field products in a named law.
    """
    return stress, _stress_entry(electric_pull, magnetic_pull, diagonal_energy)


def maxwell_stress(electric, magnetic):
    """Return the three-by-three vacuum Maxwell stress in pascals in Cartesian coordinates."""
    for field, unit in ((electric, "V/m"), (magnetic, "T")):
        if (
            not isinstance(field, (list, tuple))
            or len(field) != 3
            or any(
                not isinstance(x, Quantity) or x.dimension != quantity(f"1 {unit}").dimension
                for x in field
            )
        ):
            raise ChemError(f"the field needs three components in {unit}")
    energy = sum(energy_density(e, b) for e, b in zip(electric, magnetic, strict=True))
    return tuple(
        tuple(
            _stress_entry(
                _eps * electric[i] * electric[j],
                magnetic[i] * magnetic[j] / _mu,
                energy if i == j else 0 * energy,
            )
            for j in range(3)
        )
        for i in range(3)
    )


_pressure, _flux = unknown("pressure", "Pa"), unknown("intensity", "W/m^2")


def _nonnegative_intensity(pressure, intensity_):
    """The intensity of the incident wave is nonnegative."""
    return intensity_ >= 0


def light_pressure(intensity_):
    """The push per area of light on a surface that absorbs it. A mirror feels twice this."""
    return intensity_ / _c


def _nonnegative_wave_energy(intensity_, energy):
    """The cycle-averaged energy density is nonnegative."""
    return energy >= 0


@law(
    when=_nonnegative_wave_energy,
    over=(_flux, _diagonal_energy),
    source="Jackson, Classical Electrodynamics, 3rd ed., §7.1",
    agreement=True,
)
def plane_wave_energy_flux(intensity_, energy):
    """A vacuum plane wave carries its cycle-averaged field energy at c."""
    return intensity_, _c * energy


def _radiation_context(pressure, intensity_, energy):
    """The vacuum wave has nonnegative energy density."""
    return energy >= 0


@law(
    when=_nonnegative_intensity,
    over=(_pressure, _flux),
    context=(_diagonal_energy,),
    assuming=_radiation_context,
    from_=[
        (maxwell_stress_component, (-_pressure, 0, 0, _diagonal_energy)),
        (plane_wave_energy_flux, (_flux, _diagonal_energy)),
    ],
    example=[
        _pressure == quantity("1 Pa"),
        _flux == _c * quantity("1 Pa"),
        _diagonal_energy == quantity("1 Pa"),
    ],
    agreement=True,
)
def radiation_pressure(pressure, intensity_):
    """A normally incident plane wave in vacuum pushes a perfect absorber with pressure I/c.

    Both fields are transverse, so the negative normal stress is the cycle-averaged
    energy density. A perfect mirror gets twice this pressure from the returned wave.
    """
    return pressure, light_pressure(intensity_)


# Green light, 500 nm long, with an electric field that peaks at 100 V/m.
_wave = plane_wave(quantity("100 V/m"), quantity("500 nm"))


@theorem
def light_is_a_wave_in_these_fields():
    """The measured strengths of electricity and magnetism give the speed of light."""
    # Cycles per second times the length of each cycle is the speed of the wave.
    cycles = _wave.turning / (2 * pi)
    return (
        wave_obeys_maxwell(_wave)
        # Maxwell's equations give waves the speed 1 / sqrt(eps mu): the
        # speed of light.
        and agrees(1 / sqrt(_eps * _mu), _c)
        and agrees(cycles * quantity("500 nm"), _c)
    )


@theorem
def only_a_wave_with_wave_number_and_turning_can_be_checked():
    """A steady field has no wave number or turning, so the law refuses it, and is not false."""
    steady = thing("steady field", electric=_wave.electric, magnetic=_wave.magnetic)
    return wave_obeys_maxwell.applies(_wave) and not wave_obeys_maxwell.applies(steady)


@theorem
def a_wave_at_another_speed_breaks_maxwell():
    """A wave that turns 1% slower than light breaks Maxwell's laws.

    It is otherwise the same wave. So the laws allow light in a vacuum one
    speed only.
    """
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
    # Each second, a surface lets through the energy of a column as long as
    # light goes in a second.
    average = energy_density(_wave.electric, _wave.magnetic) / 2
    return agrees(average * _c, intensity(_wave))


@theorem
def both_fields_hold_equal_energy():
    """In light, the electric and magnetic fields each hold half the energy."""
    nothing = quantity("0 V/m"), quantity("0 T")
    return agrees(
        energy_density(_wave.electric, nothing[1]), energy_density(nothing[0], _wave.magnetic)
    )


@theorem
def sunlight_pushes_with_under_5_micropascals():
    """Sunlight brings about 1361 W/m^2 to the Earth."""
    # Light carries momentum: its energy over the speed of light.
    pressure = light_pressure(quantity("1361 W/m^2"))
    return abs(pressure - quantity("4.54e-6 Pa")) < quantity("1e-8 Pa")


@theorem
def a_growing_flux_drives_a_current_against_it():
    """A flux that grows by 2 Wb each second drives -2 V around its loop.

    The minus sign is why the current opposes the change. Any flux that enters a
    closed surface leaves it again, so the net flux of 3 Wb in and 3 Wb out is
    zero.
    """
    return (
        faraday_integral(quantity("-4 V s"), quantity("4 Wb"))
        and faraday_law(quantity("-2 V"), quantity("2 Wb/s"))
        and no_magnetic_charge(quantity("3 Wb") - quantity("3 Wb"))
    )


@theorem
def a_filling_capacitor_acts_like_a_current():
    """No charge crosses the gap, but its growing field makes the same magnetic field."""
    current, none = quantity("1 A"), quantity("0 A")

    # The magnetic field round a wire, summed along a loop round it, is mu
    # times the current.
    around = _mu * current

    # Through a loop round the wire flows a current; through one round the gap,
    # a growing flux.
    return ampere_maxwell_law(around, current, quantity("0 V m/s")) and ampere_maxwell_law(
        around, none, current / _eps
    )


@theorem
def normal_wave_stress_gives_the_pressure_on_an_absorber():
    """A transverse wave has negative normal stress and positive absorber pressure."""
    electric, magnetic = _wave.electric, _wave.magnetic
    zero_e, zero_b, zero = 0 * electric, 0 * magnetic, quantity("0 Pa")
    stress = maxwell_stress((electric, zero_e, zero_e), (zero_b, magnetic, zero_b))
    energy = energy_density(electric, magnetic)
    intensity_ = intensity(_wave)
    pressure = -stress[2][2] / 2
    return (
        maxwell_stress_component(stress[2][2], zero, zero, energy)
        and not maxwell_stress_component.applies(stress[2][2], zero, zero, -energy)
        and plane_wave_energy_flux(intensity_, energy / 2)
        and not plane_wave_energy_flux.applies(intensity_, -energy)
        and radiation_pressure(pressure, intensity_)
        and not radiation_pressure.applies(pressure, -intensity_)
    )
