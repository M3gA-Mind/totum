"""Euler flow of an inviscid gas, from steady streams to nozzles and expansion fans."""

use("sources")
_constants = use("constants")
_EULER = "NACA Report 1135, equations (84)-(86a), https://ntrs.nasa.gov/citations/19930091059"
_ENERGY = "NASA Glenn, Enthalpy, https://www.grc.nasa.gov/www/k-12/airplane/enthalpy.html"
_r1, _r2 = (unknown(name, "kg/m^3") for name in ("rho1", "rho2"))
_u1, _u2 = (unknown(name, "m/s") for name in ("u1", "u2"))
_p1, _p2 = (unknown(name, "Pa") for name in ("p1", "p2"))
_gas_index = unknown("gamma")


def _positive_densities(density1, speed1, density2, speed2):
    """Both densities are positive."""
    return density1 > 0, density2 > 0


@law(when=_positive_densities, over=(_r1, _u1, _r2, _u2), source=_EULER, agreement=True)
def euler_mass_flux(density1, speed1, density2, speed2):
    """Mass flux stays the same across a stationary planar inviscid flow."""
    return density1 * speed1, density2 * speed2


def _two_states(density1, speed1, pressure1, density2, speed2, pressure2):
    """Both densities are positive and both pressures are nonnegative."""
    return density1 > 0, density2 > 0, pressure1 >= 0, pressure2 >= 0


_states = (_r1, _u1, _p1, _r2, _u2, _p2)


@law(when=_two_states, over=_states, source=_EULER, agreement=True)
def euler_momentum_flux(density1, speed1, pressure1, density2, speed2, pressure2):
    """Momentum flux includes pressure and is conserved across a stationary planar inviscid flow."""
    return density1 * speed1**2 + pressure1, density2 * speed2**2 + pressure2


def _two_gas_states(index, density1, speed1, pressure1, density2, speed2, pressure2):
    """The heat capacity ratio is above one, both densities are positive, and both
    pressures are nonnegative.
    """
    return index > 1, *_two_states(density1, speed1, pressure1, density2, speed2, pressure2)


def _scaled_energy_flux(index, density, speed, pressure):
    return speed * (2 * index * pressure + (index - 1) * density * speed**2)


@law(when=_two_gas_states, over=(_gas_index, *_states), source=_EULER, agreement=True)
def euler_energy_flux(index, density1, speed1, pressure1, density2, speed2, pressure2):
    """Total energy flux is conserved across a stationary planar inviscid flow.

    For a gas with constant heat capacity ratio, internal energy per volume is pressure divided
    by gamma - 1. Pressure work adds another pressure to that energy density. This comparison
    multiplies the two fluxes by 2(gamma - 1) to clear denominators.
    """
    return (
        _scaled_energy_flux(index, density1, speed1, pressure1),
        _scaled_energy_flux(index, density2, speed2, pressure2),
    )


def _positive_local_density(density, mass, momentum, energy):
    """The local gas density is positive."""
    return density > quantity("0 kg/m^3")


@law(
    when=_positive_local_density,
    source=(
        "Ketcheson, LeVeque, and del Razo, Riemann Problems, "
        "https://www.clawpack.org/riemann_book/html/Euler.html"
    ),
)
def euler_equations(density, mass, momentum, energy):
    """Check local Euler conservation with no viscosity, heat input or body force.

    Each pair gives the time derivative of the conserved density and the divergence
    of its flux. The fluxes are rho u, rho u ⊗ u + p I, and (E + p)u, where E includes
    internal and kinetic energy. Apply the momentum comparison for each component.
    Integrating these equations across a stationary planar front gives the flux balances.
    Checking the flux jump from the local equations requires integration across a
    discontinuity, beyond the pointwise partial-derivative proofs in #292. See #321.
    """
    pairs = (mass, momentum, energy)
    rate_units = (quantity("1 kg/m^3/s"), quantity("1 Pa/m"), quantity("1 Pa/s"))
    for (rate, divergence), unit in zip(pairs, rate_units, strict=True):
        if not all(
            isinstance(value, Quantity) and value.dimension == unit.dimension
            for value in (rate, divergence)
        ):
            raise ChemError(
                "Euler rates and flux divergences must use units of the conserved density per time"
            )
    return all(agrees(rate, -divergence) for rate, divergence in pairs)


_mass_flow = unknown("mass_flow", "kg/s")
_head1, _head2 = (unknown(name, "J/kg") for name in ("head1", "head2"))


def _flowing(mass_flow, head1, head2):
    """The mass flow through the streamtube is positive."""
    return mass_flow > 0


@law(when=_flowing, over=(_mass_flow, _head1, _head2), source=_ENERGY)
def euler_streamtube_energy(mass_flow, head1, head2):
    """Steady, adiabatic inviscid flow carries the same total energy per time at both stations.

    The common mass flow is the steady mass balance. Each head is specific enthalpy plus
    specific kinetic energy and the potential of any conservative body force.
    """
    return mass_flow * head1 == mass_flow * head2


@law(
    when=_flowing,
    over=(_mass_flow, _head1, _head2),
    from_=[euler_streamtube_energy],
    example=[
        _mass_flow == quantity("1 kg/s"),
        _head1 == quantity("1 J/kg"),
        _head2 == quantity("1 J/kg"),
    ],
    agreement=True,
)
def bernoulli_head(mass_flow, head1, head2):
    """Total specific enthalpy, including motion and any conservative potential, stays constant.

    Compare two stations on a steady, adiabatic inviscid streamline. For a gas of constant
    heat capacity ratio the thermal enthalpy is gamma p / ((gamma - 1) rho).
    """
    return head1, head2


_tau1, _tau2 = (unknown(name, "m^3/kg") for name in ("tau1", "tau2"))
_w1, _w2 = (unknown(name, "m^2/s^2") for name in ("speed_squared1", "speed_squared2"))
_gas_stations = (_gas_index, _p1, _tau1, _w1, _p2, _tau2, _w2)


def _gas_station_range(index, p1, tau1, w1, p2, tau2, w2):
    """The heat capacity ratio exceeds one, pressures and specific volumes are positive,
    and squared speeds are nonnegative.
    """
    return index > 1, p1 > 0, tau1 > 0, w1 >= 0, p2 > 0, tau2 > 0, w2 >= 0


def _scaled_gas_head(index, pressure, specific_volume, speed_squared):
    return index * pressure * specific_volume + (index - 1) * speed_squared / 2


@law(
    when=_gas_station_range,
    over=_gas_stations,
    from_=[
        (
            bernoulli_head,
            (
                quantity("1 kg/s"),
                _scaled_gas_head(_gas_index, _p1, _tau1, _w1),
                _scaled_gas_head(_gas_index, _p2, _tau2, _w2),
            ),
        ),
    ],
    example=[
        _gas_index == exact("7/5"),
        _p1 == quantity("1 Pa"),
        _p2 == quantity("1 Pa"),
        _tau1 == quantity("1 m^3/kg"),
        _tau2 == quantity("1 m^3/kg"),
        _w1 == 0,
        _w2 == 0,
    ],
    agreement=True,
)
def gas_bernoulli(index, p1, tau1, w1, p2, tau2, w2):
    """Steady adiabatic inviscid ideal-gas flow conserves enthalpy plus kinetic energy.

    Use absolute pressures, inverse densities and squared speeds at each station, with constant
    heat capacities and no change in body-force potential. The comparison multiplies both heads
    by the same positive gamma minus one to clear the enthalpy denominator.
    """
    return _scaled_gas_head(index, p1, tau1, w1), _scaled_gas_head(index, p2, tau2, w2)


def ideal_gas_sound_speed(index, pressure_per_density):
    """The small-signal sound speed from gamma and pressure divided by density."""
    return sqrt(index * pressure_per_density)


def _sound_range(index, pressure, density, speed):
    """The heat capacity ratio exceeds one, pressure and density are positive, and speed
    is nonnegative.
    """
    return index > 1 and pressure > 0 * pressure and density > 0 * density and speed >= 0 * speed


@law(
    when=_sound_range,
    source=(
        "NACA Report 1135, Equations, Tables, and Charts for Compressible Flow, "
        "https://ntrs.nasa.gov/citations/19930091059, speed of sound"
    ),
)
def gas_sound_speed(index, pressure, density, speed):
    """Small isentropic disturbances of an ideal gas travel at sqrt(gamma p / rho).

    The linearized Euler mass and momentum equations give a² = dp/drho at fixed entropy.
    The ideal-gas isentrope gives dp/drho = gamma p / rho. A named-law certificate
    still needs to connect the small-amplitude linearization to the local field equations
    and differentiate the isentrope at a variable heat capacity ratio. See #321.
    """
    return agrees(speed, ideal_gas_sound_speed(index, pressure / density))


def _temperature_factor(index, mach):
    return 1 + (index - 1) * mach**2 / 2


def _positive_power(base, exponent):
    return exp(exponent * log(base))


_mach, _ratio = unknown("mach"), unknown("temperature_ratio")
_reference_pressure = quantity("1 Pa")
_reference_volume = quantity("1 m^3/kg")
_reference_energy = _reference_pressure * _reference_volume


def _temperature_range(index, mach, temperature_ratio):
    """The heat capacity ratio exceeds one, Mach number is nonnegative, and the
    temperature ratio is positive.
    """
    return index > 1, mach >= 0, temperature_ratio > 0


@law(
    when=_temperature_range,
    over=(_gas_index, _mach, _ratio),
    from_=[
        (
            gas_bernoulli,
            (
                _gas_index,
                _reference_pressure,
                _reference_volume,
                _gas_index * _mach**2 * _reference_energy,
                _reference_pressure,
                _ratio * _reference_volume,
                0 * _reference_energy,
            ),
        ),
    ],
    example=[_gas_index == exact("7/5"), _mach == 0, _ratio == 1],
    agreement=True,
)
def stagnation_temperature_ratio(index, mach, temperature_ratio):
    """Stagnation temperature divided by static temperature follows from Bernoulli.

    For the static station, normalize p/rho to one unit of specific energy. The squared
    speed is gamma times that energy times Mach squared. At rest the squared speed vanishes
    and p/rho scales with temperature by the ideal gas equation.
    """
    return temperature_ratio, _temperature_factor(index, mach)


def _isentropic_range(index, mach, temperature_ratio, pressure_ratio, density_ratio):
    """The heat capacity ratio exceeds one, Mach number is nonnegative, and the
    temperature ratio is positive.
    """
    return index > 1 and mach >= 0 and temperature_ratio > 0


@law(
    when=_isentropic_range,
    source=(
        "NASA Glenn, Isentropic Flow Relations, "
        "https://www.grc.nasa.gov/www/k-12/airplane/isentrop.html"
    ),
)
def stagnation_ratios(index, mach, temperature_ratio, pressure_ratio, density_ratio):
    """Compare stagnation to static temperature, pressure and density in an ideal gas.

    The stagnation state is reached from steady flow by isentropic deceleration to rest.
    Bernoulli gives T0/T = 1 + (gamma - 1) M² / 2. The ideal-gas isentrope then gives
    p0/p = (T0/T)^(gamma/(gamma - 1)) and rho0/rho = (T0/T)^(1/(gamma - 1)).
    The temperature comparison has its own certificate. The pressure and density comparisons
    await named-law certificates for variable powers, tracked by #321.
    """
    factor = _temperature_factor(index, mach)
    return (
        stagnation_temperature_ratio(index, mach, temperature_ratio)
        and agrees(pressure_ratio, _positive_power(factor, index / (index - 1)))
        and agrees(density_ratio, _positive_power(factor, 1 / (index - 1)))
    )


def _area_range(index, mach, area_ratio):
    """The heat capacity ratio exceeds one and the Mach number is positive."""
    return index > 1 and mach > 0


@law(
    when=_area_range,
    source=(
        "NASA Glenn, Isentropic Flow Relations, "
        "https://www.grc.nasa.gov/www/k-12/airplane/isentrop.html"
    ),
)
def area_mach(index, mach, area_ratio):
    """Compare the section area to the sonic area A* for steady isentropic nozzle flow.

    With one-dimensional flow and constant heat capacity ratio, fixed mass flow makes
    A/A* = ((2/(gamma + 1)) (T0/T))^((gamma + 1)/(2(gamma - 1))) / M.
    The variable-exponent derivation from continuity and stagnation ratios waits on #321.
    """
    factor = 2 * _temperature_factor(index, mach) / (index + 1)
    return agrees(area_ratio * mach, _positive_power(factor, (index + 1) / (2 * (index - 1))))


def _choked_range(index, pressure, temperature, gas_constant, area, mass_flow):
    """The heat capacity ratio exceeds one and stagnation pressure, stagnation
    temperature, specific gas constant, and throat area are positive.
    """
    return (
        index > 1
        and pressure > 0 * pressure
        and temperature > 0 * temperature
        and gas_constant > 0 * gas_constant
        and area > 0 * area
    )


@law(
    when=_choked_range,
    source="NASA Glenn, Mass Flow Choking, https://www.grc.nasa.gov/www/k-12/airplane/astar.html",
)
def choked_mass_flow(index, pressure, temperature, gas_constant, area, mass_flow):
    """Compare the maximum mass flow through a sonic throat in a steady ideal nozzle.

    Use absolute reservoir pressure and temperature and the specific gas constant in J/(kg K).
    With fixed reservoir conditions the isentropic mass flux rises below Mach one and falls
    above it. This law assumes the throat has reached Mach one. The certificate for the
    variable-exponent mass-flow function and its maximum waits on #321.
    """
    return agrees(mass_flow, _sonic_mass_flow(index, pressure, temperature, gas_constant, area))


def _sonic_mass_flow(index, pressure, temperature, gas_constant, area):
    factor = _positive_power(2 / (index + 1), (index + 1) / (2 * (index - 1)))
    return area * pressure * sqrt(index / (gas_constant * temperature)) * factor


def _expansion_range(index, mach, angle):
    """The heat capacity ratio exceeds one and the Mach number is at least one."""
    return index > 1 and mach >= 1


@law(
    when=_expansion_range,
    source=(
        "NACA Report 1135, Equations, Tables, and Charts for Compressible Flow, "
        "https://ntrs.nasa.gov/citations/19930091059, Prandtl-Meyer expansion"
    ),
)
def prandtl_meyer(index, mach, angle):
    """Compare the turning angle in radians from sonic flow through an ideal expansion fan.

    In two-dimensional steady inviscid flow, the difference between two values is the
    turn between the corresponding Mach numbers. The certificate needs the characteristic
    equation from the Euler field equations and an interval proof using square roots and
    arctangents. Named-law certificates still require polynomial comparisons. See #321.
    """
    speed = sqrt(mach**2 - 1)
    scale = sqrt((index + 1) / (index - 1))
    return agrees(angle, scale * atan(speed / scale) - atan(speed))


@theorem
def equal_states_keep_all_three_euler_fluxes():
    """A moving state carries the same Euler fluxes past both faces."""
    rho, speed, pressure = quantity("2 kg/m^3"), quantity("3 m/s"), quantity("4 Pa")
    state, empty = (rho, speed, pressure), (0 * rho, speed, pressure)
    flows = (quantity("2 kg/s"), speed**2 / 2, speed**2 / 2)
    gradients = tuple(
        (value, -value)
        for value in (quantity("1 kg/m^3/s"), quantity("1 Pa/m"), quantity("1 Pa/s"))
    )
    gas_stations = (exact("7/5"), pressure, 1 / rho, speed**2, pressure, 1 / rho, speed**2)
    return (
        euler_equations(rho, *gradients)
        and not euler_equations.applies(0 * rho, *gradients)
        and gas_bernoulli(*gas_stations)
        and not gas_bernoulli.applies(1, *gas_stations[1:])
        and euler_mass_flux(rho, speed, rho, speed)
        and not euler_mass_flux.applies(rho, speed, 0 * rho, speed)
        and euler_momentum_flux(*state, *state)
        and not euler_momentum_flux.applies(*state, *empty)
        and euler_energy_flux(exact("7/5"), *state, *state)
        and not euler_energy_flux.applies(1, *state, *state)
        and euler_streamtube_energy(*flows)
        and not euler_streamtube_energy.applies(0 * flows[0], *flows[1:])
        and bernoulli_head(*flows)
        and not bernoulli_head.applies(0 * flows[0], *flows[1:])
    )


@theorem
def a_sonic_section_is_the_reference_area():
    """At Mach one the area ratio is one and a fan from Mach one has turned zero radians."""
    index = exact("7/5")
    return (
        area_mach(index, 1, 1)
        and not area_mach.applies(index, 0, 1)
        and prandtl_meyer(index, 1, 0)
        and not prandtl_meyer.applies(index, exact("9/10"), 0)
    )


@theorem
def a_stagnant_gas_has_static_and_stagnation_conditions_equal():
    """At rest each stagnation ratio is one."""
    case = (exact("7/5"), 0, 1, 1, 1)
    return (
        stagnation_ratios(*case)
        and not stagnation_ratios.applies(1, *case[1:])
        and not stagnation_temperature_ratio.applies(case[0], 0, 0)
    )


@theorem
def stagnating_a_moving_gas_raises_its_temperature_pressure_and_density():
    """Air at Mach sqrt(15) has stagnation ratios of 4, 128, and 32."""
    return stagnation_ratios(exact("7/5"), sqrt(15), 4, 128, 32)


@theorem
def a_monoatomic_expansion_turns_by_the_angle_with_tangent_one_half():
    """At Mach sqrt(5) and gamma = 5/3, the first arctangent contributes pi/2."""
    return prandtl_meyer(exact("5/3"), sqrt(5), atan(exact("1/2")))


@theorem
def sound_speed_agrees_with_the_ideal_gas_temperature_form():
    """The ideal gas equation changes p/rho to specific gas constant times temperature."""
    index, temperature = exact("7/5"), quantity("273.15 K")
    specific_gas_constant = _constants.gas_constant / quantity("28.96546 g/mol")
    density = quantity("1 kg/m^3")
    pressure = density * specific_gas_constant * temperature
    speed = sqrt(index * specific_gas_constant * temperature)
    case = (index, pressure, density, speed)
    return gas_sound_speed(*case) and not gas_sound_speed.applies(
        index, pressure, 0 * density, speed
    )


@theorem
def the_ideal_nozzle_passes_about_one_percent_too_much_air():
    """NIST SP 250-1046, sample calibration report, Table 1, first row.

    The 26 m³ standard found 8.5482 g/s by measuring the mass accumulated
    in a known volume over time. The ideal model gives 8.63963 g/s, about
    0.0914 g/s high (1.07%), with an interval of 0.060 to 0.123 g/s using
    three standard uncertainties for the reported inputs. The conversion from inlet readings
    to stagnation values includes a pressure correction of at most 0.05%. The collected mass and
    elapsed time are independent of the nozzle formula.
    """
    source = "nist-sp-250-1046"
    # The calibration report gives 0.06% standard uncertainty in mass flow.
    observed = measured("8.5482(52) g/s", source)
    # Published standard uncertainties of 0.02% for pressure and 0.03% for temperature,
    # rounded up in the last digit. The throat diameter is nominal.
    pressure = measured("200.44(5) kPa", source)
    temperature = measured("294.72(9) K", source)
    diameter = quantity("0.48283 cm")
    area = pi * diameter**2 / 4
    gas_constant = _constants.gas_constant / quantity("28.9646 g/mol")
    case = (exact("7/5"), pressure, temperature, gas_constant, area)
    ideal = _sonic_mass_flow(*case)
    excess = ideal - observed
    return (
        choked_mass_flow(*case, ideal)
        and not choked_mass_flow(*case, observed)
        and not choked_mass_flow.applies(*case[:-1], 0 * area, observed)
        and quantity("0.060 g/s") < excess < quantity("0.123 g/s")
    )
