"""Normal shocks in a calorically perfect gas, from the three Euler flux balances.

A normal shock is a stationary planar jump in the frame of the front. Velocities point
normal to it. The heat-capacity ratio `index` is constant on both sides. The density and speed are
in units of their upstream values. The pressures are in units of upstream density times
upstream speed squared, so gamma times the upstream pressure equals 1/M².

See NACA Report 1135, section I, equations (84) through (101).
https://www.nasa.gov/wp-content/uploads/2023/03/equations-tables-charts-compressibleflow-report-1135.pdf
"""

_EULER_REFERENCE = "NACA Report 1135, sec. I, https://ntrs.nasa.gov/citations/19930091059"
_euler = use("compressible_flow")
_gases = use("gases")
_gas_constant = use("constants").gas_constant
_g, _q = unknown("index"), unknown("upstream_pressure")
_d, _v, _p = unknown("density_ratio"), unknown("speed_ratio"), unknown("scaled_pressure")
_jump = (_g, _q, _d, _v, _p)
_example = [
    _g == exact("7/5"),
    _q == exact("5/28"),
    _d == exact("8/3"),
    _v == exact("3/8"),
    _p == exact("45/56"),
]


def _flux_range(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The index exceeds one, densities and speeds are positive, and pressures are nonnegative."""
    return (
        index > 1,
        upstream_pressure >= 0,
        density_ratio > 0,
        speed_ratio > 0,
        scaled_pressure >= 0,
    )


def _normal(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The flux range with gamma times upstream pressure below one and a change in speed."""
    return (
        *_flux_range(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure),
        index * upstream_pressure < 1,
        (speed_ratio - 1) ** 2 > 0,
    )


# Choose upstream density and speed 1 in SI units.
# Every positive upstream density and speed gives these same dimensionless equations.
_upstream_density = quantity("1 kg m^-3")
_downstream_density = _d * _upstream_density
_upstream_speed = quantity("1 m/s")
_downstream_speed = _v * _upstream_speed
_upstream_pressure = _q * quantity("1 Pa")
_downstream_pressure = _p * quantity("1 Pa")
_mass = (
    _euler.euler_mass_flux,
    (
        _upstream_density,
        _upstream_speed,
        _downstream_density,
        _downstream_speed,
    ),
)
_states = (
    _upstream_density,
    _upstream_speed,
    _upstream_pressure,
    _downstream_density,
    _downstream_speed,
    _downstream_pressure,
)
_momentum = (_euler.euler_momentum_flux, _states)
_energy = (_euler.euler_energy_flux, (_g, *_states))


@law(when=_flux_range, over=_jump, from_=[_mass, _momentum], example=_example)
def shock_momentum(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The momentum flux after eliminating the downstream density with the mass flux."""
    return scaled_pressure == upstream_pressure + 1 - speed_ratio


@law(when=_flux_range, over=_jump, from_=[_mass, _energy], example=_example)
def shock_energy(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The energy flux after eliminating the downstream density with the mass flux."""
    return 2 * index * scaled_pressure * speed_ratio + (index - 1) * speed_ratio**2 == (
        2 * index * upstream_pressure + index - 1
    )


@law(when=_normal, over=_jump, from_=[shock_momentum, shock_energy], example=_example)
def normal_shock_velocity(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The downstream speed ratio is (gamma - 1 + 2/M^2) / (gamma + 1).

    This also gives the inverse density ratio by the mass flux balance. The range includes the
    cold upstream limit 1/M^2 = 0, understood as a continuous extension. Both densities and
    speeds are positive and the downstream pressure is nonnegative.
    """
    # The excluded equal-speed state is the other root of the flux equations.
    return (speed_ratio - 1) * (
        (index + 1) * speed_ratio - (index - 1 + 2 * index * upstream_pressure)
    ) == 0


@law(when=_normal, over=_jump, from_=[shock_momentum, shock_energy], example=_example)
def normal_shock_pressure(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The downstream pressure is (2 - (gamma - 1) q) / (gamma + 1), in upstream ram units.

    The upstream flow is supersonic, including the cold limit, the index exceeds one, both
    densities and speeds are positive, and the downstream pressure is nonnegative. The shock
    changes speed.
    """
    return (speed_ratio - 1) * (
        (index + 1) * scaled_pressure - 2 + (index - 1) * upstream_pressure
    ) == 0


@law(when=_normal, over=_jump, from_=[_mass, normal_shock_velocity], example=_example)
def normal_shock_density(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure):
    """The density ratio is (gamma + 1) / (gamma - 1 + 2/M^2).

    The supplied states have positive densities and speeds, nonnegative pressures, and
    different speeds, with gamma times upstream pressure below one and gamma above one.
    """
    return (speed_ratio - 1) * (
        (index - 1 + 2 * index * upstream_pressure) * density_ratio - (index + 1)
    ) == 0


_t = unknown("temperature_ratio")
_m2 = unknown("downstream_mach_squared")
_one_volume = quantity("1 m^3")
_one_mole = quantity("1 mol")
_one_pressure = quantity("1 Pa")
_kelvins_per_scaled_pressure = _one_pressure * _one_volume / (_gas_constant * _one_mole)


def _temperature_range(
    index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure, ratio
):
    """The normal-shock range with positive pressures and temperature ratio."""
    return (
        *_normal(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure),
        upstream_pressure > 0,
        scaled_pressure > 0,
        ratio > 0,
    )


@law(
    when=_temperature_range,
    over=(*_jump, _t),
    from_=[
        _mass,
        (
            _gases.ideal_gas,
            (
                _p * _one_pressure,
                _v * _one_volume,
                _one_mole,
                _t * _q * _kelvins_per_scaled_pressure,
            ),
        ),
    ],
    example=[*_example, _t == exact("27/16")],
)
def normal_shock_temperature(
    index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure, ratio
):
    """The temperature ratio is the static pressure ratio divided by the density ratio.

    The same material has a specific volume proportional to its speed by mass conservation.
    The upstream and downstream pressures and temperature ratio are positive. The remaining
    conditions are those of the normal shock.
    """
    return upstream_pressure * density_ratio * ratio == scaled_pressure


def _mach_range(
    index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure, mach_squared
):
    """The normal-shock range with positive downstream pressure and Mach number squared."""
    return (
        *_normal(index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure),
        scaled_pressure > 0,
        mach_squared > 0,
    )


@law(
    when=_mach_range,
    over=(*_jump, _m2),
    source=_EULER_REFERENCE,
)
def _downstream_mach_definition(
    index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure, mach_squared
):
    """Mach squared is downstream speed squared divided by gamma times p/rho."""
    return index * scaled_pressure * mach_squared == density_ratio * speed_ratio**2


@law(
    when=_mach_range,
    over=(*_jump, _m2),
    from_=[_mass, _downstream_mach_definition],
    example=[*_example, _m2 == exact("1/3")],
)
def normal_shock_mach(
    index, upstream_pressure, density_ratio, speed_ratio, scaled_pressure, mach_squared
):
    """Downstream Mach squared is the speed ratio divided by gamma times scaled pressure.

    The downstream pressure and Mach number squared are positive. The remaining conditions
    are those of the normal shock, including the cold upstream limit.
    """
    return index * scaled_pressure * mach_squared == speed_ratio


def _entropy_range(index, mach_squared):
    """The index exceeds one and the nontrivial jump has positive pressure on both sides."""
    return index > 1 and mach_squared > 0 and 2 * index * mach_squared > index - 1


@law(
    when=_entropy_range,
    source=(
        "NACA Report 1135, Equations, Tables, and Charts for Compressible Flow, "
        "https://ntrs.nasa.gov/citations/19930091059, normal shock waves, equations (84)-(86) "
        "and the entropy change across the shock"
    ),
)
def normal_shock_entropy_rises(index, mach_squared):
    """Specific entropy rises exactly when the upstream Mach number exceeds one.

    Evaluate the nontrivial planar jump in a gas with constant heat capacity ratio above
    one. Both pressures are positive. The polynomial test uses the sign rather than
    subtracting two nearly equal logarithms near Mach one.

    In units of specific heat at constant volume the jump is log(p2/p1) minus gamma
    times log(rho2/rho1). It vanishes at Mach one. Its derivative in upstream Mach
    squared is certified below and is everywhere positive except at Mach one.
    Integrating on either side shows that the entropy decreases on the expansion
    branch, so the second law allows only compression shocks. A single named-law
    certificate combining this integral sign with the Euler flux balances waits on #321.
    """
    return mach_squared > 1


def _entropy_jump(index, mach_squared):
    """The entropy jump per unit specific heat at constant volume."""
    pressure = 2 * index * mach_squared - (index - 1)
    specific_volume = (index - 1) * mach_squared + 2
    return (
        log(pressure)
        - log(index + 1)
        - index * (log(index + 1) + log(mach_squared) - log(specific_volume))
    )


_m1 = unknown("upstream_mach_squared")


@theorem
def entropy_slope_on_the_nontrivial_branch():
    """Certify the entropy slope for every upstream Mach number with positive pressures."""
    pressure = 2 * _g * _m1 - (_g - 1)
    specific_volume = (_g - 1) * _m1 + 2
    with given(_g > 1, _m1 > 0, pressure > 0, example=[_g == exact("7/5"), _m1 == 4]):
        assert specific_volume > 0
        assert _g + 1 > 0
        slope = change(_entropy_jump(_g, _m1), [(_m1, 1)])
        return show(
            slope == 2 * _g * (_g - 1) * (_m1 - 1) ** 2 / (_m1 * pressure * specific_volume)
        )


@theorem
def entropy_slope_is_strict_away_from_sonic():
    """The entropy slope has positive numerator and denominator on either side of Mach one."""
    pressure = 2 * _g * _m1 - (_g - 1)
    specific_volume = (_g - 1) * _m1 + 2
    with given(
        _g > 1,
        _m1 > 0,
        pressure > 0,
        (_m1 - 1) ** 2 > 0,
        example=[_g == exact("7/5"), _m1 == 4],
    ):
        return show(_m1 * pressure * specific_volume > 0, using=[specific_volume > 0]) and show(
            2 * _g * (_g - 1) * (_m1 - 1) ** 2 > 0, using=[_g > 0, _g - 1, _m1 - 1]
        )


@theorem
def the_reverse_jump_loses_entropy():
    """Mach 2 air gains entropy, and its reverse jump from Mach sqrt(1/3) loses it."""
    gamma = exact("7/5")
    reverse = exact("1/3")
    return (
        normal_shock_entropy_rises(gamma, 4)
        and not normal_shock_entropy_rises(gamma, reverse)
        and not normal_shock_entropy_rises(gamma, 1)
        and not normal_shock_entropy_rises.applies(gamma, exact("1/10"))
        and _entropy_jump(gamma, 4) > 0 > _entropy_jump(gamma, reverse)
    )


@theorem
def the_finite_jump_converges_to_the_cold_front():
    """The deviations from the cold jump are proportional to upstream ram-scaled pressure.

    Substitute the speed, pressure and density ratios already derived from the Euler fluxes.
    The density deviation has a denominator that approaches the positive value
    (gamma - 1)². The three deviations therefore vanish at fixed gamma > 1 as Mach
    number tends to infinity.
    """
    with given(_g > 1, _q > 0, _g * _q < 1, example=_example[:2]):
        cold_speed = (_g - 1) / (_g + 1)
        cold_pressure = 2 / (_g + 1)
        cold_density = (_g + 1) / (_g - 1)
        speed = (_g - 1 + 2 * _g * _q) / (_g + 1)
        pressure = (2 - (_g - 1) * _q) / (_g + 1)
        density = 1 / speed
        return (
            show(speed - cold_speed == 2 * _g * _q / (_g + 1))
            and show(cold_pressure - pressure == (_g - 1) * _q / (_g + 1))
            and show(
                cold_density - density
                == 2 * _g * (_g + 1) * _q / ((_g - 1) * (_g - 1 + 2 * _g * _q))
            )
        )


@theorem
def air_at_mach_two_and_at_the_cold_limit():
    """At Mach 2, air is compressed by 8/3 and its static pressure rises by 9/2."""
    gamma = exact("7/5")
    finite = (gamma, exact("5/28"), exact("8/3"), exact("3/8"), exact("45/56"))
    cold = (gamma, 0, 6, exact("1/6"), exact("5/6"))
    sonic = (gamma, exact("5/7"), 1, 1, exact("5/7"))
    empty = (gamma, exact("5/28"), 0, exact("3/8"), exact("45/56"))
    square = exact("1/3")
    return (
        all(
            item(*finite) and item(*cold) and not item.applies(*sonic)
            for item in (normal_shock_velocity, normal_shock_pressure, normal_shock_density)
        )
        and normal_shock_temperature(*finite, exact("27/16"))
        and normal_shock_mach(*finite, square)
        and _downstream_mach_definition(*finite, square)
        and not _downstream_mach_definition.applies(*sonic, square)
        and all(
            balance(*finite) and not balance.applies(*empty)
            for balance in (shock_momentum, shock_energy)
        )
        and not normal_shock_temperature.applies(*cold, 1)
        and not normal_shock_mach.applies(*sonic, 1)
    )
