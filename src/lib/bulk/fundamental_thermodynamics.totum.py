"""The differential relations of a homogeneous one-component thermodynamic phase.

The internal energy is extensive in entropy, volume, and amount. Euler's relation
holds under that assumption. Along a differentiable equilibrium path, the fundamental
differential and the differential of Euler's relation give the same energy change.
Their difference is the Gibbs-Duhem relation for the intensive variables.

For the thermodynamic premises see University of Rochester PHY 418, unit 1-3.
https://www.pas.rochester.edu/~stte/phy418S21/units/unit_1-3.pdf
"""

use("sources")

_SOURCE = "University of Rochester PHY 418, unit 1-3, Gibbs-Duhem relation"
_s, _v, _n = unknown("S", "J/K"), unknown("V", "m^3"), unknown("N", "mol")
_t, _p, _mu = unknown("T", "K"), unknown("P", "Pa"), unknown("mu", "J/mol")
_ds, _dv, _dn = unknown("dS", "J/K"), unknown("dV", "m^3"), unknown("dN", "mol")
_dt, _dp, _dmu = unknown("dT", "K"), unknown("dP", "Pa"), unknown("dmu", "J/mol")
_du = unknown("dU", "J")
_phase = (_s, _v, _n, _t, _p, _mu, _ds, _dv, _dn, _dt, _dp, _dmu, _du)
_case = [
    _s == quantity("1 J/K"),
    _v == quantity("1 m^3"),
    _n == quantity("1 mol"),
    _t == quantity("1 K"),
    _p == quantity("1 Pa"),
    _mu == quantity("1 J/mol"),
    _ds == quantity("1 J/K"),
    _dv == quantity("1 m^3"),
    _dn == quantity("1 mol"),
    _dt == quantity("1 K"),
    _dp == quantity("1 Pa"),
    _dmu == 0,
    _du == quantity("1 J"),
]


def _positive_phase(s, v, n, t, p, mu, ds, dv, dn, dt, dp, dmu, du):
    """Temperature, volume, and amount are positive."""
    return t > 0, v > 0, n > 0


@law(when=_positive_phase, over=_phase, source=_SOURCE, example=_case)
def fundamental_differential(s, v, n, t, p, mu, ds, dv, dn, dt, dp, dmu, du):
    """The first differential of internal energy is T dS minus P dV plus μ dN."""
    return du == t * ds - p * dv + mu * dn


_u = unknown("U", "J")


def _extensive_phase(s, v, n, t, p, mu, u):
    """Temperature, volume, and amount are positive."""
    return t > 0, v > 0, n > 0


@law(
    when=_extensive_phase,
    over=(_s, _v, _n, _t, _p, _mu, _u),
    from_=[(fundamental_differential, (_s, _v, _n, _t, _p, _mu, _s, _v, _n, 0, 0, 0, _u))],
)
def euler_energy(s, v, n, t, p, mu, u):
    """For an extensive phase, U = TS - PV + μN.

    Scale S, V, and N together. Homogeneity of degree one makes the
    energy derivative along that scaling equal to U.
    """
    return u == t * s - p * v + mu * n


@law(when=_positive_phase, over=_phase, source=_SOURCE, example=_case)
def euler_differential(s, v, n, t, p, mu, ds, dv, dn, dt, dp, dmu, du):
    """Differentiate U = TS - PV + μN, the Euler relation of an extensive phase."""
    rates = [(s, ds), (v, dv), (n, dn), (t, dt), (p, dp), (mu, dmu)]
    return du == change(t * s - p * v + mu * n, rates)


@law(
    when=_positive_phase,
    over=_phase,
    from_=[fundamental_differential, euler_differential],
    example=_case,
)
def gibbs_duhem(s, v, n, t, p, mu, ds, dv, dn, dt, dp, dmu, du):
    """In one extensive phase, the changes of T, P and μ obey S dT - V dP + N dμ = 0."""
    return s * dt - v * dp + n * dmu == 0


@theorem
def two_differentials_agree_for_a_phase():
    """Check the equation and its range on exact cases."""
    valid = tuple(
        quantity(text)
        for text in (
            "1 J/K",
            "1 m^3",
            "1 mol",
            "1 K",
            "1 Pa",
            "1 J/mol",
            "1 J/K",
            "1 m^3",
            "1 mol",
            "1 K",
            "1 Pa",
            "0 J/mol",
            "1 J",
        )
    )
    invalid = (*valid[:1], quantity("0 m^3"), *valid[2:])
    laws = [fundamental_differential, euler_differential, gibbs_duhem]
    return (
        all(item.applies(*valid) and item(*valid) for item in laws)
        and all(not item.applies(*invalid) for item in laws)
        and euler_energy(*valid[:6], valid[-1])
        and not euler_energy.applies(*invalid[:6], invalid[-1])
    )


_components = unknown("C")
_phases = unknown("P")
_fields = unknown("fields")
_constraints = unknown("constraints")
_freedom = unknown("freedom")
_counts = (_components, _phases, _fields, _constraints, _freedom)
_triple = [_components == 1, _phases == 3, _fields == 3, _constraints == 3, _freedom == 0]
_PHASE_SOURCE = "TU Delft Introduction to Particle and Continuum Physics, §14.9"
# https://interactivetextbooks.tudelft.nl/nb1140/content/entropy.html


def _coexist(components, phases, fields, constraints, freedom):
    """At least one component and at least one phase coexist."""
    return components >= 1, phases >= 1


@law(when=_coexist, over=_counts, source=_PHASE_SOURCE)
def phase_field_count(components, phases, fields, constraints, freedom):
    """Coexisting phases share temperature, pressure, and one chemical potential per component."""
    return fields == components + 2


@law(when=_coexist, over=_counts, source=_PHASE_SOURCE)
def one_constraint_per_phase(components, phases, fields, constraints, freedom):
    """Each homogeneous phase contributes one Gibbs-Duhem relation.

    Count the constraints in the case where those relations are independent.
    """
    return constraints == phases


@law(when=_coexist, over=_counts, source=_PHASE_SOURCE)
def freedom_after_constraints(components, phases, fields, constraints, freedom):
    """Independent constraints each remove one degree of freedom."""
    return freedom == fields - constraints


_phase_premises = [phase_field_count, one_constraint_per_phase, freedom_after_constraints]


@law(when=_coexist, over=_counts, from_=_phase_premises, example=_triple)
def gibbs_phase_rule(components, phases, fields, constraints, freedom):
    """The intensive freedom of coexisting phases is C - P + 2 under independent constraints."""
    return freedom == components - phases + 2


@theorem
def one_component_has_no_intensive_freedom_at_its_triple_point():
    """Three phases of one component leave no independent intensive coordinate."""
    laws = [*_phase_premises, gibbs_phase_rule]
    triple = (1, 3, 3, 3, 0)
    return all(item.applies(*triple) and item(*triple) for item in laws) and all(
        not item.applies(1, 0, 3, 0, 3) for item in laws
    )


# Hold N fixed in these four relations. Use the Jacobian of (T, P) with respect
# to (S, V) to hold the named variable fixed without globally inverting U.
def _energy_slopes(energy, s, v):
    temperature = change(energy, [(s, 1)])
    pressure = -change(energy, [(v, 1)])
    return (
        change(temperature, [(s, 1)]),
        change(temperature, [(v, 1)]),
        change(pressure, [(s, 1)]),
        change(pressure, [(v, 1)]),
    )


def _smooth_energy(energy, s, v, n):
    """A twice continuously differentiable energy formula at positive amount."""
    return bool(n > 0)


def _pressure_coordinate(energy, s, v, n):
    """A smooth energy formula at positive amount with P_V nonzero at fixed S."""
    _, _, _, p_v = _energy_slopes(energy, s, v)
    return bool(n > 0) and bool(p_v**2 > 0)


def _temperature_coordinate(energy, s, v, n):
    """A smooth energy formula at positive amount with T_S nonzero at fixed V."""
    t_s, _, _, _ = _energy_slopes(energy, s, v)
    return bool(n > 0) and bool(t_s**2 > 0)


def _temperature_pressure_coordinates(energy, s, v, n):
    """A twice continuously differentiable energy formula at positive amount with a nonsingular
    (T, P) Jacobian.
    """
    t_s, t_v, p_s, p_v = _energy_slopes(energy, s, v)
    return bool(n > 0) and bool((t_s * p_v - t_v * p_s) ** 2 > 0)


@law(
    when=_smooth_energy,
    source="Arovas, Thermodynamics and Statistical Mechanics, §2.8, Maxwell Relations",
)
def maxwell_internal_energy(energy, s, v, n):
    """At fixed amount, T_V at fixed S equals minus P_S at fixed V.

    Use T = U_S and P = -U_V from the fundamental differential. The two
    mixed derivatives of U commute on a smooth patch. Nested change checks
    a supplied formula. A named derivation needs formula-valued law parameters (see #321).
    """
    _, t_v, p_s, _ = _energy_slopes(energy, s, v)
    return t_v == -p_s


@law(
    when=_pressure_coordinate,
    source="Arovas, Thermodynamics and Statistical Mechanics, §2.8, Maxwell Relations",
)
def maxwell_enthalpy(energy, s, v, n):
    """At fixed amount, T_P at fixed S equals V_S at fixed P.

    In dH = T dS + V dP, use P as a local coordinate. Solving dP =
    P_S dS + P_V dV gives the two slopes, T_V/P_V and -P_S/P_V.
    Their numerators agree by commuting mixed derivatives of U.
    A named derivation needs formula-valued law parameters (see #321).
    """
    _, t_v, p_s, p_v = _energy_slopes(energy, s, v)
    return t_v / p_v == -p_s / p_v


@law(
    when=_temperature_coordinate,
    source="Arovas, Thermodynamics and Statistical Mechanics, §2.8, Maxwell Relations",
)
def maxwell_helmholtz(energy, s, v, n):
    """At fixed amount, S_V at fixed T equals P_T at fixed V.

    In dA = -S dT - P dV, use T as a local coordinate. Solving dT =
    T_S dS + T_V dV gives -T_V/T_S and P_S/T_S. The numerators
    agree by commuting mixed derivatives of U.
    A named derivation needs formula-valued law parameters (see #321).
    """
    t_s, t_v, p_s, _ = _energy_slopes(energy, s, v)
    return -t_v / t_s == p_s / t_s


@law(
    when=_temperature_pressure_coordinates,
    source="Arovas, Thermodynamics and Statistical Mechanics, §2.8, Maxwell Relations",
)
def maxwell_gibbs(energy, s, v, n):
    """At fixed amount, S_P at fixed T equals minus V_T at fixed P.

    In dG = -S dT + V dP, invert the local (T, P) Jacobian to get
    S_P = -T_V/det and V_T = -P_S/det. The numerators of S_P and
    minus V_T agree by commuting mixed derivatives of U.
    A named derivation needs formula-valued law parameters (see #321).
    """
    t_s, t_v, p_s, p_v = _energy_slopes(energy, s, v)
    determinant = t_s * p_v - t_v * p_s
    return -t_v / determinant == p_s / determinant


@theorem
def maxwell_relations_for_an_extensive_energy_with_coupled_entropy_and_volume():
    """Check all four on a homogeneous formula for every positive amount."""
    s, v = unknown("S", above=0), unknown("V", above=0)
    n = unknown("N", above=0)
    # Coordinates and energy are expressed in fixed reference units.
    energy = (2 * s**2 + s * v + 3 * v**2) / n
    return (
        show(maxwell_internal_energy(energy, s, v, n))
        and show(maxwell_enthalpy(energy, s, v, n))
        and show(maxwell_helmholtz(energy, s, v, n))
        and show(maxwell_gibbs(energy, s, v, n))
    )


@theorem
def maxwell_coordinates_refuse_singular_transformations():
    """Only regular local changes of coordinates have the transformed slopes."""
    s, v, n = (unknown(name, above=0) for name in ("S", "V", "N"))
    coupled = s**2 + s * v + v**2
    degenerate = (s + v) ** 2
    return (
        maxwell_internal_energy.applies(coupled, s, v, n)
        and maxwell_enthalpy.applies(coupled, s, v, n)
        and maxwell_helmholtz.applies(coupled, s, v, n)
        and maxwell_gibbs.applies(coupled, s, v, n)
        and not maxwell_internal_energy.applies(coupled, s, v, 0)
        and not maxwell_enthalpy.applies(s**2, s, v, n)
        and not maxwell_helmholtz.applies(v**2, s, v, n)
        and not maxwell_gibbs.applies(degenerate, s, v, n)
    )


# The fixed-amount energy Hessian is [[a, b], [b, c]]. Its positive
# definiteness is the local, nondegenerate convexity test in S and V.
_a = unknown("U_SS", "K^2/J")
_b = unknown("U_SV", "K/m^3")
_c = unknown("U_VV", "Pa/m^3")
_cv, _cp = unknown("Cv", "J/K"), unknown("Cp", "J/K")
_kappa = unknown("kappa_T", "Pa^-1")
_RESPONSE_SOURCE = "David Tong, Statistical Physics, §4.4.2 and §4.4.3"
# https://www.damtp.cam.ac.uk/user/tong/statphys/S4.html


def _positive_response_temperature(t, *responses):
    """Positive temperature."""
    return t > 0


def _positive_response_phase(t, *responses):
    """Positive contextual volume and amount."""
    v, n, _ = responses[-3:]
    return v > 0, n > 0


_entropy_unit = quantity("1 J/K")
_hessian_step = quantity("1 J m^3 K^-1 Pa^-1")
_pressure_step_s = _c * _hessian_step
_pressure_step_v = -_b * _hessian_step


@law(
    when=_positive_response_temperature,
    over=(_t, _a, _cv),
    context=(_v, _n, _p),
    assuming=_positive_response_phase,
    from_=[
        (
            fundamental_differential,
            (
                0,
                _v,
                _n,
                _t,
                _p,
                0,
                _entropy_unit,
                0,
                0,
                0,
                0,
                0,
                _cv * _a * _entropy_unit,
            ),
        )
    ],
)
def constant_volume_response(t, a, cv):
    """At fixed V and N, dU = T dS and dT = U_SS dS, so Cv U_SS = T."""
    return cv * a == t


@law(
    when=_positive_response_temperature,
    over=(_t, _a, _b, _c, _cp),
    context=(_v, _n, _p),
    assuming=_positive_response_phase,
    from_=[
        (
            fundamental_differential,
            (
                0,
                _v,
                _n,
                _t,
                _p,
                0,
                _pressure_step_s,
                _pressure_step_v,
                0,
                0,
                0,
                0,
                _cp * (_a * _c - _b**2) * _hessian_step - _p * _pressure_step_v,
            ),
        )
    ],
)
def constant_pressure_response(t, a, b, c, cp):
    """At fixed P and N, dH = T dS and b dS + c dV = 0.

    Eliminating dV from dT = a dS + b dV gives Cp (ac - b²) = T c.
    """
    return cp * (a * c - b**2) == t * c


@law(
    always=(
        "It is an identity of the three defining relations, which hold for any change at fixed "
        "temperature and amount."
    ),
    over=(_v, _a, _b, _c, _kappa),
    source=_RESPONSE_SOURCE,
)
def isothermal_compression_response(v, a, b, c, kappa):
    """At fixed T and N, eliminate dS from a dS + b dV = 0 and dP = -b dS - c dV.

    The defining equation dV = -V κ_T dP then gives V κ_T (ac - b²) = a.
    """
    return v * kappa * (a * c - b**2) == a


def _regular_responses(t, a, b, c, cv, cp):
    """Positive temperature, nonzero U_SS, and a nonsingular fixed-amount energy Hessian."""
    return t > 0, a**2 > 0, (a * c - b**2) ** 2 > 0


@law(
    when=_regular_responses,
    over=(_t, _a, _b, _c, _cv, _cp),
    from_=[
        (constant_volume_response, (_t, _a, _cv, quantity("1 m^3"), quantity("1 mol"), 0)),
        (
            constant_pressure_response,
            (_t, _a, _b, _c, _cp, quantity("1 m^3"), quantity("1 mol"), 0),
        ),
    ],
)
def heat_capacity_difference(t, a, b, c, cv, cp):
    """Cp - Cv equals T b² / (a (ac - b²)), written without division.

    This is T (∂P/∂T)_V (∂V/∂T)_P at fixed amount. Here a, b and c
    are U_SS, U_SV and U_VV. Use local (T,V) and (T,P) coordinates.
    """
    return (cp - cv) * a * (a * c - b**2) == t * b**2


def _thermally_convex(t, a, cv):
    """Positive temperature and positive entropy curvature at fixed volume and amount."""
    return t > 0, a > 0


@law(
    when=_thermally_convex,
    over=(_t, _a, _cv),
    from_=[(constant_volume_response, (_t, _a, _cv, quantity("1 m^3"), quantity("1 mol"), 0))],
)
def thermal_stability(t, a, cv):
    """Positive entropy curvature of U gives positive heat capacity Cv."""
    return cv > 0


def _mechanically_convex(v, a, b, c, kappa):
    """Positive volume and a positive definite fixed-amount energy Hessian."""
    return v > 0, a > 0, a * c - b**2 > 0


@law(
    when=_mechanically_convex,
    over=(_v, _a, _b, _c, _kappa),
    from_=[isothermal_compression_response],
)
def mechanical_stability(v, a, b, c, kappa):
    """Positive definite curvature at fixed amount gives positive isothermal compressibility."""
    return kappa > 0


# A tangent to an isenthalp has dU = -P dV - V dP. The Gibbs Maxwell
# relation gives dS = (Cp/T) dT - (∂V/∂T)_P dP.
_alpha = unknown("V_T at P", "m^3/K")
_jt = unknown("mu_JT", "K/Pa")
_kelvin, _pascal = quantity("1 K"), quantity("1 Pa")
_throttle_example = [
    _v == quantity("1 m^3"),
    _n == quantity("1 mol"),
    _t == _kelvin,
    _cp == quantity("1 J/K"),
    _alpha == quantity("1 m^3/K"),
    _jt == 0,
]


def _throttle_range(v, n, t, cp, alpha, jt):
    """Positive volume, amount, temperature, and isobaric heat capacity."""
    return v > 0, n > 0, t > 0, cp > 0


_hp = unknown("H_P at T", "m^3")


def _enthalpy_response_range(v, n, t, alpha, hp):
    """Positive volume, amount, and temperature."""
    return v > 0, n > 0, t > 0


@law(
    when=_enthalpy_response_range,
    over=(_v, _n, _t, _alpha, _hp),
    context=(_p, _dv),
    from_=[
        (
            fundamental_differential,
            (
                0,
                _v,
                _n,
                _t,
                _p,
                0,
                -_alpha * _pascal,
                _dv,
                0,
                0,
                _pascal,
                0,
                (_hp - _v) * _pascal - _p * _dv,
            ),
        )
    ],
)
def isothermal_enthalpy_response(v, n, t, alpha, hp):
    """At fixed T and N, H_P = V - T V_T, where V_T is at fixed P.

    The fundamental differential gives dH = T dS + V dP for fixed N.
    The Gibbs Maxwell relation gives dS = -V_T dP at fixed T.
    The certificate substitutes that slope in the fundamental differential.
    Naming the formula-based Maxwell law as a premise needs formula-valued law parameters (#321).
    """
    return hp == v - t * alpha


@law(
    when=_throttle_range,
    over=(_v, _n, _t, _cp, _alpha, _jt),
    example=_throttle_example,
    from_=[(isothermal_enthalpy_response, (_v, _n, _t, _alpha, -_cp * _jt, 0, 0))],
)
def joule_thomson_coefficient(v, n, t, cp, alpha, jt):
    """The isenthalpic temperature slope is (T (∂V/∂T)_P - V)/Cp.

    A fixed-amount isenthalp has Cp dT + H_P dP = 0, by the definition of
    Cp as the isobaric enthalpy slope. Thus H_P = -Cp μ_JT on this tangent.
    """
    return cp * jt == t * alpha - v


_gases = use("gases")
_r = use("constants").gas_constant


def _ideal_throttle_range(p, v, n, t, cp, alpha, jt):
    """Positive pressure, volume, amount, temperature, heat capacity, and isobaric volume slope."""
    return p > 0, v > 0, n > 0, t > 0, cp > 0, alpha > 0


@law(
    when=_ideal_throttle_range,
    over=(_p, _v, _n, _t, _cp, _alpha, _jt),
    example=[*_throttle_example, _p == _r * quantity("1 mol K/m^3")],
    from_=[
        (_gases.helmholtz_ideal_pressure, (_p, _v, _n, _t)),
        (_gases.helmholtz_ideal_pressure, (_p, _alpha * _kelvin, _n, _kelvin)),
        (joule_thomson_coefficient, (_v, _n, _t, _cp, _alpha, _jt)),
    ],
)
def ideal_gas_throttling(p, v, n, t, cp, alpha, jt):
    """Throttling an ideal gas leaves its temperature unchanged.

    At fixed pressure V is linear in T. Its temperature slope alpha is
    its volume at one kelvin divided by one kelvin, at the same P and N.
    """
    return jt == 0


_attraction = unknown("a", "Pa m^6/mol^2")
_excluded = unknown("b", "m^3/mol")
_density = unknown("molar density", "mol/m^3")
_scaled_slope = unknown("scaled inversion numerator", "Pa m^6/mol^2")
_VDW_SOURCE = "University of Texas, Thermal Physics, Joule-Thomson Throttling"
# https://farside.ph.utexas.edu/teaching/sm1/Thermalhtml/node68.html


def _dilute_gas(t, attraction, excluded, density, scaled_slope):
    """Positive T, a and b, and molar density from zero up to but below 1/b."""
    return t > 0, attraction > 0, excluded > 0, density >= 0, 1 - excluded * density > 0


@law(
    when=_dilute_gas,
    over=(_t, _attraction, _excluded, _density, _scaled_slope),
    source=_VDW_SOURCE,
)
def van_der_waals_inversion_numerator(t, attraction, excluded, density, scaled_slope):
    """The scaled van der Waals inversion numerator is continuous down to zero density.

    Write P = R T rho/(1 - b rho) - a rho². At positive density, scale T P_T - rho P_rho
    by (1 - b rho)²/rho². The resulting polynomial extends to zero density.
    A zero on the gas branch with finite nonzero response is an inversion.
    The theorem below checks the derivative of real_pressure. A named
    premise that differentiates a pressure law needs formula-valued law parameters (#321).
    """
    return scaled_slope == 2 * attraction * (1 - excluded * density) ** 2 - _r * t * excluded


def _inversion_limit(t, attraction, excluded):
    """Positive temperature and positive van der Waals constants a and b."""
    return t > 0, attraction > 0, excluded > 0


@law(
    when=_inversion_limit,
    over=(_t, _attraction, _excluded),
    example=[
        _t == 2 * _gases.nitrogen.attraction / (_r * _gases.nitrogen.size),
        _attraction == _gases.nitrogen.attraction,
        _excluded == _gases.nitrogen.size,
    ],
    from_=[(van_der_waals_inversion_numerator, (_t, _attraction, _excluded, 0, 0))],
)
def dilute_van_der_waals_inversion(t, attraction, excluded):
    """The upper van der Waals inversion temperature as gas pressure tends to zero is 2a/(Rb).

    The gas branch becomes dilute. Continue the scaled numerator to zero
    density before setting it to zero, since the unscaled numerator vanishes
    there at every temperature. This model limit does not describe the lower branch.
    """
    return _r * t * excluded == 2 * attraction


@theorem
def inversion_numerator_comes_from_the_van_der_waals_pressure():
    """Differentiate the existing gas model at every positive density below its pole."""
    rho = unknown("rho", "mol/m^3", above=0)
    t = unknown("t", "K", above=0)
    a = unknown("a", "Pa m^6/mol^2", above=0)
    b = unknown("b", "m^3/mol", above=0)
    free = 1 - b * rho
    with given(free > 0):
        amount = quantity("1 mol")
        gas = thing("van der Waals parameters", attraction=a, size=b)
        pressure = _gases.real_pressure(amount / rho, amount, t, gas)
        numerator = t * change(pressure, [(t, 1)]) - rho * change(pressure, [(rho, 1)])
        return show(van_der_waals_inversion_numerator(t, a, b, rho, numerator * free**2 / rho**2))


# Zero in parentheses records the cited central value with no error bar in this comparison.
# The paper reports about 326 °C. It does not supply an uncertainty for the extrapolation.
_nitrogen_observed = measured("599.15(0) K", "deming-deming-1935")
_nitrogen_model = 2 * _gases.nitrogen.attraction / (_r * _gases.nitrogen.size)


@theorem
def nitrogen_inversion_temperature_is_overestimated():
    """Van der Waals gives about 852 K, about 252 K above the experimental estimate.

    Compare against the zero-pressure inversion estimate of W. Edwards Deming
    and Lola S. Deming (1935), Phys. Rev. 48, 448, based on nitrogen
    compressibility measurements and independent of the van der Waals prediction.
    https://doi.org/10.1103/PhysRev.48.448
    The bounds bracket the model's discrepancy from the reported central
    estimate and are not bounds on the experiment.
    """
    gas = _gases.nitrogen
    miss = _nitrogen_model - _nitrogen_observed
    return dilute_van_der_waals_inversion(_nitrogen_model, gas.attraction, gas.size) and quantity(
        "252 K"
    ) < miss < quantity("253 K")


@theorem
def thermodynamic_response_ranges_exclude_singular_or_unstable_states():
    """Check a coupled stable Hessian and cases where the response ranges fail."""
    t, v = quantity("6 K"), quantity("1 m^3")
    a, b, c = quantity("2 K^2/J"), quantity("1 K/m^3"), quantity("2 Pa/m^3")
    cv, cp, kappa = quantity("3 J/K"), quantity("4 J/K"), quantity("1 Pa^-1") * exact("2/3")
    return (
        constant_volume_response(t, a, cv)
        and constant_pressure_response(t, a, b, c, cp)
        and heat_capacity_difference(t, a, b, c, cv, cp)
        and thermal_stability(t, a, cv)
        and mechanical_stability(v, a, b, c, kappa)
        and not constant_volume_response.applies(0, a, cv)
        and not constant_pressure_response.applies(0, a, b, c, cp)
        and not heat_capacity_difference.applies(t, a / 4, b, c, cv, cp)
        and not thermal_stability.applies(t, -a, cv)
        and not mechanical_stability.applies(v, a, b, c / 8, kappa)
        and not dilute_van_der_waals_inversion.applies(t, _gases.nitrogen.attraction, 0)
    )


@theorem
def throttling_ranges_require_a_regular_gas_state():
    """Check ideal gas cancellation and the endpoints of the dilute gas domain."""
    v, n, t = quantity("1 m^3"), quantity("1 mol"), quantity("1 K")
    alpha, cp = v / t, quantity("1 J/K")
    p = _r * n * t / v
    a, b = _gases.nitrogen.attraction, _gases.nitrogen.size
    return (
        isothermal_enthalpy_response(v, n, t, alpha, 0)
        and not isothermal_enthalpy_response.applies(0, n, t, alpha, 0)
        and joule_thomson_coefficient(v, n, t, cp, alpha, 0)
        and not joule_thomson_coefficient.applies(v, n, t, 0, alpha, 0)
        and ideal_gas_throttling(p, v, n, t, cp, alpha, 0)
        and not ideal_gas_throttling.applies(0, v, n, t, cp, alpha, 0)
        and van_der_waals_inversion_numerator(t, a, b, 0, 2 * a - _r * t * b)
        and not van_der_waals_inversion_numerator.applies(t, a, b, 1 / b, 0)
    )
