"""Scalar Landau free energies and exact zero-field Ising decimation.

The order parameter is dimensionless. Coefficients and field express energy density
in one consistent unit. The quartic model is used near a continuous transition.
The quadratic coefficient is a positive constant times T - Tc when discussing
temperature exponents. The quartic and sextic coefficients are held fixed.
These are local models around the transition, with no universal temperature
window. The polynomials omit spatial fluctuations and regular backgrounds.

Quenched below the transition, the two ordered phases form domains that coarsen. A round domain
shrinks by its curvature alone, R^2 = R(0)^2 - 2 (d - 1) D t (Allen and Cahn), and the domains
grow as t^(1/2) when the order is not conserved and as t^(1/3) when it is (Bray 1994).

Source: Daniel Arovas, Thermodynamics and Statistical Mechanics, section 7.5.
https://phys.libretexts.org/Bookshelves/Thermodynamics_and_Statistical_Mechanics/Book%3A_Thermodynamics_and_Statistical_Mechanics_(Arovas)/07%3A_Mean_Field_Theory_of_Phase_Transitions/7.05%3A_Landau_Theory_of_Phase_Transitions
"""

_SOURCE = "Arovas, Thermodynamics and Statistical Mechanics, 7.5"

_a, _b, _m, _h = unknown("a"), unknown("b"), unknown("m"), unknown("h")
_state = (_a, _b, _m, _h)


def _potential(a, b, m, h):
    return a * m**2 / 2 + b * m**4 / 4 - h * m


def _stable(a, b, m, h):
    """The quartic coefficient is positive."""
    return b > 0


_energy = unknown("F")


def _stable_quartic(a, b, m, h, energy):
    """The quartic coefficient is positive in the near-transition quartic model."""
    return b > 0


@law(when=_stable_quartic, over=(*_state, _energy), source=_SOURCE)
def landau_free_energy(a, b, m, h, energy):
    """The excess free energy density is a m²/2 + b m⁴/4 - h m.

    The model retains a quadratic and a quartic term near a continuous
    transition. The zero of energy is the disordered state.
    """
    return energy == _potential(a, b, m, h)


@law(when=_stable, over=_state, source=_SOURCE)
def landau_stationarity(a, b, m, h):
    """A stationary order parameter makes the derivative of the quartic free energy vanish.

    This equilibrium premise uses the first-order minimum condition. The
    global minimum claims below compare the polynomial against every trial order.
    """
    return change(_potential(a, b, m, h), [(m, 1)]) == 0


def _critical(a, b, m, h):
    """The quartic coefficient is positive and the quadratic coefficient vanishes."""
    return b > 0, a == 0


@law(
    when=_critical,
    over=_state,
    from_=[landau_stationarity],
    example=[_a == 0, _b == 2, _m == 1, _h == 2],
)
def critical_isotherm(a, b, m, h):
    """At criticality the field is proportional to the cube of the order parameter, so δ = 3."""
    return h == b * m**3


def _ordered(a, b, m, h):
    """Positive quartic coefficient, zero field, and nonzero order."""
    return b > 0, h == 0, m != 0


@law(
    when=_ordered,
    over=_state,
    from_=[landau_stationarity],
    example=[_a == -2, _b == 2, _m == 1, _h == 0],
)
def ordered_zero_field(a, b, m, h):
    """At a nonzero zero-field stationary point, m squared varies as minus a, so β = 1/2."""
    return b * m**2 == -a


@theorem
def an_ordered_stationary_point_is_a_global_minimum():
    """Without a field the energy gap above an ordered state is a nonnegative square."""
    other = unknown("q")
    with given(_b > 0, _b * _m**2 == -_a, example=[_a == -2, _b == 2, _m == 1]):
        gap = _potential(_a, _b, other, 0) - _potential(_a, _b, _m, 0)
        return show(gap == _b * (other**2 - _m**2) ** 2 / 4) and show(gap >= 0)


@theorem
def critical_stationarity_gives_the_global_minimum():
    """At a = 0, every point on the critical isotherm minimizes the energy."""
    q = unknown("q")
    with given(_b > 0, _h == _b * _m**3, example=[_b == 2, _m == 1, _h == 2]):
        gap = _potential(0, _b, q, _h) - _potential(0, _b, _m, _h)
        factored_gap = _b * (q - _m) ** 2 * ((q + _m) ** 2 + 2 * _m**2) / 4
        return show(gap >= 0, using=[gap == factored_gap, factored_gap >= 0])


@theorem
def the_quartic_claims_have_exact_cases():
    """Check critical and ordered equilibria and an out-of-range state for each law."""
    critical = (0, 2, 1, 2)
    ordered = (-2, 2, 1, 0)
    return (
        landau_free_energy(*critical, -3 / 2)
        and not landau_free_energy.applies(0, 0, 1, 0, 0)
        and landau_stationarity(*critical)
        and critical_isotherm(*critical)
        and ordered_zero_field(*ordered)
        and not landau_stationarity.applies(0, 0, 1, 0)
        and not critical_isotherm.applies(*ordered)
        and not ordered_zero_field.applies(*critical)
    )


@theorem
def the_quartic_zero_field_minima_exist():
    """For a below zero the minima are opposite square roots, and otherwise only zero minimizes."""
    q = unknown("q")
    with given(_b > 0, example=[_b == 2, _a == -2]):
        if _a >= 0:
            if q == 0:
                return show(_potential(_a, _b, q, 0) == 0)
            return show(_potential(_a, _b, q, 0) > 0)
        m = sqrt(-_a / _b)
        gap = _potential(_a, _b, q, 0) - _potential(_a, _b, m, 0)
        show(m > 0)
        show(_b * m**2 == -_a)
        show(gap == _b * (q**2 - m**2) ** 2 / 4)
        return show(gap >= 0)


_a_rate, _m_rate, _h_rate = unknown("da"), unknown("dm"), unknown("dh")
_slope, _temperature, _critical_temperature = unknown("k"), unknown("T"), unknown("Tc")
_chi, _capacity = unknown("chi"), unknown("C")


def _fixed_positive_quartic(a, b, m, a_rate, m_rate, h_rate):
    """The quartic coefficient is fixed and positive along a differentiable stationary branch."""
    return b > 0


@law(
    when=_fixed_positive_quartic,
    over=(_a, _b, _m, _a_rate, _m_rate, _h_rate),
    source=_SOURCE,
)
def landau_stationary_differential(a, b, m, a_rate, m_rate, h_rate):
    """Differentiate quartic stationarity along a smooth branch of stationary states.

    The chain rule differentiates h = a m + b m³, where the right side
    is the order derivative of the zero-field free energy. Totum evaluates that polynomial
    derivative. A certificate that differentiates the implicit equilibrium
    identity along a branch awaits the analysis rules in tinyhumansai/totum#321.
    """
    internal_field = change(_potential(a, b, m, 0), [(m, 1)])
    return h_rate == change(internal_field, [(a, a_rate), (m, m_rate)])


def _above_transition(slope, b, temperature, critical_temperature, chi):
    """The temperature exceeds a positive critical temperature, with positive slope and quartic
    coefficient."""
    return slope > 0, b > 0, critical_temperature > 0, temperature > critical_temperature


@law(
    when=_above_transition,
    over=(_slope, _b, _temperature, _critical_temperature, _chi),
    from_=[
        (
            landau_stationary_differential,
            (_slope * (_temperature - _critical_temperature), _b, 0, 0, _chi, 1),
        )
    ],
    example=[_slope == 2, _b == 3, _temperature == 5, _critical_temperature == 4, _chi == 1 / 2],
)
def landau_curie_weiss(slope, b, temperature, critical_temperature, chi):
    """Above Tc, the zero-field susceptibility is 1/(k(T - Tc)), so gamma = 1.

    The order parameter responds to its conjugate field. This law gives the
    Curie-Weiss form within the quartic model, with Curie constant 1/k.
    """
    return slope * (temperature - critical_temperature) * chi == 1


def _nonzero_order(a, b, m, chi):
    """The quadratic coefficient is negative, the quartic coefficient positive, and the order
    nonzero."""
    return a < 0, b > 0, m != 0


@law(
    when=_nonzero_order,
    over=(_a, _b, _m, _chi),
    from_=[
        (ordered_zero_field, (_a, _b, _m, 0)),
        (landau_stationary_differential, (_a, _b, _m, 0, _chi, 1)),
    ],
    example=[_a == -3, _b == 3, _m == 1, _chi == 1 / 6],
)
def ordered_susceptibility(a, b, m, chi):
    """In either ordered state the zero-field susceptibility is 1/(-2a).

    With a = k(T - Tc) this gives gamma = 1 below Tc, with half the amplitude
    of the susceptibility above it.
    """
    return -2 * a * chi == 1


def _positive_thermal_coefficients(slope, b, temperature, critical_temperature, m, m_rate, cap):
    """The slope, quartic coefficient, and both absolute temperatures are positive."""
    return slope > 0, b > 0, temperature > 0, critical_temperature > 0


@law(
    when=_positive_thermal_coefficients,
    over=(_slope, _b, _temperature, _critical_temperature, _m, _m_rate, _capacity),
    source=_SOURCE,
)
def landau_thermal_response(slope, b, temperature, critical_temperature, m, m_rate, cap):
    """On a smooth zero-field equilibrium branch, the excess heat capacity is -T d²F/dT².

    Stationarity removes the order derivative from dF/dT. Differentiate
    the remaining partial temperature derivative along the branch. Totum
    takes the thermodynamic identity and the chain rule along that branch
    as premises (tinyhumansai/totum#321).
    """
    energy = _potential(slope * (temperature - critical_temperature), b, m, 0)
    temperature_slope = change(energy, [(temperature, 1)])
    return cap == -temperature * change(temperature_slope, [(m, m_rate), (temperature, 1)])


@law(
    when=_above_transition,
    over=(_slope, _b, _temperature, _critical_temperature, _capacity),
    from_=[
        (
            landau_thermal_response,
            (_slope, _b, _temperature, _critical_temperature, 0, 0, _capacity),
        )
    ],
    example=[_slope == 2, _b == 2, _temperature == 5, _critical_temperature == 4, _capacity == 0],
)
def disordered_heat_capacity(slope, b, temperature, critical_temperature, cap):
    """Above Tc the disordered state gives zero excess heat capacity."""
    return cap == 0


def _below_transition(slope, b, temperature, critical_temperature, cap):
    """The absolute temperature lies strictly between zero and the critical temperature, with
    positive slope and quartic coefficient."""
    return slope > 0, b > 0, temperature > 0, temperature < critical_temperature


def _ordered_branch(slope, b, temperature, critical_temperature, cap, m, m_rate):
    """The branch is one of the two ordered minima."""
    return m != 0


_thermal_state = (_slope, _b, _temperature, _critical_temperature, _capacity)
_thermal_a = _slope * (_temperature - _critical_temperature)


@law(
    when=_below_transition,
    over=_thermal_state,
    context=(_m, _m_rate),
    assuming=_ordered_branch,
    from_=[
        (ordered_zero_field, (_thermal_a, _b, _m, 0)),
        (landau_stationary_differential, (_thermal_a, _b, _m, _slope, _m_rate, 0)),
        (
            landau_thermal_response,
            (_slope, _b, _temperature, _critical_temperature, _m, _m_rate, _capacity),
        ),
    ],
    example=[
        _slope == 2,
        _b == 2,
        _temperature == 3,
        _critical_temperature == 4,
        _m == 1,
        _m_rate == -1 / 2,
        _capacity == 3,
    ],
)
def ordered_heat_capacity(slope, b, temperature, critical_temperature, cap):
    """Below Tc the excess heat capacity is T k²/(2b).

    Its limit at Tc is Tc k²/(2b), while the disordered limit is zero.
    The finite jump gives the mean-field heat-capacity exponent alpha = 0.
    """
    return 2 * b * cap == temperature * slope**2


@theorem
def the_quartic_responses_cover_the_two_sides_of_the_transition():
    """The linear responses and branch heat capacities have exact values away from Tc."""
    return (
        landau_stationary_differential(2, 3, 0, 0, 1 / 2, 1)
        and not landau_stationary_differential.applies(2, 0, 0, 0, 1 / 2, 1)
        and landau_curie_weiss(2, 3, 5, 4, 1 / 2)
        and not landau_curie_weiss.applies(2, 3, 4, 4, 1)
        and ordered_susceptibility(-3, 3, 1, 1 / 6)
        and not ordered_susceptibility.applies(-3, 3, 0, 1 / 6)
        and landau_thermal_response(2, 2, 3, 4, 1, -1 / 2, 3)
        and not landau_thermal_response.applies(2, 2, 0, 4, 1, -1 / 2, 0)
        and ordered_heat_capacity(2, 2, 3, 4, 3)
        and not ordered_heat_capacity.applies(2, 2, 4, 4, 4)
        and disordered_heat_capacity(2, 2, 5, 4, 0)
        and not disordered_heat_capacity.applies(2, 2, 4, 4, 0)
    )


_c = unknown("c")
_sextic_state = (_a, _b, _c, _m)


def _sextic_energy(a, b, c, m):
    return _potential(a, b, m, 0) + c * m**6 / 6


def _positive_sextic(a, b, c, m):
    """The sextic coefficient is positive and the conjugate field is zero."""
    return c > 0


@law(when=_positive_sextic, over=_sextic_state, source=_SOURCE)
def sextic_stationarity(a, b, c, m):
    """The zero-field sextic Landau polynomial is stationary with respect to the order parameter."""
    return change(_sextic_energy(a, b, c, m), [(m, 1)]) == 0


def _degenerate_sextic(a, b, c, m):
    """The quartic coefficient is negative, the sextic coefficient positive, and the order
    nonzero."""
    return b < 0, c > 0, m != 0


def _stable_sextic(a, b, c, m, energy):
    """The sextic coefficient is positive and the conjugate field is zero."""
    return c > 0


@law(when=_stable_sextic, over=(*_sextic_state, _energy), source=_SOURCE)
def sextic_free_energy(a, b, c, m, energy):
    """At zero field the sextic term stabilizes the Landau polynomial even for negative b."""
    return energy == _sextic_energy(a, b, c, m)


_sextic_example = [_a == 1, _b == -4, _c == 3, _m == 1]


@law(
    when=_degenerate_sextic,
    over=_sextic_state,
    from_=[sextic_stationarity, (sextic_free_energy, (*_sextic_state, 0))],
    example=_sextic_example,
)
def sextic_coexistence_order(a, b, c, m):
    """With a negative quartic coefficient the squared order jumps from zero to -3b/(4c).

    At coexistence the ordered minimum has the same energy as m = 0,
    so the free-energy law is applied with energy density zero.
    """
    return 4 * c * m**2 == -3 * b


@law(
    when=_degenerate_sextic,
    over=_sextic_state,
    from_=[sextic_stationarity, sextic_coexistence_order],
    example=_sextic_example,
)
def sextic_coexistence_coefficient(a, b, c, m):
    """The first-order transition lies at a = 3b²/(16c), above the point a = 0."""
    return 16 * c * a == 3 * b**2


@theorem
def the_sextic_transition_has_distinct_global_minima():
    """At coexistence the minima include zero and ±sqrt(-3b/(4c))."""
    q, offset = unknown("q"), unknown("offset")
    with given(_b < 0, _c > 0, example=[_b == -4, _c == 3]):
        a = 3 * _b**2 / (16 * _c)
        m = sqrt(-3 * _b / (4 * _c))
        energy = _sextic_energy(a, _b, _c, q)
        show(m > 0)
        show(energy == _c * q**2 * (q**2 - m**2) ** 2 / 6)
        show(energy >= 0)
        show(_sextic_energy(a, _b, _c, m) == 0)
        show(_sextic_energy(a, _b, _c, -m) == 0)
        with given(offset > 0, example=[_b == -4, _c == 3, offset == 1]):
            # Increasing a selects the zero state, while decreasing it makes the
            # nonzero state lower than zero. The slopes in a at coexistence differ.
            if q != 0:
                show(_sextic_energy(a + offset, _b, _c, q) > 0)
            return show(_sextic_energy(a - offset, _b, _c, m) < 0)


def _tricritical_branch(a, b, c, m):
    """The quartic coefficient is zero, the sextic coefficient positive, and the order nonzero."""
    return b == 0, c > 0, m != 0


@law(
    when=_tricritical_branch,
    over=_sextic_state,
    from_=[sextic_stationarity],
    example=[_a == -3, _b == 0, _c == 3, _m == 1],
)
def tricritical_order(a, b, c, m):
    """On the ordered branch at b = 0, the order scales as (-a/c) to the one-quarter power.

    The tricritical point is a = b = 0. The first-order line meets the
    positive-quartic continuous line there as the order jump goes to zero.
    """
    return c * m**4 == -a


@theorem
def the_tricritical_branch_minimizes_the_energy():
    """At b = 0 the order goes continuously to zero as a rises to zero."""
    q = unknown("q")
    with given(_c > 0, example=[_c == 3, _a == -3]):
        if _a >= 0:
            if q == 0:
                return show(_sextic_energy(_a, 0, _c, q) == 0)
            return show(_sextic_energy(_a, 0, _c, q) > 0)
        squared_order = sqrt(-_a / _c)
        show(squared_order > 0)
        m = sqrt(squared_order)
        show(m > 0, using=[m >= 0, m**2 > 0])
        show(_c * m**4 == -_a)
        gap = _sextic_energy(_a, 0, _c, q) - _sextic_energy(_a, 0, _c, m)
        show(gap == _c * (q**2 - m**2) ** 2 * (q**2 + 2 * m**2) / 6)
        return show(gap >= 0)


@theorem
def sextic_coexistence_and_tricritical_stationarity_have_exact_cases():
    """Check both signs of the coexistence order and a stationary tricritical branch."""
    coexistence = (1, -4, 3, -1)
    tricritical = (-3, 0, 3, 1)
    return (
        sextic_stationarity(*coexistence)
        and not sextic_stationarity.applies(1, -4, 0, 1)
        and sextic_free_energy(*coexistence, 0)
        and not sextic_free_energy.applies(1, -4, 0, 1, 0)
        and sextic_coexistence_order(*coexistence)
        and not sextic_coexistence_order.applies(*tricritical)
        and sextic_coexistence_coefficient(1, -4, 3, 1)
        and not sextic_coexistence_coefficient.applies(1, -4, 3, 0)
        and tricritical_order(*tricritical)
        and not tricritical_order.applies(*coexistence)
    )


_bond, _left, _right, _weight = (
    unknown("bond"),
    unknown("left"),
    unknown("right"),
    unknown("weight"),
)
_chain = (_bond, _left, _right, _weight)
# https://ethz.ch/content/dam/ethz/special-interest/phys/theoretical-physics/itp-dam/documents/compstatphys/CompStatPhysPartI_notes.pdf#page=39


def _ising_range(bond, left, right, weight):
    """The bond is between -1 and 1 and the end spins are +1 or -1."""
    return bond >= -1, bond <= 1, left**2 == 1, right**2 == 1


@law(
    when=_ising_range,
    over=_chain,
    source="ETH Zurich, Computational Statistical Physics, section 1.8.4, Ising decimation",
    example=[_bond == 1 / 2, _left == 1, _right == -1, _weight == 3 / 2],
)
def ising_pair_weight(bond, left, right, weight):
    """Sum the product of the two neighbouring weights over middle spins +1 and -1."""
    return weight == (1 + bond * left) * (1 + bond * right) + (1 - bond * left) * (1 - bond * right)


def _decimated_bond(bond):
    return bond**2


_counting = use("counting")


def decimated_bond(bond):
    """Give the bond parameter after summing over alternating spins at zero field."""
    _counting.no_truth_values(bond=bond)
    if not -1 <= bond <= 1:
        raise ChemError("an Ising bond parameter must lie between -1 and 1")
    return _decimated_bond(bond)


@law(
    when=_ising_range,
    over=_chain,
    from_=[ising_pair_weight],
    example=[_bond == 1 / 2, _left == 1, _right == -1, _weight == 3 / 2],
)
def ising_decimation(bond, left, right, weight):
    """The decimated bond gives the marginal weight with a common normalization of 2."""
    return weight == 2 * (1 + _decimated_bond(bond) * left * right)


@theorem
def the_ising_fixed_bonds_are_zero_and_one():
    """On the closed bond interval, equality with the next bond forces zero or one."""
    next_bond = _decimated_bond(_bond)
    with given(_bond >= -1, _bond <= 1, _bond == next_bond, example=[_bond == 0]):
        if _bond == 0:
            return show(_bond == 0)
        return show(_bond == 1)


@theorem
def summing_out_the_middle_spin_squares_the_bond():
    """For bond 1/2 and opposite end spins the marginal weight is 3/2."""
    case = (1 / 2, 1, -1, 3 / 2)
    return (
        decimated_bond(1 / 2) == 1 / 4
        and decimated_bond(0) == 0
        and decimated_bond(1) == 1
        and decimated_bond(-1) == 1
        and ising_pair_weight(*case)
        and ising_decimation(*case)
        and not ising_pair_weight.applies(2, 1, -1, 3 / 2)
        and not ising_decimation.applies(2, 1, -1, 3 / 2)
    )


# Coarsening: quenched below Tc, the two ordered phases form domains that grow
# with time, as the walls between them move to cut their area.
_BRAY = (
    "Bray, Theory of phase-ordering kinetics, Adv. Phys. 43, 357 (1994), "
    "doi:10.1080/00018739400101505, arXiv:cond-mat/9501089, eqs. (16) and (18) and section 2.5"
)


def _whole_dimensions(dimensions):
    """Refuse a number of dimensions that is not a whole number of 2 or more."""
    _counting.no_truth_values(dimensions=dimensions)
    if not (isinstance(dimensions, int) and dimensions >= 2):
        raise ChemError(f"a domain wall needs 2 or more whole dimensions: not {dimensions}")


def collapse_time(radius, mobility, dimensions):
    """How long a round domain of a phase, in a sea of the other, takes to vanish:
    R^2 / (2 (d - 1) D).

    The wall moves in at a speed D K, with K = (d - 1) / R its curvature (Allen and Cahn), so
    R dR/dt = -(d - 1) D.
    """
    _whole_dimensions(dimensions)
    if not (radius > 0 * radius and mobility > 0 * mobility):
        raise ChemError(f"the radius and the mobility must be above zero: {radius}, {mobility}")
    return radius**2 / (2 * (dimensions - 1) * mobility)


def shrunk_radius(radius, mobility, dimensions, time):
    """The radius of the round domain after a time: sqrt(R^2 - 2 (d - 1) D t)."""
    if not time < collapse_time(radius, mobility, dimensions):
        raise ChemError(f"the domain is gone after {collapse_time(radius, mobility, dimensions)}")
    return sqrt(radius**2 - 2 * (dimensions - 1) * mobility * time)


def _a_shrinking_domain(left, radius, mobility, dimensions, time):
    """The radius and the mobility are above zero, the space has 2 or more whole dimensions, and
    the time is from zero up to before the domain is gone. The wall is thin beside the radius,
    and the phases on its two sides are equally stable.
    """
    if not (
        isinstance(dimensions, int)
        and not isinstance(dimensions, bool)
        and dimensions >= 2
        and radius > 0 * radius
        and mobility > 0 * mobility
    ):
        return False
    return 0 * time <= time < collapse_time(radius, mobility, dimensions)


@law(when=_a_shrinking_domain, source=_BRAY)
def allen_cahn_collapse(left, radius, mobility, dimensions, time):
    """A round domain with no field shrinks as R(t)^2 = R(0)^2 - 2 (d - 1) D t: driven by its
    curvature alone, it loses area at a steady rate, whatever the shape of the double well.
    """
    return agrees(left, shrunk_radius(radius, mobility, dimensions, time))


# The power with which the size of the domains grows, L ~ t^n, when the order
# is not kept (model A, the curvature drives the walls) and when it is kept
# (model B, matter must diffuse from small domains to large ones).
GROWTH_POWERS = {"not conserved": exact("1/2"), "conserved": exact("1/3")}


def _a_kind_of_order(power, kind):
    """The order is a scalar that is either conserved or not, and the power is above zero."""
    return kind in GROWTH_POWERS and power > 0


@law(when=_a_kind_of_order, source=_BRAY)
def coarsening_power(power, kind):
    """Late after a quench, domains grow as t^(1/2) if the order is not conserved, and as
    t^(1/3) if it is (Lifshitz, Slyozov and Wagner).

    Approximate: these are the powers of the late, scaling stage, for a scalar order with short
    range forces, and leave out the slow logarithms of some special cases.
    """
    return agrees(power, GROWTH_POWERS[kind])


_SPOT = quantity("1 um")
_D = quantity("1e-12 m^2/s")


@theorem
def a_round_domain_shrinks_by_its_curvature_alone():
    """A circle of 1 um, with D = 1e-12 m^2/s, vanishes in 0.5 s; a sphere, twice as curved, in
    0.25 s. At half of its time a domain has 1/sqrt(2) of its radius, not half.
    """
    circle, ball = collapse_time(_SPOT, _D, 2), collapse_time(_SPOT, _D, 3)
    half = shrunk_radius(_SPOT, _D, 2, circle / 2)
    return (
        agrees(circle, quantity("0.5 s"))
        and agrees(ball, circle / 2)
        and agrees(half * sqrt(2), _SPOT)
        and allen_cahn_collapse(half, _SPOT, _D, 2, circle / 2)
        and not allen_cahn_collapse(_SPOT / 2, _SPOT, _D, 2, circle / 2)
        and not allen_cahn_collapse.applies(_SPOT / 2, _SPOT, _D, 2, circle)
    )


@theorem
def the_two_growth_laws_come_from_how_the_walls_are_driven():
    """If the walls move as 1/L (curvature) then L dL/dt is fixed and L^2 grows as t. If they move
    as 1/L^2 (a current down a gradient of 1/L) then L^2 dL/dt is fixed and L^3 grows as t. So
    four times the time doubles the domains of model A, and eight times doubles those of B.
    """
    a, b = GROWTH_POWERS["not conserved"], GROWTH_POWERS["conserved"]
    return (
        1 / a == 2
        and 1 / b == 3
        and agrees(exp(a * log(4)), 2)
        and agrees(exp(b * log(8)), 2)
        and coarsening_power(exact("1/2"), "not conserved")
        and coarsening_power(exact("1/3"), "conserved")
        and not coarsening_power(exact("1/3"), "not conserved")
    )


@theorem
def a_domain_needs_a_radius_a_mobility_and_a_plane_at_least():
    """No radius, a line of one dimension, or an unknown kind of order is outside the laws."""
    return (
        allen_cahn_collapse.applies(_SPOT, _SPOT, _D, 3, quantity("0 s"))
        and not allen_cahn_collapse.applies(_SPOT, 0 * _SPOT, _D, 3, quantity("0 s"))
        and not allen_cahn_collapse.applies(_SPOT, _SPOT, _D, 1, quantity("0 s"))
        and coarsening_power.applies(exact("1/2"), "conserved")
        and not coarsening_power.applies(exact("1/2"), "glassy")
    )
