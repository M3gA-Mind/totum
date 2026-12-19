"""Scalar quartic Landau free energy within the mean-field model.

The order parameter is dimensionless. Coefficients and field express energy density
in one consistent unit. The quartic model is used near a continuous transition.
Its exponents are statements about its polynomial, which omits spatial fluctuations.

Source: Daniel Arovas, Thermodynamics and Statistical Mechanics, section 7.5.
https://phys.libretexts.org/Bookshelves/Thermodynamics_and_Statistical_Mechanics/Book%3A_Thermodynamics_and_Statistical_Mechanics_(Arovas)/07%3A_Mean_Field_Theory_of_Phase_Transitions/7.05%3A_Landau_Theory_of_Phase_Transitions
"""

_a, _b, _m, _h = unknown("a"), unknown("b"), unknown("m"), unknown("h")
_state = (_a, _b, _m, _h)


def _potential(a, b, m, h):
    return a * m**2 / 2 + b * m**4 / 4 - h * m


def _stable(a, b, m, h):
    """The quartic coefficient is positive."""
    return b > 0


@law(when=_stable, over=_state, source="Arovas, Thermodynamics and Statistical Mechanics, 7.5")
def landau_stationarity(a, b, m, h):
    """A stationary order parameter makes the derivative of the free energy vanish."""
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
    """At criticality the field is proportional to the cube of the order parameter."""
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
    """At a nonzero stationary point without a field, m squared varies as minus a."""
    return b * m**2 == -a


@theorem
def an_ordered_stationary_point_is_a_global_minimum():
    """Without a field the energy gap above an ordered state is a nonnegative square."""
    other = unknown("q")
    with given(_b > 0, _b * _m**2 == -_a, example=[_a == -2, _b == 2, _m == 1]):
        gap = _potential(_a, _b, other, 0) - _potential(_a, _b, _m, 0)
        return show(gap == _b * (other**2 - _m**2) ** 2 / 4) and show(gap >= 0)


@theorem
def the_quartic_claims_have_exact_cases():
    """Check critical and ordered equilibria and an out-of-range state for each law."""
    critical = (0, 2, 1, 2)
    ordered = (-2, 2, 1, 0)
    return (
        landau_stationarity(*critical)
        and critical_isotherm(*critical)
        and ordered_zero_field(*ordered)
        and not landau_stationarity.applies(0, 0, 1, 0)
        and not critical_isotherm.applies(*ordered)
        and not ordered_zero_field.applies(*critical)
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
        and ising_pair_weight(*case)
        and ising_decimation(*case)
        and not ising_pair_weight.applies(2, 1, -1, 3 / 2)
        and not ising_decimation.applies(2, 1, -1, 3 / 2)
    )
