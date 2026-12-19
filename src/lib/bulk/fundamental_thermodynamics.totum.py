"""The differential relations of a homogeneous one-component thermodynamic phase.

The internal energy is extensive in entropy, volume, and amount. Euler's relation
holds under that assumption. Along a differentiable equilibrium path, the fundamental
differential and the differential of Euler's relation give the same energy change.
Their difference is the Gibbs-Duhem relation for the intensive variables.

For the thermodynamic premises see University of Rochester PHY 418, unit 1-3.
https://www.pas.rochester.edu/~stte/phy418S21/units/unit_1-3.pdf
"""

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
