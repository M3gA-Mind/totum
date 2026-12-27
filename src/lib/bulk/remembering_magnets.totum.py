"""Magnets that remember: a small grain, the walls inside a big one, and why a big one breaks up.

A grain so small that all its spins turn together is a single magnet with an easy axis. Its energy
per
volume is K sin^2(theta) - mu0 Ms H cos(theta - psi) (Stoner and Wohlfarth, 1948): the crystal
likes the moment along the axis, and the field pulls it toward the angle psi. With the field along
the axis there are two minima, moment up and moment down, until the field against the moment
reaches H_K = 2 K / (mu0 Ms). Then the minimum that held it is gone, and it falls into the other.
So the state at a given field depends on where the field has been: that is hysteresis, and it is
how a magnet remembers. For a field at an angle the switching field is smaller, and the fields
that switch it form the astroid (H_perp / H_K)^(2/3) + (H_par / H_K)^(2/3) = 1.

A bigger magnet pays to split into domains. A uniform sphere holds the magnetic energy
mu0 Ms^2 V / 6 in its own stray field, a part of which a wall through the middle removes, at the
cost of the wall's energy per area. In a wall the moment turns by 180 degrees over a width
delta = pi sqrt(A / K), as exchange (A, the stiffness) fights anisotropy (K), and the wall holds
4 sqrt(A K) per area. Volume wins over area above a radius of 9 gamma / (mu0 Ms^2) (Skomski's
estimate: the wall removes about half the field energy). That is the largest single-domain grain,
to an order of magnitude.

Approximate, and in three ways that the theorems show with numbers. First, the model has one easy
axis. Iron has three (it is cubic), and a wall in it crosses a hard direction, so the wall
formulas give 41 nm where 210 nm is measured. Second, real magnets reverse at a small part of H_K
(Brown's paradox): a defect or a soft spot starts the reversal. Third, the single-domain radius
rests on a guess about the stray field, and other guesses differ by a factor of 2 to 3. Magnets
here are at rest: the world follows the moment as it relaxes downhill (overdamped), which
fixes where the states switch and not how fast, and it leaves out heat, which can switch a small
grain
over the barrier before the field does.

How fast a moment moves is Gilbert's equation, dm/dt = -gamma m x B + alpha m x dm/dt: it turns
round the field as a spin does in resonance, and its damping alpha leans it in. And in a crystal
or a film without a centre of symmetry the Dzyaloshinskii-Moriya interaction D favours one
handedness of twist: it lowers a wall of that handedness to 4 sqrt(A K) - pi |D|, until above
D_c = 4 sqrt(A K) / pi walls pay for themselves and the magnet becomes a cycloid of period
4 pi A / |D| (Rohart and Thiaville, 2013). A skyrmion is a round domain whose wall closes on
itself. No twist of that kind costs less exchange than 8 pi A d in a film of thickness d
(Belavin and Polyakov, 1975), and a large one, a bubble, costs its wall's energy times the wall's
area, 2 pi R d (4 sqrt(A K) - pi |D|): so D makes skyrmions cheap, and above D_c a skyrmion grows
without end into the cycloid.

Where the numbers come from: J. M. D. Coey, "Materials for Spin Electronics", Lecture Notes in
Physics 569 (Springer, 2001), pp. 277-297, Tables 12.1 and 12.2 (Ms, K1, A of Fe and Co at room
temperature); R. Skomski, "Micromagnetic Spin Structure", same volume, pp. 204-231 (the
single-domain radius, eq. 10.18, and Table 10.2).
"""

from fractions import Fraction as _Fraction

from totum.numbers.units import middle

use("sources")

_constants = use("constants")
_mu0 = _constants.vacuum_permeability
_avogadro = _constants.avogadro
_moments = use("magnetic_moments")
_materials = use("magnetic_materials")

# Skomski, Lecture Notes in Physics 569 (2001), pp. 204-231, Table 10.1
_FE_SIZE = (
    "Chaudhary, M.S. thesis, Wright State University (2014), Table XI: iron grains that go from "
    "single to multi domain at 15, 17 to 26, and 25 nm"
)


# ---------------------------------------------------------------------------------------------
# One grain: the switching field.
# ---------------------------------------------------------------------------------------------


def _positive(*parts):
    """Whether every part is above zero, so that nothing here divides by zero or runs backwards."""
    return all(p > 0 * p for p in parts)


def anisotropy_field(anisotropy, saturation):
    """The field that flips a grain whose moment lies along the axis: H_K = 2 K / (mu0 Ms)."""
    if not _positive(anisotropy, saturation):
        raise ChemError("the anisotropy and the saturation magnetisation must be above zero")
    return 2 * anisotropy / (_mu0 * saturation)


def _two_thirds(x):
    """x to the power 2/3, for x above zero."""
    return exp(exact("2/3") * log(x))


def switching_field_at(anisotropy, saturation, angle):
    """The field against the moment that flips a grain, when the field is at `angle` to the axis.

    H_K / (cos^(2/3) + sin^(2/3))^(3/2) (Stoner and Wohlfarth). The angle runs from 0, along the
    axis, to a quarter turn. The formula does not change when the angle is swapped with its
    complement, so the larger half is turned about: the cosine of a quarter turn is not exactly 0,
    and its power is not defined.
    """
    h_k = anisotropy_field(anisotropy, saturation)
    near = pi / 2 - angle if middle(angle / pi).value > exact("1/4") else angle
    if agrees(near, 0 * near):
        return h_k
    return h_k / exp(exact("3/2") * log(_two_thirds(cos(near)) + _two_thirds(sin(near))))


def _a_field_between_axes(field, anisotropy, saturation, angle):
    """The anisotropy and the saturation are above zero, and the angle is from 0 to a quarter turn.

    The angle is measured from the easy axis to the field, which pushes against the moment.
    """
    return _positive(anisotropy, saturation) and 0 * angle <= angle <= pi / 2


@law(
    when=_a_field_between_axes,
    source=(
        "Stoner and Wohlfarth, Phil. Trans. R. Soc. A 240, 599 (1948), doi:10.1098/rsta.1948.0007"
    ),
)
def stoner_wohlfarth_switching(field, anisotropy, saturation, angle):
    """A single-domain grain flips when the field against it reaches H_K / (cos^(2/3) +
    sin^(2/3))^(3/2).

    Approximate: for a grain whose spins all turn together with one easy axis (Stoner and
    Wohlfarth, 1948). Real magnets reverse at a field below it: see
    `a_real_magnet_switches_below_h_k`.
    """
    return agrees(field, switching_field_at(anisotropy, saturation, angle))


def astroid(field_along, field_across, anisotropy, saturation):
    """The astroid in its algebraic form, which is 0 on the curve and below 0 inside it.

    With x and y in units of H_K, it is (x^2 + y^2 - 1)^3 + 27 x^2 y^2, which has no fractional
    powers. Inside the curve the grain has two stable states, and outside it one.
    """
    h_k = anisotropy_field(anisotropy, saturation)
    x2, y2 = (field_along / h_k) ** 2, (field_across / h_k) ** 2
    return (x2 + y2 - 1) ** 3 + 27 * x2 * y2


# ---------------------------------------------------------------------------------------------
# The raw physics of the switching field: sweep the field and follow the energy downhill.
# ---------------------------------------------------------------------------------------------


def _slope_coefficients(field, sine, cosine):
    """Power coefficients of the independent energy slope, as exact intervals."""
    s_low, s_high = sine
    c_low, c_high = cosine
    return [
        (-field * s_high, -field * s_low),
        (4 - 2 * field * c_high, 4 - 2 * field * c_low),
        (_Fraction(0), _Fraction(0)),
        (-4 - 2 * field * c_high, -4 - 2 * field * c_low),
        (field * s_low, field * s_high),
    ]


def _bernstein_coefficients(power):
    """The degree-four Bernstein coefficients on [0, 1], with interval bounds."""
    weights = (
        (1, 0, 0, 0, 0),
        (1, _Fraction(1, 4), 0, 0, 0),
        (1, _Fraction(1, 2), _Fraction(1, 6), 0, 0),
        (1, _Fraction(3, 4), _Fraction(1, 2), _Fraction(1, 4), 0),
        (1, 1, 1, 1, 1),
    )
    return [
        (
            sum(power[i][0] * weights[k][i] for i in range(k + 1)),
            sum(power[i][1] * weights[k][i] for i in range(k + 1)),
        )
        for k in range(5)
    ]


def _split_bernstein(coefficients):
    """The Bernstein coefficients on each half, by exact de Casteljau subdivision."""
    rows = [coefficients]
    while len(rows[-1]) > 1:
        old = rows[-1]
        rows.append(
            [
                (
                    (old[i][0] + old[i + 1][0]) / 2,
                    (old[i][1] + old[i + 1][1]) / 2,
                )
                for i in range(len(old) - 1)
            ]
        )
    return [row[0] for row in rows], [row[-1] for row in reversed(rows)]


def _nonpositive_on_unit_interval(coefficients, depth=0):
    """Prove a polynomial nonpositive on [0, 1], or leave the interval unresolved.

    A Bernstein polynomial is a weighted sum of its coefficients, with nonnegative weights that
    add to one. If every coefficient's upper bound is at most zero, so is the polynomial. Splitting
    the interval preserves that fact and tightens the bounds near a maximum.
    """
    if all(high <= 0 for _, high in coefficients):
        return True
    if depth == 20:
        return False
    left, right = _split_bernstein(coefficients)
    return _nonpositive_on_unit_interval(left, depth + 1) and _nonpositive_on_unit_interval(
        right, depth + 1
    )


def _has_positive_slope(power):
    """Find a rational q where the slope numerator is certainly positive."""

    def positive_at(q):
        low = sum(coefficient[0] * q**i for i, coefficient in enumerate(power))
        return low > 0

    if any(positive_at(_Fraction(numerator, 1024)) for numerator in range(1, 1024)):
        return True
    constant, linear = power[:2]
    if constant[0] < 0 and linear[0] > 0:
        # Near the easy axis, the positive lobe is arbitrarily narrow. Its linear term dominates
        # just beyond twice the largest possible zero of the constant-plus-linear part.
        q = -2 * constant[0] / linear[0]
        return q < 1 and positive_at(q)
    return False


def _switching_field_bounds(angle):
    """Bracket the field where the local downhill minimum disappears, without the astroid law.

    With q = tan(theta / 2), the slope numerator is
    4q(1-q^2) - g [s(1-q^2) + 2cq](1+q^2). Its dependence on field g is decreasing for every
    q in [0, 1], because the bracket is positive there for the angles in this reduction. A positive
    value at one rational q proves the minimum still exists. Bernstein coefficients prove that no
    positive value remains anywhere on the interval. The sine and cosine enter as their certified
    rational bounds, and every polynomial operation below is exact.
    """
    s, c = sin(angle), cos(angle)
    sine, cosine = (s.least, s.most), (c.least, c.most)
    low, high = _Fraction(0), _Fraction(3)
    if not _has_positive_slope(_slope_coefficients(low, sine, cosine)):
        raise ChemError("the slope did not have a positive value at zero field")
    if not _nonpositive_on_unit_interval(
        _bernstein_coefficients(_slope_coefficients(high, sine, cosine))
    ):
        raise ChemError("could not prove that the local minimum is gone by three anisotropy fields")
    while high - low > _Fraction(1, 1000):
        middle_ = (low + high) / 2
        power = _slope_coefficients(middle_, sine, cosine)
        if _has_positive_slope(power):
            low = middle_
        elif _nonpositive_on_unit_interval(_bernstein_coefficients(power)):
            high = middle_
        else:
            radius = _Fraction(1, 2000)
            lower, upper = max(low, middle_ - radius), min(high, middle_ + radius)
            advanced = False
            if lower > low and _has_positive_slope(_slope_coefficients(lower, sine, cosine)):
                low, advanced = lower, True
            if upper < high and _nonpositive_on_unit_interval(
                _bernstein_coefficients(_slope_coefficients(upper, sine, cosine))
            ):
                high, advanced = upper, True
            if not advanced:
                raise ChemError(f"the exact slope bounds did not decide g={middle_} at {angle}")
    return low, high


def _raw_switching_field_from_slope(anisotropy, saturation, angle):
    """Bracket where the raw energy slope loses its positive interval before the hard axis,
    using exact Bernstein signs on the half-angle variable.

    The returned midpoint is within 0.001 in g = mu0 Ms H / K. At q=1/2, A=3/2 and B≤35/16,
    so the switching field is at least 24/35 in the same units. The bracket contributes less than
    0.08% relative error, below the reduction's 1% tolerance.
    """
    lower, upper = _switching_field_bounds(angle)
    return exact((lower + upper) / 2) * anisotropy / (_mu0 * saturation)


def _an_angle_inside(anisotropy, saturation, angle):
    """The anisotropy and the saturation are above zero, and the angle is from 0 to 88.2 degrees,
    not including either.
    """
    return _positive(anisotropy, saturation) and 0 * angle < angle < pi / 2 - pi / 100


@reduction(
    of=_raw_switching_field_from_slope,
    when=_an_angle_inside,
    tried=[
        # Cobalt and iron, at angles near the axis, at 15 and 45 degrees, and near the hard axis.
        (quantity("530 kJ/m^3"), quantity("1.45e6 A/m"), pi / 36),
        (quantity("530 kJ/m^3"), quantity("1.45e6 A/m"), pi / 12),
        (quantity("530 kJ/m^3"), quantity("1.45e6 A/m"), pi / 4),
        (quantity("48 kJ/m^3"), quantity("1.71e6 A/m"), pi / 6),
        (quantity("48 kJ/m^3"), quantity("1.71e6 A/m"), pi / 3),
        (quantity("48 kJ/m^3"), quantity("1.71e6 A/m"), 5 * pi / 12),
        (quantity("48 kJ/m^3"), quantity("1.71e6 A/m"), 8 * pi / 18),
        # Near both ends of the stated range, where the well's disappearance approaches an endpoint.
        (quantity("530 kJ/m^3"), quantity("1.45e6 A/m"), pi / 10000),
        (quantity("530 kJ/m^3"), quantity("1.45e6 A/m"), pi / 10**20),
        (quantity("530 kJ/m^3"), quantity("1.45e6 A/m"), pi / 2 - pi / 100 - pi / 10000),
    ],
    within=exact("1/100"),
)
def switching_field(anisotropy, saturation, angle):
    """The field against the moment that flips a grain: H_K / (cos^(2/3) + sin^(2/3))^(3/2).

    Approximate: for an angle above 0 and below 88.2 degrees, to 1%. The independent raw model
    brackets where the energy slope loses its positive interval before the hard axis; its exact
    field bracket is narrower than 0.001 K / (mu0 Ms). Exactly along the axis the moment sits on the
    top of the hill and does not roll at all, so the raw model says nothing there, and the formula
    gives H_K by the limit. Too near the hard axis the moment turns smoothly, with no jump, so this
    disappearance field is no longer the field where a grain switches by a jump.
    """
    return switching_field_at(anisotropy, saturation, angle)


# ---------------------------------------------------------------------------------------------
# History: a world with a clock, in which the field is swept up and down.
# ---------------------------------------------------------------------------------------------


def grain(anisotropy, saturation, angle, relaxation, sweep, peak):
    """One single-domain grain, in a field at `angle` to its axis, that is swept by the rule
    `sweeps`.

    `relaxation` is the time that its moment takes to roll downhill, `sweep` the speed of the field
    in units of H_K per time, and `peak` the largest field in units of H_K. The field starts at
    +peak, with the moment along it, falls to -peak, and comes back.
    """
    if not _positive(anisotropy, saturation, relaxation, sweep, peak):
        raise ChemError(
            "a grain needs positive anisotropy, saturation, relaxation, sweep, and peak"
        )
    h_k = anisotropy_field(anisotropy, saturation)
    return thing(
        "grain",
        anisotropy=anisotropy,
        saturation=saturation,
        field_angle=angle,
        relaxation=relaxation,
        sweep=sweep,
        peak=peak,
        h_k=h_k,
        field=peak * h_k,
        moment_angle=0 * angle,
    )


@rule
def sweeps(world_):
    """The field falls from +peak to -peak at a steady speed, and then rises back at the same speed.

    The field is in the direction `field_angle` from the axis. It is a rule and not a part of the
    grain, so that the same grain can be swept at any speed.
    """
    rates = {}
    for name, one in world_.things.items():
        if one.name == "grain":
            turn = 2 * one.peak / one.sweep
            speed = -one.sweep if world_.time < turn else one.sweep
            rates[name] = {"field": speed * one.h_k}
    return rates


@rule
def rolls_downhill(world_):
    """The moment turns at a rate proportional to the slope of its energy, so that it only falls.

    The slope of K sin^2(theta) - mu0 Ms H cos(theta - psi) is K sin(2 theta) + mu0 Ms H sin(theta
    - psi),
    and the moment turns by -slope / (2 K) per `relaxation` (a damping so strong that nothing
    swings: Gilbert's equation for a large damping). This sets where it switches, and not how
    fast it would in a real grain.
    """
    rates = {}
    for name, one in world_.things.items():
        if one.name == "grain":
            theta = one.moment_angle
            slope = one.anisotropy * sin(2 * theta) + _mu0 * one.saturation * one.field * sin(
                theta - one.field_angle
            )
            rates[name] = {"moment_angle": -slope / (2 * one.anisotropy * one.relaxation)}
    return rates


def along_the_axis(one):
    """The share of the saturation moment that lies along the easy axis: cos(theta), from 1 to
    -1."""
    return cos(one.moment_angle)


# ---------------------------------------------------------------------------------------------
# Walls, and the domains that they make.
# ---------------------------------------------------------------------------------------------


def _stiffness_and_anisotropy_are_positive(measured_, exchange, anisotropy):
    """The exchange stiffness and the anisotropy are above zero."""
    return _positive(exchange, anisotropy)


def wall_width(exchange, anisotropy):
    """The width over which the moment turns in a 180 degree Bloch wall: pi sqrt(A / K)."""
    if not _positive(exchange, anisotropy):
        raise ChemError("the exchange stiffness and the anisotropy must be above zero")
    return pi * sqrt(exchange / anisotropy)


def wall_energy(exchange, anisotropy):
    """The energy per area of a 180 degree Bloch wall: 4 sqrt(A K)."""
    if not _positive(exchange, anisotropy):
        raise ChemError("the exchange stiffness and the anisotropy must be above zero")
    return 4 * sqrt(exchange * anisotropy)


@law(when=_stiffness_and_anisotropy_are_positive)
def bloch_wall_width(width, exchange, anisotropy):
    """The moment turns through a Bloch wall over pi sqrt(A / K), the slope at its middle (Lilley).

    Approximate: for one easy axis, and a wall through the bulk. A cubic crystal such as iron
    has a wall that crosses a hard direction, and it is wider; a film has Neel walls. The errors
    of the two may add up to a tenth of the width given, as `agrees` has it, and in full whatever
    the bounds of A and K make in the formula. For cobalt Coey's bounds are 3 and 6% (three times
    1 in the last digit of 10.3 and 530), and the root of their ratio carries 9% of the width, twice
    the true 4%, as a bound on a root is not halved. The wall has no edge, so its width is by
    convention, the one where the middle slope reaches the end.
    """
    predicted = wall_width(exchange, anisotropy)
    return agrees(
        width,
        predicted,
        within=width / 10 + Quantity(predicted.error, predicted.dimension),
    )


@law(when=_stiffness_and_anisotropy_are_positive)
def bloch_wall_energy(energy, exchange, anisotropy):
    """A Bloch wall holds 4 sqrt(A K) per area: exchange and anisotropy each give half.

    Approximate: for one easy axis, as for its width. The energy is exact for the model, in which
    the two energy densities are equal at every point of the wall (the Euler equation). The errors
    of the two may add up to a tenth of the energy given, and in full whatever the bounds of A and
    K make in the formula: 9% of it for cobalt, as for the width.
    """
    predicted = wall_energy(exchange, anisotropy)
    return agrees(
        energy,
        predicted,
        within=energy / 10 + Quantity(predicted.error, predicted.dimension),
    )


def stray_field_energy(radius, saturation):
    """What a uniform sphere holds in its own stray field: mu0 Ms^2 V / 6, as its demagnetising
    factor is 1/3."""
    return _mu0 * saturation**2 * (4 * pi * radius**3 / 3) / 6


def wall_cost(radius, wall_energy_):
    """A wall through the middle of a sphere: its energy per area, times the disc."""
    return wall_energy_ * pi * radius**2


def single_domain_radius(wall_energy_, saturation):
    """The largest radius at which a sphere does not split: 9 gamma / (mu0 Ms^2) (Skomski, eq.
    10.18).

    A wall through the middle is taken to remove half of the stray field energy, which is a guess:
    Kittel took all of it, and Brown's more careful working differs again, by a factor of 2 to 3 for
    iron. So it gives the order of magnitude of the radius, not a digit.
    """
    if not _positive(wall_energy_, saturation):
        raise ChemError("the wall energy and the saturation magnetisation must be above zero")
    return 9 * wall_energy_ / (_mu0 * saturation**2)


def splitting_pays(radius, wall_energy_, saturation):
    """Whether a wall removes more stray field energy than it costs: half of it against the wall."""
    return stray_field_energy(radius, saturation) / 2 > wall_cost(radius, wall_energy_)


# ---------------------------------------------------------------------------------------------
# What the theorems below use: iron and cobalt at room temperature.
# ---------------------------------------------------------------------------------------------

_iron = {
    "saturation": measured("1.71(1)e6 A/m", "coey-2001"),
    "anisotropy": measured("48(1)e3 J/m^3", "coey-2001"),
    "exchange": measured("8.3(1)e-12 J/m", "coey-2001"),
}
_cobalt = {
    "saturation": measured("1.45(1)e6 A/m", "coey-2001"),
    "anisotropy": measured("530(10)e3 J/m^3", "coey-2001"),
    "exchange": measured("10.3(1)e-12 J/m", "coey-2001"),
}


# The same cobalt as plain numbers, for the theorems that test the shape of a formula and not
# nature:
# the same input twice would otherwise count its uncertainty twice.
_K_CO, _MS_CO = quantity("530 kJ/m^3"), quantity("1.45e6 A/m")
_A_CO = quantity("10.3e-12 J/m")


@theorem
def a_field_along_the_axis_must_reach_two_k_over_mu0_ms():
    """H_K is 2 K / (mu0 Ms): mu0 H_K is 0.731 T for cobalt, and 0.056 T for iron, which is soft.

     The astroid at 45 degrees is
    at half of H_K, and at 0 and 90 degrees at all of it, as Tannous and Gieraltowski state.
    """
    h_co = anisotropy_field(_K_CO, _MS_CO)
    h_fe = anisotropy_field(quantity("48 kJ/m^3"), quantity("1.71e6 A/m"))
    k, ms = _K_CO, _MS_CO
    half = switching_field_at(k, ms, pi / 4)
    return (
        # In tesla (mu0 H): cobalt 0.73, iron 0.056.
        abs(_mu0 * h_co - quantity("0.731 T")) < quantity("0.001 T")
        and abs(_mu0 * h_fe - quantity("0.0561 T")) < quantity("0.0001 T")
        # The axis, and the hard axis, flip at H_K; between them it is easier, and
        # lowest at 45 degrees, at half.
        and agrees(switching_field_at(k, ms, 0 * pi), h_co)
        and agrees(switching_field_at(k, ms, pi / 2), h_co)
        and agrees(half, h_co / 2)
        and switching_field_at(k, ms, pi / 8) < h_co
        and switching_field_at(k, ms, pi / 8) > half
        # A field of a quarter turn from the axis is symmetric with one of none.
        and agrees(switching_field_at(k, ms, pi / 3), switching_field_at(k, ms, pi / 6))
        # The law, with its range.
        and stoner_wohlfarth_switching(half, k, ms, pi / 4)
        and not stoner_wohlfarth_switching(h_co, k, ms, pi / 4)
        and not stoner_wohlfarth_switching.applies(h_co, k, ms, 2 * pi / 3)
        and not stoner_wohlfarth_switching.applies(h_co, k, ms, -pi / 6)
        and not stoner_wohlfarth_switching.applies(h_co, 0 * k, ms, pi / 6)
    )


@theorem
def the_switching_fields_lie_on_the_astroid():
    """The field that flips the grain at an angle lies on (x^2 + y^2 - 1)^3 + 27 x^2 y^2 = 0.

    That curve has no fractional power, so it is a check of the formula that does not use it. Inside
    it, the grain has two stable states, and outside it one.
    """
    k, ms = _K_CO, _MS_CO
    h_k = anisotropy_field(k, ms)

    def on_curve(angle):
        """The astroid's polynomial at the switching field in the direction of the angle."""
        h = switching_field_at(k, ms, angle)
        return agrees(astroid(h * cos(angle), h * sin(angle), k, ms), 0)

    inside = astroid(h_k * exact("0.3"), h_k * exact("0.3"), k, ms)
    outside = astroid(h_k * exact("0.7"), h_k * exact("0.7"), k, ms)
    return (
        all(on_curve(a) for a in (pi / 12, pi / 6, pi / 4, pi / 3)) and inside < 0 and outside > 0
    )


@theorem
def a_swept_field_leaves_the_grain_in_the_state_it_came_from():
    """Sweep the field down and up again, and the moment at zero field is up on the way down, and
    down on the way up.

    The grain is cobalt, with the field 10 degrees off its axis, where the switching field is 0.67
    of
    H_K. The field is swept at H_K per 400 relaxation times, slowly enough that the moment follows
    the minimum. At the same field, zero, the grain is in a different state after the field has been
    at -H_K: the field alone does not set the state. That is a memory of one bit, which is how a
    hard
    disk keeps data.
    """
    tau = quantity("1 ns")
    one = grain(_K_CO, _MS_CO, pi / 18, tau, 1 / (400 * tau), 1)
    h_k = one.h_k

    # The field is at zero after the time to fall from the peak, and again after the turn
    # and the same time to rise.
    fall = one.peak / one.sweep
    now = world(tau / 2).add("grain", one).let(sweeps, rolls_downhill)
    going_down, coming_back = now.after(fall).grain, now.after(3 * fall).grain
    return (
        abs(going_down.field) < h_k / 100
        and abs(coming_back.field) < h_k / 100
        and along_the_axis(going_down) > exact("0.98")
        and along_the_axis(coming_back) < -exact("0.98")
        and h_k / 2 < switching_field_at(_K_CO, _MS_CO, pi / 18) < h_k
    )


@theorem
def the_moment_flips_when_the_field_reaches_the_switching_field_and_not_before():
    """The grain at 10 degrees holds its moment at -0.6 H_K and has flipped at -0.75 H_K.

    The switching field there is 0.674 H_K, between the two. The field is falling from +H_K.
    """
    tau = quantity("1 ns")
    one = grain(_K_CO, _MS_CO, pi / 18, tau, 1 / (400 * tau), 1)
    now = world(tau / 2).add("grain", one).let(sweeps, rolls_downhill)
    switch = switching_field_at(_K_CO, _MS_CO, pi / 18) / one.h_k

    # Times at which the field has fallen to -0.6 and -0.75 of H_K.
    held, flipped = now.after(640 * tau).grain, now.after(700 * tau).grain
    return (
        exact("0.6") < switch < exact("0.75")
        and along_the_axis(held) > exact("0.9")
        and along_the_axis(flipped) < -exact("0.9")
    )


@theorem
def a_raw_energy_slope_bracket_finds_the_switching_field():
    """The exact raw energy-slope bracket finds the switching field at several angles.

    It agrees within 1% from near the easy axis to near the hard axis, as `switching_field` was
    tried. Exactly on the axis the moment sits on top of the hill and stays, and heat or a small
    tilt is what makes it fall in a real grain.
    """
    k, ms = _K_CO, _MS_CO
    return (
        all(switching_field.gap(k, ms, a).most < exact("0.01") for a in (pi / 36, pi / 12, pi / 4))
        and not switching_field.applies(k, ms, 0 * pi)
        and not switching_field.applies(k, ms, pi / 2)
        and not switching_field.applies(k, 0 * ms, pi / 6)
        and switching_field.applies(k, ms, pi / 6)
    )


@theorem
def a_real_magnet_switches_below_h_k():
    """Brown's paradox: the measured coercive field is a fraction of 2 K / (mu0 Ms), here 0.35 of
    it.

    Aligned HfCo7 nanoparticles, each far below the single-domain size, reverse at mu0 H = 0.865 T
    (8.65 kOe) at 300 K, where Stoner and Wohlfarth give 2.45 T (24.5 kOe from their K1 and Ms). The
    grains interact and have defects, and either lets the moment start to turn at a weak
    spot. The law does not fit, and this says so, and it does not widen its bound.
    """
    coercive = measured("0.865(1) T", "balasubramanian-2014")
    predicted = measured("2.45(1) T", "balasubramanian-2014")
    return not agrees(coercive, predicted) and exact("0.34") < coercive / predicted < exact("0.37")


def _printed(text, unit):
    """A number as printed in a table, to half a unit of its last digit either way."""
    one = quantity(f"1 {unit}")
    half = exact("0.5") / 10 ** len(text.partition(".")[2])
    return Quantity(exact(text) * one.value, one.dimension, half * one.value, measured=True)


@theorem
def walls_in_cobalt_are_a_dozen_nanometres_and_in_iron_the_formula_is_wrong():
    """Cobalt (A = 10.3 pJ/m, K = 530 kJ/m^3): 13.9 nm and 9.3 mJ/m^2, as Skomski's table gives.

    That check is of the arithmetic against his table, which uses the same formulas. Nature is
    measured for iron: a 180 degree wall in Fe(100) is 210 +- 40 nm wide (Oepen and Kirschner),
    and the formula with its A = 8.3 pJ/m and K1 = 48 kJ/m^3 gives 41 nm, a fifth of it.
    Iron is cubic, so its wall has to pass through a hard direction, a case the model with one easy
    axis does not describe, and the wall is wider. The law is false there, and says so.
    """
    a_co, k_co = _cobalt["exchange"], _cobalt["anisotropy"]
    a_fe, k_fe = _iron["exchange"], _iron["anisotropy"]
    # Table 10.2 prints 14 nm and 9.3 mJ/m^2: half a unit of the last digit, either way, is the
    # whole of its error. It states no other, and takes the same A and K.
    table_width = _printed("14", "nm")
    table_energy = _printed("9.3", "mJ/m^2")
    seen = measured("210(40) nm", "oepen-kirschner-1989")
    return (
        bloch_wall_width(table_width, a_co, k_co)
        and bloch_wall_energy(table_energy, a_co, k_co)
        # Iron: the energy is not in doubt, as no one measured it here, but the width is.
        and not bloch_wall_width(seen, a_fe, k_fe)
        and wall_width(a_fe, k_fe).most < seen.least
        and not bloch_wall_width.applies(seen, 0 * a_fe, k_fe)
        and not bloch_wall_energy.applies(seen, a_fe, -k_fe)
    )


@theorem
def a_wall_costs_anisotropy_and_exchange_in_equal_halves():
    """In the wall, exchange and anisotropy hold the same energy at each point (the Euler equation).

    So the energy per area is the width times the mean of K sin^2(theta) plus the same for exchange:
    with the profile theta(x) = 2 atan(exp(x / sqrt(A / K))), each of the two terms is 2 sqrt(A K),
    and
    4 sqrt(A K) is twice that. The integral of K sin^2 is checked by summing a tanh-shaped
    profile in a thousand slices, not by the formula.
    """
    a, k = _A_CO, _K_CO
    delta0 = sqrt(a / k)

    # sin(theta) = 1 / cosh(x / delta0) for this profile: K sum / cosh^2 over -20 delta0 to 20
    # delta0.
    # The sum of 1 / cosh^2(u) du from -20 to 20 is 2 tanh(20), which is 2 to 17 digits.
    slices = 2000
    du = exact(40) / slices
    total = sum(
        du * 4 / (exp(-20 + (j + exact("1/2")) * du) + exp(20 - (j + exact("1/2")) * du)) ** 2
        for j in range(slices)
    )
    anisotropy_part = k * delta0 * total
    return abs(anisotropy_part / (2 * sqrt(a * k)) - 1) < exact("1e-6") and abs(
        2 * anisotropy_part / wall_energy(a, k) - 1
    ) < exact("1e-6")


@theorem
def a_big_magnet_splits_because_volume_beats_area():
    """The stray field energy grows as r^3 and the wall as r^2, so there is a radius above which
    splitting pays.

    For cobalt it is 32 nm here, and 34 nm in Skomski's Table 10.2, which takes mu0 Ms = 1.76 T and
    not
    Coey's 1.45 MA/m (1.82 T), so that the two are 7% apart. At half of it,
    splitting costs more than it saves, and at twice it, less. A grain 10 times the radius gains 10
    times
    more than it pays.
    """
    a, k, ms = _A_CO, _K_CO, _MS_CO
    gamma = wall_energy(a, k)
    r = single_domain_radius(gamma, ms)
    table = measured("34.0(5) nm", "skomski-2001")
    return (
        exact("0.9") * table.least < r.least
        and r.most < table.most
        and not splitting_pays(r / 2, gamma, ms)
        and splitting_pays(2 * r, gamma, ms)
        # At the radius, the two are the same.
        and agrees(stray_field_energy(r, ms) / 2, wall_cost(r, gamma))
        # Ten times more radius: a thousand times the volume, a hundred times the area.
        and stray_field_energy(10 * r, ms) / wall_cost(10 * r, gamma)
        > 9 * stray_field_energy(r, ms) / wall_cost(r, gamma)
        and not _positive(0 * gamma, ms)
    )


@theorem
def the_single_domain_size_of_iron_is_right_to_a_factor_of_two():
    """Iron grains of 12 nm across are the largest that the estimate allows; seen, 15 to 26 nm.

    The estimate is below all the sightings that were found. The numbers are those of a thesis
    that collected them from papers, and these were of different grains and made in different ways,
    which is
    why this is only claimed to a factor of 2. The sightings of cobalt (Co, 70 nm, in a table
    of surveys) are calculated and not seen, so cobalt is not tested here.
    """
    a, k, ms = _iron["exchange"], _iron["anisotropy"], _iron["saturation"]
    diameter = 2 * single_domain_radius(wall_energy(a, k), ms)
    # The smallest and largest sightings, as plain metres: they are a scatter between papers, so
    # they
    # carry no error of their own.
    smallest, largest = exact("15e-9"), exact("26e-9")
    estimate = middle(diameter).value
    return (
        # 12 nm, and below every sighting, and above 0.45 of the largest.
        exact("11e-9") < estimate < exact("14e-9")
        and estimate < smallest
        and estimate > exact("0.45") * largest
    )


@theorem
def inside_a_domain_every_spin_is_lined_up_so_the_saturation_is_n_times_the_moment():
    """Ms = n m: iron's 8.49e28 atoms per m^3, each with 2.23 mu_B, give 1.76 MA/m, a bit above
    1.71.

    The two agree to their errors, with the prediction 2.7% high. The table moment is for low
    temperature, and the saturation is at room temperature, where heat leaves the spins not quite
    lined up, so a prediction a few percent high is what to expect. The Brillouin function that
    gives the share goes to 1 as x grows, as `magnetic_materials` states.
    """
    density = measured("7874(1) kg/m^3", "coey-2001")
    atomic_mass = measured("55.845(2) g/mol", "iupac-atomic-weights")
    moment = measured("2.23(1)", "skomski-2001") * _moments.bohr_magneton
    per_volume = density * _avogadro / atomic_mass
    predicted = per_volume * moment
    seen = _iron["saturation"]
    return (
        agrees(predicted, seen)
        and exact("1.00") < middle(predicted / seen).value < exact("1.05")
        and _materials.brillouin(exact(1), exact(30)) > exact("0.999")
    )


# ---------------------------------------------------------------------------------------------
# How a moment moves: Gilbert's equation.
# ---------------------------------------------------------------------------------------------

_cross = use("magnetism").cross
_hbar = _constants.reduced_planck

_GILBERT = (
    "Gilbert, IEEE Trans. Magn. 40, 3443 (2004), doi:10.1109/TMAG.2004.836740; its "
    "Landau-Lifshitz form as in the Wikipedia article Landau-Lifshitz-Gilbert equation, eq. 2a"
)

electron_gyromagnetic_ratio = abs(_moments.electron_g) * _moments.bohr_magneton / _hbar
"""gamma = |g| mu_B / hbar: how many radians a second the spin of a free electron turns about a
field of one tesla."""


def gilbert_rate(moment, field, gyromagnetic, damping):
    """dm/dt of a unit moment m in the effective field B, in tesla, from Gilbert's equation:
    -gamma / (1 + alpha^2) (m x B + alpha m x (m x B)).

    The first term turns the moment round the field, as Larmor's precession does; the second
    leans it toward the field, so it spirals in. `alpha` is Gilbert's damping, a pure number."""
    turn = _cross(moment, field)
    lean = _cross(moment, turn)
    scale = -gyromagnetic / (1 + damping**2)
    return tuple(scale * (t + damping * n) for t, n in zip(turn, lean, strict=True))


def _a_unit_moment(rate, moment, field, gyromagnetic, damping):
    """The moment is a direction, of length 1; gamma is above zero; the damping is not negative.

    The equation moves a direction: the size of the magnetisation stays the saturation, so a
    moment of another length is not one it describes. A negative damping would feed the
    precession with energy from nowhere."""
    return (
        sum(part * part for part in moment) == 1
        and gyromagnetic > 0 * gyromagnetic
        and damping >= 0
    )


@law(when=_a_unit_moment, source=_GILBERT)
def gilbert_damping(rate, moment, field, gyromagnetic, damping):
    """A moment moves as dm/dt = -gamma m x B + alpha m x dm/dt (Gilbert).

    The drag is against the moment's own motion. Approximate: one damping constant for a
    whole magnet, and a moment that moves as one, without spin waves inside it."""
    drive = _cross(moment, field)
    drag = _cross(moment, rate)
    return all(
        agrees(r, -gyromagnetic * d + damping * g)
        for r, d, g in zip(rate, drive, drag, strict=True)
    )


@theorem
def a_damped_moment_spirals_into_the_field_without_changing_its_length():
    """A moment across a field turns round it at gamma B / (1 + alpha^2), and leans toward it at
    alpha times that: the explicit form solves Gilbert's equation. Its rate is at right angles to
    it, so its length stays 1. A moment twice too long, and a negative damping, are refused."""
    gamma = quantity("2e11 Hz") / quantity("1 T")
    b = quantity("1 T")
    alpha = exact("1/10")
    across = (1, 0, 0)
    rate = gilbert_rate(across, (0 * b, 0 * b, b), gamma, alpha)
    speed = gamma * b / (1 + alpha**2)
    tilted = (exact("3/5"), 0, exact("4/5"))
    tilted_rate = gilbert_rate(tilted, (0 * b, b, b), gamma, alpha)
    law = gilbert_damping
    return (
        agrees(rate[1], speed)
        and agrees(rate[2], alpha * speed)
        and agrees(rate[0], 0 * speed)
        and agrees(sum(m * r for m, r in zip(tilted, tilted_rate, strict=True)), 0 * speed)
        and law(rate, across, (0 * b, 0 * b, b), gamma, alpha)
        and law(tilted_rate, tilted, (0 * b, b, b), gamma, alpha)
        and not law.applies(rate, (2, 0, 0), (0 * b, 0 * b, b), gamma, alpha)
        and not law.applies(rate, across, (0 * b, 0 * b, b), gamma, -alpha)
    )


@theorem
def an_undamped_moment_turns_at_the_spin_resonance_frequency():
    """With no damping a moment turns round a field of one tesla at gamma B, 28.02 GHz times
    2 pi for a free electron: the frequency at which its spin flips in resonance. A damping of
    1/100 slows it by one part in 10,000."""
    gamma = electron_gyromagnetic_ratio
    b = quantity("1 T")
    still = gilbert_rate((1, 0, 0), (0 * b, 0 * b, b), gamma, 0)
    damped = gilbert_rate((1, 0, 0), (0 * b, 0 * b, b), gamma, exact("1/100"))
    flip = _moments.resonance(_moments.electron_g, _moments.bohr_magneton, b)
    return (
        agrees(still[1], 2 * pi * flip)
        and quantity("28.02 GHz") < still[1] / (2 * pi) < quantity("28.03 GHz")
        and agrees(damped[1] / still[1], 1 / (1 + exact("1/10000")))
    )


# ---------------------------------------------------------------------------------------------
# A chiral twist: the Dzyaloshinskii-Moriya interaction.
# ---------------------------------------------------------------------------------------------

_DM = (
    "Dzyaloshinsky, J. Phys. Chem. Solids 4, 241 (1958), doi:10.1016/0022-3697(58)90076-3; "
    "Moriya, Phys. Rev. 120, 91 (1960), doi:10.1103/PhysRev.120.91; in the form of Rohart and "
    "Thiaville, Phys. Rev. B 88, 184422 (2013), doi:10.1103/PhysRevB.88.184422, eqs. 10 and 11"
)


def spiral_period(exchange, dmi):
    """The period of the cycloid that the interaction D twists a magnet with no anisotropy into:
    4 pi A / |D|, that is 2 pi xi with xi = 2 A / |D|."""
    return 4 * pi * exchange / abs(dmi)


def chiral_wall_energy(exchange, anisotropy, dmi):
    """The energy per area of a wall of the favoured handedness: 4 sqrt(A K) - pi |D|. The wall
    turns by pi, and the interaction pays D for each radian of the turn."""
    return wall_energy(exchange, anisotropy) - pi * abs(dmi)


def critical_dmi(exchange, anisotropy):
    """D_c = 4 sqrt(A K) / pi: above it a wall costs less than nothing, so walls fill the magnet
    and it becomes a cycloid."""
    return wall_energy(exchange, anisotropy) / pi


def _a_wall_that_holds(energy, exchange, anisotropy, dmi):
    """A and K are above zero, and abs(D) is below D_c. Above D_c walls pay for themselves, crowd
    together, and the magnet is a cycloid, not uniform domains with one wall between."""
    return _positive(exchange, anisotropy) and abs(dmi) < critical_dmi(exchange, anisotropy)


@law(when=_a_wall_that_holds, source=_DM)
def chiral_walls_cost_less(energy, exchange, anisotropy, dmi):
    """A wall of the handedness that D favours costs 4 sqrt(A K) - pi |D| per area.

    Approximate: a film thin enough for the interface interaction to act through it, one easy
    axis across the film, and no stray field."""
    return agrees(energy, chiral_wall_energy(exchange, anisotropy, dmi))


def _a_twist(period, exchange, anisotropy, dmi):
    """A is above zero, K is zero and D is not zero. With no D there is no twist: the magnet stays
    uniform, and its period would be endless. With an easy axis the turn is no longer steady, and
    below D_c the magnet does not twist at all but stays in domains."""
    return exchange > 0 * exchange and anisotropy == 0 * anisotropy and abs(dmi) > 0 * dmi


@law(when=_a_twist, source=_DM)
def a_chiral_magnet_twists_into_a_cycloid(period, exchange, anisotropy, dmi):
    """With no anisotropy, the interaction D turns the moment at a steady rate, one turn in
    4 pi A / |D|.

    Approximate: no field, which also deforms the steady turn. The range asks for no anisotropy."""
    return agrees(period, spiral_period(exchange, dmi))


# Rohart and Thiaville's parameters for a Pt/Co/AlOx film, printed without errors, and the
# lengths they give for them: Delta = 5.6 nm, D_c = 3.6 mJ/m^2, and xi = 10.67 nm at
# D = 3 mJ/m^2.
_A_FILM, _K_FILM = quantity("16e-12 J/m"), quantity("510e3 J/m^3")


@theorem
def a_cobalt_film_keeps_its_walls_up_to_3_6_millijoules_per_square_metre():
    """For Rohart and Thiaville's film, sqrt(A / K) is 5.6 nm and D_c is 3.6 mJ/m^2. At
    D = 3 mJ/m^2 a wall still costs 4 sqrt(A K) - 3 pi mJ/m^2, above zero, and the twist length is
    xi = 10.67 nm. At 4 mJ/m^2 the walls give way to a cycloid, and the wall law refuses.

    The twist law is refused for this film, because its anisotropy holds it in domains below D_c.
    Without anisotropy the same D would turn the moment once in 2 pi xi = 67 nm, and the twist law
    holds for that magnet. With no D at all there is no twist, and the twist law refuses."""
    d = quantity("3e-3 J/m^2")
    stronger = quantity("4e-3 J/m^2")
    period = spiral_period(_A_FILM, d)
    energy = chiral_wall_energy(_A_FILM, _K_FILM, d)
    walls, twist = chiral_walls_cost_less, a_chiral_magnet_twists_into_a_cycloid
    return (
        quantity("5.6 nm") < sqrt(_A_FILM / _K_FILM) < quantity("5.61 nm")
        and quantity("3.6e-3 J/m^2") < critical_dmi(_A_FILM, _K_FILM) < quantity("3.7e-3 J/m^2")
        and quantity("10.66 nm") < period / (2 * pi) < quantity("10.67 nm")
        and quantity("67 nm") < period < quantity("68 nm")
        and energy > quantity("0 J/m^2")
        and walls(energy, _A_FILM, _K_FILM, d)
        and not walls.applies(energy, _A_FILM, _K_FILM, stronger)
        and not twist.applies(period, _A_FILM, _K_FILM, d)
        and twist(period, _A_FILM, 0 * _K_FILM, d)
        and twist.applies(period, _A_FILM, 0 * _K_FILM, d)
        and not twist.applies(period, _A_FILM, 0 * _K_FILM, 0 * d)
    )


@theorem
def at_the_critical_strength_a_wall_costs_nothing():
    """At D = D_c the chiral wall's energy is zero: the interaction pays for all of the wall that
    exchange and anisotropy charge. Shown for cobalt's A and K."""
    dc = critical_dmi(_A_CO, _K_CO)
    return agrees(chiral_wall_energy(_A_CO, _K_CO, dc), 0 * dc) and agrees(
        pi * dc, wall_energy(_A_CO, _K_CO)
    )


# ---------------------------------------------------------------------------------------------
# Skyrmions: a wall closed into a ring.
# ---------------------------------------------------------------------------------------------

_SKYRMION = (
    "Belavin and Polyakov, JETP Lett. 22, 245 (1975); as quoted, with the wall-energy model "
    "of eq. 1, in Buttner, Lemesh and Beach, arXiv:1704.08489, published as Sci. Rep. 8, 4464 "
    "(2018), doi:10.1038/s41598-018-22242-8"
)


def skyrmion_exchange_floor(exchange, thickness):
    """8 pi A d: the least exchange energy of a skyrmion of charge 1 in a film of thickness d,
    whatever its size (Belavin and Polyakov)."""
    return 8 * pi * exchange * thickness


def bubble_skyrmion_energy(radius, thickness, exchange, anisotropy, dmi):
    """The wall of a large skyrmion of radius R: its area 2 pi R d times a chiral wall's energy
    per area, 2 pi R d (4 sqrt(A K) - pi |D|). It leaves out the stray field and any applied
    field, which set where R settles."""
    return 2 * pi * radius * thickness * chiral_wall_energy(exchange, anisotropy, dmi)


def _a_film(energy, exchange, thickness):
    """A and the thickness are above zero."""
    return _positive(exchange, thickness)


@law(when=_a_film, source=_SKYRMION)
def belavin_polyakov_floor(energy, exchange, thickness):
    """The exchange energy of a skyrmion of charge 1 is at least 8 pi A d.

    Approximate: a film thin enough that the moment does not change through it, and a continuous
    moment. On a lattice a skyrmion can shrink through a point and lose its charge, so the floor
    is the cost of making one, not a promise that it lasts."""
    return energy >= skyrmion_exchange_floor(exchange, thickness)


def _a_bubble(energy, radius, thickness, exchange, anisotropy, dmi):
    """A, K, and the thickness are above zero, abs(D) is below D_c, and the radius is at least 100
    wall widths sqrt(A / K). A smaller skyrmion squeezes its wall, which then costs more than the
    wall of a flat domain; above D_c no wall costs anything and the skyrmion grows into the
    cycloid."""
    return (
        _positive(exchange, anisotropy, thickness)
        and abs(dmi) < critical_dmi(exchange, anisotropy)
        and radius >= 100 * sqrt(exchange / anisotropy)
    )


@law(when=_a_bubble, source=_SKYRMION)
def a_bubble_skyrmion_costs_its_wall(energy, radius, thickness, exchange, anisotropy, dmi):
    """The wall of a bubble skyrmion of radius R costs 2 pi R d (4 sqrt(A K) - pi |D|).

    Approximate: a thin wall, the same at every radius, round a domain much wider than the wall;
    no stray field and no applied field. Buttner, Lemesh and Beach find that the wall width still
    changes with R up to about 100 wall widths, so the range starts there."""
    return agrees(energy, bubble_skyrmion_energy(radius, thickness, exchange, anisotropy, dmi))


@theorem
def a_bubble_in_a_cobalt_film_pays_more_exchange_than_the_floor():
    """In Rohart and Thiaville's film at D = 3 mJ/m^2, 1 nm thick, a bubble of radius 120 wall
    widths (672 nm) costs its wall, and the exchange in that wall, half of 4 sqrt(A K), meets
    the floor of 8 pi A d many times over. A skyrmion ten times smaller is not a bubble, and at
    D = 4 mJ/m^2, above D_c, the bubble law refuses too."""
    d, thickness = quantity("3e-3 J/m^2"), quantity("1 nm")
    radius = 120 * sqrt(_A_FILM / _K_FILM)
    energy = bubble_skyrmion_energy(radius, thickness, _A_FILM, _K_FILM, d)
    exchange_part = 2 * pi * radius * thickness * wall_energy(_A_FILM, _K_FILM) / 2
    law = a_bubble_skyrmion_costs_its_wall
    return (
        law(energy, radius, thickness, _A_FILM, _K_FILM, d)
        and energy > quantity("0 J")
        and belavin_polyakov_floor(exchange_part, _A_FILM, thickness)
        and exchange_part > 10 * skyrmion_exchange_floor(_A_FILM, thickness)
        and not law.applies(energy, radius / 10, thickness, _A_FILM, _K_FILM, d)
        and not law.applies(energy, radius, thickness, _A_FILM, _K_FILM, quantity("4e-3 J/m^2"))
    )


@theorem
def a_thin_wall_would_reach_the_floor_at_two_wall_widths():
    """The exchange in a thin wall round a ring of radius R is 2 pi R d 2 sqrt(A K). It equals
    8 pi A d at R = 2 sqrt(A / K): so the thin-wall picture would dip below the floor in a
    skyrmion smaller than two wall widths, where it no longer holds. Shown for cobalt. A film
    with no thickness holds no skyrmion, and the floor law refuses it."""
    thickness = quantity("1 nm")
    radius = 2 * sqrt(_A_CO / _K_CO)
    exchange_part = 2 * pi * radius * thickness * wall_energy(_A_CO, _K_CO) / 2
    floor = skyrmion_exchange_floor(_A_CO, thickness)
    law = belavin_polyakov_floor
    return (
        agrees(exchange_part, floor)
        and not law(floor / 2, _A_CO, thickness)
        and not law.applies(floor, _A_CO, 0 * thickness)
    )


@theorem
def at_the_critical_strength_a_skyrmion_costs_nothing_to_grow():
    """At D = D_c a chiral wall costs nothing, so a bubble of any size costs nothing: it can grow
    without limit, and above D_c the magnet fills with twist. Shown for cobalt, 1 nm thick."""
    dc = critical_dmi(_A_CO, _K_CO)
    thickness, radius = quantity("1 nm"), quantity("1 um")
    return agrees(bubble_skyrmion_energy(radius, thickness, _A_CO, _K_CO, dc), quantity("0 J"))
