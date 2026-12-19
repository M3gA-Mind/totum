"""Why a horizon has temperature T = kappa / (2 pi).

A late-time black hole with a settled horizon mixes the positive and negative frequencies of a
free bosonic field. Let |alpha|^2 and |beta|^2 be the squared magnitudes of the mixing
coefficients. Hawking's mixing relation gives |beta|^2 = exp(-2 pi omega / kappa) |alpha|^2,
where kappa is the surface gravity. The bosonic commutation relations fix
|alpha|^2 - |beta|^2 = 1. The mean mode occupation is |beta|^2.

Together these premises give the Bose-Einstein occupation at T = kappa / (2 pi) for every
positive angular frequency omega and positive kappa, with hbar = c = k = 1. For a rotating
horizon, omega is measured relative to the horizon's rotation. The spectrum here describes
the horizon modes before scattering outside it and assumes negligible back-reaction.
For a uniformly accelerated observer in the vacuum, Unruh's result replaces kappa with the
observer's proper acceleration.

The first law equates dM minus the work of changing angular momentum to both
kappa dA / (8 pi) and T dS. Thus dS = dA / 4 for any change of mass and turn in the
subextremal Kerr family, where M > 0 and |a| < M. The entropy is A / 4 in Planck units
with the additive constant set to zero.
In the symbolic proofs pi is an arbitrary number above 3, which includes pi.
"""

_constants = use("constants")
_hbar, _c, _boltzmann = _constants.reduced_planck, _constants.speed_of_light, _constants.boltzmann
_gravity = _constants.gravitational
_holes = use("rotating_black_holes")
_identical = use("identical_particles")
_stars = use("stars")

_HAWKING = "Hawking, Commun. Math. Phys. 43, 199 (1975); Unruh, Phys. Rev. D 14, 870 (1976)"
_NORM = "Hawking, Commun. Math. Phys. 43, 199 (1975), the commutation relations of the field"

# The squares of the coefficients, and the weight e^(-x) of the mixing, with x = 2 pi omega / kappa.
_alpha2, _beta2, _weight = unknown("alpha2"), unknown("beta2"), unknown("w")


def thermal_exponent(frequency, pull, circle):
    """The power of e in the mixing, 2 pi omega / kappa. `circle` is pi or an unknown above 3."""
    return 2 * circle * frequency / pull


def mixing_weight(frequency, pull, circle):
    """The weight of the mixing, e^(-2 pi omega / kappa): how much of |alpha|^2 is |beta|^2."""
    return exp(-thermal_exponent(frequency, pull, circle))


def hawking_temperature(pull, circle):
    """The temperature of a horizon with this pull, kappa / 2 pi, in units of hbar = c = k = 1."""
    return pull / (2 * circle)


def _planck_number(frequency, temperature):
    """Evaluate the library Bose-Einstein occupation with hbar = k = 1."""
    # One kelvin fixes the SI scale for both energy and temperature and cancels in the ratio.
    kelvin = quantity("1 K")
    energy = frequency * (_boltzmann * kelvin)
    return _identical.mean_occupation(energy, quantity("0 J"), temperature * kelvin, False)


def pull_of_a_still_hole(mass_):
    """The pull at the edge of a hole without turn, c^4 / (4 G M), as an acceleration."""
    return _c**4 / (4 * _gravity * mass_)


def temperature_of_pull(pull):
    """The temperature of a horizon with this pull as an acceleration: hbar kappa / (2 pi c k)."""
    return _hbar * pull / (2 * pi * _c * _boltzmann)


def _small_weight(alpha2, beta2, weight):
    """The weight is strictly between 0 and 1, the alpha square is positive,
    and the beta square is nonnegative.
    """
    return weight > 0, weight < 1, alpha2 > 0, beta2 >= 0


def _squares(alpha2, beta2):
    """The beta square is nonnegative."""
    return beta2 >= 0


_example = [_alpha2 == 2, _beta2 == 1, _weight == exact("1/2")]


@law(when=_small_weight, over=(_alpha2, _beta2, _weight), source=_HAWKING, example=_example)
def mode_mixing(alpha2, beta2, weight):
    """|beta|^2 = w |alpha|^2, with w = e^(-2 pi omega / kappa) for a wave of frequency omega.

    Put `mixing_weight(omega, kappa, pi)` in for w. Use a positive angular frequency in the
    horizon frame and a positive surface gravity kappa. The relation holds for free bosonic
    horizon modes at late times before exterior scattering, with negligible back-reaction
    (Hawking, 1975). For a uniformly accelerated observer in the vacuum, kappa is the proper
    acceleration (Unruh, 1976).
    """
    return beta2 == weight * alpha2


@law(when=_squares, over=(_alpha2, _beta2), source=_NORM, example=[_alpha2 == 2, _beta2 == 1])
def unit_norm(alpha2, beta2):
    """|alpha|^2 - |beta|^2 = 1: what keeps the commutation relations of the bosons of the field."""
    return alpha2 - beta2 == 1


@law(
    when=_small_weight,
    over=(_alpha2, _beta2, _weight),
    from_=[mode_mixing, (unit_norm, (_alpha2, _beta2))],
    example=_example,
)
def mixing_gives_the_number(alpha2, beta2, weight):
    """The number of quanta in the mode, |beta|^2, has |beta|^2 (1 - w) = w.

    With w = e^(-x) this is |beta|^2 = 1 / (e^x - 1). The theorems below put that in.
    """
    return beta2 * (1 - weight) == weight


def number_in_the_mode(weight):
    """The number of quanta |beta|^2 that the laws leave for a weight w: w / (1 - w)."""
    return weight / (1 - weight)


@theorem
def the_two_laws_leave_one_number_in_the_mode():
    """For every weight between 0 and 1, |beta|^2 is w / (1 - w), and |alpha|^2 is 1 / (1 - w)."""
    # The squares of the coefficients and the weight of the mixing.
    alpha2, beta2, weight = unknown("alpha2"), unknown("beta2"), unknown("w")
    case = [alpha2 == 2, beta2 == 1, weight == exact("1/2")]
    # The laws are called once their range is given, so each is a `given` of its own.
    with (
        given(alpha2 > 0, beta2 >= 0, weight > 0, weight < 1, example=case),
        given(mode_mixing(alpha2, beta2, weight), unit_norm(alpha2, beta2), example=case),
    ):
        return show(beta2 == number_in_the_mode(weight)) and show(alpha2 == 1 / (1 - weight))


def _planck_at_the_horizon(omega, pull, circle):
    """Whether, for this frequency and pull, the weight is in (0, 1) and gives Planck's number."""
    weight = mixing_weight(omega, pull, circle)
    show(weight > 0)
    show(weight < 1)
    alpha2 = 1 / (1 - weight)
    beta2 = _planck_number(omega, hawking_temperature(pull, circle))
    # The unique occupation comes from the two laws for any weight in (0, 1).
    # Check that the predicted thermal occupation solves both with this exponential weight.
    show(beta2 == number_in_the_mode(weight))
    return show(mode_mixing(alpha2, beta2, weight)) and show(unit_norm(alpha2, beta2))


@theorem
def mode_mixing_gives_the_bose_einstein_number_for_every_frequency():
    """For every omega and kappa above zero, w / (1 - w) = 1 / (e^(2 pi omega / kappa) - 1).

    That is the Planck number of a body at T = kappa / 2 pi. So the mixing of the two laws gives
    the thermal number, at the temperature of the horizon.
    """
    omega, kappa = unknown("omega", above=0), unknown("kappa", above=0)
    return _planck_at_the_horizon(omega, kappa, unknown("pi", above=3))


@theorem
def an_accelerated_observer_sees_the_same_spectrum_at_a_over_two_pi():
    """The same law with the pull kappa replaced by the acceleration a (Unruh, 1976)."""
    # The frequency, the acceleration, and pi.
    omega, acceleration = unknown("omega", above=0), unknown("a", above=0)
    return _planck_at_the_horizon(omega, acceleration, unknown("pi", above=3))


@theorem
def the_entropy_must_be_a_quarter_of_the_area():
    """With T = kappa / 2 pi and the first law, an entropy eta A has eta = 1/4, for every hole.

    Vary the mass at fixed angular momentum. The Kerr first law balances the mass change
    against the area term. Equating the horizon temperature kappa / (2 pi) with dM / dS
    determines the coefficient of area in the entropy.
    """
    # The mass and the turn of the hole, the entropy of each unit of its area, and pi.
    mass_, turn, share = unknown("M", above=0), unknown("a"), unknown("eta", above=0)
    circle = unknown("pi", above=3)
    case = [mass_ == 5, turn == 3, share == exact("1/4"), circle == 4]
    with given(turn**2 < mass_**2, example=case):
        pull = _holes.edge_gravity(mass_, turn)
        rates = [(mass_, 1), (turn, -turn / mass_)]
        area_rate = change(_holes.area_over_8pi(mass_, turn), rates)
        momentum_rate = change(mass_ * turn, rates)
        warmth = _holes.heat_per_entropy(mass_, turn, share, circle)
        first_law = _holes.small_changes_balance(
            1, pull, area_rate, _holes.drag_at_edge(mass_, turn), momentum_rate
        )
        if not (show(momentum_rate == 0) and show(first_law)):
            return False
        with given(warmth == hawking_temperature(pull, circle), example=case):
            return show(share == exact("1/4"))


entropy_share = exact("1/4")
"""The entropy of a hole per Planck area of its edge: the number that
`the_entropy_must_be_a_quarter_of_the_area` proves."""


@theorem
def the_area_entropy_accounts_for_heat_along_every_kerr_change():
    """T d(A / 4) = dM - Omega dJ for every subextremal Kerr black hole and every variation.

    The work term Omega dJ comes from changing angular momentum. The heat term fixes
    dS = d(A / 4) even where angular momentum changes. On the connected family the
    difference S - A / 4 is therefore one constant. Set it to zero in the convention
    that entropy vanishes at zero area.
    """
    mass_, turn = unknown("M", above=0), unknown("a")
    mass_rate, turn_rate = unknown("dM"), unknown("da")
    circle = unknown("pi", above=3)
    with given(
        turn**2 < mass_**2,
        example=[mass_ == 2, turn == 1, mass_rate == 1, turn_rate == 1, circle == 4],
    ):
        rates = [(mass_, mass_rate), (turn, turn_rate)]
        pull = _holes.edge_gravity(mass_, turn)
        drag = _holes.drag_at_edge(mass_, turn)
        momentum_rate = change(mass_ * turn, rates)
        area_rate = change(_holes.area_over_8pi(mass_, turn), rates)
        first_law = _holes.small_changes_balance(mass_rate, pull, area_rate, drag, momentum_rate)
        entropy_rate = change(entropy_share * _holes.edge_area(mass_, turn, circle), rates)
        return show(
            mass_rate - drag * momentum_rate == hawking_temperature(pull, circle) * entropy_rate,
            using=[first_law],
        )


@theorem
def the_number_in_si_is_what_identical_particles_gives_for_bosons():
    """The weight of the mixing in SI gives the number of `mean_occupation` at Unruh's temperature.

    The mode has an angular frequency of 1e12 per second and the observer an acceleration of
    1e20 m/s^2, so the exponent 2 pi c omega / a is near 0.019. The two numbers come from different
    formulas: one from the weight of the mixing, one from the energy hbar omega and the
    temperature, and they agree within the bounds of the constants.
    """
    omega, acceleration = quantity("1e12 s^-1"), quantity("1e20 m s^-2")
    weight = mixing_weight(omega, acceleration / _c, pi)
    energy, temperature = _hbar * omega, temperature_of_pull(acceleration)
    bosons = _identical.mean_occupation(energy, quantity("0 J"), temperature, False)
    return agrees(number_in_the_mode(weight), bosons)


@theorem
def the_pull_of_a_still_hole_gives_hawkings_temperature():
    """hbar kappa / (2 pi c k) with kappa = c^4 / (4 G M) is Hawking's temperature, for the Sun."""
    mass_ = _stars.solar_mass
    return agrees(temperature_of_pull(pull_of_a_still_hole(mass_)), _holes.temperature(mass_))


@theorem
def the_laws_refuse_what_is_not_a_mode():
    """Check valid weights, boundary weights, and the sign of the squared magnitude."""
    inside = mode_mixing.applies(exact(2), exact(1), exact("1/2"))
    return (
        inside
        and mixing_gives_the_number.applies(exact(2), exact(1), exact("1/2"))
        and unit_norm.applies(exact(2), exact(1))
        and not mode_mixing.applies(exact(2), exact(1), exact(2))
        and not mixing_gives_the_number.applies(exact(2), exact(1), exact(0))
        and not unit_norm.applies(exact(0), exact(-1))
    )
