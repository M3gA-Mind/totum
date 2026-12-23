"""Why a horizon has temperature T = kappa / (2 pi).

A late-time black hole with a settled horizon mixes the positive and negative frequencies of a
free bosonic field. In the near-horizon vacuum model the Fourier basis uses the affine
coordinate x > 0. The outgoing mode exp(-i omega u) has power x**(i omega / kappa), since
u = -log(x) / kappa up to a shift (Hawking, 1975, section 2). Its two Abel-limit Fourier
projections give |beta|^2 = exp(-2 pi omega / kappa) |alpha|^2, where kappa is the surface
gravity. The bosonic commutation relations fix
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
The Fourier proof uses the exact angle pi. The thermal and entropy proofs also work
with any circle constant above 3.
"""

_constants = use("constants")
_hbar, _c, _boltzmann = _constants.reduced_planck, _constants.speed_of_light, _constants.boltzmann
_gravity = _constants.gravitational
_holes = use("rotating_black_holes")
_identical = use("identical_particles")
_stars = use("stars")

_NORM = "Hawking, Commun. Math. Phys. 43, 199 (1975), the commutation relations of the field"

# The squares of the normalized coefficients.
_alpha2, _beta2 = unknown("alpha2"), unknown("beta2")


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
    "''Evaluate the library Bose-Einstein occupation with hbar = k = 1.''"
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


def _squares(alpha2, beta2):
    """The beta square is nonnegative."""
    return beta2 >= 0


_y, _nu = unknown("y"), unknown("nu")


def _positive_frequencies(y, nu):
    """The ratio y = omega / kappa and the Fourier frequency nu are both positive."""
    return y > 0, nu > 0


def _fourier_squares(y, nu):
    # With x the positive affine coordinate, the Mellin power is x**(i*y).
    # Opposite Fourier signs give b = i*nu and b = -i*nu at zero damping.
    alpha_re, alpha_im = gamma_integral(1, y, 0, nu, abel=True)
    beta_re, beta_im = gamma_integral(1, y, 0, -nu, abel=True)
    return alpha_re**2 + alpha_im**2, beta_re**2 + beta_im**2


@theorem
def the_ratio_follows_from_the_fourier_projections():
    """The squared Abel-limit projections differ by the weight exp(-2 pi y)."""
    with given(*_positive_frequencies(_y, _nu)):
        alpha2, beta2 = _fourier_squares(_y, _nu)
        re, im = complex_gamma(1, _y)
        base = log(_nu**2) / 2
        plus = exp(_y * pi_angle / 2 - base)
        minus = exp(-_y * pi_angle / 2 - base)
        norm = re**2 + im**2
        alpha_norm = alpha2 == plus**2 * norm
        beta_norm = beta2 == minus**2 * norm
        weight = mixing_weight(_y, 1, pi_angle)
        shift = exp(-_y * pi_angle)
        show(alpha_norm)
        show(beta_norm)
        show(minus == plus * shift)
        powers = minus**2 == weight * plus**2
        show(powers, using=[minus == plus * shift, shift**2 == weight])
        return show(beta2 == weight * alpha2, using=[alpha_norm, beta_norm, powers])


@law(
    when=_positive_frequencies,
    over=(_y, _nu),
    from_=[the_ratio_follows_from_the_fourier_projections],
)
def mode_mixing(y, nu):
    """The squared negative Fourier projection equals exp(-2 pi y) times the positive one.

    Use y = omega / kappa for a positive horizon-frame angular frequency omega and positive
    surface gravity kappa. The Fourier frequency nu is positive. Each projection is a sum
    of squares of the real and imaginary parts of the Abel-limit Gamma integral, with
    b = i nu for alpha and b = -i nu for beta. Any common normalization preserves the relation.
    The model uses the near-horizon vacuum of a free bosonic field at late times, before
    exterior scattering and with negligible back-reaction. For uniform acceleration in the
    vacuum, use proper acceleration for kappa.
    """
    alpha2, beta2 = _fourier_squares(y, nu)
    return beta2 == mixing_weight(y, 1, pi_angle) * alpha2


@law(when=_squares, over=(_alpha2, _beta2), source=_NORM, example=[_alpha2 == 2, _beta2 == 1])
def unit_norm(alpha2, beta2):
    """|alpha|^2 - |beta|^2 = 1: what keeps the commutation relations of the bosons of the field."""
    return alpha2 - beta2 == 1


def number_in_the_mode(weight):
    """The number of quanta |beta|^2 that the laws leave for a weight w: w / (1 - w)."""
    return weight / (1 - weight)


@theorem
def the_two_laws_leave_one_number_in_the_mode():
    """For every weight between 0 and 1, |beta|^2 is w / (1 - w), and |alpha|^2 is 1 / (1 - w)."""
    # The squares of the coefficients and the weight of the mixing.
    alpha2, beta2, weight = unknown("alpha2"), unknown("beta2"), unknown("w")
    case = [alpha2 == 2, beta2 == 1, weight == exact("1/2")]
    # The checked Fourier relation is unchanged by the common normalization.
    with (
        given(alpha2 > 0, beta2 >= 0, weight > 0, weight < 1, example=case),
        given(beta2 == weight * alpha2, unit_norm(alpha2, beta2), example=case),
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
    return show(beta2 == weight * alpha2) and show(unit_norm(alpha2, beta2))


@theorem
def mode_mixing_gives_the_bose_einstein_number_for_every_frequency():
    """For every omega and kappa above zero, w / (1 - w) = 1 / (e^(2 pi omega / kappa) - 1).

    That is the Planck number of a body at T = kappa / 2 pi. So the mixing of the two laws gives
    the thermal number, at the temperature of the horizon.
    """
    omega, kappa = unknown("omega", above=0), unknown("kappa", above=0)
    return _planck_at_the_horizon(omega, kappa, unknown("circle", above=3))


@theorem
def an_accelerated_observer_sees_the_same_spectrum_at_a_over_two_pi():
    """The same law with the pull kappa replaced by the acceleration a (Unruh, 1976)."""
    # The frequency, the acceleration, and pi.
    omega, acceleration = unknown("omega", above=0), unknown("a", above=0)
    return _planck_at_the_horizon(omega, acceleration, unknown("circle", above=3))


@theorem
def the_entropy_must_be_a_quarter_of_the_area():
    """With T = kappa / 2 pi and the first law, an entropy eta A has eta = 1/4, for every hole.

    Vary the mass at fixed angular momentum. The Kerr first law balances the mass change
    against the area term. Equating the horizon temperature kappa / (2 pi) with dM / dS
    determines the coefficient of area in the entropy.
    """
    # The mass and the turn of the hole, the entropy of each unit of its area, and pi.
    mass_, turn, share = unknown("M", above=0), unknown("a"), unknown("eta", above=0)
    circle = unknown("circle", above=3)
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
    circle = unknown("circle", above=3)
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
    """Check positive Fourier inputs and the sign of the squared magnitude."""
    return (
        mode_mixing.applies(1, 1)
        and not mode_mixing.applies(0, 1)
        and not mode_mixing.applies(1, 0)
        and unit_norm.applies(2, 1)
        and not unit_norm.applies(0, -1)
    )


# How much disorder fits in a place. Lower a box of energy E and size R slowly into a black hole:
# the hole grows by at most 2 pi E R in its entropy, and the generalised second law asks that this
# be at least the entropy that fell in (Bekenstein 1981). A system that is not already a black
# hole has 2 G E / c^4 below R, so the bound is below a quarter of the area of the sphere around
# it, which a black hole reaches (the spherical bound of 't Hooft and Susskind).


def bekenstein_bound(energy, radius):
    """The most entropy that `energy` held within a sphere of `radius` can carry:
    2 pi k E R / (hbar c)."""
    return 2 * pi * _boltzmann * energy * radius / (_hbar * _c)


def spherical_bound(radius):
    """A quarter of the area of a sphere of `radius` in Planck areas, times k: the entropy of the
    black hole of that size, k pi R^2 c^3 / (hbar G)."""
    return _boltzmann * pi * radius**2 * _c**3 / (_hbar * _gravity)


def _not_a_black_hole(entropy_, energy, radius):
    """The entropy is not below zero, the energy is above zero, and the radius is at least that
    of a black hole of the same energy, 2 G E / c^4."""
    return (
        entropy_ >= 0 * _boltzmann
        and energy > quantity("0 J")
        and radius.most >= (2 * _gravity * energy / _c**4).least
    )


@law(
    when=_not_a_black_hole,
    source=(
        "Bekenstein, Universal upper bound on the entropy-to-energy ratio for bounded systems, "
        "Phys. Rev. D 23, 287 (1981), doi:10.1103/PhysRevD.23.287; in the form of Bousso, The "
        "holographic principle, Rev. Mod. Phys. 74, 825 (2002), eqs. 2.9 and 2.25, "
        "arXiv:hep-th/0203101"
    ),
)
def entropy_is_bounded_by_energy_and_size(entropy_, energy, radius):
    """The entropy of a system of total energy `energy` that fits in a sphere of `radius` is at
    most `bekenstein_bound`: 2 pi k E R / (hbar c).

    E counts all of the system's energy, its rest mass included. The bound is argued from the
    second law with black holes, not proved from the laws of matter, and it holds for systems
    that gravity holds weakly or that are round, where R is well defined.
    """
    bound = bekenstein_bound(energy, radius)
    return entropy_.most <= bound.least or agrees(entropy_, bound)


@theorem
def a_black_hole_holds_just_as_much_as_the_bound_allows():
    """A black hole without turn, with E = M c^2 and R = 2 G M / c^2, has the entropy of the
    bound: it is the most disordered thing of its size and energy. For the Sun's mass, 1.0e77 k."""
    for mass_ in (_stars.solar_mass, 10 * _stars.solar_mass, quantity("1e12 kg")):
        energy, radius = mass_ * _c**2, 2 * _gravity * mass_ / _c**2
        held = _holes.entropy(mass_)
        if not (
            entropy_is_bounded_by_energy_and_size(held, energy, radius)
            and agrees(held, spherical_bound(radius))
        ):
            return False
    sun = _holes.entropy(_stars.solar_mass) / _boltzmann
    return exact("1.04e77") < sun < exact("1.06e77")


@theorem
def outside_its_own_horizon_the_energy_bound_is_the_tighter():
    """The energy bound over the spherical bound is 2 G E / (c^4 R): the black hole radius over
    the size. For the Sun it is 4.2e-6, so the Sun may hold at most 2.5e82 k."""
    sun = _stars.sun
    energy = _stars.solar_mass * _c**2
    share = bekenstein_bound(energy, sun.radius) / spherical_bound(sun.radius)
    most = bekenstein_bound(energy, sun.radius) / _boltzmann
    return (
        agrees(share, 2 * _gravity * energy / (_c**4 * sun.radius))
        and exact("4.2e-6") < share < exact("4.3e-6")
        and exact("2.46e82") < most < exact("2.48e82")
    )


@theorem
def a_system_inside_its_own_horizon_is_refused():
    """Energy packed below its black hole radius is already a black hole: not for the bound."""
    energy = _stars.solar_mass * _c**2
    edge = 2 * _gravity * _stars.solar_mass / _c**2
    law = entropy_is_bounded_by_energy_and_size
    return law.applies(0 * _boltzmann, energy, 2 * edge) and not law.applies(
        0 * _boltzmann, energy, edge / 2
    )


# Black holes in anti-de Sitter space. With a negative cosmological constant -3 / L^2 space is
# a box: light reaches its edge and comes back in a finite time, and a hole in it can sit in
# balance with its own radiation. Plain numbers here, in units where G = c = hbar = k = 1.
_einstein = use("einstein_equations")

_HAWKING_PAGE = (
    "Hawking and Page, Commun. Math. Phys. 87, 577 (1983), doi:10.1007/BF01208266; in the form "
    "of Witten, Adv. Theor. Math. Phys. 2, 505 (1998), arXiv:hep-th/9803131, eqs. 2.9 and "
    "2.18 to 2.20 with n = 3"
)


def anti_de_sitter_hole(mass_, size):
    """The metric of a still hole of `mass_` in anti-de Sitter space of radius `size`: Kottler's,
    with the cosmological constant -3 / L^2, so that g_tt = -(1 - 2 M / r + r^2 / L^2)."""
    return _einstein.kerr(mass_, 0, -3 / size**2)


def anti_de_sitter_mass(horizon, size):
    """The mass of the hole whose horizon is at `horizon`: M = r_+ (1 + r_+^2 / L^2) / 2, where
    1 - 2 M / r + r^2 / L^2 is zero."""
    return horizon * (1 + horizon**2 / size**2) / 2


def anti_de_sitter_temperature(horizon, size):
    """T = (1 + 3 r_+^2 / L^2) / (4 pi r_+): the pull at the horizon, half the slope of
    1 - 2 M / r + r^2 / L^2 there, over 2 pi."""
    pull = (1 / horizon + 3 * horizon / size**2) / 2
    return hawking_temperature(pull, pi)


def anti_de_sitter_free_energy(horizon, size):
    """F = M - T S with S = pi r_+^2, a quarter of the area: r_+ (1 - r_+^2 / L^2) / 4. Thermal
    anti-de Sitter space with no hole is the zero it is measured from."""
    entropy_ = pi * horizon**2
    return anti_de_sitter_mass(horizon, size) - anti_de_sitter_temperature(horizon, size) * entropy_


def _a_hole_in_a_box(temperature, horizon, size):
    """The horizon and the size of the space are above zero. With no horizon there is no hole,
    only the empty box."""
    return horizon > 0 and size > 0


@law(when=_a_hole_in_a_box, source=_HAWKING_PAGE)
def anti_de_sitter_holes_have_a_coldest_size(temperature, horizon, size):
    """A hole in anti-de Sitter space is at T = (1 + 3 r_+^2 / L^2) / (4 pi r_+).

    Small holes are hot as in flat space, and large ones hot again, as the box pushes back; in
    between, at r_+ = L / sqrt 3, is the coldest, sqrt 3 / (2 pi L). Below that temperature no
    hole can be in balance with its radiation. Approximate: four dimensions, no charge and no
    turn, and the classical metric."""
    return agrees(temperature, anti_de_sitter_temperature(horizon, size))


def _a_stable_hole(free_energy, horizon, size):
    """The hole is of the large kind: r_+ at least L / sqrt 3, where a hole warms as it grows and
    can sit in a bath. A smaller one cools as it grows; it cannot stay in balance with the box,
    and it is no phase to compare."""
    return size > 0 and horizon > 0 and 3 * horizon**2 >= size**2


@law(when=_a_stable_hole, source=_HAWKING_PAGE)
def hawking_page_transition(free_energy, horizon, size):
    """The free energy of a large hole against the empty box is r_+ (1 - r_+^2 / L^2) / 4.

    Below zero, for r_+ above L, the box at that temperature holds a hole rather than hot
    radiation: the empty box gives way to a hole at T = 1 / (pi L) (Hawking and Page). The same
    conditions as the temperature."""
    return agrees(free_energy, horizon * (1 - horizon**2 / size**2) / 4)


@theorem
def a_hole_in_anti_de_sitter_space_solves_einsteins_equation():
    """Kottler's metric with the constant -3 / L^2 is empty space with that constant: R_ab =
    -3 / L^2 g_ab, here at one event outside a hole of mass 1 in a box of radius 2."""
    size = 2
    found = _einstein.Curvature(anti_de_sitter_hole(1, size), (0, 7, exact("3/5"), 1))
    return _einstein.dark_energy_curves_space(found, -3 / exact(size) ** 2)


@theorem
def the_mass_temperature_and_area_obey_the_first_law():
    """dM = T dS: as the horizon grows, the mass grows by T times the growth of a quarter of the
    area, at small, middle, and large holes. And the slope of the metric's factor at the horizon
    is twice the pull: 1 - 2 M / r + r^2 / L^2 vanishes there."""
    size = exact(1)
    checks = []
    for horizon in (exact("1/5"), exact(1), exact(3)):
        mass_ = anti_de_sitter_mass(horizon, size)
        slope = 1 / 2 + 3 * horizon**2 / (2 * size**2)  # dM / dr_+
        area_slope = 2 * pi * horizon  # dS / dr_+
        checks.append(agrees(slope, anti_de_sitter_temperature(horizon, size) * area_slope))
        checks.append(1 - 2 * mass_ / horizon + horizon**2 / size**2 == 0)
    return all(checks)


@theorem
def the_coldest_hole_is_l_over_root_three():
    """The temperature is lowest, sqrt 3 / (2 pi L), at r_+ = L / sqrt 3: a tenth smaller or larger
    is warmer. A box with no hole is refused by the temperature law."""
    size = exact(1)
    coldest = sqrt(exact("1/3")) * size
    lowest = anti_de_sitter_temperature(coldest, size)
    law = anti_de_sitter_holes_have_a_coldest_size
    return (
        agrees(lowest, sqrt(3) / (2 * pi * size))
        and anti_de_sitter_temperature(coldest * exact("9/10"), size) > lowest
        and anti_de_sitter_temperature(coldest * exact("11/10"), size) > lowest
        and law(lowest, coldest, size)
        and not law.applies(lowest, 0, size)
    )


@theorem
def the_box_holds_a_hole_above_one_over_pi_l():
    """At r_+ = L the free energy is zero and T = 1 / (pi L), above the coldest hole's: the
    transition. Larger holes have F below zero and win; smaller ones above it, and the hot box
    stays empty. A hole below L / sqrt 3 is refused, as it cannot stay in balance."""
    size = exact(1)
    law = hawking_page_transition
    edge = anti_de_sitter_free_energy(size, size)
    big = anti_de_sitter_free_energy(2 * size, size)
    middle = anti_de_sitter_free_energy(exact("4/5") * size, size)
    return (
        agrees(edge, 0)
        and agrees(anti_de_sitter_temperature(size, size), 1 / (pi * size))
        and big < 0 < middle
        and law(big, 2 * size, size)
        and law(middle, exact("4/5") * size, size)
        and not law.applies(edge, size / 2, size)
    )


# The three-dimensional hole, where the counting can be done exactly.
_BTZ = (
    "Banados, Teitelboim and Zanelli, The black hole in three dimensional space time,"
    " Phys. Rev. Lett. 69, 1849 (1992), equations (2) and (6), doi:10.1103/PhysRevLett.69.1849"
)
_BROWN_HENNEAUX = (
    "Brown and Henneaux, Central charges in the canonical realization of asymptotic symmetries,"
    " Commun. Math. Phys. 104, 207 (1986), doi:10.1007/BF01211590"
)
_CARDY = (
    "Cardy, Operator content of two-dimensional conformally invariant theories, Nucl. Phys. B"
    " 270, 186 (1986), doi:10.1016/0550-3213(86)90552-3, in the form of Strominger, Black hole"
    " entropy from near-horizon microstates, JHEP 1998(02):009, sections 2, 3 and 5,"
    " doi:10.1088/1126-6708/1998/02/009"
)
_GIBBONS_HAWKING = (
    "Gibbons and Hawking, Action integrals and partition functions in quantum gravity,"
    " Phys. Rev. D 15, 2752 (1977), doi:10.1103/PhysRevD.15.2752"
)


def _check_hole(mass_, spin, length, newton):
    """Refuse a hole outside the subextremal family, or a length or constant not above zero."""
    if not length > 0:
        raise ChemError(f"the curvature radius must be above zero: it is {length}")
    if not newton > 0:
        raise ChemError(f"Newton's constant must be above zero: it is {newton}")
    if not mass_ > 0:
        raise ChemError(f"the mass must be above zero: it is {mass_}")
    if abs(spin) > mass_ * length:
        raise ChemError(
            f"a hole turns no faster than |J| = M l, so {abs(spin)} is beyond {mass_ * length}"
        )


def btz_lapse_squared(mass_, spin, radius, length, newton):
    """The squared lapse of the three-dimensional hole, as a function of the radius.

    Banados, Teitelboim and Zanelli write it as N^2 = -M + r^2/l^2 + J^2/(4 r^2) with a mass and
    a turn that are dimensionless because their action carries the prefactor 1/(2 pi), which is
    1/(16 pi G) at 8 G = 1. This program keeps Newton's constant, as Strominger does, so their M
    becomes 8 G M and their J becomes 8 G J:

        N^2 = -8 G M + r^2/l^2 + 16 G^2 J^2 / r^2

    since their J^2/4 becomes (8 G J)^2/4. The lapse vanishes at the two horizons.
    """
    _check_hole(mass_, spin, length, newton)
    if not radius > 0:
        raise ChemError(f"the radius must be above zero: it is {radius}")
    return -8 * newton * mass_ + radius**2 / length**2 + 16 * newton**2 * spin**2 / radius**2


def btz_horizon_squares(mass_, spin, length, newton):
    """The squares of the two horizon radii, the roots of the lapse as a quadratic in r^2.

    Their sum is 8 G M l^2 and their product is (4 G J l)^2, so the pair is fixed without any
    root at all; the individual squares need the discriminant sqrt(1 - (J/(M l))^2).
    """
    _check_hole(mass_, spin, length, newton)
    spread = sqrt(1 - (spin / (mass_ * length)) ** 2)
    scale = 4 * newton * mass_ * length**2
    return scale * (1 + spread), scale * (1 - spread)


def btz_entropy(outer_radius, newton):
    """The Bekenstein-Hawking entropy of the three-dimensional hole, 2 pi r_+ / (4 G).

    In the authors' own units, where 8 G = 1, this is their equation (6), S = 4 pi r_+: "the
    entropy is equal to twice the perimeter length of the horizon".
    """
    if not outer_radius > 0:
        raise ChemError(f"the horizon radius must be above zero: it is {outer_radius}")
    if not newton > 0:
        raise ChemError(f"Newton's constant must be above zero: it is {newton}")
    return 2 * pi * outer_radius / (4 * newton)


def brown_henneaux_charge(length, newton):
    """The central charge of the asymptotic symmetry algebra of three-dimensional anti-de Sitter
    space, c = 3 l / (2 G).

    Brown and Henneaux found that the algebra of asymptotic symmetries is two copies of the
    Virasoro algebra with this central charge. The relation itself is all this program states;
    the derivation needs the canonical realization of the symmetries, which the library has no
    notion of.
    """
    if not length > 0:
        raise ChemError(f"the curvature radius must be above zero: it is {length}")
    if not newton > 0:
        raise ChemError(f"Newton's constant must be above zero: it is {newton}")
    return 3 * length / (2 * newton)


def virasoro_levels(mass_, spin, length):
    """The two Virasoro zero modes of a hole of this mass and turn, ((l M + J)/2, (l M - J)/2).

    Strominger fixes them by M = (L_0 + L_0bar) / l and J = L_0 - L_0bar, with the additive
    constants chosen so that both vanish for the M = J = 0 hole.
    """
    if not length > 0:
        raise ChemError(f"the curvature radius must be above zero: it is {length}")
    return (length * mass_ + spin) / 2, (length * mass_ - spin) / 2


def cardy_entropy(charge, right_level, left_level):
    """The asymptotic count of states of a two-dimensional conformal theory,
    2 pi sqrt(c L_0 / 6) + 2 pi sqrt(c L_0bar / 6).

    Cardy obtained it from modular invariance, which the library has no notion of either; what is
    stated here is the formula. It is asymptotic, so it holds when the levels are far above the
    central charge.
    """
    if not charge > 0:
        raise ChemError(f"the central charge must be above zero: it is {charge}")
    if right_level < 0 or left_level < 0:
        raise ChemError(f"a Virasoro level is not below zero: they are {right_level}, {left_level}")
    return 2 * pi * sqrt(charge * right_level / 6) + 2 * pi * sqrt(charge * left_level / 6)


def euclidean_period(pull, circle):
    """The period of imaginary time that makes the Euclidean section smooth, 2 pi / kappa.

    Near a horizon the Euclidean metric is rho^2 kappa^2 dtau^2 + drho^2, a plane in polar
    coordinates whose angle is kappa tau. A plane closes without a cone only if that angle runs
    through 2 pi, so tau has period 2 pi / kappa, which is one over the temperature kappa / 2 pi.
    """
    if not pull > 0:
        raise ChemError(f"the pull must be above zero: it is {pull}")
    return 2 * circle / pull


def conical_deficit(period, pull, circle):
    """How far the Euclidean section falls short of closing smoothly, 2 pi - beta kappa.

    Zero is a smooth section; a positive deficit leaves a cone at the horizon, and a negative one
    leaves an excess angle. Either way the curvature has a delta function there, so the section is
    not a solution of the field equations.
    """
    return 2 * circle - period * pull


def _a_turning_hole(lapse, mass_, spin, radius, length, newton):
    """The hole is subextremal with a positive mass, and the radius, curvature radius and
    Newton's constant are all above zero."""
    return (
        not isinstance(spin, bool)
        and mass_ > 0
        and length > 0
        and newton > 0
        and radius > 0
        and abs(spin) <= mass_ * length
    )


@law(when=_a_turning_hole, source=_BTZ)
def a_three_dimensional_hole_has_the_lapse_banados_teitelboim_and_zanelli_found(
    lapse, mass_, spin, radius, length, newton
):
    """The squared lapse of a hole in three dimensions with a negative cosmological constant is
    -8 G M + r^2/l^2 + 16 G^2 J^2/r^2, with l the curvature radius, -Lambda = 1/l^2.

    It holds for the subextremal family, |J| <= M l with M above zero; beyond that bound the
    lapse never vanishes and there is no horizon, so the solution is not a hole. The charged
    solution of the same paper is refused, because its authors withdrew it in a note added.
    """
    return agrees(lapse, btz_lapse_squared(mass_, spin, radius, length, newton))


def _a_hole_and_a_count(entropy, mass_, spin, length, newton):
    """The hole is subextremal with a positive mass, and the curvature radius and Newton's
    constant are above zero."""
    return (
        not isinstance(spin, bool)
        and mass_ > 0
        and length > 0
        and newton > 0
        and abs(spin) <= mass_ * length
    )


@law(when=_a_hole_and_a_count, source=_CARDY)
def cardy_counts_the_entropy_the_horizon_carries(entropy, mass_, spin, length, newton):
    """The Cardy formula, fed the Brown-Henneaux central charge and the Virasoro levels of a
    three-dimensional hole, returns exactly the Bekenstein-Hawking entropy of its horizon.

    This is the celebrated check: a count of states in a two-dimensional conformal theory on the
    boundary against an area in the bulk, with no free parameter left over. It is an identity, not
    an approximation, so it holds throughout the subextremal family; what is approximate is
    Cardy's formula itself, which is asymptotic and needs levels far above the central charge, so
    the agreement is meaningful only for a hole far heavier than the Planck scale. An extremal
    hole, |J| = M l, is still inside the range: one of its two levels vanishes and the formula
    keeps the other.
    """
    charge = brown_henneaux_charge(length, newton)
    right, left = virasoro_levels(mass_, spin, length)
    return agrees(entropy, cardy_entropy(charge, right, left))


def _a_pull_and_a_period(period, pull, circle):
    """The pull is above zero and the circle constant is above three."""
    return pull > 0 and circle > 3


@law(when=_a_pull_and_a_period, source=_GIBBONS_HAWKING)
def a_smooth_euclidean_section_fixes_the_period_of_imaginary_time(period, pull, circle):
    """Imaginary time runs in a circle of period 2 pi / kappa, because any other period leaves a
    cone at the horizon of the Euclidean section.

    This is the other route to the temperature of a horizon: not the mixing of frequencies that
    the rest of this program follows, but a demand that the Euclidean geometry be smooth. The two
    agree, since 1 / beta is kappa / 2 pi. It holds for a horizon with a non-zero pull; an
    extremal horizon, whose pull vanishes, is refused, and indeed its Euclidean section has an
    infinite throat rather than a cone and no period is fixed.
    """
    return agrees(period, euclidean_period(pull, circle))


# Holes whose horizons, levels and entropies are all rational multiples of pi. Taking
# M = a^2 + b^2 and J = a^2 - b^2 at l = G = 1 makes the discriminant 2 a b / (a^2 + b^2), so
# r_+ = 2 (a + b) and r_- = 2 |a - b| exactly, the levels are a^2 and b^2, and both entropies are
# pi (a + b). Nothing here needs a root that is not a perfect square.
_EXACT_HOLES = ((2, 1), (3, 1), (3, 2), (5, 3), (4, 3), (1, 1))


@theorem
def the_cardy_count_and_the_horizon_area_give_one_entropy():
    """For holes whose numbers come out rational, the Cardy formula fed the Brown-Henneaux charge
    returns the horizon entropy with nothing approximate anywhere in the chain. With a curvature
    radius and Newton's constant of one, a hole of mass a^2 + b^2 and turn a^2 - b^2 has its outer
    horizon at exactly 2 (a + b), its Virasoro levels at exactly a^2 and b^2, and each of Cardy's
    two square roots at exactly a/2 and b/2, so both entropies come to pi (a + b).

    The two entropies are compared with `agrees` and not with `==` for one reason only: each is a
    different sum of multiples of pi, and pi carries a bound of its own, about one part in 1e48, so
    the two expressions cannot be told apart by equality. Every rational step is checked exactly,
    which is where the content of the identity sits.

    An over-spinning solution, |J| > M l, is refused: its lapse never vanishes, so it has no
    horizon whose area could be counted.
    """
    one = exact(1)
    charge = brown_henneaux_charge(one, one)
    for a, b in _EXACT_HOLES:
        mass_, spin = a**2 + b**2, a**2 - b**2
        outer, inner = btz_horizon_squares(mass_, spin, one, one)
        right, left = virasoro_levels(mass_, spin, one)
        counted = cardy_entropy(charge, right, left)
        if not (
            charge == exact("3/2")
            and outer == 4 * (a + b) ** 2
            and inner == 4 * (a - b) ** 2
            and (right, left) == (a**2, b**2)
            and sqrt(charge * right / 6) == exact(a) / 2
            and sqrt(charge * left / 6) == exact(b) / 2
            and agrees(counted, pi * (a + b))
            and agrees(btz_entropy(2 * (a + b), one), pi * (a + b))
            and agrees(counted, btz_entropy(2 * (a + b), one))
        ):
            return False
    return cardy_counts_the_entropy_the_horizon_carries(
        pi * 3, exact(5), exact(3), one, one
    ) and not cardy_counts_the_entropy_the_horizon_carries.applies(
        pi * 3, exact(5), exact(6), one, one
    )


@theorem
def the_lapse_vanishes_at_both_horizons_and_nowhere_between_them():
    """The horizon radii are the roots of the lapse, so the lapse is zero at each of them; it is
    negative in between, which is what makes that region a hole, and positive outside.

    A hole turning faster than M l is refused, and a radius of zero with it.
    """
    one = exact(1)
    for a, b in _EXACT_HOLES:
        mass_, spin = a**2 + b**2, a**2 - b**2
        outer, inner = 2 * (a + b), 2 * abs(a - b)
        lapse = btz_lapse_squared(mass_, spin, outer, one, one)
        if not agrees(lapse, 0 * lapse):
            return False
        if inner > 0 and not agrees(btz_lapse_squared(mass_, spin, inner, one, one), 0 * lapse):
            return False
        if inner > 0 and not btz_lapse_squared(mass_, spin, (outer + inner) / 2, one, one) < 0:
            return False
        if not btz_lapse_squared(mass_, spin, 2 * outer, one, one) > 0:
            return False
    law = a_three_dimensional_hole_has_the_lapse_banados_teitelboim_and_zanelli_found
    return (
        law(0 * pi, exact(5), exact(3), exact(6), one, one)
        and not law(one, exact(5), exact(3), exact(6), one, one)
        and not law.applies(0 * pi, exact(5), exact(6), exact(6), one, one)
        and not law.applies(0 * pi, exact(0), exact(0), exact(6), one, one)
    )


@theorem
def the_two_horizons_sum_and_multiply_to_the_mass_and_the_turn():
    """Reading the lapse as a quadratic in r^2, the sum of its roots is 8 G M l^2 and their
    product is (4 G J l)^2. So the pair of horizons is fixed by the mass and the turn with no
    square root taken anywhere, which is the sense in which this hole is solvable exactly.
    """
    length, newton = exact(3), exact("1/4")
    for a, b in _EXACT_HOLES:
        mass_, spin = a**2 + b**2, a**2 - b**2
        outer, inner = btz_horizon_squares(mass_, spin, length, newton)
        if not agrees(outer + inner, 8 * newton * mass_ * length**2):
            return False
        if not agrees(outer * inner, (4 * newton * spin * length) ** 2):
            return False
    return True


@theorem
def a_still_hole_shares_its_levels_and_an_extremal_one_keeps_only_one():
    """The two Virasoro levels are equal when the hole does not turn and the inner one vanishes
    when it turns as fast as it can, at which point the two horizons meet. The Cardy count then
    comes from a single chiral sector.
    """
    one = exact(1)
    still_right, still_left = virasoro_levels(exact(4), exact(0), one)
    extremal_right, extremal_left = virasoro_levels(exact(4), exact(4), one)
    outer, inner = btz_horizon_squares(exact(4), exact(4), one, one)
    return (
        still_right == still_left == 2
        and extremal_left == 0
        and extremal_right == 4
        and agrees(outer, inner)
        and sqrt(brown_henneaux_charge(one, one) * extremal_right / 6) == 1
        and agrees(
            cardy_entropy(brown_henneaux_charge(one, one), extremal_right, extremal_left), 2 * pi
        )
    )


@theorem
def the_euclidean_period_is_one_over_the_temperature_the_mixing_gives():
    """The two routes to the temperature of a horizon meet. Demanding that the Euclidean section
    close without a cone fixes the period of imaginary time at 2 pi / kappa, and the mixing of
    frequencies earlier in this program gives the temperature kappa / 2 pi: each is the reciprocal
    of the other, for every pull. The deficit angle is zero at that period and nowhere else.

    An extremal horizon, with no pull at all, is refused.
    """
    law = a_smooth_euclidean_section_fixes_the_period_of_imaginary_time
    for pull in (exact(1), exact("1/2"), exact(7), exact("3/10")):
        period = euclidean_period(pull, pi)
        if not agrees(period * hawking_temperature(pull, pi), exact(1)):
            return False
        if not agrees(conical_deficit(period, pull, pi), 0 * pi):
            return False
        if not conical_deficit(period / 2, pull, pi) > 0:
            return False
        if not conical_deficit(2 * period, pull, pi) < 0:
            return False
        if not law(period, pull, pi):
            return False
    return not law(euclidean_period(exact(1), pi) * 2, exact(1), pi) and not law.applies(
        euclidean_period(exact(1), pi), exact(0), pi
    )
