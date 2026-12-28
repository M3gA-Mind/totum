"""Linear diffusion-driven instability for two reacting species on unbounded space.

A Fourier mode with squared wave number q shifts the reaction Jacobian from J to
J - q D, where D is the diagonal diffusion matrix. At a strictly stable homogeneous
equilibrium, the trace stays negative for all q >= 0. A mode then grows strictly
exactly when the determinant is negative. See Krause et al., Modern perspectives
on near-equilibrium analysis of Turing systems (2021), section 2,
https://pmc.ncbi.nlm.nih.gov/articles/PMC8580451/.

Two nonlinear results follow. A medium with two stable states, the cubic reaction of Nagumo,
carries a front between them at a speed known in closed form, and the sign of 1 - 2a says which
state takes over. And a stripe pattern that grew from a Turing-like instability survives only
inside the Eckhaus band, 1/sqrt(3) of the band of wavenumbers it can exist at.

A front that grows, with a speed that depends on its slope, roughens in a way that does not
depend on what it is made of (Kardar, Parisi and Zhang): a growing line has roughness 1/2,
growth 1/3 and dynamic exponent 3/2, and in every dimension roughness and dynamic add to 2.
"""

from fractions import Fraction as _Fraction


def turing_mode(jacobian, diffusivities):
    """The squared wave number minimizing the determinant, if it gives strict growth.

    Supply a 2-by-2 Jacobian and a pair of positive diagonal diffusivities in
    consistent units, as exact rational numbers. The homogeneous equilibrium
    must be strictly stable. Return None if no positive squared wave number
    grows, including a neutral minimum at determinant zero.
    """
    if (
        not isinstance(jacobian, (tuple, list))
        or len(jacobian) != 2
        or any(not isinstance(row, (tuple, list)) or len(row) != 2 for row in jacobian)
    ):
        raise ChemError("turing_mode needs a 2-by-2 reaction Jacobian")
    if not isinstance(diffusivities, (tuple, list)) or len(diffusivities) != 2:
        raise ChemError("turing_mode needs two diagonal diffusivities")
    (a, b), (c, d) = jacobian
    du, dv = diffusivities
    if any(
        isinstance(x, bool) or not isinstance(x, (int, _Fraction)) for x in (a, b, c, d, du, dv)
    ):
        raise ChemError("turing_mode needs exact rational entries")
    if du <= 0 or dv <= 0:
        raise ChemError("turing_mode needs positive diffusivities")
    determinant = a * d - b * c
    if a + d >= 0 or determinant <= 0:
        raise ChemError(
            "turing_mode needs a stable Jacobian: negative trace and positive determinant"
        )
    product = du * dv
    slope = dv * a + du * d
    if slope > 0 and slope**2 > 4 * product * determinant:
        return exact(slope) / (2 * product)
    return None


@theorem
def mode_trace_and_determinant():
    """Diffusion lowers the trace and gives a quadratic determinant in q."""
    a, b, c, d = (unknown(name) for name in ("a", "b", "c", "d"))
    du, dv = unknown("du", above=0), unknown("dv", above=0)
    q = unknown("q")
    with given(a + d < 0, q >= 0):
        u = a - q * du
        v = d - q * dv
        return show(u + v < 0) and show(
            u * v - b * c == du * dv * q**2 - (dv * a + du * d) * q + (a * d - b * c)
        )


@theorem
def a_growing_mode_requires_both_signs():
    """A negative determinant at q > 0 requires a positive slope and discriminant."""
    product = unknown("product", above=0)
    determinant = unknown("determinant", above=0)
    slope, q = unknown("slope"), unknown("q", above=0)
    at_q = product * q**2 - slope * q + determinant
    square = (2 * product * q - slope) ** 2
    with given(at_q < 0):
        slope_positive = show(slope > 0, using=[slope * q > 0])
        discriminant_positive = show(
            slope**2 > 4 * product * determinant,
            using=[square >= 0, -4 * product * at_q > 0],
        )
    return slope_positive and discriminant_positive


@theorem
def both_signs_give_a_growing_mode():
    """If both signs hold, the positive minimizer has negative determinant."""
    product = unknown("product", above=0)
    determinant = unknown("determinant", above=0)
    slope = unknown("slope", above=0)
    with given(slope**2 > 4 * product * determinant):
        q = slope / (2 * product)
        return show(q > 0) and show(product * q**2 - slope * q + determinant < 0)


@theorem
def a_plane_wave_has_curvature_minus_its_squared_wave_number():
    """In one spatial coordinate, the wave's second derivative is -k² times the wave."""
    place = unknown("place", "m")
    k = unknown("k", "m^-1")
    wave = cos(k * place)
    return show(partial(partial(wave, place), place) == -(k**2) * wave)


_NAGUMO = (
    "Lord and Thummler, Freezing stochastic travelling waves, arXiv:1006.0428, eqs. 4 and 5 and"
    " the results after them; Nagumo, Arimoto and Yoshizawa, Proc. IRE 50, 2061 (1962),"
    " doi:10.1109/JRPROC.1962.288235"
)


def front_width(diffusivity, rate):
    """The width w = sqrt(2 D / k) of the front of u_t = D u_xx + k u (1 - u) (u - a)."""
    return sqrt(2 * diffusivity / rate)


def front_speed(threshold, diffusivity, rate):
    """The speed c = (1 - 2a) sqrt(D k / 2) at which the excited state u = 1 takes over the
    rest state u = 0; it is (1 - 2a) / sqrt(2) with D = k = 1. Below zero, the rest state wins."""
    return (1 - 2 * threshold) * sqrt(diffusivity * rate / 2)


def _two_stable_states(speed, threshold, diffusivity, rate):
    """The threshold a is between zero and one, and the diffusivity and the rate are above zero.

    Then u = 0 and u = 1 are both stable and a is the unstable state between them. At a = 0 or
    below the rest state is unstable, the front is pulled by its leading edge, and its speed
    depends on how the start falls off: no single speed holds."""
    return 0 < threshold < 1 and diffusivity > 0 and rate > 0


@law(when=_two_stable_states, source=_NAGUMO)
def bistable_front(speed, threshold, diffusivity, rate):
    """A medium with two stable states carries a front u = 1 / (1 + exp((x - c t) / w)) at
    c = (1 - 2a) sqrt(D k / 2): the state nearer the threshold gives way."""
    return agrees(speed, front_speed(threshold, diffusivity, rate))


@theorem
def a_tanh_front_solves_the_cubic_reaction():
    """With k = 2 D / w^2, u = 1 / (1 + exp(z / w)) solves D u'' + c u' + k u (1 - u) (u - a) = 0
    at c = (1 - 2a) D / w, for every a, D and w: the travelling form of u_t = D u_xx +
    k u (1 - u) (u - a), with z = x - c t."""
    place, threshold = unknown("z"), unknown("a")
    width, diffusivity = unknown("w", above=0), unknown("D", above=0)
    u = 1 / (1 + exp(place / width))
    rate = 2 * diffusivity / width**2
    speed = (1 - 2 * threshold) * diffusivity / width
    slope = partial(u, place)
    return show(
        diffusivity * partial(slope, place) + speed * slope + rate * u * (1 - u) * (u - threshold)
        == 0
    )


@theorem
def the_state_further_from_the_threshold_takes_over():
    """In scaled units, a = 1/4 gives c = 1 / (2 sqrt(2)): the excited state spreads. a = 3/4 sends
    the front back at the same speed, and a = 1/2 holds it still. The width is sqrt(2). A
    threshold at zero or below is refused: there the front is pulled and has no one speed."""
    law = bistable_front
    quarter = front_speed(exact("1/4"), 1, 1)
    return (
        agrees(quarter, sqrt(exact(2)) / 4)
        and agrees(front_speed(exact("3/4"), 1, 1), -quarter)
        and front_speed(exact("1/2"), 1, 1) == 0
        and agrees(front_width(1, 1) ** 2, exact(2))
        and agrees(front_speed(exact("1/4"), 4, 1), 2 * quarter)
        and law(quarter, exact("1/4"), 1, 1)
        and not law(-quarter, exact("1/4"), 1, 1)
        and not law.applies(quarter, exact("-1/4"), 1, 1)
    )


_ECKHAUS = (
    "Tribelsky, The Eckhaus instability: from initial to final stages, Chaos, Solitons and"
    " Fractals 208, 118144 (2026), arXiv:2510.19603, eqs. 1-3 and 8; Eckhaus, Studies in"
    " Non-linear Stability Theory (Springer, 1965); Cross and Hohenberg, Rev. Mod. Phys. 65, 851"
    " (1993), doi:10.1103/RevModPhys.65.851, section IV"
)


def stripe_growth(wavenumber, shift):
    """The growth rate of a disturbance shifted by q from a stripe of wavenumber k, for the
    scaled amplitude equation psi_t = psi + psi_xx - abs(psi)^2 psi: k^2 - 1 - q^2 +
    sqrt((1 - k^2)^2 + 4 k^2 q^2)."""
    rest = 1 - wavenumber**2
    return wavenumber**2 - 1 - shift**2 + sqrt(rest**2 + 4 * wavenumber**2 * shift**2)


def _a_stripe_exists(rate, wavenumber, shift):
    """The squared wavenumber of the stripe is below one, in units where the band of growing
    wavenumbers ends at one.

    The stripe sqrt(1 - k^2) exp(i k x) exists only there; at k^2 = 1 its amplitude is zero and
    outside it the uniform state is stable, so there is no stripe to disturb."""
    return wavenumber**2 < 1


@law(when=_a_stripe_exists, source=_ECKHAUS)
def eckhaus_growth(rate, wavenumber, shift):
    """A stripe of wavenumber k, disturbed at wavenumber k + q, grows at k^2 - 1 - q^2 +
    sqrt((1 - k^2)^2 + 4 k^2 q^2): positive for some q exactly when 3 k^2 > 1.

    Approximate: the amplitude equation holds near the onset of the pattern, in one direction."""
    return agrees(rate, stripe_growth(wavenumber, shift))


@theorem
def the_growth_rate_is_the_larger_root_of_the_linearised_stripe():
    """Disturb psi = (R + u) exp(i k x), R^2 = 1 - k^2, with u = alpha exp(i q x) + conj(beta)
    exp(-i q x). To first order alpha and beta obey a 2-by-2 system with trace -2 (q^2 + R^2) and
    determinant (q^2 + R^2)^2 - 4 k^2 q^2 - R^4; the rate is its root -(q^2 + R^2) + s with
    s^2 = R^4 + 4 k^2 q^2. The determinant is q^2 (q^2 + 2 - 6 k^2), so as for Turing's
    mode, with the trace negative a disturbance grows exactly when the determinant is below zero:
    for some q exactly when 3 k^2 > 1."""
    k, q, s = unknown("k"), unknown("q"), unknown("s", above=0)
    rest = 1 - k**2
    trace = -2 * (q**2 + rest)
    determinant = (q**2 + rest) ** 2 - 4 * k**2 * q**2 - rest**2
    with given(
        s**2 == rest**2 + 4 * k**2 * q**2,
        example=[k == exact("3/5"), q == exact("2/5"), s == exact("4/5")],
    ):
        rate = -(q**2 + rest) + s
        root = show(rate**2 - trace * rate + determinant == 0)
    return (
        root
        and show(determinant == q**2 * (q**2 + 2 - 6 * k**2))
        and show(rate == k**2 - 1 - q**2 + s)
    )


@theorem
def only_stripes_inside_one_over_root_three_of_the_band_survive():
    """At k = 1/2, inside the Eckhaus band (3 k^2 = 3/4), every disturbance decays; at k = 7/10
    (3 k^2 = 1.47) a long disturbance, q = 3/10, grows. The edge 1/sqrt(3) = 0.577 of the band
    of existence: 58% of the stripes that can exist are stable, and the rest break up. A
    wavenumber outside the band of existence, k = 1, is refused."""
    law = eckhaus_growth
    half, wide = exact("1/2"), exact("7/10")
    shifts = [exact(n) / 20 for n in range(1, 21)]
    grow = stripe_growth(wide, exact("3/10"))
    return (
        all(stripe_growth(half, q) < 0 for q in shifts)
        and grow > 0
        and stripe_growth(wide, exact(2)) < 0
        and law(grow, wide, exact("3/10"))
        and not law(-grow, wide, exact("3/10"))
        and not law.applies(0, 1, exact("3/10"))
        and exact("0.577") < 1 / sqrt(exact(3)) < exact("0.578")
    )


# A growing front, such as a burning edge of paper or a film laid down atom by
# atom, roughens: its width grows as t^beta and saturates at L^alpha, over a
# time L^z (Kardar, Parisi and Zhang).
_KPZ = (
    "Kardar, Parisi and Zhang, Phys. Rev. Lett. 56, 889 (1986), doi:10.1103/PhysRevLett.56.889; "
    "the exponents as eqs. (5), (11) and (18) of Takeuchi, Physica A 504, 77 (2018), "
    "doi:10.1016/j.physa.2018.03.009, arXiv:1708.06060"
)

# Roughness alpha, growth beta and dynamic z of a growing line, and those of the
# same line with no slope term (Edwards and Wilkinson).
KPZ_LINE = (_Fraction(1, 2), _Fraction(1, 3), _Fraction(3, 2))
EW_LINE = (_Fraction(1, 2), _Fraction(1, 4), _Fraction(2))


def _three_exponents(roughness, growth, dynamic):
    """Each exponent is above zero."""
    return roughness > 0 and growth > 0 and dynamic > 0


@law(when=_three_exponents, source=_KPZ)
def kpz_line_exponents(roughness, growth, dynamic):
    """A growing line whose speed depends on its slope roughens with alpha = 1/2, beta = 1/3 and
    z = 3/2: exact in one dimension.
    """
    return (
        agrees(roughness, KPZ_LINE[0])
        and agrees(growth, KPZ_LINE[1])
        and agrees(dynamic, KPZ_LINE[2])
    )


def _two_exponents(roughness, dynamic):
    """Both exponents are above zero."""
    return roughness > 0 and dynamic > 0


@law(when=_two_exponents, source=_KPZ)
def kpz_galilean_relation(roughness, dynamic):
    """In every dimension a front of the KPZ class has alpha + z = 2, because tilting it is the same
    as moving along it (Galilean invariance).
    """
    return agrees(roughness + dynamic, 2)


@theorem
def the_line_exponents_obey_both_scaling_relations():
    """z = alpha / beta, and alpha + z = 2. A line with no slope term (Edwards and Wilkinson) has
    the same roughness 1/2 but grows as t^(1/4), and is not of the class.
    """
    alpha, beta, z = KPZ_LINE
    return (
        z == alpha / beta
        and alpha + z == 2
        and kpz_line_exponents(*KPZ_LINE)
        and kpz_galilean_relation(alpha, z)
        and EW_LINE[2] == EW_LINE[0] / EW_LINE[1]
        and not kpz_line_exponents(*EW_LINE)
        and not kpz_galilean_relation(EW_LINE[0], EW_LINE[2])
    )


@theorem
def eight_times_the_time_doubles_the_width_of_a_kpz_line():
    """Its width grows as t^(1/3), so 8 times the time doubles it; a line with no slope term
    grows by only 8^(1/4) = 1.68.
    """
    kpz, ew = exp(KPZ_LINE[1] * log(8)), exp(EW_LINE[1] * log(8))
    return agrees(kpz, 2) and exact("1.68") < ew < exact("1.69")


@theorem
def a_growing_sheet_has_its_dynamic_exponent_from_its_roughness():
    """For a sheet the roughness is only measured, 0.3869(4); alpha + z = 2 then gives z = 1.6131
    and beta = alpha / z = 0.2398, as Takeuchi quotes.
    """
    alpha = exact("0.3869")
    z = 2 - alpha
    return (
        kpz_galilean_relation(alpha, z)
        and exact("0.2398") < alpha / z < exact("0.2399")
        and not kpz_galilean_relation(alpha, 2)
        and not kpz_galilean_relation.applies(0, 2)
        and not kpz_line_exponents.applies(KPZ_LINE[0], 0, KPZ_LINE[2])
    )
