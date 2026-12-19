"""Order in three dimensions: the Ising model on a cube, and why unlike things share exponents.

`lined_up_spins` solved the chain and the square sheet. A cube of spins has no known solution, so
this program says what can be shown about its critical point, and keeps apart what is proved,
what is counted here, and what is quoted.

Three kinds of claim, which the theorems below keep apart:

- Proved in the literature, with the arithmetic done here. Fisher (1967) showed that
  tanh(K_c) >= 1/mu, where K = J/kT and mu is the growth rate of self-avoiding walks on the
  lattice. A walk that never steps back has 5 choices after the first step on a cubic lattice, so
  mu <= 5 and K_c >= atanh(1/5) = 0.2027. That is a hotter limit than mean field's 1/6. Griffiths'
  second inequality says that more bonds never lower a correlation, so a cube, which holds a sheet,
  orders no later than the sheet does: K_c <= 0.4407 (Onsager). Together: kT_c / J lies between
  2.269 and 4.933. Mean field says 6.
- Counted here, exactly. The high-temperature series of the susceptibility, chi(v) = sum of
  a_n v^n with v = tanh K, is found by the finite-lattice method: go through every state of small
  open boxes of spins, and combine the boxes so that what is left depends on the whole lattice
  only. Through v^7 it reproduces the published series (Butera and Comi, 2000) term for term, and
  the program does not read those numbers to find its own.
- Estimated, and quoted. The ratio a_n / a_(n-2) of the series gives the growth rate 1/v_c, hence
  K_c. A series of 8 terms gives K_c to within 1.2% (and to 0.2% if the exponent gamma is taken
  from the conformal bootstrap), the published 22 terms to 0.03% (0.013%). The ratios alternate,
  and their spread is not an error bar: the biased estimate stays below the Monte Carlo
  value by many times its own spread, because corrections to scaling decay slowly. The Monte
  Carlo K_c, the bootstrap exponents, and the exponents of fluids are quoted, not derived here.

Universality. Near the critical point, the three exponents nu, beta, gamma of the cube follow from
two numbers, the dimensions of the spin and of the energy field in the conformal field theory of the
3d Ising class, which the conformal bootstrap fixes (Kos, Poland, Simmons-Duffin and Vichi, 2016).
Monte Carlo on the cube agrees (Ferrenberg, Xu and Landau, 2018), and so do measurements on
xenon, carbon dioxide, and sulfur hexafluoride near the liquid-gas critical point, which have no
lattice and no spins (Hocken and Moldover, 1976): beta is 0.33 there, not mean field's 1/2 and not
the 1/8 of a flat sheet. Their critical temperatures, 290 to 319 K, and densities differ by a factor
of 2 to 6, and the exponent does not. Dimension and symmetry set the exponents, and not the
material. This program checks the Rushbrooke and Widom equalities from homogeneous free-energy
scaling. A three-dimensional renormalization flow is outside its scope.

Open questions include critical amplitudes, an exact proof of the exponents, an
independent measurement of alpha from the specific heat, Ising models on other lattices (only the
quoted gamma of the body-centred cubic lattice is compared), liquids that are not at their
critical point, and fluids whose measured exponent depends on how the data were fitted (the
paper below says so for xenon).
"""

from dataclasses import dataclass

use("sources")

_counting = use("counting")
_ising = use("lined_up_spins")
_J = quantity("10 meV")  # any coupling: K_c at the sheet's critical point does not depend on it

# Where the quoted numbers come from. Each was read in this session.
# Ferrenberg, Xu and Landau, Phys. Rev. E 97, 043301 (2018), arXiv:1806.03558, abstract and
# eq. 46, 47
# Deng and Blote, 2003, as listed in table X of arXiv:1806.03558
# Kos, Poland, Simmons-Duffin and Vichi, JHEP 08 (2016) 036, arXiv:1603.04436, abstract
# Hocken and Moldover, Phys. Rev. Lett. 37, 29 (1976), table I (Wilcox-Estler equation of
# state fitted to optical data at |T - Tc| / T of 1.5e-4 to 1.3e-3 reduced distance R)

# Monte Carlo on the simple cubic lattice, in v and K = J/kT.
_K_C = measured("0.221654626(5)", "ferrenberg-xu-landau-2018")
_K_C_DENG = measured("0.22165455(3)", "deng-blote-2003")
_BETA_MC = measured("0.32630(22)", "ferrenberg-xu-landau-2018")
_GAMMA_MC = measured("1.23708(33)", "ferrenberg-xu-landau-2018")
_NU_MC = measured("0.629912(86)", "ferrenberg-xu-landau-2018")

# The conformal bootstrap for the 3d Ising class: dimensions of the spin and of the energy.
_DELTA_SIGMA = measured("0.5181489(10)", "kos-2016")
_DELTA_EPSILON = measured("1.412625(10)", "kos-2016")

# The susceptibility series through v^21, as published for the simple cubic lattice.
_PUBLISHED = [
    1,
    6,
    30,
    150,
    726,
    3510,
    16710,
    79494,
    375174,
    1769686,
    8306862,
    38975286,
    182265822,
    852063558,
    3973784886,
    18527532310,
    86228667894,
    401225368086,
    1864308847838,
    8660961643254,
    40190947325670,
    186475398518726,
]

# How far the series is counted here: 0.3 seconds at order 7, 3 at order 8, and 100 at order 9.
_MOST_ORDER = 7


# ---------------------------------------------------------------------------------------------
# What is proved: two walls for the critical coupling
# ---------------------------------------------------------------------------------------------


def walk_coupling(growth):
    """The coupling K for which tanh K = 1 / growth: (1/2) ln((growth + 1) / (growth - 1)).

    Fisher's bound is K_c >= this, with `growth` any number that the growth rate of self-avoiding
    walks does not exceed. It must be above 1.
    """
    if not growth > 1:
        raise ChemError(f"the growth rate of walks must be above 1: it is {growth}")
    return log((growth + 1) / (growth - 1)) / 2


def no_backtrack_growth(dimension):
    """2d - 1: a walk on a hypercubic lattice that never steps back has this many choices.

    A self-avoiding walk never steps back, so it does not grow faster. The dimension is a whole
    number, 2 or more.
    """
    if dimension != int(dimension) or dimension < 2:
        raise ChemError(f"the dimension must be a whole number, 2 or more: it is {dimension}")
    return 2 * dimension - 1


def self_avoiding_walks(steps):
    """How many walks of this many steps from one site of a cubic lattice never visit a site twice.

    Found by following every one, so `steps` is from 1 to 7.
    """
    _counting.no_truth_values(steps=steps)
    if steps != int(steps) or not 1 <= steps <= 7:
        raise ChemError(f"the number of steps must be a whole number from 1 to 7: it is {steps}")
    moves = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]

    def go(at, left, seen):
        if left == 0:
            return 1
        total = 0
        for dx, dy, dz in moves:
            to = (at[0] + dx, at[1] + dy, at[2] + dz)
            if to not in seen:
                seen.add(to)
                total += go(to, left - 1, seen)
                seen.remove(to)
        return total

    return go((0, 0, 0), steps, {(0, 0, 0)})


def fisher_coupling():
    """The smallest K_c that Fisher's bound allows a cubic lattice: atanh(1/5) = 0.2027.

    Proved: K_c is at least this (Fisher, Phys. Rev. 162, 480 (1967), as stated in Peled and
    Spinka, arXiv:1708.00058, section 2.4), as the growth of walks is at most 5.
    """
    return walk_coupling(no_backtrack_growth(3))


def sheet_coupling():
    """K_c of the square sheet, (1/2) ln(1 + sqrt 2) = 0.4407 (Onsager), from `lined_up_spins`.

    A cube holds a sheet, and more bonds never lower a correlation (Griffiths' second inequality,
    stated in Peled and Spinka, arXiv:1708.00058, section 2.3). So the cube is ordered wherever
    the sheet is, and its K_c is no larger.
    """
    return _ising.strength(_J, _ising.critical_temperature(_J))


def mean_field_coupling(neighbours):
    """K at which mean field orders: 1 / z. For a cube, 1/6, which is below Fisher's wall."""
    if not neighbours >= 1:
        raise ChemError(f"the number of neighbours must be 1 or more: it is {neighbours}")
    return 1 / exact(neighbours)


def temperature_in_couplings(coupling_strength):
    """kT / J at a K = J/kT: its inverse."""
    if not coupling_strength > 0:
        raise ChemError(f"K = J/kT must be above 0: it is {coupling_strength}")
    return 1 / coupling_strength


# ---------------------------------------------------------------------------------------------
# What is counted: the high-temperature series, by the finite-lattice method
# ---------------------------------------------------------------------------------------------


def _binomials(n):
    """Row n of Pascal's triangle, as a list."""
    row = [1]
    for k in range(n):
        row.append(row[-1] * (n - k) // (k + 1))
    return row


def _times(p, q, top):
    """The product of two series (lists of whole numbers), kept up to v^top."""
    out = [0] * (top + 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                if i + j > top:
                    break
                out[i + j] += x * y
    return out


def _box_counts(sides):
    """For an open box of l by m by n spins: the bonds, and per number k of unlike bonds, the
    number of states and the sum of (total spin) squared over them.

    A state is added one spin at a time, slab by slab. All that a new spin needs of the old ones is
    the last row of them (the window), so only 2^window states are kept apart.
    """
    a, b, c = sorted(sides)
    width = a * b
    bonds = (a - 1) * b * c + a * (b - 1) * c + a * b * (c - 1)
    mask = (1 << width) - 1

    # A window maps to {k: [states, sum of M, sum of M^2]}, M being the total spin.
    now = {0: {0: [1, 0, 0]}}
    for site in range(a * b * c):
        slab, rest = divmod(site, width)
        row, col = divmod(rest, a)
        later = {}
        for window, table in now.items():
            for bit in (0, 1):
                spin = 2 * bit - 1
                # The neighbour behind, above, and to the left, if there is one.
                unlike = 0
                if col > 0:
                    unlike += (window & 1) != bit
                if row > 0:
                    unlike += ((window >> (a - 1)) & 1) != bit
                if slab > 0:
                    unlike += ((window >> (width - 1)) & 1) != bit
                new = later.setdefault(((window << 1) | bit) & mask, {})
                for k, (states, total, square) in table.items():
                    got = new.setdefault(k + unlike, [0, 0, 0])
                    got[0] += states
                    got[1] += total + spin * states
                    got[2] += square + 2 * spin * total + states
        now = later

    by_unlike = {}
    for table in now.values():
        for k, (states, _total, square) in table.items():
            got = by_unlike.setdefault(k, [0, 0])
            got[0] += states
            got[1] += square
    return bonds, by_unlike


def _in_v(bonds, by_unlike, which, top):
    """The sum over states of x_k (1 + v)^(bonds - k) (1 - v)^k, as a series in v to v^top.

    Each bond multiplies a state by 1 + v s s', which is 1 + v if the pair agrees and 1 - v if not.
    `which` is 0 for the states and 1 for the squares of the total spin.
    """
    out = [0] * (top + 1)
    for k, weights in by_unlike.items():
        like = _binomials(bonds - k)[: top + 1]
        unlike = [(-1) ** j * x for j, x in enumerate(_binomials(k)[: top + 1])]
        for j, x in enumerate(_times(like, unlike, top)):
            out[j] += weights[which] * x
    return out


def _mean_square(sides, top):
    """<M^2>, the mean of (total spin)^2 of the box, as a series in v to v^top (each a fraction)."""
    bonds, by_unlike = _box_counts(sides)
    upper = _in_v(bonds, by_unlike, 1, top)
    lower = _in_v(bonds, by_unlike, 0, top)
    out = []
    for i in range(top + 1):
        out.append((upper[i] - sum(out[j] * lower[i - j] for j in range(i))) / lower[0])
    return out


def susceptibility_series(order):
    """The coefficients a_0 ... a_order of chi = sum over x of <s_0 s_x>, in v = tanh(J/kT).

    chi per spin is (1/N) <M^2> of an endless lattice. For an open box, <M^2> is a series in v whose
    terms of order n only depend on the box if it is big enough to hold what they count. Taking the
    second difference of <M^2> in each of the three sides, the part that remains for a box of
    l by m by n spins can only start at order (l - 1) + (m - 1) + (n - 1). Adding up all boxes of
    that kind, to order `order`, leaves chi. The order is from 1 to 7 (at 8 it takes 3 seconds, and
    at 9, 100).
    """
    _counting.no_truth_values(order=order)
    if order != int(order) or not 1 <= order <= _MOST_ORDER:
        raise ChemError(f"the order must be a whole number from 1 to {_MOST_ORDER}: it is {order}")
    seen = {}

    def mean_square(a_, m, n):
        if min(a_, m, n) <= 0:
            return [0] * (order + 1)
        key = tuple(sorted((a_, m, n)))
        if key not in seen:
            seen[key] = _mean_square(key, order)
        return seen[key]

    second = ((0, 1), (1, -2), (2, 1))
    total = [0] * (order + 1)
    for a_ in range(1, order + 2):
        for m in range(1, a_ + 1):
            for n in range(1, m + 1):
                if a_ + m + n - 3 > order:
                    continue
                # Each different order of the three sides is a box of its own.
                copies = len(
                    {(a_, m, n), (a_, n, m), (m, a_, n), (m, n, a_), (n, a_, m), (n, m, a_)}
                )
                for (e1, w1), (e2, w2), (e3, w3) in (
                    (p, q, r) for p in second for q in second for r in second
                ):
                    part = mean_square(a_ - e1, m - e2, n - e3)
                    for i in range(order + 1):
                        total[i] += copies * w1 * w2 * w3 * part[i]
    return [int(x) for x in total]


# The series, counted here to the order the program allows.
SERIES = susceptibility_series(_MOST_ORDER)


# ---------------------------------------------------------------------------------------------
# What is estimated: the ratio method
# ---------------------------------------------------------------------------------------------


def _two_step_ratio(series, n):
    """The square root of a_n / a_(n-2), which grows as mu (1 + (gamma - 1) / (n - 1)).

    The coefficients grow as mu^n n^(gamma - 1), and so a_n / a_(n-2) is mu^2 (n / (n - 2))^(gamma
    - 1). Taking steps of two cancels most of the up and down of consecutive ratios (the
    antiferromagnetic singularity at v = -v_c, which is as near as v_c itself).
    """
    if n != int(n) or not 3 <= n < len(series):
        raise ChemError(f"n must be a whole number from 3 to {len(series) - 1}: it is {n}")
    if not (series[n] > 0 and series[n - 2] > 0):
        raise ChemError("the coefficients must be above 0")
    return sqrt(exact(series[n]) / series[n - 2])


def growth_estimate(series, n):
    """mu from the last two two-step ratios, by extrapolating them straight in 1 / (n - 1).

    mu = (n - 1) rho_n - (n - 2) rho_(n-1). It needs no exponent. It still goes up and down from
    one n to the next, by about the size of its own error.
    """
    return (n - 1) * _two_step_ratio(series, n) - (n - 2) * _two_step_ratio(series, n - 1)


def growth_estimate_with_exponent(series, n, gamma):
    """mu from one two-step ratio, if gamma is known: rho_n / (1 + (gamma - 1) / (n - 1)).

    Smoother, and only as good as gamma, and the neglected 1 / n^2 and confluent terms.
    """
    return _two_step_ratio(series, n) / (1 + (gamma - 1) / (n - 1))


def coupling_from_growth(growth):
    """K = J/kT at which tanh K = 1 / growth: the series' estimate of K_c."""
    return walk_coupling(growth)


# ---------------------------------------------------------------------------------------------
# What is quoted: exponents from the conformal bootstrap, and of fluids
# ---------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Exponents:
    """The exponents of one universality class, as they come from two numbers."""

    nu: object  # the correlation length, as |t|^-nu
    eta: object  # how correlations fall at Tc, as r^-(d - 2 + eta)
    beta: object  # the order, as (-t)^beta
    gamma: object  # the susceptibility, as |t|^-gamma
    delta: object  # the order in a field at Tc, as h^(1/delta)
    alpha: object  # the specific heat, as |t|^-alpha


_degree, _gap, _denominator, _thermal_power, _field_power = (
    unknown(name) for name in ("degree", "gap", "denominator", "thermal_power", "field_power")
)
_SCALING_SOURCE = (
    "Kardar, Statistical Physics of Fields, III.A, equations III.4 and III.13-17, "
    "https://ocw.mit.edu/courses/8-334-statistical-mechanics-ii-statistical-physics-of-fields-spring-2014/"
    "31f360cf7db5b66068eacc5240c17aeb_MIT8_334S14_Lec6.pdf"
)


def _scaling_range(degree, gap, denominator, thermal_power, field_power):
    """The free-energy degree, gap exponent, and power denominator are positive."""
    return degree > 0, gap > 0, denominator > 0


@law(
    when=_scaling_range,
    over=(_degree, _gap, _denominator, _thermal_power, _field_power),
    source=_SCALING_SOURCE,
)
def free_energy_scaling(degree, gap, denominator, thermal_power, field_power):
    """Widom's homogeneity hypothesis in power form near a continuous transition.

    Rescale reduced temperature by s and field by s^gap. The singular free energy scales
    by s^degree. A leading power with a nonzero amplitude therefore has thermal degree
    thermal_power / denominator plus gap times field_power / denominator. Field derivatives
    each lower its degree by gap. On the critical isotherm, integrating the order
    h^(1/delta) gives a singular energy proportional to h^(1 + 1/delta).

    The core declaration states this matching of powers. It models the leading singular part
    where homogeneous scaling applies, with pure powers and finite nonzero leading amplitudes.
    It excludes logarithmic corrections and makes no assumption about spatial correlations.
    """
    return degree * denominator == thermal_power + gap * field_power


_alpha, _beta, _gamma, _delta = (unknown(name) for name in ("alpha", "beta", "gamma", "delta"))


def _rushbrooke_range(alpha, beta, gamma, gap):
    """The free-energy degree 2 - alpha and the gap exponent are positive."""
    return 2 - alpha > 0, gap > 0


_order_scaling = (free_energy_scaling, (2 - _alpha, _gap, 1, _beta, 1))
_response_scaling = (free_energy_scaling, (2 - _alpha, _gap, 1, -_gamma, 2))


@law(
    when=_rushbrooke_range,
    over=(_alpha, _beta, _gamma, _gap),
    from_=[_order_scaling, _response_scaling],
    example=[_alpha == 0, _beta == 1 / 2, _gamma == 1, _gap == 3 / 2],
    agreement=True,
)
def rushbrooke_equality(alpha, beta, gamma, gap):
    """A shared thermal scaling degree for order and response gives alpha + 2 beta + gamma = 2."""
    return alpha + 2 * beta + gamma, 2


def _widom_range(alpha, beta, gamma, gap, delta):
    """The free-energy degree 2 - alpha, the gap exponent, and delta are positive."""
    return 2 - alpha > 0, gap > 0, delta > 0


@law(
    when=_widom_range,
    over=(_alpha, _beta, _gamma, _gap, _delta),
    from_=[
        _order_scaling,
        _response_scaling,
        (free_energy_scaling, (2 - _alpha, _gap, _delta, 0, _delta + 1)),
    ],
    example=[_alpha == 0, _beta == 1 / 2, _gamma == 1, _gap == 3 / 2, _delta == 3],
    agreement=True,
)
def widom_equality(alpha, beta, gamma, gap, delta):
    """Matching the critical isotherm to thermal scaling gives gamma = beta (delta - 1)."""
    return gamma, beta * (delta - 1)


@theorem
def scaling_equalities_cover_shared_weights_and_refuse_degenerate_ones():
    """The mean-field powers obey both identities with gap 3/2."""
    return (
        free_energy_scaling(2, 3 / 2, 1, 1 / 2, 1)
        and not free_energy_scaling.applies(2, 3 / 2, 0, 1 / 2, 1)
        and rushbrooke_equality(0, 1 / 2, 1, 3 / 2)
        and not rushbrooke_equality(0, 1 / 2, 2, 3 / 2)
        and not rushbrooke_equality.applies(0, 1 / 2, 1, 0)
        and widom_equality(0, 1 / 2, 1, 3 / 2, 3)
        and not widom_equality(0, 1 / 2, 1, 3 / 2, 4)
        and not widom_equality.applies(0, 1 / 2, 1, 3 / 2, 0)
    )


def exponents_from_dimensions(delta_sigma, delta_epsilon):
    """The exponents of a class in three dimensions, from the dimensions of its spin and energy.

    nu = 1 / (3 - Delta_epsilon), eta = 2 Delta_sigma - 1, beta = nu Delta_sigma,
    gamma = nu (2 - eta), delta = (3 - Delta_sigma) / Delta_sigma, alpha = 2 - 3 nu. These are
    scaling laws, taken as given (they follow from the renormalization group, and hyperscaling,
    for alpha, needs a dimension below 4). Delta_epsilon must be below 3, and Delta_sigma
    from 1/2 up to 1.
    """
    if not delta_epsilon < 3:
        raise ChemError(f"the energy dimension must be below 3: it is {delta_epsilon}")
    if not exact("1/2") <= delta_sigma < 1:
        raise ChemError(f"the spin dimension must be from 1/2 up to 1: it is {delta_sigma}")
    nu = 1 / (3 - delta_epsilon)
    eta = 2 * delta_sigma - 1
    return Exponents(
        nu=nu,
        eta=eta,
        beta=nu * delta_sigma,
        gamma=nu * (2 - eta),
        delta=(3 - delta_sigma) / delta_sigma,
        alpha=2 - 3 * nu,
    )


ISING_3D = exponents_from_dimensions(_DELTA_SIGMA, _DELTA_EPSILON)

# What mean field gives for the same model (see `lined_up_spins`), and the flat sheet (Onsager,
# Yang), as exact fractions.
MEAN_FIELD = Exponents(
    nu=exact("1/2"),
    eta=exact(0),
    beta=exact("1/2"),
    gamma=exact(1),
    delta=exact(3),
    alpha=exact(0),
)
SHEET = Exponents(
    nu=exact(1),
    eta=exact("1/4"),
    beta=exact("1/8"),
    gamma=exact("7/4"),
    delta=exact(15),
    alpha=exact(0),
)

# The exponent beta of the coexistence curve, in fluids at their critical point. The paper gives
# no error, only a fit parameter: it shows that fixing beta at 0.340 for xenon leaves visible
# systematic deviations (chi^2 1.33 against 0.84). So the bound here, 0.009, is chosen so that
# 0.340 lies outside it, and it is an assumption, not a measurement of the error.
_XENON = measured("0.329(3)", "hocken-moldover-1976")
_SF6 = measured("0.321(3)", "hocken-moldover-1976")
_CO2 = measured("0.321(3)", "hocken-moldover-1976")

# Their critical temperatures, to 0.01 K, taken from the same table in degrees Celsius.
_T_XENON = measured("289.71(1) K", "hocken-moldover-1976")
_T_SF6 = measured("318.70(1) K", "hocken-moldover-1976")
_T_CO2 = measured("304.14(1) K", "hocken-moldover-1976")

# The susceptibility exponent of the body-centred cubic lattice, which has 8 neighbours, not 6, and
# a
# critical coupling that is 29% smaller. Butera and Comi, same paper, from its series.
_K_C_BCC = measured("0.1573725(6)", "butera-comi-0006009")
_GAMMA_BCC = measured("1.2375(6)", "butera-comi-0006009")
_GAMMA_SC = measured("1.2378(10)", "butera-comi-0006009")


# ---------------------------------------------------------------------------------------------
# Theorems
# ---------------------------------------------------------------------------------------------


@theorem
def the_critical_point_of_a_cube_lies_between_two_proved_walls():
    """K_c is between atanh(1/5) = 0.2027 and the sheet's 0.4407, so kT_c / J is 2.27 to 4.93.

    Mean field's 6 is above the upper wall, so it is a proved bound too but a weaker one: it is
    1/6 for K_c at least, below Fisher's. The Monte Carlo value, 4.51, lies in the gap.
    """
    least, most = fisher_coupling(), sheet_coupling()
    hot, cold = temperature_in_couplings(least), temperature_in_couplings(most)
    return (
        abs(least - exact("0.2027")) < exact("0.0001")
        and abs(most - exact("0.4407")) < exact("0.0001")
        and abs(cold - quantity("2.269185")) < quantity("1e-6")
        and exact("4.9") < hot < exact("4.94")
        and mean_field_coupling(6) < least
        and least < _K_C < most
        and hot > temperature_in_couplings(_K_C) > cold
    )


@theorem
def walks_that_do_not_cross_themselves_grow_no_faster_than_those_that_never_step_back():
    """Counted: 6, 30, 150, 726, 3534, 16926, 81390 walks, each below 6 * 5^(n - 1)."""
    counts = [self_avoiding_walks(n) for n in range(1, 8)]
    return counts[:6] == [6, 30, 150, 726, 3534, 16926] and all(
        c <= 6 * 5 ** (n - 1) for n, c in enumerate(counts, start=1)
    )


@theorem
def the_wall_needs_its_dimension_and_its_growth():
    """Fisher's bound is stated for a lattice with at most 2d - 1 choices and a growth above 1."""
    return (
        no_backtrack_growth(2) == 3
        and no_backtrack_growth(3) == 5
        and abs(walk_coupling(3) - sheet_coupling()) < exact("0.2")
        and walk_coupling(3) > fisher_coupling()
        and walk_coupling(exact("4.6")) > fisher_coupling()
    )


@theorem
def counting_small_boxes_gives_the_published_series():
    """Through v^7 the 8 coefficients counted here equal the 8 published by Butera and Comi.

    The first four, 1, 6, 30, 150, 726, are walks that cannot meet themselves. The fifth, 3510, is
    24 below the 3534 walks, because two of them close into a square and are not walks that go on.
    """
    return (
        _PUBLISHED[: _MOST_ORDER + 1] == SERIES
        and SERIES[1:5] == [self_avoiding_walks(n) for n in range(1, 5)]
        and self_avoiding_walks(5) - SERIES[5] == 24
    )


@theorem
def the_series_estimates_the_critical_coupling_but_not_to_its_error():
    """8 counted terms: 0.4% and 1.2% off, on either side; with gamma known, 0.16% off, and smooth.

    The estimate without gamma jumps by 1% from one n to the next, so it is no better than a rough
    guide. Every estimate is above the wall of 0.2027 and below 0.4407.
    """
    n = _MOST_ORDER
    plain, previous = growth_estimate(SERIES, n), growth_estimate(SERIES, n - 1)
    k_plain = coupling_from_growth(plain)
    k_previous = coupling_from_growth(previous)
    k_biased = coupling_from_growth(growth_estimate_with_exponent(SERIES, n, ISING_3D.gamma))
    return (
        fisher_coupling() < k_plain < sheet_coupling()
        and abs(k_plain / _K_C - 1) < exact("0.01")
        and abs(k_previous / _K_C - 1) < exact("0.015")
        # They lie on different sides of the true value.
        and (k_plain - _K_C) * (k_previous - _K_C) < 0
        and abs(k_biased / _K_C - 1) < exact("0.002")
        and abs(k_biased / _K_C - 1) < abs(k_plain / _K_C - 1)
    )


@theorem
def twenty_two_published_terms_find_the_coupling_to_a_few_hundredths_of_a_percent():
    """From 22 terms: 0.07% without gamma, 0.015% with gamma from the bootstrap. Not within error.

    The unbiased estimates of the last two orders lie on either side of the Monte Carlo value, so
    the spread tells how far it is. The biased ones agree with each other to 0.003%, but sit 0.013%
    below the Monte Carlo value, which has an error of 0.000002%. Corrections to scaling
    decay as n^-1.5 here, and the series is too short to remove them.
    """
    n = len(_PUBLISHED) - 1
    plain = [coupling_from_growth(growth_estimate(_PUBLISHED, m)) for m in (n - 1, n)]
    biased = [
        coupling_from_growth(growth_estimate_with_exponent(_PUBLISHED, m, ISING_3D.gamma))
        for m in (n - 1, n)
    ]
    biased_gap = abs(biased[1] - _K_C)
    return (
        plain[0] < _K_C < plain[1]
        and all(abs(k / _K_C - 1) < exact("0.001") for k in plain)
        and all(abs(k / _K_C - 1) < exact("0.0002") for k in biased)
        # The biased estimates are close to each other and not to the value they aim at: a spread
        # is not an error bar.
        and abs(biased[1] - biased[0]) < biased_gap / 3
        and biased_gap > 3 * _K_C.error
    )


@theorem
def two_monte_carlo_values_agree_and_mean_field_is_a_quarter_off():
    """Monte Carlo has 0.221654626(5) (2018) and 0.22165455(3) (2003). Mean field is 25% off."""
    return (
        agrees(_K_C, _K_C_DENG)
        and abs(mean_field_coupling(6) / _K_C - 1) > exact("0.2")
        and abs(mean_field_coupling(6) / _K_C - 1) < exact("0.3")
    )


@theorem
def the_exponents_of_the_cube_follow_from_two_dimensions_and_agree_with_monte_carlo():
    """Bootstrap: nu = 0.62997, beta = 0.32642, gamma = 1.23707. Monte Carlo agrees with all three.

    The six exponents are built from two numbers, so that the scaling laws between them (Rushbrooke
    and Widom) hold by the arithmetic, and they check this program and not nature. The check on
    nature is that a different method, Monte Carlo on a lattice, gives compatible numbers.
    The bootstrap centers for nu, beta and gamma differ from the Monte Carlo centers
    by about +0.000059, +0.000119 and -0.000005, respectively.
    """
    e = ISING_3D
    gap = e.nu * (3 - _DELTA_SIGMA)
    return (
        agrees(e.nu, _NU_MC)
        and agrees(e.beta, _BETA_MC)
        and agrees(e.gamma, _GAMMA_MC)
        and abs(e.nu - exact("0.62997")) < exact("0.0001")
        and abs(e.beta - exact("0.32642")) < exact("0.0001")
        and abs(e.gamma - exact("1.23707")) < exact("0.0001")
        # Rushbrooke: alpha + 2 beta + gamma = 2. Widom: gamma = beta (delta - 1).
        and rushbrooke_equality(e.alpha, e.beta, e.gamma, gap)
        and widom_equality(e.alpha, e.beta, e.gamma, gap, e.delta)
    )


@theorem
def scaling_agrees_with_monte_carlo_order_and_response():
    """Compare using Monte Carlo beta and gamma from Ferrenberg, Xu and Landau.

    Use alpha and delta from the separate Kos et al. bootstrap calculation.
    This is a cross-method check: the Monte Carlo beta and gamma are obtained
    from finite-size scaling, so they are not independent of scaling in general.
    The Rushbrooke residual is about -0.000233 and the Widom residual about
    +0.000455. Both are within the propagated reported uncertainties.
    """
    e = ISING_3D
    gap = e.nu * (3 - _DELTA_SIGMA)
    rushbrooke_residual = (e.alpha + 2 * _BETA_MC + _GAMMA_MC - 2).value
    widom_residual = (_GAMMA_MC - _BETA_MC * (e.delta - 1)).value
    return (
        rushbrooke_equality(e.alpha, _BETA_MC, _GAMMA_MC, gap)
        and widom_equality(e.alpha, _BETA_MC, _GAMMA_MC, gap, e.delta)
        and -exact("0.000234") < rushbrooke_residual < -exact("0.000232")
        and exact("0.000454") < widom_residual < exact("0.000456")
    )


@theorem
def mean_field_and_the_flat_sheet_have_other_exponents_than_the_cube():
    """Neither matches the cube's beta or gamma: dimension changes them, and mean field is wrong."""
    e = ISING_3D
    return (
        not agrees(e.beta, MEAN_FIELD.beta)
        and not agrees(e.gamma, MEAN_FIELD.gamma)
        and not agrees(e.beta, SHEET.beta)
        and not agrees(e.gamma, SHEET.gamma)
        and not agrees(e.nu, MEAN_FIELD.nu)
        # The sheet's alpha is a logarithm, and mean field's is a jump: neither is a power at 0.11.
        and e.alpha > exact("0.1")
    )


@theorem
def three_unlike_fluids_share_the_exponent_of_a_cube_of_spins():
    """Xenon, sulfur hexafluoride, and carbon dioxide have beta of 0.33, 0.32, and 0.32.

    Their critical temperatures are 290, 319, and 304 K. The cube of spins has no atoms and no
    liquid, and its beta is 0.326. A flat sheet's 1/8 and mean field's 1/2 are far from all
    of them. The bound on each beta is assumed (see above), and these are fitted values of a model
    equation of state, not a model-free measurement. Measured as an average over a range of
    1.5e-4 to 1.3e-3 in R, a fit for xenon with a different beta of 0.340 also gives a poorer one.
    """
    fluids = [_XENON, _SF6, _CO2]
    return (
        all(agrees(b, ISING_3D.beta) for b in fluids)
        and all(agrees(b, _BETA_MC) for b in fluids)
        and not any(agrees(b, MEAN_FIELD.beta) for b in fluids)
        and not any(agrees(b, SHEET.beta) for b in fluids)
        # The substances really differ.
        and quantity("25 K") < _T_SF6 - _T_XENON
        and quantity("10 K") < _T_CO2 - _T_XENON
        # The exponent of one cannot be told from another's, at this bound.
        and agrees(_XENON, _CO2)
        and agrees(_XENON, _SF6)
    )


@theorem
def two_lattices_with_different_critical_couplings_share_gamma():
    """The simple cubic (6 neighbours) and the body-centred cubic (8) differ in K_c by 29%.

    Their series give the same gamma, 1.2378 and 1.2375 (Butera and Comi), and the bootstrap's.
    Both come from the same series method, so this is one method on two lattices.
    """
    return (
        exact("0.06") < _K_C - _K_C_BCC
        and exact("0.28") < 1 - _K_C_BCC / _K_C
        and agrees(_GAMMA_SC, _GAMMA_BCC)
        and agrees(_GAMMA_SC, ISING_3D.gamma)
        and agrees(_GAMMA_BCC, ISING_3D.gamma)
    )
