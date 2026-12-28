"""Spins that point up or down and like to line up: the Ising model, in a chain and on a sheet.

Each spin is +1 or -1, and a pair of neighbours has energy -J if they agree and +J if they do not.
A chain of spins never orders at any temperature above zero. A square sheet does, below a sharp
critical temperature that Onsager found, and Yang gave the size of the order. Mean field, which
lets each spin feel only the average of the rest, finds order where there is none and misses how
fast it grows. Everything here is written with `u`, the chance ratio e^(-2J/kT) of an unlike pair
to a like one, which is a whole fraction at each temperature that the programs try.

Spins that turn freely in the plane (the xy model) order in no sheet either, but they have a
transition all the same: vortices, bound in pairs when cold, come apart where the stiffness left
in the sheet falls to 2/pi of kT (Berezinskii, Kosterlitz and Thouless).

Spins that can turn and not only flip, as in the Heisenberg model, order in no chain and no
sheet at any heat (Mermin and Wagner): the Ising sheet orders only because its spins can flip
and nothing more.
"""

from totum.numbers.units import middle

use("sources")

# Boltzmann's constant k, which turns a temperature into an energy.
_constants = use("constants")
_counting = use("counting")
_k = _constants.boltzmann
_statistical = use("statistical_mechanics")
_simulation = use("simulation")

# Where the measured numbers below come from.
# Universal Window for Two Dimensional Critical Exponents, arXiv:0802.0480, table A1
# supermagnete.de, Curie temperature table


def _cold_is_above_zero(temperature):
    """Refuse a temperature that is not above zero."""
    if not temperature > 0 * temperature:
        raise ChemError(f"the temperature must be above zero: it is {temperature}")


def _chance_ratio(u, top=None, words="1"):
    """Refuse a ratio u that is not above zero and, for a sheet, below 1 (`top`)."""
    if not 0 < u < (1 if top is None else top):
        raise ChemError(f"u = e^(-2J/kT) must be above 0 and below {words}: it is {u}")


def strength(coupling, temperature):
    """The coupling in units of kT, which is the one number that sets how aligned spins are."""
    _cold_is_above_zero(temperature)
    return coupling / (_k * temperature)


def bond_ratio(coupling, temperature):
    """The chance of an unlike pair divided by that of a like pair: e^(-2J/kT)."""
    _cold_is_above_zero(temperature)
    return _statistical.boltzmann_ratio(2 * coupling, temperature)


def critical_temperature(coupling):
    """The temperature at which a square sheet orders (Onsager): 2J / (k ln(1+sqrt 2)).
    The coupling must be above zero: below it the sheet does not order this way.
    """
    if not coupling > 0 * coupling:
        raise ChemError(f"the coupling must be above zero: it is {coupling}")
    return 2 * coupling / (_k * log(1 + sqrt(2)))


def _sinh_2k(u):
    """sinh(2K), with K = J/kT, written with u = e^(-2K)."""
    return (1 / u - u) / 2


def _tanh_k(u):
    """tanh(K), with K = J/kT, written with u = e^(-2K)."""
    return (1 - u) / (1 + u)


def _spacing(distance):
    """Refuse a distance that is not a whole number of spacings, 0 or more."""
    if distance != int(distance) or distance < 0:
        raise ChemError(
            f"the distance must be a whole number of spacings, 0 or more: it is {distance}"
        )


def correlation(u, distance):
    """How much two spins in an endless chain, this far apart, point the same way: tanh(K)^r.

    It needs u above 0 (a ferromagnet has u below 1) and a whole distance of 0 or more.
    """
    _counting.no_truth_values(distance=distance)
    if not u > 0:
        raise ChemError(f"u = e^(-2J/kT) must be above 0: it is {u}")
    _spacing(distance)
    return _tanh_k(u) ** distance


def correlation_length(u):
    """The distance over which a chain's spins stop knowing each other, in spacings."""
    _chance_ratio(u)
    return -1 / log(_tanh_k(u))


def energy(u):
    """The energy per spin of an endless square sheet, in units of J (Onsager).

    It is -coth(2K) [1 + (2/pi)(2 tanh^2(2K) - 1) K(k)], with the complete elliptic integral K(k)
    found by the arithmetic-geometric mean. It is a limit at the critical point, so that is refused,
    and so is a u that is not above 0 and below 1.
    """
    _chance_ratio(u)
    s = _sinh_2k(u)
    if s == 1:
        raise ChemError("the energy is a limit at the critical point: try a slightly different u")

    # cosh(2K)^2 is 1 + sinh(2K)^2. (2/pi) K(k) is one over the
    # arithmetic-geometric mean of 1 and k' = |sinh^2 - 1| / cosh^2, and eight
    # rounds of it make the two agree to many digits.
    c2 = 1 + s**2
    a, b = exact(1), abs(s**2 - 1) / c2
    for _ in range(8):
        a, b = middle((a + b) / 2), middle(sqrt(a * b))

    # coth(2K) is cosh / sinh, and tanh(2K)^2 is sinh^2 / cosh^2.
    return -sqrt(c2) / s * (1 + (2 * s**2 / c2 - 1) / a)


def _order(s):
    """Yang's order, (1 - s^-4)^(1/8), for s = sinh(2K)."""
    return sqrt(sqrt(sqrt(1 - s**-4)))


def magnetization(u):
    """The order of an endless sheet below Tc (Yang): (1 - sinh(2K)^-4)^(1/8).

    It needs u above 0 and below sqrt 2 - 1 = 0.4142, the critical value.
    """
    _chance_ratio(u, sqrt(2) - 1, "the critical value sqrt(2) - 1 = 0.4142")
    return _order(_sinh_2k(u))


def mean_field_temperature(order, coupling, neighbours):
    """The temperature at which a spin with this many neighbours has this average spin.

    Each spin feels `neighbours` of them, all at the average, and obeys m = tanh(z J m / kT).
    The order must be above 0 and below 1, and the neighbours at least 1.
    """
    _counting.no_truth_values(neighbours=neighbours)
    if not 0 < order < 1:
        raise ChemError(f"the average spin must be above 0 and below 1: it is {order}")
    if not neighbours > 0:
        raise ChemError(f"the number of neighbours must be above 0: it is {neighbours}")

    # Solve m = tanh(zJm / kT) for T: zJm / kT is artanh(m), half of log((1 + m)
    # / (1 - m)).
    return neighbours * coupling * order / (_k * log((1 + order) / (1 - order)) / 2)


def _tanh(x):
    """The hyperbolic tangent of x."""
    return (exp(2 * x) - 1) / (exp(2 * x) + 1)


def sheet_counts(width, height):
    """The same count for a sheet that wraps around at its edges, by going through every state.

    The sheet has at least 1 by 1 spins and at most 20, since every state is visited.
    """
    _counting.no_truth_values(width=width, height=height)
    if not (width == int(width) and height == int(height) and width >= 1 and height >= 1):
        raise ChemError(
            f"the width and height must be whole numbers of 1 or more: {width}, {height}"
        )
    if width * height > 20:
        raise ChemError(f"{width} by {height} spins has too many states to go through: at most 20")

    # A state is a number with one bit per spin, row after row. `last` marks the
    # end of each row.
    spins = width * height
    full = (1 << spins) - 1
    last = sum(1 << (row * width + width - 1) for row in range(height))

    # Line each spin up with the one below it and the one to its right, wrapping
    # around, and count the unlike pairs. Each spin has two such pairs, so there
    # are 2 * spins in all.
    counts = [0] * (2 * spins + 1)
    for state in range(1 << spins):
        down = ((state >> width) | (state << (spins - width))) & full
        right = ((state >> 1) & ~last) | ((state << (width - 1)) & last)
        counts[(state ^ down).bit_count() + (state ^ right).bit_count()] += 1
    return counts


def partition(counts, u):
    """The sum over all states of u^(unlike pairs), which is the partition function in units of
    its ground state."""
    return sum(count * u**unlike for unlike, count in enumerate(counts))


# How many of the 65,536 states of a 4 by 4 sheet have each number of unlike
# pairs.
_SHEET = sheet_counts(4, 4)


def well_below_critical(u):
    """The sheet is well below its critical temperature: u is in (0, 1/3], so kT is under 1.82 J."""
    return 0 < u <= exact("1/3")


def _a_chain_at_a_heat(value, coupling, temperature, distance):
    """The temperature is above zero, and the distance is a whole number, 0 or more."""
    return (
        temperature > 0 * temperature
        and isinstance(distance, int)
        and not isinstance(distance, bool)
        and distance >= 0
    )


@law(
    when=_a_chain_at_a_heat,
    source="Arovas, Thermodynamics and Statistical Mechanics, §6.1, Ising Model",
)
def chain_correlation(value, coupling, temperature, distance):
    """In an endless chain, spins this far apart agree by tanh(J/kT) to that power."""
    return agrees(value, correlation(bond_ratio(coupling, temperature), distance))


def critical_range(value, coupling, temperature):
    """Yang's formula needs a temperature below the critical one: sinh(2J/kT) above 1."""
    if not (temperature > 0 * temperature and coupling > 0 * coupling):
        return False
    return _sinh_2k(bond_ratio(coupling, temperature)) > 1


def _a_sheet_at_a_heat(coupling, temperature):
    """The temperature is above zero."""
    return temperature > 0 * temperature


@law(
    when=_a_sheet_at_a_heat,
    source="Kramers and Wannier, Phys. Rev. 60, 252 (1941), doi:10.1103/PhysRev.60.252",
)
def critical_point(coupling, temperature):
    """A square sheet orders where sinh(2J/kT) = 1, which a duality between hot and cold shows."""
    return agrees(_sinh_2k(bond_ratio(coupling, temperature)), 1)


@law(
    when=critical_range,
    source="Yang, Phys. Rev. 85, 808 (1952), doi:10.1103/PhysRev.85.808",
)
def spontaneous_magnetization(value, coupling, temperature):
    """Below its critical temperature a sheet is magnetic with no field, by Yang's formula."""
    return agrees(value, magnetization(bond_ratio(coupling, temperature)))


def ordered_in_mean_field(order, coupling, temperature, neighbours):
    """Mean field has a magnetic solution only when zJ is above kT."""
    _counting.no_truth_values(neighbours=neighbours)
    if not temperature > 0 * temperature:
        return False
    return neighbours * strength(coupling, temperature) > 1


@law(
    when=ordered_in_mean_field,
    source="Arovas, Thermodynamics and Statistical Mechanics, §7.3, Mean Field Theory",
)
def mean_field_magnetization(order, coupling, temperature, neighbours):
    """Each spin follows the average of its z neighbours: m = tanh(zJm / kT). Approximate."""
    _counting.no_truth_values(neighbours=neighbours)
    return agrees(order, _tanh(neighbours * strength(coupling, temperature) * order))


def _ring_of_fourteen(u, distance):
    """Go through all 16,384 states of a ring of 14 spins and average s0 times s_distance."""
    # Weigh each count by u to its number of unlike pairs. Spins that agree add
    # to the mean, and spins that do not take away from it.
    total, together = exact(0), exact(0)
    for unlike, (same, apart) in _AROUND.items():
        weight = u**unlike
        total += weight * (same[0] + apart[0])
        together += weight * (same[distance] - apart[distance])
    return together / total


def _around_ring():
    """For each number of unlike pairs: the states with s0 equal to s_r, and those with it not."""
    spins, table = 14, {}
    for state in range(1 << spins):
        # Each spin beside its neighbour around the ring, and the number of
        # unlike pairs.
        turned = (state >> 1) | ((state & 1) << (spins - 1))
        unlike = (state ^ turned).bit_count()
        same, apart = table.setdefault(unlike, ([0] * 5, [0] * 5))

        # Whether spin 0 and spin r agree, for each spacing r up to 4.
        for r in range(5):
            (apart if (state ^ (state >> r)) & 1 else same)[r] += 1
    return table


# The counts for the ring of fourteen, made once.
_AROUND = _around_ring()
_RING = [_AROUND[n][0][0] if n in _AROUND else 0 for n in range(15)]  # a ring has only even n


def not_too_cold(u, distance):
    """The spacing is at most 3, and tanh(K) to the 8th is under 1/250."""
    _counting.no_truth_values(distance=distance)
    return (
        0 <= distance <= 3
        and distance == int(distance)
        and 0 < u < 1
        and _tanh_k(u) ** 8 < exact("1/250")
    )


@reduction(
    of=_ring_of_fourteen,
    tried=[(exact("1/2"), 1), (exact("2/5"), 2), (exact("1/3"), 3), (exact("3/4"), 3)],
    within=exact("0.005"),
    when=not_too_cold,
)
def chain_pair(u, distance):
    """The agreement of two spins in an endless chain is tanh(K) to the power of their spacing."""
    _counting.no_truth_values(distance=distance)
    return correlation(u, distance)


def _sheet_energy(u):
    """Go through all 65,536 states of a 4 by 4 sheet that wraps around, and average the energy."""
    # 16 spins have 32 pairs, so the energy per spin is -(32 - 2 unlike) J / 16,
    # on average.
    pairs = sum(count * unlike * u**unlike for unlike, count in enumerate(_SHEET))
    return -(2 - exact(2) * pairs / partition(_SHEET, u) / 16)


@reduction(
    of=_sheet_energy,
    tried=[exact("1/5"), exact("3/10"), exact("1/3")],
    within=exact("0.002"),
    when=well_below_critical,
)
def sheet_energy(u):
    """The energy per spin of a large square sheet, in units of J (Onsager).

    Approximate: to 0.2% when well below the critical temperature, where a 4 by 4 sheet that
    wraps around stands in for it (the gap is at most 0.06% over 333 values of u up to 1/3).
    Nearer to Tc and above it, loops that run around the small sheet matter (20% off at
    u = 0.45): see the theorems.
    """
    return energy(u)


def _metropolis(u):
    """Let an 8 by 8 sheet that wraps around flip one random spin at a time, and average its order.

    A flip that lowers the energy is made. One that raises it by 2J n is made with chance u^n.
    From a random start, 1,000 sweeps are dropped and 12,000 are averaged. The sheet is small: its
    order is rounded off near the critical temperature. The dice are `simulation`'s, and the seed
    comes from the case, so that two cases do not share their luck.
    """
    side = 8
    dice = _simulation.Dice(1000 * u.numerator + u.denominator)
    share, below = dice.share, dice.below

    # Each spin starts up or down by the toss of a coin.
    spins = [1 - 2 * below(2) for _ in range(side * side)]

    # The four neighbours of each spin, wrapping around the edges.
    around = [
        (
            (x + 1) % side + side * y,
            (x - 1) % side + side * y,
            x + side * ((y + 1) % side),
            x + side * ((y - 1) % side),
        )
        for at in range(side * side)
        for x, y in [(at % side, at // side)]
    ]

    # A flip that raises the energy by 2J times `agree` is made with chance u to
    # that power.
    chances = {2: middle(u**2), 4: middle(u**4)}
    total = 0

    # A sweep tries as many flips as there are spins. The first 1,000 let the
    # sheet settle.
    for sweep in range(13000):
        for _ in range(side * side):
            at = below(side * side)
            right, left, up, down = around[at]
            agree = spins[at] * (spins[right] + spins[left] + spins[up] + spins[down])
            if agree <= 0 or share() < chances[agree]:
                spins[at] = -spins[at]
        if sweep >= 1000:
            total += abs(sum(spins))
    return exact(total) / (side * side * 12000)


def cold_for_the_dice(u):
    """The sheet is well below its critical temperature: u is in (0, 3/10], so kT < 1.66 J."""
    return 0 < u <= exact("3/10")


@reduction(
    of=_metropolis,
    tried=[exact("1/5"), exact("1/4"), exact("3/10")],
    within=exact("0.005"),
    when=cold_for_the_dice,
)
def sheet_order(u):
    """The share of spins in a large sheet that agree, well below Tc (Yang).

    Approximate: to 0.5% where u is at most 3/10. The dice scatter by 0.08% there (the worst of
    20 seeds was 0.17%). The bounds do not cover that scatter. At u = 1/3 the scatter is 0.16%,
    too much for 0.5%, so the range stops short of it. Nearer to Tc the 8 by 8 sheet is rounded off,
    and its order is too large (12% at u = 0.41): see the theorems.
    """
    return magnetization(u)


# A coupling of 10 meV for the examples below, and the critical temperature that
# it gives.
_J = quantity("10 meV")
_TC = critical_temperature(_J)


@theorem
def a_pair_of_spins_follows_the_boltzmann_distribution():
    """Two spins are unlike u times as often as alike, as `statistical_mechanics` says."""
    temperature = quantity("100 K")

    # A pair is alike in two ways, both up or both down, and unlike in two.
    chances = _statistical.populations({"alike": (-_J, 2), "unlike": (_J, 2)}, temperature)
    return _statistical.boltzmann_distribution(
        chances["unlike"] / 2, chances["alike"] / 2, 2 * _J, temperature
    ) and agrees(chances["unlike"] / chances["alike"], bond_ratio(_J, temperature))


@theorem
def counting_a_ring_gives_the_exact_partition_function():
    """For a ring of n spins it is (1 + u)^n + (1 - u)^n, which the counts must also give."""
    return all(
        partition(_RING, u) == (1 + u) ** 14 + (1 - u) ** 14
        for u in (exact("1/10"), exact("1/3"), exact("7/8"))
    )


@theorem
def a_chain_follows_tanh_and_a_wrong_power_fails():
    """Spins three apart in a chain agree by tanh(J/kT) cubed.

    Its square, or tanh(J/kT) itself, does not fit.
    """
    temperature = quantity("50 K")

    # tanh(J/kT): how much neighbours agree.
    t = correlation(bond_ratio(_J, temperature), 1)
    return (
        chain_correlation(t**3, _J, temperature, 3)
        and not chain_correlation(t**2, _J, temperature, 3)
        and not chain_correlation(t, _J, temperature, 3)
    )


@theorem
def a_chain_agrees_in_the_ring_where_it_is_long_enough():
    """Inside its range the formula is used. Outside, the ring's far side matters and it is out."""
    cold = exact("1/10")
    return (
        # At u = 1/2 neighbours agree by 1/3, so spins two apart agree by 1/9.
        chain_pair(exact("1/2"), 2) == exact("1/9")
        # Too cold, or too far apart, and the far side of the ring matters.
        and not chain_pair.applies(cold, 3)
        and not chain_pair.applies(exact("1/2"), 4)
        and chain_pair.gap(cold, 3).most > exact("0.1")
        # For spins three apart, the range ends between u = 0.32 and u = 0.34.
        and chain_pair.applies(exact("0.34"), 3)
        and chain_pair.gap(exact("0.34"), 3).most < exact("0.005")
        and not chain_pair.applies(exact("0.32"), 3)
    )


@theorem
def a_chain_has_no_order_at_any_temperature_above_zero():
    """At J/kT = 3.9 spins still agree over about 1,100 spacings, but not 100,000 away."""
    u = bond_ratio(_J, quantity("30 K"))
    return 100 < correlation_length(u) < 100_000 and correlation(u, 100_000) < exact("1e-30")


@theorem
def counting_a_small_sheet_finds_the_ground_state_and_its_first_excitations():
    """Two ground states. Turning one of 16 spins costs 4 unlike pairs, and two neighbours, 6."""
    return (
        sum(_SHEET) == 2**16
        and _SHEET[0] == 2
        and _SHEET[4] == 2 * 16
        and _SHEET[6] == 2 * 32
        # Turning over every other spin, as on a chessboard, swaps like and
        # unlike pairs.
        and all(_SHEET[k] == _SHEET[32 - k] for k in range(33))
    )


@theorem
def the_sheet_is_critical_where_onsager_says():
    """kTc / J is 2.269185, as published (Wikipedia, Ising model), and sinh(2J / kTc) is 1."""
    return (
        abs(_k * _TC / _J - quantity("2.269185")) < quantity("1e-6")
        and critical_point(_J, _TC)
        and not critical_point(_J, _TC * exact("1.1"))
        and not critical_point(_J, _TC * exact("0.9"))
        # Beside the critical u, sqrt(2) - 1, the energy per spin is close to
        # -sqrt(2) J.
        and abs(energy(exact("29/70")) + sqrt(2)) < exact("0.005")
    )


@theorem
def a_sheet_has_order_below_tc_and_the_formula_stops_there():
    """Yang's order holds below Tc, and a tenth less does not.

    Above Tc nothing is claimed.
    """
    cold, warm = _TC * exact("0.8"), _TC * exact("1.1")
    value = magnetization(bond_ratio(_J, cold))
    return (
        spontaneous_magnetization(value, _J, cold)
        and not spontaneous_magnetization(value * exact("0.9"), _J, cold)
        and not spontaneous_magnetization.applies(value, _J, warm)
        # The dice cover u from above 0 up to 3/10, and nothing outside that.
        and sheet_order.applies(exact("1/5"))
        and not sheet_order.applies(exact("0.4"))
        and not sheet_order.applies(0)
        and not sheet_order.applies(exact("-1/5"))
        and not sheet_order.applies(exact("1/2"))
    )


@theorem
def a_small_sheet_is_too_round_near_tc_to_stand_for_a_large_one():
    """Just under Tc the 8 by 8 sheet is 12% too ordered, and above it a 4 by 4 one is 20% off.

    The formulas are kept to u of 3/10 for the order and 1/3 for the energy, where they are within
    their shares.
    """
    edge = exact("1/3")

    # Near Tc both are far off. At the edges of their ranges, both are within
    # their shares.
    return (
        sheet_order.gap(exact("0.41")) > exact("0.1")
        and sheet_energy.gap(exact("0.45")) > exact("0.15")
        and sheet_order.gap(exact("3/10")) < exact("0.005")
        and sheet_energy.gap(edge) < exact("0.002")
        and not sheet_order.applies(exact("0.41"))
        and not sheet_energy.applies(exact("0.45"))
    )


def _slope(order, neighbours):
    """How far below its own critical temperature, zJ/k, mean field is at this order, as a share."""
    return 1 - mean_field_temperature(order, _J, neighbours) / (neighbours * _J / _k)


@theorem
def mean_field_puts_the_critical_point_far_too_high_and_finds_order_that_is_not_there():
    """For z = 4 it says 1.76 times Onsager's Tc, where it still has over 90% agree."""
    return (
        # Mean field's own critical point, zJ/k, against Onsager's. At Onsager's
        # Tc, between 90% and 95% of mean field's spins still agree.
        exact("1.7") < 4 * _J / _k / _TC < exact("1.8")
        and mean_field_temperature(exact("0.9"), _J, 4) > _TC
        and mean_field_temperature(exact("0.95"), _J, 4) < _TC
    )


@theorem
def mean_field_is_a_law_only_for_what_it_solves():
    """It holds at the order that gives this temperature, and not for another, or when too warm."""
    temperature = mean_field_temperature(exact("0.8"), _J, 4)
    return (
        mean_field_magnetization(exact("0.8"), _J, temperature, 4)
        and not mean_field_magnetization(exact("0.5"), _J, temperature, 4)
        and not mean_field_magnetization.applies(exact("0.1"), _J, 5 * temperature, 4)
    )


@theorem
def mean_field_finds_order_in_a_chain_that_has_none():
    """For z = 2 it has 96% agree at kT = 0.99 J. In the chain, spins 20 apart barely agree."""
    temperature = mean_field_temperature(exact("0.96"), _J, 2)
    return mean_field_magnetization.applies(exact("0.96"), _J, temperature, 2) and correlation(
        bond_ratio(_J, temperature), 20
    ) < exact("0.01")


# The power with which order grows below Tc, measured in two layered magnets.
_RB2COF4 = measured("0.119(8)", "ising-universal-window")
_K2COF4 = measured("0.123(8)", "ising-universal-window")


@theorem
def the_exponent_of_the_formulas_is_what_real_flat_magnets_show():
    """Yang's order grows as the power 1/8, and mean field's as 1/2. Two layered magnets give 0.12.

    The 2D value 1/8 is exact (Wikipedia, Ising critical exponents).
    """
    # The power read off as the order grows from just below Tc to 256 times as
    # far below it.
    near = exact("1e-9")
    sheet = log(_order(1 + 256 * near) / _order(1 + near)) / log(256)

    # The same for mean field, between an order of 1/200 and of 1/100.
    mean = log(2) / log(_slope(exact("1/100"), 4) / _slope(exact("1/200"), 4))
    return (
        abs(sheet - exact("1/8")) < exact("1e-6")
        and abs(mean - exact("1/2")) < exact("1e-4")
        and agrees(_RB2COF4, sheet, within=exact("0.03"))
        and agrees(_K2COF4, sheet, within=exact("0.03"))
        and not agrees(_RB2COF4, mean)
        and not agrees(_K2COF4, mean)
    )


@theorem
def iron_cobalt_and_nickel_order_far_above_room_temperature():
    """These Curie points are data, and nothing here predicts them. All three are above 600 K."""
    # The table gives whole kelvin, so the uncertainty is one unit in the last digit.
    iron, cobalt, nickel = (
        measured(v, "supermagnete-curie") for v in ("1043(1) K", "1388(1) K", "627(1) K")
    )
    return nickel < iron < cobalt and quantity("600 K") < nickel


@theorem
def a_chain_needs_a_temperature_above_zero_and_a_whole_distance():
    """No heat, a negative distance, and a distance of one and a half are refused."""
    hot = quantity("300 K")
    return (
        chain_correlation.applies(exact(1), _J, hot, 3)
        and critical_point.applies(_J, hot)
        and not any(
            (
                chain_correlation.applies(exact(1), _J, 0 * hot, 3),
                chain_correlation.applies(exact(1), _J, hot, -1),
                chain_correlation.applies(exact(1), _J, hot, exact("3/2")),
                critical_point.applies(_J, -hot),
            )
        )
    )


# Spins that turn freely in the plane (the xy model) have no order at all in a
# sheet, but they have a transition: vortices, bound in pairs when cold, come
# apart when hot.
_BKT = (
    "Kosterlitz and Thouless, J. Phys. C 6, 1181 (1973), doi:10.1088/0022-3719/6/7/010, "
    "eqs. (2) and (44); the jump of Nelson and Kosterlitz, Phys. Rev. Lett. 39, 1201 (1977), "
    "doi:10.1103/PhysRevLett.39.1201, as the 2/pi of Hasenbusch, J. Phys. A 38, 5869 (2005), "
    "doi:10.1088/0305-4470/38/26/003, eqs. (30) and (31)"
)


def _stiff(stiffness):
    """Refuse a stiffness that is not above zero."""
    if not stiffness > 0 * stiffness:
        raise ChemError(f"the stiffness must be above zero: it is {stiffness}")


def vortex_free_energy(stiffness, temperature, size):
    """The free energy of one vortex in a sheet `size` spacings across: (pi J - 2kT) ln(R/a).

    Its energy is pi J ln(R/a), with J the stiffness of the spins against turning, and it can
    sit in any of about (R/a)^2 places, so its entropy is 2k ln(R/a). The sheet is more than
    one spacing across.
    """
    _stiff(stiffness)
    _cold_is_above_zero(temperature)
    if not size > 1:
        raise ChemError(f"the sheet must be more than one spacing across: it is {size}")
    return (pi * stiffness - 2 * _k * temperature) * log(size)


def unbinding_temperature(stiffness):
    """The temperature at which a lone vortex costs no free energy: kT = pi J / 2.

    With the bare coupling this is only an upper bound. With the stiffness that the bound pairs
    leave, it is where the pairs come apart.
    """
    _stiff(stiffness)
    return pi * stiffness / (2 * _k)


def _a_stiff_sheet(stiffness, temperature):
    """The stiffness and the temperature are above zero."""
    return stiffness > 0 * stiffness and temperature > 0 * temperature


@law(when=_a_stiff_sheet, source=_BKT)
def kosterlitz_thouless_point(stiffness, temperature):
    """Vortex pairs come apart where the stiffness left in the sheet is 2/pi of kT.

    Below that temperature the pairs stay bound and the sheet stays stiff; above it the
    stiffness is gone. The stiffness here is the one that the pairs have already softened.
    """
    return agrees(stiffness, 2 * _k * temperature / pi)


# The square xy sheet comes apart at kT = 0.89294(8) J (Hasenbusch 2005, from
# matching it to the BCSOS model).
_XY_POINT = _J * exact("0.89294") / _k


@theorem
def a_lone_vortex_comes_free_where_its_free_energy_turns_over():
    """Below pi J / 2k a vortex in a sheet 1,000 spacings across costs free energy; above, it pays.

    At that temperature the bare coupling is 2/pi of kT.
    """
    point = unbinding_temperature(_J)
    return (
        vortex_free_energy(_J, point * exact("0.9"), 1000) > 0 * _J
        and vortex_free_energy(_J, point * exact("1.1"), 1000) < 0 * _J
        and kosterlitz_thouless_point(_J, point)
        and not kosterlitz_thouless_point(_J, point * exact("1.1"))
    )


@theorem
def bound_pairs_soften_the_xy_sheet_before_it_comes_apart():
    """The square xy sheet comes apart at 0.893 J/k, not at pi J / 2k = 1.571 J/k.

    So the bare estimate is 1.76 times too high, as Kosterlitz and Thouless said it would be
    too high. At the real point the pairs have left 0.57 J of stiffness, 2/pi of kT.
    """
    left = 2 * _k * _XY_POINT / pi
    return (
        exact("1.75") < unbinding_temperature(_J) / _XY_POINT < exact("1.77")
        and exact("0.56") * _J < left < exact("0.58") * _J
        and kosterlitz_thouless_point(left, _XY_POINT)
        and not kosterlitz_thouless_point(_J, _XY_POINT)
    )


@theorem
def a_sheet_with_no_stiffness_or_no_heat_has_no_vortex_point():
    """A stiffness of zero, or a temperature of zero, is outside the law."""
    hot = quantity("100 K")
    return (
        kosterlitz_thouless_point.applies(_J, hot)
        and not kosterlitz_thouless_point.applies(0 * _J, hot)
        and not kosterlitz_thouless_point.applies(_J, 0 * hot)
    )


# Spins that can turn, not just flip, cannot order in a chain or a sheet at any
# heat: turning them a little at a time costs too little.
_MERMIN_WAGNER = (
    "Mermin and Wagner, Phys. Rev. Lett. 17, 1133 (1966), doi:10.1103/PhysRevLett.17.1133, "
    "abstract; for spins with more than one degree of freedom as Kosterlitz and Thouless, "
    "J. Phys. C 6, 1181 (1973), doi:10.1088/0022-3719/6/7/010, section 1, state it; the bound "
    "on the order as eq. (52) of Gelfert and Nolting, J. Phys.: Condens. Matter 13, R505 (2001), "
    "doi:10.1088/0953-8984/13/27/201"
)


def _turning_spins_in_a_plane(order, dimensions, temperature, components):
    """The temperature is above zero, the lattice is a chain or a sheet (one or two dimensions),
    and each spin has two or more components, so that it can turn and not only flip. The exchange
    reaches only a few neighbours.
    """
    return (
        temperature > 0 * temperature
        and dimensions in (1, 2)
        and isinstance(components, int)
        and not isinstance(components, bool)
        and components >= 2
    )


@law(when=_turning_spins_in_a_plane, source=_MERMIN_WAGNER)
def mermin_wagner(order, dimensions, temperature, components):
    """A chain or a sheet of spins that can turn has no order with no field: the order is zero.

    The order may be ferromagnetic or antiferromagnetic. In a field h it is bounded by about
    1 / sqrt(T ln(1/h)), which goes to zero with the field.
    """
    return agrees(order, 0)


@theorem
def a_sheet_of_flipping_spins_orders_but_one_of_turning_spins_does_not():
    """Yang's sheet orders below Tc because its spins can only flip.

    The theorem says nothing about it. Give the same spins three components and the same order
    is ruled out, while no order at all is allowed.
    """
    cold = _TC * exact("0.8")
    yang = magnetization(bond_ratio(_J, cold))
    return (
        yang > exact("0.9")
        and not mermin_wagner.applies(yang, 2, cold, 1)
        and not mermin_wagner(yang, 2, cold, 3)
        and mermin_wagner(exact(0), 2, cold, 3)
        and mermin_wagner(exact(0), 1, cold, 2)
    )


@theorem
def mean_field_finds_order_in_a_heisenberg_sheet_that_has_none():
    """Mean field gives four neighbours an order of 0.8, where Mermin and Wagner allow none."""
    temperature = mean_field_temperature(exact("0.8"), _J, 4)
    return mean_field_magnetization(exact("0.8"), _J, temperature, 4) and not mermin_wagner(
        exact("0.8"), 2, temperature, 3
    )


@theorem
def solids_and_the_cold_limit_are_outside_the_theorem():
    """A solid in three dimensions may order, as iron does, and at zero heat nothing is claimed."""
    hot = quantity("300 K")
    return (
        mermin_wagner.applies(exact(0), 2, hot, 3)
        and not mermin_wagner.applies(exact(1), 3, hot, 3)
        and not mermin_wagner.applies(exact(1), 2, 0 * hot, 3)
    )
