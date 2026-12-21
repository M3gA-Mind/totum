"""Answers for systems that cannot be solved exactly: small changes, and guaranteed bounds.

A harmonic well is used throughout, with hbar, the mass, and the frequency all 1. Its states
are written with raising and lowering operators. Scaling the state n so that its squared size
is n! keeps every number a fraction, so the results are exact.
"""

from math import factorial as _factorial

from totum.numbers.units import as_quantity

_constants = use("constants")
_matrices = use("matrices")
_schrodinger = use("schrodinger")
_calculus = use("calculus")
_counting = use("counting")
_half = exact("1/2")

# Two ranges, each holding one of the two energies in
# `linked_levels_never_cross`.
_ENDS = ((exact(-4), exact("-1/3")), (exact("1/3"), exact(4)))


def raised(state):
    """Add one step of energy to every part of a state, written as {n: size}."""
    return {n + 1: x for n, x in state.items()}


def lowered(state):
    """Take one step away. The lowest state has none to give."""
    return {n - 1: n * x for n, x in state.items() if n > 0}


def added(*states):
    """Add states part by part."""
    total = {}
    for state in states:
        for n, x in state.items():
            total[n] = total.get(n, exact(0)) + x
    return {n: x for n, x in total.items() if x}


def scaled(state, by):
    """Multiply a state by a number."""
    return {n: x * by for n, x in state.items()}


def overlap(a, b):
    """The inner product of two states. The phases of the first one are reversed."""

    def turned_back(x):
        """The complex conjugate of a number, or the number itself if it is
        real."""
        return x.conjugate if isinstance(x, Amplitude | Algebraic) else x

    # The state n has the squared size n!, as said at the top.
    return sum((turned_back(x) * b[n] * _factorial(n) for n, x in a.items() if n in b), exact(0))


def position_squared(state):
    """Apply x^2, with x = (raise + lower) / sqrt(2)."""
    for _ in range(2):
        state = added(raised(state), lowered(state))
    return scaled(state, _half)


def stiffened(state, strength):
    """Apply the energy of the well x^2 / 2 + strength x^4."""
    # The plain well gives the level n the energy n + 1/2.
    plain = {n: (n + _half) * x for n, x in state.items()}
    return added(plain, scaled(position_squared(position_squared(state)), strength))


def mean_energy(state, strength):
    """The average energy of a state in the stiffened well."""
    return overlap(state, stiffened(state, strength)) / overlap(state, state)


def _element(a, b):
    """The size of x^4 between two levels, not scaled."""
    return overlap({a: exact(1)}, position_squared(position_squared({b: exact(1)})))


def shifts(level):
    """The first and second change in energy for each unit of x^4, and of its square.

    The first is the average of the change. The second adds up what each other level mixes in,
    divided by how far away it is, and always lowers the lowest level.
    """
    _counting.no_truth_values(level=level)
    own = exact(_factorial(level))
    first = _element(level, level) / own

    # x^4 moves a level by at most 4 steps, so only the levels within 4 of it
    # mix in.
    others = [n for n in range(max(0, level - 4), level + 5) if n != level]
    second = sum(_element(n, level) ** 2 / (own * _factorial(n) * (level - n)) for n in others)
    return first, second


def _a_well_with_a_lowest_energy(state, strength, lowest):
    """The strength is not below zero, and the state has some length."""
    return strength >= 0 and overlap(state, state) > 0


@law(
    when=_a_well_with_a_lowest_energy,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §2.1.1, An Upper "
        "Bound on the Ground State"
    ),
)
def no_state_is_below_the_lowest(state, strength, lowest):
    """The average energy of any state whatever is at least the lowest energy (Ritz)."""
    return mean_energy(state, strength) >= lowest


def lowest_energy(strength, size=14, rounds=3):
    """The lowest energy of the stiffened well, between two proven bounds.

    The upper bound is the average energy of a good state. The lower one is Temple's: the
    average, less the spread of the energy over the gap to the next level. The next level must
    lie above that of the plain well, because x^4 only adds energy. So the strength cannot be
    negative: x^4 would then pull outwards without end, and there is no lowest level.
    """
    _counting.no_truth_values(size=size, rounds=rounds)
    if strength < 0:
        raise ChemError(f"a well with {strength} x^4 falls forever, so it has no lowest level")

    # The lowest level is even, and so is x^4, so the even levels are all that
    # is needed.
    levels = range(0, 2 * size, 2)

    # Start a little below the average energy of the lowest state of the plain
    # well.
    guess = mean_energy({0: exact(1)}, strength) * exact("9/10")
    state = {0: exact(1)}
    for _ in range(rounds):
        # Solve (H - guess) new = state, which brings out the level nearest to the guess.
        rows = []
        for m in levels:
            row = []
            for n in levels:
                made = stiffened({n: exact(1)}, strength).get(m, exact(0))
                row.append(made - (guess if m == n else 0))
            rows.append([*row, state.get(m, exact(0))])
        found = _solve(rows)
        largest = max(abs(x) for x in found)

        # The state need not be exact: any state gives true bounds, only looser.
        state = {n: _rounded(x / largest) for n, x in zip(levels, found, strict=True)}
        guess = _rounded(mean_energy(state, strength))

    # The bound of Temple needs the average and the spread of the energy of the
    # state found.
    average = mean_energy(state, strength)
    moved = stiffened(state, strength)
    spread = overlap(moved, moved) / overlap(state, state) - average**2
    next_level = 2 + _half  # Even states only mix with even ones, so level 2 comes next.
    if not average < next_level:
        raise ChemError("this well is too stiff for the bound used here")
    lower = average - spread / (next_level - average)

    # The energy lies between the two bounds: at their middle, give or take half
    # their distance.
    middle, reach = (average + lower) / 2, (average - lower) / 2
    return middle + Quantity.bounded(exact(0), (0,) * 7, reach)


def _rounded(x):
    """x rounded to 24 digits after the point, as an exact fraction."""
    return exact(round(x * 10**24)) / 10**24


def _solve(rows):
    """Solve a set of linear equations, each written as its numbers and then its right side."""
    rows = [list(row) for row in rows]
    size = len(rows)

    # Clear each column below the diagonal, from the row with the largest number
    # in it (Gauss).
    for k in range(size):
        best = max(range(k, size), key=lambda i: abs(rows[i][k]))
        rows[k], rows[best] = rows[best], rows[k]
        for i in range(k + 1, size):
            if rows[i][k]:
                factor = rows[i][k] / rows[k][k]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[k], strict=True)]

    # Then solve from the last row back up.
    answer = [exact(0)] * size
    for k in reversed(range(size)):
        known = sum(rows[k][j] * answer[j] for j in range(k + 1, size))
        answer[k] = (rows[k][size] - known) / rows[k][k]
    return answer


def two_levels(gap, link):
    """The energies of two linked levels, measured from halfway between them.

    They never cross: the link pushes them apart.
    """
    reach = sqrt((gap / 2) ** 2 + link**2)
    return -reach, reach


def transition_weight(link, offset, time, hbar=1):
    """First-order transfer weight into one level after a constant real link acts for a time.

    In the interaction picture the first Schrödinger iterate integrates the rotating
    phase exp(i offset t/hbar). Its squared magnitude gives (link time/hbar)² sinc²(x),
    where x = offset time/(2 hbar). The weight approximates a population only while
    depletion is small. Give offset and link in energy units and hbar in action units,
    or use common units with hbar = 1.
    """
    if not time >= 0 * time or not hbar > 0 * hbar:
        raise ChemError("transition weight requires nonnegative time and positive hbar")
    strength = as_quantity(link * time / hbar)
    if strength is None or strength.dimension != quantity("1").dimension:
        raise ChemError("link times duration must have the units of hbar")
    angle = as_quantity(offset * time / (2 * hbar))
    if angle is None or angle.dimension != quantity("1").dimension:
        raise ChemError("offset times duration must have the units of hbar")
    if angle.least <= 0 <= angle.most:
        # sinc(x) is the average of cos(s x) on [0, 1]. From
        # 0 <= 1 - cos(y) <= y²/2, its distance from 1 is at most x²/6.
        radius = max(-angle.least, angle.most)
        error = min(exact(2), radius**2 / 6)
        sinc = Quantity.bounded(exact(1), angle.dimension, error) + 0 * angle
    else:
        sinc = sin(angle) / angle
    return (strength * sinc) ** 2


def golden_rule(link, states_per_energy):
    """How often a system jumps into a crowd of states, for a weak steady link (Fermi)."""
    return continuum_rate(link, states_per_energy, _constants.reduced_planck)


def continuum_rate(link, states_per_energy, hbar):
    """Fermi's rate in either physical units or units in which hbar is 1.

    In first-order Schrödinger perturbation theory the amplitude at energy offset E is
    the one used in transition_weight: -i link/hbar times the Fourier integral
    of the unit pulse on [0, time], at angular frequency E/hbar. For the ideal flat model
    integrate its squared magnitude against states_per_energy dE over all signed offsets E.
    Plancherel gives 2 pi time for the squared Fourier integral over angular frequency, and
    dE = hbar d(angular frequency). Divide by time. In a continuum only locally flat, the
    pulse must be long enough to resolve that neighborhood and short enough to avoid depletion.
    See also Binney and Skinner, The Physics of Quantum Mechanics, §9.3:
    https://www-thphys.physics.ox.ac.uk/people/JamesBinney/all.pdf#page=193.
    """
    # Per unit pulse length, Plancherel gives 2 pi in angular frequency,
    # and the energy integration changes the measure by another factor of hbar.
    energy_weight_per_time = 2 * pi * hbar
    return (link / hbar) ** 2 * energy_weight_per_time * states_per_energy


def _flat_continuum(link, states_per_energy, rate):
    """The state density per energy is positive and the proposed rate is nonnegative."""
    return states_per_energy > 0 * states_per_energy and rate >= 0 * rate


@law(
    when=_flat_continuum,
    source=(
        "P. A. M. Dirac, The Quantum Theory of the Emission and Absorption of "
        "Radiation, Proc. R. Soc. A 114, 243 (1927), doi:10.1098/rspa.1927.0039. The "
        "proof from Schrödinger's equation waits on tinyhumansai/totum#321."
    ),
)
def fermi_golden_rule(link, states_per_energy, rate):
    """The first-order escape rate for a weak steady link into a flat continuum.

    This is the slope of first-order population transfer, before depletion matters.
    The proof from Schrödinger's equation uses the Fourier norm identity described in
    continuum_rate. The certificate awaits the Fourier/continuum limit rule in
    https://github.com/tinyhumansai/totum/issues/321.
    """
    return agrees(rate, golden_rule(link, states_per_energy))


@theorem
def a_steady_link_has_a_first_order_resonant_peak():
    """At resonance the first-order weight grows as time squared; a full turn cancels it."""
    link, time = exact("1/100"), exact(2)
    return transition_weight(link, 0, time) == exact("1/2500") and agrees(
        transition_weight(link, 2 * pi / time, time), 0
    )


@theorem
def a_decoupled_state_has_no_golden_rule_decay():
    """With no link a continuum of one state per eV receives no population."""
    energy = quantity("1 eV")
    return fermi_golden_rule(0 * energy, 1 / energy, quantity("0 s^-1")) and not (
        fermi_golden_rule.applies(energy, 0 / energy, quantity("0 s^-1"))
    )


def polarizability_bound():
    """How easily an electric field stretches hydrogen, from a trial state, in Bohr radii cubed.

    The state (1 + a z) times the lowest one has the least energy at a = -2 times the field. This
    gives 4, and no trial state can give more than the true 9/2.
    """
    spread = exact(1)  # The average of z^2 in the lowest state of hydrogen.
    stretch_cost = _half  # The added energy for each unit of a^2, all in the slope of z.
    return 2 * spread**2 / stretch_cost


@theorem
def a_small_stiffening_shifts_each_level_exactly():
    """The known series for the lowest level starts 1/2 + 3/4 g - 21/8 g^2."""
    return shifts(0) == (exact("3/4"), exact("-21/8")) and all(
        shifts(n)[0] == exact("3/4") * (2 * n * n + 2 * n + 1) for n in range(6)
    )


@theorem
def the_second_shift_lowers_the_lowest_level():
    """Mixing in the other levels lowers the lowest one, as it always does at
    second order."""
    return shifts(0)[1] < 0


@theorem
def the_lowest_energy_is_bracketed():
    """For the well x^2 / 2 + x^4 the energy is 0.803770651 (Bender and Wu's problem)."""
    found = lowest_energy(exact(1))
    return (
        found.least < exact("0.803770652")
        and found.most > exact("0.803770651")
        and (found.error < exact("0.001"))
    )


@theorem
def the_bracket_holds_the_series_for_a_small_change():
    """With g = 1/1000, what the first two shifts leave out is close to 333/16 g^3."""
    g = exact("1/1000")
    first, second = shifts(0)
    series = _half + first * g + second * g**2
    found = lowest_energy(g, size=8)
    return abs(found - series - exact("333/16") * g**3) < g**3


@theorem
def any_state_gives_an_upper_bound():
    """Every trial state has an average energy at or above the lowest, so each
    is an upper bound."""
    # 0.80377065, just below the lowest energy found above. No state is below 2,
    # the second test.
    g, lowest = exact(1), exact("0.80377065")
    trials = ({0: exact(1)}, {0: exact(1), 2: exact("-1/5")}, {1: exact(1)})
    return all(no_state_is_below_the_lowest(t, g, lowest) for t in trials) and (
        not no_state_is_below_the_lowest(trials[0], g, exact(2))
    )


@theorem
def linked_levels_never_cross():
    """The formula gives the eigenvalues of the matrix of the two levels."""
    # A gap of 3 and a link of 2. With no gap at all, the link still keeps the
    # levels 4 apart.
    gap, link = exact("3"), exact("2")
    low, high = two_levels(gap, link)
    matrix = _matrices.Matrix([[-gap / 2, link], [link, gap / 2]])
    found = [_matrices.eigenvalue(matrix, k, *ends) for k, ends in enumerate(_ENDS)]
    still_apart = two_levels(exact(0), link)
    return (
        low == exact("-5/2")
        and high == exact("5/2")
        and agrees(found[0], low)
        and agrees(found[1], high)
        and still_apart == (-2, 2)
    )


@theorem
def a_field_pulls_hydrogen_out_of_shape():
    """The exact first-order change of the lowest state is -(z + r z / 2) times it.

    It solves (H0 - E0) f = -z times the state, and its overlap gives the 9/2.
    """
    c = _calculus

    # Two places at which to check the equation, at the distances 7 and 9 from
    # the nucleus.
    places = [tuple(exact(x) for x in at) for at in ((2, 3, 6), (-4, 1, 8))]

    def holds(at):
        """Whether the change solves its equation at this place, in atomic
        units."""
        x, y, z = c.variables(*at)
        r = c.root(x * x + y * y + z * z)
        lowest = c.exponential(-r)
        change = -(z + r * z / 2) * lowest
        distance = r.value

        # The energy of hydrogen at r, less that of its lowest level, -1/2.
        energy = -1 / distance + _half
        left = energy * change.value - _schrodinger.laplacian(change).value / 2
        return agrees(left, -z.value * lowest.value)

    # The averages of z^2 and r z^2 in the lowest state are 1 and 5/2.
    return (
        all(holds(at) for at in places)
        and 2 * (1 + exact("5/2") / 2) == exact("9/2")
        and (polarizability_bound() == 4)
    )


@theorem
def a_well_with_a_lowest_energy_needs_a_strength_not_below_zero():
    """A strength below zero, and a state of nothing, are refused, and not found to fail."""
    state, lowest = {0: exact(1)}, exact("0.80377065")
    return (
        no_state_is_below_the_lowest.applies(state, exact(1), lowest)
        and not no_state_is_below_the_lowest.applies(state, exact(-1), lowest)
        and not no_state_is_below_the_lowest.applies({0: exact(0)}, exact(1), lowest)
    )
