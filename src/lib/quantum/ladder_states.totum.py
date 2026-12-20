"""States that are climbed step by step: a swing, or light of one color, counted in quanta.

A state is a dictionary from a number of quanta to its amplitude. One operator adds a quantum and
another takes one away, and they do not commute: [lower, raise] = 1. Place and momentum are sums of
the two, so from this follows [x, p] = i, and with it the uncertainty principle.

Lengths are in units of sqrt(hbar / m w), momenta in sqrt(hbar m w), and energies in hbar w.
"""

from itertools import pairwise as _pairwise

_calculus = use("calculus")
_counting = use("counting")
_d = _calculus.derivative
_m = use("matrices")
_oscillations = use("oscillations")
_superposition = use("superposition")
_wells = use("wells")
_half = exact("1/2")

# i, a quarter turn, and the least chance that a state cut off short may leave
# out.
_i = turn(1 / 4)
_NEGLIGIBLE = exact("1e-30")

# One, give or take 1e-45. An exact number times this has bounds that can be asked for.
_ROUND = Quantity.bounded(exact(1), (0,) * 7, exact("1e-45"))


def quanta(number):
    """The state with exactly this many quanta."""
    _counting.no_truth_values(number=number)
    if number < 0 or number % 1:
        raise ChemError(f"there are no states with {number} quanta")
    return {number: turn(0)}


def scaled(state, by):
    """A state times a number."""
    return {n: x * by for n, x in state.items()}


def added(*states):
    """The sum of some states, without what cancels."""
    total = {}
    for state in states:
        for n, x in state.items():
            # The amplitudes for the same number of quanta add up.
            total[n] = total[n] + x if n in total else x
    return {n: x for n, x in total.items() if not _m.is_zero(x)}


def raised(state):
    """One quantum more. The size grows by the root of the new number."""
    return {n + 1: x * _m.best_root(n + 1) for n, x in state.items()}


def lowered(state):
    """One quantum less. The state without quanta gives nothing at all."""
    return {n - 1: x * _m.best_root(n) for n, x in state.items() if n > 0}


def counted(state):
    """Each amplitude times its number of quanta."""
    return added({n: x * n for n, x in state.items() if n})


def placed(state):
    """The position x = (lower + raise) / sqrt(2), applied to a state."""
    return scaled(added(lowered(state), raised(state)), _m.root(1 / 2))


def pushed(state):
    """The momentum p = (lower - raise) / (i sqrt(2)), applied to a state."""
    return scaled(added(lowered(state), scaled(raised(state), -1)), -_i * _m.root(1 / 2))


def _share_of(state, other, whole):
    """The overlap of two states, next to the squared length of the one that they come from."""
    # Every amplitude here is turned into a turn-based amplitude first, so that
    # plain numbers work too.
    length = (_superposition.overlap(whole, whole) * turn(0)).re
    if _m.is_zero(length):
        raise ChemError("nothing is in this state, so there is nothing to measure")
    return (_superposition.overlap(state, other) * turn(0)).re / length


def average(operator, state):
    """The average result of measuring an operator of this program.

    The state may have any length, as only its direction says what is found.
    """
    return _share_of(state, operator(state), state)


def spread_squared(operator, state):
    """The average squared distance of the results from their mean."""
    changed = operator(state)
    return _share_of(changed, changed, state) - average(operator, state) ** 2


def commuted(first, second, state):
    """What is left of doing two things in one order after taking away the other order."""
    return added(first(second(state)), scaled(second(first(state)), -1))


def _a_state_with_some_length(state):
    """The state has some length: it is not empty and not all zero."""
    return not _m.is_zero((_superposition.overlap(state, state) * turn(0)).re)


@law(
    when=_a_state_with_some_length,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §3.4.1, The Heisenberg "
        "Uncertainty Principle"
    ),
)
def uncertain(state):
    """The spreads of place and momentum multiply to at least 1/2, or 1/4 when squared."""
    product = spread_squared(placed, state) * spread_squared(pushed, state)
    return agrees(product, 1 / 4) or product > 1 / 4


def steady(size):
    """The state closest to a swing that is not quantum, such as the light of a laser (Glauber).

    `size` is an amplitude. The average number of quanta is its squared size. The states go on
    forever, and are cut off where all the rest together has a chance below 1e-30.
    """
    expected = (size * turn(0)).probability

    # The average number of quanta, with room for rounding, so that the loop can
    # stop safely.
    bounds = expected * _ROUND
    if bounds.least > 100:
        raise ChemError("a steady state with over 100 quanta on average needs too many states")

    # The amplitudes are e^(-|a|^2 / 2) a^n / sqrt(n!), each made from the one
    # before.
    found, n = {0: exp(-expected / 2) * turn(0)}, 0
    while True:
        n += 1
        found[n] = found[n - 1] * size / sqrt(n)

        # Each further chance is below half of the one before it, from here on.
        if n > 2 * bounds.most and found[n].probability < _NEGLIGIBLE / 2:
            return found


def squeezed(share):
    """A state without quanta on one side of balance: its place is sharper, its momentum less.

    `share` is from 0, for the state without quanta, up to 1. It has only even numbers of quanta.
    """
    if not 0 <= share < exact("9/10"):
        raise ChemError("the share is from 0 to below 9/10, as more needs too many states")

    # Each even number of quanta comes from the one two below it, by -share
    # sqrt((n - 1) / n).
    found, n = {0: sqrt(sqrt(1 - share**2)) * turn(0)}, 0
    while share:
        n += 2
        found[n] = found[n - 2] * -share * sqrt(exact(n - 1) / n)
        if found[n].probability < _NEGLIGIBLE * (1 - share**2):
            break
    return found


def later(state, angle):
    """The state after the swing has gone through this angle, in radians (a round trip is 2 pi)."""
    # n quanta have energy n + 1/2, so their phase turns back by that much times
    # the angle.
    return {n: x * phase(-(n + _half) * angle) for n, x in state.items()}


@law(
    always="The product rule gives it for every wave with a slope, at every point.",
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §3.4, Commutation Relations"
    ),
)
def place_and_momentum_do_not_commute(wave, points):
    """x (p f) - p (x f) = i f for every wave f, as p is -i times the slope.

    In numbers: x f' - (x f)' = -f. A wave of any shape will do, and the case names some points.
    """

    def holds(at):
        """Whether x f' - (x f)' = -f at this point."""
        (x,) = _calculus.variables(at)
        f = wave(x)
        return agrees(at * _d(f, 0).value - _d(x * f, 0).value, -f.value)

    return all(holds(at) for at in points)


@law(
    always="The product rule gives it for every potential and wave with a slope, at every point.",
    source=(
        "R. Fitzpatrick, Quantum Mechanics (2010), "
        "https://farside.ph.utexas.edu/teaching/qmech/Quantum/Quantum.html, section "
        "4.5, Ehrenfest's Theorem, eqs (177)-(179): d<p>/dt = -<dV/dx>"
    ),
)
def slopes_push(potential, wave, points):
    """p (V f) - V (p f) = -i V' f: momentum changes at the rate of the force -V' (Ehrenfest).

    The average of i [H, p] is thus the average force, and that of i [H, x] the average of p / m.
    """

    def holds(at):
        """Whether (V f)' - V f' = V' f at this point."""
        (x,) = _calculus.variables(at)
        v, f = potential(x), wave(x)
        return agrees(_d(v * f, 0).value - v.value * _d(f, 0).value, _d(v, 0).value * f.value)

    return all(holds(at) for at in points)


# A few points at which to test laws about waves.
_PLACES = [exact(x) for x in ("1/3", "-5/4", "2")]

# A state with a few numbers of quanta at once.
_mixed = {0: turn(0) / 2, 2: turn(1 / 3) / 2, 3: _m.root(1 / 2) * turn(1 / 8)}


@theorem
def adding_and_taking_away_a_quantum_do_not_commute():
    """The order matters by exactly the state itself: sqrt(n + 1)^2 - sqrt(n)^2 = 1 for any n."""
    return all(
        commuted(lowered, raised, state) == state for state in (*map(quanta, range(12)), _mixed)
    )


@theorem
def place_and_momentum_differ_by_i():
    """x p - p x = i, from the quanta alone and from the slope of a wave.

    This is the root of the uncertainty principle, found here in two ways that
    agree.
    """
    return all(
        commuted(placed, pushed, state) == scaled(state, _i)
        for state in (*map(quanta, range(8)), _mixed)
    ) and place_and_momentum_do_not_commute(
        lambda x: _calculus.exponential(-x * x / 2) * (1 + x**3), _PLACES
    )


@theorem
def no_finite_matrix_can_do_that():
    """The trace of any commutator is zero, and that of the identity is not.

    This is checked for every pair of matrices with a single 1, of up to 3 rows. A commutator treats
    sums alike, so it holds for all matrices of these sizes. For larger ones the reason is the same
    (both orders add up the same products), but it is not checked here. Cut off after six states,
    the rule holds for the first five, and the last one pays for it.
    """

    def single(size, i, j):
        """The matrix of this size with a single 1, in row i and column j."""
        return _m.Matrix([int((a, b) == (i, j)) for b in range(size)] for a in range(size))

    for size in (1, 2, 3):
        units = [single(size, i, j) for i in range(size) for j in range(size)]
        if any(_m.commutator(a, b).trace != 0 for a in units for b in units):
            return False

    # Raising and lowering cut off after six states: the commutator is 1 down
    # the diagonal but -5 at the end, so its trace is still zero.
    size = 6
    lower = _m.Matrix(
        [_m.root(j) if j == i + 1 else turn(0) * 0 for j in range(size)] for i in range(size)
    )
    left = _m.commutator(lower, lower.dagger)
    return _m.same(left, _m.diagonal(1, 1, 1, 1, 1, -5)) and left.trace == 0


@theorem
def energy_is_counted_in_quanta():
    """(p^2 + x^2) / 2 is the number of quanta and a half, as `wells` says of a swing."""

    def energy(state):
        """The energy of a swing, (p^2 + x^2) / 2, applied to a state."""
        both = added(placed(placed(state)), pushed(pushed(state)))
        return scaled(both, _half)

    return all(energy(quanta(n)) == scaled(quanta(n), n + _half) for n in range(8)) and added(
        scaled(energy(_mixed), 1), scaled(_mixed, -_half)
    ) == counted(_mixed)


@theorem
def only_the_lowest_state_is_as_sharp_as_allowed():
    """With n quanta both spreads, squared, are n + 1/2."""
    return all(
        spread_squared(placed, quanta(n)) == spread_squared(pushed, quanta(n)) == n + _half
        and uncertain(quanta(n))
        for n in range(6)
    ) and uncertain(_mixed)


@theorem
def a_steady_state_hardly_notices_the_loss_of_a_quantum():
    """Taking one away only multiplies it by its size. Its numbers of quanta follow Poisson."""
    # An amplitude of size 3/2 at an eighth of a turn: 9/4 quanta on average.
    size = turn(1 / 8) * exact("3/2")
    state = steady(size)
    less = lowered(state)
    expected = exact("9/4")
    return (
        # Lowering the state gives back the state, times the amplitude.
        all(
            abs(gap.re) < exact("1e-12") and abs(gap.im) < exact("1e-12")
            for gap in (less[n] - state[n] * size for n in less)
        )
        # A Poisson count has a spread, squared, as large as its average.
        and abs(average(counted, state) - expected) < exact("1e-12")
        and abs(spread_squared(counted, state) - expected) < exact("1e-12")
    )


@theorem
def a_steady_state_swings_like_a_weight_on_a_spring():
    """Its middle moves as Newton says, and it stays as sharp as a state can be."""
    start = steady(exact(2))

    # An amplitude of 2 starts the swing at 2 sqrt(2) from the middle, in these
    # units.
    reach = 2 * sqrt(2)

    def as_newton(angle):
        """Whether the state after this angle is where Newton puts it, and as
        sharp as allowed."""
        now = later(start, angle)
        place = _oscillations.position(reach, 2 * pi, angle)
        return (
            abs(average(placed, now) - place) < exact("1e-12")
            and abs(spread_squared(placed, now) - _half) < exact("1e-12")
            and abs(spread_squared(pushed, now) - _half) < exact("1e-12")
        )

    return all(as_newton(exact(angle)) for angle in (0, 1, 3))


@theorem
def a_squeezed_state_is_sharper_on_one_side():
    """Its place is three times less uncertain than without quanta, squared, for a share of 1/2."""
    state = squeezed(_half)
    place, momentum = spread_squared(placed, state), spread_squared(pushed, state)

    # A quarter of a swing later, place and momentum have traded their spreads.
    quarter = later(state, pi / 2)
    return (
        abs(place - 1 / 6) < exact("1e-12")
        and abs(momentum - 3 / 2) < exact("1e-12")
        and abs(place * momentum - 1 / 4) < exact("1e-12")
        and abs(spread_squared(placed, quarter) - 3 / 2) < exact("1e-12")
        and all(n % 2 == 0 for n in state)
    )


@theorem
def forces_come_from_slopes():
    """For a spring, and for a well that is not one."""

    def wave(x):
        """A wave of no special shape."""
        return _calculus.exponential(-x * x) * (2 + x)

    # The potential of a spring, x^2 / 2, and one that is not a spring, x^4 - x.
    return slopes_push(lambda x: x * x / 2, wave, _PLACES) and slopes_push(
        lambda x: x**4 - x, wave, _PLACES
    )


@theorem
def neighbours_are_the_only_ones_linked_by_place():
    """Light that shakes a swing adds or takes one quantum, and never two."""
    state = quanta(4)
    return set(placed(state)) == {3, 5} and all(
        abs(a - b) == 2 for a, b in _pairwise(sorted(placed(state)))
    )


@theorem
def a_state_with_no_length_has_no_spread():
    """An empty state and a state of zeros are refused, and not found to break the limit."""
    return (
        uncertain.applies(quanta(1))
        and not uncertain.applies({})
        and not uncertain.applies({0: exact(0)})
    )
