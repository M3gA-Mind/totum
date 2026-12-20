"""Measurements: what they find, what they leave behind, and what they cannot do.

This says what happens, and not why. Nobody knows why a measurement has one outcome.

A measurement is a list of matrices, one for each result (Kraus). The chance of a result is the
trace of K rho K-dagger, and that matrix, scaled to trace 1, is the state afterwards. If each K is a
projector, the measurement is sharp, and asking again gives the same answer.
"""

from itertools import pairwise as _pairwise

_counting = use("counting")
_m = use("matrices")
_mixed = use("mixed_states")


def _must_be_complete(ways):
    """Refuse a measurement whose results do not add up to certainty."""
    if not results_are_complete(ways):
        raise ChemError("the results of this measurement do not add up to certainty")


def effect(way):
    """The observable whose average is the chance of this result: K-dagger K."""
    return way.dagger @ way


def _some_results_on_one_space(ways):
    """There is at least one result, and each is a matrix with the same number of rows and
    columns."""
    return len(ways) > 0 and all(
        isinstance(way, _m.Matrix) and way.shape == ways[0].shape for way in ways
    )


@law(
    when=_some_results_on_one_space,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §5.4.2, "
        "Generalised Measurements"
    ),
)
def results_are_complete(ways):
    """Something is always found: K-dagger K added over all results changes nothing."""
    first, *rest = (effect(way) for way in ways)
    for other in rest:
        first = first + other
    return _m.same(first, _m.identity(ways[0].shape[1]))


def chances(ways, rho):
    """The chance of each result, in order (Born rule)."""
    _mixed.must_be_state(rho)
    _must_be_complete(ways)
    return [_mixed.average(effect(way), rho) for way in ways]


def after(ways, rho, result):
    """The state after this result was found. It must be possible to find it."""
    _counting.no_truth_values(result=result)
    if result not in range(len(ways)):
        raise ChemError(f"this measurement has no result {result}: they are 0 to {len(ways) - 1}")
    chance = chances(ways, rho)[result]
    if agrees(chance, 0):
        raise ChemError("this result is never found, so nothing comes after it")
    way = ways[result]
    return way @ rho @ way.dagger / chance


def after_unread(ways, rho):
    """The state after a measurement whose result nobody looks at: a mixture of them all."""
    _mixed.must_be_state(rho)
    _must_be_complete(ways)
    first, *rest = (way @ rho @ way.dagger for way in ways)
    for other in rest:
        first = first + other
    return first


def sharp(*states):
    """The measurement that tells these states apart. They are columns that share nothing."""
    ways = [_mixed.pure(state) for state in states]
    _must_be_complete(ways)
    return ways


def spread_squared(a, rho):
    """The average squared distance of the results of `a` from their mean."""
    return _mixed.average(a @ a, rho) - _mixed.average(a, rho) ** 2


def _two_observables_and_a_state(a, b, rho):
    """Both are observables and rho is a state, all of one size."""
    return (
        _m.observable(a)
        and _m.observable(b)
        and _mixed.is_state(rho)
        and a.shape == b.shape == rho.shape
    )


@law(
    when=_two_observables_and_a_state,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §3.4.1, The Heisenberg "
        "Uncertainty Principle"
    ),
)
def no_two_sharp(a, b, rho):
    """The spreads of two observables multiply to at least half the average of their commutator.

    This is the uncertainty principle for any two of them (Robertson). It is compared squared, so
    that exact states are compared exactly.
    """
    # The average of the commutator is a complex number. Its size squared, over
    # 4, is the limit.
    least = (_m.commutator(a, b) @ rho).trace * turn(0)
    product = spread_squared(a, rho) * spread_squared(b, rho)
    return agrees(product, least.probability / 4) or product > least.probability / 4


def chance_to_stay(share, looks):
    """The chance that a spin that turns by `share` of a whole turn is found unturned each time.

    It is looked at this many times on the way, at equal steps. Each look resets it.
    """
    _counting.no_truth_values(looks=looks)
    if looks < 1:
        raise ChemError("look at least once, at the end")

    # Between two looks it turns by `share / looks` of a turn, and is found
    # unturned with the chance cos^2 of half that angle. That has to happen at
    # every look.
    return turn(share / (2 * looks)).re ** (2 * looks)


# A spin up and a spin down, as columns; the two sideways spins halfway between
# them; and the sharp measurement that asks "up or down?".
_up, _down = _m.column(turn(0), 0), _m.column(0, turn(0))
_sideways = [(_up + _down) * _m.root(1 / 2), (_up - _down) * _m.root(1 / 2)]
_upright = sharp(_up, _down)
_half = exact("1/2")


def _spin_along(share):
    """The state of a spin that points at this share of a turn from upright."""
    # A spin's state turns by half the angle that its arrow turns.
    half = turn(share / 2)
    return _m.column(half.re * turn(0), half.im)


@theorem
def asking_again_gives_the_same_answer():
    """Once a sharp measurement has found a spin up, asking again finds it up
    for sure."""
    # Tilted by an eighth of a turn, a spin is found up with the chance (2 +
    # root 2) / 4.
    rho = _mixed.pure(_spin_along(1 / 8))
    found = after(_upright, rho, 0)
    return chances(_upright, rho)[0] == (2 + _m.root(2)) / 4 and chances(_upright, found) == [1, 0]


@theorem
def another_question_in_between_spoils_the_answer():
    """Up, then sideways, then up again: the last answer is a coin toss."""
    up = _mixed.pure(_up)
    between = after(sharp(*_sideways), up, 0)
    return chances(_upright, up) == [1, 0] and chances(_upright, between) == [_half, _half]


@theorem
def questions_about_different_parts_do_not_disturb_each_other():
    """The two observables commute, so either may be asked first."""
    # Two spins that are both up or both down. One is asked up or down, the
    # other sideways.
    pair = (_m.together(_up, _up) + _m.together(_down, _down)) * _m.root(1 / 2)
    one, rho = _m.identity(2), _mixed.pure(pair)
    first = [_m.together(way, one) for way in _upright]
    second = [_m.together(one, way) for way in sharp(*_sideways)]
    return _m.same(
        after_unread(second, after_unread(first, rho)),
        after_unread(first, after_unread(second, rho)),
    )


@theorem
def looking_away_does_not_undo_a_measurement():
    """A result that nobody reads still turns a superposition into a mixture."""
    rho = _mixed.pure(_sideways[0])
    unread = after_unread(_upright, rho)
    return _m.same(unread, _m.identity(2) / 2) and _mixed.purity(unread) < _mixed.purity(rho)


@theorem
def spins_obey_the_uncertainty_principle():
    """Upright, the two sideways parts meet the limit exactly. In between they stay above it."""
    x, y, z = _m.pauli

    # X, Y and Z are the Pauli matrices: the spin along three axes. The tilted
    # state has an arrow of length 1 that lies along none of them.
    up, tilted = _mixed.pure(_up), _mixed.from_arrow(exact("1/3"), exact("2/3"), exact("2/3"))
    product = spread_squared(x, up) * spread_squared(y, up)
    return (
        product == 1
        and no_two_sharp(x, y, up)
        and all(no_two_sharp(a, b, tilted) for a, b in ((x, y), (y, z), (z, x)))
        and spread_squared(z, up) == 0
    )


@theorem
def a_matrix_that_is_no_state_would_break_the_principle():
    """Its arrow is longer than 1, which is why nature has no such state.

    The law refuses it. Worked by hand, the spreads of x and y multiply to 1, less than the 9/4 that
    the principle asks of a state with this arrow.
    """
    x, y, z = _m.pauli_x, _m.pauli_y, _m.pauli_z
    odd = _mixed.from_arrow(0, 0, exact("3/2"))
    return (
        not no_two_sharp.applies(x, y, odd)
        and spread_squared(x, odd) * spread_squared(y, odd) < _mixed.average(z, odd) ** 2
    )


@theorem
def a_measurement_may_have_more_results_than_states():
    """Three results for one spin, along axes a third of a turn apart, each with a weight of 2/3.

    No sharp measurement has three results here. This one is sharp on something larger: the three
    rows are one unitary matrix with a column covered up (Naimark).
    """
    # Each result is a spin state, scaled so that the three effects add up to 1.
    weight = _m.root(2 / 3)
    ways = [_mixed.pure(_spin_along(k / 3)) * weight for k in range(3)]
    rho = _mixed.pure(_spin_along(exact(0)))

    # One row for each result. A third column makes the three rows one unitary
    # matrix.
    rows = [
        [(_spin_along(k / 3) * weight).rows[0][0], (_spin_along(k / 3) * weight).rows[1][0]]
        for k in range(3)
    ]
    larger = _m.Matrix(
        [*row, _m.root(1 / 3) * sign] for row, sign in zip(rows, (1, -1, 1), strict=True)
    )
    return (
        results_are_complete(ways)
        and not results_are_complete(ways[:2])
        and chances(ways, rho) == [2 / 3, 1 / 6, 1 / 6]
        and _m.unitary(larger)
    )


@theorem
def a_watched_spin_turns_more_slowly():
    """Left alone it turns over for sure. With 1, 2, 4, ... looks on the way it mostly stays.

    With ever more looks it never turns (Misra and Sudarshan call this the Zeno effect).
    """
    # Half a turn takes a spin from up to down. These are its chances to stay
    # up, with 1 to 16 looks on the way.
    stays = [chance_to_stay(_half, looks) for looks in (1, 2, 4, 8, 16)]
    return (
        stays[:2] == [0, _half**2]
        and all(a < b for a, b in _pairwise(stays))
        and stays[-1] > exact("0.85")
    )


@theorem
def results_need_matrices_and_an_uncertainty_needs_observables_and_a_state():
    """No results, a matrix that cannot be measured, and a non-state are refused, not false."""
    x, y, _ = _m.pauli
    up = _mixed.pure(_up)
    ways = [_m.identity(2) * amplitude(1)]
    return (
        results_are_complete.applies(ways)
        and not results_are_complete.applies([])
        and not results_are_complete.applies([*ways, _m.identity(3) * amplitude(1)])
        and no_two_sharp.applies(x, y, up)
        and not no_two_sharp.applies(x * amplitude(0, 1), y, up)
        and not no_two_sharp.applies(x, y, _m.identity(2) * 2)
        and not no_two_sharp.applies(x, _m.identity(3), up)
    )
