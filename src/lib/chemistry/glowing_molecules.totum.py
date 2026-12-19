"""Fluorescence and spin crossings as races between fixed rates.

Make rungs with `state(down, glow, other)` and pass them to `ladder`, highest first.
`arrivals` gives the chance of each exit, and `fluorescence_yield` counts photons per
excitation. An excited molecule can step down one rung of the same spin, emit a photon,
decay without a photon, or cross to either of two triplet states. A crossing ends the walk.
The model assumes no excitation from below, no return from a triplet, and constant rates.
Kasha's rule bounds upper-state fluorescence. El-Sayed's rule compares two competing
crossings from the same singlet, with and without a change of orbital type.
"""

from bisect import bisect_right as _bisect_right
from itertools import accumulate as _accumulate

from totum import *

_dice = use("simulation")
_PER_SECOND = quantity("1 s^-1")
_ZERO = 0 * _PER_SECOND
_EXITS = ("photon", "loss", "changed triplet", "same triplet")


def state(down, glow, other, changed=_ZERO, same=_ZERO):
    """Rates per second to the next rung, light, other loss, and two triplet arrivals.

    Omit a triplet rate when that exit is absent. The two triplet states differ in whether
    their orbital type changes from the singlet's, for example nπ* to ππ* versus nπ* to nπ*.
    Each rate is exact and nonnegative, and at least one rate is positive.
    """
    rates = (down, glow, other, changed, same)
    for rate in rates:
        if (
            not isinstance(rate, Quantity)
            or rate.dimension != _PER_SECOND.dimension
            or rate.error
            or rate.measured
        ):
            raise ChemError("each rate must be an exact quantity in s^-1")
        if rate < _ZERO:
            raise ChemError("a rate cannot be negative")
    if sum(rates, _ZERO) == _ZERO:
        raise ChemError("a rung must have a positive total rate")
    return rates


def ladder(*rungs):
    """A nonempty tuple of excited states, highest first, with a step down from each upper rung."""
    if not rungs:
        raise ChemError("give a ladder at least one rung")
    for rung in rungs:
        if not isinstance(rung, tuple) or len(rung) != 5:
            raise ChemError("give each rung as made by state(down, glow, other)")
        state(*rung)
    if any(rung[0] == _ZERO for rung in rungs[:-1]) or rungs[-1][0] != _ZERO:
        raise ChemError("give every upper rung a positive rate down and the lowest zero")
    return rungs


def _checked(rungs, start):
    """Check the ladder and return its numbers in inverse seconds."""
    if not isinstance(rungs, tuple):
        raise ChemError("give a tuple made by ladder")
    ladder(*rungs)
    if type(start) is not int or not 0 <= start < len(rungs):
        raise ChemError("start must be a rung index in the ladder, with 0 the highest")
    return tuple(tuple(rate.value for rate in rung) for rung in rungs)


def arrivals(rungs, start=0):
    """Exact probabilities keyed by (rung index, exit), from any initial rung.

    Exit names are photon, loss, changed triplet and same triplet. The jump chain divides
    each rate by the total rate out of the rung. Markov absorption checks the first-step
    equations for every exit, including exits that cannot be reached from the start.
    """
    rates = _checked(rungs, start)
    count = len(rates)
    size = count * (1 + len(_EXITS))
    rows = [[0] * size for _ in range(size)]
    for i, (down, *exits) in enumerate(rates):
        total = down + sum(exits)
        if down:
            rows[i][i + 1] = down / total
        for j, rate in enumerate(exits):
            rows[i][count + i * len(_EXITS) + j] = rate / total
    for i in range(count, size):
        rows[i][i] = 1
    chain = markov_chain(rows)
    return {
        (i, kind): chain.absorption([count + i * len(_EXITS) + j])[start]
        for i in range(count)
        for j, kind in enumerate(_EXITS)
    }


def fluorescence_yield(rungs, start=0):
    """Photons per excitation, summed over all emitting rungs."""
    return sum(chance for (_, kind), chance in arrivals(rungs, start).items() if kind == "photon")


def _refuses(call, words):
    """Whether a call raises a ChemError containing the given text."""
    try:
        call()
    except ChemError as problem:
        return words in str(problem)
    return False


def _kasha_range(rungs):
    """The lowest rung has positive fluorescence yield. Over upper rungs, total exit rate
    divided by downward rate sums to at most 1/2, and photon rate divided by downward rate
    sums to at most 1/200 of the lowest rung's fluorescence yield.
    """
    if _refuses(lambda: _checked(rungs, 0), ""):
        return False
    rates = _checked(rungs, 0)
    base = rates[-1][1] / sum(rates[-1])
    loss = sum(sum(rung[1:]) / rung[0] for rung in rates[:-1])
    glow = sum(rung[1] / rung[0] for rung in rates[:-1])
    return base > 0 and 2 * loss <= 1 and 200 * glow <= base


@law(when=_kasha_range)
def kasha_rule(rungs):
    """At least 99% of fluorescence comes from the lowest rung, from every initial rung.

    The lowest rung must glow. Over the upper rungs, the sum of exit-to-down rate ratios
    must be at most 1/2 and the sum of photon-to-down rate ratios at most 1/200 of the
    lowest rung's fluorescence yield. Exit rates include spin crossings and dark losses.
    """
    for start in range(len(rungs)):
        photons = [chance for (_, kind), chance in arrivals(rungs, start).items() if kind == "photon"]
        if 100 * photons[-1] < 99 * sum(photons):
            return False
    return True


def _el_sayed_range(rungs, rung):
    """The indicated singlet rung has a positive same-orbital triplet crossing rate and its
    orbital-changing triplet crossing rate is at least ten times as large.
    """
    if _refuses(lambda: _checked(rungs, rung), ""):
        return False
    _, _, _, changed, same = rungs[rung]
    return same > _ZERO and changed >= 10 * same


@law(when=_el_sayed_range)
def el_sayed_rule(rungs, rung):
    """At least 10/11 of crossings out of the indicated singlet change orbital type.

    The two exits compete from the same singlet, with a positive same-orbital rate and
    an orbital-changing rate at least ten times as large. The share holds when starting
    on that rung or any higher rung, conditional on crossing from that rung. The rate
    contrast is an empirical premise supplied by the caller.
    """
    for start in range(rung + 1):
        probabilities = arrivals(rungs, start)
        changed = probabilities[rung, "changed triplet"]
        same = probabilities[rung, "same triplet"]
        if changed < 10 * same:
            return False
    return True


@theorem
def first_step_determines_every_arrival_probability():
    """The symbolic first-step equation gives a unique probability at each rung.

    Begin at the bottom with continuation zero. For a given terminal outcome, its direct
    exit rate is zero at all other rungs. Working upwards gives the unique solution for any
    finite ladder and any target. Multiplication by the positive total rate turns the
    Markov equation into the balance used here.
    """
    total = unknown("total rate", above=0)
    down = unknown("downward rate")
    direct = unknown("direct rate")
    below = unknown("probability below")
    probability = (direct + down * below) / total
    return show(total * probability == direct + down * below)


@theorem
def one_step_preserves_kashas_bounds():
    """The first-step bounds compose from the bottom to every starting rung.

    At the bottom the failure to arrive and upper yield are zero. At a new rung, the
    failure probability is the chance of an exit here plus the chance of stepping down
    and failing below. Upper fluorescence follows the same recurrence with photon exits.
    """
    down = unknown("step probability")
    here, below = unknown("exit probability here"), unknown("exit probability below")
    with given(down >= 0, down <= 1, below >= 0):
        return show(here + down * below <= here + below)


@theorem
def a_step_exit_is_bounded_by_its_rate_over_the_downward_rate():
    """Use rate ratios as budgets for either an individual channel or all exits."""
    down = unknown("downward rate", above=0)
    exits, channel = unknown("total exit rate"), unknown("channel rate")
    with given(exits >= 0, channel >= 0):
        return show(channel / (down + exits) <= channel / down)


@theorem
def kashas_budgets_give_the_glow_share():
    """The two budgets imply the bottom contributes at least 99% of the photons."""
    survival, base, upper = unknown("reach bottom"), unknown("bottom yield"), unknown("upper yield")
    with given(survival >= exact("1/2"), base > 0, base >= 200 * upper, upper >= 0):
        return show(
            survival * base >= 99 * upper,
            using=[(survival - exact("1/2")) * base >= 0, base / 2 >= 99 * upper],
        )


@theorem
def the_same_race_and_all_earlier_rungs_preserve_the_crossing_ratio():
    """Dividing by a common total, then stepping back over any preceding rung, preserves the ratio."""
    changed, same = unknown("changed orbital rate"), unknown("same orbital rate")
    total = unknown("total rate", above=0)
    factor = unknown("downward probability")
    with given(changed >= 10 * same, factor >= 0):
        return show(changed / total >= 10 * (same / total)) and show(
            factor * changed >= 10 * factor * same
        )


def _follow_molecules(rungs, start):
    """Follow 32000 molecules one event at a time and count the share that emit a photon."""
    rates = _checked(rungs, start)
    ends = [tuple(_accumulate(rung)) for rung in rates]
    dice = _dice.Dice(7)
    photons = 0
    for _ in range(32000):
        place = start
        while True:
            limits = ends[place]
            event = _bisect_right(limits, dice.share() * limits[-1])
            if event != 0:
                photons += int(event == 1)
                break
            place += 1
    return exact(photons) / 32000


def _bright_enough(rungs, start):
    """The fluorescence yield from the initial rung is at least 1/3."""
    return not _refuses(lambda: _checked(rungs, start), "") and 3 * fluorescence_yield(rungs, start) >= 1


def _assumed_rung(down, glow, loss, changed=0, same=0):
    """Make an illustrative rung with assumed rates in inverse seconds."""
    return state(*(x * _PER_SECOND for x in (down, glow, loss, changed, same)))


_quick = ladder(_assumed_rung(1000, 1, 5), _assumed_rung(0, 3, 2, 20, 2))
_bright = ladder(
    _assumed_rung(1000, 1, 5), _assumed_rung(400, 10, 5), _assumed_rung(0, 7, 3, 1, 1)
)
_leaky = ladder(_assumed_rung(4, 3, 1), _assumed_rung(0, 1, 19, 1, 2))


@reduction(of=_follow_molecules, when=_bright_enough, tried=[(_bright, 0), (_leaky, 0)], within=exact("0.03"))
def yield_instead_of_following(rungs, start):
    """The exact Markov yield agrees with the event count to 3% in the trial ladders.

    Use the event count for comparison at yields of at least 1/3, where independent draws
    would have a relative standard error of at most sqrt(2/32000), about 0.8%.
    """
    return fluorescence_yield(rungs, start)


@theorem
def rates_inside_and_outside_the_two_rules():
    """Assumed ladders exercise both rules at their rate bounds and beyond them."""
    boundary = ladder(_assumed_rung(400, 1, 199), _assumed_rung(0, 1, 1))
    return (
        kasha_rule(boundary)
        and el_sayed_rule(_quick, 1)
        and _refuses(lambda: kasha_rule(_leaky), "does not cover")
        and _refuses(lambda: el_sayed_rule(_leaky, 1), "does not cover")
        and _refuses(lambda: yield_instead_of_following(_leaky, 1), "does not cover")
    )
