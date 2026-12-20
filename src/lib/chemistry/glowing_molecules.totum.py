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


def _arrival_columns(rates):
    """Solve each exit's absorption column once for all initial states."""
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
        (i, kind): chain.absorption([count + i * len(_EXITS) + j])
        for i in range(count)
        for j, kind in enumerate(_EXITS)
    }


def arrivals(rungs, start=0):
    """Exact probabilities keyed by (rung index, exit), from any initial rung.

    Exit names are photon, loss, changed triplet and same triplet. The jump chain divides
    each rate by the total rate out of the rung. Markov absorption checks the first-step
    equations for every exit, including exits that cannot be reached from the start.
    """
    rates = _checked(rungs, start)
    return {exit: chances[start] for exit, chances in _arrival_columns(rates).items()}


def fluorescence_yield(rungs, start=0):
    """Photons per excitation, summed over all emitting rungs."""
    return _exit_yield(rungs, start, "photon")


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
    try:
        rates = _checked(rungs, 0)
    except ChemError:
        return False
    base = rates[-1][1] / sum(rates[-1])
    loss = sum(sum(rung[1:]) / rung[0] for rung in rates[:-1])
    glow = sum(rung[1] / rung[0] for rung in rates[:-1])
    return base > 0 and 2 * loss <= 1 and 200 * glow <= base


@law(
    when=_kasha_range,
    source=(
        "Kasha, Discuss. Faraday Soc. 9:14 (1950), doi:10.1039/DF9500900014; Wikipedia, "
        "Kasha's rule, https://en.wikipedia.org/wiki/Kasha%27s_rule, read on 2026-12-20"
    ),
    source=(
        "Kasha, Discuss. Faraday Soc. 9:14 (1950), doi:10.1039/DF9500900014; Wikipedia, "
        "Kasha's rule, https://en.wikipedia.org/wiki/Kasha%27s_rule, read on 2026-12-20"
    ),
)
def kasha_rule(rungs):
    """At least 99% of fluorescence comes from the lowest rung, from every initial rung.

    The lowest rung must glow. Over the upper rungs, the sum of exit-to-down rate ratios
    must be at most 1/2 and the sum of photon-to-down rate ratios at most 1/200 of the
    lowest rung's fluorescence yield. Exit rates include spin crossings and dark losses.
    """
    columns = _arrival_columns(_checked(rungs, 0))
    for start in range(len(rungs)):
        photons = [columns[i, "photon"][start] for i in range(len(rungs))]
        if 100 * photons[-1] < 99 * sum(photons):
            return False
    return True


def _el_sayed_range(rungs, rung):
    """The indicated singlet rung has a positive same-orbital triplet crossing rate and its
    orbital-changing triplet crossing rate is at least ten times as large.
    """
    try:
        _, _, _, changed, same = _checked(rungs, rung)[rung]
    except ChemError:
        return False
    return same > 0 and changed >= 10 * same


@law(
    when=_el_sayed_range,
    source=(
        "El-Sayed, J. Chem. Phys. 38:2834 (1963), doi:10.1063/1.1733610; Wikipedia, "
        "El-Sayed rule (Mostafa El-Sayed), https://en.wikipedia.org/wiki/El-Sayed_rule, "
        "read on 2026-12-20"
    ),
    source=(
        "El-Sayed, J. Chem. Phys. 38:2834 (1963), doi:10.1063/1.1733610; Wikipedia, "
        "El-Sayed rule (Mostafa El-Sayed), https://en.wikipedia.org/wiki/El-Sayed_rule, "
        "read on 2026-12-20"
    ),
)
def el_sayed_rule(rungs, rung):
    """At least 10/11 of crossings out of the indicated singlet change orbital type.

    The two exits compete from the same singlet, with a positive same-orbital rate and
    an orbital-changing rate at least ten times as large. The share holds when starting
    on that rung or any higher rung, conditional on crossing from that rung. The rate
    contrast is an empirical premise supplied by the caller.
    """
    columns = _arrival_columns(_checked(rungs, rung))
    changed, same = columns[rung, "changed triplet"], columns[rung, "same triplet"]
    return all(same[i] > 0 and changed[i] >= 10 * same[i] for i in range(rung + 1))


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
    """Dividing by a common total or stepping back a rung preserves the crossing ratio."""
    changed, same = unknown("changed orbital rate"), unknown("same orbital rate")
    total = unknown("total rate", above=0)
    factor = unknown("downward probability")
    with given(changed >= 10 * same, factor > 0, same > 0):
        return (
            show(same / total > 0)
            and show(changed / total >= 10 * (same / total))
            and show(factor * same > 0)
            and show(factor * changed >= 10 * factor * same)
        )


def _follow_molecules(rungs, start, kind):
    """Follow 32000 molecules one event at a time and count exits of the chosen kind."""
    rates = _checked(rungs, start)
    ends = [tuple(_accumulate(rung)) for rung in rates]
    dice = _dice.Dice(7)
    chosen = 1 + _EXITS.index(kind)
    count = 0
    for _ in range(32000):
        place = start
        while True:
            limits = ends[place]
            event = _bisect_right(limits, dice.share() * limits[-1])
            if event != 0:
                count += int(event == chosen)
                break
            place += 1
    return exact(count) / 32000


def _exit_yield(rungs, start, kind):
    """Sum the probabilities of all exits of one kind."""
    return sum(chance for (_, exit), chance in arrivals(rungs, start).items() if exit == kind)


def _often_enough(rungs, start, kind):
    """The chosen exit kind has yield at least 1/3, in a ladder of at most 100 rungs."""
    return (
        kind in _EXITS
        and not _refuses(lambda: _checked(rungs, start), "")
        and len(rungs) <= 100
        and 3 * _exit_yield(rungs, start, kind) >= 1
    )


def _assumed_rung(down, glow, loss, changed=0, same=0):
    """Make an illustrative rung with assumed rates in inverse seconds."""
    return state(*(x * _PER_SECOND for x in (down, glow, loss, changed, same)))


_quick = ladder(_assumed_rung(1000, 1, 5), _assumed_rung(0, 3, 2, 20, 2))
_bright = ladder(_assumed_rung(1000, 1, 5), _assumed_rung(400, 10, 5), _assumed_rung(0, 7, 3, 1, 1))
_leaky = ladder(_assumed_rung(4, 3, 1), _assumed_rung(0, 1, 19, 1, 2))


@reduction(
    of=_follow_molecules,
    when=_often_enough,
    tried=[(_bright, 0, "photon"), (_leaky, 0, "photon"), (_quick, 0, "changed triplet")],
    within=exact("0.03"),
)
def yield_instead_of_following(rungs, start, kind):
    """The exact Markov yield agrees with the event count to 3% in the trial ladders.

    Use the event count for comparison at yields of at least 1/3, where independent draws
    would have a relative standard error of at most sqrt(2/32000), about 0.8%. At most four
    interior cuts of the dice's 32-bit grid per move and at most 100 moves contribute less
    than 400 / 2**32 absolute probability error.
    """
    return _exit_yield(rungs, start, kind)


@theorem
def rates_inside_and_outside_the_two_rules():
    """Assumed ladders exercise both rules at their rate bounds and beyond them."""
    boundary = ladder(_assumed_rung(400, 1, 199), _assumed_rung(0, 1, 1))
    return (
        kasha_rule(boundary)
        and el_sayed_rule(_quick, 1)
        and _refuses(lambda: kasha_rule(_leaky), "does not cover")
        and _refuses(lambda: el_sayed_rule(_leaky, 1), "does not cover")
        and _refuses(lambda: yield_instead_of_following(_leaky, 1, "photon"), "does not cover")
    )


_benzazulene = source(
    "awuku-benzazulene-2021",
    "Awuku et al., Photophysics and spectroscopy of 1,2-benzazulene",
    year=2021,
    url="https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/28555d85-820b-4ea2-a776-252b4832c308/content",
)
benzazulene_s2_yield = measured("2.0(1)e-3", _benzazulene, sample="Table 2, toluene, 405 nm")
_benzazulene_thesis = source(
    "awuku-benzazulene-thesis-2022",
    "Awuku, The spectroscopy and the photophysics of 1,2-benzazulene, a derivative of azulene",
    year=2022,
    url="https://harvest.usask.ca/items/14dad1b3-ed76-4bb4-a217-53e4f8ebdb21",
)
# The article's Table 2 gives 66 ps. Awuku's thesis, Table 4, gives the spread as 2 ps.
benzazulene_s2_life = measured("66(2) ps", _benzazulene_thesis, sample="Table 4, toluene")
# The paper gives an estimated upper limit on S1 fluorescence, following Table 2.
benzazulene_s1_yield_limit = exact("3e-7")


@theorem
def measured_benzazulene_upper_glow_excludes_kashas_range():
    """1,2-Benzazulene in toluene emits much more from S2 than S1.

    Even if every excitation reached S1 and it glowed at the published upper limit, S1
    would account for less than 1% of the photons. Thus any ladder matching these
    observations lies outside the range. The paper derives its S2 rates from the yield
    and lifetime, so the yield is used directly and those rates are excluded as inputs.
    """
    return benzazulene_s1_yield_limit * 99 < benzazulene_s2_yield


_pyrene = source(
    "majumdar-pyrene-2025",
    "Majumdar et al., Mechanism of the Non-Kasha Fluorescence in Pyrene",
    year=2025,
    url="https://www.osti.gov/pages/servlets/purl/2569984",
)
# The paper quotes these two separate experiments. For the comparison only, assume one
# last digit of standard uncertainty where the quoted lifetimes omit uncertainties.
pyrene_s2_life = measured("85(1) fs", _pyrene, sample="Borrego-Varillas et al., methanol")
pyrene_s1_life = measured("354(1) ns", _pyrene, sample="Crawford et al., degassed solvent")


@theorem
def pyrene_upper_state_empties_faster_than_benzazulenes():
    """Measured lifetimes distinguish total decay rates from photon rates.

    Pyrene S2 empties over 600 times faster than benzazulene S2, and millions of times
    faster than pyrene S1 in the cited measurements. These are lifetime comparisons
    across experiments. They supply no upper-state photon branching ratio for pyrene.
    """
    pyrene_upper = 1 / pyrene_s2_life
    return pyrene_upper > 600 / benzazulene_s2_life and pyrene_upper > 3_000_000 / pyrene_s1_life


# NBS SP 260-64, p. 51 and Fig. 7, relative photon yield in 0.05 mol/L H2SO4.
# https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nbsspecialpublication260-64.pdf
# Each yield is within 5% of the common reference over 224 to 390 nm, so two yields
# can differ by up to (1 + 0.05) / (1 - 0.05). This is a reported band.
quinine_relative_yield_band = (exact("0.95"), exact("1.05"))

_dye = source(
    "yushchenko-rndi-2015",
    "Yushchenko et al., Ultrafast Intersystem-Crossing Dynamics and Breakdown of the "
    "Kasha-Vavilov's Rule of Naphthalenediimides",
    year=2015,
    url="https://archive-ouverte.unige.ch/unige:74041",
)
# Fig. 1 and its text give rounded values without errors. Assume a last digit of standard
# uncertainty for these two measurements. The sub-200 fs observation is an upper limit.
dye_yield_drop = measured("1.9(1)", _dye, sample="rNDI in acetonitrile, S1 over S2 excitation")
dye_s1_life = measured("5.5(1) ns", _dye, sample="rNDI in acetonitrile, 375 and 470 nm")
dye_s2_life_limit = quantity("200 fs")


@theorem
def quinine_and_the_red_dye_have_different_excitation_dependence():
    """The quinine yield band allows much less change than is observed for rNDI.

    This tests the excitation dependence of the yield (Vavilov's observation), which
    concerns how much light comes out. The dye has the same measured S1 lifetime at both
    pump wavelengths and its S2 decays within the instrument response. The study identifies
    a competing spin crossing but does not resolve a pair of crossing rates from one singlet.
    """
    least, most = quinine_relative_yield_band
    return dye_yield_drop > most / least and 1 / dye_s2_life_limit > 20_000 / dye_s1_life


# The two triplet rates in _quick are assumptions. In the xanthone literature, the
# pair quoted by Alías-Rodríguez et al. (doi:10.1021/jacs.1c07039) comes from calculations
# by Rai-Constapel et al. (doi:10.1021/jp401755j). The thioxanthone study
# doi:10.1039/C5CP06849E compares transient spectra with computed channel rates.
# Neither supplies two measured competing orbital-specific rates from the same singlet.
