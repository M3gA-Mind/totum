"""Fluorescence and spin crossings as races between fixed rates.

Make rungs with `state(down, glow, other)` and pass them to `ladder`, highest first.
`arrivals` gives the chance of each exit, and `fluorescence_yield` counts photons per
excitation. An excited molecule can step down one rung of the same spin, emit a photon,
decay without a photon, or cross to either of two triplet states. A crossing ends the walk.
The model assumes no excitation from below, no return from a triplet, and constant rates.
Kasha's rule bounds upper-state fluorescence. El-Sayed's rule compares two competing
crossings from the same singlet, with and without a change of orbital type. Foerster
transfer to a nearby acceptor is one more exit, with a rate that falls as the sixth power of
the distance.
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


# Handing the excitation to a neighbour (Foerster 1948). An excited donor can also give its
# energy, without light, to an acceptor whose absorption overlaps the donor's glow. The two
# oscillating dipoles couple as 1/r^3, so the rate goes as 1/r^6: k_T = (1/tau)(R0/r)^6, where
# tau is the donor's lifetime alone and R0, the Foerster radius, is the distance at which
# transfer is as fast as everything else the donor does. It is one more exit in the race above.


def forster_rate(lifetime, forster_radius, distance):
    """The rate of transfer from a donor of `lifetime` to an acceptor `distance` away:
    (1/tau)(R0/r)^6."""
    return (forster_radius / distance) ** 6 / lifetime


def transfer_efficiency(forster_radius, distance):
    """The share of excitations handed over: R0^6 / (R0^6 + r^6)."""
    return forster_radius**6 / (forster_radius**6 + distance**6)


def _two_dyes_apart(efficiency, forster_radius, distance):
    """The Foerster radius and the distance are above zero, and the efficiency is from 0 to 1."""
    return forster_radius > quantity("0 m") and distance > quantity("0 m") and 0 <= efficiency <= 1


@law(
    when=_two_dyes_apart,
    source=(
        "Foerster, Zwischenmolekulare Energiewanderung und Fluoreszenz, Ann. Phys. 437, 55 "
        "(1948), doi:10.1002/andp.19484370105"
    ),
)
def forster_transfer(efficiency, forster_radius, distance):
    """The share of a donor's excitations that pass to an acceptor `distance` away agrees with
    `transfer_efficiency`, R0^6 / (R0^6 + r^6).

    Approximate: the two dyes are point dipoles, so they must be farther apart than their own
    size, which is about a nanometre; R0 holds for one average of their orientations, kappa^2
    = 2/3 when both turn freely, and for one medium. Closer than a nanometre the orbitals
    touch and transfer by exchange takes over (Dexter 1953, doi:10.1063/1.1699044), falling
    off exponentially instead.
    """
    return agrees(efficiency, transfer_efficiency(forster_radius, distance))


@theorem
def half_is_handed_over_at_the_forster_radius_and_little_at_twice_it():
    """At R0 half the excitations pass; at half R0, 64 in 65; at twice R0, 1 in 65. The ruler
    reads only within a factor of two of R0."""
    r0 = quantity("5 nm")
    law = forster_transfer
    return (
        law(exact("1/2"), r0, r0)
        and law(exact("64/65"), r0, r0 / 2)
        and law(exact("1/65"), r0, 2 * r0)
    )


@theorem
def transfer_is_one_more_exit_from_the_donor():
    """A donor that glows at 4e7 per second and loses 6e7 per second otherwise has a lifetime
    of 10 ns. With an acceptor at R0, at half R0, or at twice R0, the transfer rate joins its
    other losses, and the share of its glow that it loses is the efficiency."""
    glow, other = quantity("4e7 s^-1"), quantity("6e7 s^-1")
    lifetime = 1 / (glow + other)
    r0 = quantity("5 nm")
    for distance in (r0, r0 / 2, 2 * r0):
        transfer = forster_rate(lifetime, r0, distance)
        alone = fluorescence_yield(ladder(state(_ZERO, glow, other)))
        paired = fluorescence_yield(ladder(state(_ZERO, glow, other + transfer)))
        if not forster_transfer(1 - paired / alone, r0, distance):
            return False
    return True


@theorem
def dyes_in_the_same_place_are_refused():
    """At zero distance the rate is infinite and the dipoles are not points: out of the law."""
    law = forster_transfer
    r0 = quantity("5 nm")
    return law.applies(exact("1/2"), r0, r0) and not law.applies(1, r0, quantity("0 nm"))


# Handing it over by swapping electrons instead (Dexter 1953). Where the two
# molecules are close enough for their orbitals to overlap, the donor and the
# acceptor can exchange two electrons outright. That needs wavefunction overlap,
# which falls off exponentially, so the rate does too: k = K J exp(-2 R/L),
# with J the normalized overlap of the donor's glow and the acceptor's
# absorption, K an experimental factor, and L the sum of the two van der Waals
# radii. It carries a triplet, which the dipole mechanism cannot, and it is dead
# beyond about a nanometre.
_DEXTER = (
    "Dexter, A Theory of Sensitized Luminescence in Solids, J. Chem. Phys. 21, 836 (1953), "
    "doi:10.1063/1.1699044, as stated in LibreTexts, Physical and Theoretical Chemistry, "
    "Dexter Energy Transfer, the rate constant of exchange energy transfer"
)

# Beyond this the orbitals no longer reach, and the dipole mechanism above is
# the only one left.
exchange_reach = quantity("1 nm")


def dexter_rate(strength, distance, radii):
    """K J exp(-2R/L): the rate of exchange transfer at a separation `distance`.

    `strength` is K J, the experimental factor times the normalized spectral overlap, which
    carries the units of a rate; `radii` is L, the sum of the two van der Waals radii.
    """
    return strength * exp(-2 * distance / radii)


def _orbitals_that_still_touch(rate, strength, distance, radii):
    """The strength and the sum of the radii are above zero, and the separation is above zero and
    no more than a nanometre, where the orbitals still reach.
    """
    return (
        strength > 0 * strength
        and radii > quantity("0 nm")
        and quantity("0 nm") < distance <= exchange_reach
    )


@law(when=_orbitals_that_still_touch, source=_DEXTER)
def exchange_transfer_falls_off_exponentially(rate, strength, distance, radii):
    """Where the orbitals of donor and acceptor overlap, the excitation passes by a swap of two
    electrons at a rate K J exp(-2R/L), falling exponentially with the separation.

    This is the channel that carries a triplet, which `forster_transfer` cannot: a swap needs no
    dipole and conserves the total spin of the pair. Beyond about a nanometre the orbitals no
    longer reach and the rate is refused, because there the dipole mechanism is the one that acts;
    a separation of zero is refused too, as the two molecules cannot be in the same place.
    """
    return agrees(rate, dexter_rate(strength, distance, radii))


@theorem
def the_two_mechanisms_part_company_over_a_few_nanometres():
    """Give a pair a Foerster radius of 5 nm and a sum of radii of 400 picometres, and set the two
    rates equal at 1 nm. By 2 nm the dipole rate has fallen to a 64th but the exchange rate to a
    148th, and by 5 nm the dipole rate is some four powers of ten the larger.

    That is how the two are told apart in practice: not by their size at any one separation, where
    either can be the faster, but by how they fall as the pair is pulled apart.
    """
    radii, lifetime = quantity("400 pm"), quantity("10 ns")
    near = quantity("1 nm")
    strength = forster_rate(lifetime, quantity("5 nm"), near) / exp(-2 * near / radii)
    pairs = [
        (
            forster_rate(lifetime, quantity("5 nm"), r)
            / forster_rate(lifetime, quantity("5 nm"), near),
            dexter_rate(strength, r, radii) / dexter_rate(strength, near, radii),
        )
        for r in (2 * near, 5 * near)
    ]
    dipole_far, exchange_far = pairs[1]
    return (
        all(exchange < dipole for dipole, exchange in pairs)
        and abs(pairs[0][0] - exact("1/64")) < exact("1e-6")
        and abs(1 / pairs[0][1] - 148) < 1
        and dipole_far > 10000 * exchange_far
    )


@theorem
def a_swap_beats_the_donors_other_exits_only_while_the_orbitals_touch():
    """A donor that glows at 4e7 per second and loses 6e7 per second otherwise lives 10 ns. With
    K J of 1e9 per second, an acceptor at 400 picometres, the sum of two carbon-sized radii, takes
    0.58 of its excitations; at twice that separation 0.15, and at a nanometre, the edge of the
    range, 0.063. Half a nanometre of extra room costs the channel most of its share.

    The share is k/(k + 1/tau), the same race `fluorescence_yield` runs, written out here because
    an exponential rate is not one of the exact rates a ladder takes.
    """
    radii, strength = quantity("400 pm"), quantity("1e9 s^-1")
    alone = quantity("4e7 s^-1") + quantity("6e7 s^-1")
    shares = []
    for distance in (radii, 2 * radii, exchange_reach):
        rate = dexter_rate(strength, distance, radii)
        if not exchange_transfer_falls_off_exponentially(rate, strength, distance, radii):
            return False
        shares.append(rate / (rate + alone))
    return (
        abs(shares[0] - exact("0.58")) < exact("0.01")
        and abs(shares[1] - exact("0.15")) < exact("0.01")
        and abs(shares[2] - exact("0.063")) < exact("0.005")
    )


@theorem
def dyes_too_far_apart_to_touch_are_refused():
    """Past a nanometre the orbitals no longer overlap, so there is nothing left to swap and the
    exponential says nothing; the dipole law above is the one that holds there.
    """
    radii, strength = quantity("400 pm"), quantity("1e12 s^-1")
    inside = dexter_rate(strength, radii, radii)
    law = exchange_transfer_falls_off_exponentially
    return (
        law.applies(inside, strength, radii, radii)
        and law(inside, strength, radii, radii)
        and not law.applies(inside, strength, quantity("2 nm"), radii)
        and not law.applies(inside, strength, quantity("0 nm"), radii)
        and forster_transfer.applies(exact("1/2"), quantity("5 nm"), quantity("5 nm"))
    )


# The vibronic lines: how a jump between two electronic states shares its light among the
# vibrations of the molecule.
_FRANCK_CONDON = (
    "Zhang et al., Determining the molecular Huang-Rhys factor via scanning-tunneling-microscopy"
    "-induced luminescence, Phys. Rev. A 109, 042817 (2024), doi:10.1103/PhysRevA.109.042817,"
    " arXiv:2311.04543, eqs. 14 and 15; the same factor is eq. 1 of Wang et al., Phys. Rev. B"
    " 92, 041403 (2015), doi:10.1103/PhysRevB.92.041403"
)
_fc_constants = use("constants")


def _whole(n):
    if isinstance(n, bool) or not isinstance(n, int) or n < 0:
        raise ChemError("the number of quanta must be a whole number from 0")


def _share(s):
    plain = isinstance(s, int | type(exact(1))) or (
        isinstance(s, type(_PER_SECOND)) and s.dimension == (_PER_SECOND / _PER_SECOND).dimension
    )
    if isinstance(s, bool) or not plain or s < 0:
        raise ChemError("the Huang-Rhys factor must be a plain number from 0")


def huang_rhys(displacement, mass, angular_frequency):
    """S = m omega q^2 / (2 hbar): how far the excited state's well sits from the ground's, in
    units of the vibration's zero-point spread (eq. 15). `displacement` is q."""
    for name, value, unit in (
        ("displacement", displacement, "m"),
        ("mass", mass, "kg"),
        ("angular frequency", angular_frequency, "s^-1"),
    ):
        if value.dimension != quantity(f"1 {unit}").dimension:
            raise ChemError(f"the {name} must be a quantity in {unit}")
    if not (mass.value > 0 and angular_frequency.value > 0):
        raise ChemError("the mass and the angular frequency must be above zero")
    return mass * angular_frequency * displacement**2 / (2 * _fc_constants.reduced_planck)


def franck_condon(factor, quanta):
    """|<0|n>|^2 = e^-S S^n / n!: the share of the light in the line that leaves n quanta."""
    _share(factor)
    _whole(quanta)
    ways = 1
    for k in range(2, quanta + 1):
        ways *= k
    return exp(-factor) * factor**quanta / ways


def _cold_and_shifted(share, factor, quanta):
    """The Huang-Rhys factor is a number from 0, and the quanta a whole number from 0.

    The molecule starts with no quanta in the mode, as when it is cold (eq. 14 assumes this),
    and the two wells have the same frequency and differ only by a shift.
    """
    try:
        _share(factor)
        _whole(quanta)
    except ChemError:
        return False
    return True


@law(when=_cold_and_shifted, source=_FRANCK_CONDON)
def franck_condon_factor(share, factor, quanta):
    """From the lowest level, the line that leaves n quanta carries e^-S S^n / n! of the light.

    The vibration is harmonic and has the same frequency in both electronic states, whose wells
    are shifted by q; S is the Huang-Rhys factor. The shares make a Poisson spread: they add
    to 1, their mean is S, and each line is S / n times the one before. The line at n quanta
    sits n hbar omega from the zero-phonon line, below it in emission and above in absorption.
    """
    return agrees(share, franck_condon(factor, quanta))


@theorem
def the_vibronic_shares_add_to_one_and_average_s_quanta():
    """For S = 5/2 the shares of the lines with 0 to 40 quanta add to 1, and their mean number
    of quanta is 5/2, both within 1e-12. Each line is S / n times the one before, so the
    brightest is at n = 2, below S. With S = 0 the whole light is in the zero-phonon line."""
    s = exact("5/2")
    shares = [franck_condon(s, n) for n in range(41)]
    total = sum(shares)
    mean = sum(n * x for n, x in enumerate(shares))
    steps = all(agrees(shares[n], shares[n - 1] * s / n) for n in range(1, 8))
    brightest = shares[2] > shares[1] and shares[2] > shares[3]
    return (
        abs(total - 1) < exact("1e-12")
        and abs(mean - s) < exact("1e-12")
        and steps
        and brightest
        and franck_condon(0, 0) == 1
        and franck_condon(0, 3) == 0
        and franck_condon_factor(shares[2], s, 2)
        and not franck_condon_factor(shares[3], s, 2)
        and not franck_condon_factor.applies(shares[2], -s, 2)
        and not franck_condon_factor.applies(shares[2], s, exact("1/2"))
    )


@theorem
def a_shift_of_one_zero_point_spread_gives_s_of_one_half():
    """The zero-point spread of a mode is sqrt(hbar / (m omega)). A shift of exactly that much
    gives S = 1/2 (eq. 15), and twice as far gives S = 2: S grows as the square of the shift.
    For a C=C stretch, 1600 per cm with a reduced mass of 6 Da, the spread is 5.9 pm."""
    mass = quantity("6 Da")
    omega = 2 * pi * _fc_constants.speed_of_light * quantity("1600 cm^-1")
    spread = sqrt(_fc_constants.reduced_planck / (mass * omega))
    return (
        agrees(huang_rhys(spread, mass, omega), exact("1/2"))
        and agrees(huang_rhys(2 * spread, mass, omega), 2)
        and quantity("5.8 pm") < spread < quantity("6.0 pm")
    )
