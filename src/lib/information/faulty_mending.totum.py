"""Mending when the mending goes wrong: faulty readings, rounds, and how large a code must be.

`error_correction` mends a qubit if the checks are read without a mistake. A real machine reads
them with gates and measurements that fail too. One wrong reading looks like an error that is not
there, and mending it would put an error in. So the checks are read again and again, and a decoder
looks at all the readings together: where they changed, in space and in time.

This program does that for the simplest code with checks, `three_copies` and its longer kin: `d`
qubits in a line, the Z checks between neighbours, which mend flips. It sums over every fault, as
exact fractions, and says how often the stored bit is lost. For bit and phase faults with wrong
check readings on general stabilizer codes, see `fault_tolerant_surface_code`. Three models
are summed:

- `phenomenological_fail`: each qubit flips with chance `p` in each round, and each reading of a
  check is wrong with chance `q`. The decoder is the best there is: for what was read, it takes
  the way that the stored bit is more likely to have gone.
- `circuit_fail`: the same, but the checks are read as a circuit. A helper qubit is made, two
  controlled flips copy what two neighbours say onto it, and it is measured. Each of those four
  steps fails with chance `p`, and a failed controlled flip may flip either qubit, or both.
- `mended_each_round_fail`: the decoder that looks at one round at a time, and mends at once what
  that round says. With faulty readings, this is what the bigger codes do worse.

Every round is followed by one more look at all qubits with no fault, which is how a bit is read at
the end. For certified finite-size crossings of loss curves, see `code_thresholds`.
The sizing functions also accept a supplied threshold, as in the example that reproduces
Fowler's circuit fit. A crossing used in that form gives a sizing estimate for the model
it came from, with its own prefactor.
"""

from fractions import Fraction as _Fraction
from functools import cache as _cache
from itertools import pairwise as _pairwise
from itertools import product as _product

use("sources")

_mending = use("error_correction")

# The sources of the numbers that are quoted. None of them is computed here.
_DENNIS = (
    "Dennis, Kitaev, Landahl and Preskill, J. Math. Phys. 43, 4452 (2002), arXiv:quant-ph/0110143"
)
_FOWLER = (
    "Fowler, Mariantoni, Martinis and Cleland, Phys. Rev. A 86, 032324 (2012), arXiv:1208.0928"
)

# The most that is summed: what the readings of every round can say takes this many bits.
_MOST_READINGS = 16


def _is_whole(number):
    """A whole number. Python counts `True` as 1 and `False` as 0, and they are not numbers here."""
    return isinstance(number, int) and not isinstance(number, bool)


def _is_a_chance(chance):
    """A chance is an exact number from 0 to 1/2, as a fault is less likely than not."""
    number = _is_whole(chance) or isinstance(chance, _Fraction)
    return number and 0 <= chance <= _Fraction(1, 2)


def _is_a_line(qubits, rounds):
    """The code has 3, 5, or 7 qubits in a line, and there are 1 or more rounds."""
    return _is_whole(qubits) and _is_whole(rounds) and qubits in (3, 5, 7) and rounds >= 1


def _fits_all_readings(qubits, rounds, *chances):
    """A line of 3, 5, or 7 qubits has at most 16 readings in all, and each chance is 0 to 1/2."""
    return (
        _is_a_line(qubits, rounds)
        and (qubits - 1) * rounds <= _MOST_READINGS
        and all(_is_a_chance(chance) for chance in chances)
    )


def _fits_a_chain(qubits, rounds, *chances):
    """A line of 3, 5, or 7 qubits is followed for 1 to 12 rounds, and each chance is 0 to 1/2."""
    return _is_a_line(qubits, rounds) and rounds <= 12 and all(_is_a_chance(c) for c in chances)


# What the readings of the checks are, and the best guess.


def _syndrome(error, qubits):
    """Which neighbours of a line differ: bit j says whether qubits j and j + 1 do."""
    return (error ^ (error >> 1)) & ((1 << (qubits - 1)) - 1)


def _lost(chances_of_each):
    """The chance that the best guess is wrong, if the stored bit went either of two ways.

    `chances_of_each` has, for each thing that was read, the chances (with whole numbers) of the
    two ways. Always taking the likelier way wrong less often than any other guess could.
    """
    return sum(min(pair) for pair in chances_of_each)


def _counts_of(chance):
    """A chance as two whole numbers: that of a fault, and that of none, both over one number."""
    return chance.numerator, chance.denominator - chance.numerator, chance.denominator


# The sum, by following all the faults that can have happened at once.


@_cache
def _by_following(qubits, rounds, p, q, /):
    """Follow every way that the line can have gone, with whole-number weights, and add the loss."""
    faulty_p, fine_p, over_p = _counts_of(_Fraction(p))
    faulty_q, fine_q, over_q = _counts_of(_Fraction(q))

    # A way is the error that is on the qubits and what was read in each round,
    # as one number. Its weight is how often it goes this way, over a common number.
    ways = {(0, 0): 1}
    for _ in range(rounds):
        for place in range(qubits):
            ways = _split(ways, 1 << place, faulty_p, fine_p)
        for place in range(qubits - 1):
            ways = _read(ways, qubits, place, faulty_q, fine_q)

    # What the decoder is shown: the readings, and the checks that a last look at all qubits gives.
    # The error on the qubit 0 says which of the two errors that look alike it was.
    seen = {}
    for (error, readings), weight in ways.items():
        pair = seen.setdefault((readings, _syndrome(error, qubits)), [0, 0])
        pair[error & 1] += weight
    return _lost(seen.values()) / (over_p ** (qubits * rounds) * over_q ** ((qubits - 1) * rounds))


def _split(ways, mask, faulty, fine):
    """Every way, once with the qubits of `mask` flipped, and once without."""
    after = {}
    for (error, readings), weight in ways.items():
        for key, more in (((error ^ mask, readings), faulty), ((error, readings), fine)):
            if more:
                after[key] = after.get(key, 0) + weight * more
    return after


def _read(ways, qubits, place, faulty, fine):
    """Read one check, wrong with the chance that `faulty` gives: the reading joins the history."""
    after = {}
    for (error, readings), weight in ways.items():
        truth = ((error >> place) ^ (error >> (place + 1))) & 1
        for wrong, more in ((1, faulty), (0, fine)):
            if more:
                key = (error, (readings << 1) | (truth ^ wrong))
                after[key] = after.get(key, 0) + weight * more
    return after


def _by_listing(qubits, rounds, p, q):
    """List every one of the faults on the qubits and the readings, and add up the loss.

    A fault is a flip of a qubit before a round, or a wrong reading of a check in that round. Each
    way that they can all be is run through the line on its own, and shares nothing with the
    following above but the rule that the likelier way is taken.
    """
    faulty_p, fine_p, over_p = _counts_of(_Fraction(p))
    faulty_q, fine_q, over_q = _counts_of(_Fraction(q))
    seen = {}
    for faults in _product(_product(range(1 << qubits), range(1 << (qubits - 1))), repeat=rounds):
        bits = [0] * qubits
        history = []
        weight = 1
        for flips, wrong in faults:
            weight *= faulty_p ** bin(flips).count("1") * fine_p ** (qubits - bin(flips).count("1"))
            weight *= faulty_q ** bin(wrong).count("1") * fine_q ** (
                qubits - 1 - bin(wrong).count("1")
            )
            bits = [b ^ ((flips >> k) & 1) for k, b in enumerate(bits)]
            history.append(
                tuple(bits[k] ^ bits[k + 1] ^ ((wrong >> k) & 1) for k in range(qubits - 1))
            )
        last = tuple(bits[k] ^ bits[k + 1] for k in range(qubits - 1))
        pair = seen.setdefault((tuple(history), last), [0, 0])
        pair[bits[0]] += weight
    return _lost(seen.values()) / (over_p ** (qubits * rounds) * over_q ** ((qubits - 1) * rounds))


@reduction(
    of=_by_listing,
    when=_fits_all_readings,
    tried=[
        (3, 1, exact("1/10"), exact("1/10")),
        (3, 2, exact("1/20"), exact("1/5")),
        (3, 3, exact("1/100"), exact("1/100")),
        (5, 1, exact("1/10"), exact("3/10")),
    ],
    within=0,
)
def phenomenological_fail(qubits, rounds, p, q):
    """The chance that a line of qubits loses its bit, if every flip and every reading can fail.

    Each of the `qubits` flips with the chance `p` before each of the `rounds`, and each of the
    `qubits - 1` checks is read wrongly with the chance `q`. The decoder is shown all readings and
    takes the likelier way the bit went, which no decoder can beat. Then the qubits are looked at
    once more, without a fault.

    This is the "phenomenological" model of Dennis and others, not a circuit. It is exact, and it
    follows the readings of every round at once, so it is limited to 16 readings in all.
    """
    return _by_following(qubits, rounds, _Fraction(p), _Fraction(q))


# The same, if the checks are read by a circuit.


def _circuit_places(qubits):
    """The places that can fail, round by round: a wait for each qubit, then each check."""
    places = ["wait"] * qubits
    for _ in range(qubits - 1):
        places += ["prepare", "copy", "copy", "measure"]
    return places


@_cache
def _by_following_the_circuit(qubits, rounds, p, /):
    """Follow the circuit gate by gate, over every fault, with whole-number weights."""
    faulty, fine, over = _counts_of(_Fraction(p))

    # Every place has the weight 3 fine, or 3 faulty, so that the three faults of a controlled
    # flip (on the helper, on the qubit, on both) have one share of the faulty weight each.
    ways = {(0, 0, 0): 1}
    for _ in range(rounds):
        for place in range(qubits):
            ways = _after_fault(ways, [(0, 0, 3 * fine), (1 << place, 0, 3 * faulty)])
        for place in range(qubits - 1):
            # The helper is made at 0, which fails by being made at 1.
            ways = _after_fault(ways, [(0, 0, 3 * fine), (0, 1, 3 * faulty)])
            for qubit in (place, place + 1):
                ways = _after_copy(ways, qubit, faulty, 3 * fine)
            # The helper is measured, and its reading may be wrong. It joins the history.
            ways = _after_measuring(ways, 3 * faulty, 3 * fine)
    seen = {}
    for (error, readings, _), weight in ways.items():
        pair = seen.setdefault((readings, _syndrome(error, qubits)), [0, 0])
        pair[error & 1] += weight
    places = len(_circuit_places(qubits)) * rounds
    return _lost(seen.values()) / (3 * over) ** places


def _after_fault(ways, options):
    """Every way, once for each option: a flip of qubits, a flip of the helper, a weight."""
    after = {}
    for (error, readings, helper), weight in ways.items():
        for flip_qubits, flip_helper, share in options:
            if share:
                key = (error ^ flip_qubits, readings, helper ^ flip_helper)
                after[key] = after.get(key, 0) + weight * share
    return after


def _after_copy(ways, qubit, faulty, fine):
    """A controlled flip: the helper learns the qubit. Then it fails: no, helper, qubit, both."""
    after = {}
    for (error, readings, helper), weight in ways.items():
        helper ^= (error >> qubit) & 1
        for on_helper, on_qubit, share in (
            (0, 0, fine),
            (1, 0, faulty),
            (0, 1, faulty),
            (1, 1, faulty),
        ):
            if share:
                key = (error ^ (on_qubit << qubit), readings, helper ^ on_helper)
                after[key] = after.get(key, 0) + weight * share
    return after


def _after_measuring(ways, faulty, fine):
    """The helper is read, wrongly with the faulty share, and then thrown away."""
    after = {}
    for (error, readings, helper), weight in ways.items():
        for wrong, share in ((1, faulty), (0, fine)):
            if share:
                key = (error, (readings << 1) | (helper ^ wrong), 0)
                after[key] = after.get(key, 0) + weight * share
    return after


def _by_listing_the_circuit(qubits, rounds, p):
    """List every fault of every step of the circuit, run it through, and add up the loss."""
    faulty, fine, over = _counts_of(_Fraction(p))
    places = _circuit_places(qubits) * rounds
    choices = [range(4) if place == "copy" else range(2) for place in places]
    seen = {}
    for chosen in _product(*choices):
        bits, history, helper, weight = [0] * qubits, [], 0, 1
        for place, choice in zip(places, chosen, strict=True):
            # A copy that fails has one of three faults, which share the weight of a fault.
            weight *= 3 * fine if choice == 0 else faulty if place == "copy" else 3 * faulty
        # The same steps again, now with the faults.
        steps = iter(zip(places, chosen, strict=True))
        for _ in range(rounds):
            for k in range(qubits):
                bits[k] ^= next(steps)[1]
            for k in range(qubits - 1):
                helper = next(steps)[1]
                for target in (k, k + 1):
                    choice = next(steps)[1]
                    helper ^= bits[target] ^ (choice & 1)
                    bits[target] ^= choice >> 1
                history.append(helper ^ next(steps)[1])
        last = tuple(bits[k] ^ bits[k + 1] for k in range(qubits - 1))
        pair = seen.setdefault((tuple(history), last), [0, 0])
        pair[bits[0]] += weight
    return _lost(seen.values()) / (3 * over) ** len(places)


@reduction(
    of=_by_listing_the_circuit,
    when=_fits_all_readings,
    tried=[(3, 1, exact("1/10")), (3, 1, exact("1/3"))],
    within=0,
)
def circuit_fail(qubits, rounds, p):
    """The chance that a line of qubits loses its bit, if every gate and measurement can fail.

    Each check is read with a helper qubit: it is made, two controlled flips copy what two
    neighbours say onto it, and it is measured. Each of the four steps fails with the chance `p`,
    and each qubit waits and fails with `p` in each round. A controlled flip that fails flips the
    helper, the qubit, or both, each with a third of `p`. As above, the best guess is taken and
    the qubits are looked at once more at the end.

    A fault that is no more than one step is then a fault of the circuit, which is more than the
    phenomenological model has: a flip of the qubit in the middle of the readings shows in one
    check and not in the other. The model has bit flips only, and no flip of the helper spreads.
    """
    return _by_following_the_circuit(qubits, rounds, _Fraction(p))


# Mending every round at once.


def _correction_of(readings, qubits):
    """The lighter of the two errors that the readings of one round can mean, as a number."""
    # Qubit 0 is flipped or not, and each reading says whether the next one differs.
    best = None
    for first in (0, 1):
        error = first
        for place in range(qubits - 1):
            error |= (((error >> place) & 1) ^ ((readings >> place) & 1)) << (place + 1)
        if best is None or bin(error).count("1") < bin(best).count("1"):
            best = error
    return best


@_cache
def _by_following_the_mending(qubits, rounds, p, q, /):
    """Follow the error on the qubits through rounds that each mend what was read, exactly."""
    faulty_p, fine_p, over_p = _counts_of(_Fraction(p))
    faulty_q, fine_q, over_q = _counts_of(_Fraction(q))
    mends = [_correction_of(readings, qubits) for readings in range(1 << (qubits - 1))]
    shown = [
        [
            (
                wrong,
                faulty_q ** bin(wrong).count("1") * fine_q ** (qubits - 1 - bin(wrong).count("1")),
            )
            for wrong in range(1 << (qubits - 1))
        ]
    ][0]
    errors = {0: 1}
    for _ in range(rounds):
        for place in range(qubits):
            after = {}
            for error, weight in errors.items():
                for key, more in ((error ^ (1 << place), faulty_p), (error, fine_p)):
                    if more:
                        after[key] = after.get(key, 0) + weight * more
            errors = after
        after = {}
        for error, weight in errors.items():
            for wrong, more in shown:
                if more:
                    key = error ^ mends[_syndrome(error, qubits) ^ wrong]
                    after[key] = after.get(key, 0) + weight * more
        errors = after
    # A last look at all qubits, which takes the majority.
    lost = sum(w for error, w in errors.items() if 2 * bin(error).count("1") > qubits)
    return lost / (over_p ** (qubits * rounds) * over_q ** ((qubits - 1) * rounds))


def _by_listing_the_mending(qubits, rounds, p, q):
    """List every fault, and mend round by round with the lighter error, the way it is said."""
    faulty_p, fine_p, over_p = _counts_of(_Fraction(p))
    faulty_q, fine_q, over_q = _counts_of(_Fraction(q))
    lost = 0
    for faults in _product(_product(range(1 << qubits), range(1 << (qubits - 1))), repeat=rounds):
        bits, weight = [0] * qubits, 1
        for flips, wrong in faults:
            ones, wrongs = bin(flips).count("1"), bin(wrong).count("1")
            weight *= faulty_p**ones * fine_p ** (qubits - ones)
            weight *= faulty_q**wrongs * fine_q ** (qubits - 1 - wrongs)
            bits = [b ^ ((flips >> k) & 1) for k, b in enumerate(bits)]
            read = [bits[k] ^ bits[k + 1] ^ ((wrong >> k) & 1) for k in range(qubits - 1)]
            # Two errors look alike, and are one the complement of the other: mend the lighter.
            guesses = []
            for first in (0, 1):
                guess = [first]
                for said in read:
                    guess.append(guess[-1] ^ said)
                guesses.append(guess)
            lighter = min(guesses, key=sum)
            bits = [b ^ g for b, g in zip(bits, lighter, strict=True)]
        if 2 * sum(bits) > qubits:
            lost += weight
    return _Fraction(lost, over_p ** (qubits * rounds) * over_q ** ((qubits - 1) * rounds))


@reduction(
    of=_by_listing_the_mending,
    when=_fits_a_chain,
    tried=[
        (3, 1, exact("1/10"), exact("1/10")),
        (3, 3, exact("1/50"), exact("1/10")),
        (5, 2, exact("1/20"), exact("1/5")),
    ],
    within=0,
)
def mended_each_round_fail(qubits, rounds, p, q):
    """The chance that a line loses its bit, if each round is mended at once from its own readings.

    The faults are those of `phenomenological_fail`. After each round the lighter of the two errors
    that the readings can mean is flipped back. A wrong reading then puts an error in, and a
    longer line has more checks to be wrong. At the end all qubits are looked at once, and the
    majority is taken. This follows only the error on the qubits, so it is summed for up to 12.
    """
    return _by_following_the_mending(qubits, rounds, _Fraction(p), _Fraction(q))


# How large a code must be.


def an_unprotected_bit_fails(rounds, p):
    """A single qubit that flips with the chance p in each of the rounds, and is read at the end."""
    if not (_is_whole(rounds) and rounds >= 0):
        raise ChemError(f"the number of rounds is a whole number from 0 up, not {rounds!r}")
    return (1 - (1 - 2 * _Fraction(p)) ** rounds) / 2


def suppression(qubits, rounds, p, q=None):
    """How many times fewer bits the next line loses: the chance for n over n + 2."""
    q = p if q is None else q
    return phenomenological_fail(qubits, rounds, p, q) / phenomenological_fail(
        qubits + 2, rounds, p, q
    )


def _is_exact_number(value):
    return _is_whole(value) or isinstance(value, _Fraction)


def _threshold_lower(threshold):
    """Use a lower endpoint so that uncertainty can only raise the model's predicted loss."""
    if isinstance(threshold, tuple):
        if (
            len(threshold) == 2
            and all(_is_a_chance(p) for p in threshold)
            and 0 < threshold[0] <= threshold[1]
        ):
            return _Fraction(threshold[0])
    elif _is_a_chance(threshold) and threshold > 0:
        return _Fraction(threshold)
    raise ChemError("give an exact unitless threshold above 0 and up to 1/2, or its bounds")


def scaled_fail(distance, threshold, prefactor, p):
    """The loss per round of Fowler and others: A times (p / threshold) to (d + 1) / 2.

    Use an odd distance from 3, an exact unitless chance strictly between zero and the
    threshold, and an exact prefactor. A crossing interval uses its lower endpoint.
    For a positive prefactor this gives the high side of the formula's loss over that interval.
    The form is a fit to Fowler's simulations. Its result is an estimate of physical loss.
    """
    if not (_is_whole(distance) and distance >= 3 and distance % 2 == 1):
        raise ChemError(f"the distance is an odd whole number from 3, not {distance!r}")
    lower = _threshold_lower(threshold)
    if not _is_a_chance(p):
        raise ChemError("use exact unitless chances from 0 to 1/2")
    if not 0 < p < lower:
        raise ChemError(f"the form holds below the threshold {lower}, and needs positive p")
    if not _is_exact_number(prefactor):
        raise ChemError("give an exact unitless prefactor")
    return _Fraction(prefactor) * (_Fraction(p) / lower) ** ((distance + 1) // 2)


def distance_for(target, threshold, prefactor, p):
    """The smallest odd distance whose loss `scaled_fail` gives is at most the target.

    Use the range of `scaled_fail` and an exact target strictly between zero and one.
    Below the threshold, p / threshold is less than 1. A positive prefactor gives a decreasing
    loss, and nonpositive prefactors already meet any positive target at distance 3.
    The distance is found by halving the odd distances from 3 to 100001 that may still be it, with
    about 17 sums instead of one for each.
    """
    if not _is_exact_number(target) or not 0 < target < 1:
        raise ChemError(f"the target loss is from 0 to 1, not {target!r}")

    def meets(distance):
        return scaled_fail(distance, threshold, prefactor, p) <= target

    # Distance 3 first, so that a wrong p is refused as `scaled_fail` says.
    if meets(3):
        return 3
    if not meets(100001):
        raise ChemError(f"{p} is so close to the threshold that no distance below 100001 does")

    # The smallest that meets the target is above `low` and at most `high`.
    low, high = 3, 100001
    while high - low > 2:
        halfway = low + (high - low) // 4 * 2
        if meets(halfway):
            high = halfway
        else:
            low = halfway
    return high


def qubits_for(distance):
    """Data and measure qubits of a surface code of this distance in a square: (2d - 1) squared."""
    if not (_is_whole(distance) and distance >= 1):
        raise ChemError(f"the distance is a whole number from 1 up, not {distance!r}")
    return (2 * distance - 1) ** 2


# The numbers that are quoted, each with its source.

_FOWLER_THRESHOLD = exact("0.0057")
"""Fowler and others: the threshold of the surface code per step, for their circuit, 0.57%."""
_FOWLER_PREFACTOR = exact("0.03")
"""Fowler and others, Eq. 11: logical error per cycle about 0.03 (p / threshold)^((d + 1) / 2)."""

_nearly_two = measured("2.14(2)", "google-quantum-ai-2024")
"""Google Quantum AI: the loss per cycle falls by this much for each step of 2 in the distance."""
_google_7 = measured("0.143(3)", "google-quantum-ai-2024")
"""Google Quantum AI: the loss of the distance 7 code, in per cent for each cycle."""
_google_3 = measured("3.028(23)", "google-quantum-ai-2023")
"""Google Quantum AI, 2023: the loss of the distance 3 code, in per cent for each cycle."""
_google_5 = measured("2.914(16)", "google-quantum-ai-2023")
"""Google Quantum AI, 2023: the loss of the distance 5 code, in per cent for each cycle."""


@theorem
def with_no_faulty_reading_the_sum_is_the_one_of_majority():
    """With one round the readings do not matter, and three qubits lose the bit as `three_fail`.

    The last look has no fault, so a faulty reading in the only round has nothing to mislead.
    This is also the chance of `error_correction`: 3 p^2 (1 - p) + p^3.
    """
    chances = (exact("1/100"), exact("1/10"), exact("1/3"))
    return all(
        phenomenological_fail(3, 1, p, q) == _mending.three_fail(p)
        for p in chances
        for q in (0, exact("1/10"), exact("1/2"))
    )


@theorem
def a_longer_line_loses_less_if_the_readings_are_read_together():
    """For up to three rounds, and chances from 1/100 to 3/10, longer lines do better.

    Exact: the line of 3, of 5, and of 7 (up to two rounds) are summed, with the faults of qubits
    and readings equally likely. This is what Dennis and others found for large lines below the
    threshold, and here it holds above their threshold too, because a few rounds can not carry the
    loss up to a half.
    """
    chances = [exact(x) for x in ("1/100", "1/20", "1/10", "3/20", "3/10")]
    return all(
        phenomenological_fail(3, rounds, p, p) > phenomenological_fail(5, rounds, p, p)
        for rounds in (1, 2, 3)
        for p in chances
    ) and all(
        phenomenological_fail(5, 2, p, p) > phenomenological_fail(7, 2, p, p) for p in chances
    )


@theorem
def mending_each_round_makes_a_longer_line_worse():
    """If a round is mended at once from what it says, five qubits lose more than three.

    Exact, for 3 and 10 rounds. A wrong reading is mended as if it were a flip, and a line with more
    checks has more of them. No threshold exists for this decoder, however low the chance.
    """
    chances = [exact(x) for x in ("1/1000", "1/100", "1/10", "3/10")]
    return all(
        mended_each_round_fail(3, rounds, p, p)
        < mended_each_round_fail(5, rounds, p, p)
        < mended_each_round_fail(7, rounds, p, p)
        for rounds in (3, 10)
        for p in chances
    )


@theorem
def with_perfect_readings_mending_each_round_works():
    """If no reading is wrong, a longer line loses less, as in `error_correction`."""
    chances = [exact(x) for x in ("1/100", "1/10", "3/10")]
    return all(
        mended_each_round_fail(3, rounds, p, 0) > mended_each_round_fail(5, rounds, p, 0)
        for rounds in (3, 10)
        for p in chances
    )


@theorem
def mending_from_all_readings_is_never_worse_than_each_round():
    """The best guess from all readings loses no more than mending round by round."""
    return all(
        phenomenological_fail(n, rounds, p, p) <= mended_each_round_fail(n, rounds, p, p)
        for n, rounds in ((3, 3), (5, 2))
        for p in (exact("1/100"), exact("1/10"), exact("3/10"))
    )


@theorem
def more_rounds_lose_more():
    """The longer the bit is kept, the more is lost. It tends to a half; it can not exceed it."""
    here = [
        phenomenological_fail(3, rounds, exact("1/10"), exact("1/10")) for rounds in range(1, 6)
    ]
    return all(a < b < 1 / 2 for a, b in _pairwise(here))


@theorem
def below_the_threshold_each_step_of_two_helps_more_and_more():
    """The loss falls by a larger share at a lower chance, from a line of 3 to a line of 5.

    The share `suppression` is the same as Lambda of experiments. It grows as the chance falls.
    For each tenth of the chance it grows by about 10, as the loss of a line goes as p to the
    (d + 1) / 2, and 3 + 1 is two less than 5 + 1. The loss is its leading term times 1 + O(N p),
    where N, at most 27 here, is the number of places that a fault can be. At p = 1/1000 each loss
    is a few per cent off its leading term, so a window of a tenth round 10 covers both.
    """
    shares = [suppression(3, 3, exact(p)) for p in ("1/10", "1/100", "1/1000", "1/10000")]
    growth = shares[3] / shares[2]
    return shares[0] > 1 and shares == sorted(shares) and 9 < growth < 11


@theorem
def a_gate_fault_costs_more_than_a_wrong_reading():
    """A line of three loses more if its gates fail than if only its readings do."""
    p = exact("1/100")
    return circuit_fail(3, 1, p) > phenomenological_fail(3, 1, p, p) and circuit_fail(
        3, 2, p
    ) > phenomenological_fail(3, 2, p, p)


@theorem
def the_circuit_loses_less_with_a_longer_line_at_low_chance():
    """At 1/1000, a line of 5 loses less than 3, and of 7 less than 5, with the circuit as it is."""
    p = exact("1/1000")
    return circuit_fail(3, 2, p) > circuit_fail(5, 2, p) and circuit_fail(3, 1, p) > circuit_fail(
        5, 1, p
    ) > circuit_fail(7, 1, p)


@theorem
def a_qubit_that_is_not_mended_loses_more_than_a_line_below_a_half():
    """One qubit is lost with (1 - (1 - 2p)^rounds) / 2, and a line of 3 loses less."""
    p = exact("1/10")
    return all(
        phenomenological_fail(3, rounds, p, p) < an_unprotected_bit_fails(rounds, p)
        for rounds in (1, 2, 3)
    )


@theorem
def a_target_asks_for_a_distance_that_the_form_gives():
    """For a chance of 1/1000, the form of Fowler and others asks for distance 33 at 1e-14.

    They write that 10^3 to 10^4 physical qubits give a loss below 10^-14 to 10^-15 at a chance of
    10^-3. The form is a fit to their simulations: the threshold, 0.57%, and the factor, 0.03, are
    quoted from them and not found here.
    """
    p, wanted = exact("1/1000"), exact("1e-14")
    d = distance_for(wanted, _FOWLER_THRESHOLD, _FOWLER_PREFACTOR, p)
    return (
        d == 33
        and qubits_for(d) == 4225
        and 10**3 < qubits_for(d) < 10**4
        and scaled_fail(d, _FOWLER_THRESHOLD, _FOWLER_PREFACTOR, p) <= wanted
        and scaled_fail(d - 2, _FOWLER_THRESHOLD, _FOWLER_PREFACTOR, p) > wanted
    )


@theorem
def closer_to_the_threshold_needs_far_more_qubits():
    """From a tenth of the threshold to nine tenths, the qubits for 1e-12 grow a hundredfold."""
    wanted = exact("1e-12")
    sizes = [
        qubits_for(
            distance_for(wanted, _FOWLER_THRESHOLD, _FOWLER_PREFACTOR, _FOWLER_THRESHOLD * x)
        )
        for x in (exact("1/10"), exact("1/2"), exact("9/10"))
    ]
    return sizes == sorted(sizes) and sizes[2] > 100 * sizes[0]


@theorem
def the_form_asks_for_a_threshold_that_the_search_must_stay_below():
    """At the threshold or above it no size helps, and the form refuses the case."""
    for p in (_FOWLER_THRESHOLD, 2 * _FOWLER_THRESHOLD):
        try:
            distance_for(exact("1e-6"), _FOWLER_THRESHOLD, _FOWLER_PREFACTOR, p)
        except ChemError:
            continue
        return False
    return True


@theorem
def the_form_gives_the_loss_of_the_big_chip_of_google():
    """A fall by 2.14 for each step of 2, with Fowler's factor 0.03, gives 0.143% for distance 7.

    Google Quantum AI measured 0.143(3)% for their distance 7 code and Lambda = 2.14(2) between
    distances 5 and 7. The form says 0.03 / 2.14^4 = 0.143% per cycle. This is a comparison of two
    sets of numbers from different noise and decoders, with 0.03 fit to the simulations, so it
    says that the form is of the right size, and not that it is the law of that chip.
    """
    # The form's Lambda is the threshold over the chance, so p / threshold = 1 / Lambda.
    predicted = 100 * _FOWLER_PREFACTOR / exact("2.14") ** 4
    # How far apart they may be: the quoted error of the measured loss, and that of Lambda, which
    # moves the fourth power: 4 * 0.02 / 2.14 of the loss. Fowler's 0.03 has no error given.
    room = exact("0.003") + 100 * _FOWLER_PREFACTOR * 4 * exact("0.02") / exact("2.14") ** 5
    return abs(predicted - exact("0.143")) < room


@theorem
def the_first_chip_was_at_the_edge_of_helping():
    """In the first experiment 5 qubits barely beat 3: 3.028(23)% against 2.914(16)% per cycle.

    The ratio is Lambda from 3 to 5: 1.04, and with the bounds of three times the quoted error it
    can not be told from 1. The chance of a fault was near the threshold of that chip.
    It improved to 2.14 in the next, at the next distances.
    """
    lam = _google_3 / _google_5
    return agrees(lam, 1) and lam < _nearly_two


@theorem
def a_case_that_cannot_be_summed_is_refused():
    """Four qubits, a chance above a half, or too many readings are not summed, and it is said."""
    third = exact("1/3")
    return (
        phenomenological_fail.applies(3, 1, third / 10, third / 10)
        and not phenomenological_fail.applies(4, 1, third / 10, third / 10)
        and not phenomenological_fail.applies(3, 1, exact("3/5"), third / 10)
        and not phenomenological_fail.applies(5, 5, third / 10, third / 10)
        and circuit_fail.applies(3, 1, third / 10)
        and not circuit_fail.applies(3, 0, third / 10)
        and mended_each_round_fail.applies(7, 12, 0, 0)
        and not mended_each_round_fail.applies(7, 13, 0, 0)
        and not mended_each_round_fail.applies(3, 1, exact("2/3"), 0)
    )
