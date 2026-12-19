"""Finite-size crossings of exact logical loss curves.

A crossing is a change in which of two sizes loses less. Endpoint ties (including at zero
faults) and tangencies are excluded. A finite-size crossing does not give the threshold of
an infinite family. The examples certify two crossings for a repetition memory and one for
rotated surface patches. They make no claim about a limit.

Dennis et al. (arXiv:quant-ph/0110143) analyze asymptotic topological memories, including
independent data faults with perfect syndrome readings. That noise assumption is shared by the
patch example, which uses a finite rotated planar geometry and a minimum-weight decoder.
Their Sec. IV G also reports about 0.104(1) for a minimum-weight chain in the
infinite random-bond model and 0.1094(2) at the Nishimori point for optimal decoding.
Those are bulk critical probabilities. Here the boundaries and the finite sizes enter the sum.
Fowler et al.
(arXiv:1208.0928, Fig. 4 and Eq. 11) use a noisy stabilizer circuit and a different decoder.
Neither paper supplies a crossing or a fit parameter here.

Google Quantum AI (Nature 638, 920-926, Fig. 1) report suppression Lambda = 2.14(2) on Willow.
It is a ratio of fitted per-cycle losses with circuit faults, leakage removal and a neural
decoder. Here the ratio is for loss after a specified storage time under independent Pauli
faults, with a perfect final syndrome. There is no same-noise device comparison.
"""

from fractions import Fraction as _Fraction
from functools import cache as _cache
from itertools import pairwise as _pairwise
from itertools import zip_longest as _zip_longest
from math import comb as _comb
from math import gcd as _gcd
from math import lcm as _lcm

_codes = use("error_correction")
_faulty = use("faulty_mending")
_surface = use("fault_tolerant_surface_code")
_tables = use("stabilizers")

_HALF = exact("1/2")
_WIDTH = exact("1/1000000")
_MAX_LOCATIONS = 64
_MAX_CLASSES = 16384


def _whole(value):
    return isinstance(value, int) and not isinstance(value, bool)


def _number(value):
    return _whole(value) or isinstance(value, _Fraction)


def _chance(p):
    return _number(p) and 0 <= p <= _HALF


def _distance(d):
    return _whole(d) and d >= 3 and d % 2 == 1


def _counts(counts):
    """Check the loss mass at each weight against the number of histories of that weight."""
    if not isinstance(counts, tuple | list) or not 1 <= len(counts) <= _MAX_LOCATIONS + 1:
        raise ChemError("give one loss count per fault weight, for at most 64 locations")
    n = len(counts) - 1
    if any(not _number(a) or not 0 <= a <= _comb(n, k) for k, a in enumerate(counts)):
        raise ChemError("each loss count must be exact and between zero and the history count")
    return counts


def loss(counts, p):
    """Evaluate sum(count[k] * p**k * (1-p)**(n-k)) for n+1 loss counts."""
    if not _chance(p):
        raise ChemError("use exact unitless chances from 0 to 1/2")
    p = _Fraction(p)
    counts = _counts(counts)
    n = len(counts) - 1
    return sum(a * p**k * (1 - p) ** (n - k) for k, a in enumerate(counts))


def _power_coefficients(counts):
    """Expand the fault-weight basis into powers of p, from lowest to highest."""
    n = len(counts) - 1
    return [
        sum(counts[k] * (-1) ** (j - k) * _comb(n - k, j - k) for k in range(j + 1))
        for j in range(n + 1)
    ]


def _trim(poly):
    while poly and not poly[-1]:
        poly.pop()
    return poly


def _value(poly, p):
    value = 0
    for a in reversed(poly):
        value = value * p + a
    return value


def _divide(poly, divisor):
    """Exact polynomial division with coefficients in ascending order."""
    rest = list(poly)
    quotient = [0] * max(0, len(rest) - len(divisor) + 1)
    while len(rest) >= len(divisor):
        shift = len(rest) - len(divisor)
        scale = _Fraction(rest[-1]) / divisor[-1]
        quotient[shift] = scale
        for k, a in enumerate(divisor):
            rest[k + shift] -= scale * a
        _trim(rest)
    return quotient, rest


def _primitive(poly):
    """Scale by a positive rational to short integer coefficients, preserving signs."""
    denominator = _lcm(*(_Fraction(a).denominator for a in poly))
    whole = [int(a * denominator) for a in poly]
    common = _gcd(*whole)
    return [a // common for a in whole] if common else []


def _sturm(poly):
    """The derivative and negative remainders, rescaled by positive constants."""
    chain = [poly]
    derivative = [k * a for k, a in enumerate(poly) if k]
    if derivative:
        chain.append(_primitive(derivative))
        while rest := _divide(chain[-2], chain[-1])[1]:
            chain.append(_primitive([-a for a in rest]))
    return chain


def _odd_roots(poly):
    """Keep one factor for each odd-multiplicity root and none for even multiplicity.

    The last Sturm remainder is gcd(f, f'). The quotient has each distinct factor once;
    remove the factors with odd multiplicity in the gcd (even multiplicity in f).
    """
    common = _sturm(poly)[-1]
    if len(common) == 1:
        return poly
    once = _divide(poly, common)[0]
    return _primitive(_divide(once, _odd_roots(common))[0])


def _variations(chain, p):
    signs = [_value(poly, p) for poly in chain]
    signs = [a > 0 for a in signs if a]
    return sum(a != b for a, b in _pairwise(signs))


def crossing(family, noise, distance, low=0, high=_HALF):
    """Return rational bounds on the only crossing in the open range (low, high).

    family(distance) gives a Code. noise(code, distance) gives the exact loss counts, from
    weight zero to the number of independent fault locations, with a single chance p at
    every location. Counts may be rational for randomized decoders or conditional faults
    with p-independent weights. Supply one polynomial per size, for at most 64 locations;
    a rate-dependent decoder needs a different representation when it changes its decisions.

    Count sign-changing roots with Sturm's theorem, then check the isolated simple root
    with root_in within 256 subdivisions. The interval has width at most 1/1000000.
    Endpoint ties and tangencies are excluded. Coincident curves have no sign-changing crossing.
    """
    if not _distance(distance):
        raise ChemError("use an odd whole number for the distance, from 3 up")
    if not (_chance(low) and _chance(high) and low < high):
        raise ChemError("give increasing exact unitless chances from 0 to 1/2")
    if not callable(family) or not callable(noise):
        raise ChemError("give a code family and a noise model as functions")
    low, high = _Fraction(low), _Fraction(high)
    curves = []
    for d in (distance, distance + 2):
        code = family(d)
        if not isinstance(code, _codes.Code):
            raise ChemError(f"the family must give a Code at distance {d}")
        curves.append(_power_coefficients(_counts(noise(code, d))))
    small, large = curves
    delta = _trim([b - a for a, b in _zip_longest(small, large, fillvalue=0)])
    for end in (low, high):
        while len(delta) > 1 and not _value(delta, end):
            delta = _divide(delta, [-end, 1])[0]
    if len(delta) <= 1:
        raise ChemError("the loss curves have no crossing inside the range")
    odd = _odd_roots(_primitive(delta))
    chain = _sturm(odd)
    number = _variations(chain, low) - _variations(chain, high)
    if number == 0:
        raise ChemError("the loss curves have no crossing inside the range")
    if number > 1:
        raise ChemError("the loss curves have more than one crossing inside the range")

    return _isolate(odd, low, high)


def _isolate(poly, low, high):
    """Narrow a unique sign-changing root until the scaled box has a strict inclusion."""
    start, end = low, high
    below = _value(poly, low) < 0
    for _ in range(256):
        middle, radius = (low + high) / 2, (high - low) / 2
        if start < low and high < end and 2 * radius <= _WIDTH:
            # Substitute p = middle + radius * u. For |u| <= 1 the derivative differs
            # from its value at u = 0 by at most sum(k*abs(local[k]), k >= 2).
            local = [
                radius**k
                * sum(a * _comb(j, k) * middle ** (j - k) for j, a in enumerate(poly) if j >= k)
                for k in range(len(poly))
            ]
            remainder = sum(k * abs(a) for k, a in enumerate(local) if k >= 2)
            if abs(local[0]) + remainder < abs(local[1]):
                u = unknown("scaled fault chance")
                root_in([_value(local, u)], [u], [(-1, 1)])
                return low, high
        value = _value(poly, middle)
        if not value:
            low, high = (low + middle) / 2, (middle + high) / 2
        elif (value < 0) == below:
            low = middle
        else:
            high = middle
    raise ChemError("the crossing could not be isolated within 256 subdivisions")


@_cache
def _final_counts(code, rounds, basis, /):
    """Group histories by final syndrome and parity, keeping their weights separately."""
    locations = code.count * rounds
    letter, observable = ("X", code.sign_flip) if basis == "Z" else ("Z", code.flip)
    signatures = []
    for place in range(code.count):
        fault = _tables.single(letter, place, code.count)
        syndrome = sum(bit << k for k, bit in enumerate(code.signs(fault)))
        parity = int(not observable.commutes_with(fault))
        signatures.append((syndrome << 1) | parity)

    # A count at weight k is stored in digit k of base 2**stride. No digit can carry,
    # since even the total number of histories is only 2**locations.
    stride = locations + 1
    histories = {0: 1}
    repairs = {0: (0, 0)}
    for round_ in range(rounds):
        for place, signature in enumerate(signatures):
            after = histories.copy()
            for state, weights in histories.items():
                changed = state ^ signature
                after[changed] = after.get(changed, 0) + (weights << stride)
            if len(after) > _MAX_CLASSES:
                raise ChemError(
                    "use a code and basis with at most 16,384 final syndrome/parity classes"
                )
            histories = after
            if round_ == 0:
                # Only one set of data qubits is needed to find the lightest net error.
                choices = repairs.copy()
                for state, (weight, mask) in repairs.items():
                    candidate = (weight + 1, mask | (1 << place))
                    changed = state ^ signature
                    choices[changed] = min(candidate, choices.get(changed, candidate))
                repairs = choices

    best = {}
    for state, repair in repairs.items():
        syndrome = state >> 1
        choice = (*repair, state & 1)
        best[syndrome] = min(choice, best.get(syndrome, choice))
    lost = sum(
        weights for state, weights in histories.items() if (state & 1) != best[state >> 1][2]
    )
    digit = (1 << stride) - 1
    return tuple((lost >> (k * stride)) & digit for k in range(locations + 1))


def final_only_counts(code, rounds, basis):
    """Count losses for independent X (store Z) or Z (store X) data faults each round.

    Only the perfect final syndrome is used. Decode with the lightest net error, breaking ties
    by the smallest Pauli mask as in fault_tolerant_surface_code's final-only rule.
    Use a Code, a positive whole number of rounds, and basis Z or X, with at most
    64 fault locations and 16,384 final syndrome/parity classes.
    """
    if not isinstance(code, _codes.Code):
        raise ChemError("use a Code from error_correction")
    if not _whole(rounds) or not 1 <= code.count * rounds <= _MAX_LOCATIONS:
        raise ChemError("use a positive whole number of rounds with at most 64 fault locations")
    if basis not in ("Z", "X"):
        raise ChemError("use stored basis Z or X")
    return _final_counts(code, rounds, basis)


def repetition_code(distance):
    """Make a line of odd distance from 3 up, with Z checks between neighbours."""
    if not _distance(distance):
        raise ChemError("use an odd whole number for the distance, from 3 up")
    checks = ["I" * k + "ZZ" + "I" * (distance - k - 2) for k in range(distance - 1)]
    return _codes.Code(checks, "X" * distance, "Z" + "I" * (distance - 1))


def repetition_counts(code, distance):
    """Count bit losses after 1, 2 and 3 rounds for the lines of 3, 5 and 7."""
    if not _distance(distance):
        raise ChemError("use an odd whole number for the distance, from 3 up")
    return final_only_counts(code, (distance - 1) // 2, "Z")


def surface_code(distance):
    """Give the rotated surface patch of distance 3 or 5."""
    if not _whole(distance) or distance not in (3, 5):
        raise ChemError("use surface distance 3 or 5")
    return _surface.surface_3 if distance == 3 else _surface.surface_5


def surface_counts(code, distance):
    """Count bit losses for one round of a rotated patch with a perfect final syndrome."""
    if not _distance(distance):
        raise ChemError("use an odd whole number for the distance, from 3 up")
    return final_only_counts(code, 1, "Z")


@theorem
def the_two_repetition_crossings_move_down():
    """The 3-5 crossing is near 0.048642, and the 5-7 crossing near 0.040712.

    Store the bit for 1, 2 and 3 rounds, respectively, and decode the perfect final syndrome.
    A single bit sees the parity of its flips over those rounds. Check the two ends of each
    crossing against the independent repetition sum using that net flip chance.
    """
    brackets = []
    for d in (3, 5):
        low, high = crossing(repetition_code, repetition_counts, d)
        brackets.append((low, high))

        def pair(p, distance):
            return tuple(
                _faulty.phenomenological_fail(
                    k, 1, _faulty.an_unprotected_bit_fails((k - 1) // 2, p), 0
                )
                for k in (distance, distance + 2)
            )

        small_low, large_low = pair(low, d)
        small_high, large_high = pair(high, d)
        if not (small_low > large_low and small_high < large_high):
            return False
    return exact("0.048641") < brackets[0][0] < brackets[0][1] < exact("0.048643") and exact(
        "0.040711"
    ) < brackets[1][0] < brackets[1][1] < exact("0.040713")


@theorem
def the_rotated_patches_cross_at_one_round():
    """The 3-5 bit-loss crossing is between 0.092515 and 0.092517.

    Enumerate all histories independently for distance 3 and check the distance-5 sum
    against the retained-history bounds. At p = 1/20 the finite-size suppression ratio
    is between 1.50 and 1.51. The distance-7 syndrome table is beyond this sum.
    """
    low, high = crossing(surface_code, surface_counts, 3)
    if not exact("0.092515") < low < high < exact("0.092517"):
        return False
    for p in (low, high, exact("1/1000")):
        small = loss(surface_counts(surface_code(3), 3), p)
        large = loss(surface_counts(surface_code(5), 5), p)
        if (small, small) != _surface.logical_failures(surface_code(3), 1, p, 0, 0, 0)[
            "final_only"
        ]["Z"]:
            return False
        lower, upper = _surface.logical_failures(surface_code(5), 1, p, 0, 0, 0, most=4)[
            "final_only"
        ]["Z"]
        if not (lower <= large <= upper and (large < small) == (p < high)):
            return False
    p = exact("1/20")
    small = loss(surface_counts(surface_code(3), 3), p)
    large = loss(surface_counts(surface_code(5), 5), p)
    return exact("1.50") < small / large < exact("1.51")


@theorem
def a_crossing_can_size_a_patch_but_the_fit_misses_the_sums():
    """Fit the prefactor once to distance 3 at p = 1/1000, using the lower crossing bound.

    The leading powers of the exact curves agree with the Fowler exponents, 2 and 3.
    At p = 1/50 the distance-3 formula with
    this prefactor exceeds the exact loss. At p = 1/1000, it predicts enough suppression
    at distance 5 to reach 1/4000000. The exact distance-5 loss exceeds that target.
    """
    bracket = crossing(surface_code, surface_counts, 3)
    small, large = (surface_counts(surface_code(d), d) for d in (3, 5))
    p, other = exact("1/1000"), exact("1/50")
    prefactor = loss(small, p) / _faulty.scaled_fail(3, bracket, 1, p)
    target = exact("1/4000000")
    return (
        small[:2] == (0, 0)
        and small[2] > 0
        and large[:3] == (0, 0, 0)
        and large[3] > 0
        and _faulty.distance_for(target, bracket, prefactor, p) == 5
        and _faulty.scaled_fail(5, bracket, prefactor, p) <= target < loss(large, p)
        and _faulty.scaled_fail(3, bracket, prefactor, p) == loss(small, p)
        and _faulty.scaled_fail(3, bracket, prefactor, other) > loss(small, other)
    )
