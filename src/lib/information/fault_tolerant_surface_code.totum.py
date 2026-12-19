"""Logical bit and phase loss with faulty check readings.

Each round applies an independent Pauli choice to each data qubit, then reads the checks.
Each reading is independently reversed. A final noiseless syndrome closes the record.
A stored Z eigenvalue is a bit, and a stored X eigenvalue is a phase.

The best decoder picks the more likely logical parity in each basis for each complete record.
The final-only decoder picks a lightest retained net data error for the final syndrome and
ignores all earlier readings. It needs only a syndrome lookup, with ties settled by the Pauli
masks. The residual Pauli must restore the code checks and preserve the stored eigenvalue.
"""

from fractions import Fraction as _Fraction
from functools import cache as _cache
from functools import lru_cache as _lru_cache
from itertools import combinations as _combinations
from itertools import product as _product
from math import comb as _comb
from math import lcm as _lcm

_codes = use("error_correction")
_tables = use("stabilizers")
use("sources")

surface_3 = _codes.surface


def _square_five():
    """The 5 by 5 rotated patch, with qubits numbered across each row."""
    side = 5

    def word(letter, places):
        return "".join(letter if divmod(k, side) in places else "I" for k in range(side**2))

    checks = []
    for row in range(side - 1):
        for col in range(side - 1):
            places = {(row + dr, col + dc) for dr in (0, 1) for dc in (0, 1)}
            checks.append(word("XZ"[(row + col) % 2], places))
        edge = 0 if row % 2 else side - 1
        checks.append(word("X", {(row, edge), (row + 1, edge)}))
    for col in range(side - 1):
        edge = side - 1 if col % 2 else 0
        checks.append(word("Z", {(edge, col), (edge, col + 1)}))
    return _codes.Code(
        checks,
        word("X", {(0, col) for col in range(side)}),
        word("Z", {(row, 0) for row in range(side)}),
    )


surface_5 = _square_five()


def _whole(value):
    return isinstance(value, int) and not isinstance(value, bool)


def _chance(value):
    return (_whole(value) or isinstance(value, _Fraction)) and 0 <= value <= _Fraction(1, 2)


def _limits(code, rounds, x, z, y, reading, most):
    """Validate the noise and count the retained histories before allocating them."""
    if not isinstance(code, _codes.Code):
        raise ChemError("use a Code with independent commuting checks from error_correction")
    if not all(_chance(p) for p in (x, z, y, reading)) or x + z + y > 1:
        raise ChemError("use exact unitless chances from 0 to 1/2, with X, Z and Y summing to at most 1")
    data = code.count * rounds if _whole(rounds) else 0
    readings = len(code.checks) * rounds if _whole(rounds) else 0
    locations = data + readings
    if not 1 <= locations <= 256:
        raise ChemError("use a positive whole number of rounds with at most 256 fault locations")
    if most is None:
        most = locations
    if not _whole(most) or not 0 <= most <= locations:
        raise ChemError(f"the fault cutoff must be a whole number from 0 to {locations}, or None")
    kinds = sum(p > 0 for p in (x, z, y))
    active_data, active_readings = data if kinds else 0, readings if reading else 0
    cases = 0
    for many in range(min(most, active_data) + 1):
        ways = _comb(active_data, many) * kinds**many
        for wrong in range(min(most - many, active_readings) + 1):
            cases += ways * _comb(active_readings, wrong)
            if cases > 200_000:
                raise ChemError("more than 200,000 retained fault histories; lower the fault cutoff")
    return most


def _histories(code, rounds, x, z, y, reading, most):
    """List retained faults with integer weights over one common denominator."""
    rates = tuple(_Fraction(p) for p in (x, z, y, reading))
    x, z, y, reading = rates
    data_over = _lcm(*(p.denominator for p in rates[:3]))
    read_over = reading.denominator
    data_weights = tuple(int(p * data_over) for p in (x, z, y))
    clean_data = data_over - sum(data_weights)
    clean_read = read_over - reading.numerator
    data = rounds * code.count
    read = rounds * len(code.checks)
    denominator = data_over**data * read_over**read
    kinds = tuple(k for k, weight in enumerate(data_weights) if weight)
    locations = [
        tuple((round_, place, kind) for kind in kinds)
        for round_ in range(rounds)
        for place in range(code.count)
        if kinds
    ] + [
        ((round_, place, 3),)
        for round_ in range(rounds)
        for place in range(len(code.checks))
        if reading
    ]

    @_cache
    def weight(xs, zs, ys, wrong, /):
        return (
            clean_data ** (data - xs - zs - ys)
            * clean_read ** (read - wrong)
            * data_weights[0] ** xs
            * data_weights[1] ** zs
            * data_weights[2] ** ys
            * reading.numerator**wrong
        )

    for many in range(min(most, len(locations)) + 1):
        for places in _combinations(locations, many):
            for faults in _product(*places):
                kinds_here = tuple(kind for _, _, kind in faults)
                mass = weight(*(kinds_here.count(kind) for kind in range(4)))
                if mass:
                    yield faults, mass, denominator


def _pack(bits):
    return sum(bit << place for place, bit in enumerate(bits))


def _error(code, mask):
    return _tables.Pauli(code.count, mask & ((1 << code.count) - 1), mask >> code.count)


def _signature(code, rounds):
    """Each event's contribution to the noisy history and the net Pauli's class."""
    checks = len(code.checks)
    data = {}
    for place in range(code.count):
        for kind, letter in enumerate("XZY"):
            fault = _tables.single(letter, place, code.count)
            signs = _pack(code.signs(fault))
            logical = _pack(
                not word.commutes_with(fault) for word in (code.sign_flip, code.flip)
            )
            mask = fault.x | fault.z << code.count
            for round_ in range(rounds):
                history = sum(signs << (checks * k) for k in range(round_, rounds))
                data[round_, place, kind] = (history, signs, logical, mask)
    for round_ in range(rounds):
        for place in range(checks):
            data[round_, place, 3] = (1 << (checks * round_ + place), 0, 0, 0)
    return data


def _lighter(code, mask):
    error = _error(code, mask)
    return error.weight, mask


def _marginals(weights):
    zero, bit, phase, both = weights
    return bit + both > zero + phase, phase + both > zero + bit


def _checked_loss(code, error, repair):
    """Test the actual residual against the code and the two stored observables."""
    residual = _error(code, error ^ repair)
    if any(code.signs(residual)):
        raise ChemError("the correction does not restore the code checks")
    return tuple(not word.commutes_with(residual) for word in (code.sign_flip, code.flip))


@_lru_cache(maxsize=4)
def _losses(code, rounds, x, z, y, reading, most, /):
    """Accumulate exact class weights, choose repairs, and count their checked losses."""
    signatures = _signature(code, rounds)
    records = {}
    final_only = {}
    retained, over = 0, 1
    for faults, mass, over in _histories(code, rounds, x, z, y, reading, most):
        history = syndrome = logical = error = 0
        for fault in faults:
            heard, signs, parity, mask = signatures[fault]
            history ^= heard
            syndrome ^= signs
            logical ^= parity
            error ^= mask
        weights, examples = records.setdefault((history, syndrome), ([0] * 4, {}))
        weights[logical] += mass
        examples[logical] = error
        candidate = _lighter(code, error)
        final_only[syndrome] = min(candidate, final_only.get(syndrome, candidate))
        retained += mass

    losses = [[0, 0], [0, 0]]
    flip, phase = (word.x | word.z << code.count for word in (code.flip, code.sign_flip))
    for (_, syndrome), (weights, examples) in records.items():
        wanted = _pack(_marginals(weights))
        known, repair = next(iter(examples.items()))
        if (wanted ^ known) & 1:
            repair ^= flip
        if (wanted ^ known) & 2:
            repair ^= phase
        for totals, correction in zip(losses, (repair, final_only[syndrome][1]), strict=True):
            for kind, error in examples.items():
                for basis, lost in enumerate(_checked_loss(code, error, correction)):
                    totals[basis] += weights[kind] * lost

    # The missing mass is precisely the tail of the number of faulty locations.
    # A zero retained mass is possible if every data location is certain to fault.
    if not retained:
        return ((0, 0), (0, 0)), exact(0)
    return tuple(tuple(_Fraction(n, over) for n in pair) for pair in losses), _Fraction(retained, over)


def logical_failures(code, rounds, x, z, y, reading, most=None):
    """Return closed (lower, upper) loss intervals for each decoder and stored basis.

    X, Z and Y are mutually exclusive Pauli chances at a single location. Count each nonidentity
    Pauli and each reversed reading as one fault. With no cutoff sum every supported history.
    The cap is 256 locations and 200,000 retained histories. All chances are exact, unitless,
    from 0 to 1/2, with the three Pauli chances summing to at most 1.

    The interval adds exactly the omitted probability mass to the retained loss. For the best
    decoder, omitted mass cannot lower the optimal loss on the retained histories, and the
    retained decoder can lose at most all omitted mass when extended to the full distribution.
    For final_only, unseen final syndromes can be assigned any syndrome-restoring correction,
    since they occur only in omitted histories. The bound is for this independent noise model
    and covers neither device effects nor circuit faults.
    """
    most = _limits(code, rounds, x, z, y, reading, most)
    losses, retained = _losses(code, rounds, x, z, y, reading, most)
    return {
        decoder: {basis: (low, low + 1 - retained) for basis, low in zip("ZX", pair, strict=True)}
        for decoder, pair in zip(("best", "final_only"), losses, strict=True)
    }


def independent_failures(code, rounds, bit, phase, reading, most=None):
    """Use independent X and Z components on each qubit, with Y when both occur."""
    if not _chance(bit) or not _chance(phase):
        raise ChemError("use exact unitless chances from 0 to 1/2")
    return logical_failures(
        code, rounds, bit * (1 - phase), (1 - bit) * phase, bit * phase, reading, most
    )
