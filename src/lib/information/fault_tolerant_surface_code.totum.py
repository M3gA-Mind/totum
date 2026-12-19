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
        raise ChemError(
            "use exact unitless chances from 0 to 1/2, with X, Z and Y summing to at most 1"
        )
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
    mandatory = data if x + z + y == 1 else 0
    for many in range(mandatory, min(most, active_data) + 1):
        ways = _comb(active_data, many) * kinds**many
        for wrong in range(min(most - many, active_readings) + 1):
            cases += ways * _comb(active_readings, wrong)
            if cases > 200_000:
                raise ChemError(
                    "more than 200,000 retained fault histories; lower the fault cutoff"
                )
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
    data_locations = [
        tuple((round_, place, kind) for kind in kinds)
        for round_ in range(rounds)
        for place in range(code.count)
        if kinds
    ]
    read_locations = [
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

    required = data_locations if not clean_data else []
    optional = (data_locations if clean_data else []) + read_locations
    room = most - len(required)
    for many in range(min(room, len(optional)) + 1):
        for places in _combinations(optional, many):
            for faults in _product(*required, *places):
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
            logical = _pack(not word.commutes_with(fault) for word in (code.sign_flip, code.flip))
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
    if error == repair:
        return False, False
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
    return tuple(tuple(_Fraction(n, over) for n in pair) for pair in losses), _Fraction(
        retained, over
    )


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


@_lru_cache(maxsize=4)
def _table_success(code, rounds, x, z, y, reading, most, /):
    """Apply every retained history to stabilizer tables and count corrected eigenvalues."""
    observables = (*code.checks, code.sign_flip, code.flip)
    count = len(code.checks)

    @_lru_cache(maxsize=4096)
    def apply(table, place, kind, /):
        if kind in (0, 2):
            table = _tables.apply(table, "flip", place)
        if kind in (1, 2):
            table = _tables.apply(table, "sign_flip", place)
        return table

    def reversed_signs(table):
        # The Pauli gates only change signs. Each check is still a row of the
        # table, so its projective measurement has this one certain outcome.
        return tuple(
            row.power != start.power for row, start in zip(table, observables, strict=True)
        )

    @_lru_cache(maxsize=4096)
    def read(table, /):
        return reversed_signs(table)

    records, cheapest = {}, {}
    over = 1
    for faults, mass, over in _histories(code, rounds, x, z, y, reading, most):
        table = observables
        heard = []
        by_round = [[] for _ in range(rounds)]
        for round_, place, kind in faults:
            by_round[round_].append((place, kind))
        xs, zs = 0, 0
        for events in by_round:
            wrong = set()
            for place, kind in events:
                if kind == 3:
                    wrong.add(place)
                else:
                    # The first rows plus either logical word are a stabilizer
                    # table for that basis. Conjugation acts on each row alone.
                    table = apply(table, place, kind)
                    if kind in (0, 2):
                        xs ^= 1 << place
                    if kind in (1, 2):
                        zs ^= 1 << place
            final = read(table)
            heard.append(tuple(bit ^ (k in wrong) for k, bit in enumerate(final[:count])))
        syndrome, outcome = final[:count], final[count:]
        found = records.setdefault((tuple(heard), syndrome), {})
        found[outcome] = found.get(outcome, 0) + mass
        candidate = ((xs | zs).bit_count(), (zs << code.count) | xs, outcome)
        cheapest[syndrome] = min(candidate, cheapest.get(syndrome, candidate))

    successes = [[0, 0], [0, 0]]
    for (_, syndrome), outcomes in records.items():
        correction = cheapest[syndrome][2]
        for basis in range(2):
            unchanged = sum(mass for outcome, mass in outcomes.items() if not outcome[basis])
            changed = sum(mass for outcome, mass in outcomes.items() if outcome[basis])
            successes[0][basis] += max(unchanged, changed)
            successes[1][basis] += changed if correction[basis] else unchanged
    apply.cache_clear()
    read.cache_clear()
    return tuple(tuple(_Fraction(n, over) for n in pair) for pair in successes)


def _trial_range(code, rounds, x, z, y, reading, most, decoder, basis):
    """A Code is read for at least one round across at most 256 fault locations and 200,000 retained
    histories. Use exact unitless chances from 0 to 1/2, with the Pauli chances summing to at most 1,
    decoder best or final_only, and basis Z or X.
    """
    try:
        _limits(code, rounds, x, z, y, reading, most)
    except ChemError:
        return False
    return decoder in ("best", "final_only") and basis in ("Z", "X")


def _raw_success(code, rounds, x, z, y, reading, most, decoder, basis):
    """Apply Pauli gates to stabilizer tables event by event, then count corrected eigenvalues."""
    return _table_success(
        code, rounds, x, z, y, reading, _limits(code, rounds, x, z, y, reading, most)
    )[("best", "final_only").index(decoder)]["ZX".index(basis)]


_p = exact("1/10000")
_surface_cases = tuple(
    (code, 1, _p * (1 - _p), _p * (1 - _p), _p**2, _p, 3) for code in (surface_3, surface_5)
)
_two_rounds_on_five = (surface_5, 2, *_surface_cases[1][2:6], 2)
_repeated_case = (_codes.three_copies, 2, exact("1/20"), exact("1/20"), exact("1/20"), 1 / 20, 4)


@reduction(
    of=_raw_success,
    when=_trial_range,
    tried=[
        (*case, decoder, basis)
        for case in (*_surface_cases, _two_rounds_on_five, _repeated_case)
        for decoder in ("best", "final_only")
        for basis in "ZX"
    ],
    within=0,
)
def retained_success(code, rounds, x, z, y, reading, most, decoder, basis):
    """The mass of retained histories whose stored eigenvalue survives the correction."""
    losses, retained = _losses(
        code, rounds, x, z, y, reading, _limits(code, rounds, x, z, y, reading, most)
    )
    return retained - losses[("best", "final_only").index(decoder)]["ZX".index(basis)]


@theorem
def the_rotated_patches_have_distances_three_and_five():
    """The rotated patches have 9 and 25 data qubits and mend any one and two Pauli faults."""
    return all(
        code.count == distance**2
        and _codes.distance(code, distance) == distance
        and _codes.can_mend(code, _codes.errors_on(code.count, distance // 2))
        for code, distance in ((surface_3, 3), (surface_5, 5))
    )


@theorem
def a_repetition_line_loses_phase_without_losing_its_bit_as_often():
    """The bit needs two flips. The phase is lost whenever an odd number of signs reverse."""
    p = exact("1/10")
    result = independent_failures(_codes.three_copies, 1, p, p, p)
    bit = 3 * p**2 * (1 - p) + p**3
    phase = 3 * p * (1 - p) ** 2 + p**3
    return result["best"] == {"Z": (bit, bit), "X": (phase, phase)}


@theorem
def a_wrong_basis_is_outside_the_reduction():
    """The reported probabilities refer to the two stored eigenbases."""
    return not retained_success.applies(*_surface_cases[0], "best", "Y")


@theorem
def earlier_readings_help_the_repetition_bit():
    """For the two-round trial the optimal bit loss is lower, even allowing for the whole tail."""
    result = logical_failures(*_repeated_case)
    return result["best"]["Z"][1] < result["final_only"]["Z"][0]


@theorem
def a_noise_model_and_two_chips_give_different_suppression():
    """Compare distance-3 to distance-5 loss ratios, averaging the X and Z bases.

    With one round and each bit, phase and reading chance set independently to 1/10000,
    the model's ratio lies between 451 and 621. These chances were chosen for a short
    exact sum with a small tail. They were not inferred from either chip.

    Nature 614, 676 (2023), Fig. 3, reports 3.028(23)% and 2.914(16)% per cycle on
    Sycamore, or a ratio near 1.04. Its circuit has gate and readout faults,
    data decoherence during measurement and reset, and leakage. Nature 638, 920 (2025),
    Fig. 4d, gives 2.18(9) on the 72-qubit Willow with offline neural decoding.
    It also has stray interactions and measures circuits with leakage removal.
    The Willow neural decoder was trained with device data. The two fits within
    each ratio use the same device and decoder. Willow's online and offline results
    also use the same shots, so they are not independent replications.

    The measured rates come from the devices and their decoding, independently of
    this fault sum. The measured ratios use per-cycle rates fitted over many rounds.
    The model uses one round and a perfect final syndrome. This compares the ratios
    as reported under different conditions and does not calibrate the model.
    """
    model = []
    for case in _surface_cases:
        bounds = logical_failures(*case)["best"]
        model.append(tuple((bit + phase) / 2 for bit, phase in zip(*bounds.values(), strict=True)))
    (small_low, small_high), (large_low, large_high) = model
    low, high = small_low / large_high, small_high / large_low
    sycamore = measured("3.028(23)", "google-quantum-ai-2023") / measured(
        "2.914(16)", "google-quantum-ai-2023"
    )
    willow = measured("2.18(9)", "google-quantum-ai-2024")
    return 451 < low <= high < 621 and sycamore < willow < low
