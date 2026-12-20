"""What the programs on computing with qubits refuse, and checks that share no code with them."""

import random
from collections.abc import Callable
from typing import Any

import pytest

from totum import ChemError, exact, quantity, turn, use

HALF = exact("1/2")


@pytest.fixture
def q() -> Any:
    return use("qubits")


@pytest.fixture
def tables() -> Any:
    return use("stabilizers")


@pytest.fixture
def mending() -> Any:
    return use("error_correction")


def test_only_bits_are_packed_and_only_one_qubit_is_copied(q: Any) -> None:
    info = use("quantum_information")
    for bits in ((2, 0), (0, -1), (HALF, 0)):
        with pytest.raises(ChemError, match="a bit is 0 or 1"):
            info.packed(*bits)
    with pytest.raises(ChemError, match="state of one qubit"):
        info.copied((), q.start(2))


def test_a_guess_and_a_key_need_shares() -> None:
    info = use("quantum_information")
    with pytest.raises(ChemError, match="from 0 to 1"):
        info.best_guess(exact(2))
    with pytest.raises(ChemError, match="from 0 to 1/2"):
        info.secret_share(exact("3/4"))
    with pytest.raises(ChemError, match="does not cover this case"):
        info.errors_in_the_key(exact(-1))


def test_teleporting_needs_a_whole_state() -> None:
    with pytest.raises(ChemError, match="do not add up to 1"):
        use("quantum_information").teleported({(0,): turn(0) * 2})


def test_numbers_must_fit_into_their_bits(q: Any) -> None:
    algorithms = use("quantum_algorithms")
    assert algorithms.as_bits(5, 4) == (0, 1, 0, 1)
    assert algorithms.as_number((0, 1, 0, 1)) == 5
    for number in (8, -1, HALF):
        with pytest.raises(ChemError, match="does not fit into 3 bits"):
            algorithms.as_bits(number, 3)
    with pytest.raises(ChemError, match="9 does not fit into 2 bits"):
        algorithms.added_into(q.start(3), 1, lambda _: 9)


def test_a_function_needs_bits_to_read_and_bits_to_write(q: Any) -> None:
    """With no bits on one side, nothing would be asked or the answer would be lost."""
    algorithms = use("quantum_algorithms")
    for inputs in (-1, 0, 3):
        with pytest.raises(ChemError, match="from 1 to 2 of the 3 qubits"):
            algorithms.added_into(q.start(3), inputs, lambda _: 0)


def test_rounds_are_found_only_for_bases_that_come_back() -> None:
    algorithms = use("quantum_algorithms")
    with pytest.raises(ChemError, match="share a factor"):
        algorithms.rounds_found(5, 15)
    for number in (1, 2, -15):
        with pytest.raises(ChemError, match="from 3 up"):
            algorithms.rounds_found(2, number)
        with pytest.raises(ChemError, match="from 3 up"):
            algorithms.factors(2, number, 0)
    with pytest.raises(ChemError, match="a result is from 0 to 15"):
        algorithms.factors(7, 15, 99)


def test_too_few_qubits_give_no_factors_rather_than_wrong_ones() -> None:
    """The powers of 2 repeat after 6 steps when divided by 21, and 6 does not divide 2^5."""
    algorithms = use("quantum_algorithms")
    chances = algorithms.rounds_found(2, 21, 5)
    assert sum(chances.values()) == 1
    answers = {found: algorithms.factors(2, 21, found, 5) for found in chances}
    assert set(answers.values()) == {None, (3, 7)}
    assert answers[5] is None  # The most likely one. 5/32 is closer to 3/19 than to 1/6.


def test_words_are_read_and_written_the_same(tables: Any) -> None:
    for word in ("XZI", "-YY", "IYXZ", "-Y"):
        assert tables.pauli(word).word == word
    for word in ("", "-", "--X", "iX", "xz", "X Z"):
        with pytest.raises(ChemError, match="letters I, X, Y, and Z"):
            tables.pauli(word)


def test_a_table_follows_only_its_own_gates(tables: Any) -> None:
    table = tables.start(2)
    for step, message in (
        (("eighth", 0), "use `qubits` for others"),
        (("hadamard", -1), "cannot act on qubits"),
        (("hadamard", 2), "cannot act on qubits"),
        (("controlled_not", 0, 0), "cannot act on qubits"),
        (("controlled_not", 0), "acts on 2 qubits"),
        (("flip", 0, 1), "acts on 1 qubit"),
    ):
        with pytest.raises(ChemError, match=message):
            tables.run(table, step)
    with pytest.raises(ChemError, match="at least one qubit"):
        tables.start(0)


def test_a_table_must_fix_one_state(q: Any, tables: Any) -> None:
    """Too few checks, the same one twice, or two that clash describe no state at all."""
    for words in ((), ("ZI",), ("ZI", "ZI"), ("ZI", "-ZI"), ("ZI", "XI"), ("Z", "Z")):
        table = tuple(tables.pauli(word) for word in words)
        with pytest.raises(ChemError, match=r"describes.*does not cover.*as many as the qubits"):
            tables.describes(table, q.start(2))
        with pytest.raises(ChemError, match=r"do not fix a state|numbers of qubits"):
            tables.measure(table, tables.pauli("ZI"))
    with pytest.raises(ChemError, match="numbers of qubits"):
        tables.measure(tables.start(2), tables.pauli("Z"))
    with pytest.raises(ChemError, match="cannot be measured"):
        tables.measure(tables.start(1), tables.pauli("X") @ tables.pauli("Z"))


def test_a_code_needs_enough_checks_that_do_not_repeat(mending: Any) -> None:
    for checks, message in (
        (("ZZ",), "same number of qubits"),
        (("ZZI",), "2 checks"),
        (("ZZI", "ZZI"), "follows from the others"),
        (("ZZI", "-ZZI"), "follows from the others"),
        (("ZZI", "XII"), "must commute"),
    ):
        with pytest.raises(ChemError, match=message):
            mending.Code(checks, "XXX", "ZII")
    with pytest.raises(ChemError, match="must not commute"):
        mending.Code(("ZZI", "IZZ"), "XXX", "ZZI")


def test_errors_belong_to_the_code_they_are_asked_about(mending: Any) -> None:
    with pytest.raises(ChemError, match="numbers of qubits"):
        mending.can_mend(mending.steane, mending.errors_on(3, 1))
    with pytest.raises(ChemError, match="errors on from 0 to 3 qubits"):
        list(mending.errors_on(3, 4))
    with pytest.raises(ChemError, match="errors on from 0 to 3 qubits"):
        list(mending.errors_on(3, -1))


def test_three_copies_hold_one_qubit(q: Any, mending: Any) -> None:
    calls: list[Callable[[], Any]] = [
        lambda: mending.spread(q.start(2)),
        lambda: mending.looked_after(q.start(2)),
        lambda: mending.looked_after(q.start(4)),
    ]
    for call in calls:
        with pytest.raises(ChemError, match="this needs a state of"):
            call()


def test_the_small_surface_code_mends_only_one_kind_of_pair(mending: Any) -> None:
    """Two flips can be one too many, but a flip and a sign flip are mended side by side."""
    surface = mending.surface
    flips, signs = (list(mending.errors_on(9, 1, letter)) for letter in "XZ")
    assert mending.can_mend(surface, [a @ b for a in flips for b in signs])
    assert not mending.can_mend(surface, mending.errors_on(9, 2, "X"))


def test_places_bits_and_counts_are_whole_numbers(q: Any, tables: Any) -> None:
    for place in (HALF, "a", None):
        with pytest.raises(ChemError, match="whole number"):
            q.flip(place)
        with pytest.raises(ChemError, match="cannot measure"):
            q.measure(q.start(2), place)
        with pytest.raises(ChemError, match="cannot act on qubits"):
            tables.apply(tables.start(2), "hadamard", place)
        with pytest.raises(ChemError, match="whole number of qubits"):
            q.start(place)
    with pytest.raises(ChemError, match="cannot measure"):
        q.measure(q.start(2), "ZI")
    with pytest.raises(ChemError, match="read it with `pauli`"):
        tables.measure(tables.start(2), "ZI")


def test_an_empty_state_has_no_qubits(q: Any, mending: Any) -> None:
    info = use("quantum_information")
    for call in (q.count, info.teleported, mending.looked_after):
        with pytest.raises(ChemError, match="nothing is in this state"):
            call({})
    with pytest.raises(ChemError, match="same number of qubits"):
        q.count({(0, 1): turn(0), (0,): turn(0)})


def test_words_and_products_are_checked(q: Any, tables: Any, mending: Any) -> None:
    for word in (None, 5):
        with pytest.raises(ChemError, match="letters I, X, Y, and Z"):
            tables.pauli(word)
    for letter in ("XY", "", "Q", None):
        with pytest.raises(ChemError, match="one of the letters"):
            tables.single(letter, 0, 2)
    for count, x, z in ((2, 7, 0), (2, 0, -1), (0, 0, 0), (HALF, 0, 0)):
        with pytest.raises(ChemError, match="one bit for each"):
            tables.Pauli(count, x, z)
    with pytest.raises(ChemError, match="3 qubits cannot act on a state of 2"):
        tables.done_to(q.start(2), tables.pauli("XXX"))
    with pytest.raises(ChemError, match="list of words"):
        mending.Code(None, "XXX", "ZII")
    with pytest.raises(ChemError, match="list of words"):
        mending.Code("ZZ", "XXX", "ZII")


def test_algorithms_name_what_is_wrong(q: Any) -> None:
    algorithms = use("quantum_algorithms")
    for base in (exact("7.5"), "a", None):
        with pytest.raises(ChemError, match="base"):
            algorithms.rounds_found(base, 15)
    for count in (0, -1, 9, HALF):
        with pytest.raises(ChemError, match="`count` is from 1 to 8"):
            algorithms.rounds_found(7, 15, count)
    for count in (0, -1, HALF):
        with pytest.raises(ChemError, match="`count`"):
            algorithms.steps_to_repeat(7, 15, 0, count)
    with pytest.raises(ChemError, match="question is a function"):
        algorithms.all_alike(2, None)
    with pytest.raises(ChemError, match="question is a function"):
        algorithms.added_into(q.start(3), 1, None)
    with pytest.raises(ChemError, match="whole number"):
        algorithms.fourier(-1, 5)


def test_short_formulas_are_refused_where_they_were_not_compared() -> None:
    info, algorithms = use("quantum_information"), use("quantum_algorithms")
    tables, mending = use("stabilizers"), use("error_correction")
    faulty = use("faulty_mending")
    for formula, inside, outside in (
        (info.errors_in_the_key, (exact(1),), (exact("11/10"),)),
        (info.errors_in_the_key, (exact(0),), (exact("-1/10"),)),
        (algorithms.chance_to_find, (6, 12), (6, 13)),
        (algorithms.chance_to_find, (1, 0), (0, 0)),
        (algorithms.chance_to_find, (2, 1), (2, exact(1))),  # Steps are counted, as in the circuit.
        (tables.chance_of_each, (12, ()), (13, ())),
        (tables.chance_of_each, (1, ()), (exact(1), ())),
        (mending.three_fail, (exact(0),), (exact("-1/10"),)),
        (mending.three_fail, (exact(1),), (exact("11/10"),)),
        (faulty.phenomenological_fail, (3, 2, HALF / 5, HALF / 5), (3, 2, HALF, exact("3/5"))),
        (faulty.phenomenological_fail, (7, 2, 0, 0), (7, 3, 0, 0)),
        (faulty.circuit_fail, (5, 4, exact("1/100")), (5, 5, exact("1/100"))),
        (faulty.mended_each_round_fail, (7, 12, 0, 0), (7, 13, 0, 0)),
    ):
        assert formula.applies(*inside)
        assert not formula.applies(*outside)


# From here on nothing is taken from the programs but the answers that are checked. States are
# lists of plain complex numbers, and gates are written out by hand.

Vector = list[complex]
X, Y, Z = ((0, 1), (1, 0)), ((0, -1j), (1j, 0)), ((1, 0), (0, -1))
ROOT = 0.5**0.5
ALONE: dict[str, Any] = {
    "hadamard": ((ROOT, ROOT), (ROOT, -ROOT)),
    "quarter": ((1, 0), (0, 1j)),
    "flip": X,
    "sign_flip": Z,
}


def on_one(vector: Vector, matrix: Any, place: int, count: int) -> Vector:
    """A matrix on one qubit. The first qubit is the largest place of the index."""
    bit = 1 << (count - 1 - place)
    return [
        matrix[bool(k & bit)][0] * vector[k & ~bit] + matrix[bool(k & bit)][1] * vector[k | bit]
        for k in range(len(vector))
    ]


def after_step(vector: Vector, step: tuple[Any, ...], count: int) -> Vector:
    name, *places = step
    if name != "controlled_not":
        return on_one(vector, ALONE[name], places[0], count)
    control, target = (1 << (count - 1 - place) for place in places)
    return [vector[k ^ target] if k & control else vector[k] for k in range(len(vector))]


def after_word(vector: Vector, word: str, count: int) -> Vector:
    for place, letter in enumerate(word.removeprefix("-")):
        if letter != "I":
            vector = on_one(vector, {"X": X, "Y": Y, "Z": Z}[letter], place, count)
    return [-x for x in vector] if word.startswith("-") else vector


def close(one: Vector, other: Vector) -> bool:
    return all(abs(a - b) < 1e-9 for a, b in zip(one, other, strict=True))


def test_tables_say_what_plain_vectors_say(tables: Any) -> None:
    """Circuits and measurements of X, Y, and Z at random, with signs, and the state after each."""
    dice = random.Random(1997)
    seen = {1: 0, 2: 0}  # How often a result was sure, and how often it was open.
    for _ in range(40):
        count = dice.randint(2, 5)
        table, vector = tables.start(count), [1 + 0j] + [0j] * (2**count - 1)
        for _ in range(4):
            for _ in range(dice.randint(1, 12)):
                name = dice.choice([*ALONE, "controlled_not"])
                places = dice.sample(range(count), 2 if name == "controlled_not" else 1)
                table = tables.apply(table, name, *places)
                vector = after_step(vector, (name, *places), count)
            word = dice.choice(["", "-"]) + "".join(dice.choice("IXYZ") for _ in range(count))
            if dice.random() < 1 / 3:  # A product of two checks, whose result is sure.
                word = (table[0] @ table[-1]).word
            results = tables.measure(table, tables.pauli(word))
            moved = after_word(vector, word, count)
            left = {}
            for result in (1, -1):
                part = [(a + result * b) / 2 for a, b in zip(vector, moved, strict=True)]
                chance = sum(abs(x) ** 2 for x in part)
                if chance > 1e-9:
                    left[result] = chance, [x / chance**0.5 for x in part]
            assert set(results) == set(left)
            seen[len(left)] += 1
            for result, (chance, after) in left.items():
                assert abs(float(results[result][0]) - chance) < 1e-9
                for check in results[result][1]:
                    assert close(after_word(after, check.word, count), after)
            result = dice.choice(list(left))
            table, vector = results[result][1], left[result][1]
    assert min(seen.values()) > 20


def test_one_part_of_a_lopsided_state_can_be_teleported(q: Any) -> None:
    """Its first qubit is moved, and the other two must notice nothing.

    A pair looks the same from both sides, so it cannot tell whether the parts were mixed up.
    """
    state = q.run(
        q.start(3),
        q.turned(0, exact("1/6")),
        q.controlled_not(0, 1),
        q.eighth(1),
        q.hadamard(2),
        q.controlled(q.turned(2, exact("1/3")), 0),
        q.quarter(0),
    )
    plain = {bits: complex(float(x.re), float(x.im)) for bits, x in state.items()}
    assert len(set(map(abs, plain.values()))) > 2
    found = use("quantum_information").teleported(state)
    assert len(found) == 4
    for chance, after in found.values():
        assert chance == exact("1/4")
        assert set(after) == set(plain)
        for bits, x in after.items():
            assert abs(complex(float(x.re), float(x.im)) - plain[bits]) < 1e-12


def test_a_phase_with_too_many_steps_is_refused() -> None:
    algorithms = use("quantum_algorithms")
    assert sum(algorithms.phase_found(exact("1/200"), 4).values()) == 1
    for share, count in (("1/200", 5), ("1/127", 1)):
        with pytest.raises(ChemError, match="steps around the circle"):
            algorithms.phase_found(exact(share), count)


def test_faulty_mending_refuses_what_it_cannot_sum_and_says_what_to_change() -> None:
    faulty = use("faulty_mending")
    for call, args in (
        (faulty.phenomenological_fail, (4, 1, HALF / 5, HALF / 5)),
        (faulty.phenomenological_fail, (3, 1, exact("3/5"), HALF / 5)),
        (faulty.phenomenological_fail, (5, 5, HALF / 5, HALF / 5)),
        (faulty.circuit_fail, (3, 0, HALF / 5)),
        (faulty.mended_each_round_fail, (3, 1, 0.1, HALF / 5)),
    ):
        with pytest.raises(ChemError, match="does not cover this case; it holds when: A line of 3"):
            call(*args)


def test_the_form_for_the_size_of_a_code_refuses_chances_it_was_not_fit_for() -> None:
    faulty = use("faulty_mending")
    threshold, factor = exact("0.0057"), exact("0.03")
    with pytest.raises(ChemError, match="odd whole number from 3"):
        faulty.scaled_fail(4, threshold, factor, exact("0.001"))
    with pytest.raises(ChemError, match="below the threshold"):
        faulty.scaled_fail(5, threshold, factor, threshold)
    with pytest.raises(ChemError, match="target loss is from 0 to 1"):
        faulty.distance_for(exact(2), threshold, factor, exact("0.001"))
    with pytest.raises(ChemError, match="so close to the threshold"):
        faulty.distance_for(exact("1e-6"), threshold, factor, threshold * exact("99999/100000"))


def _distance_step_by_step(faulty: Any, target: Any, threshold: Any, factor: Any, p: Any) -> int:
    """The smallest odd distance that meets the target, trying 3, 5, 7, ... in turn."""
    distance = 3
    while faulty.scaled_fail(distance, threshold, factor, p) > target:
        distance += 2
    return distance


def test_the_distance_for_a_target_is_the_smallest_that_meets_it() -> None:
    faulty = use("faulty_mending")
    threshold = exact("0.0057")
    cases = [
        (target, factor, threshold * share)
        for target in (exact("1e-3"), exact("1e-6"), exact("1e-12"), exact("3/100") / 2**20)
        for factor in (exact("0.03"), exact(1), exact(0), exact(-1))
        for share in (exact("1/10"), exact("1/2"), exact("9/10"), exact("99/100"))
    ]
    # A target met exactly at one distance: 0.03 (1/2)^3 at distance 5.
    cases.append((exact("0.03") / 8, exact("0.03"), threshold / 2))
    for target, factor, p in cases:
        expected = _distance_step_by_step(faulty, target, threshold, factor, p)
        assert faulty.distance_for(target, threshold, factor, p) == expected, (target, factor, p)


def test_a_distance_too_close_to_the_threshold_is_refused_after_few_sums(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    faulty = use("faulty_mending")
    calls = []
    scaled_fail = faulty.scaled_fail

    def counted(*args: Any) -> Any:
        calls.append(args[0])
        return scaled_fail(*args)

    monkeypatch.setattr(faulty, "scaled_fail", counted)
    threshold, factor = exact("0.0057"), exact("0.03")
    with pytest.raises(ChemError, match="no distance below 100001 does"):
        faulty.distance_for(exact("1e-6"), threshold, factor, threshold * exact("99999/100000"))
    # Trying each odd distance in turn took 50,000 exact powers and eight minutes.
    assert len(calls) < 40
    # Just within reach, the last distance that is allowed is found.
    p = threshold * exact("9999/10000")
    target = scaled_fail(100001, threshold, factor, p)
    assert faulty.distance_for(target, threshold, factor, p) == 100001


def test_the_sums_of_faulty_mending_agree_with_a_hand_count() -> None:
    """One round of 3 qubits, by hand: a bit is lost if two or three qubits flip."""
    faulty = use("faulty_mending")
    p = exact("1/10")
    assert faulty.phenomenological_fail(3, 1, p, p) == 3 * p**2 * (1 - p) + p**3
    assert faulty.phenomenological_fail(3, 1, 0, 0) == 0
    # Without any fault in a gate the circuit is the line itself, and lost nothing.
    assert faulty.circuit_fail(3, 2, 0) == 0


def test_a_mixed_check_and_y_faults_are_read_in_both_bases(mending: Any) -> None:
    noisy = use("fault_tolerant_surface_code")
    code = mending.Code(("YZ",), "ZY", "XY")
    p = exact("1/10")
    # A Y on the first qubit is invisible and flips X and Z. A Y on the
    # second qubit is visible and can be undone with the final reading.
    assert noisy.logical_failures(code, 1, 0, 0, p, p) == {
        "best": {"Z": (p, p), "X": (p, p)},
        "final_only": {"Z": (p, p), "X": (p, p)},
    }


def test_surface_faults_refuse_bad_chances_and_dependent_checks(mending: Any) -> None:
    noisy = use("fault_tolerant_surface_code")
    with pytest.raises(ChemError, match=r"^`x` must be a number, not True$"):
        noisy.logical_failures(mending.surface, 1, True, 0, 0, 0)
    for chance in ("1/10", None, exact("3/5"), quantity("1 m")):
        with pytest.raises(ChemError, match="exact unitless chances from 0 to 1/2"):
            noisy.logical_failures(mending.surface, 1, chance, 0, 0, 0)
    with pytest.raises(ChemError, match="one of the checks follows from the others"):
        mending.Code(("ZZI", "ZZI"), "IIX", "IIZ")


def test_noisy_rounds_improve_on_a_final_syndrome_alone(mending: Any) -> None:
    noisy = use("fault_tolerant_surface_code")
    faulty = use("faulty_mending")
    p, reading = exact("1/10"), exact("1/100")
    result = noisy.independent_failures(mending.three_copies, 2, p, 0, reading)
    loss = faulty.phenomenological_fail(3, 2, p, reading)
    effective = 2 * p * (1 - p)
    majority = 3 * effective**2 * (1 - effective) + effective**3
    assert result["best"] == {"Z": (loss, loss), "X": (0, 0)}
    assert result["final_only"] == {"Z": (majority, majority), "X": (0, 0)}
    assert loss < majority
    cut = noisy.independent_failures(mending.three_copies, 2, p, 0, reading, 0)
    assert cut["best"]["Z"] == (0, 1 - (1 - p) ** 6 * (1 - reading) ** 4)
    assert loss <= cut["best"]["Z"][1]


def test_the_cutoff_can_omit_every_history(mending: Any) -> None:
    noisy = use("fault_tolerant_surface_code")
    result = noisy.logical_failures(mending.Code((), "X", "Z"), 1, HALF, HALF, 0, 0, 0)
    assert result["best"] == {"Z": (0, 1), "X": (0, 1)}
    assert (
        noisy.retained_success.raw(mending.Code((), "X", "Z"), 1, HALF, HALF, 0, 0, 0, "best", "Z")
        == 0
    )
    with pytest.raises(ChemError, match="more than 200,000 retained fault histories"):
        noisy.independent_failures(noisy.surface_5, 2, HALF, HALF, HALF)


def test_crossing_for_a_different_code_and_noise_model(mending: Any) -> None:
    thresholds = use("code_thresholds")
    code = mending.five_qubits

    def family(distance: int) -> Any:
        return {5: code, 7: mending.steane}[distance]

    def noise(member: Any, distance: int) -> tuple[Any, ...]:
        assert member is family(distance)
        # 1/4 and 2p(1-p). The other root lies outside the requested range.
        return (exact("1/4"),) if distance == 5 else (0, 2, 0)

    low, high = thresholds.crossing(family, noise, 5)
    assert 2 * low * (1 - low) < exact("1/4") < 2 * high * (1 - high)
    assert high - low <= exact("1/1000000")
    with pytest.raises(ChemError, match="no crossing"):
        thresholds.crossing(family, noise, 5, low=exact("1/4"))


def test_crossing_refuses_more_than_one_tie_that_changes_sign(mending: Any) -> None:
    thresholds = use("code_thresholds")

    def family(_: int) -> Any:
        return mending.three_copies

    def noise(_: Any, distance: int) -> tuple[Any, ...]:
        # Difference is (p - 1/8)(p - 1/4) / 2.
        a, b = exact("1/8"), exact("1/4")
        constant = exact("1/2") + a * b / 2
        return (
            (exact("1/2"),)
            if distance == 3
            else (constant, 2 * constant - (a + b) / 2, constant + (1 - a - b) / 2)
        )

    with pytest.raises(ChemError, match="more than one crossing"):
        thresholds.crossing(family, noise, 3)


@pytest.mark.parametrize("value", ["0.1", None, quantity("1 m"), exact("3/4")])
def test_crossing_refuses_non_chances(value: Any) -> None:
    thresholds = use("code_thresholds")
    with pytest.raises(ChemError, match="exact unitless chances from 0 to 1/2"):
        thresholds.crossing(thresholds.repetition_code, thresholds.repetition_counts, 3, high=value)


def test_crossing_refuses_a_truth_value_for_a_chance() -> None:
    thresholds = use("code_thresholds")
    with pytest.raises(ChemError, match="`high` must be a number, not True"):
        thresholds.crossing(thresholds.repetition_code, thresholds.repetition_counts, 3, high=True)


def test_crossing_refuses_an_even_distance() -> None:
    thresholds = use("code_thresholds")
    with pytest.raises(ChemError, match="odd whole number"):
        thresholds.crossing(thresholds.repetition_code, thresholds.repetition_counts, 4)


def test_crossing_ignores_endpoint_ties_and_tangencies(mending: Any) -> None:
    thresholds = use("code_thresholds")
    code = mending.three_copies

    def noise(_: Any, d: int) -> tuple[Any, ...]:
        # Difference p(p - 1/8)^2(p - 1/4) / 2.
        return (
            (exact("1/2"),)
            if d == 3
            else tuple(exact(a) for a in ("1/2", "1023/512", "1553/512", "933/512", "403/512"))
        )

    low, high = thresholds.crossing(lambda _: code, noise, 3)
    assert low < exact("1/4") < high
    with pytest.raises(ChemError, match="no crossing"):
        thresholds.crossing(lambda _: code, noise, 3, high=exact("1/4"))


@pytest.mark.parametrize("basis, x, z", [("Z", exact("1/5"), 0), ("X", 0, exact("1/5"))])
def test_final_counts_match_the_exact_history_sum_for_two_rounds(
    mending: Any, basis: str, x: Any, z: Any
) -> None:
    thresholds = use("code_thresholds")
    noisy = use("fault_tolerant_surface_code")
    code = mending.five_qubits
    counts = thresholds.final_only_counts(code, 2, basis)
    predicted = thresholds.loss(counts, x + z)
    assert noisy.logical_failures(code, 2, x, z, 0, 0)["final_only"][basis] == (
        predicted,
        predicted,
    )


def test_repetition_at_fixed_storage_time_has_no_interior_crossing() -> None:
    thresholds = use("code_thresholds")

    def noise(code: Any, _: int) -> Any:
        return thresholds.final_only_counts(code, 2, "Z")

    with pytest.raises(ChemError, match="no crossing"):
        thresholds.crossing(thresholds.repetition_code, noise, 3)


def test_sizing_requires_a_chance_below_the_lower_crossing_bound() -> None:
    thresholds = use("code_thresholds")
    faulty = use("faulty_mending")
    bounds = thresholds.crossing(thresholds.repetition_code, thresholds.repetition_counts, 3)
    target, factor = exact("1/100"), exact("1/10")
    p = bounds[0] / 10
    assert faulty.distance_for(target, bounds, factor, p) == faulty.distance_for(
        target, bounds[0], factor, p
    )
    with pytest.raises(ChemError, match="below the threshold"):
        faulty.distance_for(target, bounds, factor, bounds[0])
