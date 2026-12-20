"""What a quantum computer is faster at: asking a question once about everything, and waves.

Each algorithm here is run on exact amplitudes, so its chances are exact. A question is a function
of some bits, and asking it costs one step, however many answers the state holds at once. Measuring
gives only one of them, so the trick is always to let the wrong ones cancel first.
"""

from math import gcd as _gcd

_counting = use("counting")
_m = use("matrices")
_q = use("qubits")
_superposition = use("superposition")


def as_number(bits):
    """The number that these bits spell, with the largest place first."""
    number = 0
    for bit in bits:
        number = 2 * number + bit
    return number


def as_bits(number: int | bool, count):
    """A number written in so many bits."""
    _counting.no_truth_values(count=count)
    if number % 1 or not 0 <= number < 2**count:
        raise ChemError(f"{number} does not fit into {count} bits")
    return tuple(number >> k & 1 for k in reversed(range(count)))


def _everywhere(count):
    """A Hadamard on each qubit: from all 0 it makes an even sum of every outcome."""
    return [_q.hadamard(k) for k in range(count)]


def _must_be_asked(question):
    """Refuses a question that is not a function to call."""
    if not callable(question):
        raise ChemError(f"a question is a function that takes the bits, not {question!r}")


def asked(state, question):
    """The state after a question, whose answer reverses the sign where it is 1 (an oracle).

    `question` takes the bits and answers 0 or 1. Any function will do, as a sign that depends on
    the outcome alone always leaves the chances as they are.
    """
    _must_be_asked(question)
    return {bits: -x if question(bits) else x for bits, x in state.items()}


def added_into(state, inputs, function):
    """The state after a function of the first bits is added to the others, bit by bit (XOR).

    Doing it twice undoes it, so it never sends two outcomes to the same one.
    """
    _counting.no_truth_values(inputs=inputs)
    _must_be_asked(function)
    size = _q.count(state)
    if inputs not in range(1, size):
        raise ChemError(f"the function reads from 1 to {size - 1} of the {size} qubits")
    found = {}
    for bits, x in state.items():
        # The first bits are read as a number and given to the
        # function, and its answer, in bits, is added to the
        # rest, each bit flipping where the answer has a 1.
        rest = bits[inputs:]
        answer = as_bits(function(as_number(bits[:inputs])), len(rest))
        found[bits[:inputs] + tuple(a ^ b for a, b in zip(rest, answer, strict=True))] = x
    return found


def all_alike(count, question):
    """The chance to find only 0, after asking once (Deutsch and Jozsa).

    It is 1 if the question has the same answer for all bits, and 0 if half of the answers are 1.
    """
    # Hadamards make an even sum of every outcome, the question
    # reverses the signs of some, and Hadamards again add them
    # up at all 0. They add to the full size only if every sign
    # is alike, and cancel to nothing if half are reversed.
    state = asked(_q.run(_q.start(count), *_everywhere(count)), question)
    return _q.chances(_q.run(state, *_everywhere(count))).get((0,) * count, exact(0))


def hidden_bits(count, question):
    """The bits that a question adds up, found by asking once (Bernstein and Vazirani)."""
    # The same circuit. With a question that adds up some of the bits,
    # the signs it leaves are those of one outcome turned by Hadamards,
    # so the second Hadamards bring back that outcome itself.
    state = asked(_q.run(_q.start(count), *_everywhere(count)), question)
    return _q.chances(_q.run(state, *_everywhere(count)))


# Searching.


def _worth_it(count, steps):
    """There are 1 to 6 qubits, and at most 12 steps."""
    whole = (isinstance(count, int) and not isinstance(count, bool)) and (
        isinstance(steps, int) and not isinstance(steps, bool)
    )
    return whole and 1 <= count <= 6 and 0 <= steps <= 12


def _run_the_search(count, steps):
    """Run the circuit: ask, then reverse everything but the even sum, and measure all qubits."""
    # The wanted outcome: any one will do, so
    # take the bits of a third of the size.
    wanted = as_bits(2**count // 3, count)
    state = _q.run(_q.start(count), *_everywhere(count))
    for _ in range(steps):
        # One step: the question reverses the sign of the wanted
        # outcome. Then, between Hadamards, every outcome but all 0 has
        # its sign reversed, which mirrors the state about the even sum.
        state = asked(state, lambda bits: bits == wanted)
        state = asked(_q.run(state, *_everywhere(count)), any)
        state = _q.run(state, *_everywhere(count))
    return _q.chances(state).get(wanted, exact(0))


def _cosine_of_odd(once, times):
    """cos(times b) from cos(b), by cos((n + 1) b) = 2 cos(b) cos(n b) - cos((n - 1) b)."""
    # Start from cos(0 b) = 1 and cos(1 b) = cos(b),
    # and step up one multiple at a time.
    before, now = exact(1), once
    for _ in range(times - 1):
        before, now = now, 2 * once * now - before
    return now


@reduction(
    of=_run_the_search,
    when=_worth_it,
    tried=[(1, 1), (2, 1), (3, 2), (4, 3), (4, 6), (5, 4)],
    within=0,
)
def chance_to_find(count, steps):
    """The chance to find one wanted outcome among 2^count after asking so many times (Grover).

    Each step turns the state by the same angle towards the wanted one: the chance is
    sin^2((2 steps + 1) a), with sin^2(a) = 1 / 2^count. Written with whole powers, it is exact.
    """
    # sin^2(x) = (1 - cos(2 x)) / 2, and cos(2 a) = 1 - 2 sin^2(a).
    once = 1 - exact(2) / 2**count
    return (1 - _cosine_of_odd(once, 2 * steps + 1)) / 2


# Waves.


def fourier(*places):
    """The circuit that turns a number into a wave, whose phase turns that often (Fourier).

    It takes about n^2 / 2 gates for n qubits, where the sum itself has 4^n terms.
    """
    steps, count = [], len(places)

    # For each qubit, a Hadamard and then a turn by a half, a
    # quarter, an eighth, ... controlled by each qubit after it.
    # The swaps at the end put the qubits back in their order.
    for k, place in enumerate(places):
        steps.append(_q.hadamard(place))
        for j in range(k + 1, count):
            steps.append(_q.controlled(_q.phase_by(place, exact(1) / 2 ** (j - k + 1)), places[j]))
    for k in range(count // 2):
        steps.append(_q.swap(places[k], places[count - 1 - k]))
    return tuple(steps)


def _a_register(count):
    """The number of qubits is a whole number, one or more."""
    return isinstance(count, int) and count >= 1


@law(
    when=_a_register,
    source=("Shor (1997), doi:10.1137/S0097539795293172, §4, Quantum Fourier transforms"),
)
def is_a_fourier_sum(count):
    """The circuit gives each outcome y the amplitude exp(2 pi i x y / 2^n) / root(2^n)."""
    _counting.no_truth_values(count=count)
    size = 2**count

    # The Fourier sum written out as a matrix:
    # row y, column x, with the turn x y / 2^n.
    wanted = _m.Matrix([turn(exact(x * y) / size) for x in range(size)] for y in range(size))
    return _m.same(_q.as_matrix(count, *fourier(*range(count))), wanted * _m.root(exact(1) / size))


def phase_found(share, count):
    """The chances for each number, when a phase is measured with so many qubits (Kitaev).

    Each qubit controls a gate that turns the phase by `share` of a turn, done 1, 2, 4, ... times.
    The number found, over 2^count, is close to the share.

    The amplitudes are exact, so a share whose denominator is large, or has a large prime in it, is
    refused as too slow. 1/200 works with up to 4 qubits and not with 5, and 1/127 never does.
    """
    # Every number at once, and each qubit turns the phase by
    # `share` times its place value. The Fourier circuit run
    # backwards turns that wave back into the number it beats with.
    state = _q.run(_q.start(count), *_everywhere(count))
    for k in range(count):
        state = _q.run(state, _q.phase_by(k, share * 2 ** (count - 1 - k)))
    state = _q.run(state, *_q.undone(*fourier(*range(count))))
    return {as_number(bits): chance for bits, chance in _q.chances(state).items()}


# Factoring (Shor).


def _must_be_factored(number):
    """Refuses anything but a whole number from 3 up as the number to factor."""
    if not isinstance(number, int) or number < 3:
        raise ChemError(f"this factors whole numbers from 3 up, not {number}")


def _must_be_count(count, most):
    """Refuses a count of qubits that is not a whole number from 1 to `most`."""
    if not isinstance(count, int) or isinstance(count, bool) or not 1 <= count <= most:
        raise ChemError(f"`count` is from 1 to {most} qubits for the exponents here, not {count}")


def rounds_found(base, number, count=4):
    """The chances for each number, when the powers of a base are looked at as a wave.

    The powers of `base`, as the rest of a division by `number`, repeat after some steps r. The
    first `count` qubits hold every exponent at once. After the Fourier circuit only numbers near
    multiples of 2^count / r are left.

    With twice as many of these qubits as the number has bits, r can be read off every result whose
    fraction s / r cannot be shortened. With fewer it may fail, but not for 15, as each r divides
    2^count there. A state here may have 12 qubits in all, and so larger numbers are out of reach.
    """
    _must_be_factored(number)
    if not isinstance(base, int) or isinstance(base, bool):
        raise ChemError(f"the base is a whole number, not {base}")
    if _gcd(base, number) != 1:
        raise ChemError(f"{base} and {number} share a factor, so no power comes back to 1")

    # How many qubits it takes to write a power of the
    # base, as the rest of a division by `number`.
    size = (number - 1).bit_length()
    if size > 11:
        raise ChemError(f"{number} takes {size} qubits to write, and a state here has at most 12")
    _must_be_count(count, 12 - size)

    # Every exponent at once in the first qubits, and the
    # power for each written into the rest. Undoing the
    # Fourier circuit then shows how often the powers repeat.
    state = _q.run(_q.start(count + size), *_everywhere(count))
    state = added_into(state, count, lambda power: pow(base, power, number))
    state = _q.run(state, *_q.undone(*fourier(*range(count))))
    total = {}

    # Only the exponent qubits are read, so
    # add up the chances of everything else.
    for bits, chance in _q.chances(state).items():
        found = as_number(bits[:count])
        total[found] = total.get(found, exact(0)) + chance
    return total


def steps_to_repeat(base, number, found, count=4):
    """The number of steps after which the powers repeat, read off one result, or None.

    The result over 2^count is close to a fraction s / r, and the closest with r below `number` is
    taken. The powers themselves say whether r is right, so a wrong guess is never believed.
    """
    _counting.no_truth_values(base=base)
    _must_be_factored(number)
    _must_be_count(count, 12)
    if isinstance(found, bool) or found not in range(2**count):
        raise ChemError(f"a result is from 0 to {2**count - 1}, not {found}")

    # The closest fraction s / r with r below
    # `number`, found by continued fractions.
    r = (exact(found) / 2**count).limit_denominator(number - 1).denominator
    return r if pow(base, r, number) == 1 else None


def factors(base, number, found, count=4):
    """Two factors of a number from one result, or None if this result does not give any."""
    _counting.no_truth_values(base=base)
    r = steps_to_repeat(base, number, found, count)
    if r is None or r % 2:
        return None

    # If base^r is 1, then base^(r/2) - 1 times base^(r/2) + 1 is
    # a multiple of the number. When neither is itself a multiple,
    # each shares a factor with it, which Euclid's gcd finds.
    half = pow(base, r // 2, number)
    pair = sorted((_gcd(half - 1, number), _gcd(half + 1, number)))
    return tuple(pair) if pair[0] > 1 and pair[0] * pair[1] == number else None


@theorem
def one_question_tells_constant_from_balanced():
    """All 2 constant and all 70 balanced questions about 3 bits. Without it, up to 5 are needed."""
    # The 256 tables of answers for 3 bits, one bit for each of
    # the 8 inputs. Those with no 1s or all 1s are constant,
    # and those with four are balanced. Others are not asked.
    sure = {0: 0, 1: 0}
    for table in range(256):
        ones = table.bit_count()
        if ones in (0, 4, 8):
            chance = all_alike(3, lambda bits, table=table: table >> as_number(bits) & 1)
            if chance != int(ones != 4):
                return False
            sure[int(ones != 4)] += 1
    return sure == {0: 70, 1: 2}


@theorem
def a_hidden_sum_is_found_at_once():
    """Each of the 32 sums of 5 bits. One question to a machine that says only one answer tells
    at most one bit."""
    return all(
        hidden_bits(5, lambda bits, s=secret: sum(a & b for a, b in zip(bits, s, strict=True)) % 2)
        == {secret: 1}
        for secret in _q.outcomes(5)
    )


@theorem
def one_step_finds_one_of_four():
    """Without a quantum computer one question finds it half of the time, if one may then guess."""
    return chance_to_find(2, 1) == 1 and chance_to_find(2, 0) == 1 / 4


@theorem
def searching_too_long_loses_it_again():
    """Among 16, three steps find it in 96% of cases and six in 2%. A thousand were not tried."""
    return (
        chance_to_find(4, 3) > exact("0.96")
        and chance_to_find(4, 6) < exact("0.03")
        and not chance_to_find.applies(4, 1000)
    )


@theorem
def a_search_takes_about_the_root_of_the_size():
    """After the whole number below pi/4 times the root of the size, the chance is over 94%."""
    return all(chance_to_find(n, int(middle_)) > exact("0.94") for n, middle_ in ((4, 3), (6, 6)))


@theorem
def a_few_gates_make_a_fourier_sum():
    """The circuit for 1 to 4 qubits gives the Fourier sum exactly.

    So a few gates do what a sum of 4^n terms would:
    that is where the speed of Shor's method comes from.
    """
    return all(is_a_fourier_sum(count) for count in (1, 2, 3, 4)) and not is_a_fourier_sum.applies(
        0
    )


@theorem
def a_register_has_whole_qubits_and_at_least_one():
    """No qubits, and half of one, are not a register, so the law refuses them."""
    return is_a_fourier_sum.applies(1) and not any(
        is_a_fourier_sum.applies(count) for count in (0, -1, exact("1/2"))
    )


@theorem
def a_phase_that_fits_is_found_for_sure():
    """One that does not fit is found to the nearest number in at least 4 / pi^2 of cases."""
    nearest = phase_found(1 / 3, 4)
    return (
        phase_found(5 / 16, 4) == {5: 1}
        and max(nearest, key=nearest.get) == 5
        and nearest[5] > 4 / pi**2
    )


@theorem
def fifteen_is_three_times_five():
    """The powers of 7 repeat after 4 steps. Half of the results show it, and give the factors."""
    # 7^1, 7^2, 7^3, 7^4 leave 7, 4, 13, 1 when divided by 15. With 16 exponents
    # and 4 steps to repeat, only the multiples of 16 / 4 can be found.
    chances = rounds_found(7, 15)
    useful = sum(chance for found, chance in chances.items() if factors(7, 15, found) == (3, 5))
    return chances == {0: 1 / 4, 4: 1 / 4, 8: 1 / 4, 12: 1 / 4} and useful == 1 / 2


@theorem
def no_result_gives_wrong_factors():
    """Every base for 15 and every result: the answer is right or there is none."""
    return all(
        factors(base, 15, found) in (None, (3, 5))
        for base in range(2, 15)
        if _gcd(base, 15) == 1
        for found in range(16)
    )
