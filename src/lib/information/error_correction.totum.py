"""How a qubit is protected, although it cannot be copied and must not be looked at.

One qubit is spread over several, so that no single one of them knows anything about it. A few
products of Pauli matrices are then measured, the checks. They say what went wrong, and nothing
about the state. Each error is a product too, and the ones that a code can mend are found by asking
which errors give the same results but need different repairs.

Words such as "XZI" are read by `stabilizers`.
"""

from itertools import combinations as _combinations
from itertools import product as _product

_counting = use("counting")
_entanglement = use("entanglement")
_q = use("qubits")
_stabilizers = use("stabilizers")
_superposition = use("superposition")

# A word such as "XZI" read as a product of
# Pauli matrices, one letter for each qubit.
_pauli = _stabilizers.pauli


class Code:
    """Some checks that commute, and the two products that act as X and Z on what is kept inside."""

    def __init__(self, checks, flip, sign_flip):
        """Read the words, and refuse checks that cannot all be sure at once."""
        if not isinstance(checks, tuple | list):
            raise ChemError(f"the checks of a code are a list of words, not {checks!r}")
        self.checks = tuple(_pauli(word) for word in checks)
        self.flip, self.sign_flip = _pauli(flip), _pauli(sign_flip)
        self.count = self.flip.count

        # Every check must commute with every other and with the
        # two kept products: then all checks can be sure at once,
        # and measuring them disturbs nothing that is kept.
        both = (*self.checks, self.flip, self.sign_flip)
        if len({one.count for one in both}) != 1:
            raise ChemError("the checks of a code are all about the same number of qubits")
        if not all(a.commutes_with(b) for a in self.checks for b in both):
            raise ChemError(
                "the checks of a code must commute with each other and with what it keeps"
            )
        if len(self.checks) != self.count - 1:
            raise ChemError(f"to keep one qubit in {self.count} takes {self.count - 1} checks")
        if not _stabilizers.are_independent(self.checks):
            raise ChemError("one of the checks follows from the others, so it says nothing new")
        if self.flip.commutes_with(self.sign_flip):
            raise ChemError("the flip and the sign flip of what is kept must not commute")

    def signs(self, error):
        """What the checks show after an error: 1 for each one whose result is reversed."""
        return tuple(int(not check.commutes_with(error)) for check in self.checks)

    def is_harmless(self, error):
        """Whether an error leaves every state that is kept as it is: it is a product of checks."""
        return _stabilizers.product_of(self.checks, error) is not None


# Three copies: the checks compare neighbours, so a
# flip of one qubit shows. A reversed sign does not.
three_copies = Code(("ZZI", "IZZ"), "XXX", "ZII")

# Five qubits, each check the same word moved one place along.
five_qubits = Code(("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"), "XXXXX", "ZZZZZ")

# Steane's seven qubits: the X checks and the
# Z checks follow the same three patterns.
steane = Code(
    ("IIIXXXX", "IXXIIXX", "XIXIXIX", "IIIZZZZ", "IZZIIZZ", "ZIZIZIZ"), "XXXXXXX", "ZZZZZZZ"
)

# Shor's nine qubits: three groups of three. The Z checks find a flip
# inside a group, and the X checks compare the signs of the groups.
shor = Code(
    (
        "ZZIIIIIII",
        "IZZIIIIII",
        "IIIZZIIII",
        "IIIIZZIII",
        "IIIIIIZZI",
        "IIIIIIIZZ",
        "XXXXXXIII",
        "IIIXXXXXX",
    ),
    "ZZZZZZZZZ",
    "XXXXXXXXX",
)

# Nine qubits in a square, read row by row. Each check touches neighbours only, which makes it fit
# for a chip. X along a row and Z along a column act on what is kept.
surface = Code(
    (
        "XXIXXIIII",
        "IIIIXXIXX",
        "IIXIIXIII",
        "IIIXIIXII",
        "IZZIZZIII",
        "IIIZZIZZI",
        "ZZIIIIIII",
        "IIIIIIIZZ",
    ),
    "XXXIIIIII",
    "ZIIZIIZII",
)


def errors_on(count, most, letters="XYZ"):
    """Every error on at most so many of the qubits, also none at all."""
    _counting.no_truth_values(count=count, most=most)
    if not 0 <= most <= count:
        raise ChemError(f"there are errors on from 0 to {count} qubits, not {most}")

    # Choose how many qubits go wrong, which ones,
    # and which of the letters each one gets.
    for many in range(most + 1):
        for places in _combinations(range(count), many):
            for kinds in _product(letters, repeat=many):
                word = ["I"] * count
                for place, kind in zip(places, kinds, strict=True):
                    word[place] = kind
                yield _pauli("".join(word))


@law(
    always=(
        "The condition of Knill and Laflamme for a stabilizer code: it holds for any set of Pauli "
        "errors, which are all the errors that need be checked."
    ),
    source=(
        "Knill and Laflamme, Theory of quantum error-correcting codes (1997), "
        "doi:10.1103/PhysRevA.55.900"
    ),
)
def can_mend(code, errors):
    """Any two errors look different to the checks, or the same repair serves for both.

    What a code can mend for these errors, it can mend for every sum of them, as a measurement of
    the checks leaves only one. The sum may be any small turn of a qubit (Knill and Laflamme).
    """
    # Remember the first error seen for each result of the checks.
    # A later error with the same result gets the same repair, so
    # the two together must change nothing that is kept.
    seen = {}
    for error in errors:
        first = seen.setdefault(code.signs(error), error)
        if first is not error and not code.is_harmless(first @ error):
            return False
    return True


def distance(code, most=4):
    """On how many qubits an error must be that no check sees and that changes what is kept."""
    _counting.no_truth_values(most=most)
    # If every check is pure X or pure Z, the two parts of any unseen error are
    # separately unseen. If both parts are harmless, so is their product.
    kinds = ("X", "Z") if all(not (check.x and check.z) for check in code.checks) else ("XYZ",)
    for many in range(1, min(most, code.count) + 1):
        for places in _combinations(range(code.count), many):
            for letters in kinds:
                for chosen in _product(letters, repeat=many):
                    x = sum(
                        1 << k for k, letter in zip(places, chosen, strict=True) if letter != "Z"
                    )
                    z = sum(
                        1 << k for k, letter in zip(places, chosen, strict=True) if letter != "X"
                    )
                    error = _stabilizers.Pauli(code.count, x, z)
                    if not (
                        error.commutes_with(code.flip) and error.commutes_with(code.sign_flip)
                    ) and all(error.commutes_with(check) for check in code.checks):
                        return many
    raise ChemError(f"no error on up to {most} qubits goes unseen; look at more")


def _table_of(code, bit):
    """The table of the state in which a code keeps 0 or 1."""
    # The kept state is sure for every check, and for the sign
    # flip of what is kept with the sign +1 for 0 and -1 for 1.
    # Adding 2 to the power multiplies by i squared, which is -1.
    sign = _stabilizers.Pauli(
        code.count, code.sign_flip.x, code.sign_flip.z, code.sign_flip.power + 2 * bit
    )
    return (*code.checks, sign)


# Three copies on the full state, where one can see what happens.


def _must_have(state, count):
    """Refuses a state that is not about this many qubits."""
    if _q.count(state) != count:
        raise ChemError(f"this needs a state of {count} qubits, not {_q.count(state)}")


def spread(state):
    """One qubit spread over three: a|0> + b|1> becomes a|000> + b|111>. It is no copy."""
    _must_have(state, 1)
    return _q.run(_q.beside(state, _q.start(2)), _q.controlled_not(0, 1), _q.controlled_not(0, 2))


def looked_after(state):
    """Compare neighbours with two more qubits, look at those only, and flip back what is wrong.

    The answer has, for each result of the two, its chance and the state of the three after that.
    """
    _must_have(state, 3)

    # Qubit 3 learns whether qubits 0 and 1 differ, and qubit 4
    # whether 1 and 2 do. Which of the two disagree points at the one
    # qubit that was flipped, without saying what any of them holds.
    compare = [_q.controlled_not(a, b) for a, b in ((0, 3), (1, 3), (1, 4), (2, 4))]
    wrong = {(0, 0): None, (1, 0): 0, (1, 1): 1, (0, 1): 2}
    found = {}
    results = _q.measure(_q.run(_q.beside(state, _q.start(2)), *compare), 3, 4)
    for result, (chance, after) in results.items():
        # Drop the two helper qubits and flip back
        # the qubit that the results point at.
        rest = {bits[:3]: x for bits, x in after.items()}
        repair = [] if wrong[result] is None else [_q.flip(wrong[result])]
        found[result] = chance, _q.run(rest, *repair)
    return found


def _are_the_same(one, other):
    """Whether two states differ at most by a phase of the whole, which nobody can see."""
    return _superposition.overlap(one, other).probability == 1


def _is_a_chance(chance):
    """The chance that a qubit flips is from 0 to 1."""
    return 0 <= chance <= 1


def _flip_in_every_way(chance):
    """Flip the three qubits in each of the eight ways, look after them, and add up the failures."""
    # A qubit with no special pattern, turned by a sixth and then by
    # an eighth, so its chances are exact. Each of the eight ways to
    # flip the three has its chance, which adds up to failure.
    kept = _q.run(_q.start(1), _q.turned(0, 1 / 6), _q.eighth(0))
    failed = exact(0)
    for which in _product((0, 1), repeat=3):
        flips = [_q.flip(k) for k, one in enumerate(which) if one]
        ((_, after),) = looked_after(_q.run(spread(kept), *flips)).values()
        if not _are_the_same(after, spread(kept)):
            failed += chance ** sum(which) * (1 - chance) ** (3 - sum(which))
    return failed


@reduction(
    of=_flip_in_every_way,
    when=_is_a_chance,
    tried=[exact("1/100"), exact("1/4"), exact("3/4"), exact(1)],
    within=0,
)
def three_fail(chance):
    """The chance that three qubits lose what they keep, if each is flipped with this chance.

    Two or three of them must be flipped. Below one half this is less than for one qubit alone.
    """
    return 3 * chance**2 * (1 - chance) + chance**3


# The same qubit to keep, for the theorems below.
_kept = _q.run(_q.start(1), _q.turned(0, 1 / 6), _q.eighth(0))


@theorem
def three_qubits_mend_a_flip_and_not_a_sign():
    """Against flips they work. A reversed sign on one of them goes unseen and does its harm."""
    # The three errors that flip one qubit,
    # and then all nine errors on one qubit.
    flips = list(errors_on(3, 1, "X"))
    return (
        can_mend(three_copies, flips)
        and not can_mend(three_copies, errors_on(3, 1))
        and distance(three_copies) == 1
    )


@theorem
def four_codes_mend_any_error_on_one_qubit():
    """Codes of 5, 7, 9, and 9 qubits. Each of the errors on one qubit is tried.

    Five are the fewest that can. This is quoted and not shown here (Knill and Laflamme, Phys. Rev.
    A 55, 900, 1997). What mends any one error also survives the loss of any two qubits whose places
    are known. So with four, each half would hold the whole state, and that would be a copy.
    """
    codes = (five_qubits, steane, shor, surface)
    return all(can_mend(code, errors_on(code.count, 1)) and distance(code) == 3 for code in codes)


@theorem
def none_of_them_mends_two():
    """Nine qubits are too few for any two errors, whichever of these codes they are used for."""
    return not any(
        can_mend(code, errors_on(code.count, 2)) for code in (five_qubits, steane, shor, surface)
    )


@theorem
def five_qubits_have_no_room_to_spare():
    """Each of the 15 errors on one qubit, and none, has its own of the 16 results."""
    return len({five_qubits.signs(error) for error in errors_on(5, 1)}) == 16


@theorem
def a_small_turn_becomes_a_whole_flip_or_none():
    """An error need not be a flip. The checks make it one, or undo it, and then it is mended.

    The middle qubit is turned by a sixth of a whole turn here, whose chances are exact. For any
    other angle the reason is the same: the turned qubit is a sum of one that is flipped and one
    that is not, and the checks keep one of the two.
    """
    turned_ = _q.run(spread(_kept), _q.turned(1, 1 / 6, "x"))
    results = looked_after(turned_)
    return (
        set(results) == {(0, 0), (1, 1)}
        and all(_are_the_same(after, spread(_kept)) for _, after in results.values())
        and sum(chance for chance, _ in results.values()) == 1
    )


@theorem
def no_single_qubit_knows_what_is_kept():
    """In Steane's code each qubit alone is a coin toss, whether 0 or 1 is kept."""
    return all(
        _stabilizers.chances(_table_of(steane, bit), place) == {(0,): 1 / 2, (1,): 1 / 2}
        for bit in (0, 1)
        for place in range(steane.count)
    )


@theorem
def three_are_worse_than_one_if_flips_are_likely():
    """Below one flip in two, three copies fail less
    often than one qubit; above it, more often.

    A code only helps when errors are rare enough, here at
    one in a hundred it fails three in ten thousand times.
    A chance of 2 is no chance, so the formula refuses it.
    """
    return (
        three_fail(1 / 100) < exact("0.0003")
        and three_fail(1 / 2) == 1 / 2
        and three_fail(3 / 4) > 3 / 4
        and not three_fail.applies(2)
    )


@theorem
def the_kept_qubit_is_spread_and_not_copied():
    """If it were copied, each of the three would be the state itself. Each has lost its phase."""
    # The upper right entry of the matrix holds the phase
    # between 0 and 1. For one of the three qubits alone it
    # is 0: that part of the state is spread over all three.
    alone = _entanglement.seen_from(spread(_kept), 0)
    return alone.rows[0][1] == 0 and not _entanglement.stands_alone(spread(_kept), 0)
