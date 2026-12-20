"""What can be done with states that cannot be copied: sending, hiding, and telling them apart.

A state can be moved but not copied, a qubit can carry two bits if its partner went ahead, and
whoever listens to a key leaves traces. All of it follows from sums of amplitudes.
"""

from itertools import product as _product

_entanglement = use("entanglement")
_m = use("matrices")
_q = use("qubits")
_superposition = use("superposition")
_one = turn(0)


def copied(circuit, state):
    """Whether a circuit on two qubits turns a state and a fresh 0 into two copies of the state."""
    if _q.count(state) != 1:
        raise ChemError("this copies the state of one qubit")

    # Run the circuit on the state beside a fresh 0, and compare
    # with two copies. An overlap whose square is 1 means the
    # same state, up to a phase of the whole that nobody can see.
    made = _q.run(_q.beside(state, _q.start(1)), *circuit)
    alike = _superposition.overlap(_q.beside(state, state), made)
    return alike.probability == 1


def _both_are_copied(circuit, one, other):
    """The circuit copies both states."""
    return copied(circuit, one) and copied(circuit, other)


@law(
    when=_both_are_copied,
    source=(
        "Wootters and Zurek (1982), doi:10.1038/299802a0, and Dieks (1982), "
        "doi:10.1016/0375-9601(82)90084-6"
    ),
)
def copies_only_what_can_be_told_apart(circuit, one, other):
    """Two states that one machine can copy are either the same or have nothing in common.

    A circuit keeps the overlap s of any two states. Two copies of each overlap by s times s, so s
    must equal its own square (Wootters and Zurek, Dieks).
    """
    alike = _superposition.overlap(one, other).probability
    return alike in (0, 1)


def teleported(state):
    """Move the first qubit of a state to a place that it never travels to.

    Two further qubits are added at the end: a pair, of which the last one is far away. The first
    qubit and the near half of the pair are measured, and the result, two bits, says how to turn the
    far one. The answer gives, for each result, its chance and the state of all other qubits, with
    the far one now in first place.
    """
    size = _q.count(state)
    near, far = size, size + 1

    # The state beside a pair. Its first qubit and the near half of
    # the pair are then read in the Bell way: a controlled flip and
    # a Hadamard, so that a plain measurement tells the four apart.
    whole = _q.beside(state, _entanglement.bell_states[0, 0])
    whole = _q.run(whole, _q.controlled_not(0, near), _q.hadamard(0))
    found = {}
    for (sign, other), (chance, after) in _q.measure(whole, 0, near).items():
        # Each result has its repair: a flip if the
        # second bit is 1, a sign flip if the first is.
        fixes = [_q.flip(far)] * other + [_q.sign_flip(far)] * sign
        after = _q.run(after, *fixes)

        # Keep the far qubit, put first, and the rest of
        # the state; drop the two that were measured.
        rest = {(bits[far], *bits[1:size]): x for bits, x in after.items()}
        found[sign, other] = chance, rest
    return found


def packed(first: int | bool, second: int | bool):
    """Two bits sent with one qubit, whose partner is there already (dense coding)."""
    if not {first, second} <= {0, 1}:
        raise ChemError(f"a bit is 0 or 1, unlike {first} and {second}")

    # The sender changes only their own half of the pair: a flip for
    # the second bit and a sign flip for the first. That turns it
    # into one of the four Bell states, and reading both names it.
    pair = _entanglement.bell_states[0, 0]
    sent = _q.run(pair, *[_q.flip(0)] * second, *[_q.sign_flip(0)] * first)
    return _q.chances(_q.run(sent, _q.controlled_not(0, 1), _q.hadamard(0)))


def best_guess(alike):
    """The best chance to tell which of two states was sent, if each is as likely (Helstrom).

    `alike` is the chance to take one for the other: the squared size of their overlap.
    """
    if not 0 <= alike <= 1:
        raise ChemError(f"the overlap of two states, squared, is from 0 to 1, not {alike}")
    return (1 + _m.best_root(1 - alike)) / 2


def guess_at(share, turned_by):
    """Guess between 0 and a state turned by a share, by measuring along a tilted direction."""

    def result(state):
        """The chances after turning back by `turned_by`,
        so that 0 lies along the tilted axis.
        """
        return _q.chances(_q.run(state, _q.turned(0, -turned_by)))

    # The two states to tell apart: 0, and 0 turned by the
    # share. Each is sent half of the time, and the guess
    # is right when 0 reads 0 and the other reads 1.
    one, other = _q.start(1), _q.run(_q.start(1), _q.turned(0, share))
    return (result(one).get((0,), 0) + result(other).get((1,), 0)) / 2


@law(
    always=(
        "Helstrom's bound holds for every turn of the second state and every direction to "
        "measure along."
    ),
    source="Helstrom, Quantum detection and estimation theory (1969), doi:10.1007/BF01007479",
)
def no_guess_is_better(share, turned_by):
    """No direction to measure along tells two states apart more often than the best guess."""
    alike = _superposition.overlap(_q.start(1), _q.run(_q.start(1), _q.turned(0, share)))
    found, best = guess_at(share, turned_by), best_guess(alike.probability)
    return found == best or found < best


# A key that is made of single qubits (Bennett and Brassard, 1984).


def _prepared(bit, kind):
    """A bit written in one of two kinds: as 0 and 1, or as the two even mixtures of both."""
    return _q.run(_q.basis(bit), *[_q.hadamard(0)] * kind)


def _read(state, kind):
    """The chances of reading a qubit in one kind:
    a Hadamard first, for the kind of mixtures.
    """
    return _q.chances(_q.run(state, *[_q.hadamard(0)] * kind))


def _some_are_read(share):
    """The share of the qubits that somebody reads on the way is from 0 to 1."""
    return 0 <= share <= 1


def _listen_on_the_way(share):
    """Send each bit in each kind, let somebody read it in either kind and send on what they saw."""
    wrong = exact(0)

    # A quarter of the cases each: the bit, and the kind it is sent in.
    # The receiver reads in the same kind, as only those bits are kept.
    for bit, kind in _product((0, 1), repeat=2):
        sent = _prepared(bit, kind)

        # Not listened to, the bit only comes out wrong
        # if the kind does not fit, which never happens.
        wrong += (1 - share) * _read(sent, kind).get((1 - bit,), 0)

        # Listened to, in either kind with even chance:
        # what the listener sees is sent on in their kind.
        for other in (0, 1):
            for (seen,), chance in _read(sent, other).items():
                passed_on = _prepared(seen, other)
                wrong += share * chance / 2 * _read(passed_on, kind).get((1 - bit,), 0)
    return wrong / 4


@reduction(
    of=_listen_on_the_way,
    when=_some_are_read,
    tried=[exact("1/10"), exact("1/3"), exact(1)],
    within=0,
)
def errors_in_the_key(share):
    """How many bits of the key differ if somebody reads this share of the qubits on the way.

    Only the bits that were sent and read in the same kind are kept. A listener does not know the
    kind, and guesses wrong half of the time. Half of these bits then come out wrong.
    """
    return share / 4


def secret_share(errors):
    """How much of the key can be made secret if this share of it is wrong (Shor and Preskill)."""
    if not 0 <= errors <= 1 / 2:
        raise ChemError(f"the share of errors is from 0 to 1/2, not {errors}")
    if errors == 0:
        return 1

    # The doubt per bit, in bits: the entropy of a coin that
    # comes up wrong with this chance. Making the key agree
    # costs that much, and making it secret costs as much again.
    doubt = -(errors * log(errors) + (1 - errors) * log(1 - errors)) / log(2)
    return 1 - 2 * doubt


# A controlled flip, which copies 0 and 1; and
# a qubit that is neither, with exact chances.
_copier = (_q.controlled_not(0, 1),)
_tilted = _q.run(_q.start(1), _q.turned(0, 1 / 6), _q.eighth(0))


@theorem
def nothing_copies_every_state():
    """A controlled flip copies 0 and 1. A mixture of both it turns into an entangled pair."""
    zero, one = _q.basis(0), _q.basis(1)
    mixture = _q.run(zero, _q.hadamard(0))
    made = _q.run(_q.beside(mixture, zero), *_copier)
    return (
        copies_only_what_can_be_told_apart(_copier, zero, one)
        and not copies_only_what_can_be_told_apart.applies(_copier, zero, mixture)
        and not _entanglement.stands_alone(made, 0)
    )


@theorem
def a_state_can_be_moved_without_travelling():
    """Each of the four results has the chance 1/4, so they say nothing about the state."""
    return all(
        chance == 1 / 4 and after == _tilted for chance, after in teleported(_tilted).values()
    )


@theorem
def even_its_entanglement_moves():
    """The qubit that is moved has a partner, and afterwards the far one has that partner.

    This shows it for every state at once: what is done to half of a pair says what is done to all
    states, as any state can be had by measuring the partner.
    """
    pair = _entanglement.bell_states[0, 0]
    return all(after == pair for _, after in teleported(pair).values())


@theorem
def without_the_two_bits_nothing_has_arrived():
    """Before the result is known, the far qubit looks the same whatever was sent."""

    def far(state):
        """What the far qubit looks like after the
        near side's gates, before any result is told.
        """
        whole = _q.beside(state, _entanglement.bell_states[0, 0])
        whole = _q.run(whole, _q.controlled_not(0, 1), _q.hadamard(0))
        return _entanglement.seen_from(whole, 2)

    return _m.same(far(_tilted), far(_q.basis(1))) and _m.same(far(_tilted), _m.identity(2) / 2)


@theorem
def one_qubit_can_bring_two_bits():
    """Each of the four pairs of bits arrives for
    sure, in one qubit that is sent (dense coding).
    """
    return all(
        packed(first, second) == {(first, second): 1}
        for first, second in _product((0, 1), repeat=2)
    )


@theorem
def states_that_overlap_cannot_be_told_apart_for_sure():
    """Between 0 and an even mixture, one is right in 85% of cases at best, and that is reached.

    Where the best chance comes from is checked too. The difference D of the two states, as
    matrices, has the values d and -d with d^2 = 1 - overlap, and the best guess is (1 + d) / 2.
    """

    def apart(share):
        """The square of the difference between
        the matrices of 0 and 0 turned by a share.
        """
        sent = [_entanglement.density(_q.run(_q.start(1), _q.turned(0, x))) for x in (0, share)]
        difference = sent[0] + sent[1] * -1
        return difference @ difference

    alike = _superposition.overlap(_q.start(1), _q.run(_q.start(1), _q.hadamard(0))).probability
    best = best_guess(alike)

    # The best direction lies as far to one side of both states as they leave room for.
    return (
        best == (1 + _m.root(1 / 2)) / 2
        and _m.same(apart(1 / 4), _m.identity(2) * (1 - alike))
        and _m.same(apart(1 / 3), _m.identity(2) * (2 * best_guess(1 / 4) - 1) ** 2)
        and guess_at(1 / 4, -1 / 8) == best
        and all(no_guess_is_better(1 / 4, exact(k) / 12) for k in range(12))
        and all(no_guess_is_better(1 / 3, exact(k) / 12) for k in range(12))
    )


@theorem
def listening_leaves_traces():
    """Whoever reads every qubit makes a quarter of the key wrong. Twice all is refused."""
    return errors_in_the_key(1) == 1 / 4 and not errors_in_the_key.applies(2)


@theorem
def a_key_is_safe_below_eleven_percent_of_errors():
    """So somebody may have read up to 44% of the qubits, and a secret key can still be made."""
    return (
        # At 11% the share of secret is still
        # above 0, and at 11.01% it is below.
        secret_share(exact("0.110")) > 0 > secret_share(exact("0.1101"))
        and secret_share(errors_in_the_key(exact("0.43"))) > 0
        and secret_share(errors_in_the_key(exact("0.45"))) < 0
        and secret_share(exact(0)) == 1
    )
