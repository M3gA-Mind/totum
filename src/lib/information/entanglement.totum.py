"""Entanglement: when a whole is known, and its parts are not.

Two systems are entangled if their state is not made by preparing each on its own, with no more than
shared dice to decide how. If the whole is fully known, this shows in the parts: each is then a
mixture. If the whole is itself a mixture, it takes more to tell.

`are_entangled` says whether two qubits are entangled, and `negativity` how much.

`matched_pairs` writes a known whole as one qubit and the rest, in states that always go together.
It does not split a whole into two parts of several qubits each.

States of qubits are dictionaries, as in `qubits`, and mixtures are matrices, as in `mixed_states`.
"""

from itertools import product as _product

_counting = use("counting")
_m = use("matrices")
_mixed = use("mixed_states")
_q = use("qubits")
_superposition = use("superposition")
_half = exact("1/2")


def density(state):
    """The matrix of a state of qubits."""
    return seen_from(state, *range(_q.count(state)))


def seen_from(state, *places):
    """The state of these qubits for someone who cannot reach the others."""
    for place in places:
        _counting.no_truth_values(place=place)
    if len(set(places)) != len(places) or not set(places) <= set(range(_q.count(state))):
        raise ChemError(f"there is no part made of qubits {places}, of {_q.count(state)}")
    if not _superposition.state_is_complete(state):
        raise ChemError("the chances of this state do not add up to 1")

    # Sort the outcomes by what the unseen qubits show. For each, what
    # is left of the seen qubits is a state on its own. Someone who
    # cannot see the rest gets a mixture of them: their matrices add.
    names = _q.rows(len(places))
    table = {}
    for bits, x in state.items():
        rest = tuple(b for k, b in enumerate(bits) if k not in places)
        table.setdefault(rest, {})[tuple(bits[p] for p in places)] = x
    first, *others = (
        _mixed.pure(_superposition.as_column(branch, names)) for branch in table.values()
    )
    for other in others:
        first = first + other
    return first


def shared_bits(state, *places):
    """How entangled these qubits are with the rest, if the whole is known: from 0 to one each."""
    return _mixed.entropy(seen_from(state, *places))


def _a_whole_state_and_parts_of_it(state, *places):
    """The chances of the state add up to 1, and the places are different qubits of it."""
    return (
        _superposition.state_is_complete(state)
        and len(set(places)) == len(places)
        and set(places) <= set(range(_q.count(state)))
    )


@law(
    when=_a_whole_state_and_parts_of_it,
    source=(
        "Wilde, From Classical to Quantum Shannon Theory, arXiv:1106.1445 (v8, 2019), "
        "§11.2, Theorem 11.2.1"
    ),
)
def stands_alone(state, *places):
    """In a state that is fully known, a part with a purity of 1 shares nothing with the rest."""
    return agrees(_mixed.purity(seen_from(state, *places)), 1)


def tangle(state, place):
    """How entangled one qubit is with all the others together: 0 if not at all, and 1 at most."""
    _counting.no_truth_values(place=place)
    return 2 * (1 - _mixed.purity(seen_from(state, place)))


def mirrored(rho):
    """The matrix of two qubits, with the rows and columns of the second one swapped.

    This is what time running backwards for only one of them would do.
    """
    rows = rho.rows
    if rho.shape != (4, 4):
        raise ChemError("this is for two qubits, so for a matrix of 4 rows")
    return _m.Matrix(
        [rows[2 * (i // 2) + j % 2][2 * (j // 2) + i % 2] for j in range(4)] for i in range(4)
    )


def are_entangled(rho):
    """Whether two qubits are entangled, also if their state is a mixture.

    Parts prepared on their own give another possible state when one of them is mirrored, and
    entangled ones do not (Peres). For two qubits that is the whole story (Horodecki).
    """
    _mixed.must_be_state(rho)
    return not _mixed.none_negative(mirrored(rho))


def pair_tangle(rho):
    """The same as `tangle` for two qubits in a mixture of at most two states (Wootters)."""
    _mixed.must_be_state(rho)

    # Wootters: multiply the matrix by its "spin-flipped" self, the
    # complex conjugate between two Pauli y matrices. With eigenvalues l1
    # and l2 of that product, the tangle is (sqrt(l1) - sqrt(l2)) squared,
    # which is l1 + l2 - 2 sqrt(l1 l2): the sum and the product of the
    # eigenvalues, read from `sums_of_products` without solving for them.
    both = _m.together(_m.pauli_y, _m.pauli_y)
    conjugate = rho.dagger.transpose
    once, twice, *rest = _mixed.sums_of_products(rho @ both @ conjugate @ both)
    if not all(agrees(x, 0) for x in rest):
        raise ChemError("this mixture has more than two states, which is not covered here")
    return once - 2 * _m.best_root(twice)


_VIDAL_WERNER = (
    "Guifre Vidal and Reinhard F. Werner, Computable measure of entanglement, Physical Review A "
    "65, 032314 (2002), doi:10.1103/PhysRevA.65.032314"
)

# Mirroring the state of two qubits keeps its chances adding up to 1, and the lowest one it can
# reach is -1/2, so every chance of the mirrored matrix lies between these two.
_LOWEST, _HIGHEST = exact("-501/1000"), exact("1001/1000")


def negativity(rho):
    """How much two qubits are entangled, by how far mirroring their state reaches below zero.

    The sizes of the negative chances of `mirrored`, added up, which is the same as half of what
    its chances add up to in size, less a half (Vidal and Werner). It is zero for a state that
    was prepared apart, a half for each of the four fully entangled ones, and nothing in between
    is left out, which is what `are_entangled` cannot say. Each chance is searched for, so the
    answer carries the bound of that search unless it is zero.
    """
    _mixed.must_be_state(rho)
    mirror = mirrored(rho)
    found = (_m.eigenvalue(mirror, k, _LOWEST, _HIGHEST) for k in range(4))
    return sum((abs(chance) - chance) / 2 for chance in found)


def log_negativity(rho):
    """What the negativity says in bits (Vidal and Werner).

    The chances of `mirrored`, added up in size, in bits: one bit for a fully entangled pair and
    nothing for a state prepared apart. Many copies of a state cannot be distilled into more
    fully entangled pairs than this, per copy.
    """
    return log(1 + 2 * negativity(rho)) / log(2)


def _a_pair_in_a_known_state(state):
    """Exactly two qubits, in a state whose chances add up to 1."""
    return (
        isinstance(state, dict) and _superposition.state_is_complete(state) and _q.count(state) == 2
    )


@law(when=_a_pair_in_a_known_state, source=_VIDAL_WERNER)
def a_known_pair_mirrors_its_tangle(state):
    """For two qubits in a known state, the tangle is four times the negativity squared.

    Mirroring a known pair takes one chance below zero, whose size is the root of the product of
    the two chances that either side sees on its own; the tangle is four times that product. So
    the two measures say the same thing here, while away from a known whole they need not.
    """
    return agrees(tangle(state, 0), 4 * negativity(density(state)) ** 2)


def _surely(x, what):
    """Whether a number that is zero or above is zero. One that only may be is refused."""
    if _m.is_zero(x):
        return True
    if isinstance(x, Quantity) and x.least <= 0:
        raise ChemError(f"{what} may be zero or not, within the error of this state")
    return False


def _halves(seen):
    """The chances and states of a qubit that is a mixture: two that no measurement confuses."""
    (up, across), (_, down) = seen.rows
    up, down = ((x * turn(0)).re for x in (up, down))
    size = (across * turn(0)).probability
    zero, one = (turn(0), turn(0) * 0), (turn(0) * 0, turn(0))
    if _surely(size, "what the two outcomes of this qubit have in common"):
        return (up, zero), (down, one)

    # The chances p solve p^2 - p + (up down - size) = 0. The column (p - down, across*) is the
    # state of the larger one, and (across, p - up) is that state too. Take the one that does not
    # come close to zero. The other state is at a right angle to it.
    larger = (1 + _m.best_root((up - down) ** 2 + 4 * size)) / 2
    first = (
        ((larger - down) * turn(0), (across * turn(0)).conjugate)
        if up >= down
        else (across * turn(0), (larger - up) * turn(0))
    )
    length = _m.best_root(first[0].probability + first[1].probability)
    first = tuple(x / length for x in first)
    second = (-first[1].conjugate, first[0].conjugate)
    return (larger, first), (1 - larger, second)


def matched_pairs(state, place):
    """A known whole as one qubit and the rest, always found in matching states (Schmidt's form).

    It gives one or two of (chance, state of the qubit, state of the others), the likelier first.
    The whole is the sum of each pair side by side, times the root of its chance. The states of one
    side are at right angles, and so are those of the other. A qubit that shares nothing has one
    pair. If both chances are 1/2, other pairs do as well, and these are not the only ones.

    The numbers are exact if the roots in them are, and have a bound if not. A state with an error
    is refused if that leaves open whether there is a second pair.
    """
    if isinstance(place, bool):
        raise ChemError(f"`place` must be a number, not {place!r}")
    seen = seen_from(state, place)
    found = []
    for chance, (zero, one) in _halves(seen):
        if _surely(chance, "the chance of one of the two pairs"):
            continue

        # What the others are left in when the qubit is found in this state.
        rest = {}
        for bits, x in state.items():
            others = bits[:place] + bits[place + 1 :]
            part = (one if bits[place] else zero).conjugate * x
            rest[others] = rest[others] + part if others in rest else part
        size = _m.best_root(chance)
        rest = {bits: x / size for bits, x in rest.items() if not _m.is_zero(x)}
        qubit = {(k,): x for k, x in enumerate((zero, one)) if not _m.is_zero(x)}
        found.append((chance, qubit, rest))
    if len(found) == 2 and found[0][0] < found[1][0]:
        found.reverse()
    return found


def _tangles(whole, *pairs):
    """Every tangle is from 0 to 1."""
    return all(0 <= tangle <= 1 for tangle in (whole, *pairs))


@law(
    when=_tangles,
    source=(
        "Coffman, Kundu and Wootters, Distributed Entanglement (2000), "
        "doi:10.1103/PhysRevA.61.052306"
    ),
)
def one_partner_at_a_time(whole, *pairs):
    """What a qubit shares with each other one adds up to at most what it shares with all.

    So a qubit that is fully entangled with one has nothing left for another (Coffman, Kundu, and
    Wootters). The case is the tangle with all the others, and then with each.
    """
    return agrees(sum(pairs), whole) or sum(pairs) < whole


def noisy_singlet(share):
    """The singlet with this share, and otherwise two qubits about which nothing is known."""
    # Mixing with the identity, divided by 4, adds
    # noise: each of the four outcomes equally likely.
    rho = density(singlet)
    return rho * share + _m.identity(4) * ((1 - share) / 4)


bell_states = {
    (a, b): _q.run(_q.basis(a, b), _q.hadamard(0), _q.controlled_not(0, 1))
    for a in (0, 1)
    for b in (0, 1)
}
"""The four states of two qubits that are as entangled as can be, by what they were made from."""

# Made from 1 and 1, the pair is (01 - 10) / sqrt(2):
# the singlet, whose two spins always disagree.
singlet = bell_states[1, 1]


def measure_bell(state, first, second):
    """Ask two qubits which of the four states they are in. They end up as the name of it."""
    # Undo the gates that made the pair. Each of the four states then
    # becomes the outcome it was made from, which a plain measurement reads.
    back = (_q.controlled_not(first, second), _q.hadamard(first))
    return _q.measure(_q.run(state, *back), first, second)


def cat(count):
    """All 0 and all 1 at once (Greenberger, Horne, and Zeilinger)."""
    # A Hadamard on the first qubit, then a chain of
    # controlled flips that copies it into all others.
    steps = (_q.controlled_not(k, k + 1) for k in range(count - 1))
    return _q.run(_q.start(count), _q.hadamard(0), *steps)


def lone_one(count):
    """A single 1 that could be at any of the qubits (Dur, Vidal, and Cirac call it W)."""
    _counting.no_truth_values(count=count)
    # Each outcome with a single 1 has the same amplitude,
    # 1/sqrt(count), so the chances add up to 1.
    size = _m.root(1 / count)
    return {tuple(int(j == k) for j in range(count)): size for k in range(count)}


@theorem
def a_pair_shares_one_whole_bit():
    """Each of the four states does. Qubits that were only put side by side share none."""
    # Two qubits each turned on their own, with
    # nothing done to both: they share nothing.
    apart = _q.run(_q.start(2), _q.hadamard(0), _q.turned(1, 1 / 3))
    return (
        all(abs(shared_bits(state, 0) - 1) < exact("1e-9") for state in bell_states.values())
        and all(tangle(state, 0) == 1 for state in bell_states.values())
        and stands_alone(apart, 0)
        and not stands_alone(singlet, 0)
    )


@theorem
def the_four_states_can_be_told_apart():
    """They share nothing, and measuring both qubits together names each for sure."""
    return all(
        {result: chance for result, (chance, _) in measure_bell(state, 0, 1).items()} == {name: 1}
        for name, state in bell_states.items()
    )


@theorem
def both_sides_share_the_same():
    """In a state that is fully known, a part is as uncertain as everything else put together."""
    # A state of three qubits, mixed up by a few gates chosen with no pattern.
    state = _q.run(_q.start(3), _q.turned(0, 1 / 3), _q.controlled_not(0, 1), _q.hadamard(2))
    state = _q.run(state, _q.controlled_not(1, 2), _q.eighth(2), _q.turned(1, 1 / 8, "x"))
    return all(
        _mixed.purity(seen_from(state, k))
        == _mixed.purity(seen_from(state, *(j for j in range(3) if j != k)))
        for k in range(3)
    )


@theorem
def seeing_a_part_is_the_partial_trace():
    """What one side sees, found by sorting outcomes,
    is the partial trace of the whole matrix.

    The partial trace is the usual way to forget
    a part of a system, so the two must agree.
    """
    state = cat(3)
    whole = density(state)
    return all(
        _m.same(seen_from(state, *keep), _mixed.part(whole, (2, 2, 2), keep))
        for keep in ((0,), (2,), (0, 2))
    )


@theorem
def losing_one_qubit_breaks_a_cat_but_not_a_lone_one():
    """What is left of the cat is as if a coin had picked all 0 or all 1."""
    return not are_entangled(seen_from(cat(3), 0, 1)) and are_entangled(
        seen_from(lone_one(3), 0, 1)
    )


@theorem
def the_laws_of_sharing_refuse_what_is_no_state_or_no_tangle():
    """A state that does not add up to 1, a missing qubit, and a tangle of 2 are refused."""
    whole = _q.run(_q.start(2), _q.hadamard(0))
    half = {(0, 0): exact(1) / 2}
    return (
        stands_alone.applies(whole, 0)
        and one_partner_at_a_time.applies(1, 1, 1)
        and not any(
            (
                stands_alone.applies(half, 0),
                stands_alone.applies(whole, 2),
                stands_alone.applies(whole, 0, 0),
                one_partner_at_a_time.applies(2, 0),
                one_partner_at_a_time.applies(1, -1),
            )
        )
    )


@theorem
def entanglement_cannot_be_shared_freely():
    """The cat shares all of it among the three at once, and the lone one all of it in pairs."""

    def shares(state):
        """The tangle of qubit 0 with the other two,
        then with qubit 1 alone, then with 2 alone.
        """
        return tangle(state, 0), *(pair_tangle(seen_from(state, 0, k)) for k in (1, 2))

    return (
        shares(cat(3)) == (1, 0, 0)
        and shares(lone_one(3)) == (8 / 9, 4 / 9, 4 / 9)
        and one_partner_at_a_time(*shares(cat(3)))
        and one_partner_at_a_time(*shares(lone_one(3)))
        and not one_partner_at_a_time(1, 1, 1)
    )


@theorem
def noise_destroys_entanglement_below_a_third():
    """Such a mixture is entangled exactly if over a third of it is the singlet (Werner)."""
    # Just above a third the mixture is entangled;
    # at a third, or with no singlet, it is not.
    third, little = 1 / 3, exact("1/1000000")
    return (
        are_entangled(noisy_singlet(third + little))
        and not are_entangled(noisy_singlet(third))
        and not are_entangled(noisy_singlet(exact(0)))
        and are_entangled(noisy_singlet(exact(1)))
    )


@theorem
def a_fully_entangled_pair_is_worth_one_whole_bit():
    """Each of the four has a negativity of a half, which is one bit, and two side by side none."""
    apart = density(_q.start(2))
    return (
        all(agrees(negativity(density(state)), _half) for state in bell_states.values())
        and all(agrees(log_negativity(density(state)), 1) for state in bell_states.values())
        and negativity(apart) == 0
        and log_negativity(apart) == 0
    )


@theorem
def noise_leaves_a_quarter_of_what_is_over_a_third():
    """A noisy singlet has a negativity of (3 share - 1) / 4 where that is above zero.

    Mirroring leaves three chances at (1 + share) / 4 and takes one to (1 - 3 share) / 4, so the
    measure vanishes at a third of a singlet. That is the same threshold as the one
    `noise_destroys_entanglement_below_a_third` finds from the criterion alone, and here it comes
    with how much is left on either side of it.
    """
    return (
        agrees(negativity(noisy_singlet(exact("1/2"))), exact("1/8"))
        and agrees(negativity(noisy_singlet(exact("3/4"))), exact("5/16"))
        and negativity(noisy_singlet(exact("1/3"))) == 0
        and negativity(noisy_singlet(exact(0))) == 0
    )


@theorem
def the_mirrored_tangle_asks_for_exactly_two_qubits():
    """It holds for each fully entangled pair, and three qubits are outside its range."""
    return all(
        a_known_pair_mirrors_its_tangle(state) for state in bell_states.values()
    ) and not a_known_pair_mirrors_its_tangle.applies(cat(3))


@theorem
def two_that_never_met_can_be_entangled():
    """Take two pairs, and measure one of each together. The other two are then entangled.

    Whichever of the four results is found, they are left in the state of that name (swapping).
    """
    # Qubits 0 and 1 are one pair, and 2 and 3 another.
    # Measure 1 and 2 together, and look at 0 and 3.
    both = _q.beside(bell_states[0, 0], bell_states[0, 0])
    before = seen_from(both, 0, 3)
    results = measure_bell(both, 1, 2)
    return (
        not are_entangled(before)
        and len(results) == 4
        and all(
            chance == 1 / 4 and _m.same(seen_from(after, 0, 3), density(bell_states[result]))
            for result, (chance, after) in results.items()
        )
    )


# Three qubits, mixed up by a few gates chosen with no pattern.
_mixed_up = _q.run(
    _q.start(3),
    *(_q.turned(0, 1 / 3), _q.controlled_not(0, 1), _q.hadamard(2), _q.controlled_not(1, 2)),
    *(_q.eighth(2), _q.turned(1, 1 / 8, "x")),
)

# Two that lean to some outcomes, with chances of 4/9, 4/9, and 1/9. The roots in their pairs are
# not quick to take exactly, so they come with a bound.
_leaning = {
    (0, 0): turn(0) * exact("2/3"),
    (0, 1): turn(1 / 4) * exact("2/3"),
    (1, 0): turn(1 / 3) * exact("1/3"),
}


def _put_back(pairs, place):
    """The whole again: each pair side by side, times the root of its chance, and all added up."""
    whole = {}
    for chance, qubit, rest in pairs:
        for ((bit,), x), (others, y) in _product(qubit.items(), rest.items()):
            bits = (*others[:place], bit, *others[place:])
            part = x * y * _m.best_root(chance)
            whole[bits] = whole[bits] + part if bits in whole else part
    return whole


@theorem
def the_matched_pairs_add_up_to_the_whole():
    """So nothing of the state is lost, not even a phase. Each side's states are at right angles."""

    def right(state, place):
        """Whether the pairs give the state back, and each side has states at right angles."""
        pairs, names = matched_pairs(state, place), _q.rows(_q.count(state))
        back = _put_back(pairs, place)
        overlaps = [
            (_superposition.overlap(a[side], b[side]), exact(int(i == j)))
            for (i, a), (j, b) in _product(enumerate(pairs), repeat=2)
            for side in (1, 2)
        ]
        return _m.same(
            _superposition.as_column(back, names), _superposition.as_column(state, names)
        ) and all(_m.same(_m.column(x), _m.column(y * turn(0))) for x, y in overlaps)

    return all(right(_mixed_up, place) for place in range(3)) and all(
        right(state, 0) for state in (_leaning, lone_one(3), *bell_states.values())
    )


@theorem
def the_chances_of_the_pairs_are_what_either_side_sees():
    """They are the eigenvalues of what one side sees, which `spectrum` finds without any pairs.

    The other side has the same ones, and zero for the rest. So both share equally many bits.
    """
    for state in (_leaning, lone_one(3)):
        small, large = (chance for chance, *_ in reversed(matched_pairs(state, 0)))
        others = _mixed.spectrum(seen_from(state, *range(1, _q.count(state))))
        seen = _mixed.spectrum(seen_from(state, 0))
        if not all(agrees(x, y) for x, y in ((small, seen[0]), (large, seen[1]))):
            return False
        if not (agrees(small, others[-2]) and agrees(large, others[-1])):
            return False
    return True


@theorem
def one_pair_means_that_nothing_is_shared():
    """A qubit put side by side with others has one pair, and an entangled one has two.

    With chances p and 1 - p, the tangle is 4 p (1 - p).
    """
    apart = _q.run(_q.start(2), _q.hadamard(0), _q.turned(1, 1 / 3))
    (sure, _, _), *more = matched_pairs(apart, 0)
    larger, smaller = (chance for chance, *_ in matched_pairs(_leaning, 1))
    return (
        sure == 1
        and not more
        and stands_alone(apart, 0)
        and agrees(4 * larger * smaller, tangle(_leaning, 1))
        and not stands_alone(_leaning, 1)
    )
