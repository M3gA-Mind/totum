"""Many particles of one kind, described by how many are in each state.

Asking "which electron is where" makes no sense. So a state here is a dictionary from the numbers in
each one-particle state, such as (1, 0, 1), to an amplitude, and two operators add or remove one
particle. The whole difference between fermions and bosons is in how these two fail to commute.

A fermion state is thus written like the outcome of qubits, and each operator is a string of Pauli
matrices (Jordan and Wigner). That is how a quantum computer holds electrons.
"""

from itertools import permutations as _permutations
from itertools import product as _product

_counting = use("counting")
_identical = use("identical_particles")
_ladder = use("ladder_states")
_m = use("matrices")
_superposition = use("superposition")

# The amplitude 1, and the amplitude 0.
_one, _none = turn(0), turn(0) * 0


def _must_be_places(places):
    """Refuse anything but a whole number of places, zero or more."""
    if not isinstance(places, int) or isinstance(places, bool) or places < 0:
        raise ChemError(f"there is a whole number of places, not {places}")


def empty(places):
    """No particles in any of so many one-particle states."""
    _must_be_places(places)
    return {(0,) * places: _one}


def how_many_places(state):
    """How many places a state has. All its parts must be about the same ones."""
    if not state:
        raise ChemError("nothing is in this state, not even the empty one")
    if len({len(numbers) for numbers in state}) != 1:
        raise ChemError("the parts of this state are not all about the same places")
    for numbers in state:
        if not all(
            (isinstance(number, int) and not isinstance(number, bool)) and number >= 0
            for number in numbers
        ):
            raise ChemError(f"each place holds a whole number of particles, unlike {numbers}")
    return len(next(iter(state)))


def _must_fit(place, state):
    """Refuse a place that the state does not have."""
    if state and not (
        (isinstance(place, int) and not isinstance(place, bool))
        and 0 <= place < how_many_places(state)
    ):
        raise ChemError(f"there is no place {place} among {how_many_places(state)}")


def _must_be_fermions(state):
    """Refuse a state with more than one fermion in a place."""
    for numbers in state:
        if not set(numbers) <= {0, 1}:
            raise ChemError(f"each place holds at most one fermion, unlike {numbers}")


def _with(numbers, place, number):
    """The same numbers, with the one at `place` changed to `number`."""
    return (*numbers[:place], number, *numbers[place + 1 :])


def add_fermion(place):
    """Add a fermion. The sign counts the fermions in earlier places that it has to pass."""
    _counting.no_truth_values(place=place)

    def operator(state):
        """The state after adding a fermion at `place`. A place already filled
        gives nothing."""
        found = {}
        _must_fit(place, state)
        _must_be_fermions(state)
        for numbers, x in state.items():
            if not numbers[place]:
                found[_with(numbers, place, 1)] = x * (-1) ** sum(numbers[:place])
        return found

    return operator


def remove_fermion(place):
    """Take a fermion away. Nothing at all is left if there was none."""
    _counting.no_truth_values(place=place)

    def operator(state):
        """The state after taking the fermion from `place`, where there is
        one."""
        found = {}
        _must_fit(place, state)
        _must_be_fermions(state)
        for numbers, x in state.items():
            if numbers[place]:
                found[_with(numbers, place, 0)] = x * (-1) ** sum(numbers[:place])
        return found

    return operator


def add_boson(place):
    """Add a boson. The size grows with how many are there already: bosons like company."""
    _counting.no_truth_values(place=place)

    def operator(state):
        """The state after adding a boson at `place`, times the root of the new
        number there."""
        found = {}
        _must_fit(place, state)
        for numbers, x in state.items():
            more = numbers[place] + 1
            found[_with(numbers, place, more)] = x * _m.best_root(more)
        return found

    return operator


def remove_boson(place):
    """Take a boson away."""
    _counting.no_truth_values(place=place)

    def operator(state):
        """The state after taking a boson from `place`, times the root of how
        many were there."""
        found = {}
        _must_fit(place, state)
        for numbers, x in state.items():
            here = numbers[place]
            if here:
                found[_with(numbers, place, here - 1)] = x * _m.best_root(here)
        return found

    return operator


def mixed(parts):
    """An operator that is a sum of others, each with an amplitude: a list of (amplitude, it)."""
    parts = list(parts)
    if not parts:
        raise ChemError("a sum of operators has at least one part")

    def operator(state):
        """Each part acts on the state, and the results add, each times its
        amplitude."""
        return _ladder.added(*(_ladder.scaled(act(state), size) for size, act in parts))

    return operator


def one_after_another(*operators):
    """Several operators as one. The last one named acts first, as in a product."""

    def operator(state):
        """The state after each operator in turn, from the last one named to the
        first."""
        for act in reversed(operators):
            state = act(state)
        return state

    return operator


def in_wave(wave, add):
    """Add a particle to a one-particle state that is spread over the places."""
    if not wave:
        raise ChemError("a wave is spread over at least one place")
    return mixed([(size, add(place)) for place, size in enumerate(wave)])


def as_matrix(operator, names):
    """An operator as a matrix over these states, which must hold all that it leads to."""
    if len(set(names)) != len(names):
        raise ChemError("a state is named twice, and a matrix has one row for each")

    # Column k is what the operator makes of the k-th state alone.
    columns = [operator({name: _one}) for name in names]
    if any(set(column) - set(names) for column in columns):
        raise ChemError("this operator leads to states that are not in the list")
    return _m.Matrix([column.get(name, _none) for column in columns] for name in names)


def fillings(places, particles):
    """Every way to put so many fermions into so many places."""
    _counting.no_truth_values(places=places, particles=particles)
    _must_be_places(places)
    return [n for n in _product((0, 1), repeat=places) if sum(n) == particles]


def determinant(rows):
    """The determinant of up to 7 rows, as the signed sum over every order."""
    if any(len(row) != len(rows) for row in rows):
        raise ChemError("a determinant needs as many rows as columns")
    if len(rows) > 7:
        raise ChemError(f"this adds up every order of the rows, so at most 7 rows, not {len(rows)}")
    total = _none

    # Each order of the columns adds a product, with a minus sign for an odd
    # number of swaps.
    for order in _permutations(range(len(rows))):
        swaps = sum(a > b for k, a in enumerate(order) for b in order[k + 1 :])
        term = _one * (-1) ** swaps
        for row, column in zip(rows, order, strict=True):
            term = term * row[column]
        total = total + term
    return total


def _ladders_for_fermions_or_bosons(add, remove, places, state, sign):
    """The number of places is a whole number from 1, and the sign is 1 for fermions or -1 for
    bosons."""
    return isinstance(places, int) and places >= 1 and sign in (1, -1)


@law(when=_ladders_for_fermions_or_bosons)
def swapped_signs(add, remove, places, state, sign):
    """remove(i) add(j) + sign add(j) remove(i) is 1 if i = j, and nothing otherwise.

    The sign is 1 for fermions and -1 for bosons. With it, two additions also cancel.
    """
    _counting.no_truth_values(places=places, sign=sign)

    def both(first, second):
        """`first` after `second`, plus `sign` times `second` after `first`."""
        return _ladder.added(
            first(second(state)), _ladder.scaled(second(first(state)), _one * sign)
        )

    return all(
        both(remove(i), add(j)) == (state if i == j else {}) and both(add(i), add(j)) == {}
        for i in range(places)
        for j in range(places)
    )


def two_sites(hop, push):
    """The energy of electrons on two atoms (Hubbard), as an operator.

    The places are up and down on the first atom, then on the second. An electron moves with
    `hop`, and two on one atom cost `push`.
    """
    # An electron of either spin hops to the other atom, and that lowers the
    # energy by `hop`.
    moves = [
        (_one * -hop, one_after_another(add_fermion(a), remove_fermion(b)))
        for a, b in ((0, 2), (2, 0), (1, 3), (3, 1))
    ]

    # Both spins on one atom cost `push`: each operator counts one of them, and
    # gives nothing if it is missing.
    pairs = [
        (
            _one * push,
            one_after_another(add_fermion(a), remove_fermion(a), add_fermion(b), remove_fermion(b)),
        )
        for a, b in ((0, 1), (2, 3))
    ]
    return mixed(moves + pairs)


_EXCHANGE = (
    "Anderson, Phys. Rev. 115, 2 (1959), doi:10.1103/PhysRev.115.2; the two-site spectrum and"
    " its large-U limit as in Koch, Exchange mechanisms, in Correlated Electrons (Forschungszentrum"
    " Julich, 2012), sections 3.1-3.2"
)


def exchange_splitting(hop, push):
    """How far the singlet of two electrons on two atoms lies below their triplet.

    The triplet cannot hop and has energy zero; the singlet has (U - sqrt(U^2 + 16 t^2)) / 2. So
    the splitting is (sqrt(U^2 + 16 t^2) - U) / 2, exactly, for the operator `two_sites`.
    """
    return (sqrt(push**2 + 16 * hop**2) - push) / 2


def _repulsive(splitting, hop, push):
    """Two electrons on one atom cost energy: the push is above zero."""
    return push > 0


@law(when=_repulsive, source=_EXCHANGE)
def superexchange(splitting, hop, push):
    """Two electrons on two atoms, one each, prefer opposite spins by J = 4 t^2 / U when the push
    U is strong: the singlet lowers its energy by hopping over and back, the triplet cannot.

    4 t^2 / U is the large-U limit, not the exact splitting: for any U > 0 the exact splitting
    lies between 4 t^2 / U - 16 t^4 / U^3 and 4 t^2 / U. Without a push (U <= 0) the electrons
    do not keep to one atom each and there is no exchange of this kind. Which sign a bond
    through an anion takes with its angle (Goodenough and Kanamori) is not described here.
    """
    coupling = 4 * hop**2 / push
    return coupling - 16 * hop**4 / push**3 <= splitting <= coupling


@theorem
def the_exact_splitting_lies_within_the_superexchange_bounds():
    """For every hop t and every push U > 0, the exact splitting is at most 4 t^2 / U and at
    least 4 t^2 / U - 16 t^4 / U^3: 4 t^2 / U is its limit for a strong push."""
    t, u = unknown("hop"), unknown("push")
    with given(u > 0):
        gap = exchange_splitting(t, u)
        below = show(gap <= 4 * t**2 / u)
        above = show(gap >= 4 * t**2 / u - 16 * t**4 / u**3)
        return below and above


@theorem
def the_two_site_operator_splits_singlet_and_triplet_by_the_exchange():
    """With t = 1 and U = 20 the operator's lowest level, the singlet, lies
    (sqrt(416) - 20) / 2, about 0.198, below the next, the triplet at zero; 4 t^2 / U = 0.2.
    """
    hop, push = exact(1), exact(20)
    matrix = as_matrix(two_sites(hop, push), fillings(4, 2))
    singlet = _m.eigenvalue(matrix, 0, exact(-1), exact("-1/10"))
    triplet = _m.eigenvalue(matrix, 1, exact("-1/20"), exact("1/20"))
    gap = exchange_splitting(hop, push)
    return (
        abs(triplet) < exact("1e-9")
        and abs(triplet - singlet - gap) < exact("1e-9")
        and superexchange(gap, hop, push)
        and not superexchange(4 * hop**2 / push * exact("1.1"), hop, push)
        and superexchange.applies(gap, hop, push)
        # With no push the electrons spread over both atoms; there are no fixed spins to couple.
        and not superexchange.applies(gap, hop, 0 * push)
    )


# Two one-particle waves to test with, each with chances that add up to 1: one
# spread over the first two places, one spread evenly over all three.
_waves = (
    (_m.root(1 / 2), _m.root(1 / 2) * turn(1 / 4), _none),
    (_m.root(1 / 3), _m.root(1 / 3) * turn(1 / 3), _m.root(1 / 3)),
)


@theorem
def fermions_swap_with_a_sign():
    """It holds for each of the 16 fillings of 4 places, and so for every sum of them."""
    # Every filling obeys the rule with the fermions' sign, and one breaks it
    # with the bosons'.
    return all(
        swapped_signs(add_fermion, remove_fermion, 4, {numbers: _one}, 1)
        for numbers in _product((0, 1), repeat=4)
    ) and not swapped_signs(add_fermion, remove_fermion, 4, {(1, 0, 0, 0): _one}, -1)


@theorem
def bosons_swap_without_one():
    """For up to 5 particles in each of 3 places. The rule for each number has the same form."""
    return all(
        swapped_signs(add_boson, remove_boson, 3, {numbers: _one}, -1)
        for numbers in _product((0, 1, 2, 5), repeat=3)
    )


@theorem
def no_state_holds_two_fermions():
    """Adding twice leaves nothing, also if the one-particle state is a wave (Pauli)."""
    wave = in_wave(_waves[1], add_fermion)
    once = wave(empty(3))
    return (
        _superposition.state_is_complete(once)
        and wave(once) == {}
        and add_fermion(0)(add_fermion(0)(empty(1))) == {}
        and _identical.exclusion(next(iter(once)))
    )


@theorem
def electrons_in_waves_are_a_determinant():
    """The amplitude to find two in two places is a determinant of the waves (Slater)."""
    first, second = (in_wave(wave, add_fermion) for wave in _waves)
    state = first(second(empty(3)))
    return all(
        state.get(tuple(int(k in (a, b)) for k in range(3)), _none)
        == determinant([[wave[a], wave[b]] for wave in _waves])
        for a, b in ((0, 1), (0, 2), (1, 2))
    )


@theorem
def two_places_give_what_identical_particles_says():
    """`identical_particles` adds the two ways by hand. Here the signs come from the operators."""
    (a, b, _), (c, d, _) = _waves

    def found(add):
        """The chance to find one particle in each of the first two places."""
        both = in_wave((a, b, _none), add)(in_wave((c, d, _none), add)(empty(3)))
        return both[(1, 1, 0)].probability

    return all(
        # That program names a place first, and halves the sum as either may be counted first.
        found(add) == 2 * _identical.both_found(a, b, c, d, fermions)
        for add, fermions in ((add_fermion, True), (add_boson, False))
    )


@theorem
def company_makes_bosons_twice_as_likely():
    """Two bosons are found in one state twice as often as two that can be told apart."""
    wave = in_wave((_m.root(1 / 2), _m.root(1 / 2)), add_boson)
    size = _m.root(1 / 2)  # Two particles in one state come with a factor of the root of 2.
    state = _ladder.scaled(wave(wave(empty(2))), size)
    return _superposition.chances(state) == {(2, 0): 1 / 4, (1, 1): 1 / 2, (0, 2): 1 / 4} and (
        add_boson(0)(add_boson(0)(empty(1)))[(2,)].probability == 2
    )


@theorem
def electrons_can_be_written_as_qubits():
    """Removing from place k is Z on every earlier qubit, and (X + i Y) / 2 on its own."""
    x, y, z = _m.pauli

    # X, Y and Z are the Pauli matrices of one qubit. (X + i Y) / 2 turns its 1
    # into a 0.
    one, lower = _m.identity(2), (x + y * turn(1 / 4)) / 2

    def string(k, places):
        """Removing from place k as a matrix: Z before it, the lowering one at
        it, 1 after."""
        total = _m.identity(1)
        for j in range(places):
            total = _m.together(total, z if j < k else lower if j == k else one)
        return total

    # The 8 fillings of three places, in the order of the outcomes of three
    # qubits.
    names = list(_product((0, 1), repeat=3))
    return all(
        _m.same(as_matrix(remove_fermion(k), names), string(k, 3))
        and _m.same(as_matrix(add_fermion(k), names), string(k, 3).dagger)
        for k in range(3)
    )


@theorem
def a_shared_pair_holds_two_atoms_together():
    """Two electrons on two atoms: the lowest energy is (U - root(U^2 + 16 t^2)) / 2.

    It lies below zero however strongly they push, because each can visit the other atom. That
    works only if their spins are opposite. Two with the same spin cannot move at all.
    """
    # A hop t = 1 and a push U = 6, in any one unit of energy.
    hop, push = exact(1), exact(6)
    energy = two_sites(hop, push)
    lowest = _m.eigenvalue(as_matrix(energy, fillings(4, 2)), 0, exact(-5), exact("1/7"))

    # Both electrons spin up: each holds the only place on the other atom that
    # it could move to.
    same_spin = energy({(1, 0, 1, 0): _one})
    return (
        abs(lowest - (push - sqrt(push**2 + 16 * hop**2)) / 2) < exact("1e-9")
        and lowest < 0
        and same_spin == {}
    )


@theorem
def the_swap_rule_has_whole_places_and_a_sign_of_one_or_minus_one():
    """Half a place, no places, and a sign of 2 are refused, and not found to fail."""
    one = {(1, 0, 0, 0): _one}
    return swapped_signs.applies(add_fermion, remove_fermion, 4, one, 1) and not any(
        swapped_signs.applies(add_fermion, remove_fermion, places, one, sign)
        for places, sign in ((exact("1/2"), 1), (0, 1), (4, 2))
    )
