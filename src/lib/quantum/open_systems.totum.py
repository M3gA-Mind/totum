"""Systems that their surroundings touch: how energy and phase leak out.

Nothing real is alone. Whatever happens to a system together with surroundings that nobody looks at
can be written as a list of matrices, like a measurement whose result is not read. Two times matter
for a qubit: how long it keeps its energy (T1), and how long its phase (T2).

States are matrices, as in `mixed_states`, and 0 is the state of lower energy.
"""

from itertools import product as _product

from totum.numbers.units import middle

_m = use("matrices")
_measurement = use("measurement")
_mixed = use("mixed_states")
_simulation = use("simulation")
_half = exact("1/2")

# The amplitude 1, and the amplitude 0.
_one, _none = turn(0), turn(0) * 0


def _must_be_share(share):
    """Refuse a share below 0 or above 1."""
    if not 0 <= share <= 1:
        raise ChemError(f"a share is from 0 to 1, not {share}")


def loss(share):
    """The qubit gives its energy away with this chance, as an atom that may emit a photon."""
    _must_be_share(share)

    # One matrix leaves the qubit as it is, and fades 1 by what may leak; the
    # other takes 1 to 0.
    kept, lost = _m.best_root(1 - share), _m.best_root(share)
    return [_m.diagonal(_one, kept), _m.Matrix([[_none, lost], [_none, _none]])]


def blur(share):
    """The phase between 0 and 1 is lost by this share, and the energy is kept."""
    _must_be_share(share)

    # Either nothing happens, or the sign of 1 flips, with the chance share / 2.
    half = share / 2
    return [_m.identity(2) * _m.best_root(1 - half), _m.pauli_z * _m.best_root(half)]


def scramble(share):
    """With this chance the qubit is replaced by one about which nothing is known."""
    _must_be_share(share)

    # Each Pauli matrix acts with the chance share / 4. The four together, each
    # with the chance 1/4, leave a qubit about which nothing is known.
    each = share / 4
    return [
        _m.identity(2) * _m.best_root(1 - 3 * each),
        *(s * _m.best_root(each) for s in _m.pauli),
    ]


def through(ways, rho):
    """The state after something has happened to it in one of these ways, and nobody knows which."""
    return _measurement.after_unread(ways, rho)


def sum_of(ways, rho):
    """K rho K-dagger added over all ways. Unlike `through`, it takes any matrix."""
    first, *rest = (way @ rho @ way.dagger for way in ways)
    for other in rest:
        first = first + other
    return first


# Two qubits that always match, as a matrix.
_pair = _mixed.pure(
    (
        _m.together(_m.column(_one, 0), _m.column(_one, 0))
        + _m.together(_m.column(0, _one), _m.column(0, _one))
    )
    * _m.root(1 / 2)
)


def done_to_half_a_pair(change):
    """What a change of one qubit makes of a pair that always matches, if done to the first.

    This one state says everything about the change (Choi). `change` takes a matrix of 2 rows to
    another, and treats sums alike.
    """
    total = _pair * 0

    # The pair's matrix is a sum of |i><j| beside |i><j|, over 2. Change the
    # first of each.
    for i, j in _product((0, 1), repeat=2):
        unit = _m.Matrix([[int((a, b) == (i, j)) * _one for b in (0, 1)] for a in (0, 1)])
        total = total + _m.together(change(unit), unit) / 2
    return total


@law(
    always=(
        "Choi's theorem: a change is possible exactly if the state it makes of half a pair is a "
        "state, for every change."
    ),
    source=(
        "M.-D. Choi, Completely positive linear maps on complex matrices, Linear "
        "Algebra Appl. 10, 285 (1975), doi:10.1016/0024-3795(75)90075-0"
    ),
)
def can_happen(change):
    """A change of a qubit must give a state also if done to one half of a pair.

    Keeping every state of the qubit alone is not enough.
    """
    return _mixed.is_state(done_to_half_a_pair(change))


def rate(rho, energy, ways):
    """How fast a state changes: by its energy, and by each way to leak (Lindblad). hbar is 1.

    A way to leak is a matrix whose square is a rate, such as the lowering matrix over root T1.
    """
    # -i [H, rho]: the turning that its energy gives every state.
    total = _m.commutator(energy, rho) * amplitude(0, -1)

    # Each way to leak makes the state jump, and takes as much from where it
    # jumped from, so that the trace stays 1.
    for way in ways:
        kept = way.dagger @ way
        total = total + way @ rho @ way.dagger - (kept @ rho + rho @ kept) * _half
    return total


def _must_be_above_zero(*times):
    """Refuse a time that is not above zero."""
    for time in times:
        if not time > 0 * time:
            raise ChemError(f"the time to lose energy or phase is above zero, not {time}")


def relaxed(rho, time, t1, t2):
    """The state of a qubit after a time, if it keeps its energy for T1 and its phase for T2."""
    if not times_fit(t1, t2):
        raise ChemError("no qubit keeps its phase for over twice as long as its energy")
    if time < 0 * time:
        raise ChemError("a qubit that leaks cannot run backwards: give a time of zero or more")
    _mixed.must_be_state(rho)
    if rho.shape != (2, 2):
        raise ChemError(f"this is for one qubit, with 2 rows, and not for {rho.shape[0]}")

    # The chance of 1 fades with T1, and the parts between 0 and 1 fade with T2.
    energy, phase_ = exp(-time / t1), exp(-time / t2)
    (_, up), (down, excited) = rho.rows
    return _m.Matrix([[1 - excited * energy, up * phase_], [down * phase_, excited * energy]])


def _times_to_lose_energy_and_phase(t1, t2):
    """Both times are above zero."""
    return t1 > 0 * t1 and t2 > 0 * t2


@law(
    when=_times_to_lose_energy_and_phase,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 5.5, eq (5.124) and the text after it: T1 = "
        "1/Gamma, T2 = 1/gamma_perp, gamma_perp = Gamma/2 + gamma_c, so T2 <= 2 T1"
    ),
)
def times_fit(t1, t2):
    """The phase lasts at most twice as long as the energy: T2 <= 2 T1.

    Losing the energy loses the phase as well. Whatever else disturbs the phase makes it shorter.
    """
    return agrees(t2, 2 * t1) or t2 < 2 * t1


def phase_time(t1, pure_blur):
    """T2, from T1 and from the time in which the phase alone would blur."""
    _must_be_above_zero(t1, pure_blur)
    return 1 / (1 / (2 * t1) + 1 / pure_blur)


def _many_weak_links(links, time):
    """Many links of about the same strength: each turns by at most 0.3, and together by 1."""
    turns = [(link * time) ** 2 for link in links]
    return 0 < sum(turns) <= 1 and max(turns) <= exact("0.1")


def _let_spins_record_the_phase(links, time):
    """Link a qubit to spins that are each up and down at once, and look at the qubit alone.

    The whole has one amplitude for each value of the qubit and all directions of the spins. Its
    energy for these turns the phase. What is left of the phase of the qubit is the sum over
    everything the spins may show, as nobody looks at them (the partial trace).
    """
    # Every set of directions of the spins, and both values of the qubit, with
    # equal amplitudes.
    sets = list(_product((1, -1), repeat=len(links)))
    size = sqrt(exact(1) / (2 * len(sets)))

    def whole(bit, directions):
        """The amplitude for this value of the qubit and these directions of the
        spins."""
        energy = sum(link * way for link, way in zip(links, directions, strict=True)) / 2
        return phase((energy if bit else -energy) * time) * size

    # The part of the qubit's matrix between 0 and 1, as a share of what it was
    # at the start.
    shared = sum(whole(0, d) * whole(1, d).conjugate for d in sets)
    return 2 * shared.re


@reduction(
    of=_let_spins_record_the_phase,
    when=_many_weak_links,
    # Ten equal links at two times, and ten unequal links.
    tried=[
        ((exact("1/10"),) * 10, exact(2)),
        ((exact("1/10"),) * 10, exact("3.1")),
        (tuple(exact(k) / 100 for k in range(6, 16)), exact(2)),
    ],
    within=exact("0.01"),
)
def phase_left(links, time):
    """How much of its phase a qubit keeps among many still spins. It falls off as a bell curve.

    Each link turns the phase one way or the other, at that angle per time.
    """
    return exp(-sum(link**2 for link in links) * time**2 / 2)


# Qubits as arrows: sideways, excited (in 1), in its lowest energy (in 0), and
# tilted.
_sideways = _mixed.from_arrow(exact(1), exact(0), exact(0))
_excited = _mixed.from_arrow(exact(0), exact(0), exact(-1))
_ground = _mixed.from_arrow(exact(0), exact(0), exact(1))
_tilted = _mixed.from_arrow(exact("2/3"), exact("1/3"), exact("-2/3"))


@theorem
def every_leak_keeps_a_state_a_state():
    """Nothing is lost in all, and half of an entangled pair may be touched as well."""

    def fine(ways):
        """Whether these ways add up to certainty, and also keep half of a pair
        a state."""
        return _measurement.results_are_complete(ways) and can_happen(lambda rho: sum_of(ways, rho))

    shares = (exact(0), exact("1/3"), exact("3/4"), exact(1))
    return all(fine(make(share)) for make in (loss, blur, scramble) for share in shares)


@theorem
def a_mirror_for_one_qubit_cannot_be_built():
    """Swapping rows and columns turns each state of a qubit into a state. But not half a pair."""

    def swapped(rho):
        """The matrix with its rows and columns swapped (its transpose)."""
        return rho.transpose

    return all(
        _mixed.is_state(swapped(rho)) for rho in (_sideways, _excited, _tilted)
    ) and not can_happen(swapped)


@theorem
def loss_empties_and_blur_does_not():
    """Having lost its energy for sure, a qubit is in 0. Blur takes the phase alone."""
    return (
        _m.same(through(loss(exact(1)), _tilted), _ground)
        and _mixed.arrow(through(blur(exact(1)), _tilted)) == (0, 0, -2 / 3)
        and _mixed.arrow(through(blur(exact("1/4")), _tilted)) == (1 / 2, 1 / 4, -2 / 3)
        and _mixed.arrow(through(scramble(exact("1/2")), _tilted)) == (1 / 3, 1 / 6, -1 / 3)
    )


@theorem
def losses_add_up_like_a_decay():
    """Losing a share s and then r keeps (1 - s)(1 - r), as for any decay."""
    one, other = exact("1/4"), exact("5/9")
    twice = through(loss(other), through(loss(one), _tilted))
    return _m.same(twice, through(loss(1 - (1 - one) * (1 - other)), _tilted))


@theorem
def leaks_followed_step_by_step_give_both_times():
    """The equation of Lindblad, in small steps, against the two exponentials."""
    t1, pure_blur, time, steps = exact(2), exact(3), exact(1), 20

    # Lowering at the rate 1 / T1 takes the energy. Z at the rate 1 / (2 T_phi)
    # blurs only the phase, where T_phi is the time in which the phase alone
    # would blur. No energy is turning it.
    lower = _m.Matrix([[0, 1], [0, 0]]) * sqrt(1 / t1)
    shake = _m.pauli_z * sqrt(1 / (2 * pure_blur))
    still = _m.identity(2) * 0

    def rule(arrow_):
        """How fast the arrow of the qubit changes, when it points this way."""
        # The matrix of a rate has trace 0, and its averages are the rates of the averages.
        change = rate(_mixed.from_arrow(*arrow_), still, (lower, shake))
        return tuple((s @ change).trace.re for s in _m.pauli)

    # The arrow of the tilted state.
    start = tuple(x * exact(1) for x in (exact("2/3"), exact("1/3"), exact("-2/3")))
    last = _simulation.follow(rule, start, time / steps, steps)[-1]
    expected = _mixed.arrow(relaxed(_tilted, time, t1, phase_time(t1, pure_blur)))
    return all(abs(a - b) < exact("1e-7") for a, b in zip(last, expected, strict=True))


@theorem
def a_phase_that_outlasts_the_energy_would_give_chances_below_zero():
    """That is why T2 is at most 2 T1. The state is mostly 0, with a little of 1."""
    # A state that is mostly 0, with a little of 1, and a phase between them.
    start = [[exact("9/10"), exact("3/10")], [exact("3/10"), exact("1/10")]]
    energy, phase_ = exp(exact(-2)), exp(exact("-1/2"))  # After 2 T1, with T2 = 4 T1.
    (a, b), (c, d) = start

    # What `relaxed` would give, if the phase were allowed to last that long.
    wrong = _m.Matrix([[a + d * (1 - energy), b * phase_], [c * phase_, d * energy]])
    limit = relaxed(_m.Matrix(start), exact(2), exact(1), exact(2))
    return (
        not times_fit(exact(1), exact(4))
        and not _mixed.is_state(wrong)
        and times_fit(exact(1), exact(2))
        and _mixed.is_state(limit)
        and times_fit(exact(1), phase_time(exact(1), exact(5)))
    )


@theorem
def a_single_spin_gives_the_phase_back():
    """With one link the phase fades and returns, so there is no bell curve, and it is refused."""
    # With one link of strength 1, the phase left is cos(time): gone at a
    # quarter of 2 pi, and whole again at 2 pi.
    links, round_trip = (exact(1),), middle(2 * pi)
    return (
        abs(_let_spins_record_the_phase(links, round_trip / 4)) < exact("1e-12")
        and abs(_let_spins_record_the_phase(links, round_trip) - 1) < exact("1e-12")
        and not phase_left.applies(links, round_trip)
    )


@theorem
def an_echo_brings_the_phase_back():
    """Flip the qubit halfway, and each still spin undoes what it did (Hahn).

    The qubit is followed for every set of directions of three spins, each of which turns its
    phase by a share of a whole turn in half the time.
    """
    links = (exact("1/10"), exact("1/3"), exact("1/4"))

    def left(*between):
        """The phase left at the end, with these steps between the two halves of
        the time."""
        total = _sideways * 0
        for directions in _product((1, -1), repeat=len(links)):
            share = sum(link * way for link, way in zip(links, directions, strict=True))
            rho = _sideways
            for step in (_m.diagonal(_one, turn(share)), *between):
                rho = step @ rho @ step.dagger
            rho = _m.diagonal(_one, turn(share)) @ rho @ _m.diagonal(_one, turn(-share))

            # Each of the 8 sets of directions is equally likely.
            total = total + rho / 8
        return _mixed.arrow(total)[0]

    return left(_m.pauli_x) == 1 and abs(left()) < exact("1/2")


@theorem
def knowing_less_and_less():
    """Blur raises the entropy up to a whole bit. Loss in the end lowers it, as 0 is one state."""
    # Purity stands in for entropy: it falls as the entropy rises, and is 1/2
    # for a whole bit.
    half, full = (_mixed.purity(through(blur(x), _sideways)) for x in (_half, exact(1)))
    return (
        1 > half > full == _half
        and _mixed.purity(through(loss(exact(1)), through(blur(exact(1)), _sideways))) == 1
    )


@theorem
def both_times_to_lose_energy_and_phase_are_above_zero():
    """A time of zero, and a time below zero, are refused, and not found to fail."""
    return times_fit.applies(exact(1), exact(2)) and not any(
        times_fit.applies(*times) for times in ((exact(0), exact(1)), (exact(1), exact(-1)))
    )
