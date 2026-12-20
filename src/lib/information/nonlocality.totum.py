"""What no plan made in advance can explain, and what entanglement still cannot do.

Suppose that each measurement only reveals an answer that was already there, and that nothing done
to one particle changes the answers of another far away. Then some sums and products have limits.
Quantum mechanics goes beyond them, and so do experiments. Yet no message can be sent this way.
"""

from itertools import product as _product

_counting = use("counting")
_entanglement = use("entanglement")
_m = use("matrices")
_mixed = use("mixed_states")
_q = use("qubits")
_spin = use("spin")
_superposition = use("superposition")

# The identity and the three Pauli matrices:
# the questions that can be asked of one spin.
_one = _m.identity(2)
_x, _y, _z = _m.pauli


def _all_together(*parts):
    """The matrices put side by side, in order,
    as one matrix about all their qubits.
    """
    first, *rest = parts
    for other in rest:
        first = _m.together(first, other)
    return first


def along(share):
    """The observable of a spin along an axis: 1 for up and -1 for down."""
    # An axis in the plane of x and z, a share of a whole
    # turn away from z: cos times Z plus sin times X.
    direction = turn(share)
    return _z * direction.re + _x * direction.im


def bell_operator(a, a2, b, b2):
    """The sum of Clauser, Horne, Shimony, and Holt as one observable. Each side has two axes."""
    # Any plan that fixes each answer to 1 or -1 gives
    # this sum at most 2 in size, whatever the axes.
    return _m.together(a, b - b2) + _m.together(a2, b + b2)


def _a_gate_that_leaves_the_far_qubit_alone(state, what, far):
    """The chances of the state add up to 1, and the gate leaves the far qubit alone."""
    return _superposition.state_is_complete(state) and far not in what.places


@law(
    when=_a_gate_that_leaves_the_far_qubit_alone,
    source=(
        "Peres and Terno, Quantum information and relativity theory (2004), "
        "doi:10.1103/RevModPhys.76.93"
    ),
)
def no_message(state, what, far):
    """Nothing done to one qubit changes what can be seen of another (no signalling).

    The case is a state, a gate on one qubit, and the place of another. That covers measuring the
    first too, since a result that nobody passes on is like a gate with another system.
    """
    _counting.no_truth_values(far=far)

    # What the far qubit looks like before and after:
    # its own matrix, with the rest forgotten.
    before = _entanglement.seen_from(state, far)
    return _m.same(_entanglement.seen_from(_q.apply(state, what), far), before)


# Nine questions about two spins. Those in one row can be asked together, or those in one column.
square = (
    (_m.together(_x, _one), _m.together(_one, _x), _m.together(_x, _x)),
    (_m.together(_one, _y), _m.together(_y, _one), _m.together(_y, _y)),
    (_m.together(_x, _y), _m.together(_y, _x), _m.together(_z, _z)),
)
"""The magic square of Mermin and Peres."""


@theorem
def the_quantum_limit_holds_for_every_state():
    """Squared, the sum is 4 plus the product of the two commutators (Tsirelson).

    That follows by multiplying out, as each observable squares to 1. A commutator of two of them
    is at most 2 in size, so the square is at most 8, whatever the state. This checks the rule for
    64 choices of axes, and that no eigenvalue passes 2 sqrt(2) for any of them.
    """
    four = _m.identity(4) * 4

    # Fix the first axis on one side, and try
    # four angles for each of the other three.
    a = along(0)
    for shares in _product((0, 1 / 8, 1 / 5, 1 / 4), repeat=3):
        a2, b, b2 = (along(share) for share in shares)
        total = bell_operator(a, a2, b, b2)
        rule = four + _m.together(_m.commutator(a, a2), _m.commutator(b, b2))
        if not _m.same(total @ total, rule):
            return False

        # The square less its limit has no eigenvalue above zero.
        if not _mixed.none_negative(_m.identity(4) * 8 - total @ total):
            return False
    return True


@theorem
def the_singlet_reaches_the_limit():
    """The operator and the correlations of the `spin` program give the same 2 sqrt(2)."""
    # The axes that do best: 0 and a quarter turn on one
    # side, an eighth and three eighths on the other.
    axes = (0, 1 / 4, 1 / 8, 3 / 8)
    rho = _entanglement.density(_entanglement.singlet)
    total = _mixed.average(bell_operator(*(along(x) for x in axes)), rho)
    a, a2, b, b2 = (_spin.axis(x) for x in axes)
    counted = _spin.chsh(lambda x, y: _spin.correlation(_spin.singlet, x, y), (a, a2), (b, b2))
    return total == counted == -2 * _m.root(2)


@theorem
def entangled_is_not_enough_to_break_the_limit():
    """With half of it noise the pair is still entangled, but the sum stays at sqrt(2)."""
    # Half singlet and half noise: entangled,
    # as more than a third of it is singlet.
    rho = _entanglement.noisy_singlet(1 / 2)
    best = bell_operator(*(along(x) for x in (0, 1 / 4, 1 / 8, 3 / 8)))
    total = _mixed.average(best, rho)
    return (
        _entanglement.are_entangled(rho) and abs(total) == _m.root(2) and _spin.local_limit(total)
    )


@theorem
def three_spins_contradict_every_plan_at_once():
    """No averages are needed here: a single set of results is enough (Greenberger and others).

    Asked for x y y, y x y, or y y x, the three results of a cat surely multiply to -1. So any plan
    would give -1 for x x x, where each y appears twice. Quantum mechanics surely gives 1.
    """
    rho = _entanglement.density(_entanglement.cat(3))

    # A plan gives each spin answers a for x and b for y, c
    # and d, e and f. It must give these products for the four
    # questions; the theorem checks every one of the 64 plans.
    questions = ((_x, _y, _y), (_y, _x, _y), (_y, _y, _x), (_x, _x, _x))
    found = [_mixed.average(_all_together(*q), rho) for q in questions]
    plans = [
        (a * d * f, b * c * f, b * d * e, a * c * e)
        for a, b, c, d, e, f in _product((1, -1), repeat=6)
    ]
    return found == [-1, -1, -1, 1] and tuple(found) not in plans


@theorem
def some_questions_have_no_answers_waiting():
    """This holds for every state of two spins, entangled or not (Kochen and Specker).

    Questions in one row or column commute. The three results of each row multiply to 1, and so do
    those of the first two columns, but those of the last one to -1. No nine signs can do that.
    """
    # Read the square both by rows and by columns,
    # and check that each line can be asked together.
    rows = [list(row) for row in square]
    columns = [list(column) for column in zip(*square, strict=True)]
    whole, nothing = _m.identity(4), _m.identity(4) * 0
    together = all(
        _m.same(_m.commutator(a, b), nothing) for line in rows + columns for a in line for b in line
    )
    results = [line[0] @ line[1] @ line[2] for line in rows + columns]
    signs = (1, 1, 1, 1, 1, -1)
    as_said = all(_m.same(found, whole * s) for found, s in zip(results, signs, strict=True))

    def fits(plan):
        """Whether these nine signs, read into the
        square row by row, give each line its product.
        """
        lines = [plan[3 * k : 3 * k + 3] for k in range(3)] + [plan[k::3] for k in range(3)]
        return all(a * b * c == s for (a, b, c), s in zip(lines, signs, strict=True))

    return together and as_said and not any(fits(p) for p in _product((1, -1), repeat=9))


@theorem
def no_message_goes_through_a_pair():
    """Whatever is done here, the other half looks the same over there."""
    # A singlet, and a pair made with a turn by a third, so not fully entangled.
    states = (
        _entanglement.singlet,
        _q.run(_q.start(2), _q.turned(0, 1 / 3), _q.controlled_not(0, 1)),
    )
    gates = (_q.flip(0), _q.hadamard(0), _q.eighth(0), _q.turned(0, 1 / 5, "x"))
    measured_ = _q.run(_q.beside(_entanglement.singlet, _q.start(1)), _q.hadamard(0))
    return all(no_message(state, g, 1) for state in states for g in gates) and no_message(
        # Measuring here: a third system takes note of the result.
        measured_,
        _q.controlled_not(0, 2),
        1,
    )


@theorem
def a_gate_that_reaches_the_far_qubit_is_refused():
    """The law is about what is done elsewhere, so a gate on the far qubit is outside it."""
    far = _entanglement.singlet
    return no_message.applies(far, _q.flip(0), 1) and not no_message.applies(far, _q.flip(1), 1)


@theorem
def a_gate_on_both_can_be_seen():
    """If the two qubits do meet, one does change the other."""
    # The first qubit is an even mixture of 0 and
    # 1; the second is 0 and has not met it yet.
    here = _q.run(_q.start(2), _q.hadamard(0))
    far = _entanglement.seen_from(_q.apply(here, _q.controlled_not(0, 1)), 1)
    return not _m.same(far, _entanglement.seen_from(here, 1))
