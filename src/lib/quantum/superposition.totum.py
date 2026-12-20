"""The central rule of quantum mechanics: possibilities have amplitudes, and amplitudes add.

A state is a dictionary from each outcome to its amplitude. An amplitude is complex, so two
ways for something to happen can cancel out.
"""

_matrices = use("matrices")
_root = _matrices.root


def chance(amplitudes):
    """The chance of an outcome that can happen in several ways, if nothing records which."""
    return sum(amplitudes).probability


def chance_if_recorded(amplitudes):
    """The same when anything at all records which way it happened, looked at or not."""
    return sum(amplitude_.probability for amplitude_ in amplitudes)


def _some_amplitudes(probability, amplitudes):
    """There is at least one amplitude."""
    return len(amplitudes) > 0


@law(
    when=_some_amplitudes,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §1.3, The Double Slit "
        "Experiment"
    ),
)
def amplitudes_add(probability, amplitudes):
    """If nothing records how an outcome came about, add the amplitudes and then square."""
    return agrees(probability, chance(amplitudes))


def _some_recorded_amplitudes(probability, amplitudes):
    """There is at least one amplitude."""
    return len(amplitudes) > 0


@law(
    when=_some_recorded_amplitudes,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §1.3, The Double Slit "
        "Experiment"
    ),
)
def recorded_chances_add(probability, amplitudes):
    """If something records how it came about, square each amplitude and then add."""
    return agrees(probability, chance_if_recorded(amplitudes))


def chances(state):
    """What a measurement may find, and how likely each outcome is (Born rule)."""
    # Times the turn that changes nothing, so that plain numbers may stand for amplitudes too.
    return {outcome: (amplitude_ * turn(0)).probability for outcome, amplitude_ in state.items()}


def _a_state_with_outcomes(state):
    """The state lists at least one outcome."""
    return len(state) > 0


@law(
    when=_a_state_with_outcomes,
    source=(
        "David Tong, Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/quantum-mechanics/, §1.1.1, Normalisation"
    ),
)
def state_is_complete(state):
    """The chances of all outcomes of a state add up to 1."""
    return agrees(sum(chances(state).values()), 1)


def normalized(state):
    """The same state, scaled so that its chances add up to 1."""
    size = _matrices.best_root(sum(chances(state).values()))
    return {outcome: amplitude_ / size for outcome, amplitude_ in state.items()}


def overlap(first, second):
    """The amplitude to find the state `first` when the system is in the state `second`.

    An outcome that a state does not name has the amplitude zero in it.
    """
    shared = [outcome for outcome in first if outcome in second]
    if not shared:
        return turn(0) * 0
    return sum((first[x] * turn(0)).conjugate * second[x] for x in shared)


def as_column(state, outcomes):
    """The state as a column for `matrices`, with one row for each of these outcomes in order."""
    if not set(state) <= set(outcomes):
        raise ChemError("the state has an outcome that is not in the list")
    return _matrices.column(*(state.get(outcome, turn(0) * 0) for outcome in outcomes))


def as_state(column, outcomes):
    """A column for `matrices` as a state again, with a name for each row."""
    return {outcome: x for outcome, (x,) in zip(outcomes, column.rows, strict=True)}


# A half-silvered mirror passes or reflects light with equal chance, and turns the phase of
# what it reflects by a quarter turn. In an interferometer, light meets two of them.
_pass = _root(1 / 2)
_reflect = _root(1 / 2) * turn(1 / 4)
_to_first_detector = [_pass * _pass, _reflect * _reflect]
_to_second_detector = [_pass * _reflect, _reflect * _pass]


@theorem
def one_detector_of_an_interferometer_stays_dark():
    """The amplitudes are exact, so the chance is zero and not only close to it."""
    return chance(_to_first_detector) == 0 and chance(_to_second_detector) == 1


@theorem
def recording_the_path_lights_both_detectors():
    """If anything records which way the light went, the two ways no longer
    cancel.

    Each detector then lights half the time, which shows that the dark detector
    came from amplitudes adding, not from chances.
    """
    half = exact("1/2")
    return recorded_chances_add(half, _to_first_detector) and recorded_chances_add(
        half, _to_second_detector
    )


@theorem
def a_scaled_state_is_complete():
    """Scaling a state so that its chances add up to 1 makes it complete.

    Amplitudes 3 and 4i give chances 9 and 16 until they are divided by 5.
    """
    state = {"left": amplitude(3), "right": amplitude(0, 4)}
    return not state_is_complete(state) and state_is_complete(normalized(state))


@theorem
def a_state_surely_is_itself():
    """A system in a state is found in that same state with certainty: the
    overlap is 1."""
    state = normalized({"left": amplitude(1, 2), "right": amplitude(2)})
    return overlap(state, state).probability == 1


@theorem
def a_state_and_its_column_say_the_same():
    """The overlap of two states is the product of one column, reversed, with the other."""
    # The second state has no outcome "b", so its column has a zero there.
    first, second = {"a": turn(1 / 8), "b": turn(0)}, {"a": turn(1 / 3)}
    (row, column_) = (as_column(x, "ab") for x in (first, second))
    return (row.dagger @ column_).rows == ((overlap(first, second),),) and as_state(
        row, "ab"
    ) == first


@theorem
def a_state_and_its_ways_need_amplitudes():
    """No amplitudes at all are refused, and not read as a chance of nothing."""
    ways = [amplitude(1), amplitude(0, 1)]
    half = exact("1/2")
    return (
        amplitudes_add.applies(half, ways)
        and recorded_chances_add.applies(half, ways)
        and state_is_complete.applies({"left": amplitude(1)})
        and not amplitudes_add.applies(exact(0), [])
        and not recorded_chances_add.applies(exact(0), [])
        and not state_is_complete.applies({})
    )
