"""Interference that fades, as the surroundings learn which way something happened.

`superposition` knows two cases. If nothing records the path, amplitudes add. If something does,
chances add. Real experiments lie in between, and nothing new is needed to describe them. What
surrounds a particle has amplitudes too, and ends up in a state that depends on the path. Amplitudes
then add only where both the particle and its surroundings end up the same. The more alike the
records that two paths leave, the more of their interference is left.

Noise does the same. If the phase between two paths trembles, each particle still interferes, but
each has stripes in another place, and the sum of them is blurred.
"""

_simulation = use("simulation")
_spin = use("spin")
_superposition = use("superposition")

_WAVES = 4000
"""How many waves the raw physics adds. Chance then moves the visibility by at most 1.2%."""


def _is_share(x):
    """Whether x lies from 0 to 1, counting a value that agrees with either
    end."""
    return (agrees(x, 0) or x > 0) and (agrees(x, 1) or x < 1)


def chance(amplitudes, coherence):
    """The chance of an outcome when each pair of ways keeps this much of its interference.

    A coherence of 1 means that nothing recorded the way, and 0 that something surely did.
    """
    if not _is_share(coherence):
        raise ChemError(f"a coherence is a number from 0 to 1, and {coherence} is not")

    # Start from the chances added as if recorded, and add back this share of
    # the interference.
    recorded = _superposition.chance_if_recorded(amplitudes)
    return recorded + coherence * (_superposition.chance(amplitudes) - recorded)


def chance_with_surroundings(amplitudes, records):
    """The same from amplitudes alone, with the state that each way leaves its surroundings in.

    Amplitudes add for each state in which the surroundings can end up, and then the chances of
    those states add, because they are different outcomes.
    """
    return sum(
        _superposition.chance(
            [a * record[end] for a, record in zip(amplitudes, records, strict=True)]
        )
        for end in records[0]
    )


def _one_record_for_each_way(probability, amplitudes, records):
    """There is at least one way, and one record for each."""
    return len(amplitudes) > 0 and len(amplitudes) == len(records)


@law(
    when=_one_record_for_each_way,
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §5.5.2, "
        "Decoherence"
    ),
)
def overlap_is_coherence(probability, amplitudes, records):
    """Two ways interfere as much as their records are alike: by the overlap of the two."""
    # The chances added, plus the interference of each pair of ways, weighted by
    # how alike their records are.
    total = _superposition.chance_if_recorded(amplitudes)
    for i, (a, left) in enumerate(zip(amplitudes, records, strict=True)):
        for b, right in zip(amplitudes[:i], records[:i], strict=True):
            total += 2 * (a.conjugate * b * _superposition.overlap(left, right)).re
    return agrees(probability, total)


def visibility(brightest, darkest):
    """How clear stripes are: 1 if the dark ones are black, and 0 if there are none."""
    return (brightest - darkest) / (brightest + darkest)


def _visibility_and_knowledge_as_shares(visibility_, knowledge):
    """The visibility and the knowledge are each from 0 to 1."""
    return 0 <= visibility_ <= 1 and 0 <= knowledge <= 1


@law(
    when=_visibility_and_knowledge_as_shares,
    source=(
        "B.-G. Englert, Fringe Visibility and Which-Way Information: An Inequality, "
        "Phys. Rev. Lett. 77, 2154 (1996), doi:10.1103/PhysRevLett.77.2154"
    ),
)
def stripes_or_path(visibility_, knowledge):
    """Clear stripes and knowledge of the path exclude each other (Englert, 1996).

    `knowledge` is how much better than a coin the best guess of the path is: 0 for a guess that
    is right half the time, and 1 for one that is always right.
    """
    total = visibility_**2 + knowledge**2
    return agrees(total, 1) or total < 1


def _add_trembling_waves(jitter):
    """Let 4000 waves meet, each with a phase of its own, and compare bright with dark stripes."""
    # Each wave meets an unturned one, with its phase turned by a random amount
    # of this spread.
    dice, still = _simulation.Dice(1), amplitude(1)
    waves = [phase(jitter * dice.scatter()) for _ in range(_WAVES)]

    # Bright stripes are where the two add, dark ones where one is turned by
    # half a turn.
    bright = sum(_superposition.chance([still, wave]) for wave in waves)
    dark = sum(_superposition.chance([still, -wave]) for wave in waves)
    return visibility(bright, dark)


def _gentle(jitter):
    """The phase trembles by at most 1 radian, beyond which chance swamps what is left."""
    return 0 <= jitter <= 1


# The formula is checked against the waves for three spreads, and may be off by
# 0.05.
@reduction(
    of=_add_trembling_waves,
    tried=[exact("0.3"), exact("0.6"), exact(1)],
    within=exact("0.05"),
    when=_gentle,
)
def visibility_left(jitter):
    """Stripes fade as e^(-jitter^2 / 2), if the phase between two paths has this spread."""
    return exp(-(jitter**2) / 2)


def coherence_left(time, coherence_time):
    """What is left after a time, if the phase wanders without memory. The time is called T2."""
    return exp(-time / coherence_time)


def _times_above_zero(coherence_time, life_time):
    """Both times are above zero."""
    return coherence_time > 0 * coherence_time and life_time > 0 * life_time


@law(
    when=_times_above_zero,
    source=(
        "D. A. Steck, Quantum and Atom Optics (rev. 0.16.11), "
        "https://steck.us/teaching, section 5.5, eq (5.124) and the text after it: T1 = "
        "1/Gamma, T2 = 1/gamma_perp, gamma_perp = Gamma/2 + gamma_c, so T2 <= 2 T1"
    ),
)
def coherence_dies_first(coherence_time, life_time):
    """Coherence lasts at most twice as long as the excited state itself (T2 <= 2 T1).

    Falling back to the lowest state tells the surroundings which state it was.
    """
    return agrees(coherence_time, 2 * life_time) or coherence_time < 2 * life_time


# Two equal paths, each with half the chance: in step for a bright stripe,
# opposite for a dark one.
_half_way = amplitude(1 / sqrt(2))
_bright, _dark = [_half_way / sqrt(2)] * 2, [_half_way / sqrt(2), -_half_way / sqrt(2)]


@theorem
def the_two_old_rules_are_the_two_ends():
    """With full coherence the amplitudes add, and with none the chances add.

    So the two rules of `superposition` are the ends of one rule, and halfway is
    neither.
    """
    ways = [amplitude(exact("0.6")), amplitude(exact("0.3"), exact("0.2"))]
    return (
        _superposition.amplitudes_add(chance(ways, 1), ways)
        and _superposition.recorded_chances_add(chance(ways, 0), ways)
        and not _superposition.amplitudes_add(chance(ways, exact("1/2")), ways)
    )


@theorem
def what_the_surroundings_recorded_sets_the_interference():
    """Let each path turn a spin by another angle. The amplitudes of both know nothing else."""

    def holds(angle):
        """Whether both stripes come out as the overlap of the two records
        says."""
        records = [_spin.pointing(0), _spin.pointing(angle)]
        alike = _superposition.overlap(*records).re
        return all(
            overlap_is_coherence(chance_with_surroundings(ways, records), ways, records)
            and agrees(chance_with_surroundings(ways, records), chance(ways, alike))
            for ways in (_bright, _dark)
        )

    return all(holds(angle) for angle in (exact("1/2"), exact(1), exact(2), pi))


@theorem
def a_record_is_not_undone_by_ignoring_it():
    """With a perfect record, the rule without surroundings gives the wrong chance."""
    records = [_spin.up, _spin.down]
    return not overlap_is_coherence(_superposition.chance(_bright), _bright, records)


@theorem
def equal_paths_have_stripes_as_clear_as_their_coherence():
    """For two equal paths, the visibility of the stripes is the coherence
    itself."""
    share = exact("0.82")
    return agrees(visibility(chance(_bright, share), chance(_dark, share)), share)


@theorem
def a_dim_path_blurs_stripes_without_any_record():
    """With nine times as much through one slit as through the other, stripes have 0.6 left."""
    ways, against = ([amplitude(3), amplitude(sign)] for sign in (1, -1))
    return visibility(chance(ways, 1), chance(against, 1)) == exact("0.6")


@theorem
def knowing_the_path_costs_exactly_as_much_as_allowed():
    """Two paths turn a spin by an angle each way. Measuring it sideways is the best guess.

    The chance to guess right comes from `spin` alone, and the stripes from the overlap.
    """

    def total(angle):
        """Whether stripes and knowledge of the path use up exactly the whole
        allowed."""
        one, other = _spin.pointing(angle), _spin.pointing(-angle)

        # Measured sideways, the spin guesses the path right with this chance.
        right = _spin.measure(one, pi / 2)["up"]
        knowledge = 2 * right - 1
        clear = _superposition.overlap(one, other).re
        return stripes_or_path(clear, knowledge) and agrees(clear**2 + knowledge**2, 1)

    return all(total(exact(angle)) for angle in ("0.1", "0.8", "1.5"))


@theorem
def nobody_sees_clear_stripes_and_the_path():
    """Stripes of 0.8 and a path known to 0.8 would add to more than 1, so they
    cannot both be."""
    return not stripes_or_path(exact("0.8"), exact("0.8"))


@theorem
def a_phase_that_wanders_blindly_gives_steady_decay():
    """The square of the spread of a blind walk grows with time. Stripes then fade as e^(-t / T2).

    It also means that what is left after two stretches of time is the product of the two.
    """
    # A coherence time T2 of 3 microseconds.
    lasting = quantity("3 us")

    def holds(time):
        """Whether a phase spread that grows as the root of time fades as e^(-t
        / T2)."""
        jitter = sqrt(2 * time / lasting)
        return agrees(visibility_left(jitter), coherence_left(time, lasting))

    one, two = quantity("0.5 us"), quantity("1 us")
    product = coherence_left(one, lasting) * coherence_left(two, lasting)
    return holds(one) and holds(two) and agrees(coherence_left(one + two, lasting), product)


@theorem
def a_phase_that_trembles_too_much_is_refused():
    """A spread of half a radian is in range; one of 2 radians is not, and is
    refused."""
    return visibility_left.applies(exact("0.5")) and not visibility_left.applies(exact(2))


@theorem
def a_state_cannot_outlive_itself():
    """An excited state that lasts 50 us can keep its coherence for 100 us, but
    not for 101.

    T2 is never more than twice T1, so one more microsecond is too much.
    """
    life = quantity("50 us")
    return coherence_dies_first(quantity("100 us"), life) and not coherence_dies_first(
        quantity("101 us"), life
    )


@theorem
def each_way_needs_a_record_and_each_measure_needs_a_number_that_exists():
    """Too few records, a share above 1, and a time of zero are refused, and not found to fail."""
    records = [_spin.up, _spin.down]
    life = quantity("50 us")
    return (
        overlap_is_coherence.applies(exact(1), _bright, records)
        and not overlap_is_coherence.applies(exact(1), _bright, records[:1])
        and not overlap_is_coherence.applies(exact(0), [], [])
        and stripes_or_path.applies(exact("0.6"), exact("0.8"))
        and not stripes_or_path.applies(exact(2), exact(0))
        and not stripes_or_path.applies(exact("0.5"), exact("-0.5"))
        and coherence_dies_first.applies(2 * life, life)
        and not coherence_dies_first.applies(2 * life, 0 * life)
        and not coherence_dies_first.applies(-life, life)
    )
