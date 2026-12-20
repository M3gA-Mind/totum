"""Spin one half: a measurement along any axis finds only up or down.

A state holds an amplitude for up and one for down, along a fixed axis called zero. Other
axes are named by their angle from it, in radians, within one plane. An angle in radians has
pi in it and so an error. Name an axis by its share of a whole turn instead, as in
`axis(1 / 8)`, and everything measured along it is exact.
"""

from itertools import product as _product

_root = use("matrices").root
_superposition = use("superposition")
_half = exact("1/2")

# The two states along the fixed axis: surely up, and surely down.
up = {"up": amplitude(1), "down": amplitude(0)}
down = {"up": amplitude(0), "down": amplitude(1)}


def pointing(angle):
    """The state that is surely found up along the axis at this angle."""
    return {"up": amplitude(cos(_half * angle)), "down": amplitude(sin(_half * angle))}


def opposite(angle):
    """The state that is surely found down along that axis."""
    return {"up": amplitude(-sin(_half * angle)), "down": amplitude(cos(_half * angle))}


def axis(share):
    """The axis at this share of a whole turn from the fixed one: exact, unlike an angle.

    It is written as the two states that are surely found up and down along it.
    """
    half = turn(share * _half)
    return {"up": half.re, "down": half.im}, {"up": -half.im, "down": half.re}


def _along(angle):
    """The pair of states surely up and surely down along an axis given as an
    angle or `axis`."""
    return angle if isinstance(angle, tuple) else (pointing(angle), opposite(angle))


def _must_be_complete(state):
    """Nothing, if the chances of the state add up to 1; otherwise a
    `ChemError` that says how."""
    if not _superposition.state_is_complete(state):
        total = sum(_superposition.chances(state).values())
        raise ChemError(
            f"the chances add up to {total}, not 1; use normalized(state) from `superposition`"
        )


def measure(state, angle):
    """The chances of finding up and down along an axis. Afterwards the spin points that way.

    Give the axis as an angle in radians, or as `axis(share)`.
    """
    _must_be_complete(state)
    ends = zip(("up", "down"), _along(angle), strict=True)
    return {name: _superposition.overlap(end, state).probability for name, end in ends}


@law(
    always="Born's rule gives this chance for a spin of one half, at every angle from its axis.",
    source=(
        "D. Tong, Lectures on Applications of Quantum Mechanics (Cambridge Part II, "
        "2017), https://www.damtp.cam.ac.uk/user/tong/aqm/aqm.pdf, section 9.1.2, A "
        "Review of Spin: the eigenvector |theta+> = cos(theta/2)|up> + "
        "sin(theta/2)|down> and the probabilities cos^2(theta/2) and sin^2(theta/2)"
    ),
)
def half_angle(chance_up, angle):
    """A spin is found up, at an angle from its own axis, with chance cos^2(angle / 2)."""
    return agrees(chance_up, cos(_half * angle) ** 2)


# Two spins that are always opposite, though neither has a direction of its own.
singlet = {
    ("up", "down"): _root(1 / 2),
    ("down", "up"): -_root(1 / 2),
}


def measure_pair(state, first_angle, second_angle):
    """The chances of each pair of results when the two spins are measured along two axes."""
    _must_be_complete(state)
    results = {}
    names = ("up", "down")
    for first, one in zip(names, _along(first_angle), strict=True):
        for second, two in zip(names, _along(second_angle), strict=True):
            # The amplitude to find this pair: overlap the state with both ends
            # at once.
            found = sum(
                one[i].conjugate * two[j].conjugate * size for (i, j), size in state.items()
            )
            results[first, second] = found.probability
    return results


def correlation(state, first_angle, second_angle):
    """The average product of the results: 1 if always alike, -1 if always opposite."""
    return sum(
        chance if first == second else -chance
        for (first, second), chance in measure_pair(state, first_angle, second_angle).items()
    )


def chsh(correlate, first_angles, second_angles):
    """The Clauser-Horne-Shimony-Holt sum, over two axes for each spin."""
    (a, a2), (b, b2) = first_angles, second_angles
    return correlate(a, b) - correlate(a, b2) + correlate(a2, b) + correlate(a2, b2)


@law(
    always=(
        "Bell's bound holds for every local hidden-variable model of the four correlations. "
        "Quantum totals may break it, and the law is then false."
    ),
    source=(
        "David Tong, Topics in Quantum Mechanics lecture notes, "
        "https://davidtong.org/teaching/topics-in-quantum-mechanics/, §5.1.3, CHSH "
        "Inequality"
    ),
)
def local_limit(total):
    """If each result were fixed in advance and locally, the CHSH sum would be at most 2 (Bell).

    Experiments break this limit, as quantum mechanics says they should.
    """
    return agrees(abs(total), 2) or abs(total) < 2


@law(
    always=(
        "Tsirelson's bound holds for every quantum state and every choice of the four measurements."
    ),
    source=(
        "D. Tong, Lectures on Applications of Quantum Mechanics (Cambridge Part II, "
        "2017), https://www.damtp.cam.ac.uk/user/tong/aqm/aqm.pdf, section 9.1.3, the "
        "Cirel'son bound: -2 sqrt(2) <= <C> <= 2 sqrt(2)"
    ),
)
def quantum_limit(total):
    """No quantum state takes the CHSH sum beyond 2 sqrt(2) (Tsirelson)."""
    most = 2 * _root(2)
    return agrees(abs(total), most) or abs(total) < most


# The axes that give the largest CHSH sum: 0 and 90 degrees for the first spin,
# and 45 and 135 degrees for the second, so that each axis is 45 degrees from
# the next.
_best = ((axis(0), axis(1 / 4)), (axis(1 / 8), axis(3 / 8)))


@theorem
def a_spin_at_right_angles_is_a_coin_toss():
    """A spin that points up is found up half the time along an axis at right
    angles to it."""
    return agrees(measure(up, pi / 2)["up"], _half)


@theorem
def the_half_angle_rule_holds():
    """Measuring a spin at several angles from its axis gives the chance
    cos^2(angle / 2)."""
    return all(half_angle(measure(up, angle)["up"], angle) for angle in (0, 1, 2, 3))


@theorem
def a_full_turn_flips_the_sign_of_the_state():
    """The sign has no effect on one spin alone, so the chances stay the same."""
    turned = pointing(2 * pi)
    return agrees(turned["up"].re, -1) and agrees(measure(turned, 1)["up"], measure(up, 1)["up"])


@theorem
def the_pair_is_always_opposite_along_any_shared_axis():
    """Exactly so along a few axes, and within bounds at angles that are not exact."""
    return all(correlation(singlet, axis(x), axis(x)) == -1 for x in (0, 1 / 8, 1 / 5)) and all(
        agrees(correlation(singlet, angle, angle), -1) for angle in (0, 1, 2)
    )


@theorem
def an_axis_is_the_same_by_share_or_by_angle():
    """Naming an axis by its share of a turn gives the same chances as naming it
    by its angle.

    The share is exact; the angle in radians carries the error of pi.
    """
    return all(
        agrees(measure(up, axis(x))[name], measure(up, 2 * pi * x)[name])
        for x in (1 / 8, 1 / 3, 7 / 10)
        for name in ("up", "down")
    )


@theorem
def no_fixed_answers_go_beyond_two():
    """Try every way to fix the four answers in advance."""
    totals = [a * b - a * b2 + a2 * b + a2 * b2 for a, a2, b, b2 in _product((1, -1), repeat=4)]
    return max(abs(total) for total in totals) == 2


@theorem
def entangled_spins_break_the_local_limit():
    """At the best axes the sum is the quantum limit itself, to the last digit."""
    total = chsh(lambda a, b: correlation(singlet, a, b), *_best)
    return not local_limit(total) and quantum_limit(total) and abs(total) == 2 * _root(2)


@theorem
def both_limits_are_sharp():
    """Each limit lets a sum right at its edge through and refuses one just
    beyond it.

    2 sqrt(2) is 2.8284..., so 2.829 is just past the quantum limit.
    """
    return (
        local_limit(exact(-2))
        and not local_limit(exact("2.001"))
        and not quantum_limit(exact("2.829"))
    )
