"""Two things that move in a plane, and when their paths cannot close.

A pair of numbers, `x` and `y`, changes at rates that depend on both. A path that comes back to
where it began is a closed orbit. Population models make one such pair: prey and predators that rise
and fall together. Whether they can settle into a rhythm of fixed size is a question about closed
orbits.

Bendixson and Dulac gave a rule that says there is none. Weigh the rates by a number `B` that
depends on the place. Then take how fast the weighted rate of `x` grows with `x`, and add how fast
that of `y` grows with `y`: the *divergence*. If it is above zero at every place of a region without
holes, or below zero at every one, no closed orbit lies in the region.

The rule is the word `no_closed_orbit`, which works for any rates, and the second checker has a
part of its own for it. Here it is applied to systems of the library's own: prey and predators,
and a spring with drag. Where the rule does not apply, as for prey and predators that do not crowd
themselves, which do have rhythms, or for the oscillator of van der Pol, which has one, the word
refuses. Its proof is by Green's theorem, and `docs/specs/closed-orbits.md` says what is
assumed.
"""


def divergence(rates, weight=1):
    """How fast a small patch of neighbours grows as a share of itself, with a weight.

    `rates` is `[(x, p), (y, q)]`: how fast `x` and `y` change, as formulas of both. The answer is
    the slope of `weight * p` in `x` plus the slope of `weight * q` in `y`, which is what
    `no_closed_orbit` works out, and what a patch of neighbours changes by.
    """
    (x, p), (y, q) = rates
    return change(weight * p, [(x, 1)]) + change(weight * q, [(y, 1)])


def prey_and_predators(eat, crowding_prey, crowding_predators, x, y):
    """Prey `x` and predators `y`, as Lotka and Volterra wrote them, with crowding.

    Prey grow by 1 and are eaten at the rate `eat` of `y`, and predators die by 1 and gain `eat` of
    `x`. Each kind crowds itself at its own rate, which may be zero.
    """
    return [
        (x, x * (1 - crowding_prey * x - eat * y)),
        (y, y * (eat * x - 1 - crowding_predators * y)),
    ]


def _applies(rates, weight, where):
    """Whether the rule shows that there is no closed orbit, and not that it is refused."""
    try:
        return no_closed_orbit(rates, weight, where=where)
    except ChemError:
        return False


def _places():
    """Two places of the plane, with nothing known of them."""
    return unknown("x"), unknown("y")


@theorem
def crowded_prey_and_predators_have_no_closed_orbit_in_the_quadrant():
    """If each kind crowds itself, however little, and eats or is eaten at any rate, none.

    Weighed by 1 / (x y), the divergence is minus the crowding of the prey over y, and minus that
    of the predators over x, which is below zero where both are above zero. Both things are
    populations, so only the quadrant matters.
    """
    x, y = _places()
    eat, prey, predators = (unknown(name, above=0) for name in ("eat", "prey", "predators"))
    rates = prey_and_predators(eat, prey, predators, x, y)
    with given(x > 0, y > 0):
        weight = 1 / (x * y)
        spread = show(divergence(rates, weight) == -prey / y - predators / x)
    return spread and no_closed_orbit(rates, weight, where=[x > 0, y > 0])


@theorem
def prey_that_crowd_alone_have_no_closed_orbit_in_the_quadrant():
    """If only the prey crowd themselves, the divergence is still below zero, at minus the crowding
    over y."""
    x, y = _places()
    eat, prey = unknown("eat", above=0), unknown("prey", above=0)
    rates = prey_and_predators(eat, prey, 0, x, y)
    with given(x > 0, y > 0):
        weight = 1 / (x * y)
        spread = show(divergence(rates, weight) == -prey / y)
    return spread and no_closed_orbit(rates, weight, where=[x > 0, y > 0])


@theorem
def prey_and_predators_without_crowding_have_a_divergence_of_zero():
    """Without crowding the weighted divergence is zero at every place, so the rule says nothing.

    Those paths do close: they are the rhythms of Lotka and Volterra, which the rule must not deny.
    The word is refused, with the case in which the divergence is not above zero.
    """
    x, y = _places()
    eat = unknown("eat", above=0)
    rates = prey_and_predators(eat, 0, 0, x, y)
    with given(x > 0, y > 0):
        weight = 1 / (x * y)
        zero = show(divergence(rates, weight) == 0)
    return zero and not _applies(rates, weight, [x > 0, y > 0])


@theorem
def a_divergence_that_changes_sign_is_refused():
    """For the oscillator of van der Pol, which does have a closed orbit, it is 1 - x^2.

    It is above zero near the middle and below zero far off, so the rule is refused in any region
    that holds both. In the strip beyond 1, where it is below zero, it holds.
    """
    x, y, push = unknown("x"), unknown("y"), unknown("push", above=0)
    rates = [(x, y), (y, -x + push * (1 - x**2) * y)]
    return (
        show(divergence(rates) == push * (1 - x**2))
        and not _applies(rates, 1, [])
        and not _applies(rates, 1, [x > -2, x < 2])
        and _applies(rates, 1, [x > 1])
    )


@theorem
def a_spring_with_any_drag_has_no_closed_orbit_anywhere():
    """A stiffening spring with drag at any rate above zero: the divergence is minus the drag.

    With no weight at all, the divergence is the same number at every place, so the whole plane
    is one region and there is no closed orbit in it. Nothing swings for ever, in the plane of
    place and speed, and without drag the same spring does.
    """
    x, y = _places()
    drag, stiff = unknown("drag", above=0), unknown("stiff", above=0)
    rates = [(x, y), (y, -stiff * x - x**3 - drag * y)]
    return show(divergence(rates) == -drag) and no_closed_orbit(rates)


def _applies_to_a_ring(rates, x, y):
    """Whether the rule takes a ring, which is given by the square of the distance."""
    try:
        return no_closed_orbit(rates, where=[x**2 + y**2 > 1])
    except ChemError:
        return False


@theorem
def a_ring_is_not_a_region_that_the_rule_takes():
    """A region is made of half-planes. The plane is, but a ring is not: its hole is a place where
    a closed orbit may go round, so the rule is refused for it, though the divergence is minus 1."""
    x, y = _places()
    rates = [(x, y), (y, -x - y)]
    return (
        show(divergence(rates) == -1)
        and no_closed_orbit(rates)
        and not _applies_to_a_ring(rates, x, y)
    )
