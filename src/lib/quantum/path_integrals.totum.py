"""Every way counts: quantum mechanics as a sum over paths (Feynman).

To get from one place to another, a particle has an amplitude for each way there. Its phase is the
action of that way over hbar, and all are added. Here time is cut into slices, so that a path is a
place for each moment, and the sum over paths is a sum, or an integral, over each of these places.

Lengths, times, and energies are such that hbar and the mass are 1.
"""

from itertools import pairwise as _pairwise
from itertools import product as _product

from totum.numbers.units import middle

_calculus = use("calculus")
_counting = use("counting")
_m = use("matrices")
_superposition = use("superposition")
_wells = use("wells")

# The plain number 1, as a quantity.
_one = quantity("1")


def _short(x):
    """A number to 24 digits, so that fractions do not grow. Only for estimates.

    What comes out is a plain fraction, but it is not exact: nothing keeps track of its error.
    """
    return middle(_one * x).value


def _must_be_slices(length):
    """Refuse anything but a whole number of slices, zero or more."""
    if not isinstance(length, int) or isinstance(length, bool) or length < 0:
        raise ChemError(f"there is a whole number of slices, not {length}")


def every_way(steps, start, length):
    """The amplitude to be at each place, as the sum over every way of so many steps.

    `steps` goes from each step, such as 1 or -1, to its amplitude. The number of ways grows
    quickly, so there may be at most 100,000.
    """
    _counting.no_truth_values(steps=steps, start=start, length=length)
    _must_be_slices(length)
    if len(steps) ** length > 100_000:
        raise ChemError(f"{len(steps)} steps in {length} slices make too many ways to add up")
    total = {}

    # A way is one step for each slice. Its amplitude is the product of those of
    # its steps, and the amplitudes of ways that end at one place add.
    for way in _product(steps, repeat=length):
        x = turn(0)
        for step in way:
            x = x * steps[step]
        end = start + sum(way)
        total[end] = total[end] + x if end in total else x
    return {place: x for place, x in total.items() if not _m.is_zero(x)}


def step_by_step(steps, start, length):
    """The same amplitudes, found by forgetting at each step how the particle came there."""
    _counting.no_truth_values(steps=steps, start=start, length=length)
    _must_be_slices(length)
    state = {start: turn(0)}
    for _ in range(length):
        moved = {}
        for place, x in state.items():
            for step, size in steps.items():
                end = place + step
                moved[end] = moved[end] + x * size if end in moved else x * size
        state = moved
    return {place: x for place, x in state.items() if not _m.is_zero(x)}


def action(places, potential, slice_):
    """Energy of motion less potential energy, added up over the slices of time.

    The potential of each slice is the mean of those at both of its ends.
    """
    if not slice_ > 0:
        raise ChemError(f"a slice of time is above zero, not {slice_}")
    total = 0
    for a, b in _pairwise(places):
        total = total + (b - a) ** 2 / (2 * slice_) - (potential(a) + potential(b)) * slice_ / 2
    return total


def _a_path_with_a_place_between_its_ends(places, potential, slice_):
    """The path has a place between its two ends."""
    return len(places) >= 3


@law(when=_a_path_with_a_place_between_its_ends)
def phase_stands_still(places, potential, slice_):
    """No small change of any place between the two ends changes the action, to first order.

    This is so for the path that Newton's law gives. Paths close to it thus have nearly the same
    phase and add up, while those around any other path cancel. That is how a particle that takes
    every way comes to look as if it took one. Checked here is the first order alone, and not how
    much the paths further away cancel.
    """
    # The places between the ends become unknowns, so that the action can be
    # differentiated.
    inner = _calculus.variables(*places[1:-1], order=1)
    total = action([places[0], *inner, places[-1]], potential, slice_)
    return all(
        agrees(_calculus.derivative(total, k).value, 0, within=exact("1e-30"))
        for k in range(len(inner))
    )


def newton(start, next_, force, slice_, count_):
    """The places of a thing that a force moves, one for each moment."""
    _counting.no_truth_values(count_=count_)
    places = [start, next_]

    # With the mass 1, each move repeats the last one, plus the force times the
    # slice squared.
    while len(places) < count_:
        a, b = places[-2:]
        places.append(2 * b - a + force(b) * slice_**2)
    return places


# A spring that starts at one place. All waves here have the form size * exp(i (a x^2 + b x + c)).


def _before_half_a_round(time):
    """The time is above zero and at most 3, before half a round (pi) is over."""
    return 0 < time <= 3


def _add_every_path(time, slices=400):
    """Cut the time into 400 slices, and integrate over every place at each moment between them.

    The integral over all x of exp(i (a x^2 + b x)) is sqrt(pi / a) exp(i (pi / 4 - b^2 / 4a)), if
    a is above zero (Fresnel). So after each slice the sum is again a wave of the same form, and
    its size shrinks by the root of 2 a times the slice.

    The answer is an estimate: it is rounded to 24 digits at each slice, and 400 slices leave an
    error of up to 1e-4.
    """
    e = exact(time) / slices

    # One slice from the start, with the potential x^2 / 2 of half a slice at its end.
    a, square = 1 / (2 * e) - e / 4, 1 / (2 * pi * e)

    # Integrate over the place at each moment in turn, with the integral of
    # Fresnel above.
    for _ in range(slices - 1):
        whole = a - e / 4 + 1 / (2 * e)  # The other half, and the motion to the next place.
        if not whole > 0:
            raise ChemError("the paths come together here, and the sum has no size")
        square = _short(square / (2 * e * whole))
        a = _short(1 / (2 * e) - 1 / (4 * e**2 * whole) - e / 4)
    return square


@reduction(
    of=_add_every_path,
    when=_before_half_a_round,
    tried=[(exact("1/2"),), (exact(1),), (exact(2),), (exact(3),)],
    within=exact("1e-4"),
)
def chance_to_arrive(time):
    """How likely a particle on a spring arrives near a place, per length, from a sharp start.

    It is 1 / (2 pi sin(t)), the same for every place (Mehler). After half a round all paths come
    together in one point, whatever way they took.
    """
    return 1 / (2 * pi * sin(time))


# With time made imaginary, the phases become weights, and long paths settle in the lowest state.


def energy_from_paths(potential, reach, slice_):
    """The lowest energy in a well, from a sum over every path.

    Each path has the weight exp(-energy * slice) for each slice of time. The places are 61 points
    from -reach to reach, which must be far outside the well. Once the start is forgotten, each
    further slice only multiplies the sum by exp(-E * slice), with E the lowest energy. Nothing here
    asks for a wave.

    The answer is an estimate, and no bound comes with it. Its error is that of the slices, and
    half the slice leaves about a quarter of it. In the well x^4 the answer is 0.0017 too low with
    slices of 1/10, and 0.0004 too low with slices of 1/20.
    """
    if not (reach > 0 and slice_ > 0):
        raise ChemError("the reach and the slice are above zero")

    # 61 places, from -reach to reach, each a thirtieth of the reach from the
    # next.
    most, gap = 30, _short(exact("1/30") * reach)
    if gap**2 > slice_:
        raise ChemError("the places are too far apart for this slice: take a smaller reach")

    # A move with a weight below e^-30 is left out.
    far = next(k for k in range(1, 2 * most + 2) if k > 2 * most or (k * gap) ** 2 > 60 * slice_)

    # Moving k places in one slice weighs as for a free particle, and being at a
    # place weighs by its potential.
    size = gap / sqrt(2 * pi * slice_)
    weight = [_short(exp(-potential(k * gap) * slice_)) for k in range(-most, most + 1)]
    move = [_short(size * exp(-((k * gap) ** 2) / (2 * slice_))) for k in range(far + 1)]
    now, grown, count_ = weight, exact(1), len(weight)

    # Move and weigh, slice after slice, and scale so that the largest weight is
    # 1 again.
    for _ in range(400):
        after = [
            here
            * sum(
                move[abs(i - j)] * now[j] for j in range(max(0, i - far), min(count_, i + far + 1))
            )
            for i, here in enumerate(weight)
        ]
        before, grown = grown, max(after)  # The largest was 1 before.
        now = [_short(x / grown) for x in after]
        if abs(grown - before) < slice_ / 10**7:
            break
    else:
        raise ChemError("the paths do not settle in 400 slices: take a longer slice")
    if max(now[0], now[-1]) ** 2 * 10**6 > 1:  # The chance there, next to the largest.
        raise ChemError("the paths reach the edge, so the well is wider than this")
    return middle(-log(grown * _one) / slice_)  # Without the bound, which covers only the sums.


def _spring_is_gentle(strength):
    """The strength is from 1/4 to 2: slices of 1/10 are short, and 61 places close enough."""
    return 1 / 4 <= strength <= 2


def _let_paths_settle(strength):
    """Add up every path with the weight exp(-energy * slice), until one slice is like the next.

    A weak spring lets the particle go far, and below a strength of 0.18 the 61 places that must
    cover the way are too far apart. A strong one swings within a few slices.
    """
    return energy_from_paths(lambda x: (strength * x) ** 2 / 2, 4 / sqrt(strength), exact("1/10"))


@reduction(
    of=_let_paths_settle,
    when=_spring_is_gentle,
    tried=[(exact("1/4"),), (exact(1),), (exact(2),)],
    within=exact("0.002"),
)
def lowest_swing(strength):
    """The least energy of a particle on a spring: half of hbar times its turning rate.

    The sum over paths is too low by the square of slice times strength, over 24. That is 0.0017 of
    it at a strength of 2, just within what is allowed, and 0.0026 at 5/2.
    """
    return strength / 2


# Three steps, with amplitudes of different sizes and phases.
_steps = {1: _m.root(1 / 2), -1: _m.root(1 / 2) * turn(1 / 4), 0: _m.root(1 / 3) * turn(1 / 3)}


@theorem
def every_way_is_the_same_as_step_by_step():
    """Adding up 2187 ways of 7 steps gives what one gets by forgetting the way at each step.

    Both are the same sum in another order. It is why a wave is all that one needs to know.
    """
    return every_way(_steps, 0, 7) == step_by_step(_steps, 0, 7)


@theorem
def ways_to_the_same_place_can_cancel():
    """One step out and back meets two steps out and back with the opposite sign: nobody returns."""
    # A step of -2 has the opposite phase of the other steps.
    steps = {1: turn(0) / 2, -1: turn(0) / 2, 2: turn(0) / 2, -2: turn(1 / 2) / 2}
    without = {step: x for step, x in steps.items() if abs(step) == 1}
    return 0 not in every_way(steps, 0, 2) and every_way(without, 0, 2)[0] == 1 / 2


@theorem
def newtons_path_is_where_the_phase_stands_still():
    """In a well of x^4 and for a thrown stone. A path that is bent a little does not pass."""
    slice_ = exact("1/10")

    # The well x^4 with its force -4 x^3, and a stone in an even pull of 10.
    # Each comes with its first two places.
    cases = (
        (lambda x: x**4, lambda x: -4 * x**3, exact(1), exact("4/5")),
        (lambda x: x * 10, lambda _: exact(-10), exact(0), exact("3/4")),
    )
    for potential, force, start, next_ in cases:
        places = newton(start, next_, force, slice_, 7)

        # The same path, with its middle place moved by 1/20.
        bent = [x + (k == 3) * exact("1/20") for k, x in enumerate(places)]
        if not phase_stands_still(places, potential, slice_) or phase_stands_still(
            bent, potential, slice_
        ):
            return False
    return True


@theorem
def a_spring_gathers_every_path():
    """Close to half a round the chance grows without end, so there the formula is refused."""
    return not chance_to_arrive.applies(exact("3.1")) and chance_to_arrive(3) > 1


@theorem
def a_slice_must_be_short():
    """A stiff spring swings within a few slices, and the sum over paths is then too low."""
    return not lowest_swing.applies(exact(10)) and lowest_swing.gap(exact(10)) > exact("0.02")


@theorem
def paths_and_waves_agree_on_a_well_without_a_formula():
    """In the well x^4 no formula is known. `wells` finds the energy at which a wave fits: 0.6680.

    The sum over paths is told nothing of waves, and comes to 0.6675 with slices of 1/20.
    """
    paths = energy_from_paths(lambda x: x**4, exact("5/2"), exact("1/20"))
    wave = _wells.level_by_area.raw(0, 4)
    return abs(paths / wave - 1) < exact("0.001")


@theorem
def a_path_needs_a_place_between_its_ends():
    """Two places alone are refused, and not found to be a path that bends."""
    slice_ = exact("1/10")
    places = newton(exact(1), exact("4/5"), lambda x: -4 * x**3, slice_, 7)
    return phase_stands_still.applies(places, lambda x: x**4, slice_) and not (
        phase_stands_still.applies(places[:2], lambda x: x**4, slice_)
    )
