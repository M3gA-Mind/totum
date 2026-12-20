"""Two bodies under forces that nature does not have, and what their motion must obey anyway.

Two numbers describe how a pair moves. `u` is how fast the distance grows, as a share of itself, and
`w` is how fast the pair turns, both per second. The push between them is made of steady parts, of
parts that grow with `u` or `w`, and of parts that grow with their squares. It is multiplied by the
distance, so a small pair and a large one move alike.

Then `u` and `w` follow a rule of their own, which holds no distance, no direction, and no mass. If
they come back to where they were, the pair moves to a beat: each beat repeats the last one, turned
and perhaps grown. A beat with no others beside it is a *rhythm*. Paths near it are drawn to it, or
pushed away. Springs and gravity have no rhythm.

No such force is known between two bodies on their own. Most of these take energy from nowhere, as
living or driven things seem to. An AI wrote the proofs that a theorem here does not hold, and no
mathematician has checked them. They are in `docs/research/invented-forces`, with what was known.
"""

from collections.abc import Iterable, Mapping
from itertools import chain, pairwise
from math import comb, lcm
from types import MappingProxyType

from totum.numbers.units import as_quantity, middle

_counting = use("counting")
_moving = use("moving_bodies")
_follow = use("simulation").follow
_second = quantity("1 s")

# The six parts a push can have: steady, as u, as w, and as each product of two
# of them.
_PARTS = ("1", "u", "w", "uu", "uw", "ww")

# In a mirror w turns into -w, and sideways into the other side. These parts
# change their sign.
_TWISTED = {"along": ("w", "uw"), "sideways": ("1", "u", "uu", "ww")}


def force(along=None, sideways=None):
    """A push with a part along the line between the bodies, and one sideways to it.

    Each names how much there is of `1`, `u`, `w`, `uu`, `uw`, and `ww`, in seconds. For a distance
    r, the push along `{"1": -3, "u": 2}` changes their relative speed by (-3 + 2 u) r each second:
    a spring that pulls, and a push that grows as they part. Sideways is to the left, seen from one
    body to the other, so that a pair that turns anticlockwise has w above zero. Nobody can change
    a force later, as every program that uses this one shares the forces here.
    """

    def listed(parts):
        """The parts by name, as exact numbers or unknowns, without those of
        which there is none."""
        if not isinstance(parts, Mapping):
            raise ChemError(
                f'give the parts of a force by name, as {{"u": 1}}, and not as {parts!r}'
            )
        for part in parts:
            if part not in _PARTS:
                raise ChemError(f"{part!r} is not one of the parts {', '.join(_PARTS)}")
        numbers = {
            part: much if isinstance(much, Unknown) else exact(much) for part, much in parts.items()
        }
        there = {  # what is there none of is left out
            part: much for part, much in numbers.items() if isinstance(much, Unknown) or much
        }

        # A view that cannot be written to, so that no program changes a shared
        # force.
        return MappingProxyType(there)

    along, sideways = ({} if parts is None else parts for parts in (along, sideways))
    return thing("force", along=listed(along), sideways=listed(sideways))


def _sum(parts, u, w):
    """The size of one side of a push at these u and w: each part times its
    product of u and w."""
    sizes = {"1": 1, "u": u, "w": w, "uu": u * u, "uw": u * w, "ww": w * w}
    return sum((much * sizes[part] for part, much in parts.items()), start=exact(0))


def pushes(one):
    """This force as a push between two bodies in a plane, for `pushes` of `moving_bodies`.

    Each body gets the same push, in opposite directions. Heavy pairs are pushed harder, so that
    their masses do not change how they move around each other.
    """

    def push(body, other):
        """The push on `body` from `other`, as two parts of a force in the
        plane."""
        # u and w as plain numbers, per second, and the two sides of the push
        # per second squared.
        u, w = growth_and_turning(body, other)
        u, w = u * _second, w * _second
        along, sideways = (_sum(parts, u, w) / _second**2 for parts in (one.along, one.sideways))
        x, y = _away(body, other)

        # The reduced mass: the push is this times how fast their relative speed
        # changes.
        shared = body.mass * other.mass / (body.mass + other.mass)

        # What the other body feels is the push on their difference. This one feels the opposite.
        return [-shared * (along * x - sideways * y), -shared * (along * y + sideways * x)]

    return push


def _away(body, other):
    """The line from one body to the other, as two numbers. Places outside a
    plane are refused."""
    if len(body.place) != 2 or len(other.place) != 2:
        raise ChemError("give places in a plane, with two numbers each")
    return [b - a for a, b in zip(body.place, other.place, strict=True)]


def growth_and_turning(body, other):
    """How fast the distance between two bodies grows, as a share of itself, and their turning."""
    x, y = _away(body, other)
    p, q = (b - a for a, b in zip(body.velocity, other.velocity, strict=True))
    square = x * x + y * y

    # The part of the relative speed along the line grows the distance; the part
    # across it turns.
    return (x * p + y * q) / square, (x * q - y * p) / square


def changes(one, u, w):
    """How fast `u` and `w` change under a force. With no push that is w^2 - u^2 and -2 u w."""
    if getattr(one, "name", None) != "force":
        raise ChemError(f"{one!r} is not a force, so make one with `force`")
    for number in (u, w):
        if not isinstance(number, Unknown) and as_quantity(number) is None:
            raise ChemError(f"u and w have to be numbers, and {number!r} is not an exact one")
    return _changes(one, u, w)


def _changes(one, u, w):
    """The same for numbers that were looked at before, as a path takes thousands of steps."""
    # The push adds to what the pair would do on its own: w^2 - u^2 for u, and
    # -2 u w for w.
    return _sum(one.along, u, w) + w * w - u * u, _sum(one.sideways, u, w) - 2 * u * w


def twists(one):
    """The parts of a force that would change if it were seen in a mirror.

    A mirror turns left into right, and so w into -w and a sideways push around.
    """
    return [
        f"{name} {part}"
        for name, parts in (("along", one.along), ("sideways", one.sideways))
        for part in parts
        if part in _TWISTED[name]
    ]


def _with_free_motion(one):
    """What changes u and w altogether, as the parts of two sums."""
    along, sideways = (
        {part: parts.get(part, exact(0)) for part in _PARTS} for parts in (one.along, one.sideways)
    )

    # Free motion adds w^2 - u^2 to the change of u, and -2 u w to the change of
    # w.
    along |= {"uu": along["uu"] - 1, "ww": along["ww"] + 1}
    return along, sideways | {"uw": sideways["uw"] - 2}


def _turning_only_if_turned(one, _average=None):
    """The sideways push has only parts with `w` and `uw`, and not exactly 2 of `uw`."""
    return set(one.sideways) <= {"w", "uw"} and one.sideways.get("uw", 0) != 2


def _as_in_a_mirror(one, _rhythms=None):
    """The force is the same in a mirror, and its sideways push has not exactly 2 of `uw`."""
    return not twists(one) and _turning_only_if_turned(one)


@law(when=_turning_only_if_turned)
def a_beat_grows_as_the_sideways_push_says(one, average):
    """The average of `u` over a beat follows from the sideways push alone, whatever the beat does.

    The turning w changes by w (b + c u). Where w is 0 it stays 0, so a beat keeps to one side, and
    ln |w| changes by b + c u. It is back after a beat, so b + c u is zero on average, and u is
    -b / c. Without a sideways push the pair keeps its spin, b
    is zero, and every beat leaves the distance as it was. This compares to a millionth, as beats
    are followed in steps.
    """
    # b is the part `w` of the sideways push, and c its part `uw` with the -2 of
    # free motion.
    _, sideways = _with_free_motion(one)
    return abs(average + sideways["w"] / sideways["uw"]) < exact("0.000001")


def drift(one):
    """What carries all paths the same way under a force that is the same in a mirror.

    It has the range of `a_mirror_leaves_no_rhythm`, and refuses other forces.
    """
    if not _as_in_a_mirror(one):
        raise ChemError(
            "there is no drift unless the force is the same in a mirror, and its sideways push has "
            "not exactly 2 of `uw`"
        )

    # The spread of the paths, weighed with a power of w, as
    # `a_mirror_leaves_one_drift` shows.
    along, sideways = _with_free_motion(one)
    return along["u"] - 2 * along["uu"] * sideways["w"] / sideways["uw"]


@law(when=_as_in_a_mirror)
def a_mirror_leaves_no_rhythm(one, rhythms):
    """A force that is the same in a mirror has no rhythm: a beat always has others beside it.

    If its `drift` is not zero, no path ever comes back, other than a pair that keeps u and w for
    ever. If it is zero, all paths around a centre do. This follows from a rule of Dulac and the
    theorem `a_mirror_leaves_one_drift`.
    """
    _counting.no_truth_values(rhythms=rhythms)
    return rhythms == 0


def _steady(one, centre):
    """The exact u and w of a pair that keeps them for ever. Others are refused."""
    if not isinstance(centre, tuple | list) or len(centre) != 2:
        raise ChemError(f"a steady pair is two exact numbers, u and w, and not {centre!r}")
    u, w = centre = tuple(exact(x) for x in centre)
    rates = changes(one, u, w)
    _known(one)
    if rates != (0, 0):
        raise ChemError(f"u = {u} and w = {w} do not stay as they are")
    return centre


def _known(one):
    """Refuse a force with parts that stand for any number, where only numbers will do."""
    for part, much in chain(one.along.items(), one.sideways.items()):
        if isinstance(much, Unknown):
            raise ChemError(f"this needs a number for each part, and `{part}` is unknown")


def _slopes(one, u, w):
    """How the changes of u and of w grow with u and with w, at one place."""
    return [
        (
            parts["u"] + 2 * parts["uu"] * u + parts["uw"] * w,
            parts["w"] + parts["uw"] * u + 2 * parts["ww"] * w,
        )
        for parts in _with_free_motion(one)
    ]


def _pace_around(one, u, w):
    """How fast paths very near a steady pair go around it, in radians per second."""
    (a, b), (c, d) = _slopes(one, u, w)

    # Near the pair the rule is linear, with these four slopes. Paths go round
    # it only if its growth rates are complex, and then their imaginary part is
    # the pace.
    if (a - d) ** 2 + 4 * b * c >= 0:
        raise ChemError(f"paths near u = {u} and w = {w} do not go round it")
    return sqrt(-b * c - (a - d) ** 2 / 4)


def neutral_order(one, u, w):
    """How many rhythms can be freed from a steady pair by small changes to the force: 0 to 3.

    A pair that keeps `u` and `w` can draw paths near it in, or push them off. In between it does
    neither at first, and higher and higher terms decide. Bautin found in 1952 that the third term
    is the last for rules like these, and that as many rhythms can be freed as there are terms that
    vanish. If all do, every path near it comes back, and the answer is `None`.
    """
    u, w = _steady(one, (u, w))
    along, sideways = _with_free_motion(one)

    (a, b), (c, d) = _slopes(one, u, w)
    _pace_around(one, u, w)  # refuses what paths do not go around

    # The sum of the slopes is how fast near paths grow on average: if it is not
    # zero, they are drawn in or pushed off already, and no rhythm can be freed.
    if a + d != 0:
        return 0
    square = a * d - b * c  # of the pace at which paths go round

    # A pair (p, q) stands for p + q i n, where n is the pace.
    def times(one, other):
        """The product of two such numbers, using (i n)^2 = -square."""
        return one[0] * other[0] - one[1] * other[1] * square, one[0] * other[1] + one[1] * other[0]

    def product(*numbers):
        """The product of any number of such numbers."""
        result = (exact(1), exact(0))
        for number in numbers:
            result = times(result, number)
        return result

    def add(one, other, much=1):
        """One such number plus `much` times another."""
        return one[0] + much * other[0], one[1] + much * other[1]

    def conjugate(one):
        """The mirror image of such a number: p - q i n."""
        return one[0], -one[1]

    # z = c du + (i n - a) dw turns at the pace n. These are du and dw for z and its mirror image.
    in_u = (exact(1) / (2 * c), -a / (2 * c * square))
    in_w = (exact(0), -exact(1) / (2 * square))
    ways_u, ways_w = (in_u, conjugate(in_u)), (in_w, conjugate(in_w))

    def bent(i, j):
        """How the change of z grows with a product of two ways, 0 for z and 1
        for its image.

        These are the parts of the change of z that are squares, as the rule
        bends away from a straight line."""

        def part(parts):
            """The square parts of one side of the rule, for ways i and j."""
            crossed = add(times(ways_u[i], ways_w[j]), times(ways_w[i], ways_u[j]))
            total = add((0, 0), times(ways_u[i], ways_u[j]), parts["uu"])
            total = add(total, crossed, parts["uw"] / 2)
            return add(total, times(ways_w[i], ways_w[j]), parts["ww"])

        return add(times((c, exact(0)), part(along)), times((-a, exact(1)), part(sideways)))

    # The parts of the change of z with z^2, with z times its image, and with
    # the image squared. From them come the three terms that decide, in order;
    # the first that is not zero gives the answer, and only its part with i n
    # counts.
    first, middle, last = bent(0, 0), add((0, 0), bent(0, 1), 2), bent(1, 1)
    image = conjugate(middle)
    length = times(middle, image)[0] - times(last, conjugate(last))[0]
    shared = add(image, first, 2)
    terms = (
        product(first, middle),
        product(shared, add(first, image, -2), image, last),
        product((length, exact(0)), shared, image, image, last),
    )
    return next((order for order, term in enumerate(terms, start=1) if term[1] != 0), None)


def _whole(number, what, least):
    """Refuse anything but a whole number of at least `least`, naming `what` it
    counts."""
    if type(number) is not int or number < least:
        raise ChemError(f"the {what} have to be a whole number of at least {least}, not {number!r}")


def follow(one, u, w, time, steps):
    """The values of (u, w, ln r, angle) on the way, from a pair with distance 1 and angle 0."""
    _whole(steps, "steps of a path", 1)
    if as_quantity(time) is None:
        raise ChemError(f"the time of a path has to be a number of seconds, and not {time!r}")
    changes(one, exact(u), exact(w))  # refuses what is not a force
    _known(one)

    def rule(state):
        """How fast each of u, w, ln r, and the angle changes: ln r grows by u,
        the angle by w."""
        u, w, _, _ = state
        return (*_changes(one, u, w), u, w)

    # A distance of 1 has ln r = 0.
    start = (exact(u), exact(w), exact(0), exact(0))
    return _follow(rule, start, time / steps, steps)


def fence(one, centre, start, count=100):
    """A closed line around a steady pair, through `start` beyond it, for `crossing` to judge.

    It is a path under a slightly different rule, with an even push away from the centre that is
    tuned until the path closes. The paths of the force itself should all cross such a line one way,
    unless the push is zero. But it is only a candidate, and `crossing` decides. Each of its
    edges is a curve with four marks (Bezier): its ends, and two that say how it leaves and arrives.
    """
    u, w = centre = _steady(one, centre)
    _whole(count, "edges of a fence", 3)
    if exact(start) <= 0:
        raise ChemError(f"a fence has to start above 0 from the centre, and not at {start}")

    # The fence starts straight to the right of the centre, and paths there go
    # up or down.
    first = (u + exact(start), w)
    upwards = changes(one, *first)[1] > 0

    def pushed(push):
        """The rule of the force, with an even push away from the centre of this
        size."""

        def rule(state):
            """How fast u and w change, pushed away from the centre in
            proportion to how far out."""
            rates = _changes(one, *state)
            return tuple(v + push * (x - m) for v, x, m in zip(rates, state, centre, strict=True))

        return rule

    def back(push, pace):
        """The log of how much further out the path comes back, and when. Some do not."""
        state, time, rule = first, exact(0), pushed(push)

        # Step until the path crosses the level of the centre on the right, the
        # way it started. It gives up after 20 rounds' worth of steps, or once
        # it is 100 times further out.
        for _ in range(20 * count):
            after = _follow(rule, state, pace, 1)[1]
            if after[0] > u and (state[1] < w <= after[1] if upwards else state[1] > w >= after[1]):
                break
            state, time = after, time + pace
            if max(abs(x - m) for x, m in zip(state, centre, strict=True)) > 100 * exact(start):
                return None
        else:
            return None
        low, high = exact(0), pace  # It comes back at some moment within this step.

        # Halve the step 40 times, to find that moment to 2^-40 of a step.
        for _ in range(40):
            half = (low + high) / 2
            after = _follow(rule, state, half, 1)[1]
            low, high = (half, high) if (after[1] < w) == upwards else (low, half)
        return middle(log((after[0] - u) / exact(start))).value, middle(time + low)

    # A step of a path is a `count`-th of one round of the paths nearest the
    # centre.
    pace = middle(2 * pi / _pace_around(one, u, w) / count).value
    push, found = exact(0), back(exact(0), pace)
    if found is None:
        raise ChemError("the path from here does not come back around the centre")

    # Tune the push by the secant method, until the path comes back to within
    # 1e-12 of its start, in log. A push that loses the path halves the step
    # instead.
    (gap, time), step = found, -found[0] / found[1]
    for _ in range(30):
        if abs(gap) < exact("1e-12"):
            break
        found = back(middle(push + step), pace)
        if found is None:
            step = step / 2
            continue
        before, push = (push, gap), middle(push + step)
        gap, time = found
        if gap != before[1]:
            step = gap * (push - before[0]) / (before[1] - gap)
    else:
        raise ChemError("no even push was found that closes the path from here")
    finer = max(1, -(-time // (count * pace)))  # steps for each edge, as short as those above
    rule = pushed(push)

    # Follow the closed path once more, and keep `count` places on it, ending
    # where it started.
    path = _follow(rule, first, middle(time / (count * finer)), count * finer)
    states, third = [*path[:-1:finer], first], middle(time / (3 * count))

    # Each edge leaves a place along the path, as a Bezier curve does: its two
    # inner marks are a third of the edge's time along the direction of the path
    # at each end.
    edges = [
        (
            _rounded(here),
            _rounded(x + v * third for x, v in zip(here, rule(here), strict=True)),
            _rounded(x - v * third for x, v in zip(there, rule(there), strict=True)),
            _rounded(there),
        )
        for here, there in pairwise(states)
    ]

    # It starts and ends exactly level with the centre, as `rhythm_between` asks.
    edges[0], edges[-1] = (first, *edges[0][1:]), (*edges[-1][:3], first)
    return edges


def _rounded(place):
    """Nearby numbers with twelve digits. Any line will do, as what is said of it is exact."""
    return tuple(exact(round(x * 10**12)) / 10**12 for x in place)


# A formula on an edge is a list of whole numbers, one for each mark (Bernstein), each times the
# number of ways to choose its place. If all are above zero, then so is the formula all the way. Two
# such lists multiply like the digits of two numbers. Only signs matter, so no fractions are needed.
def _marks(numbers):
    """The numbers of the marks of a formula, each times the number of ways to
    choose its place."""
    return [number * comb(len(numbers) - 1, k) for k, number in enumerate(numbers)]


def _product(one, other):
    """The product of two formulas written so, with as many marks as both have,
    less one."""
    total = [0] * (len(one) + len(other) - 1)
    for i, a in enumerate(one):
        for j, b in enumerate(other):
            total[i + j] += a * b
    return total


def _combined(weighted):
    """A sum of numbers times formulas, once all are written with as many marks."""
    weighted = [(much, one) for much, one in weighted if much]
    most = max((len(one) for _, one in weighted), default=1)

    # A formula gets more marks, and stays the same, when it is multiplied by a
    # formula that is 1.
    raised = [(much, _product(one, _marks([1] * (most - len(one) + 1)))) for much, one in weighted]
    return [sum(much * one[k] for much, one in raised) for k in range(most)]


def _edges(edges):
    """The edges of a fence as a list of exact numbers. They may come one by one."""

    def listed(things, many=None):
        """The things as a list, of `many` of them if that is given. Anything
        else is refused."""
        if not isinstance(things, Iterable) or isinstance(things, str):
            things = ()
        things = list(things)
        if not things or len(things) != (many or len(things)):
            raise ChemError("a fence is a list of edges, each with four marks of two exact numbers")
        return things

    return [
        tuple(tuple(exact(x) for x in listed(mark, 2)) for mark in listed(edge, 4))
        for edge in listed(edges)
    ]


def crossing(one, centre, edges):
    """Which way all paths cross a fence: 1 for outwards, -1 for inwards, and 0 if not shown.

    This is exact, and does not rely on how the fence was made. It shows three things for all points
    of each edge: the fence goes on around the centre, paths go around the same way, and they cross.
    An edge that could turn by a quarter or more is not shown, so that rounds can be counted.
    """
    centre, edges = _steady(one, centre), _edges(edges)
    if any(edge[3] != after[0] for edge, after in zip(edges, edges[1:] + edges[:1], strict=True)):
        raise ChemError("each edge of a fence has to start where the last one ends")

    # Scale every place, and every part of the force, by a common denominator,
    # so that all that follows is in whole numbers. Only signs are asked for, so
    # the scale does not matter.
    grains = lcm(*(x.denominator for mark in (centre, *chain(*edges)) for x in mark))
    along, sideways = _with_free_motion(one)
    parts = lcm(*(much.denominator for much in (*along.values(), *sideways.values())))
    signs, rounds = set(), 0
    for edge in edges:
        # The four marks of the edge in u and in w, and how far each is from the
        # centre.
        x, y = ([int(mark[way] * grains) for mark in edge] for way in (0, 1))
        far = [[a - int(m * grains) for a in way] for way, m in zip((x, y), centre, strict=True)]
        u, w = _marks(x), _marks(y)

        # Each product of u and w along the edge, as a formula; then the rule's
        # two rates there.
        sizes = {"1": [grains**2], "u": [grains * a for a in u], "w": [grains * a for a in w]}
        sizes |= {"uu": _product(u, u), "uw": _product(u, w), "ww": _product(w, w)}
        path = [
            _combined((int(much[part] * parts), sizes[part]) for part in _PARTS)
            for much in (along, sideways)
        ]

        # The direction of the fence along the edge, and the line from the
        # centre to it.
        line = [_marks([b - a for a, b in pairwise(way)]) for way in (x, y)]
        place = [_marks(way) for way in far]

        # Three cross products, each of which must keep one sign along the whole
        # edge: the fence turns around the centre, the paths turn around it, and
        # the paths cross the fence.
        shown = []
        for (a, b), (c, d) in ((place, line), (place, path), (path, line)):
            turned = _combined([(1, _product(a, d)), (-1, _product(b, c))])
            shown.append(1 if min(turned) > 0 else -1 if max(turned) < 0 else 0)
        if any(far[0][0] * a + far[1][0] * b <= 0 for a, b in zip(*far, strict=True)):
            return 0  # not all of the edge lies ahead, as seen from the centre towards its start
        signs.add(tuple(shown))

        # Count the edges that cross the level of the centre on its right: one
        # per round.
        rounds += far[0][3] > 0 and (far[1][0] < 0 <= far[1][3] or far[1][0] > 0 >= far[1][3])

    # Every edge must show the same three signs, and the fence must go round
    # exactly once.
    if len(signs) != 1 or rounds != 1:
        return 0
    fence_turns, path_turns, across = signs.pop()
    return across * fence_turns if path_turns else 0


def rhythm_between(one, centre, inner, outer):
    """Whether two fences show that some path between them comes back to where it was.

    They do if paths cross them in opposite directions: what is between them never gets out, or
    never got in. The fences cannot cut each other, as paths there would have to be steeper than
    the one and less steep than the other. And nothing stands still between them. Along a line from
    the centre, how fast paths go around is a + b r at the distance r, where b changes its sign in
    the opposite direction. So paths go the same way around on both fences, and in between. Then one
    of them comes back (Poincare and Bendixson).

    To tell which fence is further out, each has to start straight to the right of the centre, with
    the same w and a larger u, as those of `fence` do. For others the answer is no.
    """
    centre, inner, outer = _steady(one, centre), _edges(inner), _edges(outer)
    ways = crossing(one, centre, inner), crossing(one, centre, outer)

    # The first marks of each fence, to tell which is further out.
    near, far = inner[0][0], outer[0][0]
    return (
        ways in ((1, -1), (-1, 1))
        and far[1] == near[1] == centre[1]
        and centre[0] < near[0] < far[0]
    )


def rhythms_shown(one, centre, starts, count=100):
    """How many rhythms fences through these starts show around a steady pair. There may be more."""
    if not isinstance(starts, tuple | list) or len(starts) < 2:
        raise ChemError(f"give two or more starts of fences in a list, and not {starts!r}")
    if any(exact(start) >= exact(further) for start, further in pairwise(starts)):
        raise ChemError(
            "each start has to be further out than the one before, or rhythms count twice"
        )

    # Each pair of neighbouring fences crossed in opposite directions holds at
    # least one rhythm.
    fences = [fence(one, centre, start, count) for start in starts]
    return sum(rhythm_between(one, centre, inner, outer) for inner, outer in pairwise(fences))


# --- Forces that the search found ---------------------------------------------------------------

three_beats = force({"1": 1, "w": -5, "uu": 2, "uw": -2}, {"1": -3, "u": 1, "uu": 2, "uw": 2})
"""In its rhythm, u and w go round a circle, and the pair is back where it was after three beats."""

turning_drag = force({"u": -1, "w": -2, "uw": exact("0.6")})
"""A push along the line only. Its drag becomes a push once w is above 5/3 per second."""

one_twist = force({"1": -3, "u": -4, "uu": -1, "ww": 2}, {"w": -2, "uu": 1, "uw": 3})
"""Only `sideways uu` tells left from right. Two rhythms wait at u = -2 and w = 1 to be freed."""

three_rhythms = force(
    {"1": exact("-2.999"), "u": exact("-3.9995"), "uu": -1, "ww": 2},
    {"w": exact("-2.004"), "uu": 1, "uw": exact("2.998")},
)
"""A close neighbour of `one_twist`, with both of them free and a third further out."""


# --- What holds for every such force ------------------------------------------------------------


def _any_force(along=_PARTS, sideways=_PARTS):
    """A force with any amount of each of these parts."""
    return force(
        {part: unknown(f"a_{part}") for part in along},
        {part: unknown(f"b_{part}") for part in sideways},
    )


@theorem
def growth_and_turning_follow_a_rule_of_their_own():
    """Whatever the force, the masses, the places, and the speeds are.

    The push between the bodies moves them here by Newton's second law, with no use of `changes`.
    """
    # Any force, and a second body at any place (x, y) with any speed (p, q)
    # relative to the first.
    one, (x, y, p, q) = _any_force(), (unknown(name) for name in "xypq")
    metre, speed = quantity("1 m"), quantity("1 m/s")
    here = _moving.body(unknown("m", "kg", above=0), (0 * metre, 0 * metre), (0 * speed, 0 * speed))
    there = _moving.body(
        unknown("n", "kg", above=0), (x * metre, y * metre), (p * speed, q * speed)
    )
    with given(x**2 + y**2 > 0):
        # Newton: each body gains speed at its push over its mass, so their
        # difference gains both.
        back = pushes(one)(here, there)
        gained = [-f / there.mass - f / here.mass for f in back]

        # How fast x, y, p, and q change, each per second, for the chain rule in
        # `change`.
        rates = [(x, p / _second), (y, q / _second)]
        rates += [(v, gain / speed) for v, gain in zip((p, q), gained, strict=True)]
        u, w = growth_and_turning(here, there)
        u, w = u * _second, w * _second

        # The change of u and w, worked out from the bodies, is what `changes`
        # says it is.
        return all(
            show(change(seen, rates) * _second == wanted)
            for seen, wanted in zip((u, w), changes(one, u, w), strict=True)
        )


@theorem
def a_push_along_the_line_keeps_spin():
    """So w r^2 stays as it is, and a beat that brings w back brings the distance back too."""
    one, (r, u, w) = _any_force(sideways=()), (unknown(name) for name in "ruw")
    du, dw = changes(one, u, w)

    # The distance r grows at r u per second, so w r^2 changes by r^2 (dw + 2 u
    # w), which is 0.
    return show(change(w * r**2, [(r, r * u), (u, du), (w, dw)]) == 0)


@theorem
def a_mirror_leaves_one_drift():
    """Weighed with a power of w, the spread of the paths is the same number everywhere.

    The spread says how fast a small patch of neighbours grows. Weighed with w^s, it is w^s times
    what is worked out here, for the one s that makes u drop out. A path that comes back encloses a
    patch that cannot grow or shrink, so there is none unless that number is zero (Dulac).
    """
    # Any force that is the same in a mirror: it has none of the parts in
    # `_TWISTED`.
    mirrored = _any_force(("1", "u", "uu", "ww"), ("w", "uw"))
    u, w = unknown("u"), unknown("w")
    du, dw = changes(mirrored, u, w)
    along, sideways = _with_free_motion(mirrored)

    # For either sign of the part `uw`, where w is above 0: the spread is how
    # fast du grows with u plus how fast dw grows with w, and the weight w^s
    # adds s dw / w.
    for sign in (1, -1):
        with given(sign * sideways["uw"] > 0, w > 0):
            power = -1 - 2 * along["uu"] / sideways["uw"]
            spread = change(du, [(u, 1)]) + change(dw, [(w, 1)]) + power * dw / w
            if not show(spread == drift(mirrored)):
                return False
    return True


# --- A path that closes -------------------------------------------------------------------------


def _off_the_circle(u, w):
    """How far (u, w) is from the circle of radius 2 around (1, 1): zero on it,
    negative inside."""
    return (u - 1) ** 2 + (w - 1) ** 2 - 4


@theorem
def growth_and_turning_can_go_round_a_circle():
    """Under `three_beats`, what is on the circle stays on it, and no simulation is needed."""
    u, w = unknown("u"), unknown("w")
    rates = list(zip((u, w), changes(three_beats, u, w), strict=True))
    off = _off_the_circle(u, w)

    # The distance from the circle changes in proportion to itself, so where it
    # is 0 it stays 0.
    return show(change(off, rates) == 2 * (u - 1) * off)


@theorem
def after_three_beats_the_pair_is_back():
    """A beat turns it by a third of a circle and leaves the distance as it was.

    Two bodies of different mass are followed here, with nothing but the push between them.
    """
    metre, speed = quantity("1 m"), quantity("1 m/s")

    # 2 kg at rest, and 3 kg a metre away, moving so that u = 3 and w = 1: on
    # the circle.
    still = _moving.body(quantity("2 kg"), (0 * metre, 0 * metre), (0 * speed, 0 * speed))
    other = _moving.body(quantity("3 kg"), (metre, 0 * metre), (3 * speed, speed))

    # Three beats take 2 pi seconds, followed in 1200 ticks.
    tick = middle(2 * pi / 1200).value * _second
    start = (
        world(tick)
        .add("one", still)
        .add("two", other)
        .let(_moving.moves, _moving.pushes(pushes(three_beats)))
    )

    def apart(ticks):
        """The line from the first body to the second after this many ticks."""
        now = start.after(ticks * tick)
        return [b - a for a, b in zip(now.one.place, now.two.place, strict=True)]

    # After one beat the line has turned by a third of a circle; after three it
    # is back at (1, 0).
    third, whole = apart(400), apart(1200)
    return (
        abs(third[0] / metre - cos(2 * pi / 3)) < exact("0.00001")
        and abs(third[1] / metre - sin(2 * pi / 3)) < exact("0.00001")
        and abs(whole[0] / metre - 1) < exact("0.00001")
        and abs(whole[1] / metre) < exact("0.00001")
    )


@theorem
def other_paths_are_drawn_to_it():
    """After one beat, a small step off the circle is down to e^(-4 pi / 3), or 1.5% of it.

    This is to one part in a thousand. Most of what is left comes from the size of the first step,
    as the rule is exact only for the smallest ones.
    """
    # Start a ten-thousandth outside the circle, at u = 3 and w = 1, and follow
    # one beat.
    start = exact("3.0001")
    *_, (u, w, _, _) = follow(three_beats, start, 1, 2 * pi / 3, 2400)
    left = _off_the_circle(u, w) / _off_the_circle(start, 1)
    return abs(left / exp(-4 * pi / 3) - 1) < exact("0.001")


# --- Rhythms, and what they need ----------------------------------------------------------------


@theorem
def a_push_along_the_line_can_have_a_rhythm():
    """Drag holds the pair back while it turns slowly, and drives it while it turns fast.

    Paths cross both fences into the ring between them, so they are drawn to a rhythm there. As the
    pair keeps its spin, its distance then swings between two bounds for ever.
    """
    # The pair that neither grows nor shrinks, turning at 2 per second, and
    # fences 1 and 2.5 out.
    centre = (0, 2)
    inner, outer = (fence(turning_drag, centre, start, 200) for start in (1, exact("2.5")))
    return rhythm_between(turning_drag, centre, inner, outer)


@theorem
def one_twist_waits_to_free_two_rhythms():
    """Its other parts are all the same in a mirror. Without `sideways uu`, no change frees any."""
    without = force(one_twist.along, {"w": -2, "uw": 3})
    steady = (-2, 1)

    # Two terms vanish at its steady pair, so two rhythms can be freed. A plain
    # spring is neutral to every order: all paths near it come back.
    return (
        twists(one_twist) == ["sideways uu"]
        and neutral_order(one_twist, *steady) == 2
        and not twists(without)
        and neutral_order(force({"1": -4}), 0, 2) is None
    )


@theorem
def one_twist_is_enough_for_three_rhythms():
    """Four fences, crossed outwards, inwards, outwards, and inwards, have three rhythms between."""
    starts = [exact(text) for text in ("0.1", "0.4", "1.1", "2")]
    return (
        twists(three_rhythms) == ["sideways uu"]
        and rhythms_shown(three_rhythms, (-2, 1), starts, 200) == 3
    )


@theorem
def a_spring_has_no_rhythm():
    """The law covers a spring. Its drift is 0, and no fence is shown to be crossed.

    With drag the drift is -1, so that no path comes back.
    """
    # A spring pulls by 4 r; the dragged one also loses in proportion to u.
    spring, dragged = force({"1": -4}), force({"1": -4, "u": -1})
    closed = fence(spring, (0, 2), 1)
    return (
        a_mirror_leaves_no_rhythm(spring, 0)
        and drift(spring) == 0
        and drift(dragged) == -1
        and crossing(spring, (0, 2), closed) == 0
    )


@theorem
def a_spring_that_drives_grows_by_half_a_beat():
    """Push a pair on a spring along with its own speed, and u is 1/2 on average over a beat.

    Such a pair swings as e^(t / 2) times a wave, and comes back to its u and w twice in each wave.
    """
    # A spring that pulls by 3 r, pushes with u, and turns the pair faster as it
    # turns.
    driven = force({"1": -3, "u": 1}, {"w": 1})

    # Half a wave; after it, u and w are back at 1.5 and 2.
    beat = pi / sqrt(exact("2.75"))
    end = follow(driven, exact("1.5"), 2, beat, 400)[-1]
    return (
        abs(end[0] - exact("1.5")) < exact("0.000001")
        and abs(end[1] - 2) < exact("0.000001")
        and a_beat_grows_as_the_sideways_push_says(driven, end[2] / beat)
    )


@theorem
def the_laws_refuse_what_they_do_not_cover():
    """Each law and judge here raises an error, rather than answering, outside
    what it covers.

    `one_twist` has a sideways part `uu`, and so falls outside both laws; (1, 2)
    is not a steady pair of `turning_drag`, and (0, 0) is not one of
    `one_twist`."""

    def refuses(claim, *told):
        """Whether the claim, asked with these, raises a ChemError."""
        try:
            claim(*told)
        except ChemError:
            return True
        return False

    inner = fence(turning_drag, (0, 2), 1)
    return (
        refuses(a_beat_grows_as_the_sideways_push_says, one_twist, 0)
        and refuses(a_mirror_leaves_no_rhythm, one_twist, 0)
        and refuses(crossing, turning_drag, (1, 2), inner)
        and refuses(neutral_order, one_twist, 0, 0)
    )
