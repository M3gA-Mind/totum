"""Why a crowd cannot be followed one particle at a time: the BBGKY hierarchy.

N particles on a line pull on each other in pairs. For a quantity `q` of the places and speeds of
s of them, the average of `q` changes at a rate that the distribution of those s needs, and also
the distribution of s + 1: the pull of one more particle (Bogoliubov, Born, Green, Kirkwood and
Yvon). A crowd here is a list of members, each a full state of all the particles with a chance.
The left side is taken from the whole crowd, member by member, along the motion of all N
particles; the right side from reduced distributions only. For polynomials `q` and cubic springs
both sides are exact fractions, with no time step. Dropping the correlations of the extra
particle closes the chain (Vlasov) and is wrong in a crowd that has them.

Nothing here is held against a measurement. Both sides are sums over made-up crowds, so what is
shown is that the two ways to count agree, and not that a real gas follows either.

Tried: 8 polynomials (4 of one particle, 4 of two) in 5 crowds of 3 to 5 particles, all with the
cubic spring. Not tried: other forces, other polynomials, more than two particles in `who`.
"""

from itertools import product as _product

_bodies = use("interacting_bodies")
_mechanics = use("mechanics")
_probability = use("probability")

_M, _V, _ACC = quantity("1 m"), quantity("1 m/s"), quantity("1 m/s^2")


def stiffening_spring(stiffness):
    """The pull on a particle at `here` from one at `there`: stiffness times the distance cubed.

    A cube, because a linear pull averages to the pull of the average places, which needs no pairs.
    """
    if not isinstance(stiffness, Quantity) or not stiffness > 0 * stiffness:
        raise ChemError(f"a spring needs a stiffness above zero, in N/m^3, not {stiffness}")
    return lambda here, there: stiffness * (there - here) ** 3


def _count(n, what):
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ChemError(f"{what} must be a whole number of two or more, not {n!r}")


def crowd(chances, particles, total):
    """Particles whose places (whole metres) add up to `total`, but are otherwise independent.

    `chances` holds two dictionaries from a place to its chance: for particle 0, and for the others.
    A particle at place `p` starts at `p - 1` metres per second. A member is `(chance, states)`,
    with a place and a speed for each particle. A fixed total makes them depend on each other.
    """
    _count(particles, "the number of particles")
    if isinstance(total, bool) or not isinstance(total, int):
        raise ChemError(f"the total of the places must be a whole number, not {total!r}")
    if not isinstance(chances, (tuple, list)) or len(chances) != 2:
        raise ChemError("chances must be two dictionaries from a place to its chance")
    kinds = [chances[0 if i == 0 else 1] for i in range(particles)]
    members = []
    for places in _product(*(sorted(kind) for kind in kinds)):
        if sum(places) != total:
            continue
        chance = exact(1)
        for kind, place in zip(kinds, places, strict=True):
            chance *= kind[place]
        members.append((chance, tuple((place * _M, (place - 1) * _V) for place in places)))
    if not members:
        raise ChemError(f"no way to place {particles} particles with places adding to {total}")
    sure = sum(chance for chance, _ in members)
    return [(chance / sure, states) for chance, states in members]


def independent_crowd(first, others, particles):
    """Particle 0 takes one of the states `first` (a place and a speed), the others `others`.

    Every combination has the same chance. With `others` equal to `first` the particles are alike.
    """
    _count(particles, "the number of particles")
    for states in (first, others):
        if not isinstance(states, (tuple, list)) or not states:
            raise ChemError("each of `first` and `others` is a list of (place, speed) states")
    kinds = [tuple(first)] + [tuple(others)] * (particles - 1)
    count = len(first) * len(others) ** (particles - 1)
    return [(exact(1) / count, each) for each in _product(*kinds)]


def _marginal(ensemble, who):
    """The reduced distribution of the particles in `who`: a list of `(chance, their states)`."""
    return [(chance, tuple(states[i] for i in who)) for chance, states in ensemble]


def distribution(ensemble, who):
    """The same as a dictionary of chances, with exact numbers (of metres, and of metres per second)
    as keys so that equal states add."""
    message = _crowd_problem(ensemble, who)
    if message:
        raise ChemError(message)
    chances = {}
    for chance, states in _marginal(ensemble, who):
        key = tuple((_plain(x / _M), _plain(v / _V)) for x, v in states)
        chances[key] = chances.get(key, 0) + chance
    return chances


def _mean_speed(ensemble, who):
    """The average speed of particle `who`."""
    return sum(chance * states[who][1] for chance, states in ensemble)


def _follow_crowd(ensemble, force, mass_, step):
    """Every member after one step, followed by `interacting_bodies` with this pair force."""

    def push(one, other):
        return [force(one.place[0], other.place[0])]

    after = []
    for chance, states in ensemble:
        bodies = [_bodies.body(mass_, [x], [v]) for x, v in states]
        later = next(_bodies.follow(bodies, push, step))
        after.append((chance, tuple((b.place[0], b.velocity[0]) for b in later)))
    return after


def polynomial(*terms):
    """A quantity of the particles in `who`, as terms `(number, ((px, pv), ...))`.

    A term is the number times the product, over the particles, of place^px times speed^pv, with
    the place in metres and the speed in metres per second. `((1, ((0, 1), (0, 1))),)` is the
    speed of the first times the speed of the second.
    """
    out = []
    for term in terms:
        ok = isinstance(term, tuple) and len(term) == 2 and isinstance(term[1], tuple)
        ok = ok and all(
            isinstance(n, int) and not isinstance(n, bool) and n >= 0
            for powers in term[1]
            if isinstance(powers, tuple)
            for n in powers
        )
        ok = ok and all(isinstance(p, tuple) and len(p) == 2 for p in term[1])
        ok = ok and isinstance(term[0], int) and not isinstance(term[0], bool)
        if not ok:
            raise ChemError("a term is (number, ((px, pv), ...)) with whole powers of zero or more")
        out.append((term[0], term[1]))
    if not out or len({len(powers) for _, powers in out}) != 1:
        raise ChemError("a polynomial needs terms, each with powers for the same particles")
    return tuple(out)


def _plain(number):
    """A dimensionless number without its mark if it is exact (a fraction: fast), else as it is."""
    return number.value if isinstance(number, Quantity) and not number.error else number


def _numbers(states):
    """`(place, speed)` states as numbers of metres and of metres per second."""
    return [(_plain(x / _M), _plain(v / _V)) for x, v in states]


def _value(q, numbers):
    """The polynomial at these numbers `(place, speed)`."""
    total = 0
    for number, powers in q:
        term = number
        for (x, v), (px, pv) in zip(numbers, powers, strict=True):
            term = term * x**px * v**pv
        total += term
    return total


def _derivative(q, i, speed):
    """The polynomial's derivative by the speed (or the place) of its particle `i`."""
    out = []
    for number, powers in q:
        power = powers[i][1 if speed else 0]
        if power:
            moved = tuple(
                (px, pv - 1) if (j == i and speed) else (px - 1, pv) if j == i else (px, pv)
                for j, (px, pv) in enumerate(powers)
            )
            out.append((number * power, moved))
    return tuple(out)


def _change_of(q, states, pulls):
    """d q / dt for particles with these states and these pulls (accelerations, plain numbers)."""
    numbers = _numbers(states)
    total = 0
    for i, ((_, v), pull) in enumerate(zip(numbers, pulls, strict=True)):
        by_place, by_speed = _derivative(q, i, False), _derivative(q, i, True)
        if by_place:
            total += v * _value(by_place, numbers)
        if by_speed:
            total += _plain(pull) * _value(by_speed, numbers)
    return total


def _with_units(key):
    """A key of `distribution` (numbers of metres and of metres per second) as quantities."""
    return [(x * _M, v * _V) for x, v in key]


def _pull_on(force, mass_, here, others):
    """The acceleration of a particle at `here` from particles at the places `others`."""
    return sum((force(here, there) for there in others), 0 * force(here, here)) / mass_ / _ACC


_SHAPE = (
    "give a crowd of members (chance, states), a polynomial of fewer than all the particles, "
    "which of them as a tuple of distinct numbers, a pair force that can be called, and a mass "
    "above zero"
)


def _problem(ensemble, q, who, force, mass_):
    """What is wrong with the arguments of the hierarchy, or None."""
    try:
        n = len(ensemble[0][1])
        ok = all(len(states) == n for _, states in ensemble)
        ok = ok and isinstance(q, tuple) and len(q) > 0 and isinstance(who, tuple)
        ok = ok and len(who) == len(q[0][1]) and 0 < len(who) < n
        ok = ok and len(set(who)) == len(who)
        ok = ok and all(isinstance(i, int) and not isinstance(i, bool) and 0 <= i < n for i in who)
        ok = ok and isinstance(mass_, Quantity) and mass_.to("kg") and mass_ > 0 * mass_
        ok = ok and callable(force)
        ok = ok and all(len(powers) == len(who) for _, powers in q)
    except ChemError, TypeError, IndexError, ValueError, KeyError, AttributeError:
        ok = False
    return None if ok else _SHAPE


def _checked(ensemble, q, who, force, mass_):
    message = _problem(ensemble, q, who, force, mass_)
    if message:
        raise ChemError(message)


def _crowd_problem(ensemble, who):
    """What is wrong with a crowd and a choice of its particles, or None."""
    try:
        n = len(ensemble[0][1])
        ok = all(len(states) == n for _, states in ensemble)
        ok = ok and isinstance(who, tuple) and 0 < len(who) <= n and len(set(who)) == len(who)
        ok = ok and all(isinstance(i, int) and not isinstance(i, bool) and 0 <= i < n for i in who)
    except TypeError, IndexError, ValueError, KeyError, AttributeError:
        ok = False
    return None if ok else "give a crowd of members (chance, states) and a tuple of its particles"


def followed_rate(ensemble, q, who, force, mass_):
    """How fast the average of `q` changes, from the whole crowd followed in time.

    For each member the speeds, and the pull of ALL the other particles, move every particle; the
    rate of `q` along that motion is averaged. A plain number, per second.
    """
    _checked(ensemble, q, who, force, mass_)
    total = 0
    for chance, states in ensemble:
        places = [x for x, _ in states]
        pulls = [_pull_on(force, mass_, places[i], places[:i] + places[i + 1 :]) for i in who]
        total += chance * _change_of(q, [states[i] for i in who], pulls)
    return total


def followed_rate_in_steps(ensemble, q, who, force, mass_, step):
    """The same from `interacting_bodies`: the average of `q` a step later less a step earlier.

    Approximate: the leapfrog step is second order, so the difference over two steps is the rate to
    about the square of the step.
    """
    _checked(ensemble, q, who, force, mass_)
    if not (isinstance(step, Quantity) and step > 0 * step):
        raise ChemError(f"a step needs a time above zero, not {step!r}")
    step.to("s")

    def average(crowd_):
        return sum(
            chance * _value(q, _numbers([states[i] for i in who])) for chance, states in crowd_
        )

    after = _follow_crowd(ensemble, force, mass_, step)
    before = _follow_crowd(ensemble, force, mass_, -step)
    return (average(after) - average(before)) / (2 * step / quantity("1 s"))


def reduced_distributions(ensemble, who, nearby=True):
    """The only distributions that the equation for `who` may look at: `who`, and `who` with each
    other particle (the next level) unless `nearby` is False, and each other particle alone."""
    message = _crowd_problem(ensemble, who)
    if message or len(who) == len(ensemble[0][1]):
        raise ChemError(message or "choose fewer particles than the whole crowd")
    n = len(ensemble[0][1])
    out = {who: distribution(ensemble, who)}
    if nearby:
        for k in range(n):
            if k not in who:
                out[(k,)] = distribution(ensemble, (k,))
                out[(*who, k)] = distribution(ensemble, (*who, k))
    return out


def rate_from_reduced(reduced, q, who, n, force, mass_, next_level="given", alike=False):
    """How fast the average of `q` changes, from reduced distributions alone (the BBGKY equation).

    The sum of the speeds times the derivatives of `q` by the places, plus the pulls of the
    particles in `who` on each other times its derivatives by the speeds, both averaged over the
    distribution of `who`; plus the pull of each of the other `n - s` particles, averaged over the
    distribution of `who` with that particle. `reduced` comes from `reduced_distributions`.
    `next_level` is "given" for that last distribution, "product" to replace it by the product of
    the distribution of `who` and of that particle (the mean-field closure), or "left_out" to drop
    the term. With `alike` the particles are alike, and the term of the first other one counts
    `n - s` times.
    """
    if next_level not in ("given", "product", "left_out"):
        raise ChemError('next_level is "given", "product" or "left_out"')
    if not isinstance(n, int) or isinstance(n, bool) or n < 2:
        raise ChemError(f"the number of particles is a whole number of two or more, not {n!r}")
    if not isinstance(reduced, dict) or not isinstance(who, tuple) or who not in reduced:
        raise ChemError("the reduced distributions must hold the distribution of `who`")
    if not (isinstance(q, tuple) and q and callable(force) and isinstance(mass_, Quantity)):
        raise ChemError(_SHAPE)
    if not mass_ > 0 * mass_:
        raise ChemError(_SHAPE)
    total = 0
    for key, chance in reduced[who].items():
        states = _with_units(key)
        places = [x for x, _ in states]
        pulls = [
            _pull_on(force, mass_, places[i], places[:i] + places[i + 1 :]) for i in range(len(who))
        ]
        total += chance * _change_of(q, states, pulls)
    if next_level == "left_out":
        return total
    others = [k for k in range(n) if k not in who]
    for k in others[:1] if alike else others:
        weight = (n - len(who)) if alike else 1
        if next_level == "given":
            joint = reduced.get((*who, k))
        else:
            joint = None
            if (k,) in reduced:
                joint = {
                    key + single: p * r
                    for key, p in reduced[who].items()
                    for single, r in reduced[(k,)].items()
                }
        if joint is None:
            raise ChemError(f"the reduced distributions lack the one with particle {k}")
        for key, chance in joint.items():
            *mine, (there, _) = _with_units(key)
            for i, (here, _) in enumerate(mine):
                by_speed = _derivative(q, i, True)
                if by_speed:
                    total += (
                        weight
                        * chance
                        * _pull_on(force, mass_, here, [there])
                        * _value(by_speed, _numbers(mine))
                    )
    return total


def _a_crowd(ensemble, q, who, force, mass_, alike: bool):
    """The arguments give a crowd of members (chance, states), a polynomial of fewer than all the
    particles, which of them as a tuple of distinct numbers, a pair force that can be called, and
    a mass above zero.
    """
    return _problem(ensemble, q, who, force, mass_) is None


@law(
    when=_a_crowd,
    source=(
        "Wikipedia, BBGKY hierarchy (Bogoliubov, Born, Green, Kirkwood, Yvon), "
        "https://en.wikipedia.org/wiki/BBGKY_hierarchy"
    ),
)
def bbgky_equation(ensemble, q, who, force, mass_, alike: bool):
    """The average of any polynomial `q` of the particles in `who` changes as the equation says.

    The rate along the motion of the whole crowd equals the rate from the reduced distributions of
    `who` and of `who` with one more particle. `alike` says that all particles are alike, and the
    one-more term is then taken once and counted `n - s` times. Exact for polynomials and
    springs, with no step in time.

    Tried on 8 polynomials (v, x v, v^2 and 3 x - v^2 + 2 x^3 v of one particle; v0 v1, x0 v1,
    x0 v0 x1 v1 and (v0 - v1)^2 of two) in 5 crowds with 188 cases: three independent particles,
    three tied by a rule so that each pair is uniform, four and five whose places add to a fixed
    total, and four alike ones; with the cubic spring only. The pair force must be equal and
    opposite and depend on the places only.
    """
    n = len(ensemble[0][1])
    reduced = reduced_distributions(ensemble, who)
    return followed_rate(ensemble, q, who, force, mass_) == rate_from_reduced(
        reduced, q, who, n, force, mass_, "given", alike
    )


def _uncorrelated(ensemble, q, who, force, mass_, alike):
    """Every other particle is distributed as a product with the particles in `who`, so each
    distribution of `who` with one more is the product of the two."""
    if _problem(ensemble, q, who, force, mass_):
        return False
    n = len(ensemble[0][1])
    reduced = reduced_distributions(ensemble, who)
    return all(
        reduced[(*who, k)]
        == {
            key + single: p * r
            for key, p in reduced[who].items()
            for single, r in reduced[(k,)].items()
        }
        for k in range(n)
        if k not in who
    )


@law(
    when=_uncorrelated,
    source=(
        "Wikipedia, BBGKY hierarchy (Bogoliubov, Born, Green, Kirkwood, Yvon), "
        "https://en.wikipedia.org/wiki/BBGKY_hierarchy"
    ),
)
def mean_field_closure(ensemble, q, who, force, mass_, alike: bool):
    """With no correlation of the other particles with `who`, the equation closes on `who` alone.

    The distribution of `who` with one more particle is the product of the two, so the rate needs
    only the distributions of `who` and of each particle alone: every particle feels the average
    of the others (Vlasov). Outside its range the closure is wrong: see `bbgky_equation`.

    Tried on the same 8 polynomials as `bbgky_equation`: exact in the crowd of three independent
    particles, where it is in range; wrong in the crowd of four whose places add to 4, which is
    out of range; and in the crowd of three tied by a rule so that each pair is uniform it is in
    range, and exact, for the 4 polynomials of one particle, and out of range, and wrong, for
    the 4 of two. Only these crowds and the cubic spring.
    """
    _checked(ensemble, q, who, force, mass_)
    n = len(ensemble[0][1])
    reduced = reduced_distributions(ensemble, who)
    return followed_rate(ensemble, q, who, force, mass_) == rate_from_reduced(
        reduced, q, who, n, force, mass_, "product", alike
    )


_KEEP = 25


def _crowd_problem_of_steps(first, others, particles, stiffness, mass_, step):
    """Whether the arguments of the mean-field step make sense: what is wrong, or None."""
    try:
        for states in (first, others):
            for x, v in states:
                x.to("m"), v.to("m/s")
        stiffness.to("N/m^3"), mass_.to("kg"), step.to("s")
        ok = len(first) > 0 and len(others) > 0
        ok = ok and isinstance(particles, int) and not isinstance(particles, bool)
        ok = ok and particles >= 2
        ok = ok and stiffness > 0 * stiffness and mass_ > 0 * mass_ and step > 0 * step
    except ChemError, TypeError, ValueError, AttributeError:
        ok = False
    return (
        None
        if ok
        else (
            "give two lists of (place in m, speed in m/s) states, a number of particles of two or "
            "more, a stiffness in N/m^3, a mass in kg and a step in s, all above zero"
        )
    )


def _mean_field_pull(first, others, particles, stiffness, mass_):
    """The pull on particle 0 from `particles - 1` others, from single distributions alone."""
    force = stiffening_spring(stiffness)
    each = sum(force(here, there) for here, _ in first for there, _ in others)
    return (particles - 1) * each / (len(first) * len(others)) / mass_


def _short_and_loose(first, others, particles, stiffness, mass_, step):
    """The step is under a sixtieth of the time to cross the spread at the highest speed, its
    square under a fiftieth of mass / (others * stiffness * spread^2), the square of the time in
    which the pull swings a particle across the spread, and 25 times the largest change of the
    pull in the step is below the average pull (which must not nearly cancel)."""
    if _crowd_problem_of_steps(first, others, particles, stiffness, mass_, step):
        return False
    places = [x for x, _ in tuple(first) + tuple(others)]
    spread = max(places) - min(places)
    fastest = max(abs(v) for _, v in tuple(first) + tuple(others))
    if not spread > 0 * spread:
        return False
    strongest = (particles - 1) * stiffness * spread**3 / mass_
    swing = 6 * (particles - 1) * stiffness * spread**2 * (fastest + step * strongest) / mass_
    pull = abs(_mean_field_pull(first, others, particles, stiffness, mass_))
    return (
        60 * step * fastest < spread
        and 50 * step**2 * (particles - 1) * stiffness * spread**2 < mass_
        and step * swing * _KEEP < pull
    )


def _let_the_crowd_move(first, others, particles, stiffness, mass_, step):
    """Follow every member of a crowd that starts independent, in 8 steps, and average one speed."""
    message = _crowd_problem_of_steps(first, others, particles, stiffness, mass_, step)
    if message:
        raise ChemError(message)
    start = independent_crowd(first, others, particles)
    force = stiffening_spring(stiffness)
    later = start
    for _ in range(8):
        later = _follow_crowd(later, force, mass_, step / 8)
    return _mean_speed(later, 0) - _mean_speed(start, 0)


def _state(place, speed):
    return (quantity(f"{place} m"), quantity(f"{speed} m/s"))


_FIRST = (_state(0, 1), _state(2, -1))
_OTHERS = (_state(1, 0), _state(3, 2))
_TRIED = [
    (_FIRST, _OTHERS, 2, quantity("1 N/m^3"), quantity("1 kg"), quantity("2 ms")),
    (_FIRST, _OTHERS, 3, quantity("1 N/m^3"), quantity("1 kg"), quantity("2 ms")),
    (_FIRST, _OTHERS, 4, quantity("1 N/m^3"), quantity("2 kg"), quantity("2 ms")),
]


@reduction(
    of=_let_the_crowd_move,
    tried=_TRIED,
    within=exact("0.03"),
    when=_short_and_loose,
)
def mean_field_speed_change(first, others, particles, stiffness, mass_, step):
    """The average speed of a particle in a crowd that starts independent changes by the pull of
    the single-particle distributions (Vlasov's closure), times the time.

    Approximate: to 3% in its range. In 138 random crowds (1 or 2 states for the first particle, 1
    to 3 for the others, 2, 3 or 5 particles, 0.2, 1 and 5 kg, 0.5 and 4 N/m^3) at 99% of the
    longest step it is off by 2.0% at most. It is a first-order step: the pull is taken at the
    start and the particles are not allowed to move. The step has to be short for that, and the
    pull must not nearly cancel, or the relative error has no bound. The raw run follows all
    members in 8 sub-steps, and 4 times as many move the gaps at the edges by under 0.01%.
    """
    message = _crowd_problem_of_steps(first, others, particles, stiffness, mass_, step)
    if message:
        raise ChemError(message)
    return step * _mean_field_pull(first, others, particles, stiffness, mass_)


_C0 = {0: exact("1/2"), 1: exact("1/4"), 2: exact("1/4")}
_C1 = {0: exact("1/3"), 1: exact("1/3"), 2: exact("1/3")}
_K, _KG = quantity("1 N/m^3"), quantity("1 kg")
_PULL = stiffening_spring(_K)

_THREE = ((0 * _M, _V), (1 * _M, 0 * _V), (3 * _M, -_V))


def _labelled(weights):
    """Three particles that take the places in `_THREE` by number 0, 1, 2, where the numbers, each
    times its weight, add up to a multiple of 3. Each particle alone and each pair is uniform."""
    return [
        (exact(1) / 9, tuple(_THREE[i] for i in numbers))
        for numbers in _product(range(3), repeat=3)
        if sum(w * i for w, i in zip(weights, numbers, strict=True)) % 3 == 0
    ]


# Quantities that the equations are tried on. Each is a sum of terms (number, ((px, pv), ...)),
# with one pair of powers for each particle asked about.
_ONE = [
    polynomial((1, ((0, 1),))),  # v
    polynomial((1, ((1, 1),))),  # x v
    polynomial((1, ((0, 2),))),  # v^2
    polynomial((3, ((1, 0),)), (-1, ((0, 2),)), (2, ((3, 1),))),  # 3 x - v^2 + 2 x^3 v
]
_TWO = [
    polynomial((1, ((0, 1), (0, 1)))),  # v0 v1
    polynomial((1, ((1, 0), (0, 1)))),  # x0 v1
    polynomial((1, ((1, 1), (1, 1)))),  # x0 v0 x1 v1
    polynomial((1, ((0, 2), (0, 0))), (-2, ((0, 1), (0, 1))), (1, ((0, 0), (0, 2)))),  # (v0-v1)^2
]
_CROWDS = {
    "four particles whose places add to 4": (crowd((_C0, _C1), 4, 4), False),
    "four alike particles whose places add to 4": (crowd((_C1, _C1), 4, 4), True),
    "five particles whose places add to 5": (crowd((_C0, _C1), 5, 5), False),
    "three independent particles": (independent_crowd(_THREE[:2], _THREE[1:], 3), False),
    "three tied so that each pair is uniform": (_labelled((1, 1, 2)), False),
}


def _cases():
    """Every crowd, with each one particle and each pair of particles that it has, and each of the
    polynomials for that many: `(name, crowd, alike, who, q)`."""
    for name, (ensemble, alike) in _CROWDS.items():
        n = len(ensemble[0][1])
        choices = [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
        for who in choices:
            for q in _ONE if len(who) == 1 else _TWO:
                yield name, ensemble, alike, who, q


@theorem
def the_equation_holds_for_every_quantity_tried_in_every_crowd():
    """4 polynomials of one particle (v, x v, v^2, 3 x - v^2 + 2 x^3 v) and 4 of two (v0 v1, x0 v1,
    x0 v0 x1 v1, (v0 - v1)^2), in 5 crowds of 3, 4 and 5 particles (one of them of alike particles,
    which uses the (N - s) form), for every one particle or pair that they fit: 188 cases. In each
    the rate along the whole crowd equals the rate from the reduced distributions exactly, with no
    time step. The crowds are: three independent particles; three tied by a rule so that each pair
    is uniform; four and five particles whose places add to a fixed total; four alike ones."""
    count = 0
    for _, ensemble, alike, who, q in _cases():
        if not bbgky_equation(ensemble, q, who, _PULL, _KG, alike):
            return False
        count += 1
    return count == 188


@theorem
def leaving_out_the_next_distribution_fails_for_each_crowd():
    """The same 188 cases with the term of the next distribution left out: in 160 of them the
    rate is then wrong, and for each of the 5 crowds, with one particle and with two, at least one
    quantity is wrong. In the other 28 the pull of the others averages to nothing in that crowd
    (for instance by symmetry), so that nothing is lost."""
    failed, wrong_in = 0, set()
    for name, ensemble, alike, who, q in _cases():
        n = len(ensemble[0][1])
        reduced = reduced_distributions(ensemble, who, nearby=False)
        closed_off = rate_from_reduced(reduced, q, who, n, _PULL, _KG, "left_out", alike)
        if closed_off != followed_rate(ensemble, q, who, _PULL, _KG):
            failed += 1
            wrong_in.add((name, len(who)))
    return failed == 160 and len(wrong_in) == 10


def _edge(first, others, particles, stiffness, mass_):
    """The longest step in the range of `mean_field_speed_change`, found by halving."""
    low, high = quantity("0 s"), quantity("10 s")
    for _ in range(40):
        middle_ = (low + high) / 2
        if _short_and_loose(first, others, particles, stiffness, mass_, middle_):
            low = middle_
        else:
            high = middle_
    return low


@theorem
def dropping_correlations_is_exact_for_independent_crowds_and_wrong_for_correlated_ones():
    """The closure (the next distribution replaced by a product) gives the rate of every one of the
    8 quantities in the independent crowd, which is in its range. The crowd of four whose places
    add to 4 is not in the range for any of them, and the closure is wrong for the 4 of one particle
    and for the 4 of two. The crowd of three tied by a rule has every pair uniform: it is in the
    range for the quantities of one particle, where the closure holds, and out of it for those of
    two, where the closure is wrong."""
    independent = _CROWDS["three independent particles"][0]
    tied = _CROWDS["three tied so that each pair is uniform"][0]
    correlated = _CROWDS["four particles whose places add to 4"][0]
    for ensemble in (independent,):
        for who, group in (((0,), _ONE), ((0, 1), _TWO)):
            if not all(mean_field_closure(ensemble, q, who, _PULL, _KG, False) for q in group):
                return False
    for who, group in (((0,), _ONE), ((0, 1), _TWO)):
        for q in group:
            wrong = rate_from_reduced(
                reduced_distributions(correlated, who),
                q,
                who,
                4,
                _PULL,
                _KG,
                "product",
                False,
            )
            if mean_field_closure.applies(correlated, q, who, _PULL, _KG, False):
                return False
            if wrong == followed_rate(correlated, q, who, _PULL, _KG):
                return False
    return all(
        mean_field_closure.applies(tied, q, (0,), _PULL, _KG, False)
        and mean_field_closure(tied, q, (0,), _PULL, _KG, False)
        for q in _ONE
    ) and all(
        not mean_field_closure.applies(tied, q, (0, 1), _PULL, _KG, False)
        and rate_from_reduced(
            reduced_distributions(tied, (0, 1)), q, (0, 1), 3, _PULL, _KG, "product"
        )
        != followed_rate(tied, q, (0, 1), _PULL, _KG)
        for q in _TWO
    )


@theorem
def the_followed_steps_of_interacting_bodies_give_the_same_rate():
    """Following the crowd of four (19 members) with `interacting_bodies` for 0.1 ms each way, the
    change of the average of each of the 8 quantities (of particle 0, and of particles 0 and 1)
    per second agrees with the exact rate to 1e-5 of it (1.2e-6 at most). This is the check of the
    calculus that the exact rates share. It is approximate: a second-order step is off by about
    the step squared (1.2e-4 at 1 ms, a hundred times more)."""
    ensemble = _CROWDS["four particles whose places add to 4"][0]
    short = quantity("0.1 ms")
    for who, group in (((0,), _ONE), ((0, 1), _TWO)):
        for q in group:
            exact_rate = followed_rate(ensemble, q, who, _PULL, _KG)
            stepped = followed_rate_in_steps(ensemble, q, who, _PULL, _KG, short)
            if not abs(stepped - exact_rate) < abs(exact_rate) / 100000:
                return False
    return True


@theorem
def a_followed_crowd_keeps_the_momentum_of_every_member():
    """Pairs pull equally and oppositely: after 50 ms every one of the 19 members of the crowd of
    four has the momentum it started with."""
    ensemble = _CROWDS["four particles whose places add to 4"][0]
    later = _follow_crowd(ensemble, _PULL, _KG, quantity("50 ms"))
    return all(
        _mechanics.momentum_is_conserved(
            [(_KG, v) for _, v in before], [(_KG, v) for _, v in after]
        )
        for (_, before), (_, after) in zip(ensemble, later, strict=True)
    )


@theorem
def the_reduced_distributions_of_a_crowd_agree_with_each_other():
    """Summing the pair distribution over one particle gives the single one, and every one adds up
    to 1, for the 19 members of four particles."""
    crowd_now = _CROWDS["four particles whose places add to 4"][0]
    pair, single = distribution(crowd_now, (0, 2)), distribution(crowd_now, (0,))
    summed = {}
    for ((here, _), _), chance in pair.items():
        summed[here] = summed.get(here, 0) + chance
    return (
        {here: chance for ((here, _),), chance in single.items()} == summed
        and _probability.chances_add_to_one(pair)
        and _probability.chances_add_to_one(single)
        and _probability.chances_add_to_one(distribution(crowd_now, (0, 1, 2)))
    )


@theorem
def the_second_equation_needs_the_third_particle():
    """Two crowds of three: one independent (27 members), one with its places tied by a rule that
    leaves every single and every pair distribution the same (9 members). Their pair distributions
    agree, and so does the part of the rate of v0 v1 that pairs give (-14 m2/s3 per second). The
    crowds themselves differ in that rate: -14 for the independent one and -18 for the tied one.
    Only the rate with the triples says so: left out, it is right for the independent crowd (the
    third particle pulls equally both ways) and 22% off for the tied one."""
    free = independent_crowd(_THREE, _THREE, 3)
    tied = _labelled((1, 1, 2))
    q, who = _TWO[0], (0, 1)
    rates = [followed_rate(each, q, who, _PULL, _KG) for each in (free, tied)]
    pairs_only = [
        rate_from_reduced(
            reduced_distributions(each, who, nearby=False), q, who, 3, _PULL, _KG, "left_out"
        )
        for each in (free, tied)
    ]
    return (
        all(
            distribution(free, w) == distribution(tied, w)
            for w in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2))
        )
        and pairs_only[0] == pairs_only[1]
        and rates[0] != rates[1]
        and all(bbgky_equation(each, q, who, _PULL, _KG, False) for each in (free, tied))
        and pairs_only[0] == rates[0]
        and pairs_only[1] != rates[1]
        and abs(pairs_only[1] - rates[1]) > abs(rates[1]) / 5
    )


@theorem
def dropping_correlations_is_off_by_about_one_over_the_number_of_particles():
    """For 4, 5 and 6 particles whose places add up to the number of them, drawn as in `crowd`,
    the closure of the rate of the speed of particle 0 is 8.3%, 5.3% and 4.8% too small: N times the
    error is 0.33, 0.27 and 0.29, and the error falls. This is seen in this one family of crowds
    and for this quantity; it is not derived, and it is not claimed for any other force or crowd."""
    errors = []
    for n in (4, 5, 6):
        crowd_now = crowd((_C0, _C1), n, n)
        reduced = reduced_distributions(crowd_now, (0,))
        full = rate_from_reduced(reduced, _ONE[0], (0,), n, _PULL, _KG, "given")
        closed = rate_from_reduced(reduced, _ONE[0], (0,), n, _PULL, _KG, "product")
        errors.append((full - closed) / full)
    return (
        all(
            exact("1/4") < n * error < exact("2/5")
            for n, error in zip((4, 5, 6), errors, strict=True)
        )
        and errors[0] > errors[1] > errors[2] > 0
    )


_SETS = (
    (_FIRST, _OTHERS),
    ((_state(0, 1), _state(1, -1)), (_state(2, 0), _state(5, 3))),
    ((_state(0, 2),), (_state(1, 0), _state(2, -1), _state(4, 1))),
)


@theorem
def the_mean_field_step_holds_inside_its_range_and_fails_outside():
    """Twelve cases at 99% of the longest step (3 sets of states, 2 and 3 particles, 0.2 and 1 kg)
    are each off by under 0.35% (0.30% at most), though the range allows 3%. At twice the longest
    step the range is False in each. The formula is off by 145% at 0.4 s with 4 particles, which
    the range also refuses."""
    gaps = []
    for first, others in _SETS:
        for particles in (2, 3):
            for mass_ in (quantity("0.2 kg"), quantity("1 kg")):
                args = (first, others, particles, _K, mass_)
                edge = _edge(*args)
                if mean_field_speed_change.applies(*args, 2 * edge):
                    return False
                gaps.append(mean_field_speed_change.gap(*args, edge * exact("0.99")))
    long_step = (_FIRST, _OTHERS, 4, _K, _KG, quantity("0.4 s"))
    return (
        max(gaps) < exact("0.0035")
        and not mean_field_speed_change.applies(*long_step)
        and mean_field_speed_change.gap(*long_step) > exact("1.4")
    )


def _refuses(call, words):
    """Whether `call()` raises a ChemError that says `words`."""
    try:
        call()
    except ChemError as error:
        return words in str(error)
    return False


@theorem
def senseless_input_is_refused_with_a_message():
    """Text, None, True, zero, a negative stiffness and a wrong shape of quantity are refused."""
    ensemble = _CROWDS["three independent particles"][0]
    q = _ONE[0]
    return (
        _refuses(lambda: stiffening_spring("1"), "stiffness above zero")
        and _refuses(lambda: stiffening_spring(quantity("-1 N/m^3")), "stiffness above zero")
        and _refuses(lambda: stiffening_spring(None), "stiffness above zero")
        and _refuses(lambda: crowd((_C0, _C1), True, 4), "`particles` must be a number, not True")
        and _refuses(lambda: crowd((_C0, _C1), 1, 4), "two or more")
        and _refuses(lambda: crowd((_C0, _C1), "4", 4), "two or more")
        and _refuses(lambda: independent_crowd(_THREE, _THREE, 0), "two or more")
        and _refuses(lambda: independent_crowd(None, _THREE, 3), "list of (place, speed)")
        and _refuses(
            lambda: mean_field_speed_change(_FIRST, _OTHERS, 3, _K, _KG, quantity("0 s")),
            "does not cover this case",
        )
        and _refuses(
            lambda: mean_field_speed_change(_FIRST, _OTHERS, True, _K, _KG, quantity("1 s")),
            "`particles` must be a number, not True",
        )
        and _refuses(
            lambda: mean_field_speed_change(_FIRST, _OTHERS, 3, "1", _KG, quantity("1 s")),
            "does not cover this case",
        )
        and _refuses(
            lambda: mean_field_speed_change(_FIRST, _OTHERS, 3, _K, _KG, quantity("1 m")),
            "does not cover this case",
        )
        and not mean_field_speed_change.applies(None, _OTHERS, 3, _K, _KG, quantity("1 s"))
        and not mean_field_speed_change.applies(_FIRST, _OTHERS, 3, _K, _KG, quantity("-1 s"))
        and _refuses(lambda: distribution(None, (0,)), "give a crowd")
        and _refuses(lambda: reduced_distributions(ensemble, (0, 1, 2)), "fewer particles")
        and _refuses(
            lambda: followed_rate_in_steps(ensemble, q, (0,), _PULL, _KG, quantity("0 s")),
            "time above zero",
        )
        and _refuses(
            lambda: followed_rate_in_steps(ensemble, q, (0,), _PULL, _KG, quantity("1 m")),
            "cannot express",
        )
        and _refuses(
            lambda: followed_rate(ensemble, q, (0,), _PULL, quantity("1 m")), "give a crowd"
        )
        and _refuses(
            lambda: followed_rate_in_steps(ensemble, q, (0,), _PULL, _KG, "1 ms"),
            "time above zero",
        )
        and _refuses(lambda: polynomial(("v",)), "a term is")
        and _refuses(lambda: polynomial((1, ((-1, 0),))), "a term is")
        and _refuses(lambda: polynomial((True, ((0, 1),))), "a term is")
        and _refuses(lambda: polynomial(), "needs terms")
        and _refuses(lambda: followed_rate(ensemble, q, (0, 1), _PULL, _KG), "give a crowd")
        and _refuses(lambda: followed_rate(ensemble, q, (True,), _PULL, _KG), "give a crowd")
        and _refuses(lambda: followed_rate(ensemble, q, "0", _PULL, _KG), "give a crowd")
        and _refuses(lambda: followed_rate(None, q, (0,), _PULL, _KG), "give a crowd")
        and _refuses(
            lambda: followed_rate(ensemble, q, (0,), _PULL, quantity("0 kg")), "give a crowd"
        )
        and _refuses(lambda: followed_rate(ensemble, q, (0,), _PULL, "1 kg"), "give a crowd")
        and _refuses(lambda: bbgky_equation(ensemble, q, (3,), _PULL, _KG, False), "give a crowd")
        and not mean_field_closure.applies(ensemble, q, (3,), _PULL, _KG, False)
        and _refuses(lambda: rate_from_reduced({}, q, (0,), 3, _PULL, _KG), "distribution of `who`")
        and _refuses(
            lambda: rate_from_reduced(
                reduced_distributions(ensemble, (0,)), q, (0,), 3, _PULL, _KG, "never"
            ),
            "next_level",
        )
    )
