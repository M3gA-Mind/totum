"""Letting things happen: dice for single events, and small steps in time for smooth change.

A law says what must hold. A simulation starts from how things are set up, lets each small event
happen by its own rule, and looks at what comes out. The dice take an integer seed and use
Matsumoto and Nishimura's MT19937 generator so the same draws can be repeated.

What it gives is an estimate and carries no bound. Chance leaves a scatter that shrinks as one over
the root of the number of events, and steps in time leave an error that shrinks with the step. So
a program that uses this should run enough events, try half the step, or compare with a law. Numbers
that were measured go in without their errors, as in `sample`.
"""

from totum.numbers.units import middle

# The period of a weight on a spring, to check `follow` against.
_counting = use("counting")
_oscillations = use("oscillations")

# Each throw is a whole number of 32 bits, so one of 2^32.
_FINE = 2**32
_WORD_MASK = _FINE - 1
_HIGH_BIT = _FINE // 2
_STATE_WORDS = 624


def _seeded_words(seed):
    """The 32-bit MT19937 stream, with the integer seeding used by CPython."""
    # Use the 2002 array initialization of Matsumoto and Nishimura so existing
    # experiments keep their draws. CPython splits the seed's magnitude into
    # least-significant words first.
    # https://github.com/python/cpython/blob/3.14/Modules/_randommodule.c
    seed = abs(seed)
    key = [(seed >> offset) & _WORD_MASK for offset in range(0, seed.bit_length() or 1, 32)]

    def mixed(word, factor):
        """Mix one word into the next, combining both ends of the word."""
        return (word ^ (word >> 30)) * factor

    words = [19_650_218]
    for i in range(1, _STATE_WORDS):
        words.append((mixed(words[-1], 1_812_433_253) + i) & _WORD_MASK)

    # Mix in every key word at least once, then mix around the state again.
    i, seeded = 1, max(_STATE_WORDS, len(key))
    for step in range(seeded + _STATE_WORDS - 1):
        if step < seeded:
            j = step % len(key)
            word = (words[i] ^ mixed(words[i - 1], 1_664_525)) + key[j] + j
        else:
            word = (words[i] ^ mixed(words[i - 1], 1_566_083_941)) - i
        words[i] = word & _WORD_MASK
        i += 1
        if i == _STATE_WORDS:
            words[0] = words[-1]
            i = 1
    words[0] = _HIGH_BIT

    while True:
        for i in range(_STATE_WORDS):
            joined = (words[i] & _HIGH_BIT) | (words[(i + 1) % _STATE_WORDS] & (_HIGH_BIT - 1))
            word = words[(i + 397) % _STATE_WORDS] ^ (joined >> 1)
            if joined & 1:
                word ^= 0x9908B0DF
            words[i] = word
            word ^= word >> 11
            word ^= (word << 7) & 0x9D2C5680
            word ^= (word << 15) & 0xEFC60000
            yield word ^ (word >> 18)


class Dice:
    """Repeatable draws from an exact integer stream for simulations."""

    def __init__(self, seed):
        """Start from a whole number."""
        _counting.no_truth_values(seed=seed)
        if not isinstance(seed, int):
            raise ChemError("a dice seed must be a whole number; give an integer")
        self._words = _seeded_words(seed)

    def _bits(self, count):
        """Draw the high bits of the next word."""
        return next(self._words) >> (32 - count)

    def share(self):
        """A number from 0 to 1, each as likely as any other, and never quite 0 or 1."""
        # The middle of one of 2^32 equal slices of 0 to 1.
        return (2 * self._bits(32) + 1) / (2 * _FINE)

    def below(self, count):
        """A whole number from 0 up to but not including `count`."""
        return self._bits(32) * count // _FINE

    def happens(self, chance):
        """Whether something with this chance happens."""
        return self.share() < middle(chance)

    def one_of(self, chances):
        """One outcome out of a table of chances. They are compared with their own total."""
        return self.pick(piled(chances))

    def pick(self, ends):
        """The same as `one_of`, for a table that `piled` has prepared for many throws."""
        # Throw at the whole pile, and take the first
        # outcome whose end lies beyond the mark.
        mark = self.share() * ends[-1][0]
        return next(outcome for end, outcome in ends if mark < end)

    def scatter(self):
        """A number that is 0 on average with a spread of 1, from the bell curve.

        It is one part of an arrow that is as likely to point anywhere (Box and Muller). The
        length is one of 1024 and the direction one of 128, so nothing is further out than 4.
        """
        return _lengths[self._bits(10)] * _parts[self._bits(7)]

    def direction(self):
        """A direction in space, each as likely as any other, as three parts of length 1."""
        # An even height from -1 to 1 and an even turn
        # around it spread points evenly over a sphere.
        up, turn = 2 * self.share() - 1, 2 * pi * self.share()
        flat = sqrt(1 - up**2)
        return middle(flat * cos(turn)).value, middle(flat * sin(turn)).value, up


def piled(chances):
    """Each outcome with the sum of all chances up to it, for `Dice.pick`."""
    ends, total = [], exact(0)
    for outcome, chance in chances.items():
        total += middle(chance)
        ends.append((total, outcome))
    return ends


# Each length stands for an equal share of all arrows, and is the one in the middle of its share.
_lengths = [middle(sqrt(-2 * log(exact(2 * k + 1) / 2048))).value for k in range(1024)]

# The cosine of one of 128 evenly spaced directions around the circle.
_parts = [middle(cos(pi * (2 * k + 1) / 128)).value for k in range(128)]


def follow(rule, start, step, count):
    """The states that a system passes through, from the start on, after each step in time.

    A state is a tuple of numbers or quantities, and `rule` gives how fast each one changes. Each
    step looks at four places along the way (Runge and Kutta), so that half the step leaves about
    a sixteenth of the error.
    """
    _counting.no_truth_values(count=count)
    states = [tuple(start)]

    def moved(state, slopes, time):
        """The state after moving for `time` at these slopes."""
        return tuple(middle(x + time * v) for x, v in zip(state, slopes, strict=True))

    for _ in range(count):
        now = states[-1]

        # The slope at the start, twice halfway, and
        # at the end, each found from the one before.
        first = rule(now)
        second = rule(moved(now, first, step / 2))
        third = rule(moved(now, second, step / 2))
        last = rule(moved(now, third, step))

        # Their mean, weighing the two halfway slopes double.
        slopes = [
            (a + 2 * b + 2 * c + d) / 6
            for a, b, c, d in zip(first, second, third, last, strict=True)
        ]
        states.append(moved(now, slopes, step))
    return states


def average(numbers):
    """The mean of a list, and how far chance is likely to have moved that mean."""
    numbers = list(numbers)
    mean = sum(numbers) / len(numbers)

    # The spread of the numbers over their count:
    # the square of the likely error of the mean.
    off = sum((x - mean) ** 2 for x in numbers) / (len(numbers) - 1) / len(numbers)
    return mean, sqrt(off)


@theorem
def dice_are_fair():
    """Over 20,000 throws each, means and spreads are where they should be, within chance."""
    dice = Dice(1)
    shares = [dice.share() for _ in range(20_000)]
    bells = [dice.scatter() for _ in range(20_000)]
    picks = [dice.one_of({"a": exact("1/4"), "b": exact("3/4")}) for _ in range(20_000)]
    ups = [dice.direction()[2] for _ in range(2000)]

    # Each list beside its true mean: shares average 1/2 and
    # their squares 1/3, the bell curve 0 and its square 1,
    # and a direction's height 0 and its square 1/3.
    checks = [
        (shares, exact("1/2")),
        ([x**2 for x in shares], exact("1/3")),
        (bells, 0),
        ([x**2 for x in bells], 1),
        ([exact(int(x == "a")) for x in picks], exact("1/4")),
        (ups, 0),
        ([x**2 for x in ups], exact("1/3")),
    ]

    # Each mean must lie within four times its likely error.
    return all(abs(average(xs)[0] - right) < 4 * average(xs)[1] for xs, right in checks)


@theorem
def far_out_numbers_are_as_common_as_they_should_be():
    """The mean fourth power of the bell curve is 3, and here it is so to 1%.

    A sum of twelve shares, which is often used instead, has 2.9. It lacks fast molecules, and
    a speck that they hit would stay 2% too cold.
    """
    # The mean square and fourth power, over
    # every length and direction, each as likely.
    square, fourth = (
        sum(x**n for x in _lengths) / 1024 * sum(x**n for x in _parts) / 128 for n in (2, 4)
    )
    return abs(square - 1) < exact("0.001") and abs(fourth / 3 - 1) < exact("0.01")


@theorem
def existing_seeds_keep_their_draws():
    """Keep the integer stream used by published simulations, including across a refresh."""
    # Reference draws from CPython 3.14 Random(-(2**40 + 7)).getrandbits(32).
    dice = Dice(-(2**40 + 7))
    draws = [dice.below(_FINE) for _ in range(626)]
    return draws[:2] == [2635837658, 3209733218] and draws[622:] == [
        2651608215,
        1232433674,
        2745986973,
        966541582,
    ]


@theorem
def the_same_seed_gives_the_same_events():
    """Two dice with the same seed throw the
    same, and one with another seed does not.

    So a simulation can be run again, and give the same result.
    """
    one, two, other = Dice(7), Dice(7), Dice(8)
    first = [one.below(1000) for _ in range(20)]
    return first == [two.below(1000) for _ in range(20)] != [other.below(1000) for _ in range(20)]


def _swing(steps):
    """Follow a weight on a spring for one whole period, and see how far it is from the start."""
    # A 0.5 kg weight on a spring of 2 N/m, let go 10 cm out, at rest.
    stiffness, weight = quantity("2 N/m"), quantity("0.5 kg")
    period = middle(_oscillations.spring_period(weight, stiffness))
    start = (quantity("0.1 m"), quantity("0 m/s"))

    # The state is position and speed; the spring
    # pulls back by its stiffness times the position.
    states = follow(lambda s: (s[1], -stiffness * s[0] / weight), start, period / steps, steps)
    return abs(states[-1][0] - start[0])


@theorem
def a_weight_on_a_spring_comes_back():
    """The law gives the period. Followed step by step, the weight is back after just that time."""
    return _swing(100) < quantity("0.1 um")


@theorem
def half_the_step_leaves_far_less_error():
    """Halving the step cuts the error of `follow`
    more than 15 times, near the 16 it should.
    """
    return _swing(40) < _swing(20) / 15


@theorem
def a_falling_ball_is_followed_exactly():
    """Its path is a square of time, which the four places get right."""
    # About the pull of gravity at Earth's surface.
    pull = quantity("9.8 m/s^2")
    start = (quantity("0 m"), quantity("0 m/s"))
    last = follow(lambda s: (s[1], pull), start, quantity("0.5 s"), 4)[-1]

    # After 2 s, the ball has fallen half of
    # 9.8 m/s^2 times (2 s)^2, which is 19.6 m.
    return last[0] == quantity("19.6 m")
