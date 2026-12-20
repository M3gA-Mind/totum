"""Derivatives and integrals, with no step size and no unbounded error.

Near a point, a smooth function is a sum of powers of the distance from it (Taylor). A
`Series` holds the first of those terms, for one variable or several. Arithmetic on series is
exact, so the derivatives that come out are the true ones, to the last digit if the numbers
are exact and within bounds if they are not. Units are carried along.

This is how the library checks that something solves an equation: write the solution, take its
derivatives, and see whether the two sides are equal.

    x, t = variables(3, 2)
    wave = sine(x - 5 * t)
    derivative(wave, 1, 1) and 25 * derivative(wave, 0, 0)  # the same
"""

from math import factorial as _factorial

_counting = use("counting")

# The type of an exact fraction, so that an exact zero can be told apart.
_fraction = type(exact(1))


def _simple(x):
    """A plain fraction where possible, because arithmetic on those is fastest.

    A whole number becomes a fraction too, or Python would divide it into a float.
    """
    if isinstance(x, int):
        return exact(x)
    plain = isinstance(x, Quantity) and not x.error and not any(x.dimension)
    return x.value if plain else x


def _is_nothing(x):
    """Whether `x` is an exact zero, which a series need not keep."""
    return isinstance(x, int | _fraction) and x == 0


class Series:
    """The first terms of a function around a point, up to the power `order`.

    `terms` goes from the power of each variable, such as (2, 0, 1), to its coefficient.
    """

    def __init__(self, terms, count, order):
        """Keep the terms that are within the order and not zero."""
        self.count, self.order = count, order
        self.terms = {
            powers: _simple(x)
            for powers, x in terms.items()
            if sum(powers) <= order and not _is_nothing(_simple(x))
        }

    @property
    def value(self):
        """The function at the point itself."""
        return self.terms.get((0,) * self.count, exact(0))

    def _read(self, other):
        """`other` as a series in the same variables:
        a plain number becomes a constant series.
        """
        if not isinstance(other, Series):
            return Series({(0,) * self.count: other}, self.count, self.order)
        if other.count != self.count:
            raise ChemError("these series have different variables")
        return other

    def __add__(self, other):
        """The sum of two series, or of a series and a number."""
        other = self._read(other)
        terms = dict(self.terms)
        for powers, x in other.terms.items():
            terms[powers] = terms[powers] + x if powers in terms else x

        # A sum is known only as far as the shorter of the two series goes.
        return Series(terms, self.count, min(self.order, other.order))

    __radd__ = __add__

    def __neg__(self):
        """Minus every coefficient."""
        return Series({p: -x for p, x in self.terms.items()}, self.count, self.order)

    def __sub__(self, other):
        """This series minus a series or a number."""
        return self + -self._read(other)

    def __rsub__(self, other):
        """A number minus this series."""
        return -self + other

    def __mul__(self, other):
        """The product of two series, or of a series and a number."""
        other = self._read(other)

        # A product is known only up to the lower of the two orders.
        order = min(self.order, other.order)
        terms = {}
        for p, x in self.terms.items():
            for q, y in other.terms.items():
                # A power x^p times x^q is x^(p + q);
                # terms beyond the order are dropped.
                if sum(p) + sum(q) <= order:
                    powers = tuple(a + b for a, b in zip(p, q, strict=True))
                    found = x * y
                    terms[powers] = terms[powers] + found if powers in terms else found
        return Series(terms, self.count, order)

    __rmul__ = __mul__

    def __pow__(self, power):
        """This series to a whole power, which may be negative."""
        if not isinstance(power, int) or isinstance(power, bool):
            raise ChemError("write other powers of a series with exponential and logarithm")

        # A negative power is a whole power of the reciprocal.
        if power < 0:
            return _reciprocal(self) ** -power
        result = self._read(exact(1))
        for _ in range(power):
            result = result * self
        return result

    def __truediv__(self, other):
        """This series divided by a series or a number."""
        return self * (_reciprocal(other) if isinstance(other, Series) else exact(1) / other)

    def __rtruediv__(self, other):
        """A number divided by this series."""
        return _reciprocal(self) * other


def variables(*point, order=2):
    """One series for each coordinate of a point, ready to build functions from.

    Keep `order` at least as high as the number of derivatives you will take.
    """
    count_ = len(point)

    # Each variable is its value at the point,
    # plus one times the distance from it.
    zero = (0,) * count_
    steps = [tuple(int(i == j) for j in range(count_)) for i in range(count_)]
    return tuple(
        Series({zero: start, step: exact(1)}, count_, order)
        for start, step in zip(point, steps, strict=True)
    )


def _compose(x, coefficients):
    """Put a series into a function whose own Taylor coefficients are known at its value."""
    # Horner's rule, in the part of x that moves away
    # from the point: c0 + d (c1 + d (c2 + ...)).
    rest = Series({p: y for p, y in x.terms.items() if any(p)}, x.count, x.order)
    result = x._read(coefficients[-1])
    for coefficient in reversed(coefficients[:-1]):
        result = result * rest + coefficient
    return result


def _reciprocal(x):
    """The series of 1 / x: with a the value
    at the point, 1/a - d/a^2 + d^2/a^3 - ...
    """
    first = 1 / _simple(x.value) if not _is_nothing(x.value) else None
    if first is None:
        raise ChemError("this series is zero at its point, so it has no reciprocal there")
    return _compose(x, [(-1) ** k * first ** (k + 1) for k in range(x.order + 1)])


def exponential(x):
    """The number e to a power, for a number or a series."""
    if not isinstance(x, Series):
        return exp(x)

    # Every derivative of e^x is e^x, so the k-th coefficient is e^a / k!.
    start = exp(x.value)
    return _compose(x, [start / _factorial(k) for k in range(x.order + 1)])


def sine(x):
    """The sine of an angle in radians, for a number or a series."""
    return sin(x) if not isinstance(x, Series) else _wave(x, 0)


def cosine(x):
    """The cosine of an angle in radians, for a number or a series."""
    return cos(x) if not isinstance(x, Series) else _wave(x, 1)


def _wave(x, turns):
    """Each derivative of a sine is the same wave, a quarter turn further on."""
    s, c = sin(x.value), cos(x.value)
    cycle = (s, c, -s, -c)
    return _compose(x, [cycle[(k + turns) % 4] / _factorial(k) for k in range(x.order + 1)])


def logarithm(x):
    """The natural logarithm of a number or a series."""
    if not isinstance(x, Series):
        return log(x)

    # log(a + d) = log a + d/a - d^2/(2 a^2) + d^3/(3 a^3) - ...
    start = _simple(x.value)
    return _compose(x, [log(start)] + [-((-1 / start) ** k) / k for k in range(1, x.order + 1)])


def root(x):
    """The square root of a number or a series."""
    if not isinstance(x, Series):
        return sqrt(x)
    start = _simple(x.value)
    coefficients = [_simple(sqrt(start))]
    for k in range(x.order):
        # Each binomial coefficient of one half follows from the one before it.
        coefficients.append(coefficients[-1] * (exact("1/2") - k) / ((k + 1) * start))
    return _compose(x, coefficients)


def derivative(f, *by):
    """Differentiate a series by each variable named, counting from 0.

    `derivative(f, 0, 0, 1)` differentiates twice by the first variable and once by the
    second. The result is a series of a lower order, so its own derivatives can follow.
    """
    for i in by:
        if f.order < 1:
            raise ChemError("this series has too few terms; ask variables for a higher order")

        # Differentiating x^p by a variable brings
        # that power down as a factor, and lowers it.
        terms = {(*p[:i], p[i] - 1, *p[i + 1 :]): x * p[i] for p, x in f.terms.items() if p[i] > 0}
        f = Series(terms, f.count, f.order - 1)
    return f


def slope(f, at, times=1):
    """The derivative of a function of one variable at a point, taken once or more."""
    _counting.no_truth_values(times=times)
    (x,) = variables(at, order=times)
    return derivative(x._read(f(x)), *[0] * times).value


def integral(f, start, end, pieces=8, order=12):
    """The area under a function between two points, with a guaranteed bound on its error.

    Each piece is summed from the series at its centre. What the series leaves out is at most
    the next coefficient, taken over the whole piece at once, times the next power.
    """
    _counting.no_truth_values(pieces=pieces, order=order)
    # Split the range into pieces, each 2 * half wide.
    half = (end - start) / (2 * pieces)
    parts = []
    for i in range(pieces):
        centre = start + (2 * i + 1) * half

        # The series around the centre, and one
        # around an unknown point of the piece.
        (x,) = variables(centre, order=order - 1)
        (anywhere,) = variables(centre + half * _unknown_sign, order=order)
        near, over = x._read(f(x)), anywhere._read(f(anywhere))

        # Odd powers cancel across a piece centred on
        # its point, so only the even ones add area.
        for k in range(0, order, 2):
            if (k,) in near.terms:
                parts.append(near.terms[(k,)] * 2 * half ** (k + 1) / (k + 1))

        # The first term left out, at its largest
        # anywhere in the piece, bounds the error.
        if (order,) in over.terms:
            left_out = over.terms[(order,)] * 2 * half ** (order + 1) / (order + 1)
            parts.append(left_out * _unknown_sign)
    return sum(parts)


def integral_from_zero(f, power, end, pieces=8, order=12):
    """The area under f(x) * x^(power - 1) from 0 to `end`, for any power above 0.

    Such a curve can be endless at 0, or have endless slopes there, although its area is finite.
    No series can follow that. So f alone, which must be smooth, becomes a series around 0, and
    each of its terms is summed exactly with the power. What the series leaves out is at most the
    next coefficient, taken over the whole first piece at once. The rest is an ordinary integral.
    """
    _counting.no_truth_values(pieces=pieces, order=order)
    if not power > 0:
        raise ChemError(f"the area is endless for the power {power}: it must be above 0")
    first = end / pieces

    # f as a series around 0, and around an unknown point of the first piece.
    (x,) = variables(0 * end, order=order - 1)
    (anywhere,) = variables(first * (1 + _unknown_sign) / 2, order=order)
    near, over = x._read(f(x)), anywhere._read(f(anywhere))
    terms = [near.terms.get((k,)) for k in range(order)] + [over.terms.get((order,))]

    # first^power, worked out with logarithms
    # because the power need not be whole.
    size = exp(power * log(first))

    # Each term c x^k, times x^(power - 1), has area
    # c first^(k + power) / (power + k) from 0.
    start = [c * first**k * size / (power + k) for k, c in enumerate(terms) if c is not None]
    if pieces == 1:
        return sum(start)

    def whole(x):
        """The whole curve, f(x) x^(power - 1), which is smooth away from 0."""
        return f(x) * exponential((power - 1) * logarithm(x))

    return sum(start) + integral(whole, first, end, pieces - 1, order)


# Any number from -1 to 1.
_unknown_sign = Quantity.bounded(exact(0), (0,) * 7, exact(1))


def arctangent(x):
    """The angle, between -pi/2 and pi/2, whose tangent is this number or series."""
    if isinstance(x, Series):
        # The slope of the arctangent is 1 / (1 + t^2);
        # integrating each term gives the next one.
        (t,) = variables(x.value, order=max(x.order - 1, 0))
        slopes = 1 / (1 + t * t)
        rest = [slopes.terms.get((k,), exact(0)) / (k + 1) for k in range(x.order)]
        return _compose(x, [arctangent(x.value), *rest])
    if abs(x) > 1:
        # The angles whose tangents are x and 1/x add up to a right angle.
        return (pi / 2 if x > 0 else -pi / 2) - arctangent(1 / x)

    # Otherwise the arctangent is the area under 1 / (1 + t^2) from 0 to x.
    return integral(lambda t: 1 / (1 + t * t), exact(0), x)


def arccosine(x):
    """The angle, between 0 and pi, whose cosine is this number above -1."""
    # The half-angle rule: tan(a/2) = root((1 - cos a) / (1 + cos a)).
    return 2 * arctangent(sqrt((1 - x) / (1 + x)))


@law(
    always="The product rule is an exact identity wherever both derivatives exist.",
    source=("OpenStax Calculus Volume 1, §3.3, Differentiation Rules, the product rule"),
)
def product_rule(f, g, at):
    """The derivative of a product is f' g + f g'."""
    together = slope(lambda x: f(x) * g(x), at)

    # The values of f and g at the point itself.
    (x,) = variables(at, order=0)
    apart = slope(f, at) * x._read(g(x)).value + x._read(f(x)).value * slope(g, at)
    return agrees(together, apart)


@law(
    always=(
        "The fundamental theorem equates the integral of a derivative with the endpoint change "
        "when that integral exists."
    ),
    source="OpenStax Calculus Volume 1, §5.3, The Fundamental Theorem of Calculus",
)
def fundamental_theorem(f, start, end):
    """Adding up every small change of a function gives its whole change."""
    total = integral(lambda x: _derived(f, x), start, end)
    return agrees(total, f(end) - f(start))


def _derived(f, x):
    """The series of f', around the same point as the series `x`."""
    # One order more, so that the derivative keeps the order of x.
    (wider,) = variables(x.value, order=x.order + 1)
    return derivative(wider._read(f(wider)), 0)


@theorem
def powers_have_exact_slopes():
    """The slope of x^5 at 2 is exactly 80, and that of 1/x is exactly -1/4.

    Series give derivatives with no rounding at all, so these hold with `==`.
    """
    return slope(lambda x: x**5, exact(2)) == 80 and slope(lambda x: 1 / x, exact(2)) == exact(
        "-1/4"
    )


@theorem
def the_exponential_is_its_own_slope():
    """The first, second, and fifth derivatives
    of e^x all equal e^x, here at x = 7/5.
    """
    at = exact("7/5")
    return all(agrees(slope(exponential, at, times=n), exp(at)) for n in (1, 2, 5))


@theorem
def mixed_derivatives_do_not_depend_on_the_order():
    """The order in which a smooth function is
    differentiated does not change the result.

    At (2, 3) both orders give 72 - 6/625, the answer worked out by hand.
    """
    x, y = variables(exact(2), exact(3), order=3)
    f = x**3 * y**2 + 1 / (x + y)
    one, other = derivative(f, 0, 1, 0).value, derivative(f, 1, 0, 0).value
    return one == other == 6 * 2 * 2 * 3 - exact("6/625")


@theorem
def a_sine_obeys_the_wave_equation():
    """A sine wave moving at speed 5 solves the wave equation.

    Its second derivative in time is 25 times, 5^2 times,
    its second derivative in space.
    """
    x, t = variables(exact(3), exact(2))
    wave = sine(x - 5 * t)
    return agrees(derivative(wave, 1, 1).value, 25 * derivative(wave, 0, 0).value)


@theorem
def products_and_compositions_follow_the_rules():
    """The product rule holds for a sine times
    x^2, and for a root times a logarithm.
    """
    return product_rule(sine, lambda x: x**2, exact("1/3")) and product_rule(
        root, logarithm, exact("9/4")
    )


@theorem
def the_root_undoes_the_square():
    """The series of root(x), squared, is x
    again, in every term up to the fourth power.
    """
    (x,) = variables(exact(9), order=4)
    back = root(x) ** 2 - x
    return not back.terms


@theorem
def integrals_undo_derivatives():
    """Integrating the slope of a sine, a logarithm,
    and x^7 gives back their whole change.
    """
    return (
        fundamental_theorem(sine, exact(0), exact(2))
        and fundamental_theorem(logarithm, exact(1), exact(3))
        and fundamental_theorem(lambda x: x**7, exact(-1), exact(2))
    )


@theorem
def the_area_under_one_over_x_is_a_logarithm():
    """The bound is tight: the answer is known to within a hundred-millionth."""
    area = integral(lambda x: 1 / x, exact(1), exact(2))
    return agrees(area, log(2)) and abs(area - log(2)) < exact("1e-8")


@theorem
def areas_next_to_an_endless_height_are_found():
    """Both curves have no limit at 0. The second area is pi, as x = sin^2 shows."""
    root_area = integral_from_zero(lambda x: 1 + x, exact("1/2"), exact(1), order=20)
    half = integral_from_zero(lambda x: 1 / root(1 - x), exact("1/2"), exact("1/2"))
    return (
        agrees(root_area, 2 + exact("2/3"))
        and agrees(2 * half, pi)
        and abs(root_area - exact("8/3")) < exact("1e-8")
        and abs(2 * half - pi) < exact("3e-6")
    )


@theorem
def a_quarter_circle_gives_pi():
    """The area under 1 / (1 + x^2) from 0 to 1
    is pi/4, the arctangent of 1, to within 1e-8.
    """
    area = integral(lambda x: 1 / (1 + x * x), exact(0), exact(1))
    return agrees(4 * area, pi) and abs(4 * area - pi) < exact("1e-8")


@theorem
def angles_can_be_found_from_their_tangents_and_cosines():
    """Known angles come back: tan(pi/4) = 1,
    cos(pi/3) = 1/2, and the arctangent is odd.

    The cosine of the arccosine of -3/5 is -3/5 again.
    """
    return (
        agrees(arctangent(exact(1)), pi / 4)
        and agrees(arctangent(exact(-3)), -arctangent(exact(3)))
        and agrees(arccosine(exact("1/2")), pi / 3)
        and agrees(cos(arccosine(exact("-3/5"))), exact("-3/5"))
    )


@theorem
def the_slope_of_the_arctangent_is_algebraic():
    """Its derivative is 1 / (1 + x^2), and its second is -2x / (1 + x^2)^2."""
    at = exact("3/4")
    return agrees(slope(arctangent, at), exact("16/25")) and agrees(
        slope(arctangent, at, times=2), -exact("3/2") * exact("16/25") ** 2
    )


@theorem
def units_are_carried_along():
    """Speed is how fast position changes, and acceleration is how fast speed changes."""
    pull = quantity("9.8 m s^-2")
    return slope(lambda t: pull * t**2 / 2, quantity("3 s")) == quantity("29.4 m/s")


@theorem
def areas_have_units_even_for_short_formulas():
    """A straight line has few terms, and the ones that it lacks must not get in the way."""
    speed, end = quantity("3 m/s"), quantity("4 s")
    return agrees(integral(lambda t: speed * t / end, 0 * end, end), quantity("6 m"))
