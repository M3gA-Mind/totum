"""Long waves that climb a slope or run into a narrowing channel: Green's law.

A wave in shallow water carries energy along at the speed sqrt(g depth). On a slope or in a
narrowing channel the speed drops and the width shrinks, and the wave grows to keep its energy
flow. Green (1838) found that the height goes as depth^(-1/4) and width^(-1/2), when the change is
slow, the waves are long, and nothing is reflected. The law is held against the linear shallow water
equations, stepped over a sloping bed and a narrowing channel. A sudden step is where it fails.

In a Delft flume, a free long wave grew faster than Green's depth power before breaking.
The gauges show how the height changes with depth, and the wave exceeds the small-height
limit even at the deepest gauge shown.

Records of tsunamis at gauges in Japan are set beside it too, and they say less. The paper gives no
uncertainty for its two constants, so the ones used here are worked out in this program from the
scatter that the paper prints. The gauges also lie outside the range of the law.

A dam that breaks is the other end of long waves: not small, but steep. In long water the
Riemann invariants u + 2 sqrt(g h) and u - 2 sqrt(g h) ride unchanged along the two families of
characteristics, at u + sqrt(g h) and u - sqrt(g h). Onto a dry bed that gives Ritter's fan
alone. Onto still water of depth h_r, Stoker's solution joins the same fan to a flat middle
state, which carries the first invariant from the reservoir, and a bore that runs into the
still water and keeps its mass and momentum but not the second invariant.
"""

from fractions import Fraction as _Fraction

use("sources")

_constants = use("constants")
_waves = use("waves")
_g = _constants.standard_gravity

_S = 10**30  # The raw physics counts in units of 1 / _S, rounding down.
_PI = 3141592653589793238462643383279
_PER = 24  # Cells in the shortest wavelength.
_MOST_CELLS = 700
_SHORTEST_WAVE = quantity("25 cm")


_UNITS = ("m", "s", "m", "m", "m", "m", "m")
_NAMES = ("height", "period", "start depth", "end depth", "start width", "end width", "length")


def _is_size(x, unit):
    """Whether this is a quantity with the dimension of the unit (a bool or text is not)."""
    return isinstance(x, Quantity) and x.dimension == quantity(f"1 {unit}").dimension


def _are_sizes(sizes):
    """Whether the seven sizes of a wave and its bed are quantities with the right dimensions."""
    return len(sizes) == len(_UNITS) and all(
        _is_size(x, u) for x, u in zip(sizes, _UNITS, strict=True)
    )


def _refuse_senseless(names, sizes, units):
    """Raise `ChemError` unless each size is a quantity of the right kind and above zero."""
    for name, size, unit in zip(names, sizes, units, strict=True):
        if not _is_size(size, unit):
            raise ChemError(f"the {name} must be a quantity in {unit}: it is {size!r}")
        if not size > 0 * size:
            raise ChemError(f"the {name} must be above zero: it is {size}")


def _fixed(x):
    """An exact number as a whole number of units of 1 / _S, rounded down."""
    return (x.numerator * _S) // x.denominator


def _isqrt(n):
    """The whole-number square root, rounded down, by Newton's method."""
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _ceiling(x):
    """The least whole number that is at least this fraction."""
    return -((-x.numerator) // x.denominator)


def _sine_and_cosine(x):
    """Both, for a small angle in units of 1 / _S: a series for a quarter, then doubled twice."""
    y = x // 4
    sine, cosine, up, down = y, _S, y, _S
    for k in range(1, 12):
        up = -up * y // _S * y // _S // (2 * k * (2 * k + 1))
        down = -down * y // _S * y // _S // ((2 * k - 1) * 2 * k)
        sine, cosine = sine + up, cosine + down
    for _ in range(2):
        sine, cosine = 2 * sine * cosine // _S, cosine * cosine // _S - sine * sine // _S
    return sine, cosine


def _let_the_wave_climb(height, period, depth1, depth2, width1, width2, length):
    """Step the linear shallow water equations over a bed and channel that change in a line.

    Water of depth h(x) and width b(x) obeys dη/dt = -(1/b) d(b h u)/dx and du/dt = -g dη/dx, which
    is a wave without dispersion. Cells of one 24th of the shortest wavelength, with leapfrog steps
    of half the time a wave takes to cross one at its fastest, run from depth1 and width1 to depth2
    and width2 over `length`. A sine wave of the given height (crest to trough) and period comes in
    at the first end, with a smooth start over one period, and leaves at the second with nothing
    sent back. A reflected wave leaves at the first end. The returned height is the largest rise
    of the last cell over the period after the wave has arrived and settled.
    """
    _refuse_senseless(_NAMES, (height, period, depth1, depth2, width1, width2, length), _UNITS)
    swing = height.to("m") / 2
    time, h1, h2 = period.to("s"), depth1.to("m"), depth2.to("m")
    b1, b2, run, gravity = width1.to("m"), width2.to("m"), length.to("m"), _g.to("m s^-2")
    shallow, deep = min(h1, h2), max(h1, h2)
    cells = _isqrt(_ceiling(_PER**2 * run**2 / (time**2 * gravity * shallow))) + 1
    cells = max(cells, 8)
    if cells > _MOST_CELLS:
        raise ChemError(
            f"that needs {cells} cells, and at most {_MOST_CELLS} are allowed: "
            "ask for a shorter slope, or a longer wave"
        )
    dx = run / cells
    per_period = _isqrt(_ceiling(4 * time**2 * gravity * deep / dx**2)) + 1
    dt = time / per_period
    bed = [h1 + (h2 - h1) * i / cells for i in range(cells + 1)]
    wide = [b1 + (b2 - b1) * i / cells for i in range(cells + 1)]
    mean = [(wide[j] + wide[j + 1]) / 2 for j in range(cells)]
    push = _fixed(gravity * dt / dx)
    top = [_fixed(dt / dx * wide[j + 1] * bed[j + 1] / mean[j]) for j in range(cells)]
    bottom = [_fixed(dt / dx * wide[j] * bed[j] / mean[j]) for j in range(cells)]
    first_rate = _isqrt(_fixed(gravity / h1) * _S)
    last_rate = _isqrt(_fixed(gravity / h2) * _S)
    crossing = sum(
        _fixed(dx) * _S // _isqrt(_fixed(gravity * (bed[j] + bed[j + 1]) / 2) * _S)
        for j in range(cells)
    )
    arrives = crossing * per_period // _fixed(time) + 1
    sine, cosine = _sine_and_cosine(_PI // per_period)  # half a step of the wave
    turn_sine, turn_cosine = _sine_and_cosine(2 * _PI // per_period)
    rise, speed = [0] * cells, [0] * (cells + 1)
    largest, size = 0, _fixed(swing)
    for step in range(arrives + 2 * per_period):
        for i in range(1, cells):
            speed[i] -= push * (rise[i] - rise[i - 1]) // _S
        x = min(_S, (2 * step + 1) * _S // (2 * per_period))
        start = x * x // _S * (3 * _S - 2 * x) // _S
        coming = size * start // _S * sine // _S
        speed[0] = first_rate * (2 * coming - rise[0]) // _S
        speed[cells] = last_rate * rise[cells - 1] // _S
        for j in range(cells):
            rise[j] -= (top[j] * speed[j + 1] - bottom[j] * speed[j]) // _S
        if step >= arrives + per_period:
            largest = max(largest, abs(rise[cells - 1]))
        sine, cosine = (
            (sine * turn_cosine + cosine * turn_sine) // _S,
            (cosine * turn_cosine - sine * turn_sine) // _S,
        )
    return height * exact(largest) / exact(size)


def _long_and_small(height, period, depth1, depth2, width1, width2, length):
    """The sizes are above zero, the waves are long and at least 25 cm, and the wave is small."""
    sizes = (height, period, depth1, depth2, width1, width2, length)
    if not _are_sizes(sizes) or not all(size > 0 * size for size in sizes):
        return False
    shallow, deep = (depth1, depth2) if depth1 < depth2 else (depth2, depth1)
    long = period**2 * _g > 400 * deep
    waves = period**2 * _g * shallow >= _SHORTEST_WAVE**2
    return long and waves and height * 20 <= shallow


def _gentle(height, period, depth1, depth2, width1, width2, length):
    """The waves are long, the change is slow, the change is small, the wave is small, and it steps.

    The depth is at most 1/20 of a wavelength of the deepest end, so the wave is shallow
    water, and the wavelength at the shallow end is at least 25 cm. The depth, and also the
    width, changes by no more than its smaller value over one wavelength of the shallow end.
    The depth changes by at most a factor of 16 and the width by at most 4. The height at the start
    is at most 1/20 of the shallow depth, so the rise is small. The slope is short enough to
    step: the raw physics uses 24 cells to the shortest wavelength, and refuses more than 700.
    """
    if not _long_and_small(height, period, depth1, depth2, width1, width2, length):
        return False
    shallow, deep = (depth1, depth2) if depth1 < depth2 else (depth2, depth1)
    narrow, broad = (width1, width2) if width1 < width2 else (width2, width1)
    steppable = _PER**2 * length**2 <= (_MOST_CELLS**2 - 1) * period**2 * _g * shallow
    slow_depth = (depth1 - depth2) ** 2 * period**2 * _g <= length**2 * shallow
    slow_width = (width1 - width2) ** 2 * period**2 * _g * shallow <= length**2 * narrow**2
    return steppable and slow_depth and slow_width and deep <= 16 * shallow and broad <= 4 * narrow


def _case(*sizes):
    """A case for `shoaled_height` from the text of each size."""
    return tuple(quantity(size) for size in sizes)


def _height_from_energy_flow(height, depth1, depth2, width1, width2):
    """Scale height by the depth and width factors from conserved energy flow."""
    return height * sqrt(sqrt(depth1 / depth2)) * sqrt(width1 / width2)


@reduction(
    of=_let_the_wave_climb,
    when=_gentle,
    tried=[
        _case("1 m", "1200 s", "200 m", "50 m", "10 km", "10 km", "90 km"),
        _case("0.5 m", "900 s", "25 m", "100 m", "1 km", "4 km", "60 km"),
    ],
    within=exact("0.01"),
)
def shoaled_height(height, period, depth1, depth2, width1, width2, length):
    """Green's law: a long wave that goes from depth1 and width1 to depth2 and width2 is this high.

    The height goes as depth^(-1/4) times width^(-1/2). It is the energy flow, which is
    height^2 times width times the speed sqrt(g depth), that stays whole. The depth and width
    change in a straight line over `length`, and the wave comes in at the first end. The period
    and length only decide the range, which stops at slopes that need over 700 cells to step.

    Approximate: to 1% of the stepped equations, which are linear and have no dispersion. At the
    edge of the range, the slowest slope that is allowed, it is up to 0.8% off (worst for a
    depth change of 4 to 8 times with a width change of 4; 0.7% at 16 and 4), and doubling or
    quadrupling the cells moves that by under 0.1%. A wave of finite height, and the dispersion at
    the short end of the long waves, are not in the stepped equations: the height is held to 1/20
    of the shallow depth and the wavelength to 20 depths, and this is not tested here.
    """
    _refuse_senseless(_NAMES, (height, period, depth1, depth2, width1, width2, length), _UNITS)
    return _height_from_energy_flow(height, depth1, depth2, width1, width2)


def _gentle_end(height_end, height, period, depth1, depth2, width1, width2, length):
    """The same range as for `shoaled_height`: the end height is only what is being checked."""
    if not _is_size(height_end, "m"):
        return False
    return _gentle(height, period, depth1, depth2, width1, width2, length)


@law(
    when=_gentle_end,
    source=(
        "Green, On the Motion of Waves in a variable canal of small depth and width "
        "(1838), doi:10.1017/cbo9781107325074.007"
    ),
)
def green(height_end, height, period, depth1, depth2, width1, width2, length):
    """A long wave that climbs slowly has the height of Green's law at the end, to 1%.

    Height times the root of the width times the fourth root of the depth is the same at both ends,
    with nothing reflected. The same range as `shoaled_height`, whose tolerance of 1% it shares.
    It is not for a wave that is cut off by a step in the bed, which sends part of itself back.
    """
    return abs(
        height_end - shoaled_height(height, period, depth1, depth2, width1, width2, length)
    ) < (height_end * exact("0.01"))


def step_height(height, depth1, depth2):
    """The height after a sudden step from depth1 to depth2 in a channel of the same width.

    Long waves meet the step with the speeds c = sqrt(g depth), and the part that goes on is
    2 c1 / (c1 + c2) times the height (George, Ketcheson and LeVeque, arXiv:1901.04148, equation
    1.6). The rest is sent back, with (c1 - c2) / (c1 + c2) of the height. There is no slope to
    change the wave slowly, so Green's law does not hold.
    """
    _refuse_senseless(
        ("height", "start depth", "end depth"), (height, depth1, depth2), ("m", "m", "m")
    )
    # Both admittances share the incident wave speed. Cancel it before taking a root.
    relative_speed = sqrt(depth2 / depth1)
    _, transmitted, _, _ = _waves.interface_coefficients(1, relative_speed)
    return height * transmitted


# alpha is 1.065 from 26 pairs of initial heights, and 1.170 from 53 pairs of largest amplitudes of
# tide gauges and offshore gauges, 1993-2007. The paper fits a straight line in log-log axes (its
# Fig. 3) and gives the scatter of the LOG: the standard deviation of the log10 of the residuals
# is 0.135 and 0.169 (a factor of 1.36 and 1.48 in height). The paper gives no uncertainty of
# alpha. The number in brackets is worked out here, and is not the paper's. It is the standard error
# of the mean of the log, which is that scatter over the root of the count: 0.135 / sqrt(26) =
# 0.0265 in log10, a factor of 1.0629, which on alpha = 1.065 is 0.067; and 0.169 / sqrt(53) =
# 0.0232, a factor of 1.0549, which on 1.170 is 0.064. (Lower side: slightly less. The larger is
# used.) It assumes that alpha is the mean of the log residuals, as for a line of slope one fitted
# in log-log axes, and that the pairs are independent of each other, which they are not quite, as
# one earthquake gave many. The language takes three times a bracketed number as the bound.
# ; the bracketed uncertainty is worked out here, not in the paper: the paper's scatter of
# log10 of the residuals over the root of the number of pairs, taken to be the standard error
_alpha_height = measured("1.065(67)", "hayashi-2010")
_alpha_amplitude = measured("1.170(64)", "hayashi-2010")


def _a_case(depth2, width2, length):
    """A tsunami period of 20 minutes, a metre high, in an ocean 200 m deep that ends at depth2."""
    return (*_case("1 m", "1200 s", "200 m"), depth2, quantity("10 km"), width2, length)


@theorem
def a_wave_in_a_slope_rises_by_the_fourth_root_of_the_depth_it_loses():
    """Over 90 km from 200 m to 50 m, 1 m rises to 1.41 m: the stepped equations give 1.414 m.

    The depth falls by 4, so the height rises by the fourth root of 4, which is the root of 2. A
    guess of the square root of the depth ratio would give 2 m, and no rise at all 1 m, and both
    are false.
    """
    case = _a_case(quantity("50 m"), quantity("10 km"), quantity("90 km"))
    stepped = shoaled_height.raw(*case)
    wrong = case[0] * sqrt(case[2] / case[3])
    return (
        green(stepped, *case)
        and abs(stepped - quantity("1.414 m")) < quantity("0.002 m")
        and not green(wrong, *case)
        and not green(case[0], *case)
    )


@theorem
def a_channel_that_narrows_raises_the_wave_by_the_root_of_the_width_it_loses():
    """Over 60 km, 0.5 m in 4 km of width and 100 m of depth, to 1 km and 25 m, becomes 1.41 m.

    The depth falls by 4, which is a factor of 1.41, and the width falls by 4, which is a factor of
    2. Together they make 2.83, and half a metre becomes 1.41 m. The stepped equations give 1.42 m.
    Width alone, or depth alone, would give only 1.0 m or 0.71 m, and both are false.
    """
    case = _case("0.5 m", "900 s", "100 m", "25 m", "4 km", "1 km", "60 km")
    stepped = shoaled_height.raw(*case)
    return (
        green(stepped, *case)
        and abs(stepped - quantity("1.41 m")) < quantity("0.02 m")
        and not green(case[0] * 2, *case)
        and not green(case[0] * sqrt(sqrt(case[2] / case[3])), *case)
    )


@theorem
def a_wave_that_leaves_the_shallows_loses_height_by_the_same_law():
    """The law runs both ways: going from 25 m to 100 m deep, 0.5 m falls to 0.18 m."""
    case = _case("0.5 m", "900 s", "25 m", "100 m", "1 km", "4 km", "60 km")
    stepped = shoaled_height.raw(*case)
    return green(stepped, *case) and abs(stepped - quantity("0.177 m")) < quantity("0.004 m")


@theorem
def a_sudden_step_sends_back_part_of_the_wave_and_green_does_not_hold():
    """A drop from 400 m to 25 m over 1 km gives 1.6 m for 1 m, and Green's law says 2.0 m.

    The stepped equations give 1.600 m, which is the height of the step, 2 c1 / (c1 + c2) from the
    speeds c = sqrt(g depth) of the two depths, as given with the same numbers (1.6, and 0.6 of the
    height reflected) by George, Ketcheson and LeVeque, arXiv:1901.04148, equation (1.6). That
    is the theory of the same equations, and not a measurement. Green's formula would give 2.0 m,
    which is 25% above the stepped answer. The reflected part carries 36% of the energy.
    """
    case = _case("1 m", "3600 s", "400 m", "25 m", "1 km", "1 km", "1 km")
    stepped = shoaled_height.raw(*case)
    wanted = step_height(case[0], case[2], case[3])
    sent_back = ((1 - sqrt(case[3] / case[2])) / (1 + sqrt(case[3] / case[2]))) ** 2
    return (
        not green.applies(stepped, *case)
        and not shoaled_height.applies(*case)
        and abs(stepped - wanted) < wanted * exact("0.005")
        and abs(wanted - quantity("1.6 m")) < quantity("0.001 m")
        and shoaled_height.gap(*case) > exact("0.2")
        and abs(sent_back - exact("0.36")) < exact("0.001")
    )


@theorem
def the_law_is_refused_beyond_its_range_on_each_side():
    """A slope too short, a wave too short, a drop too big, a high wave, and no depth are out."""
    case = _a_case(quantity("50 m"), quantity("10 km"), quantity("90 km"))
    height, period, depth1, depth2, width1, width2, length = case
    return (
        green.applies(height, *case)
        and not green.applies(height, height, period, depth1, depth2, width1, width2, length / 2)
        and not green.applies(height, height, period / 20, depth1, depth2, width1, width2, length)
        and not green.applies(height, height, period, depth1, depth1 / 20, width1, width2, length)
        and not green.applies(height, height * 20, period, depth1, depth2, width1, width2, length)
        and not green.applies(height, height, period, depth1, depth2, width1, width1 / 5, length)
        and green.applies(height, height, period, depth1, depth2, width1, width1 / 4, 2 * length)
        and not green.applies(height, height, period, depth1, depth1, width1, width1 / 4, length)
        and green.applies(height, height, period, depth1, depth2, width1, width2, 5 * length)
        and not green.applies(height, height, period, depth1, depth2, width1, width2, 10 * length)
        and green.applies(height, height, period, depth1, depth1, width1, width1 / 4, 2 * length)
        and not green.applies(height, height, period, depth1, -depth2, width1, width2, length)
        and not green.applies(height, height, period, depth1, 0 * depth2, width1, width2, length)
    )


@theorem
def the_stepped_equations_refuse_what_makes_no_sense():
    """A zero or negative size, or a length that needs too many cells, is refused with its name."""
    case = list(_a_case(quantity("50 m"), quantity("10 km"), quantity("90 km")))
    refused = 0
    for place in (0, 1, 2, 3, 4, 5, 6):
        bad = list(case)
        bad[place] = 0 * bad[place]
        try:
            shoaled_height.raw(*bad)
        except ChemError:
            refused += 1
    long = list(case)
    long[6] = quantity("5000 km")
    try:
        shoaled_height.raw(*long)
    except ChemError:
        refused += 1
    try:
        step_height(quantity("1 m"), quantity("0 m"), quantity("1 m"))
    except ChemError:
        refused += 1
    return refused == 9


@theorem
def the_stepped_waves_are_those_of_the_shallow_water_law_at_both_ends():
    """At the edge of the long waves, the speed of the full formula is the one that is stepped.

    The equations that are stepped have no dispersion, so every wave goes at sqrt(g depth). The law
    of `waves` says when that is so: the depth is under a twentieth of the wavelength. A period
    just inside that, at the deep end, gives the same range there, and a shorter one leaves both.
    """
    deep, shallow, side = quantity("200 m"), quantity("50 m"), quantity("1 km")
    speed = sqrt(_g * deep)
    edge, outside = 21 * deep, 19 * deep
    full = _waves.water_wave_speed(edge, deep, _g)
    closer = _waves.water_wave_speed(outside, deep, _g)
    near = (quantity("1 m"), edge / speed, deep, shallow, side, side, quantity("90 km"))
    short = (quantity("1 m"), outside / speed, deep, shallow, side, side, quantity("90 km"))
    return (
        _waves.shallow_water.applies(full, edge, deep, _g)
        and _waves.shallow_water(full, edge, deep, _g)
        and not _waves.shallow_water.applies(closer, outside, deep, _g)
        and _long_and_small(*near)
        and not _long_and_small(*short)
    )


@theorem
def a_tsunami_gauge_pair_in_japan_agrees_with_green_up_to_a_constant_below_two():
    """For 26 and 53 pairs of gauges, coast over offshore is 1.065 and 1.17 times the Green factor.

    Hayashi fitted one constant alpha in Hc = alpha Ho (ho / hc)^(1/4), with the depths read from
    charts. The exponent is not fitted. The scatter is of the logarithm, and is a factor of 1.36
    for heights (0.135 in log10) and 1.48 for amplitudes (0.169). The uncertainties of alpha are
    worked out here, as that scatter over the root of the count (see above), and not the paper's.

    The height constant is 1 within one such uncertainty. The amplitude constant is 0.17 above 1,
    which is 2.7 of them, and is not 1 by that count: it is inside the three times that the
    language allows, and the paper expects it above 1 (alpha = 2 / (1 + k), with partial
    reflection at the coast), so Green's factor alone is not the whole of it. It is under 2, which
    is what a wall at the coast would add by doubling each height.

    The gauges are not in the range of `green`. The pair at Tomakomai, for one, is 4.0 km apart
    (Fig. 2 of the paper), over a drop from 50.7 m to 3.8 m (Table 1), which is too steep for a
    tsunami with a period of ten minutes or more. The paper gives no periods. So this tests the
    constant and not the law: not the exponent, and not the range.
    """
    return (
        agrees(_alpha_height, 1, within=exact("0.25"))
        and agrees(_alpha_amplitude, 1, within=exact("0.25"))
        and _alpha_height < 2
        and _alpha_amplitude < 2
    )


@theorem
def a_free_long_wave_on_a_beach_first_grows_then_loses_height():
    """In the Delft flume, the wave reached 25.9 mm where Green's factor gives 19.5 mm.

    Van Dongeren et al. (2007), section 7 and Fig. 9, show a 0.1953 Hz wave over a 1:35
    plane slope in a constant-width flume. It had no short waves driving it. The depths
    are the figure labels. Heights are peak to trough from 137 to 143 s in the measured gauge
    traces, with 0.3 mm assumed standard reading uncertainty (the paper gives none for the
    plot readings). The depth bounds allow for rounding to the nearest 0.1 cm. The gauge
    traces did not use Green's law. Every wet gauge in the figure is retained. The last
    trace is above the still-water line, with a depth of -0.6 cm.

    Using the deepest plotted gauge as the reference, the observed rise to the highest
    crest-to-trough height is about 33% above the depth scaling. The two heights imply
    a depth exponent of about -0.50, against -0.25. At the shallowest wet gauge the
    measured height is 9.4 mm, about 74% below the formula's 36.5 mm. The authors
    observed steepening and breaking in this run. Even the initial plotted height is
    more than 1/20 of the deepest depth, so these comparisons are outside Green's range.
    """
    source_key = "van-dongeren-2007"
    readings = (
        ("11.40", "14.7"),
        ("10.60", "14.7"),
        ("9.70", "15.3"),
        ("8.90", "15.9"),
        ("8.00", "16.5"),
        ("7.10", "18.8"),
        ("6.30", "18.8"),
        ("5.40", "20.0"),
        ("4.60", "22.4"),
        ("3.70", "25.9"),
        ("2.90", "18.8"),
        ("2.00", "18.2"),
        ("1.10", "15.3"),
        ("0.30", "9.4"),
    )
    stations = [
        (measured(f"{depth}(2) cm", source_key), measured(f"{height}(3) mm", source_key))
        for depth, height in readings
    ]
    deep, start = stations[0]
    period = 1 / quantity("0.1953 s^-1")
    width = quantity("1 m")  # Common reference width, which cancels from the height ratio.
    peak_depth, peak_height = stations[9]
    exponent = log(peak_height / start) / log(peak_depth / deep)
    misses = [
        height / _height_from_energy_flow(start, deep, depth, width, width) - 1
        for depth, height in stations[1:]
    ]
    return (
        20 * start > deep
        and all(
            not green.applies(height, start, period, deep, depth, width, width, 35 * (deep - depth))
            for depth, height in stations[1:]
        )
        and exponent < exact("-0.25")
        and exact("-0.51") < exponent.value < exact("-0.49")
        and exact("0.32") < misses[8].value < exact("0.34")
        and misses[8] > 0
        and exact("-0.75") < misses[-1].value < exact("-0.73")
        and misses[-1] < 0
    )


_h1, _h2 = unknown("depth1", "m", above=0), unknown("depth2", "m", above=0)
_a1, _a2 = unknown("height1", "m", above=0), unknown("height2", "m", above=0)
_b1, _b2 = unknown("width1", "m", above=0), unknown("width2", "m", above=0)
_c1, _c2 = unknown("speed1", "m/s", above=0), unknown("speed2", "m/s", above=0)


@theorem
def a_steady_energy_flow_gives_height_to_the_fourth_power_times_width_squared_times_depth():
    """For every depth, width, and height: if height^2 width speed is the same at both ends, so is
    height^4 width^2 depth.

    The speed squared is g depth at each end, so it is in proportion to the depth. The energy flow
    of a long wave is proportional to height^2 times width times speed, and when it stays whole,
    the fourth power of the height, times the width squared, times the depth, stays whole, which
    is Green's law with the roots raised away. It assumes that the energy flow does not change,
    which is what the stepped equations show when nothing is sent back.
    """
    with given(
        _c1**2 * _h2 == _c2**2 * _h1,
        _a1**2 * _b1 * _c1 == _a2**2 * _b2 * _c2,
        example=[
            _h1 == quantity("4 m"),
            _h2 == quantity("1 m"),
            _c1 == quantity("2 m/s"),
            _c2 == quantity("1 m/s"),
            _a1 == quantity("1 m"),
            _a2 == quantity("2 m"),
            _b1 == quantity("2 m"),
            _b2 == quantity("1 m"),
        ],
    ):
        return show(_a2**4 * _b2**2 * _h2 == _a1**4 * _b1**2 * _h1)


# A dam that breaks at once: water of depth h0 at rest on x < 0, a dry flat bed on x > 0.

_RITTER = (
    "Ritter (1892), as given by Delestre et al., SWASHES: a compilation of shallow water analytic"
    " solutions, Int. J. Numer. Methods Fluids 72, 269 (2013), arXiv:1110.0288, section 4.1.2"
)


def _a_broken_dam(height, flow, depth, place, time):
    """The water behind the dam is deeper than zero, and the time is after the break."""
    return depth > quantity("0 m") and time > quantity("0 s")


def dam_break(depth, place, time, gravity=_g):
    """Ritter's depth and flow speed at a place and time after an ideal dam on a dry bed breaks.

    Behind x = -c0 t the water has not yet moved; ahead of x = 2 c0 t the bed is still dry; in
    between, h = (2 c0 - x / t)^2 / (9 g) and u = 2 (x / t + c0) / 3, with c0 = sqrt(g h0).
    """
    if not _a_broken_dam(depth, 0, depth, place, time):
        raise ChemError("give a depth above zero and a time after the dam breaks")
    c0 = sqrt(gravity * depth)
    ratio = place / time
    if ratio <= -c0:
        return depth, 0 * c0
    if ratio >= 2 * c0:
        return 0 * depth, 0 * c0
    return (2 * c0 - ratio) ** 2 / (9 * gravity), 2 * (ratio + c0) / 3


@law(when=_a_broken_dam, source=_RITTER)
def ritter_dam_break(height, flow, depth, place, time):
    """After a dam of depth h0 breaks onto a dry, flat, frictionless bed, the water at x and t
    has Ritter's depth and speed: a parabola from the still water to a front at 2 sqrt(g h0) t.

    It is the long-wave shallow-water equations with nothing to slow the front, so real fronts,
    which friction slows and rounds, lag behind it.
    """
    expected_height, expected_flow = dam_break(depth, place, time)
    return agrees(height, expected_height) and agrees(flow, expected_flow)


@theorem
def the_breaking_dam_solves_the_shallow_water_equations_and_keeps_its_riemann_invariant():
    """In the fan between -c0 t and 2 c0 t, Ritter's depth and speed satisfy
    h_t + (h u)_x = 0 and u_t + u u_x + g h_x = 0 at every place and time, and the invariant
    u + 2 sqrt(g h) carried from the still water stays 2 c0 there."""
    x, t = unknown("place", "m"), unknown("time", "s")
    c0, g = unknown("still wave speed", "m/s"), unknown("gravity", "m/s^2")
    with given(t > 0, c0 > 0, g > 0, x > -c0 * t, x < 2 * c0 * t):
        local = (2 * c0 - x / t) / 3
        h = local**2 / g
        u = 2 * (x / t + c0) / 3
        mass = show(change(h, [(t, 1)]) + change(h * u, [(x, 1)]) == 0)
        momentum = show(
            change(u, [(t, 1)]) + u * change(u, [(x, 1)]) + g * change(h, [(x, 1)]) == 0
        )
        invariant = show(u + 2 * local == 2 * c0)
        return mass and momentum and invariant


@theorem
def a_broken_dam_two_metres_deep_sends_its_front_at_twice_the_still_wave_speed():
    """With h0 = 2 m the still-water wave speed is sqrt(2 g) m/s, about 4.43 m/s. The front runs
    at twice that; at the dam itself the depth is 4/9 of h0 and the speed 2/3 of c0, the
    critical flow, for all time."""
    depth, time = quantity("2 m"), quantity("10 s")
    c0 = sqrt(_g * depth)
    at_dam = dam_break(depth, quantity("0 m"), time)
    return (
        agrees(at_dam[0], 4 * depth / 9)
        and agrees(at_dam[1], 2 * c0 / 3)
        and agrees(at_dam[1] ** 2, _g * at_dam[0])
        and dam_break(depth, 2 * c0 * time * exact("1.001"), time)[0] == 0 * depth
        and dam_break(depth, -c0 * time * exact("1.001"), time) == (depth, 0 * c0)
        and ritter_dam_break(at_dam[0], at_dam[1], depth, quantity("0 m"), time)
        and not ritter_dam_break(depth, 0 * c0, depth, quantity("0 m"), time)
        and ritter_dam_break.applies(at_dam[0], at_dam[1], depth, quantity("0 m"), time)
        # Before the dam breaks the water is simply at rest; Ritter's profile is not yet there.
        and not ritter_dam_break.applies(depth, 0 * c0, depth, quantity("0 m"), quantity("0 s"))
    )


# The same dam onto still water: Stoker's solution, built from the Riemann invariants.

_STOKER = (
    "Stoker, Water Waves (Interscience, 1957), pp. 333-341, as given by Delestre et al., "
    "SWASHES, Int. J. Numer. Methods Fluids 72, 269 (2013), doi:10.1002/fld.3741, "
    "arXiv:1110.0288, section 4.1.1"
)


def riemann_invariants(flow, depth, gravity=_g):
    """The two Riemann invariants of long water, u + 2 sqrt(g h) and u - 2 sqrt(g h). Each rides
    unchanged on its own characteristic, at u + sqrt(g h) and u - sqrt(g h), where the water is
    smooth."""
    c = sqrt(gravity * depth)
    return flow + 2 * c, flow - 2 * c


def _stoker_bracket(r):
    """The root a = c_m / c_l in (sqrt r, 1) of -8 r a^2 (1 - a)^2 + (a^2 - r)^2 (a^2 + r) = 0,
    for an exact ratio of depths 0 < r < 1, bracketed by exact fractions 2^-64 apart."""

    def f(a):
        return -8 * r * a * a * (1 - a) ** 2 + (a * a - r) ** 2 * (a * a + r)

    scaled = r.numerator * _S * _S // r.denominator  # floor(r S^2), so its root is sqrt(r) S
    if scaled == 0:
        raise ChemError("the still water is too shallow beside the reservoir to bracket the middle")
    low, high = _Fraction(_isqrt(scaled), _S), _Fraction(1)
    if not f(low) < 0 < f(high):
        raise ChemError("the depths are too close together to bracket the middle state")
    for _ in range(64):
        mid = (low + high) / 2
        low, high = (mid, high) if f(mid) < 0 else (low, mid)
    return low, high


def stoker_middle_speed(depth_left, depth_right, gravity=_g):
    """c_m = sqrt(g h_m), the wave speed in the flat water between the fan and the bore.

    Stoker's condition, in a = c_m / c_l and r = h_r / h_l, is
    -8 r a^2 (1 - a)^2 + (a^2 - r)^2 (a^2 + r) = 0 with a between sqrt(r) and 1. Its root grows
    with r, so the ends of the bounds of r bound it."""
    ratio = depth_right / depth_left
    if not (ratio.least > 0 and ratio.most < 1):
        raise ChemError("give still water shallower than the reservoir and deeper than zero")
    low, high = (
        _stoker_bracket(_Fraction(ratio.least))[0],
        _stoker_bracket(_Fraction(ratio.most))[1],
    )
    # Adding the ratio times an exact zero keeps the marks of measured depths on the root.
    a = Quantity.bounded((low + high) / 2, ratio.dimension, (high - low) / 2) + 0 * ratio
    return a * sqrt(gravity * depth_left)


def wet_dam_break(depth_left, depth_right, place, time, gravity=_g):
    """Stoker's depth and flow speed at a place and time after an ideal dam breaks onto still
    water.

    Behind x_A = -c_l t the reservoir is at rest; to x_B = (2 c_l - 3 c_m) t it is Ritter's fan;
    to the bore at x_C = 2 c_m^2 (c_l - c_m) t / (c_m^2 - g h_r) the water is flat, h_m = c_m^2 / g,
    and runs at u_m = 2 (c_l - c_m); beyond, the still water has not yet moved."""
    if not _a_wet_break(0, 0, depth_left, depth_right, place, time):
        raise ChemError(
            "give a reservoir deeper than the still water, both above zero, after t = 0"
        )
    cl = sqrt(gravity * depth_left)
    cm = stoker_middle_speed(depth_left, depth_right, gravity)
    ratio = place / time
    if ratio <= -cl:
        return depth_left, 0 * cl
    if ratio <= 2 * cl - 3 * cm:
        return (2 * cl - ratio) ** 2 / (9 * gravity), 2 * (ratio + cl) / 3
    if ratio <= 2 * cm**2 * (cl - cm) / (cm**2 - gravity * depth_right):
        return cm**2 / gravity, 2 * (cl - cm)
    return depth_right, 0 * cl


def bore_speed(depth_left, depth_right, gravity=_g):
    """The speed of the bore that Stoker's dam sends into the still water,
    2 c_m^2 (c_l - c_m) / (c_m^2 - g h_r)."""
    cl = sqrt(gravity * depth_left)
    cm = stoker_middle_speed(depth_left, depth_right, gravity)
    return 2 * cm**2 * (cl - cm) / (cm**2 - gravity * depth_right)


def _a_wet_break(height, flow, depth_left, depth_right, place, time):
    """The still water is deeper than zero and shallower than the reservoir, and the time is
    after the break. With no water ahead the dam is Ritter's, and with as much there is no
    dam."""
    return depth_right > quantity("0 m") and depth_left > depth_right and time > quantity("0 s")


@law(when=_a_wet_break, source=_STOKER)
def stoker_dam_break(height, flow, depth_left, depth_right, place, time):
    """After a dam of depth h_l breaks onto still water of depth h_r over a flat, frictionless
    bed, the water at x and t has Stoker's depth and speed: Ritter's fan, a flat middle state,
    and a bore.

    It is the long-wave shallow-water equations with a sharp bore, so a real bore, which
    friction slows and which may break into waves, departs from it."""
    expected_height, expected_flow = wet_dam_break(depth_left, depth_right, place, time)
    return agrees(height, expected_height) and agrees(flow, expected_flow)


# The case that SWASHES itself runs: h_l = 5 mm onto h_r = 1 mm.
_SWASHES_LEFT, _SWASHES_RIGHT = quantity("5 mm"), quantity("1 mm")


@theorem
def the_bore_keeps_mass_and_momentum_and_the_middle_keeps_the_first_invariant():
    """In SWASHES's case the middle water is 2.539 mm deep and the bore runs at 0.948 c_l. Across
    the bore, s (h_m - h_r) = h_m u_m and s h_m u_m = h_m u_m^2 + g (h_m^2 - h_r^2) / 2: it
    keeps mass and momentum. The middle state carries the invariant u + 2 c of the reservoir,
    2 c_l, through the fan; the second invariant u - 2 c jumps at the bore, which is not
    smooth."""
    hl, hr = _SWASHES_LEFT, _SWASHES_RIGHT
    cl, cm, s = sqrt(_g * hl), stoker_middle_speed(hl, hr), bore_speed(hl, hr)
    hm, um = cm**2 / _g, 2 * (cl - cm)
    middle_plus, middle_minus = riemann_invariants(um, hm)
    still_minus = riemann_invariants(0 * cl, hr)[1]
    return (
        quantity("2.539 mm") < hm < quantity("2.540 mm")
        and exact("0.948") * cl < s < exact("0.949") * cl
        and agrees(s * (hm - hr), hm * um)
        and agrees(s * hm * um, hm * um**2 + _g * (hm**2 - hr**2) / 2)
        and agrees(middle_plus, riemann_invariants(0 * cl, hl)[0])
        and middle_minus > still_minus
    )


@theorem
def the_wet_dam_has_four_parts_and_the_law_refuses_a_dry_bed():
    """Ten seconds after SWASHES's dam breaks, the water is still three metres behind, in the fan
    behind the dam, flat between the fan and the bore, and still beyond the bore. With a dry bed
    the dam is Ritter's, and this law refuses it."""
    hl, hr, t = _SWASHES_LEFT, _SWASHES_RIGHT, quantity("10 s")
    cl, cm, s = sqrt(_g * hl), stoker_middle_speed(hl, hr), bore_speed(hl, hr)
    law = stoker_dam_break
    behind = quantity("-3 m")
    fan = quantity("-1.5 m")
    flat = s * t * exact("0.99")
    ahead = s * t * exact("1.01")
    h_fan, u_fan = wet_dam_break(hl, hr, fan, t)
    return (
        wet_dam_break(hl, hr, behind, t) == (hl, 0 * cl)
        and law(hl, 0 * cl, hl, hr, behind, t)
        and law(h_fan, u_fan, hl, hr, fan, t)
        and agrees(h_fan, dam_break(hl, fan, t)[0])
        and law(cm**2 / _g, 2 * (cl - cm), hl, hr, flat, t)
        and law(hr, 0 * cl, hl, hr, ahead, t)
        and not law(hl, 0 * cl, hl, hr, ahead, t)
        and not law.applies(hr, 0 * cl, hl, 0 * hr, ahead, t)
        and not law.applies(hr, 0 * cl, hl, hl, ahead, t)
    )


@theorem
def over_very_shallow_water_the_bore_runs_almost_as_fast_as_ritters_front():
    """With still water a five-millionth of the reservoir's depth the bore runs at 1.93 c_l,
    close to the 2 c_l of Ritter's front onto a dry bed; with SWASHES's fifth it runs at under
    c_l. More water ahead holds the bore back."""
    hl = _SWASHES_LEFT
    cl = sqrt(_g * hl)
    fast = bore_speed(hl, quantity("1e-9 m"))
    return (
        exact("1.93") * cl < fast < 2 * cl
        and bore_speed(hl, _SWASHES_RIGHT) < cl
        and bore_speed(hl, quantity("2.5 mm")) < bore_speed(hl, _SWASHES_RIGHT)
    )
