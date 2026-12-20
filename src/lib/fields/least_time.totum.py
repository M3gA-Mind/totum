"""Light takes a path whose time does not change for small shifts of the path (Fermat).

That is a path of least time, but not always: it may also be the most, as in a mirror that curves
more than the one that makes all paths equal. The rule gives reflection and Snell's law from a
search for the fastest path, mirrors and lenses from equal times, and a mirage from a ray that is
followed layer by layer and then found again by the search. Beneath it, light takes every path.
Each adds a wave, and only near a stationary path do the waves agree in phase.

For green light entering water, the stationary path misses five observed angles by at most
0.46 degrees, using a water index measured separately by interferometry. The mirage still uses
assumed layers of air.

Lengths are in metres. A path is a list of stops, each with its place `(x, y)`, and the index of
the material between a stop and the next.
"""

from fractions import Fraction

from totum.numbers.units import middle

use("sources")

_calculus = use("calculus")
_optics = use("optics")
_c = use("constants").speed_of_light
_m = quantity("1 m")
_s = quantity("1 s")


def _number(x, what):
    """Refuse what is not an exact number or a quantity, and truth values."""
    if not isinstance(x, Quantity | int | Fraction) or isinstance(x, bool):
        raise ChemError(f"{what} must be a number or a quantity, not {x!r}")
    return x


def _positive(x, what, unit=None):
    """Refuse a number that is not above zero, or that does not have the dimension of `unit`."""
    _number(x, what)
    want = (0,) * 7 if unit is None else unit.dimension
    if tuple(getattr(x, "dimension", (0,) * 7)) != tuple(want):
        raise ChemError(f"{what} has the wrong unit: {x!r}")
    if not x > 0 * (1 if unit is None else unit):
        raise ChemError(f"{what} must be above zero, not {x!r}")
    return x


def _list(x, what):
    """Refuse what is not a non-empty list or tuple."""
    if not isinstance(x, list | tuple) or not x:
        raise ChemError(f"{what} must be a non-empty list, not {x!r}")
    return x


# Refractive index of water at 20 C at the red line C of hydrogen (656.3 nm), the yellow line D of
# sodium (589.3 nm), and the blue line F of hydrogen (486.1 nm). From the table "Refractive indices
# of water at 20 C" of physics.ru, R.3.30. It prints no uncertainty, so they stand here as printed,
# and only their order is used.
_red_water, _yellow_water, _blue_water = exact("1.3311"), exact("1.3330"), exact("1.3371")


def light_time(stops, indices):
    """The time along straight pieces between stops, light moving c / n in each piece.

    `indices` has one entry less than `stops`. Stops may be series from `calculus`, whose
    derivatives are then those of the time.
    """
    _list(stops, "the stops")
    _list(indices, "the indices")
    if len(indices) + 1 != len(stops):
        raise ChemError("there is one material for each piece between two stops")
    for stop in stops:
        if not isinstance(stop, list | tuple) or len(stop) != 2:
            raise ChemError(f"a stop is a place (x, y), not {stop!r}")
        if any(isinstance(v, bool | str) or v is None for v in stop):
            raise ChemError(f"a stop is a place (x, y) of lengths, not {stop!r}")
    for n in indices:
        _positive(n, "an index")
    total = 0
    for (xa, ya), (xb, yb), n in zip(stops, stops[1:], indices, strict=False):
        total = total + n * _calculus.root((xb - xa) ** 2 + (yb - ya) ** 2)
    return total / _c


def _small(wavelength, size, *_case):
    """The nearest the light comes to a surface or an edge is over 100 wavelengths."""
    return wavelength > 0 * _m and size > 100 * wavelength


@law(when=_small)
def fermat(wavelength, size, time_of_path, places):
    """The time of a path that light takes does not change, to first order, when it is shifted.

    `time_of_path` takes the places that are free, such as where light meets a mirror, and gives
    the time. The first derivative by each of them must be zero. Approximate: it is where waves
    are small against `size`. For waves that are larger, light is not a path, and nothing says
    that it takes one.
    """
    if not callable(time_of_path) or not isinstance(places, (list, tuple)) or not places:
        raise ChemError("give the time as a function, and the free places as a non-empty list")
    if not isinstance(size, Quantity) or not all(_is_place(x) for x in places):
        raise ChemError("give `size` as a length and each free place as a length or an angle")
    time = time_of_path(*_calculus.variables(*places, order=1))
    for k, place in enumerate(places):
        slope = _calculus.derivative(time, k).value
        if not agrees(slope, slope * 0, within=_blur(time.value, place, size)):
            return False
    return True


def _is_place(x):
    """Whether `x` is a quantity or an exact number, and not a truth value."""
    return isinstance(x, Quantity | int | Fraction) and not isinstance(x, bool)


def _blur(time, place, size):
    """The widest error on a slope of the time that still lets it be called zero.

    A slope has the size of the time over the length that the light covers, which is `size` or
    more, for a place that is a length, and of the time itself for an angle. A millionth of that
    is allowed. A wider bound would let a path that is far from stationary pass as zero, so
    `agrees` refuses it with a message instead.
    """
    if not isinstance(place, Quantity) or not any(place.dimension):
        return abs(time) / 1000000
    if place.dimension != size.dimension:
        raise ChemError("a free place is a length like `size`, or an angle")
    return abs(time) / size / 1000000


def kind(time_of_path, place):
    """Whether a stationary path is `least`, `greatest`, or `flat`, from the second derivative."""
    if not callable(time_of_path):
        raise ChemError("give the time as a function of the free place")
    (x,) = _calculus.variables(_number(place, "the place"), order=2)
    curve = _calculus.derivative(time_of_path(x), 0, 0).value
    return "least" if curve > curve * 0 else "greatest" if curve < curve * 0 else "flat"


@law(when=_small)
def equal_times(wavelength, size, times):
    """Every path from a point to its image takes the same time, so light from it meets there.

    This holds for an ellipse mirror between its two foci, and for a lens, for each path that a
    ray can take. Approximate: it is where waves are small against `size`.
    """
    _list(times, "the times")
    for t in times:
        _positive(t, "a time", _s)
    return all(agrees(t, times[0]) for t in times[1:])


def fastest_path(time_of_path, places, reach, sweeps=20):
    """Search for the places that give the least time, by trying places one at a time.

    Each free place is tried at 21 points in a window, then at 21 in a window a tenth as wide
    around the best, and the window shrinks from sweep to sweep. It finds a local least, near where
    it starts, with nothing from the laws of light in it. Gives the places and the last step.
    """
    if not callable(time_of_path):
        raise ChemError("give the time as a function of the free places")
    places = [_number(x, "a place") for x in _list(places, "the places")]
    if isinstance(sweeps, bool) or not isinstance(sweeps, int) or not 1 <= sweeps <= 200:
        raise ChemError("give a whole number of sweeps from 1 to 200")
    if not isinstance(reach, Quantity) or isinstance(reach, bool):
        raise ChemError(f"the reach must be a length, not {reach!r}")
    _positive(reach, "the reach", reach if any(reach.dimension) else None)
    step = reach
    for s in range(sweeps):
        for i in range(len(places)):
            centre, half = places[i], reach * exact("0.7") ** s
            for _ in range(2):
                best = None
                for k in range(-10, 11):
                    trial = centre + half * k / 10
                    when = time_of_path(*places[:i], trial, *places[i + 1 :])
                    if best is None or when < best[0]:
                        best = (when, trial)
                centre, half = best[1], half / 10
            places[i], step = centre, half
    return places, step


def follow(indices, thicknesses, sine):
    """Follow a ray down through layers and back up, giving where it crosses each boundary.

    Layers go from the top down, with their index and thickness. `sine` is that of the angle from
    the vertical in the top layer, so `index * sine` is what Snell's law keeps from layer to
    layer. At a layer where this would be 1 or more, the ray turns back (total reflection) at its
    top. The ray is refused if it cannot enter, or if it reaches the bottom layer and never turns.
    The answers go down to the turn, up from it, and end at the top.
    """
    _list(indices, "the indices")
    _list(thicknesses, "the thicknesses")
    for n in indices:
        _positive(n, "an index")
    for t in thicknesses:
        _positive(t, "a thickness", _m)
    if not 0 < _number(sine, "the sine") < 1 or len(indices) != len(thicknesses):
        raise ChemError("give a sine between 0 and 1, and one thickness for each index")
    keep = indices[0] * sine
    down, x = [], thicknesses[0] * 0
    for n, t in zip(indices, thicknesses, strict=True):
        if keep >= n:
            break
        x = x + t * keep / sqrt(n**2 - keep**2)
        down.append(x)
    else:
        raise ChemError("the ray never turns: add a last layer with an index below n * sine")
    return [*down, *(2 * x - d for d in reversed(down[:-1])), 2 * x]


def wave_sum(wavelength, up, down, over, first, last, step):
    """Add one wave for each point of a flat mirror from `first` to `last`, `step` apart.

    Light starts at height `up` above the mirror at 0, and goes to height `down` above it at
    `over`. Each way is a wave exp(i k L), with k = 2 pi / wavelength and L the length of that way.
    The sum is multiplied by the step, so that it stands for an integral. Nothing in it says which
    way is stationary.
    """
    for what, x in (("wavelength", wavelength), ("height up", up), ("height down", down)):
        _positive(x, f"the {what}", _m)
    for what, x in (("distance over", over), ("step", step)):
        _positive(x, f"the {what}", _m)
    if not isinstance(first, Quantity) or not isinstance(last, Quantity) or not first < last:
        raise ChemError("give `first` and `last` as lengths, with `first` below `last`")
    if (last - first) / step > 200000:
        raise ChemError("more than 200000 points: use a larger step")
    k, re, im = 2 * pi / wavelength, 0, 0
    for i in range(round(((last - first) / step).value) + 1):
        x = first + i * step
        phase = k * (sqrt(x**2 + up**2) + sqrt((over - x) ** 2 + down**2))
        re, im = re + cos(phase), im + sin(phase)
    return sqrt(re**2 + im**2) * step


_REACH = 30  # wavelengths that the mirror reaches past both ends


def _add_every_path(wavelength, up, down, over):
    """Add the waves of all paths off a mirror that reaches 30 wavelengths past both ends.

    There are 12 points to a wavelength, so a step of the phase is at most 1.05, below pi, and
    twice as many points change the answer by under 1%.
    """
    reach = _REACH * wavelength
    return wave_sum(wavelength, up, down, over, -reach, over + reach, wavelength / 12)


def _waves_are_small(wavelength, up, down, over):
    """The ends of the mirror add under 4%, the zone of agreeing waves is small, and light is far.

    Each end leaves a wave of size 1 / (k s), where k = 2 pi / wavelength and s is how steeply the
    length of the way changes there. Both are added, and set against the size of the stationary
    part, sqrt(wavelength / L''). That size is also the width of the zone of waves that agree, and
    4 of them must fit between the stationary point and the nearer end. Light must also be 15
    wavelengths from the mirror, and along it.
    """
    if not isinstance(wavelength, Quantity) or wavelength <= 0 * _m:
        return False
    if min(up, down, over) < 15 * wavelength:
        return False
    point = over * up / (up + down)
    first, second = sqrt(point**2 + up**2), sqrt((over - point) ** 2 + down**2)
    bend = up**2 / first**3 + down**2 / second**3
    ends = 0 * _m
    for x in (-_REACH * wavelength, over + _REACH * wavelength):
        slope = x / sqrt(x**2 + up**2) - (over - x) / sqrt((over - x) ** 2 + down**2)
        if abs(slope) < exact("1/1000000"):
            return False
        ends = ends + wavelength / (2 * pi * abs(slope))
    zone = sqrt(wavelength / bend)
    nearer = min(point, over - point) + _REACH * wavelength
    return ends / zone < exact("0.04") and 4 * zone < nearer


@reduction(
    of=_add_every_path,
    when=_waves_are_small,
    tried=[
        (quantity("1 cm"), quantity("20 cm"), quantity("30 cm"), quantity("40 cm")),
        (quantity("1 cm"), quantity("30 cm"), quantity("20 cm"), quantity("60 cm")),
        (quantity("1 cm"), quantity("15 cm"), quantity("15 cm"), quantity("30 cm")),
        (quantity("1 cm"), quantity("40 cm"), quantity("60 cm"), quantity("100 cm")),
    ],
    within=exact("0.05"),
)
def one_path_is_enough(wavelength, up, down, over):
    """The sum over all paths off a mirror is that of the path whose length is stationary.

    Waves near it agree in phase, and the sum has the size sqrt(wavelength / L'') (stationary
    phase), where L'' is how fast the slope of the length changes at that path, found by the law
    of reflection. The rest cancels, except at the ends of a mirror, which add up to 4.5% in the
    cases tried.
    """
    point = over * up / (up + down)
    first, second = sqrt(point**2 + up**2), sqrt((over - point) ** 2 + down**2)
    return sqrt(wavelength / (up**2 / first**3 + down**2 / second**3))


_air, _glass = exact(1), exact("5/3")  # Glass of index 5/3 is only for exact numbers.


def _off_a_mirror(x):
    """Light from (0, 3 m) to (8 m, 5 m) by a flat mirror that meets it at x."""
    here = (x, quantity("0 m"))
    return light_time([(_m * 0, 3 * _m), here, (8 * _m, 5 * _m)], [_air, _air])


def into_glass(n):
    """Light from (0, 4 m) in air, through the flat top of glass of index n, to (8 m, -12 m)."""

    _positive(n, "the index")

    def time(x):
        here = (x, quantity("0 m"))
        return light_time([(_m * 0, 4 * _m), here, (8 * _m, -12 * _m)], [_air, n])

    return time


def _from_a_focus(x, y):
    """Light from the focus (-4 m, 0) by a point (x, y) of an ellipse, and on to (4 m, 0)."""
    return light_time([(-4 * _m, _m * 0), (x, y), (4 * _m, _m * 0)], [_air, _air])


_layers = [exact("1.000293"), exact("1.000270"), exact("1.000250")]  # Assumed, warmer below.
_big, _tiny = quantity("1 m"), quantity("1 mm")  # light is 1 mm waves in a 1 m room


def _round_mirror(d):
    """Light from (d, 0) off a circle of radius 1 m, back to (d, 0), by the point at angle phi."""

    def time(phi):
        return light_time(
            [
                (d * _m, _m * 0),
                (_calculus.cosine(phi) * _m, _calculus.sine(phi) * _m),
                (d * _m, _m * 0),
            ],
            [_air, _air],
        )

    return time


@theorem
def the_fastest_way_off_a_mirror_is_the_one_with_equal_angles():
    """A search finds the point at 3 m, where both ways make 45 degrees with the mirror's normal."""
    found, step = fastest_path(_off_a_mirror, [4 * _m], 4 * _m)
    here = 3 * _m
    arrives = _calculus.arctangent((8 * _m - here) / (5 * _m))
    return (
        abs(found[0] - here) < 2 * step
        and _optics.reflection(_calculus.arctangent(here / (3 * _m)), arrives)
        and fermat(_tiny, _big, _off_a_mirror, [here])
        and not fermat(_tiny, _big, _off_a_mirror, [4 * _m])
        and kind(_off_a_mirror, here) == "least"
    )


@theorem
def the_fastest_way_into_glass_is_snells_law():
    """A search finds the point at 3 m. The sines are 3/5 and 5/13, whose ratio is 39/25."""
    found, step = fastest_path(into_glass(exact("39/25")), [5 * _m], 4 * _m)
    here = 3 * _m
    a = _calculus.arctangent(here / (4 * _m))
    b = _calculus.arctangent((8 * _m - here) / (12 * _m))
    return (
        abs(found[0] - here) < 2 * step
        and _optics.snell(_air, a, exact("39/25"), b)
        and fermat(_tiny, _big, into_glass(exact("39/25")), [here])
        and not fermat(_tiny, _big, into_glass(exact("3/2")), [here])
        and not _optics.snell(_air, a, exact("3/2"), b)
    )


@theorem
def a_search_with_the_index_of_water_bends_blue_more_than_red():
    """Searching with the printed index of each colour puts blue past yellow, and red before.

    A larger index leaves the crossing further out, and a smaller angle in the water. This
    checks the order of the three colours.
    """

    def crossing(n):
        found, step = fastest_path(into_glass(n), [5 * _m], 4 * _m)
        return found[0] - 2 * step, found[0] + 2 * step

    red, yellow, blue = (crossing(n) for n in (_red_water, _yellow_water, _blue_water))
    return red[1] < yellow[0] and yellow[1] < blue[0]


@theorem
def water_refraction_misses_the_readings_by_less_than_half_a_degree():
    """At 532 nm the calculated bends miss the observed means by -0.33 to +0.46 degrees.

    Samuri et al. (2026), Table 1(b), read angles with a 1-degree protractor, correcting for the
    empty cell. They used Snell's law to fit an index from those angles. The comparison uses the
    angles and takes the index 1.33483(14) from Chen, Guo and Hao (2013), Table 1, measured on
    distilled water by shearing interferometry. Their method uses the shift of an axial image
    through a cell, independently of these ray angles. Samuri gives no water temperature or
    purity, so the test compares nominal readings on different samples at the same wavelength.

    For a plane wave reaching the interface at x and going to a point at depth d below x = 0,
    c times travel time has the form x sin(i) + n sqrt(x^2 + d^2), up to a constant. Its minimum
    has x/d = -sin(i)/sqrt(n^2 - sin(i)^2). The signed misses below are prediction minus reading,
    using central values. The parenthesized angle uncertainties give the reported repeat scatter
    (SD in degrees), which is zero at 50 degrees even though the protractor has finite resolution.
    """
    n = middle(measured("1.33483(14)", "chen-guo-hao-2013"))
    wavelength, depth = quantity("532 nm"), quantity("1 cm")
    rows = (
        (20, "15.0000(8165)", -15),
        (30, "22.3300(4714)", -33),
        (40, "28.3300(4714)", 46),
        (50, "35(0)", 2),
        (60, "40.3300(4714)", 12),
    )
    for incidence, reading, miss_in_hundredths in rows:
        incoming = sin(incidence * pi / 180)
        tangent = incoming / sqrt(n**2 - incoming**2)

        def time(x, incoming=incoming):
            return x * incoming / _c + light_time([(x, 0 * _m), (0 * _m, -depth)], [n])

        if not fermat(wavelength, depth, time, [-depth * tangent]):
            return False
        predicted = _calculus.arctangent(tangent) * 180 / pi
        observed = middle(measured(reading, "samuri-2026"))
        miss = 100 * (predicted - observed)
        if not miss_in_hundredths - exact("1/2") < miss < miss_in_hundredths + exact("1/2"):
            return False
    return True


@theorem
def an_ellipse_mirror_gives_every_path_the_same_time():
    """Between the foci, each point of the mirror gives 10 m of path. A flat mirror does not."""
    points = [(3, "12/5"), (0, 3), (5, 0), (-3, "12/5"), (4, "9/5")]  # x^2 / 25 + y^2 / 9 = 1
    ellipse = [_from_a_focus(exact(x) * _m, exact(y) * _m) for x, y in points]
    flat = [_from_a_focus(exact(x) * _m, 3 * _m) for x in (0, 2, 4)]
    return (
        equal_times(_tiny, _big, ellipse)
        and agrees(ellipse[0] * _c, 10 * _m)
        and not equal_times(_tiny, _big, flat)
    )


@theorem
def a_rounder_mirror_has_a_path_that_is_the_longest_not_the_shortest():
    """In a ring mirror of 1 m, light from a point 1/2 m off centre has two ways straight back.

    The near wall is 1 m away and a least, the far wall 3 m and a greatest, and both are
    stationary. A way at a right angle to them is neither.
    """
    time, half = _round_mirror(exact("1/2")), pi / 2
    return (
        fermat(_tiny, _big, time, [exact(0)])
        and fermat(_tiny, _big, time, [pi])
        and not fermat(_tiny, _big, time, [half])
        and kind(time, exact(0)) == "least"
        and kind(time, pi) == "greatest"
        and agrees(time(exact(0)) * _c, 1 * _m)
        and agrees(time(pi) * _c, 3 * _m)
    )


@theorem
def a_lens_gives_every_ray_the_same_time_to_its_focus():
    """Parallel light meets glass of index 5/3 at a surface whose edge is an ellipse of 3/5.

    Light reaches the focus F at 3 m by every ray, counted from a wavefront 10 m before the glass.
    A flat surface at 3 m does not.
    """
    focus, wave = (_m * 0, _m * 0), -10 * _m

    def by(px, py):
        point = (exact(px) * _m, exact(py) * _m)
        return (point[0] - wave) / _c + light_time([point, focus], [_glass])

    lens = [
        by(x, y)
        for x, y in (("-3", 0), (0, "6/5"), ("-9/4", "6/5"), ("-9/8", "3/2"), ("3/8", "9/10"))
    ]
    flat = [by(-3, y) for y in (0, 1, 2)]
    return equal_times(_tiny, _big, lens) and not equal_times(_tiny, _big, flat)


@theorem
def a_mirage_ray_followed_layer_by_layer_is_found_by_the_search():
    """Air is warmer and fainter lower down. Light 0.45 degrees under level turns back at 0.5 m.

    The layers are assumed, with indices 1.000293, 1.000270, and 1.000250. This is not a
    measurement. The ray is followed with Snell's law, layer by layer. A search for the fastest
    path, given only the ends and 3 free points, ends where the ray does, to 1 mm of 500 m (it
    is 0.24 mm).
    """
    n = _layers
    sine = exact("1.000262") / n[0]
    xs = follow(n, [_m, _m / 2, _m], sine)
    heights = [_m, _m / 2, _m, 2 * _m]  # The top is 2 m, and each boundary after it lower.

    def time(*places):
        stops = [(_m * 0, 2 * _m), *zip(places, heights[:3], strict=True), (xs[-1], 2 * _m)]
        return light_time(stops, [n[0], n[1], n[1], n[0]])

    start = [exact(k) * xs[-1] / 5 for k in (1, 2, 3)]
    found, _ = fastest_path(time, start, xs[-1] / 8)
    return (
        len(xs) == 4
        and fermat(_tiny, _m, time, xs[:3])
        and not fermat(_tiny, _m, time, start)
        and all(abs(f - x) < exact("0.001") * _m for f, x in zip(found, xs, strict=False))
        and 400 * _m < xs[-1] < 600 * _m
    )


@theorem
def a_ray_that_never_turns_is_refused():
    """A ray that gets through to the bottom layer has no turn to follow."""
    try:
        follow(_layers, [_m, _m / 2, _m], exact("1.000240") / _layers[0])
    except ChemError:
        return True
    return False


@theorem
def waves_add_up_near_the_stationary_path_and_cancel_far_from_it():
    """A piece of mirror at 16 cm, where the paths are stationary, gives over 60 times one at 36 cm.

    The light goes from 20 cm up to 30 cm up over 40 cm, in 1 cm waves. Each piece takes 49 waves,
    so that the same number are added. 16 cm is 40 * 20 / 50, the point of equal angles.
    """
    cm = quantity("1 cm")
    near = wave_sum(cm, 20 * cm, 30 * cm, 40 * cm, 14 * cm, 18 * cm, cm / 12)
    far = wave_sum(cm, 20 * cm, 30 * cm, 40 * cm, 34 * cm, 38 * cm, cm / 12)
    return near > 60 * far


@theorem
def the_sum_of_every_path_holds_in_its_range_and_the_rule_is_silent_outside_its_own():
    """Light 25 cm up to 35 cm up, 50 cm along, in 1 cm waves: within 5% of the raw sum.

    Light 1 cm above a mirror 2 cm long is off by 9% and refused. So is light 15 cm up and 100 cm
    up over 30 cm, where the ends add too much: it is off by 5.7%. The corner 16 cm up, 20 cm up,
    30 cm along is inside, off by 3.7%. The two laws are silent for waves of 1 m in 1 mm, and speak
    for 1 mm in 1 m.
    """
    cm = quantity("1 cm")
    return (
        abs(one_path_is_enough.gap(cm, 25 * cm, 35 * cm, 50 * cm)) < exact("0.05")
        and not one_path_is_enough.applies(cm, cm, cm, 2 * cm)
        and abs(one_path_is_enough.gap(cm, cm, cm, 2 * cm)) > exact("0.05")
        and not one_path_is_enough.applies(cm, 15 * cm, 100 * cm, 30 * cm)
        and abs(one_path_is_enough.gap(cm, 15 * cm, 100 * cm, 30 * cm)) > exact("0.05")
        and one_path_is_enough.applies(cm, 16 * cm, 20 * cm, 30 * cm)
        and abs(one_path_is_enough.gap(cm, 16 * cm, 20 * cm, 30 * cm)) < exact("0.05")
        and not fermat.applies(_big, _tiny, _off_a_mirror, [_big])
        and not equal_times.applies(_big, _tiny, [_tiny, _tiny])
        and fermat.applies(_tiny, _big, _off_a_mirror, [_big])
    )


@theorem
def a_path_that_is_not_stationary_is_false_at_every_scale_and_a_wide_error_is_refused():
    """A mirror point 1 part in 1000 off the stationary one fails, from 1 mm to 1 km of room.

    The slope of the time is that of a path of one scale or another, so the test is the same for
    each. A place known only to 1 part in 1000 gives a slope too uncertain to call zero, and
    `fermat` refuses it with an error instead of passing it.
    """
    for unit in ("1 mm", "1 m", "1 km"):
        room = quantity(unit)

        def time(x, room=room):
            stops = [(room * 0, 3 * room), (x, room * 0), (8 * room, 5 * room)]
            return light_time(stops, [_air, _air])

        stop = 3 * room
        if not fermat(room / 1000, room, time, [stop]):
            return False
        if fermat(room / 1000, room, time, [stop + room / 1000]):
            return False
        try:
            fermat(room / 1000, room, time, [measured(f"3.000(1) {unit}", "illustrative-fermat")])
        except ChemError:
            continue
        return False
    return True
