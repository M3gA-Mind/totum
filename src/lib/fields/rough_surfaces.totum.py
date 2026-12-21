"""Rough surfaces: why matte walls look equally bright from all sides, and dark ground polarizes.

A matte patch sends light along a slant in proportion to the cosine of the angle from its normal,
and looks smaller by that same cosine, so it is equally bright from every side (Lambert). Dark
rough ground polarizes its reflected light more than bright ground does, in inverse proportion to
its albedo (Umov), because light that bounces once off a grain stays polarized and light that
wanders between grains does not. Photons counted at a hole and thrown at grains test both, and
the Moon and asteroids are measured against them. At 600 nm two sites in Palus Somnii agree
with Umov to 1.9%, while Proclus and Mare Tranquillitatis differ by 26.6% and are outside its
range. Polarization on the Moon falls more steeply than inverse albedo. The asteroid slope
law also has a check on Ivar, whose albedo was found separately from its polarization.
"""

from fractions import Fraction as _F
from functools import cache as _cache

from totum import *
from totum.numbers.units import middle

use("sources")

_optics = use("optics")
_polarization = use("polarization")
_errors = use("errors")
_calculus = use("calculus")

_QUANTITY = type(quantity("1 m"))
_NO_UNIT = (quantity("1 m") / quantity("1 m")).dimension


def _is_plain(x):
    """Whether `x` is a plain number: a whole number, a fraction, or a quantity with no unit."""
    if isinstance(x, bool):
        return False
    if isinstance(x, _QUANTITY):
        return x.dimension == _NO_UNIT
    return isinstance(x, int | _F) or type(x).__name__ == "_Pi"


def _plain(x, what):
    """Refuse anything but a plain number: text, None, True, floats, and numbers with a unit."""
    if not _is_plain(x):
        raise ChemError(f'{what} must be a plain number, such as exact("1/2"), and not {x!r}')


def _share(x, what):
    """Refuse anything but a plain number from 0 to 1."""
    _plain(x, what)
    if not 0 <= x <= 1:
        raise ChemError(f"{what} is a share, from 0 to 1, and not {x}")


# ----- Lambert: light out of a hole in a box -----

_HOLE = _F(203, 4)  # how wide the hole is, in units of the gaps between photons
_REACH = 1000  # photons that can arrive within this many gaps of travel are counted
_STAGGER = _F(233, 377)  # shifts each row of photons by a golden share, so no row lines up


def _in_front(angle):
    """The angle is less than a quarter turn from the normal, so the patch can be seen at all."""
    return abs(angle) < pi / 2


def _ceil_fraction(value):
    """The least whole number above an exact fraction or integer."""
    if not isinstance(value, int | _F):
        raise TypeError(f"must be real number, not {type(value).__name__}")
    return -((-value.numerator) // value.denominator)


def _arriving(slope):
    """Count photons that reach a hole in the floor within a set path, all moving the same way.

    The floor is the line z = 0. The hole is `_HOLE` wide, from x = 0. Photons sit in rows one gap
    apart, and each row's photons are one gap apart, shifted by a golden share per row so that no
    row lines up with the hole. All move down and sideways, the sideways travel being `slope` times
    the downward travel. Only photons whose straight path to the floor is at most `_REACH` are kept.
    """
    found, row = 0, 0
    while True:
        height = row + _F(1, 2)
        if height**2 * (1 + slope**2) > _REACH**2:
            return found
        shift = (row * _STAGGER) % 1
        found += _ceil_fraction(_HOLE - slope * height - shift) - _ceil_fraction(
            -slope * height - shift
        )
        row += 1


def _hole_by_counting(slope):
    """Photons leave a hole in a box that is full of light going every way, equally.

    So the photons that go one way at a time are all alike: only their number reaching the hole
    differs. This counts those going down and sideways by `slope` per unit down, and divides by
    those going straight out. It uses no sine or cosine: the direction is the slope itself.

    Where the cosine comes from: every photon moves at one speed, so those that arrive within a set
    time lie within a set path of the floor. The rows of them that lie within that path are fewer
    along a slant, by the cosine of its angle, since a row at height h is `h` times the root of
    1 + slope^2 away. Each row sends the same number through the hole, so the count follows.
    """
    return _arriving(slope) / _arriving(0)


def _countable(slope):
    """The sideways travel is at most 6 times the downward one, which is within 80.6 degrees.

    Nearer the edge than that, fewer than a hundred photons arrive, and counting them is coarse.
    """
    return _is_plain(slope) and abs(slope) <= 6


@reduction(
    of=_hole_by_counting,
    when=_countable,
    tried=[exact("1/4"), exact(1), exact(3)],
    within=exact("0.01"),
)
def share_sent_along(slope):
    """A patch sends light along a slant in proportion to the cosine of the angle from its normal.

    The slant is given by its slope, the sideways run over the downward run, so its angle is
    the arctangent of it.

    Approximate: the count of photons is whole, so it is off by up to 0.35% of the answer, over
    slopes from -6 to 6 in steps of a tenth.
    """
    return cos(_calculus.arctangent(slope))


def _seen_at(share, angle):
    """The angle is less than a quarter turn from the normal, so the patch can be seen at all."""
    return _is_plain(share) and _is_plain(angle) and _in_front(angle)


@law(
    when=_seen_at,
    source=(
        "Wikipedia, Lambert's cosine law, https://en.wikipedia.org/wiki/Lambert%27s_cosine_law"
    ),
)
def lambert_cosine(share, angle):
    """A matte patch sends along a slant the cosine of its angle from the normal (Lambert).

    Approximate: it holds to 1% of the cosine. That is the size of the steps of the count of
    photons that tests it, which has 1000 rows of them. It is exact for the opening of a box of
    light, and it only holds roughly for a real matte wall.
    """
    return abs(share - cos(angle)) <= cos(angle) / 100


def _rings_by_counting(rings):
    """Add up what leaves a hole in a box, over rings of equal solid angle.

    Ring k holds the directions whose cosine lies in a band of width 1 / rings, and its solid angle
    is 2 pi / rings (a band of that width on a sphere has an area of 2 pi times its width, which
    is geometry and does not say how bright a direction is). Each ring is counted at the middle
    of its band, by the photons that reach the hole along it, with no weight put in by hand. The
    answer is all the photons that leave, in units of those per solid angle going straight out.
    """
    total = _F(0)
    for k in range(rings):
        cosine = _F(2 * k + 1, 2 * rings)
        slope = middle(sqrt(1 - exact(cosine) ** 2) / exact(cosine)).value
        total += _arriving(slope) / _arriving(0)
    return 2 * pi * total / rings


def _a_few_rings(rings):
    """There are at least 4 rings, a whole number of them."""
    return isinstance(rings, int) and not isinstance(rings, bool) and rings >= 4


@reduction(of=_rings_by_counting, when=_a_few_rings, tried=[8, 12, 20], within=exact("0.01"))
def exitance_over_straight_on(rings):
    """Everything that leaves is pi times what leaves per solid angle straight out."""
    return pi


def _a_matte_patch(exitance, radiance):
    """The exitance and the radiance are numbers or quantities with the same unit, and the
    radiance is not below zero.
    """
    if any(
        isinstance(x, bool) or not isinstance(x, int | _F | _QUANTITY) for x in (exitance, radiance)
    ):
        return False
    if isinstance(exitance, _QUANTITY) != isinstance(radiance, _QUANTITY):
        return False
    if isinstance(exitance, _QUANTITY) and exitance.dimension != radiance.dimension:
        return False
    return radiance >= 0 * radiance


@law(when=_a_matte_patch)
def lambert_total(exitance, radiance):
    """All the light that leaves a matte patch, per area, is pi times its radiance (Lambert).

    Approximate: to 1%, which is how well adding over rings of directions can be done by counting.
    """
    return abs(exitance - pi * radiance) <= pi * radiance / 100


def ball_phase(angle):
    """How bright a ball of matte ground looks, against full, when the Sun is `angle` behind it.

    Zero is full, and a quarter turn is half lit. A matte ball gives
    (sin angle + (pi - angle) cos angle) / pi. The angle is from 0 to a half turn.
    """
    _plain(angle, "the angle")
    if not 0 <= angle <= pi:
        raise ChemError(
            "the angle behind the ball is from 0 (full) to pi (new): it is " + str(angle)
        )
    return (sin(angle) + (pi - angle) * cos(angle)) / pi


def _a_matte_ball(geometric, bond):
    """The geometric albedo and the Bond albedo are plain numbers, and not below zero."""
    return all(_is_plain(x) and x >= 0 for x in (geometric, bond))


@law(when=_a_matte_ball)
def lambert_ball(geometric, bond):
    """A matte ball's geometric albedo is 2/3 of its Bond albedo.

    The geometric albedo is the brightness at full against a flat matte disc; the Bond albedo is the
    share of all sunlight that the ball sends away.
    """
    return agrees(geometric, 2 * bond / 3)


# ----- Umov: grains and polarization -----

# NASA Moon Fact Sheet, https://nssdc.gsfc.nasa.gov/planetary/factsheet/moonfact.html, rows "Bond
# albedo" 0.11 and "Geometric albedo" 0.12. They are given to two digits, so each carries one unit
# in the third.
moon_bond = measured("0.110(2)", "nasa-moon-fact-sheet")
moon_geometric = measured("0.120(2)", "nasa-moon-fact-sheet")
# Russell, Astrophysical Journal 43, 103 (1916), "The Stellar Magnitudes of the Sun, Moon, and
# Planets": "the full moon is 8.7 times as bright as the half moon at the first quarter". The
# paper gives no error for it, so it carries one unit in its last digit.
# Russell 1916, ApJ 43, 103, section on the moon
moon_full_over_quarter = measured("8.7(1)", "russell-1916")


def _bouncing(first, absorb, leave, p1):
    """The chances are above 0 and below 1; at least 1/30 bounce off the top; each bounce inside
    ends the walk with a chance of at least 1/4; and the first touch polarizes by a share up to 1.

    That keeps 1300 or more photons bouncing once, and the walks short.
    """
    if not all(_is_plain(x) for x in (first, absorb, leave, p1)):
        return False
    return (
        all(0 < x < 1 for x in (first, absorb, leave))
        and first >= exact("1/30")
        and absorb + (1 - absorb) * leave >= exact("1/4")
        and 0 < p1 <= 1
    )


_PHOTONS = 40000  # the least first touch, 1/30, then still gives 1300 that bounce once


def _stream(chances, seed):
    """Dice rolls, without end: each batch has its own seed."""
    while True:
        yield from sample(chances, 4096, seed)
        seed += 1


@_cache
def _photons_in_grains(first, absorb, leave, seed, /):
    """Throw photons at ground of grains, and count those that come out, and how.

    Each photon meets a grain. With chance `first` it bounces off the surface and goes. Else it goes
    in, and at each bounce inside it is absorbed with chance `absorb`, leaves with chance `leave`
    if not absorbed, and otherwise bounces again. Returns the photons thrown, the photons that left,
    and those of them that left at first touch. The dice have the seed.
    """
    touches = sample({"off": first, "in": 1 - first}, _PHOTONS, seed)
    bounces = _stream(
        {
            "absorbed": absorb,
            "leaves": (1 - absorb) * leave,
            "again": (1 - absorb) * (1 - leave),
        },
        seed + 1000,
    )
    left, off_the_top = 0, 0
    for touch in touches:
        if touch == "off":
            left, off_the_top = left + 1, off_the_top + 1
            continue
        for bounce in bounces:
            if bounce == "absorbed":
                break
            if bounce == "leaves":
                left += 1
                break
    return _PHOTONS, left, off_the_top


def _polarized_by_dice(first, absorb, leave, p1, seed=1):
    """The share of the light that comes out polarized, found by throwing photons at grains.

    The Stokes numbers of light that does not interfere add up photon by photon. A photon that
    left at first touch carries a polarization `p1`. One that went in and out between grains has
    had its scattering plane turned at every bounce, so it carries 0 on average. The share
    polarized is their sum over the number that left. Dice make this exact only to about 1 in the
    square root of the number that left at first touch.
    """
    _, left, off_the_top = _photons_in_grains(first, absorb, leave, seed)
    return p1 * off_the_top / left


def _albedo_by_dice(first, absorb, leave, seed=1):
    """The share of the photons that come out, found by throwing them."""
    thrown, left, _ = _photons_in_grains(first, absorb, leave, seed)
    return left / thrown


def albedo(first, absorb, leave):
    """The share of light that comes back out of ground of grains.

    A share `first` is thrown back at first touch. The rest goes in, and at each bounce between
    grains it is absorbed with chance `absorb`, or else leaves with chance `leave`. Adding over
    every number of bounces is a geometric sum, in which `absorb + (1 - absorb) * leave` ends it.
    """
    for x, what in ((first, "first"), (absorb, "absorb"), (leave, "leave")):
        _share(x, f"the chance `{what}`")
    if absorb + (1 - absorb) * leave == 0:
        raise ChemError(
            "light must be able to leave or be absorbed: `absorb` or `leave` is above 0"
        )
    diffuse = (1 - first) * (1 - absorb) * leave / (absorb + (1 - absorb) * leave)
    return first + diffuse


@reduction(
    of=_polarized_by_dice,
    when=_bouncing,
    tried=[
        (exact("49/1250"), exact("1/4"), exact("1/3"), exact(1)),
        (exact("49/1250"), exact("3/4"), exact("1/3"), exact("1/2")),
        (exact("1/10"), exact("1/10"), exact("1/2"), exact("4/5")),
    ],
    within=exact("0.05"),
)
def polarized_share(first, absorb, leave, p1):
    """Light that comes out of grains is polarized by p1 times the share that bounced once (Umov).

    Approximate: the dice give it to about 1 in the square root of the photons that bounced once,
    which is 3% or less with 1300 or more of them, and it was within 2.5% on a grid of cases at the
    edges of its range. Real
    grains also scatter at the first touch with a polarization that changes with the angle, and
    `p1` is that for one angle.
    """
    return p1 * first / albedo(first, absorb, leave)


def _same_ground(polarization_a, albedo_a, polarization_b, albedo_b):
    """The albedos are within a quarter, and all four numbers are above 0 and at most 1."""
    shares = (polarization_a, albedo_a, polarization_b, albedo_b)
    if not all(_is_plain(x) for x in shares) or not all(0 < x <= 1 for x in shares):
        return False
    return max(albedo_a, albedo_b) <= exact("5/4") * min(albedo_a, albedo_b)


@law(
    when=_same_ground,
    source=(
        "Wikipedia, Umov effect, https://en.wikipedia.org/wiki/Umov_effect, citing N. "
        "Umov, Phys. Z. 6, 674 (1905)"
    ),
)
def umov(polarization_a, albedo_a, polarization_b, albedo_b):
    """On ground of one kind, with albedos within a quarter, polarization times albedo is the same.

    Approximate: the two products agree to 10% of their mean. Umov's law has the polarization go as
    the albedo to the power -1, which is exact in the model of grains below, but
    only for ground that differs in colour alone (same first touch and grain size). On the Moon it
    goes as the albedo to the power -1.36 (Dollfus 1998, from returned samples, as quoted by Bhatt
    et al. 2023). Then the products of two sites with albedos 5/4 apart differ by 8% of their mean,
    inside what is allowed here, and at 4/3 apart by 10.3%, outside it. So the law is held to
    albedos within a quarter of each other, which a Moon of a wide range of albedos is not: across a
    factor of 2 the product moves by 28%. The dice that test the model give a product to about 3%.
    """
    one, other = polarization_a * albedo_a, polarization_b * albedo_b
    return abs(one - other) <= (one + other) / 20


# Cellino et al., arXiv:1506.00554 (MNRAS 451, 3473, 2015), Table 1, first row: log(pV) =
# C1 log(h) + C2 for all 15 calibration asteroids, h in per cent per degree. The paper gives the
# uncertainties of the fit, one standard deviation each; the correlation between C1 and C2 is not
# given, so the bounds here are for the worst case.
# Cellino et al. 2015, arXiv:1506.00554, Table 1 (C1, C2), Table 2 (h), Table 3 (albedo)
_C1, _C2 = measured("-1.111(31)", "cellino-2015"), measured("-1.781(25)", "cellino-2015")
# Table 3 of the same paper gives, for those 15, the albedo of Shevchenko and Tedesco (2006)
# against that of the line, and their ratio runs from 0.61 (Pallas) to 1.40. The albedo is then
# between 1 / 1.40 = 0.71 and 1 / 0.61 = 1.64 times the line's, so the line is good to a factor of
# 1.65. This is the spread seen in the data that the line was fitted to, and nothing narrower.
_MISS = exact("33/20")


def _calibrated(albedo, slope):
    """The slope is from 0.04 to 0.31 per cent per degree, as for the asteroids it was fitted to.

    Its middle value is used, as the range is about where the line was fitted.
    """
    if not (_is_plain(albedo) and _is_plain(slope)):
        return False
    return albedo > 0 * albedo and exact("0.04") <= middle(slope) <= exact("0.31")


def line_albedo(slope):
    """The albedo that the line of Cellino et al. gives for a polarimetric slope.

    It is 10^C2 times the slope to the power C1, the slope in per cent per degree, taken at the
    middle values of C1, C2, and the slope. The errors of those three are not carried here: the
    law below gives the line a factor of 1.65 that was seen in data with all such errors in it.
    It is the line of the fit, from 0.04 to 0.31 per cent per degree, and is not checked outside.
    """
    _plain(slope, "the slope")
    if slope <= 0 * slope:
        raise ChemError("the polarimetric slope must be above zero, in per cent per degree")
    return exp(middle(_C2) * log(10) + middle(_C1) * log(middle(slope)))


@law(
    when=_calibrated,
    fitted_on=(
        "The polarimetric slope and geometric albedo of 15 asteroids, Cellino et al. "
        "2015 (arXiv:1506.00554, MNRAS 451, 3473), Tables 1 and 3"
    ),
)
def slope_albedo(albedo, slope):
    """An asteroid's geometric albedo is 10^C2 times its polarimetric slope to the power C1.

    The slope h is that of the polarization against the phase angle, at the angle where it
    changes sign, in per cent per degree. C1 = -1.111(31), C2 = -1.781(25) (Cellino 2015). This is
    the asteroid form of Umov's law. Approximate: to a factor of 1.65 either way. That is the
    spread of the 15 asteroids that the line was fitted to (Table 3 of the paper: their albedos
    from the line are 0.61 to 1.40 times the published ones), and Pallas is the outlier at 0.61.
    """
    # The albedo lies between line / _MISS and line * _MISS: a factor with that bound.
    factor = _errors.bound((_MISS + 1 / _MISS) / 2, (_MISS - 1 / _MISS) / 6)
    return agrees(line_albedo(slope) * factor, albedo, within=exact(1))


# ----- Theorems -----


@theorem
def a_hole_in_a_box_shines_as_the_cosine():
    """Photons counted at a slant leave a hole as its cosine: at 14, 45, and 72 degrees, within 1%.

    A wrong law fails: the cosine squared, and no cosine at all, do not agree with the count. So
    does an angle past a quarter turn, which the range refuses.
    """
    slopes = [exact("1/4"), exact(1), exact(3)]
    angles = [_calculus.arctangent(t) for t in slopes]
    counted = [_hole_by_counting(t) for t in slopes]
    return (
        all(lambert_cosine(c, a) for c, a in zip(counted, angles, strict=True))
        and not any(lambert_cosine(c**2, a) for c, a in zip(counted, angles, strict=True))
        and not lambert_cosine(exact(1), angles[1])
        and not lambert_cosine.applies(exact("0.5"), exact(2))
        and share_sent_along.gap(exact("1/2")) < exact("0.01")
        and not share_sent_along.applies(exact(7))  # too few photons arrive to count
    )


@theorem
def everything_out_of_the_hole_is_pi_times_what_goes_straight_out():
    """Adding over 12 rings of directions gives pi to within 1%, and not 2 pi or pi / 2."""
    ratio = _rings_by_counting(12)
    radiance = quantity("1 W m^-2")
    return (
        lambert_total(ratio * radiance, radiance)
        and not lambert_total(2 * ratio * radiance, radiance)
        and not lambert_total(ratio * radiance / 2, radiance)
        and exitance_over_straight_on.gap(12) < exact("0.01")
        and not exitance_over_straight_on.applies(3)  # too few rings to add up
    )


@theorem
def a_matte_patch_has_a_radiance_and_a_matte_ball_has_albedos():
    """A radiance below zero, a mixed unit, and a text for an albedo are refused, not false."""
    watts = quantity("1 W m^-2")
    return (
        lambert_total.applies(pi * watts, watts)
        and not lambert_total.applies(-pi * watts, -watts)
        and not lambert_total.applies(pi * watts, quantity("1 W"))
        and not lambert_total.applies(pi, watts)
        and not lambert_total.applies("1", 1)
        and lambert_ball.applies(exact("2/3"), exact(1))
        and not lambert_ball.applies(exact("-2/3"), exact(-1))
        and not lambert_ball.applies(quantity("1 m"), exact(1))
    )


@theorem
def the_moon_is_far_from_matte_at_the_quarter():
    """Russell found full 8.7(3) times first quarter. A matte ball gives pi (full over 1/pi)."""
    matte = 1 / ball_phase(pi / 2)
    return (
        agrees(ball_phase(exact(0)), 1)
        and agrees(matte, pi)
        and not agrees(moon_full_over_quarter, matte)
    )


@theorem
def the_moon_is_not_matte_in_its_albedos():
    """The Moon's geometric albedo is 0.12 and its Bond albedo 0.11, but a matte ball has 2/3.

    For a matte ball the phase integral q, which is twice the area under the brightness times
    sin(angle) from full to new, is 3/2. The Bond albedo is q times the geometric one (Cellino 2015,
    introduction), so the geometric albedo is 2/3 of the Bond albedo.
    """
    sine, cosine = _calculus.sine, _calculus.cosine

    def brightness(a):
        return (sine(a) + (pi - a) * cosine(a)) / pi

    q = 2 * _calculus.integral(lambda a: brightness(a) * sine(a), exact(0), pi)
    bond = exact("0.12")
    return (
        agrees(q, exact("3/2"))
        and lambert_ball(bond / q, bond)
        and not lambert_ball(moon_geometric, moon_bond)
    )


@theorem
def a_surface_of_index_4_3_at_brewster_throws_back_4_percent_fully_polarized():
    """At the angle where tan = 4/3, a surface of index 4/3 (water) throws back
    (49/625 + 0) / 2 = 49/1250, all of one kind.

    That is the `first` and `p1` of the grains below. At right angles to the surface it is 1/49.
    """
    across, within = _polarization.reflected(exact(1), exact("4/3"), exact("3/5"), exact("4/5"))
    return (
        (across + within) / 2 == exact("49/1250")
        and (across - within) / (across + within) == 1
        and _optics.reflected_share(exact(1), exact("4/3")) == exact("1/49")
    )


@theorem
def dark_grains_polarize_more_and_the_product_stays_put():
    """Throw 40000 photons at grains that bounce 49/1250 off the top, with new dice each time.

    Dark grains (absorbing 3/4 per bounce) send back 0.13 of the light, polarized 0.30. Pale ones
    (absorbing 1/4) send back 0.52, polarized 0.075. Their products agree to 10%, though the
    law does not apply to albedos that far apart (it is held to a quarter), so the plain
    difference is taken. Two pale grounds with albedos 0.52 and 0.46 are within the range of the
    law, and it holds. Ground whose first touch is 8 times stronger (absorbing 1/2, the albedo near
    0.49) polarizes far more at nearly the same albedo, and the law refuses it.
    """
    first, leave = exact("49/1250"), exact("1/3")

    def ground(first, absorb, seed):
        return (
            _polarized_by_dice(first, absorb, leave, exact(1), seed),
            _albedo_by_dice(first, absorb, leave, seed),
        )

    dark, pale = ground(first, exact("3/4"), 11), ground(first, exact("1/4"), 22)
    paler = ground(first, exact("3/10"), 44)
    stronger = ground(8 * first, exact("1/2"), 33)
    far_apart = (
        abs(dark[0] * dark[1] - pale[0] * pale[1]) <= (dark[0] * dark[1] + pale[0] * pale[1]) / 20
    )
    return (
        dark[1] < pale[1] / 2
        and dark[0] > 2 * pale[0]
        and far_apart
        and not umov.applies(*dark, *pale)
        and umov(*pale, *paler)
        and not umov(*pale, *stronger)
        and not umov.applies(exact("1/2"), exact(2), exact("1/2"), exact("1/2"))
        # too few of 40000 photons bounce once to say how polarized they are
        and not polarized_share.applies(exact("1/100"), exact("1/4"), leave, exact(1))
    )


@theorem
def polarization_is_the_first_touch_share_over_the_albedo_for_every_ground():
    """With P = p1 s / (s + d), brighter ground (larger d) polarizes less, and P (s + d) is p1 s.

    Here s is the share that bounced once and d the share that wandered. This is proved for every
    s, d, and p1 above zero, not tried.
    """
    s, d1, d2 = (unknown(name, "", above=0) for name in ("s", "d1", "d2"))
    p1 = unknown("p1", "", above=0)
    with given(d1 < d2):
        return show(p1 * s / (s + d1) > p1 * s / (s + d2)) and show(
            p1 * s / (s + d1) * (s + d1) == p1 * s
        )


@theorem
def lunar_sites_show_where_the_inverse_albedo_rule_breaks():
    """At 600 nm, the Umov products differ by 1.9% in Palus Somnii and 26.6% across terrains.

    Dollfus and Bowell (1971), Table 4, give normal albedo and maximum linear polarization.
    Albedo comes from photometry (their Appendix), and the maximum comes from phase-polarimetry.
    They use the paired readings to fit their own relation, with log A against log P of slope
    -0.724 (Eq. 6), or P proportional to A to the power -1.38. The readings themselves do not
    use that fit or Umov's inverse-albedo formula. The comparisons use the printed central
    values, since Table 4 gives no per-row errors.

    Two spots in Palus Somnii (D 14 and D 26) differ in albedo by a factor of 1.16. From dark
    Mare Tranquillitatis (D 4) to bright Proclus (D 28), albedo rises by 2.81 while maximum
    polarization falls by 3.68, a two-point exponent of about -1.26. Proclus would polarize
    by 4.84% under the inverse rule anchored at the mare, versus the observed 3.70%.
    """
    sites = (
        ("0.061(0)", "0.117(0)"),  # D 14, Palus Somnii
        ("0.072(0)", "0.101(0)"),  # D 26, Palus Somnii
        ("0.136(0)", "0.064(0)"),  # D 4, Mare Tranquillitatis
        ("0.037(0)", "0.180(0)"),  # D 28, Proclus
    )
    a, b, mare, crater = (
        tuple(measured(text, "dollfus-bowell-1971") for text in row) for row in sites
    )
    close_a, close_b, dark, bright = (polar * albedo for polar, albedo in (a, b, mare, crater))
    near_miss = 2 * abs(close_a - close_b) / (close_a + close_b)
    far_miss = 2 * (dark - bright) / (dark + bright)
    return (
        umov(*a, *b)
        and exact("0.018") < near_miss < exact("0.019")
        and not umov.applies(*mare, *crater)
        and exact("0.266") < far_miss < exact("0.267")
    )


def _measured_asteroids():
    """(h, albedo of the line, albedo of Shevchenko and Tedesco) for the 15 asteroids of the fit.

    All from Cellino 2015: Table 2 for h, Table 3 for the other two, with the errors it gives (one
    standard deviation each). Vesta (4) has the 0.35(2) that they take from the Dawn size.
    """
    rows = {
        1: ("0.2549(41)", "0.076(6)", "0.094(6)"),
        2: ("0.2223(15)", "0.088(7)", "0.145(9)"),
        3: ("0.1029(39)", "0.207(21)", "0.187(6)"),
        4: ("0.0691(12)", "0.322(33)", "0.350(20)"),
        8: ("0.1067(16)", "0.199(18)", "0.197(12)"),
        39: ("0.0745(93)", "0.297(51)", "0.246(15)"),
        51: ("0.2713(40)", "0.071(5)", "0.097(6)"),
        64: ("0.0434(43)", "0.540(85)", "0.474(47)"),
        85: ("0.2648(71)", "0.072(6)", "0.054(3)"),
        105: ("0.2872(32)", "0.066(5)", "0.047(5)"),
        124: ("0.0745(41)", "0.297(34)", "0.240(36)"),
        129: ("0.0953(77)", "0.226(29)", "0.183(18)"),
        230: ("0.1045(47)", "0.204(21)", "0.192(19)"),
        324: ("0.2890(46)", "0.066(5)", "0.051(3)"),
        704: ("0.3074(54)", "0.061(4)", "0.057(2)"),
    }
    return {n: tuple(measured(text, "cellino-2015") for text in texts) for n, texts in rows.items()}


@theorem
def the_line_gives_the_albedos_that_cellino_lists_for_the_slopes():
    """For 15 asteroids, the line of C1 and C2 gives the albedo of the paper's own column pV(h).

    This checks that the law is the one they published. It is not a test against nature: the
    column was made from this line. A line twice as high agrees with none of them.
    """
    rocks = _measured_asteroids()
    one = exact(1)

    return all(
        agrees(line_albedo(h), line, within=one) for h, line, _ in rocks.values()
    ) and not any(agrees(2 * line_albedo(h), line, within=one) for h, line, _ in rocks.values())


@theorem
def the_line_is_good_to_a_factor_of_1_65_for_the_asteroids_it_was_fitted_to():
    """The 15 albedos of Shevchenko and Tedesco lie within 1.65 of the line, Pallas at the edge.

    All 15 were fitted, so this describes how well the line fits them and is no independent test.
    Cellino et al. list no other asteroid that has both a slope h and an albedo that does not come
    from the line itself (the larger set of their second paper has albedos made from polarization).
    The line fails for a Vesta twice as bright, and is not used outside the slopes fitted.
    """
    rocks = _measured_asteroids()
    pallas_h, _, pallas_albedo = rocks[2]
    vesta_h, _, vesta_albedo = rocks[4]
    return (
        all(slope_albedo(albedo, h) for h, _, albedo in rocks.values())
        and not agrees(line_albedo(pallas_h), pallas_albedo)
        and not slope_albedo(vesta_albedo * 2, vesta_h)
        and not slope_albedo.applies(exact("0.3"), exact("0.01"))
        and not slope_albedo.applies(exact("0.3"), exact("0.9"))
    )


@theorem
def ivars_albedo_checks_the_line_outside_its_calibration_set():
    """For 1627 Ivar, Cellino's line gives 0.246, about 0.044 below the photometric albedo.

    Selmi et al. (2025), section 4.1, fit the inversion slope 0.088(3) percent per degree to
    polarization measurements, with an inversion-angle prior following Cellino et al. (2016).
    Their photometric albedo 0.29(3), from Table 4, uses ATLAS brightness and a radar/lightcurve
    diameter, independently of the slope-albedo formula. The paper also applies Cellino's line
    to that slope, but that polarimetric albedo would be circular as a check. Here the line's
    miss against the photometric central value is 15%, within the law's factor of 1.65.
    """
    slope = measured("0.088(3)", "selmi-2025")
    albedo = measured("0.29(3)", "selmi-2025")
    miss = middle(albedo) - line_albedo(slope)
    return (
        1627 not in _measured_asteroids()
        and slope_albedo(albedo, slope)
        and exact("0.043") < miss < exact("0.045")
    )
