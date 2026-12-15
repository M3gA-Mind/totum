"""How far away things are: from a triangle, to stars that pulse and blow up, to a growing universe.

Nobody can stretch a tape to a star. So each step rests on the one before. The yearly sway of near
stars gives their distance. That tells how bright pulsing stars really are, and they can be seen in
other galaxies. Exploding stars reach halfway across the universe, and showed in 1998 that it grows
faster and faster.
"""

from totum.units import middle

_constants = use("constants")
_counting = use("counting")
_c = _constants.speed_of_light
_curved = use("curved_spacetime")
_errors = use("errors")
_expansion = use("expansion")
_light = use("starlight")

# A parsec, about 3.26 light years, is where a star sways by one arcsecond. A
# light year is how far light goes in a year of 365.25 days.
parsec = _expansion.parsec
light_year = _c * quantity("365.25 day")


def distance_from_parallax(angle):
    """How far a star is that sways by this angle, as the Earth moves by its distance to the Sun.

    The angle is so small that it equals its tangent. At one arcsecond the star is one parsec away.
    """
    if not angle > 0:
        raise ChemError("the angle must be above zero, or the star is too far away to tell")
    return quantity("1 au") / angle


def distance_from_magnitudes(seen, real):
    """How far a lamp is that is seen with one magnitude and would have another from 10 parsecs."""
    # Five magnitudes are a factor of 100 in brightness. Light falls as the
    # distance squared, so 5 magnitudes fainter is 10 times as far.
    return 10 * parsec * exp((seen - real) * log(exact(10)) / 5)


def _line(points):
    """The straight line closest to points with errors, as its height in the middle and its slope.

    Each point is x, y, and one standard error of y. Also gives the middle, and the errors of the
    height and the slope, which know nothing of each other there.
    """
    # Each point counts by one over its error squared.
    weights = [1 / error**2 for _, _, error in points]
    total = sum(weights)

    # The weighted middles of x and of y.
    centre = sum(w * x for w, (x, _, _) in zip(weights, points, strict=True)) / total
    height = sum(w * y for w, (_, y, _) in zip(weights, points, strict=True)) / total

    # The slope by least squares, about the middle of x.
    spread = sum(w * (x - centre) ** 2 for w, (x, _, _) in zip(weights, points, strict=True))
    slope = sum(w * (x - centre) * y for w, (x, y, _) in zip(weights, points, strict=True)) / spread
    return height, slope, centre, middle(sqrt(1 / total)), middle(sqrt(1 / spread))


# Where the near pulsing stars come from.
_BENEDICT = "Benedict and others, AJ 133, 1810 (2007), tables 2 and 11"

# The period in days, the magnitudes in yellow and in near infrared light, and the yearly sway in
# thousandths of an arcsecond with its error.
_PULSING = """
    l Car   35.551341 3.732 2.557 2.01 0.20
    zeta_Gem 10.15073 3.911 3.085 2.78 0.18
    beta_Dor 9.842425 3.751 2.943 3.14 0.16
    W_Sgr    7.594904 4.667 3.862 2.28 0.20
    X_Sgr    7.012877 4.556 3.661 3.00 0.18
    Y_Sgr    5.77338  5.743 4.814 2.13 0.29
    delta_Cep 5.36627 3.960 3.204 3.66 0.15
    FF_Aql   4.470916 5.372 4.510 2.81 0.18
    T_Vul    4.435462 5.752 5.052 1.90 0.23
    RT_Aur   3.72819  5.464 4.778 2.40 0.19
""".replace("l Car", "l_Car")


def without_dust(yellow, infrared):
    """A magnitude that dust does not change. It dims yellow light more than infrared light."""
    # Dust dims and reddens together. Taking off 2.45 times the reddening,
    # yellow minus infrared, leaves the dimming out.
    return yellow - exact("2.45") * (yellow - infrared)


def pulsing_stars():
    """Ten near Cepheids, as the logarithm of their period, real magnitude, and its error.

    Only the sway has an error that matters. The periods and magnitudes are known far better.
    """
    stars = []
    for row in _PULSING.split("\n"):
        if row.strip():
            _, days, yellow, infrared, sway, error = row.split()
            days, yellow, infrared, error = (exact(x) for x in (days, yellow, infrared, error))

            # The sway in thousandths of an arcsecond, with its error in the
            # last digits.
            sway = middle(measured(f"{sway}({int(100 * error)})", _BENEDICT))
            away = 5 * log(sway / 100) / log(exact(10))  # 10 parsecs sway by 100 of the units.

            # The real magnitude: what the star would have at 10 parsecs,
            # without dust.
            real = middle(without_dust(yellow, infrared) + away)

            # An error in the sway, as a share, is 5 / ln(10) times that in
            # magnitudes.
            stars.append(
                (
                    middle(log(days) / log(exact(10))),
                    real,
                    middle(error / sway * 5 / log(exact(10))),
                )
            )
    return stars


_MATTER = middle(_expansion.matter_share)
"""The share of matter that Planck found, without its error."""


def way_of_light(redshift, matter=_MATTER, steps=32):
    """How far light has come that is stretched by this much, as that distance is today.

    The unit is the speed of light over the rate of expansion today, 14.5 billion light years. The
    light is followed home in steps. What it crossed early has grown since, so that counts for more.
    Each step stretches the light by the same factor. What the steps leave out is not in the bounds.
    With 32 it is under a part in 10,000 up to a redshift of 2, and a part in 2,000 at 20, for any
    share of matter. Light and other fast particles are left out. With the matter that there is they
    weigh less than a hundredth of it until then, and so this goes no further.
    """
    _counting.no_truth_values(steps=steps)
    if not redshift >= 0:
        raise ChemError("light that is squeezed does not tell a distance")
    if redshift > 20:
        raise ChemError("this leaves out light, and by then light itself weighed too much")
    if not 0 <= matter <= 1:
        raise ChemError(f"space is flat here, with a share of matter from 0 to 1, not {matter}")
    if steps < 1:
        raise ChemError("it takes at least one step")

    # Equal steps in the logarithm of the stretch: each one stretches light by
    # the same factor.
    step = middle(log(1 + exact(redshift)) / steps)
    way = 0

    # Each step adds d(ln a) / (a H), with a the size of the universe in its
    # middle and H the rate of growth then. Dividing by a counts what was
    # crossed early, which has grown since.
    for i in range(steps):
        now = middle(exp(-step * (i + exact("1/2"))))  # The size of the universe, if 1 is today.
        way += step / middle(now * _expansion.expansion_rate(now, 1, matter))
    return middle(way)


def _close(redshift, matter):
    """The light is stretched by at most a tenth, and the share of matter is from 0 to 1."""
    return 0 < redshift <= exact("1/10") and 0 <= matter <= 1


def _follow_the_light_home(redshift, matter):
    """Let light cross a universe that grows, step by step, and stretch what lies behind it."""
    return way_of_light(redshift, matter)


@reduction(
    of=_follow_the_light_home,
    tried=[(exact(z), exact(m)) for z, m in (("0.01", "0.315"), ("0.1", "0.315"), ("0.1", "1"))],
    within=exact("0.01"),
    when=_close,
)
def way_nearby(redshift, matter):
    """Close by, distance grows in step with redshift, but for a small share that tells of matter.

    Matter slows the growth, so the universe was growing faster, and the light had less time.
    What is left out is the next power of the redshift. It is largest for matter alone, where it is
    5/8 of the redshift squared, so 0.6% at a tenth.
    """
    return redshift * (1 - exact("3/4") * matter * redshift)


def distance_in_space(redshift):
    """How far away a galaxy is today, from how much its light is stretched."""
    return way_of_light(redshift) * _c / _expansion.hubble_constant


def distance_by_brightness(redshift):
    """How far a lamp seems if judged by its light, which is weaker and comes less often."""
    return (1 + redshift) * distance_in_space(redshift)


def distance_by_size(redshift):
    """How far a thing seems from how small it looks. It was closer when the light left."""
    return distance_in_space(redshift) / (1 + redshift)


# Where the exploding stars come from.
_PANTHEON = "Pantheon: Scolnic and others, ApJ 859, 101 (2018), file lcparam_DS17f.txt"

# 1048 exploding stars of type Ia in 40 groups: the redshift, the magnitude at its brightest, and
# its error by chance.
_EXPLODING = """
    0.0140 14.570 0.0311
    0.0194 15.228 0.0265
    0.0264 15.934 0.0231
    0.0329 16.422 0.0235
    0.0396 16.836 0.0284
    0.0475 17.235 0.0334
    0.0560 17.576 0.0321
    0.0640 17.910 0.0439
    0.0721 18.178 0.0386
    0.0811 18.554 0.0423
    0.0889 18.701 0.0364
    0.1001 19.039 0.0352
    0.1071 19.172 0.0336
    0.1195 19.371 0.0260
    0.1278 19.556 0.0263
    0.1396 19.819 0.0233
    0.1519 19.945 0.0237
    0.1635 20.064 0.0259
    0.1778 20.339 0.0197
    0.1906 20.505 0.0221
    0.2067 20.685 0.0214
    0.2216 20.861 0.0233
    0.2405 21.052 0.0222
    0.2558 21.204 0.0203
    0.2762 21.364 0.0221
    0.2972 21.579 0.0216
    0.3215 21.813 0.0214
    0.3453 21.967 0.0234
    0.3708 22.143 0.0215
    0.4049 22.380 0.0323
    0.4355 22.558 0.0254
    0.4738 22.797 0.0294
    0.5174 23.001 0.0268
    0.5742 23.300 0.0245
    0.6299 23.504 0.0310
    0.7240 23.867 0.0270
    0.8210 24.245 0.0248
    0.9511 24.641 0.0276
    1.2336 25.304 0.0563
    1.6123 25.926 0.0735
"""


def exploding_stars():
    """Exploding stars, as redshift, magnitude, and one standard error of it."""
    stars = []
    for row in _EXPLODING.split("\n"):
        if row.strip():
            redshift, seen, error = row.split()

            # Written to four decimals, with the error in the last digits.
            magnitude = middle(measured(f"{seen}0({int(10_000 * exact(error))})", _PANTHEON))
            stars.append((exact(redshift), magnitude, exact(error)))
    return stars


# The exploding stars are read once.
_stars = exploding_stars()


def misfit(matter):
    """How badly a universe with this share of matter fits the exploding stars (chi squared).

    With 40 groups, and two numbers to choose, 38 give or take 9 is a good fit. All that is assumed
    about the stars is that they are equally bright, and not how bright. What is not matter is dark
    energy, so that space is flat.
    """
    off = []
    for redshift, seen, error in _stars:
        # How far each star is by its light, in units of c / H, as a magnitude.
        far = (1 + redshift) * way_of_light(redshift, matter, 16)
        off.append((seen - middle(5 * log(far) / log(exact(10))), 1 / error**2))

    # How bright the stars really are is not assumed: the offset that fits best
    # is taken out.
    usual = sum(x * w for x, w in off) / sum(w for _, w in off)

    # Chi squared: each misfit squared, weighted by one over its error squared.
    return middle(sum(w * (x - usual) ** 2 for x, w in off))


def best_share_of_matter():
    """The share of matter that fits the exploding stars best, and its standard error by chance.

    Near its lowest point the misfit is a parabola. One standard error away, it is larger by 1.
    """
    # The misfit just below, at, and just above a guess near the answer.
    step, guess = exact("0.01"), exact("0.28")
    less, here, more = (misfit(guess + k * step) for k in (-1, 0, 1))

    # Through those three points a parabola: its lowest point, and how wide it
    # is.
    bend = less - 2 * here + more
    return guess + step * (less - more) / bend / 2, step * sqrt(2 / bend)


# Gaia's third data release (DR3) gives each star's sway in thousandths of an
# arcsecond, with the star's number in its catalogue.
sways = {
    name: measured(text, f"Gaia DR3 {number}") / 1000
    for name, text, number in (
        ("61 Cygni", "285.995(60)", "1872046609345556480"),
        ("Proxima Centauri", "768.067(50)", "5853498713190525696"),
    )
}
"""How far two near stars sway in a year, in arcseconds."""


def _same(one, other, *spreads):
    """They differ by under two standard errors of their difference."""
    return abs(middle(one) - middle(other)) < 2 * _errors.together(*spreads)


@theorem
def bessel_found_how_far_a_star_is():
    """In 1838 they saw 61 Cygni sway by 0.314 arcseconds, the first distance to another star.

    Gaia measures 0.28600(6), and 11.4 light years. Bessel was a tenth too close.
    """
    # Bessel's sway, and Gaia's.
    first = distance_from_parallax(exact("0.314") * _curved.arcsecond)
    now = distance_from_parallax(sways["61 Cygni"] * _curved.arcsecond)
    return exact("11.35") < now / light_year < exact("11.45") and (
        exact("0.90") < first / now < exact("0.92")
    )


@theorem
def the_nearest_star_is_4_and_a_quarter_light_years_away():
    """Proxima Centauri. A parsec is 3.26 light years."""
    away = distance_from_parallax(sways["Proxima Centauri"] * _curved.arcsecond) / light_year
    return exact("4.24") < away < exact("4.25") and abs(parsec / light_year - exact("3.2616")) < (
        exact("0.0001")
    )


@theorem
def stars_that_pulse_more_slowly_are_brighter():
    """Henrietta Leavitt found this in 1912. Ten times the period is 3.3(2) magnitudes more.

    Stars in the Large Magellanic Cloud, which are others, give 3.29(1) (OGLE, in Benedict and
    others, table 15).
    """
    # The slope of the magnitude against the logarithm of the period.
    _, slope, _, _, error = _line(pulsing_stars())
    cloud = measured("-3.29(1)", "OGLE, in Benedict and others (2007), table 15")
    return slope < -3 * error and _same(slope, cloud, error, exact("0.01"))


@theorem
def pulsing_stars_and_eclipses_agree_on_the_next_galaxy():
    """The Large Magellanic Cloud: 49.6(6) kiloparsecs from pairs of stars that hide each other.

    Its pulsing stars have a dustless magnitude of 12.65 at a period of ten days (OGLE, in Benedict
    and others, table 15). Ten stars near us give how bright those are, and so how far. The pairs
    need no pulsing star at all (Pietrzynski and others, Nature 567, 200, 2019). The ten stars are
    sure to 3%, so it is partly luck that the two come within a thousandth.
    """
    height, slope, centre, *errors = _line(pulsing_stars())

    # The real magnitude on the line at a period of ten days, where the log of
    # the period is 1.
    real = middle(height + slope * (1 - centre))

    # The magnitude that the Cloud's pulsing stars are seen with at ten days.
    seen = middle(measured("12.65(1)", "OGLE, in Benedict and others (2007), table 15"))
    away = distance_from_magnitudes(seen, real) / (1000 * parsec)
    pairs = measured("49.59(55)", "Pietrzynski and others (2019)")

    # An error in magnitudes is a share of the distance, by this factor.
    unsure = _errors.together(errors[0], errors[1] * (1 - centre), exact("0.01"))
    share = unsure * log(exact(10)) / 5
    return share < exact("0.03") and _same(away, pairs, middle(away * share), exact("0.55"))


@theorem
def the_universe_grows_faster_and_faster():
    """If it were full of matter alone, far exploding stars would look brighter than they do.

    With 0.284 of matter the misfit is 50, and for 38 give or take 9 that is a fair fit. With matter
    alone it is 1470. A rise of 25 would already be five standard errors.

    Scolnic and others found 0.284(12) from the same stars, counting errors by chance alone, as
    here. So this says that the sum is done right, and is not a second measurement.
    """
    best, error = best_share_of_matter()
    least = misfit(best)
    return (
        abs(best - exact("0.284")) < error
        and abs(error - exact("0.012")) < exact("0.001")
        and least < 38 + 2 * sqrt(exact(2 * 38))
        and misfit(exact(1)) > least + 25
    )


@theorem
def it_began_to_speed_up_six_billion_years_ago():
    """Matter thins out and dark energy does not. Once it has half the weight of matter, it wins."""
    # The growth speeds up once dark energy weighs half as much as matter, which
    # thins as 1 / a^3.
    matter = _MATTER
    turned = exp(log(matter / (2 * (1 - matter))) / 3)

    def pace(size):
        """How fast a far point moves away: the size times the rate."""
        return size * _expansion.expansion_rate(size, 1, matter)

    # The time from then until now.
    ago = _expansion.age(1, matter=matter) - _expansion.age(middle(turned), matter=matter)

    # The pace is least at that size: it slowed before and has sped up since.
    least = middle(turned)
    return pace(least * exact("0.9")) > pace(least) < pace(least * exact("1.1")) and quantity(
        "5.5e9 yr"
    ) < middle(ago) < quantity("6.7e9 yr")


@theorem
def very_far_galaxies_look_larger_again():
    """Beyond a redshift of about 1.6, things were so close when light left that they look big."""
    # The distance by size, at three redshifts. Where it peaks, things look
    # smallest.
    looks = [way_of_light(exact(z)) / (1 + exact(z)) for z in ("1", "1.6", "3")]
    return looks[0] < looks[1] > looks[2]


@theorem
def with_matter_alone_the_way_of_light_is_known_exactly():
    """It is then 2 - 2 / sqrt(1 + z), which is 1 at a redshift of 3 (Einstein and de Sitter)."""
    return abs(way_of_light(exact(3), exact(1)) - 1) < exact("0.0005")


@theorem
def far_away_the_simple_rule_fails():
    """With matter alone it says less than half of the true distance at a redshift of 1.

    With the matter that there is, it happens to come out right there, and is a tenth off at 2.
    """
    # The simple rule over the true way of light: at a redshift of 1 with matter
    # alone, and at 2 with the matter that there is.
    far, alone, real = exact(1), exact(1), _MATTER
    half = far * (1 - exact("3/4") * alone * far) / way_of_light(far, alone)
    tenth = 2 * (1 - exact("3/4") * real * 2) / way_of_light(exact(2), real)
    return (
        not way_nearby.applies(far, real)
        and half < exact("0.5")
        and (exact("0.85") < tenth < exact("0.95"))
    )
