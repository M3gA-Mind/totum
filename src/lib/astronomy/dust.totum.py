"""Dust between the stars: how much of a star's light it takes, and how much redder it leaves it.

Grains of dust, one in about a hundred million atoms of gas, stand in the way of starlight. Each
slab of them takes the same share (`attenuation`), so a lamp seen through dust is fainter by a
number of magnitudes, its extinction `A`. Blue light is taken more than yellow, so the star also
looks redder: its colour excess `E(B-V)` is above zero. Both matter for a distance. A star
that is dimmed and not corrected looks further away than it is, by 10 to the `A / 5`.

Three things are here. The dust follows the gas: the extinction of a line of sight is its
hydrogen column over a number that was measured. The extinction at one colour, over that at
another, is the mean curve of Cardelli, Clayton and Mathis, with one parameter `R_V = A_V / E(B-V)`,
for light from 0.303 to 0.909 micrometres. And the distance of a lamp is read with the extinction
taken off.

This program does not work out grains. The curve and the gas per dust are read from stars, and the
theorems say where they agree with later measurements and where they do not (the infrared of the
curve of 1989 is 20% to 50% too high, so it is refused).
"""

from totum.numbers.units import middle

use("sources")

_attenuation = use("attenuation")
_distances = use("distances")
_light = use("starlight")

_BOHLIN = "Bohlin, Savage and Drake, ApJ 224, 132 (1978), table 2 and section III"
_CCM = "Cardelli, Clayton and Mathis, ApJ 345, 245 (1989), equations 2 and 3, and table 3"
# Wang and Chen, ApJ 877, 116 (2019), table 3

standard_r_v = exact("3.1")
"""A_V / E(B-V) of the diffuse gas, the value that Cardelli, Clayton and Mathis call standard."""

hydrogen_per_reddening = measured("5.80(35)e21 cm^-2", "bohlin-savage-drake-1978")
"""Hydrogen atoms (and molecules as two) per magnitude of E(B-V), from Lyman alpha absorption in
75 stars, with the 6% that Bohlin and others give for the error of the mean."""

hydrogen_per_extinction = hydrogen_per_reddening / standard_r_v
"""The same per magnitude of A_V, 1.87e21 cm^-2, for R_V = 3.1."""


def _refuse_negative(value, what):
    """Refuse a quantity that is below zero."""
    if not value >= 0 * value:
        raise ChemError(f"{what} cannot be below zero, not {value}")


def _thin_column(extinction, column):
    """The column is above zero and at most 3e21 cm^-2, so E(B-V) is at most 0.5."""
    return quantity("0 cm^-2") < column <= quantity("3e21 cm^-2")


@law(when=_thin_column, fitted_on=_BOHLIN)
def dust_follows_the_gas(extinction, column):
    """A_V = N_H / (1.87e21 cm^-2): the extinction of a line of sight goes with its hydrogen.

    Bohlin and others found the same ratio of gas to reddening for stars in every direction, within
    a factor of 1.5, as long as the dust is the diffuse dust with R_V = 3.1. Approximate, and only
    for columns up to 3e21 cm^-2, where E(B-V) is up to 0.5 mag, which is as far as their stars
    go. Not for dark clouds: toward rho Ophiuchi the gas per reddening is 2.7 times larger,
    because the grains are larger there.
    """
    # The error of the gas per dust is 19% at one sigma, and its bound is three times that, so a
    # reading counts as agreeing if it is within 60% of the middle.
    predicted = column / hydrogen_per_extinction
    return agrees(extinction, predicted, within=exact("0.6") * middle(predicted))


def visual_extinction(column):
    """How many magnitudes a column of hydrogen dims yellow light, refused outside the law."""
    if not _thin_column(None, column):
        raise ChemError(
            f"the gas per dust is known for columns up to 3e21 cm^-2 and above zero, not {column}"
        )
    return column / hydrogen_per_extinction


def cross_section_per_hydrogen():
    """The area that the dust of one hydrogen atom puts in the way of yellow light: A_V / N_H over
    5 / ln(100) per optical depth."""
    return _attenuation.depth_of_magnitudes(1) / hydrogen_per_extinction


def share_through(column):
    """The share of yellow light that gets through a column of hydrogen, with its dust."""
    return _attenuation.share_left(_attenuation.depth_of_magnitudes(visual_extinction(column)))


# The curve of Cardelli, Clayton and Mathis, for 1.1 to 3.3 per micrometre.
_A = (
    exact("1"),
    exact("0.17699"),
    exact("-0.50447"),
    exact("-0.02427"),
    exact("0.72085"),
    exact("0.01979"),
    exact("-0.77530"),
    exact("0.32999"),
)
_B = (
    exact("0"),
    exact("1.41338"),
    exact("2.28305"),
    exact("1.07233"),
    exact("-5.38434"),
    exact("-0.62251"),
    exact("5.30260"),
    exact("-2.09002"),
)


def _inverse_micrometres(wavelength):
    """One over the wavelength in micrometres, as an exact number."""
    return quantity("1 um") / wavelength


def _coefficients(wavelength):
    """The two numbers of the curve at a wavelength: A_lambda / A_V is a + b / R_V."""
    y = _inverse_micrometres(wavelength) - exact("1.82")
    a = sum(c * y**n for n, c in enumerate(_A))
    b = sum(c * y**n for n, c in enumerate(_B))
    return a, b


def _in_the_fit(ratio, wavelength, r_v):
    """The light is from 0.303 to 0.909 micrometres, and R_V is from 2.5 to 6."""
    x = _inverse_micrometres(wavelength)
    return exact("1.1") <= x <= exact("3.3") and exact("2.5") <= r_v <= 6


@law(
    when=_in_the_fit,
    fitted_on=_CCM,
)
def dust_dims_by_the_mean_curve(ratio, wavelength, r_v):
    """A_lambda / A_V = a(x) + b(x) / R_V with x = 1 / wavelength, from 0.303 to 0.909 um.

    The mean of many lines of sight, with a spread of 0.02 to 0.03 about it in A_lambda / A_V
    (table 2 of Cardelli, Clayton and Mathis). R_V from 2.5 to 6 is a range chosen here: the paper
    quotes 3.1 for the diffuse gas and 5 for some dense clouds, and says the deviations grow with
    R_V, being larger than the spread for R_V above 3.5. Approximate. It is not a worked-out curve,
    and its infrared part (above 0.909 um) is left out: it is 20% to 50% above later
    measurements.
    """
    a, b = _coefficients(wavelength)
    return agrees(ratio, a + b / r_v)


def extinction_ratio(wavelength, r_v=standard_r_v):
    """A_lambda / A_V for this wavelength, refused outside `dust_dims_by_the_mean_curve`."""
    if not _in_the_fit(None, wavelength, r_v):
        raise ChemError(
            "the curve is used from 0.303 to 0.909 micrometres with R_V from 2.5 to 6, "
            f"not {wavelength} with R_V = {r_v}: its infrared is 20% to 50% too high"
        )
    a, b = _coefficients(wavelength)
    return a + b / r_v


def colour_excess(visual, r_v=standard_r_v):
    """E(B-V), how much more the blue than the yellow light of a star is dimmed, from A_V.

    This is what R_V means: A_V / E(B-V).
    """
    _refuse_negative(visual, "the extinction")
    return visual / r_v


def blue_less_yellow(visual, r_v=standard_r_v):
    """The same difference as the curve gives it, between the two filters of `starlight`."""
    _refuse_negative(visual, "the extinction")
    both = (extinction_ratio(f.wavelength, r_v) for f in (_light.blue, _light.yellow))
    blue, yellow = both
    return visual * (blue - yellow)


def distance_through_dust(seen, real, extinction):
    """How far a lamp is that is seen and would be real from 10 parsecs, with dust in between.

    The extinction is taken off what is seen. Without it the lamp looks 10 to the `A / 5` times
    too far.
    """
    _refuse_negative(extinction, "the extinction")
    return _distances.distance_from_magnitudes(seen - extinction, real)


# --- What was measured ----------------------------------------------------------------------


@theorem
def a_dimmed_star_looks_too_far_by_ten_to_a_fifth_of_the_extinction():
    """Leaving the extinction on puts a lamp 10^(A/5) times too far, for every case.

    Five magnitudes are a factor of 10 in distance, so a dimming of A magnitudes is 10^(A/5)
    times the distance. The factor is at least 1, so dust only ever makes a star look further.
    Shown for every distance above zero and every A above zero.
    """
    a, d = unknown("a", above=0), unknown("d", above=0)
    wrong = d * 10 ** (a / 5)
    return show(wrong > d) and show(wrong / d == 10 ** (a / 5)) and show(10 ** (a / 5) > 1)


@theorem
def the_library_takes_the_extinction_off_with_the_same_factor():
    """A lamp dimmed by 1 mag looks 10^(1/5) = 1.585 times too far, and the correction undoes it."""
    real_distance = _distances.distance_from_magnitudes(exact(10), exact(5))
    naive = _distances.distance_from_magnitudes(exact(10) + exact(1), exact(5))
    fixed = distance_through_dust(exact(11), exact(5), exact(1))
    return abs(naive / real_distance - exact("1.584893192")) < exact("1e-8") and abs(
        fixed / real_distance - 1
    ) < exact("1e-12")


@theorem
def dust_reddens_for_every_r_v_and_larger_grains_redden_less():
    """In the curve, E(B-V) / A_V is above zero for every R_V from 2.5 to 6, and falls as R_V grows.

    With a and b of the curve at the blue filter minus those at the yellow one, E(B-V) / A_V is
    a + b / R_V. For R_V from 2.5 to 6 it is above zero, and for two values the larger R_V gives the
    smaller reddening, since b is above zero. That is the rise in R_V for larger grains
    that Bohlin and others found for rho Ophiuchi: larger grains take more of the red light
    and redden less per magnitude of dimming.
    """
    (a_blue, b_blue), (a_yellow, b_yellow) = (
        _coefficients(f.wavelength) for f in (_light.blue, _light.yellow)
    )
    a, b = a_blue - a_yellow, b_blue - b_yellow
    r, s = unknown("r", above=0), unknown("s", above=0)
    with given(r >= exact("2.5"), r < s, s <= 6):
        return (
            show(r * a + b > 0)
            and show(s * a + b > 0)
            and show((r * a + b) * s - (s * a + b) * r == b * (s - r))
            and b > 0
        )


@theorem
def the_curve_gives_the_r_v_it_was_given_to_within_0_1_between_the_two_filters():
    """At R_V = 3.1 the curve gives A_V / (A_B - A_V) = 3.02 between the filters of `starlight`.

    It was fitted to the filters of table 3, not to the definition of R_V, so the two do not
    match exactly. This is the size of the mismatch between the definition and the curve, which the
    colour excess of the curve carries.
    """
    got = exact(1) / blue_less_yellow(exact(1))
    return abs(got - standard_r_v) < exact("0.1")


@theorem
def a_column_of_1_87e21_hydrogen_atoms_dims_yellow_light_by_one_magnitude():
    """A column of 1.87e21 cm^-2 dims yellow light by 1 magnitude, and leaves 40% of it.

    The extinction goes with the column, so the share left is e to the minus a cross section of
    4.9e-22 cm^2 per hydrogen atom, times the column.
    """
    column = hydrogen_per_extinction
    depth = _attenuation.column_depth(column, cross_section_per_hydrogen())
    return (
        agrees(visual_extinction(column), exact(1), within=exact("0.5"))
        and agrees(depth, _attenuation.depth_of_magnitudes(1), within=exact("0.5"))
        and exact("0.39") < middle(share_through(column)) < exact("0.41")
        and agrees(
            cross_section_per_hydrogen(), quantity("4.9e-22 cm^2"), within=quantity("2e-22 cm^2")
        )
    )


@theorem
def x_rays_and_lyman_alpha_do_not_give_the_same_gas_per_dust():
    """X-rays give 6.86(27)e21 cm^-2 per magnitude of E(B-V), and Lyman alpha 5.8(35)e21.

    The X-rays are 18% higher, and the gap is 2.4 times the two one-sigma errors together.
    It is left as it is. Bohlin and others count 4% of the gas as ionised, which X-rays take in
    and Lyman alpha does not, and Guver and Ozel estimate 5% for the abundances they assume:
    together that is half the gap. Predehl and Schmitt (1995), from ROSAT, find 1.79(3)e21 per
    A_V instead, which is 5.5e21 per E(B-V) and 4% under Lyman alpha. The gas per dust is
    known to about 20%, and the law `dust_follows_the_gas` takes the Lyman alpha one.
    """
    x_ray = measured("6.86(27)e21 cm^-2", "guver-ozel-2009")
    ratio = middle(x_ray / hydrogen_per_reddening)
    # The two one-sigma errors add in quadrature to 0.44e21, and the gap is 2.4 times that.
    gap = middle(x_ray - hydrogen_per_reddening)
    return exact("1.15") < ratio < exact("1.22") and gap > 2 * quantity("0.44e21 cm^-2")


@theorem
def the_curve_of_1989_holds_in_the_optical_within_0_06_of_the_measurements_of_2019():
    """For five bands from 0.45 to 0.89 micrometres it is within 0.06 of A / A_V, each measured.

    Wang and Chen found them from 61,000 red clump stars, with R_V = 3.16(15). The curve is
    set to R_V = 3.16, and both are given as a ratio to the yellow band, so the number of the
    curve is that at 0.5525 um, the V of Wang and Chen. The largest gap, 0.052, is the I band
    of SDSS, which is 8% above.
    """
    r_v = exact("3.16")
    yellow = extinction_ratio(quantity("0.5525 um"), r_v)
    bands = (
        ("0.4525 um", "1.317(16)"),
        ("0.4784 um", "1.205(10)"),
        ("0.6166 um", "0.848(6)"),
        ("0.7483 um", "0.630(4)"),
        ("0.8915 um", "0.458(3)"),
    )
    gaps = []
    for wavelength, seen in bands:
        got = extinction_ratio(quantity(wavelength), r_v) / yellow
        gaps.append(abs(got - middle(measured(seen, "wang-chen-2019"))))
    return max(gaps) < exact("0.06") and abs(
        middle(measured("3.16(15)", "wang-chen-2019")) - standard_r_v
    ) < exact("0.1")


@theorem
def the_infrared_of_the_curve_of_1989_is_up_to_50_percent_above_those_of_2019_and_is_refused():
    """The infrared piece, (0.574 - 0.527 / R_V) x^1.61, gives 0.292, 0.185, and 0.117 in J, H, K.

    Wang and Chen measure 0.243(4), 0.131(6), and 0.078(4): the curve is 20%, 41%, and 50% too high.
    It came from Rieke and Lebofsky (1985), who gave 0.282, 0.175, and 0.112. So the piece is not
    part of the law here: `extinction_ratio` refuses light above 0.909 um. Nature disagrees
    with the curve of 1989, and the range says so, as it does not tune it.
    """
    r_v = exact("3.16")

    def old(wavelength):
        """The 1989 infrared piece, and its normalisation by the yellow band."""
        x = quantity("1 um") / quantity(wavelength)
        return (exact("0.574") - exact("0.527") / r_v) * exp(exact("1.61") * log(x))

    yellow = extinction_ratio(quantity("0.5525 um"), r_v)
    found = []
    for wavelength, seen in (
        ("1.2345 um", "0.243(4)"),
        ("1.6393 um", "0.131(6)"),
        ("2.1757 um", "0.078(4)"),
    ):
        measured_ratio = middle(measured(seen, "wang-chen-2019"))
        found.append(middle(old(wavelength) / yellow) / measured_ratio - 1)
    refused = not dust_dims_by_the_mean_curve.applies(exact("0.2"), quantity("1.2345 um"), r_v)
    return (
        found[0] > exact("0.15")
        and found[1] > exact("0.35")
        and found[2] > exact("0.45")
        and refused
    )


@theorem
def a_column_beyond_the_stars_of_bohlin_and_a_dark_cloud_are_refused():
    """Toward the Galactic centre N_H is about 6e22 cm^-2, 20 times the range."""
    return not dust_follows_the_gas.applies(exact(50), quantity("6e22 cm^-2")) and not (
        dust_follows_the_gas.applies(exact(0), quantity("0 cm^-2"))
    )


@theorem
def a_negative_extinction_or_a_curve_outside_its_range_is_refused():
    """The messages say what to change."""

    def refused(call, text):
        try:
            call()
        except ChemError as error:
            return text in str(error)
        return False

    return (
        refused(lambda: extinction_ratio(quantity("1.2 um")), "0.303 to 0.909")
        and refused(lambda: extinction_ratio(quantity("0.55 um"), exact(8)), "R_V from 2.5 to 6")
        and refused(lambda: visual_extinction(quantity("6e22 cm^-2")), "up to 3e21")
        and refused(lambda: colour_excess(exact(-1)), "below zero")
    )


@theorem
def the_two_laws_say_yes_inside_their_range_and_no_to_a_line_of_sight_that_they_do_not_fit():
    """A_V = 1 for 1.87e21 cm^-2 is as the law says, and one tenth of it is not.

    The same for the curve: at R_V = 3.1 the blue light is dimmed 1.33 times as much as the
    yellow, and 1.1 times is not that. A measured ratio agrees if its bound, three
    times its error, reaches the curve.
    """
    column = hydrogen_per_extinction
    blue = quantity("0.4381 um")
    return (
        dust_follows_the_gas(exact(1), column)
        and not dust_follows_the_gas(exact("0.1"), column)
        and dust_dims_by_the_mean_curve(
            measured("1.33(2)", "illustrative-dust"), blue, standard_r_v
        )
        and not dust_dims_by_the_mean_curve(
            measured("1.10(2)", "illustrative-dust"), blue, standard_r_v
        )
    )
