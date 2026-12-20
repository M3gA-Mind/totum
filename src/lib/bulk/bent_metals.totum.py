"""Six fits for metals in plastic flow or under repeated loads.

Hollomon, Ludwik, Swift and Voce describe tensile hardening. Zener-Hollomon
uses one variable for hot compression, and Basquin uses the number of load
reversals. Each measured fit belongs to a specimen and a test window.
"""

from fractions import Fraction as _Fraction

_constants = use("constants")
_R = _constants.gas_constant
_sources = use("sources")
_MPA = quantity("1 MPa")
_ONE = quantity("1")
_RATE = quantity("1 s^-1")
_K = quantity("1 K")
_CUMIN = "Cumin et al., Metalurgija 62 (2023) 391-393, https://hrcak.srce.hr/300999"
_XU = "Xu et al., Metals 16 (2026) 733 §§2-3, https://doi.org/10.3390/met16070733"
_FATIGUE = "D'Antuono, §5(i), https://arxiv.org/abs/1909.10741"
# 1000 pound-force per square inch, from the exact international pound,
# standard gravity (set by convention, so exact), and the international inch in SI.
_KSI = (
    quantity("1000 Pa")
    * exact("0.45359237")
    * (_constants.standard_gravity / quantity("1 m s^-2"))
    / exact("0.0254") ** 2
)


def _power(x, exponent):
    return exp(exponent * log(x))


def _power_stress(x, strength, exponent):
    return strength * _power(x, exponent)


def _ludwik_stress(x, first, strength, exponent):
    return first + _power_stress(x, strength, exponent)


def _swift_stress(x, strength, offset, exponent):
    return _power_stress(x + offset, strength, exponent)


def _voce_stress(x, first, linear, gain, rate):
    return first + linear * x + gain * (1 - exp(-rate * x))


def _in_window(value, unit, low, high):
    """Require the entire input interval to lie in the closed window in these units."""
    if isinstance(value, bool) or not isinstance(value, (int, _Fraction, Quantity)):
        return False
    value = value * _ONE
    if value.dimension != unit.dimension:
        return False
    scaled = value / unit
    return low <= scaled.least and scaled.most <= high


def _positive_stress(value):
    return isinstance(value, Quantity) and value.dimension == _MPA.dimension and value.least > 0


def within_relative_error(prediction, reading, room):
    """Check both sides of a relative residual against a positive measured reading.

    The two comparisons keep prediction and reading separate so `fit(using=...)`
    can refuse a check against its own training cells. Overlapping bounds at
    the threshold are undecidable.
    """
    return reading * (1 - room) < prediction < reading * (1 + room)


# The intervals carry the printed standard errors where supplied. Fixed
# quantities and estimates published without errors carry a last-digit bound
# only. These independent parameter intervals omit any fitted covariance.
_HOLLOMON = (
    measured("1190.08000(500083) MPa", "cumin-aisi321-2023"),
    measured("0.288422(1770)", "cumin-aisi321-2023"),
)
_LUDWIK = (
    measured("273.7920(5136) MPa", "cumin-aisi321-2023"),
    measured("1544.3700(31305) MPa", "cumin-aisi321-2023"),
    measured("0.705549(1590)", "cumin-aisi321-2023"),
)
# Equation (4) uses a product. A plus as printed in Table 3 would already
# exceed 1252 MPa at zero strain, above the entire curve shown in Figure 4.
_SWIFT = (
    measured("1252.1900(38054) MPa", "cumin-aisi321-2023"),
    measured("0.0020(5)", "cumin-aisi321-2023"),
    measured("0.315633(1308)", "cumin-aisi321-2023"),
)
_VOCE = (
    measured("285.0(5) MPa", "cumin-aisi321-2023"),
    measured("85.0591(354947) MPa", "cumin-aisi321-2023"),
    measured("824.8600(213265) MPa", "cumin-aisi321-2023"),
    measured("4.331290(74503)", "cumin-aisi321-2023"),
)


def _aisi321_window(stress, strain):
    """Positive stress and true strain from 0.05 to 0.25,
    on the AISI 321 tensile hardening curve.
    """
    return _positive_stress(stress) and _in_window(strain, _ONE, exact("0.05"), exact("0.25"))


def _matches(stress, prediction):
    """Does the stress overlap the interval from the printed coefficient uncertainties?"""
    return agrees(stress, prediction, within=(prediction.error + stress.error) * quantity("1 Pa"))


@law(when=_aisi321_window, fitted_on=_CUMIN)
def hollomon(stress, strain):
    """The AISI 321 tensile fit K strain^n, for positive stress and true strain 0.05 to 0.25.

    This window is inside the hardening part of Cumin et al.'s test in Figure 3.
    Use the coefficients only for the stainless steel and conditions of that test.
    """
    return _matches(stress, _power_stress(strain, *_HOLLOMON))


@law(when=_aisi321_window, fitted_on=_CUMIN)
def ludwik(stress, strain):
    """The AISI 321 tensile fit first + K strain^n for positive stress and true strain 0.05 to 0.25.

    The constants are those of Cumin et al.'s test, including the fitted initial stress.
    """
    return _matches(stress, _ludwik_stress(strain, *_LUDWIK))


@law(when=_aisi321_window, fitted_on=_CUMIN)
def swift(stress, strain):
    """The AISI 321 tensile fit K (offset + strain)^n, for positive stress and strain 0.05 to 0.25.

    Cumin et al. used an offset of 0.002 for this tensile test.
    """
    return _matches(stress, _swift_stress(strain, *_SWIFT))


@law(when=_aisi321_window, fitted_on=_CUMIN)
def voce(stress, strain):
    """The AISI 321 tensile fit first + linear strain + gain (1 - exp(-rate strain)).

    For positive stress and true strain 0.05 to 0.25 in Cumin et al.'s test. The
    exponential part saturates. The positive linear term keeps this fitted
    variant growing.
    """
    return _matches(stress, _voce_stress(strain, *_VOCE))


# Q, alpha, n, and A were fitted to all the peak stresses, including the four
# quoted in the text. The bounds allow half the last printed digit (rounded up).
# The paper gives no coefficient uncertainties.
_HOT = (
    measured("179.3500(17) kJ/mol", "xu-7050-2026"),
    measured("0.013300(17) MPa^-1", "xu-7050-2026"),
    measured("5.3300(17)", "xu-7050-2026"),
    measured("2.2400(17)e13 s^-1", "xu-7050-2026"),
)


def _z(rate, temperature, energy):
    return rate * exp(energy / (_R * temperature))


def _hot_stress(z, alpha, exponent, prefactor):
    scaled = _power(z / prefactor, 1 / exponent)
    return log(scaled + sqrt(1 + scaled**2)) / alpha


def _hot_window(stress, rate, temperature):
    """Positive peak stress, 0.001 to 1 per second and 523.15 to 723.15 K, for 7050 aluminium."""
    return (
        _positive_stress(stress)
        and _in_window(rate, _RATE, exact("0.001"), 1)
        and _in_window(temperature, _K, exact("523.15"), exact("723.15"))
    )


@law(when=_hot_window, fitted_on=_XU)
def zener_hollomon(stress, rate, temperature):
    """The 7050 aluminium peak-stress fit Z = A sinh(alpha stress)^n, with Z = rate exp(Q/RT).

    For positive peak stress in isothermal compression from 523.15 to 723.15 K
    and 0.001 to 1 per second. The four printed stresses miss by less than 20%
    in this alloy. The paper's 2.15% mean error refers to its full set.
    """
    energy, *coefficients = _HOT
    prediction = _hot_stress(_z(rate, temperature, energy), *coefficients)
    return within_relative_error(prediction, stress, exact("0.2"))


_BASQUIN = (
    measured("308.3400(17)", "dantuono-fatigue-2019") * _KSI,
    measured("-0.19100(17)", "dantuono-fatigue-2019"),
)


def _fatigue_window(stress, reversals):
    """Positive stress amplitude and 4000 to 10 million reversals, for plain 2024-T3 sheet."""
    return _positive_stress(stress) and _in_window(reversals, _ONE, 4000, 10**7)


@law(when=_fatigue_window, fitted_on=_FATIGUE)
def basquin(stress, reversals):
    """The fully reversed fatigue fit A N^b for plain 2024-T3 aluminium sheet.

    Positive stress amplitude and 4000 to 10 million reversals (two per
    cycle N), from D'Antuono's fit to NACA data. The exponent is -0.191.
    """
    return _matches(stress, _power_stress(reversals / 2, *_BASQUIN))


@theorem
def hollomon_is_ludwik_with_zero_initial_stress():
    """At every positive strain Ludwik with zero initial stress gives Hollomon."""
    x, k, n = (unknown(name, "", above=0) for name in ("x", "k", "n"))
    return show(_ludwik_stress(x, 0, k, n) == _power_stress(x, k, n))


@theorem
def hollomon_necks_at_its_exponent():
    """Uniform stretching at fixed volume gives load K strain^n exp(-strain) per initial area.

    Its derivative times strain equals the load times (n - strain). This is
    Considère's condition: rise and loss of area cancel at n, with load
    increasing before n and decreasing after it.
    """
    x, k, n = (unknown(name, "", above=0) for name in ("x", "k", "n"))
    load = _power_stress(x, k, n) * exp(-x)
    rise = partial(load, x)
    show(x * rise == load * (n - x))
    with given(x == n):
        show(rise == 0)
    with given(x < n):
        show(rise > 0)
    with given(x > n):
        return show(rise < 0)


@theorem
def voce_without_the_linear_term_approaches_its_ceiling():
    """The gap from first + gain is positive and falls as gain exp(-rate strain).

    For each positive error, a strain beyond log(gain/error)/rate makes
    the gap smaller than that error.
    """
    x, gain, rate, error = (unknown(name, "", above=0) for name in ("x", "gain", "rate", "error"))
    gap = gain - _voce_stress(x, 0, 0, gain, rate)
    show(gap == gain * exp(-rate * x))
    show(gap > 0)
    with given(rate * x > log(gain / error)):
        show(exp(rate * x) > gain / error)
        show(gap == gain / exp(rate * x))
        return show(gain / exp(rate * x) < error)


@theorem
def basquins_exponent_is_the_log_log_slope():
    """The logarithmic derivative with respect to log life is b at every positive life."""
    life, strength = (unknown(name, "", above=0) for name in ("life", "strength"))
    b = unknown("b", "", below=0)
    stress = _power_stress(life, strength, b)
    show(life * partial(stress, life) == b * stress)
    show(partial(stress, life) < 0)
    return show(partial(log(stress), life) * life == b)


_SAE1015 = "Keshavan's 1967 tensile test, as digitized by the Waterloo FD&E archive"
_SAE1045 = "SAE FD&E Phase 2 Rexnord strain-life tests, Waterloo FD&E archive"
_TENSION = read_csv_table("metal_data/sae1015.csv", "waterloo-sae1015-keshavan")
_FATIGUE_TEST = read_csv_table("metal_data/sae1045.csv", "waterloo-sae1045-rexnord")


def _observations(table, variable, stress_unit):
    """Pair the monotone variable and stress, converting the recorded stress to pressure."""
    return tuple((row[variable], row["stress"] * stress_unit) for row in table.rows)


def fit_power_curve(points):
    """Fit a power curve to positive (input, stress) pairs from a measurement table.

    The input is dimensionless and stress has pressure units. The least-squares
    line in log coordinates gives its exponent and strength. Bounded log and exp
    and the points' measurement bounds carry through to the predictions.
    The returned curve records which cells chose it.
    """
    if len(points) < 2:
        raise ChemError("a power fit needs at least two points")
    xs = [log(x) for x, _ in points]
    ys = [log(y / _MPA) for _, y in points]
    count = len(points)
    mean_x = sum(xs) / count
    centered = tuple(x - mean_x for x in xs)
    variance = sum(x**2 for x in centered)
    if variance.least <= 0:
        raise ChemError("a power fit needs distinct inputs")
    origin = (sum(ys) / count).value

    @fit(using=[cell for point in points for cell in point])
    def curve(x):
        """Stress from least-squares regression of log stress on log input."""
        # Apply the combined intercept and slope weights to each reading
        # once, preserving the cancellation of their correlated errors.
        distance = (log(x) - mean_x) / variance
        response = sum(
            (exact(1) / count + dx * distance) * (y - origin)
            for dx, y in zip(centered, ys, strict=True)
        )
        return _MPA * exp(origin + response)

    return curve


_TENSION_POINTS = _observations(_TENSION, "strain", _ONE)
# Four tests below 4000 reversals are outside the high-cycle window
# used in the published Basquin example. Keep them in the source table.
_FATIGUE_POINTS = tuple(
    sorted(
        (point for point in _observations(_FATIGUE_TEST, "reversals", _KSI) if point[0] >= 4000),
        key=lambda point: point[0],
    )
)
_TENSION_FIT = fit_power_curve(_TENSION_POINTS[:5])
_FATIGUE_FIT = fit_power_curve(_FATIGUE_POINTS[:8])


def _observed_window(stress, x, points):
    return _positive_stress(stress) and _in_window(x, _ONE, points[0][0].least, points[-1][0].most)


def _sae1015_window(stress, strain):
    """Positive stress and the measured SAE 1015 plastic-strain window, about 0.00885 to 0.28399."""
    return _observed_window(stress, strain, _TENSION_POINTS)


def _sae1045_window(stress, reversals):
    """Positive stress amplitude and 7364 to 348304 reversals for normalized SAE 1045."""
    return _observed_window(stress, reversals, _FATIGUE_POINTS)


@law(when=_sae1015_window, fitted_on=_SAE1015)
def sae1015_hollomon(stress, strain):
    """The SAE 1015 tensile hardening fit from the first five post-yield points at 21 °C.

    For positive stress in the measured plastic-strain window, about 0.00885
    to 0.28399. The next four points check this curve to within 5%.
    """
    return within_relative_error(_TENSION_FIT(strain), stress, exact("0.05"))


@law(when=_sae1045_window, fitted_on=_SAE1045)
def sae1045_basquin(stress, reversals):
    """The fit to the first eight high-cycle results of fully reversed SAE 1045 strain tests.

    For positive stress amplitude and 7364 to 348304 reversals. The remaining
    eight high-cycle tests check this curve against the observed replicate spread of about 6%.
    """
    # 43.30 and 45.90 ksi at the same 0.00295 strain amplitude.
    return within_relative_error(
        _FATIGUE_FIT(reversals), stress, exact("45.90") / exact("43.30") - 1
    )


@theorem
def the_fits_predict_the_waterloo_holdouts():
    """Four tensile stresses miss by less than 5%, and eight fatigue stresses by less than 6.01%.

    Each comparison uses rows left out of the fit. The SAE 1015 rows share
    one tensile trace: its first five post-yield rows set the curve up to
    strain 0.12627. The first eight eligible SAE 1045 rows set its curve up
    to 52222 reversals. Longer lives to 348304 reversals check the
    extrapolation. Bounds include the recorded precision of the table.
    The largest residuals at the printed centers
    are about 3.0% and 3.8%, respectively.
    """
    return (
        all(sae1015_hollomon(stress, strain) for strain, stress in _TENSION_POINTS[5:])
        and all(sae1045_basquin(stress, life) for life, stress in _FATIGUE_POINTS[8:])
        and not sae1015_hollomon.applies(quantity("600 MPa"), exact("0.3"))
        and not sae1045_basquin.applies(quantity("600 MPa"), 4000)
    )


@theorem
def each_aisi321_fit_is_available_on_the_measured_hardening_curve():
    """Cumin et al.'s four curves cover true strain 0.2 and refuse strain 0.4."""
    return all(
        curve(quantity(f"{center} MPa"), exact("0.2"))
        and not curve.applies(quantity(f"{center} MPa"), exact("0.4"))
        for curve, center in ((hollomon, 748), (ludwik, 770), (swift, 756), (voce, 780))
    )


@theorem
def the_printed_hot_compression_stresses_are_within_twenty_percent():
    """The four stresses miss by about -3%, -17%, -14% and +18% in the order below.

    They helped choose the coefficients, so these are in-sample residuals.
    Only the precision of the printed stresses is represented.
    """
    cases = (
        ("523.15 K", "0.1 s^-1", "174.200(17) MPa"),
        ("723.15 K", "0.1 s^-1", "47.500(17) MPa"),
        ("723.15 K", "1 s^-1", "66.700(17) MPa"),
        ("723.15 K", "0.001 s^-1", "14.600(17) MPa"),
    )
    return all(
        zener_hollomon(measured(stress, "xu-7050-2026"), quantity(rate), quantity(temperature))
        for temperature, rate, stress in cases
    ) and not zener_hollomon.applies(quantity("100 MPa"), _RATE, quantity("293.15 K"))


@theorem
def the_fatigue_fit_meets_the_tensile_strength_near_its_lower_end():
    """The published 2024-T3 line is within 1% of the 72.1 ksi tensile strength at 2000 cycles.

    Tensile strength comes from different tests (Table 2), but the authors
    chose the fatigue window after seeing their fatigue data.
    """
    tensile = measured("72.1(1)", "dantuono-fatigue-2019") * _KSI
    stress = _power_stress(2000, *_BASQUIN)
    return (
        within_relative_error(stress, tensile, exact("0.01"))
        and basquin(quantity("72.1") * _KSI, 4000)
        and not basquin.applies(tensile, 3999)
    )


def _printed_centers(parameters):
    """Evaluate the published central curve for an in-sample residual."""
    return tuple(Quantity(value.value, value.dimension) for value in parameters)


@theorem
def the_aisi321_curves_reproduce_a_point_from_their_training_test():
    """At strain 0.2, the curves give 748, 770, 756 and 780 MPa, against about 785 MPa.

    The point is read from the plotted line in Cumin et al., Figure 3. The
    published central coefficients give residuals of about -5%, -2%, -4%
    and -1%, in Hollomon, Ludwik, Swift and Voce order. The 6 MPa reading
    bound covers roughly 1.5 pixels on the stress axis on a 1500-pixel-high rendering of the page.
    This comparison describes in-sample error for the printed central
    coefficients. Tables 1-4 give whole-test scatter of 11.37, 60.56,
    43.13 and 5.33 MPa in the same order.
    """
    strain = exact("0.2")
    observed = measured("785(2) MPa", "cumin-aisi321-2023")
    fits = (
        (_power_stress, _HOLLOMON, "0.06"),
        (_ludwik_stress, _LUDWIK, "0.03"),
        (_swift_stress, _SWIFT, "0.05"),
        (_voce_stress, _VOCE, "0.02"),
    )
    return all(
        within_relative_error(curve(strain, *_printed_centers(parameters)), observed, exact(room))
        for curve, parameters, room in fits
    )


@theorem
def the_voce_curve_near_its_peak_is_close_to_the_rolling_specimens_strength():
    """At true strain 0.33 Voce's central curve gives about 676 MPa per initial area.

    Marić et al. §3.2 report 675.632 MPa along the rolling direction, so the
    difference is less than 1%. Convert stress using constant volume and
    uniform deformation near maximum load. This uses the original fitted curve
    beyond this program's conservative 0.25 limit. Cumin et al. cite Marić et al.
    for the material but do not identify the specimen behind their curve.
    The rolling specimen is a plausible match, so treat this comparison as
    potentially sharing the fitted tensile test.
    """
    strain = exact("0.33")
    predicted = _voce_stress(strain, *_printed_centers(_VOCE)) * exp(-strain)
    return within_relative_error(
        predicted, measured("675.632(1) MPa", "maric-aisi321-2022"), exact("0.01")
    )


@theorem
def the_published_basquin_curve_misses_the_longest_forty_ksi_test_by_twelve_percent():
    """The fitted curve spans about +3.4% to -12.2% at the six 40 ksi tests.

    Illg, NACA TN 3866, Table II(a), gives all six lives for this stress
    amplitude in fully reversed unnotched 2024-T3 tests. That report
    supplies D'Antuono's fit data, so these are in-sample errors. Bound
    only the printed precision of the recorded amplitude.
    """
    amplitude = measured("40.000(17)", "illg-naca-tn-3866") * _KSI
    lives = (37000, 39000, 60000, 68000, 70000, 87000)
    predictions = tuple(_power_stress(life, *_BASQUIN) for life in lives)
    return (
        all(within_relative_error(stress, amplitude, exact("0.13")) for stress in predictions)
        and predictions[0] > amplitude
        and predictions[-1] < amplitude * exact("0.885")
    )
