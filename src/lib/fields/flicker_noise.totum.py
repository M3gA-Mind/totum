"""Why some noise grows towards low frequencies: many things that flip, each at its own speed.

`noise` told of noise that is as strong at every frequency. Much of what is measured is not so.
Below a few kilohertz, the voltage across a current-carrying resistor or transistor trembles more
the slower one looks, with a power that goes as 1/f over many decades. That is called flicker noise,
or 1/f noise.

The story told here has three steps, and one gap.

1. A single thing that flips at random between two states (a trap that holds a charge or lets it go)
   makes a Lorentzian: a flat spectrum up to its corner, then 1/f^2 (Machlup, 1954).
2. Many of them, with flipping times spread evenly in log tau, add up to 1/f between the corners
   of the slowest and the fastest (McWhorter, 1955; Dutta and Horn, 1981).
3. Hooge (1969) found that the strength of 1/f noise in a homogeneous sample goes as one over the
   number of carriers, with a constant alpha_H of about 2e-3 that is the same within a factor of
   three for many materials.

Step 3 is a fit. Nobody knows in general where alpha_H comes from: Hooge, Kleinpenning, and Vandamme
(1981) say that there "was no theoretical model behind this result", and a trap model such as step 2
gives no number for it. So `hooge` is stated as a law of the data, with the range in which the data
were taken, and not derived from anything.

Spectra here are one-sided, in units per hertz, with the convention S(f) = 4 * the integral of the
correlation times cos(2 pi f t) from 0 to infinity. So the integral of S over every frequency
is the variance of the signal.
"""

_calculus = use("calculus")
_errors = use("errors")
_noise = use("noise")
_probability = use("probability")

# The number of traps in the raw sum, and the factor by which each is slower than the one before.
_TRAPS = 40
_STEP = 2


def lorentzian(variance, time, frequency):
    """The spectrum of one two-state trap, 4 * variance * tau / (1 + (2 pi f tau)^2).

    `variance` is the mean square of the trap's signal, and `time` is how long its correlation
    lasts: the signal's correlation with itself is variance * exp(-t / tau). For a trap that
    flips at the rate nu in each direction, tau is 1 / (2 nu).
    """
    return 4 * variance * time / (1 + (2 * pi * frequency * time) ** 2)


def flicker(variance, ratio, frequency):
    """The spectrum of traps spread evenly in log tau: variance / (ln(ratio) * f).

    `variance` is the mean square of all the traps together, and `ratio` is the slowest time over
    the fastest. It holds well between the two corners, and `corner_error` bounds what is left out.
    """
    return variance / (log(ratio) * frequency)


def corner_error(frequency, slowest, fastest):
    """The most that `flicker` can be off, as a share of it.

    That is (2/pi) * (1/(2 pi f tau_max) + 2 pi f tau_min).

    The spectrum of traps spread evenly in log tau is exactly
    flicker * (2/pi) * (arctan(w tau_max) - arctan(w tau_min)), with w = 2 pi f. The arctan terms
    lack at most 1 / (w tau_max) and w tau_min of a right angle, as
    `the_corners_are_bounded_by_two_terms` shows.
    """
    w = 2 * pi * frequency
    return 2 / pi * (1 / (w * slowest) + w * fastest)


def _traps(variance, fastest):
    """The traps of the raw sum: each twice as slow as the one before, with half weight at the ends.

    Equal steps in ln tau, with half weight at each end, are the trapezoid rule for an even spread
    in ln tau between the two end times. Their variances add up to `variance`.
    """
    return [
        (variance * (exact("1/2") if k in (0, _TRAPS) else 1) / _TRAPS, fastest * _STEP**k)
        for k in range(_TRAPS + 1)
    ]


def _add_up_the_traps(variance, fastest, frequency):
    """Add the Lorentzian of each of 41 traps, each twice as slow as the one before it."""
    return sum(lorentzian(part, time, frequency) for part, time in _traps(variance, fastest))


def _far_from_the_corners(variance, fastest, frequency):
    """The frequency is far from both corners: at least 100 over the slowest, at most 1/100 of the
    fastest.

    The slowest time is 2^40 times the fastest. In symbols, with w = 2 pi f: w * tau_max is at least
    100 and w * tau_min is at most 1/100.
    """
    w, slowest = 2 * pi * frequency, fastest * _STEP**_TRAPS
    return (
        variance > 0 * variance
        and fastest > 0 * fastest
        and w * slowest >= 100
        and w * fastest <= exact("1/100")
    )


def _tried(*cases):
    """Cases of (variance, fastest time, frequency) as quantities."""
    return [tuple(quantity(x) for x in case) for case in cases]


# Held against the raw sum at four cases. Away from the corners by a hundred, `corner_error` is at
# most 2/pi * (1/100 + 1/100) = 1.3%, so 2% is that bound with room for what the sum adds: the
# bound is where the 2% comes from, and no result set it.
@reduction(
    of=_add_up_the_traps,
    when=_far_from_the_corners,
    tried=_tried(
        ("1 V^2", "1 ns", "1 kHz"),
        ("4e-12 V^2", "10 ns", "30 Hz"),
        ("1 V^2", "1 us", "100 mHz"),
        ("1 V^2", "1 ns", "1 MHz"),
    ),
    within=exact("0.02"),
)
def flat_flicker(variance, fastest, frequency):
    """Traps with times from tau to 2^40 tau, spread evenly in log tau, make 1/f noise.

    The spectrum is the variance over (ln(2^40) * f). Approximate: it holds to 2% (the bound
    `corner_error` gives is 1.3%) where 2 pi f is at least 100 over the slowest time and at most a
    hundredth of the fastest rate. Nearer a corner the spectrum flattens, and past it falls as
    1/f^2.
    """
    return flicker(variance, _STEP**_TRAPS, frequency)


def relative_noise(alpha, carriers, frequency):
    """Hooge's S_V / V^2 for a sample of N carriers: alpha / (N f)."""
    return alpha / (carriers * frequency)


def _in_the_measured_band(relative, alpha, carriers, frequency):
    """The frequency is from 10 Hz to 30 kHz, and the sample has carriers (more than none).

    That is the band in which the gold films were measured. Below it the spectrum is not known to
    stay 1/f without end, as `a_spectrum_of_one_over_f_cannot_reach_zero` says.
    """
    return carriers > 0 and quantity("10 Hz") <= frequency <= quantity("30 kHz")


@law(
    fitted_on="Hooge and Hoppenbrouwers, gold films (1969), in Hooge et al. (1981), section 6",
    when=_in_the_measured_band,
)
def hooge(relative, alpha, carriers, frequency):
    """The voltage noise of a homogeneous sample over its voltage squared is alpha / (N f).

    Empirical (Hooge, 1969): alpha is a number without a unit, found by measuring, and about 2e-3
    for metals and for semiconductors alike, within a factor of three. For samples with less
    lattice scattering it can be far less; Vandamme (2013) gives 1e-8 to 2 for all kinds. It holds
    for a sample of one material that is the same throughout, with good contacts and a steady
    current or voltage. It is not derived: why it takes this value is not known in general.
    """
    return agrees(relative, relative_noise(alpha, carriers, frequency))


@theorem
def the_correlation_of_a_telegraph_signal_is_an_exponential():
    """A signal that flips at random with rate nu has the correlation exp(-2 nu t).

    A product of the signal now and at a time t later is +1 after an even number of flips and -1
    after an odd one. The flips are Poisson with nu t expected, so the correlation is the sum over
    m of (-1)^m times that chance, which `probability` counts here for nu t = 3/2.
    """
    expected = exact("3/2")
    signed = sum((-1) ** m * _probability.poisson(m, expected) for m in range(61))
    return agrees(signed, exp(-2 * expected)) and abs(signed - exp(-3)) < exact("1e-12")


def _decays(x):
    """The correlation exp(-x) of a signal, with x the time over tau."""
    return _calculus.exponential(-x)


@theorem
def a_telegraph_signal_makes_a_lorentzian():
    """The Fourier cosine of exp(-t / tau) is tau / (1 + (2 pi f tau)^2).

    So 4 variance times it is S.

    With x = t / tau and w = 2 pi f tau, the integral of exp(-x) cos(w x) from 0 to endlessness is
    1 / (1 + w^2). The function F(x) = -exp(-x) (cos(w x) - w sin(w x)) / (1 + w^2) has exactly the
    slope exp(-x) cos(w x), which `fundamental_theorem` checks by integrating that slope. So the
    integral to X is F(X) - F(0), and F(0) = -1 / (1 + w^2). The rest, beyond X, is at most exp(-X)
    (1 + w) / (1 + w^2). At X = 40, that is under 1e-17, so the raw integral to 40 is within 1e-9
    of the closed form, for two values of w.
    """
    results = []
    for w in (exact("1/2"), exact(3)):

        def antiderivative(x, w=w):
            """Its slope is exp(-x) cos(w x)."""
            return -_decays(x) * (_calculus.cosine(w * x) - w * _calculus.sine(w * x)) / (1 + w**2)

        def curve(x, w=w):
            """What is integrated."""
            return _decays(x) * _calculus.cosine(w * x)

        direct = _calculus.integral(curve, exact(0), exact(40), pieces=160)
        results.append(
            _calculus.fundamental_theorem(antiderivative, exact(0), exact(6))
            and abs(direct - 1 / (1 + w**2)) < exact("1e-9")
            and agrees(
                _calculus.integral(curve, exact(0), exact(6), pieces=24),
                antiderivative(exact(6)) - antiderivative(exact(0)),
            )
        )
    # Written out in physical units: a flat spectrum below the corner and a fall as 1/f^2 above it.
    variance, time = quantity("1 V^2"), quantity("1 ms")
    corner = 1 / (2 * pi * time)
    return (
        all(results)
        and agrees(lorentzian(variance, time, quantity("0 Hz")), 4 * variance * time)
        and agrees(lorentzian(variance, time, corner), 2 * variance * time)
        and lorentzian(variance, time, 100 * corner) * 10000 < 4 * variance * time
    )


@theorem
def a_lorentzian_holds_the_whole_variance():
    """The integral of S over every frequency is the variance: that is why 4 * variance * tau.

    The integral of 4 tau / (1 + (2 pi f tau)^2) from 0 to infinity is
    (4 tau / (2 pi tau)) * (pi / 2) = 1. Here the area up to 20 corner frequencies is summed, and
    the rest is bounded by 1 / u^2.
    """
    time, top = exact(1), exact(20)

    def per_radian(u):
        """S at f = u / (2 pi), times df / du = 1 / (2 pi), for a time of 1."""
        return lorentzian(exact(1), time, u / (2 * pi)) / (2 * pi)

    # Up to u = 20 the area is summed from series. Beyond it, 1 / (1 + u^2) is under 1 / u^2, so
    # at most (2 / pi) / 20 is left, and the whole area is between the two.
    near = _calculus.integral(per_radian, exact(0), top, pieces=80)
    left = 2 / pi / top
    return near < 1 <= near + left and left < exact("0.04") and near > exact("0.9")


@theorem
def traps_spread_in_log_time_make_one_over_f():
    """Spread evenly in log tau, the traps make exactly (arctan(w tau_max) - arctan(w tau_min)) / w.

    Each trap in the range of log tau has the same variance, per ln tau: C = variance / ln(ratio).
    Their sum is the integral of 4 C tau / (1 + w^2 tau^2) dln tau, which is 4 C times the integral
    of dtau / (1 + w^2 tau^2), and that is 4 C (arctan(w tau_max) - arctan(w tau_min)) / w. That
    has the slope w / (1 + w^2 tau^2) in tau, which the arctangent of `calculus` has (checked here).
    Between the corners, both arctangents are at the two ends of their range, pi/2 and 0, so it is
    4 C (pi / 2) / (2 pi f) = variance / (ln(ratio) f). The same, found by adding 41 raw
    Lorentzians, agrees with this to 0.4% at 1 kHz.
    """
    w, tau = exact(3), exact("2/5")
    slope = _calculus.slope(lambda t: _calculus.arctangent(w * t), tau)
    ratio = _STEP**_TRAPS
    fastest, variance = quantity("1 ns"), quantity("1 V^2")
    frequency = quantity("1 kHz")
    raw = _add_up_the_traps(variance, fastest, frequency)
    return agrees(slope, w / (1 + (w * tau) ** 2)) and abs(
        raw / flicker(variance, ratio, frequency) - 1
    ) < exact("0.004")


@theorem
def the_corners_are_bounded_by_two_terms():
    """Where the 1/f spectrum bends, the arctangents lack at most 1 / (w tau_max) and w tau_min.

    pi/2 - (arctan(a) - arctan(b)) is the area of 1 / (1 + u^2) from 0 to b and from a to
    endlessness. Pointwise, 1 / (1 + u^2) is at most 1 and at most 1 / u^2 for every u above 0,
    which is shown here for every u. So the area from 0 to b is at most b, and from a to
    endlessness at most 1/a. The first is checked for every u by proof, and the sums at 5 cases by
    the arctangent, which gives an area with a guaranteed bound.
    """
    u = unknown("u", "", above=0)
    below_one = 1 / (1 + u**2) <= 1
    below_square = 1 / (1 + u**2) <= 1 / u**2
    cases = []
    for a, b in ((10, exact("1/10")), (100, exact("1/100")), (3, exact("1/3")), (1, 1), (50, 2)):
        lacks = pi / 2 - (_calculus.arctangent(exact(a)) - _calculus.arctangent(exact(b)))
        cases.append(0 <= lacks <= exact(b) + exact(1) / a if a > b else True)
    corner = corner_error(quantity("1 kHz"), quantity("1 s"), quantity("1 us"))
    # At 1 kHz, 2 pi f is 6283 / s, so w tau_max is 6283 and w tau_min is 0.006283. The bound is
    # 2/pi (1/6283 + 0.006283) = 0.4%.
    return below_one and below_square and all(cases) and corner < exact("0.0042")


@theorem
def many_traps_reach_one_over_f_and_few_do_not():
    """Away from the corners, 41 traps are 1/f to 2%. Two traps are Lorentzians, with no 1/f at all.

    The two are a decade apart in time. The spectrum of one trap, between its corner and ten
    times it, falls by more than 1/f would. Here, two decades of f, with no corner of the many
    traps in the way: the 41 fall by 100, and one trap by far more.
    """
    variance, fastest = quantity("1 V^2"), quantity("1 ns")
    low, high = quantity("1 kHz"), quantity("100 kHz")
    many = _add_up_the_traps(variance, fastest, low) / _add_up_the_traps(variance, fastest, high)
    one = lorentzian(variance, quantity("1 us"), low) / lorentzian(variance, quantity("1 us"), high)
    return (
        abs(many / 100 - 1) < exact("0.02")
        and one < 3
        and flat_flicker.applies(variance, fastest, low)
    )


@theorem
def the_range_of_the_one_over_f_law_is_stated_on_both_sides():
    """Near the slowest corner, the sum is not 1/f any more, and the law refuses the case.

    At 2 pi f tau_max = 1 the sum is about half of the 1/f law, and `flat_flicker` is not used
    there. Twice the limit, it is.
    """
    variance, fastest = quantity("1 V^2"), quantity("1 ns")
    slowest = fastest * _STEP**_TRAPS
    corner = 1 / (2 * pi * slowest)
    inside, edge = 200 * corner, corner
    gap = _add_up_the_traps(variance, fastest, edge) / flicker(variance, _STEP**_TRAPS, edge)
    return (
        flat_flicker.applies(variance, fastest, inside)
        and not flat_flicker.applies(variance, fastest, edge)
        and not flat_flicker.applies(variance, fastest, 1 / (2 * pi * fastest))
        and exact("0.4") < gap < exact("0.6")
    )


@theorem
def a_spectrum_of_one_over_f_cannot_reach_zero():
    """Every decade of frequency holds the same power, so 1/f down to f = 0 holds endless power.

    The power between f and 10 f is the integral of A / f, which is A ln 10, whatever f is. A signal
    of finite variance cannot go on like that. Below some frequency the spectrum must flatten (as
    `traps_spread_in_log_time_make_one_over_f` shows for the slowest trap), so 1/f noise is a
    statement about the middle. The power from f_low to f_high is A ln(f_high / f_low), which
    passes any bound P as f_low goes below f_high exp(-P / A).
    """
    amplitude = exact(1)
    one_decade = [
        _calculus.integral(lambda f: amplitude / f, exact(start), exact(10 * start), pieces=16)
        for start in (1, 7, 100)
    ]
    # 500 decades hold 500 ln 10 times A, which is over a thousand A, and more decades hold more.
    many_decades = 500 * log(10)
    return (
        all(agrees(each, log(10)) for each in one_decade)
        and many_decades > 1000
        and agrees(log(exact(10) ** 500), many_decades)
    )


@theorem
def independent_carriers_make_noise_that_goes_as_one_over_n():
    """If each of N carriers adds its own noise, S_V / V^2 is 1 / N times that of one.

    The mean squares of independent noise add (`errors`), so N carriers give N times the spectrum,
    while the voltage is N times as large, and its square N^2 times. That is where Hooge's 1/N
    comes from, and it is all that the idea of independent carriers gives: nothing in it says what
    the number alpha is.
    """
    one = exact(1)
    bigger = 100
    spectrum_of_all = _errors.independent_errors_add_as_squares
    return spectrum_of_all(sqrt(bigger * one), *([exact(1)] * bigger)) and agrees(
        (bigger * one) / (bigger * one) ** 2, one / bigger
    )


@theorem
def hooge_relation_has_the_one_over_n_and_one_over_f_it_names():
    """A hundred times the carriers or the frequency, a hundred times less relative noise."""
    alpha, f = exact("2e-3"), quantity("100 Hz")
    few, many = exact(10**10), exact(10**12)
    small, large = relative_noise(alpha, few, f), relative_noise(alpha, many, f)
    higher = relative_noise(alpha, few, 100 * f)
    return (
        agrees(small / large, 100)
        and agrees(small / higher, 100)
        and hooge(small, alpha, few, f)
        and not hooge(2 * small, alpha, few, f)
        and hooge.applies(small, alpha, few, f)
        # A frequency under the band of the measurement is refused, and so is one over it.
        and not hooge.applies(small, alpha, few, quantity("1 Hz"))
        and not hooge.applies(small, alpha, few, quantity("1 MHz"))
    )


@theorem
def gold_films_have_the_hooge_parameter_of_the_other_materials():
    """Hooge and Hoppenbrouwers (1969) measured gold films 800 um by 10 um, a few hundred A thick.

    Their S_V / V^2 was alpha / (N f) with alpha = 2.4e-3, from 10 Hz to 30 kHz, as quoted in the
    review of Hooge, Kleinpenning, and Vandamme (1981, Rep. Prog. Phys. 44, 479, section 6). That
    review gives the mean of alpha over many materials as about 2e-3, "within a factor of three
    from the average". The gold value is 1.2 times the mean, so it lies inside that spread.
    The same review quotes 0.7e-3 for manganin point contacts and 1e-3 for ten metals, both inside
    it too. This does not show that the formula is right: the average and the film share the author,
    and the review itself says the spread "makes it impossible to determine whether alpha really
    is a constant".

    The review also works out that the model of Voss and Clarke (1976), in which local temperature
    fluctuations are the source, predicts 7e-3 / (f N) for those very films. That is about 3 times
    what was measured (2.9, between 2.5 and 3.3 given the bound on the measurement), above the
    factor of three of the average's spread. So the temperature model is no better a fit than the
    mean is.
    """
    # The mean is the review's round "about 2e-3", a reference and not a measurement. The gold value
    # has two digits, so its bound is one in the last: 2.4e-3 +- 0.1e-3.
    mean, factor = exact("2e-3"), 3
    gold = measured("2.4(1)e-3", "Hooge and Hoppenbrouwers (1969), in Hooge et al. (1981)")
    temperature_model = exact("7e-3")
    lower, upper = mean / factor, mean * factor
    return (
        lower < gold < upper
        and 1 < gold / mean < 2
        and 2 < temperature_model / gold < 4
        and temperature_model > upper
    )


def meeting_frequency(alpha, carriers, voltage, resistance, temperature):
    """The frequency below which Hooge's noise passes the thermal noise of the sample.

    Thermal noise is flat, 4 k T R per hertz (`noise`). Hooge's is alpha V^2 / (N f). They meet at
    f = alpha V^2 / (N * 4 k T R).
    """
    flat = _noise.thermal_noise(resistance, temperature, quantity("1 Hz"))
    return alpha * voltage**2 / (carriers * flat) * quantity("1 Hz")


@theorem
def below_the_meeting_frequency_flicker_noise_wins():
    """For 1e10 carriers, 1 kohm, 300 K, and 0.1 V across it, the two noises meet near 120 Hz.

    The numbers are an example, not a measured device. The comparison with measurement is
    `gold_films_have_the_hooge_parameter_of_the_other_materials`.

    At the meeting frequency the two spectra are equal, and at a hundredth of it Hooge's is 100
    times the thermal one: slow readings are flicker noise, and fast ones are thermal.
    """
    alpha, carriers = exact("2e-3"), exact(10**10)
    voltage, resistance, room = quantity("0.1 V"), quantity("1 kohm"), quantity("300 K")
    meet = meeting_frequency(alpha, carriers, voltage, resistance, room)
    hertz = quantity("1 Hz")
    flat = _noise.thermal_noise(resistance, room, hertz)

    def flicker_voltage(f):
        """Hooge's S_V at f for this sample."""
        return relative_noise(alpha, carriers, f) * voltage**2 * hertz

    return (
        agrees(flicker_voltage(meet), flat)
        and flicker_voltage(meet / 100) > 90 * flat
        and quantity("100 Hz") < meet < quantity("150 Hz")
    )
